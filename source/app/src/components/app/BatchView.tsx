import { useEffect, useLayoutEffect, useMemo, useRef, useState } from "react"
import { toast } from "sonner"
import { useTable, type ColumnDef, type SortingState } from "@tanstack/react-table"
import { CartesianGrid, ComposedChart, Line, Scatter, XAxis, YAxis, Label as AxisLabel } from "recharts"
import { ChevronDown, ClipboardCopy, ClipboardPaste, Database, FileDown, FileSpreadsheet, FileText, FileUp, Image as ImageIcon, Plus, Trash2, TriangleAlert, X } from "lucide-react"
import { Button } from "@/components/ui/button"
import { Checkbox } from "@/components/ui/checkbox"
import { Input } from "@/components/ui/input"
import { Textarea } from "@/components/ui/textarea"
import { ChartContainer, ChartTooltip, type ChartConfig } from "@/components/ui/chart"
import { Dialog, DialogContent, DialogDescription, DialogFooter, DialogHeader, DialogTitle } from "@/components/ui/dialog"
import {
  AlertDialog, AlertDialogAction, AlertDialogCancel, AlertDialogContent, AlertDialogDescription, AlertDialogFooter, AlertDialogHeader, AlertDialogTitle,
} from "@/components/ui/alert-dialog"
import { DropdownMenu, DropdownMenuContent, DropdownMenuItem, DropdownMenuLabel, DropdownMenuSeparator, DropdownMenuTrigger } from "@/components/ui/dropdown-menu"
import { Badge } from "@/components/reui/badge"
import { DataGrid, DataGridContainer, dataGridFeatures, type DataGridFeatures } from "@/components/reui/data-grid/data-grid"
import { DataGridScrollArea } from "@/components/reui/data-grid/data-grid-scroll-area"
import { DataGridTable } from "@/components/reui/data-grid/data-grid-table"
import { DataGridColumnHeader } from "@/components/reui/data-grid/data-grid-column-header"
import { DataGridPagination } from "@/components/reui/data-grid/data-grid-pagination"

/** Above this many specimens the table is paged. */
const PAGE_LIMIT = 500
/** Above this many points the plot shows an even selection of them (the fit always uses all). */
const PLOT_LIMIT = 2000
import {
  CalcError, calculate, batchStats, exportPlotCsv, exportResultsCsv, importCsv, plotData, pyFixed, type BatchStats, type PlotData,
} from "@/lib/engine"
import { parseNumber, parsePasted } from "@/lib/parse"
import { addToBatch, newId, setState, useApp, getState, type BatchRow } from "@/lib/store"
import { copyText, downloadBlob, pickFile, saveFailure } from "@/lib/files"
import { importIntoBatch } from "@/lib/fileops"
import { readCsv, writeMeasurements } from "@/lib/csvfiles"
import { cn } from "@/lib/utils"
import { sizeFactor, useSettings } from "@/lib/settings"
import { EXAMPLE_3YSZ } from "@/components/app/example-data"
import { VERSION } from "@/components/app/AboutView"
import { weibullSvg, svgToPng } from "@/lib/figure"
import { weibullWorkbook } from "@/lib/xlsx"

type Fit =
  | { kind: "none"; reason: string }
  | { kind: "ok"; stats: BatchStats; plot: PlotData; nonPositive: number }

function useFit(rows: BatchRow[]): Fit {
  return useMemo<Fit>(() => {
    const strengths = rows.filter((r) => r.included).map((r) => r.sigma_MPa)
    if (strengths.length < 2) return { kind: "none", reason: rows.length ? "Include at least 2 specimens to fit the Weibull distribution." : "Add specimens to fit the Weibull distribution." }
    let stats: BatchStats
    try {
      stats = batchStats(strengths)
    } catch (e) {
      if (e instanceof CalcError) {
        const msg = e.message === "Need at least 2 valid strength values." ? "At least 2 strengths above zero are needed for the Weibull fit." : e.message
        return { kind: "none", reason: msg }
      }
      throw e
    }
    const pos = strengths.filter((s) => s > 0)
    if (!Number.isFinite(stats.m) || !Number.isFinite(stats.s0) || stats.m <= 0 || stats.s0 <= 0) {
      const same = pos.every((v) => v === pos[0])
      return {
        kind: "none",
        reason: same
          ? "All included strengths are identical, so the spread (Weibull modulus) cannot be estimated."
          : "The Weibull fit did not converge for these values. Check the strengths for typing errors.",
      }
    }
    const nonPositive = strengths.length - pos.length
    return { kind: "ok", stats, plot: plotData(pos, stats.m, stats.s0), nonPositive }
  }, [rows])
}

const chartConfig = {
  pts: { label: "Specimens", color: "var(--primary-text)" },
  fit: { label: "MLE fit", color: "var(--foreground)" },
} satisfies ChartConfig

export function BatchView() {
  const rows = useApp((s) => s.batch)
  const fit = useFit(rows)
  const [sorting, setSorting] = useState<SortingState>([])
  // Large batches are shown a page at a time so the window stays responsive; small ones in one list.
  const paged = rows.length > PAGE_LIMIT
  const [pagination, setPagination] = useState({ pageIndex: 0, pageSize: 100 })
  const [manualOpen, setManualOpen] = useState(false)
  const [pasteOpen, setPasteOpen] = useState(false)
  const [clearOpen, setClearOpen] = useState(false)

  // Ctrl+V on this tab (outside a text box): add the copied rows from Excel, Origin, MATLAB or this app.
  useEffect(() => {
    const onPaste = (e: ClipboardEvent) => {
      const t = e.target as HTMLElement | null
      if (t && (t.closest("input, textarea, [contenteditable=true]") || t.closest("[role=dialog], [role=alertdialog]"))) return
      if (document.querySelector("[role=dialog], [role=alertdialog]")) return
      const text = e.clipboardData?.getData("text/plain") ?? ""
      if (!text.trim()) return
      e.preventDefault()
      const p = readPasted(text)
      if (!p.rows.length) {
        toast.error("Nothing to add from the clipboard", { description: "Copy a column of strengths in MPa (optionally a second column with the failure load in N)." })
        return
      }
      const before = appendRows(p.rows)
      toast.success(`Pasted ${p.rows.length} specimen${p.rows.length === 1 ? "" : "s"}`, {
        description: p.skipped ? `${p.skipped} line${p.skipped === 1 ? "" : "s"} without a number skipped.` : undefined,
        action: { label: "Undo", onClick: () => setState({ batch: before }) },
      })
    }
    document.addEventListener("paste", onPaste)
    return () => document.removeEventListener("paste", onPaste)
  }, [])

  const allIncluded = rows.every((r) => r.included)
  const toggle = (id: string, v: boolean) => setState((s) => ({ batch: s.batch.map((r) => (r.id === id ? { ...r, included: v } : r)) }))
  const remove = (id: string) => setState((s) => ({ batch: s.batch.filter((r) => r.id !== id) }))

  const f = sizeFactor(useSettings().size)
  const columns = useMemo<ColumnDef<DataGridFeatures, BatchRow & { idx: number }>[]>(
    () => [
      {
        id: "included",
        header: () => <AllCheckbox />,
        cell: ({ row }) => (
          <Checkbox aria-label={`Use specimen ${row.original.idx} in the fit`} checked={row.original.included} onCheckedChange={(v) => toggle(row.original.id, v === true)} />
        ),
        size: Math.round(44 * f),
        enableSorting: false,
      },
      {
        accessorKey: "idx",
        header: ({ column }) => <DataGridColumnHeader column={column} title="#" />,
        cell: (i) => <span className="num text-muted-foreground">{i.getValue() as number}</span>,
        size: Math.round(48 * f),
      },
      {
        accessorKey: "force_N",
        header: ({ column }) => <DataGridColumnHeader column={column} title="F (N)" />,
        cell: ({ row }) => <NumCell row={row.original} field="force_N" />,
        size: Math.round(104 * f),
        meta: { headerClassName: "text-right [&>div]:justify-end", cellClassName: "text-right" },
      },
      {
        accessorKey: "sigma_MPa",
        header: ({ column }) => <DataGridColumnHeader column={column} title="σ (MPa)" />,
        cell: ({ row }) =>
          row.original.calc ? (
            <span
              className={cn("num block px-2 font-medium", row.original.sigma_MPa <= 0 && "text-destructive")}
              title="Calculated from F and the specimen geometry. Edit F to change it."
            >
              {pyFixed(row.original.sigma_MPa, 2)}
            </span>
          ) : (
            <NumCell row={row.original} field="sigma_MPa" />
          ),
        size: Math.round(104 * f),
        meta: { headerClassName: "text-right [&>div]:justify-end", cellClassName: "text-right" },
      },
      {
        accessorKey: "method",
        header: ({ column }) => <DataGridColumnHeader column={column} title="Method" />,
        cell: (i) => (
          <span className="text-foreground/75 block min-w-0 truncate" title={i.getValue() as string}>
            {shortMethod(i.getValue() as string)}
          </span>
        ),
        size: Math.round(110 * f),
        meta: { fillWidth: true },
      },
      {
        id: "actions",
        header: () => <span className="sr-only">Remove</span>,
        cell: ({ row }) => (
          <Button variant="ghost" size="icon-sm" aria-label={`Remove specimen ${row.original.idx}`} onClick={() => remove(row.original.id)}>
            <X />
          </Button>
        ),
        size: Math.round(44 * f),
        enableSorting: false,
      },
    ],
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [f],
  )
  const data = useMemo(() => rows.map((r, i) => ({ ...r, idx: i + 1 })), [rows])
  const table = useTable({
    features: dataGridFeatures,
    columns,
    data,
    getRowId: (r: BatchRow & { idx: number }) => r.id,
    state: { sorting, pagination: paged ? pagination : { pageIndex: 0, pageSize: 100000 } },
    onSortingChange: setSorting,
    onPaginationChange: (u: any) => setPagination((p) => (typeof u === "function" ? u(p) : u)),
    autoResetPageIndex: false,
  })

  // ---------- import / export ----------
  const importFile = async () => {
    let f: { name: string; text: string } | null
    try {
      f = await pickFile("csv")
    } catch (e: any) {
      toast.error("Couldn't open the file", { description: String(e?.message ?? e) })
      return
    }
    if (!f) return
    importIntoBatch(f)
  }

  const loadExample = () => {
    addToBatch(importCsv(EXAMPLE_3YSZ))
    toast.success("Loaded the 3Y-TZP example (30 specimens)")
  }

  const resultsCsv = () => {
    const st = fit.kind === "ok" ? fit.stats : null
    const specs = rows.map((r) => ({ force_N: r.force_N, sigma_MPa: r.sigma_MPa, method: r.method }))
    let csv = exportResultsCsv(specs, st)
    if (!allIncluded) {
      // add a "Used in fit" column (only when some specimens were left out)
      const lines = csv.split("\r\n")
      lines[0] += ",Used in fit"
      rows.forEach((r, i) => (lines[i + 1] += r.included ? ",yes" : ",no"))
      csv = lines.join("\r\n")
    }
    return csv
  }

  const save = async (text: string, name: string) => {
    const r = await downloadBlob(new Blob([text], { type: "text/csv" }), name)
    if (r === "saved") {
      toast.success(`Saved ${name}`)
    } else if (r === "failed") toast.error(saveFailure().title, { description: saveFailure().description })
  }

  const exportResults = () => save(resultsCsv(), "weibull_results.csv")
  const exportPlot = () => {
    if (fit.kind !== "ok") return
    save(exportPlotCsv(fit.plot, fit.stats.m, fit.stats.s0), "weibull_plot_data.csv")
  }
  const copy = async (what: "table" | "strengths" | "results") => {
    const text =
      what === "table" ? writeMeasurements(rows, "\t")
      : what === "strengths" ? rows.map((r) => String(r.sigma_MPa)).join("\r\n") + "\r\n"
      : resultsCsv().replace(/,/g, "\t")
    const ok = await copyText(text)
    const label = what === "table" ? "Specimen table copied" : what === "strengths" ? `${rows.length} strengths copied` : "Weibull results copied"
    if (ok) toast.success(label, { description: "Paste into Excel, Origin or MATLAB." })
    else toast.error("Couldn't copy to the clipboard")
  }

  const exportExcel = async () => {
    const blob = await weibullWorkbook({
      rows,
      stats: fit.kind === "ok" ? fit.stats : null,
      plot: fit.kind === "ok" ? fit.plot : null,
      version: VERSION,
    })
    const r = await downloadBlob(blob, "weibull_results.xlsx")
    if (r === "saved") {
      toast.success("Saved weibull_results.xlsx")
    } else if (r === "failed") toast.error(saveFailure().title, { description: saveFailure().description })
  }
  const exportImage = async (kind: "png" | "svg") => {
    if (fit.kind !== "ok") return
    const color = getComputedStyle(document.documentElement).getPropertyValue("--primary").trim()
    const svg = weibullSvg(fit.plot, fit.stats.m, fit.stats.s0, { color: cssColorToHex(color) })
    let blob: Blob
    try {
      blob = kind === "svg" ? new Blob([svg], { type: "image/svg+xml" }) : await svgToPng(svg)
    } catch (e: any) {
      toast.error("Couldn't create the image", { description: String(e?.message ?? e) })
      return
    }
    const name = `weibull_plot.${kind}`
    const r = await downloadBlob(blob, name)
    if (r === "saved") toast.success(`Saved ${name}`)
    else if (r === "failed") toast.error(saveFailure().title, { description: saveFailure().description })
  }

  const ok = fit.kind === "ok"
  return (
    <>
      {/* ---------- results band ---------- */}
      <section className="bg-background border-b">
        <div className="mx-auto flex w-full max-w-[85.333rem] flex-wrap items-end gap-x-10 gap-y-5 px-5 py-6 sm:px-10">
          <div className="flex flex-wrap items-end gap-x-10 gap-y-4" data-testid="kpis">
            <Kpi big label="Weibull modulus, m" value={ok ? pyFixed(fit.stats.m, 2) : "—"} hint="Shape parameter: higher m means more uniform strength." rating={ok ? rateModulus(fit.stats.m) : undefined} />
            <Kpi big label="Characteristic strength, σ₀" unit="MPa" value={ok ? pyFixed(fit.stats.s0, 2) : "—"} hint="Strength at which 63.2 % of specimens would have failed." />
            <Kpi label="Sample size, n" value={ok ? String(fit.stats.n) : rows.filter((r) => r.included).length ? "—" : "0"} hint="Specimens used in the fit (strengths above zero)." rating={ok ? rateSampleSize(fit.stats.n) : undefined} ratingTip={SAMPLE_TIP} />
            <Kpi label="Mean strength" unit="MPa" value={ok ? pyFixed(fit.stats.smean, 2) : "—"} hint="Arithmetic mean of the included strengths." />
            <Kpi label="Std. deviation" unit="MPa" value={ok ? pyFixed(fit.stats.sstd, 2) : "—"} hint="Sample standard deviation (n − 1)." />
          </div>
          <div className="ml-auto flex items-center gap-2">
            <DropdownMenu modal={false}>
              <DropdownMenuTrigger asChild>
                <Button variant="outline" size="lg" disabled={!rows.length} aria-label="Copy">
                  <ClipboardCopy /> Copy <ChevronDown className="opacity-60" />
                </Button>
              </DropdownMenuTrigger>
              <DropdownMenuContent align="end" className="min-w-64">
                <DropdownMenuItem onSelect={() => void copy("table")}><ClipboardCopy /> Specimen table</DropdownMenuItem>
                <DropdownMenuItem onSelect={() => void copy("strengths")}><ClipboardCopy /> Strengths only (one column)</DropdownMenuItem>
                <DropdownMenuItem onSelect={() => void copy("results")}><ClipboardCopy /> Weibull results</DropdownMenuItem>
              </DropdownMenuContent>
            </DropdownMenu>
            <DropdownMenu modal={false}>
              <DropdownMenuTrigger asChild>
                <Button size="lg" className="h-11 px-5 text-[0.95rem]" disabled={!rows.length}>
                  <FileDown /> Export <ChevronDown className="opacity-70" />
                </Button>
              </DropdownMenuTrigger>
              <DropdownMenuContent align="end" className="min-w-72">
                <DropdownMenuLabel className="text-muted-foreground text-xs font-normal">Data for Excel, Origin or MATLAB</DropdownMenuLabel>
                <DropdownMenuItem onSelect={exportExcel}><FileSpreadsheet /> Excel workbook (.xlsx)…</DropdownMenuItem>
                <DropdownMenuItem onSelect={exportResults}><FileText /> Results (.csv)…</DropdownMenuItem>
                <DropdownMenuItem disabled={!ok} onSelect={exportPlot}><FileText /> Plot data (.csv)…</DropdownMenuItem>
                <DropdownMenuSeparator />
                <DropdownMenuLabel className="text-muted-foreground text-xs font-normal">Weibull plot as a picture</DropdownMenuLabel>
                <DropdownMenuItem disabled={!ok} onSelect={() => exportImage("png")}><ImageIcon /> Image (.png)…</DropdownMenuItem>
                <DropdownMenuItem disabled={!ok} onSelect={() => exportImage("svg")}><ImageIcon /> Vector image (.svg)…</DropdownMenuItem>
              </DropdownMenuContent>
            </DropdownMenu>
          </div>
        </div>
      </section>

      <div className="mx-auto grid w-full max-w-[85.333rem] grid-cols-1 gap-5 px-5 py-6 sm:px-10 xl:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
        {/* ---------- table ---------- */}
        <section className="bg-card flex min-w-0 flex-col rounded-2xl border">
          <div className="flex flex-wrap items-center justify-between gap-2 px-5 pt-4 pb-3">
            <h2 className="flex items-center gap-2 text-base font-semibold">
              Specimens <Badge variant="outline" className="num">{rows.length}</Badge>
            </h2>
            <div className="flex flex-wrap items-center gap-1">
              <Button variant="ghost" disabled={!rows.length} onClick={() => setClearOpen(true)}>
                <Trash2 /> Clear all
              </Button>
              <DropdownMenu modal={false}>
                <DropdownMenuTrigger asChild>
                  <Button variant="outline">
                    <Plus /> Add data
                  </Button>
                </DropdownMenuTrigger>
                <DropdownMenuContent align="end" className="min-w-56">
                  <DropdownMenuItem onSelect={importFile}><FileUp /> Import CSV file…</DropdownMenuItem>
                  <DropdownMenuItem onSelect={() => setPasteOpen(true)}><ClipboardPaste /> Paste from Excel…</DropdownMenuItem>
                  <DropdownMenuItem onSelect={() => setManualOpen(true)}><Plus /> Add one specimen…</DropdownMenuItem>
                  <DropdownMenuSeparator />
                  <DropdownMenuItem onSelect={loadExample}><Database /> Load example (3Y-TZP, 30 discs)</DropdownMenuItem>
                </DropdownMenuContent>
              </DropdownMenu>
            </div>
          </div>
          {rows.length ? (
            <DataGrid
              table={table}
              recordCount={rows.length}
              tableLayout={{ dense: true, headerSticky: true, headerBackground: true, rowBorder: true, width: "fixed" }}
            >
              <DataGridContainer className="rounded-none border-x-0 border-b-0">
                <DataGridScrollArea className="[--data-grid-scrollbar-size:0.75rem] [&_[data-slot=scroll-area-viewport]]:max-h-[min(58vh,600px)]">
                  <DataGridTable />
                </DataGridScrollArea>
              </DataGridContainer>
              {paged && <DataGridPagination sizes={[50, 100, 250, 500]} className="px-4 py-2" />}
            </DataGrid>
          ) : (
            <EmptyBatch onImport={importFile} onPaste={() => setPasteOpen(true)} onExample={loadExample} />
          )}
        </section>

        {/* ---------- plot ---------- */}
        <section className="bg-card flex min-w-0 flex-col gap-2 rounded-2xl border px-5 pt-4 pb-5">
          <h2 className="text-base font-semibold">Weibull plot</h2>
          {ok ? (
            <>
              <WeibullChart plot={fit.plot} m={fit.stats.m} />
              {fit.plot.ln_sigma.length > PLOT_LIMIT && (
                <p className="text-muted-foreground text-xs">
                  Showing an even selection of {PLOT_LIMIT.toLocaleString("en-GB")} of the {fit.plot.ln_sigma.length.toLocaleString("en-GB")} points; the fit, the exports and the saved figure use all of them.
                </p>
              )}
              <p className="num text-muted-foreground text-xs">
                ln ln(1/(1−P)) vs ln σ  ·  Pᵢ = (i − 0.5)/n  ·  MLE fit, m = {pyFixed(fit.stats.m, 2)}, σ₀ = {pyFixed(fit.stats.s0, 2)} MPa
              </p>
              {fit.nonPositive > 0 && (
                <p className="text-warning-foreground flex items-start gap-1.5 text-sm">
                  <TriangleAlert className="mt-0.5 size-4 shrink-0" />
                  {fit.nonPositive} included strength{fit.nonPositive === 1 ? " is" : "s are"} zero or negative: left out of the fit and the plot, but counted in the mean and standard deviation.
                </p>
              )}
              {fit.stats.n < 30 && (
                <p className="text-muted-foreground text-sm">ASTM C1161 calls for at least 30 specimens when a Weibull modulus is reported (at least 10 for a mean strength).</p>
              )}
            </>
          ) : (
            <div className="text-muted-foreground flex min-h-72 items-center justify-center p-6 text-center text-sm" data-testid="fit-message">
              {fit.reason}
            </div>
          )}
        </section>
      </div>

      <ManualDialog open={manualOpen} onOpenChange={setManualOpen} />
      <PasteDialog open={pasteOpen} onOpenChange={setPasteOpen} />
      <AlertDialog open={clearOpen} onOpenChange={setClearOpen}>
        <AlertDialogContent>
          <AlertDialogHeader>
            <AlertDialogTitle>Remove all specimens?</AlertDialogTitle>
            <AlertDialogDescription>
              The batch has {rows.length} specimen{rows.length === 1 ? "" : "s"}.{getState().dirty ? " Changes since the last save will be lost." : ""}
            </AlertDialogDescription>
          </AlertDialogHeader>
          <AlertDialogFooter>
            <AlertDialogCancel>Keep them</AlertDialogCancel>
            <AlertDialogAction className="bg-destructive text-white hover:bg-destructive/90" onClick={() => setState({ batch: [] })}>
              Remove all
            </AlertDialogAction>
          </AlertDialogFooter>
        </AlertDialogContent>
      </AlertDialog>
    </>
  )
}

/** "oklch(...)" or any CSS colour → "#rrggbb" (for the exported figure). */
function cssColorToHex(css: string): string {
  try {
    const c = document.createElement("canvas")
    c.width = c.height = 1
    const ctx = c.getContext("2d")!
    ctx.fillStyle = "#1d4ed8"
    ctx.fillStyle = css || "#1d4ed8"
    ctx.fillRect(0, 0, 1, 1)
    const [r, g, b] = ctx.getImageData(0, 0, 1, 1).data
    return "#" + [r, g, b].map((v) => v.toString(16).padStart(2, "0")).join("")
  } catch {
    return "#1d4ed8"
  }
}

const SHORT: Record<string, string> = {
  "Ring-on-Ring (ASTM C1499)": "Ring-on-ring",
  "Piston-on-three-balls (ISO 6872)": "Piston-on-3-balls",
  "Ball-on-three-balls (B3B)": "Ball-on-3-balls",
}
const shortMethod = (m: string) => SHORT[m] ?? m

/**
 * An editable number in the specimen table. Changes apply as you type (after a short pause) and on Enter / leaving
 * the box; Escape puts the value back. Editing F of a specimen added from the Calculator recalculates its σ.
 */
function NumCell({ row, field }: { row: BatchRow & { idx: number }; field: "force_N" | "sigma_MPa" }) {
  const value = row[field]
  const [text, setText] = useState<string | null>(null) // null = not editing
  const timer = useRef<ReturnType<typeof setTimeout> | null>(null)
  const inputRef = useRef<HTMLInputElement>(null)
  const selectNext = useRef(false)
  // On entering a cell, select its value as soon as the editable text is shown (same moment, before any
  // keystroke can arrive), so typing replaces it. A delayed select swallowed quick typing or pulled the
  // cursor back after Enter.
  useLayoutEffect(() => {
    if (selectNext.current && text !== null && document.activeElement === inputRef.current) {
      inputRef.current?.select()
      selectNext.current = false
    }
  }, [text])
  const parsed = text === null ? null : parseNumber(text)
  const recalcError = useRef<string | null>(null)

  const commit = (t: string) => {
    const p = parseNumber(t)
    if (p.kind !== "ok") return
    setState((s) => ({
      batch: s.batch.map((r) => {
        if (r.id !== row.id) return r
        if (field === "force_N" && r.calc) {
          try {
            const sigma = calculate(r.calc.method, { ...r.calc.si, F: p.value })
            recalcError.current = null
            return { ...r, force_N: p.value, sigma_MPa: sigma, calc: { ...r.calc, si: { ...r.calc.si, F: p.value } } }
          } catch (e) {
            recalcError.current = e instanceof CalcError ? e.message : String(e)
            return r
          }
        }
        return { ...r, [field]: p.value }
      }),
    }))
  }
  const schedule = (t: string) => {
    if (timer.current) clearTimeout(timer.current)
    timer.current = setTimeout(() => commit(t), 350)
  }
  const label = `${field === "force_N" ? "Failure load F (N)" : "Strength σ (MPa)"} of specimen ${row.idx}`
  return (
    <input
      aria-label={label}
      inputMode="decimal"
      autoComplete="off"
      spellCheck={false}
      data-cell={`${field}-${row.idx}`}
      value={text ?? pyFixed(value, 2)}
      aria-invalid={parsed?.kind === "bad" || undefined}
      ref={inputRef}
      onFocus={() => {
        selectNext.current = true
        setText(String(value))
      }}
      onChange={(e) => {
        selectNext.current = false
        setText(e.target.value)
        schedule(e.target.value)
      }}
      onBlur={() => {
        if (timer.current) clearTimeout(timer.current)
        if (text !== null) commit(text)
        setText(null)
      }}
      onKeyDown={(e) => {
        if (e.key === "Enter") (e.target as HTMLInputElement).blur()
        if (e.key === "Escape") {
          if (timer.current) clearTimeout(timer.current)
          setText(null)
          requestAnimationFrame(() => (e.target as HTMLInputElement).blur())
        }
      }}
      className={cn(
        "num hover:border-input focus:border-ring focus:ring-ring/40 h-8 w-full rounded-md border border-transparent bg-transparent px-2 text-right outline-none focus:bg-background focus:ring-2",
        field === "sigma_MPa" && "font-medium",
        value <= 0 && field === "sigma_MPa" && "text-destructive",
        parsed?.kind === "bad" && "border-destructive text-destructive",
      )}
    />
  )
}

function AllCheckbox() {
  const state = useApp((s) => (s.batch.length && s.batch.every((r) => r.included) ? "all" : s.batch.some((r) => r.included) ? "some" : "none"))
  return (
    <Checkbox
      aria-label="Use all specimens in the fit"
      checked={state === "all" ? true : state === "some" ? "indeterminate" : false}
      onCheckedChange={(v) => setState((s) => ({ batch: s.batch.map((r) => ({ ...r, included: v === true })) }))}
    />
  )
}

/** Weibull modulus rating: m ≥ 10 good, 5 ≤ m < 10 acceptable, m < 5 poor. */
export type Rating = "good" | "acceptable" | "poor"
export function rateModulus(m: number): Rating {
  return m >= 10 ? "good" : m >= 5 ? "acceptable" : "poor"
}
/** Sample size rating (ASTM C1161 §7.3): n ≥ 30 good, 10 ≤ n < 30 acceptable, n < 10 poor. */
export function rateSampleSize(n: number): Rating {
  return n >= 30 ? "good" : n >= 10 ? "acceptable" : "poor"
}
const SAMPLE_TIP: Record<Rating, string> = {
  good: "n ≥ 30: enough to report a Weibull modulus (ASTM C1161).",
  acceptable: "10 ≤ n < 30: enough for a mean strength; ASTM C1161 asks for 30 to report a Weibull modulus.",
  poor: "n < 10: below the ASTM C1161 minimum of 10 even for a mean strength.",
}
const RATING: Record<Rating, { label: string; text: string; chip: string; dot: string; tip: string }> = {
  good: {
    label: "Good",
    text: "text-emerald-700 dark:text-emerald-400",
    chip: "bg-emerald-50 text-emerald-800 ring-emerald-600/25 dark:bg-emerald-500/15 dark:text-emerald-300 dark:ring-emerald-400/30",
    dot: "bg-emerald-600 dark:bg-emerald-400",
    tip: "m ≥ 10: low scatter in strength.",
  },
  acceptable: {
    label: "Acceptable",
    text: "text-amber-700 dark:text-amber-400",
    chip: "bg-amber-50 text-amber-900 ring-amber-600/30 dark:bg-amber-500/15 dark:text-amber-300 dark:ring-amber-400/30",
    dot: "bg-amber-500 dark:bg-amber-400",
    tip: "5 ≤ m < 10: moderate scatter in strength.",
  },
  poor: {
    label: "Poor",
    text: "text-red-700 dark:text-red-400",
    chip: "bg-red-50 text-red-800 ring-red-600/25 dark:bg-red-500/15 dark:text-red-300 dark:ring-red-400/30",
    dot: "bg-red-600 dark:bg-red-400",
    tip: "m < 5: high scatter in strength; check for processing defects or mixed failure origins.",
  },
}

function Kpi({ label, value, unit, hint, big, rating, ratingTip }: { label: string; value: string; unit?: string; hint: string; big?: boolean; rating?: Rating; ratingTip?: Record<Rating, string> }) {
  const r = rating ? RATING[rating] : null
  const tip = rating ? (ratingTip ?? Object.fromEntries(Object.entries(RATING).map(([k, v]) => [k, v.tip])))[rating] : ""
  return (
    <div className="flex min-w-0 flex-col gap-1" title={r ? `${hint} ${tip}` : hint} data-kpi={label} data-kpi-value={value} data-rating={rating}>
      <span className="text-muted-foreground text-sm">{label}</span>
      <span className="flex items-baseline gap-1.5">
        <span className={cn("num font-bold tracking-tight", big ? "text-[clamp(2.2rem,4.5vw,3.25rem)] leading-none" : "text-2xl leading-tight", r?.text)}>{value}</span>
        {unit && value !== "—" && <span className="text-muted-foreground text-base">{unit}</span>}
        {r && (
          <span className={cn("ml-1 inline-flex items-center gap-1.5 self-center rounded-full px-2.5 py-0.5 text-sm font-medium ring-1 ring-inset", r.chip)} data-testid="rating">
            <span className={cn("size-2 rounded-full", r.dot)} aria-hidden="true" />
            {r.label}
          </span>
        )}
      </span>
    </div>
  )
}

function EmptyBatch({ onImport, onPaste, onExample }: { onImport: () => void; onPaste: () => void; onExample: () => void }) {
  return (
    <div className="flex flex-col items-center gap-4 px-6 py-10 text-center">
      <ol className="text-muted-foreground flex flex-col gap-1.5 text-left text-sm">
        <li><span className="num text-foreground mr-2">1</span>Add specimens: from the Calculator (“Add to batch”), a CSV file, or copy a column in Excel and press Ctrl+V here.</li>
        <li><span className="num text-foreground mr-2">2</span>The Weibull fit updates as soon as there are two strengths.</li>
        <li><span className="num text-foreground mr-2">3</span>Untick a specimen to leave it out (e.g. an edge failure).</li>
      </ol>
      <div className="flex flex-wrap justify-center gap-2">
        <Button variant="outline" onClick={onImport}><FileUp /> Import CSV…</Button>
        <Button variant="outline" onClick={onPaste}><ClipboardPaste /> Paste from Excel…</Button>
        <Button variant="ghost" onClick={onExample}><Database /> Load example</Button>
      </div>
    </div>
  )
}

function WeibullChart({ plot, m }: { plot: PlotData; m: number }) {
  const all = plot.ln_sigma.length
  const step = all > PLOT_LIMIT ? Math.ceil(all / PLOT_LIMIT) : 1
  const pts: { x: number; y: number; sigma: number; P: number; rank: number }[] = []
  for (let i = 0; i < all; i += step) pts.push({ x: plot.ln_sigma[i], y: plot.ln_lnP[i], sigma: plot.sigma_sorted[i], P: plot.P[i], rank: i + 1 })
  if (step > 1 && pts[pts.length - 1].rank !== all) {
    const i = all - 1
    pts.push({ x: plot.ln_sigma[i], y: plot.ln_lnP[i], sigma: plot.sigma_sorted[i], P: plot.P[i], rank: i + 1 })
  }
  const line = [
    { x: plot.x_fit[0], y: plot.y_fit[0] },
    { x: plot.x_fit[plot.x_fit.length - 1], y: plot.y_fit[plot.y_fit.length - 1] },
  ]
  const xs = [...plot.x_fit, ...plot.ln_sigma]
  const ys = [...plot.y_fit, ...plot.ln_lnP]
  const xa = niceAxis(minOf(xs), maxOf(xs))
  const ya = niceAxis(minOf(ys), maxOf(ys))
  return (
    <ChartContainer config={chartConfig} className="aspect-auto h-[min(52vh,440px)] min-h-72 w-full" data-testid="weibull-chart">
      <ComposedChart margin={{ top: 10, right: 16, bottom: 22, left: 8 }}>
        <CartesianGrid strokeDasharray="3 3" />
        <XAxis type="number" dataKey="x" domain={[xa.lo, xa.hi]} ticks={xa.ticks} tickFormatter={(v: number) => v.toFixed(xa.dp)} tickLine={false} allowDuplicatedCategory={false}>
          <AxisLabel value="ln(σ)  [σ in MPa]" position="insideBottom" offset={-14} className="fill-muted-foreground text-xs" />
        </XAxis>
        <YAxis type="number" dataKey="y" domain={[ya.lo, ya.hi]} ticks={ya.ticks} tickFormatter={(v: number) => v.toFixed(ya.dp)} tickLine={false} width={Math.round(48 * sizeFactor())}>
          <AxisLabel value="ln(ln(1/(1−P)))" angle={-90} position="insideLeft" style={{ textAnchor: "middle" }} className="fill-muted-foreground text-xs" />
        </YAxis>
        <ChartTooltip
          cursor={false}
          content={({ active, payload }) => {
            const p = payload?.find((x) => x.payload && "sigma" in x.payload)?.payload as (typeof pts)[number] | undefined
            if (!active || !p) return null
            return (
              <div className="bg-popover text-popover-foreground num grid gap-0.5 border px-2.5 py-1.5 text-xs shadow-md">
                <span className="font-medium">Specimen rank {p.rank}</span>
                <span>σ = {pyFixed(p.sigma, 2)} MPa</span>
                <span>P = {pyFixed(p.P, 4)}</span>
              </div>
            )
          }}
        />
        <Line data={line} dataKey="y" type="linear" stroke="var(--color-fit)" strokeWidth={2} dot={false} activeDot={false} isAnimationActive={false} name={`MLE fit (m = ${pyFixed(m, 2)})`} />
        <Scatter data={pts} dataKey="y" fill="var(--color-pts)" stroke="var(--card)" strokeWidth={1} isAnimationActive={false} name="Specimens" />
      </ComposedChart>
    </ChartContainer>
  )
}

/** Axis range and evenly spaced "round" ticks (steps of 1, 2, 2.5 or 5 × 10^k). */
function niceAxis(lo: number, hi: number) {
  if (!(hi > lo)) { lo -= 0.5; hi += 0.5 }
  const raw = (hi - lo) / 6
  const mag = 10 ** Math.floor(Math.log10(raw))
  const step = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((s) => s >= raw)!
  const a = Math.floor(lo / step) * step
  const b = Math.ceil(hi / step) * step
  const ticks: number[] = []
  for (let v = a; v <= b + step / 2; v += step) ticks.push(Math.round(v / step) * step)
  const dp = Math.max(0, -Math.floor(Math.log10(step) + 1e-9) + (step / mag === 2.5 ? 1 : 0))
  return { lo: a, hi: b, ticks, dp }
}

function ManualDialog({ open, onOpenChange }: { open: boolean; onOpenChange: (v: boolean) => void }) {
  const [s, setS] = useState("")
  const [f, setF] = useState("")
  const ps = parseNumber(s)
  const pf = parseNumber(f)
  const ok = ps.kind === "ok" && pf.kind !== "bad"
  const submit = () => {
    if (!ok || ps.kind !== "ok") return
    addToBatch([{ sigma_MPa: ps.value, force_N: pf.kind === "ok" ? pf.value : 0, method: "Manual entry" }])
    setS("")
    setF("")
    onOpenChange(false)
  }
  return (
    <Dialog open={open} onOpenChange={onOpenChange}>
      <DialogContent className="max-h-[92vh] overflow-y-auto sm:max-w-md">
        <DialogHeader>
          <DialogTitle>Add one specimen</DialogTitle>
          <DialogDescription>Enter a strength already calculated elsewhere.</DialogDescription>
        </DialogHeader>
        <form className="grid gap-3" onSubmit={(e) => { e.preventDefault(); submit() }}>
          <label className="grid gap-1.5 text-sm">
            Strength σ (MPa)
            <Input autoFocus inputMode="decimal" className="num h-9" value={s} onChange={(e) => setS(e.target.value)} aria-invalid={ps.kind === "bad" || undefined} />
          </label>
          <label className="grid gap-1.5 text-sm">
            Failure load F (N) — optional
            <Input inputMode="decimal" className="num h-9" value={f} onChange={(e) => setF(e.target.value)} aria-invalid={pf.kind === "bad" || undefined} />
          </label>
          <DialogFooter>
            <Button type="button" variant="ghost" onClick={() => onOpenChange(false)}>Cancel</Button>
            <Button type="submit" disabled={!ok}>Add</Button>
          </DialogFooter>
        </form>
      </DialogContent>
    </Dialog>
  )
}

function PasteDialog({ open, onOpenChange }: { open: boolean; onOpenChange: (v: boolean) => void }) {
  const [text, setText] = useState("")
  const parsed = useMemo(() => readPasted(text), [text])
  const submit = () => {
    if (!parsed.rows.length) return
    appendRows(parsed.rows)
    toast.success(`Added ${parsed.rows.length} specimens`)
    setText("")
    onOpenChange(false)
  }
  return (
    <Dialog open={open} onOpenChange={onOpenChange}>
      <DialogContent className="max-h-[92vh] overflow-y-auto sm:max-w-lg">
        <DialogHeader>
          <DialogTitle>Paste from Excel</DialogTitle>
          <DialogDescription>
            Copy one or two columns in Excel, Origin or MATLAB and paste here: strength in MPa, then (optionally) failure load in N. With a header row (such as Strength_MPa, Force_N) the columns can be in any order.
          </DialogDescription>
        </DialogHeader>
        <Textarea autoFocus className="num min-h-48 max-h-[45vh] overflow-y-auto [field-sizing:fixed]" placeholder={"965.66\t848.05\n1219.32\t1061.94\n…"} value={text} onChange={(e) => setText(e.target.value)} />
        <p className="text-muted-foreground text-sm" data-testid="paste-summary">
          {text.trim() ? `${parsed.rows.length} specimen${parsed.rows.length === 1 ? "" : "s"} found${parsed.skipped ? `, ${parsed.skipped} line${parsed.skipped === 1 ? "" : "s"} skipped` : ""}.` : "Nothing pasted yet."}
        </p>
        <DialogFooter>
          <Button variant="ghost" onClick={() => onOpenChange(false)}>Cancel</Button>
          <Button disabled={!parsed.rows.length} onClick={submit}>Add {parsed.rows.length || ""} specimens</Button>
        </DialogFooter>
      </DialogContent>
    </Dialog>
  )
}

/** Pasted text: a table with named columns (any order, as copied from this app), or plain columns σ then F. */
export function readPasted(text: string): { rows: Omit<BatchRow, "id">[]; skipped: number } {
  if (!text.trim()) return { rows: [], skipped: 0 }
  try {
    const r = readCsv(text, getState())
    if (r.kind === "measurements" && r.hasHeader) return { rows: r.batch.map(({ id: _id, ...x }) => x), skipped: r.skippedRows }
  } catch {
    /* fall through to plain columns */
  }
  const p = parsePasted(text)
  return { rows: p.rows.map((r) => ({ sigma_MPa: r.sigma, force_N: r.force, method: "Pasted", included: true })), skipped: p.skipped }
}

/** Add rows at the end of the batch. Returns the batch as it was, for Undo. */
export function appendRows(rows: Omit<BatchRow, "id">[]) {
  const before = getState().batch
  setState({ batch: [...before, ...rows.map((r) => ({ ...r, id: newId() }))] })
  return before
}

/** min / max without spreading (safe for very long lists) */
function minOf(a: number[]) {
  let m = Infinity
  for (const v of a) if (v < m) m = v
  return m
}
function maxOf(a: number[]) {
  let m = -Infinity
  for (const v of a) if (v > m) m = v
  return m
}
