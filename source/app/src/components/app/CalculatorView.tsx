import { useMemo, useState } from "react"
import { toast } from "sonner"
import { FlaskConical, Info, Plus, RotateCcw } from "lucide-react"
import { Button } from "@/components/ui/button"
import { InputGroup, InputGroupAddon, InputGroupInput, InputGroupText } from "@/components/ui/input-group"
import { ToggleGroup, ToggleGroupItem } from "@/components/ui/toggle-group"
import { Schematic } from "@/components/app/Schematic"
import { Tex } from "@/components/app/Tex"
import { TEX } from "@/components/app/formulas"
import { friendlyError } from "@/components/app/messages"
import { CalcError, FIELDS, METHOD_NAMES, calculate, pyFixed, pyFixedComma, toSI, type FieldDef, type FieldKey, type MethodId } from "@/lib/engine"
import { parseNumber } from "@/lib/parse"
import { PRESETS, addToBatch, exampleValues, setState, useApp, getState } from "@/lib/store"
import { cn } from "@/lib/utils"

export const METHODS: { id: MethodId; title: string; standard: string }[] = [
  { id: "p3b", title: "Piston-on-3-balls", standard: "ISO 6872" },
  { id: "ror", title: "Ring-on-ring", standard: "ASTM C1499" },
  { id: "b3b", title: "Ball-on-3-balls", standard: "B3B" },
]

const FIXTURE_KEYS: FieldKey[] = ["r1", "r2", "DL", "DS", "f"]
const SPECIMEN_ORDER: FieldKey[] = ["F", "h", "D", "nu"]

export type CalcOutcome =
  | { kind: "incomplete"; missing: FieldDef[] }
  | { kind: "bad"; field: FieldDef; raw: string }
  | { kind: "error"; message: string }
  | { kind: "ok"; sigma: number; forceN: number; hmm: number; si: Partial<Record<FieldKey, number>> }

export function useCalculation(): CalcOutcome {
  const method = useApp((s) => s.method)
  const fu = useApp((s) => s.fu)
  const lu = useApp((s) => s.lu)
  const values = useApp((s) => s.values[s.method])
  return useMemo(() => {
    const nums: Partial<Record<FieldKey, number>> = {}
    const missing: FieldDef[] = []
    for (const f of FIELDS[method]) {
      const p = parseNumber(values[f.key] ?? "")
      if (p.kind === "empty") missing.push(f)
      else if (p.kind === "bad") return { kind: "bad", field: f, raw: values[f.key] ?? "" } as CalcOutcome
      else nums[f.key] = p.value
    }
    if (missing.length) return { kind: "incomplete", missing }
    const si = toSI(nums, fu, lu)
    try {
      const sigma = calculate(method, si)
      return { kind: "ok", sigma, forceN: si.F!, hmm: si.h! * 1000, si }
    } catch (e) {
      if (e instanceof CalcError) return { kind: "error", message: friendlyError(e.message) }
      throw e
    }
  }, [method, fu, lu, values])
}

function FieldBox({ f, unit, help, setHelp }: { f: FieldDef; unit: string | null; help: FieldKey | null; setHelp: (k: FieldKey | null) => void }) {
  const method = useApp((s) => s.method)
  const value = useApp((s) => s.values[s.method][f.key] ?? "")
  const p = parseNumber(value)
  const preset = PRESETS[method][f.key] !== undefined
  const id = `field-${f.key}`
  const sym = f.symbol.includes("_") ? f.symbol.replace(/_(\w+)/, "<sub>$1</sub>") : f.symbol
  return (
    <div className="flex min-w-0 flex-col gap-1.5">
      <div className="flex items-center gap-1">
        <label htmlFor={id} className="truncate text-sm font-medium select-none">
          {f.label} <i className="font-serif" dangerouslySetInnerHTML={{ __html: sym }} />
        </label>
        <button
          type="button"
          tabIndex={-1}
          className={cn("ml-auto inline-flex size-6 shrink-0 items-center justify-center rounded-md", help === f.key ? "text-primary-text" : "text-muted-foreground/70 hover:text-foreground")}
          aria-label={`About ${f.label}`}
          onMouseEnter={() => setHelp(f.key)}
          onClick={() => setHelp(help === f.key ? null : f.key)}
        >
          <Info className="size-3.5" />
        </button>
      </div>
      <span id={`${id}-tip`} className="sr-only">{f.tip}</span>
      <InputGroup className={cn("h-11 rounded-lg", preset && "bg-muted/40")}>
        <InputGroupInput
          id={id}
          inputMode="decimal"
          autoComplete="off"
          spellCheck={false}
          value={value}
          placeholder={f.key === "nu" ? "e.g. 0.28" : f.key === "f" ? "e.g. 1.55" : ""}
          aria-invalid={p.kind === "bad" || undefined}
          aria-describedby={`${id}-tip`}
          className="num text-[0.95rem]"
          onFocus={() => setHelp(f.key)}
          onChange={(e) => {
            const v = e.target.value
            setState((s) => ({ values: { ...s.values, [s.method]: { ...s.values[s.method], [f.key]: v } } }))
          }}
        />
        {unit && (
          <InputGroupAddon align="inline-end">
            <InputGroupText className="num">{unit}</InputGroupText>
          </InputGroupAddon>
        )}
      </InputGroup>
    </div>
  )
}

function Section({ title, children }: { title: string; children: React.ReactNode }) {
  return (
    <div className="flex flex-col gap-3">
      <div className="text-muted-foreground text-xs font-semibold tracking-wider uppercase select-none">{title}</div>
      <div className="grid grid-cols-1 gap-4 sm:grid-cols-2 xl:grid-cols-4">{children}</div>
    </div>
  )
}

export function MethodSwitch() {
  const method = useApp((s) => s.method)
  return (
    <div role="radiogroup" aria-label="Test method" className="bg-muted grid grid-cols-3 gap-1 rounded-xl p-1 select-none">
      {METHODS.map((m) => {
        const active = m.id === method
        return (
          <button
            key={m.id}
            type="button"
            role="radio"
            aria-checked={active}
            aria-label={`${m.title} (${m.standard})`}
            data-method={m.id}
            tabIndex={active ? 0 : -1}
            onClick={() => setState({ method: m.id })}
            onKeyDown={(e) => {
              const i = METHODS.findIndex((x) => x.id === method)
              const step = e.key === "ArrowRight" || e.key === "ArrowDown" ? 1 : e.key === "ArrowLeft" || e.key === "ArrowUp" ? 2 : 0
              if (!step) return
              e.preventDefault()
              const next = METHODS[(i + step) % 3].id
              setState({ method: next })
              requestAnimationFrame(() => document.querySelector<HTMLElement>(`[data-method="${next}"]`)?.focus())
            }}
            className={cn(
              "flex min-h-11 flex-col items-center justify-center rounded-lg px-2 py-1.5 text-center transition-colors outline-none focus-visible:ring-[3px] focus-visible:ring-ring/50",
              active ? "bg-background text-foreground shadow-sm" : "text-foreground/75 hover:text-foreground",
            )}
          >
            <span className="text-sm font-medium leading-tight">{m.title}</span>
            <span className={cn("text-xs", active ? "text-muted-foreground" : "text-foreground/65")}>{m.standard}</span>
          </button>
        )
      })}
    </div>
  )
}

export function CalculatorView({ onGoBatch }: { onGoBatch: () => void }) {
  const method = useApp((s) => s.method)
  const fu = useApp((s) => s.fu)
  const lu = useApp((s) => s.lu)
  const batchCount = useApp((s) => s.batch.length)
  const out = useCalculation()
  const [help, setHelp] = useState<FieldKey | null>(null)
  const fields = FIELDS[method]
  const specimen = SPECIMEN_ORDER.map((k) => fields.find((f) => f.key === k)).filter(Boolean) as FieldDef[]
  const fixture = fields.filter((f) => FIXTURE_KEYS.includes(f.key))
  const helpField = fields.find((f) => f.key === help)
  const unitFor = (f: FieldDef) => (f.key === "F" ? fu : f.dimensional ? lu : null)

  const add = () => {
    if (out.kind !== "ok") return
    addToBatch([{ force_N: out.forceN, sigma_MPa: out.sigma, method: METHOD_NAMES[method], calc: { method, si: out.si } }])
    const n = getState().batch.length
    toast.success(`Specimen added: σ = ${pyFixed(out.sigma, 2)} MPa`, {
      description: `${n} specimen${n === 1 ? "" : "s"} in the batch.`,
      action: { label: "View batch", onClick: onGoBatch },
    })
  }
  const loadExample = () => setState((s) => ({ fu: "N", lu: "mm", values: { ...s.values, [s.method]: exampleValues(s.method) } }))
  const clear = () => setState((s) => ({ values: { ...s.values, [s.method]: { ...PRESETS[s.method] } } }))

  return (
    <>
      {/* ---------- result band ---------- */}
      <section className="bg-background border-b">
        <div className="mx-auto flex w-full max-w-[85.333rem] flex-wrap items-end gap-x-8 gap-y-4 px-5 py-6 sm:px-10">
          <div className="flex min-w-0 flex-col gap-1.5">
            <div className="text-muted-foreground text-sm">Biaxial flexural strength · {METHOD_NAMES[method]}</div>
            <Readout out={out} />
          </div>
          <div className="ml-auto flex items-center gap-2">
            {batchCount > 0 && (
              <Button variant="ghost" size="lg" onClick={onGoBatch}>
                Batch: <span className="num">{batchCount}</span>
              </Button>
            )}
            <Button size="lg" className="h-11 px-5 text-[0.95rem]" disabled={out.kind !== "ok"} onClick={add}>
              <Plus /> Add to batch
            </Button>
          </div>
        </div>
      </section>

      {/* ---------- inputs + side view ---------- */}
      <div className="mx-auto grid w-full max-w-[85.333rem] grid-cols-1 gap-5 px-5 py-6 sm:px-10 lg:grid-cols-[minmax(0,1fr)_360px]">
        <section className="bg-card flex flex-col gap-6 rounded-2xl border p-5 sm:p-7">
          <MethodSwitch />
          <Section title="Specimen">
            {specimen.map((f) => (
              <FieldBox key={f.key} f={f} unit={unitFor(f)} help={help} setHelp={setHelp} />
            ))}
          </Section>
          <Section title={method === "b3b" ? "Geometry" : method === "p3b" ? "Fixture (default jig)" : "Fixture"}>
            {fixture.map((f) => (
              <FieldBox key={f.key} f={f} unit={unitFor(f)} help={help} setHelp={setHelp} />
            ))}
          </Section>
          <p className="text-muted-foreground bg-muted/50 flex min-h-[3.25rem] gap-2 rounded-lg px-3 py-2.5 text-sm" aria-live="polite" data-testid="field-help">
            <Info className="mt-0.5 size-4 shrink-0" />
            {helpField ? (
              <span>
                <span className="text-foreground font-medium">{helpField.label}. </span>
                {helpField.tip}
              </span>
            ) : (
              <span>Click a box to see what the value means.</span>
            )}
          </p>
          <div className="flex flex-wrap items-center gap-x-5 gap-y-3 border-t pt-5">
            <UnitToggle label="Force" value={fu} options={["N", "kN"]} onChange={(v) => setState({ fu: v as "N" | "kN" })} />
            <UnitToggle label="Length" value={lu} options={["mm", "m"]} onChange={(v) => setState({ lu: v as "mm" | "m" })} />
            <div className="ml-auto flex gap-2">
              <Button variant="ghost" onClick={clear}>
                <RotateCcw /> Clear
              </Button>
              <Button variant="outline" onClick={loadExample}>
                <FlaskConical /> Load example
              </Button>
            </div>
          </div>
        </section>

        <aside className="bg-card flex flex-col gap-4 rounded-2xl border p-5">
          <div className="text-muted-foreground text-xs font-semibold tracking-wider uppercase">Side view</div>
          <Schematic method={method} className="mx-auto w-full max-w-[22.667rem]" />
          <details className="group border-t pt-3 text-sm">
            <summary className="text-muted-foreground hover:text-foreground cursor-pointer select-none">Show the equation</summary>
            <div className="mt-2 flex flex-col gap-1 text-[0.85rem]">
              <Tex display tex={TEX[method]} />
              {method === "p3b" && (
                <>
                  <Tex display tex={TEX.p3bX} />
                  <Tex display tex={TEX.p3bY} />
                  <p className="text-muted-foreground">r<sub>3</sub> = D/2</p>
                </>
              )}
            </div>
          </details>
        </aside>
      </div>
    </>
  )
}

function UnitToggle({ label, value, options, onChange }: { label: string; value: string; options: string[]; onChange: (v: string) => void }) {
  return (
    <div className="flex items-center gap-2">
      <span className="text-muted-foreground text-sm">{label}</span>
      <ToggleGroup type="single" variant="outline" size="sm" value={value} onValueChange={(v) => v && onChange(v)} aria-label={`${label} unit`}>
        {options.map((o) => (
          <ToggleGroupItem key={o} value={o} className="min-w-10 px-2.5 data-[state=on]:bg-primary data-[state=on]:text-primary-foreground">
            {o}
          </ToggleGroupItem>
        ))}
      </ToggleGroup>
    </div>
  )
}

function Readout({ out }: { out: CalcOutcome }) {
  if (out.kind === "ok") {
    return (
      <div className="flex flex-col gap-1" data-testid="result">
        <div className="flex flex-wrap items-baseline gap-x-3">
          <span className="num text-[clamp(2.6rem,5.5vw,4rem)] leading-none font-bold tracking-tight" data-testid="result-value">
            {pyFixedComma(out.sigma, 2)}
          </span>
          <span className="text-muted-foreground text-xl">MPa</span>
        </div>
        <div className="num text-muted-foreground text-sm">
          F = {pyFixed(out.forceN, 3)} N · h = {pyFixed(out.hmm, 3)} mm
        </div>
      </div>
    )
  }
  if (out.kind === "incomplete" && out.missing.length >= 3)
    return (
      <div className="flex flex-col gap-2" data-testid="result">
        <ol className="flex flex-wrap gap-x-6 gap-y-1.5 text-[0.95rem]" data-testid="guide">
          <li className="flex items-center gap-2"><Step n={1} />Choose the test method</li>
          <li className="flex items-center gap-2"><Step n={2} />Check units and fixture</li>
          <li className="flex items-center gap-2"><Step n={3} />Type load and specimen size</li>
        </ol>
        <p className="text-muted-foreground text-sm" data-testid="result-message">
          The strength appears here as you type. Still needed: {listNames(out.missing)}. Or use “Load example”.
        </p>
      </div>
    )
  const text =
    out.kind === "incomplete" ? `Enter ${listNames(out.missing)} to see the strength.` : out.kind === "bad" ? `“${out.raw}” in ${out.field.label} is not a number.` : out.message
  return (
    <div className="flex flex-col gap-1.5" data-testid="result">
      <span className="num text-muted-foreground/40 text-[clamp(2.6rem,5.5vw,4rem)] leading-none font-bold">—</span>
      <p className={cn("text-sm", out.kind === "incomplete" ? "text-muted-foreground" : "text-destructive")} role={out.kind === "incomplete" ? undefined : "alert"} data-testid="result-message">
        {text}
      </p>
    </div>
  )
}

function Step({ n }: { n: number }) {
  return <span className="num bg-primary text-primary-foreground flex size-6 shrink-0 items-center justify-center rounded-full text-xs font-semibold">{n}</span>
}

function listNames(f: FieldDef[]) {
  const names = f.map((x) => (x.key === "nu" ? x.label : x.label.toLowerCase()))
  if (names.length === 1) return names[0]
  return names.slice(0, -1).join(", ") + " and " + names.at(-1)
}
