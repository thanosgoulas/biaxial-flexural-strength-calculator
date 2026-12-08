import { useEffect, useState } from "react"
import { toast } from "sonner"
import { Check, Moon, Palette, Sun } from "lucide-react"
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs"
import { Button } from "@/components/ui/button"
import { Popover, PopoverContent, PopoverTrigger } from "@/components/ui/popover"
import { Switch } from "@/components/ui/switch"
import { ToggleGroup, ToggleGroupItem } from "@/components/ui/toggle-group"
import { TooltipProvider } from "@/components/ui/tooltip"
import { Toaster } from "@/components/ui/sonner"
import { Badge } from "@/components/reui/badge"
import { CalculatorView } from "@/components/app/CalculatorView"
import { FileButtons, FileStatus, RecoveryDialog, UnsavedDialog } from "@/components/app/FileControls"
import { installCloseHandler, installRecovery, installShortcuts, installTitle, openFile, readRecovery } from "@/lib/fileops"
import { BatchView } from "@/components/app/BatchView"
import { FormulasView } from "@/components/app/FormulasView"
import { AboutView } from "@/components/app/AboutView"
import { ACCENTS, TEXT_SIZES, setSettings, useSettings, type TextSize } from "@/lib/settings"
import { getState, useApp } from "@/lib/store"
import { native } from "@/lib/files"
import { cn } from "@/lib/utils"

type Tab = "calc" | "batch" | "formulas" | "about"

function Logo() {
  // App icon: a molar pressed by the piston, standing on the specimen disc and support balls
  return (
    <svg viewBox="0 0 128 128" className="size-8 shrink-0" aria-hidden>
      <rect width="128" height="128" rx="28" fill="var(--primary)" />
      <g transform="translate(14,22) scale(.78)">
        <path
          d="M64 30 C52 18 30 20 26 40 C22 58 30 72 34 84 C38 98 36 112 44 116 C52 120 54 100 58 92 C60 88 68 88 70 92 C74 100 76 120 84 116 C92 112 90 98 94 84 C98 72 106 58 102 40 C98 20 76 18 64 30 Z"
          fill="var(--primary-foreground)"
        />
      </g>
      <path d="M57 6 H71 V30 A7 7 0 0 1 57 30 Z" fill="var(--primary-foreground)" stroke="var(--primary)" strokeWidth="3" />
      <rect x="18" y="104" width="92" height="7" rx="2" fill="var(--primary-foreground)" fillOpacity=".9" />
      <circle cx="40" cy="116" r="5" fill="var(--primary-foreground)" fillOpacity=".7" />
      <circle cx="88" cy="116" r="5" fill="var(--primary-foreground)" fillOpacity=".7" />
    </svg>
  )
}

function AppearanceMenu() {
  const s = useSettings()
  return (
    <Popover>
      <PopoverTrigger asChild>
        <Button variant="ghost" size="icon" aria-label="Appearance" title="Appearance">
          <Palette />
        </Button>
      </PopoverTrigger>
      <PopoverContent align="end" className="w-72" aria-label="Appearance">
        <div className="flex flex-col gap-4">
          <label className="flex items-center justify-between gap-2 text-sm">
            <span className="flex items-center gap-2">{s.dark ? <Moon className="size-4" /> : <Sun className="size-4" />} Dark mode</span>
            <Switch checked={s.dark} onCheckedChange={(v) => setSettings({ dark: v })} aria-label="Dark mode" />
          </label>
          <div className="flex flex-col gap-2">
            <span className="text-muted-foreground text-xs">Colour theme</span>
            <div className="grid grid-cols-6 gap-1.5" role="radiogroup" aria-label="Colour theme">
              {ACCENTS.map((a) => (
                <button
                  key={a.id}
                  type="button"
                  role="radio"
                  aria-checked={s.accent === a.id}
                  aria-label={a.name}
                  title={a.name}
                  onClick={() => setSettings({ accent: a.id })}
                  className={cn("relative flex aspect-square items-center justify-center rounded-full outline-none ring-1 ring-foreground/20 ring-inset focus-visible:ring-[3px] focus-visible:ring-ring/50", s.accent === a.id && "outline-2 outline-offset-2 outline-foreground")}
                  style={{ background: a.swatch }}
                >
                  {s.accent === a.id && <Check className="size-4 text-white mix-blend-difference" />}
                </button>
              ))}
            </div>
            <span className="text-xs">{ACCENTS.find((a) => a.id === s.accent)?.name}</span>
          </div>
          <div className="flex flex-col gap-2">
            <span className="text-muted-foreground text-xs">Text size</span>
            <ToggleGroup type="single" variant="outline" size="sm" value={s.size} onValueChange={(v) => v && setSettings({ size: v as TextSize })} className="grid w-full grid-cols-2 gap-1" spacing={1}>
              {TEXT_SIZES.map((t) => (
                <ToggleGroupItem key={t.id} value={t.id} className="flex-1 px-1 data-[state=on]:bg-primary data-[state=on]:text-primary-foreground">
                  {t.name}
                </ToggleGroupItem>
              ))}
            </ToggleGroup>
          </div>
        </div>
      </PopoverContent>
    </Popover>
  )
}

export default function App() {
  const [tab, setTab] = useState<Tab>("calc")
  const batchCount = useApp((s) => s.batch.length)
  const [recovery, setRecovery] = useState<Awaited<ReturnType<typeof readRecovery>>>(null)

  // Windows app: ask before closing with unsaved work; window title; crash recovery; shortcuts
  useEffect(() => {
    installCloseHandler()
    installTitle()
    installShortcuts()
    void readRecovery().then((r) => {
      setRecovery(r)
      installRecovery()
    })
  }, [])

  // Windows app: the file helper never connected — say so once, and keep the message up
  useEffect(() => {
    const h = () =>
      toast.error("Saving and opening files isn't working", {
        description: "The app's file helper did not start. Close and reopen the app.",
        duration: Infinity,
      })
    window.addEventListener("biaxial-native-failed", h)
    return () => window.removeEventListener("biaxial-native-failed", h)
  }, [])

  // Browser tab: warn before leaving with unsaved work
  useEffect(() => {
    if (native) return
    const h = (e: BeforeUnloadEvent) => {
      const s = getState()
      if (s.dirty && (s.batch.length || s.fileName)) e.preventDefault()
    }
    window.addEventListener("beforeunload", h)
    return () => window.removeEventListener("beforeunload", h)
  }, [])

  // Drag a measurement or setup file (.csv, or a .bfs from an earlier 1.0 build) onto the window
  useEffect(() => {
    const over = (e: DragEvent) => {
      e.preventDefault()
      if (e.dataTransfer) e.dataTransfer.dropEffect = "copy"
    }
    const drop = async (e: DragEvent) => {
      e.preventDefault()
      const f = e.dataTransfer?.files?.[0]
      if (!f) return
      let text: string
      try {
        text = await f.text()
      } catch {
        toast.error(`Couldn't read ${f.name}`)
        return
      }
      if (/\.(bfs|json|csv|tsv|txt)$/i.test(f.name)) {
        const r = await openFile({ name: f.name, text })
        if (r) setTab(r === "setup" ? "calc" : "batch")
      } else {
        toast.error("That file type isn't supported", { description: "Drop a measurement or setup file (.csv)." })
      }
    }
    window.addEventListener("dragover", over)
    window.addEventListener("drop", drop)
    return () => {
      window.removeEventListener("dragover", over)
      window.removeEventListener("drop", drop)
    }
  }, [])

  return (
    <TooltipProvider delayDuration={250}>
      <Tabs value={tab} onValueChange={(v) => setTab(v as Tab)} className="app-root flex min-h-svh flex-col gap-0">
        <header className="bg-background sticky top-0 z-30 border-b select-none">
          <div className="mx-auto flex min-h-16 w-full max-w-[85.333rem] flex-wrap items-center gap-x-4 gap-y-2 px-5 lg:gap-x-6 py-2 sm:px-10">
            <div className="flex min-w-0 items-center gap-2.5">
              <Logo />
              <div className="flex min-w-0 flex-col leading-tight">
                <span className="text-[1.05rem] font-semibold tracking-tight">Biaxial Flexural Strength</span>
                <FileStatus />
              </div>
            </div>
            <TabsList className="h-auto gap-1 bg-transparent p-0">
              {[
                ["calc", "Calculator"],
                ["batch", "Batch & Weibull"],
                ["formulas", "Formulas & references"],
                ["about", "About"],
              ].map(([v, label]) => (
                <TabsTrigger
                  key={v}
                  value={v}
                  className="group text-muted-foreground hover:text-foreground hover:bg-muted data-[state=active]:bg-primary data-[state=active]:text-primary-foreground data-[state=active]:hover:bg-primary data-[state=active]:hover:text-primary-foreground dark:data-[state=active]:bg-primary dark:data-[state=active]:text-primary-foreground h-9 flex-none rounded-lg border-0 px-3.5 text-sm font-medium data-[state=active]:font-semibold data-[state=active]:shadow-sm dark:data-[state=active]:border-transparent"
                >
                  {v === "formulas" ? (
                    <span>
                      Formulas<span className="hidden xl:inline">&nbsp;&amp; references</span>
                    </span>
                  ) : (
                    label
                  )}
                  {v === "batch" && batchCount > 0 && <Badge variant="outline" size="sm" className="num text-foreground group-data-[state=active]:border-primary-foreground/50 group-data-[state=active]:text-primary-foreground">{batchCount}</Badge>}
                </TabsTrigger>
              ))}
            </TabsList>
            <div className="ml-auto flex items-center gap-2">
              <FileButtons />
              <AppearanceMenu />
            </div>
          </div>
        </header>
        <main className="bg-canvas flex-1">
          <TabsContent value="calc" className="text-sm">
            <CalculatorView onGoBatch={() => setTab("batch")} />
          </TabsContent>
          <TabsContent value="batch" className="text-sm">
            <BatchView />
          </TabsContent>
          <TabsContent value="formulas" className="text-sm">
            <FormulasView />
          </TabsContent>
          <TabsContent value="about" className="text-sm">
            <AboutView />
          </TabsContent>
        </main>
      </Tabs>
      <Toaster position="bottom-right" />
      <UnsavedDialog />
      <RecoveryDialog recovery={recovery} onDone={() => setRecovery(null)} onRestored={() => setTab(getState().batch.length ? "batch" : "calc")} />
    </TooltipProvider>
  )
}
