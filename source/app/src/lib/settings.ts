import { useSyncExternalStore } from "react"
import { load, save, KEYS } from "@/lib/storage"

export type Accent = "blue" | "teal" | "indigo" | "emerald" | "rose" | "graphite"
export type TextSize = "small" | "normal" | "large" | "xlarge"

export interface Settings {
  dark: boolean
  accent: Accent
  size: TextSize
}

export const ACCENTS: { id: Accent; name: string; swatch: string }[] = [
  { id: "blue", name: "Blue", swatch: "oklch(0.488 0.243 264.376)" },
  { id: "teal", name: "Teal", swatch: "oklch(0.6 0.118 184.704)" },
  { id: "indigo", name: "Indigo", swatch: "oklch(0.511 0.262 276.966)" },
  { id: "emerald", name: "Emerald", swatch: "oklch(0.596 0.145 163.225)" },
  { id: "rose", name: "Rose", swatch: "oklch(0.586 0.253 17.585)" },
  { id: "graphite", name: "Graphite", swatch: "oklch(0.21 0.006 285.885)" },
]

export const TEXT_SIZES: { id: TextSize; name: string }[] = [
  { id: "small", name: "Small" },
  { id: "normal", name: "Normal" },
  { id: "large", name: "Large" },
  { id: "xlarge", name: "Extra large" },
]

const prefersDark = () => {
  try {
    return window.matchMedia("(prefers-color-scheme: dark)").matches
  } catch {
    return false
  }
}

const stored = load<Partial<Settings>>(KEYS.settings, {})
let state: Settings = {
  dark: typeof stored.dark === "boolean" ? stored.dark : prefersDark(),
  accent: ACCENTS.some((a) => a.id === stored.accent) ? (stored.accent as Accent) : "blue",
  size: TEXT_SIZES.some((s) => s.id === stored.size) ? (stored.size as TextSize) : "normal",
}
const listeners = new Set<() => void>()

function apply() {
  const el = document.documentElement
  el.classList.toggle("dark", state.dark)
  el.style.colorScheme = state.dark ? "dark" : "light"
  if (state.accent === "graphite") el.removeAttribute("data-accent")
  else el.setAttribute("data-accent", state.accent)
  el.setAttribute("data-size", state.size)
  applyBreakpoints()
}

/** Text size as a factor of the normal size (15 px). Layout widths and table columns are multiplied by it. */
export const SIZE_PX: Record<TextSize, number> = { small: 13.5, normal: 15, large: 17, xlarge: 19 }
export const sizeFactor = (s: TextSize = state.size) => SIZE_PX[s] / 15
const BREAKPOINTS: [string, number][] = [["sm", 640], ["md", 768], ["lg", 1024], ["xl", 1280], ["2xl", 1536]]

/** Which layout breakpoints apply: a window counts as narrower when the text is larger (so large text never gets squeezed). */
function applyBreakpoints() {
  const f = sizeFactor()
  const w = window.innerWidth
  const on = BREAKPOINTS.filter(([, px]) => w >= px * f).map(([n]) => n).join(" ")
  const el = document.documentElement
  if (el.getAttribute("data-bp") !== on) el.setAttribute("data-bp", on)
}
if (typeof document !== "undefined") {
  apply()
  window.addEventListener("resize", applyBreakpoints)
}

export function setSettings(patch: Partial<Settings>, persist = true) {
  state = { ...state, ...patch }
  if (persist) {
    save(KEYS.settings, state)
    const n = (window as any).biaxialNative
    if (n?.storageSet) void n.storageSet("settings", JSON.stringify(state))
  }
  apply()
  listeners.forEach((l) => l())
}

/** Windows app: read the settings kept by the app (waits at most `ms`). */
export async function loadNativeSettings(ms = 800) {
  const n = (window as any).biaxialNative
  if (!n?.storageGet) return
  const raw = await Promise.race([n.storageGet("settings"), new Promise((r) => setTimeout(() => r(null), ms))])
  if (typeof raw !== "string" || !raw) return
  try {
    const d = JSON.parse(raw)
    const patch: Partial<Settings> = {}
    if (typeof d.dark === "boolean") patch.dark = d.dark
    if (ACCENTS.some((a) => a.id === d.accent)) patch.accent = d.accent
    if (TEXT_SIZES.some((t) => t.id === d.size)) patch.size = d.size
    setSettings(patch, false)
  } catch {
    /* ignore damaged settings */
  }
}

export function useSettings(): Settings {
  return useSyncExternalStore(
    (l) => {
      listeners.add(l)
      return () => listeners.delete(l)
    },
    () => state,
  )
}
