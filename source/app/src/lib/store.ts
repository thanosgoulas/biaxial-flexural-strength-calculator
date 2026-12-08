// App state: the single-specimen inputs, the specimen batch, and the open file.
import { useSyncExternalStore } from "react"
import { FIELDS, type FieldKey, type ForceUnit, type LengthUnit, type MethodId } from "@/lib/engine"

/** For specimens added from the Calculator: the method and inputs (SI units), so editing F recalculates σ. */
export interface RowCalc {
  method: MethodId
  si: Partial<Record<FieldKey, number>>
}

export type Values = Partial<Record<FieldKey, string>>

export interface BatchRow {
  id: string
  force_N: number
  sigma_MPa: number
  method: string
  included: boolean
  calc?: RowCalc
}

export interface AppState {
  method: MethodId
  fu: ForceUnit
  lu: LengthUnit
  values: Record<MethodId, Values>
  batch: BatchRow[]
  /** the open file (Windows app: full path; browser: name only) */
  filePath: string | null
  fileName: string | null
  /** the specimens changed since the last save or open */
  dirty: boolean
  /** the open file is a measurement file in this app's layout, so Save may write over it */
  canOverwrite: boolean
}

/** Fixture presets that are filled in from the start. */
export const PRESETS: Record<MethodId, Values> = {
  ror: {},
  p3b: { r1: "6.2", r2: "0.8" },
  b3b: {},
}

/** Typical example values, used by "Load example". */
export function exampleValues(method: MethodId): Values {
  const v: Values = {}
  for (const f of FIELDS[method]) v[f.key] = f.default
  return v
}

export function blankState(): AppState {
  return {
    method: "p3b", // opens on piston-on-three-balls
    fu: "N",
    lu: "mm",
    values: { ror: { ...PRESETS.ror }, p3b: { ...PRESETS.p3b }, b3b: { ...PRESETS.b3b } },
    batch: [],
    filePath: null,
    fileName: null,
    dirty: false,
    canOverwrite: false,
  }
}

let state: AppState = blankState()
const listeners = new Set<() => void>()
// Only the specimens are "the file": the Calculator inputs are kept in a separate setup file when wanted.
const CONTENT_KEYS: (keyof AppState)[] = ["batch"]

export function getState() {
  return state
}

/**
 * Change the state. Any change to the specimens marks the work as unsaved,
 * unless the patch sets `dirty` itself (open / save / new).
 */
export function setState(patch: Partial<AppState> | ((s: AppState) => Partial<AppState>)) {
  const p = typeof patch === "function" ? patch(state) : patch
  const touchesContent = CONTENT_KEYS.some((k) => k in p && (p as any)[k] !== (state as any)[k])
  state = { ...state, ...p }
  if (touchesContent && !("dirty" in p)) state.dirty = true
  listeners.forEach((l) => l())
}

export function useApp<T>(sel: (s: AppState) => T): T {
  return useSyncExternalStore(
    (l) => {
      listeners.add(l)
      return () => listeners.delete(l)
    },
    () => sel(state),
  )
}

export function subscribe(l: () => void) {
  listeners.add(l)
  return () => listeners.delete(l)
}

let nextId = 1
export const newId = () => `s${nextId++}`

export function addToBatch(rows: Omit<BatchRow, "id" | "included">[]) {
  setState((s) => ({ batch: [...s.batch, ...rows.map((r) => ({ ...r, id: newId(), included: true }))] }))
}
