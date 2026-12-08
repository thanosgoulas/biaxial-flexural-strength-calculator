// .bfs files: the whole piece of work (test method, units, inputs for all three methods, the specimen batch
// with each specimen's load, strength, geometry and whether it is used in the fit, and the Weibull results).
// The file is JSON. Its top-level "app", "version", "test_method", "unit_force", "unit_length" and "parameters"
// keep the earlier setup-file layout, so a setup-only file opens as before.
import {
  FIELDS, METHOD_NAMES, batchStats, type BatchStats, type FieldKey, type ForceUnit, type LengthUnit, type MethodId,
} from "@/lib/engine"
import { PRESETS, newId, type AppState, type BatchRow, type Values } from "@/lib/store"

export const FILE_FORMAT = 2
const METHOD_IDS: MethodId[] = ["p3b", "ror", "b3b"]
const MAX_ROWS = 100_000

export interface ProjectFile {
  app: "BiaxialStrengthCalculator"
  version: 1
  test_method: string
  unit_force: ForceUnit
  unit_length: LengthUnit
  parameters: Values
  file_format: number
  app_version: string
  saved: string
  inputs: Record<MethodId, Values>
  specimens: {
    force_N: number
    strength_MPa: number
    method: string
    used_in_fit: boolean
    calc?: { method: MethodId; si: Partial<Record<FieldKey, number>> }
  }[]
  weibull: (BatchStats & { note: string }) | null
}

export function makeProject(s: AppState, appVersion: string): ProjectFile {
  const parameters: Values = {}
  for (const f of FIELDS[s.method]) parameters[f.key] = s.values[s.method][f.key] ?? ""
  let weibull: ProjectFile["weibull"] = null
  try {
    const st = batchStats(s.batch.filter((r) => r.included).map((r) => r.sigma_MPa))
    if (Number.isFinite(st.m) && Number.isFinite(st.s0)) weibull = { ...st, note: "For reference; recalculated when the file is opened." }
  } catch {
    weibull = null
  }
  return {
    app: "BiaxialStrengthCalculator",
    version: 1,
    test_method: METHOD_NAMES[s.method],
    unit_force: s.fu,
    unit_length: s.lu,
    parameters,
    file_format: FILE_FORMAT,
    app_version: appVersion,
    saved: new Date().toISOString(),
    inputs: s.values,
    specimens: s.batch.map((r) => ({
      force_N: r.force_N,
      strength_MPa: r.sigma_MPa,
      method: r.method,
      used_in_fit: r.included,
      ...(r.calc ? { calc: r.calc } : {}),
    })),
    weibull,
  }
}

export interface OpenedFile {
  method: MethodId
  fu: ForceUnit
  lu: LengthUnit
  values: Record<MethodId, Values>
  batch: BatchRow[]
  /** a setup-only file (no specimens section): the batch should be kept */
  setupOnly: boolean
  recognised: boolean
  skippedRows: number
  newerFormat: boolean
}

const num = (v: unknown): number | null => (typeof v === "number" && Number.isFinite(v) ? v : typeof v === "string" && v.trim() !== "" && Number.isFinite(Number(v)) ? Number(v) : null)
const str = (v: unknown, max = 200): string | null => (typeof v === "string" || typeof v === "number" ? String(v).slice(0, max) : null)

function methodFrom(name: unknown, fallback: MethodId): MethodId {
  if (typeof name !== "string") return fallback
  // the earlier version matched the method by its name prefix
  return name.startsWith("Ring-on-Ring") ? "ror" : name.startsWith("Piston") ? "p3b" : name.startsWith("Ball") ? "b3b" : fallback
}

function readValues(obj: unknown, method: MethodId): Values {
  const out: Values = {}
  if (!obj || typeof obj !== "object" || Array.isArray(obj)) return out
  const keys = new Set(FIELDS[method].map((f) => f.key))
  for (const [k, v] of Object.entries(obj as Record<string, unknown>)) {
    if (!keys.has(k as FieldKey)) continue
    const sv = str(v, 40)
    if (sv !== null) out[k as FieldKey] = sv
  }
  return out
}

/** Read a .bfs (or older .json setup) file. Throws Error with a plain message if it cannot be used at all. */
export function readProject(text: string, current: { method: MethodId; fu: ForceUnit; lu: LengthUnit }): OpenedFile {
  if (text.length > 50_000_000) throw new Error("This file is too large to be a Biaxial strength file.")
  let d: any
  try {
    d = JSON.parse(text.replace(/^﻿/, ""))
  } catch {
    throw new Error("This file isn't a Biaxial strength file (it isn't readable JSON). It may be damaged.")
  }
  if (!d || typeof d !== "object" || Array.isArray(d)) throw new Error("This file isn't a Biaxial strength file.")
  const recognised = d.app === "BiaxialStrengthCalculator"
  const method = methodFrom(d.test_method, current.method)
  const fu: ForceUnit = d.unit_force === "kN" || d.unit_force === "N" ? d.unit_force : current.fu
  const lu: LengthUnit = d.unit_length === "m" || d.unit_length === "mm" ? d.unit_length : current.lu

  const values: Record<MethodId, Values> = { ror: { ...PRESETS.ror }, p3b: { ...PRESETS.p3b }, b3b: { ...PRESETS.b3b } }
  if (d.inputs && typeof d.inputs === "object") {
    for (const m of METHOD_IDS) values[m] = { ...PRESETS[m], ...readValues(d.inputs[m], m) }
  }
  // the active method's parameters (also the only inputs in a setup-only file)
  values[method] = { ...values[method], ...readValues(d.parameters, method) }

  const setupOnly = !Array.isArray(d.specimens)
  const batch: BatchRow[] = []
  let skippedRows = 0
  if (!setupOnly) {
    for (const r of (d.specimens as unknown[]).slice(0, MAX_ROWS)) {
      if (!r || typeof r !== "object") { skippedRows++; continue }
      const o = r as Record<string, unknown>
      const sigma = num(o.strength_MPa)
      if (sigma === null) { skippedRows++; continue }
      const force = num(o.force_N) ?? 0
      let calc: BatchRow["calc"]
      const c = o.calc as any
      if (c && typeof c === "object" && METHOD_IDS.includes(c.method) && c.si && typeof c.si === "object") {
        const si: Partial<Record<FieldKey, number>> = {}
        let ok = true
        for (const f of FIELDS[c.method as MethodId]) {
          const v = num(c.si[f.key])
          if (v === null) { ok = false; break }
          si[f.key] = v
        }
        if (ok) calc = { method: c.method, si }
      }
      batch.push({ id: newId(), force_N: force, sigma_MPa: sigma, method: str(o.method) ?? "Imported", included: !(o.used_in_fit === false || o.used_in_fit === 0 || (typeof o.used_in_fit === "string" && /^(no|false|0)$/i.test(o.used_in_fit.trim()))), ...(calc ? { calc } : {}) })
    }
    skippedRows += Math.max(0, (d.specimens as unknown[]).length - MAX_ROWS)
  }
  return { method, fu, lu, values, batch, setupOnly, recognised, skippedRows, newerFormat: typeof d.file_format === "number" && d.file_format > FILE_FORMAT }
}

/** A file name for "Save as": the open file's name, or a default. */
export function suggestedName(fileName: string | null) {
  if (!fileName) return "biaxial_strength.bfs"
  return /\.bfs$/i.test(fileName) ? fileName : fileName.replace(/\.[^.]*$/, "") + ".bfs"
}
