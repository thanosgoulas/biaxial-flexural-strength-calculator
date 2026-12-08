// Measurement and setup files, both real CSV tables (open directly in Excel, Origin and MATLAB).
//
// Measurement file: one row per specimen.
//   Specimen,Force_N,Strength_MPa,Method,Used_in_fit,Thickness_mm,Diameter_mm,Poisson_ratio,Support_radius_mm,
//   Piston_radius_mm,Load_ring_diameter_mm,Support_ring_diameter_mm,Geometry_factor
//   Geometry columns are filled for specimens added from the Calculator (empty otherwise), so the app can
//   recalculate σ when F is edited. Numbers are written at full precision; headers are plain ASCII so MATLAB's
//   readtable keeps them as variable names.
//
// Setup file: the test method, units and the inputs of all three methods (not the failure load).
//   Section,Setting,Value,Unit,Key
//
// Reading is tolerant: comma, semicolon or tab separated; comma decimals (with ; or tab); UTF-8 with or without BOM;
// the Results CSV exported by this app and by the earlier Python version; a plain table with a header row;
// or plain numbers (first column σ, second F, as the earlier version imported them).
import { FIELDS, METHOD_NAMES, calculate, type FieldKey, type ForceUnit, type LengthUnit, type MethodId } from "@/lib/engine"
import { PRESETS, newId, type AppState, type BatchRow, type Values } from "@/lib/store"

const METHOD_IDS: MethodId[] = ["p3b", "ror", "b3b"]
export const MAX_ROWS = 100_000
const MAX_TEXT = 50_000_000

// ---------------------------------------------------------------- writing
const GEO: { key: FieldKey; col: string; scale: number }[] = [
  { key: "h", col: "Thickness_mm", scale: 1000 },
  { key: "D", col: "Diameter_mm", scale: 1000 },
  { key: "nu", col: "Poisson_ratio", scale: 1 },
  { key: "r1", col: "Support_radius_mm", scale: 1000 },
  { key: "r2", col: "Piston_radius_mm", scale: 1000 },
  { key: "DL", col: "Load_ring_diameter_mm", scale: 1000 },
  { key: "DS", col: "Support_ring_diameter_mm", scale: 1000 },
  { key: "f", col: "Geometry_factor", scale: 1 },
]
export const MEASUREMENT_HEADER = ["Specimen", "Force_N", "Strength_MPa", "Method", "Used_in_fit", ...GEO.map((g) => g.col)]
export const SETUP_HEADER = ["Section", "Setting", "Value", "Unit", "Key"]

const cell = (v: string | number) => {
  const s = typeof v === "number" ? (Number.isFinite(v) ? fmtNum(v) : "") : v
  return /[",\r\n]/.test(s) || /^\s|\s$/.test(s) ? `"${s.replace(/"/g, '""')}"` : s
}
/** Shortest text that reads back as exactly the same number. */
const fmtNum = (v: number) => String(v)
/** mm values from SI: 0.0012 m × 1000 gives 1.2000000000000002; round off that last-digit noise only. */
const tidy = (v: number) => {
  const r = Number(v.toPrecision(12))
  return Math.abs(r - v) <= Math.abs(v) * 1e-12 ? r : v
}
const line = (cells: (string | number)[]) => cells.map(cell).join(",") + "\r\n"

export function writeMeasurements(batch: BatchRow[], sep = ","): string {
  // sep "\t": for the clipboard (Excel, Origin and MATLAB paste tab-separated text as columns)
  const line = (cells: (string | number)[]) =>
    cells.map((c) => (sep === "," ? cell(c) : typeof c === "number" ? (Number.isFinite(c) ? fmtNum(c) : "") : c.replace(/[\t\r\n]+/g, " "))).join(sep) + "\r\n"
  let out = (sep === "," ? "﻿" : "") + line(MEASUREMENT_HEADER)
  batch.forEach((r, i) => {
    const geo = GEO.map((g) => {
      const v = r.calc?.si[g.key]
      return v === undefined || !FIELDS[r.calc!.method].some((f) => f.key === g.key) ? "" : tidy(v * g.scale)
    })
    out += line([i + 1, r.force_N, r.sigma_MPa, r.method, r.included ? 1 : 0, ...geo])
  })
  return out
}

const SHORT: Record<MethodId, string> = { p3b: "Piston-on-3-balls", ror: "Ring-on-ring", b3b: "Ball-on-3-balls" }

export function writeSetup(s: Pick<AppState, "method" | "fu" | "lu" | "values">, appVersion: string): string {
  let out = "﻿" + line(SETUP_HEADER)
  out += line(["General", "File", "Biaxial Flexural Strength Calculator setup", "", "file"])
  out += line(["General", "App version", appVersion, "", "app_version"])
  out += line(["General", "Test method", METHOD_NAMES[s.method], "", "method"])
  out += line(["General", "Force unit", s.fu, "", "unit_force"])
  out += line(["General", "Length unit", s.lu, "", "unit_length"])
  for (const m of METHOD_IDS) {
    for (const f of FIELDS[m]) {
      if (f.key === "F") continue // the failure load is a measurement, not part of the setup
      out += line([SHORT[m], `${f.label} ${f.symbol.replace(/_/g, "")}`, s.values[m][f.key] ?? "", f.dimensional ? s.lu : "", `${m}.${f.key}`])
    }
  }
  return out
}

// ---------------------------------------------------------------- reading
function sniffDelimiter(text: string): string {
  const head = text.split(/\r\n|\n|\r/).filter((l) => l.trim()).slice(0, 20)
  let best = ",", bestScore = -1
  for (const d of ["\t", ";", ","]) {
    const counts = head.map((l) => splitLine(l, d).length)
    const rows = counts.filter((c) => c > 1).length
    const score = rows * 10 + (counts[0] ?? 0)
    if (score > bestScore) { best = d; bestScore = score }
  }
  return best
}

function splitLine(l: string, d: string) {
  return parseRows(l, d)[0] ?? []
}

/** CSV rows with quotes ("a,b" and "" inside quotes). */
export function parseRows(text: string, d: string): string[][] {
  if (text.charCodeAt(0) === 0xfeff) text = text.slice(1)
  const rows: string[][] = []
  let row: string[] = [], field = "", inQ = false
  for (let i = 0; i < text.length; i++) {
    const c = text[i]
    if (inQ) {
      if (c === '"') {
        if (text[i + 1] === '"') { field += '"'; i++ } else inQ = false
      } else field += c
    } else if (c === '"' && field.trim() === "") { field = ""; inQ = true }
    else if (c === d) { row.push(field); field = "" }
    else if (c === "\r" || c === "\n") {
      if (c === "\r" && text[i + 1] === "\n") i++
      row.push(field); rows.push(row); row = []; field = ""
    } else field += c
  }
  if (field !== "" || row.length) { row.push(field); rows.push(row) }
  return rows
}

/** A number typed by a person: "1.05", "1,05" (when the file isn't comma separated), " 2e3 ", "1 234.5". */
export function readNumber(s: string | undefined, commaDecimal: boolean): number | null {
  if (s === undefined) return null
  // spaces as thousands separators ("1 234.5"); digit groups with "_" as the earlier Python version accepted ("1_000")
  let t = s.trim().replace(/^﻿/, "").replace(/[   ]/g, "").replace(/(\d)_(?=\d)/g, "$1")
  if (!t) return null
  if (commaDecimal && /^[+-]?\d*,\d+([eE][+-]?\d+)?$/.test(t)) t = t.replace(",", ".")
  if (!/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(t)) return null
  const v = Number(t)
  return Number.isFinite(v) ? v : null
}

const norm = (h: string) => h.toLowerCase().replace(/σ/g, "sigma").replace(/ν/g, "nu").replace(/[^a-z0-9]+/g, " ").trim()

type Col = "force" | "strength" | "method" | "used" | FieldKey
function columnOf(h: string): { col: Col; scale: number } | null {
  const n = norm(h)
  if (!n) return null
  if (/^(specimen|#|no|n|index|rank|i)$/.test(n) || /^specimen (no|number|id)$/.test(n)) return null
  if (/load ring|loading ring|inner ring/.test(n)) return { col: "DL", scale: 1e-3 }
  if (/support ring|outer ring/.test(n)) return { col: "DS", scale: 1e-3 }
  if (/support radius|r1\b/.test(n)) return { col: "r1", scale: 1e-3 }
  if (/piston radius|r2\b/.test(n)) return { col: "r2", scale: 1e-3 }
  if (/thickness|^h( mm)?$/.test(n)) return { col: "h", scale: 1e-3 }
  if (/diameter|^d( mm)?$/.test(n)) return { col: "D", scale: 1e-3 }
  if (/poisson|^nu$/.test(n)) return { col: "nu", scale: 1 }
  if (/geometry factor/.test(n)) return { col: "f", scale: 1 }
  if (/strength|sigma|mpa/.test(n)) return { col: "strength", scale: 1 }
  if (/force|load|^f( n| kn)?$|newton/.test(n)) return { col: "force", scale: /\bkn\b/.test(n) ? 1000 : 1 }
  if (/method/.test(n)) return { col: "method", scale: 1 }
  if (/used|include|in fit|fit/.test(n)) return { col: "used", scale: 1 }
  return null
}

function methodId(name: string): MethodId | null {
  const n = name.toLowerCase()
  return n.startsWith("ring") ? "ror" : n.startsWith("piston") ? "p3b" : n.startsWith("ball") ? "b3b" : null
}

const isNo = (s: string | undefined) => s !== undefined && /^\s*(0|no|n|false|excluded|x)\s*$/i.test(s)

export type CsvKind = "measurements" | "setup"

export interface ReadMeasurements {
  kind: "measurements"
  batch: BatchRow[]
  skippedRows: number
  /** written by this app in the current measurement layout (safe to save over) */
  ownFormat: boolean
  /** σ in the file didn't match its geometry for some rows (geometry dropped, σ kept) */
  mismatched: number
  /** the table had a header row naming its columns */
  hasHeader: boolean
}

export interface ReadSetup {
  kind: "setup"
  method: MethodId
  fu: ForceUnit
  lu: LengthUnit
  values: Record<MethodId, Values>
  recognised: number
}

/** Read any CSV / text table: a setup file or measurements (in any of the accepted layouts). */
export function readCsv(text: string, current: Pick<AppState, "method" | "fu" | "lu" | "values">): ReadMeasurements | ReadSetup {
  if (text.length > MAX_TEXT) throw new Error("This file is too large (over 50 MB).")
  if (/^\s*[{[]/.test(text.replace(/^﻿/, ""))) throw new Error("This file holds JSON, not a table. Use a .bfs file for saved work from earlier versions.")
  const d = sniffDelimiter(text)
  const rows = parseRows(text, d)
  const first = rows.findIndex((r) => r.some((c) => c.trim()))
  if (first < 0) throw new Error("The file is empty.")
  const head = rows[first].map(norm)
  if (head.includes("key") && head.includes("setting") && head.includes("value")) return readSetupRows(rows.slice(first), current)
  return readMeasurementRows(rows, d !== ",")
}

function readSetupRows(rows: string[][], current: Pick<AppState, "method" | "fu" | "lu" | "values">): ReadSetup {
  const h = rows[0].map(norm)
  const ki = h.indexOf("key"), vi = h.indexOf("value")
  const values: Record<MethodId, Values> = { ror: { ...current.values.ror }, p3b: { ...current.values.p3b }, b3b: { ...current.values.b3b } }
  let method = current.method, fu = current.fu, lu = current.lu, recognised = 0
  for (const r of rows.slice(1)) {
    const key = (r[ki] ?? "").trim()
    const val = (r[vi] ?? "").trim().slice(0, 40)
    if (key === "method") { const m = methodId(val); if (m) { method = m; recognised++ } }
    else if (key === "unit_force") { if (val === "N" || val === "kN") { fu = val; recognised++ } }
    else if (key === "unit_length") { if (val === "mm" || val === "m") { lu = val; recognised++ } }
    else {
      const [m, f] = key.split(".") as [MethodId, FieldKey]
      if (METHOD_IDS.includes(m) && f !== "F" && FIELDS[m].some((x) => x.key === f)) {
        values[m] = { ...values[m], [f]: val }
        recognised++
      }
    }
  }
  if (!recognised) throw new Error("This doesn't look like a setup file: none of its settings were recognised.")
  return { kind: "setup", method, fu, lu, values, recognised }
}

function readMeasurementRows(rows: string[][], commaDecimal: boolean): ReadMeasurements {
  // find a header row: the first row with a recognised strength column and no numbers in it
  let headerAt = -1
  let cols: ({ col: Col; scale: number } | null)[] = []
  for (let i = 0; i < Math.min(rows.length, 40); i++) {
    const r = rows[i]
    if (!r.some((c) => c.trim()) || r[0].trim().startsWith("#") && r.filter((c) => c.trim()).length === 1) continue
    if (r.some((c) => readNumber(c, commaDecimal) !== null)) break // data started without a header
    const c = r.map(columnOf)
    if (c.some((x) => x?.col === "strength")) { headerAt = i; cols = c; break }
  }
  const ownFormat = headerAt >= 0 && rows[headerAt].map((c) => c.trim().replace(/^﻿/, "")).join(",") === MEASUREMENT_HEADER.join(",")
  const idx = (k: Col) => cols.findIndex((c) => c?.col === k)
  const si = idx("strength"), fi = idx("force"), mi = idx("method"), ui = idx("used")
  const geo = (["h", "D", "nu", "r1", "r2", "DL", "DS", "f"] as FieldKey[]).map((k) => ({ k, i: idx(k), scale: cols[idx(k)]?.scale ?? 1 })).filter((g) => g.i >= 0)
  const fScale = fi >= 0 ? cols[fi]!.scale : 1

  const batch: BatchRow[] = []
  let skippedRows = 0, mismatched = 0, started = false, afterBlank = false
  const body = rows.slice(headerAt + 1)
  for (const r of body) {
    if (!r.some((c) => c.trim())) { afterBlank = started; continue }
    if (r.length === 1 && r[0].trim().startsWith("#")) continue
    let sigma: number | null, force: number | null
    if (headerAt >= 0) {
      sigma = readNumber(r[si], commaDecimal)
      force = fi >= 0 ? readNumber(r[fi], commaDecimal) : null
    } else {
      // no header: as the earlier version imported, first column σ, second F
      sigma = readNumber(r[0], commaDecimal)
      force = readNumber(r[1], commaDecimal)
    }
    if (sigma === null) {
      if (afterBlank && headerAt >= 0) break // a Results CSV: the statistics below the table are not specimens
      if (started) skippedRows++
      continue
    }
    started = true
    afterBlank = false
    if (batch.length >= MAX_ROWS) { skippedRows++; continue }
    const forceN = force === null ? 0 : force * fScale
    const method = mi >= 0 && r[mi]?.trim() ? r[mi].trim().slice(0, 200) : "Imported"
    const row: BatchRow = { id: newId(), force_N: forceN, sigma_MPa: sigma, method, included: !(ui >= 0 && isNo(r[ui])) }
    // geometry: rebuild the Calculator inputs when every value the method needs is present and gives the same σ
    const m = methodId(method)
    if (m && geo.length && force !== null) {
      const vals: Partial<Record<FieldKey, number>> = { F: forceN }
      let ok = true
      for (const f of FIELDS[m]) {
        if (f.key === "F") continue
        const g = geo.find((x) => x.k === f.key)
        const v = g ? readNumber(r[g.i], commaDecimal) : null
        if (v === null) { ok = false; break }
        vals[f.key] = v * (g!.scale)
      }
      if (ok) {
        let same = false
        try {
          const s = calculate(m, vals)
          same = Number.isFinite(s) && Math.abs(s - sigma) <= Math.max(1e-6, Math.abs(sigma) * 1e-6)
        } catch {
          same = false
        }
        if (same) row.calc = { method: m, si: vals }
        else mismatched++
      }
    }
    batch.push(row)
  }
  if (!batch.length) throw new Error("No strength values were found. The file needs a column of strengths in MPa (with a header such as Strength_MPa), or plain numbers in the first column.")
  return { kind: "measurements", batch, skippedRows, ownFormat, mismatched, hasHeader: headerAt >= 0 }
}

/** Default names for Save as. */
export function measurementName(fileName: string | null) {
  if (!fileName) return "biaxial_strength.csv"
  return fileName.replace(/\.[^.]*$/, "") + ".csv"
}
export function setupName(method: MethodId) {
  return `setup_${SHORT[method].toLowerCase().replace(/-/g, "_")}.csv`
}

export { PRESETS }
