/**
 * Calculation engine — line-by-line port of BiaxialFlexuralStrengthCalculator.py the Python version
 * (classes StrengthCalculator and WeibullAnalysis, and the unit handling in
 * BiaxialApp._get_inputs_SI / _calculate / _run_weibull / exports).
 *
 * The formulas, constants, validation rules and error messages are unchanged.
 * NumPy's pairwise summation and linspace are reproduced so that the Weibull
 * results agree with the Python version to the last digit shown.
 *
 * Copyright (c) 2026 Dr Thanos Goulas. MIT License.
 */

export class CalcError extends Error {}

// ------------------------------------------------------------
// NumPy-compatible helpers
// ------------------------------------------------------------

/** numpy.add.reduce for a contiguous float64 array (pairwise summation). */
export function npSum(a: ArrayLike<number>, start = 0, n = a.length - start): number {
  if (n < 8) {
    let res = -0.0 // numpy starts from -0.0 for n < 8
    for (let i = 0; i < n; i++) res += a[start + i]
    return n === 0 ? 0 : res
  } else if (n <= 128) {
    const r = new Array<number>(8)
    for (let k = 0; k < 8; k++) r[k] = a[start + k]
    let i = 8
    for (; i < n - (n % 8); i += 8) {
      for (let k = 0; k < 8; k++) r[k] += a[start + i + k]
    }
    let res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]))
    for (; i < n; i++) res += a[start + i]
    return res
  } else {
    let n2 = Math.floor(n / 2)
    n2 -= n2 % 8
    return npSum(a, start, n2) + npSum(a, start + n2, n - n2)
  }
}

export function npMean(a: number[]): number {
  return npSum(a) / a.length
}

/** numpy.std with ddof=1 */
export function npStdDdof1(a: number[]): number {
  const n = a.length
  const mean = npSum(a) / n
  const d = a.map((v) => {
    const x = v - mean
    return x * x
  })
  return Math.sqrt(npSum(d) / (n - 1))
}

/** numpy.linspace(start, stop, num) (endpoint=True) */
export function npLinspace(start: number, stop: number, num: number): number[] {
  const div = num - 1
  const delta = stop - start
  const out: number[] = []
  const step = delta / div
  for (let i = 0; i < num; i++) {
    out.push(step === 0 ? (i / div) * delta + start : i * step + start)
  }
  if (num > 1) out[num - 1] = stop
  return out
}

/** Python-style fixed formatting: f"{x:.{d}f}" (round-half-even on the exact binary value). */
export function pyFixed(x: number, d: number): string {
  if (Number.isNaN(x)) return 'nan'
  if (x === Infinity) return 'inf'
  if (x === -Infinity) return '-inf'
  const neg = x < 0 || Object.is(x, -0)
  const ax = Math.abs(x)
  let s: string
  if (ax >= 1e21) {
    s = bigFixed(ax, d)
  } else {
    s = ax.toFixed(d)
    // toFixed breaks exact ties upwards; Python breaks them to even.
    const exact = ax.toFixed(Math.min(100, d + 60))
    const tail = exact.slice(exact.indexOf('.') + 1 + d)
    if (/^50*$/.test(tail)) {
      const lastDigit = s.replace('.', '').slice(-1)
      if (Number(lastDigit) % 2 === 1) {
        // rounded up to an odd digit: Python would have rounded down
        s = truncFixed(exact, d)
      }
    }
  }
  return (neg ? '-' : '') + s
}

function truncFixed(exact: string, d: number): string {
  const dot = exact.indexOf('.')
  return d === 0 ? exact.slice(0, dot) : exact.slice(0, dot + 1 + d)
}

function bigFixed(ax: number, d: number): string {
  // integers above 1e21 are exact in binary; print them without exponent
  const int = BigInt(Math.round(ax)).toString()
  return d === 0 ? int : int + '.' + '0'.repeat(d)
}

/** Python f"{x:,.{d}f}" */
export function pyFixedComma(x: number, d: number): string {
  const s = pyFixed(x, d)
  if (!/^-?\d/.test(s)) return s
  const neg = s.startsWith('-')
  const body = neg ? s.slice(1) : s
  const [i, f] = body.split('.')
  const grouped = i.replace(/\B(?=(\d{3})+(?!\d))/g, ',')
  return (neg ? '-' : '') + grouped + (f !== undefined ? '.' + f : '')
}

/** Python float division raises ZeroDivisionError for a zero divisor. */
function div(a: number, b: number): number {
  if (b === 0) throw new CalcError('float division by zero')
  return a / b
}

/** Python math.log raises ValueError for zero or negative arguments. */
function pylog(x: number): number {
  if (x <= 0) throw new CalcError('math domain error')
  return Math.log(x)
}

/** Python's x ** 2 for floats raises OverflowError when the result overflows. */
function sq(x: number): number {
  const r = x ** 2
  if (!Number.isFinite(r) && Number.isFinite(x)) throw new CalcError('(34, \'Numerical result out of range\')')
  return r
}

// ------------------------------------------------------------
// StrengthCalculator
// ------------------------------------------------------------
export const StrengthCalculator = {
  /**
   * ASTM C1499 ring-on-ring or piston-on-ring.
   * sigma = (3F / 2 pi h^2) * [(1-nu)(D_S^2 - D_L^2)/(2 D^2) + (1+nu) ln(D_S/D_L)]
   * Inputs in SI: F [N], lengths [m]. Returns Pa.
   */
  ring_on_ring(F: number, h: number, nu: number, D_S: number, D_L: number, D: number): number {
    if (h <= 0 || D <= 0 || D_L <= 0 || D_S <= 0) throw new CalcError('All dimensions must be positive.')
    if (D_L >= D_S) throw new CalcError('Load ring diameter D_L must be smaller than support ring diameter D_S.')
    if (D_S > D) throw new CalcError('Support ring diameter D_S cannot exceed specimen diameter D.')
    const term1 = div((1 - nu) * (sq(D_S) - sq(D_L)), 2 * sq(D))
    const term2 = (1 + nu) * pylog(div(D_S, D_L))
    const sigma = div(3 * F, 2 * Math.PI * sq(h)) * (term1 + term2)
    return sigma
  },

  /**
   * ISO 6872 piston-on-three-balls (Wachtman / dental ceramic standard).
   * sigma = -0.2387 * F * (X - Y) / h^2
   *   X = (1 + nu) ln((r2/r3)^2) + (1 - nu) (r2^2 - r3^2) / (2 r1^2)
   *   Y = (1 + nu) [1 + ln((r1/r3)^2)] + (1 - nu) (r1^2 - r3^2) / r3^2
   * Inputs in SI: F [N], lengths [m]. Returns Pa.
   */
  piston_on_three_balls(F: number, h: number, nu: number, r_support: number, r_load: number, r_specimen: number): number {
    if (h <= 0 || r_support <= 0 || r_load <= 0 || r_specimen <= 0) throw new CalcError('All dimensions must be positive.')
    if (r_support >= r_specimen) throw new CalcError('Support radius r1 must be smaller than specimen radius r3.')
    const r1 = r_support, r2 = r_load, r3 = r_specimen
    const X = (1 + nu) * pylog(sq(div(r2, r3))) + div((1 - nu) * (sq(r2) - sq(r3)), 2 * sq(r1))
    const Y = (1 + nu) * (1 + pylog(sq(div(r1, r3)))) + div((1 - nu) * (sq(r1) - sq(r3)), sq(r3))
    const sigma = div(-0.2387 * F * (X - Y), sq(h))
    return sigma
  },

  /**
   * B3B test (Börger, Supancic, Danzer). sigma = f * F / h^2
   * Inputs: F [N], h [m], f [-]. Returns Pa.
   */
  ball_on_three_balls(F: number, h: number, f_factor: number): number {
    if (h <= 0) throw new CalcError('Thickness must be positive.')
    if (f_factor <= 0) throw new CalcError('f-factor must be positive.')
    return div(f_factor * F, sq(h))
  },
}

// ------------------------------------------------------------
// WeibullAnalysis
// ------------------------------------------------------------
export interface WeibullFit {
  m: number
  sigma_0: number
  n: number
}

export const WeibullAnalysis = {
  /** MLE of Weibull modulus m and characteristic strength sigma_0. Returns {m, sigma_0, n}. */
  fit(strengths: number[]): WeibullFit {
    const x = strengths.filter((s) => s > 0)
    const n = x.length
    if (n < 2) throw new CalcError('Need at least 2 valid strength values.')

    // Newton-Raphson on the MLE equation for m
    const lnx = x.map((v) => Math.log(v))
    const lnxMean = npSum(lnx) / n
    let m = 1.0 // initial guess
    for (let it = 0; it < 200; it++) {
      const xm = x.map((v) => v ** m)
      const S = npSum(xm)
      const S1 = npSum(xm.map((v, i) => v * lnx[i]))
      const S2 = npSum(xm.map((v, i) => v * lnx[i] * lnx[i]))
      const f = S1 / S - lnxMean - 1.0 / m
      const fprime = (S2 * S - S1 * S1) / (S * S) + 1.0 / (m * m)
      const step = f / fprime
      let m_new = m - step
      if (m_new <= 0) m_new = m / 2
      if (Math.abs(m_new - m) < 1e-9) {
        m = m_new
        break
      }
      m = m_new
    }
    const sigma_0 = (npSum(x.map((v) => v ** m)) / n) ** (1.0 / m)
    return { m, sigma_0, n }
  },

  /** Median rank probability of failure: P_i = (i - 0.5) / n. */
  probability_of_failure(strengths: number[]): { x: number[]; P: number[] } {
    const x = [...strengths].sort((a, b) => a - b)
    const n = x.length
    const P = x.map((_, i) => (i + 1 - 0.5) / n)
    return { x, P }
  },
}

// ------------------------------------------------------------
// Test methods, fields and defaults (BiaxialApp._refresh_inputs)
// ------------------------------------------------------------
export type MethodId = 'ror' | 'p3b' | 'b3b'
export type FieldKey = 'F' | 'h' | 'nu' | 'DL' | 'DS' | 'D' | 'r1' | 'r2' | 'f'

export const METHOD_NAMES: Record<MethodId, string> = {
  ror: 'Ring-on-Ring (ASTM C1499)',
  p3b: 'Piston-on-three-balls (ISO 6872)',
  b3b: 'Ball-on-three-balls (B3B)',
}

export interface FieldDef {
  key: FieldKey
  label: string
  symbol: string
  default: string
  tip: string
  dimensional: boolean
}

export const FIELDS: Record<MethodId, FieldDef[]> = {
  ror: [
    { key: 'F', label: 'Failure load', symbol: 'F', default: '1500', tip: 'Maximum recorded force at failure.', dimensional: true },
    { key: 'h', label: 'Specimen thickness', symbol: 'h', default: '1.5', tip: 'Disc thickness in the loaded region.', dimensional: true },
    { key: 'nu', label: "Poisson's ratio", symbol: 'ν', default: '0.27', tip: "Poisson's ratio of the ceramic. Typical values: 3YSZ/4YSZ 0.28, alumina 0.21, lithium disilicate 0.24, ATZ 0.29, ZTA 0.25.", dimensional: false },
    { key: 'DL', label: 'Load ring diameter', symbol: 'D_L', default: '10.0', tip: 'Diameter of the inner (loading) ring.', dimensional: true },
    { key: 'DS', label: 'Support ring diameter', symbol: 'D_S', default: '20.0', tip: 'Diameter of the outer (support) ring.', dimensional: true },
    { key: 'D', label: 'Specimen diameter', symbol: 'D', default: '25.0', tip: 'Disc diameter. Must be ≥ support ring diameter.', dimensional: true },
  ],
  p3b: [
    { key: 'F', label: 'Failure load', symbol: 'F', default: '200', tip: 'Maximum recorded force at failure.', dimensional: true },
    { key: 'h', label: 'Specimen thickness', symbol: 'h', default: '1.2', tip: 'Disc thickness.', dimensional: true },
    { key: 'nu', label: "Poisson's ratio", symbol: 'ν', default: '0.28', tip: "Poisson's ratio of the material. Typical values: 3YSZ/4YSZ 0.28, alumina 0.21, lithium disilicate 0.24, ATZ 0.29, ZTA 0.25.", dimensional: false },
    { key: 'r1', label: 'Support radius', symbol: 'r_1', default: '6.2', tip: 'Radius of the circle through the centres of the three support balls. Default value 6.2 mm. Modify if a different fixture is used.', dimensional: true },
    { key: 'r2', label: 'Piston radius', symbol: 'r_2', default: '0.8', tip: 'Contact radius of the piston tip on the disc surface. Default value 0.8 mm (piston diameter 1.6 mm). Modify if a different fixture is used.', dimensional: true },
    { key: 'D', label: 'Specimen diameter', symbol: 'D', default: '13.0', tip: 'Disc diameter. Converted to specimen radius (r3 = D/2) internally.', dimensional: true },
  ],
  b3b: [
    { key: 'F', label: 'Failure load', symbol: 'F', default: '300', tip: 'Maximum recorded force at failure.', dimensional: true },
    { key: 'h', label: 'Specimen thickness', symbol: 'h', default: '1.0', tip: 'Disc thickness.', dimensional: true },
    { key: 'f', label: 'Geometry factor', symbol: 'f', default: '1.55', tip: "Dimensionless factor from FEA (Börger, Supancic, Danzer). Depends on specimen radius / support ball radius / Poisson's ratio. Typical range 1.2–2.0 for common geometries.", dimensional: false },
  ],
}

export type ForceUnit = 'N' | 'kN'
export type LengthUnit = 'mm' | 'm'

/** BiaxialApp._get_inputs_SI: values already parsed to numbers. */
export function toSI(values: Partial<Record<FieldKey, number>>, forceUnit: ForceUnit, lengthUnit: LengthUnit): Partial<Record<FieldKey, number>> {
  const f_scale = forceUnit === 'kN' ? 1000.0 : 1.0
  const l_scale = lengthUnit === 'mm' ? 1e-3 : 1.0
  const out: Partial<Record<FieldKey, number>> = {}
  for (const [key, v] of Object.entries(values) as [FieldKey, number][]) {
    if (key === 'F') out[key] = v * f_scale
    else if (key === 'nu' || key === 'f') out[key] = v
    else out[key] = v * l_scale
  }
  return out
}

/** BiaxialApp._calculate: returns sigma in MPa. Throws CalcError on invalid input. */
export function calculate(method: MethodId, vals: Partial<Record<FieldKey, number>>): number {
  let sigma: number
  if (method === 'ror') {
    sigma = StrengthCalculator.ring_on_ring(vals.F!, vals.h!, vals.nu!, vals.DS!, vals.DL!, vals.D!)
  } else if (method === 'p3b') {
    sigma = StrengthCalculator.piston_on_three_balls(vals.F!, vals.h!, vals.nu!, vals.r1!, vals.r2!, vals.D! / 2.0)
  } else {
    sigma = StrengthCalculator.ball_on_three_balls(vals.F!, vals.h!, vals.f!)
  }
  return div(sigma, 1e6)
}

// ------------------------------------------------------------
// Batch statistics (BiaxialApp._run_weibull)
// ------------------------------------------------------------
export interface BatchStats {
  n: number
  m: number
  s0: number
  smean: number
  sstd: number
}

export function batchStats(strengths: number[]): BatchStats {
  if (strengths.length < 2) throw new CalcError('Add at least 2 specimens.')
  const { m, sigma_0, n } = WeibullAnalysis.fit(strengths)
  return { n, m, s0: sigma_0, smean: npMean(strengths), sstd: npStdDdof1(strengths) }
}

export interface PlotData {
  sigma_sorted: number[]
  P: number[]
  ln_sigma: number[]
  ln_lnP: number[]
  x_fit: number[]
  y_fit: number[]
}

/** BiaxialApp._draw_weibull_plot / _export_plot_data */
export function plotData(strengths: number[], m: number, s0: number): PlotData {
  const { x, P } = WeibullAnalysis.probability_of_failure(strengths)
  const ln_sigma = x.map((v) => Math.log(v))
  const ln_lnP = P.map((p) => Math.log(Math.log(1.0 / (1.0 - p))))
  let lo = Infinity, hi = -Infinity
  for (const v of ln_sigma) { if (v < lo || Number.isNaN(v)) lo = v; if (v > hi || Number.isNaN(v)) hi = v }
  const x_fit = npLinspace(lo - 0.05, hi + 0.05, 100)
  const c = m * Math.log(s0)
  const y_fit = x_fit.map((xv) => m * xv - c)
  return { sigma_sorted: x, P, ln_sigma, ln_lnP, x_fit, y_fit }
}

// ------------------------------------------------------------
// CSV exports (same layout as the Python version)
// ------------------------------------------------------------
export interface Specimen {
  force_N: number
  sigma_MPa: number
  method: string
}

function csvField(s: string): string {
  return /[",\r\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s
}
function csvRow(cells: (string | number)[]): string {
  return cells.map((c) => csvField(String(c))).join(',') + '\r\n'
}

/** BiaxialApp._export_results. `stats` null = fit not run (cells show "—"). */
export function exportResultsCsv(specimens: Specimen[], stats: BatchStats | null): string {
  let out = csvRow(['#', 'Force (N)', 'Strength (MPa)', 'Method'])
  specimens.forEach((s, i) => {
    out += csvRow([i + 1, pyFixed(s.force_N, 3), pyFixed(s.sigma_MPa, 3), s.method])
  })
  out += '\r\n\r\n'
  out += csvRow(['Weibull statistics'])
  const fmt = (k: keyof BatchStats) => (stats ? (k === 'n' ? String(stats.n) : pyFixed(stats[k], 2)) : '—')
  out += csvRow(['n', fmt('n')])
  out += csvRow(['Weibull modulus m', fmt('m')])
  out += csvRow(['Characteristic strength sigma_0 (MPa)', fmt('s0')])
  out += csvRow(['Mean strength (MPa)', fmt('smean')])
  out += csvRow(['Std deviation (MPa)', fmt('sstd')])
  return out
}

/** BiaxialApp._export_plot_data */
export function exportPlotCsv(d: PlotData, m: number, s0: number, version = '1.0'): string {
  const n = d.sigma_sorted.length
  let out = ''
  out += csvRow([`# Weibull plot data exported from Biaxial Flexural Strength Calculator v${version}`])
  out += csvRow([`# Weibull modulus m = ${pyFixed(m, 4)}`])
  out += csvRow([`# Characteristic strength sigma_0 = ${pyFixed(s0, 4)} MPa`])
  out += csvRow([`# Sample size n = ${n}`])
  out += csvRow([`# Fit line equation: y = m * x - m * ln(sigma_0)  i.e.  y = ${pyFixed(m, 4)} * x - ${pyFixed(m * Math.log(s0), 4)}`])
  out += '\r\n'
  out += csvRow(['# SECTION 1: Specimen data points (for scatter plot)'])
  out += csvRow(['# X-axis: ln(sigma)  [sigma in MPa]'])
  out += csvRow(['# Y-axis: ln(ln(1/(1-P)))  [dimensionless]'])
  out += '\r\n'
  out += csvRow(['Rank_i', 'Strength_sigma (MPa)', 'Probability_of_failure_P', 'ln(sigma)', 'ln(ln(1/(1-P)))'])
  for (let i = 0; i < n; i++) {
    out += csvRow([i + 1, pyFixed(d.sigma_sorted[i], 4), pyFixed(d.P[i], 6), pyFixed(d.ln_sigma[i], 6), pyFixed(d.ln_lnP[i], 6)])
  }
  out += '\r\n'
  out += csvRow(['# SECTION 2: MLE fit line (for line plot overlay)'])
  out += csvRow(['# X-axis: ln(sigma)  [sigma in MPa]'])
  out += csvRow(['# Y-axis: ln(ln(1/(1-P)))  [dimensionless]'])
  out += '\r\n'
  out += csvRow(['ln(sigma)_fit', 'ln(ln(1/(1-P)))_fit'])
  for (let i = 0; i < d.x_fit.length; i++) out += csvRow([pyFixed(d.x_fit[i], 6), pyFixed(d.y_fit[i], 6)])
  return out
}

// ------------------------------------------------------------
// CSV import (BiaxialApp._import_csv): column 1 = strength MPa, column 2 = load N
// ------------------------------------------------------------

/** Python float() on a string (subset: decimal, exponent, inf/nan, underscores, surrounding whitespace). */
export function pyFloat(s: string): number | null {
  // Python strips Unicode whitespace and accepts any Unicode decimal digit
  const t = s.replace(/^[\s\u001c-\u001f]+|[\s\u001c-\u001f]+$/gu, '').replace(/\p{Nd}/gu, (ch) => String(unicodeDigit(ch)))
  if (/^[+-]?(inf|infinity)$/i.test(t)) return t.startsWith('-') ? -Infinity : Infinity
  if (/^[+-]?nan$/i.test(t)) return NaN
  if (!/^[+-]?((\d(_?\d)*)(\.(\d(_?\d)*)?)?|\.\d(_?\d)*)([eE][+-]?\d(_?\d)*)?$/.test(t)) return null
  return Number(t.replace(/_/g, ''))
}

function unicodeDigit(ch: string): number {
  let cp = ch.codePointAt(0)!
  let k = 0
  while (/\p{Nd}/u.test(String.fromCodePoint(cp - 1))) { cp--; k++ }
  return k % 10
}

export function parseCsvRows(text: string): string[][] {
  // Python csv.reader with the default dialect
  if (text.charCodeAt(0) === 0xfeff) text = text.slice(1)
  const rows: string[][] = []
  let row: string[] = [], field = '', inQ = false, i = 0, fieldStarted = false
  while (i < text.length) {
    const c = text[i]
    if (inQ) {
      if (c === '"') {
        if (text[i + 1] === '"') { field += '"'; i += 2; continue }
        inQ = false; i++; continue
      }
      field += c; i++; continue
    }
    if (c === '"' && !fieldStarted) { inQ = true; fieldStarted = true; i++; continue }
    if (c === ',') { row.push(field); field = ''; fieldStarted = false; i++; continue }
    if (c === '\r' || c === '\n') {
      if (fieldStarted || row.length) row.push(field)
      rows.push(row)
      row = []; field = ''; fieldStarted = false
      if (c === '\r' && text[i + 1] === '\n') i++
      i++; continue
    }
    field += c; fieldStarted = true; i++
  }
  if (fieldStarted || row.length) { row.push(field); rows.push(row) }
  return rows
}

export function importCsv(text: string): Specimen[] {
  const added: Specimen[] = []
  for (const row of parseCsvRows(text)) {
    if (!row.length) continue
    const sigma = pyFloat(row[0])
    if (sigma === null) continue // skip headers
    let force = 0.0
    if (row.length > 1) {
      const f = pyFloat(row[1])
      force = f === null ? 0.0 : f
    }
    added.push({ force_N: force, sigma_MPa: sigma, method: 'Imported' })
  }
  return added
}
