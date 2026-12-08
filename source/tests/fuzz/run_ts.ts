// Run the fuzz cases through the v1.0 TypeScript engine.
import { readFileSync } from 'node:fs'
import {
  toSI, calculate, WeibullAnalysis, npMean, npStdDdof1, pyFixed, pyFixedComma,
  exportResultsCsv, exportPlotCsv, plotData, importCsv, CalcError, type MethodId,
} from '../../app/src/lib/engine.ts'

const num = (x: number) => (Number.isFinite(x) ? x : Number.isNaN(x) ? 'nan' : x > 0 ? 'inf' : '-inf')

function run(c: any): any {
  try {
    if (c.kind === 'single') {
      const si = toSI(c.v, c.fu, c.lu)
      return { ok: num(calculate(c.method as MethodId, si)) }
    }
    if (c.kind === 'batch') {
      const s: number[] = c.s
      if (s.length < 2) return { err: 'Add at least 2 specimens.' }
      const { m, sigma_0: s0, n } = WeibullAnalysis.fit(s)
      const mean = npMean(s), std = npStdDdof1(s)
      const stats = { n, m, s0, smean: mean, sstd: std }
      const labels = { n: `${n}`, m: pyFixed(m, 2), s0: pyFixed(s0, 2), smean: pyFixed(mean, 2), sstd: pyFixed(std, 2) }
      const specs = s.map((v) => ({ force_N: 0.0, sigma_MPa: v, method: 'Imported' }))
      const res: any = { m: num(m), s0: num(s0), n, mean: num(mean), std: num(std), labels, results_csv: exportResultsCsv(specs, stats) }
      if (s.every((v) => v > 0) && Number.isFinite(m) && Number.isFinite(s0) && m > 0 && s0 > 0) {
        res.plot_csv = exportPlotCsv(plotData(s, m, s0), m, s0)
      }
      return res
    }
    if (c.kind === 'csv') return { rows: importCsv(c.t).map((r) => [num(r.force_N), num(r.sigma_MPa)]) }
    if (c.kind === 'fmt') return { s: pyFixed(c.x, c.d), sc: pyFixedComma(c.x, c.d) }
  } catch (e) {
    if (e instanceof CalcError) return { err: e.message }
    throw e
  }
}

const cases = JSON.parse(readFileSync(process.argv[2], 'utf8'))
process.stdout.write(JSON.stringify(cases.map(run)))
