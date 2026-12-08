// Excel workbook export: Specimens, Weibull results, Plot data. Numbers are stored as numbers (full precision).
import ExcelJS from "exceljs"
import type { BatchStats, PlotData } from "@/lib/engine"

export interface WorkbookInput {
  rows: { force_N: number; sigma_MPa: number; method: string; included: boolean }[]
  stats: BatchStats | null
  plot: PlotData | null
  version: string
}

export async function weibullWorkbook(d: WorkbookInput): Promise<Blob> {
  const wb = new ExcelJS.Workbook()
  wb.creator = `Biaxial Flexural Strength Calculator v${d.version}`
  wb.created = new Date()
  const head = (ws: ExcelJS.Worksheet) => {
    ws.getRow(1).font = { bold: true }
    ws.views = [{ state: "frozen", ySplit: 1 }]
  }

  const sp = wb.addWorksheet("Specimens")
  sp.columns = [
    { header: "#", key: "i", width: 6 },
    { header: "Force (N)", key: "f", width: 14 },
    { header: "Strength (MPa)", key: "s", width: 16 },
    { header: "Method", key: "m", width: 36 },
    { header: "Used in fit", key: "u", width: 12 },
  ]
  d.rows.forEach((r, i) => sp.addRow({ i: i + 1, f: r.force_N, s: r.sigma_MPa, m: r.method, u: r.included ? "yes" : "no" }))
  sp.getColumn("f").numFmt = "0.000"
  sp.getColumn("s").numFmt = "0.000"
  head(sp)

  const st = wb.addWorksheet("Weibull results")
  st.columns = [
    { header: "Quantity", key: "q", width: 40 },
    { header: "Value", key: "v", width: 16 },
  ]
  if (d.stats) {
    st.addRow({ q: "n (specimens in fit)", v: d.stats.n })
    st.addRow({ q: "Weibull modulus m", v: d.stats.m })
    st.addRow({ q: "Characteristic strength sigma_0 (MPa)", v: d.stats.s0 })
    st.addRow({ q: "Mean strength (MPa)", v: d.stats.smean })
    st.addRow({ q: "Std deviation (MPa)", v: d.stats.sstd })
    st.addRow({})
    st.addRow({ q: "Fit: maximum likelihood estimation; P_i = (i - 0.5)/n" })
    for (let r = 3; r <= 6; r++) st.getCell(`B${r}`).numFmt = "0.0000"
  } else {
    st.addRow({ q: "Weibull fit not available (fewer than 2 usable strengths)" })
  }
  head(st)

  const pd = wb.addWorksheet("Plot data")
  pd.columns = [
    { header: "Rank i", key: "i", width: 8 },
    { header: "Strength sigma (MPa)", key: "s", width: 20 },
    { header: "Probability of failure P", key: "p", width: 22 },
    { header: "ln(sigma)", key: "x", width: 14 },
    { header: "ln(ln(1/(1-P)))", key: "y", width: 16 },
    { header: "", key: "gap", width: 4 },
    { header: "Fit ln(sigma)", key: "fx", width: 14 },
    { header: "Fit ln(ln(1/(1-P)))", key: "fy", width: 18 },
  ]
  if (d.plot) {
    const n = Math.max(d.plot.sigma_sorted.length, d.plot.x_fit.length)
    for (let i = 0; i < n; i++) {
      const row: Record<string, number> = {}
      if (i < d.plot.sigma_sorted.length) Object.assign(row, { i: i + 1, s: d.plot.sigma_sorted[i], p: d.plot.P[i], x: d.plot.ln_sigma[i], y: d.plot.ln_lnP[i] })
      if (i < d.plot.x_fit.length) Object.assign(row, { fx: d.plot.x_fit[i], fy: d.plot.y_fit[i] })
      pd.addRow(row)
    }
  }
  head(pd)

  const buf = await wb.xlsx.writeBuffer()
  return new Blob([buf], { type: "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet" })
}
