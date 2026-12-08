// Weibull plot as a stand-alone figure (SVG text, and PNG via a canvas), for reports and papers.
// Always drawn on a white background with black axes, independent of the app's theme.
import { pyFixed, type PlotData } from "@/lib/engine"

export interface FigureOptions {
  width?: number
  height?: number
  color?: string // data points
  title?: string
}

function niceTicks(lo: number, hi: number, target = 6) {
  if (!(hi > lo)) { lo -= 0.5; hi += 0.5 }
  const raw = (hi - lo) / target
  const mag = 10 ** Math.floor(Math.log10(raw))
  const step = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((s) => s >= raw)!
  const a = Math.floor(lo / step) * step
  const b = Math.ceil(hi / step) * step
  const ticks: number[] = []
  for (let v = a; v <= b + step / 2; v += step) ticks.push(Math.round(v / step) * step)
  const dp = Math.max(0, -Math.floor(Math.log10(step) + 1e-9) + (step / mag === 2.5 ? 1 : 0))
  return { lo: a, hi: b, ticks, dp }
}

const esc = (s: string) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")

/** The Weibull plot as an SVG document. */
export function weibullSvg(plot: PlotData, m: number, s0: number, opts: FigureOptions = {}): string {
  const W = opts.width ?? 800, H = opts.height ?? 600
  const color = opts.color ?? "#1d4ed8"
  const font = "Arial, Helvetica, sans-serif"
  const ml = 86, mr = 28, mt = opts.title ? 54 : 26, mb = 74
  const pw = W - ml - mr, ph = H - mt - mb
  const xs = [...plot.x_fit, ...plot.ln_sigma], ys = [...plot.y_fit, ...plot.ln_lnP]
  const xa = niceTicks(minOf(xs), maxOf(xs))
  const ya = niceTicks(minOf(ys), maxOf(ys))
  const X = (v: number) => ml + ((v - xa.lo) / (xa.hi - xa.lo)) * pw
  const Y = (v: number) => mt + ph - ((v - ya.lo) / (ya.hi - ya.lo)) * ph
  const r2 = (v: number) => Math.round(v * 100) / 100

  let g = ""
  // grid + ticks
  for (const t of xa.ticks) {
    const x = r2(X(t))
    g += `<line x1="${x}" y1="${mt}" x2="${x}" y2="${mt + ph}" stroke="#e5e7eb" stroke-width="1"/>`
    g += `<line x1="${x}" y1="${mt + ph}" x2="${x}" y2="${mt + ph + 6}" stroke="#111" stroke-width="1.25"/>`
    g += `<text x="${x}" y="${mt + ph + 24}" text-anchor="middle" font-size="16">${t.toFixed(xa.dp)}</text>`
  }
  for (const t of ya.ticks) {
    const y = r2(Y(t))
    g += `<line x1="${ml}" y1="${y}" x2="${ml + pw}" y2="${y}" stroke="#e5e7eb" stroke-width="1"/>`
    g += `<line x1="${ml - 6}" y1="${y}" x2="${ml}" y2="${y}" stroke="#111" stroke-width="1.25"/>`
    g += `<text x="${ml - 10}" y="${y + 5}" text-anchor="end" font-size="16">${t.toFixed(ya.dp)}</text>`
  }
  // frame
  g += `<rect x="${ml}" y="${mt}" width="${pw}" height="${ph}" fill="none" stroke="#111" stroke-width="1.25"/>`
  // fit line
  const n = plot.x_fit.length
  g += `<line x1="${r2(X(plot.x_fit[0]))}" y1="${r2(Y(plot.y_fit[0]))}" x2="${r2(X(plot.x_fit[n - 1]))}" y2="${r2(Y(plot.y_fit[n - 1]))}" stroke="#111" stroke-width="2"/>`
  // points
  for (let i = 0; i < plot.ln_sigma.length; i++) {
    g += `<circle cx="${r2(X(plot.ln_sigma[i]))}" cy="${r2(Y(plot.ln_lnP[i]))}" r="5.5" fill="${color}" stroke="#fff" stroke-width="1"/>`
  }
  // axis titles
  g += `<text x="${ml + pw / 2}" y="${H - 20}" text-anchor="middle" font-size="18">ln(σ)   [σ in MPa]</text>`
  g += `<text transform="translate(24 ${mt + ph / 2}) rotate(-90)" text-anchor="middle" font-size="18">ln(ln(1/(1−P)))</text>`
  // legend (top left inside the frame)
  const lx = ml + 16, ly = mt + 16
  g += `<rect x="${lx}" y="${ly}" width="300" height="78" fill="#fff" fill-opacity="0.92" stroke="#d1d5db"/>`
  g += `<circle cx="${lx + 18}" cy="${ly + 22}" r="5.5" fill="${color}"/><text x="${lx + 34}" y="${ly + 27}" font-size="15">Specimens (n = ${plot.ln_sigma.length})</text>`
  g += `<line x1="${lx + 8}" y1="${ly + 52}" x2="${lx + 28}" y2="${ly + 52}" stroke="#111" stroke-width="2"/><text x="${lx + 34}" y="${ly + 57}" font-size="15">MLE fit: m = ${pyFixed(m, 2)}, σ₀ = ${pyFixed(s0, 2)} MPa</text>`
  if (opts.title) g += `<text x="${ml}" y="32" font-size="20" font-weight="bold">${esc(opts.title)}</text>`

  return `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" font-family="${font}" fill="#111">
<rect width="${W}" height="${H}" fill="#ffffff"/>
${g}
</svg>
`
}

/** Render an SVG document to a PNG blob at the given scale (3 → 2400 × 1800 px for the default size). */
export function svgToPng(svg: string, scale = 3): Promise<Blob> {
  return new Promise((resolve, reject) => {
    const img = new Image()
    const url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml;charset=utf-8" }))
    img.onload = () => {
      try {
        const c = document.createElement("canvas")
        c.width = Math.round(img.width * scale)
        c.height = Math.round(img.height * scale)
        const ctx = c.getContext("2d")!
        ctx.fillStyle = "#ffffff"
        ctx.fillRect(0, 0, c.width, c.height)
        ctx.drawImage(img, 0, 0, c.width, c.height)
        URL.revokeObjectURL(url)
        c.toBlob((b) => (b ? resolve(b) : reject(new Error("Couldn't create the image."))), "image/png")
      } catch (e) {
        reject(e)
      }
    }
    img.onerror = () => {
      URL.revokeObjectURL(url)
      reject(new Error("Couldn't create the image."))
    }
    img.src = url
  })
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
