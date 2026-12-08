import type { MethodId } from "@/lib/engine"

/** Side view of the test set-up for each method. */
export function Schematic({ method, className }: { method: MethodId; className?: string }) {
  const W = 360, H = 220
  const cx = 180
  const top = 112, th = 14, bot = top + th
  const L = 34, R = W - 34
  const sup = 102 // half-span of the support circle / ring in the drawing
  const ink = "var(--foreground)"
  const muted = "var(--muted-foreground)"
  const pri = "var(--primary-text)"
  const steel = "var(--muted)"
  const label = { fontSize: 12, fill: muted, fontFamily: "inherit" } as const

  const arrow = (yTop: number, yTip: number) => (
    <g aria-hidden="true">
      <line x1={cx} y1={yTop} x2={cx} y2={yTip - 8} stroke={ink} strokeWidth={2} />
      <path d={`M${cx - 6},${yTip - 10} L${cx + 6},${yTip - 10} L${cx},${yTip} Z`} fill={ink} />
      <text x={cx + 12} y={yTop + 14} style={{ ...label, fill: ink, fontStyle: "italic", fontWeight: 600, fontSize: 14 }}>F</text>
    </g>
  )
  const supports = (r = 9) => (
    <>
      <circle cx={cx - sup} cy={bot + r + 1} r={r} fill={steel} stroke={muted} strokeWidth={1.25} />
      <circle cx={cx + sup} cy={bot + r + 1} r={r} fill={steel} stroke={muted} strokeWidth={1.25} />
    </>
  )

  return (
    <svg viewBox={`0 0 ${W} ${H}`} className={className} role="img" aria-label={`Side view of the ${method === "ror" ? "ring-on-ring" : method === "p3b" ? "piston-on-three-balls" : "ball-on-three-balls"} test`}>
      {method === "p3b" && (
        <>
          {arrow(8, 36)}
          {/* piston with a rounded tip resting on the disc */}
          <path d={`M${cx - 11},40 H${cx + 11} V${top - 11} A11 11 0 0 1 ${cx - 11},${top - 11} Z`} fill={steel} stroke={muted} strokeWidth={1.5} />
          <line x1={cx + 16} y1={74} x2={cx + 40} y2={74} stroke={muted} strokeWidth={1} />
          <text x={cx + 44} y={78} style={label}>piston, contact radius r₂</text>
          {supports()}
          <text x={cx} y={bot + 46} textAnchor="middle" style={label}>three support balls on a circle of radius r₁</text>
        </>
      )}
      {method === "ror" && (
        <>
          {arrow(8, 46)}
          {/* load ring (cross-section): a tube whose two walls press on the disc */}
          <rect x={cx - 62} y={48} width={124} height={10} rx={3} fill={steel} stroke={muted} strokeWidth={1.25} />
          <path d={`M${cx - 60},58 H${cx - 44} V${top - 8} A8 8 0 0 1 ${cx - 60},${top - 8} Z`} fill={steel} stroke={muted} strokeWidth={1.25} />
          <path d={`M${cx + 44},58 H${cx + 60} V${top - 8} A8 8 0 0 1 ${cx + 44},${top - 8} Z`} fill={steel} stroke={muted} strokeWidth={1.25} />
          <text x={cx + 70} y={86} style={label}>load ring, D<tspan baselineShift="sub" fontSize={9}>L</tspan></text>
          {supports(8)}
          <text x={cx} y={bot + 46} textAnchor="middle" style={label}>support ring, D<tspan baselineShift="sub" fontSize={9}>S</tspan></text>
        </>
      )}
      {method === "b3b" && (
        <>
          {arrow(8, 72)}
          <circle cx={cx} cy={top - 13} r={12} fill={steel} stroke={muted} strokeWidth={1.5} />
          <text x={cx + 22} y={top - 9} style={label}>loading ball</text>
          {supports()}
          <text x={cx} y={bot + 46} textAnchor="middle" style={label}>three support balls</text>
        </>
      )}
      {/* specimen */}
      <rect x={L} y={top} width={R - L} height={th} rx={2} fill={pri} fillOpacity={0.14} stroke={pri} strokeWidth={1.5} />
      {/* specimen diameter */}
      {method !== "b3b" && (
        <g stroke={muted} strokeWidth={1} aria-hidden="true">
          <line x1={L} y1={bot + 4} x2={L} y2={H - 14} strokeDasharray="2 3" />
          <line x1={R} y1={bot + 4} x2={R} y2={H - 14} strokeDasharray="2 3" />
          <line x1={L} y1={H - 18} x2={R} y2={H - 18} />
          <text x={cx} y={H - 4} textAnchor="middle" stroke="none" style={label}>specimen diameter D</text>
        </g>
      )}
    </svg>
  )
}
