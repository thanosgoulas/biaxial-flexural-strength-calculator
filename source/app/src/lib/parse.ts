/**
 * Reading numbers typed by the user. Accepts a decimal point or a decimal comma ("1,05"),
 * surrounding spaces, and exponents ("1e3"). Thousands separators are not accepted, because
 * "1,050" would be ambiguous.
 */
export type Parsed = { kind: "empty" } | { kind: "bad" } | { kind: "ok"; value: number }

export function parseNumber(raw: string): Parsed {
  const t = raw.trim().replace(/−/g, "-")
  if (t === "") return { kind: "empty" }
  const s = /^[+-]?\d+,\d+([eE][+-]?\d+)?$/.test(t) || /^[+-]?,\d+$/.test(t) ? t.replace(",", ".") : t
  if (!/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(s)) return { kind: "bad" }
  const v = Number(s)
  if (!Number.isFinite(v)) return { kind: "bad" }
  return { kind: "ok", value: v }
}

/** Numbers pasted from a spreadsheet: one specimen per line; tab- or semicolon-separated columns. */
export function parsePasted(text: string): { rows: { sigma: number; force: number }[]; skipped: number } {
  const rows: { sigma: number; force: number }[] = []
  let skipped = 0
  for (const line of text.split(/\r\n|\r|\n/)) {
    if (!line.trim()) continue
    let cells: string[]
    if (line.includes("\t")) cells = line.split("\t")
    else if (line.includes(";")) cells = line.split(";")
    else if (/^\s*[^,]+,[^,]+\s*$/.test(line) && parseNumber(line).kind === "ok") cells = [line] // "965,66" = one number
    else cells = line.split(",")
    const a = parseNumber(cells[0] ?? "")
    if (a.kind !== "ok") {
      skipped++
      continue
    }
    const b = cells.length > 1 ? parseNumber(cells[1]) : ({ kind: "empty" } as Parsed)
    rows.push({ sigma: a.value, force: b.kind === "ok" ? b.value : 0 })
  }
  return { rows, skipped }
}
