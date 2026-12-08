// CSV measurement / setup files: round trips and files from other programs. Run: npx tsx ../tests/csv_test.ts (from app/)
import { readCsv, writeMeasurements, writeSetup, readNumber, MEASUREMENT_HEADER } from "../app/src/lib/csvfiles"
import { calculate, FIELDS, toSI, exportResultsCsv, exportPlotCsv, plotData, batchStats, type MethodId } from "../app/src/lib/engine"
import { blankState, exampleValues, type BatchRow } from "../app/src/lib/store"

let pass = 0, fail = 0
const ok = (name: string, c: boolean, info = "") => { if (c) pass++; else { fail++; console.log("FAIL", name, info) } }
const cur = blankState()

// specimens from the Calculator, all three methods, odd numbers
const rows: BatchRow[] = []
let id = 0
for (const m of ["p3b", "ror", "b3b"] as MethodId[]) {
  for (const F of [0.001, 123.456789, 1500, 99999.99]) {
    const v: any = {}
    for (const f of FIELDS[m]) v[f.key] = Number(exampleValues(m)[f.key])
    v.F = F
    const si = toSI(v, "N", "mm")
    const sigma = calculate(m, si)
    rows.push({ id: "x" + id++, force_N: si.F!, sigma_MPa: sigma, method: { p3b: "Piston-on-three-balls (ISO 6872)", ror: "Ring-on-Ring (ASTM C1499)", b3b: "Ball-on-three-balls (B3B)" }[m], included: F !== 1500, calc: { method: m, si } })
  }
}
rows.push({ id: "imp", force_N: 0, sigma_MPa: 812.5, method: 'Imported, "quoted"', included: true })
const text = writeMeasurements(rows)
ok("header", text.startsWith("﻿" + MEASUREMENT_HEADER.join(",") + "\r\n"))
const back = readCsv(text, cur)
ok("kind", back.kind === "measurements")
if (back.kind === "measurements") {
  ok("own format", back.ownFormat)
  ok("row count", back.batch.length === rows.length, String(back.batch.length))
  ok("no mismatches", back.mismatched === 0, String(back.mismatched))
  back.batch.forEach((b, i) => {
    const r = rows[i]
    ok(`σ exact ${i}`, b.sigma_MPa === r.sigma_MPa, `${b.sigma_MPa} vs ${r.sigma_MPa}`)
    ok(`F exact ${i}`, b.force_N === r.force_N)
    ok(`included ${i}`, b.included === r.included)
    ok(`method ${i}`, b.method === r.method, b.method)
    ok(`calc kept ${i}`, !!b.calc === !!r.calc)
    if (r.calc && b.calc) for (const k of Object.keys(r.calc.si)) ok(`geo ${i} ${k}`, Math.abs((b.calc.si as any)[k] - (r.calc.si as any)[k]) <= Math.abs((r.calc.si as any)[k]) * 1e-12)
  })
  // second round trip is byte-identical
  ok("stable", writeMeasurements(back.batch) === text)
}
// tab-separated (clipboard) reads back too
const tsv = readCsv(writeMeasurements(rows, "\t"), cur)
ok("tsv", tsv.kind === "measurements" && tsv.batch.length === rows.length && tsv.batch.every((b, i) => b.sigma_MPa === rows[i].sigma_MPa))

// edited in Excel: σ changed by hand → σ kept, geometry dropped
const edited = text.split("\r\n"); const cells = edited[1].split(","); cells[2] = "999"; edited[1] = cells.join(",")
const e2 = readCsv(edited.join("\r\n"), cur)
ok("edited σ kept", e2.kind === "measurements" && e2.batch[0].sigma_MPa === 999 && !e2.batch[0].calc && e2.mismatched === 1)

// setup round trip
const st = { ...cur, method: "ror" as MethodId, fu: "kN" as const, lu: "m" as const, values: { p3b: exampleValues("p3b"), ror: { ...exampleValues("ror"), h: "1,5" }, b3b: exampleValues("b3b") } }
const setupText = writeSetup(st, "1.0")
const s2 = readCsv(setupText, cur)
ok("setup kind", s2.kind === "setup")
if (s2.kind === "setup") {
  ok("setup method/units", s2.method === "ror" && s2.fu === "kN" && s2.lu === "m")
  ok("setup comma value kept", s2.values.ror.h === "1,5")
  for (const m of ["p3b", "ror", "b3b"] as MethodId[]) for (const f of FIELDS[m]) if (f.key !== "F") ok(`setup ${m}.${f.key}`, s2.values[m][f.key] === st.values[m][f.key])
  ok("F not in setup", s2.values.p3b.F === cur.values.p3b.F)
}

// Results CSV from this app / the Python version
const specs = rows.slice(0, 5).map((r) => ({ force_N: r.force_N, sigma_MPa: r.sigma_MPa, method: r.method }))
const st5 = batchStats(specs.map((s) => s.sigma_MPa))
const res = readCsv(exportResultsCsv(specs, st5), cur)
ok("results csv", res.kind === "measurements" && res.batch.length === 5 && res.batch.every((b, i) => Math.abs(b.sigma_MPa - specs[i].sigma_MPa) < 0.001), res.kind === "measurements" ? String(res.batch.length) : "")
// Weibull plot data CSV
const pd = plotData(specs.map((s) => s.sigma_MPa), st5.m, st5.s0)
const pl = readCsv(exportPlotCsv(pd, st5.m, st5.s0), cur)
ok("plot csv strengths", pl.kind === "measurements" && pl.batch.length === 5, pl.kind === "measurements" ? JSON.stringify(pl.batch.map((b) => b.sigma_MPa)) : "")

// other programs
const cases: [string, string, number[], number[]?][] = [
  ["Excel EU (semicolon, comma decimals)", "Force (N);Strength (MPa)\r\n450,5;733,42\r\n457;744,83\r\n", [733.42, 744.83], [450.5, 457]],
  ["MATLAB writetable", "Force_N,Strength_MPa\n450.5,733.42\n457,744.83\n", [733.42, 744.83], [450.5, 457]],
  ["Origin tab with long names + units row", "Strength\tLoad\nMPa\tN\n733.42\t450.5\n744.83\t457\n", [733.42, 744.83], [450.5, 457]],
  ["kN column", "Load (kN),sigma (MPa)\n0.4505,733.42\n", [733.42], [450.5]],
  ["σ header unicode", "σ (MPa),F (N)\n733.42,450.5\n", [733.42], [450.5]],
  ["no header, legacy order σ,F", "733.42,450.5\n744.83,457\n", [733.42, 744.83], [450.5, 457]],
  ["single column", "733.42\n744.83\n\n", [733.42, 744.83]],
  ["quoted fields", '"Strength_MPa","Method"\n"733.42","Ring-on-Ring, custom"\n', [733.42]],
  ["blank lines and spaces", "\n\n  Strength_MPa \n 733.42 \n\n744.83\n", [733.42, 744.83]],
  ["junk rows counted", "Strength_MPa\n733.42\nbroken\n744.83\n", [733.42, 744.83]],
  ["exponent", "Strength_MPa\n7.3342e2\n", [733.42]],
  ["mac line endings", "Strength_MPa\r733.42\r744.83\r", [733.42, 744.83]],
]
for (const [name, t, sig, frc] of cases) {
  try {
    const r = readCsv(t, cur)
    ok(name, r.kind === "measurements" && r.batch.length === sig.length && r.batch.every((b, i) => Math.abs(b.sigma_MPa - sig[i]) < 1e-9 && (!frc || Math.abs(b.force_N - frc[i]) < 1e-9)), r.kind === "measurements" ? JSON.stringify(r.batch.map((b) => [b.sigma_MPa, b.force_N])) : "")
  } catch (e: any) { ok(name, false, e.message) }
}
const junk = readCsv("Strength_MPa\n733.42\nbroken\n744.83\n", cur)
ok("junk counted", junk.kind === "measurements" && junk.skippedRows === 1)
const used = readCsv("Strength_MPa,Used_in_fit\n1,1\n2,0\n3,no\n4,yes\n5,\n", cur)
ok("used flags", used.kind === "measurements" && used.batch.map((b) => b.included).join() === "true,false,false,true,true")

// things that must give a plain error, not a crash
for (const [name, t] of [["empty", ""], ["only header", "Strength_MPa\n"], ["json", '{"a":1}'], ["words", "hello\nworld\n"], ["binary", "\u0000\u0001\u0002PK\u0003"]] as [string, string][]) {
  try { readCsv(t, cur); ok(`error ${name}`, false, "no error") } catch (e: any) { ok(`error ${name}`, typeof e.message === "string" && e.message.length > 5) }
}
// big file
const big = "Strength_MPa,Force_N\n" + Array.from({ length: 100_000 }, (_, i) => `${500 + (i % 700)}.25,${i}`).join("\n")
const t0 = Date.now(); const bg = readCsv(big, cur)
ok("100k rows fast", bg.kind === "measurements" && bg.batch.length === 100_000 && Date.now() - t0 < 3000, `${Date.now() - t0} ms`)
const over = readCsv(big + "\n1,1", cur)
ok("row cap", over.kind === "measurements" && over.batch.length === 100_000 && over.skippedRows === 1)
// random fuzz: never throws anything but a plain Error, never returns NaN strengths
let fuzzBad = 0
const chars = "0123456789.,;\t\n\r\"-+eE abcσ#"
for (let k = 0; k < 3000; k++) {
  let t = ""; const n = Math.floor(Math.random() * 120)
  for (let j = 0; j < n; j++) t += chars[Math.floor(Math.random() * chars.length)]
  if (Math.random() < 0.5) t = "Strength_MPa,Force_N\n" + t
  try { const r = readCsv(t, cur); if (r.kind === "measurements" && r.batch.some((b) => !Number.isFinite(b.sigma_MPa) || !Number.isFinite(b.force_N))) fuzzBad++ } catch (e) { if (!(e instanceof Error)) fuzzBad++ }
}
ok("fuzz", fuzzBad === 0, String(fuzzBad))
ok("readNumber comma", readNumber("1,5", true) === 1.5 && readNumber("1,5", false) === null && readNumber(" 2e3 ", false) === 2000)

console.log(`csv_test: ${pass} passed, ${fail} failed`)
process.exit(fail ? 1 : 0)
