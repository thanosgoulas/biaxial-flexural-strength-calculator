// Writes THIRD_PARTY_NOTICES.md from the licence files of the npm packages bundled into the app
// (production dependencies of app/ and everything they pull in), plus the vendored and binary components.
// Run from the repository root after `npm ci` in source/app/:  node source/tools/third-party-notices.mjs
import { execSync } from "node:child_process"
import fs from "node:fs"
import path from "node:path"
import { fileURLToPath } from "node:url"

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..", "..")
const app = path.join(root, "source", "app")
const dirs = execSync("npm ls --omit=dev --all --parseable", { cwd: app, encoding: "utf8" })
  .split(/\r?\n/)
  .filter((d) => d && path.resolve(d) !== path.resolve(app))
const seen = new Map()
for (const d of dirs) {
  const pj = JSON.parse(fs.readFileSync(path.join(d, "package.json"), "utf8"))
  const key = `${pj.name}@${pj.version}`
  if (seen.has(key)) continue
  const lic = fs.readdirSync(d).find((f) => /^(licen[sc]e|copying)(\.|$)/i.test(f))
  seen.set(key, { name: pj.name, version: pj.version, license: typeof pj.license === "string" ? pj.license : pj.license?.type ?? "see package", text: lic ? fs.readFileSync(path.join(d, lic), "utf8").trim() : null, homepage: pj.homepage })
}
const pkgs = [...seen.values()].sort((a, b) => a.name.localeCompare(b.name))

const MIT = (who) => `MIT License\n\nCopyright (c) ${who}\n\nPermission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:\n\nThe above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.\n\nTHE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.`

let out = `# Third-party notices

The Biaxial Flexural Strength Calculator v1.0 is © 2026 Dr Thanos Goulas and released under the MIT License (see [LICENSE](LICENSE)).
It includes the open-source components listed below, each under its own licence.

## Components copied into the source code

- **shadcn/ui** (components in \`app/src/components/ui/\`, Vega style), © 2023 shadcn — MIT License. https://ui.shadcn.com
- **ReUI** (components in \`app/src/components/reui/\`), © 2025 Keenthemes Inc. — MIT License. https://reui.io
- \`app/src/styles/shadcn-tailwind.css\` from the \`shadcn\` npm package, © 2023 shadcn — MIT License.

<details><summary>MIT License text (shadcn/ui)</summary>

\`\`\`
${MIT("2023 shadcn")}
\`\`\`
</details>

<details><summary>MIT License text (ReUI)</summary>

\`\`\`
${MIT("2025 Keenthemes Inc")}
\`\`\`
</details>

## Windows wrapper

- **Neutralinojs** 6.10.0 (the \`.exe\` runtime and \`neutralino.js\` client), © 2021 Neutralinojs and contributors — MIT License. https://neutralino.js.org

<details><summary>MIT License text (Neutralinojs)</summary>

\`\`\`
${MIT("2021 Neutralinojs and contributors")}
\`\`\`
</details>

## Fonts

- **Inter** (via @fontsource-variable/inter), © 2020 The Inter Project Authors — SIL Open Font License 1.1.
- **KaTeX fonts** (inside the katex package) — MIT License.

## npm packages bundled into the app (${pkgs.length})

Packages offered under a choice of licences are used under the MIT option (jszip: MIT OR GPL-3.0-or-later).

| Package | Version | Licence |
|---|---|---|
${pkgs.map((p) => `| ${p.name} | ${p.version} | ${p.license} |`).join("\n")}

## Licence texts
`
for (const p of pkgs) {
  out += `\n### ${p.name} ${p.version}\n\n`
  out += p.text ? "```\n" + p.text.replace(/```/g, "ʼʼʼ") + "\n```\n" : `Licence: ${p.license}${p.homepage ? ` (${p.homepage})` : ""}\n`
}
fs.writeFileSync(path.join(root, "THIRD_PARTY_NOTICES.md"), out)
console.log(`THIRD_PARTY_NOTICES.md: ${pkgs.length} packages`)
