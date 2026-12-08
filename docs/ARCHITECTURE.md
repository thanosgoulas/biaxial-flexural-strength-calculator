# Architecture

```
README.md, CHANGELOG.md, CITATION.cff, LICENSE, THIRD_PARTY_NOTICES.md
3YSZ_Dataset.csv        example dataset (30 3Y-TZP specimens)
docs/                   user guide, building, testing, architecture, release notes, screenshots
source/                 all code:
  app/                    the calculator (React + TypeScript)
    src/lib/engine.ts     calculation engine: line-by-line port of the Python version (formulas, Weibull MLE,
                          unit conversion, CSV import/export, Python-compatible number formatting)
    src/lib/parse.ts      reading typed and pasted numbers (decimal comma, Excel paste)
    src/lib/csvfiles.ts   measurement and setup files (CSV tables): writing, and tolerant reading of tables
                          from Excel, Origin, MATLAB and the Results / Plot data CSV files
    src/lib/project.ts    reading .bfs files from earlier 1.0 builds and the Python version's .json setups
    src/lib/fileops.ts    Save / Open / New, unsaved-changes questions, window title, crash recovery
    src/lib/store.ts      app state: inputs per method, units, batch
    src/lib/files.ts      save/open: native dialogs in the Windows app, downloads elsewhere
    src/lib/settings.ts   dark mode, colour theme, text size; text size also sets the layout breakpoints
                          (kept in %APPDATA%\BFS\settings.json in the Windows app, browser storage elsewhere)
    src/lib/figure.ts     Weibull plot as a stand-alone SVG figure, and PNG via a canvas
    src/lib/xlsx.ts       Excel workbook export (ExcelJS)
    src/components/app/   the screens: CalculatorView, BatchView, FormulasView, AboutView, Schematic
    src/components/ui/    shadcn/ui components (Vega style)
    src/components/reui/  ReUI components (data grid, badge)
  desktop/                Neutralinojs wrapper (config, icon, bridge.js)
  tools/                  build script, exe details, third-party notices, shadcn style resolver
  tests/                  Playwright suites and the maths comparison against the Python version
  legacy/                 the Python version source; legacy_engine.py = its calculation classes, verbatim
```

## Calculation engine

`engine.ts` keeps the names, order of operations, constants and error messages of the Python version (`StrengthCalculator.ring_on_ring`, `piston_on_three_balls`, `ball_on_three_balls`, `WeibullAnalysis.fit`, `probability_of_failure`). To reproduce the Python version's results to the last digit:

- sums use NumPy's pairwise summation (`npSum`), and `npLinspace` reproduces `numpy.linspace`;
- divisions by zero, logarithms of zero and squares that overflow raise the same errors as Python (`float division by zero`, `math domain error`, `Numerical result out of range`); the interface turns these into plain language;
- numbers are formatted as Python's `f"{x:.nf}"` does (round half to even on the exact binary value), so exported CSV files are byte-identical;
- CSV import follows Python's `csv.reader` and `float()` (including Unicode digits and underscores).

## Windows bridge

`source/desktop/resources/js/bridge.js` is injected by Neutralinojs before the page loads and exposes `window.biaxialNative` (save, open, close confirmation). `files.ts` uses it when present; otherwise it falls back to browser downloads. The bridge blocks reload/back/find keys and the browser context menu, because a reload would disconnect the one-time native token, and shows a lasting message if the native side never connects.
