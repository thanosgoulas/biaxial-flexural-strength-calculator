# Changelog

## 1.0.0 — 2026-12-06

First release as a standalone Windows application (a ~6 MB `.exe`, no installation, no Python). It replaces an earlier Python/tkinter script, kept in `source/legacy/`.

### Calculations

- Identical to the Python script. The formulas, constants, unit conversions and validation messages were ported line by line from `BiaxialFlexuralStrengthCalculator.py`. The port was compared with the original on 100,000 random and edge-case inputs (single specimens, Weibull fits from 0 to 1000 specimens, CSV import, number formatting): all results agree, and the exported CSV files are byte-identical.

### Features

- Ring-on-ring (ASTM C1499), piston-on-three-balls (ISO 6872) and ball-on-three-balls (B3B), with results updating while values are typed.
- Units N / kN and mm / m; decimal point or decimal comma.
- Fixture presets for piston-on-three-balls (r₁ = 6.2 mm, r₂ = 0.8 mm).
- Measurements saved as CSV tables (one row per specimen: load, strength, method, used in the fit, geometry) that open directly in Excel, Origin and MATLAB; setups (method, units, fixture and specimen inputs) saved as separate CSV files. Save, Save as, Open, New measurements (Ctrl+S, Ctrl+Shift+S, Ctrl+O, Ctrl+N), drag-and-drop; tables from other programs and the Python script's `.json` setups also open. Saving to an existing file goes through a temporary file, so an interrupted save never damages it.
- Copy the specimen table, the strengths alone or the Weibull results as tab-separated text; paste columns from Excel, Origin or MATLAB with Ctrl+V (header names in any order, decimal comma accepted), with Undo.
- Application data (settings, crash-recovery copy, window position) kept in `%APPDATA%\BFS`.
- Unsaved-changes questions before closing, New and Open; file name and unsaved mark in the window title.
- Crash recovery: unsaved work is kept every few seconds and offered back on the next start.
- Large batches: the table is paged above 500 specimens and the plot shows an even selection above 2,000 points (fit and exports use all).
- Batch processing: add from the calculator, import CSV, paste from Excel, manual entry, built-in 3Y-TZP example dataset (30 specimens).
- Two-parameter Weibull fit by maximum likelihood, recalculated as the batch changes; specimens can be excluded with a tick box.
- Weibull modulus rated Good (m ≥ 10), Acceptable (5–10) or Poor (< 5); sample size rated Good (n ≥ 30), Acceptable (10–29) or Poor (< 10), following ASTM C1161.
- Loads and strengths editable in the specimen table; editing the load of a specimen added from the calculator recalculates its strength.
- Linearised Weibull plot; export of results and plot data to an Excel workbook (.xlsx) or CSV; Weibull plot saved as PNG or SVG; copy to clipboard.
- Plain-language messages for incomplete or invalid input and for batches that cannot be fitted (e.g. identical strengths).
- Light and dark mode, six colour themes (Blue, Teal, Indigo, Emerald, Rose, Graphite), four text sizes; keyboard operation; accessibility checked with axe-core.
- Typeset formulas and references (KaTeX); schematic of each test set-up.

### Notes

- Zero or negative strengths are left out of the Weibull fit but counted in the batch mean and standard deviation, as in the Python script; such values are flagged.
- CSV import skips the texts `inf` and `nan` (the Python script accepted them) and reports how many rows were skipped.
