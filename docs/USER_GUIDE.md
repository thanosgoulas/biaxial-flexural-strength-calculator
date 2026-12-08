# User guide

Biaxial Flexural Strength Calculator v1.0. Back to the [README](../README.md).

![Batch processing and Weibull analysis](screenshots/batch-weibull.png)

## Features

- Single-specimen strength from the failure load, specimen geometry and fixture dimensions; the result updates while values are typed
- Selectable input units (N / kN for force; mm / m for length); stress output in MPa; decimal point or decimal comma
- Fixture presets for piston-on-three-balls: r₁ = 6.2 mm (support circle radius), r₂ = 0.8 mm (piston contact radius; piston diameter 1.6 mm)
- **Measurements saved as CSV tables** (one row per specimen: load, strength, method, used in the fit, geometry) that open directly in Excel, Origin and MATLAB, and **setup files**, also CSV, holding the test method, units and fixture; `.json` setups from the earlier Python version also open
- Asks before closing, starting new work or opening another file when there are unsaved changes; the window title shows the file name and a • for unsaved changes
- **Crash recovery**: unsaved work is copied every few seconds and offered back after a crash or power cut
- Batch processing: add specimens from the calculator, import a CSV file, paste columns from Excel, Origin or MATLAB (Ctrl+V), or enter strengths individually
- Two-parameter Weibull fit by maximum likelihood estimation (MLE), recalculated as the batch changes; the Weibull modulus and sample size are rated green / amber / red
- Failure loads and strengths can be edited directly in the specimen table; for specimens added from the calculator, editing the load recalculates the strength
- Individual specimens can be excluded from the fit (for example edge-initiated failures) without deleting them
- Linearised Weibull plot with the MLE fit line
- Export of results and plot data to an Excel workbook (.xlsx) or to CSV files for Origin, MATLAB or Excel; the specimen table, the strengths alone or the Weibull results can be copied to the clipboard
- Weibull plot saved as a picture: PNG (2400 × 1800 px) or SVG (vector, for papers)
- All implemented formulas documented, typeset, in the **Formulas & references** tab
- Light and dark mode, six colour themes and four text sizes

![Dark mode and colour themes](screenshots/dark-mode-themes.png)

## Usage

### Single-specimen calculation

1. Select the test method.
2. Check the units and the fixture dimensions.
3. Enter the failure load and the specimen dimensions. The strength appears as the last value is entered.

The explanation of each parameter appears in the help line below the input fields when the field is selected or the ⓘ icon is pointed at. **Load example** fills in typical example values.

**Add to batch** transfers the result to the batch.

### Saving and opening work

Two kinds of file are used, both ordinary CSV tables.

**Measurement file.** **Save** (Ctrl+S) writes the specimens in the batch, one row per specimen:

| Column | Content |
|---|---|
| `Specimen` | running number |
| `Force_N` | failure load, N |
| `Strength_MPa` | strength, MPa, at full precision |
| `Method` | test method, or *Imported* / *Pasted* |
| `Used_in_fit` | 1 = used in the Weibull fit, 0 = excluded |
| `Thickness_mm`, `Diameter_mm`, `Poisson_ratio`, `Support_radius_mm`, `Piston_radius_mm`, `Load_ring_diameter_mm`, `Support_ring_diameter_mm`, `Geometry_factor` | geometry of specimens added from the calculator (empty otherwise) |

The file opens directly in Excel, Origin and MATLAB (`readtable`). The Weibull results are recalculated from the table when the file is opened. The first save asks for a name; later saves update the same file. **Save as…** (Ctrl+Shift+S) writes a copy under a new name, **Open…** (Ctrl+O) opens a file and **New measurements** (Ctrl+N) clears the batch; the calculator set-up is kept. Tables from other programs (comma, semicolon or tab separated, decimal point or comma, columns named in a header row in any order, or plain columns: strength, then load) also open; saving them afterwards asks for a new name so the original is not changed.

**Setup file.** **Save setup…** (file menu) writes the test method, the units and the inputs of all three methods except the failure load, as rows of *Section, Setting, Value, Unit, Key*. Opening a setup file loads the set-up and leaves the specimens unchanged; this avoids re-entering the fixture geometry for repeated testing on the same fixture.

Files can also be dragged onto the window. Unsaved specimens are marked with • in the window title, and the application asks before closing, starting new measurements or opening another file. If the application or the computer stops unexpectedly, the next start offers to restore the unsaved work.

**Copy and paste.** **Copy** places the specimen table, the strengths alone (one column) or the Weibull results on the clipboard as tab-separated text, which pastes as columns into Excel, Origin or a MATLAB variable. Copied columns are added to the batch with Ctrl+V on the Batch & Weibull tab (or **Add data → Paste**); a paste can be undone from the message that follows.

### Batch processing and Weibull analysis

**Add data** offers:

- **Import CSV file**: adds the specimens of a CSV or text table. Columns are recognised by their header (e.g. `Strength_MPa`, `Force_N`, in any order); without a header the first column is read as strength in MPa and an optional second column as failure load in N, as in the earlier Python version.
- **Paste**: one or two columns copied from Excel, Origin or MATLAB (Ctrl+V on the Batch & Weibull tab does the same).
- **Add one specimen**: a strength calculated elsewhere.
- **Load example**: the 3Y-TZP dataset described below.

With at least two specimens the application computes:

- Weibull modulus *m* and characteristic strength σ₀ (MLE)
- Sample size, arithmetic mean and standard deviation
- The linearised Weibull plot, ln(ln(1/(1−P))) vs ln(σ), with the MLE fit line

The median-rank estimator Pᵢ = (i − 0.5) / n is used for the empirical probability of failure. Clearing the tick box of a specimen removes it from the fit.

### Exporting data

The **Export** menu on the Batch & Weibull screen offers:

- **Excel workbook (.xlsx)**: three sheets (*Specimens*, *Weibull results*, *Plot data*) with all values stored as numbers at full precision. Origin and MATLAB (`readtable`) open it directly.
- **Results (.csv)** and **Plot data (.csv)**, described below.
- **Image (.png)** and **Vector image (.svg)**: the Weibull plot as a figure on a white background with axis titles and a legend giving *m* and σ₀.

**Results (.csv)** writes the individual specimen strengths and the Weibull parameters to one CSV file. When specimens are excluded, a *Used in fit* column is added.

**Plot data (.csv)** writes the Weibull plot data to a separate CSV file structured for direct import into plotting software. The file contains two sections: (1) the specimen data points with rank, strength, probability of failure, ln(σ) and ln(ln(1/(1−P))), and (2) the MLE fit line as 100 interpolated coordinate pairs. Axis titles, units and the fit line equation are included as comment headers.

## Example dataset

[`3YSZ_Dataset.csv`](../3YSZ_Dataset.csv) holds the biaxial flexural strength of 30 standard 3Y-TZP specimens measured in the laboratory in the piston-on-three-balls configuration. Open it with **Open…** or drag it onto the window; it is also built into the application as **Add data → Load example**.

For this dataset: n = 30, m = 10.37, σ₀ = 1061.63 MPa, mean = 1010.60 MPa, standard deviation = 122.19 MPa.

## Formulas

The exact equations are documented in the **Formulas & references** tab of the application. Summary:

### Ring-on-ring (ASTM C1499)

```math
\sigma = \frac{3F}{2\pi h^2}\left[(1-\nu)\frac{D_S^2 - D_L^2}{2D^2} + (1+\nu)\ln\frac{D_S}{D_L}\right]
```

### Piston-on-three-balls (ISO 6872)

```math
\sigma = -0.2387 \cdot \frac{F \cdot (X - Y)}{h^2}
```

```math
X = (1 + \nu)\ln\left(\frac{r_2}{r_3}\right)^2 + (1 - \nu)\frac{r_2^2 - r_3^2}{2r_1^2}
```

```math
Y = (1 + \nu)\left[1 + \ln\left(\frac{r_1}{r_3}\right)^2\right] + (1 - \nu)\frac{r_1^2 - r_3^2}{r_3^2}
```

where r₁ = support circle radius, r₂ = piston contact radius, r₃ = specimen radius (D/2).

### Ball-on-three-balls (B3B)

```math
\sigma = f \cdot \frac{F}{h^2}
```

where *f* is a dimensionless geometry factor obtained from FEA (Börger, Supancic, Danzer). Typical values fall in the range 1.2–2.0.

### Two-parameter Weibull distribution

```math
P(\sigma) = 1 - \exp\left[-\left(\frac{\sigma}{\sigma_0}\right)^m\right]
```

The modulus *m* is determined by Newton–Raphson iteration on the MLE score equation. The characteristic strength follows as σ₀ = ((1/n) Σ σᵢᵐ)^(1/m).

## Notes on sample size

ASTM C1161 requires a minimum of 10 specimens to estimate the mean strength and a minimum of 30 when a Weibull modulus is reported. The application rates the sample size accordingly (n ≥ 30 good, 10–29 acceptable, < 10 poor) and the Weibull modulus as m ≥ 10 good, 5–10 acceptable, < 5 poor. EN ISO 20501 (which replaces EN 843-5) and ASTM C1239 cover the Weibull analysis itself. Failure origins should be confirmed by fractography and specimens that failed outside the equibiaxial stress zone (e.g. edge-initiated fractures) should be excluded or flagged. For additively manufactured ceramics, the orientation of the print layers relative to the tensile surface should be reported.

## Settings and stored data

Measurements, setups and exports are saved only where chosen. The application's own data is kept per Windows user in `%APPDATA%\BFS`: `settings.json` (dark mode, colour theme, text size), `recovery.json` (the copy of unsaved work, removed after saving or closing normally) and `.tmp` (window size and position). Nothing is written next to the `.exe`. The display engine (Microsoft WebView2) keeps its own cache in a separate folder under `%APPDATA%` named after the `.exe`; no measurement data is stored there.

## Relation to the earlier Python version

This application replaces an earlier Python/tkinter script. Python is no longer required. The calculations are **unchanged from that script**: the TypeScript port was compared with the original Python code on 100,000 random and edge-case inputs, and the exported CSV files are byte-identical to those of the Python version. See [CHANGELOG.md](../CHANGELOG.md).

The Python script is kept in [`source/legacy/`](../source/legacy) as the reference for these tests.

## Disclaimer

This software is provided as an engineering aid. The accuracy of calculated values depends on the validity of the input parameters and the underlying assumptions of the chosen test standard. The user is responsible for verifying results against the relevant standard (ASTM C1499, ISO 6872, etc.) and for confirming the appropriateness of the test method and statistical treatment for the specific application.
