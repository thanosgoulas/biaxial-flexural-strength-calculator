# Biaxial Flexural Strength Calculator

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25218583.svg)](https://doi.org/10.5281/zenodo.25218583)

A Windows application for the biaxial flexural strength of ceramic disc specimens, ring-on-ring (ASTM C1499), piston-on-three-balls (ISO 6872) and ball-on-three-balls (B3B), with two-parameter Weibull analysis.

**Version 1.0** · Windows · Dr Thanos Goulas

![Batch processing and Weibull analysis](docs/screenshots/batch-weibull.png)

## Download

1. Open **[Releases](../../releases/latest)** and download **`Biaxial Flexural Strength Calculator v1.0.zip`**.
2. Unzip it anywhere (Desktop, Documents or a USB stick). Nothing is installed.
3. Double-click **`Biaxial Flexural Strength Calculator v1.0.exe`**.

Windows SmartScreen may warn on the first start because the application is not code-signed: **More info → Run anyway**. Requires the Microsoft Edge WebView2 Runtime (included in Windows 11 and up-to-date Windows 10).

## Try it

[`3YSZ_Dataset.csv`](3YSZ_Dataset.csv): biaxial flexural strength of 30 standard 3Y-TZP specimens, piston-on-three-balls. Click the file, then **Download raw file** (⤓), and open it with **Open…** or drag it onto the window. Expected result: m = 10.37, σ₀ = 1061.63 MPa.

## Documentation

- [User guide](docs/USER_GUIDE.md): features, saving and opening measurements (CSV), Weibull analysis, export to Excel, Origin and MATLAB, formulas, notes on sample size
- [Changelog](CHANGELOG.md)
- For developers: [building](docs/BUILDING.md), [testing](docs/TESTING.md), [architecture](docs/ARCHITECTURE.md)

The calculations are unchanged from the earlier Python version (verified on 100,000 random and edge-case inputs).

## Citation

> Goulas, A. (2026). *Biaxial Flexural Strength Calculator* (Version 1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25218583

GitHub's **Cite this repository** button uses [CITATION.cff](CITATION.cff).

## Licence and contact

MIT License, © 2026 Dr Thanos Goulas; see [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Bug reports and suggestions: open an [issue](../../issues) or email **[thanosgoulas@outlook.com](mailto:thanosgoulas@outlook.com)**.
