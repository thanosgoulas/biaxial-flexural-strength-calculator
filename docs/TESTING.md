# Testing

All tests run the built page (`source/app/dist/index.html`) in Chromium, the engine behind Windows WebView2, with [Playwright](https://playwright.dev/python/). A simulated Windows bridge replaces the native file dialogs so that every saved file can be checked byte for byte.

## Setup

```
cd source/app && npm ci && npm run build && cd ..
cd tests
npm ci                              # axe-core (accessibility scanner), tsx (CSV file checks)
pip install -r requirements.txt   # includes openpyxl
python -m playwright install chromium
```

## Run everything

```
cd source/tests
python run_all.py          # about 6 minutes
python run_all.py --quick  # skips the maths comparison and random clicking
```

## Suites

| File | What it checks |
|---|---|
| `fuzz/` | **Maths against the Python version.** `gen.py` makes 20,000 random and edge-case inputs (single specimens in all units, Weibull batches of 0–1000 specimens including identical, zero, negative and extreme values, messy CSV text, number formatting). `run_py.py` runs them through the Python version calculation classes (copied verbatim into `source/legacy/legacy_engine.py`), `run_ts.ts` through the 2.0 engine, and `compare.py` requires the same numbers, the same error messages and byte-identical exported files. `run_all.py` repeats this with five random seeds (100,000 cases). |
| `ui_suite.py` | Main workflows: start-up state, results for all methods and units equal to the Python version, decimal commas, every validation message, Load example / Clear, Add to batch, the 3Y-TZP Weibull results, exported files identical to the Python version, excluding specimens, the Excel workbook (sheets and full-precision values, read back with openpyxl), the PNG and SVG plot images, clipboard copy, CSV import (including odd rows read exactly as 1.0 did), paste from Excel, manual entry, degenerate batches, setup files in both directions, damaged files, locked file on save, appearance settings, blocked browser storage, keyboard-only use. |
| `files_test.py` | Measurement and setup files (.csv): save / open round trips (table, ticks, results and exported files identical after re-opening, full numeric precision, geometry kept so editing a load still recalculates), the file read back with pandas, setup files in both directions, Save / Save as / Open / New and their shortcuts, the unsaved-changes questions, tables from other programs never overwritten, `.bfs` files from earlier builds, failed saves, thirteen kinds of damaged or hostile file, a 20,000-specimen file, crash recovery, settings kept by the app, and saving / opening in a normal browser. |
| `csv_test.ts` | The CSV reader and writer on their own: exact round trips for all three methods, tab-separated clipboard text, a table edited by hand in Excel, setup round trips, the Results and Plot data CSV files, files as written by European Excel (semicolons, decimal commas), MATLAB `writetable`, Origin (tab-separated, units row), kN columns, quoted fields, Mac line endings, 100,000 rows, the row limit, unreadable files and 3,000 random inputs. Run with `npx tsx --tsconfig ../app/tsconfig.json csv_test.ts`. |
| `realapp/run_realapp.py` | **The real desktop app**: the Neutralinojs wrapper (Linux build of the same wrapper as the Windows `.exe`), the real `bridge.js` and the built page in a virtual screen. Real window-close messages, real key presses, real native Save/Open dialogs, real files on disk and real process kills: closing with and without unsaved work, Cancel, Don't save, X twice, save / save in place / open, crash recovery after the process is killed, settings after a restart, two copies at once, 10 start/close cycles with no leftover process. Needs Xvfb, xdotool, zenity, libwebkit2gtk-4.1 and python-xlib; `run_all.py` runs it when they are installed. |
| `bridge_test.py` | The real `source/desktop/resources/js/bridge.js` against a simulated Neutralinojs: native save/open, file-type filters, cancelling, locked and unreadable files, links opening in the user's own apps, the close prompt, blocked reload/find/print keys, no browser right-click menu, drag-and-drop, and a helper that never connects. |
| `ui_deep.py` | Every screen and pop-up in six combinations of light/dark, colour theme, window size (1000×640 to 1920×1080) and text size: axe-core accessibility scan (no serious or critical issues), clipped text, sideways scrolling, pop-ups off-screen, tooltips covering input fields. Screenshots go to `source/tests/out/screens/`. |
| `stress.py` | A 500-specimen batch (fit, plot and table stay responsive; results match the Python version) and memory over 40 load/clear cycles. |
| `monkey.py` | Hundreds of random clicks, key presses and odd text per run, watching for page errors. |
| `make_screenshots.py` | Regenerates the README screenshots in `docs/screenshots/`. |

## Needs a real Windows PC

These cannot be checked in Chromium and should be tried once on Windows after each build:

1. The `.exe` starts by double-click (after SmartScreen's **More info → Run anyway**).
2. No `.tmp` folder appears next to the `.exe`.
3. **Save**, **Save setup…**, **Open…**, **Export** and **Import CSV** show the Windows dialogs; the saved measurement .csv opens in Excel with one row per specimen and opens again in the application with the same results; exported .csv / .xlsx files open correctly in Excel.
4. `%APPDATA%\BFS` holds `settings.json` (and `recovery.json` only while there is unsaved work); note any other folder the display engine (WebView2) creates under `%APPDATA%`.
5. Closing the window with unsaved work asks "Save changes…?"; Save, Don't save and Cancel each do what they say, and the window always closes after Save or Don't save.
6. Dragging a measurement or setup `.csv` onto the window opens it; a range copied in Excel pastes into the batch with Ctrl+V.
7. F5, Ctrl+R and the right-click menu do nothing outside text boxes.
8. The window remembers its size and position.
