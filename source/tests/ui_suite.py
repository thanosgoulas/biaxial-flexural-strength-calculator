"""Main workflows of the Biaxial Flexural Strength Calculator v1.0, checked against the original Python code."""
import asyncio, csv, io, json, math, re
from playwright.async_api import async_playwright
from common import *
import numpy as np
import run_py as V1  # the Python version code (calculation classes verbatim; dispatch/exports copied from BiaxialApp)

EX = (REPO / "3YSZ_Dataset.csv").read_text()


def v1_sigma(method, values, fu="N", lu="mm"):
    vals = V1.get_inputs_SI({k: float(v.replace(",", ".")) for k, v in values.items()}, fu, lu)
    return V1.calculate(method, vals)


def v1fmt(x):
    return f"{x:,.2f}"


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch()
        ctx, pg = await fresh(b)

        # ---------- start-up ----------
        rec("opens on Piston-on-three-balls (as the Python version)", await pg.get_by_role("radio", name=re.compile("Piston")).get_attribute("aria-checked") == "true")
        rec("starts blank with a 3-step guide", await pg.get_by_test_id("guide").count() == 1 and await pg.locator("#field-F").input_value() == "")
        rec("fixture presets are filled in (r1 = 6.2, r2 = 0.8 mm)", await pg.locator("#field-r1").input_value() == "6.2" and await pg.locator("#field-r2").input_value() == "0.8")
        rec("Add to batch is disabled until there is a result", await pg.get_by_role("button", name="Add to batch").is_disabled())

        # ---------- live results match the Python version ----------
        cases = [
            ("p3b", "Piston", {"F": "756", "h": "1.05", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"}, "N", "mm"),
            ("p3b", "Piston", {"F": "200", "h": "1.2", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"}, "N", "mm"),
            ("ror", "Ring", {"F": "1500", "h": "1.5", "nu": "0.27", "DL": "10.0", "DS": "20.0", "D": "25.0"}, "N", "mm"),
            ("ror", "Ring", {"F": "1.5", "h": "0.0015", "nu": "0.27", "DL": "0.010", "DS": "0.020", "D": "0.025"}, "kN", "m"),
            ("b3b", "Ball", {"F": "300", "h": "1.0", "f": "1.55"}, "N", "mm"),
            ("b3b", "Ball", {"F": "0.3", "h": "1", "f": "1.55"}, "kN", "mm"),
        ]
        for mid, mname, vals, fu, lu in cases:
            await method(pg, mname)
            await pg.get_by_role("radio", name=fu, exact=True).count()
            await pg.locator(f"[aria-label='Force unit'] >> text='{fu}'").click()
            await pg.locator(f"[aria-label='Length unit'] >> text='{lu}'").click()
            for k, v in vals.items():
                await field(pg, k, v)
            got = await result_text(pg)
            want = v1fmt(v1_sigma(mid, vals, fu, lu))
            rec(f"{mid} {fu}/{lu} {vals} → {want} MPa (the Python version)", got == want, f"got {got}")
        await pg.locator("[aria-label='Force unit'] >> text='N'").click()
        await pg.locator("[aria-label='Length unit'] >> text='mm'").click()

        # comma decimals
        await method(pg, "Piston")
        for k, v in {"F": "756", "h": "1,05", "nu": "0,28", "r1": "6,2", "r2": "0,8", "D": "13"}.items():
            await field(pg, k, v)
        rec("comma decimals accepted (1,05 = 1.05)", await result_text(pg) == "1,120.69", await result_text(pg))
        # method switching keeps each method's own values
        await method(pg, "Ring")
        rec("switching method shows that method's own fields", await pg.locator("#field-DL").count() == 1 and await pg.locator("#field-r1").count() == 0)
        await method(pg, "Piston")
        rec("switching back keeps the values typed for that method", await pg.locator("#field-h").input_value() == "1,05")

        # ---------- plain messages ----------
        await field(pg, "h", "1.2.3")
        r = await result_text(pg)
        rec("a typo is named in plain words", r.startswith("MSG:") and "1.2.3" in r and "not a number" in r, r)
        await field(pg, "h", "")
        r = await result_text(pg)
        rec("an unfinished input is a prompt, not an error", "Enter specimen thickness" in r, r)
        await field(pg, "h", "1.05"); await field(pg, "r1", "7")
        r = await result_text(pg)
        rec("the Python version validation kept: r1 must be smaller than r3", "Support radius r1 must be smaller than specimen radius r3." in r, r)
        await field(pg, "r1", "6.2"); await field(pg, "h", "0")
        r = await result_text(pg)
        rec("zero thickness: 'All dimensions must be positive.'", "All dimensions must be positive." in r, r)
        await field(pg, "h", "1e-200")
        r = await result_text(pg)
        rec("absurd values give a plain message instead of 'float division by zero'", "too extreme" in r, r)
        await method(pg, "Ring")
        for k, v in {"F": "100", "h": "1", "nu": "0.2", "DL": "20", "DS": "10", "D": "25"}.items():
            await field(pg, k, v)
        r = await result_text(pg)
        rec("ring-on-ring: D_L ≥ D_S message as in the Python version", "Load ring diameter D_L must be smaller than support ring diameter D_S." in r, r)
        await field(pg, "DL", "10"); await field(pg, "DS", "20"); await field(pg, "D", "15")
        r = await result_text(pg)
        rec("ring-on-ring: D_S > D message as in the Python version", "Support ring diameter D_S cannot exceed specimen diameter D." in r, r)
        await method(pg, "Ball")
        await field(pg, "F", "100"); await field(pg, "h", "1"); await field(pg, "f", "0")
        rec("B3B: f must be positive", "f-factor must be positive." in await result_text(pg))
        await field(pg, "f", "-1.5e400")
        rec("B3B: overflowing number is called not a number", "not a number" in await result_text(pg))

        await pg.locator("#field-f").focus()
        rec("focusing a box shows its explanation in the help line (never covers a box)", "Geometry factor" in await pg.get_by_test_id("field-help").inner_text() and "Börger" in await pg.get_by_test_id("field-help").inner_text())

        # Load example / Clear
        await method(pg, "Piston")
        await pg.get_by_role("button", name="Load example").click()
        rec("Load example fills the Python version defaults (σ = 226.99 MPa)", await result_text(pg) == v1fmt(v1_sigma("p3b", {"F": "200", "h": "1.2", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"})))
        await pg.get_by_role("button", name="Clear").click()
        rec("Clear empties the specimen values but keeps the fixture presets", await pg.locator("#field-F").input_value() == "" and await pg.locator("#field-r1").input_value() == "6.2")

        # ---------- Add to batch ----------
        await pg.get_by_role("button", name="Load example").click()
        await pg.get_by_role("button", name="Add to batch").click()
        await field(pg, "F", "300")
        await pg.get_by_role("button", name="Add to batch").click()
        await pg.wait_for_timeout(200)
        t = " | ".join(await toasts(pg))
        rec("Add to batch confirms with σ and the batch size", "226.99" in t and "2 specimens" in t, t)
        rec("the Batch tab shows the count", "2" in await pg.get_by_role("tab", name=re.compile("Batch")).inner_text())
        await go(pg, "Batch")
        rows = await grid_rows(pg)
        rec("batch rows carry force, strength and method (the Python version columns)", len(rows) == 2 and rows[0][2] == "200.00" and rows[0][3] == "226.99" and rows[0][4] == "Piston-on-3-balls" and await pg.locator("td [title='Piston-on-three-balls (ISO 6872)']").count() == 2, str(rows))
        k = await kpis(pg)
        s = [v1_sigma("p3b", {"F": "200", "h": "1.2", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"}), v1_sigma("p3b", {"F": "300", "h": "1.2", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"})]
        m, s0, n = V1.WeibullAnalysis.fit(s)
        rec("Weibull fits live once there are 2 specimens (matches the Python version)", k.get("Weibull modulus, m") == f"{m:.2f}" and k.get("Sample size, n") == "2", str(k))
        fc = pg.locator("[data-cell='force_N-1']")
        await fc.click(); await fc.fill("250"); await fc.press("Enter"); await pg.wait_for_timeout(300)
        rows = await grid_rows(pg)
        want = v1_sigma("p3b", {"F": "250", "h": "1.2", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"})
        rec("editing F of a calculator specimen recalculates its σ with the same geometry (Python version)", rows[0][3] == f"{want:.2f}", f"{rows[0][3]} vs {want:.2f}")
        rec("σ of a calculator specimen is not typed over (it follows F)", await pg.locator("[data-cell='sigma_MPa-1']").count() == 0)
        await pg.get_by_role("button", name="Clear all").click()
        ad = pg.get_by_role("alertdialog")
        rec("Clear all asks first and warns about unsaved changes", await ad.count() == 1 and "Changes since the last save will be lost" in await ad.inner_text())
        await ad.get_by_role("button", name="Remove all").click(); await pg.wait_for_timeout(200)
        rec("…and empties the batch", await pg.get_by_test_id("fit-message").count() == 1 and not await grid_rows(pg))

        # ---------- example dataset & exports identical to the Python version ----------
        await pg.get_by_role("button", name="Load example").click(); await pg.wait_for_timeout(300)
        k = await kpis(pg)
        strengths = [float(l.split(",")[0]) for l in EX.split()[1:]]
        m, s0, n = V1.WeibullAnalysis.fit(strengths)
        arr = np.asarray(strengths)
        want = {"Sample size, n": "30", "Weibull modulus, m": f"{m:.2f}", "Characteristic strength, σ₀": f"{s0:.2f}", "Mean strength": f"{arr.mean():.2f}", "Std. deviation": f"{arr.std(ddof=1):.2f}"}
        rec("3Y-TZP example: n, m, σ₀, mean, SD equal the Python version (30, 10.37, 1061.63, 1010.60, 122.19)", k == want, f"{k} vs {want}")
        rec("Weibull plot drawn with 30 points", await pg.locator("[data-testid=weibull-chart] .recharts-scatter-symbol").count() == 30)

        await export(pg, "Results (.csv)")
        await export(pg, "Plot data (.csv)")
        saved = await pg.evaluate("window.__saved")
        specs = [{"force_N": float(l.split(",")[1]), "sigma_MPa": float(l.split(",")[0]), "method": "Imported"} for l in EX.split()[1:]]
        labels = {"n": f"{n}", "m": f"{m:.2f}", "s0": f"{s0:.2f}", "smean": f"{arr.mean():.2f}", "sstd": f"{arr.std(ddof=1):.2f}"}
        rec("Export results: file identical to the Python version's", saved and saved[0]["name"] == "weibull_results.csv" and saved[0]["text"] == V1.results_csv(specs, labels), saved[0]["text"][:200] if saved else "nothing saved")
        rec("Export plot data: file identical to the Python version's (version label 1.0)", len(saved) > 1 and saved[1]["text"] == V1.plot_csv(strengths, m, s0), "")

        # Excel workbook: three sheets, numbers stored as numbers at full precision
        import base64, openpyxl
        await export(pg, "Excel workbook")
        x = (await pg.evaluate("window.__saved"))[-1]
        (OUT / "weibull_results.xlsx").write_bytes(base64.b64decode(x["b64"]))
        wb = openpyxl.load_workbook(OUT / "weibull_results.xlsx")
        sp, st, pdx = wb["Specimens"], wb["Weibull results"], wb["Plot data"]
        rows_x = list(sp.iter_rows(min_row=2, values_only=True))
        plot_v1 = V1.plot_csv(strengths, m, s0)
        rec("Excel export: sheets Specimens, Weibull results, Plot data", x["name"] == "weibull_results.xlsx" and wb.sheetnames == ["Specimens", "Weibull results", "Plot data"], str(wb.sheetnames))
        rec("Excel: 30 specimens with exact strengths and loads (numbers, not text)", len(rows_x) == 30 and all(abs(r[2] - specs[i]["sigma_MPa"]) == 0 and abs(r[1] - specs[i]["force_N"]) == 0 for i, r in enumerate(rows_x)), str(rows_x[:2]))
        stv = {r[0]: r[1] for r in st.iter_rows(min_row=2, values_only=True) if r[0]}
        rec("Excel: m and σ₀ equal the Python version at full precision", abs(stv["Weibull modulus m"] - m) < 1e-9 * m and abs(stv["Characteristic strength sigma_0 (MPa)"] - s0) < 1e-9 * s0 and stv["n (specimens in fit)"] == 30, str(stv))
        pr = list(pdx.iter_rows(min_row=2, values_only=True))
        lnx = sorted(np.log(strengths))
        rec("Excel: plot data (30 points + 100 fit-line points)", len([r for r in pr if r[0]]) == 30 and len([r for r in pr if r[6] is not None]) == 100 and abs(pr[0][3] - lnx[0]) < 1e-12, str(pr[0]))

        # plot as a picture
        await export(pg, "Image (.png)")
        pn = (await pg.evaluate("window.__saved"))[-1]
        png = base64.b64decode(pn["b64"])
        import struct
        w_, h_ = struct.unpack(">II", png[16:24])
        (OUT / "weibull_plot.png").write_bytes(png)
        rec("Plot image: PNG at print resolution (2400 × 1800 px)", pn["name"] == "weibull_plot.png" and png[:8] == b"\x89PNG\r\n\x1a\n" and (w_, h_) == (2400, 1800), f"{w_}x{h_}")
        await export(pg, "Vector image (.svg)")
        sv = (await pg.evaluate("window.__saved"))[-1]
        (OUT / "weibull_plot.svg").write_text(sv["text"])
        rec("Plot image: SVG with 30 points, the fit line and the m / σ₀ legend", sv["name"] == "weibull_plot.svg" and sv["text"].count("<circle") == 31 and "m = 10.37" in sv["text"] and "1061.63" in sv["text"], "")

        # leave two specimens out
        await pg.get_by_role("checkbox", name="Use specimen 15 in the fit").click()
        await pg.get_by_role("checkbox", name="Use specimen 30 in the fit").click()
        k = await kpis(pg)
        s2 = [v for i, v in enumerate(strengths) if i not in (14, 29)]
        m2, s02, n2 = V1.WeibullAnalysis.fit(s2)
        rec("unticked specimens are left out of the fit", k["Sample size, n"] == "28" and k["Weibull modulus, m"] == f"{m2:.2f}", str(k))
        await export(pg, "Results (.csv)")
        txt = (await pg.evaluate("window.__saved"))[-1]["text"]
        lines = txt.split("\r\n")
        rec("…and the results file then gets a 'Used in fit' column", lines[0].endswith(",Used in fit") and lines[15].endswith(",no") and lines[1].endswith(",yes"), lines[:2])

        # copy
        await pg.context.grant_permissions(["clipboard-read", "clipboard-write"])
        sc = await pg.evaluate("""() => { const v = document.querySelector('[data-slot=data-grid-scroll-area] [data-slot=scroll-area-viewport]');
            const t = document.querySelector('[data-slot=data-grid-scrollbar-thumb]'); const r0 = { h: v.clientHeight, sh: v.scrollHeight, thumb: t ? t.getBoundingClientRect().height : 0 };
            v.scrollTop = v.scrollHeight; return r0 }""")
        await pg.wait_for_timeout(250)
        last_ok = await pg.evaluate("""() => { const v = document.querySelector('[data-slot=data-grid-scroll-area] [data-slot=scroll-area-viewport]');
            const last = [...v.querySelectorAll('tbody tr')].at(-1).getBoundingClientRect(); const box = v.getBoundingClientRect(); const ok = last.bottom <= box.bottom + 1 && last.top >= box.top; v.scrollTop = 0; return ok }""")
        rec("30 specimens: the table scrolls in its own box with a visible scroll bar, and the last specimen can be reached", sc["h"] < sc["sh"] and sc["h"] <= 600 and sc["thumb"] > 20 and last_ok, str(sc))
        async def copy_item(name):
            await esc_menus(pg)
            await pg.get_by_role("button", name="Copy", exact=True).click()
            await pg.get_by_role("menuitem", name=name).click(); await pg.wait_for_timeout(200)
            return await pg.evaluate("navigator.clipboard.readText()")
        clip = await copy_item("Weibull results")
        rec("Copy → Weibull results: tab-separated (pastes into Excel as columns)", clip.startswith("#\tForce (N)\tStrength (MPa)\tMethod"), clip[:60])
        clip = await copy_item("Specimen table")
        lines_ = clip.split("\r\n")
        rec("Copy → Specimen table: header and one tab-separated row per specimen", lines_[0].startswith("Specimen\tForce_N\tStrength_MPa\tMethod\tUsed_in_fit") and len([l for l in lines_ if l]) == 31 and "\t0\t" in lines_[15], lines_[:2])
        table_clip = clip
        clip = await copy_item("Strengths only")
        vals = [l for l in clip.split("\r\n") if l]
        rec("Copy → Strengths only: one number per line (pastes into a MATLAB variable or Origin column)", len(vals) == 30 and all(re.fullmatch(r"[0-9.]+", v) for v in vals) and float(vals[0]) == strengths[0], vals[:3])

        # paste with Ctrl+V on the Batch tab
        async def paste(text):
            await esc_menus(pg)
            await pg.evaluate("t => { const dt = new DataTransfer(); dt.setData('text/plain', t); (document.activeElement || document.body).dispatchEvent(new ClipboardEvent('paste', { clipboardData: dt, bubbles: true, cancelable: true })) }", text)
            await pg.wait_for_timeout(250)
        k0 = await kpis(pg)
        await paste(table_clip)
        k = await kpis(pg)
        rec("Ctrl+V with the copied specimen table adds all 30 (unticked ones stay unticked: n 28 → 56)", k["Sample size, n"] == "56", str(k))
        await pg.locator("[data-sonner-toast] button", has_text="Undo").last.click(); await pg.wait_for_timeout(250)
        rec("Undo on the paste message takes them out again", await kpis(pg) == k0)
        await paste("733,42\n744,83\n")
        rows_ = await grid_rows(pg)
        rec("Ctrl+V of a column with comma decimals (European Excel) adds them", [r[3] for r in rows_[-2:]] == ["733.42", "744.83"], str(rows_[-2:]))
        await pg.locator("[data-sonner-toast] button", has_text="Undo").last.click(); await pg.wait_for_timeout(250)
        await paste("Load_N\tStrength_MPa\n450\t733.42\n")
        rows_ = await grid_rows(pg)
        rec("Ctrl+V of a table with headers in another order (F then σ) puts each in the right column", rows_[-1][2:4] == ["450.00", "733.42"], str(rows_[-1]))
        await pg.locator("[data-sonner-toast] button", has_text="Undo").last.click(); await pg.wait_for_timeout(250)
        await clear_toasts(pg)
        await paste("hello world")
        rec("Ctrl+V of text without numbers says so and changes nothing", any("Nothing to add" in t for t in await toasts(pg)) and await kpis(pg) == k0)
        await pg.locator("[data-cell='sigma_MPa-1']").click()
        await paste("999")
        rec("Ctrl+V inside a table cell is left to the cell (no rows added)", await kpis(pg) == k0)
        await pg.keyboard.press("Escape")

        # ratings: 3Y-TZP has m = 10.37 and n = 28 (two unticked) at this point
        rt = await pg.evaluate("Object.fromEntries([...document.querySelectorAll('[data-kpi]')].map(d => [d.dataset.kpi, d.dataset.rating || '']))")
        rec("Weibull modulus 10.37 rated Good; 28 specimens rated Acceptable (ASTM C1161: 30)", rt["Weibull modulus, m"] == "good" and rt["Sample size, n"] == "acceptable", str(rt))
        await pg.get_by_role("checkbox", name="Use specimen 15 in the fit").click()
        await pg.get_by_role("checkbox", name="Use specimen 30 in the fit").click()
        rt = await pg.evaluate("Object.fromEntries([...document.querySelectorAll('[data-kpi]')].map(d => [d.dataset.kpi, d.dataset.rating || '']))")
        rec("all 30 back in: sample size rated Good", rt["Sample size, n"] == "good", str(rt))
        chip = await pg.locator("[data-kpi='Weibull modulus, m'] [data-testid=rating]").inner_text()
        rec("the rating is written in words next to the colour", chip.strip() == "Good", chip)

        # edit a strength in the table (imported row): fit updates live, matches the Python version
        cell = pg.locator("[data-cell='sigma_MPa-1']")
        await cell.click(); await cell.fill("700"); await pg.wait_for_timeout(700)
        s3 = [700.0] + strengths[1:]
        m3, s03, n3 = V1.WeibullAnalysis.fit(s3)
        k = await kpis(pg)
        rec("typing a new strength in the table refits live (no Enter needed)", k["Weibull modulus, m"] == f"{m3:.2f}" and k["Characteristic strength, σ₀"] == f"{s03:.2f}", f"{k} vs {m3:.2f}")
        rt = await pg.evaluate("document.querySelector('[data-kpi=\"Weibull modulus, m\"]').dataset.rating")
        rec(f"…and the rating follows (m = {m3:.2f} → {'acceptable' if 5 <= m3 < 10 else 'good' if m3 >= 10 else 'poor'})", rt == ("acceptable" if 5 <= m3 < 10 else "good" if m3 >= 10 else "poor"), rt)
        await cell.fill("abc"); await pg.wait_for_timeout(500)
        rec("a typo in a table cell is marked and changes nothing", await cell.get_attribute("aria-invalid") == "true" and (await kpis(pg))["Weibull modulus, m"] == f"{m3:.2f}")
        await cell.press("Escape"); await pg.wait_for_timeout(200)
        rec("Escape puts the shown value back", await cell.input_value() == "700.00", await cell.input_value())
        fc = pg.locator("[data-cell='force_N-2']")
        await fc.click(); await fc.fill("1000,5"); await fc.press("Enter")
        try:
            await pg.wait_for_function("document.querySelector(\"[data-cell='force_N-2']\").value === '1000.50'", timeout=2000)
        except Exception:
            pass
        rec("loads can be edited too (decimal comma accepted)", await fc.input_value() == "1000.50", await fc.input_value())
        await fc.click(); await pg.wait_for_timeout(100); await pg.keyboard.type("10"); await pg.wait_for_timeout(800); await pg.keyboard.type("05")
        rec("pausing while typing in a cell doesn't lose what was typed (10, pause, 05 → 1005)", await fc.input_value() == "1005", await fc.input_value())
        await pg.keyboard.press("Enter"); await pg.wait_for_timeout(300)
        await fc.click(); await pg.keyboard.type("1000,5"); await pg.keyboard.press("Enter"); await pg.wait_for_timeout(400)
        rec("Enter right after typing leaves the cell (the cursor isn't pulled back)", await pg.evaluate("document.activeElement.dataset.cell") != "force_N-2" and await fc.input_value() == "1000.50", await fc.input_value())

        # remove one row
        await pg.get_by_role("button", name="Remove specimen 1", exact=True).click(); await pg.wait_for_timeout(150)
        rec("removing a row renumbers the batch", len(await grid_rows(pg)) == 29)
        # sort
        await pg.get_by_role("button", name=re.compile("σ \\(MPa\\)")).first.click(); await pg.wait_for_timeout(150)
        hdr_menu = await pg.get_by_role("menu").count()
        if hdr_menu:
            items = pg.get_by_role("menuitem").filter(has_text=re.compile("Asc"))
            if await items.count(): await items.first.click()
            else: await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(150)
        await ctx.close()

        # ---------- import CSV, paste, manual ----------
        ctx, pg = await fresh(b)
        await go(pg, "Batch")
        await pg.evaluate(f"window.__openQueue.push({{name: '3YSZ_Dataset.csv', text: {json.dumps(EX)}}})")
        await add_menu(pg, "Import CSV")
        rec("Import CSV asks for a CSV file and imports 30 rows", await pg.evaluate("window.__lastOpenKind") == "csv" and len(await grid_rows(pg)) == 30)
        rec("import confirms the count", any("Added 30 specimens from 3YSZ_Dataset.csv" in t for t in await toasts(pg)))
        await pg.evaluate("window.__openQueue.push({name: 'junk.csv', text: 'a,b\\nc,d\\n'})")
        await add_menu(pg, "Import CSV")
        rec("a CSV without numbers is refused with a plain message", any("Couldn't import junk.csv" in t and "No strength values were found" in t for t in await toasts(pg)))
        v1rows = V1.import_csv("Strength,Load\n965.66,848.05\n\n1e3,abc\n  12.5 \nx,1\n1_000,2\n")
        await pg.evaluate("window.__openQueue.push({name: 'odd.csv', text: 'Strength,Load\\n965.66,848.05\\n\\n1e3,abc\\n  12.5 \\nx,1\\n1_000,2\\n'})")
        await add_menu(pg, "Import CSV")
        rows = await grid_rows(pg)
        rec("odd CSV rows read exactly as the Python version did (headers skipped, bad loads → 0)", len(rows) == 30 + len(v1rows) and [r[3] for r in rows[30:]] == [f"{s:.2f}" for f_, s in v1rows], str([r[3] for r in rows[30:]]))
        await add_menu(pg, "Paste from Excel")
        dlg = pg.get_by_role("dialog")
        await dlg.locator("textarea").fill("Strength\tLoad\n1000,5\t850\n1100.2\t900\n\nabc\n")
        rec("paste dialog reads the header and comma decimals, and counts rows", "2 specimens found." in await pg.get_by_test_id("paste-summary").inner_text(), await pg.get_by_test_id("paste-summary").inner_text())
        await dlg.get_by_role("button", name=re.compile("^Add 2")).click(); await pg.wait_for_timeout(200)
        rows = await grid_rows(pg)
        rec("pasted values added (decimal comma read in a tab-separated paste)", rows[-2][3] == "1000.50" and rows[-1][3] == "1100.20" and rows[-1][2] == "900.00", str(rows[-2:]))
        await add_menu(pg, "Add one specimen")
        dlg = pg.get_by_role("dialog")
        await dlg.locator("input").nth(0).fill("987,6"); await dlg.get_by_role("button", name="Add").click(); await pg.wait_for_timeout(200)
        rows = await grid_rows(pg)
        rec("manual entry adds a 'Manual entry' row with F = 0 (as the Python version)", rows[-1][3] == "987.60" and rows[-1][2] == "0.00" and "Manual entry" in rows[-1][4], str(rows[-1]))
        # all identical / non-positive
        await pg.get_by_role("button", name="Clear all").click(); await pg.get_by_role("alertdialog").get_by_role("button", name="Remove all").click()
        await add_menu(pg, "Paste from Excel")
        await pg.get_by_role("dialog").locator("textarea").fill("900\n900\n900\n")
        await pg.get_by_role("dialog").get_by_role("button", name=re.compile("^Add 3")).click(); await pg.wait_for_timeout(200)
        msg = await pg.get_by_test_id("fit-message").inner_text() if await pg.get_by_test_id("fit-message").count() else ""
        rec("identical strengths: plain message instead of 'nan'", "identical" in msg, msg)
        await add_menu(pg, "Paste from Excel")
        await pg.get_by_role("dialog").locator("textarea").fill("0\n-5\n1000\n")
        await pg.get_by_role("dialog").get_by_role("button", name=re.compile("^Add 3")).click(); await pg.wait_for_timeout(200)
        body = await pg.locator("main").inner_text()
        rec("zero/negative strengths are flagged (left out of fit, counted in mean as the Python version)", "zero or negative" in body, "")
        k = await kpis(pg)
        allv = [900.0, 900.0, 900.0, 0.0, -5.0, 1000.0]
        m, s0, n = V1.WeibullAnalysis.fit(allv)
        rec("…and the numbers still match the Python version", k["Weibull modulus, m"] == f"{m:.2f}" and k["Mean strength"] == f"{np.mean(allv):.2f}" and k["Sample size, n"] == str(n), str(k))
        await ctx.close()

        # ---------- setup files; the Python version's .json setups still open ----------
        ctx, pg = await fresh(b)
        await method(pg, "Ring")
        for k_, v in {"F": "1500", "h": "1.5", "nu": "0.27", "DL": "10", "DS": "20", "D": "25"}.items():
            await field(pg, k_, v)
        await pg.locator("[aria-label='Length unit'] >> text='m'").click()
        await file_menu(pg, "Save setup")
        s = (await pg.evaluate("window.__saved"))[-1]
        t = list(csv.reader(io.StringIO(s["text"].lstrip("\ufeff"))))
        rec("Save setup writes a setup table (.csv) with the method, units and fixture", s["name"] == "setup_ring_on_ring.csv" and ["General", "Length unit", "m", "", "unit_length"] in t and ["Ring-on-ring", "Support ring diameter DS", "20", "m", "ror.DS"] in t, str(t[:8]))
        v1file = json.dumps({"app": "BiaxialStrengthCalculator", "version": 1, "test_method": "Piston-on-three-balls (ISO 6872)", "unit_force": "kN", "unit_length": "mm",
                             "parameters": {"F": "0.756", "h": "1.05", "nu": "0.28", "r1": "6.2", "r2": "0.8", "D": "13.0"}}, indent=2)
        await pg.evaluate(f"window.__openQueue.push({{name: 'biaxial_setup.json', text: {json.dumps(v1file)}}})")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(300)
        rec("a setup file from the Python version opens (method, units, values)", await pg.get_by_role("radio", name=re.compile("Piston")).get_attribute("aria-checked") == "true" and await result_text(pg) == "1,120.69", await result_text(pg))
        await pg.evaluate("window.__openQueue.push({name: 'x.json', text: '{not json'})")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(300)
        rec("a damaged file gives a plain message", any("Couldn't open x.json" in t and "isn't a Biaxial strength file" in t for t in await toasts(pg)), str(await toasts(pg)))
        await pg.evaluate("window.__openQueue.push({name: 'other.json', text: JSON.stringify({test_method: 'Ball-on-three-balls (B3B)', parameters: {F: 10, h: '1', f: '1.5', zzz: 1}})})")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(300)
        rec("a JSON from elsewhere loads what matches and says so", await pg.get_by_role("radio", name=re.compile("Ball")).get_attribute("aria-checked") == "true" and any("not made by this calculator" in t for t in await toasts(pg)))
        await pg.evaluate("window.__saveFail = {code: 'NE_FS_FILWRER', message: 'Unable to write file'}")
        await file_menu(pg, "Save as")
        rec("a locked file on save gives a specific message", any("Couldn't save the file" in t and "open in another program" in t for t in await toasts(pg)))
        await pg.evaluate("window.__saveFail = null; window.__saveCancel = true"); await clear_toasts(pg)
        n0 = len(await pg.evaluate("window.__saved"))
        await file_menu(pg, "Save as")
        rec("cancelling Save as writes nothing and says nothing", len(await pg.evaluate("window.__saved")) == n0 and not await toasts(pg))
        await ctx.close()

        # ---------- appearance ----------
        ctx, pg = await fresh(b)
        await pg.get_by_role("button", name="Appearance").click()
        await pg.get_by_role("switch", name="Dark mode").click()
        await pg.get_by_role("radio", name="Indigo").click()
        await pg.get_by_role("radio", name="Large", exact=True).click() if await pg.get_by_role("radio", name="Large", exact=True).count() else await pg.get_by_text("Large", exact=True).click()
        st = await pg.evaluate("() => ({dark: document.documentElement.classList.contains('dark'), accent: document.documentElement.dataset.accent, size: document.documentElement.dataset.size, fs: getComputedStyle(document.documentElement).fontSize})")
        rec("dark mode, colour theme and text size apply at once", st == {"dark": True, "accent": "indigo", "size": "large", "fs": "17px"}, str(st))
        await pg.reload(); await pg.wait_for_timeout(300)
        st2 = await pg.evaluate("() => ({dark: document.documentElement.classList.contains('dark'), accent: document.documentElement.dataset.accent})")
        rec("appearance is remembered after restart", st2 == {"dark": True, "accent": "indigo"}, str(st2))
        await ctx.close()
        ctx, pg = await fresh(b, storage_broken=True)
        await pg.get_by_role("button", name="Load example").click()
        rec("blocked/full browser storage: app still works", await result_text(pg) == "226.99" and not pg.errs, str(pg.errs[:2]))
        await ctx.close()

        # ---------- keyboard only ----------
        ctx, pg = await fresh(b)
        await pg.get_by_role("radio", name=re.compile("Piston")).focus()
        await pg.keyboard.press("ArrowRight")
        rec("method cards work with arrow keys", await pg.get_by_role("radio", name=re.compile("Ring")).get_attribute("aria-checked") == "true")
        await pg.wait_for_timeout(150)  # the newly chosen card takes the cursor on the next screen refresh
        await pg.keyboard.press("Tab")
        rec("Tab moves from the method switch to the first input", await pg.evaluate("document.activeElement.id === 'field-F'"))
        await pg.locator("#field-F").focus()
        await pg.keyboard.type("1500"); await pg.keyboard.press("Tab"); await pg.keyboard.type("1.5"); await pg.keyboard.press("Tab")
        rec("typing and Tab through fields", await pg.locator("#field-h").input_value() == "1.5")
        await ctx.close()

        # no browser native downloads in tests: all saves through bridge
        ctx, pg = await fresh(b, native=False)
        async with pg.expect_download() as dl:
            await pg.get_by_role("button", name="Load example").click()
            await pg.get_by_role("button", name="Save", exact=True).click()
        d = await dl.value
        rec("in a normal browser, Save downloads biaxial_strength.csv", d.suggested_filename == "biaxial_strength.csv")
        rec("no page errors anywhere in this suite", not pg.errs, str(pg.errs[:3]))
        await ctx.close()
        await b.close()
    summary()

asyncio.run(main())
