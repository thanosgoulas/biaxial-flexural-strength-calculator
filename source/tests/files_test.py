"""Measurement and setup files (.csv): save / open round trips, files from other programs, unsaved-changes questions,
shortcuts, earlier .bfs files, damaged and hostile files, very large files, and crash recovery."""
import asyncio, csv, io, json, re, time
from playwright.async_api import async_playwright
from common import *

EX = (REPO / "3YSZ_Dataset.csv").read_text()
HEADER = ["Specimen", "Force_N", "Strength_MPa", "Method", "Used_in_fit", "Thickness_mm", "Diameter_mm", "Poisson_ratio",
          "Support_radius_mm", "Piston_radius_mm", "Load_ring_diameter_mm", "Support_ring_diameter_mm", "Geometry_factor"]


def table(text):
    return list(csv.reader(io.StringIO(text.lstrip("\ufeff"))))


async def saved(pg):
    return await pg.evaluate("window.__saved")


async def open_text(pg, name, text, button="Open…"):
    await pg.evaluate(f"window.__openQueue.push({{name: {json.dumps(name)}, path: 'C:/data/' + {json.dumps(name)}, text: {json.dumps(text)}}})")
    await pg.get_by_role("button", name=button).click()
    await pg.wait_for_timeout(350)


async def state(pg):
    """What the person sees: KPIs, the table and the file status."""
    await go(pg, "Batch")
    k = await kpis(pg)
    rows = await grid_rows(pg)
    checks = await pg.evaluate("[...document.querySelectorAll('tbody [role=checkbox]')].map(c => c.getAttribute('aria-checked'))")
    return {"k": k, "rows": [r[1:5] for r in rows], "checks": checks}


async def status(pg):
    return await pg.locator("[data-testid=file-status]").inner_text()


async def answer(pg, button):
    ad = pg.get_by_role("alertdialog")
    await ad.get_by_role("button", name=button, exact=True).click()
    await pg.wait_for_timeout(300)


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch()

        # ---------- round trip: everything comes back exactly ----------
        ctx, pg = await fresh(b)
        await pg.evaluate(f"window.__openQueue.push({{name: '3YSZ_Dataset.csv', text: {json.dumps(EX)}}})")
        await go(pg, "Batch"); await add_menu(pg, "Import CSV")
        await pg.get_by_role("checkbox", name="Use specimen 4 in the fit").click()
        await pg.get_by_role("checkbox", name="Use specimen 9 in the fit").click()
        await go(pg, "Calculator"); await method(pg, "Ring")
        for k_, v in {"F": "1500", "h": "1.5", "nu": "0.27", "DL": "10", "DS": "20", "D": "25"}.items():
            await field(pg, k_, v)
        await pg.get_by_role("button", name="Add to batch").click()
        await method(pg, "Piston"); await pg.get_by_role("button", name="Load example").click()
        await pg.locator("[aria-label='Force unit'] >> text='kN'").click()
        await field(pg, "F", "0.21")
        await pg.get_by_role("button", name="Add to batch").click()
        await go(pg, "Batch")
        c = pg.locator("[data-cell='sigma_MPa-3']"); await c.click(); await c.fill("1234.56789012345"); await c.press("Enter"); await pg.wait_for_timeout(300)
        before = await state(pg)
        await export(pg, "Results (.csv)"); await export(pg, "Plot data (.csv)")
        exports_before = [x["text"] for x in (await saved(pg))[-2:]]
        st = await status(pg)
        rec("unsaved work is marked in the header", "Untitled" in st and "unsaved" in st, st)
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(400)
        f = (await saved(pg))[-1]
        t = table(f["text"])
        rec("Ctrl+S on new work asks where (Save as) and writes biaxial_strength.csv", f["name"] == "biaxial_strength.csv", f["name"])
        rec("the file is a real CSV table: one header row, one row per specimen", t[0] == HEADER and len(t) == 33, f"{t[0]} {len(t)}")
        import base64
        rec("the file starts with a UTF-8 mark so Excel reads it correctly", base64.b64decode(f["b64"])[:3] == b"\xef\xbb\xbf")
        rec("strengths are kept at full precision", t[3][2] == "1234.56789012345", t[3][2])
        rec("which specimens are used in the fit (1/0)", t[4][4] == "0" and t[9][4] == "0" and t[1][4] == "1")
        rec("each calculator specimen's geometry is in mm", t[31][3].startswith("Ring-on-Ring") and t[31][5:13] == ["1.5", "25", "0.27", "", "", "10", "20", ""], str(t[31]))
        rec("a load typed in kN is stored in N", t[32][1] == "210", t[32][1])
        try:
            import pandas as pd
            df = pd.read_csv(io.StringIO(f["text"].lstrip("\ufeff")))
            rec("pandas (as MATLAB / Origin import) reads numeric columns", list(df.columns) == HEADER and df["Strength_MPa"].dtype.kind == "f" and df["Used_in_fit"].sum() == 30)
        except ImportError:
            pass
        st = await status(pg)
        rec("after saving, the header shows the file name and no unsaved mark", "biaxial_strength.csv" in st and "unsaved" not in st, st)
        await go(pg, "Calculator"); await field(pg, "h", "1.3")
        rec("changing the Calculator inputs doesn't mark the measurements unsaved", "unsaved" not in await status(pg))
        await field(pg, "h", "1.2")
        # New: nothing unsaved → no question; the Calculator set-up is kept
        await file_menu(pg, "New measurements")
        rec("New after saving clears the specimens without asking", await pg.get_by_role("alertdialog").count() == 0 and (await state(pg))["rows"] == [])
        await go(pg, "Calculator")
        rec("New keeps the Calculator set-up", await pg.locator("#field-r1").input_value() == "6.2" and await pg.locator("#field-h").input_value() == "1.2")
        await open_text(pg, "biaxial_strength.csv", f["text"])
        after = await state(pg)
        rec("re-opened: table, ticks and Weibull results identical", after == before, f"{after['k']} vs {before['k']}")
        await export(pg, "Results (.csv)"); await export(pg, "Plot data (.csv)")
        exports_after = [x["text"] for x in (await saved(pg))[-2:]]
        rec("re-opened: exported files byte-identical to before saving", exports_after == exports_before)
        c = pg.locator("[data-cell='force_N-32']"); await c.click(); await c.fill("0.3"); await c.press("Enter"); await pg.wait_for_timeout(300)
        rows = await grid_rows(pg)
        rec("re-opened: editing a calculator specimen's load still recalculates its strength", rows[31][3] != "226.99" and rows[31][2] == "0.30", str(rows[31]))
        n0 = len(await pg.evaluate("window.__writes"))
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(300)
        w = await pg.evaluate("window.__writes")
        rec("Ctrl+S on an opened measurement file saves straight back to it", len(w) == n0 + 1 and w[-1]["path"] == "C:/data/biaxial_strength.csv" and table(w[-1]["text"])[32][1] == "0.3")

        # ---------- setup file ----------
        await go(pg, "Calculator"); await method(pg, "Ring")
        await pg.locator("[aria-label='Length unit'] >> text='m'").click()
        for k_, v in {"h": "0,0015", "nu": "0.27", "DL": "0.01", "DS": "0.02", "D": "0.025"}.items():
            await field(pg, k_, v)
        await file_menu(pg, "Save setup")
        s = (await saved(pg))[-1]
        ts = table(s["text"])
        rec("Save setup writes setup_ring_on_ring.csv", s["name"] == "setup_ring_on_ring.csv", s["name"])
        rec("the setup file is a readable table: section, setting, value, unit", ts[0] == ["Section", "Setting", "Value", "Unit", "Key"] and ["General", "Test method", "Ring-on-Ring (ASTM C1499)", "", "method"] in ts and ["Ring-on-ring", "Specimen thickness h", "0,0015", "m", "ror.h"] in ts, str(ts[:6]))
        rec("the setup holds all three methods but not the failure load", any(r[4] == "p3b.r1" for r in ts) and any(r[4] == "b3b.f" for r in ts) and not any(r[4].endswith(".F") for r in ts))
        rows_before = (await state(pg))["rows"]
        await file_menu(pg, "New measurements")
        if await pg.get_by_role("alertdialog").count(): await answer(pg, "Don't save")
        await go(pg, "Calculator"); await method(pg, "Piston"); await pg.locator("[aria-label='Length unit'] >> text='mm'").click()
        await field(pg, "r1", "9")
        await pg.evaluate("document.querySelector('[data-testid=file-status]') && 0")
        await open_text(pg, "setup_ring_on_ring.csv", s["text"])
        await go(pg, "Calculator")
        ok_ = await pg.locator("[aria-checked=true][role=radio]").first.inner_text()
        rec("opening a setup file restores method, units and inputs", "Ring" in ok_ and await pg.locator("#field-h").input_value() == "0,0015" and await pg.locator("#field-DS").input_value() == "0.02", ok_)
        await method(pg, "Piston")
        rec("…including the other methods' inputs", await pg.locator("#field-r1").input_value() == "6.2")
        rec("opening a setup file doesn't touch the specimens", (await state(pg))["rows"] == [] and rows_before != [])
        rec("no page errors (round trips)", not pg.errs, str(pg.errs[:2]))
        await ctx.close()

        # ---------- unsaved-changes questions ----------
        ctx, pg = await fresh(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.keyboard.press("Control+n"); await pg.wait_for_timeout(300)
        ad = pg.get_by_role("alertdialog")
        rec("Ctrl+N with unsaved work asks first", await ad.count() == 1 and "before starting a new one" in await ad.inner_text())
        await answer(pg, "Cancel")
        rec("Cancel keeps everything", len((await state(pg))["rows"]) == 1)
        await pg.keyboard.press("Control+n"); await pg.wait_for_timeout(300)
        await answer(pg, "Save")
        rec("Save then New: the work is saved first", len(await saved(pg)) == 1 and (await state(pg))["rows"] == [])
        await go(pg, "Calculator"); await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.evaluate("window.__saveCancel = true")
        await pg.keyboard.press("Control+n"); await pg.wait_for_timeout(300)
        await answer(pg, "Save"); await pg.wait_for_timeout(200)
        rec("Save then New with the Save dialog cancelled: nothing is thrown away", len((await state(pg))["rows"]) == 1)
        await pg.evaluate("window.__saveCancel = false")
        await pg.keyboard.press("Control+n"); await pg.wait_for_timeout(300)
        await answer(pg, "Don't save")
        rec("Don't save then New: the specimens are cleared", (await state(pg))["rows"] == [])
        # Ctrl+O on a file from another program, then Ctrl+S must not overwrite it
        await pg.evaluate(f"window.__openQueue.push({{name: 'origin.csv', path: 'C:/data/origin.csv', text: 'Strength\\tLoad\\nMPa\\tN\\n733.42\\t450.5\\n744.83\\t457\\n'}})")
        await pg.keyboard.press("Control+o"); await pg.wait_for_timeout(400)
        rec("Ctrl+O opens a table from another program (here Origin, tab-separated with a units row)", [r[2] for r in (await state(pg))["rows"]] == ["733.42", "744.83"] and "origin.csv" in await status(pg))
        rec("the toast says Save won't change the original", any("isn't changed" in t for t in await toasts(pg)))
        n = len(await saved(pg)); nw = len(await pg.evaluate("window.__writes"))
        await go(pg, "Calculator"); await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(300)
        rec("Ctrl+S on someone else's file asks for a name instead of writing over it", len(await saved(pg)) == n + 1 and len(await pg.evaluate("window.__writes")) == nw and (await saved(pg))[-1]["name"] == "origin.csv")
        await pg.keyboard.press("Control+Shift+s"); await pg.wait_for_timeout(300)
        rec("Ctrl+Shift+S always asks where (Save as)", len(await saved(pg)) == n + 2)
        await pg.evaluate("window.__writeFail = {message: 'Access is denied'}")
        await go(pg, "Calculator"); await pg.get_by_role("button", name="Add to batch").click(); await clear_toasts(pg)
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(300)
        rec("a failed save (e.g. the file is open in Excel) says so and keeps the work marked unsaved", any("Couldn't save" in t and "Excel" in t for t in await toasts(pg)) and "unsaved" in await status(pg))
        rec("no page errors (questions and shortcuts)", not pg.errs, str(pg.errs[:2]))
        await ctx.close()

        # ---------- a .bfs file from an earlier 1.0 build ----------
        ctx, pg = await fresh(b)
        bfs = {"app": "BiaxialStrengthCalculator", "version": 1, "file_format": 2, "test_method": "Ball-on-three-balls (B3B)", "parameters": {"F": "300", "h": "1", "f": "1.55"},
               "inputs": {"ror": {"DS": "20"}, "p3b": {"r1": "7"}, "b3b": {"F": "300", "h": "1", "f": "1.55"}},
               "specimens": [{"force_N": 1, "strength_MPa": 500, "method": "x", "used_in_fit": True}, {"force_N": 2, "strength_MPa": 600, "method": "x", "used_in_fit": False}]}
        await open_text(pg, "old.bfs", json.dumps(bfs))
        st_ = await state(pg)
        rec("an earlier .bfs file still opens: specimens and ticks", [r[2] for r in st_["rows"]] == ["500.00", "600.00"] and st_["checks"] == ["true", "false"])
        await go(pg, "Calculator")
        rec("…and its Calculator inputs", await pg.locator("#field-h").input_value() == "1" and await pg.locator("#field-f").input_value() == "1.55")
        await go(pg, "Batch")
        c = pg.locator("[data-cell='sigma_MPa-1']"); await c.click(); await c.fill("510"); await c.press("Enter"); await pg.wait_for_timeout(300)
        nw = len(await pg.evaluate("window.__writes"))
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(300)
        rec("Save after opening a .bfs asks for a .csv name (the .bfs is left as it was)", (await saved(pg))[-1]["name"] == "old.csv" and len(await pg.evaluate("window.__writes")) == nw)
        await ctx.close()

        # ---------- damaged, odd and hostile files: never a crash, always a plain answer ----------
        bad_files = {
            "empty.csv": "",
            "header only.csv": "Strength_MPa,Force_N\r\n",
            "binary.csv": "\x00\x01\x02PK\x03\x04\x89PNG",
            "json inside.csv": json.dumps({"a": 1}),
            "words.csv": "hello\nworld\n",
            "cut short.csv": ",".join(HEADER) + "\r\n1,450,733.42,Piston-on-three-balls (ISO 6872),1,1.2,13,0.28,6.2,0.8,,,\r\n2,457,74",
            "odd values.csv": "Strength_MPa,Force_N,Used_in_fit,Method\n965.5,848,1,\n,1,1,\nabc,2,1,\n1e999,3,1,\n-5,4,1,\n1000,5,no,\n1100,6,yes,12345\n",
            "hostile.csv": 'Strength_MPa,Method\n900,"<img src=x onerror=window.__xss=1>"\n901,<script>window.__xss=1</script>\n',
            "semicolons.csv": "Force (N);Strength (MPa)\r\n450,5;733,42\r\n",
            "empty.bfs": "",
            "cut short.bfs": json.dumps({"app": "BiaxialStrengthCalculator", "specimens": [{"strength_MPa": 900}] * 50})[:300],
            "wrong types.bfs": json.dumps({"app": 5, "test_method": ["a"], "unit_force": "lbf", "parameters": [1, 2], "inputs": "x", "specimens": [{"strength_MPa": 950}]}),
            "setup with nothing known.csv": "Section,Setting,Value,Unit,Key\nGeneral,Colour,blue,,colour\n",
        }
        ctx, pg = await fresh(b)
        for label, text in bad_files.items():
            await clear_toasts(pg)
            await open_text(pg, label, text)
            if await pg.get_by_role("alertdialog").count():
                await answer(pg, "Don't save")
            t = " | ".join(await toasts(pg))
            alive = await pg.locator("header").count() == 1
            rec(f"odd file ({label}): app keeps working and says what happened", alive and bool(t) and not pg.errs, t[:150] + " " + str(pg.errs[:1]))
        await open_text(pg, "odd values.csv", bad_files["odd values.csv"])
        if await pg.get_by_role("alertdialog").count():
            await answer(pg, "Don't save")
        st_ = await state(pg)
        sig = [r[2] for r in st_["rows"]]
        rec("odd values: readable strengths kept, unreadable rows left out and counted", sig == ["965.50", "-5.00", "1000.00", "1100.00"] and any("3 rows without a readable strength" in t for t in await toasts(pg)), str(sig) + str(await toasts(pg)))
        rec("Used_in_fit 'no' is read as not used", st_["checks"] == ["true", "true", "false", "true"], str(st_["checks"]))
        await open_text(pg, "hostile.csv", bad_files["hostile.csv"])
        if await pg.get_by_role("alertdialog").count():
            await answer(pg, "Don't save")
        rec("hostile text is shown as text and never runs", await pg.evaluate("window.__xss === undefined") and len((await state(pg))["rows"]) == 2)
        await ctx.close()

        # ---------- a very large file ----------
        ctx, pg = await fresh(b)
        import random
        random.seed(11)
        big = "\ufeff" + ",".join(HEADER) + "\r\n" + "".join(f"{i + 1},{800 + i % 300},{round(1000 * random.weibullvariate(1, 11), 3)},Imported,1,,,,,,,,\r\n" for i in range(20000))
        t0 = time.time()
        await open_text(pg, "big.csv", big)
        await go(pg, "Batch")
        await pg.wait_for_function("document.querySelector('[data-kpi=\"Sample size, n\"]').dataset.kpiValue === '20000'", timeout=30000)
        dt = time.time() - t0
        rec(f"a 20,000-specimen file opens and fits in {dt:.1f} s (< 10 s)", dt < 10)
        c = pg.locator("[data-cell='sigma_MPa-1']"); await c.click(); await c.fill("999"); await c.press("Enter"); await pg.wait_for_timeout(300)
        t0 = time.time()
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(200)
        await pg.wait_for_function("window.__writes.length > 0", timeout=20000)
        w = (await pg.evaluate("window.__writes"))[-1]["text"]
        rec(f"…and saves straight back to the file in {time.time() - t0:.1f} s", len(table(w)) == 20001 and table(w)[1][2] == "999")
        rec("no page errors (large file)", not pg.errs, str(pg.errs[:2]))
        await ctx.close()

        # ---------- crash recovery ----------
        ctx, pg = await fresh(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await field(pg, "F", "300"); await pg.get_by_role("button", name="Add to batch").click()
        await pg.wait_for_timeout(2600)
        store = await pg.evaluate("window.__store")
        rec("unsaved work is copied for recovery within a few seconds", bool(store.get("recovery")))
        await ctx.close()  # "crash": the window disappears without saving
        ctx, pg = await fresh(b, store=store)
        await pg.wait_for_timeout(400)
        ad = pg.get_by_role("alertdialog")
        rec("after a crash the app offers to restore the work", await ad.count() == 1 and "Restore unsaved work?" in await ad.inner_text() and "2 specimens" in await ad.inner_text())
        await answer(pg, "Restore")
        st_ = await state(pg)
        rec("Restore brings back the batch and marks it unsaved", len(st_["rows"]) == 2 and "unsaved" in await status(pg))
        await ctx.close()
        ctx, pg = await fresh(b, store=store)
        await pg.wait_for_timeout(400)
        await answer(pg, "Discard it")
        rec("Discard starts clean and forgets the copy", (await state(pg))["rows"] == [] and not (await pg.evaluate("window.__store")).get("recovery"))
        await ctx.close()
        ctx, pg = await fresh(b, store={"recovery": "{damaged", "settings": "also damaged"})
        await pg.wait_for_timeout(400)
        rec("a damaged recovery copy or settings are ignored without errors", await pg.get_by_role("alertdialog").count() == 0 and not pg.errs, str(pg.errs[:2]))
        await ctx.close()
        ctx, pg = await fresh(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.keyboard.press("Control+s"); await pg.wait_for_timeout(2600)
        rec("after saving there is nothing to recover", not (await pg.evaluate("window.__store")).get("recovery"))
        await ctx.close()

        # ---------- settings kept by the app ----------
        ctx, pg = await fresh(b, store={"settings": json.dumps({"dark": True, "accent": "teal", "size": "large"})})
        st_ = await pg.evaluate("({dark: document.documentElement.classList.contains('dark'), accent: document.documentElement.dataset.accent, size: document.documentElement.dataset.size})")
        rec("appearance saved by the app is applied before the first screen", st_ == {"dark": True, "accent": "teal", "size": "large"}, str(st_))
        await ctx.close()

        # ---------- a normal browser: download and file picker ----------
        ctx, pg = await fresh(b, native=False)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        async with pg.expect_download() as dl:
            await pg.keyboard.press("Control+s")
        d_ = await dl.value
        path = OUT / "browser_save.csv"
        await d_.save_as(path)
        rec("browser: Save downloads a .csv", d_.suggested_filename == "biaxial_strength.csv" and len(table(path.read_text(encoding="utf-8"))) == 2)
        await file_menu(pg, "New measurements")
        await answer(pg, "Don't save") if await pg.get_by_role("alertdialog").count() else None
        async with pg.expect_file_chooser() as fc:
            await pg.get_by_role("button", name="Open…").click()
        await (await fc.value).set_files(str(path))
        await pg.wait_for_timeout(400)
        rec("browser: Open reads it back", len((await state(pg))["rows"]) == 1)
        rec("no page errors (browser)", not pg.errs, str(pg.errs[:2]))
        await ctx.close()
        await b.close()
    summary()

asyncio.run(main())
