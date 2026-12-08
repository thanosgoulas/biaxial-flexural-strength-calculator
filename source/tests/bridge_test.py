"""Windows app bridge (desktop/resources/js/bridge.js) against a simulated Neutralino:
native save/open, cancel, locked and unreadable files, links, close prompt, blocked keys, drag-and-drop,
and what happens if the native helper never connects."""
import asyncio, json, re
from playwright.async_api import async_playwright
from common import *

BR = (ROOT / "desktop" / "resources" / "js" / "bridge.js").read_text()
FAKE = """
window.NL_PORT = 51823; window.__nl = {writes: [], opened: [], exited: 0, exitCalls: 0, killed: 0, ops: [], files: {}, dirs: [], titles: [], saveAnswer: 'C:/Users/T/Documents/report', openAnswer: [], readText: '', writeFail: null, readFail: null, ready: %s};
(function(){ const h = {};
 window.Neutralino = {
  init(){ if (__nl.ready) setTimeout(() => (h.ready||[]).forEach(f => f()), 50); },
  events: { on(e, f){ (h[e] = h[e] || []).push(f); }, fire(e){ (h[e]||[]).forEach(f => f()); } },
  os: { getPath: async () => 'C:/Users/T/Documents', getEnv: async (k) => k === 'APPDATA' ? 'C:\\\\Users\\\\T\\\\AppData\\\\Roaming' : '', showSaveDialog: async (t, o) => { __nl.lastSave = o; return __nl.saveAnswer; },
        showOpenDialog: async (t, o) => { __nl.lastOpen = o; return __nl.openAnswer; }, open: async (u) => { __nl.opened.push(u); } },
  filesystem: { writeBinaryFile: async (p, d) => { if (__nl.writeFail) throw __nl.writeFail; __nl.writes.push({p, n: d.byteLength, text: new TextDecoder().decode(d)}); },
                writeFile: async (p, t) => { __nl.files[p] = t; },
                createDirectory: async (p) => { __nl.dirs.push(p); },
                readFile: async (p) => { if (p in __nl.files) return __nl.files[p]; if (p.includes('AppData')) throw {code: 'NE_FS_FILRDER'}; if (__nl.readFail) throw __nl.readFail; return __nl.readText; },
                remove: async (p) => { delete __nl.files[p]; __nl.ops.push('remove ' + p); },
                move: async (a, b) => { if (__nl.moveFail) throw __nl.moveFail; if (a in __nl.files) { __nl.files[b] = __nl.files[a]; delete __nl.files[a]; } __nl.ops.push('move ' + a + ' -> ' + b); } },
  storage: { getData: async (k) => { if (!(k in __nl.store)) throw {code: 'NE_ST_NOSTKEX'}; return __nl.store[k]; }, setData: async (k, v) => { __nl.store[k] = v; } },
  window: { setTitle: async (t) => { __nl.titles.push(t); } },
  app: { exit(){ __nl.exitCalls++; if (__nl.exitHangs) return new Promise(() => {}); __nl.exited++; return Promise.resolve(); }, killProcess(){ __nl.killed++; } } };
})();
"""


async def page(b, ready=True):
    ctx = await b.new_context(viewport={"width": 1360, "height": 860})
    pg = await ctx.new_page()
    errs = []
    pg.on("pageerror", lambda e: errs.append(str(e)))
    await pg.add_init_script(TOAST_LOG)
    await pg.add_init_script(FAKE % ("true" if ready else "false"))
    await pg.add_init_script(BR)
    await pg.goto(URL)
    await pg.wait_for_timeout(400)
    pg.errs = errs
    return ctx, pg


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch()
        ctx, pg = await page(b)
        rec("desktop page loads with the bridge", await pg.evaluate("!!window.biaxialNative") and not pg.errs, str(pg.errs[:2]))
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()

        # first Save: extension added, .csv filter, starts in Documents
        await pg.evaluate("__nl.saveAnswer = 'C:/Users/T/Documents/my fixture'")
        await pg.get_by_role("button", name="Save", exact=True).click(); await pg.wait_for_timeout(400)
        w = await pg.evaluate("__nl.writes"); ls = await pg.evaluate("__nl.lastSave")
        rec("first Save asks where, and adds .csv when the name has none", w and w[-1]["p"].endswith("my fixture.csv") and w[-1]["text"].lstrip("\ufeff").startswith("Specimen,Force_N,Strength_MPa"), str(w[-1:])[:160])
        rec("Save dialog starts in Documents with a CSV filter", ls["defaultPath"] == "C:/Users/T/Documents/biaxial_strength.csv" and ls["filters"][0]["extensions"][0] == "csv", str(ls))
        rec("window title shows the file name", (await pg.evaluate("__nl.titles"))[-1] == "my fixture.csv — Biaxial Flexural Strength Calculator v1.0", str((await pg.evaluate("__nl.titles"))[-1:]))
        # second Save: straight to the same file, through a temporary file (never a half-written file)
        await go(pg, "Batch"); await pg.get_by_role("checkbox", name="Use specimen 1 in the fit").click(); await pg.wait_for_timeout(150)
        rec("an unsaved change shows in the title", (await pg.evaluate("__nl.titles"))[-1].startswith("• my fixture.csv"), str((await pg.evaluate("__nl.titles"))[-1:]))
        n_dialogs = await pg.evaluate("__nl.lastSave"); await pg.evaluate("__nl.lastSave = null")
        await pg.get_by_role("button", name="Save", exact=True).click(); await pg.wait_for_timeout(400)
        w = await pg.evaluate("__nl.writes"); ops = [o for o in await pg.evaluate("__nl.ops") if "AppData" not in o]
        rec("Save again writes to the same file without a dialog, via a temporary file", await pg.evaluate("__nl.lastSave") is None and w[-1]["p"] == "C:/Users/T/Documents/my fixture.csv.saving" and ops[-2:] == ["remove C:/Users/T/Documents/my fixture.csv", "move C:/Users/T/Documents/my fixture.csv.saving -> C:/Users/T/Documents/my fixture.csv"] and w[-1]["text"].split("\r\n")[1].split(",")[4] == "0", str(ops[-2:]))
        rec("…and the unsaved mark goes", not (await pg.evaluate("__nl.titles"))[-1].startswith("•"))
        await pg.evaluate("__nl.saveAnswer = 'C:/x/Data.CSV'")
        await file_menu(pg, "Save as")
        rec("an upper-case extension is kept, not doubled", (await pg.evaluate("__nl.writes"))[-1]["p"] == "C:/x/Data.CSV")
        await pg.evaluate("__nl.saveAnswer = ''"); n = len(await pg.evaluate("__nl.writes")); await clear_toasts(pg)
        await file_menu(pg, "Save as")
        rec("cancelling the Save dialog writes nothing and shows no error", len(await pg.evaluate("__nl.writes")) == n and not await toasts(pg))
        await clear_toasts(pg)
        await pg.evaluate("__nl.saveAnswer = 'C:/x/locked.csv'; __nl.writeFail = {code:'NE_FS_FILWRER', message:'Unable to write file: C:/x/locked.csv'}")
        await file_menu(pg, "Save as")
        tt = " | ".join(await toasts(pg))
        rec("a locked file (open in Excel) gives a clear message", "Couldn't save the file" in tt and "Excel" in tt and "Unable to write" in tt, tt[:200])
        await pg.evaluate("__nl.writeFail = null; __nl.moveFail = {code:'NE_FS_MOVEERR', message:'Access denied'}")
        await pg.get_by_role("checkbox", name="Use specimen 1 in the fit").click(); await clear_toasts(pg)
        await pg.get_by_role("button", name="Save", exact=True).click(); await pg.wait_for_timeout(400)
        tt = " | ".join(await toasts(pg))
        rec("if the final step of Save fails, the person is told and the work stays unsaved", "Couldn't save the file" in tt and (await pg.evaluate("__nl.titles"))[-1].startswith("•"), tt[:160])
        await pg.evaluate("__nl.moveFail = null")

        # open setup with a Windows path
        f = "\ufeffSpecimen,Force_N,Strength_MPa,Method,Used_in_fit,Thickness_mm,Diameter_mm,Poisson_ratio,Support_radius_mm,Piston_radius_mm,Load_ring_diameter_mm,Support_ring_diameter_mm,Geometry_factor\r\n1,300,465,Ball-on-three-balls (B3B),1,1,,,,,,,1.55\r\n"
        await pg.evaluate(f"__nl.openAnswer = ['C:\\\\Users\\\\T\\\\Fixtures\\\\B3B rig.csv']; __nl.readText = {json.dumps(f)}")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(300)
        ad = pg.get_by_role("alertdialog")
        rec("opening another file with unsaved changes asks first", await ad.count() == 1 and "before opening another file" in await ad.inner_text())
        await ad.get_by_role("button", name="Don't save").click(); await pg.wait_for_timeout(400)
        rows_ = await grid_rows(pg)
        rec("Open reads the chosen .csv (Windows backslash path); the filter also shows earlier .bfs/.json files",
            [r[3] for r in rows_] == ["465.00"] and any("B3B rig.csv" in t for t in await toasts(pg)) and (await pg.evaluate("__nl.lastOpen"))["filters"][0]["extensions"] == ["csv", "tsv", "txt", "bfs", "json"], str(rows_))
        await pg.evaluate("__nl.openAnswer = []")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(300)
        rec("file-type names in the dialogs have no brackets (they break the Linux dialog's filter)", not any(c in f["name"] for f in (await pg.evaluate("__nl.lastOpen"))["filters"] for c in "()[]"), str((await pg.evaluate("__nl.lastOpen"))["filters"]))
        rec("cancelling Open keeps everything", [r[3] for r in await grid_rows(pg)] == ["465.00"])
        await clear_toasts(pg)
        await pg.evaluate("__nl.openAnswer = ['C:/gone.json']; __nl.readFail = {code:'NE_FS_FILRDER', message:'File not found'}")
        await pg.get_by_role("button", name="Open…").click(); await pg.wait_for_timeout(400)
        tt = " | ".join(await toasts(pg))
        rec("an unreadable file gives a clear message", "Couldn't open the file" in tt and "File not found" in tt, tt[:200])
        await pg.evaluate("__nl.readFail = null")

        # batch: import CSV uses a CSV filter; export
        ex = (REPO / "3YSZ_Dataset.csv").read_text()
        await go(pg, "Batch")
        await pg.evaluate(f"__nl.openAnswer = ['D:/data/3YSZ_Dataset.csv']; __nl.readText = {json.dumps(ex)}")
        await add_menu(pg, "Import CSV")
        rec("Import CSV uses a CSV filter and adds 30 rows", (await pg.evaluate("__nl.lastOpen"))["filters"][0]["extensions"] == ["csv", "tsv", "txt"] and len(await grid_rows(pg)) == 31, str(len(await grid_rows(pg))))
        await pg.evaluate("__nl.saveAnswer = 'C:/x/results'")
        await export(pg, "Results (.csv)")
        rec("Export results saves a .csv", (await pg.evaluate("__nl.writes"))[-1]["p"] == "C:/x/results.csv")
        await pg.evaluate("__nl.saveAnswer = 'C:/x/results'")
        await export(pg, "Excel workbook")
        w = await pg.evaluate("__nl.writes"); ls = await pg.evaluate("__nl.lastSave")
        rec("Excel export: native dialog with an Excel filter, saves .xlsx", w[-1]["p"] == "C:/x/results.xlsx" and ls["filters"][0]["extensions"] == ["xlsx"] and w[-1]["n"] > 5000, str(ls["filters"]))
        await pg.evaluate("__nl.saveAnswer = 'C:/x/plot'")
        await export(pg, "Image (.png)")
        rec("Plot image export saves a .png", (await pg.evaluate("__nl.writes"))[-1]["p"] == "C:/x/plot.png")

        # links open in the user's browser / mail app
        await go(pg, "About")
        url = pg.url
        await pg.locator("a[href^=mailto]").click(); await pg.wait_for_timeout(200)
        await pg.locator("a[href^=http]").first.click(); await pg.wait_for_timeout(200)
        op = await pg.evaluate("__nl.opened")
        rec("links open in the user's own apps; the app stays put", pg.url == url and len(op) == 2 and op[0].startswith("mailto:") and op[1].startswith("https://github.com/"), str(op))
        await go(pg, "Batch")

        # close with unsaved work → ask (Save / Don't save / Cancel)
        await pg.evaluate("__nl.saveAnswer = ''")
        await pg.get_by_role("checkbox", name="Use specimen 3 in the fit").click()
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        ad = pg.get_by_role("alertdialog")
        rec("window X with unsaved work asks first", await ad.count() == 1 and "before closing" in await ad.inner_text() and await pg.evaluate("__nl.exited") == 0)
        await pg.wait_for_timeout(2000)
        rec("…and the safety timer does not close it while the question is on screen", await pg.evaluate("__nl.exitCalls") == 0)
        await ad.get_by_role("button", name="Cancel").click(); await pg.wait_for_timeout(200)
        rec("'Cancel' keeps the window open", await pg.evaluate("__nl.exitCalls") == 0)
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        nw = len(await pg.evaluate("__nl.writes"))
        await pg.get_by_role("alertdialog").get_by_role("button", name="Save", exact=True).click(); await pg.wait_for_timeout(500)
        w = await pg.evaluate("__nl.writes")
        rec("'Save' saves to the open file, then closes", len(w) == nw + 1 and w[-1]["p"].endswith("B3B rig.csv.saving") and await pg.evaluate("__nl.exitCalls") == 1, str(w[-1:])[:120])
        await ctx.close()

        ctx, pg = await page(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        await pg.evaluate("__nl.saveAnswer = ''")
        await pg.get_by_role("alertdialog").get_by_role("button", name="Save", exact=True).click(); await pg.wait_for_timeout(400)
        rec("'Save' on a never-saved file with the Save dialog cancelled keeps the window open (nothing lost)", await pg.evaluate("__nl.exitCalls") == 0)
        await pg.wait_for_timeout(2600)
        had = any(k.endswith("BFS\\recovery.json") for k in await pg.evaluate("Object.keys(__nl.files)"))
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        await pg.get_by_role("alertdialog").get_by_role("button", name="Don't save").click(); await pg.wait_for_timeout(300)
        rec("'Don't save' closes, after removing the unsaved-work copy from AppData\\BFS", await pg.evaluate("__nl.exitCalls") == 1 and had and not any("recovery" in k for k in await pg.evaluate("Object.keys(__nl.files)")))
        await ctx.close()

        ctx, pg = await page(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        rec("pressing X a second time while the question is open closes the app", await pg.evaluate("__nl.exitCalls") == 1)
        await ctx.close()
        ctx, pg = await page(b)
        await go(pg, "Batch")

        prevented = await pg.evaluate("""() => { const r = {}; for (const [n, o] of [["F5", {key:"F5"}], ["Ctrl+R", {key:"r", ctrlKey:true}], ["Alt+Left", {key:"ArrowLeft", altKey:true}], ["Ctrl+F", {key:"f", ctrlKey:true}], ["Ctrl+P", {key:"p", ctrlKey:true}], ["Ctrl+S", {key:"s", ctrlKey:true}], ["plain a", {key:"a"}]]) {
            const e = new KeyboardEvent("keydown", {...o, bubbles:true, cancelable:true}); document.body.dispatchEvent(e); r[n] = e.defaultPrevented; } return r; }""")
        rec("reload/back/find/print/save keys are blocked, normal typing isn't", all(prevented[k] for k in ["F5", "Ctrl+R", "Alt+Left", "Ctrl+F", "Ctrl+P", "Ctrl+S"]) and not prevented["plain a"], str(prevented))
        await pg.get_by_role("button", name="Add data").click(); await pg.get_by_role("menuitem", name=re.compile("Add one")).click(); await pg.wait_for_timeout(200)
        pp = await pg.evaluate("""() => { const e = new KeyboardEvent("keydown", {key:"p", ctrlKey:true, bubbles:true, cancelable:true}); document.activeElement.dispatchEvent(e); return e.defaultPrevented; }""")
        rec("Ctrl+P inside a dialog doesn't open the browser's print", pp)
        cm = await pg.evaluate("""() => { const t = (el) => { const e = new MouseEvent("contextmenu", {bubbles:true, cancelable:true}); el.dispatchEvent(e); return e.defaultPrevented; };
            return { page: t(document.querySelector("main")), input: t(document.querySelector("[role=dialog] input")) }; }""")
        rec("no browser right-click menu on the page; text boxes keep theirs", cm["page"] and not cm["input"], str(cm))
        await pg.keyboard.press("Escape"); await pg.wait_for_timeout(200)

        # drag and drop
        await go(pg, "Calculator")
        await pg.evaluate("""(txt) => { const dt = new DataTransfer(); dt.items.add(new File([txt], "Dropped.json", {type: "application/json"}));
            window.dispatchEvent(new DragEvent("dragover", {dataTransfer: dt, bubbles:true, cancelable:true})); window.dispatchEvent(new DragEvent("drop", {dataTransfer: dt, bubbles:true, cancelable:true})); }""",
                          json.dumps({"app": "BiaxialStrengthCalculator", "version": 1, "test_method": "Ring-on-Ring (ASTM C1499)", "unit_force": "N", "unit_length": "mm",
                                      "parameters": {"F": "1500", "h": "1.5", "nu": "0.27", "DL": "10.0", "DS": "20.0", "D": "25.0"}}))
        await pg.wait_for_timeout(400)
        rec("dropping an older .json setup on the window opens it", await result_text(pg) == "335.98", await result_text(pg))
        await pg.evaluate("""(txt) => { const dt = new DataTransfer(); dt.items.add(new File([txt], "B3B.bfs"));
            window.dispatchEvent(new DragEvent("drop", {dataTransfer: dt, bubbles:true, cancelable:true})); }""",
                          json.dumps({"app": "BiaxialStrengthCalculator", "version": 1, "test_method": "Ball-on-three-balls (B3B)", "unit_force": "N", "unit_length": "mm", "parameters": {"F": "300", "h": "1.0", "f": "1.55"}}))
        await pg.wait_for_timeout(400)
        rec("dropping a .bfs setup on the window opens it", await result_text(pg) == "465.00", await result_text(pg))
        n0 = len(await grid_rows(pg)) if False else None
        await pg.evaluate("""(txt) => { const dt = new DataTransfer(); dt.items.add(new File([txt], "more.csv")); window.dispatchEvent(new DragEvent("drop", {dataTransfer: dt, bubbles:true, cancelable:true})); }""", "Strength\n900\n950\n")
        await pg.wait_for_timeout(400)
        rec("dropping a measurement CSV opens it", "Batch" in await pg.get_by_role("tab", selected=True).inner_text() and len(await grid_rows(pg)) == 2, str(len(await grid_rows(pg))))
        await pg.evaluate("""() => { const dt = new DataTransfer(); dt.items.add(new File(["x"], "photo.png")); window.dispatchEvent(new DragEvent("drop", {dataTransfer: dt, bubbles:true, cancelable:true})); }""")
        await pg.wait_for_timeout(300)
        rec("dropping some other file just says it isn't supported", any("isn't supported" in t for t in await toasts(pg)))
        rec("no page errors (bridge)", not pg.errs, str(pg.errs[:3]))
        await pg.wait_for_timeout(max(0, 16000 - int(await pg.evaluate("performance.now()"))))
        rec("a working window never shows the 'not working' warning", not any("isn't working" in t for t in await toasts(pg)))
        await ctx.close()

        # closing can never get stuck
        ctx, pg = await page(b)
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        rec("nothing unsaved: X closes at once", await pg.evaluate("__nl.exitCalls") == 1)
        await ctx.close()
        ctx, pg = await page(b)
        await pg.evaluate("__nl.exitHangs = true")
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(2500)
        rec("if Windows doesn't finish closing, the process is ended after 2 s", await pg.evaluate("__nl.killed") >= 1, str(await pg.evaluate("[__nl.exitCalls, __nl.killed]")))
        await ctx.close()
        ctx, pg = await page(b)
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click()
        await pg.evaluate("window.biaxialNative.closePending = () => {}")  # simulate a page that fails to answer
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(2000)
        rec("if the page doesn't answer within 1.5 s, the window closes anyway", await pg.evaluate("__nl.exitCalls") == 1)
        await ctx.close()

        # settings and crash recovery are plain files in %APPDATA%\\BFS
        D = "C:\\Users\\T\\AppData\\Roaming\\BFS"
        ctx, pg = await page(b)
        await pg.get_by_role("button", name="Appearance").click(); await pg.get_by_role("switch", name="Dark mode").click(); await pg.keyboard.press("Escape")
        await pg.get_by_role("button", name="Load example").click(); await pg.get_by_role("button", name="Add to batch").click(); await pg.wait_for_timeout(2600)
        files = await pg.evaluate("__nl.files")
        rec("the app's folder is %APPDATA%\\BFS", D in await pg.evaluate("__nl.dirs"), str(await pg.evaluate("__nl.dirs")))
        rec("settings are kept in AppData\\BFS\\settings.json", json.loads(files.get(D + "\\settings.json", "{}")).get("dark") is True, str(list(files)))
        rec("unsaved work is copied to AppData\\BFS\\recovery.json within a few seconds", len(json.loads(files.get(D + "\\recovery.json", "{}")).get("project", {}).get("specimens", [])) == 1)
        rec("no half-written temporary files are left behind", not any(k.endswith(".saving") for k in files))
        await ctx.close()
        # next start: settings come back from the file; a damaged file is ignored
        ctx = await b.new_context(viewport={"width": 1360, "height": 860}); pg = await ctx.new_page(); errs = []
        pg.on("pageerror", lambda e: errs.append(str(e)))
        await pg.add_init_script(TOAST_LOG); await pg.add_init_script(FAKE % "true")
        await pg.add_init_script("__nl.files = " + json.dumps({D + "\\settings.json": json.dumps({"dark": True, "accent": "rose", "size": "large"}), D + "\\recovery.json": "{broken"}))
        await pg.add_init_script(BR); await pg.goto(URL); await pg.wait_for_timeout(1200)
        st = await pg.evaluate("({dark: document.documentElement.classList.contains('dark'), accent: document.documentElement.dataset.accent})")
        rec("on the next start the settings file is applied; a damaged recovery file is ignored", st == {"dark": True, "accent": "rose"} and await pg.get_by_role("alertdialog").count() == 0 and not errs, str(st) + str(errs[:1]))
        await ctx.close()

        # helper never connects
        ctx, pg = await page(b, ready=False)
        await pg.get_by_role("button", name="Load example").click()
        await file_menu(pg, "Save as"); await pg.wait_for_timeout(16000)
        tt = " | ".join(await toasts(pg))
        rec("if the native helper never starts, Save fails with a message instead of hanging", "Couldn't save the file" in tt, tt[:200])
        rec("…and a lasting warning says to close and reopen", "isn't working" in tt and "Close and reopen" in tt, tt[:200])
        await pg.evaluate("Neutralino.events.fire('windowClose')"); await pg.wait_for_timeout(300)
        ad = pg.get_by_role("alertdialog")
        if await ad.count():
            await ad.get_by_role("button", name="Don't save").click(); await pg.wait_for_timeout(300)
        rec("closing still works without the helper", await pg.evaluate("__nl.exitCalls") == 1)
        await ctx.close()
        await b.close()
    summary()

asyncio.run(main())
