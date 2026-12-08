"""Shared helpers for the UI tests. The built page (app/dist/index.html) runs in Chromium, the same engine
as Windows WebView2. A simulated native bridge (window.biaxialNative) stands in for the Windows app's
file dialogs, so saves and opens can be checked byte for byte."""
import os, re, sys, json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = ROOT.parent  # the repository: README, docs, the example dataset
OUT = ROOT / "tests" / "out"
OUT.mkdir(exist_ok=True)
URL = (ROOT / "app" / "dist" / "index.html").as_uri()
sys.path.insert(0, str(ROOT / "tests" / "fuzz"))
sys.path.insert(0, str(ROOT / "legacy"))

BRIDGE = """
window.__saved = []; window.__openQueue = []; window.__closed = 0; window.__menuCb = null; window.__writes = [];
window.__store = window.__store || {}; window.__titles = []; window.__pending = 0; window.__cancelled = 0; window.__savePath = null;
const __rec = (o, path) => { const u8 = new Uint8Array(o); let bin = ''; for (let i = 0; i < u8.length; i++) bin += String.fromCharCode(u8[i]);
  return { text: new TextDecoder().decode(u8), b64: btoa(bin), path }; };
window.biaxialNative = {
  saveFile: async (o) => { if (window.__saveFail) throw window.__saveFail; if (window.__saveCancel) return { status: 'cancelled' };
     const path = window.__savePath || ('C:/Users/T/Documents/' + o.defaultName);
     window.__saved.push({ name: o.defaultName, ...__rec(o.data, path) }); return { status: 'saved', path }; },
  writeFile: async (path, data) => { if (window.__writeFail) throw window.__writeFail; window.__writes.push(__rec(data, path)); return { status: 'saved', path }; },
  openFile: async (kind) => { window.__lastOpenKind = kind; return window.__openQueue.shift() ?? null; },
  storageGet: async (k) => (k in window.__store ? window.__store[k] : null),
  storageSet: async (k, v) => { window.__store[k] = v; return true; },
  setTitle: (t) => { window.__titles.push(t); },
  onMenu: (cb) => { window.__menuCb = cb; },
  closePending: () => { window.__pending++; },
  closeCancelled: () => { window.__cancelled++; },
  confirmClose: () => { window.__closed++; },
};"""

TOAST_LOG = """
window.__toastLog = [];
new MutationObserver((ms) => { for (const m of ms) for (const n of m.addedNodes) {
  if (n.nodeType === 1) { const t = n.matches && n.matches('[data-sonner-toast]') ? [n] : [...(n.querySelectorAll ? n.querySelectorAll('[data-sonner-toast]') : [])];
    for (const x of t) setTimeout(() => window.__toastLog.push(x.innerText.replace(/\\s+/g, ' ').trim()), 30); } } })
  .observe(document, { childList: true, subtree: true });"""

results = []


def rec(name, ok, detail=""):
    results.append((name, bool(ok), detail))
    print(("PASS " if ok else "FAIL ") + name + (f"  — {detail}" if detail and not ok else ""), flush=True)


def summary():
    print("\nSUMMARY:", sum(1 for r in results if r[1]), "passed,", sum(1 for r in results if not r[1]), "failed")


async def fresh(b, native=True, w=1360, h=860, settings=None, storage_broken=False, color_scheme="light", store=None):
    ctx = await b.new_context(viewport={"width": w, "height": h}, color_scheme=color_scheme)
    pg = await ctx.new_page()
    errs = []
    pg.on("pageerror", lambda e: errs.append(str(e)))
    pg.on("console", lambda m: errs.append("console: " + m.text) if m.type == "error" else None)
    await pg.add_init_script(TOAST_LOG)
    if native:
        if store is not None:
            await pg.add_init_script(f"window.__store = {json.dumps(store)};")
        await pg.add_init_script(BRIDGE)
    if settings is not None:
        await pg.add_init_script(f"try {{ localStorage.setItem('bfsc.settings.v2', {json.dumps(json.dumps(settings))}) }} catch (e) {{}}")
    if storage_broken:
        await pg.add_init_script("Storage.prototype.setItem = function(){ throw new DOMException('QuotaExceededError') }; Storage.prototype.getItem = function(){ throw new DOMException('SecurityError') };")
    await pg.goto(URL)
    await pg.wait_for_timeout(300)
    pg.errs = errs
    return ctx, pg


async def toasts(pg):
    """Every toast message shown since the page opened (or since clear_toasts)."""
    await pg.wait_for_timeout(60)
    return await pg.evaluate("() => window.__toastLog || []")


async def clear_toasts(pg):
    await pg.evaluate("() => { window.__toastLog = [] }")


async def field(pg, key, value):
    await pg.locator(f"#field-{key}").fill(value)


async def result_text(pg):
    v = pg.get_by_test_id("result-value")
    if await v.count():
        return (await v.inner_text()).strip()
    m = pg.get_by_test_id("result-message")
    return "MSG:" + ((await m.inner_text()).strip() if await m.count() else "")


async def method(pg, name):
    await pg.get_by_role("radio", name=re.compile(name)).click()
    await pg.wait_for_timeout(60)


async def kpis(pg):
    return await pg.evaluate("() => Object.fromEntries([...document.querySelectorAll('[data-kpi]')].map(d => [d.dataset.kpi, d.dataset.kpiValue]))")


async def go(pg, tab):
    await pg.get_by_role("tab", name=re.compile(tab)).click()
    await pg.wait_for_timeout(120)


async def add_menu(pg, item):
    await pg.get_by_role("button", name="Add data").click()
    await pg.get_by_role("menuitem", name=re.compile(item)).click()
    await pg.wait_for_timeout(200)


async def grid_rows(pg):
    return await pg.evaluate("""() => [...document.querySelectorAll('[data-slot=data-grid-table] tbody tr, table tbody tr')].map(tr => [...tr.querySelectorAll('td')].map(td => { const i = td.querySelector('input:not([type=checkbox])'); return (i ? i.value : td.innerText).trim() }))""")


async def export(pg, item):
    """Choose an item from the batch screen's Export menu."""
    await pg.get_by_role("button", name=re.compile("^Export")).click()
    await pg.get_by_role("menuitem", name=re.compile(re.escape(item))).click()
    await pg.wait_for_timeout(400)


async def file_menu(pg, item):
    """Save as… / New from the small menu next to Save."""
    await pg.get_by_role("button", name="More file options").click()
    await pg.get_by_role("menuitem", name=re.compile(re.escape(item))).click()
    await pg.wait_for_timeout(300)


async def esc_menus(pg):
    """Close any open menu before the next step."""
    for _ in range(3):
        if not await pg.locator("[role=menu]").count():
            return
        await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(150)
