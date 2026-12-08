"""Visits every screen and pop-up in several colour themes, window sizes and text sizes:
accessibility scan (axe-core), clipped text, sideways scrolling, pop-ups off-screen, and screenshots to look at."""
import asyncio, re, json, sys, os
from playwright.async_api import async_playwright
from common import *

AXE = (ROOT / "tests" / "node_modules" / "axe-core" / "axe.min.js").read_text()
SHOT = OUT / "screens"
SHOT.mkdir(exist_ok=True)


async def esc_all(pg):
    for _ in range(4):
        if not await pg.locator("[role=dialog],[role=alertdialog],[role=menu],[data-slot=popover-content],[data-slot=tooltip-content]").count():
            return
        await pg.keyboard.press("Escape")
        await pg.wait_for_timeout(150)


async def S_calc_empty(pg): await esc_all(pg); await go(pg, "Calculator"); await method(pg, "Piston"); await pg.get_by_role("button", name="Clear").click()
async def S_calc_p3b(pg): await pg.get_by_role("button", name="Load example").click()
async def S_calc_ror(pg): await method(pg, "Ring"); await pg.get_by_role("button", name="Load example").click()
async def S_calc_b3b(pg): await method(pg, "Ball"); await pg.get_by_role("button", name="Load example").click()
async def S_calc_error(pg): await field(pg, "h", "1.2.3")
async def S_tooltip(pg): await field(pg, "h", "1"); await pg.get_by_role("button", name="About Geometry factor").hover(); await pg.get_by_role("radio", name=re.compile("Ring")).hover(); await pg.wait_for_timeout(600)
async def S_appearance(pg): await esc_all(pg); await pg.get_by_role("button", name="Appearance").click(); await pg.wait_for_timeout(250)
async def S_batch_empty(pg): await esc_all(pg); await go(pg, "Batch")
async def S_add_menu(pg): await pg.get_by_role("button", name="Add data").click(); await pg.wait_for_timeout(250)
async def S_paste(pg): await pg.get_by_role("menuitem", name=re.compile("Paste")).click(); await pg.wait_for_timeout(250); await pg.get_by_role("dialog").locator("textarea").fill("965.66\t848.05\n1219.32\t1061.94\n")
async def S_manual(pg): await esc_all(pg); await pg.get_by_role("button", name="Add data").click(); await pg.get_by_role("menuitem", name=re.compile("Add one")).click(); await pg.wait_for_timeout(250)
async def S_batch_full(pg): await esc_all(pg); await pg.get_by_role("button", name="Add data").click(); await pg.get_by_role("menuitem", name=re.compile("Load example")).click(); await pg.wait_for_timeout(400)
async def S_copy_menu(pg): await esc_all(pg); await pg.get_by_role("button", name="Copy", exact=True).click(); await pg.wait_for_timeout(250)
async def S_file_menu(pg): await esc_all(pg); await pg.get_by_role("button", name="More file options").click(); await pg.wait_for_timeout(250)
async def S_clear_confirm(pg): await esc_all(pg); await pg.get_by_role("button", name="Clear all").click(); await pg.wait_for_timeout(250)
async def S_close_prompt(pg): await esc_all(pg); await pg.evaluate("void (window.__menuCb && window.__menuCb('close-request'))"); await pg.wait_for_timeout(250)
async def S_batch_methods(pg):
    await esc_all(pg); await go(pg, "Calculator")
    for m in ["Piston", "Ring", "Ball"]:
        await method(pg, m); await pg.get_by_role("button", name="Load example").click()
        await pg.get_by_role("button", name=re.compile("Add to batch")).click(); await pg.wait_for_timeout(150)
    await go(pg, "Batch"); await pg.wait_for_timeout(300)
async def S_formulas(pg): await esc_all(pg); await go(pg, "Formulas")
async def S_about(pg): await go(pg, "About")

SCREENS = [("calc-empty", S_calc_empty), ("calc-p3b", S_calc_p3b), ("calc-ror", S_calc_ror), ("calc-b3b", S_calc_b3b), ("calc-error", S_calc_error), ("tooltip", S_tooltip),
           ("appearance", S_appearance), ("batch-empty", S_batch_empty), ("add-menu", S_add_menu), ("paste", S_paste), ("manual", S_manual), ("batch-full", S_batch_full), ("copy-menu", S_copy_menu), ("file-menu", S_file_menu),
           ("clear-confirm", S_clear_confirm), ("close-prompt", S_close_prompt), ("batch-methods", S_batch_methods), ("formulas", S_formulas), ("about", S_about)]


async def check(pg, tag):
    await pg.screenshot(path=str(SHOT / f"{tag}.png"))
    clipped = await pg.evaluate("""() => [...document.querySelectorAll('button,label,th,td,h1,h2,h3,[role=menuitem],[role=option],[role=radio],[role=dialog] *,[role=alertdialog] *,[data-kpi] span')]
        .filter(e => e.offsetParent && !e.classList.contains('sr-only') && !e.closest('.katex-display') && !e.matches('input,textarea,.truncate:not(td *),.truncate:not(td *) *') && e.scrollWidth > e.clientWidth + 2 && getComputedStyle(e).overflowX !== 'visible')
        .map(e => (e.innerText||e.tagName).trim().slice(0,30)).slice(0,4)""")
    side = await pg.evaluate("document.documentElement.scrollWidth > document.documentElement.clientWidth + 1")
    offscreen = await pg.evaluate("""() => [...document.querySelectorAll('[role=dialog],[role=alertdialog],[role=menu],[data-slot=popover-content],[data-slot=tooltip-content]')].filter(e => { const r = e.getBoundingClientRect(); return r.left < -1 || r.top < -1 || r.right > innerWidth + 1 || r.bottom > innerHeight + 1; }).map(e => e.getAttribute('role') || e.dataset.slot)""")
    overlap = await pg.evaluate("""() => { const tip = document.querySelector('[data-slot=tooltip-content]'); if (!tip) return false; const r = tip.getBoundingClientRect();
        return [...document.querySelectorAll('input')].some(i => { const q = i.getBoundingClientRect(); return q.width && !(q.right < r.left || q.left > r.right || q.bottom < r.top || q.top > r.bottom); }) }""")
    # let pop-up messages finish fading in or out first (half-faded text would fail the contrast check)
    try:
        await pg.wait_for_function("![...document.querySelectorAll('[data-sonner-toast]')].some(t => t.dataset.mounted !== 'true' || t.dataset.removed === 'true')", timeout=3000)
        await pg.wait_for_timeout(450)
    except Exception:
        pass
    await pg.evaluate(AXE)
    ax = await pg.evaluate("""async () => { const r = await axe.run(document, { resultTypes: ['violations'], rules: { 'region': { enabled: false } } });
        return r.violations.filter(v => ['serious','critical'].includes(v.impact)).map(v => v.id + ' x' + v.nodes.length + ' e.g. ' + (v.nodes[0].target.join(' ')).slice(0,90)); }""")
    return clipped, side, offscreen, overlap, ax


async def main():
    combos = [("light", "teal", "normal", 1360, 860), ("dark", "teal", "normal", 1360, 860), ("light", "emerald", "xlarge", 1000, 640),
              ("dark", "rose", "small", 1920, 1080), ("dark", "indigo", "xlarge", 1920, 1080), ("light", "graphite", "large", 1280, 720),
              ("dark", "blue", "large", 1296, 800), ("dark", "rose", "xlarge", 1296, 800), ("light", "blue", "small", 1000, 640)]
    if len(sys.argv) > 1:
        combos = combos[: int(sys.argv[1])]
    issues = {}
    async with async_playwright() as p:
        b = await p.chromium.launch()
        for theme, accent, size, w, h in combos:
            ctx, pg = await fresh(b, w=w, h=h, settings={"dark": theme == "dark", "accent": accent, "size": size})
            for name, step in SCREENS:
                try:
                    await step(pg)
                    await pg.wait_for_timeout(120)
                except Exception as e:
                    rec(f"[{theme}/{accent}/{size}/{w}x{h}] reach {name}", False, str(e).split("\n")[0][:140])
                    continue
                c, s, o, ov, ax = await check(pg, f"{name}_{theme}_{accent}_{size}_{w}")
                bad = []
                if c: bad.append(f"clipped {c}")
                if s: bad.append("page scrolls sideways")
                if o: bad.append(f"pop-up off-screen {o}")
                if ov: bad.append("tooltip covers the field being edited")
                for a in ax:
                    issues.setdefault(a.split(" x")[0], set()).add(f"{name}/{theme}/{accent}: {a}")
                rec(f"[{theme}/{accent}/{size}/{w}x{h}] {name}", not bad, "; ".join(bad))
            rec(f"[{theme}/{accent}/{size}] no page errors", not pg.errs, str(pg.errs[:2]))
            await ctx.close()
        await b.close()
    print("\nACCESSIBILITY (serious/critical):")
    for k, v in issues.items():
        print(" ", k, "->", sorted(v)[:5])
    rec("no serious/critical accessibility problems", not issues, ", ".join(issues))
    summary()

asyncio.run(main())
