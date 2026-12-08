"""Large batches and long sessions: 500 specimens stay usable; memory doesn't grow over 40 load/clear cycles."""
import asyncio, time, random
from playwright.async_api import async_playwright
from common import *
import run_py as V1


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch(args=["--js-flags=--expose-gc"])
        ctx, pg = await fresh(b)
        await go(pg, "Batch")
        random.seed(7)
        vals = [round(1000 * random.weibullvariate(1, 12), 2) for _ in range(500)]
        await add_menu(pg, "Paste from Excel")
        await pg.get_by_role("dialog").locator("textarea").fill("\n".join(map(str, vals)))
        t0 = time.time()
        await pg.get_by_role("dialog").get_by_role("button", name="Add 500 specimens").click()
        await pg.wait_for_function("document.querySelector('[data-kpi=\"Weibull modulus, m\"]').dataset.kpiValue !== '—'")
        dt = time.time() - t0
        rec(f"500 pasted specimens fitted and drawn in {dt:.2f} s (< 3 s)", dt < 3)
        k = await kpis(pg)
        m, s0, n = V1.WeibullAnalysis.fit(vals)
        rec("500-specimen fit matches the Python version", k["Weibull modulus, m"] == f"{m:.2f}" and k["Characteristic strength, σ₀"] == f"{s0:.2f}", str(k))
        t0 = time.time()
        await pg.get_by_role("checkbox", name="Use specimen 250 in the fit").click()
        await pg.wait_for_function("document.querySelector('[data-kpi=\"Sample size, n\"]').dataset.kpiValue === '499'")
        dt = time.time() - t0
        rec(f"unticking one of 500 updates in {dt*1000:.0f} ms (< 1000 ms)", dt < 1.0)
        await pg.get_by_role("tab", name="Calculator").click()
        await pg.get_by_role("button", name="Load example").click()
        t0 = time.time()
        for i in range(30):
            await pg.locator("#field-F").fill(str(100 + i))
        dt = (time.time() - t0) / 30
        rec(f"typing stays responsive with a 500-specimen batch ({dt*1000:.0f} ms per change, < 150 ms)", dt < 0.15)
        await ctx.close()

        ctx, pg = await fresh(b)
        await go(pg, "Batch")
        async def heap():
            await pg.evaluate("window.gc && window.gc()"); await pg.wait_for_timeout(100); await pg.evaluate("window.gc && window.gc()")
            return await pg.evaluate("performance.memory.usedJSHeapSize")
        h0 = None
        for i in range(40):
            await pg.get_by_role("button", name="Add data").click()
            await pg.get_by_role("menuitem", name=re.compile("Load example")).click()
            await pg.wait_for_timeout(60)
            await pg.get_by_role("button", name="Clear all").click()
            await pg.get_by_role("alertdialog").get_by_role("button", name="Remove all").click()
            await pg.wait_for_timeout(60)
            if i == 4: h0 = await heap()
        h1 = await heap()
        rec(f"memory over 40 load/clear cycles: {h0/1e6:.1f} → {h1/1e6:.1f} MB (growth < 30 %)", h1 < h0 * 1.3)
        rec("no page errors (stress)", not pg.errs, str(pg.errs[:2]))
        await ctx.close()
        await b.close()
    summary()

asyncio.run(main())
