"""Makes the README screenshots in docs/screenshots (run after building the app)."""
import asyncio
from playwright.async_api import async_playwright
from common import *
DOC = REPO / "docs" / "screenshots"


async def main():
    async with async_playwright() as p:
        b = await p.chromium.launch()
        ctx, pg = await fresh(b, w=1400, h=860, settings={"dark": False, "accent": "teal", "size": "normal"})
        await pg.evaluate("document.documentElement.style.setProperty('--dpr', 1)")
        for k, v in {"F": "756", "h": "1.05", "nu": "0.28", "D": "13.0"}.items():
            await field(pg, k, v)
        await pg.locator("#field-r2").focus()
        await pg.mouse.move(0, 0); await pg.wait_for_timeout(600)
        await pg.screenshot(path=str(DOC / "calculator.png"))
        await go(pg, "Batch")
        await pg.get_by_role("button", name="Load example").click()
        await pg.wait_for_timeout(5000)  # let the toast go
        await pg.screenshot(path=str(DOC / "batch-weibull.png"))
        await go(pg, "Formulas")
        await pg.screenshot(path=str(DOC / "formulas.png"))
        await ctx.close()
        ctx, pg = await fresh(b, w=1400, h=860, settings={"dark": True, "accent": "indigo", "size": "normal"})
        await method(pg, "Ring")
        await pg.get_by_role("button", name="Load example").click()
        await pg.get_by_role("button", name="Appearance").click(); await pg.wait_for_timeout(300)
        await pg.screenshot(path=str(DOC / "dark-mode-themes.png"))
        await ctx.close()
        await b.close()

asyncio.run(main())
