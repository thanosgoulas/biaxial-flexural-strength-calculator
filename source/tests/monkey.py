"""Random "monkey" testing: hundreds of random clicks, key presses and odd text, watching for crashes or page errors."""
import asyncio, random, re, sys
from playwright.async_api import async_playwright
from common import *

JUNK = ["", "0", "-5", "1e308", "NaN", "abc", "3,5", "  12 ", "0.0000001", "99999999", "💥", "<b>x</b>", "=1+1", "∞", "1e-320", "1,2,3", "−4", "Infinity"]


async def run(b, seed, steps):
    random.seed(seed)
    ctx, pg = await fresh(b)
    for _ in range(steps):
        r = random.random()
        try:
            if r < 0.5:
                els = pg.locator("button:visible, [role=menuitem]:visible, [role=switch]:visible, [role=tab]:visible, [role=radio]:visible, [role=checkbox]:visible")
                n = await els.count()
                if n:
                    await els.nth(random.randrange(n)).click(timeout=800)
            elif r < 0.85:
                els = pg.locator("input:visible, textarea:visible")
                n = await els.count()
                if n:
                    await els.nth(random.randrange(n)).fill(random.choice(JUNK) if random.random() < 0.6 else "\n".join(random.choice(JUNK) for _ in range(5)), timeout=800)
            else:
                await pg.keyboard.press(random.choice(["Escape", "Enter", "Tab", "Shift+Tab", "ArrowDown", "ArrowRight", "Control+s", "Control+o", "Control+p", "Space"]))
        except Exception:
            pass
        if pg.errs:
            break
    body = await pg.locator("body").inner_text()
    alive = "Biaxial Flexural Strength" in body
    errs = pg.errs
    await ctx.close()
    return errs, alive


async def main():
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    async with async_playwright() as p:
        b = await p.chromium.launch()
        for s in range(seeds):
            errs, alive = await run(b, s, steps)
            rec(f"monkey run {s}: {steps} random actions, no errors, app still there", not errs and alive, str(errs[:2]))
        await b.close()
    summary()

asyncio.run(main())
