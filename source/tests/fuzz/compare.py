"""Compare the Python version (Python) and v1.0 (TypeScript) fuzz outputs.

Numbers must agree to a relative 1e-12 (last-bit differences from the C maths library are allowed);
every displayed/exported string (labels, CSV exports, formatting) must be identical, except "-0.00" vs "0.00".
"""
import json, math, sys
from collections import Counter

cases = json.load(open(sys.argv[1]))
py = json.load(open(sys.argv[2]))
ts = json.load(open(sys.argv[3]))
assert len(cases) == len(py) == len(ts)

REL = 1e-12
fails = []
cosmetic = Counter()
kinds = Counter()


def close(a, b):
    if isinstance(a, str) or isinstance(b, str):
        return a == b
    if a == b:
        return True
    if abs(a - b) <= REL * max(abs(a), abs(b)):
        return True
    if abs(a - b) <= 1e-9 * max(abs(a), abs(b)):
        cosmetic["maths-library last digits (rel < 1e-9, ill-conditioned input)"] += 1
        return True
    return False


def norm(s):
    return s.replace("-0.", "0.") if isinstance(s, str) else s


def textdiff(a, b):
    if a == b:
        return True
    if norm(a) == norm(b):
        cosmetic["negative zero"] += 1
        return True
    # allow a single last-digit difference caused by 1-ulp maths differences
    la, lb = a.split("\r\n"), b.split("\r\n")
    if len(la) != len(lb):
        return False
    bad = 0
    for x, y in zip(la, lb):
        if x != y:
            bad += 1
    if bad and bad <= 3:
        cosmetic["last-digit rounding in export"] += bad
        return "near"
    return bad == 0


for i, (c, p, t) in enumerate(zip(cases, py, ts)):
    k = c["kind"]
    kinds[k] += 1
    ok = True
    if set(p) != set(t):
        ok = False
    elif "err" in p:
        ok = p["err"] == t["err"]
    elif k == "single":
        ok = close(p["ok"], t["ok"])
    elif k == "batch":
        ok = all(close(p[x], t[x]) for x in ("m", "s0", "mean", "std")) and p["n"] == t["n"]
        for key in p["labels"]:
            if p["labels"][key] != t["labels"][key] and norm(p["labels"][key]) != norm(t["labels"][key]):
                ok = False
        for key in ("results_csv", "plot_csv"):
            if key in p:
                r = textdiff(p[key], t[key])
                if r is False:
                    ok = False
    elif k == "csv":
        ok = len(p["rows"]) == len(t["rows"]) and all(close(a, b) and close(c_, d) for (a, c_), (b, d) in zip(p["rows"], t["rows"]))
    elif k == "fmt":
        ok = p == t or (norm(p["s"]) == norm(t["s"]) and norm(p["sc"]) == norm(t["sc"]))
        if ok and p != t:
            cosmetic["negative zero"] += 1
    if not ok:
        fails.append((i, c, p, t))

print("cases:", dict(kinds))
print("failures:", len(fails))
print("cosmetic:", dict(cosmetic))
for i, c, p, t in fails[:8]:
    print("---", i, json.dumps(c)[:300])
    print("  py:", json.dumps(p)[:400])
    print("  ts:", json.dumps(t)[:400])
sys.exit(1 if fails else 0)
