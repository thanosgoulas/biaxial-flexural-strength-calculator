"""Generate random and edge-case inputs for the engine comparison (the Python version Python vs v1.0 TypeScript)."""
import json, random, sys

random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 12345)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000

NASTY = [0.0, -0.0, 1e-9, -1e-9, 1e9, -1e9, 1.0, -1.0, 0.5, 1e-300, 1e300, 1e154, 1e155, 100.0, 0.999999, 1.000001]


def num(lo, hi, nasty=0.12):
    if random.random() < nasty:
        return random.choice(NASTY)
    r = random.random()
    if r < 0.15:  # log-uniform over wide range
        return 10 ** random.uniform(-9, 9) * random.choice([1, 1, 1, -1])
    if r < 0.25:  # round numbers
        return round(random.uniform(lo, hi), random.choice([0, 1, 2, 3]))
    return random.uniform(lo, hi)


def single():
    method = random.choice(["ror", "p3b", "b3b"])
    fu = random.choice(["N", "kN"])
    lu = random.choice(["mm", "m"])
    if method == "ror":
        D = num(5, 60)
        DS = num(2, 50) if random.random() < 0.7 else D * random.choice([1.0, 1.0000001, 0.99])
        DL = num(1, 30) if random.random() < 0.7 else DS * random.choice([1.0, 0.5, 0.999999])
        v = {"F": num(10, 5000), "h": num(0.2, 5), "nu": num(-0.5, 0.6), "DL": DL, "DS": DS, "D": D}
    elif method == "p3b":
        D = num(5, 40)
        r1 = num(2, 15) if random.random() < 0.7 else D / 2 * random.choice([1.0, 0.999999, 1.01])
        v = {"F": num(10, 3000), "h": num(0.2, 5), "nu": num(-0.5, 0.6), "r1": r1, "r2": num(0.1, 3), "D": D}
    else:
        v = {"F": num(10, 3000), "h": num(0.2, 5), "f": num(0.5, 3)}
    if lu == "m":
        for k in v:
            if k not in ("F", "nu", "f") and random.random() < 0.8:
                v[k] = v[k] / 1000
    return {"kind": "single", "method": method, "fu": fu, "lu": lu, "v": v}


def strengths():
    r = random.random()
    n = random.choice([0, 1, 2, 2, 3, 5, 7, 8, 9, 10, 15, 30, 31, 64, 127, 128, 129, 200, 257, 500, 1000])
    if r < 0.6:
        m = random.uniform(1.5, 40)
        s0 = 10 ** random.uniform(0, 4)
        xs = [s0 * random.weibullvariate(1, m) for _ in range(n)]
    elif r < 0.7:  # identical values
        xs = [random.uniform(10, 2000)] * n
    elif r < 0.8:  # rounded lab-like values with duplicates
        xs = [round(random.gauss(1000, 120), random.choice([0, 1, 2])) for _ in range(n)]
    elif r < 0.9:  # include zeros / negatives
        xs = [random.choice([0.0, -5.0, random.uniform(100, 1500)]) for _ in range(n)]
    else:  # extreme spreads
        xs = [10 ** random.uniform(-6, 6) for _ in range(n)]
    return xs


def batch():
    return {"kind": "batch", "s": strengths()}


TOKENS = ["", " ", "1", "965.66", "1e3", "-4", "abc", "Strength_MPa", "1_000", "inf", "nan", "0x10", "1,5",
          "  12.5 ", "+.5", "5.", ".", "1e", "\"7\"", "\"a,b\"", "1.2.3", "٣", "1e-400", "1e400", "Load_N"]


def csvtext():
    lines = []
    for _ in range(random.randint(0, 12)):
        k = random.randint(0, 4)
        lines.append(",".join(random.choice(TOKENS) for _ in range(k)))
    sep = random.choice(["\n", "\r\n"])
    t = sep.join(lines) + random.choice(["", sep])
    if random.random() < 0.2:
        t = "﻿" + t
    return {"kind": "csv", "t": t}


def fmt():
    x = random.choice([random.uniform(-1e4, 1e4), round(random.uniform(-100, 100), 3) + random.choice([0, 0.0005, 0.005, 0.5]),
                       random.choice([0.125, 0.375, 2.5, 0.5, 1.5, -0.125, 1e21, 1.5e22, 123456789.125, 0.0, -0.0]),
                       10 ** random.uniform(-12, 25)])
    return {"kind": "fmt", "x": x, "d": random.choice([0, 1, 2, 3, 4, 6])}


cases = []
for i in range(N):
    r = random.random()
    cases.append(single() if r < 0.55 else batch() if r < 0.8 else csvtext() if r < 0.9 else fmt())
json.dump(cases, sys.stdout, allow_nan=True)
