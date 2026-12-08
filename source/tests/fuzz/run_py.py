"""Run the fuzz cases through the Python version Python code (calculation classes copied verbatim;
the dispatch/statistics/export code below is copied from BiaxialApp with the tkinter parts removed)."""
import csv, io, json, math, sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "legacy"))
import numpy as np
from legacy_engine import StrengthCalculator, WeibullAnalysis

warnings.filterwarnings("ignore")
np.seterr(all="ignore")


def get_inputs_SI(values, force_unit, length_unit):  # BiaxialApp._get_inputs_SI
    f_scale = 1000.0 if force_unit == "kN" else 1.0
    l_scale = 1e-3 if length_unit == "mm" else 1.0
    out = {}
    for key, v in values.items():
        if key == "F":
            out[key] = v * f_scale
        elif key in ("nu", "f"):
            out[key] = v
        else:
            out[key] = v * l_scale
    return out


def calculate(method, vals):  # BiaxialApp._calculate
    if method == "ror":
        sigma = StrengthCalculator.ring_on_ring(vals["F"], vals["h"], vals["nu"], vals["DS"], vals["DL"], vals["D"])
    elif method == "p3b":
        sigma = StrengthCalculator.piston_on_three_balls(vals["F"], vals["h"], vals["nu"], vals["r1"], vals["r2"], vals["D"] / 2.0)
    else:
        sigma = StrengthCalculator.ball_on_three_balls(vals["F"], vals["h"], vals["f"])
    return sigma / 1e6


def results_csv(specimens, labels):  # BiaxialApp._export_results
    f = io.StringIO()
    w = csv.writer(f)
    w.writerow(["#", "Force (N)", "Strength (MPa)", "Method"])
    for i, s in enumerate(specimens, 1):
        w.writerow([i, f"{s['force_N']:.3f}", f"{s['sigma_MPa']:.3f}", s["method"]])
    for key in ("n", "m", "s0", "smean", "sstd"):
        w.writerow([])
        break
    w.writerow([])
    w.writerow(["Weibull statistics"])
    for key, label in [("n", "n"), ("m", "Weibull modulus m"), ("s0", "Characteristic strength sigma_0 (MPa)"),
                       ("smean", "Mean strength (MPa)"), ("sstd", "Std deviation (MPa)")]:
        w.writerow([label, labels[key]])
    return f.getvalue()


def plot_csv(strengths, m, s0):  # BiaxialApp._draw_weibull_plot + _export_plot_data
    x_sorted, P = WeibullAnalysis.probability_of_failure(strengths)
    ln_sigma = np.log(x_sorted)
    ln_lnP = np.log(np.log(1.0 / (1.0 - P)))
    d = {"sigma_sorted": x_sorted, "P": P, "ln_sigma": ln_sigma, "ln_lnP": ln_lnP}
    n = len(d["sigma_sorted"])
    ln_sig = d["ln_sigma"]
    x_fit = np.linspace(float(ln_sig.min()) - 0.05, float(ln_sig.max()) + 0.05, 100)
    y_fit = m * x_fit - m * np.log(s0)
    f = io.StringIO()
    w = csv.writer(f)
    w.writerow(["# Weibull plot data exported from Biaxial Flexural Strength Calculator v1.0"])
    w.writerow([f"# Weibull modulus m = {m:.4f}"])
    w.writerow([f"# Characteristic strength sigma_0 = {s0:.4f} MPa"])
    w.writerow([f"# Sample size n = {n}"])
    w.writerow([f"# Fit line equation: y = m * x - m * ln(sigma_0)  i.e.  y = {m:.4f} * x - {m * np.log(s0):.4f}"])
    w.writerow([])
    w.writerow(["# SECTION 1: Specimen data points (for scatter plot)"])
    w.writerow(["# X-axis: ln(sigma)  [sigma in MPa]"])
    w.writerow(["# Y-axis: ln(ln(1/(1-P)))  [dimensionless]"])
    w.writerow([])
    w.writerow(["Rank_i", "Strength_sigma (MPa)", "Probability_of_failure_P", "ln(sigma)", "ln(ln(1/(1-P)))"])
    for i in range(n):
        w.writerow([i + 1, f"{float(d['sigma_sorted'][i]):.4f}", f"{float(d['P'][i]):.6f}",
                    f"{float(d['ln_sigma'][i]):.6f}", f"{float(d['ln_lnP'][i]):.6f}"])
    w.writerow([])
    w.writerow(["# SECTION 2: MLE fit line (for line plot overlay)"])
    w.writerow(["# X-axis: ln(sigma)  [sigma in MPa]"])
    w.writerow(["# Y-axis: ln(ln(1/(1-P)))  [dimensionless]"])
    w.writerow([])
    w.writerow(["ln(sigma)_fit", "ln(ln(1/(1-P)))_fit"])
    for i in range(len(x_fit)):
        w.writerow([f"{float(x_fit[i]):.6f}", f"{float(y_fit[i]):.6f}"])
    return f.getvalue()


def import_csv(text):  # BiaxialApp._import_csv (file opened with encoding="utf-8-sig", newline="")
    if text.startswith("﻿"):
        text = text[1:]
    out = []
    for row in csv.reader(io.StringIO(text, newline="")):
        if not row:
            continue
        try:
            sigma = float(row[0])
        except ValueError:
            continue
        force = 0.0
        if len(row) > 1:
            try:
                force = float(row[1])
            except ValueError:
                force = 0.0
        out.append([force, sigma])
    return out


def num(x):
    x = float(x)
    return x if math.isfinite(x) else repr(x)


def run(c):
    k = c["kind"]
    try:
        if k == "single":
            si = get_inputs_SI(c["v"], c["fu"], c["lu"])
            return {"ok": num(calculate(c["method"], si))}
        if k == "batch":
            s = c["s"]
            if len(s) < 2:
                return {"err": "Add at least 2 specimens."}
            m, s0, n = WeibullAnalysis.fit(s)
            arr = np.asarray(s)
            labels = {"n": f"{n}", "m": f"{m:.2f}", "s0": f"{s0:.2f}", "smean": f"{arr.mean():.2f}", "sstd": f"{arr.std(ddof=1):.2f}"}
            specs = [{"force_N": 0.0, "sigma_MPa": v, "method": "Imported"} for v in s]
            res = {"m": num(m), "s0": num(s0), "n": n, "mean": num(arr.mean()), "std": num(arr.std(ddof=1)), "labels": labels,
                   "results_csv": results_csv(specs, labels)}
            if all(v > 0 for v in s) and math.isfinite(m) and math.isfinite(s0) and m > 0 and s0 > 0:
                res["plot_csv"] = plot_csv(s, m, s0)
            return res
        if k == "csv":
            return {"rows": [[num(a), num(b)] for a, b in import_csv(c["t"])]}
        if k == "fmt":
            return {"s": f"{c['x']:.{c['d']}f}", "sc": f"{c['x']:,.{c['d']}f}"}
    except (ValueError, OverflowError, ZeroDivisionError, RuntimeError) as e:
        return {"err": str(e)}


if __name__ == "__main__":
    cases = json.load(open(sys.argv[1]))
    json.dump([run(c) for c in cases], sys.stdout, allow_nan=True)
