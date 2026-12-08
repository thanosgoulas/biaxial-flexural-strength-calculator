"""Runs every test suite and prints a summary.  Usage (from inside tests/):  python run_all.py [--quick]

Before running: build the app (node tools/build-windows.mjs, or `npm run build` in app/), then in tests/:
    npm ci  ·  pip install -r requirements.txt  ·  python -m playwright install chromium
"""
import subprocess, sys, re, time, os

SUITES = ["ui_suite", "files_test", "bridge_test", "ui_deep", "stress"]
quick = "--quick" in sys.argv
os.makedirs("out", exist_ok=True)
total_p = total_f = 0
t0 = time.time()
bad = []
for s in SUITES:
    r = subprocess.run([sys.executable, f"{s}.py"], capture_output=True, text=True, timeout=3600)
    p = len(re.findall(r"^PASS", r.stdout, re.M)); f = len(re.findall(r"^FAIL", r.stdout, re.M))
    crashed = r.returncode != 0 or "Traceback" in r.stderr + r.stdout
    total_p += p; total_f += f
    print(f"{s:12} {p:4} passed  {f:3} failed" + ("   (stopped with an error)" if crashed else ""), flush=True)
    if f or crashed:
        bad.append(s)
    open(os.path.join("out", f"{s}.log"), "w").write(r.stdout + r.stderr)
# measurement / setup CSV files: round trips, files from other programs, damaged files, fuzz
r = subprocess.run("npx --no-install tsx --tsconfig ../app/tsconfig.json csv_test.ts", shell=True, capture_output=True, text=True)
m_ = re.search(r"csv_test: (\d+) passed, (\d+) failed", r.stdout)
p, f = (int(m_.group(1)), int(m_.group(2))) if m_ else (0, 1)
total_p += p; total_f += f
print(f"{'csv_files':12} {p:4} passed  {f:3} failed", flush=True)
if f: bad.append("csv_files")
if not quick:
    print("\nMaths check against the Python version (5 × 20,000 random cases)…", flush=True)
    fz = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fuzz")
    for seed in range(1, 6):
        subprocess.run(f'"{sys.executable}" gen.py 20000 {seed} > cases.json', shell=True, cwd=fz, check=True)
        subprocess.run(f'"{sys.executable}" run_py.py cases.json > py.json', shell=True, cwd=fz, check=True)
        subprocess.run("node --experimental-strip-types --no-warnings run_ts.ts cases.json > ts.json", shell=True, cwd=fz, check=True)
        r = subprocess.run([sys.executable, "compare.py", "cases.json", "py.json", "ts.json"], capture_output=True, text=True, cwd=fz)
        fails = int(re.search(r"failures: (\d+)", r.stdout).group(1))
        total_p += 20000 - fails; total_f += fails
        print(f"  seed {seed}: {20000 - fails} identical, {fails} different   {r.stdout.splitlines()[2]}", flush=True)
        if fails:
            bad.append(f"fuzz seed {seed}")
    for fn in ("cases.json", "py.json", "ts.json"):
        try: os.remove(os.path.join(fz, fn))
        except OSError: pass
    r = subprocess.run([sys.executable, "monkey.py", "4", "300"], capture_output=True, text=True)
    p = len(re.findall(r"^PASS", r.stdout, re.M)); f = len(re.findall(r"^FAIL", r.stdout, re.M))
    total_p += p; total_f += f
    print(f"random clicking: {p} passed, {f} failed")
    if f: bad.append("monkey")
# the real desktop app (Linux build of the same wrapper), when the tools for it are installed
import shutil as _sh
if not quick and _sh.which("Xvfb") and _sh.which("xdotool") and _sh.which("zenity"):
    print("\nReal desktop app (wrapper + bridge + page)…", flush=True)
    r = subprocess.run([sys.executable, os.path.join("realapp", "run_realapp.py")], capture_output=True, text=True, timeout=1800)
    p = len(re.findall(r"^PASS", r.stdout, re.M)); f = len(re.findall(r"^FAIL", r.stdout, re.M))
    total_p += p; total_f += f
    print(f"real app: {p} passed, {f} failed")
    open(os.path.join("out", "realapp.log"), "w").write(r.stdout + r.stderr)
    if f or r.returncode: bad.append("realapp")
print(f"\n{total_p} passed, {total_f} failed in {time.time() - t0:.0f} s" + (f"  — see tests/out/*.log for: {', '.join(bad)}" if bad else ""))
sys.exit(1 if total_f or bad else 0)
