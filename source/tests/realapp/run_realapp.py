"""Tests the REAL desktop app: the Neutralinojs wrapper (Linux build of the same wrapper as the Windows .exe),
the real bridge.js and the built page, in a virtual screen. Closing is done the way the window's X button does it
(WM_DELETE_WINDOW), keys are real key presses, crashes are real process kills, and files are really written.

Needs Linux with: Xvfb, xdotool, zenity, libwebkit2gtk-4.1, python-xlib. Run after building (desktop/resources/index.html):
    python tests/realapp/run_realapp.py
"""
import csv, io, json, os, shutil, signal, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DESK = ROOT / "desktop"
RT = Path("/tmp/bfsc-realapp")
DISPLAY = ":97"
results = []


def rec(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name + (f"  — {detail}" if detail and not ok else ""), flush=True)


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, env={**os.environ, "DISPLAY": DISPLAY}, capture_output=True, text=True, **kw)


class App:
    """One running copy of the app, with its own data folder (like a fresh Windows user profile unless shared)."""

    def __init__(self, home: Path, name="a"):
        self.home = home
        self.dir = RT / f"run-{name}"
        self.cmd_id = 0
        if self.dir.exists():
            shutil.rmtree(self.dir)
        shutil.copytree(DESK, self.dir / "app", ignore=shutil.ignore_patterns("node_modules", "dist"))
        idx = self.dir / "app" / "resources" / "index.html"
        hook = (ROOT / "tests" / "realapp" / "hook.js").read_text().replace("__RT_DIR__", str(self.dir))
        (self.dir / "app" / "resources" / "js" / "hook.js").write_text(hook)
        html = idx.read_text()
        idx.write_text(html.replace("</body>", '<script src="/js/hook.js"></script></body>'))
        (self.dir / "cmd.json").write_text(json.dumps({"id": 0}))
        env = {**os.environ, "DISPLAY": DISPLAY, "HOME": str(home), "XDG_CONFIG_HOME": str(home / ".config"), "XDG_DATA_HOME": str(home / ".local/share")}
        self.p = subprocess.Popen([str(self.dir / "app/bin/neutralino-linux_x64"), "--load-dir-res", "--path=."], cwd=self.dir / "app", env=env,
                                  stdout=open(self.dir / "app.log", "w"), stderr=subprocess.STDOUT)

    def state(self, wait=6.0):
        t0 = time.time()
        while time.time() - t0 < wait:
            try:
                s = json.loads((self.dir / "state.json").read_text())
                if s.get("lastCmd") == self.cmd_id:
                    return s
            except Exception:
                pass
            time.sleep(0.15)
        return {}

    def do(self, **cmd):
        self.cmd_id += 1
        (self.dir / "cmd.json").write_text(json.dumps({"id": self.cmd_id, **cmd}))
        time.sleep(0.5)
        return self.state()

    def alive(self):
        return self.p.poll() is None

    def wait_exit(self, s=4.0):
        t0 = time.time()
        while time.time() - t0 < s:
            if not self.alive():
                return True
            time.sleep(0.1)
        return False

    def press_x(self):
        sh(f"python3 {ROOT/'tests/realapp/wmclose.py'} {self.p.pid}")

    def keys(self, k):
        wid = self.window()
        if wid:
            sh(f"xdotool windowfocus --sync {wid} key --clearmodifiers {k}")

    def window(self):
        r = sh(f"xdotool search --pid {self.p.pid} --name Biaxial")
        ids = r.stdout.split()
        return ids[-1] if ids else None

    def kill(self):
        if self.alive():
            self.p.kill()
            self.p.wait()


def zenity_type(path):
    """Answer the native file dialog (zenity on Linux) by typing a path into its Name / location box."""
    for _ in range(40):
        z = sh("xdotool search --class zenity").stdout.split()
        if z:
            time.sleep(1.0)
            loc = sh(f"xdotool getwindowgeometry --shell {z[0]}").stdout
            g = dict(l.split("=") for l in loc.split() if "=" in l)
            x, y, w = int(g.get("X", 0)), int(g.get("Y", 0)), int(g.get("WIDTH", 800))
            sh(f"xdotool key ctrl+l")  # Open dialog: show the location box (no effect in Save)
            time.sleep(0.3)
            sh(f"xdotool mousemove {x + w // 2} {y + 16} click 1")
            sh("xdotool key ctrl+a BackSpace")
            sh(f"xdotool type --delay 15 '{path}'")
            time.sleep(0.6)
            sh("xdotool key Return")
            time.sleep(1.0)
            if sh("xdotool search --class zenity").stdout.split():  # overwrite question, or a completion popup
                sh("xdotool key Return")
                time.sleep(0.6)
            return True
        time.sleep(0.25)
    return False


def main():
    if RT.exists():
        shutil.rmtree(RT)
    RT.mkdir(parents=True)
    xv = subprocess.Popen(["Xvfb", DISPLAY, "-screen", "0", "1600x1000x24"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(1)
    home = RT / "home"
    home.mkdir()
    files = RT / "files"
    files.mkdir()
    try:
        # 1. start and close
        a = App(home)
        s = a.state(10)
        rec("the real app starts and shows the calculator", s.get("title", "").endswith("Biaxial Flexural Strength Calculator v1.0"), str(s)[:120])
        a.press_x()
        rec("X with nothing to save: the app exits within 4 s", a.wait_exit())
        a.kill()

        # 2. unsaved work: the question, Cancel, then a second X
        a = App(home)
        a.state(10)
        a.do(click="Load example"); s = a.do(click="Add to batch")
        rec("adding a specimen marks the work unsaved (title)", s.get("title", "").startswith("•"), s.get("title"))
        a.press_x(); time.sleep(0.8); s = a.do()
        rec("X with unsaved work asks 'Save changes…?' and the app stays open", s.get("dialog", "") and "Save changes" in s["dialog"] and a.alive(), str(s.get("dialog")))
        time.sleep(2.5)
        rec("the window does not close by itself while the question is on screen", a.alive())
        s = a.do(click="Cancel"); time.sleep(0.5); s = a.do()
        rec("Cancel: the app stays open with the work", a.alive() and not s.get("dialog") and s.get("title", "").startswith("•"), f"alive={a.alive()} {s}")
        a.press_x(); time.sleep(0.8); a.press_x()
        rec("X pressed twice: the app exits", a.wait_exit())
        a.kill()

        # 3. Don't save
        a = App(home)
        a.state(10)
        a.do(click="Load example"); a.do(click="Add to batch")
        a.press_x(); time.sleep(0.8)
        a.do(click="Don't save")
        rec("'Don't save': the app exits", a.wait_exit())
        a.kill()

        # 4. Save to a real file, save again in place, then close cleanly
        f1 = files / "test one.csv"
        a = App(home)
        a.state(10)
        a.do(click="Load example"); a.do(click="Add to batch")
        a.keys("ctrl+s")
        rec("Ctrl+S opens the native Save dialog", zenity_type(str(f1)))
        time.sleep(1.5)
        rows_ = list(csv.reader(io.StringIO(f1.read_text(encoding="utf-8-sig")))) if f1.exists() else []
        ok = len(rows_) == 2 and rows_[0][:3] == ["Specimen", "Force_N", "Strength_MPa"]
        s = a.do()
        rec("the .csv file is written to disk with the specimen (a real table)", ok, str(rows_[:2]))
        rec("the title shows the file name, saved", s.get("title", "").startswith("test one.csv —"), s.get("title"))
        a.do(fill=["#field-F", "300"]); a.do(click="Add to batch")
        a.keys("ctrl+s"); time.sleep(1.5)
        rows_ = list(csv.reader(io.StringIO(f1.read_text(encoding="utf-8-sig"))))
        rec("Ctrl+S again saves in place without a dialog (2 specimens now)", len(rows_) == 3 and not sh("xdotool search --class zenity").stdout.strip())
        rec("no temporary file is left behind", not (files / "test one.csv.saving").exists())
        a.press_x()
        rec("X after saving: the app exits straight away", a.wait_exit())
        a.kill()

        # 5. open the file in a new session
        a = App(home)
        a.state(10)
        a.keys("ctrl+o")
        rec("Ctrl+O opens the native Open dialog", zenity_type(str(f1)))
        time.sleep(1.2)
        s = a.do()
        rec("the saved file opens with its 2 specimens", "2" in (s.get("batchTab") or "") and "test one.csv" in (s.get("fileStatus") or ""), str(s)[:160])
        a.press_x()
        rec("X after opening (nothing changed): the app exits", a.wait_exit())
        a.kill()

        # 6. crash recovery: kill the app with unsaved work
        a = App(home)
        a.state(10)
        a.do(click="Load example"); a.do(click="Add to batch"); a.do(fill=["#field-F", "250"]); a.do(click="Add to batch")
        time.sleep(3)
        a.p.send_signal(signal.SIGKILL); a.p.wait()
        b = App(home, "b")
        time.sleep(2); s = b.do()
        rec("after a crash, the next start offers 'Restore unsaved work?'", s.get("dialog") == "Restore unsaved work?", str(s.get("dialog")))
        b.do(click="Restore"); time.sleep(0.5); s = b.do()
        rec("Restore brings back both specimens, marked unsaved", "2" in (s.get("batchTab") or "") and s.get("title", "").startswith("•"), str(s)[:160])
        b.press_x(); time.sleep(0.8); b.do(click="Don't save")
        rec("…and the app then closes normally", b.wait_exit())
        b.kill()
        c = App(home, "c")
        time.sleep(2); s = c.do()
        rec("after closing normally there is nothing to restore", not s.get("dialog"), str(s.get("dialog")))
        c.press_x(); c.wait_exit(); c.kill()

        # 7. appearance is kept between starts
        a = App(home)
        a.state(10)
        a.do(click="Appearance"); s = a.do(click="Dark mode")
        rec("dark mode switches on", s.get("dark") is True)
        a.press_x(); a.wait_exit(); a.kill()
        a = App(home, "d")
        s = a.state(10)
        rec("dark mode is still on after restarting", s.get("dark") is True)
        data = home / ".local/share/BFS"
        rec("settings are a plain file in the app's own data folder (BFS)", (data / "settings.json").exists() and json.loads((data / "settings.json").read_text()).get("dark") is True, str(sorted(p_.name for p_ in data.iterdir()) if data.exists() else "no folder"))
        rec("no .tmp or .storage folder next to the program", not (a.dir / "app" / ".tmp").exists() and not (a.dir / "app" / ".storage").exists(), str(sorted(n.name for n in (a.dir / "app").iterdir())))
        a.press_x(); a.wait_exit(); a.kill()

        # 8. two copies at once, and 10 quick start/close cycles (no leftover processes)
        a, b = App(home, "e"), App(home, "f")
        sa, sb = a.state(10), b.state(10)
        rec("two copies of the app can run at the same time", bool(sa) and bool(sb))
        a.press_x(); b.press_x()
        rec("…and both close", a.wait_exit() and b.wait_exit())
        a.kill(); b.kill()
        ok = True
        for i in range(10):
            x = App(home, f"loop{i}")
            if not x.state(10):
                ok = False
            x.press_x()
            if not x.wait_exit():
                ok = False
            x.kill()
        rec("10 start/close cycles: every one starts and exits", ok)
        left = sh("ps -C neutralino-linu -o pid=").stdout.split()
        rec("no app processes left running", not left, str(left))
    finally:
        sh("pkill -f neutralino-linux_x64")
        xv.terminate()
    print(f"\nSUMMARY: {sum(1 for r in results if r[1])} passed, {sum(1 for r in results if not r[1])} failed")
    sys.exit(1 if any(not r[1] for r in results) else 0)


if __name__ == "__main__":
    main()
