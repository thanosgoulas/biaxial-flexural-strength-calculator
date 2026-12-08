// TEST-ONLY hook, added to a temporary copy of the app by run_realapp.py (never shipped).
// Every 200 ms: carries out the next command from <dir>/cmd.json (click a button, fill a box) and
// writes what is on screen to <dir>/state.json, through the app's own native file functions.
(function () {
  var DIR = "__RT_DIR__", lastId = 0, busy = false;
  function text(el) { return el ? el.innerText.replace(/\s+/g, " ").trim() : null; }
  function byText(sel, t) {
    return Array.prototype.slice.call(document.querySelectorAll(sel)).find(function (e) {
      return text(e) === t || e.getAttribute("aria-label") === t;
    });
  }
  function run(c) {
    if (c.click) { var b = byText("button, [role=menuitem], [role=tab], [role=radio], [role=switch]", c.click); if (b) b.click(); return !!b; }
    if (c.js) {
      window.__jsResult = "pending";
      Promise.resolve().then(function () { return (0, eval)(c.js); }).then(function (r) { window.__jsResult = JSON.stringify(r === undefined ? null : r); },
        function (e) { window.__jsResult = "ERROR " + JSON.stringify(e && (e.code || e.message) ? { code: e.code, message: e.message } : String(e)); });
      return true;
    }
    if (c.fill) {
      var i = document.querySelector(c.fill[0]); if (!i) return false;
      var set = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, "value").set; set.call(i, c.fill[1]);
      i.dispatchEvent(new Event("input", { bubbles: true })); return true;
    }
    return false;
  }
  function tick() {
    if (busy || !window.Neutralino) return;
    busy = true;
    Neutralino.filesystem.readFile(DIR + "/cmd.json").then(function (t) {
      var c = JSON.parse(t);
      if (c.id > lastId) { lastId = c.id; c.ok = run(c); }
    }).catch(function () {}).then(function () {
      var dlg = document.querySelector("[role=alertdialog]");
      var kpi = document.querySelector("[data-kpi='Sample size, n']");
      var st = {
        lastCmd: lastId,
        dialog: dlg ? text(dlg.querySelector("h2")) : null,
        fileStatus: text(document.querySelector("[data-testid=file-status]")),
        batchTab: text(Array.prototype.slice.call(document.querySelectorAll("[role=tab]"))[1]),
        result: text(document.querySelector("[data-testid=result-value]")),
        dark: document.documentElement.classList.contains("dark"),
        title: document.title,
        n: kpi ? kpi.dataset.kpiValue : null,
        js: window.__jsResult || null,
        t: Date.now(),
      };
      return Neutralino.filesystem.writeFile(DIR + "/state.json", JSON.stringify(st));
    }).catch(function () {}).then(function () { busy = false; });
  }
  setTimeout(function () { setInterval(tick, 200); }, 800);
})();
