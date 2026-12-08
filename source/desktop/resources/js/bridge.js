// Desktop bridge for the Biaxial Flexural Strength Calculator v1.0 (Neutralino build).
// Gives the page native Save/Open dialogs, file writes to a known path (Save), app-level storage
// (settings and crash recovery), opens links in the user's own apps, and handles closing safely:
// the page may ask about unsaved work, but the window ALWAYS closes if the page does not answer.
(function () {
  var listeners = [], resolveReady, rejectReady;
  var ready = new Promise(function (res, rej) { resolveReady = res; rejectReady = rej; });
  ready.catch(function () {});
  var failed = false, connected = false;
  function fail(e) {
    rejectReady(e);
    if (!failed && !connected) { failed = true; try { window.dispatchEvent(new Event("biaxial-native-failed")); } catch (x) {} }
  }
  ready.then(function () { connected = true; }, function () {});
  setTimeout(function () { fail(new Error("The app's file helper did not start. Close and reopen the app.")); }, 15000);
  function ext(n) { var m = /\.([a-z0-9]+)$/i.exec(n); return m ? m[1].toLowerCase() : ""; }
  function filterFor(e) {
    if (e === "open") return [{ name: "Measurement or setup files", extensions: ["csv", "tsv", "txt", "bfs", "json"] }, { name: "All files", extensions: ["*"] }];
    if (e === "csv") return [{ name: "CSV or text table", extensions: ["csv", "tsv", "txt"] }, { name: "All files", extensions: ["*"] }];
    var names = { bfs: "Biaxial strength file", xlsx: "Excel workbook", png: "PNG image", svg: "SVG image" };
    return [{ name: names[e] || e.toUpperCase() + " file", extensions: [e] }];
  }

  // ---- the app's own data (settings, unsaved-work copy): plain files in %APPDATA%\BFS ----
  var dirP = null, sep = "\\";
  function dataDir() {
    if (!dirP) dirP = ready.then(function () {
      // Windows: %APPDATA%\BFS. Elsewhere (only used by the tests): the system data folder.
      return Neutralino.os.getEnv("APPDATA").catch(function () { return ""; }).then(function (a) {
        return a || Neutralino.os.getPath("data");
      }).then(function (a) {
        if (!a) throw new Error("No AppData folder");
        sep = a.indexOf("\\") >= 0 ? "\\" : "/";
        var d = a.replace(/[\\/]+$/, "") + sep + "BFS";
        return Neutralino.filesystem.createDirectory(d).catch(function () {}).then(function () { return d; });
      });
    });
    return dirP;
  }
  function dataFile(d, key) { return d + sep + key.replace(/[^a-z0-9_-]/gi, "") + ".json"; }
  var writing = {}, queued = {}, pending = 0, idle = [];
  function settle() { if (!pending) { var w = idle; idle = []; w.forEach(function (f) { f(); }); } }
  function writeNow(key, text) {
    pending++; writing[key] = true;
    var done = dataDir().then(function (d) {
      var dest = dataFile(d, key), tmp = dest + ".saving";
      if (!text) return Neutralino.filesystem.remove(dest).catch(function () {});
      // write a temporary copy first, then swap it in, so a crash never leaves a half-written file
      return Neutralino.filesystem.writeFile(tmp, text)
        .then(function () { return Neutralino.filesystem.remove(dest).catch(function () {}); })
        .then(function () { return Neutralino.filesystem.move(tmp, dest); });
    });
    return done.then(function () { return true; }, function () { return false; }).then(function (ok) {
      writing[key] = false; pending--;
      if (queued[key] !== undefined) { var q = queued[key]; delete queued[key]; writeNow(key, q.text).then(q.resolve); }
      settle();
      return ok;
    });
  }
  /** Run cb once every data file has been written (or after 2 s at most). */
  function afterWrites(cb) {
    var called = false; function go() { if (!called) { called = true; cb(); } }
    if (!pending) go(); else { idle.push(go); setTimeout(go, 2000); }
  }

  // ---- closing ----
  var closing = false, ackTimer = null;
  function hardExit() {
    try {
      Neutralino.app.exit().catch(function () { try { Neutralino.app.killProcess(); } catch (e) {} });
    } catch (e) {
      try { Neutralino.app.killProcess(); } catch (x) {}
    }
    // if exit() itself hangs, kill the process
    setTimeout(function () { try { Neutralino.app.killProcess(); } catch (e) {} }, 2000);
  }
  function askClose() {
    if (closing) { hardExit(); return; } // second press of X while a question is open: just close
    if (!listeners.length) { hardExit(); return; }
    closing = true;
    // the page must answer within 1.5 s (by showing its question), otherwise close anyway
    ackTimer = setTimeout(function () { hardExit(); }, 1500);
    try { listeners.forEach(function (cb) { cb("close-request"); }); } catch (e) { hardExit(); }
  }

  window.biaxialNative = {
    saveFile: function (o) {
      return ready.then(function () {
        var e = ext(o.defaultName);
        return Neutralino.os.getPath("documents").catch(function () { return ""; }).then(function (docs) {
          var start = o.defaultDir || docs;
          return Neutralino.os.showSaveDialog("Save", { defaultPath: start ? start + "/" + o.defaultName : o.defaultName, filters: filterFor(e) });
        }).then(function (p) {
          if (!p) return { status: "cancelled" };
          if (e && !p.toLowerCase().endsWith("." + e)) p += "." + e;
          return Neutralino.filesystem.writeBinaryFile(p, o.data).then(function () { return { status: "saved", path: p }; });
        });
      });
    },
    // Save straight to a known path (File > Save of an opened file). Written to a temporary file first,
    // then moved over the old one, so a failure half-way never leaves a damaged file.
    writeFile: function (path, data) {
      return ready.then(function () {
        var tmp = path + ".saving";
        return Neutralino.filesystem.writeBinaryFile(tmp, data)
          .then(function () { return Neutralino.filesystem.remove(path).catch(function () {}); })
          .then(function () { return Neutralino.filesystem.move(tmp, path); })
          .then(function () { return { status: "saved", path: path }; });
      });
    },
    openFile: function (kind) {
      return ready.then(function () {
        return Neutralino.os.showOpenDialog("Open", { filters: filterFor(kind === "csv" ? "csv" : "open"), multiSelections: false });
      }).then(function (paths) {
        var p = paths && paths[0]; if (!p) return null;
        return Neutralino.filesystem.readFile(p).then(function (text) { return { name: p.split(/[\\/]/).pop(), path: p, text: text }; });
      });
    },
    storageGet: function (key) {
      return dataDir().then(function (d) { return Neutralino.filesystem.readFile(dataFile(d, key)); }).catch(function () { return null; });
    },
    storageSet: function (key, value) {
      if (writing[key]) return new Promise(function (resolve) { if (queued[key]) queued[key].resolve(true); queued[key] = { text: value, resolve: resolve }; });
      return writeNow(key, value);
    },
    dataFolder: function () { return dataDir(); },
    setTitle: function (t) { ready.then(function () { return Neutralino.window.setTitle(t); }).catch(function () {}); },
    onMenu: function (cb) { listeners.push(cb); },
    // the page has shown its "save changes?" question: stop the safety timer
    closePending: function () { if (ackTimer) { clearTimeout(ackTimer); ackTimer = null; } },
    // the person chose to stay: the next press of X asks again
    closeCancelled: function () { closing = false; if (ackTimer) { clearTimeout(ackTimer); ackTimer = null; } },
    confirmClose: function () { afterWrites(hardExit); }
  };

  function start() {
    if (!window.Neutralino || !window.NL_PORT) { setTimeout(function () { fail(new Error("The app's file helper is missing. Close and reopen the app.")); }, 1500); return; }
    try { Neutralino.init(); } catch (e) { setTimeout(function () { fail(e); }, 1500); return; }
    Neutralino.events.on("ready", function () { resolveReady(); });
    Neutralino.events.on("windowClose", askClose);
    // This is an app, not a web browser: no reload/back/find shortcuts and no browser right-click menu
    // (a reload would disconnect the file helper). Text boxes keep their normal Cut/Copy/Paste menu.
    document.addEventListener("keydown", function (ev) {
      var k = (ev.key || "").toLowerCase(), c = ev.ctrlKey || ev.metaKey;
      if (k === "f5" || k === "browserrefresh" || k === "browserback" || k === "browserforward" || k === "f3" || k === "f7" ||
          (c && (k === "r" || k === "f" || k === "g" || k === "j" || k === "u" || k === "h" || k === "l")) ||
          (ev.altKey && (k === "arrowleft" || k === "arrowright" || k === "home"))) { ev.preventDefault(); }
    }, true);
    document.addEventListener("contextmenu", function (ev) {
      var t = ev.target;
      if (!(t && t.closest && t.closest("input, textarea, [contenteditable=true]"))) ev.preventDefault();
    }, true);
    document.addEventListener("click", function (ev) {
      var a = ev.target && ev.target.closest ? ev.target.closest("a[href]") : null;
      if (a && /^(https?:|mailto:)/i.test(a.href)) { ev.preventDefault(); Neutralino.os.open(a.href); }
    }, true);
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start); else start();
})();
