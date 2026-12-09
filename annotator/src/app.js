/* ==== app: the browser UI =================================================
 * State: one session document `doc` (JSON, no data) + `datasets` by trace.
 * Every edit is a snapshot on the undo stack. Each frame: compute results
 * (model) -> build display scene -> SVG. Exports build the same scene in
 * export mode. Direct manipulation hit-tests the scene's layout.
 * ======================================================================== */
{
  const { core, io, format, model, scene: SC, svg: SV, pdf: PD, raster: RA } = window.HPLC;
  const $ = function (s, r) { return (r || document).querySelector(s); };
  const $$ = function (s, r) { return Array.from((r || document).querySelectorAll(s)); };

  let doc = model.defaultDoc();
  const datasets = {};
  const detCache = new Map();
  let results = { traces: [], notices: [], provenance: model.provenance(doc, null) };
  let sceneObj = null;
  let selection = null; // {kind:"peak", traceId, peakId} | {kind:"ann", id}
  let tool = "select";
  let exampleLoaded = false;
  const undoStack = [], redoStack = [];
  let pending = null;
  let raf = 0, fullRender = true;
  let drag = null;
  let scale = 1;
  let lastPointer = null;

  // ------------------------------------------------------------ undo
  function snap() { return JSON.stringify(doc); }
  function begin() { if (pending == null) pending = snap(); }
  function end() {
    if (pending == null) return;
    if (pending !== snap()) { undoStack.push(pending); if (undoStack.length > 300) undoStack.shift(); redoStack.length = 0; }
    pending = null;
    updateUndo();
  }
  function edit(fn) { begin(); fn(); end(); invalidate(true); }
  function undo() { end(); if (!undoStack.length) return; redoStack.push(snap()); doc = JSON.parse(undoStack.pop()); replaced(); }
  function redo() { end(); if (!redoStack.length) return; undoStack.push(snap()); doc = JSON.parse(redoStack.pop()); replaced(); }
  function replaced() { syncControls(); renderFiles(); renderAnnotations(); updateUndo(); invalidate(true); }
  function updateUndo() { $("#btn-undo").disabled = !undoStack.length; $("#btn-redo").disabled = !redoStack.length; }

  // ------------------------------------------------------------ render
  function invalidate(full) { if (full) fullRender = true; if (!raf) raf = requestAnimationFrame(render); }

  function stageFit() {
    const st = $("#stage");
    const W = doc.figure.width_mm * SC.MM, H = doc.figure.height_mm * SC.MM;
    const aw = Math.max(50, st.clientWidth - 36), ah = Math.max(50, st.clientHeight - 36);
    scale = Math.min(aw / W, ah / H);
    return { W: W, H: H };
  }

  function selPeak() { return selection && selection.kind === "peak" ? selection : null; }

  function render() {
    raf = 0;
    results = model.compute(doc, datasets, detCache);
    // keep selection valid
    if (selection && selection.kind === "peak" && !findPeak(selection.traceId, selection.peakId)) selection = null;
    if (selection && selection.kind === "ann" && !doc.annotations.find(function (a) { return a.id === selection.id; })) selection = null;
    const f = stageFit();
    const dpr = window.devicePixelRatio || 1;
    sceneObj = SC.build(doc, results, { mode: "display", pxPerPt: scale * dpr, selection: selPeak() });
    const Wpx = Math.round(f.W * scale), Hpx = Math.round(f.H * scale);
    $("#fig").innerHTML = SV.toSVG(sceneObj, { display: true, pxWidth: Wpx, pxHeight: Hpx, idPrefix: "d" });
    const sheet = $("#sheet");
    sheet.style.width = Wpx + "px"; sheet.style.height = Hpx + "px";
    $("#overlay").setAttribute("viewBox", "0 0 " + f.W + " " + f.H);
    if (!(drag && drag.type === "bound")) renderTable(); else renderTable(true);
    renderNotices();
    renderCalibration();
    if (fullRender) { fullRender = false; }
    if (lastPointer) readout(lastPointer);
    if (!$("#export-modal").hidden) renderExportInfo();
  }

  function findPeak(traceId, peakId) {
    const R = results.traces.find(function (t) { return t.id === traceId; });
    return R ? R.peaks.find(function (p) { return p.id === peakId; }) : null;
  }

  // ------------------------------------------------------------ table
  function fmtNum(v, d) { return v == null ? "" : format.fixed(v, d); }
  function esc(s) { return SV.esc(s == null ? "" : s); }

  function renderTable(liveOnly) {
    const tb = $("#peak-table tbody");
    const active = document.activeElement;
    if (!liveOnly && active && tb.contains(active)) return; // don't clobber typing
    const rows = [];
    let count = 0;
    const mwOn = !!(results.calibration && results.calibration.fit);
    $("#th-mw").hidden = !mwOn;
    for (const R of results.traces) {
      for (const pk of R.peaks) {
        count++;
        const sel = selection && selection.kind === "peak" && selection.traceId === R.id && selection.peakId === pk.id;
        const r = pk.record;
        const bsel = (r && r.baseline) || "";
        const pts = r && r.baseline_points ? r.baseline_points.map(function (p) { return p[0] + "," + p[1]; }).join("; ") : "";
        rows.push('<tr data-trace="' + esc(R.id) + '" data-peak="' + esc(pk.id) + '"' + (sel ? ' class="sel"' : "") + ">" +
          '<td><span class="sw" style="background:' + esc(R.color) + '"></span>' + esc(R.label) + "</td>" +
          '<td class="num">' + pk.number + (pk.manual ? "<sup>m</sup>" : pk.edited ? "<sup>e</sup>" : "") + "</td>" +
          '<td><input class="name" data-f="name" value="' + esc(pk.name) + '" placeholder="name" aria-label="Peak name"></td>' +
          '<td class="num">' + fmtNum(pk.time, 3) + "</td>" +
          '<td class="num">' + fmtNum(pk.startTime, 3) + "</td>" +
          '<td class="num">' + fmtNum(pk.endTime, 3) + "</td>" +
          '<td class="num">' + format.pyFormat(pk.height, ".4g") + "</td>" +
          '<td class="num">' + format.pyFormat(pk.area, ".5g") + "</td>" +
          '<td class="num"><b>' + fmtNum(pk.areaPct, 2) + "</b></td>" +
          (mwOn ? '<td class="num"' + (pk.mwExtrapolated ? ' title="Outside the standards\' retention range (extrapolated)"' : "") + ">" + (pk.mw == null ? "" : format.pyFormat(pk.mw, pk.mw >= 100 ? ".0f" : pk.mw >= 10 ? ".1f" : ".2f") + (pk.mwExtrapolated ? '<span class="mwx">*</span>' : "")) + "</td>" : "") +
          '<td><select data-f="baseline" aria-label="Baseline"><option value=""' + (bsel === "" ? " selected" : "") + ">default (" + esc(doc.integration.baseline) + ")</option>" +
          ["none", "drop", "linear", "manual"].map(function (m) { return '<option value="' + m + '"' + (bsel === m ? " selected" : "") + ">" + m + "</option>"; }).join("") + "</select>" +
          (pk.baselineMethod === "manual" ? ' <input class="lab" data-f="points" value="' + esc(pts) + '" placeholder="t,y; t,y" aria-label="Manual baseline points">' : "") + "</td>" +
          '<td><input class="lab" data-f="label" value="' + esc(r && r.label != null ? r.label.replace(/\n/g, "\\n") : "") + '" placeholder="' + esc(pk.labelText.replace(/\n/g, " / ")) + '" aria-label="Label override"></td>' +
          '<td class="act"><button data-act="reset" title="Reset to auto (R)" aria-label="Reset to auto">↺</button> <button data-act="del" title="Remove peak (Delete)" aria-label="Remove peak">✕</button></td></tr>');
      }
    }
    if (!count) rows.push('<tr class="empty"><td colspan="' + (mwOn ? 13 : 12) + '">' + (results.traces.length ? "No peaks retained. Lower the minimum height or prominence, or double-click a peak on the figure to add it." : "No data yet. Open CSV files or a folder, or drop them on the window.") + "</td></tr>");
    tb.innerHTML = rows.join("");
    $("#peak-count").textContent = count ? "(" + count + ")" : "";
  }

  function renderNotices() {
    const items = [];
    for (const n of results.notices) items.push({ level: n.level, text: n.text, act: n.kind === "std-lost" ? { kind: "stdclear", stdId: n.stdId } : null });
    for (const R of results.traces) {
      for (const n of R.notices) items.push({ level: n.level, text: R.label + ": " + n.text, act: n.kind === "unmatched" ? { kind: "forget", traceId: R.id, recordId: n.recordId } : null });
      for (const x of R.excluded) items.push({ level: x.reason === "removed" ? "info" : "warn", text: R.label + ": " + x.text, act: x.peak.record ? { kind: x.reason === "removed" ? "restore" : x.reason === "crossed" ? "resetbounds" : "resetbase", traceId: R.id, recordId: x.peak.record.id } : null });
    }
    const label = { restore: "Restore", resetbounds: "Reset bounds", forget: "Discard edit", resetbase: "Reset baseline", stdclear: "Clear assignment" };
    $("#notice-list").innerHTML = items.length ? items.map(function (n, i) {
      return '<li class="' + esc(n.level) + '"><span class="lvl">' + (n.level === "error" ? "Error" : n.level === "warn" ? "Check" : "Note") + "</span><span>" + esc(n.text) + "</span>" +
        (n.act ? '<button class="btn small" data-i="' + i + '">' + label[n.act.kind] + "</button>" : "") + "</li>";
    }).join("") : '<li class="info"><span class="lvl">Note</span><span>Nothing to report.</span></li>';
    $("#notice-list")._items = items;
    const warn = items.filter(function (n) { return n.level !== "info"; }).length;
    $("#notice-count").textContent = warn ? String(warn) : "";
  }

  // ------------------------------------------------------------ controls
  const BIND = [
    ["#technique", "technique", "select"],
    ["#det-height", "detection.min_height_pct", "num"], ["#det-height-r", "detection.min_height_pct", "num"],
    ["#det-prom", "detection.prominence_pct", "num"], ["#det-prom-r", "detection.prominence_pct", "num"],
    ["#det-dist", "detection.distance", "numnull"],
    ["#det-smooth", "detection.smooth", "check"],
    ["#det-window", "detection.window", "num"], ["#det-poly", "detection.polyorder", "num"],
    ["#det-on", "detection.detect_on", "select"],
    ["#int-baseline", "integration.baseline", "select"],
    ["#view-link", "view.link_traces", "check"],
    ["#lab-show", "labels.show", "check"], ["#lab-template", "labels.template", "tpl"],
    ["#lab-size", "labels.size", "numnull"], ["#lab-leader", "labels.leader", "select"],
    ["#view-norm", "view.normalize", "select"],
    ["#view-offset", "view.offset_pct", "num"], ["#view-offset-r", "view.offset_pct", "num"],
    ["#view-regions", "view.show_regions", "check"], ["#view-bounds", "view.show_bounds", "check"],
    ["#ax-xstep", "style.ticks_x", "numnull"], ["#ax-ystep", "style.ticks_y", "numnull"],
    ["#ax-xlabel", "style.x_label", "textnull"], ["#ax-ylabel", "style.y_label", "textnull"],
    ["#ax-log", "style.y_scale", "log"], ["#ax-grid", "style.grid", "check"], ["#ax-box", "style.box", "check"],
    ["#ax-legend", "style.legend", "select"],
    ["#st-palette", "style.palette", "select"], ["#st-font", "style.font", "select"], ["#st-size", "style.font_size", "num"],
    ["#st-lw", "style.line_width", "num"], ["#st-aw", "style.axis_width", "num"],
    ["#exp-font", "style.font", "select"], ["#exp-size", "style.font_size", "num"],
    ["#exp-lw", "style.line_width", "num"], ["#exp-aw", "style.axis_width", "num"],
    ["#exp-bg", "figure.background", "select"], ["#exp-embed", "figure.embed_data", "check"],
    ["#cal-on", "calibration.enabled", "check"], ["#cal-degree", "calibration.degree", "num"], ["#cal-axis", "calibration.mw_axis", "check"],
  ];
  function getPath(o, p) { return p.split(".").reduce(function (a, k) { return a == null ? a : a[k]; }, o); }
  function setPath(o, p, v) { const ks = p.split("."); const last = ks.pop(); ks.reduce(function (a, k) { return a[k]; }, o)[last] = v; }
  function readCtl(el, type) {
    if (type === "check") return el.checked;
    if (type === "log") return el.checked ? "log" : "linear";
    if (type === "num") { const v = parseFloat(el.value); return isFinite(v) ? v : null; }
    if (type === "numnull") { const v = parseFloat(el.value); return el.value === "" || !isFinite(v) ? null : v; }
    if (type === "textnull") return el.value.trim() === "" ? null : el.value;
    if (type === "tpl") return el.value.replace(/\\n/g, "\n");
    return el.value;
  }
  function writeCtl(el, type, v) {
    if (type === "check") el.checked = !!v;
    else if (type === "log") el.checked = v === "log";
    else if (type === "tpl") el.value = String(v == null ? "" : v).replace(/\n/g, "\\n");
    else el.value = v == null ? "" : v;
  }
  function syncControls() {
    for (const b of BIND) { const el = $(b[0]); if (el && document.activeElement !== el) writeCtl(el, b[2], getPath(doc, b[1])); }
    const tech = core.TECHNIQUES[doc.technique] || core.TECHNIQUES.HPLC;
    $("#ax-xlabel").placeholder = tech.xLabel; $("#ax-ylabel").placeholder = tech.yLabel;
    const v = doc.view;
    $("#ax-xmin").value = v.x ? +v.x[0].toPrecision(6) : ""; $("#ax-xmax").value = v.x ? +v.x[1].toPrecision(6) : "";
    $("#ax-ymin").value = v.y ? +v.y[0].toPrecision(6) : ""; $("#ax-ymax").value = v.y ? +v.y[1].toPrecision(6) : "";
    $$("[data-mode]").forEach(function (b) { b.setAttribute("aria-checked", String(b.dataset.mode === v.mode)); });
    $("#det-height-r").max = Math.max(50, doc.detection.min_height_pct || 0);
    syncExportControls();
  }
  function bindControls() {
    for (const b of BIND) {
      const el = $(b[0]);
      if (!el) continue;
      const apply = function () {
        const val = readCtl(el, b[2]);
        if ((b[2] === "num") && val == null) return;
        begin();
        setPath(doc, b[1], val);
        if (b[1] === "technique") { const t = core.TECHNIQUES[val]; doc.detection.window = t.window; doc.detection.polyorder = t.polyorder; }
        // mirror range/number pairs immediately
        for (const o of BIND) if (o[1] === b[1] && o[0] !== b[0]) { const e2 = $(o[0]); if (e2) writeCtl(e2, o[2], val); }
        if (b[1] === "technique") { $("#det-window").value = doc.detection.window; $("#det-poly").value = doc.detection.polyorder; }
        invalidate(true);
      };
      el.addEventListener("input", apply);
      el.addEventListener("change", function () { apply(); end(); });
    }
    const axIn = function () {
      const a = parseFloat($("#ax-xmin").value), b = parseFloat($("#ax-xmax").value);
      const c = parseFloat($("#ax-ymin").value), d = parseFloat($("#ax-ymax").value);
      edit(function () {
        doc.view.x = isFinite(a) && isFinite(b) && b > a ? [a, b] : null;
        doc.view.y = isFinite(c) && isFinite(d) && d > c ? [c, d] : null;
      });
    };
    ["#ax-xmin", "#ax-xmax", "#ax-ymin", "#ax-ymax"].forEach(function (s) { $(s).addEventListener("change", axIn); });
    $("#st-palette").innerHTML = Object.keys(model.PALETTES).map(function (k) { return '<option value="' + k + '">' + esc(model.PALETTE_NAMES[k]) + "</option>"; }).join("");
    $("#st-grey").addEventListener("change", function (e) { $("#sheet").classList.toggle("grey", e.target.checked); });
    $$("[data-mode]").forEach(function (b) { b.addEventListener("click", function () { edit(function () { doc.view.mode = b.dataset.mode; if (doc.view.mode === "stacked") doc.view.y = null; }); syncControls(); }); });
    $$("[data-tool]").forEach(function (b) { b.addEventListener("click", function () { setTool(tool === b.dataset.tool && b.closest(".tools-ann") ? "select" : b.dataset.tool); }); });
    $("#btn-zoom-reset").addEventListener("click", resetZoom);
    $("#btn-refpeak").addEventListener("click", function () {
      const s = selPeak();
      if (!s) { toast("Select a peak first (click its shaded area or its row).", true); return; }
      const pk = findPeak(s.traceId, s.peakId);
      edit(function () { doc.view.normalize = "peak"; doc.view.norm_peak = { trace: s.traceId, peak: s.peakId, time: pk.time }; });
      syncControls();
    });
    $("#btn-undo").addEventListener("click", undo);
    $("#btn-redo").addEventListener("click", redo);
  }

  function setTool(t) {
    tool = t;
    $$(".toolbar [data-tool]").forEach(function (b) { b.setAttribute("aria-checked", String(b.dataset.tool === t)); });
    $$(".tools-ann [data-tool]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.tool === t)); });
    $("#stage").classList.toggle("cross", t !== "select");
    const hints = {
      select: "Drag a bound handle to re-integrate · drag a label to move it · double-click a peak to add it · wheel zooms time (shift: intensity) · drag to pan · shift-drag to zoom a box",
      bound: "Click left of a peak's apex to set its left bound, right of it to set the right bound" + (doc.view.link_traces ? " (linked: applies to every trace)" : ""),
      addpeak: "Click on a peak to add it as a manual peak (bounds run to the valleys either side)",
      text: "Click to place a text box", arrow: "Drag from the tail to the point of the arrow", bracket: "Drag across the range to bracket",
      vline: "Click to place a vertical reference line", region: "Drag across the time range to shade",
    };
    $("#hintbar").textContent = hints[t] || "";
  }

  function resetZoom() { doc.view.x = null; doc.view.y = null; syncControls(); invalidate(true); }

  // ------------------------------------------------------------ files
  function renderFiles() {
    const host = $("#file-list");
    const parts = [];
    if (exampleLoaded) parts.push('<div class="example"><span>Example data from the Streamlit repo (tests/TestFile*.CSV)</span><button class="btn small" id="btn-clear-ex" type="button">Clear</button></div>');
    doc.traces.forEach(function (t, i) {
      const R = results.traces[i];
      const ds = datasets[t.id];
      const col = t.color || (R && R.color) || "#444444";
      parts.push('<div class="file' + (ds ? "" : " missing") + '" data-id="' + esc(t.id) + '">' +
        '<input type="checkbox" data-f="visible"' + (t.visible !== false ? " checked" : "") + ' aria-label="Show ' + esc(t.nickname) + '">' +
        '<input type="color" data-f="color" value="' + esc(col) + '" aria-label="Colour">' +
        '<input type="text" data-f="nickname" value="' + esc(t.nickname) + '" aria-label="Nickname">' +
        '<button class="x" data-f="remove" title="Remove file" aria-label="Remove file">×</button>' +
        '<div class="meta" title="' + esc((t.file && t.file.path) || "") + '">' + esc((t.file && t.file.path) || (t.file && t.file.name) || "") + " · " + (ds ? ds.time.length.toLocaleString() + " points" : "not loaded: open " + esc(t.file && t.file.name)) + "</div></div>");
    });
    host.innerHTML = parts.join("");
    const clr = $("#btn-clear-ex");
    if (clr) clr.addEventListener("click", function () {
      edit(function () { doc.traces = doc.traces.filter(function (t) { return !(t.file && /^examples\//.test(t.file.path || "")); }); });
      exampleLoaded = false; renderFiles();
    });
  }

  function onFileListEvent(e) {
    const row = e.target.closest(".file");
    if (!row) return;
    const t = model.findTrace(doc, row.dataset.id);
    const f = e.target.dataset.f;
    if (!t || !f) return;
    if (f === "remove" && e.type === "click") { edit(function () { doc.traces = doc.traces.filter(function (x) { return x !== t; }); }); renderFiles(); return; }
    if (e.type === "input" && (f === "nickname" || f === "color")) { begin(); t[f] = e.target.value; invalidate(true); return; }
    if (e.type === "change") {
      if (f === "visible") { edit(function () { t.visible = e.target.checked; }); return; }
      begin(); t[f] = e.target.value; end(); invalidate(true);
    }
  }

  async function readFileBytes(f) { return new Uint8Array(await f.arrayBuffer()); }

  /** files: [{file: File, path}] */
  async function loadFiles(list, fromFolder) {
    let entries = list;
    let labelMap = null;
    if (fromFolder) {
      const sel = io.selectFolderFiles(list.map(function (x) { return { path: x.path, file: x.file }; }));
      entries = sel.files;
      labelMap = {};
      for (const x of sel.files) labelMap[x.path] = x.label;
      if (!entries.length) { toast("No CSV files found in that folder.", true); return; }
      if (sel.dad1aOnly) toast("Loaded " + entries.length + " DAD1A file(s) from the folder.");
    }
    let added = 0, skipped = 0;
    begin();
    for (const x of entries) {
      const bytes = await readFileBytes(x.file);
      const ds = model.makeDataset(bytes, x.file.name, x.path || x.file.name);
      if (ds.time.length < 2) { toast(x.file.name + ": no numeric time/intensity rows found.", true); continue; }
      // attach to a waiting trace with the same hash (session loaded without data)
      const waiting = doc.traces.find(function (t) { return !datasets[t.id] && t.file && t.file.sha256 === ds.sha256; });
      if (waiting) { datasets[waiting.id] = ds; added++; continue; }
      const dup = doc.traces.find(function (t) { return datasets[t.id] && datasets[t.id].sha256 === ds.sha256; });
      if (dup) { skipped++; continue; }
      const label = labelMap ? labelMap[x.path] : io.labelFor(x.path || x.file.name);
      const id = model.addTrace(doc, ds, label);
      datasets[id] = ds;
      added++;
    }
    end();
    if (skipped) toast(skipped + " file(s) already loaded were skipped.");
    renderFiles();
    invalidate(true);
    return added;
  }

  async function walkEntry(entry, prefix, out) {
    if (entry.isFile) {
      const file = await new Promise(function (res, rej) { entry.file(res, rej); });
      out.push({ file: file, path: prefix + file.name });
    } else if (entry.isDirectory) {
      const reader = entry.createReader();
      for (;;) {
        const batch = await new Promise(function (res, rej) { reader.readEntries(res, rej); });
        if (!batch.length) break;
        for (const e of batch) await walkEntry(e, prefix + entry.name + "/", out);
      }
    }
  }

  async function onDrop(e) {
    e.preventDefault();
    $("#drop").hidden = true;
    const items = e.dataTransfer.items ? Array.from(e.dataTransfer.items) : [];
    const ents = items.map(function (it) { return it.webkitGetAsEntry ? it.webkitGetAsEntry() : null; }).filter(Boolean);
    const out = [];
    let folder = false;
    if (ents.length) {
      for (const en of ents) { if (en.isDirectory) folder = true; await walkEntry(en, "", out); }
    } else {
      for (const f of Array.from(e.dataTransfer.files)) out.push({ file: f, path: f.name });
    }
    const sess = out.filter(function (x) { return /\.json$/i.test(x.file.name); });
    if (sess.length && !folder) { await loadSessionFile(sess[0].file); return; }
    await loadFiles(out.filter(function (x) { return /\.(csv|txt|tsv)$/i.test(x.file.name); }), folder);
  }

  function loadExamples() {
    begin();
    for (const id of ["#example-1", "#example-2"]) {
      const el = $(id);
      if (!el) continue;
      const text = el.textContent.trim() + "\n";
      const ds = model.makeDataset(new TextEncoder().encode(text), el.dataset.name, el.dataset.path);
      const tid = model.addTrace(doc, ds, io.stem(el.dataset.name));
      datasets[tid] = ds;
    }
    pending = null; // the example load is the starting state, not an undo step
    exampleLoaded = true;
  }

  // ------------------------------------------------------------ session
  async function loadSessionFile(file) {
    try {
      const text = await file.text();
      const r = model.deserialize(text);
      begin();
      doc = r.doc;
      for (const t of doc.traces) {
        if (r.embedded[t.id]) {
          const bytes = new TextEncoder().encode(r.embedded[t.id]);
          const ds = model.makeDataset(bytes, t.file.name, t.file.path);
          if (t.file.sha256 && ds.sha256 !== t.file.sha256) toast("Embedded data for " + t.nickname + " does not match its recorded hash.", true);
          datasets[t.id] = ds;
        } else {
          const have = Object.values(datasets).find(function (d) { return d.sha256 === t.file.sha256; });
          if (have) datasets[t.id] = have;
        }
      }
      end();
      exampleLoaded = false;
      selection = null;
      replaced();
      const missing = doc.traces.filter(function (t) { return !datasets[t.id]; });
      toast(missing.length ? "Session loaded. Open the data files for: " + missing.map(function (t) { return t.file.name; }).join(", ") : "Session loaded.", !!missing.length);
    } catch (err) {
      toast("Could not load session: " + err.message, true);
    }
  }

  function nowStamp() {
    const d = new Date(), p = function (x) { return String(x).padStart(2, "0"); };
    return d.getFullYear() + "-" + p(d.getMonth() + 1) + "-" + p(d.getDate()) + "T" + p(d.getHours()) + ":" + p(d.getMinutes()) + ":" + p(d.getSeconds());
  }

  // ------------------------------------------------------------ saving files
  let downloadsP = null;
  function downloadsNS() {
    if (!downloadsP) {
      const c = window.claude;
      downloadsP = c && typeof c.use === "function"
        ? Promise.race([c.use("downloads").catch(function () { return null; }), new Promise(function (r) { setTimeout(function () { r(null); }, 8000); })])
        : Promise.resolve(null);
    }
    return downloadsP;
  }
  const MIME = { png: "image/png", tif: "image/tiff", tiff: "image/tiff", svg: "image/svg+xml", pdf: "application/pdf", csv: "text/csv", json: "application/json" };
  async function saveFile(name, data) {
    const ext = name.split(".").pop().toLowerCase();
    const dl = await downloadsNS();
    if (dl) {
      try {
        await dl.save({ filename: name, data: data instanceof Uint8Array ? data.slice(0) : data });
        return "saved";
      } catch (err) {
        if (err && err.code === "declined") return "declined";
        throw new Error((err && err.message) || "save refused");
      }
    }
    const blob = data instanceof Blob ? data : new Blob([data], { type: MIME[ext] || "application/octet-stream" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 4000);
    return "saved";
  }

  // ------------------------------------------------------------ export
  function exportScene() {
    const res = model.compute(doc, datasets, detCache);
    return { res: res, scene: SC.build(doc, res, { mode: "export" }) };
  }
  function exportMeta(res) {
    return { title: (doc.figure.name || "chromatogram"), text: model.provenanceText(res.provenance), json: JSON.stringify(res.provenance) };
  }

  function rasterize(svgText, w, h) {
    return new Promise(function (resolve, reject) {
      const img = new Image();
      const url = URL.createObjectURL(new Blob([svgText], { type: "image/svg+xml" }));
      img.onload = function () {
        try {
          const cv = document.createElement("canvas");
          cv.width = w; cv.height = h;
          const ctx = cv.getContext("2d");
          ctx.drawImage(img, 0, 0, w, h);
          URL.revokeObjectURL(url);
          resolve(cv);
        } catch (err) { reject(err); }
      };
      img.onerror = function () { URL.revokeObjectURL(url); reject(new Error("The browser could not rasterize the figure.")); };
      img.src = url;
    });
  }

  /** Build export bytes for a format: "svg" | "pdf" | "png" | "tiff" | "csv" | "csv-wide" | "session". */
  async function exportBytes(fmt) {
    if (fmt === "csv-cal") return new TextEncoder().encode(model.calibrationCSV(doc, model.compute(doc, datasets, detCache)));
    if (fmt === "csv" || fmt === "csv-wide") {
      const res = model.compute(doc, datasets, detCache);
      return new TextEncoder().encode(fmt === "csv" ? model.summaryCSV(doc, res) : model.summaryWideCSV(doc, res));
    }
    if (fmt === "session") return new TextEncoder().encode(model.serialize(doc, datasets, nowStamp()));
    const ex = exportScene();
    const meta = exportMeta(ex.res);
    if (fmt === "svg") return new TextEncoder().encode(SV.toSVG(ex.scene, { title: meta.title }));
    if (fmt === "pdf") return PD.toPDF(ex.scene, { title: meta.title, subject: meta.text, provenanceJSON: meta.json });
    const dpi = Number(doc.figure.dpi) || 600;
    const w = RA.pixels(doc.figure.width_mm, dpi), h = RA.pixels(doc.figure.height_mm, dpi);
    const svgText = SV.toSVG(ex.scene, { pxWidth: w, pxHeight: h });
    const cv = await rasterize(svgText, w, h);
    if (fmt === "png") {
      const blob = await new Promise(function (r) { cv.toBlob(r, "image/png"); });
      const bytes = new Uint8Array(await blob.arrayBuffer());
      return RA.pngWithMeta(bytes, dpi, { Software: model.APP + " " + model.APP_VERSION, Description: meta.text, Provenance: meta.json });
    }
    const img = cv.getContext("2d").getImageData(0, 0, w, h);
    return RA.encodeTIFF(w, h, img.data, { dpi: dpi, description: meta.text + "\n" + meta.json, software: model.APP + " " + model.APP_VERSION, alpha: doc.figure.background === "transparent", compression: doc.figure.tiff_compression || "packbits", datetime: nowStamp().replace(/-/g, ":").replace("T", " ") });
  }

  function syncExportControls() {
    const f = doc.figure;
    $$("#exp-format [data-fmt]").forEach(function (b) { b.setAttribute("aria-checked", String(b.dataset.fmt === f.format)); });
    $("#exp-preset").value = f.preset || "custom";
    const k = f.unit === "in" ? 1 / 25.4 : 1;
    if (document.activeElement !== $("#exp-w")) $("#exp-w").value = +(f.width_mm * k).toFixed(f.unit === "in" ? 3 : 1);
    if (document.activeElement !== $("#exp-h")) $("#exp-h").value = +(f.height_mm * k).toFixed(f.unit === "in" ? 3 : 1);
    $("#exp-unit").value = f.unit || "mm";
    const std = ["300", "600", "1200"].indexOf(String(f.dpi)) >= 0;
    $("#exp-dpi-sel").value = std ? String(f.dpi) : "custom";
    $("#exp-dpi").value = f.dpi;
    $("#exp-dpi").hidden = std;
    $("#exp-tiffc").value = f.tiff_compression || "packbits";
    if (document.activeElement !== $("#exp-name")) $("#exp-name").value = f.name || "chromatogram";
    $$(".raster-only").forEach(function (e) { e.hidden = !(f.format === "png" || f.format === "tiff"); });
    $$(".tiff-only").forEach(function (e) { e.hidden = f.format !== "tiff"; });
  }

  function renderExportInfo() {
    const f = doc.figure;
    const raster = f.format === "png" || f.format === "tiff";
    const w = RA.pixels(f.width_mm, f.dpi), h = RA.pixels(f.height_mm, f.dpi);
    let pts = 0;
    for (const R of results.traces) if (R.visible && R.dataset) pts += R.dataset.time.length;
    $("#exp-info").textContent = format.fixed(f.width_mm, 1) + " × " + format.fixed(f.height_mm, 1) + " mm (" + format.fixed(f.width_mm / 25.4, 2) + " × " + format.fixed(f.height_mm / 25.4, 2) + " in)" +
      (raster ? " · " + w + " × " + h + " px at " + f.dpi + " DPI" : " · vector, text as text") + " · " + pts.toLocaleString() + " data points";
    const ex = SC.build(doc, results, { mode: "export", decimate: true, pxPerPt: 3 });
    const box = $("#exp-preview");
    const maxW = Math.max(200, box.clientWidth - 26), maxH = 460;
    const s = Math.min(maxW / ex.width, maxH / ex.height);
    box.innerHTML = SV.toSVG(ex, { display: true, pxWidth: Math.round(ex.width * s), pxHeight: Math.round(ex.height * s), idPrefix: "p" });
    if (f.background === "transparent") box.querySelector("svg").style.background = "transparent";
  }

  function openExport() { $("#export-modal").hidden = false; syncExportControls(); renderExportInfo(); $("#exp-go").focus(); }
  function closeExport() { $("#export-modal").hidden = true; end(); }

  function bindExport() {
    $("#exp-preset").innerHTML = Object.keys(model.PRESETS).map(function (k) { return '<option value="' + k + '">' + esc(model.PRESETS[k].label) + "</option>"; }).join("");
    $("#btn-export").addEventListener("click", openExport);
    $("#exp-close").addEventListener("click", closeExport);
    $("#export-modal").addEventListener("click", function (e) { if (e.target.id === "export-modal") closeExport(); });
    $$("#exp-format [data-fmt]").forEach(function (b) { b.addEventListener("click", function () { begin(); doc.figure.format = b.dataset.fmt; syncExportControls(); renderExportInfo(); }); });
    $("#exp-preset").addEventListener("change", function (e) {
      begin();
      doc.figure.preset = e.target.value;
      const P = model.PRESETS[e.target.value];
      if (P && P.width_mm) { const ratio = doc.figure.height_mm / doc.figure.width_mm; doc.figure.width_mm = P.width_mm; doc.figure.height_mm = Math.round(P.width_mm * ratio * 10) / 10; }
      syncExportControls(); invalidate(true);
    });
    const sizeIn = function () {
      const k = doc.figure.unit === "in" ? 25.4 : 1;
      const w = parseFloat($("#exp-w").value) * k, h = parseFloat($("#exp-h").value) * k;
      if (!(w >= 10 && h >= 10 && w <= 1000 && h <= 1000)) return;
      begin();
      doc.figure.width_mm = Math.round(w * 1000) / 1000; doc.figure.height_mm = Math.round(h * 1000) / 1000;
      const match = Object.keys(model.PRESETS).find(function (p) { return model.PRESETS[p].width_mm && Math.abs(model.PRESETS[p].width_mm - doc.figure.width_mm) < 0.01; });
      doc.figure.preset = match || "custom";
      $("#exp-preset").value = doc.figure.preset;
      invalidate(true);
    };
    $("#exp-w").addEventListener("input", sizeIn); $("#exp-h").addEventListener("input", sizeIn);
    $("#exp-unit").addEventListener("change", function (e) { begin(); doc.figure.unit = e.target.value; syncExportControls(); });
    $("#exp-dpi-sel").addEventListener("change", function (e) { begin(); if (e.target.value !== "custom") doc.figure.dpi = Number(e.target.value); syncExportControls(); renderExportInfo(); if (e.target.value === "custom") { $("#exp-dpi").hidden = false; $("#exp-dpi").focus(); } });
    $("#exp-dpi").addEventListener("input", function (e) { const v = Math.round(Number(e.target.value)); if (v >= 72 && v <= 2400) { begin(); doc.figure.dpi = v; renderExportInfo(); } });
    $("#exp-tiffc").addEventListener("change", function (e) { begin(); doc.figure.tiff_compression = e.target.value; });
    $("#exp-name").addEventListener("input", function (e) { begin(); doc.figure.name = e.target.value.replace(/[\\/:*?"<>|]+/g, "_"); });
    $("#exp-go").addEventListener("click", async function () {
      end();
      const fmt = doc.figure.format;
      const name = (doc.figure.name || "chromatogram") + "." + (fmt === "tiff" ? "tif" : fmt);
      const status = $("#exp-status");
      status.textContent = "Rendering " + fmt.toUpperCase() + "…";
      try {
        const t0 = performance.now();
        const bytes = await exportBytes(fmt);
        const r = await saveFile(name, bytes);
        status.textContent = r === "declined" ? "Save declined." : "Saved " + name + " (" + (bytes.length / 1024).toFixed(0) + " KB, " + Math.round(performance.now() - t0) + " ms).";
      } catch (err) { status.textContent = "Export failed: " + err.message; }
    });
    $("#exp-copy").addEventListener("click", async function () {
      try { await navigator.clipboard.writeText(new TextDecoder().decode(await exportBytes("svg"))); $("#exp-status").textContent = "SVG copied to the clipboard."; }
      catch (err) { $("#exp-status").textContent = "Copy refused by the browser: " + err.message; }
    });
    $("#exp-wide").addEventListener("click", async function () { const r = await saveFile((doc.figure.name || "chromatogram") + "_summary_wide.csv", await exportBytes("csv-wide")); $("#exp-status").textContent = r === "declined" ? "Save declined." : "Saved wide summary CSV."; });
    $("#btn-csv").addEventListener("click", async function () { try { const r = await saveFile((doc.figure.name || "chromatogram") + "_peaks.csv", await exportBytes("csv")); if (r !== "declined") toast("Saved peak summary CSV."); } catch (err) { toast("Save failed: " + err.message, true); } });
    $("#btn-save-session").addEventListener("click", async function () { try { const r = await saveFile((doc.figure.name || "chromatogram") + "_session.json", await exportBytes("session")); if (r !== "declined") toast("Session saved" + (doc.figure.embed_data ? " (data embedded)." : " (data not embedded: keep the CSV files).")); } catch (err) { toast("Save failed: " + err.message, true); } });
  }

  // ------------------------------------------------------------ pointer
  function toPt(e) {
    const r = $("#sheet").getBoundingClientRect();
    return { x: (e.clientX - r.left) / scale, y: (e.clientY - r.top) / scale };
  }
  function panelAt(p) {
    if (!sceneObj) return null;
    return sceneObj.layout.panels.find(function (q) { return p.x >= q.x && p.x <= q.x + q.w && p.y >= q.y - 2 && p.y <= q.y + q.h + 2; }) || null;
  }
  function inBox(p, b, pad) { pad = pad || 0; return p.x >= b.x - pad && p.x <= b.x + b.w + pad && p.y >= b.y - pad && p.y <= b.y + b.h + pad; }

  function nearestTraceInPanel(panel, p) {
    let best = null, bd = Infinity;
    const x = panel.ptToX(p.x);
    for (const tid of panel.traceIds) {
      const R = results.traces.find(function (t) { return t.id === tid; });
      if (!R || !R.dataset) continue;
      const i = core.nearestIndex(R.dataset.time, x);
      const tf = panel.transforms[tid];
      const d = Math.abs(panel.yToPt(R.dataset.intensity[i] * tf.scale + tf.offset) - p.y);
      if (d < bd) { bd = d; best = R; }
    }
    return best;
  }

  function hit(p) {
    const L = sceneObj && sceneObj.layout;
    if (!L) return null;
    const tolX = 6 / scale, tolY = 14 / scale;
    let best = null, bd = Infinity;
    for (const h of L.handles) {
      const dx = Math.abs(p.x - h.x), dy = Math.abs(p.y - h.y);
      if (dx <= tolX && dy <= tolY && dx < bd) { bd = dx; best = h; }
    }
    if (best) return { kind: "handle", h: best };
    for (let i = L.labels.length - 1; i >= 0; i--) if (inBox(p, L.labels[i].box, 2 / scale)) return { kind: "label", l: L.labels[i] };
    for (let i = L.annotations.length - 1; i >= 0; i--) {
      const a = L.annotations[i];
      const an = doc.annotations.find(function (x) { return x.id === a.id; });
      if (!an) continue;
      if (an.type === "region") continue; // regions are picked last, behind peaks
      if (inBox(p, a.box, 3 / scale)) return { kind: "ann", a: a, an: an };
    }
    const panel = panelAt(p);
    if (panel) {
      const x = panel.ptToX(p.x);
      const cands = L.regions.filter(function (r) { return r.panel === panel.index && p.x >= r.x1 && p.x <= r.x2; });
      if (cands.length) {
        const R = nearestTraceInPanel(panel, p);
        const c = cands.find(function (r) { return R && r.traceId === R.id; }) || cands[0];
        return { kind: "region", r: c, x: x };
      }
      for (let i = L.annotations.length - 1; i >= 0; i--) {
        const a = L.annotations[i];
        const an = doc.annotations.find(function (z) { return z.id === a.id; });
        if (an && an.type === "region" && inBox(p, a.box)) return { kind: "ann", a: a, an: an };
      }
      return { kind: "plot", panel: panel };
    }
    return null;
  }

  function setSelection(s) {
    selection = s;
    renderAnnotations();
    invalidate();
    if (s && s.kind === "peak") {
      const row = $('#peak-table tr[data-trace="' + CSS.escape(s.traceId) + '"][data-peak="' + CSS.escape(s.peakId) + '"]');
      if (row) row.scrollIntoView({ block: "nearest" });
    }
  }

  function linkedTraceIds(primary) {
    if (!doc.view.link_traces || doc.view.mode === "stacked") return [primary];
    return results.traces.filter(function (R) { return R.visible && R.dataset; }).map(function (R) { return R.id; });
  }

  function onPointerDown(e) {
    if (e.button !== 0 || !sceneObj) return;
    const p = toPt(e);
    const h = hit(p);
    const panel = panelAt(p);
    $("#sheet").setPointerCapture(e.pointerId);
    if (tool === "bound") {
      if (!panel) return;
      const x = panel.ptToX(p.x);
      const R = nearestTraceInPanel(panel, p);
      if (!R) return;
      edit(function () { model.clickBound(doc, results, linkedTraceIds(R.id), snapTime(R, x)); });
      return;
    }
    if (tool === "addpeak") {
      if (!panel) return;
      const R = nearestTraceInPanel(panel, p);
      if (!R) return;
      let rec = null;
      edit(function () { rec = model.addManualPeak(doc, results, R.id, panel.ptToX(p.x)); });
      if (rec) setSelection({ kind: "peak", traceId: R.id, peakId: rec.id });
      return;
    }
    if (["text", "arrow", "bracket", "vline", "region"].indexOf(tool) >= 0) {
      if (!panel) return;
      const fy = 1 - (p.y - panel.y) / panel.h;
      const x = panel.ptToX(p.x);
      const base = { id: null, type: tool, panel: doc.view.mode === "stacked" ? panel.traceIds[0] : null, x: x, y: fy };
      begin();
      base.id = model.newId(doc, "an");
      if (tool === "text") Object.assign(base, { text: "Text" });
      if (tool === "vline") Object.assign(base, { text: "" });
      if (tool === "arrow") Object.assign(base, { x2: x, y2: fy, text: "" });
      if (tool === "bracket") Object.assign(base, { x2: x, text: "" });
      if (tool === "region") Object.assign(base, { x2: x, text: "", alpha: 0.18 });
      doc.annotations.push(base);
      selection = { kind: "ann", id: base.id };
      if (tool === "text" || tool === "vline") { end(); setTool("select"); renderAnnotations(); invalidate(); setTimeout(function () { $("#ann-text").focus(); $("#ann-text").select(); }, 0); return; }
      drag = { type: "create", an: base, panel: panel };
      renderAnnotations();
      invalidate();
      return;
    }
    // select tool
    if (h && h.kind === "handle") {
      const pk = findPeak(h.h.traceId, h.h.peakId);
      if (!pk) return;
      begin();
      const rec = model.ensureRecord(doc, pk);
      const others = [];
      for (const tid of linkedTraceIds(pk.traceId)) {
        if (tid === pk.traceId) continue;
        const R = results.traces.find(function (t) { return t.id === tid; });
        if (!R || !R.peaks.length) continue;
        let near = R.peaks[0];
        for (const q of R.peaks) if (Math.abs(q.time - pk.time) < Math.abs(near.time - pk.time)) near = q;
        others.push({ R: R, rec: model.ensureRecord(doc, near) });
      }
      drag = { type: "bound", side: h.h.side, traceId: pk.traceId, rec: rec, others: others, panel: sceneObj.layout.panels[h.h.panel], apex: pk.time };
      selection = { kind: "peak", traceId: pk.traceId, peakId: rec.id };
      $("#stage").classList.add("ew");
      return;
    }
    if (h && h.kind === "label") {
      const pk = findPeak(h.l.traceId, h.l.peakId);
      if (!pk) return;
      begin();
      const rec = model.ensureRecord(doc, pk);
      selection = { kind: "peak", traceId: pk.traceId, peakId: rec.id };
      drag = { type: "label", rec: rec, start: p, box: Object.assign({}, h.l.box), anchor: h.l.anchor };
      $("#stage").classList.add("move");
      invalidate();
      return;
    }
    if (h && h.kind === "ann") {
      begin();
      selection = { kind: "ann", id: h.an.id };
      const panelA = sceneObj.layout.panels[h.a.panel];
      let end2 = null;
      if (h.an.type === "arrow") {
        const tip = { x: panelA.xToPt(h.an.x2), y: panelA.y + panelA.h * (1 - h.an.y2) };
        if (Math.hypot(p.x - tip.x, p.y - tip.y) < 8 / scale) end2 = "head";
      }
      drag = { type: "ann", an: h.an, start: p, orig: JSON.parse(JSON.stringify(h.an)), panel: panelA, part: end2 };
      $("#stage").classList.add("move");
      renderAnnotations();
      invalidate();
      return;
    }
    if (h && h.kind === "region") {
      setSelection({ kind: "peak", traceId: h.r.traceId, peakId: h.r.peakId });
      drag = { type: "pan-maybe", start: p, panel: panelAt(p), view: currentRanges(panelAt(p)) };
      return;
    }
    if (panel) {
      if (selection) setSelection(null);
      const v = currentRanges(panel);
      drag = e.shiftKey ? { type: "zoom", start: p, panel: panel } : { type: "pan", start: p, panel: panel, view: v };
      $("#stage").classList.add(e.shiftKey ? "cross" : "grab");
    }
  }

  function currentRanges(panel) { return panel ? { x: panel.xr.slice(), y: panel.yr.slice() } : null; }

  function snapTime(R, x) { const t = R.dataset.time; return t[core.nearestIndex(t, x)]; }

  function onPointerMove(e) {
    const p = toPt(e);
    lastPointer = p;
    if (!drag) { readout(p); hover(p); return; }
    if (drag.type === "bound") {
      const x = drag.panel.ptToX(p.x);
      const R = results.traces.find(function (t) { return t.id === drag.traceId; });
      const key = drag.side === "start" ? "left_time" : "right_time";
      drag.rec[key] = snapTime(R, x);
      for (const o of drag.others) o.rec[key] = snapTime(o.R, x);
      const crossed = drag.side === "start" ? drag.rec[key] >= drag.apex : drag.rec[key] <= drag.apex;
      $("#readout").textContent = (drag.side === "start" ? "Left" : "Right") + " bound " + format.fixed(drag.rec[key], 3) + " min" + (crossed ? " — past the apex: the peak will be removed" : "");
      invalidate();
    } else if (drag.type === "label") {
      const nx = drag.box.x + (p.x - drag.start.x), ny = drag.box.y + (p.y - drag.start.y);
      drag.rec.label_offset = [Math.round((nx + drag.box.w / 2 - drag.anchor[0]) * 100) / 100, Math.round((ny + drag.box.h - drag.anchor[1]) * 100) / 100];
      invalidate();
    } else if (drag.type === "ann") {
      const P = drag.panel;
      const dxT = P.ptToX(p.x) - P.ptToX(drag.start.x);
      const dyF = -(p.y - drag.start.y) / P.h;
      const o = drag.orig, a = drag.an;
      if (drag.part === "head") { a.x2 = o.x2 + dxT; a.y2 = o.y2 + dyF; }
      else {
        a.x = o.x + dxT; a.y = o.y + dyF;
        if (o.x2 != null) a.x2 = o.x2 + dxT;
        if (o.y2 != null) a.y2 = o.y2 + dyF;
      }
      invalidate();
    } else if (drag.type === "create") {
      const P = drag.panel;
      drag.an.x2 = P.ptToX(p.x);
      if (drag.an.type === "arrow") drag.an.y2 = 1 - (p.y - P.y) / P.h;
      invalidate();
    } else if (drag.type === "pan" || drag.type === "pan-maybe") {
      if (drag.type === "pan-maybe") { if (Math.hypot(p.x - drag.start.x, p.y - drag.start.y) * scale < 4) return; drag.type = "pan"; $("#stage").classList.add("grab"); }
      const P = drag.panel, v = drag.view;
      const dx = (p.x - drag.start.x) / P.w * (v.x[1] - v.x[0]);
      doc.view.x = [v.x[0] - dx, v.x[1] - dx];
      if (doc.view.y && !P.ylog) { const dy = (p.y - drag.start.y) / P.h * (v.y[1] - v.y[0]); doc.view.y = [v.y[0] + dy, v.y[1] + dy]; }
      invalidate();
    } else if (drag.type === "zoom") {
      const P = drag.panel;
      const x0 = Math.max(P.x, Math.min(drag.start.x, p.x)), x1 = Math.min(P.x + P.w, Math.max(drag.start.x, p.x));
      const y0 = Math.max(P.y, Math.min(drag.start.y, p.y)), y1 = Math.min(P.y + P.h, Math.max(drag.start.y, p.y));
      $("#overlay").innerHTML = '<rect x="' + x0 + '" y="' + y0 + '" width="' + (x1 - x0) + '" height="' + (y1 - y0) + '" fill="rgba(194,65,12,.08)" stroke="#c2410c" stroke-width="' + (1 / scale) + '"/>';
    }
  }

  function onPointerUp(e) {
    if (!drag) return;
    const p = toPt(e);
    const d = drag;
    drag = null;
    $("#stage").classList.remove("ew", "grab", "move");
    $("#stage").classList.toggle("cross", tool !== "select");
    if (d.type === "zoom") {
      $("#overlay").innerHTML = "";
      const P = d.panel;
      if (Math.abs(p.x - d.start.x) * scale > 6) {
        const a = P.ptToX(Math.min(p.x, d.start.x)), b = P.ptToX(Math.max(p.x, d.start.x));
        doc.view.x = [a, b];
        if (Math.abs(p.y - d.start.y) * scale > 6 && doc.view.mode !== "stacked" && !P.ylog) doc.view.y = [P.ptToY(Math.max(p.y, d.start.y)), P.ptToY(Math.min(p.y, d.start.y))];
        syncControls();
      }
    } else if (d.type === "pan") {
      syncControls();
    } else if (d.type === "bound") {
      end();
      const pk = findPeakAfter(d.traceId, d.rec.id);
      if (!pk) toast("Peak removed: its bound crossed the apex. Undo (Ctrl/Cmd+Z) or Restore it under Notices.", true);
    } else if (d.type === "create") {
      const a = d.an;
      if (a.x2 != null && Math.abs(a.x2 - a.x) < 1e-9 && a.type !== "arrow") a.x2 = a.x + (d.panel.xr[1] - d.panel.xr[0]) * 0.05;
      if (a.type === "arrow" && Math.abs(a.x2 - a.x) < 1e-9 && Math.abs(a.y2 - a.y) < 1e-6) { a.x2 = a.x + (d.panel.xr[1] - d.panel.xr[0]) * 0.04; a.y2 = a.y - 0.12; }
      end();
      setTool("select");
      renderAnnotations();
    } else {
      end();
    }
    invalidate(true);
  }

  function findPeakAfter(traceId, recId) {
    const res = model.compute(doc, datasets, detCache);
    const R = res.traces.find(function (t) { return t.id === traceId; });
    return R && R.peaks.find(function (q) { return q.id === recId; });
  }

  function onDblClick(e) {
    if (tool !== "select" || !sceneObj) return;
    const p = toPt(e);
    const h = hit(p);
    if (h && (h.kind === "label" || h.kind === "ann" || h.kind === "handle")) {
      if (h.kind === "label") { const row = $('#peak-table tr.sel input[data-f="label"]'); if (row) row.focus(); }
      return;
    }
    const panel = panelAt(p);
    if (!panel) return;
    const R = nearestTraceInPanel(panel, p);
    if (!R) return;
    const x = panel.ptToX(p.x);
    // a double-click inside an existing peak's area selects it instead of duplicating
    const sig = R.det.signal.y, ap = core.climb(sig, core.nearestIndex(R.dataset.time, x));
    const exist = R.peaks.find(function (q) { return q.apex === ap; });
    if (exist) { setSelection({ kind: "peak", traceId: R.id, peakId: exist.id }); return; }
    let rec = null;
    edit(function () { rec = model.addManualPeak(doc, results, R.id, x); });
    if (rec) { setSelection({ kind: "peak", traceId: R.id, peakId: rec.id }); toast("Added a manual peak at " + format.fixed(rec.anchor_time, 2) + " min."); }
  }

  function onWheel(e) {
    if (!sceneObj) return;
    const p = toPt(e);
    const panel = panelAt(p);
    if (!panel) return;
    e.preventDefault();
    const k = Math.exp(Math.max(-0.5, Math.min(0.5, (e.deltaY || 0) * 0.0015)));
    if (e.shiftKey || e.altKey) {
      if (doc.view.mode === "stacked" || panel.ylog) return;
      const yc = panel.ptToY(p.y), y = panel.yr;
      doc.view.y = [yc - (yc - y[0]) * k, yc + (y[1] - yc) * k];
    } else {
      const xc = panel.ptToX(p.x), x = panel.xr;
      let a = xc - (xc - x[0]) * k, b = xc + (x[1] - xc) * k;
      const ext = dataExtent();
      if (ext && b - a >= (ext[1] - ext[0])) { a = null; }
      doc.view.x = a == null ? null : [a, b];
    }
    syncControls();
    invalidate();
  }

  function dataExtent() {
    let a = Infinity, b = -Infinity;
    for (const R of results.traces) if (R.visible && R.dataset) { const t = R.dataset.time; a = Math.min(a, t[0]); b = Math.max(b, t[t.length - 1]); }
    return isFinite(a) ? [a, b] : null;
  }

  function hover(p) {
    const h = hit(p);
    const st = $("#stage");
    st.classList.toggle("ew", !!(h && h.kind === "handle" && tool === "select"));
    st.classList.toggle("move", !!(h && (h.kind === "label" || h.kind === "ann") && tool === "select"));
    const panel = panelAt(p);
    if (panel && tool !== "zoom") {
      const X = p.x;
      $("#overlay").innerHTML = '<line x1="' + X + '" x2="' + X + '" y1="' + panel.y + '" y2="' + (panel.y + panel.h) + '" stroke="#c2410c" stroke-opacity=".45" stroke-width="' + (0.75 / scale) + '"/>';
    } else $("#overlay").innerHTML = "";
  }

  function readout(p) {
    const panel = panelAt(p);
    if (!panel) { $("#readout").textContent = ""; return; }
    const x = panel.ptToX(p.x);
    const parts = ["t " + format.fixed(x, 3) + " min"];
    for (const tid of panel.traceIds) {
      const R = results.traces.find(function (t) { return t.id === tid; });
      if (!R || !R.dataset) continue;
      const i = core.nearestIndex(R.dataset.time, x);
      parts.push(R.label + " " + format.pyFormat(R.dataset.intensity[i], ".4g"));
    }
    $("#readout").textContent = parts.join(" · ");
  }

  // ------------------------------------------------------------ table events
  function onTableEvent(e) {
    const tr = e.target.closest("tr[data-peak]");
    if (!tr) return;
    const pk = findPeak(tr.dataset.trace, tr.dataset.peak);
    if (!pk) return;
    const act = e.target.dataset.act;
    const f = e.target.dataset.f;
    if (e.type === "click") {
      if (act === "reset") { edit(function () { model.resetPeak(doc, pk); }); return; }
      if (act === "del") { edit(function () { model.removePeak(doc, pk); }); toast("Peak at " + format.fixed(pk.time, 2) + " min removed. Undo to bring it back."); return; }
      if (!f) setSelection({ kind: "peak", traceId: pk.traceId, peakId: pk.id });
      return;
    }
    if (e.type === "change" && f) {
      edit(function () {
        const rec = model.ensureRecord(doc, pk);
        if (f === "name") rec.name = e.target.value;
        if (f === "label") rec.label = e.target.value.trim() === "" ? null : e.target.value.replace(/\\n/g, "\n");
        if (f === "baseline") rec.baseline = e.target.value || null;
        if (f === "points") {
          const pts = e.target.value.split(";").map(function (s) { return s.split(",").map(Number); }).filter(function (q) { return q.length === 2 && isFinite(q[0]) && isFinite(q[1]); });
          rec.baseline_points = pts.length ? pts : null;
        }
        selection = { kind: "peak", traceId: pk.traceId, peakId: rec.id };
      });
      e.target.blur();
    }
  }

  function onNoticeClick(e) {
    const b = e.target.closest("button[data-i]");
    if (!b) return;
    const n = $("#notice-list")._items[Number(b.dataset.i)];
    if (!n || !n.act) return;
    if (n.act.kind === "stdclear") { edit(function () { const st = doc.calibration.standards.find(function (x) { return x.id === n.act.stdId; }); if (st) st.time = null; }); return; }
    edit(function () {
      const t = model.findTrace(doc, n.act.traceId);
      const r = t && t.peaks.find(function (x) { return x.id === n.act.recordId; });
      if (!r) return;
      if (n.act.kind === "restore") r.removed = false;
      if (n.act.kind === "resetbounds") { if (r.manual) t.peaks = t.peaks.filter(function (x) { return x !== r; }); else { r.left_time = null; r.right_time = null; } }
      if (n.act.kind === "forget") t.peaks = t.peaks.filter(function (x) { return x !== r; });
      if (n.act.kind === "resetbase") { r.baseline = null; r.baseline_points = null; }
    });
  }

  // ------------------------------------------------------------ MW calibration panel
  function calTrace() { return results.traces.find(function (R) { return R.id === doc.calibration.trace; }) || null; }

  function renderCalibration() {
    const C = doc.calibration, cal = results.calibration;
    $("#cal-body").hidden = !C.enabled;
    // standards run options
    const ts = $("#cal-trace");
    if (document.activeElement !== ts) {
      ts.innerHTML = '<option value="">Choose a run…</option>' + results.traces.map(function (R) { return '<option value="' + esc(R.id) + '">' + esc(R.label) + (R.dataset ? "" : " (not loaded)") + "</option>"; }).join("") +
        (C.trace && !calTrace() ? '<option value="' + esc(C.trace) + '">(removed run: stored times)</option>' : "");
      ts.value = C.trace || "";
    }
    const ks = $("#cal-kit");
    if (document.activeElement !== ks) ks.value = model.STANDARD_KITS[C.kit] ? C.kit : "custom";
    if (!C.enabled) return;
    // standards table
    const tb = $("#cal-table tbody");
    if (!tb.contains(document.activeElement)) {
      const R = calTrace();
      const peaks = R && R.dataset ? R.peaks : [];
      const rowsById = {};
      if (cal) for (const r of cal.standards) rowsById[r.id] = r;
      const custom = !model.STANDARD_KITS[C.kit];
      tb.innerHTML = C.standards.map(function (st) {
        const r = rowsById[st.id] || {};
        let opts = '<option value="">—</option>' + peaks.map(function (pk) {
          const v = format.fixed(pk.time, 4);
          return '<option value="' + v + '"' + (r.peakId === pk.id ? " selected" : "") + ">" + format.fixed(pk.time, 2) + "</option>";
        }).join("");
        if (st.time != null && !r.peakId) opts += '<option value="' + st.time + '" selected>' + format.fixed(st.time, 2) + (r.status === "lost" ? " ?" : "") + "</option>";
        const dev = r.residualPct;
        return '<tr data-id="' + esc(st.id) + '" class="' + (r.status === "lost" ? "lost" : "") + (st.use === false ? " off" : "") + '">' +
          '<td><input type="checkbox" data-f="use"' + (st.use !== false ? " checked" : "") + ' aria-label="Use ' + esc(st.name) + ' in the fit"></td>' +
          (custom
            ? '<td><input type="text" data-f="name" value="' + esc(st.name) + '" aria-label="Standard name"><input type="number" data-f="mw" step="any" min="0" value="' + (st.mw_kda == null ? "" : st.mw_kda) + '" placeholder="kDa" aria-label="MW in kDa"></td>'
            : '<td class="std" title="' + esc(st.name + ", " + st.mw_kda + " kDa") + '"><span>' + esc(st.name) + "</span><small>" + esc(st.mw_kda) + " kDa</small></td>") +
          '<td><select data-f="time" aria-label="Assigned peak for ' + esc(st.name) + '">' + opts + "</select></td>" +
          '<td class="num' + (dev != null && Math.abs(dev) > 10 ? " bad" : "") + '">' + (dev == null ? "" : (dev > 0 ? "+" : "") + format.fixed(dev, 1)) + "</td>" +
          '<td>' + (custom ? '<button class="x" data-f="del" title="Remove standard" aria-label="Remove ' + esc(st.name) + '">✕</button>' : "") + "</td></tr>";
      }).join("");
    }
    const f = cal && cal.fit;
    $("#cal-eq").textContent = f ? model.calibrationEquation(f) + "  ·  R\u00b2 = " + format.fixed(f.r2, 4) + "  ·  " + f.n + " standards, " + format.fixed(f.tMin, 2) + "\u2013" + format.fixed(f.tMax, 2) + " min" + (f.monotonic ? "" : "  ·  not one-to-one") :
      (cal && cal.error ? cal.error : "Assign standard peaks to fit the curve.");
    $("#cal-axis").disabled = !(f && f.monotonic);
    drawCalPlot();
  }

  function drawCalPlot() {
    const svgEl = $("#cal-plot");
    const W = svgEl.clientWidth, H = svgEl.clientHeight;
    if (!W || !H) return;
    const cal = results.calibration, f = cal && cal.fit;
    const stds = cal ? cal.standards.filter(function (r) { return r.time != null && r.mw_kda > 0; }) : [];
    const samples = [];
    if (f) for (const R of results.traces) if (R.id !== doc.calibration.trace) for (const pk of R.peaks) samples.push({ t: pk.time, mw: pk.mw, c: R.color, x: pk.mwExtrapolated });
    if (!stds.length) { svgEl.innerHTML = '<text x="' + W / 2 + '" y="' + H / 2 + '" text-anchor="middle" font-size="12" fill="currentColor" opacity=".6">No standards assigned</text>'; return; }
    const ts = stds.map(function (r) { return r.time; }).concat(samples.map(function (p) { return p.t; }));
    const ms = stds.map(function (r) { return r.mw_kda; }).concat(samples.map(function (p) { return p.mw; }));
    let t0 = Math.min.apply(null, ts), t1 = Math.max.apply(null, ts);
    const tp = Math.max(0.5, (t1 - t0) * 0.08); t0 -= tp; t1 += tp;
    let l0 = Math.floor(Math.log10(Math.min.apply(null, ms))), l1 = Math.ceil(Math.log10(Math.max.apply(null, ms)));
    if (l1 - l0 < 1) { l0 -= 1; l1 += 1; }
    const L = 34, B = 20, T = 16, Rr = 8;
    const X = function (t) { return L + (t - t0) / (t1 - t0) * (W - L - Rr); };
    const Y = function (mw) { return T + (l1 - Math.log10(mw)) / (l1 - l0) * (H - T - B); };
    const o = [];
    const ink = "currentColor";
    o.push('<g font-size="10" fill="' + ink + '" opacity=".75">');
    for (let e = l0; e <= l1; e++) {
      const y = Y(Math.pow(10, e));
      o.push('<line x1="' + L + '" x2="' + (W - Rr) + '" y1="' + y + '" y2="' + y + '" stroke="' + ink + '" stroke-opacity=".12"/>');
      o.push('<text x="' + (L - 4) + '" y="' + (y + 3.5) + '" text-anchor="end">' + (e >= 0 ? String(Math.pow(10, e)) : String(Math.pow(10, e).toPrecision(1))) + "</text>");
    }
    const step = [0.5, 1, 2, 5, 10][[0.5, 1, 2, 5, 10].findIndex(function (s) { return (t1 - t0) / s <= 6; })] || 10;
    for (let v = Math.ceil(t0 / step) * step; v <= t1; v += step) o.push('<text x="' + X(v) + '" y="' + (H - 6) + '" text-anchor="middle">' + +v.toFixed(2) + "</text>");
    o.push('<text x="' + (L - 4) + '" y="10" text-anchor="end" font-size="9">kDa</text><text x="' + (W - Rr) + '" y="' + (H - B - 4) + '" text-anchor="end" font-size="9">min</text></g>');
    if (f) {
      const seg = function (a, b, dash) {
        const pts = [];
        for (let k = 0; k <= 40; k++) { const t = a + (b - a) * k / 40, m = f.mw(t); if (isFinite(m) && m > 0) pts.push(X(t).toFixed(1) + "," + Math.max(-50, Math.min(H + 50, Y(m))).toFixed(1)); }
        o.push('<polyline points="' + pts.join(" ") + '" fill="none" stroke="' + ink + '" stroke-width="1.3"' + (dash ? ' stroke-dasharray="3 3" stroke-opacity=".55"' : "") + "/>");
      };
      o.push('<g clip-path="inset(0)">');
      seg(t0, f.tMin, true); seg(f.tMin, f.tMax, false); seg(f.tMax, t1, true);
      o.push("</g>");
      for (const p of samples) o.push('<circle cx="' + X(p.t).toFixed(1) + '" cy="' + Y(p.mw).toFixed(1) + '" r="3.2" fill="none" stroke="' + esc(p.c) + '" stroke-width="1.4"' + (p.x ? ' stroke-dasharray="2 1.5"' : "") + "><title>" + esc(format.fixed(p.t, 2) + " min → " + format.pyFormat(p.mw, ".3g") + " kDa" + (p.x ? " (extrapolated)" : "")) + "</title></circle>");
    }
    for (const r of stds) o.push('<circle cx="' + X(r.time).toFixed(1) + '" cy="' + Y(r.mw_kda).toFixed(1) + '" r="3.4" fill="' + (r.use ? "#c2410c" : "none") + '" stroke="#c2410c" stroke-width="1.2"><title>' + esc(r.name + ": " + r.mw_kda + " kDa at " + format.fixed(r.time, 2) + " min") + "</title></circle>");
    svgEl.setAttribute("viewBox", "0 0 " + W + " " + H);
    svgEl.innerHTML = o.join("");
  }

  function bindCalibration() {
    $("#cal-kit").innerHTML = Object.keys(model.STANDARD_KITS).map(function (k) { return '<option value="' + k + '">' + esc(model.STANDARD_KITS[k].title) + "</option>"; }).join("") + '<option value="custom">Custom list</option>';
    $("#cal-on").addEventListener("change", function () {
      if (!doc.calibration.enabled || doc.calibration.trace) return;
      // pick a run that looks like standards, if there is one
      results = model.compute(doc, datasets, detCache);
      const guess = results.traces.find(function (R) { return /std|standard|calib|marker|ladder/i.test(R.label + " " + (R.dataset ? R.dataset.name : "")); });
      if (guess) { edit(function () { doc.calibration.trace = guess.id; }); results = model.compute(doc, datasets, detCache); autoAssign(true); }
    });
    $("#cal-trace").addEventListener("change", function (e) {
      edit(function () { doc.calibration.trace = e.target.value || null; });
      if (doc.calibration.trace && !doc.calibration.standards.some(function (st) { return st.time != null; })) { results = model.compute(doc, datasets, detCache); autoAssign(true); }
    });
    $("#cal-kit").addEventListener("change", function (e) {
      const v = e.target.value;
      edit(function () { doc.calibration.kit = v; if (v !== "custom") doc.calibration.standards = model.kitStandards(v); });
      if (v !== "custom" && doc.calibration.trace) { results = model.compute(doc, datasets, detCache); autoAssign(true); }
    });
    $("#cal-auto").addEventListener("click", function () { results = model.compute(doc, datasets, detCache); autoAssign(false); });
    $("#cal-clear").addEventListener("click", function () { edit(function () { for (const st of doc.calibration.standards) st.time = null; }); });
    $("#cal-add").addEventListener("click", function () {
      edit(function () { doc.calibration.standards.push({ id: model.newId(doc, "std"), name: "Standard", mw_kda: null, time: null, use: true }); doc.calibration.kit = "custom"; });
      $("#cal-kit").value = "custom";
      setTimeout(function () { const rows = $$("#cal-table tbody tr"); const last = rows[rows.length - 1]; if (last) $("input[data-f=name]", last).select(); }, 30);
    });
    $("#cal-csv").addEventListener("click", async function () { try { const r = await saveFile((doc.figure.name || "chromatogram") + "_calibration.csv", await exportBytes("csv-cal")); if (r !== "declined") toast("Saved calibration CSV."); } catch (err) { toast("Save failed: " + err.message, true); } });
    $("#lab-preset").addEventListener("change", function (e) {
      const v = e.target.value; e.target.value = "";
      if (!v) return;
      edit(function () { doc.labels.template = v; });
      syncControls();
      if (/\{mw/.test(v) && !(results.calibration && results.calibration.fit)) toast("MW fields stay empty until a calibration is fitted (MW calibration panel).", true);
    });
    const tb = $("#cal-table tbody");
    const onEdit = function (e) {
      const el = e.target, tr = el.closest("tr[data-id]");
      if (!tr || !el.dataset.f) return;
      const st = doc.calibration.standards.find(function (x) { return x.id === tr.dataset.id; });
      if (!st) return;
      const f = el.dataset.f;
      if (f === "del" && e.type === "click") { edit(function () { doc.calibration.standards = doc.calibration.standards.filter(function (x) { return x !== st; }); doc.calibration.kit = "custom"; }); return; }
      if (e.type !== "change") return;
      edit(function () {
        if (f === "use") st.use = el.checked;
        if (f === "name") { st.name = el.value; doc.calibration.kit = "custom"; }
        if (f === "mw") { const v = parseFloat(el.value); st.mw_kda = isFinite(v) && v > 0 ? v : null; doc.calibration.kit = "custom"; }
        if (f === "time") st.time = el.value === "" ? null : Number(el.value);
      });
      el.blur();
    };
    tb.addEventListener("change", onEdit);
    tb.addEventListener("click", onEdit);
    $("#sec-cal").addEventListener("toggle", function () { drawCalPlot(); });
  }

  function autoAssign(quiet) {
    let msg;
    edit(function () { msg = model.autoAssignStandards(doc, results); });
    if (!quiet || msg.assigned < doc.calibration.standards.length) toast(msg.text, msg.assigned === 0);
  }

  // ------------------------------------------------------------ annotations panel
  function renderAnnotations() {
    const list = $("#ann-list");
    list.innerHTML = doc.annotations.map(function (a) {
      const on = selection && selection.kind === "ann" && selection.id === a.id;
      return '<button type="button" class="btn small' + (on ? " on" : "") + '" data-ann="' + esc(a.id) + '">' + esc(a.type) + (a.text ? ": " + esc(a.text) : "") + "</button>";
    }).join("");
    const a = selection && selection.kind === "ann" ? doc.annotations.find(function (x) { return x.id === selection.id; }) : null;
    $("#ann-edit").hidden = !a;
    if (a) {
      $("#sec-ann").open = true;
      if (document.activeElement !== $("#ann-text")) $("#ann-text").value = a.text || "";
      $("#ann-color").value = a.color || (a.type === "region" ? "#9aa5b1" : "#1a1a1a");
      $("#ann-size").value = a.size || "";
    }
  }
  function bindAnnotations() {
    $("#ann-list").addEventListener("click", function (e) { const b = e.target.closest("[data-ann]"); if (b) setSelection({ kind: "ann", id: b.dataset.ann }); });
    const cur = function () { return selection && selection.kind === "ann" ? doc.annotations.find(function (x) { return x.id === selection.id; }) : null; };
    $("#ann-text").addEventListener("input", function (e) { const a = cur(); if (!a) return; begin(); a.text = e.target.value; invalidate(); });
    $("#ann-text").addEventListener("change", function () { end(); renderAnnotations(); });
    $("#ann-color").addEventListener("input", function (e) { const a = cur(); if (!a) return; begin(); a.color = e.target.value; invalidate(); });
    $("#ann-color").addEventListener("change", end);
    $("#ann-size").addEventListener("change", function (e) { const a = cur(); if (!a) return; edit(function () { a.size = parseFloat(e.target.value) || null; }); });
    $("#ann-del").addEventListener("click", function () { const a = cur(); if (!a) return; edit(function () { doc.annotations = doc.annotations.filter(function (x) { return x !== a; }); }); selection = null; renderAnnotations(); });
  }

  // ------------------------------------------------------------ keys, toast
  function onKey(e) {
    const tag = (e.target.tagName || "").toLowerCase();
    const typing = tag === "input" || tag === "textarea" || tag === "select";
    const mod = e.metaKey || e.ctrlKey;
    if (mod && e.key.toLowerCase() === "z") { if (typing && e.target.type === "text") return; e.preventDefault(); if (e.shiftKey) redo(); else undo(); return; }
    if (mod && e.key.toLowerCase() === "y") { e.preventDefault(); redo(); return; }
    if (e.key === "Escape") { if (!$("#export-modal").hidden) { closeExport(); return; } setSelection(null); setTool("select"); return; }
    if (typing || mod) return;
    const s = selPeak();
    if ((e.key === "Delete" || e.key === "Backspace")) {
      if (s) { const pk = findPeak(s.traceId, s.peakId); if (pk) { edit(function () { model.removePeak(doc, pk); }); toast("Peak at " + format.fixed(pk.time, 2) + " min removed. Undo to bring it back."); } e.preventDefault(); }
      else if (selection && selection.kind === "ann") { $("#ann-del").click(); e.preventDefault(); }
      return;
    }
    const k = e.key.toLowerCase();
    if (k === "r" && s) { const pk = findPeak(s.traceId, s.peakId); if (pk) edit(function () { model.resetPeak(doc, pk); }); return; }
    const map = { v: "select", b: "bound", p: "addpeak", t: "text", a: "arrow", k: "bracket", l: "vline", g: "region" };
    if (map[k]) { setTool(map[k]); return; }
    if (k === "0") resetZoom();
  }

  let toastTimer = 0;
  function toast(msg, warn) {
    const t = $("#toast");
    t.textContent = msg; t.className = "toast" + (warn ? " warn" : ""); t.hidden = false;
    clearTimeout(toastTimer);
    toastTimer = setTimeout(function () { t.hidden = true; }, warn ? 6000 : 3500);
  }

  // ------------------------------------------------------------ boot
  function boot() {
    bindControls();
    bindExport();
    bindAnnotations();
    $("#file-list").addEventListener("input", onFileListEvent);
    $("#file-list").addEventListener("change", onFileListEvent);
    $("#file-list").addEventListener("click", onFileListEvent);
    $("#in-files").addEventListener("change", async function (e) { await loadFiles(Array.from(e.target.files).map(function (f) { return { file: f, path: f.name }; }), false); e.target.value = ""; });
    $("#in-folder").addEventListener("change", async function (e) { await loadFiles(Array.from(e.target.files).map(function (f) { return { file: f, path: f.webkitRelativePath || f.name }; }), true); e.target.value = ""; });
    $("#in-session").addEventListener("change", async function (e) { if (e.target.files[0]) await loadSessionFile(e.target.files[0]); e.target.value = ""; });
    const sheet = $("#sheet");
    sheet.addEventListener("pointerdown", onPointerDown);
    sheet.addEventListener("pointermove", onPointerMove);
    sheet.addEventListener("pointerup", onPointerUp);
    sheet.addEventListener("pointercancel", onPointerUp);
    sheet.addEventListener("pointerleave", function () { if (!drag) { $("#overlay").innerHTML = ""; lastPointer = null; } });
    sheet.addEventListener("dblclick", onDblClick);
    sheet.addEventListener("wheel", onWheel, { passive: false });
    $("#peak-table").addEventListener("click", onTableEvent);
    $("#peak-table").addEventListener("change", onTableEvent);
    $("#peak-table").addEventListener("focusout", function () { setTimeout(function () { if (!$("#peak-table").contains(document.activeElement)) renderTable(); }, 0); });
    $("#notice-list").addEventListener("click", onNoticeClick);
    bindCalibration();
    $$(".tabs [role=tab]").forEach(function (b) {
      b.addEventListener("click", function () {
        $$(".tabs [role=tab]").forEach(function (x) { x.setAttribute("aria-selected", String(x === b)); });
        $("#pane-peaks").hidden = b.dataset.tab !== "peaks";
        $("#pane-notices").hidden = b.dataset.tab !== "notices";
      });
    });
    document.addEventListener("keydown", onKey);
    let dragDepth = 0;
    window.addEventListener("dragenter", function (e) { if (e.dataTransfer && Array.from(e.dataTransfer.types || []).indexOf("Files") >= 0) { dragDepth++; $("#drop").hidden = false; } });
    window.addEventListener("dragleave", function () { dragDepth = Math.max(0, dragDepth - 1); if (!dragDepth) $("#drop").hidden = true; });
    window.addEventListener("dragover", function (e) { e.preventDefault(); });
    window.addEventListener("drop", function (e) { dragDepth = 0; onDrop(e); });
    const ro = new ResizeObserver(function () { invalidate(); });
    ro.observe($("#stage"));
    loadExamples();
    syncControls();
    setTool("select");
    renderFiles();
    renderAnnotations();
    updateUndo();
    render();
    renderFiles();
    downloadsNS();
  }

  // Hooks for automated tests and the headless CLI renderer (no UI needed).
  window.HPLCApp = {
    getDoc: function () { return JSON.parse(JSON.stringify(doc)); },
    setDoc: function (d) { doc = model.normalizeDoc(d); replaced(); },
    loadText: function (name, text, path, label) {
      const ds = model.makeDataset(new TextEncoder().encode(text), name, path || name);
      const waiting = doc.traces.find(function (t) { return !datasets[t.id] && t.file && t.file.sha256 === ds.sha256; });
      if (waiting) { datasets[waiting.id] = ds; invalidate(true); return waiting.id; }
      const id = model.addTrace(doc, ds, label || io.labelFor(path || name));
      datasets[id] = ds; renderFiles(); invalidate(true); return id;
    },
    clear: function () { doc = model.defaultDoc(); for (const k of Object.keys(datasets)) delete datasets[k]; exampleLoaded = false; undoStack.length = 0; redoStack.length = 0; replaced(); },
    loadSessionText: async function (text) { await loadSessionFile(new File([text], "session.json")); },
    exportBytes: exportBytes,
    results: function () { return model.compute(doc, datasets, detCache); },
    render: function () { render(); return sceneObj; },
    undo: undo, redo: redo,
    edit: function (fn) { edit(function () { fn(doc); }); },
  };

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
}
