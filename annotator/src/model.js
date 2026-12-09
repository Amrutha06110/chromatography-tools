/* ==== HPLC.model =========================================================
 * Session document (versioned JSON), peak records (user edits keyed by a
 * stable id, bounds in minutes), re-attachment after re-detection, and the
 * computed Peak objects that every output reads (labels, table, CSV,
 * metadata). DOM-free.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "model", ["core", "format", "io"], function (core, format, io) {
  "use strict";

  const APP = "HPLC Chromatogram Annotator";
  const APP_VERSION = "1.0.0";
  const SCHEMA = "hplc-annotator/session";
  const SCHEMA_VERSION = 1;

  const PRESETS = {
    single: { label: "Single column (85 mm)", width_mm: 85 },
    onehalf: { label: "1.5 column (114 mm)", width_mm: 114 },
    double: { label: "Double column (180 mm)", width_mm: 180 },
    custom: { label: "Custom", width_mm: null },
  };

  const PALETTES = {
    // app.py VIRIDIS_COLORS + _color_palette stepping
    viridis: ["#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725"],
    okabe: ["#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442"],
    tol: ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB"],
    grey: ["#000000", "#555555", "#888888", "#aaaaaa", "#333333", "#777777"],
  };
  const PALETTE_NAMES = { viridis: "Viridis (as Streamlit app)", okabe: "Okabe-Ito (colour-blind safe)", tol: "Tol bright (colour-blind safe)", grey: "Greyscale" };

  function palette(name, n) {
    const P = PALETTES[name] || PALETTES.viridis;
    if (name === "viridis" || !PALETTES[name]) {
      if (n <= P.length) {
        const step = Math.max(1, Math.floor(P.length / n));
        return Array.from({ length: n }, function (_, i) { return P[(i * step) % P.length]; });
      }
    }
    return Array.from({ length: n }, function (_, i) { return P[i % P.length]; });
  }

  function defaultDoc() {
    return {
      schema: SCHEMA, version: SCHEMA_VERSION, app_version: APP_VERSION, saved_at: null,
      technique: "HPLC",
      detection: { smooth: true, window: 11, polyorder: 3, detect_on: "smoothed", min_height_pct: 10, prominence_pct: 1, distance: null },
      integration: { baseline: "none" },
      traces: [],
      labels: { show: true, template: "t={rt:.2f}, {area_pct:.1f}%", leader: "auto", size: null },
      annotations: [],
      view: { mode: "overlay", x: null, y: null, normalize: "raw", norm_peak: null, offset_pct: 0, link_traces: false, show_regions: true, show_bounds: false },
      style: { palette: "viridis", font: "sans", font_size: 8, line_width: 1, axis_width: 0.75, x_label: null, y_label: null, grid: false, y_scale: "linear", legend: "top-right", ticks_x: null, ticks_y: null, box: false },
      figure: { width_mm: 180, height_mm: 110, preset: "double", unit: "mm", dpi: 600, format: "png", background: "white", embed_data: true },
      next_id: 1,
    };
  }

  function clone(o) { return JSON.parse(JSON.stringify(o)); }

  /** Merge a loaded session over defaults (unknown fields ignored). */
  function normalizeDoc(raw) {
    if (!raw || raw.schema !== SCHEMA) throw new Error("Not an annotator session file (schema " + (raw && raw.schema) + ").");
    if (raw.version > SCHEMA_VERSION) throw new Error("Session version " + raw.version + " is newer than this tool supports (" + SCHEMA_VERSION + ").");
    const d = defaultDoc();
    for (const k of ["detection", "integration", "labels", "view", "style", "figure"]) Object.assign(d[k], raw[k] || {});
    d.technique = raw.technique || d.technique;
    d.traces = (raw.traces || []).map(function (t) {
      return Object.assign({ id: t.id, file: {}, nickname: "", visible: true, color: null, peaks: [] }, t, { peaks: (t.peaks || []).map(normalizeRecord) });
    });
    d.annotations = raw.annotations || [];
    d.next_id = raw.next_id || 1;
    d.saved_at = raw.saved_at || null;
    return d;
  }

  function normalizeRecord(r) {
    return Object.assign({ id: null, anchor_time: null, left_time: null, right_time: null, manual: false, removed: false, baseline: null, baseline_points: null, name: "", label: null, label_offset: null }, r);
  }

  function newId(doc, prefix) { const id = prefix + "_" + doc.next_id; doc.next_id++; return id; }

  // ------------------------------------------------------------ datasets
  /** Build a dataset from file bytes. */
  function makeDataset(bytes, name, path) {
    const text = io.decodeBytes(bytes);
    const p = io.parseCSV(text);
    return {
      name: name, path: path || name, text: text, sha256: io.sha256(bytes instanceof Uint8Array ? bytes : new Uint8Array(bytes)),
      time: p.time, intensity: p.intensity, parse: p,
    };
  }

  // ------------------------------------------------------------ detection
  function detParams(doc) {
    const d = doc.detection;
    return {
      smooth: d.smooth !== false, window: d.window, polyorder: d.polyorder,
      detectOn: d.detect_on, minHeightPct: d.min_height_pct, prominencePct: d.prominence_pct,
      distance: d.distance == null || d.distance === "" ? null : Number(d.distance),
    };
  }

  function uniqueLabels(traces) {
    const seen = {};
    const out = {};
    let dup = false;
    for (const t of traces) {
      const base = (t.nickname || (t.file && t.file.name) || t.id).trim() || t.id;
      if (seen[base]) { seen[base]++; out[t.id] = base + " #" + seen[base]; dup = true; } else { seen[base] = 1; out[t.id] = base; }
    }
    return { labels: out, duplicate: dup };
  }

  function argmaxRange(y, s, e) {
    let m = s;
    for (let i = s + 1; i <= e; i++) if (y[i] > y[m]) m = i;
    return m;
  }

  /**
   * Compute results for the whole document.
   * datasets: {traceId: dataset}; cache: optional Map for detection reuse.
   * Returns {traces: [TraceResult], notices: [...], provenance}.
   */
  function compute(doc, datasets, cache) {
    const out = { traces: [], notices: [] };
    const P = detParams(doc);
    const pkey = JSON.stringify([doc.technique, P]);
    const ul = uniqueLabels(doc.traces);
    if (ul.duplicate) out.notices.push({ level: "warn", text: "Duplicate nicknames: legend and table entries are numbered (#2, #3) to tell them apart." });
    const cols = palette(doc.style.palette, doc.traces.length);
    doc.traces.forEach(function (tr, ti) {
      const ds = datasets[tr.id];
      const R = { id: tr.id, label: ul.labels[tr.id], color: tr.color || cols[ti], visible: tr.visible !== false, peaks: [], excluded: [], notices: [], dataset: ds || null };
      out.traces.push(R);
      if (!ds) { R.notices.push({ level: "error", text: "Data for " + R.label + " is not loaded (load " + ((tr.file && tr.file.name) || "the file") + ")." }); return; }
      const time = ds.time, raw = ds.intensity, n = time.length;
      for (const nt of (ds.parse && ds.parse.notices) || []) R.notices.push({ level: "info", text: nt });
      let det = cache && cache.get(tr.id + "|" + ds.sha256 + "|" + pkey);
      if (!det) {
        det = core.detect(time, raw, P, doc.technique);
        if (cache) cache.set(tr.id + "|" + ds.sha256 + "|" + pkey, det);
      }
      R.det = det;
      if (P.smooth && !det.signal.smoothApplied) R.notices.push({ level: "warn", text: "Smoothing skipped (window " + det.signal.window + ", order " + det.signal.polyorder + " needs an odd window ≥ order+1 and ≤ " + n + " points)." });
      const sig = det.signal.y;
      const span = n > 1 ? time[n - 1] - time[0] : 1;
      const tol = Math.max(0.02 * span, n > 1 ? 3 * span / (n - 1) : 0);
      const cands = det.peaks.map(function (p) { return Object.assign({}, p); });
      const records = tr.peaks || [];
      // --- re-attach records to detected peaks (one-to-one, nearest first)
      const pairs = [];
      records.forEach(function (r, ri) {
        if (r.manual) return;
        cands.forEach(function (c, ci) {
          // Near the anchor apex, or inside the record's own bounds. (Bounds
          // alone would lose the peak while a bound is dragged past its apex.)
          const inside = Math.abs(c.time - r.anchor_time) <= tol ||
            (r.left_time != null && r.right_time != null && c.time >= r.left_time && c.time <= r.right_time);
          if (inside) pairs.push([Math.abs(c.time - r.anchor_time), ri, ci]);
        });
      });
      pairs.sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
      const recFor = {}, candFor = {};
      for (const pr of pairs) {
        if (pr[1] in candFor || pr[2] in recFor) continue;
        candFor[pr[1]] = pr[2]; recFor[pr[2]] = pr[1];
      }
      const peaks = [];
      const fmtT = function (t) { return format.fixed(t, 2); };
      cands.forEach(function (c, ci) {
        const rec = ci in recFor ? records[recFor[ci]] : null;
        const pk = { id: rec ? rec.id : "auto@" + format.fixed(c.time, 4), traceId: tr.id, record: rec, apex: c.apex, start: c.start, end: c.end, heightDetect: c.heightDetect, manual: false, autoStart: c.start, autoEnd: c.end };
        peaks.push(pk);
      });
      records.forEach(function (r, ri) {
        if (!r.manual) {
          if (!(ri in candFor) && !r.removed) R.notices.push({ level: "warn", kind: "unmatched", recordId: r.id, text: "Edit for the peak near " + fmtT(r.anchor_time) + " min no longer matches a detected peak (kept; reset or delete it)." });
          return;
        }
        if (r.left_time == null || r.right_time == null) return;
        const s = Math.max(0, Math.min(core.searchsorted(time, r.left_time), n - 1));
        const e = Math.max(0, Math.min(core.searchsorted(time, r.right_time), n - 1));
        const apex = argmaxRange(sig, Math.min(s, e), Math.max(s, e));
        peaks.push({ id: r.id, traceId: tr.id, record: r, apex: apex, start: s, end: e, heightDetect: sig[apex], manual: true, autoStart: s, autoEnd: e });
      });
      // --- apply bounds, removal, baselines
      const live = [];
      for (const pk of peaks) {
        const r = pk.record;
        if (r && r.removed) { R.excluded.push({ peak: pk, reason: "removed", text: "Peak at " + fmtT(time[pk.apex]) + " min removed by you." }); continue; }
        if (r && !r.manual) {
          if (r.left_time != null) pk.start = Math.max(0, Math.min(core.searchsorted(time, r.left_time), n - 1));
          if (r.right_time != null) pk.end = Math.max(0, Math.min(core.searchsorted(time, r.right_time), n - 1));
        }
        if (pk.start >= pk.apex || pk.end <= pk.apex) {
          const side = pk.start >= pk.apex ? "left" : "right";
          R.excluded.push({ peak: pk, reason: "crossed", text: "Peak at " + fmtT(time[pk.apex]) + " min removed: its " + side + " bound crossed the apex." });
          continue;
        }
        pk.baselineMethod = (r && r.baseline) || doc.integration.baseline || "none";
        pk.baseline = pk.baselineMethod;
        pk.baselinePoints = r && r.baseline_points ? r.baseline_points : null;
        live.push(pk);
      }
      live.sort(function (a, b) { return time[a.apex] - time[b.apex]; });
      const kept = core.integrate(time, raw, live);
      for (const pk of live) if (kept.indexOf(pk) < 0) R.excluded.push({ peak: pk, reason: "area", text: "Peak at " + fmtT(time[pk.apex]) + " min dropped: area ≤ 0 with " + pk.baselineMethod + " baseline." });
      kept.forEach(function (pk, i) {
        const r = pk.record;
        pk.number = i + 1;
        pk.time = time[pk.apex];
        pk.startTime = time[pk.start];
        pk.endTime = time[pk.end];
        const base = core.baselineValues(time, raw, pk.start, pk.end, pk.baselineMethod, pk.baselinePoints);
        pk.baselineY = base;
        pk.heightRaw = raw[pk.apex];
        pk.height = base ? raw[pk.apex] - base[pk.apex - pk.start] : raw[pk.apex];
        pk.name = (r && r.name) || "";
        pk.traceLabel = R.label;
        pk.edited = !!(r && (r.left_time != null || r.right_time != null || r.baseline || r.manual));
        pk.labelTemplate = (r && r.label != null && r.label !== "") ? r.label : doc.labels.template;
        pk.labelText = format.template(pk.labelTemplate, format.peakFields(pk));
      });
      R.peaks = kept;
    });
    out.provenance = provenance(doc, out);
    return out;
  }

  // ------------------------------------------------------------ edits
  function findTrace(doc, traceId) { return doc.traces.find(function (t) { return t.id === traceId; }); }

  /** Get (or create) the record for a computed peak so it can be edited. */
  function ensureRecord(doc, pk) {
    if (pk.record) return findTrace(doc, pk.traceId).peaks.find(function (r) { return r.id === pk.record.id; });
    const tr = findTrace(doc, pk.traceId);
    const r = normalizeRecord({ id: newId(doc, "pk"), anchor_time: pk.time });
    tr.peaks.push(r);
    return r;
  }

  /** Streamlit click semantics: left of apex sets left bound, right sets right. */
  function clickBound(doc, results, traceIds, t) {
    const changed = [];
    for (const tid of traceIds) {
      const R = results.traces.find(function (x) { return x.id === tid; });
      if (!R || !R.peaks.length) continue;
      let best = R.peaks[0];
      for (const p of R.peaks) if (Math.abs(p.time - t) < Math.abs(best.time - t)) best = p;
      const r = ensureRecord(doc, best);
      if (t < best.time) r.left_time = t; else r.right_time = t;
      changed.push(r.id);
    }
    return changed;
  }

  /** Add a manual peak around time t (nearest local maximum, valley bounds). */
  function addManualPeak(doc, results, traceId, t) {
    const R = results.traces.find(function (x) { return x.id === traceId; });
    if (!R || !R.dataset) return null;
    const time = R.dataset.time, sig = R.det.signal.y;
    const apex = core.climb(sig, core.nearestIndex(time, t));
    const v = core.valleys(sig, apex);
    const tr = findTrace(doc, traceId);
    const r = normalizeRecord({ id: newId(doc, "pk"), anchor_time: time[apex], left_time: time[v[0]], right_time: time[v[1]], manual: true });
    tr.peaks.push(r);
    return r;
  }

  function resetPeak(doc, pk) {
    const tr = findTrace(doc, pk.traceId);
    if (!pk.record) return;
    const r = tr.peaks.find(function (x) { return x.id === pk.record.id; });
    if (!r) return;
    if (r.manual) return;
    r.left_time = null; r.right_time = null; r.baseline = null; r.baseline_points = null; r.removed = false; r.label_offset = null;
  }

  function removePeak(doc, pk) {
    const tr = findTrace(doc, pk.traceId);
    const r = ensureRecord(doc, pk);
    if (r.manual) tr.peaks = tr.peaks.filter(function (x) { return x !== r; });
    else r.removed = true;
  }

  // ------------------------------------------------------------ outputs
  function resolvedDetection(doc, results) {
    const P = detParams(doc);
    const tech = core.TECHNIQUES[doc.technique] || core.TECHNIQUES.HPLC;
    const R = results && results.traces.find(function (t) { return t.det; });
    return {
      technique: tech.name, smoothing: P.smooth ? "savitzky-golay" : "off",
      window: P.window, polyorder: P.polyorder, detect_on: P.detectOn || "smoothed",
      min_height_pct: P.minHeightPct, prominence_pct: P.prominencePct,
      distance: P.distance == null ? "auto (max(3, n//100))" : P.distance,
      thresholds: R && R.det.thresholds ? { distance: R.det.thresholds.distance } : null,
    };
  }

  function provenance(doc, results) {
    return {
      tool: APP, version: APP_VERSION,
      files: doc.traces.map(function (t) { return { trace: t.id, nickname: t.nickname, name: t.file && t.file.name, sha256: t.file && t.file.sha256, n_points: t.file && t.file.n_points }; }),
      detection: resolvedDetection(doc, results),
      integration: { method: "trapezoid on raw intensity", default_baseline: doc.integration.baseline, area_pct: "area / sum(retained peak areas) per trace" },
      overrides: doc.traces.flatMap(function (t) {
        return t.peaks.filter(function (r) { return r.left_time != null || r.right_time != null || r.manual || r.removed || r.baseline; }).map(function (r) {
          return { trace: t.id, peak: r.id, anchor_time: r.anchor_time, left_time: r.left_time, right_time: r.right_time, manual: r.manual, removed: r.removed, baseline: r.baseline };
        });
      }),
      label_template: doc.labels.template,
    };
  }

  function provenanceText(prov) {
    const d = prov.detection;
    const lines = [
      prov.tool + " " + prov.version,
      "Files: " + prov.files.map(function (f) { return f.name + " (" + (f.nickname || f.trace) + ", sha256 " + String(f.sha256 || "").slice(0, 12) + ")"; }).join("; "),
      "Detection: " + d.technique + ", smoothing " + d.smoothing + (d.smoothing === "off" ? "" : " w=" + d.window + " p=" + d.polyorder) + ", detect on " + d.detect_on + ", min height " + d.min_height_pct + "% of max, prominence " + d.prominence_pct + "% of max, distance " + d.distance,
      "Integration: " + prov.integration.method + ", default baseline " + prov.integration.default_baseline,
      "Bound overrides: " + (prov.overrides.length ? prov.overrides.map(function (o) { return o.trace + "/" + o.peak + " [" + (o.left_time == null ? "auto" : o.left_time) + ", " + (o.right_time == null ? "auto" : o.right_time) + "]" + (o.baseline ? " " + o.baseline : "") + (o.manual ? " manual" : "") + (o.removed ? " removed" : ""); }).join("; ") : "none"),
    ];
    return lines.join("\n");
  }

  const CSV_COLUMNS = ["trace", "nickname", "file", "sha256", "peak", "peak_id", "name", "rt_min", "start_min", "end_min", "height", "area", "area_pct", "baseline", "edited", "manual", "label"];

  /** Long-format summary CSV: one row per retained peak, from the Peak objects. */
  function summaryCSV(doc, results) {
    const rows = [CSV_COLUMNS.join(",")];
    for (const R of results.traces) {
      const tr = findTrace(doc, R.id);
      if (!R.peaks.length) {
        rows.push([R.id, R.label, tr.file && tr.file.name, tr.file && tr.file.sha256, "", "", "", "", "", "", "", "", "", "", "", "", ""].map(format.csvCell).join(","));
        continue;
      }
      for (const pk of R.peaks) {
        rows.push([R.id, R.label, tr.file && tr.file.name, tr.file && tr.file.sha256, String(pk.number), pk.id, pk.name, pk.time, pk.startTime, pk.endTime, pk.height, pk.area, pk.areaPct, pk.baselineMethod, pk.edited ? "1" : "0", pk.manual ? "1" : "0", pk.labelText].map(format.csvCell).join(","));
      }
    }
    return rows.join("\n") + "\n";
  }

  /** Streamlit-compatible wide summary (one row per file). */
  function summaryWideCSV(doc, results) {
    const maxP = Math.max(0, ...results.traces.map(function (R) { return R.peaks.length; }));
    const head = ["filename", "nickname", "technique", "total_peaks"];
    for (let i = 1; i <= maxP; i++) head.push("peak_" + i + "_time", "peak_" + i + "_rel_area");
    const rows = [head.join(",")];
    for (const R of results.traces) {
      const tr = findTrace(doc, R.id);
      const row = [tr.file && (tr.file.path || tr.file.name), R.label, doc.technique, String(R.peaks.length)];
      for (let i = 0; i < maxP; i++) { const pk = R.peaks[i]; row.push(pk ? pk.time : "", pk ? pk.areaPct : ""); }
      rows.push(row.map(format.csvCell).join(","));
    }
    return rows.join("\n") + "\n";
  }

  /** Serialize the session (datasets embedded when doc.figure.embed_data). */
  function serialize(doc, datasets, savedAt) {
    const d = clone(doc);
    d.saved_at = savedAt || null;
    for (const t of d.traces) {
      const ds = datasets[t.id];
      if (ds) { t.file = Object.assign({}, t.file, { name: ds.name, path: ds.path, sha256: ds.sha256, n_points: ds.time.length }); }
      t.file.embedded = doc.figure.embed_data && ds ? ds.text : null;
    }
    return JSON.stringify(d, null, 1);
  }

  /** Parse a session; returns {doc, embedded: {traceId: text}}. */
  function deserialize(text) {
    const raw = JSON.parse(text);
    const doc = normalizeDoc(raw);
    const embedded = {};
    for (const t of doc.traces) {
      if (t.file && t.file.embedded) embedded[t.id] = t.file.embedded;
      if (t.file) delete t.file.embedded;
    }
    return { doc: doc, embedded: embedded };
  }

  /** Add a trace for a dataset; returns the trace id. */
  function addTrace(doc, ds, label) {
    const id = newId(doc, "tr");
    doc.traces.push({ id: id, file: { name: ds.name, path: ds.path, sha256: ds.sha256, n_points: ds.time.length }, nickname: label || io.stem(ds.name), visible: true, color: null, peaks: [] });
    return id;
  }

  return {
    APP: APP, APP_VERSION: APP_VERSION, SCHEMA: SCHEMA, SCHEMA_VERSION: SCHEMA_VERSION,
    PRESETS: PRESETS, PALETTES: PALETTES, PALETTE_NAMES: PALETTE_NAMES, palette: palette,
    defaultDoc: defaultDoc, normalizeDoc: normalizeDoc, normalizeRecord: normalizeRecord, clone: clone, newId: newId,
    makeDataset: makeDataset, addTrace: addTrace, detParams: detParams, compute: compute,
    findTrace: findTrace, ensureRecord: ensureRecord, clickBound: clickBound, addManualPeak: addManualPeak,
    resetPeak: resetPeak, removePeak: removePeak, uniqueLabels: uniqueLabels,
    provenance: provenance, provenanceText: provenanceText, CSV_COLUMNS: CSV_COLUMNS,
    summaryCSV: summaryCSV, summaryWideCSV: summaryWideCSV, serialize: serialize, deserialize: deserialize,
  };
});
