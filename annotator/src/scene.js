/* ==== HPLC.scene =========================================================
 * data + params + annotations -> scene. The scene is the single source of
 * truth for the figure: the editor draws it on screen (display mode, data
 * decimated per device pixel with apexes kept) and the SVG/PDF/raster
 * writers serialize it (export mode, every sample). Units: points, y down.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "scene", ["core", "format", "fonts", "model"], function (core, format, fonts, model) {
  "use strict";

  const MM = 72 / 25.4;
  const INK = "#1a1a1a";

  function rgba(hex, a) { return { color: hex, alpha: a }; }

  // ------------------------------------------------------------ ticks
  function niceStep(span, maxTicks) {
    const raw = span / Math.max(1, maxTicks);
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    for (const m of [1, 2, 2.5, 5, 10]) if (m * mag >= raw - 1e-12 * mag) return m * mag;
    return 10 * mag;
  }
  function decimalsFor(step) {
    let d = Math.max(0, Math.ceil(-Math.log10(step) - 1e-9));
    while (d < 10 && Math.abs(Math.round(step * Math.pow(10, d)) - step * Math.pow(10, d)) > 1e-6) d++;
    return d;
  }
  function linearTicks(lo, hi, maxTicks, step) {
    if (!(hi > lo)) return { ticks: [lo], decimals: 0 };
    step = step && step > 0 && (hi - lo) / step < 200 ? step : niceStep(hi - lo, maxTicks);
    const d = decimalsFor(step);
    const out = [];
    const first = Math.ceil(lo / step - 1e-9);
    for (let k = first; k * step <= hi + step * 1e-9; k++) out.push(Number((k * step).toFixed(d + 2)));
    return { ticks: out, decimals: d, step: step };
  }
  function logTicks(lo, hi) {
    const out = [];
    for (let k = Math.floor(Math.log10(lo)); k <= Math.ceil(Math.log10(hi)); k++) {
      const v = Math.pow(10, k);
      if (v >= lo * (1 - 1e-9) && v <= hi * (1 + 1e-9)) out.push(v);
    }
    return out;
  }
  function tickText(v, decimals, log) {
    if (log) return format.general(v, 3);
    const s = format.fixed(v, decimals);
    return /^-0(\.0+)?$/.test(s) ? s.slice(1) : s;
  }

  // ------------------------------------------------------------ decimation
  /**
   * Min/max per column decimation over indices [i0, i1]. Keeps, per column,
   * the first, min, max and last samples in index order, so every apex and
   * every column's extent survives (never plain every-nth subsampling).
   */
  function decimate(x, y, i0, i1, toCol, cols) {
    const n = i1 - i0 + 1;
    if (n <= cols * 4) { const all = []; for (let i = i0; i <= i1; i++) all.push(i); return all; }
    const out = [];
    let col = toCol(x[i0]), first = i0, mn = i0, mx = i0, last = i0;
    function flush() {
      const s = [first, mn, mx, last].sort(function (a, b) { return a - b; });
      for (let k = 0; k < 4; k++) if (k === 0 || s[k] !== s[k - 1]) out.push(s[k]);
    }
    for (let i = i0 + 1; i <= i1; i++) {
      const c = toCol(x[i]);
      if (c !== col) { flush(); col = c; first = mn = mx = last = i; continue; }
      last = i;
      if (y[i] < y[mn]) mn = i;
      if (y[i] > y[mx]) mx = i;
    }
    flush();
    return out;
  }

  // ------------------------------------------------------------ text
  function textItem(x, y, text, size, face, opt) {
    opt = opt || {};
    return { type: "text", x: x, y: y, text: text, size: size, font: face, weight: opt.weight || "normal", anchor: opt.anchor || "start", rotate: opt.rotate || 0, fill: opt.fill || INK };
  }
  function textBox(lines, size, face, weight) {
    let w = 0;
    for (const l of lines) w = Math.max(w, fonts.measure(l, size, face, weight));
    const lh = size * 1.15;
    return { w: w, h: lines.length * lh - (lh - size * 0.92), lh: lh };
  }
  function overlaps(a, b, pad) {
    pad = pad || 0;
    return a.x < b.x + b.w + pad && b.x < a.x + a.w + pad && a.y < b.y + b.h + pad && b.y < a.y + a.h + pad;
  }

  function leaderSeg(box, ax, ay) {
    const cx = Math.min(Math.max(ax, box.x), box.x + box.w);
    const cy = ay < box.y ? box.y - 0.5 : box.y + box.h + 0.8;
    return [cx, cy, ax, ay - 1.2];
  }
  // Liang-Barsky clip test: does segment [x1,y1,x2,y2] touch the padded box?
  function segHitsBox(sg, b, pad) {
    pad = pad || 0;
    const x0 = b.x - pad, x1 = b.x + b.w + pad, y0 = b.y - pad, y1 = b.y + b.h + pad;
    const dx = sg[2] - sg[0], dy = sg[3] - sg[1];
    let t0 = 0, t1 = 1;
    const P = [-dx, dx, -dy, dy], Q = [sg[0] - x0, x1 - sg[0], sg[1] - y0, y1 - sg[1]];
    for (let i = 0; i < 4; i++) {
      if (P[i] === 0) { if (Q[i] < 0) return false; continue; }
      const r = Q[i] / P[i];
      if (P[i] < 0) { if (r > t1) return false; if (r > t0) t0 = r; }
      else { if (r < t0) return false; if (r < t1) t1 = r; }
    }
    return true;
  }
  function segCross(a, b) {
    const o = function (p, q, r) { return Math.sign((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])); };
    const A = [a[0], a[1]], B = [a[2], a[3]], C = [b[0], b[1]], D = [b[2], b[3]];
    return o(A, B, C) * o(A, B, D) < 0 && o(C, D, A) * o(C, D, B) < 0;
  }

  // MW axis ticks: 1-2-5 per decade (minor 3,4,6-9), placed by inverting the
  // calibration; only inside the standards' range and the visible x range.
  function mwTicks(fit, xr) {
    const t0 = Math.max(fit.tMin, xr[0]), t1 = Math.min(fit.tMax, xr[1]);
    if (!(t1 > t0)) return [];
    const hiMW = fit.mw(t0), loMW = fit.mw(t1);
    const out = [];
    for (let e = Math.floor(Math.log10(loMW)) - 1; e <= Math.ceil(Math.log10(hiMW)); e++) {
      for (let m = 1; m <= 9; m++) {
        const mw = m * Math.pow(10, e);
        if (mw < loMW * (1 - 1e-12) || mw > hiMW * (1 + 1e-12)) continue;
        const t = fit.timeFor(mw);
        if (t == null || t < xr[0] || t > xr[1]) continue;
        out.push({ mw: mw, t: t, major: m === 1 || m === 2 || m === 5 });
      }
    }
    // left to right; decades first so they win label space over 2s and 5s
    out.sort(function (a, b) { return a.t - b.t; });
    return out;
  }
  function mwText(mw) { return mw >= 1 ? String(Math.round(mw)) : String(+mw.toPrecision(2)); }

  // ------------------------------------------------------------ transforms
  function yTransforms(doc, results, traces) {
    const v = doc.view;
    const out = {};
    let gmax = 0;
    for (const R of traces) {
      const raw = R.dataset.intensity;
      let scale = 1, note = null;
      if (v.normalize === "max") {
        const m = core.nanmax(raw);
        scale = m > 0 ? 100 / m : 1;
      } else if (v.normalize === "peak") {
        const t = v.norm_peak && v.norm_peak.time;
        let ref = null;
        if (t != null) for (const p of R.peaks) if (!ref || Math.abs(p.time - t) < Math.abs(ref.time - t)) ref = p;
        if (ref && ref.heightRaw > 0) scale = 100 / ref.heightRaw; else note = "no reference peak";
      }
      out[R.id] = { scale: scale, offset: 0, note: note };
      gmax = Math.max(gmax, core.nanmax(raw) * scale);
    }
    if (v.mode !== "stacked" && v.offset_pct) {
      traces.forEach(function (R, k) { out[R.id].offset = k * (v.offset_pct / 100) * gmax; });
    }
    return out;
  }

  function yAxisTitle(doc) {
    const tech = core.TECHNIQUES[doc.technique] || core.TECHNIQUES.HPLC;
    const base = doc.style.y_label || tech.yLabel;
    if (doc.view.normalize === "max") return (doc.style.y_label || tech.yLabel.replace(/\s*\([^)]*\)\s*$/, "")) + " (% of max)";
    if (doc.view.normalize === "peak") return (doc.style.y_label || tech.yLabel.replace(/\s*\([^)]*\)\s*$/, "")) + " (% of ref. peak)";
    return base;
  }

  /**
   * Build the scene.
   * opts: {mode: "display"|"export", pxPerPt, selection: {traceId, peakId}, width_pt, height_pt}
   */
  function build(doc, results, opts) {
    opts = opts || {};
    const display = opts.mode === "display";
    // Decimate for the screen only (display mode, or an export-mode preview).
    const decim = opts.decimate != null ? !!opts.decimate : display;
    const st = doc.style, fig = doc.figure, view = doc.view;
    const W = opts.width_pt || fig.width_mm * MM;
    const H = opts.height_pt || fig.height_mm * MM;
    const face = st.font === "serif" ? "serif" : "sans";
    const fs = Number(st.font_size) || 8;
    const lfs = Number(doc.labels.size) || fs;
    const lw = Number(st.line_width) || 1;
    const aw = Number(st.axis_width) || 0.75;
    const pxPerPt = opts.pxPerPt || 4;
    const items = [];
    const layout = { panels: [], labels: [], handles: [], regions: [], annotations: [], legend: null, width: W, height: H };
    const scene = { width: W, height: H, background: fig.background === "transparent" ? null : "#ffffff", items: items, layout: layout, meta: results.provenance };
    if (scene.background) items.push({ type: "rect", x: 0, y: 0, w: W, h: H, fill: scene.background });

    const traces = results.traces.filter(function (R) { return R.visible && R.dataset && R.dataset.time.length > 1; });
    if (!traces.length) {
      items.push(textItem(W / 2, H / 2, "Load a chromatogram (CSV) to begin", fs * 1.4, face, { anchor: "middle", fill: "#777" }));
      return scene;
    }
    const tech = core.TECHNIQUES[doc.technique] || core.TECHNIQUES.HPLC;
    const xTitle = st.x_label || tech.xLabel;
    const yTitle = yAxisTitle(doc);
    const T = yTransforms(doc, results, traces);
    const ylog = st.y_scale === "log";

    // x range
    let xmin = Infinity, xmax = -Infinity;
    for (const R of traces) { const t = R.dataset.time; xmin = Math.min(xmin, t[0]); xmax = Math.max(xmax, t[t.length - 1]); }
    if (view.x && view.x[1] > view.x[0]) { xmin = view.x[0]; xmax = view.x[1]; }

    // panels
    const stacked = view.mode === "stacked" && traces.length > 1;
    const groups = stacked ? traces.map(function (R) { return [R]; }) : [traces];
    const pad = fs * 0.6;
    const tickLen = fs * 0.4;
    const capH = fonts.vmetrics(face).capHeight * fs;

    // y ranges per panel (data first; ticks need plot height)
    function rangeFor(group) {
      let lo = Infinity, hi = -Infinity;
      for (const R of group) {
        const t = R.dataset.time, y = R.dataset.intensity, tf = T[R.id];
        const i0 = Math.max(0, core.searchsorted(t, xmin) - 1), i1 = Math.min(t.length - 1, core.searchsorted(t, xmax));
        for (let i = i0; i <= i1; i++) {
          const v = y[i] * tf.scale + tf.offset;
          if (ylog && !(v > 0)) continue;
          if (v < lo) lo = v;
          if (v > hi) hi = v;
        }
      }
      if (!isFinite(lo)) { lo = ylog ? 1e-3 : 0; hi = ylog ? 1 : 1; }
      return [lo, hi];
    }
    const dataRanges = groups.map(rangeFor);

    // legend size
    const legendItems = (!stacked && st.legend !== "none" && traces.length > 0) ? traces.map(function (R) { return R.label; }) : [];
    const legSwatch = fs * 1.8;
    const legRowH = fs * 1.25;
    let legW = 0;
    for (const l of legendItems) legW = Math.max(legW, fonts.measure(l, fs, face));
    legW = legendItems.length ? legW + legSwatch + fs * 0.5 + fs * 0.8 : 0;
    const legH = legendItems.length ? legendItems.length * legRowH + fs * 0.5 : 0;
    const legOutside = st.legend === "right";

    // margins
    const yTitleW = yTitle ? fs * 1.25 : 0;
    const left0 = pad + yTitleW + tickLen + fs * 0.35;
    const bottom = pad + (xTitle ? fs * 1.35 : 0) + capH + tickLen + fs * 0.45;
    // optional MW axis along the top (calibrated range only, one-to-one fits)
    const calFit = results.calibration && results.calibration.fit;
    const mwAxis = !!(doc.calibration && doc.calibration.enabled && doc.calibration.mw_axis && calFit && calFit.monotonic);
    const mwBand = mwAxis ? fs * 1.35 + capH + tickLen + fs * 0.3 : 0;
    const top = pad + (stacked ? 0 : fs * 0.2) + mwBand;
    let right = pad + fs * 0.8 + (legOutside && legW ? legW + fs * 0.6 : 0);
    // y tick label width (estimate with a provisional plot height)
    const gap = stacked ? fs * 0.9 : 0;
    const provH = (H - top - bottom - gap * (groups.length - 1)) / groups.length;
    let tickW = 0;
    const yTickSets = dataRanges.map(function (r) {
      const yr = finalYRange(r, provH);
      const tk = ylog ? { ticks: logTicks(yr[0], yr[1]), decimals: 0 } : linearTicks(yr[0], yr[1], Math.max(2, Math.floor(provH / (fs * 2.6))), Number(st.ticks_y) || null);
      for (const v of tk.ticks) tickW = Math.max(tickW, fonts.measure(tickText(v, tk.decimals, ylog), fs, face));
      return tk;
    });
    const left = left0 + tickW;
    const PW = Math.max(20, W - left - right);
    const PH = Math.max(20, (H - top - bottom - gap * (groups.length - 1)) / groups.length);

    function finalYRange(r, ph) {
      if (view.y && view.y[1] > view.y[0] && !stacked) return [view.y[0], view.y[1]];
      let lo = r[0], hi = r[1];
      if (ylog) { lo = Math.max(lo, hi * 1e-5); return [lo / 1.3, hi * Math.pow(10, 0.12 * Math.log10(hi / lo + 10))]; }
      const span = (hi - lo) || Math.abs(hi) || 1;
      const labelPt = doc.labels.show ? lfs * 2.4 + 6 : fs * 0.6;
      const frac = Math.min(0.45, labelPt / Math.max(ph, 40));
      return [lo - span * 0.03, hi + (span * 1.03) * frac / (1 - frac)];
    }

    const xr = [xmin, xmax];
    const xToPt = function (x) { return left + (x - xr[0]) / (xr[1] - xr[0]) * PW; };
    const xTicks = linearTicks(xr[0], xr[1], Math.max(2, Math.floor(PW / (fonts.measure("00.0", fs, face) + fs * 2.2))), Number(st.ticks_x) || null);

    const placedBoxes = [];
    groups.forEach(function (group, gi) {
      const py = top + gi * (PH + gap);
      const yr = finalYRange(dataRanges[gi], PH);
      const lo = ylog ? Math.log10(yr[0]) : yr[0], hi = ylog ? Math.log10(yr[1]) : yr[1];
      const yToPt = function (v) {
        if (ylog) v = v > 0 ? Math.log10(v) : lo - (hi - lo);
        return py + PH - (v - lo) / (hi - lo) * PH;
      };
      const ptToY = function (p) { const v = lo + (py + PH - p) / PH * (hi - lo); return ylog ? Math.pow(10, v) : v; };
      const panel = { index: gi, x: left, y: py, w: PW, h: PH, traceIds: group.map(function (R) { return R.id; }), xr: xr.slice(), yr: yr.slice(), ylog: ylog, xToPt: xToPt, yToPt: yToPt, ptToX: function (p) { return xr[0] + (p - left) / PW * (xr[1] - xr[0]); }, ptToY: ptToY, transforms: T };
      layout.panels.push(panel);
      const clip = { x: left, y: py, w: PW, h: PH };

      // grid
      const yt = yTickSets[gi];
      const yTk = ylog ? { ticks: logTicks(yr[0], yr[1]), decimals: 0 } : linearTicks(yr[0], yr[1], Math.max(2, Math.floor(PH / (fs * 2.6))), Number(st.ticks_y) || null);
      void yt;
      if (st.grid) {
        const gpts = [];
        for (const v of xTicks.ticks) { const X = xToPt(v); gpts.push({ type: "path", pts: [X, py, X, py + PH], stroke: "#d9d9d9", strokeWidth: aw * 0.5 }); }
        for (const v of yTk.ticks) { const Y = yToPt(v); gpts.push({ type: "path", pts: [left, Y, left + PW, Y], stroke: "#d9d9d9", strokeWidth: aw * 0.5 }); }
        items.push({ type: "group", clip: clip, items: gpts, role: "grid" });
      }

      // annotation regions sit behind the data
      const annBack = [], annFront = [];
      for (const an of doc.annotations || []) {
        const target = an.panel ? panel.traceIds.indexOf(an.panel) >= 0 : gi === 0;
        if (!target) continue;
        drawAnnotation(an, panel, an.type === "region" ? annBack : annFront);
      }
      if (annBack.length) items.push({ type: "group", clip: null, items: annBack, role: "annotations-back" });

      // integration regions, traces, handles
      const dataItems = [];
      const cols = Math.max(50, Math.round(PW * pxPerPt));
      const toCol = function (x) { return Math.floor((x - xr[0]) / (xr[1] - xr[0]) * cols); };
      group.forEach(function (R) {
        const t = R.dataset.time, y = R.dataset.intensity, tf = T[R.id];
        const Y = function (i) { return yToPt(y[i] * tf.scale + tf.offset); };
        const i0 = Math.max(0, core.searchsorted(t, xr[0]) - 1), i1 = Math.min(t.length - 1, core.searchsorted(t, xr[1]));
        if (view.show_regions !== false) {
          R.peaks.forEach(function (pk, pi) {
            if (pk.end < i0 || pk.start > i1) return;
            const s = Math.max(pk.start, i0), e = Math.min(pk.end, i1);
            const idx = decim ? decimate(t, y, s, e, toCol, cols) : rangeIdx(s, e);
            const pts = [];
            for (const i of idx) pts.push(r3(xToPt(t[i])), r3(Y(i)));
            const base = pk.baselineY;
            const bval = function (i) { return base ? base[i - pk.start] : 0; };
            for (let k = idx.length - 1; k >= 0; k--) { const i = idx[k]; pts.push(r3(xToPt(t[i])), r3(yToPt(bval(i) * tf.scale + tf.offset))); }
            const sel = opts.selection && opts.selection.peakId === pk.id && opts.selection.traceId === R.id;
            dataItems.push({ type: "path", pts: pts, closed: true, fill: R.color, fillOpacity: pi % 2 === 0 ? 0.25 : 0.12, stroke: sel && display ? R.color : null, strokeWidth: sel ? 0.8 : 0, role: "region", ref: R.id + "|" + pk.id });
            layout.regions.push({ traceId: R.id, peakId: pk.id, x1: xToPt(t[pk.start]), x2: xToPt(t[pk.end]), panel: gi });
            if (base) dataItems.push({ type: "path", pts: [r3(xToPt(t[pk.start])), r3(yToPt(base[0] * tf.scale + tf.offset)), r3(xToPt(t[pk.end])), r3(yToPt(base[base.length - 1] * tf.scale + tf.offset))].concat([]), stroke: R.color, strokeWidth: lw * 0.6, dash: [lw * 2, lw * 1.5] });
            if (view.show_bounds && !display) {
              for (const bi of [pk.start, pk.end]) dataItems.push({ type: "path", pts: [r3(xToPt(t[bi])), r3(yToPt(bval(bi) * tf.scale + tf.offset)), r3(xToPt(t[bi])), r3(Y(bi))], stroke: R.color, strokeWidth: lw * 0.6 });
            }
          });
        }
        const idx = decim ? decimate(t, y, i0, i1, toCol, cols) : rangeIdx(i0, i1);
        const pts = new Array(idx.length * 2);
        for (let k = 0; k < idx.length; k++) { pts[2 * k] = r3(xToPt(t[idx[k]])); pts[2 * k + 1] = r3(Y(idx[k])); }
        dataItems.push({ type: "path", pts: pts, stroke: R.color, strokeWidth: lw, join: "round", role: "trace", ref: R.id });
      });
      items.push({ type: "group", clip: clip, items: dataItems, role: "data" });

      if (display) {
        const hItems = [];
        group.forEach(function (R) {
          const t = R.dataset.time, y = R.dataset.intensity, tf = T[R.id];
          for (const pk of R.peaks) {
            const sel = opts.selection && opts.selection.peakId === pk.id && opts.selection.traceId === R.id;
            for (const side of ["start", "end"]) {
              const i = pk[side];
              const X = xToPt(t[i]);
              const yTop = yToPt(y[i] * tf.scale + tf.offset);
              const yBot = yToPt((pk.baselineY ? pk.baselineY[i - pk.start] : 0) * tf.scale + tf.offset);
              const gh = Math.max(6, fs);
              hItems.push({ type: "path", pts: [X, Math.min(yTop, yBot), X, Math.max(yTop, yBot)], stroke: R.color, strokeWidth: sel ? 1.2 : 0.6, dash: sel ? null : [1.5, 1.5] });
              hItems.push({ type: "rect", x: X - (sel ? 2.2 : 1.6), y: yTop - gh / 2, w: sel ? 4.4 : 3.2, h: gh, fill: sel ? R.color : "#ffffff", stroke: R.color, strokeWidth: 0.8, role: "handle" });
              layout.handles.push({ traceId: R.id, peakId: pk.id, side: side, x: X, y: yTop, panel: gi });
            }
          }
        });
        items.push({ type: "group", clip: clip, items: hItems, role: "handles" });
      }

      // axes
      const axis = [];
      axis.push({ type: "path", pts: [left, py, left, py + PH], stroke: INK, strokeWidth: aw, cap: "square" });
      if (gi === groups.length - 1 || stacked) axis.push({ type: "path", pts: [left, py + PH, left + PW, py + PH], stroke: INK, strokeWidth: aw, cap: "square" });
      if (st.box) {
        axis.push({ type: "path", pts: [left, py, left + PW, py, left + PW, py + PH], stroke: INK, strokeWidth: aw });
      }
      for (const v of yTk.ticks) {
        const Y = yToPt(v);
        if (Y < py - 0.01 || Y > py + PH + 0.01) continue;
        axis.push({ type: "path", pts: [left - tickLen, r3(Y), left, r3(Y)], stroke: INK, strokeWidth: aw });
        axis.push(textItem(left - tickLen - fs * 0.3, Y + capH / 2, tickText(v, yTk.decimals, ylog), fs, face, { anchor: "end" }));
      }
      if (gi === 0 && mwAxis) {
        if (!st.box) axis.push({ type: "path", pts: [left, py, left + PW, py], stroke: INK, strokeWidth: aw, cap: "square" });
        const ticks = mwTicks(calFit, xr);
        for (const tk of ticks) {
          const X = xToPt(tk.t);
          axis.push({ type: "path", pts: [r3(X), py, r3(X), py - tickLen * (tk.major ? 1 : 0.55)], stroke: INK, strokeWidth: aw });
        }
        // labels: decades first, then 5s, then 2s, each only where it fits
        const boxes = [];
        const isDecade = function (mw) { return Math.abs(Math.log10(mw) - Math.round(Math.log10(mw))) < 1e-9; };
        const order = ticks.filter(function (tk) { return tk.major; }).sort(function (a, b) {
          const ra = isDecade(a.mw) ? 0 : String(a.mw)[0] === "5" ? 1 : 2, rb = isDecade(b.mw) ? 0 : String(b.mw)[0] === "5" ? 1 : 2;
          return ra - rb || a.t - b.t;
        });
        for (const tk of order) {
          const X = xToPt(tk.t), txt = mwText(tk.mw), w2 = fonts.measure(txt, fs, face) / 2;
          if (X - w2 < 0 || X + w2 > W) continue;
          if (boxes.some(function (b) { return X - w2 < b[1] + fs * 0.5 && X + w2 > b[0] - fs * 0.5; })) continue;
          boxes.push([X - w2, X + w2]);
          axis.push(textItem(X, py - tickLen - fs * 0.3, txt, fs, face, { anchor: "middle" }));
        }
        axis.push(textItem(left + PW / 2, pad + capH, "MW (kDa)", fs, face, { anchor: "middle" }));
        placedBoxes.push({ x: 0, y: 0, w: W, h: py - 0.5 });
      }
      if (gi === groups.length - 1) {
        for (const v of xTicks.ticks) {
          const X = xToPt(v);
          axis.push({ type: "path", pts: [r3(X), py + PH, r3(X), py + PH + tickLen], stroke: INK, strokeWidth: aw });
          axis.push(textItem(X, py + PH + tickLen + fs * 0.3 + capH, tickText(v, xTicks.decimals, false), fs, face, { anchor: "middle" }));
        }
      } else if (stacked) {
        for (const v of xTicks.ticks) { const X = xToPt(v); axis.push({ type: "path", pts: [r3(X), py + PH, r3(X), py + PH + tickLen * 0.7], stroke: INK, strokeWidth: aw }); }
      }
      if (stacked) {
        const R = group[0];
        axis.push(textItem(left + fs * 0.5, py + capH + fs * 0.3, R.label, fs, face, { weight: "bold", fill: R.color === "#fde725" ? INK : R.color }));
        placedBoxes.push({ x: left + fs * 0.5, y: py + fs * 0.3, w: fonts.measure(R.label, fs, face, "bold"), h: capH });
      }
      items.push({ type: "group", clip: null, items: axis, role: "axes" });

      // legend (overlay)
      if (gi === 0 && legendItems.length) {
        const lx = legOutside ? left + PW + fs * 0.6 : (st.legend === "top-left" ? left + fs * 0.8 : left + PW - legW - fs * 0.2);
        const ly = py + fs * 0.4;
        const L = [];
        traces.forEach(function (R, k) {
          const yy = ly + fs * 0.25 + k * legRowH + legRowH / 2;
          L.push({ type: "path", pts: [lx + fs * 0.3, yy, lx + fs * 0.3 + legSwatch, yy], stroke: R.color, strokeWidth: Math.max(lw, 1.2) });
          L.push(textItem(lx + fs * 0.3 + legSwatch + fs * 0.5, yy + capH / 2, R.label, fs, face));
        });
        layout.legend = { x: lx, y: ly, w: legW, h: legH };
        placedBoxes.push(layout.legend);
        items.push({ type: "group", clip: null, items: L, role: "legend" });
      }

      // peak labels with collision avoidance (auto) or user offsets
      if (doc.labels.show) {
        const lab = [];     // leader lines (drawn first)
        const labTop = [];  // halos and label text (drawn over every leader)
        const all = [];
        group.forEach(function (R) {
          const t = R.dataset.time, y = R.dataset.intensity, tf = T[R.id];
          for (const pk of R.peaks) {
            if (t[pk.apex] < xr[0] || t[pk.apex] > xr[1]) continue;
            const lines = String(pk.labelText).split("\n").filter(function (l) { return l.trim() !== ""; });
            if (!lines.length) continue;
            const ax = xToPt(t[pk.apex]), ay = yToPt(y[pk.apex] * tf.scale + tf.offset);
            all.push({ R: R, pk: pk, lines: lines, ax: ax, ay: ay, box: textBox(lines, lfs, face) });
          }
        });
        // tallest apex first: it gets the spot right above itself, and smaller
        // peaks underneath (often in another trace) move aside
        all.sort(function (a, b) { return a.ay - b.ay || a.ax - b.ax; });
        // Upper envelope of every curve in this panel (min y in pt per 0.5 pt
        // column) so auto-placed labels sit above all data, not just their own.
        const EC = 0.5, ncol = Math.ceil(PW / EC) + 1;
        const env = new Float64Array(ncol).fill(Infinity);
        group.forEach(function (R) {
          const t = R.dataset.time, y = R.dataset.intensity, tf = T[R.id];
          const i0 = Math.max(0, core.searchsorted(t, xr[0]) - 1), i1 = Math.min(t.length - 1, core.searchsorted(t, xr[1]));
          let pc = -1, pyv = 0;
          for (let i = i0; i <= i1; i++) {
            const c = Math.floor((xToPt(t[i]) - left) / EC), yv = yToPt(y[i] * tf.scale + tf.offset);
            const a = pc < 0 ? c : Math.min(pc, c), b = Math.max(pc, c);
            for (let k = Math.max(0, a); k <= Math.min(ncol - 1, b); k++) if (Math.min(yv, pc < 0 ? yv : pyv) < env[k]) env[k] = Math.min(yv, pc < 0 ? yv : pyv);
            pc = c; pyv = yv;
          }
        });
        const curveTop = function (x0, x1) {
          let m = Infinity;
          for (let k = Math.max(0, Math.floor((x0 - left) / EC)); k <= Math.min(ncol - 1, Math.ceil((x1 - left) / EC)); k++) if (env[k] < m) m = env[k];
          return m;
        };
        const leaderFor = function (L, box) {
          const moved = Math.hypot(box.x - (L.ax - L.box.w / 2), box.y - (L.ay - 3 - L.box.h)) > 4;
          return doc.labels.leader === "always" || (doc.labels.leader !== "never" && moved);
        };
        // Auto placement. Candidates: horizontal shifts (and positions beside
        // the apex) at heights above the curves, always inside the plot. Each
        // is scored: distance moved, plus penalties for overlapping a label
        // (very high), a leader through a label or a label on a leader
        // (high), a leader crossing a leader or a curve or grazing another
        // apex, and covering another peak's apex.
        const hard = placedBoxes.map(function (b) { return Object.assign({ hard: true }, b); });
        const xLo = left + 1, yMin = py + 1;
        const defBox = function (L) { return { x: L.ax - L.box.w / 2, y: L.ay - 3 - L.box.h }; };
        // others: [{ L, box, sg }] already placed; avoid: apices not to cover
        // cap: stop adding once the score reaches it (the candidate is beaten)
        const scoreAt = function (L, cx0, cy0, others, avoid, cap) {
          if (cap === undefined) cap = Infinity;
          const bw = L.box.w, bh = L.box.h, d = defBox(L);
          const box = { x: cx0, y: cy0, w: bw, h: bh };
          const sg = leaderSeg(box, L.ax, L.ay);
          const moved = Math.hypot(cx0 - d.x, cy0 - d.y) > 4;
          let score = Math.abs(cy0 - d.y) + 1.6 * Math.abs(cx0 - d.x);
          if (score >= cap) return score;
          for (const p of hard) if (overlaps(box, p, 1)) score += 1e6;
          if (score >= cap) return score;
          for (const o of others) {
            if (overlaps(box, o.box, 1)) score += 2000;
            if (o.sg) { if (segHitsBox(o.sg, box, 0.6)) score += 400; if (moved && segCross(sg, o.sg)) score += 120; }
            if (moved && segHitsBox(sg, o.box, 0.4)) score += 400;
          }
          if (score >= cap) return score;
          if (moved) for (const p of hard) if (segHitsBox(sg, p, 0.4)) score += 400;
          for (const o of avoid) {
            // above another apex: worst over a taller one, whose own label
            // belongs there
            if (o.ax > cx0 - 0.5 && o.ax < cx0 + bw + 0.5 && cy0 < o.ay) score += o.ay < L.ay - 1 ? 300 : 50;
            // a leader grazing another apex reads as pointing at it
            if (moved && segHitsBox(sg, { x: o.ax, y: o.ay, w: 0, h: 0 }, 2.5)) score += 150;
          }
          if (moved && score < cap) {
            for (let k = 1; k < 20; k++) {
              const f = k / 20, qx = sg[0] + (sg[2] - sg[0]) * f, qy = sg[1] + (sg[3] - sg[1]) * f;
              if (Math.hypot(qx - L.ax, qy - L.ay) < 3) break;
              if (qy > curveTop(qx - 0.25, qx + 0.25) + 0.5) { score += 120; break; }
            }
          }
          return score;
        };
        const bestSpot = function (L, others, avoid) {
          const bw = L.box.w, bh = L.box.h, d = defBox(L);
          const xHi = Math.max(xLo, left + PW - bw - 1), yMax = Math.max(yMin, py + PH - bh - 1);
          let best = null;
          const boxes = hard.concat(others.map(function (o) { return o.box; }));
          const consider = function (cx0, cy0) {
            cy0 = Math.min(Math.max(cy0, yMin), yMax);
            const sc = scoreAt(L, cx0, cy0, others, avoid, best ? best.s : Infinity);
            if (!best || sc < best.s) best = { s: sc, x: cx0, y: cy0 };
          };
          // [dx, lowest allowed box top]: above the apex for the centred and
          // shifted positions; beside it, with growing gaps (a narrow peak's
          // flank falls away quickly), down to just below the apex
          const shifts = [[0, d.y]];
          for (let k = 1; k <= 10; k++) shifts.push([k * 0.35 * bw, d.y], [-k * 0.35 * bw, d.y]);
          for (const gp of [1, 4, 8, 14]) shifts.push([L.ax - gp - bw - d.x, L.ay + bh * 0.5], [L.ax + gp - d.x, L.ay + bh * 0.5]);
          for (const sh of shifts) {
            const cx0 = Math.min(Math.max(d.x + sh[0], xLo), xHi);
            if (L.ax < cx0 - bw * 0.6 || L.ax > cx0 + bw * 1.6) continue;
            // every height from just above the curves (or the apex) up to the
            // top of the plot, plus heights flush above and below each box
            const yLim = Math.min(sh[1], curveTop(cx0, cx0 + bw) - 2 - bh);
            if (yLim < yMin) { consider(cx0, yMin); continue; }
            const step = Math.max(bh * 0.5, (yLim - yMin) / 40);
            for (let cy0 = yLim; cy0 >= yMin - 1e-9; cy0 -= step) consider(cx0, cy0);
            consider(cx0, yMin);
            for (const p of boxes) {
              if (p.x > cx0 + bw + 1 || p.x + p.w < cx0 - 1) continue;
              for (const cy0 of [p.y + p.h + 1.5, p.y - bh - 1.5]) if (cy0 >= yMin && cy0 <= yLim) consider(cx0, cy0);
            }
          }
          return best;
        };
        const entry = function (L, box, user) { return { L: L, box: box, user: user, sg: leaderFor(L, box) ? leaderSeg(box, L.ax, L.ay) : null }; };
        const userBox = function (L) {
          const off = L.pk.record && L.pk.record.label_offset;
          return off ? { x: L.ax + off[0] - L.box.w / 2, y: L.ay + off[1] - L.box.h, w: L.box.w, h: L.box.h } : null;
        };
        // greedy in the given order, then passes that re-place each label
        // with all the others fixed; returns the entries and their total score
        const layoutFor = function (order) {
          const done = [];
          order.forEach(function (L, li) {
            const ub = userBox(L);
            if (ub) { done.push(entry(L, ub, true)); return; }
            const b = bestSpot(L, done, order.slice(li + 1));
            done.push(entry(L, { x: b.x, y: b.y, w: L.box.w, h: L.box.h }, false));
          });
          const rest = function (i) { return done.filter(function (_, j) { return j !== i; }); };
          const restL = function (i) { return rest(i).map(function (o) { return o.L; }); };
          for (let pass = 0; pass < (order.length > 12 ? 1 : 3); pass++) {
            let changed = false;
            for (let i = 0; i < done.length; i++) {
              if (done[i].user) continue;
              const L = done[i].L, cur = scoreAt(L, done[i].box.x, done[i].box.y, rest(i), restL(i));
              const b = bestSpot(L, rest(i), restL(i));
              if (b.s < cur - 0.5) { done[i] = entry(L, { x: b.x, y: b.y, w: L.box.w, h: L.box.h }, false); changed = true; }
            }
            if (!changed) break;
          }
          let cost = 0;
          done.forEach(function (o, i) { if (!o.user) cost += scoreAt(o.L, o.box.x, o.box.y, rest(i), restL(i)); });
          return { cost: cost, pos: new Map(done.map(function (o) { return [o.L, o]; })) };
        };
        // greedy order matters in crowded figures: keep the cheapest of
        // tallest-first, left-to-right and right-to-left
        let lay = null;
        const byX = all.slice().sort(function (a, b) { return a.ax - b.ax || a.ay - b.ay; });
        const orders = all.length < 2 || all.length > 12 ? [all] : [all, byX, byX.slice().reverse()];
        for (const order of orders) {
          const r = layoutFor(order);
          if (!lay || r.cost < lay.cost - 1e-9) lay = r;
        }
        for (const L of all) {
          const box = lay.pos.get(L).box, user = lay.pos.get(L).user;
          const bx = box.x, by = box.y, bw = box.w, bh = box.h;
          const leader = leaderFor(L, box);
          const multi = traces.length > 1 && !stacked;
          const fill = multi ? (L.R.color === "#fde725" ? "#8a7d00" : L.R.color) : INK;
          if (leader) {
            const sg = leaderSeg(box, L.ax, L.ay);
            const sel = opts.selection && opts.selection.peakId === L.pk.id;
            lab.push({ type: "path", pts: sg.map(r3), stroke: sel && display ? "#c2410c" : "#7a7a7a", strokeWidth: 0.5 });
          }
          // halo in the figure background so no line ever runs over label text
          if (scene.background) labTop.push({ type: "rect", x: r3(bx - 0.8), y: r3(by - 0.6), w: r3(bw + 1.6), h: r3(bh + 1.2), fill: scene.background, fillOpacity: 0.85 });
          L.lines.forEach(function (line, k) {
            labTop.push(textItem(bx + bw / 2, by + lfs * 0.92 * 0.78 + k * L.box.lh + (lfs * 0.92 - lfs * 0.78) / 2, line, lfs, face, { anchor: "middle", fill: fill }));
          });
          layout.labels.push({ traceId: L.R.id, peakId: L.pk.id, box: box, anchor: [L.ax, L.ay], user: user });
        }
        items.push({ type: "group", clip: null, items: lab.concat(labTop), role: "labels" });
      }
      if (annFront.length) items.push({ type: "group", clip: null, items: annFront, role: "annotations" });
    });

    // axis titles
    const titles = [];
    if (xTitle) titles.push(textItem(left + PW / 2, H - pad - fs * 0.25, xTitle, fs, face, { anchor: "middle" }));
    if (yTitle) {
      const plotTop = top, plotBot = top + groups.length * PH + gap * (groups.length - 1);
      titles.push(textItem(pad + fs * 0.85, (plotTop + plotBot) / 2, yTitle, fs, face, { anchor: "middle", rotate: -90 }));
    }
    items.push({ type: "group", clip: null, items: titles, role: "titles" });
    return scene;

    function rangeIdx(s, e) { const a = new Array(e - s + 1); for (let i = s; i <= e; i++) a[i - s] = i; return a; }

    function drawAnnotation(an, panel, out) {
      const X = function (x) { return panel.xToPt(x); };
      const Yf = function (f) { return panel.y + panel.h * (1 - f); };
      const color = an.color || INK;
      const size = Number(an.size) || fs;
      const swd = Number(an.width) || lw * 0.8;
      let box = null;
      if (an.type === "text") {
        const lines = String(an.text || "").split("\n");
        const b = textBox(lines, size, face, an.bold ? "bold" : "normal");
        const x = X(an.x), y = Yf(an.y);
        lines.forEach(function (l, k) { out.push(textItem(x, y + size * 0.72 + k * b.lh, l, size, face, { fill: color, weight: an.bold ? "bold" : "normal" })); });
        box = { x: x, y: y, w: b.w, h: b.h };
      } else if (an.type === "arrow") {
        const x1 = X(an.x), y1 = Yf(an.y), x2 = X(an.x2), y2 = Yf(an.y2);
        const ang = Math.atan2(y2 - y1, x2 - x1), hl = Math.max(3, swd * 4);
        out.push({ type: "path", pts: [x1, y1, x2 - Math.cos(ang) * hl * 0.6, y2 - Math.sin(ang) * hl * 0.6], stroke: color, strokeWidth: swd });
        out.push({ type: "path", pts: [x2, y2, x2 - hl * Math.cos(ang - 0.4), y2 - hl * Math.sin(ang - 0.4), x2 - hl * Math.cos(ang + 0.4), y2 - hl * Math.sin(ang + 0.4)], closed: true, fill: color });
        if (an.text) out.push(textItem(x1, y1 - size * 0.4, an.text, size, face, { anchor: "middle", fill: color }));
        box = { x: Math.min(x1, x2) - 3, y: Math.min(y1, y2) - 3, w: Math.abs(x2 - x1) + 6, h: Math.abs(y2 - y1) + 6 };
      } else if (an.type === "bracket") {
        const x1 = X(an.x), x2 = X(an.x2), y = Yf(an.y), tk = fs * 0.5;
        out.push({ type: "path", pts: [x1, y + tk, x1, y, x2, y, x2, y + tk], stroke: color, strokeWidth: swd });
        if (an.text) out.push(textItem((x1 + x2) / 2, y - size * 0.35, an.text, size, face, { anchor: "middle", fill: color }));
        box = { x: Math.min(x1, x2), y: y - size * 1.2, w: Math.abs(x2 - x1), h: size * 1.2 + tk };
      } else if (an.type === "vline") {
        const x = X(an.x);
        out.push({ type: "group", clip: { x: panel.x, y: panel.y, w: panel.w, h: panel.h }, items: [{ type: "path", pts: [x, panel.y, x, panel.y + panel.h], stroke: color, strokeWidth: swd, dash: [3, 2] }] });
        if (an.text) out.push(textItem(x + 2, panel.y + size, an.text, size, face, { fill: color }));
        box = { x: x - 3, y: panel.y, w: 6, h: panel.h };
      } else if (an.type === "region") {
        const x1 = X(Math.min(an.x, an.x2)), x2 = X(Math.max(an.x, an.x2));
        out.push({ type: "group", clip: { x: panel.x, y: panel.y, w: panel.w, h: panel.h }, items: [{ type: "rect", x: x1, y: panel.y, w: x2 - x1, h: panel.h, fill: an.color || "#9aa5b1", fillOpacity: an.alpha != null ? an.alpha : 0.18 }] });
        if (an.text) out.push(textItem((x1 + x2) / 2, panel.y + size, an.text, size, face, { anchor: "middle", fill: INK }));
        box = { x: x1, y: panel.y, w: x2 - x1, h: panel.h };
      }
      if (box) layout.annotations.push({ id: an.id, box: box, panel: panel.index });
    }
  }

  function r3(v) { return Math.round(v * 1000) / 1000; }

  return { MM: MM, build: build, decimate: decimate, linearTicks: linearTicks, niceStep: niceStep, tickText: tickText, rgba: rgba };
});
