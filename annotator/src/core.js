/* ==== HPLC.core ==========================================================
 * DOM-free port of chromatography/core.py (the Python oracle).
 * Savitzky-Golay (scipy mode="interp"), scipy.signal.find_peaks (height,
 * prominence, distance), prominence-base bounds with valley splitting,
 * numpy-style trapezoid integration, baselines and technique presets.
 * Any change here must keep annotator/golden/*.json parity tests passing.
 * ======================================================================== */
(function (root, name, deps, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory.apply(null, deps.map(function (d) { return require("./" + d + ".js"); }));
  } else {
    root.HPLC = root.HPLC || {};
    root.HPLC[name] = factory.apply(null, deps.map(function (d) { return root.HPLC[d]; }));
  }
})(typeof globalThis !== "undefined" ? globalThis : this, "core", ["sgtable"], function (SGTABLE) {
  "use strict";

  // ---------------------------------------------------------------- presets
  // Same values as the BaseChromatogram subclasses in core.py.
  const TECHNIQUES = {
    "HPLC": { name: "HPLC", xLabel: "Retention Time (min)", yLabel: "Absorbance (AU)", window: 11, polyorder: 3, minHeightFrac: 0.05 },
    "GC": { name: "GC", xLabel: "Retention Time (min)", yLabel: "Detector Response", window: 7, polyorder: 3, minHeightFrac: 0.05 },
    "SEC/GPC": { name: "SEC/GPC", xLabel: "Elution Volume (mL)", yLabel: "RI Response", window: 15, polyorder: 3, minHeightFrac: 0.05 },
    "IC": { name: "IC", xLabel: "Retention Time (min)", yLabel: "Conductivity (µS/cm)", window: 15, polyorder: 3, minHeightFrac: 0.08 },
  };

  // ------------------------------------------------------- small linear algebra
  // Solve M z = b (M square, small) with partial pivoting. Returns z.
  function solve(M, b) {
    const n = b.length;
    const A = M.map(function (r, i) { return r.slice().concat([b[i]]); });
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
      const tmp = A[c]; A[c] = A[p]; A[p] = tmp;
      for (let r = c + 1; r < n; r++) {
        const f = A[r][c] / A[c][c];
        if (f === 0) continue;
        for (let k = c; k <= n; k++) A[r][k] -= f * A[c][k];
      }
    }
    const z = new Array(n).fill(0);
    for (let r = n - 1; r >= 0; r--) {
      let s = A[r][n];
      for (let k = r + 1; k < n; k++) s -= A[r][k] * z[k];
      z[r] = s / A[r][r];
    }
    return z;
  }

  // Weights w_k (k = 0..window-1) such that the least-squares polynomial of
  // degree `poly` through samples k evaluated at sample position `at` equals
  // sum_k w_k * y_k. Coordinates are centred and scaled for conditioning
  // (the polynomial space is affine-invariant, so the result is unchanged).
  function lsqWeights(window, poly, at) {
    const h = (window - 1) / 2;
    const sc = h > 0 ? h : 1;
    const t = [];
    for (let k = 0; k < window; k++) t.push((k - h) / sc);
    const m = poly + 1;
    const G = [];
    for (let i = 0; i < m; i++) {
      G.push([]);
      for (let j = 0; j < m; j++) {
        let s = 0;
        for (let k = 0; k < window; k++) s += Math.pow(t[k], i + j);
        G[i].push(s);
      }
    }
    const t0 = (at - h) / sc;
    const e = [];
    for (let i = 0; i < m; i++) e.push(Math.pow(t0, i));
    const z = solve(G, e);
    const w = [];
    for (let k = 0; k < window; k++) {
      let s = 0;
      for (let i = 0; i < m; i++) s += z[i] * Math.pow(t[k], i);
      w.push(s);
    }
    return w;
  }

  // Correctly rounded fused multiply-add a*b + c. scipy's compiled
  // correlate1d loop is contracted to FMA on arm64 builds (macOS Apple
  // silicon), so emulating it makes the smoothed interior bit-identical
  // there. Exact product (Dekker), exact sums (Knuth), and the single
  // midpoint case resolved by the sign of the remaining error.
  const SPLIT = 134217729;
  function fma(a, b, c) {
    const p = a * b;
    let t = SPLIT * a;
    const ah = t - (t - a), al = a - ah;
    t = SPLIT * b;
    const bh = t - (t - b), bl = b - bh;
    const e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    const s = p + c;
    let v = s - p;
    const s2 = (p - (s - v)) + (c - v);
    const u = s2 + e;
    v = u - s2;
    const uerr = (s2 - (u - v)) + (e - v);
    const r = s + u;
    v = r - s;
    const rerr = (s - (r - v)) + (u - v);
    if (uerr !== 0 && rerr !== 0 && (uerr > 0) === (rerr > 0)) {
      const cand = r + 2 * rerr;
      if (cand !== r && cand - r === 2 * rerr) return cand;
    }
    return r;
  }

  // Whether savgol's interior accumulates with FMA (true matches scipy on
  // arm64; false matches x86-64 builds). Either way results agree to ~1e-15.
  let useFMA = true;
  function setFMA(on) { useFMA = !!on; }

  const _sgCache = new Map();
  function savgolPlan(window, poly) {
    const key = window + ":" + poly;
    let plan = _sgCache.get(key);
    if (!plan) {
      const half = Math.floor(window / 2);
      // scipy's own coefficients when tabulated (bit-identical interior),
      // else the exact least-squares weights (agree to ~1e-15).
      const tab = SGTABLE && SGTABLE[window + ":" + poly];
      const centre = tab ? tab.slice() : lsqWeights(window, poly, half);
      // ndimage.correlate1d treats weights as symmetric within DBL_EPSILON.
      let symmetric = true;
      for (let i = 1; i <= half; i++) if (Math.abs(centre[half + i] - centre[half - i]) > 2.220446049250313e-16) { symmetric = false; break; }
      const head = [], tail = [];
      for (let i = 0; i < half; i++) head.push(lsqWeights(window, poly, i));
      for (let i = window - half; i < window; i++) tail.push(lsqWeights(window, poly, i));
      plan = { window: window, half: half, centre: centre, head: head, tail: tail, symmetric: symmetric, tabulated: !!tab };
      _sgCache.set(key, plan);
    }
    return plan;
  }

  /** True when core.py's smooth() would actually filter (otherwise it copies). */
  function canSmooth(n, window, poly) {
    return Number.isInteger(window) && Number.isInteger(poly) && window % 2 === 1 &&
      n >= window && poly >= 0 && poly < window;
  }

  /** scipy.signal.savgol_filter(y, window, poly) with mode="interp". */
  function savgol(y, window, poly) {
    const n = y.length;
    const out = new Float64Array(n);
    if (!canSmooth(n, window, poly)) { out.set(y); return out; }
    const P = savgolPlan(window, poly);
    const c = P.centre, half = P.half, w = window;
    // convolve1d(y, c) == correlate1d(y, c[::-1]); replicate NI_Correlate1D's
    // accumulation order for its symmetric and general branches.
    if (P.symmetric) {
      for (let i = half; i < n - half; i++) {
        let s = y[i] * c[half];
        if (useFMA) for (let j = half; j >= 1; j--) s = fma(y[i - j] + y[i + j], c[half + j], s);
        else for (let j = half; j >= 1; j--) s += (y[i - j] + y[i + j]) * c[half + j];
        out[i] = s;
      }
    } else {
      for (let i = half; i < n - half; i++) {
        let s = y[i + half] * c[0];
        if (useFMA) for (let jj = -half; jj < half; jj++) s = fma(y[i + jj], c[w - 1 - (half + jj)], s);
        else for (let jj = -half; jj < half; jj++) s += y[i + jj] * c[w - 1 - (half + jj)];
        out[i] = s;
      }
    }
    for (let i = 0; i < half; i++) {
      const w = P.head[i];
      let s = 0;
      for (let k = 0; k < window; k++) s += w[k] * y[k];
      out[i] = s;
    }
    const off = n - window;
    for (let r = 0; r < half; r++) {
      const w = P.tail[r];
      let s = 0;
      for (let k = 0; k < window; k++) s += w[k] * y[off + k];
      out[n - half + r] = s;
    }
    return out;
  }

  // --------------------------------------------------------------- find_peaks
  // scipy.signal._peak_finding_utils._local_maxima_1d
  function localMaxima(x) {
    const peaks = [];
    const n = x.length;
    let i = 1;
    const iMax = n - 1;
    while (i < iMax) {
      if (x[i - 1] < x[i]) {
        let ahead = i + 1;
        while (ahead < iMax && x[ahead] === x[i]) ahead++;
        if (x[ahead] < x[i]) {
          peaks.push(Math.floor((i + (ahead - 1)) / 2));
          i = ahead;
        }
      }
      i++;
    }
    return peaks;
  }

  // scipy _select_by_peak_distance: keep the highest peaks first.
  function selectByDistance(peaks, priority, distance) {
    const m = peaks.length;
    const d = Math.ceil(distance);
    const keep = new Uint8Array(m).fill(1);
    const order = [];
    for (let i = 0; i < m; i++) order.push(i);
    order.sort(function (a, b) { return priority[a] - priority[b] || a - b; });
    for (let i = m - 1; i >= 0; i--) {
      const j = order[i];
      if (!keep[j]) continue;
      let k = j - 1;
      while (k >= 0 && peaks[j] - peaks[k] < d) { keep[k] = 0; k--; }
      k = j + 1;
      while (k < m && peaks[k] - peaks[j] < d) { keep[k] = 0; k++; }
    }
    return keep;
  }

  // scipy _peak_prominences with wlen=None.
  function prominences(x, peaks) {
    const n = x.length;
    const prom = [], lb = [], rb = [];
    for (let p = 0; p < peaks.length; p++) {
      const peak = peaks[p];
      const xp = x[peak];
      let i = peak, left = peak, leftMin = xp;
      while (i >= 0 && x[i] <= xp) {
        if (x[i] < leftMin) { leftMin = x[i]; left = i; }
        i--;
      }
      i = peak;
      let right = peak, rightMin = xp;
      while (i <= n - 1 && x[i] <= xp) {
        if (x[i] < rightMin) { rightMin = x[i]; right = i; }
        i++;
      }
      prom.push(xp - Math.max(leftMin, rightMin));
      lb.push(left); rb.push(right);
    }
    return { prominences: prom, leftBases: lb, rightBases: rb };
  }

  /**
   * scipy.signal.find_peaks(x, height=, prominence=, distance=) subset.
   * Returns {peaks, leftBases, rightBases, prominences, heights}.
   */
  function findPeaks(x, opts) {
    opts = opts || {};
    let peaks = localMaxima(x);
    if (opts.height != null) peaks = peaks.filter(function (p) { return opts.height <= x[p]; });
    if (opts.distance != null) {
      if (!(opts.distance >= 1)) throw new Error("distance must be >= 1");
      const keep = selectByDistance(peaks, peaks.map(function (p) { return x[p]; }), opts.distance);
      peaks = peaks.filter(function (_, i) { return keep[i]; });
    }
    let pr = prominences(x, peaks);
    if (opts.prominence != null) {
      const sel = [];
      for (let i = 0; i < peaks.length; i++) if (opts.prominence <= pr.prominences[i]) sel.push(i);
      peaks = sel.map(function (i) { return peaks[i]; });
      pr = {
        prominences: sel.map(function (i) { return pr.prominences[i]; }),
        leftBases: sel.map(function (i) { return pr.leftBases[i]; }),
        rightBases: sel.map(function (i) { return pr.rightBases[i]; }),
      };
    }
    return {
      peaks: peaks, leftBases: pr.leftBases, rightBases: pr.rightBases,
      prominences: pr.prominences, heights: peaks.map(function (p) { return x[p]; }),
    };
  }

  function nanmax(y) {
    let m = -Infinity, any = false;
    for (let i = 0; i < y.length; i++) { const v = y[i]; if (v === v) { any = true; if (v > m) m = v; } }
    return any ? m : NaN;
  }

  /**
   * Resolve detection parameters the way core.py / app.py do.
   * params: {smooth, window, polyorder, detectOn, minHeightPct, prominencePct, distance}
   * minHeightPct null -> technique default fraction; prominencePct null -> 1 %.
   */
  function detectionSignal(raw, params, technique) {
    const tech = TECHNIQUES[technique || "HPLC"] || TECHNIQUES.HPLC;
    const window = params.window != null ? params.window : tech.window;
    const poly = params.polyorder != null ? params.polyorder : tech.polyorder;
    const doSmooth = params.smooth !== false;
    const smoothed = doSmooth ? savgol(raw, window, poly) : null;
    const smoothApplied = doSmooth && canSmooth(raw.length, window, poly);
    const y = (params.detectOn === "raw" || !smoothed) ? raw : smoothed;
    return { y: y, smoothed: smoothed, smoothApplied: smoothApplied, window: window, polyorder: poly };
  }

  /**
   * core.py BaseChromatogram.find_peaks + valley splitting.
   * Returns {peaks: [{apex, start, end, time, heightDetect}], signal, thresholds}.
   */
  function detect(time, raw, params, technique) {
    params = params || {};
    const tech = TECHNIQUES[technique || "HPLC"] || TECHNIQUES.HPLC;
    const sig = detectionSignal(raw, params, technique);
    const y = sig.y;
    const n = y.length;
    const res = { peaks: [], signal: sig, thresholds: null };
    if (n < 3) return res;
    const yMax = nanmax(y);
    if (!isFinite(yMax)) return res;
    const height = params.minHeightPct != null ? (params.minHeightPct / 100) * yMax : tech.minHeightFrac * yMax;
    const prom = params.prominencePct != null ? (params.prominencePct / 100) * yMax : 0.01 * yMax;
    const dist = params.distance != null ? params.distance : Math.max(3, Math.floor(n / 100));
    res.thresholds = { height: height, prominence: prom, distance: dist, yMax: yMax };
    const fp = findPeaks(y, { height: height, prominence: prom, distance: dist });
    if (fp.peaks.length === 0) return res;

    const order = fp.peaks.map(function (_, i) { return i; });
    order.sort(function (a, b) { return fp.peaks[a] - fp.peaks[b]; });
    const idx = order.map(function (i) { return fp.peaks[i]; });
    const left = order.map(function (i) { return fp.leftBases[i]; });
    const right = order.map(function (i) { return fp.rightBases[i]; });
    const starts = idx.map(function (_, k) { return Math.max(0, Math.min(left[k], n - 2)); });
    const ends = idx.map(function (_, k) { return Math.max(starts[k] + 1, Math.min(right[k], n - 1)); });
    for (let k = 0; k < idx.length - 1; k++) {
      if (ends[k] >= starts[k + 1]) {
        const a = idx[k], b = idx[k + 1];
        let v = a;
        for (let i = a + 1; i <= b; i++) if (y[i] < y[v]) v = i;
        ends[k] = v;
        starts[k + 1] = v;
      }
    }
    for (let k = 0; k < idx.length; k++) {
      const start = starts[k];
      res.peaks.push({
        apex: idx[k], start: start, end: Math.max(start + 1, ends[k]),
        time: time[idx[k]], heightDetect: y[idx[k]],
      });
    }
    res.peaks.sort(function (a, b) { return a.time - b.time; });
    return res;
  }

  // --------------------------------------------------------------- utilities
  /** numpy.searchsorted(x, v, side="left") on ascending x. */
  function searchsorted(x, v) {
    let lo = 0, hi = x.length;
    while (lo < hi) {
      const mid = (lo + hi) >>> 1;
      if (x[mid] < v) lo = mid + 1; else hi = mid;
    }
    return lo;
  }

  /** Nearest sample index to time v. */
  function nearestIndex(x, v) {
    const i = searchsorted(x, v);
    if (i <= 0) return 0;
    if (i >= x.length) return x.length - 1;
    return (v - x[i - 1] <= x[i] - v) ? i - 1 : i;
  }

  // numpy pairwise summation (PW_BLOCKSIZE 128, 8-way unrolled) so that
  // sums match np.sum bit-for-bit where possible.
  function pairwiseSum(a, lo, n) {
    if (n < 8) {
      let r = -0.0;
      for (let i = 0; i < n; i++) r += a[lo + i];
      return r;
    } else if (n <= 128) {
      const r = [a[lo], a[lo + 1], a[lo + 2], a[lo + 3], a[lo + 4], a[lo + 5], a[lo + 6], a[lo + 7]];
      let i;
      for (i = 8; i < n - (n % 8); i += 8) {
        r[0] += a[lo + i]; r[1] += a[lo + i + 1]; r[2] += a[lo + i + 2]; r[3] += a[lo + i + 3];
        r[4] += a[lo + i + 4]; r[5] += a[lo + i + 5]; r[6] += a[lo + i + 6]; r[7] += a[lo + i + 7];
      }
      let res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
      for (; i < n; i++) res += a[lo + i];
      return res;
    }
    let n2 = Math.floor(n / 2);
    n2 -= n2 % 8;
    return pairwiseSum(a, lo, n2) + pairwiseSum(a, lo + n2, n - n2);
  }

  /** np.interp(x, xp, fp) for one value (xp ascending). */
  function interp(v, xp, fp) {
    const m = xp.length;
    if (m === 0) return NaN;
    if (v <= xp[0]) return fp[0];
    if (v >= xp[m - 1]) return fp[m - 1];
    let j = searchsorted(xp, v);
    if (xp[j] === v) return fp[j];
    j -= 1;
    const slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    return slope * (v - xp[j]) + fp[j];
  }

  const BASELINES = ["none", "drop", "linear", "manual"];

  /**
   * Baseline values for samples s..e (inclusive). Returns null for "none".
   * points: [[t, y], ...] for "manual" (defaults to the bound points).
   */
  function baselineValues(time, raw, s, e, method, points) {
    if (!method || method === "none") return null;
    const len = e - s + 1;
    const b = new Float64Array(len);
    if (method === "drop") {
      const v = Math.min(raw[s], raw[e]);
      b.fill(v);
    } else if (method === "linear" || (method === "manual" && !(points && points.length))) {
      const xs = time[s], xe = time[e], ys = raw[s], ye = raw[e];
      for (let k = 0; k < len; k++) b[k] = ys + (ye - ys) * (time[s + k] - xs) / (xe - xs);
    } else if (method === "manual") {
      const pts = points.slice().sort(function (p, q) { return p[0] - q[0]; });
      const xp = pts.map(function (p) { return p[0]; });
      const fp = pts.map(function (p) { return p[1]; });
      for (let k = 0; k < len; k++) b[k] = interp(time[s + k], xp, fp);
    } else {
      throw new Error("Unknown baseline method: " + method);
    }
    return b;
  }

  /** np.trapezoid(y[s:e+1] - baseline, x[s:e+1]). NaN if any NaN. */
  function trapz(time, raw, s, e, base) {
    const m = e - s;
    if (m < 1) return NaN;
    const terms = new Float64Array(m);
    for (let k = 0; k < m; k++) {
      const i = s + k;
      const y0 = base ? raw[i] - base[k] : raw[i];
      const y1 = base ? raw[i + 1] - base[k + 1] : raw[i + 1];
      const d = time[i + 1] - time[i];
      terms[k] = d * (y1 + y0) / 2.0;
    }
    return pairwiseSum(terms, 0, m);
  }

  /**
   * core.py integrate_peaks(). peaks: [{start, end, baseline?, baselinePoints?}].
   * Mutates area / areaPct and returns the retained peaks (area > 0).
   */
  function integrate(time, raw, peaks) {
    const n = time.length;
    for (const pk of peaks) {
      const s = Math.max(0, Math.min(pk.start, n - 1));
      const e = Math.max(0, Math.min(pk.end, n - 1));
      pk.area = null;
      if (e - s + 1 < 2) continue;
      let bad = false;
      for (let i = s; i <= e; i++) if (time[i] !== time[i] || raw[i] !== raw[i]) { bad = true; break; }
      if (bad) continue;
      const base = baselineValues(time, raw, s, e, pk.baseline, pk.baselinePoints);
      pk.area = trapz(time, raw, s, e, base);
    }
    const kept = peaks.filter(function (p) { return p.area != null && p.area > 0; });
    let total = 0;
    for (const p of kept) total += p.area;
    for (const p of kept) p.areaPct = total > 0 ? (p.area / total) * 100 : null;
    return kept;
  }

  /**
   * core.py set_manual_bounds(): nearest peak to peakTime gets the bound(s)
   * via searchsorted; removed when bounds no longer straddle its apex.
   * Returns {peaks, removed} (new array, peaks mutated in place).
   */
  function setManualBounds(time, peaks, peakTime, leftTime, rightTime) {
    if (!peaks.length) throw new Error("No peaks detected.");
    if (leftTime == null && rightTime == null) throw new Error("left or right bound required");
    let best = peaks[0], bd = Math.abs(peaks[0].time - peakTime);
    for (let i = 1; i < peaks.length; i++) {
      const d = Math.abs(peaks[i].time - peakTime);
      if (d < bd) { bd = d; best = peaks[i]; }
    }
    const n = time.length;
    if (leftTime != null) best.start = Math.max(0, Math.min(searchsorted(time, leftTime), n - 1));
    if (rightTime != null) best.end = Math.max(0, Math.min(searchsorted(time, rightTime), n - 1));
    if (best.start >= best.apex || best.end <= best.apex) {
      return { peaks: peaks.filter(function (p) { return p !== best; }), removed: best };
    }
    return { peaks: peaks, removed: null };
  }

  /** Hill-climb on y from index i to the nearest local maximum. */
  function climb(y, i) {
    const n = y.length;
    for (;;) {
      if (i > 0 && y[i - 1] > y[i]) i--;
      else if (i < n - 1 && y[i + 1] > y[i]) i++;
      else return i;
    }
  }

  /** Walk down from apex until the signal rises again (valleys either side). */
  function valleys(y, apex) {
    const n = y.length;
    let l = apex, r = apex;
    while (l > 0 && y[l - 1] <= y[l]) l--;
    while (r < n - 1 && y[r + 1] <= y[r]) r++;
    if (l === apex) l = Math.max(0, apex - 1);
    if (r === apex) r = Math.min(n - 1, apex + 1);
    return [l, r];
  }

  // ------------------------------------------------------------ MW calibration
  /**
   * Port of core.py fit_mw_calibration: least-squares polynomial fit of
   * log10(MW / kDa) against retention time. Solved by Householder QR in a
   * centred, scaled variable u = (t - c) / s (well conditioned for cubics);
   * predictions are evaluated in that form. Throws Error on invalid input
   * with the same rules as core.py.
   */
  function fitCalibration(times, mwKda, degree) {
    degree = degree == null ? 1 : degree;
    if ([1, 2, 3].indexOf(degree) < 0) throw new Error("degree must be 1, 2 or 3");
    const n = times.length;
    if (mwKda.length !== n) throw new Error("times and mw_kda must be 1-D and the same length");
    for (let i = 0; i < n; i++) if (!isFinite(times[i]) || !isFinite(mwKda[i]) || !(mwKda[i] > 0)) throw new Error("times must be finite and MWs positive");
    const distinct = new Set(Array.from(times)).size;
    if (distinct < degree + 1) throw new Error("a degree-" + degree + " fit needs at least " + (degree + 1) + " standards at distinct times");
    const t = Array.from(times, Number), y = Array.from(mwKda, function (m) { return Math.log10(m); });
    let c = 0; for (const v of t) c += v; c /= n;
    let sc = 0; for (const v of t) sc = Math.max(sc, Math.abs(v - c)); if (!(sc > 0)) sc = 1;
    const m = degree + 1;
    // A (n x m) column-major copy, b (n)
    const A = []; for (let j = 0; j < m; j++) A.push(t.map(function (v) { return Math.pow((v - c) / sc, j); }));
    const b = y.slice();
    for (let k = 0; k < m; k++) {
      let nrm = 0; for (let i = k; i < n; i++) nrm = Math.hypot(nrm, A[k][i]);
      if (nrm === 0) continue;
      const alpha = A[k][k] > 0 ? -nrm : nrm;
      const v = new Array(n).fill(0);
      for (let i = k; i < n; i++) v[i] = A[k][i];
      v[k] -= alpha;
      let vv = 0; for (let i = k; i < n; i++) vv += v[i] * v[i];
      if (vv === 0) continue;
      for (let j = k; j < m; j++) {
        let d = 0; for (let i = k; i < n; i++) d += v[i] * A[j][i];
        const f = 2 * d / vv; for (let i = k; i < n; i++) A[j][i] -= f * v[i];
      }
      let d = 0; for (let i = k; i < n; i++) d += v[i] * b[i];
      const f = 2 * d / vv; for (let i = k; i < n; i++) b[i] -= f * v[i];
    }
    const beta = new Array(m).fill(0);
    for (let k = m - 1; k >= 0; k--) {
      let sum = b[k]; for (let j = k + 1; j < m; j++) sum -= A[j][k] * beta[j];
      beta[k] = sum / A[k][k];
    }
    const logMW = function (tt) { const u = (tt - c) / sc; let r = 0; for (let k = m - 1; k >= 0; k--) r = r * u + beta[k]; return r; };
    // raw coefficients (np.polyfit order) for reporting
    const raw = new Array(m).fill(0); // raw[j] = coefficient of t^j
    for (let k = 0; k < m; k++) {
      for (let j = 0; j <= k; j++) raw[j] += beta[k] * binom(k, j) * Math.pow(-c, k - j) / Math.pow(sc, k);
    }
    const coefficients = raw.slice().reverse();
    let ym = 0; for (const v of y) ym += v; ym /= n;
    let ssr = 0, sst = 0;
    const resid = [];
    for (let i = 0; i < n; i++) { const f = logMW(t[i]); ssr += (y[i] - f) * (y[i] - f); sst += (y[i] - ym) * (y[i] - ym); resid.push((Math.pow(10, f) / mwKda[i] - 1) * 100); }
    const tMin = Math.min.apply(null, t), tMax = Math.max.apply(null, t);
    // derivative dlogMW/dt in u: (1/s) * sum k beta_k u^(k-1)
    const dlog = function (tt) { const u = (tt - c) / sc; let r = 0; for (let k = m - 1; k >= 1; k--) r = r * u + k * beta[k]; return r / sc; };
    const pts = [tMin, tMax];
    if (degree === 2 && beta[2] !== 0) { const r = c + sc * (-beta[1] / (2 * beta[2])); if (r > tMin && r < tMax) pts.push(r); }
    if (degree === 3) {
      const qa = 3 * beta[3], qb = 2 * beta[2], qc = beta[1];
      if (qa === 0) { if (qb !== 0) { const r = c + sc * (-qc / qb); if (r > tMin && r < tMax) pts.push(r); } }
      else {
        const disc = qb * qb - 4 * qa * qc;
        if (disc >= 0) for (const sg of [-1, 1]) { const r = c + sc * ((-qb + sg * Math.sqrt(disc)) / (2 * qa)); if (r > tMin && r < tMax) pts.push(r); }
      }
    }
    pts.sort(function (a, b2) { return a - b2; });
    let monotonic = dlog(tMin) < 0 && dlog(tMax) < 0;
    for (let i = 0; i + 1 < pts.length && monotonic; i++) if (!(dlog((pts[i] + pts[i + 1]) / 2) < 0)) monotonic = false;
    const cal = {
      degree: degree, coefficients: coefficients, center: c, scale: sc, beta: beta,
      times: t, mwKda: Array.from(mwKda, Number), n: n, dof: n - m,
      r2: sst > 0 ? 1 - ssr / sst : NaN, residualPct: resid, tMin: tMin, tMax: tMax, monotonic: monotonic,
      logMW: logMW,
      mw: function (tt) { return Math.pow(10, logMW(tt)); },
      extrapolated: function (tt) { return tt < tMin || tt > tMax; },
    };
    /** Retention time for a MW inside the calibrated range (monotonic fits only), else null. */
    cal.timeFor = function (mw) {
      if (!monotonic) return null;
      const L = Math.log10(mw);
      let lo = tMin, hi = tMax;
      if (L > logMW(lo) || L < logMW(hi)) return null;
      for (let i = 0; i < 100; i++) { const mid = (lo + hi) / 2; if (logMW(mid) > L) lo = mid; else hi = mid; }
      return (lo + hi) / 2;
    };
    return cal;
  }
  function binom(n, k) { let r = 1; for (let i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }

  return {
    VERSION: "1.0.0",
    fitCalibration: fitCalibration,
    TECHNIQUES: TECHNIQUES,
    BASELINES: BASELINES,
    savgol: savgol,
    savgolPlan: savgolPlan,
    fma: fma,
    setFMA: setFMA,
    canSmooth: canSmooth,
    lsqWeights: lsqWeights,
    findPeaks: findPeaks,
    localMaxima: localMaxima,
    prominences: prominences,
    detect: detect,
    detectionSignal: detectionSignal,
    nanmax: nanmax,
    searchsorted: searchsorted,
    nearestIndex: nearestIndex,
    pairwiseSum: pairwiseSum,
    interp: interp,
    baselineValues: baselineValues,
    trapz: trapz,
    integrate: integrate,
    setManualBounds: setManualBounds,
    climb: climb,
    valleys: valleys,
  };
});
