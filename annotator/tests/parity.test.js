// Invariant 1: the JS core reproduces chromatography/core.py + scipy exactly.
// Golden data: annotator/golden/parity.json (python annotator/tools/make_golden.py).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const core = require("../src/core.js");
const io = require("../src/io.js");

const ROOT = path.resolve(__dirname, "..", "..");
const golden = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "golden", "parity.json"), "utf8"));
// Match the oracle platform's accumulation (FMA on arm64 scipy builds).
core.setFMA(golden.savgol_fma !== false);

const fileCache = {};
function loadData(spec) {
  if (spec.file) {
    if (!fileCache[spec.file]) {
      const bytes = fs.readFileSync(path.join(ROOT, golden.files[spec.file]));
      fileCache[spec.file] = io.parseCSV(io.decodeBytes(bytes));
    }
    return fileCache[spec.file];
  }
  const s = golden.synthetic[spec.synthetic];
  return { time: Float64Array.from(s.time), intensity: Float64Array.from(s.intensity) };
}

function relClose(a, b, tol) {
  const scale = Math.max(Math.abs(a), Math.abs(b), 1e-300);
  return Math.abs(a - b) / scale <= tol || Math.abs(a - b) <= 1e-15;
}

function runCase(t, y, c) {
  const params = Object.assign({}, c.params || {});
  if (c.smooth === false) params.smooth = false;
  else if (Array.isArray(c.smooth)) { params.window = c.smooth[0]; params.polyorder = c.smooth[1]; }
  const det = core.detect(t, y, params, c.technique || "HPLC");
  let peaks = det.peaks;
  let removed = 0;
  for (const m of c.manual || []) {
    if (!peaks.length) break;
    const r = core.setManualBounds(t, peaks, m.peak_time, m.left == null ? null : m.left, m.right == null ? null : m.right);
    if (r.removed) removed++;
    peaks = r.peaks;
  }
  if (c.baseline) {
    peaks.forEach(function (pk, i) {
      pk.baseline = c.baseline.method;
      pk.baselinePoints = c.baseline.points ? c.baseline.points[i] || null : null;
    });
  }
  const kept = peaks.length ? core.integrate(t, y, peaks) : [];
  return { removed: removed, peaks: kept };
}

test("CSV parsing matches pandas for the reference files", function () {
  for (const k of Object.keys(golden.files)) {
    const d = loadData({ file: k });
    assert.equal(d.time.length, 4801, k);
    assert.equal(d.sorted, false);
    assert.equal(d.dropped, 0);
  }
});

for (const sg of golden.savgol) {
  const label = (sg.data.file || sg.data.synthetic) + " w=" + sg.window + " p=" + sg.polyorder;
  test("savgol matches scipy (" + label + ")", function () {
    const d = loadData(sg.data);
    const got = core.savgol(d.intensity, sg.window, sg.polyorder);
    assert.equal(got.length, sg.expected.length);
    let worst = 0;
    const scale = Math.max(1, ...sg.expected.map(Math.abs));
    for (let i = 0; i < got.length; i++) worst = Math.max(worst, Math.abs(got[i] - sg.expected[i]) / scale);
    assert.ok(worst <= 1e-9, label + ": max scaled error " + worst);
    // With the technique defaults (7/3, 11/3, 15/3) the interior is bit-identical
    // to scipy, so ties on exactly flat baselines break the same way. Other
    // windows (e.g. 21/4, 31/5) agree to ~1e-16 but not always bit-for-bit.
    const isDefault = ["7:3", "11:3", "15:3"].indexOf(sg.window + ":" + sg.polyorder) >= 0;
    if (isDefault && core.canSmooth(got.length, sg.window, sg.polyorder)) {
      const h = Math.floor(sg.window / 2);
      let diff = 0;
      for (let i = h; i < got.length - h; i++) if (got[i] !== sg.expected[i]) diff++;
      assert.equal(diff, 0, label + ": " + diff + " interior samples not bit-identical");
    }
  });
}

for (const c of golden.cases) {
  test("detect+integrate parity: " + c.id, function () {
    const d = loadData(c.data);
    const exp = c.expected;
    if (exp.error) {
      assert.throws(function () { runCase(d.time, d.intensity, c); });
      return;
    }
    const got = runCase(d.time, d.intensity, c);
    if (c.tie_tolerant) return checkTieTolerant(d, c, got);
    assert.equal(got.peaks.length, exp.peaks.length, "peak count");
    assert.equal(got.removed, exp.removed, "removed count");
    exp.peaks.forEach(function (e, i) {
      const g = got.peaks[i];
      assert.equal(g.apex, e.apex, "apex index #" + i);
      assert.equal(g.start, e.start, "start index #" + i);
      assert.equal(g.end, e.end, "end index #" + i);
      assert.equal(g.time, e.time, "apex time #" + i);
      assert.ok(relClose(g.heightDetect, e.height, 1e-9), "height #" + i + " " + g.heightDetect + " vs " + e.height);
      assert.ok(relClose(g.area, e.area, 1e-9), "area #" + i + " " + g.area + " vs " + e.area);
      assert.ok(relClose(g.areaPct, e.rel_area_pct, 1e-9), "area % #" + i + " " + g.areaPct + " vs " + e.rel_area_pct);
      assert.equal(g.baseline || "none", e.baseline);
    });
  });
}

// Exactly flat tails: scipy's edge samples come from LAPACK polyfit, so samples
// that are equal in exact arithmetic differ by rounding and the prominence base
// is ambiguous. Require the same peaks and apexes, and bounds that are
// equivalent to rounding (same smoothed value within 1e-12 of the maximum).
function checkTieTolerant(d, c, got) {
  const exp = c.expected;
  const sig = core.savgol(d.intensity, 11, 3);
  const ymax = core.nanmax(sig);
  assert.equal(got.peaks.length, exp.peaks.length);
  exp.peaks.forEach(function (e, i) {
    const g = got.peaks[i];
    assert.equal(g.apex, e.apex);
    for (const k of ["start", "end"]) {
      assert.ok(Math.abs(sig[g[k]] - sig[e[k]]) <= 1e-12 * ymax, k + " not a rounding tie: " + g[k] + " vs " + e[k]);
    }
  });
}

test("areas agree with numpy bit-for-bit on the reference files (pairwise sum)", function () {
  let exact = 0, total = 0;
  for (const c of golden.cases.filter(function (c) { return c.data.file && !c.expected.error; })) {
    const d = loadData(c.data);
    const got = runCase(d.time, d.intensity, c);
    got.peaks.forEach(function (g, i) { total++; if (g.area === c.expected.peaks[i].area) exact++; });
  }
  // Not an invariant (1e-9 is), but a regression signal for the summation port.
  assert.ok(exact / total > 0.5, exact + "/" + total + " bit-identical areas");
});

// MW calibration: core.py fit_mw_calibration (numpy.polyfit) vs core.js fitCalibration.
for (const c of golden.calibration || []) {
  test("calibration " + c.id, function () {
    const e = c.expected;
    if (e.error) {
      assert.throws(function () { core.fitCalibration(c.times, c.mw_kda, c.degree); }, function (err) { return err.message === e.error; });
      return;
    }
    const cal = core.fitCalibration(c.times, c.mw_kda, c.degree);
    assert.equal(cal.monotonic, e.monotonic);
    assert.equal(cal.tMin, e.t_min);
    assert.equal(cal.tMax, e.t_max);
    const close = function (a, b, tol, what) { assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)), what + ": " + a + " vs " + b); };
    close(cal.r2, e.r2, 1e-9, "r2");
    e.residual_pct.forEach(function (r, i) { close(cal.residualPct[i], r, 1e-9, "residual " + i); });
    e.grid.forEach(function (tt, i) {
      close(cal.logMW(tt), e.log_mw[i], 1e-10, "logMW(" + tt + ")");
      const mw = cal.mw(tt), ref = Math.pow(10, e.log_mw[i]);
      assert.ok(Math.abs(mw - ref) <= 1e-9 * ref, "MW(" + tt + ") " + mw + " vs " + ref);
    });
    if (c.degree === 1) e.coefficients.forEach(function (k, i) { close(cal.coefficients[i], k, 1e-9, "coef " + i); });
    else e.coefficients.forEach(function (k, i) { close(cal.coefficients[i], k, 1e-6, "coef " + i); });
  });
}
