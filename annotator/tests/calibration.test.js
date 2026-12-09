// SEC MW calibration with protein standards: assignment, fit, MW on peaks,
// labels/CSV from the same peak objects, persistence, and warnings.
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const core = require("../src/core.js");
const model = require("../src/model.js");
const { synthDataset, gauss } = require("./helpers.js");

const golden = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "golden", "parity.json"), "utf8"));
const STD_T = [8.6, 10.9, 12.8, 14.3, 17.9];
const BIORAD = [670, 158, 44, 17, 1.35];

function setup(opts) {
  opts = opts || {};
  const t = Array.from({ length: 2501 }, function (_, i) { return Math.round(i * 0.01 * 1e6) / 1e6; });
  const std = t.map(function (x) {
    let v = 0.01 + 1e-3 * x;
    const amps = opts.amps || [6, 9, 8, 7, 5];
    STD_T.forEach(function (mu, i) { v += gauss(x, mu, 0.18, amps[i]); });
    if (opts.impurity) v += gauss(x, 16.0, 0.15, opts.impurity);
    return v;
  });
  const smp = t.map(function (x) { return 0.02 + gauss(x, 11.5, 0.2, 3) + gauss(x, 13.2, 0.25, 10) + gauss(x, 19.0, 0.2, 2); });
  const doc = model.defaultDoc();
  doc.technique = "SEC/GPC";
  doc.detection.min_height_pct = 2;
  const ds = {};
  const a = synthDataset("standards.csv", t, std), b = synthDataset("sample.csv", t, smp);
  const ta = model.addTrace(doc, a, "Standards"), tb = model.addTrace(doc, b, "Sample");
  ds[ta] = a; ds[tb] = b;
  doc.calibration.enabled = true;
  doc.calibration.trace = ta;
  return { doc: doc, ds: ds, ta: ta, tb: tb };
}

function assign(S) {
  const r0 = model.compute(S.doc, S.ds);
  return model.autoAssignStandards(S.doc, r0);
}

test("built-in kits equal core.py MW_STANDARD_KITS", function () {
  for (const k of Object.keys(golden.kits)) {
    assert.equal(model.STANDARD_KITS[k].title, golden.kits[k].title);
    assert.deepEqual(model.STANDARD_KITS[k].standards, golden.kits[k].standards);
  }
  assert.deepEqual(Object.keys(model.STANDARD_KITS).sort(), Object.keys(golden.kits).sort());
});

test("auto-assignment maps the largest peaks, in elution order, to decreasing MW", function () {
  const S = setup({ impurity: 0.6 });
  const msg = assign(S);
  assert.equal(msg.assigned, 5);
  const times = S.doc.calibration.standards.map(function (s) { return s.time; });
  times.forEach(function (tt, i) { assert.ok(Math.abs(tt - STD_T[i]) < 0.02, "standard " + i + " at " + tt); });
  const res = model.compute(S.doc, S.ds);
  assert.ok(res.calibration.fit.r2 > 0.99);
  assert.ok(res.calibration.fit.monotonic);
  assert.equal(res.calibration.standards.filter(function (r) { return r.status === "assigned"; }).length, 5);
});

test("every peak gets MW from the same fit; outside the standards' range is flagged", function () {
  const S = setup();
  assign(S);
  const res = model.compute(S.doc, S.ds);
  const fit = core.fitCalibration(res.calibration.standards.map(function (r) { return r.time; }), BIORAD, 1);
  const smp = res.traces.find(function (R) { return R.id === S.tb; });
  assert.equal(smp.peaks.length, 3);
  for (const pk of smp.peaks) {
    assert.equal(pk.mw, fit.mw(pk.time));
    assert.equal(pk.mwExtrapolated, pk.time < STD_T[0] - 0.05 || pk.time > STD_T[4] + 0.05);
  }
  assert.equal(smp.peaks[2].mwExtrapolated, true); // 19.0 min > Vitamin B12
  // standards trace peaks carry their standard names
  const stdR = res.traces.find(function (R) { return R.id === S.ta; });
  assert.deepEqual(stdR.peaks.map(function (p) { return p.standard; }), model.STANDARD_KITS["biorad-gfs"].standards.map(function (s) { return s[0]; }));
});

test("labels and the summary CSV print the same MW", function () {
  const S = setup();
  assign(S);
  S.doc.labels.template = "{mw:.0f} kDa{mw_flag}";
  const res = model.compute(S.doc, S.ds);
  const csv = model.summaryCSV(S.doc, res).trim().split("\n");
  const head = csv[0].split(",");
  const iMW = head.indexOf("mw_kda"), iX = head.indexOf("mw_extrapolated"), iL = head.indexOf("label");
  assert.ok(iMW > 0 && iX > 0);
  const rows = csv.slice(1).map(function (l) { return l.split(","); });
  const smp = res.traces.find(function (R) { return R.id === S.tb; });
  const smpRows = rows.filter(function (r) { return r[0] === S.tb; });
  smp.peaks.forEach(function (pk, i) {
    assert.equal(Number(smpRows[i][iMW]), pk.mw);
    assert.equal(smpRows[i][iX], pk.mwExtrapolated ? "1" : "0");
    assert.equal(smpRows[i][iL], pk.labelText);
    assert.equal(pk.labelText, Math.round(pk.mw) + " kDa" + (pk.mwExtrapolated ? "*" : ""));
  });
  assert.match(model.provenanceText(res.provenance), /MW calibration: Bio-Rad gel filtration standard, degree 1/);
  const ccsv = model.calibrationCSV(S.doc, res);
  assert.match(ccsv, /^standard,mw_kda,used,rt_min,fitted_mw_kda,residual_pct,status/);
  assert.match(ccsv, /\nr2,0\.99/);
});

test("assignments are stored in minutes and survive re-detection and save/load", function () {
  const S = setup();
  assign(S);
  const before = model.compute(S.doc, S.ds);
  const mw0 = before.traces[1].peaks.map(function (p) { return p.mw; });
  S.doc.detection.min_height_pct = 3; S.doc.detection.prominence_pct = 2;
  const mid = model.compute(S.doc, S.ds);
  assert.deepEqual(mid.traces[1].peaks.map(function (p) { return p.mw; }), mw0);
  S.doc.detection.min_height_pct = 2; S.doc.detection.prominence_pct = 1;
  const text = model.serialize(S.doc, S.ds, "2026-01-01T00:00:00Z");
  const back = model.deserialize(text);
  const ds2 = {};
  for (const t of back.doc.traces) ds2[t.id] = synthDataset(t.file.name, S.ds[t.id].time, S.ds[t.id].intensity);
  const after = model.compute(back.doc, ds2);
  assert.deepEqual(after.traces[1].peaks.map(function (p) { return p.mw; }), mw0);
  assert.equal(after.calibration.fit.r2, before.calibration.fit.r2);
});

test("without the standards run loaded, stored times still calibrate (with a notice)", function () {
  const S = setup();
  assign(S);
  const ref = model.compute(S.doc, S.ds).traces[1].peaks.map(function (p) { return p.mw; });
  const ds = { [S.tb]: S.ds[S.tb] };
  const res = model.compute(S.doc, ds);
  assert.ok(res.notices.some(function (n) { return /standards run is not loaded/.test(n.text); }));
  const got = res.traces[1].peaks.map(function (p) { return p.mw; });
  got.forEach(function (m, i) { assert.ok(Math.abs(m - ref[i]) <= 1e-9 * ref[i]); });
});

test("warnings: shared peak, out-of-order MW, exact fit, too few standards, fewer peaks than standards", function () {
  let S = setup(); assign(S);
  S.doc.calibration.standards[1].time = S.doc.calibration.standards[0].time;
  let res = model.compute(S.doc, S.ds);
  assert.ok(res.notices.some(function (n) { return /assigned to the same peak/.test(n.text); }));

  S = setup(); assign(S);
  const st = S.doc.calibration.standards;
  const tmp = st[2].time; st[2].time = st[3].time; st[3].time = tmp;
  res = model.compute(S.doc, S.ds);
  assert.ok(res.notices.some(function (n) { return /elutes after the smaller/.test(n.text); }));

  S = setup(); assign(S);
  S.doc.calibration.standards[4].use = false; S.doc.calibration.degree = 3;
  res = model.compute(S.doc, S.ds);
  assert.equal(res.calibration.fit.dof, 0);
  assert.ok(res.notices.some(function (n) { return /no degrees of freedom/.test(n.text); }));

  S = setup(); assign(S);
  for (const s of S.doc.calibration.standards.slice(1)) s.time = null;
  res = model.compute(S.doc, S.ds);
  assert.equal(res.calibration.fit, null);
  assert.ok(res.notices.some(function (n) { return /needs at least 2 standards/.test(n.text); }));
  assert.equal(res.traces[1].peaks[0].mw, null);

  S = setup({ amps: [6, 9, 8, 7, 0] });
  const msg = assign(S);
  assert.equal(msg.assigned, 4);
  assert.match(msg.text, /1 smallest are unassigned/);
  assert.equal(S.doc.calibration.standards[4].time, null);
});

test("calibration disabled: no MW anywhere, CSV columns empty, labels unaffected", function () {
  const S = setup();
  assign(S);
  S.doc.calibration.enabled = false;
  const res = model.compute(S.doc, S.ds);
  assert.equal(res.calibration, null);
  for (const R of res.traces) for (const pk of R.peaks) assert.equal(pk.mw, null);
  const row = model.summaryCSV(S.doc, res).split("\n")[1].split(",");
  assert.deepEqual(row.slice(-3), ["", "", ""]);
});

test("inverse mapping (for the MW axis) round-trips inside the range", function () {
  const fit = core.fitCalibration(STD_T, BIORAD, 2);
  for (const mw of [500, 100, 20, 2]) {
    const tt = fit.timeFor(mw);
    assert.ok(tt != null && Math.abs(fit.mw(tt) - mw) / mw < 1e-9);
  }
  assert.equal(fit.timeFor(5000), null);
  assert.equal(fit.timeFor(0.5), null);
});

test("MW axis: drawn on top only for an enabled, one-to-one fit, inside the calibrated range", function () {
  const scene = require("../src/scene.js");
  const svg = require("../src/svg.js");
  const S = setup();
  assign(S);
  S.doc.calibration.mw_axis = true;
  let res = model.compute(S.doc, S.ds);
  let sc = scene.build(S.doc, res, { mode: "export" });
  let text = svg.toSVG(sc, {});
  assert.match(text, />MW \(kDa\)</);
  for (const v of ["100", "10"]) assert.match(text, new RegExp(">" + v + "<"));
  const panel = sc.layout.panels[0];
  assert.ok(panel.y > 20, "plot pushed down to make room for the axis");
  // labels never enter the MW axis band
  for (const l of sc.layout.labels) assert.ok(l.box.y >= panel.y - 0.6, "label inside the axis band");
  // disabled, or not one-to-one -> no axis
  S.doc.calibration.mw_axis = false;
  text = svg.toSVG(scene.build(S.doc, model.compute(S.doc, S.ds), { mode: "export" }), {});
  assert.doesNotMatch(text, /MW \(kDa\)/);
  S.doc.calibration.mw_axis = true;
  const st = S.doc.calibration.standards;
  const tmp = st[0].time; st[0].time = st[2].time; st[2].time = tmp; S.doc.calibration.degree = 3;
  res = model.compute(S.doc, S.ds);
  if (!res.calibration.fit.monotonic) assert.doesNotMatch(svg.toSVG(scene.build(S.doc, res, { mode: "export" }), {}), /MW \(kDa\)/);
});
