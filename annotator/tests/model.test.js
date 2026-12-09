// Invariant 3 (bounds in time units survive re-detection and save/load) and
// invariant 7 edge cases at the model level.
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const model = require("../src/model.js");
const core = require("../src/core.js");
const H = require("./helpers.js");

function peaksOf(res, i) { return res.traces[i].peaks; }

test("defaults reproduce the Streamlit app (10 % min height)", function () {
  const { doc, ds } = H.loadDoc();
  const res = model.compute(doc, ds);
  assert.deepEqual(peaksOf(res, 0).map(function (p) { return [p.apex, p.start, p.end]; }), [[2637, 1360, 4605]]);
  assert.deepEqual(peaksOf(res, 1).map(function (p) { return [p.apex, p.start, p.end]; }), [[2470, 0, 4789]]);
  assert.equal(peaksOf(res, 0)[0].labelText, "t=17.58, 100.0%");
});

test("bounds are stored in minutes and survive re-detection", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile.CSV"], function (d) { d.detection.min_height_pct = 5; });
  let res = model.compute(doc, ds);
  const big = peaksOf(res, 0)[1];
  const rec = model.ensureRecord(doc, big);
  rec.right_time = 20.0021666666667; // a sample time
  res = model.compute(doc, ds);
  const before = peaksOf(res, 0).find(function (p) { return p.id === rec.id; });
  assert.ok(before, "edited peak present");
  assert.equal(before.endTime, ds[doc.traces[0].id].time[core.searchsorted(ds[doc.traces[0].id].time, 20.0021666666667)]);
  // change detection parameters: smaller peak disappears, edit re-attaches
  doc.detection.min_height_pct = 10;
  doc.detection.window = 15;
  res = model.compute(doc, ds);
  const after = peaksOf(res, 0).find(function (p) { return p.id === rec.id; });
  assert.ok(after, "edit re-attached after parameter change");
  assert.equal(after.end, before.end);
  // and back again
  doc.detection.min_height_pct = 5; doc.detection.window = 11;
  res = model.compute(doc, ds);
  const again = peaksOf(res, 0).find(function (p) { return p.id === rec.id; });
  assert.equal(again.area, before.area);
  assert.equal(again.areaPct, before.areaPct);
});

test("session save/load round trip keeps bounds, names, labels and areas", function () {
  const { doc, ds } = H.loadDoc(undefined, function (d) { d.detection.min_height_pct = 5; });
  let res = model.compute(doc, ds);
  const p = peaksOf(res, 0)[0];
  const r = model.ensureRecord(doc, p);
  r.left_time = 14.0021666666667; r.name = "Impurity A"; r.baseline = "linear"; r.label_offset = [4, -10];
  doc.annotations.push({ id: model.newId(doc, "an"), type: "text", x: 5, y: 0.8, text: "gradient start" });
  res = model.compute(doc, ds);
  const text = model.serialize(doc, ds, "2026-12-09T10:00:00");
  const back = model.deserialize(text);
  const ds2 = {};
  for (const t of back.doc.traces) {
    const d = model.makeDataset(new TextEncoder().encode(back.embedded[t.id]), t.file.name, t.file.path);
    assert.equal(d.sha256, t.file.sha256, "embedded data matches its hash");
    ds2[t.id] = d;
  }
  const res2 = model.compute(back.doc, ds2);
  for (let i = 0; i < res.traces.length; i++) {
    assert.deepEqual(res2.traces[i].peaks.map(function (q) { return [q.id, q.start, q.end, q.area, q.areaPct, q.name, q.baselineMethod, q.labelText]; }),
      res.traces[i].peaks.map(function (q) { return [q.id, q.start, q.end, q.area, q.areaPct, q.name, q.baselineMethod, q.labelText]; }));
  }
  assert.equal(back.doc.annotations[0].text, "gradient start");
  assert.equal(model.summaryCSV(back.doc, res2), model.summaryCSV(doc, res));
});

test("session rejects other files and newer versions", function () {
  assert.throws(function () { model.deserialize(JSON.stringify({ schema: "x" })); }, /Not an annotator session/);
  assert.throws(function () { model.deserialize(JSON.stringify({ schema: model.SCHEMA, version: 99 })); }, /newer/);
});

test("an edit whose peak disappears is kept and reported", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile.CSV"], function (d) { d.detection.min_height_pct = 5; });
  let res = model.compute(doc, ds);
  const small = peaksOf(res, 0)[0];
  const r = model.ensureRecord(doc, small);
  r.name = "minor";
  doc.detection.min_height_pct = 10;
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0).length, 1);
  const n = res.traces[0].notices.find(function (x) { return x.kind === "unmatched"; });
  assert.ok(n && /no longer matches/.test(n.text), "visible warning for the lost edit");
  assert.equal(doc.traces[0].peaks.length, 1, "record kept");
});

test("a bound dragged past the apex removes the peak with a notice; reset restores it", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile.CSV"]);
  let res = model.compute(doc, ds);
  const pk = peaksOf(res, 0)[0];
  const r = model.ensureRecord(doc, pk);
  r.left_time = pk.time + 0.5;
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0).length, 0);
  const ex = res.traces[0].excluded[0];
  assert.equal(ex.reason, "crossed");
  assert.match(ex.text, /left bound crossed the apex/);
  r.left_time = null;
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0).length, 1);
});

test("click semantics: left of apex sets left, right sets right; link traces applies to all", function () {
  const { doc, ds } = H.loadDoc();
  let res = model.compute(doc, ds);
  model.clickBound(doc, res, [doc.traces[0].id], 16.0021666666667);
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0)[0].startTime, 16.0021666666667);
  model.clickBound(doc, res, doc.traces.map(function (t) { return t.id; }), 21.0);
  res = model.compute(doc, ds);
  for (const R of res.traces) assert.ok(Math.abs(R.peaks[0].endTime - 21.0) < 0.01, R.label + " right bound linked");
});

test("manual peaks are always present; delete and reset", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile.CSV"]);
  let res = model.compute(doc, ds);
  const rec = model.addManualPeak(doc, res, doc.traces[0].id, 15.2);
  res = model.compute(doc, ds);
  const man = peaksOf(res, 0).find(function (p) { return p.id === rec.id; });
  assert.ok(man && man.manual);
  assert.ok(man.time > 15.0 && man.time < 15.5, "nearest local maximum " + man.time);
  const sum = peaksOf(res, 0).reduce(function (a, p) { return a + p.areaPct; }, 0);
  assert.ok(Math.abs(sum - 100) < 1e-9);
  model.removePeak(doc, man);
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0).length, 1);
  const auto = peaksOf(res, 0)[0];
  model.removePeak(doc, auto);
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0).length, 0);
  assert.equal(res.traces[0].excluded[0].reason, "removed");
});

test("baseline method is recorded on every peak, CSV and provenance", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile2.CSV"], function (d) { d.detection.min_height_pct = 5; d.integration.baseline = "drop"; });
  const res = model.compute(doc, ds);
  for (const p of peaksOf(res, 0)) assert.equal(p.baselineMethod, "drop");
  assert.match(model.summaryCSV(doc, res), /,drop,/);
  assert.equal(res.provenance.integration.default_baseline, "drop");
  assert.match(model.provenanceText(res.provenance), /default baseline drop/);
});

test("duplicate nicknames are numbered with a notice", function () {
  const { doc, ds } = H.loadDoc(undefined, function (d) { d.traces[1].nickname = d.traces[0].nickname; });
  const res = model.compute(doc, ds);
  assert.notEqual(res.traces[0].label, res.traces[1].label);
  assert.ok(res.notices.some(function (n) { return /Duplicate nicknames/.test(n.text); }));
});

test("edge cases: NaN rows, unsorted time, too few points, single peak, no peaks, overlap", function () {
  // NaN / text rows dropped, unsorted time sorted with a notice
  const csv = "time,signal\n0.2,1\n0.1,0\nfoo,bar\n0.3,4\n0.4,1\n0.5,0\n";
  const d = model.makeDataset(new TextEncoder().encode(csv), "x.csv");
  assert.equal(d.time.length, 5);
  assert.deepEqual(Array.from(d.time), [0.1, 0.2, 0.3, 0.4, 0.5]);
  assert.ok(d.parse.notices.some(function (n) { return /sorted/.test(n); }));
  const doc = model.defaultDoc();
  const ds = {};
  ds[model.addTrace(doc, d)] = d;
  let res = model.compute(doc, ds);
  assert.ok(res.traces[0].notices.some(function (n) { return /Smoothing skipped/.test(n.text); }), "fewer points than the window");
  assert.equal(res.traces[0].peaks.length, 1);
  // flat signal: no peaks, no crash
  const t = Float64Array.from({ length: 500 }, function (_, i) { return i * 0.01; });
  const flat = H.synthDataset("flat.csv", t, new Float64Array(500));
  const doc2 = model.defaultDoc(); const ds2 = {}; ds2[model.addTrace(doc2, flat)] = flat;
  res = model.compute(doc2, ds2);
  assert.equal(res.traces[0].peaks.length, 0);
  // overlapping peaks split at the valley
  const y = Float64Array.from(t, function (v) { return H.gauss(v, 2, 0.15, 10) + H.gauss(v, 2.5, 0.12, 6) + 0.01 * v; });
  const ov = H.synthDataset("ov.csv", t, y);
  const doc3 = model.defaultDoc(); const ds3 = {}; ds3[model.addTrace(doc3, ov)] = ov;
  res = model.compute(doc3, ds3);
  const P = res.traces[0].peaks;
  assert.equal(P.length, 2);
  assert.equal(P[0].end, P[1].start, "shared valley bound");
});

test("label templates: names, new lines, per-peak override", function () {
  const { doc, ds } = H.loadDoc(["tests/TestFile.CSV"], function (d) { d.labels.template = "{name}\nt={rt:.2f}, {area_pct:.1f}%"; });
  let res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0)[0].labelText, "t=17.58, 100.0%");
  const r = model.ensureRecord(doc, peaksOf(res, 0)[0]);
  r.name = "AB734 main";
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0)[0].labelText, "AB734 main\nt=17.58, 100.0%");
  r.label = "{name} ({area:.3g} AU·min)";
  res = model.compute(doc, ds);
  assert.equal(peaksOf(res, 0)[0].labelText, "AB734 main (48.7 AU·min)");
});
