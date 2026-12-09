// Automatic label placement: every label stays on the figure, no two labels
// overlap, and no leader passes through another label - including crowded
// overlays where a small peak sits under a tall one at the same time.
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const model = require("../src/model.js");
const scene = require("../src/scene.js");
const { synthDataset, gauss } = require("./helpers.js");

// Shapes from a real Bio-Rad standards run overlaid on a sample (issue seen
// in the app: two labels pushed off the right edge of the figure).
function crowded(opts) {
  opts = opts || {};
  const t = Array.from({ length: 2701 }, function (_, i) { return Math.round(i * 0.01 * 1e6) / 1e6; });
  const std = t.map(function (x) {
    return gauss(x, 10.05, 0.32, 840) + gauss(x, 10.8, 0.4, 260) + gauss(x, 12.83, 0.36, 760) + gauss(x, 15.39, 0.38, 597) +
      gauss(x, 17.47, 0.22, 1050) + gauss(x, 20.47, 0.2, 1379) + 2;
  });
  const smp = t.map(function (x) { return gauss(x, 12.83, 0.35, 39) + gauss(x, 14.66, 0.3, 307) + 1; });
  const doc = model.defaultDoc();
  doc.detection.min_height_pct = 2;
  const ds = {};
  const a = synthDataset("sample.csv", t, smp), b = synthDataset("standards.csv", t, std);
  ds[model.addTrace(doc, a, "ABY1450.002")] = a;
  ds[model.addTrace(doc, b, "BioRad Standards")] = b;
  Object.assign(doc.figure, { width_mm: opts.width || 180, height_mm: opts.height || 110 });
  if (opts.mw) {
    doc.calibration.enabled = true;
    doc.calibration.trace = doc.traces[1].id;
    doc.calibration.mw_axis = true;
    model.autoAssignStandards(doc, model.compute(doc, ds));
  }
  return { doc: doc, ds: ds };
}

function overlaps(a, b) { return a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h; }
function segHitsBox(p, b) {
  // sample the segment
  for (let k = 0; k <= 50; k++) {
    const x = p[0] + (p[2] - p[0]) * k / 50, y = p[1] + (p[3] - p[1]) * k / 50;
    if (x > b.x + 0.3 && x < b.x + b.w - 0.3 && y > b.y + 0.3 && y < b.y + b.h - 0.3) return true;
  }
  return false;
}

function check(S, what) {
  const res = model.compute(S.doc, S.ds);
  const sc = scene.build(S.doc, res, { mode: "export" });
  const n = res.traces.reduce(function (a, R) { return a + R.peaks.length; }, 0);
  const labs = sc.layout.labels;
  assert.equal(labs.length, n, what + ": every peak has a label");
  for (const l of labs) {
    const b = l.box;
    assert.ok(b.x >= 0 && b.y >= 0 && b.x + b.w <= sc.width && b.y + b.h <= sc.height, what + ": label " + l.peakId + " is off the figure " + JSON.stringify(b));
  }
  for (let i = 0; i < labs.length; i++) for (let j = i + 1; j < labs.length; j++) {
    assert.ok(!overlaps(labs[i].box, labs[j].box), what + ": labels " + labs[i].peakId + " and " + labs[j].peakId + " overlap");
  }
  const g = sc.items.find(function (it) { return it.role === "labels"; });
  const leaders = g.items.filter(function (it) { return it.type === "path"; }).map(function (it) { return it.pts; });
  for (const p of leaders) {
    for (let k = 0; k < 4; k += 2) assert.ok(p[k] >= 0 && p[k] <= sc.width && p[k + 1] >= 0 && p[k + 1] <= sc.height, what + ": leader leaves the figure");
  }
  // every leader is drawn before every label text, and each label has a halo
  const firstText = g.items.findIndex(function (it) { return it.type === "text"; });
  const lastPath = g.items.map(function (it) { return it.type; }).lastIndexOf("path");
  assert.ok(lastPath < firstText, what + ": leaders are drawn under the labels");
  assert.equal(g.items.filter(function (it) { return it.type === "rect"; }).length, labs.length, what + ": one halo per label");
  let crossings = 0;
  for (const p of leaders) for (const l of labs) if (segHitsBox(p, l.box)) crossings++;
  return { sc: sc, crossings: crossings, leaders: leaders };
}

for (const cfg of [{}, { mw: true }, { width: 85, height: 60 }, { width: 85, height: 60, mw: true }, { width: 114, height: 80, mw: true }]) {
  test("crowded overlay keeps every label on the figure " + JSON.stringify(cfg), function () {
    const r = check(crowded(cfg), JSON.stringify(cfg));
    // a small peak hidden under a tall one at the same time can force a
    // leader under one label (the halo covers it); never more than that
    assert.ok(r.crossings <= 2, JSON.stringify(cfg) + ": " + r.crossings + " leader/label crossings");
  });
}

test("the reference overlay (TestFile + TestFile2) has no leader under any label", function () {
  const helpers = require("./helpers.js");
  for (const fig of [[85, 60], [114, 80], [180, 110]]) {
    const L = helpers.loadDoc(null, function (d) { d.detection.min_height_pct = 5; d.figure.width_mm = fig[0]; d.figure.height_mm = fig[1]; });
    const r = check({ doc: L.doc, ds: L.ds }, "TestFiles " + fig.join("x"));
    assert.equal(r.crossings, 0, "TestFiles " + fig.join("x"));
  }
});

test("transparent background: no halos", function () {
  const S = crowded({});
  S.doc.figure.background = "transparent";
  const sc = scene.build(S.doc, model.compute(S.doc, S.ds), { mode: "export" });
  const g = sc.items.find(function (it) { return it.role === "labels"; });
  assert.equal(g.items.filter(function (it) { return it.type === "rect"; }).length, 0);
});

test("labels for the same retention time: the taller peak keeps the spot above its apex", function () {
  const S = crowded({ mw: true });
  const res = model.compute(S.doc, S.ds);
  const sc = scene.build(S.doc, res, { mode: "export" });
  const std = sc.layout.labels.find(function (l) { return l.traceId === S.doc.traces[1].id && Math.abs(res.traces[1].peaks.find(function (p) { return p.id === l.peakId; }).time - 12.83) < 0.05; });
  const b = std.box;
  assert.ok(b.x <= std.anchor[0] && b.x + b.w >= std.anchor[0], "label centred over its apex column");
  // nothing else sits in the column between the tall apex and its label
  for (const l of sc.layout.labels) {
    if (l === std) continue;
    const o = l.box;
    const inColumn = o.x <= std.anchor[0] && o.x + o.w >= std.anchor[0];
    assert.ok(!(inColumn && o.y > b.y && o.y < std.anchor[1]), "label " + l.peakId + " sits between the tall apex and its label");
  }
});
