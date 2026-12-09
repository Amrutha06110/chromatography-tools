// Invariants 2 (one source of truth), 4 (full-resolution exports),
// 5 (resolution tags, encoder level), 6 (vector stays vector), 7 (large data).
"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const zlib = require("node:zlib");
const model = require("../src/model.js");
const scene = require("../src/scene.js");
const svg = require("../src/svg.js");
const pdf = require("../src/pdf.js");
const raster = require("../src/raster.js");
const H = require("./helpers.js");

function parseCSV(text) {
  const rows = [];
  const re = /("([^"]|"")*"|[^,\n]*)(,|\n)/g;
  let row = [], m;
  while ((m = re.exec(text)) && m[0] !== "") {
    let v = m[1];
    if (v.startsWith('"')) v = v.slice(1, -1).replace(/""/g, '"');
    row.push(v);
    if (m[3] === "\n") { rows.push(row); row = []; }
  }
  const head = rows.shift();
  return rows.map(function (r) { const o = {}; head.forEach(function (h, i) { o[h] = r[i]; }); return o; });
}

function svgTexts(s) {
  const out = [];
  const re = /<text[^>]*>([^<]*)<\/text>/g;
  let m;
  while ((m = re.exec(s))) out.push(m[1].replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&quot;/g, '"').replace(/&#39;/g, "'").replace(/&amp;/g, "&"));
  return out;
}

function build(tweak) {
  const { doc, ds } = H.loadDoc(undefined, function (d) { d.detection.min_height_pct = 5; d.figure.width_mm = 85; d.figure.height_mm = 60; if (tweak) tweak(d); });
  const res = model.compute(doc, ds);
  return { doc: doc, ds: ds, res: res, sc: scene.build(doc, res, { mode: "export" }) };
}

test("invariant 2: every label in the SVG equals the CSV label and its formatted numbers", function () {
  const b = build(function (d) { d.labels.template = "{name}\nt={rt:.2f}, {area_pct:.1f}%"; });
  // name one peak so multi-line labels are covered
  model.ensureRecord(b.doc, b.res.traces[0].peaks[1]).name = "Main & <peak>";
  const res = model.compute(b.doc, b.ds);
  const s = svg.toSVG(scene.build(b.doc, res, { mode: "export" }));
  const texts = svgTexts(s);
  const rows = parseCSV(model.summaryCSV(b.doc, res));
  assert.equal(rows.length, 4);
  for (const r of rows) {
    const lines = r.label.split("\n");
    for (const l of lines) assert.ok(texts.indexOf(l) >= 0, "label line in SVG: " + l);
    const expect = "t=" + Number(r.rt_min).toFixed(2) + ", " + (Math.round(Number(r.area_pct) * 10) / 10).toFixed(1) + "%";
    assert.equal(lines[lines.length - 1], expect, "label numbers re-derived from CSV values");
  }
  assert.ok(texts.indexOf("Main & <peak>") >= 0, "escaped text round-trips");
  // and the PDF carries the same strings
  const p = Buffer.from(pdf.toPDF(scene.build(b.doc, res, { mode: "export" }))).toString("latin1");
  for (const r of rows) for (const l of r.label.split("\n")) assert.ok(p.indexOf(pdf.pdfString(l)) >= 0, "label in PDF: " + l);
});

test("invariant 6: SVG is vector with text and metadata; PDF has no images, right page size, info", function () {
  const b = build();
  const s = svg.toSVG(b.sc, { title: "t" });
  assert.ok(!/<image/i.test(s), "no <image>");
  assert.ok(/<text/.test(s), "real text");
  assert.ok(/<metadata><hplc:provenance/.test(s), "provenance metadata");
  assert.ok(/width="85mm" height="60mm"/.test(s));
  const bytes = pdf.toPDF(b.sc, { title: "t", subject: model.provenanceText(b.res.provenance), provenanceJSON: JSON.stringify(b.res.provenance) });
  const t = Buffer.from(bytes).toString("latin1");
  assert.ok(t.startsWith("%PDF-1.4"));
  assert.ok(!/\/Subtype\s*\/Image|\/XObject/.test(t), "no raster XObjects");
  assert.ok(/\/BaseFont \/Helvetica/.test(t));
  const mb = /\/MediaBox \[0 0 ([\d.]+) ([\d.]+)\]/.exec(t);
  assert.ok(Math.abs(Number(mb[1]) / 72 * 25.4 - 85) < 0.01 && Math.abs(Number(mb[2]) / 72 * 25.4 - 60) < 0.01);
  assert.ok(/\/HPLCProvenance <FEFF/.test(t));
  // xref offsets are correct
  const xref = Number(/startxref\n(\d+)/.exec(t)[1]);
  assert.equal(t.slice(xref, xref + 4), "xref");
  const offs = t.slice(xref).split("\n").slice(3).filter(function (l) { return / 00000 n $/.test(l); }).map(function (l) { return Number(l.slice(0, 10)); });
  offs.forEach(function (o, i) { assert.equal(t.slice(o, o + String(i + 1).length + 6), (i + 1) + " 0 obj"); });
});

test("invariant 4: exported paths use every sample; the tallest apex is the true maximum (>500k points)", function () {
  const n = 600000;
  const t = new Float64Array(n), y = new Float64Array(n);
  let s = 7;
  for (let i = 0; i < n; i++) {
    t[i] = i * 0.0001;
    s = s * 16807 % 2147483647;
    y[i] = H.gauss(t[i], 25, 0.8, 10) + H.gauss(t[i], 33, 0.05, 3) + 0.02 * ((s / 2147483647) - 0.5);
  }
  // a single-sample spike: plain every-nth decimation would miss it
  y[412345] = 14.25;
  const d = H.synthDataset("big.csv", t, y);
  const doc = model.defaultDoc();
  const ds = {};
  ds[model.addTrace(doc, d)] = d;
  doc.labels.show = false;
  const res = model.compute(doc, ds);
  const sc = scene.build(doc, res, { mode: "export" });
  const panel = sc.layout.panels[0];
  const trace = sc.items.find(function (g) { return g.role === "data"; }).items.find(function (it) { return it.role === "trace"; });
  assert.equal(trace.pts.length / 2, n, "all samples in the export path");
  let minY = Infinity;
  for (let i = 1; i < trace.pts.length; i += 2) minY = Math.min(minY, trace.pts[i]);
  const want = Math.round(panel.yToPt(14.25) * 1000) / 1000;
  assert.equal(minY, want, "apex at the true data maximum");
  // display decimation keeps it too, with far fewer points
  const disp = scene.build(doc, res, { mode: "display", pxPerPt: 2 });
  const dt = disp.items.find(function (g) { return g.role === "data"; }).items.find(function (it) { return it.role === "trace"; });
  let dmin = Infinity;
  for (let i = 1; i < dt.pts.length; i += 2) dmin = Math.min(dmin, dt.pts[i]);
  assert.ok(dt.pts.length / 2 < n / 50, "display decimated to " + dt.pts.length / 2);
  assert.equal(dmin, Math.round(disp.layout.panels[0].yToPt(14.25) * 1000) / 1000, "decimation preserves the apex");
});

test("invariant 7: a >500k-point trace stays interactive (detect + display frame budget)", function () {
  const n = 520000;
  const t = new Float64Array(n), y = new Float64Array(n);
  for (let i = 0; i < n; i++) { t[i] = i * 0.0001; y[i] = H.gauss(t[i], 20, 0.6, 10) + H.gauss(t[i], 22, 0.4, 4) + 0.001 * Math.sin(i); }
  const d = H.synthDataset("big.csv", t, y);
  const doc = model.defaultDoc();
  const ds = {};
  ds[model.addTrace(doc, d)] = d;
  const cache = new Map();
  let t0 = performance.now();
  let res = model.compute(doc, ds, cache);
  const detectMs = performance.now() - t0;
  const pk = res.traces[0].peaks[0];
  const rec = model.ensureRecord(doc, pk);
  // a drag frame: change a bound, recompute (cached detection), rebuild the display scene
  const frames = [];
  for (let k = 0; k < 10; k++) {
    t0 = performance.now();
    rec.left_time = t[pk.start + 100 * (k + 1)];
    res = model.compute(doc, ds, cache);
    scene.build(doc, res, { mode: "display", pxPerPt: 3 });
    frames.push(performance.now() - t0);
  }
  frames.sort(function (a, b) { return a - b; });
  const median = frames[5];
  assert.ok(detectMs < 2500, "initial detection " + detectMs.toFixed(0) + " ms");
  assert.ok(median < 120, "median drag frame " + median.toFixed(1) + " ms");
});

test("invariant 5 (encoder): 85 mm at 600 DPI is 2008 px; TIFF tags read 600 DPI with provenance", function () {
  assert.equal(raster.pixels(85, 600), 2008);
  assert.equal(raster.pixels(180, 300), 2126);
  const w = 37, h = 11;
  const px = new Uint8ClampedArray(w * h * 4);
  for (let i = 0; i < px.length; i++) px[i] = (i * 37) & 255;
  for (const compression of ["none", "packbits"]) {
    for (const alpha of [false, true]) {
      const b = raster.encodeTIFF(w, h, px, { dpi: 600, description: "prov µS", compression: compression, alpha: alpha });
      const r = raster.readTIFF(b);
      assert.equal(r.width, w); assert.equal(r.height, h);
      assert.equal(r.tags[282], 600); assert.equal(r.tags[283], 600); assert.equal(r.tags[296], 2);
      assert.equal(r.tags[277], alpha ? 4 : 3);
      assert.equal(r.tags[259], compression === "packbits" ? 32773 : 1);
      assert.equal(r.tags[270], "prov \\u00b5S");
    }
  }
});

test("PNG metadata: pHYs and iTXt chunks with valid CRCs", function () {
  // build a tiny valid PNG (2x1 RGBA)
  const crc = function (b) { return raster.crc32(b, 0, b.length); };
  const chunk = function (type, data) {
    const td = Buffer.concat([Buffer.from(type, "latin1"), data]);
    const len = Buffer.alloc(4); len.writeUInt32BE(data.length);
    const c = Buffer.alloc(4); c.writeUInt32BE(crc(td));
    return Buffer.concat([len, td, c]);
  };
  const ihdr = Buffer.alloc(13); ihdr.writeUInt32BE(2, 0); ihdr.writeUInt32BE(1, 4); ihdr[8] = 8; ihdr[9] = 6;
  const raw = Buffer.from([0, 255, 0, 0, 255, 0, 0, 255, 255]);
  const png = Buffer.concat([Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]), chunk("IHDR", ihdr), chunk("IDAT", zlib.deflateSync(raw)), chunk("IEND", Buffer.alloc(0))]);
  const out = Buffer.from(raster.pngWithMeta(new Uint8Array(png), 600, { Description: "t=17.58 µ" }));
  let off = 8; const seen = [];
  while (off < out.length) {
    const len = out.readUInt32BE(off), type = out.toString("latin1", off + 4, off + 8);
    assert.equal(out.readUInt32BE(off + 8 + len), crc(out.subarray(off + 4, off + 8 + len)), type + " CRC");
    if (type === "pHYs") { assert.equal(out.readUInt32BE(off + 8), 23622); assert.equal(out[off + 16], 1); }
    if (type === "iTXt") assert.ok(out.subarray(off + 8, off + 8 + len).toString("utf8").indexOf("t=17.58 µ") > 0);
    seen.push(type); off += 12 + len;
  }
  assert.deepEqual(seen, ["IHDR", "pHYs", "iTXt", "IDAT", "IEND"]);
});

test("labels do not overlap each other in the default layouts", function () {
  for (const mode of ["overlay", "stacked"]) {
    for (const w of [85, 114, 180]) {
      const b = build(function (d) { d.view.mode = mode; d.figure.width_mm = w; d.figure.height_mm = w * 0.62; d.labels.template = "{name}\nt={rt:.2f}, {area_pct:.1f}%"; });
      const L = b.sc.layout.labels;
      for (let i = 0; i < L.length; i++) for (let j = i + 1; j < L.length; j++) {
        const a = L[i].box, c = L[j].box;
        const hit = a.x < c.x + c.w && c.x < a.x + a.w && a.y < c.y + c.h && c.y < a.y + a.h;
        assert.ok(!hit, mode + " " + w + "mm: labels " + L[i].peakId + " and " + L[j].peakId + " overlap");
      }
      for (const l of L) assert.ok(l.box.x >= 0 && l.box.y >= 0 && l.box.x + l.box.w <= b.sc.width && l.box.y + l.box.h <= b.sc.height, "label inside the figure");
    }
  }
});
