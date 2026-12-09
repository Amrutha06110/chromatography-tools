"use strict";
const fs = require("node:fs");
const path = require("node:path");
const model = require("../src/model.js");

const ROOT = path.resolve(__dirname, "..", "..");

function loadDoc(files, tweak) {
  const doc = model.defaultDoc();
  const ds = {};
  for (const f of files || ["tests/TestFile.CSV", "tests/TestFile2.CSV"]) {
    const d = model.makeDataset(new Uint8Array(fs.readFileSync(path.join(ROOT, f))), path.basename(f), f);
    ds[model.addTrace(doc, d, path.basename(f, path.extname(f)))] = d;
  }
  if (tweak) tweak(doc);
  return { doc: doc, ds: ds };
}

function synthDataset(name, time, y) {
  const lines = Array.from(time, function (t, i) { return t + "," + y[i]; }).join("\n");
  return model.makeDataset(new TextEncoder().encode(lines), name, name);
}

function gauss(t, mu, s, a) { return a * Math.exp(-((t - mu) ** 2) / (2 * s * s)); }

module.exports = { ROOT: ROOT, loadDoc: loadDoc, synthDataset: synthDataset, gauss: gauss };
