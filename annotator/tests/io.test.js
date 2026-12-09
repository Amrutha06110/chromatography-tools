"use strict";
const test = require("node:test");
const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const io = require("../src/io.js");
const format = require("../src/format.js");

test("headerless comma CSV (Agilent) parses exactly", function () {
  const p = io.parseCSV("0.002,0.0224\n0.0088,0.0233\n");
  assert.deepEqual(Array.from(p.time), [0.002, 0.0088]);
  assert.equal(p.dropped, 0);
});

test("superset: header, semicolon + decimal comma, tab, whitespace, quotes, extra columns", function () {
  let p = io.parseCSV("Time (min),Signal (mAU)\n1,2\n3,4\n");
  assert.deepEqual(p.header, ["Time (min)", "Signal (mAU)"]);
  assert.deepEqual(Array.from(p.intensity), [2, 4]);
  p = io.parseCSV("t;y\n0,5;1,25\n1,5;2,75\n");
  assert.equal(p.delimiter, ";");
  assert.deepEqual(Array.from(p.time), [0.5, 1.5]);
  assert.deepEqual(Array.from(p.intensity), [1.25, 2.75]);
  p = io.parseCSV("1\t2\t9\n3\t4\t9\n");
  assert.deepEqual(Array.from(p.intensity), [2, 4]);
  p = io.parseCSV("1  2\n 3 4\n");
  assert.equal(p.delimiter, "whitespace");
  assert.deepEqual(Array.from(p.time), [1, 3]);
  p = io.parseCSV('"1","2e-3"\n"3","4"\n');
  assert.deepEqual(Array.from(p.intensity), [0.002, 4]);
});

test("UTF-16 with and without BOM", function () {
  const s = "0.1,1\n0.2,2\n";
  const le = Buffer.concat([Buffer.from([0xff, 0xfe]), Buffer.from(s, "utf16le")]);
  assert.equal(io.decodeBytes(new Uint8Array(le)), s);
  assert.equal(io.decodeBytes(new Uint8Array(Buffer.from(s + s + s, "utf16le"))), s + s + s);
});

test("AB-number extraction mirrors app._extract_ab_number", function () {
  const cases = [
    ["AB734", "AB734"], ["AB-734", "AB734"], ["AB_734", "AB734"], ["AB 734", "AB734"], ["ab734", "AB734"],
    ["20260424 151551SYSTEM (SYSTEM)AB628", "AB628"], ["Sample_AB-12_run", "AB12"], ["XAB734", null], ["LAB734", null],
    ["no number", null], ["1AB99", "AB99"],
  ];
  for (const [s, want] of cases) assert.equal(io.extractAB(s), want, s);
  assert.equal(io.extractAB("plain", "AB5 later"), "AB5");
});

test("folder conventions: DAD1A filter, nearest ancestor AB, parent fallback", function () {
  const files = [
    { path: "Exp/20260424 SYSTEM AB628/run1/x_DAD1A.csv" },
    { path: "Exp/AB629/y_dad1a.CSV" },
    { path: "Exp/AB630/z_DAD1B.csv" },
    { path: "Exp/plain/q_DAD1A.csv" },
    { path: "Exp/AB631/notes.txt" },
  ];
  const sel = io.selectFolderFiles(files);
  assert.equal(sel.dad1aOnly, true);
  assert.deepEqual(sel.files.map(function (f) { return [f.path, f.label]; }), [
    ["Exp/20260424 SYSTEM AB628/run1/x_DAD1A.csv", "AB628"],
    ["Exp/AB629/y_dad1a.CSV", "AB629"],
    ["Exp/plain/q_DAD1A.csv", "plain"],
  ]);
  assert.equal(io.labelFor("AB700/AB701/x_DAD1A.csv"), "AB701", "nearest ancestor wins");
  assert.equal(io.labelFor("x.csv"), "x");
});

test("sha256 matches node:crypto", function () {
  for (const s of ["", "abc", "a".repeat(1000), "0.1,2\n".repeat(5000)]) {
    assert.equal(io.sha256(new TextEncoder().encode(s)), crypto.createHash("sha256").update(s).digest("hex"));
  }
});

test("Python-compatible formatting, including ties to even", function () {
  const cases = [[17.582, ".2f", "17.58"], [0.125, ".2f", "0.12"], [0.375, ".2f", "0.38"], [2.5, ".0f", "2"], [3.5, ".0f", "4"],
    [100, ".1f", "100.0"], [-0.001, ".2f", "-0.00"], [1234.5678, ".3g", "1.23e+03"], [0.00012345, ".3g", "0.000123"],
    [1.5e-7, ".2e", "1.50e-07"], [1e-7, "", "1e-07"], [12345678, ",.1f", "12,345,678.0"], [0.5, ".0%", "50%"]];
  for (const [x, spec, want] of cases) assert.equal(format.pyFormat(x, spec), want, x + " " + spec);
  assert.equal(format.template("t={rt:.2f}, {area_pct:.1f}% {{x}} {bogus}", { rt: 17.5816, area_pct: 100 }), "t=17.58, 100.0% {x} {bogus}");
});
