// Headless renderer: session JSON (or CSV files) -> SVG, PDF, summary CSV in
// Node with the same modules the page uses, and PNG/TIFF through the page's
// own export path in headless Chrome. Also writes _peaks.json for the Python
// oracle check in annotator/cli.py.
//
//   node annotator/tools/render.mjs --session s.json --out OUT [--data-dir DIR]
//        [--formats png,tiff,svg,pdf,csv] [--name chromatogram] [--chrome PATH]
//        [--dump-traces FILE]   (time/intensity arrays for the oracle check)
//   node annotator/tools/render.mjs --files a.csv,b.csv --out OUT [--set k=v ...]
import { createRequire } from "node:module";
import { existsSync, mkdirSync, readdirSync, readFileSync, statSync, writeFileSync } from "node:fs";
import { basename, dirname, join, resolve } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { launch, openPage, EXPORT_B64, findChrome } from "./cdp.mjs";

const require = createRequire(import.meta.url);
const here = dirname(fileURLToPath(import.meta.url));
const src = join(here, "..", "src");
const model = require(join(src, "model.js"));
const scene = require(join(src, "scene.js"));
const svg = require(join(src, "svg.js"));
const pdf = require(join(src, "pdf.js"));

function args() {
  const a = { formats: "png,tiff,svg,pdf,csv", set: [] };
  const v = process.argv.slice(2);
  for (let i = 0; i < v.length; i++) {
    const k = v[i].replace(/^--/, "");
    if (k === "set") a.set.push(v[++i]); else a[k] = v[++i];
  }
  return a;
}

function walk(dir, out = []) {
  for (const f of readdirSync(dir)) { const p = join(dir, f); statSync(p).isDirectory() ? walk(p, out) : out.push(p); }
  return out;
}

function setPath(o, p, val) {
  const ks = p.split("."); const last = ks.pop();
  const t = ks.reduce((a, k) => a[k], o);
  let v = val;
  if (val === "true" || val === "false") v = val === "true"; else if (val === "null") v = null; else if (val !== "" && !isNaN(Number(val))) v = Number(val);
  t[last] = v;
}

async function main() {
  const a = args();
  if (!a.out) throw new Error("--out is required");
  mkdirSync(a.out, { recursive: true });
  const formats = a.formats.split(",").map((s) => s.trim().toLowerCase()).filter(Boolean);
  let doc, datasets = {};
  if (a.session) {
    const r = model.deserialize(readFileSync(a.session, "utf8"));
    doc = r.doc;
    const pool = a["data-dir"] ? walk(resolve(a["data-dir"])) : [];
    for (const t of doc.traces) {
      let bytes = null;
      if (r.embedded[t.id]) bytes = new TextEncoder().encode(r.embedded[t.id]);
      else {
        const cand = pool.filter((p) => p.endsWith(t.file.path || "\0") || basename(p) === t.file.name);
        for (const p of cand) { const b = new Uint8Array(readFileSync(p)); const d = model.makeDataset(b, t.file.name, t.file.path); if (!t.file.sha256 || d.sha256 === t.file.sha256) { bytes = b; break; } }
      }
      if (!bytes) throw new Error(`data for ${t.file.name} (${t.id}) not embedded and not found in --data-dir with matching sha256`);
      const d = model.makeDataset(bytes, t.file.name, t.file.path);
      if (t.file.sha256 && d.sha256 !== t.file.sha256) throw new Error(`sha256 mismatch for ${t.file.name}`);
      datasets[t.id] = d;
    }
  } else if (a.files) {
    doc = model.defaultDoc();
    for (const f of a.files.split(",")) {
      const d = model.makeDataset(new Uint8Array(readFileSync(f)), basename(f), f);
      datasets[model.addTrace(doc, d, basename(f).replace(/\.[^.]+$/, ""))] = d;
    }
  } else throw new Error("--session or --files is required");
  for (const s of a.set) { const i = s.indexOf("="); setPath(doc, s.slice(0, i), s.slice(i + 1)); }
  const name = a.name || doc.figure.name || "chromatogram";
  const res = model.compute(doc, datasets);
  const sc = scene.build(doc, res, { mode: "export" });
  const meta = { title: name, text: model.provenanceText(res.provenance), json: JSON.stringify(res.provenance) };
  const written = [];
  const put = (file, data) => { writeFileSync(join(a.out, file), data); written.push(file); };
  if (formats.includes("svg")) put(name + ".svg", svg.toSVG(sc, { title: name }));
  if (formats.includes("pdf")) put(name + ".pdf", pdf.toPDF(sc, { title: name, subject: meta.text, provenanceJSON: meta.json }));
  if (formats.includes("csv")) put(name + "_peaks.csv", model.summaryCSV(doc, res));
  if (formats.includes("csv") && res.calibration) put(name + "_calibration.csv", model.calibrationCSV(doc, res));
  put("_session.json", model.serialize(Object.assign(model.clone(doc), { figure: Object.assign({}, doc.figure, { embed_data: true }) }), datasets, null));
  put("_peaks.json", JSON.stringify({
    detection: doc.detection, technique: doc.technique,
    traces: res.traces.map((R) => ({
      id: R.id, label: R.label, file: R.dataset && R.dataset.name, sha256: R.dataset && R.dataset.sha256,
      peaks: R.peaks.map((p) => ({ id: p.id, apex: p.apex, start: p.start, end: p.end, time: p.time, area: p.area, area_pct: p.areaPct, baseline: p.baselineMethod, baseline_points: p.baselinePoints, auto: !p.record, manual: p.manual, label: p.labelText, mw_kda: p.mw, mw_extrapolated: p.mw == null ? null : p.mwExtrapolated })),
    })),
    calibration: res.calibration ? {
      degree: Number(doc.calibration.degree) || 1,
      standards: res.calibration.standards.filter((r) => r.use && r.time != null && r.mw_kda > 0).map((r) => ({ name: r.name, mw_kda: Number(r.mw_kda), rt_min: r.time })),
      fit: res.calibration.fit ? { r2: res.calibration.fit.r2, coefficients: res.calibration.fit.coefficients, t_min: res.calibration.fit.tMin, t_max: res.calibration.fit.tMax } : null,
    } : null,
  }, null, 1));
  if (a["dump-traces"]) {
    // full-precision arrays for the Python oracle (JSON numbers round-trip exactly)
    writeFileSync(a["dump-traces"], JSON.stringify(res.traces.map((R) => ({ id: R.id, time: Array.from(R.dataset.time), intensity: Array.from(R.dataset.intensity) }))));
  }
  const raster = formats.filter((f) => f === "png" || f === "tiff" || f === "tif");
  if (raster.length) {
    const chrome = a.chrome || findChrome();
    if (!chrome) {
      console.error("warning: no Chrome/Chromium found; PNG/TIFF skipped (set CHROME_PATH)");
    } else {
      const b = await launch(chrome);
      try {
        const page = await openPage(b.port, pathToFileURL(join(here, "..", "annotator.html")).href);
        const sessionText = readFileSync(join(a.out, "_session.json"), "utf8");
        await page.evaluate(`(async()=>{HPLCApp.clear(); await HPLCApp.loadSessionText(${JSON.stringify(sessionText)}); return true;})()`);
        await page.evaluate(EXPORT_B64 + ";1");
        // the browser must compute the same peaks as Node
        const bp = await page.evaluate("JSON.stringify(HPLCApp.results().traces.map(R=>R.peaks.map(p=>[p.id,p.start,p.end,p.area,p.areaPct,p.mw])))");
        const np = JSON.stringify(res.traces.map((R) => R.peaks.map((p) => [p.id, p.start, p.end, p.area, p.areaPct, p.mw])));
        if (bp !== np) throw new Error("browser and Node results differ");
        for (const f of raster) {
          const b64 = await page.evaluate(`__exp(${JSON.stringify(f === "tif" ? "tiff" : f)})`);
          put(name + (f === "png" ? ".png" : ".tif"), Buffer.from(b64, "base64"));
        }
        if (page.errors.length) console.error("page errors:", page.errors);
        page.close();
      } finally { await b.close(); }
    }
  }
  console.log(JSON.stringify({ out: resolve(a.out), written }));
}

main().catch((e) => { console.error("render failed: " + e.message); process.exit(1); });
