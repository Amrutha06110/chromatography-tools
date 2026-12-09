"""End-to-end export QA for the Chromatogram Annotator (pytest).

Drives annotator/cli.py, which renders with the same JavaScript as the
browser tool (Node + headless Chrome) and re-integrates every peak with
chromatography/core.py. Checks the figure-export invariants from
docs/SPEC.md on the actual files:

* 85 mm at 600 DPI -> PNG/TIFF 2008 +- 1 px wide with 600 DPI tags and the
  provenance description (invariant 5);
* SVG/PDF are vector: no raster images, labels extractable as text
  (invariant 6), and SVG label text == summary CSV labels (invariant 2);
* an edited session (manual peak, moved bound, manual baseline, removed
  peak) and the plain defaults both pass the core.py oracle check;
* golden parity data is fresh (make_golden.py --check).

Skips if Node is missing; raster checks skip if Chrome/Chromium is missing.
"""

from __future__ import annotations

import csv
import io
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
CLI = ROOT / "annotator" / "cli.py"
NODE = shutil.which("node")
CHROME_PATHS = [
    os.environ.get("CHROME_PATH"),
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "/usr/bin/google-chrome", "/usr/bin/chromium", "/usr/bin/chromium-browser",
]
CHROME = next((p for p in CHROME_PATHS if p and os.path.exists(p)), None)

pytestmark = pytest.mark.skipif(NODE is None, reason="node is required")

EDITED_SESSION_JS = r"""
const M = require(process.argv[1] + "/annotator/src/model.js"), fs = require("fs");
const root = process.argv[1];
const doc = M.defaultDoc();
doc.detection.min_height_pct = 5;
Object.assign(doc.figure, { width_mm: 85, height_mm: 60, dpi: 600, name: "edited" });
const ds = {};
for (const f of ["TestFile", "TestFile2"]) {
  const d = M.makeDataset(new Uint8Array(fs.readFileSync(root + "/tests/" + f + ".CSV")), f + ".CSV", "tests/" + f + ".CSV");
  ds[M.addTrace(doc, d, f)] = d;
}
const [a, b] = doc.traces;
a.peaks.push(M.normalizeRecord({ id: "pk_e1", anchor_time: 17.58, right_time: 21.0, baseline: "manual", baseline_points: [[16.0, 0.2], [21.0, 0.05]], name: "Main" }));
a.peaks.push(M.normalizeRecord({ id: "pk_m1", anchor_time: 12.98, left_time: 12.90, right_time: 13.10, manual: true }));
b.peaks.push(M.normalizeRecord({ id: "pk_r1", anchor_time: 10.94, removed: true }));
b.peaks.push(M.normalizeRecord({ id: "pk_l1", anchor_time: 16.47, baseline: "linear", label: "{name}{rt:.3f} min" , name: "B " }));
process.stdout.write(M.serialize(doc, ds, "2026-01-01T00:00:00Z"));
"""


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(CLI), *args], capture_output=True, text=True, cwd=ROOT)


@pytest.fixture(scope="module")
def default_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("default")
    fmts = "png,tiff,svg,pdf,csv" if CHROME else "svg,pdf,csv"
    r = run_cli("--files", "tests/TestFile.CSV", "tests/TestFile2.CSV", "--out", str(out), "--formats", fmts,
                "--set", "detection.min_height_pct=5", "--set", "figure.width_mm=85",
                "--set", "figure.height_mm=60", "--set", "figure.dpi=600")
    assert r.returncode == 0, r.stderr
    assert "oracle check: 4 peaks match" in r.stdout
    return out


@pytest.fixture(scope="module")
def edited_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("edited")
    sess = out / "edited.hplc.json"
    js = subprocess.run([NODE, "-e", EDITED_SESSION_JS, str(ROOT)], capture_output=True, text=True, check=True)
    sess.write_text(js.stdout)
    fmts = "png,tiff,svg,pdf,csv" if CHROME else "svg,pdf,csv"
    r = run_cli("--session", str(sess), "--out", str(out), "--formats", fmts, "--keep-internal")
    assert r.returncode == 0, r.stderr
    return out


def csv_labels(path: pathlib.Path) -> list[str]:
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8"))))
    return [r["label"] for r in rows]


def svg_label_texts(path: pathlib.Path) -> list[str]:
    root = ET.parse(path).getroot()
    ns = "{http://www.w3.org/2000/svg}"
    out = []
    for g in root.iter(ns + "g"):
        if g.get("data-role") == "labels":
            out += ["".join(t.itertext()) for t in g.iter(ns + "text")]
    return out


# ---------------------------------------------------------------- oracle

def test_edited_session_matches_core_py(edited_out):
    peaks = json.loads((edited_out / "_peaks.json").read_text())
    a, b = peaks["traces"]
    by_id = {p["id"]: p for p in a["peaks"]}
    assert by_id["pk_e1"]["baseline"] == "manual" and by_id["pk_m1"]["manual"]
    assert all(p["id"] != "pk_r1" for p in b["peaks"])  # removed peak stays removed
    assert any(p["baseline"] == "linear" for p in b["peaks"])
    # cli exited 0, so every area / area% matched core.py to 1e-9 relative


def test_cli_fails_when_numbers_disagree(tmp_path, edited_out):
    sys.path.insert(0, str(ROOT / "annotator"))
    import cli  # noqa: PLC0415

    peaks = json.loads((edited_out / "_peaks.json").read_text())
    peaks["traces"][0]["peaks"][0]["area"] *= 1 + 1e-6
    traces = [{"id": t["id"], "time": [], "intensity": []} for t in peaks["traces"]]
    sess = json.loads((edited_out / "_session.json").read_text())
    # rebuild arrays from the embedded CSVs via the renderer dump
    dump = tmp_path / "t.json"
    subprocess.run([NODE, str(ROOT / "annotator/tools/render.mjs"), "--session", str(edited_out / "_session.json"),
                    "--out", str(tmp_path), "--formats", "csv", "--dump-traces", str(dump)], check=True, capture_output=True)
    traces = json.loads(dump.read_text())
    problems = cli.oracle_check(peaks, traces)
    assert len(problems) == 1 and "area" in problems[0], problems
    assert sess["schema"] == "hplc-annotator/session"


# ---------------------------------------------------------------- raster

@pytest.mark.skipif(CHROME is None, reason="Chrome/Chromium not found")
@pytest.mark.parametrize("fname", ["chromatogram.png", "chromatogram.tif"])
def test_raster_size_dpi_and_description(default_out, fname):
    Image = pytest.importorskip("PIL.Image")
    im = Image.open(default_out / fname)
    assert abs(im.size[0] - 2008) <= 1, im.size          # 85 mm * 600 / 25.4
    assert abs(im.size[1] - 1417) <= 1, im.size          # 60 mm
    dpi = im.info.get("dpi")
    assert dpi and all(abs(d - 600) < 0.01 for d in dpi), dpi
    desc = im.tag_v2.get(270) if fname.endswith(".tif") else im.info.get("Description")
    assert desc and "TestFile.CSV" in desc and "sha256" in desc.lower()
    if fname.endswith(".tif"):
        assert im.tag_v2.get(296) == 2                      # ResolutionUnit = inch
        assert im.mode in ("RGB", "RGBA")
    # the figure is not blank: dark curve/axis pixels exist
    lo = im.convert("L").getextrema()[0]
    assert lo < 60


@pytest.mark.skipif(CHROME is None, reason="Chrome/Chromium not found")
def test_raster_edited_session(edited_out):
    Image = pytest.importorskip("PIL.Image")
    im = Image.open(edited_out / "edited.tif")
    assert abs(im.size[0] - 2008) <= 1 and im.info["dpi"] == (600.0, 600.0)


# ---------------------------------------------------------------- vector

@pytest.mark.parametrize("which", ["default", "edited"])
def test_svg_is_vector_and_labels_equal_csv(which, default_out, edited_out):
    out, name = (default_out, "chromatogram") if which == "default" else (edited_out, "edited")
    svg = (out / f"{name}.svg").read_text(encoding="utf-8")
    assert "<image" not in svg and "data:image" not in svg
    root = ET.fromstring(svg)
    assert root.get("width").endswith("mm") and root.get("height").endswith("mm")
    assert "provenance" in svg
    labels = svg_label_texts(out / f"{name}.svg")
    assert sorted(labels) == sorted(csv_labels(out / f"{name}_peaks.csv"))
    assert len(labels) >= 3


@pytest.mark.parametrize("which", ["default", "edited"])
def test_pdf_is_vector_with_extractable_labels(which, default_out, edited_out):
    pypdf = pytest.importorskip("pypdf")
    out, name = (default_out, "chromatogram") if which == "default" else (edited_out, "edited")
    reader = pypdf.PdfReader(str(out / f"{name}.pdf"))
    assert len(reader.pages) == 1
    page = reader.pages[0]
    assert not page.images
    w_mm, h_mm = (float(v) * 25.4 / 72 for v in page.mediabox[2:])
    assert abs(w_mm - 85) < 0.01 and abs(h_mm - 60) < 0.01
    text = re.sub(r"\s+", " ", page.extract_text())
    for lab in csv_labels(out / f"{name}_peaks.csv"):
        assert lab in text, (lab, text)
    assert "HPLCProvenance" in str(reader.trailer["/Info"].keys()) or reader.metadata.subject


def test_csv_numbers_round_trip(default_out):
    rows = list(csv.DictReader(io.StringIO((default_out / "chromatogram_peaks.csv").read_text())))
    assert [r["nickname"] for r in rows].count("TestFile") == 2
    for tr in ("TestFile", "TestFile2"):
        pct = sum(float(r["area_pct"]) for r in rows if r["nickname"] == tr)
        assert abs(pct - 100) < 1e-9


# ---------------------------------------------------------------- MW calibration

SEC_SESSION_JS = r"""
const M = require(process.argv[1] + "/annotator/src/model.js");
const t = Array.from({length: 6251}, (_, i) => +(i * 0.004).toFixed(4));
const g = (x, mu, s, a) => a * Math.exp(-((x - mu) ** 2) / (2 * s * s));
const std = t.map(x => 0.3 + g(x, 8.62, .22, 38) + g(x, 11.35, .25, 62) + g(x, 13.45, .24, 55) + g(x, 15.02, .22, 47) + g(x, 18.9, .2, 30));
const smp = t.map(x => 0.4 + g(x, 10.6, .3, 6) + g(x, 12.95, .28, 85) + g(x, 19.8, .25, 4));
const doc = M.defaultDoc();
doc.detection.min_height_pct = 3; doc.view.mode = "stacked";
doc.labels.template = "{mw:.0f} kDa{mw_flag}, {area_pct:.1f}%";
Object.assign(doc.figure, {width_mm: 85, height_mm: 90, dpi: 600, name: "sec"});
const ds = {};
for (const [name, y, nick] of [["BioRad_std_DAD1A.csv", std, "Bio-Rad std"], ["AB734_SEC_DAD1A.csv", smp, "AB734"]]) {
  const d = M.makeDataset(new TextEncoder().encode(t.map((x, i) => x + "," + y[i].toFixed(5)).join("\n")), name, name);
  ds[M.addTrace(doc, d, nick)] = d;
}
Object.assign(doc.calibration, {enabled: true, trace: doc.traces[0].id, mw_axis: true});
M.autoAssignStandards(doc, M.compute(doc, ds));
process.stdout.write(M.serialize(doc, ds, "2026-01-01T00:00:00Z"));
"""


@pytest.fixture(scope="module")
def sec_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("sec")
    sess = out / "sec.hplc.json"
    js = subprocess.run([NODE, "-e", SEC_SESSION_JS, str(ROOT)], capture_output=True, text=True, check=True)
    sess.write_text(js.stdout)
    fmts = "png,svg,pdf,csv" if CHROME else "svg,pdf,csv"
    r = run_cli("--session", str(sess), "--out", str(out), "--formats", fmts)
    assert r.returncode == 0, r.stderr
    assert "incl. MW calibration" in r.stdout
    return out


def test_mw_calibration_exports(sec_out):
    rows = list(csv.DictReader(io.StringIO((sec_out / "sec_peaks.csv").read_text(encoding="utf-8"))))
    assert all(r["mw_kda"] for r in rows)
    sample = [r for r in rows if r["nickname"] == "AB734"]
    assert [r["mw_extrapolated"] for r in sample] == ["0", "0", "1"]   # 19.8 min is past vitamin B12
    stds = [r["standard"] for r in rows if r["nickname"] == "Bio-Rad std"]
    assert stds[0].startswith("Thyroglobulin") and stds[-1] == "Vitamin B12"
    cal = (sec_out / "sec_calibration.csv").read_text(encoding="utf-8")
    assert cal.startswith("standard,mw_kda,used,rt_min,fitted_mw_kda,residual_pct,status")
    assert "\nkit,Bio-Rad gel filtration standard\n" in cal and "\ndegree,1\n" in cal
    # MW labels and the MW axis are real text in SVG and PDF, equal to the CSV
    labels = svg_label_texts(sec_out / "sec.svg")
    assert sorted(labels) == sorted(r["label"] for r in rows)
    assert any(lab.startswith("1 kDa*") for lab in labels)
    svg = (sec_out / "sec.svg").read_text(encoding="utf-8")
    assert ">MW (kDa)<" in svg and "&quot;calibration&quot;:{&quot;model&quot;" in svg
    pypdf = pytest.importorskip("pypdf")
    text = pypdf.PdfReader(str(sec_out / "sec.pdf")).pages[0].extract_text()
    assert "MW (kDa)" in text
    for r in rows:
        assert r["label"] in text


@pytest.mark.skipif(CHROME is None, reason="Chrome/Chromium not found")
def test_mw_calibration_raster(sec_out):
    Image = pytest.importorskip("PIL.Image")
    im = Image.open(sec_out / "sec.png")
    assert abs(im.size[0] - 2008) <= 1
    assert "MW calibration" in im.info.get("Description", "")


# ---------------------------------------------------------------- golden

def test_golden_parity_data_is_fresh():
    r = subprocess.run([sys.executable, str(ROOT / "annotator/tools/make_golden.py"), "--check"],
                       capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stdout + r.stderr
