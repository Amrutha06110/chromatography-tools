"""Headless batch export for the Chromatogram Annotator, with an oracle check.

Renders a saved session (or raw CSV files) to PNG/TIFF/SVG/PDF and the
summary CSV using the *same* JavaScript the browser tool runs (Node for
SVG/PDF/CSV, headless Chrome for PNG/TIFF), then re-integrates every peak
with the Python reference implementation (chromatography/core.py) and fails
if any number disagrees.

Examples (from the repo root)::

    python annotator/cli.py --session my_run.hplc.json --out figs/
    python annotator/cli.py --session s.json --data-dir /data/run1 --formats tiff,pdf
    python annotator/cli.py --files tests/TestFile.CSV tests/TestFile2.CSV \\
        --set detection.min_height_pct=5 --set figure.width_mm=85 --out figs/

Requires Node >= 22 on PATH; PNG/TIFF also need Chrome or Chromium
(or CHROME_PATH). Exit status is non-zero if rendering or the check fails.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from chromatography.core import (  # noqa: E402
    GCChromatogram,
    HPLCChromatogram,
    IonChromatogram,
    Peak,
    SECChromatogram,
    fit_mw_calibration,
)

RENDER = ROOT / "annotator" / "tools" / "render.mjs"
CLASSES = {"HPLC": HPLCChromatogram, "GC": GCChromatogram, "SEC/GPC": SECChromatogram, "IC": IonChromatogram}
REL_TOL = 1e-9


def render(args: argparse.Namespace, out: pathlib.Path, dump: pathlib.Path) -> dict:
    node = shutil.which("node")
    if not node:
        raise SystemExit("node (>= 22) is required on PATH")
    cmd = [node, str(RENDER), "--out", str(out), "--formats", args.formats, "--dump-traces", str(dump)]
    if args.session:
        cmd += ["--session", str(args.session)]
    else:
        cmd += ["--files", ",".join(str(f) for f in args.files)]
    if args.data_dir:
        cmd += ["--data-dir", str(args.data_dir)]
    if args.name:
        cmd += ["--name", args.name]
    if args.chrome:
        cmd += ["--chrome", args.chrome]
    for s in args.set or []:
        cmd += ["--set", s]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.stderr.strip():
        print(proc.stderr.strip(), file=sys.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"render failed (exit {proc.returncode})")
    return json.loads(proc.stdout.strip().splitlines()[-1])


def _close(a: float, b: float) -> bool:
    return abs(a - b) <= REL_TOL * max(abs(a), abs(b), 1e-300)


def oracle_check(peaks_json: dict, traces: list[dict]) -> list[str]:
    """Compare the JS results with chromatography/core.py; return problems."""
    problems: list[str] = []
    det = peaks_json["detection"]
    cls = CLASSES.get(peaks_json.get("technique", "HPLC"), HPLCChromatogram)
    arrays = {t["id"]: t for t in traces}
    for tr in peaks_json["traces"]:
        name = tr["label"]
        arr = arrays[tr["id"]]
        t = np.asarray(arr["time"], float)
        y = np.asarray(arr["intensity"], float)

        # 1. auto peaks: same detection as core.py with the same parameters
        auto = [p for p in tr["peaks"] if p["auto"]]
        if auto:
            ch = cls(t, y)
            if det.get("smooth", True) and det.get("detect_on", "smoothed") != "raw":
                ch.smooth(window=det.get("window"), poly=det.get("polyorder"))
            sig = ch.smoothed if ch.smoothed is not None else ch.intensity
            ymax = float(np.nanmax(sig))
            mh = None if det.get("min_height_pct") is None else det["min_height_pct"] / 100 * ymax
            pr = None if det.get("prominence_pct") is None else det["prominence_pct"] / 100 * ymax
            ch.find_peaks(min_height=mh, prominence=pr, distance=det.get("distance"))
            ref = {int(p.position): (int(p.start), int(p.end)) for p in ch.peaks}
            for p in auto:
                got = ref.get(p["apex"])
                if got is None:
                    problems.append(f"{name}: auto peak at index {p['apex']} not found by core.py")
                elif got != (p["start"], p["end"]):
                    problems.append(f"{name}: peak {p['apex']} bounds {p['start']}..{p['end']} != core.py {got}")

        # 2. every peak: re-integrate the JS bounds/baselines with core.py
        if not tr["peaks"]:
            continue
        ch = cls(t, y)
        ch.peaks = [
            Peak(
                position=p["apex"], time=float(t[p["apex"]]), height=float(y[p["apex"]]),
                start=p["start"], end=p["end"], baseline=p["baseline"] or "none",
                baseline_points=[tuple(q) for q in p["baseline_points"]] if p.get("baseline_points") else None,
            )
            for p in tr["peaks"]
        ]
        ch.integrate_peaks()
        if len(ch.peaks) != len(tr["peaks"]):
            problems.append(f"{name}: core.py kept {len(ch.peaks)} peaks, JS {len(tr['peaks'])}")
            continue
        for js, py in zip(tr["peaks"], ch.peaks):
            if not _close(js["area"], py.area):
                problems.append(f"{name}: peak {js['id']} area {js['area']!r} != core.py {py.area!r}")
            if not _close(js["area_pct"], py.rel_area_pct):
                problems.append(f"{name}: peak {js['id']} area% {js['area_pct']!r} != core.py {py.rel_area_pct!r}")
    problems += mw_check(peaks_json)
    return problems


def mw_check(peaks_json: dict) -> list[str]:
    """Re-fit the MW calibration with core.py and compare every peak's MW."""
    cal = peaks_json.get("calibration")
    if not cal:
        return []
    problems: list[str] = []
    stds = cal["standards"]
    try:
        ref = fit_mw_calibration([s["rt_min"] for s in stds], [s["mw_kda"] for s in stds], cal["degree"])
    except ValueError as exc:
        if cal["fit"] is not None:
            problems.append(f"calibration: core.py refuses the fit ({exc}) but JS fitted one")
        return problems
    if cal["fit"] is None:
        return ["calibration: core.py fits the standards but JS did not"]
    if not _close(cal["fit"]["r2"], ref.r2):
        problems.append(f"calibration: R2 {cal['fit']['r2']!r} != core.py {ref.r2!r}")
    for tr in peaks_json["traces"]:
        for p in tr["peaks"]:
            want = float(ref(p["time"]))
            if p.get("mw_kda") is None or not _close(p["mw_kda"], want):
                problems.append(f"{tr['label']}: peak {p['id']} MW {p.get('mw_kda')!r} != core.py {want!r}")
            elif bool(p["mw_extrapolated"]) != bool(ref.extrapolated(p["time"])):
                problems.append(f"{tr['label']}: peak {p['id']} extrapolation flag differs from core.py")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--session", type=pathlib.Path, help="session JSON saved by the annotator")
    src.add_argument("--files", type=pathlib.Path, nargs="+", help="CSV files (default settings)")
    ap.add_argument("--data-dir", type=pathlib.Path, help="where to find CSVs a session does not embed (matched by sha256)")
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--formats", default="png,tiff,svg,pdf,csv")
    ap.add_argument("--name", help="output base name (default: session figure name or 'chromatogram')")
    ap.add_argument("--set", action="append", metavar="PATH=VALUE", help="override a session setting, e.g. figure.dpi=300")
    ap.add_argument("--chrome", help="Chrome/Chromium executable for PNG/TIFF")
    ap.add_argument("--no-check", action="store_true", help="skip the core.py oracle check")
    ap.add_argument("--keep-internal", action="store_true", help="keep _peaks.json and _session.json in --out")
    args = ap.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        dump = pathlib.Path(tmp) / "traces.json"
        result = render(args, args.out, dump)
        peaks = json.loads((args.out / "_peaks.json").read_text())
        status = 0
        if not args.no_check:
            problems = oracle_check(peaks, json.loads(dump.read_text()))
            if problems:
                print("ORACLE CHECK FAILED:", *problems, sep="\n  ", file=sys.stderr)
                status = 2
            else:
                n = sum(len(t["peaks"]) for t in peaks["traces"])
                extra = " incl. MW calibration" if peaks.get("calibration") else ""
                print(f"oracle check: {n} peaks match chromatography/core.py{extra} (rel tol {REL_TOL:g})")
    if not args.keep_internal:
        for f in ("_peaks.json", "_session.json"):
            (args.out / f).unlink(missing_ok=True)
    for f in result["written"]:
        if args.keep_internal or not f.startswith("_"):
            print(args.out / f)
    return status


if __name__ == "__main__":
    sys.exit(main())
