"""Generate golden JSON from the Python oracle (chromatography/core.py + scipy).

The JS port (annotator/src/core.js) must reproduce these results:
peak count, apex/bound indices exactly, areas and area % to 1e-9 relative,
and Savitzky-Golay output to 1e-9.

Run from the repo root:  python annotator/tools/make_golden.py
Check freshness:         python annotator/tools/make_golden.py --check
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np
import pandas as pd
import scipy
from scipy.signal import savgol_filter

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from chromatography.core import (  # noqa: E402
    MW_STANDARD_KITS,
    GCChromatogram,
    HPLCChromatogram,
    IonChromatogram,
    SECChromatogram,
    fit_mw_calibration,
)

OUT = ROOT / "annotator" / "golden" / "parity.json"
CLASSES = {"HPLC": HPLCChromatogram, "GC": GCChromatogram, "SEC/GPC": SECChromatogram, "IC": IonChromatogram}
FILES = {"TestFile": "tests/TestFile.CSV", "TestFile2": "tests/TestFile2.CSV"}


def read_two_col_csv(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    """Same as app.read_two_col_csv."""
    df = pd.read_csv(path, header=None)
    df = df.iloc[:, :2]
    df.columns = ["time", "intensity"]
    df = df.apply(pd.to_numeric, errors="coerce").dropna()
    return df["time"].to_numpy(float), df["intensity"].to_numpy(float)


def run_case(t, y, case):
    cls = CLASSES[case.get("technique", "HPLC")]
    ch = cls(t, y)
    sm = case.get("smooth", "default")
    if sm == "default":
        ch.smooth()
    elif sm is not False:
        ch.smooth(window=sm[0], poly=sm[1])
    sig = ch.smoothed if ch.smoothed is not None else ch.intensity
    ymax = float(np.nanmax(sig)) if len(sig) else float("nan")
    p = case.get("params", {})
    mh = None if p.get("minHeightPct") is None else (p["minHeightPct"] / 100) * ymax
    pr = None if p.get("prominencePct") is None else (p["prominencePct"] / 100) * ymax
    ch.find_peaks(min_height=mh, prominence=pr, distance=p.get("distance"))
    removed = 0
    for m in case.get("manual", []):
        if not ch.peaks:
            break
        before = len(ch.peaks)
        ch.set_manual_bounds(m["peak_time"], left_time=m.get("left"), right_time=m.get("right"))
        removed += before - len(ch.peaks)
    bl = case.get("baseline")
    if bl:
        for i, pk in enumerate(ch.peaks):
            pk.baseline = bl["method"]
            if bl.get("points"):
                pk.baseline_points = [tuple(q) for q in bl["points"][i]] if i < len(bl["points"]) else None
    if ch.peaks:
        ch.integrate_peaks()
    return {
        "removed": removed,
        "peaks": [
            {
                "apex": int(pk.position), "start": int(pk.start), "end": int(pk.end),
                "time": float(pk.time), "height": float(pk.height),
                "area": float(pk.area), "rel_area_pct": float(pk.rel_area_pct),
                "baseline": pk.baseline,
            }
            for pk in ch.peaks
        ],
    }


def synthetic():
    t = np.round(np.arange(0, 20, 0.01), 10)
    g = lambda mu, s, a: a * np.exp(-((t - mu) ** 2) / (2 * s ** 2))  # noqa: E731
    rng = np.random.default_rng(42)
    sets = {
        "single": (t, g(8, 0.3, 10) + 0.02 + 1e-3 * t),
        "overlap": (t, g(8, 0.35, 10) + g(9.0, 0.3, 6) + 0.01 + 1e-3 * t),
        # Exactly flat tails: the smoothed edge samples differ only by rounding,
        # so prominence bases there are ambiguous (see tie_tolerant below).
        "flat_tails": (t, g(8, 0.3, 10) + 0.02),
        "triple_noisy": (t, g(5, 0.2, 3) + g(10, 0.4, 8) + g(10.9, 0.25, 4) + rng.normal(0, 0.05, t.size) + 0.1 * t / 20),
        "flat": (t, np.zeros_like(t)),
        "plateau": (np.arange(30.0), np.array([0, 1, 2, 5, 5, 5, 2, 1, 0, 0, 1, 3, 3, 1, 0, 0, 0, 2, 4, 4, 4, 4, 2, 0, 0, 1, 0, 0, 0, 0], float)),
        "short5": (np.arange(5.0) * 0.1, np.array([0, 1, 3, 1, 0], float)),
        "short2": (np.array([0.0, 0.1]), np.array([1.0, 2.0])),
        "negative_dip": (t, g(6, 0.3, 5) - g(12, 0.3, 4) + 0.5 + 1e-3 * t),
    }
    return {k: (np.asarray(a, float), np.asarray(b, float)) for k, (a, b) in sets.items()}


def savgol_uses_fma() -> bool:
    """Detect whether scipy's correlate1d loop is FMA-contracted on this platform."""
    from fractions import Fraction

    from scipy.signal import savgol_coeffs

    rng = np.random.default_rng(1)
    y = rng.normal(size=64)
    c = savgol_coeffs(11, 3)[::-1]
    ref = savgol_filter(y, 11, 3)
    hits = 0
    for i in range(5, 59):
        v = y[i + 5] * c[10]
        for jj in range(-5, 5):
            v = float(Fraction(y[i + jj]) * Fraction(c[5 + jj]) + Fraction(v))
        hits += v == ref[i]
    return bool(hits == 54)


def calibration_cases():
    """MW calibration (log10 MW vs retention time) cases for the JS port."""
    kit = [m for _, m in MW_STANDARD_KITS["biorad-gfs"][1]]
    sets = [
        ("biorad-a", [8.6, 10.9, 12.8, 14.3, 17.9], kit),
        ("biorad-b", [9.137, 11.482, 13.905, 15.261, 19.004], kit),
        ("biorad-4", [9.137, 11.482, 13.905, 15.261], kit[:4]),
        ("two-points", [10.0, 15.0], [150.0, 15.0]),
        ("exact-line", [5.0, 7.5, 10.0, 12.5], [10 ** (4 - 0.25 * t) for t in [5.0, 7.5, 10.0, 12.5]]),
        ("non-monotonic", [8.0, 9.0, 13.0, 14.0, 15.0], [670.0, 158.0, 300.0, 17.0, 1.35]),
        ("duplicate-times", [10.0, 10.0, 12.0], [100.0, 90.0, 10.0]),
    ]
    out = []
    for name, t, m in sets:
        for deg in (1, 2, 3):
            case = {"id": f"{name}/deg{deg}", "times": t, "mw_kda": m, "degree": deg}
            try:
                c = fit_mw_calibration(t, m, deg)
            except ValueError as exc:
                case["expected"] = {"error": str(exc)}
            else:
                grid = np.linspace(min(t) - 1.0, max(t) + 1.0, 9)
                case["expected"] = {
                    "coefficients": list(c.coefficients), "r2": c.r2, "residual_pct": list(c.residual_pct),
                    "t_min": c.t_min, "t_max": c.t_max, "monotonic": c.monotonic,
                    "grid": grid.tolist(), "log_mw": [float(v) for v in c.log_mw(grid)],
                }
            out.append(case)
    return out


def build():
    data = {k: read_two_col_csv(ROOT / v) for k, v in FILES.items()}
    syn = synthetic()
    out = {
        "generator": "annotator/tools/make_golden.py",
        "numpy": np.__version__, "scipy": scipy.__version__,
        "savgol_fma": savgol_uses_fma(),
        "files": FILES,
        "synthetic": {k: {"time": a.tolist(), "intensity": b.tolist()} for k, (a, b) in syn.items()},
        "savgol": [],
        "cases": [],
        "calibration": calibration_cases(),
        "kits": {k: {"title": v[0], "standards": [list(x) for x in v[1]]} for k, v in MW_STANDARD_KITS.items()},
    }
    # --- Savitzky-Golay vs scipy (mode="interp") ---
    for src, (w, p) in [("TestFile", (11, 3)), ("TestFile", (7, 3)), ("TestFile", (15, 3)), ("TestFile2", (11, 3)),
                        ("TestFile2", (21, 4)), ("TestFile2", (5, 2))]:
        out["savgol"].append({"data": {"file": src}, "window": w, "polyorder": p,
                              "expected": savgol_filter(data[src][1], w, p).tolist()})
    for src, (w, p) in [("short5", (5, 2)), ("short5", (5, 0)), ("short5", (3, 1)), ("plateau", (11, 3)),
                        ("triple_noisy", (31, 5)), ("triple_noisy", (9, 8))]:
        out["savgol"].append({"data": {"synthetic": src}, "window": w, "polyorder": p,
                              "expected": savgol_filter(syn[src][1], w, p).tolist()})

    # --- detection / integration cases ---
    cases = []
    for src in FILES:
        cases += [
            {"id": f"{src}/core-default", "data": {"file": src}},
            {"id": f"{src}/app-default-10pct", "data": {"file": src}, "params": {"minHeightPct": 10}},
            {"id": f"{src}/raw-detect-5pct", "data": {"file": src}, "smooth": False, "params": {"minHeightPct": 5}},
            {"id": f"{src}/sensitive", "data": {"file": src}, "params": {"minHeightPct": 0.5, "prominencePct": 0.2, "distance": 10}},
            {"id": f"{src}/strict", "data": {"file": src}, "params": {"minHeightPct": 2, "prominencePct": 5, "distance": 200}},
            {"id": f"{src}/window21", "data": {"file": src}, "smooth": [21, 4], "params": {"minHeightPct": 1}},
        ]
        for tech in ["GC", "SEC/GPC", "IC"]:
            cases.append({"id": f"{src}/{tech}-default", "data": {"file": src}, "technique": tech})
            cases.append({"id": f"{src}/{tech}-10pct", "data": {"file": src}, "technique": tech, "params": {"minHeightPct": 10}})
        for m in ["drop", "linear"]:
            cases.append({"id": f"{src}/baseline-{m}", "data": {"file": src}, "baseline": {"method": m}})
    cases += [
        {"id": "TestFile/manual-left", "data": {"file": "TestFile"}, "manual": [{"peak_time": 17.58, "left": 16.0}]},
        {"id": "TestFile/manual-right", "data": {"file": "TestFile"}, "manual": [{"peak_time": 17.58, "right": 20.0}]},
        {"id": "TestFile/manual-both", "data": {"file": "TestFile"}, "manual": [{"peak_time": 15.2, "left": 14.0, "right": 16.0}]},
        {"id": "TestFile/manual-remove", "data": {"file": "TestFile"}, "manual": [{"peak_time": 17.58, "left": 18.0}]},
        {"id": "TestFile/manual-remove-right", "data": {"file": "TestFile"}, "manual": [{"peak_time": 15.25, "right": 15.0}]},
        {"id": "TestFile/manual-sequence", "data": {"file": "TestFile"}, "params": {"minHeightPct": 10},
         "manual": [{"peak_time": 17.58, "left": 13.3}, {"peak_time": 17.58, "right": 25.123456}]},
        {"id": "TestFile2/manual-between-samples", "data": {"file": "TestFile2"},
         "manual": [{"peak_time": 16.47, "left": 15.00333, "right": 19.987}]},
        {"id": "TestFile/manual-baseline", "data": {"file": "TestFile"},
         "baseline": {"method": "manual", "points": [[[9.0, 0.05], [15.9, 1.0]], [[15.9, 1.0], [22.0, 0.6], [32.0, 0.2]]]}},
    ]
    for k in syn:
        if k == "flat_tails":
            cases.append({"id": "syn/flat_tails", "data": {"synthetic": k}, "tie_tolerant": True})
            continue
        cases.append({"id": f"syn/{k}", "data": {"synthetic": k}})
        cases.append({"id": f"syn/{k}/10pct", "data": {"synthetic": k}, "params": {"minHeightPct": 10}})
    cases.append({"id": "syn/overlap/linear", "data": {"synthetic": "overlap"}, "baseline": {"method": "linear"}})
    cases.append({"id": "syn/triple_noisy/drop", "data": {"synthetic": "triple_noisy"}, "params": {"minHeightPct": 2}, "baseline": {"method": "drop"}})
    cases.append({"id": "syn/triple_noisy/w9p8", "data": {"synthetic": "triple_noisy"}, "smooth": [9, 8], "params": {"minHeightPct": 2}})

    for c in cases:
        if "file" in c["data"]:
            t, y = data[c["data"]["file"]]
        else:
            t, y = syn[c["data"]["synthetic"]]
        try:
            c["expected"] = run_case(t, y, c)
        except Exception as exc:  # recorded so JS can assert the same refusal
            c["expected"] = {"error": type(exc).__name__ + ": " + str(exc)}
        out["cases"].append(c)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="fail if the committed golden is stale")
    args = ap.parse_args()
    out = build()
    text = json.dumps(out, indent=None, separators=(",", ":"), sort_keys=False)
    if args.check:
        old = json.loads(OUT.read_text())
        new = json.loads(text)
        for k in ("numpy", "scipy", "savgol_fma"):
            old.pop(k, None)
            new.pop(k, None)
        if old != new:
            print("golden/parity.json is stale: run python annotator/tools/make_golden.py")
            return 1
        print("golden up to date")
        return 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(text + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(out['cases'])} cases, {len(out['savgol'])} savgol arrays, "
          f"{len(out['calibration'])} calibration fits")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
