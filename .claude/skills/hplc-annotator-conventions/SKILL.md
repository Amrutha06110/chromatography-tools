---
name: hplc-annotator-conventions
description: Domain rules and accuracy invariants for the HPLC chromatogram annotator (integration, bounds, labels, units, sample-ID conventions). Use when changing peak detection, integration, annotation, or anything that prints numbers on a chromatogram.
---

# HPLC annotator conventions

## Data
- Input is a time (min) / intensity (AU) pair. Agilent exports are headerless 2-column CSV named like `*DAD1A*.csv`.
- Sample ID: first match of `(?<![A-Za-z])(AB[\s\-_]?\d+)` in the ancestor folder names, normalized (`AB-734` -> `AB734`). Fall back to the parent folder name.

## Numerics
- Smooth with Savitzky-Golay (HPLC: window 11, polyorder 3), detect peaks on the smoothed trace, and integrate the RAW trace.
- Peak bounds come from prominence bases. Overlapping neighbours split at the valley minimum between apexes.
- Area is trapezoidal in time units. Area % = area / sum of retained peak areas. Drop non-positive-area peaks.
- Bounds are stored in time units, never indices. Re-attach to the nearest peak after re-detection and warn if one is lost.
- If a bound crosses the apex, the peak is removed and the user is told.
- The baseline method (none, drop-to-min, linear, manual) is always recorded with the result.

## Invariants
- Labels, peak table, CSV, and export metadata come from the same peak objects.
- Exports use full-resolution data. Decimation is for display only and must preserve apices.
- Any change to integration logic requires regenerating the golden JSON and passing the Python/JS parity tests.

## MW calibration (SEC)
- log10(MW in kDa) as a polynomial (degree 1-3) in retention time, fitted to assigned standards.
  Larger standards elute first; assignments are stored as times, never peak indices.
- Every peak's MW comes from the same fit object; values outside the standards' time range are
  flagged as extrapolated (`*`), and no MW axis is drawn for a non-monotonic fit.

## In this repo
- Python oracle: `chromatography/core.py`. JS port: `annotator/src/core.js` (scipy-exact SG incl. its
  coefficient table `sgtable.js`, FMA emulation, `find_peaks`, prominences, pairwise trapezoid).
- Peak objects: `annotator/src/model.js` `compute()`; labels/CSV/table/provenance all read them.
- After any numeric change:
  `python annotator/tools/make_golden.py` → `node --test annotator/tests` → `pytest`.
- `annotator/cli.py` re-checks any session against `core.py` (exit 2 on a mismatch).
- Rebuild the page after editing `annotator/src/*`: `node annotator/build.mjs`.
