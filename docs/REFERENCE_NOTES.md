# Reference notes: what the annotator keeps from the Streamlit app, and what it changes

Source read: `README.md`, `docs/USER_GUIDE.md`, `docs/screenshots/*`, `chromatography/core.py`,
`app.py`, `tests/*.py`, `tests/TestFile.CSV`, `tests/TestFile2.CSV`.
Baseline: on branch `main` at `03f406b`, `pytest` passes 135 tests (Python 3.12, numpy 2.5, scipy 1.18).

## How the Streamlit app actually computes a result

`app.py` builds one `HPLCChromatogram` (or GC/SEC/IC) per file and runs, in order:

1. `read_two_col_csv`: `pd.read_csv(header=None)`, first two columns, `pd.to_numeric(errors="coerce")`, `dropna()`.
   Both test files are plain ASCII, 4 801 rows, strictly increasing time, no header.
2. `smooth()`: `savgol_filter(intensity, window, polyorder)` with scipy's default `mode="interp"`,
   only if `len >= window` and `window` is odd; otherwise `smoothed = intensity.copy()`.
   Defaults: HPLC 11/3, GC 7/3, SEC 15/3, IC 15/3.
3. `find_peaks(min_height=pct/100 * max(smoothed))`. **The app's slider defaults to 10 %**, while
   `core.py`'s own default is `default_min_height_frac` (5 % for HPLC/GC/SEC, 8 % for IC).
   `prominence = 0.01 * max(smoothed)`, `distance = max(3, n // 100)`, detection on the smoothed trace.
   Bounds = scipy `left_bases`/`right_bases`, clamped to `[0, n-2]` / `[start+1, n-1]`; where
   `end[k] >= start[k+1]` both are set to `argmin(y[apex_k : apex_{k+1}+1])` (first minimum).
4. Manual overrides from `st.session_state.manual_bounds[(filename, peak_time)]` →
   `set_manual_bounds(peak_time, left_time=…, right_time=…)`: the nearest peak gets
   `start = searchsorted(time, left_time)` (left side), likewise `end`; if `start >= apex` or
   `end <= apex` the peak is dropped.
5. `integrate_peaks()`: `np.trapezoid(raw[s:e+1], time[s:e+1])` from y = 0; peaks with
   area ≤ 0, < 2 points or NaN are dropped; `rel_area_pct = area / Σ area * 100` over retained peaks.

Results with app defaults (10 %): TestFile → one peak at 17.582 min (100 %); TestFile2 → one peak at
16.471 min (100 %). With the core default (5 %): TestFile → 15.255 (7.69 %) and 17.582 (92.31 %),
split at index 2406; TestFile2 → 10.937 (12.53 %) and 16.471 (87.47 %), split at 2233.

## Keep (preserved and covered by parity tests)

| Area | Behaviour kept | Where verified |
|---|---|---|
| Input | Headerless 2-column CSV, numeric coercion, NaN rows dropped. Superset: header lines, `;`/tab/whitespace delimiters, UTF-8/UTF-16 BOM. | `annotator/tests/io.test.js` |
| Folders | Recursive `*DAD1A*.csv` (case-insensitive stem match), AB regex `(?<![A-Za-z])(AB[\s\-_]?\d+)` on ancestor folders nearest-first, normalised to `AB734`, fallback = parent folder name; several folders can be added; editable nicknames. | `io.test.js` mirrors `tests/test_ab_number_extraction.py` / `test_multi_folder.py` cases |
| Smoothing | Savitzky–Golay with scipy `mode="interp"` edges, technique defaults. | golden vs scipy, 1e-9 |
| Detection | `find_peaks(height, prominence=1 % max, distance=max(3, n//100))` on the smoothed trace, prominence bases, valley split. | golden parity (indices exact) |
| Integration | Trapezoid of the **raw** trace, drop area ≤ 0 / < 2 points, area % over retained peaks. | golden parity (1e-9 rel.) |
| Manual bounds | Left-of-apex click sets left bound, right-of-apex sets right; bounds that no longer straddle the apex remove the peak; overlay "link traces" applies one click to the nearest peak of every trace (now a toggle). | golden cases + `peaks.test.js` |
| Techniques | HPLC (primary), GC, SEC/GPC, IC presets with the same axis labels and smoothing defaults. | `core.test.js` |
| Look | Viridis-derived palette (kept as the "Viridis (legacy)" option with the same `_color_palette` stepping), shaded integration regions with alternating alpha 0.25 / 0.12, labels `t=17.58, 100.0%`, upward collision nudge. | visual QA |

## Change (weaknesses fixed)

1. **Laggy reruns → client-side, instant.** All numerics run in the browser (`core.js`, a port of
   `core.py`). Parameter changes re-detect in a few ms for 4.8 k points; dragging a bound only
   re-integrates that trace. Display traces are min/max decimated per pixel column.
2. **Fragile `(filename, float peak_time)` keys → stable peak records.** Each edited peak gets a
   record `{id, anchor_time, left_time, right_time, …}` with bounds in **minutes**. After every
   re-detection a record re-attaches to the nearest detected apex (one-to-one, inside its bounds or
   within a tolerance). A record that matches nothing is listed under "Unmatched edits" with a
   visible warning and is kept (not silently dropped), so changing parameters back restores it.
3. **No baseline → per-peak baseline method.** `none` (parity default), `drop` (horizontal line at
   the lower of the two bound intensities), `linear` (line between the two bound points), `manual`
   (user baseline points, piecewise linear). Area = ∫(raw − baseline). The method appears in the
   peak table, the summary CSV and every export's metadata. `core.py` gains the same methods
   (default unchanged) so Python remains the oracle.
4. **Height slider only → full detection panel.** Min height (% of max), prominence (% of max), min
   distance (points, or auto), smoothing window, polyorder, smoothing on/off and detect on
   raw/smoothed.
5. **Pixel-only Kaleido export, no TIFF → physical sizes.** Width/height in mm or inches, DPI, journal
   presets (85 / 114 / 180 mm), PNG, TIFF (own encoder with resolution tags), SVG, and vector PDF
   (own PDF writer). All four come from one scene.
6. **Immovable labels, no undo, no session.** Labels use a template with per-peak overrides, are
   draggable (leader line), auto-avoid collisions, and peaks can be named. Every edit is undoable;
   sessions save/load as versioned JSON.
7. **Overlay can't offset/normalise → per-figure normalisation (raw, % of max, % of a selected peak)
   and a vertical offset (stacked overlay).** Normalisation affects display only; numbers on labels
   always come from the raw integration.

## Intentionally different from the Streamlit app

- Default min height is **10 %** (the app's slider default), not core's 5 %. Both are parity-tested.
- Peak labels sit above the plotted (raw) trace apex rather than at the smoothed height + 4 % of max.
- "Separate panels" is a vertical stack sharing one time axis (journal style), not a 2-column grid.
- A peak removed by crossing bounds is reported in a notice and can be restored with undo, rather
  than disappearing silently.
- The figure on screen is the export: the editing surface is drawn at the export size, so what you
  see is the crop, fonts and line widths you get.
- Folder scanning is a browser folder picker (`webkitdirectory`) or drag-drop of a folder, not a
  native macOS dialog; the browser exposes relative paths inside the chosen folder, so the AB number
  must be in the chosen folder or below it (the chosen folder's own name is included).
