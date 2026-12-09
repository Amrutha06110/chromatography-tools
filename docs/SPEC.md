# HPLC Chromatogram Annotator: specification

Status: v1 design, branch `annotator`. Companion: `docs/REFERENCE_NOTES.md`.

## 1. Deliverable and layout

One self-contained page, `annotator/annotator.html`, works double-clicked offline and as a Claude
artifact. It is **built** from small DOM-free modules so the numerics and renderers can be tested in
Node and reused by the headless CLI:

```
annotator/
  src/
    core.js        port of chromatography/core.py (SG, find_peaks, bounds, trapezoid, baselines, presets)
    io.js          CSV parsing (superset), DAD1A / AB-number conventions, sha256
    model.js       session document, peak records, re-attachment, results (the "peak objects")
    format.js      Python-compatible number formatting, label templates
    fonts.js       Helvetica / Times AFM advance widths (text measurement for every backend)
    scene.js       data + params + annotations -> scene (layout, ticks, labels, collision avoidance)
    svg.js         scene -> SVG string
    pdf.js         scene -> PDF bytes (hand-written writer, standard-14 fonts, vector only)
    raster.js      TIFF encoder, PNG chunk writer (pHYs, tEXt), CRC32
    app.js, app.css, index.html   the UI (browser only)
  build.mjs        inlines src/* into annotator.html (no dependencies)
  annotator.html   built file, committed
  cli.py           headless batch export from a session JSON
  tools/make_golden.py   Python oracle -> golden/*.json
  tools/render.mjs       Node renderer used by cli.py (SVG/PDF/CSV in Node; PNG/TIFF via headless Chrome)
  tools/cdp.mjs          tiny Chrome DevTools Protocol client (no npm dependencies)
  golden/*.json
  tests/*.test.js        node --test
  tests/test_*.py        pytest: oracle checks, export QA (PIL, pypdf)
```

Each module is a UMD-style IIFE: it attaches to `globalThis.HPLC.<name>` in the browser and to
`module.exports` in Node. No external libraries are loaded at runtime, so there is nothing to fetch
from a CDN and the offline and artifact copies behave the same.

## 2. Numerics (core.js)

Exact ports, verified against scipy through golden files:

- `savgol(y, window, poly)`: coefficients = minimum-norm solution of the Vandermonde system
  (as `scipy.signal.savgol_coeffs`); interior = convolution; the first and last `window//2` samples
  are the values of a degree-`poly` least-squares polynomial fitted to the first/last `window`
  samples (scipy `mode="interp"`). Both are linear in `y`, so they are computed as weight vectors
  solved once per (window, poly) via the normal equations of an integer Hankel matrix in double
  precision with partial pivoting. If `n < window` or `window` is even or `poly >= window`, the
  signal is returned unchanged (core.py behaviour) and the UI says so.
- `findPeaks(y, {height, prominence, distance})`: scipy's `_local_maxima_1d` (plateau midpoints),
  height filter (`>=`), `_select_by_peak_distance` (tallest first, ceil(distance)), then
  `_peak_prominences` with `wlen=None` and the prominence filter; returns indices and bases.
- `detect(time, raw, params)`: core.py `find_peaks` + valley split, returns peaks with
  `{apex, start, end}`.
- `trapz(y, x, s, e, baseline)` and `integrate()`: core.py rules; baseline subtraction for
  `drop`, `linear`, `manual`.
- `searchsorted(x, v)`: left insertion point (numpy default), used for every time → index mapping.

Bounds are stored in time (minutes). The UI snaps handles to sample times, so `searchsorted`
returns the sample index exactly.

## 3. Model: the single source of truth

`model.compute(session, datasets)` returns `results`:
`{traces: [{traceId, peaks: [Peak], notices: [...]}]}` where a **Peak** is

```
{ id, traceId, record?: PeakRecord, apex, start, end, time, height (raw at apex),
  heightDetect, startTime, endTime, area, areaPct, baseline: {method, points},
  name, labelText, manual, edited }
```

Labels in the figure, the peak table, the summary CSV and export metadata all read these objects;
nothing else computes or formats a number. Label text is produced once (`format.label(peak, tpl)`)
and stored on the peak; the SVG/PDF writers print `peak.labelText` verbatim.

### Peak records (user edits)

```
PeakRecord = { id: "pk_<n>", anchor_time, left_time|null, right_time|null,
               manual: bool,              // added by double-click, always present
               removed: bool, removed_reason,
               baseline: "none"|"drop"|"linear"|"manual"|null (null = trace default),
               baseline_points: [[t, y], ...] | null,
               name: "", label: null|string (template override),
               label_offset: null|[dx_pt, dy_pt] }
```

Re-attachment after every detection: records are matched to detected apexes one-to-one, greedy by
distance; a candidate must lie inside the record's stored bounds when it has both, otherwise
within 2 % of the time span. Unmatched non-manual records are reported in an "Unmatched edits"
notice and kept. When a matched record's bounds no longer straddle the apex the peak is removed and
a notice is shown (the core.py rule). Overlap with neighbours is not re-split after manual edits
(core.py behaviour). Manual peaks take their apex = argmax of the detection signal inside their
bounds.

## 4. Scene: one description for screen and every export

All coordinates are **points** (1/72 in), origin top-left, y down. `scene.build(session, results,
datasets, {mode: "display"|"export", pxPerPt})` returns:

```
Scene = { width, height, background: "#ffffff"|null, meta: {provenance},
          items: [Item] }
Item  = {type:"rect", x,y,w,h, fill, fillOpacity, stroke, strokeWidth}
      | {type:"path", pts:[x0,y0,x1,y1,...], closed, fill, fillOpacity, stroke, strokeWidth,
         dash:[...], join, cap}
      | {type:"text", x, y, text, size, font:"sans"|"serif", weight:"normal"|"bold",
         anchor:"start"|"middle"|"end", baseline:"alphabetic"|"middle"|"hanging", rotate, fill}
      | {type:"group", clip:{x,y,w,h}|null, items:[Item], role?, ref?}
```

`role`/`ref` tag interactive parts (`plot`, `peak-region`, `bound-handle`, `label`, `annotation`)
so the UI can hit-test the same objects it draws. In `display` mode data paths are min/max
decimated per device pixel column (apexes kept); in `export` mode every sample inside the x-range is
emitted. Text is measured with AFM widths so layout (label boxes, collision avoidance, axis
margins) is identical in SVG, PDF and raster.

Writers: `svg.js` (real `<text>`, font stack `Helvetica, Arial, "Liberation Sans", sans-serif` or
`"Times New Roman", Times, serif`, `<metadata>` with provenance JSON), `pdf.js` (Helvetica/Times
standard-14 fonts, WinAnsi encoding, `/ca` alpha via ExtGState, rectangle clipping, Info dict with
provenance), raster: SVG → `<img>` → canvas at `round(mm/25.4·DPI)` px → PNG (`pHYs` + `tEXt`) or
TIFF (own encoder: RGB/RGBA 8-bit, uncompressed or PackBits, XResolution/YResolution/ResolutionUnit
and ImageDescription).

Font limitation (documented in the README): SVG references fonts by name and PDF uses the
non-embedded standard-14 Helvetica/Times, so the reader's Helvetica/Arial is used. Characters
outside Windows-1252 become `?` in PDF.

## 5. Session JSON (schema `hplc-annotator/session`, version 1)

```json
{
  "schema": "hplc-annotator/session", "version": 1, "app_version": "1.0.0",
  "saved_at": "2026-12-09T10:00:00",
  "technique": "HPLC",
  "detection": {"smooth": true, "window": 11, "polyorder": 3, "detect_on": "smoothed",
                "min_height_pct": 10, "prominence_pct": 1, "distance": null},
  "integration": {"baseline": "none"},
  "traces": [{"id": "tr_1", "file": {"name": "x_DAD1A.csv", "path": "AB734/run1/x_DAD1A.csv",
              "sha256": "…", "n_points": 4801, "embedded": "csv text or null"},
              "nickname": "AB734", "visible": true, "color": null,
              "peaks": [PeakRecord, ...]}],
  "labels": {"show": true, "template": "t={rt:.2f}, {area_pct:.1f}%", "leader": "auto"},
  "annotations": [{"id": "an_1", "type": "text|arrow|bracket|vline|region", "trace": null, ...}],
  "view": {"mode": "overlay|stacked", "x": [min, max] | null, "y": [min, max] | null,
           "normalize": "raw|max|peak", "norm_peak": {"trace": "tr_1", "peak": "pk_3"} | null,
           "offset_pct": 0, "link_traces": false, "show_regions": true, "show_bounds": true},
  "style": {"palette": "viridis", "font": "sans", "font_size": 8, "line_width": 1,
            "axis_width": 0.75, "x_label": null, "y_label": null, "grid": false,
            "y_scale": "linear", "legend": "top-right", "ticks_x": null, "ticks_y": null},
  "figure": {"width_mm": 180, "height_mm": 110, "preset": "double", "unit": "mm", "dpi": 600,
             "format": "png", "background": "white"},
  "calibration": {"enabled": false, "kit": "biorad-gfs" | "custom", "trace": "tr_1" | null,
                  "degree": 1 | 2 | 3, "mw_axis": false,
                  "standards": [{"id": "std_1", "name": "Thyroglobulin (bovine)", "mw_kda": 670,
                                 "time": 8.62 | null, "use": true}]}
}
```

MW calibration (added after v1, same schema version: older sessions load with it disabled):
`time` is the assigned peak's apex time in minutes. On compute, each standard re-attaches to the
nearest peak of the standards trace within max(1 % of the run, 3 samples); if none is there, or
the trace is not loaded, the stored time is used with a notice. The fit is
`core.fitCalibration` = `chromatography.core.fit_mw_calibration` (log10 MW/kDa as a polynomial
in retention time; golden-tested to 1e-9). Every peak gets `mw` and `mwExtrapolated`
(outside the standards' time range); labels, table, CSV and provenance read those fields.

Loading: datasets are matched by sha256; embedded CSV text (on by default) makes a session
self-contained. Unknown fields are ignored, missing fields take defaults; `version > 1` is refused
with a message.

## 6. UI (browser)

Left rail: Files (drop zone, file and folder pickers, visibility, colour swatch, nickname),
Detection, Integration, Labels, Style. Centre: the figure (scaled to fit) with toolbar (mode,
zoom reset, link traces, undo/redo, greyscale preview). Right/bottom: peak table and notices.
Export dialog: format, size, unit, DPI, preset, font, sizes, line widths, background, preview.

Interactions: wheel = zoom x at the cursor (shift = y), drag background = pan, shift-drag = box
zoom, drag a handle = move a bound (snaps to samples, live area %), drag a label = move it,
double-click = add a manual peak at the nearest local maximum, Delete = remove the selected peak,
`R` = reset the selected peak to auto, Cmd/Ctrl-Z / Shift-Cmd/Ctrl-Z = undo/redo,
B = click-to-set-bound tool (Streamlit semantics, optional "link traces").

Undo: snapshots of the session document (it excludes data, so it is small); a drag makes one
snapshot at its start.

Saving files: `<a download>` offline; inside an artifact through the `downloads` capability
(`claude.use("downloads")`), which allows png, tif/tiff, svg, pdf, csv and json.

## 7. Headless CLI

`python annotator/cli.py --session S.json [--data-dir DIR] --out OUT [--formats png,tiff,svg,pdf,csv] [--set path=value ...]`
(or `--files a.csv b.csv` for default settings).

1. Runs `node annotator/tools/render.mjs`, which loads the session, finds each trace's CSV (embedded
   text, or a file under `--data-dir` with the same name/path **and** sha256), and uses the same
   `model/scene/svg/pdf` modules as the page to write SVG, PDF and the summary CSV. When
   Chrome/Chromium is found (or `CHROME_PATH`), it opens `annotator.html` headless over CDP, loads
   the session, asserts the browser computes the same peaks as Node, and writes PNG and TIFF through
   the page's own export path.
2. Oracle check in Python: every auto peak's apex/start/end must equal `chromatography.core`
   detection with the session's parameters, and every peak (auto, edited or manual) is
   re-integrated by `BaseChromatogram.integrate_peaks` from the JS bounds and baseline; area and
   area % must agree to 1e-9 relative. Any difference exits with status 2.

## 8. Test plan

| Invariant | Test |
|---|---|
| 1 Parity | `tools/make_golden.py` writes golden JSON for both test CSVs × {core default, app default 10 %, GC/SEC/IC presets, detect on raw, prominence/distance variants, manual bounds incl. removal} plus synthetic edge signals; `tests/parity.test.js` compares counts, apex/bound indices (exact), areas and area % (1e-9 rel.), SG output (1e-9). `tests/test_export_qa.py::test_golden_parity_data_is_fresh` re-runs the generator with `--check`. |
| 2 One source | `tests/export.test.js` builds the SVG and summary CSV from one result and checks each label text in the SVG equals the CSV's `label` column and its formatted `rt`/`area_pct`. |
| 3 Time-unit bounds | `tests/model.test.js`: edit bounds, change detection params and back, save/load JSON, bounds and areas identical; lost record → notice. |
| 4 Full resolution | export SVG of a > 500 k point synthetic trace; min y in the path equals the true data maximum mapped to pt. |
| 5 Resolution | E2E in headless Chrome: 85 mm / 600 DPI TIFF and PNG; `tests/test_export_qa.py` reads them with PIL: width 2008 ± 1, dpi 600, TIFF tags, description. Unit test of the TIFF encoder in Node too. |
| 6 Vector | pypdf: text extracted contains every label, no image XObjects, page size equals mm; SVG has no `<image>`, has `<text>` and `<metadata>`. |
| 7 Edge cases | NaN rows, non-monotonic time (sorted + notice), n < window, single peak, no peaks, overlapping peaks, bound past apex, duplicate nicknames (made unique for legend with a notice), 500 k points (detect + display build time budget). |

`npm`-free: `node --test annotator/tests` and `pytest` are the whole suite.
