# chromatography-tools

Two tools share one science core:

- **Streamlit app** (`app.py`, `chromatography/core.py`): the original. Do not break or remove it.
- **Chromatogram Annotator** (`annotator/`): a single offline HTML page (`annotator/annotator.html`,
  also published as a Claude artifact) for annotating and exporting publication figures, plus a
  headless CLI (`annotator/cli.py`). Design: `docs/SPEC.md`; differences from the app:
  `docs/REFERENCE_NOTES.md`.

## Run the tests

```bash
pytest                         # Streamlit/core tests + annotator export QA (needs node; Chrome for PNG/TIFF)
node --test annotator/tests    # JS parity, model, io, export invariants
python annotator/tools/make_golden.py --check   # golden JSON still matches core.py + scipy
```

Rebuild the page after editing `annotator/src/*`: `node annotator/build.mjs` (commit the built
`annotator/annotator.html` too). Dev server: `node annotator/tools/serve.mjs` (port 8765, `PORT=`).

## Architecture (annotator)

DOM-free UMD modules in `annotator/src/` (Node and browser): `core.js` (scipy-exact port of
core.py) → `model.js` (session document, peak records in time units, `compute()` = the one set of
peak objects) → `scene.js` (layout in points) → `svg.js` / `pdf.js` / `raster.js` (TIFF + PNG
chunks). `app.js` is the only DOM code. `tools/render.mjs` + `tools/cdp.mjs` render headlessly
(Node for SVG/PDF/CSV, Chrome over CDP for PNG/TIFF); `cli.py` re-checks every number against
`chromatography/core.py`. No runtime dependencies, no npm.

## Invariants (each has a test)

1. Parity with core.py/scipy on the test CSVs: indices exact, areas 1e-9 rel., SG 1e-9.
2. One source of truth: exported label text == summary CSV `label` column.
3. Bounds stored in time units; survive re-detection and session save/load.
4. Exports use full-resolution data; the apex equals the true maximum (display decimation keeps apices).
5. 85 mm at 600 DPI → PNG/TIFF 2008 ± 1 px wide with 600 DPI tags.
6. PDF/SVG are vector only, with extractable text.
7. Edge cases (NaN/unsorted time, short signals, no peaks, crossed bounds, duplicate names, > 500k points interactive).

MW calibration (SEC protein standards) follows the same rule: `fit_mw_calibration` in core.py is
the oracle for `core.fitCalibration`; golden cases live in `parity.json` under `calibration`, and
`cli.py` re-fits and checks every MW.

**Never change integration logic without updating the golden files and the parity tests**
(`annotator/tools/make_golden.py`, `annotator/tests/parity.test.js`), in both `core.py` and `core.js`.

Project skills: `.claude/skills/hplc-annotator-conventions`, `.claude/skills/scientific-figure-export-qa`.
