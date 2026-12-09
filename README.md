# Chromatography Peak Analysis App

An interactive **Python / Streamlit** application for visualizing, detecting, and integrating peaks in chromatographic data.
Upload one or multiple CSV files containing `(time, intensity)` pairs and the app performs smoothing, peak detection, trapezoidal integration, and percentage area calculation.

The core library uses an **object-oriented class hierarchy** so that technique-specific defaults (axis labels, smoothing parameters, detection thresholds) are built-in for HPLC, GC, SEC/GPC, and Ion Chromatography — while all shared signal-processing logic lives in a single abstract base class.

> **📖 New to the app?** See the [Step-by-Step User Guide](docs/USER_GUIDE.md) with screenshots.

---

## Features

- **Multiple chromatography types** via OOP hierarchy
  - `HPLCChromatogram` — UV/Vis absorbance detection
  - `GCChromatogram` — FID / TCD detection (sharper peaks)
  - `SECChromatogram` — Size-exclusion / GPC with optional MW calibration
  - `IonChromatogram` — Conductivity detection (broader peaks)

- **Peak detection & integration**
  - Height-only threshold (% of max signal)
  - Savitzky–Golay smoothing for noise reduction
  - Trapezoidal peak integration (`numpy.trapz`)
  - Automated relative area (%) calculation

- **Visualization** (Plotly)
  - Overlay or separate-panel modes
  - Automatic viridis-derived color palette
  - Peak labels with optional % areas

- **Export**
  - Summary CSV with peak times and relative areas
  - Plot export as **PNG**, **SVG**, or **PDF**

- **Demo data** included for quick testing

---

## Installation

### Clone the repository
```bash
git clone https://github.com/andrewgrassetti/chromatography_tools.git
cd chromatography_tools
```

### Install dependencies

```bash
pip install -r requirements.txt
```

Or install as a package (editable):

```bash
pip install -e ".[dev]"
```

### Running the App

```bash
streamlit run app.py
```

A browser window will open automatically.
If not, copy the printed URL (e.g., http://localhost:8501) into your browser.

## Input Format

Each chromatogram file must be a 2-column CSV:

| time | intensity |
|------|-----------|
| 0.00 | 12.3     |
| 0.01 | 12.9     |
| ...  | ...      |

- Time in minutes (or any consistent unit)
- Intensity in arbitrary units
- Multiple files may be uploaded simultaneously.

## Output

### Summary CSV

One row per file including:

- technique type
- total number of peaks
- per-peak times
- per-peak relative area (%)

### Plot export

Available formats:

- PNG
- SVG
- PDF

with adjustable size.

## Chromatogram Annotator (figure tool)

`annotator/annotator.html` is a single self-contained page for annotating chromatograms and
exporting publication figures. It uses the same detection and integration as the app (ported to
JavaScript and checked against `chromatography/core.py` to 1e-9), but you edit the figure directly:
drag integration bounds, drag labels, add annotations, undo, and export at journal sizes.

### Run it offline

Double-click `annotator/annotator.html` (developed and tested in Chrome; other current browsers should work). Nothing is installed
and nothing is uploaded: files are read in the browser. The page opens with the two test
chromatograms so you can try it at once; **Open files**, **Open folder** (scans for `*DAD1A*.csv`
and names traces by AB number, like the app) or drag files/folders onto the page.

A first figure:
1. Open a folder or drop CSVs. Tune **Detection** (min height, prominence, distance, window,
   polyorder, detect on smoothed/raw) and **Integration** (baseline none / drop / linear / manual).
2. Drag the orange bound handles of the selected peak (they snap to samples; area % updates live).
   Double-click to add a peak, Delete to remove, R to reset. `B` gives the app's click-to-set-bound
   tool, with "link traces".
3. Drag labels where you want them; edit names, labels and baselines in the **Peaks** table.
4. **Export figure**: pick PNG, TIFF, SVG or PDF, a journal preset (85 / 114 / 180 mm) or a size
   in mm/in, and DPI. The preview is the file. **Summary CSV** exports the numbers on the figure.
5. **Save session** writes a `.hplc.json` you can reload later (or render headlessly).

Keys: wheel zooms time (shift: intensity), drag pans, shift-drag box-zooms, `0` resets zoom,
tools `V` select, `B` set bound, `P` add peak, `T` text, `A` arrow, `K` bracket, `L` line, `G` region, Cmd/Ctrl-Z / Shift-Cmd/Ctrl-Z undo/redo.

### Use it as a Claude artifact

The same page is published as a private Claude artifact (link in the PR / final report). It
behaves the same; downloads go through the artifact's download prompt, and there is no
local-file access beyond the files you choose. Save a session file to keep your work: the
artifact does not rely on browser storage.

### MW calibration with protein standards (SEC)

Open **MW calibration**, tick **Calibrate**, and choose the run that holds your standards (a run
named like `std`, `standard` or `calib` is picked for you). The **Bio-Rad gel filtration
standard** (thyroglobulin 670, γ-globulin 158, ovalbumin 44, myoglobin 17, vitamin B12 1.35 kDa)
is built in; **Add standard** switches to a custom list you can edit.

- **Peak assignment.** Auto-assign gives the largest peaks of the standards run, in elution
  order, to the standards in order of decreasing MW. Change any assignment from the standard's
  **Peak** menu, untick **Use** to leave a standard out of the fit, or **Clear** them all.
  Assignments are stored as retention times, re-attach after re-detection like bound edits, and
  raise a notice if a peak is lost, shared by two standards, or out of MW order.
- **Fit.** log10(MW) against retention time, linear by default, with quadratic and cubic as
  options. The panel shows the curve with the standards and every sample peak, the equation, R²
  and each standard's deviation (fitted vs nominal MW, highlighted beyond ±10 %).
- **Results.** Every peak gets an MW: in the **Peaks** table, in the summary CSV (`mw_kda`,
  `mw_extrapolated`, `standard`), in labels (`{mw:.0f}`, `{mw_flag}`, `{std}`, or the "MW, area %"
  preset) and in every export's provenance. Peaks outside the standards' retention range are
  extrapolated and marked `*`. **Calibration CSV** exports the standards and fit parameters.
- **MW axis.** Optionally draws an MW (kDa) axis along the top of the figure, only over the
  calibrated range and only when the fit is one-to-one.
- A session keeps the calibration (with the standard times), so it can be reused for later
  samples even without the standards run loaded; you'll see a notice that stored times are used.
- The CLI re-fits the calibration with `chromatography.core.fit_mw_calibration` and checks every
  MW (1e-9 relative).

### Session format

JSON, schema `hplc-annotator/session` version 1 (full description in `docs/SPEC.md` §5):
detection and integration settings, traces (file name, path, **sha256**, and by default the CSV
text itself so the session is self-contained), per-peak records with **stable IDs and bounds in
minutes** (never sample indices), labels, annotations, view, style and figure size. After
re-detection, edits re-attach to the nearest peak; an edit that no longer matches is kept and
shown under **Notices**, never silently dropped. Every export carries the same provenance
(files + hashes, parameters, edits, app version): SVG `<metadata>`, PDF Info, PNG iTXt,
TIFF ImageDescription.

### Headless batch export

```bash
python annotator/cli.py --session run.hplc.json --out figs/                 # all formats
python annotator/cli.py --files a.csv b.csv --set figure.width_mm=85 --formats tiff,pdf --out figs/
```

Needs Node ≥ 22; PNG/TIFF also need Chrome/Chromium (or `CHROME_PATH`). Every peak is re-checked
against `chromatography/core.py`; a mismatch fails the run. `--data-dir` finds CSVs that a session
does not embed (matched by sha256).

Developers: sources are in `annotator/src/`; rebuild the page with `node annotator/build.mjs`;
JS tests with `node --test annotator/tests`.

### Limitations

- **Fonts are not embedded.** SVG names Helvetica/Arial (or Times) and PDF uses the standard-14
  Helvetica/Times, so the viewer supplies the font. Layout is measured with Adobe's Helvetica/Times
  metrics; a substitute with different widths can shift text slightly. If a journal requires
  embedded fonts, open the PDF/SVG in Illustrator/Inkscape and convert text to outlines, or use
  the TIFF/PNG.
- In PDF, characters outside Windows-1252 (e.g. Greek letters other than µ) print as `?`;
  SVG and raster keep them.
- PNG/TIFF are rendered by the browser, so they depend on its fonts and anti-aliasing; sizes and
  DPI tags are exact.
- Savitzky–Golay output is bit-identical to scipy for the technique defaults; some larger
  windows (e.g. 21/4, 31/5) agree to ~1e-15 rather than bitwise, which can only matter for exactly
  tied samples on a flat signal.
- MW calibration is against retention time (min), not Kav: there is no void/total-volume or
  flow-rate input. MW from SEC is an estimate relative to globular protein standards; shape,
  glycosylation and column interactions shift it, and extrapolated values (`*`) are less reliable.
- The Greek γ in "γ-globulin" prints as `?` in PDF exports (Windows-1252 limit above) if you put
  standard names in labels; rename the standard in a custom list to "gamma-globulin" if needed.
- Not included: vendor binary formats (.D, .rdf), digitising chromatogram images, compound
  identification, system suitability, multi-wavelength overlays from one run, a visual
  baseline-point editor (manual baseline points are typed in the Peaks table as `t,v; t,v`), and
  axis break marks.

## Testing

Run automated tests:

```bash
pytest
```

Expected output includes checks for:

- OOP hierarchy and technique-specific defaults
- peak count accuracy
- integration correctness
- stability with noise
- SEC molecular-weight calibration
- method chaining

## Project Structure

```
chromatography_tools/
├── app.py                        # Streamlit web application
├── annotator/                    # Chromatogram Annotator (single-page figure tool + CLI)
├── chromatography/
│   ├── __init__.py               # Package exports
│   └── core.py                   # OOP class hierarchy
│       ├── BaseChromatogram      #   Abstract base (smoothing, peaks, integration)
│       ├── HPLCChromatogram      #   HPLC / UV-Vis
│       ├── GCChromatogram        #   Gas chromatography
│       ├── SECChromatogram       #   Size-exclusion / GPC (+ MW calibration)
│       └── IonChromatogram       #   Ion chromatography
├── tests/
│   └── test_chromatogram.py      # Comprehensive pytest suite
├── pyproject.toml                # Python project metadata
├── requirements.txt              # Pinned dependencies
└── README.md
```

## Class Hierarchy

```
BaseChromatogram (ABC)
├── HPLCChromatogram    — Chromatogram alias
├── GCChromatogram      — narrower smoothing window, lower height threshold
├── SECChromatogram     — elution-volume axis, MW calibration support
└── IonChromatogram     — wider smoothing window, conductivity axis
```

All subclasses inherit the full signal-processing pipeline (smooth → find_peaks → integrate_peaks → summarize_peaks) and only override technique-specific metadata and defaults.
