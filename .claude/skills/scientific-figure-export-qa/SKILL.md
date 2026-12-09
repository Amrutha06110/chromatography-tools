---
name: scientific-figure-export-qa
description: Checklist and commands for verifying exported scientific figures (PNG, TIFF, SVG, PDF): pixel size vs DPI, resolution tags, vector-ness, text extractability, label collisions, metadata. Use after changing any export code.
---

# Scientific figure export QA

For each format, export at a known size (e.g. 85 mm at 600 DPI) and check:

- **PNG/TIFF:** pixel width = mm / 25.4 * DPI (+/- 1). Read the file with PIL: `im.size`, `im.info['dpi']`, mode. TIFF must carry XResolution, YResolution, and ResolutionUnit, and an ImageDescription with provenance.
- **SVG:** parses as XML, contains `<text>` elements (not paths) for labels, has `<metadata>` provenance, and contains no `<image>` tags.
- **PDF:** `pdftotext` returns the peak labels, there are no raster images (`pdfimages -list` is empty), and page size matches the requested mm.
- **Numbers:** parse the label text from the SVG and compare with the exported summary CSV. They must match exactly.
- **Visual:** render each output to an image and look at it. Check for clipped labels, overlapping labels, missing glyphs, hairline strokes at the target DPI, and a transparent background that turns black in a viewer.
- **Large data:** export a > 500k-point trace and confirm that the apex of the tallest peak equals the true data maximum.

## In this repo
- Automated: `pytest annotator/tests/test_export_qa.py` (PIL + pypdf; skips raster checks without
  Chrome) and `node --test annotator/tests` (`export.test.js`: label/CSV identity, vector-only PDF,
  600k-point apex, TIFF tags, PNG chunks, no label overlaps at 85/114/180 mm).
- Manual render for looking at it:
  `python annotator/cli.py --files tests/TestFile.CSV tests/TestFile2.CSV --set detection.min_height_pct=5 --set figure.width_mm=85 --set figure.height_mm=60 --out /tmp/qa`
  then open the PNG (and the PDF/SVG in a viewer). Try `--set view.mode=stacked` and a
  `--session` with moved labels and manual peaks too.
- Without poppler, `pypdf` stands in for `pdftotext`/`pdfimages`: `page.extract_text()`, `page.images`.
