# Export formats and renderers

**Audience:** computational users + power users (format tradeoffs, editability, file size)  
**Time:** 10–20 minutes  
**What you’ll learn:**
- What Cellucid’s export formats are (SVG, PDF and PNG)
- What the ways to draw the points of an SVG or a PDF mean (full / optimized / hybrid)
- How to choose a mode based on dataset size and downstream editing
- Common incompatibilities with external tools (Illustrator/Inkscape, browsers)

**Prerequisites:**
- A dataset loaded
- Basic familiarity with “vector vs raster” is helpful but not required

---

## Overview: what you can export

Cellucid’s figure export supports:

**Formats**
- **SVG** (`.svg`) — vector container (best for editing text/legend/layout).
- **PDF** (`.pdf`) — the same figure as the SVG, its fonts in the file (best for a manuscript or a journal's upload).
- **PNG** (`.png`) — high-DPI raster (best for pixel-fidelity and maximum compatibility).
- Optional batch exports:
  - **SVG + PNG**
  - **PNG (150/300/600)**
  - **All** (SVG + PDF + PNGs at 150/300/600)

Each batch is delivered as one deterministic, uncompressed ZIP. Its entries
retain the exact native SVG, PDF and PNG bytes and filenames produced by the renderers.

**What gets exported**
- By default: the **active view** (live view or focused snapshot).
- Optionally: **all views** in split-view grid mode (multi-panel export).

**Where files go**
- A single export downloads as `.svg`, `.pdf` or `.png`; a batch downloads once as
  `.zip`.
- Filenames include dataset/field/view and a timestamp (and DPI tag when relevant). See {doc}`index` for a quick summary.

---

## Decision table (choose the right mode)

Use this table as a first pass; then adjust based on your dataset size and what you plan to do after export.

| Your goal | Recommended export | Why |
|---|---|---|
| Put a figure in slides quickly | PNG (300 DPI) | Good defaults, “looks like the viewer”, widely compatible |
| Place a figure in a manuscript, or upload it to a journal | PDF | One file that opens the same everywhere: its size exact, its text searchable, its fonts inside |
| Submit a figure to a paper and do minor edits | SVG (Hybrid or Full) + optional PNG | SVG keeps text/legend editable; hybrid keeps point appearance sane for large/3D |
| Edit the layout/labels extensively | SVG (Full or Hybrid) | Vector annotations are easy to tweak; hybrid avoids gigantic point-count SVGs |
| You have >50k–200k visible points | SVG with **Optimized vector** or **Hybrid** | Full vector SVG may be huge/slow; optimized/hybrid are practical |
| You have >200k visible points or 3D shading | Hybrid (SVG or PDF) or PNG | Vector circles cannot reproduce shader-accurate 3D point appearance |
| Illustrator/Inkscape crashes on the SVG or the PDF | Hybrid, or PNG | Points become rasterized; annotations stay readable; file becomes manageable |
| You need maximum compatibility, no editability | PNG (150/300/600) | Raster always opens; choose DPI based on target use |

---

## SVG and PDF export (vector)

Both are vector files of one drawing: the PDF is made of the SVG, so what
follows holds for both.

### What is vector in an SVG and a PDF?

- **Always vector** (when enabled):
  - title text
  - axes and tick labels
  - legends (categorical swatches / continuous colorbars, and the entry for
    highlighted cells) — one shared legend for a multi-panel figure whose
    panels match, otherwise one legend per panel
  - panel labels and the `n = N selected` badge
  - 3D orientation indicator
  - centroid labels (when enabled in the viewer; with every view exported, each panel has those its own view shows), none on another or under the
    orientation indicator, the selected count or the scale bar: one that would be stands aside with a line to its
    cells, in the same place in every format
- **Points depend on strategy**:
  - **Full vector**: points are circles
  - **Optimized vector**: fewer circles (density-preserving reduction)
  - **Hybrid**: points are rasterized into one embedded image (annotations remain vector)
- **The connectivity edges follow the points**: lines (one per edge)
  in Full vector and Optimized vector, in the raster with the points in Hybrid
  ({doc}`06_edge_cases`)

In the `Density ink` shader quality only **Hybrid** (and PNG) can draw the
points: the ink is a density summed over the cells, not one circle per cell,
so **Full vector** and **Optimized vector** are blocked with `Density ink
cannot be drawn as vector circles` and no file is written
({doc}`06_edge_cases`).

### Fonts in SVG

SVG exports reference a font family (Arial/Helvetica/Times). They do not pre-convert text to paths.

- If the same font is available in your editor (Illustrator/Inkscape), text widths should look consistent.
- If a font is missing, editors will substitute, which can shift text and legends.

(figure-pdf-file)=
### The PDF

- **Its page is the figure**: as wide and high as you set, to the point, with no
  margin and no printer's paper size.
- **Text is text**: you can select it, search for it, and change it in
  Illustrator or Inkscape. The letters used are in the file, so it looks the
  same on a machine without the font. They are Liberation Sans or Liberation
  Serif, which have the widths of Arial and Times New Roman, so a drawing
  program that has those can take them in place.
- **Greek letters, accents, signs, and raised and lowered characters** (β, ü, −,
  →, 10⁻³, CD8⁺, H₂O) are among them. A character those fonts do not have
  (Chinese, Arabic, an emoji) is drawn in your machine's own font as a small
  picture, and is found and copied as text all the same.
- **Colors, opacity, dashes, gradients and images** are those of the SVG. A
  heatmap's cells stay sharp squares in every reader.
- It holds the figure's title, the version of Cellucid that made it, and the
  figure's record ({doc}`05_metadata_and_provenance`).

Cellucid writes the file itself, beside the page: you can go on working, and
**Cancel export** stops it at once. Printing the page to a PDF is not the same:
a printer's paper size takes the place of the figure's in some browsers.

### Why vector files get huge (and how to avoid it)

The **Download** group says how large an SVG or a PDF will be at most, from 5 MB
on. A cell is up to 90 bytes in an SVG and 60 in a PDF: 500,000 cells are about
40 MB and 30 MB. The size scales with:
- number of visible points (each point can become a circle),
- legend complexity (number of categories),
- and number of panels (multiview export).

If you hit size/performance limits, switch to **Optimized** or **Hybrid** (or export PNG).

### Full vector

**What it is:** Every visible point is exported as a circle.

**Best for:**
- small datasets (roughly <50k visible points),
- maximum editability (you can select/edit individual points in a vector editor),
- workflows where downstream tooling expects fully vector points.

**Tradeoffs:**
- files can become enormous and slow to open for large point clouds,
- editors may crash or become unusable.

### Optimized vector

**What it is:** Cellucid applies density-preserving reduction in viewport space to keep approximately the configured number of points (default ~100k).

**What is preserved:**
- cluster shapes and density patterns (the goal is “same visual story”),
- overall color distribution.

**What is approximated:**
- the exact set of points (it is not pixel-for-pixel identical to the full view),
- fine-scale “which exact cells are drawn” at the point level.

**How to sanity-check:**
- export once in Full vector (for a small subset or smaller size) and compare,
- confirm that rare populations are still visible if they are important,
- if you need exact point appearance (especially in 3D), use Hybrid or PNG instead.

### Hybrid

**What it is:** Points are rasterized into an image inside the SVG or the PDF, while annotations remain vector. The points are drawn at 300 dpi at the figure's size (3.125 image pixels per SVG pixel), as a 300 DPI PNG is.

This is often the best default when:
- you have a large dataset,
- you want to keep legends/axes/text crisp and editable,
- and you need the exported points to match the viewer’s appearance (including 3D shading).

**What happens when you zoom in later?**
- text/legend/axes stay crisp (vector),
- points are raster (they will eventually pixelate if you zoom extremely far in).

:::{note}
Hybrid requires WebGL2 and the current camera matrices for shader-accurate
points. If either is unavailable, export is blocked until the capability is
restored.
:::

---

## PNG export (raster)

PNG export produces a high-DPI raster image that is easy to paste into slides, manuscripts, and reports.

**When PNG is the right choice**
- You want “what I saw” fidelity with minimal surprises.
- You are exporting 3D views with shader-accurate “sphere” point rendering.
- You need maximum compatibility (everyone can open PNG).

**Common pitfalls (and fixes)**
- *“Text looks blurry”*: export at a higher DPI at the width it will be printed; don’t export narrow and scale up later.
- *“Files are enormous”*: export at 150 DPI for drafts/slides, or check the figure is not wider than its column.

**Provenance**
- PNG exports embed UTF-8 `iTXt` metadata, including a structured JSON blob with dataset identity, export settings, and one record per exported panel (view, field, filters). See {doc}`05_metadata_and_provenance`.

---

## Browser contract and downstream tool notes

### Browsers

- Chromium, Firefox, and Safari/WebKit use the same native single-file and ZIP
  batch contracts.
- PNG and Hybrid require WebGL2 with OffscreenCanvas (the points are drawn in a
  worker, or on the page where a browser's workers have no WebGL2, as in
  WebKitGTK and WPE) plus the published camera matrices. If either is
  absent, **Export blocked** names the missing requirement and no file is
  created.
- A view in the `Density ink` shader quality or the volumetric smoke cloud is
  drawn by PNG and Hybrid with the screen's own passes, so the figure shows
  the ink or the cloud the view shows. The two strategies that write each
  cell as a circle are blocked for both.
- Diagnose unexpected output from the embedded metadata, exact export settings,
  and any `[FigureExport]` console error. Changing browsers is not an export
  strategy.

### Illustrator/Inkscape tips

- If an SVG or a PDF is slow/crashes your editor, open it in a web browser first to confirm it’s valid.
- For huge datasets, prefer **Hybrid** or **PNG** to avoid editor crashes.
- Hybrid files contain an embedded raster image for points; most editors handle this fine, but operations like “select individual points” are not possible (by design).

### “Open SVG in a browser” sanity check

Yes: it’s a fast way to confirm the export is not corrupted and that legends/axes/title are present before you send the file to collaborators or open it in Illustrator.

---

## Interface reference

```{figure} ../../../_static/screenshots/figure_export/download.png
:alt: The Download group open with the format set to SVG: the vector point strategy select on Full vector, and Export all views (split-view) with the pointer on its checkbox, above the Export button.
:width: 532px

Download settings choose output format, resolution, and whether all views are exported.
```

---

## Next steps

- {doc}`04_quality_knobs_and_best_practices` (how to get the best output)
- {doc}`06_edge_cases` (huge legends, 0 visible points, smoke/fog quirks)
- {doc}`07_troubleshooting_figure_export` (SVG too big, PNG looks different)
