# Figure export goals (WYSIWYG and reproducibility)

**Audience:** everyone (wet lab + computational + developers writing papers)  
**Time:** 5–10 minutes  
**What you’ll learn:**
- What “WYSIWYG” means for figure export
- What “reproducible export” does (and does not) promise
- How export relates to sessions, dataset identity, and provenance

**Prerequisites:**
- A dataset loaded in the web app

---

## Why figure export exists

Cellucid is built for **interactive exploration**: you rotate/zoom, change color-by fields, apply filters, and curate the exact view you want to communicate.

When you move from exploration to communication, screenshots are rarely enough:
- they are limited by screen resolution,
- they often miss provenance details (what dataset/version? what filters?),
- and they can be painful to edit for papers (labels, legends, layout).

Figure export exists to produce **stable, shareable artifacts**:

- **Publication-ready SVG and PDF** for editability (text, legend layout, panel labels); a PDF holds its fonts and is the figure's size to the point.
- **High-DPI PNG** for pixel-perfect appearance (especially for 3D/shader-rendered points).
- **WYSIWYG state capture**: export uses the current view’s camera, visibility, color mapping, and relevant overlays.
- **Provenance**: exports embed structured metadata so you can later answer “what exactly did we export?” (see {doc}`05_metadata_and_provenance`).

:::{note}
Figure export is intentionally designed to be **performance-safe**: it does not add overhead to the normal render loop. Heavy work happens only when you explicitly preview/export.
:::

---

## WYSIWYG vs reproducible (two different promises)

It helps to separate two promises that people often mix:

- **WYSIWYG** (“what you see is what you get”):  
  when you press **Export**, the exported figure should match the state you are currently looking at (camera, visibility, colors, legends, highlights, and the atmospheric fog that carries depth), on white paper. Choose **Background: Match viewer** for what is behind the cells on screen too: its color, and its grid or floor.

  Where a format cannot draw what the view shows, Cellucid says so instead of
  quietly dropping it: the smoke cloud and the density ink **block** an SVG
  that writes each cell as a circle, and are drawn as on screen in PNG and
  Hybrid SVG. The connectivity edges and the PAGA graph are drawn as on
  screen, and the velocity vector field as a still picture of its flow,
  arrows on a grid (see {doc}`06_edge_cases`). Interaction
  chrome — the orbit compass, lasso and selection indicators, multiview panel
  title chips — is never exported and is disclosed in the Annotations block, so
  it is stated before you press Export rather than discovered afterwards.
- **Reproducible export**:  
  if you (or a collaborator) restore the same dataset/version and the same saved state later, exporting again should produce the *same figure* (within stated limits).

There are also different levels of “reproducible”:

1) **Scientifically reproducible**: clusters/gradients/highlights are the same and support the same interpretation.  
2) **Visually reproducible**: looks indistinguishable to a human viewer.  
3) **Byte-for-byte reproducible**: the exported file bytes are identical. This is rarely realistic because exports include timestamps and embedded metadata.

Common sources of variation include:

- **Browser differences**: SVG and font rendering can differ slightly across browsers.
- **Font availability**: exported SVGs reference font families; if a font is missing on another machine, a substitute font can shift text widths/line breaks. A PDF holds its fonts and looks the same everywhere.
- **GPU/WebGL differences**: PNG and Hybrid point rendering can depend on WebGL2 availability and GPU/driver behavior.
- **Export strategy choices**:
  - *Full vector* writes every visible point as vector geometry.
  - *Optimized vector* intentionally reduces points to preserve density and keep files usable.
  - *Hybrid* rasterizes points (by design) while keeping annotations vector.
  Cellucid executes the strategy you select; it does not substitute another
  format or strategy. The explicit choice changes what “exact match” means.

---

## What figure export should reproduce (checklist)

When you export a figure, you should expect the following to be captured (subject to the options you choose in the export panel):

**View scope**
- The **active view** (live view or the currently focused snapshot view).  
  If you enable **Export all views (split-view)** while in grid mode, the export includes a multi-panel grid of views.

**Geometry**
- Camera framing and projection (rotation/zoom/pan; orbit vs planar mode),
  exactly as framed on screen: the plot takes the shape of the view beside the
  sidebar (or the crop's) and the view fills it edge to edge, with no blank band and no cells
  cut off, and every point keeps its on-screen size relative to the view.
- Active **dimension** (1D/2D/3D).
- Cropping via **Frame export** (if enabled and confirmed).

**Visibility and appearance**
- Visibility after filters and hide/show logic (invisible points are not drawn).
- Color-by field + legend mapping (categorical palettes or continuous colormaps).
- The *fact* of filtering: categories you hid stay in the legend, marked
  `(hidden)` with a hollow swatch, so a filtered figure cannot be mistaken for
  a complete one. A category a filter on another field left without cells is
  not listed: the figure has none of its cells, and that filter is named in
  the title (a grid panel's label).
- Current point size: every format draws each cell at the size the screen
  draws it at its depth (size attenuation), and PNG/Hybrid with the
  shader-accurate point appearance.

**Annotations and overlays**
- Title (if set).
- Axes and axis labels (if enabled, on a 1D or 2D view seen flat): rulers
  of exactly what the plot shows, their ends the coordinates at the plot's
  edges. A 3D view has none (see {doc}`06_edge_cases`).
- The image of a tissue under its cells and its scale bar, where the view shows
  them ({doc}`../c_core_interactions/10_tissue_sections`), at the figure's own
  size and resolution.
- Legend (if enabled; position right/bottom) — one shared legend when every
  panel of a multi-panel export matches, otherwise one legend per panel. Where
  the figure draws highlighted cells, the legend has an entry for them: the
  highlight's color, the page's name and its cell count.
- 3D orientation indicator (if enabled in 3D orbit mode).
- Highlights and selection emphasis (if enabled; non-selected points can be
  muted), with an `n = N selected` badge counted per panel.
- Centroid overlay (if centroids are enabled in the viewer).

:::{tip}
If you need a “methods-ready” record of what was exported, use {doc}`05_metadata_and_provenance`. PNGs and SVGs embed structured metadata: dataset identity, export settings, and one record per exported panel giving that panel's view, field, and filters.
:::

---

## What figure export does NOT reproduce

Figure export is intentionally scoped. Common “expected but missing” items include:

- **Transient UI**: hover tooltips, lasso outlines, selection handles, notifications/toasts, menus.
- **Exact point-for-point identity when using reduction**:
  - Optimized vector uses density-preserving reduction; the exported point set is *not* identical to the on-screen set.
  - Hybrid rasterizes points; individual points are not editable as separate circles.
- **Guaranteed byte-for-byte identical files**: exports include timestamps and embedded provenance; re-exporting later will produce a different filename and metadata timestamps even if the figure looks identical.
- **Downstream tool quirks**: some SVG editors have limitations (very large SVGs can be slow or crash; embedded images in a Hybrid file can be handled differently across tools).

---

## Practical reproducibility recipe (paper + collaboration)

Use this workflow when you want to be able to recreate a figure weeks later (or hand it to a collaborator):

1) **Freeze the data identity**
   - Record the dataset identifier/version you loaded (dataset file version, dataset id, or hosting URL).
   - If you are iterating on the dataset file, decide which version is “figure-final”.

2) **Freeze the app state**
   - Save a **session bundle** that captures the view (camera, filters, active field, highlights, etc.).  
     See: {doc}`../l_sessions_sharing/index`

3) **Record export settings**
   - Figure width (millimetres, or the journal column) and text sizes (points)
   - Format (SVG/PDF/PNG) and DPI (for PNG)
   - the vector point strategy (Full vector until you choose Optimized vector or Hybrid)
   - Legend/axes/title/background choices
   - Frame export crop settings (if used)

   :::{important}
   Figure export settings are steps of the history, so they are saved in sessions: share a session right after exporting, and loading it brings back the same views and the same export settings; the exported file's embedded metadata records them too.
   :::

4) **Export and verify**
   - Export the figure.
   - Open it **outside Cellucid** (browser for SVG and PDF; image viewer for PNG; Illustrator/Inkscape if you plan to edit).
   - Confirm that what you intended is present: correct field/legend, correct view, correct filters/visibility.

5) **Package for collaboration**
   - Share: dataset export (or dataset URL) + session bundle + exported figure(s).
   - A multi-file export is already packaged as one deterministic ZIP archive.
   - If you post-process in Illustrator, keep both:
     - the original exported artifact (SVG/PDF/PNG), and
     - the edited final figure (AI/SVG/PDF), so provenance isn’t lost.

Related pages:
- {doc}`../l_sessions_sharing/index`
- {doc}`05_metadata_and_provenance`

---

## Next steps

- {doc}`02_export_ui_walkthrough` (click-by-click export)
- {doc}`03_export_formats_and_renderers` (choose the format and mode)
- {doc}`07_troubleshooting_figure_export` (if exports look different)
