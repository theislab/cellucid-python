# Figure Export (Publication-Grade SVG/PDF/PNG)

Cellucid’s Figure Export tools help you turn an interactive view into a **shareable, publication-grade artifact**:
vector (`.svg`) and raster (`.png`) outputs that preserve key state (camera, visibility, color-by, legends) and can be used outside the web app.

These pages are written for mixed audiences:
- **Wet lab / non-technical**: click-by-click workflows and “what success looks like”.
- **Computational users**: format choices, performance implications, reproducibility and provenance.
- **Power users / developers**: implementation notes, limitations, and debugging playbooks.

:::{tip}
If you just need a good-looking figure quickly, start with {doc}`02_export_ui_walkthrough`, then skim {doc}`04_quality_knobs_and_best_practices`.
:::

---

## Fast path (pick your goal)

| You want to… | Start with | Why | Then read |
|---|---|---|---|
| Export something for slides fast | {doc}`02_export_ui_walkthrough` | Minimal decisions, good defaults | {doc}`04_quality_knobs_and_best_practices` |
| Choose the right format and mode | {doc}`03_export_formats_and_renderers` | Understand tradeoffs | {doc}`04_quality_knobs_and_best_practices` |
| Put several plots into one figure | {doc}`10_figure_page` | Panels at their printed size, lettered, one file | {doc}`../h_analysis/09_exporting_analysis_results` |
| Make a figure you can reproduce later | {doc}`01_figure_export_goals_wysiwyg_and_reproducibility` | Know what’s guaranteed | {doc}`05_metadata_and_provenance` |
| Debug “export looks wrong / too big / fails” | {doc}`07_troubleshooting_figure_export` | Symptom → diagnosis → fix | {doc}`06_edge_cases` |

---

## Related concepts

- Exporting analysis results (tables/plots): {doc}`../h_analysis/09_exporting_analysis_results`
- Saving/restoring state before exporting: {doc}`../l_sessions_sharing/index`
- Color/legend choices affect exports: {doc}`../d_fields_coloring_legends/index`
- Filtering/visibility affects what gets exported: {doc}`../e_filtering/index`

---

## What Figure Export captures (quick)

Figure export is designed to be **WYSIWYG**: it snapshots the *current view state* at export time and renders an artifact you can use outside the app.

In typical usage, exports include:

- **The active view** (live view or the focused snapshot)  
  If you enable “Export all views (split-view)”, exports include the full grid (live + snapshots) as a multi-panel figure.
- **Camera + dimension (1D/2D/3D)** so the exported framing matches what you curated.
- **Visibility** (filters and hide/show state): invisible points are not exported.
- **Color-by + legend mapping** sourced from the same legend model used by the
  viewer. In a multi-panel export the panels share one legend only when they
  really agree (same field, same hidden categories); otherwise each panel gets
  its own legend, so no colored panel is ever exported unexplained.
- **Point appearance** based on the current viewer render state:
  - PNG exports use shader-accurate rendering (so 3D “spheres” match what you see).
  - Hybrid SVG and PDF exports rasterize points but keep annotations vector.
- **Annotations you choose**: title, axes, legend, 3D orientation indicator.
- **Overlays tied to the view buffers** such as highlights (a cyan dot inside a black ring) and centroid overlays (if enabled in the viewer).

:::{important}
Figure export settings are **saved in session bundles** with the views they export. To reproduce a specific export later, save a session after exporting (the exported file also embeds metadata; see {doc}`05_metadata_and_provenance`).
:::

---

## What Figure Export does not capture (quick)

Some things are intentionally not exported:

- **Transient UI**: tooltips, hover labels, toasts, selection lasso UI, etc.
- **Byte-for-byte identical files** across exports: exports include timestamps and embedded metadata, and SVG rendering can vary by font availability.

---

## Output size and DPI (important for PNG)

A figure is sized as it is printed: you set its **width** (a journal column —
single 89 mm, 1.5 column 120 mm, double 183 mm — or millimetres of your own),
and the figure fills it exactly, at the height its plots make it or the one you
give, with its legend, axes and title inside. Text is set in **points** and keeps
its printed size at any width and DPI.

- For PNG, **DPI sets the pixels**: `PNG width (px) = width (mm) / 25.4 × DPI`.
  A double column at 300 DPI is 2163 px wide.
- An SVG is the same size, in millimetres, and a PDF's page is that size to the point.

Example: a double-column figure of a 4:3 view with axes, a title and a short
legend is about 183 × 130 mm: 2163 × 1541 px at 300 DPI.

---

## Downloads, filenames, and privacy

- A single SVG, PDF or PNG export downloads in its native format.
- Every multi-file choice downloads one ZIP archive containing all requested
  SVG, PDF and PNG files byte-for-byte. This is the same contract in Chromium, Firefox,
  and Safari/WebKit and does not require permission for multiple automatic
  downloads.
- Filenames are conservative and include dataset/field/view info, e.g.:
  - `<dataset>_<color-field>_<view>_<timestamp>.svg`
  - `<dataset>_<color-field>_<view>_dpi300_<timestamp>.png` (when exporting multiple DPIs)
  - `<dataset>_<color-field>_<view>_batch_<timestamp>.zip` (batch download)
  - `<view>` is `multiview` for a grid, and `<color-field>` is dropped when the
    grid's panels do not all use the same field. A view still labeled with
    its color field adds no `<view>` segment, so the field appears once.

:::{important}
Exports can embed provenance metadata that may include **dataset names/ids, the
name of the local folder or file you loaded, and source URLs** — but never a
filesystem path. If you are sharing figures publicly, skim
{doc}`05_metadata_and_provenance` for the exact inventory and for how to inspect
or strip metadata.
:::

---

## Interface reference

```{figure} ../../../_static/screenshots/figure_export/panel-overview.png
:alt: The Figure export panel with its four collapsed groups, Framing, Labels and annotations, Style and Download, above the Export button, with the pointer on Export.
:width: 532px

The Figure Export panel groups framing, labels, style, and download settings before the explicit Export action.
```

---

## Recommended reading order

1) {doc}`01_figure_export_goals_wysiwyg_and_reproducibility`
2) {doc}`02_export_ui_walkthrough`
3) {doc}`03_export_formats_and_renderers`
4) {doc}`04_quality_knobs_and_best_practices`
5) {doc}`05_metadata_and_provenance`
6) {doc}`06_edge_cases`
7) {doc}`07_troubleshooting_figure_export`
8) {doc}`08_screenshots` (verified interface captures)
9) {doc}`09_reference_implementation_notes`
10) {doc}`10_figure_page` (several panels as one figure)

```{toctree}
:maxdepth: 1
:hidden:
:glob:

[0-9]*
```
