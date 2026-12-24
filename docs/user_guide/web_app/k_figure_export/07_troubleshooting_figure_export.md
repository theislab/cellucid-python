# Troubleshooting (figure export)

**Audience:** everyone  
**Time:** 10–30 minutes (depending on symptom)  
**What you’ll learn:**
- How to diagnose common export failures and mismatches
- Which checks to do first (state, format/mode, size)
- Practical fixes and prevention steps

**Prerequisites:**
- A dataset loaded (or at least a reproducible failing state)

---

## Quick triage checklist (do this first)

This checklist resolves a large fraction of figure export reports:

1) **Confirm the active view**
   - In multiview grid compare, click inside the panel you intend to export.
   - If you meant to export all panels, ensure you are in **Grid compare** and have **Export all views (split-view)** enabled.

2) **Confirm visibility**
   - Check filters/visibility: exporting “0 visible points” produces an empty plot (see {doc}`06_edge_cases`).

3) **Try a minimal “sanity export”**
   - Export a small **PNG**: a single column (89 mm) at 150 DPI.
   - If this fails, the issue is likely download permissions, environment, or an internal error (not file size).

4) **Reduce size before debugging**
   - For big exports, first try a single column at 150 DPI.
   - If the smaller export works, scale up cautiously.

5) **Check for Export Fidelity Warnings**
   - **Export blocked** identifies the exact missing requirement. It never
     changes the requested format or strategy.

6) **Check the browser console**
   - Look for `[FigureExport]` errors/warnings.
   - If you’re filing a bug, copy the message and include it (see {doc}`09_reference_implementation_notes`).

7) **Check the expected delivery**
   - One requested file downloads natively.
   - Any multi-file choice downloads one ZIP containing every requested file.

---

## If you see “Export blocked”

Cellucid blocks an export when it cannot exactly match the active view.

Common blockers and what they mean:

- **“Exact point export unavailable”**
  WebGL2 or the required camera matrices are unavailable. Restore that capability
  before exporting.

- **“The smoke cloud cannot be drawn as vector circles”**  
  The view is drawn as a volumetric smoke cloud, and the strategy (**Full
  vector** or **Optimized vector**) writes each cell as a circle. Choose
  **Hybrid** or **PNG**, which draw the cloud as the screen does, or set
  `Render mode` to **Points**.

- **“Density ink cannot be drawn as vector circles”**  
  The view is drawn in the `Density ink` shader quality, a density summed over
  the cells, and the strategy (**Full vector** or **Optimized vector**)
  writes each cell as a circle. Choose **Hybrid** or **PNG**, which draw the
  ink as the screen does, or another shader quality.

There is no “export anyway” action: resolve every listed blocker first.

---

## Symptom: “Export button does nothing”

### Likely causes (ordered)

- Downloads are blocked for the site (popup/download permissions).
- A browser extension blocks blob downloads (privacy tools, ad blockers).
- Export threw an error (check console; an error toast may also appear).
- Export is running but you missed the browser’s download UI indicator.

### How to confirm

- Try exporting a tiny PNG (e.g., 90 mm wide at 150 DPI).
- Check your browser downloads UI (downloads tray/arrow).
- Open the developer console and look for `[FigureExport]` errors.
- Try an incognito/private window (extensions disabled).

### Fix

1) Allow downloads for the site (browser settings).
2) Disable extensions temporarily (or use an incognito window).
3) Export a small PNG first (single column, 150 DPI); then widen it / raise the DPI.
4) If you see a console error, capture it and file a bug with context (see {doc}`09_reference_implementation_notes`).

### Prevention

- Confirm WebGL2 is available before requesting PNG or Hybrid.
- For very large datasets, avoid full vector SVG; use Hybrid or PNG.

---

## Symptom: the export's card ends red (or a notification reads “Export failed”)

### Likely causes (ordered)

- Export size/DPI is too large for available memory.
- Browser/GPU limitations (especially for very large PNG or 3D views).
- Missing required view buffers or render state.

### How to confirm

- Try a smaller export (a narrower width; 150 DPI).
- Try exporting **SVG** (Hybrid) instead of a huge PNG, or vice versa.
- Read the card's (i): it gives the reason, and the exact error under it (also in
  the browser console).

### Fix

1) Reduce the width and/or DPI.
2) Switch strategy:
   - Large dataset → Hybrid (SVG or PDF) or PNG.
   - Medium dataset → Optimized vector.
3) If the error message mentions a missing viewer method (for example, `getViewPositions`), file a bug with the exact error text and the steps that produced it.

---

## Symptom: “The SVG or the PDF is enormous / crashes Illustrator”

### Likely causes (ordered)

- You exported **Full vector** with too many visible points.
- Category explosion: a huge categorical legend dominates the file size (every
  entry is written whole, and the legend and the figure grow to hold them).
- Multi-panel export with many views in a wide figure.

### How to confirm

- Check the file's size (hundreds of MB is a red flag).
- Open it in a web browser first (fast validity check).
- Export again using **Hybrid** or **Optimized vector** and compare file sizes.

### Fix

1) Export it as **Hybrid** (recommended for large datasets and most 3D exports).
2) If you need fully vector points, use **Optimized vector** and tune the “Keep” point count.
3) Reduce legend complexity:
   - move legend to bottom,
   - disable legend,
   - reduce/merge categories upstream if appropriate.
4) Export PNG instead when editability is not required.

### Prevention

- An SVG or a PDF is Full vector until you choose another strategy, and Full vector refuses no size: the **Download** group says how large it will be at most before you press Export. For a large dataset choose Hybrid or Optimized vector.
- Use {doc}`04_quality_knobs_and_best_practices` as your sizing/strategy playbook.

---

## Symptom: “PNG looks different than the viewer”

### Likely causes (ordered)

- The figure is on white paper, the viewer on its own background.
- You changed the active view/field/filters right before export and are looking at a different state than you think.
- A narrow figure scaled up later looks blurry (and its text no longer the size it was set in); export at the width it is printed.

### How to confirm

- Export a small PNG first (to verify state capture works).
- Export again with **Background: Match viewer** and compare.
- Confirm that no **Export blocked** dialog remains unresolved.

### Fix

1) Make the exported plot larger (don’t export tiny and scale up).
2) Use **PNG** (at 300 DPI) or **Hybrid** SVG for 3D/shader-heavy views.
3) Restore WebGL2 in the current environment by resolving the named policy,
   driver, or extension restriction.
4) If text/legend quality is the issue, export SVG (Hybrid) and edit text in a vector editor.

---

## Symptom: “PNG or Hybrid export is blocked”

### Likely causes (ordered)

- WebGL2 is unavailable.
- The active view has not published complete camera matrices.

### How to confirm

- Read the **Exact point export unavailable** details.
- Confirm the active view is fully loaded and the canvas has a WebGL2 context.

### Fix

1) Restore WebGL2 or the missing camera matrices in the current environment.
2) Submit the same PNG or Hybrid request again. Cellucid does not route the
   request to a different renderer.

---

## Symptom: “Legends/axes missing or misaligned”

### Likely causes (ordered)

- Legend/axes are disabled in export settings.
- The panel has no active color-by field, so there is nothing for a legend to explain.
- Font substitution in your downstream editor changes text widths, so a name
  laid out to fit its column can run into the next one.

### How to confirm

- Ensure **Legend** and **Axes** are enabled in the export panel.
- Confirm a color-by field is active in the panel you expected a legend for.
- Open the SVG in a browser to see whether it’s a renderer issue or an editor-specific issue.

### Fix

1) Set the width the figure is printed at (and for PNG, an appropriate DPI).
2) Move legend to **Bottom** or disable legend.
3) For large datasets, use **Hybrid** (reduces SVG complexity).
4) If the issue is editor-specific, try Inkscape vs Illustrator vs browser rendering.

:::{note}
**A colored panel is never exported without a legend.** When the panels do not
all share one field and one legend model (hidden categories included), Cellucid
gives each panel its own legend inside its cell instead of one shared legend.
A panel legend wider than its plot stands below it (every panel legend does
when beside their plots they would not fit the size), and a grid too small for
its legends comes out larger than the size you typed: no legend is dropped and
no name is cut.
:::

---

## Symptom: “My multi-panel file lost the color field in its name and metadata”

### What’s happening

This is deliberate. The filename segment `<color-field>`, the PNG `Color Field`
chunk, and the SVG `cellucid:colorField` tag are figure-level claims, so they are
written **only when every exported panel uses the same color field**. A grid
whose panels are colored by different fields omits all three rather than naming
one panel's field for the whole file.

Nothing is lost: the per-panel records in the PNG `Comment` / SVG
`cellucid:json` blob (and the human-readable `Description`) name each panel's
field individually. See {doc}`05_metadata_and_provenance`.

### Fix

- If you want the field back in the filename and metadata, give every panel the
  same color field and re-export.
- Otherwise read `views[].field.key` from the embedded JSON, which is accurate
  either way.

---

## Symptom: “Export all views didn’t export my whole grid”

### Likely causes (ordered)

- You are not in **Grid compare** (multi-panel export is tied to grid layout mode).
- You have no snapshot views (only the live view exists).
- The “Export all views (split-view)” option was not enabled at export time.

### How to confirm

- Switch to multiview grid compare and confirm multiple panels are visible.
- Export again with “Export all views (split-view)” enabled.

### Fix

1) Create snapshot views (Keep view).
2) Switch to **Grid compare** layout.
3) Enable **Export all views (split-view)** and export.

---

## Symptom: “Frame export crop didn’t work / crop seems wrong”

### Likely causes (ordered)

- Frame export is not enabled (checkbox off).
- You expected the preview to show the cropped output, but you are still in “edit framing” preview mode.
- Your crop frame is effectively full-frame (so the export looks uncropped).

### How to confirm

- Enable **Show preview** and adjust the crop frame.
- Click **Confirm** to switch the preview into a framed preview (so you can see what you will export).

### Fix

1) Enable **Frame export**.
2) Adjust the frame and click **Confirm** to validate.
3) The plot takes the frame's shape and the figure keeps its width, so the frame sets the figure's height; **Lock aspect** keeps the frame's shape while you resize it.
4) Use **Reset** (or double-click) to return to full frame and try again.

---

## Symptom: “The export has fewer connectivity edges than the graph”

A figure draws the edges the view shows, and the view shows the visible edges
up to **Max edges** (the same ones every time), as the screen does. The
metadata says how many (`Connectivity edges: 250,000 of 1,204,113 visible
edges`).

Fix:
- Raise **Max edges** in the connectivity controls before exporting; the
  figure follows it.
- In a Full vector or Optimized vector SVG every edge is an element: hundreds of
  thousands of edges make a file of tens of megabytes. **Hybrid** or PNG keep
  them in the raster.

---

## Symptom: “The export contains sensitive metadata (dataset name/URL)”

### What’s happening

Exports embed provenance metadata to support reproducibility. This can include:
- dataset names/ids in filenames,
- source URLs — for a GitHub dataset, that URL names the account, repository and
  branch,
- local dataset folder or file names (depending on how data was loaded).

It never includes a filesystem path: a browser does not expose one, so nothing
above the folder or file name you chose can appear. The exact inventory of what
is and is not written is {ref}`figure-export-source-file-privacy`.

### Fix / mitigation

See {doc}`05_metadata_and_provenance` for:
- how to inspect metadata,
- how to strip metadata from PNG/SVG/PDF if needed,
- and how to share “data + session + figures” without leaking a private URL or a
  folder name you did not mean to publish.
---

## Next steps

- {doc}`06_edge_cases` (pathological states that stress export)
- {doc}`03_export_formats_and_renderers` (choose modes to avoid crashes)
- {doc}`09_reference_implementation_notes` (developer references)
