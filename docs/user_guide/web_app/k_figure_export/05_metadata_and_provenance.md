# Metadata and provenance

**Audience:** computational users + anyone preparing manuscripts (reproducibility)  
**Time:** 10–20 minutes  
**What you’ll learn:**
- What provenance/metadata is attached to exported figures (if supported)
- What information you should record even if it is not embedded automatically
- A template “methods” sentence/block for papers

**Prerequisites:**
- A dataset loaded
- You can export at least one figure (see {doc}`02_export_ui_walkthrough`)

---

## What “provenance” means for a Cellucid figure

Provenance is the answer to:

> “What exactly am I looking at, and how could I recreate it?”

For a Cellucid figure, that usually means recording:

**Data identity**
- dataset name and dataset id
- how the dataset was loaded (local folder, server, URL, notebook)
- *ideally* a version/commit hash for the dataset file, if you maintain one

**View identity**
- which view was exported (live view vs a snapshot view, or multiview grid)
- the dimension (1D/2D/3D)
- camera pose/projection (implicitly captured by the export, but you still want the saved state)

**Scientific state**
- active color-by field (and whether it is categorical vs continuous)
- legend mapping (category colors or colormap)
- filters/visibility (what was hidden at export time)
- highlights/selection emphasis (if used)

**Export settings**
- figure width (millimetres, or the journal column) and text sizes (points)
- format (SVG vs PNG)
- DPI (for PNG)
- the vector point strategy (Full vector, Optimized vector, or Hybrid)
- include axes/legend/title/background
- frame export crop rectangle (if used)

:::{tip}
If you saved a session bundle right before exporting, you captured the view/scientific state and the export settings together.
:::

---

## What metadata is embedded into exports

Cellucid exports embed metadata by default (there is no “metadata off” toggle in the current UI).

Every panel’s record is read out of the same atomic snapshot the panel is drawn
from — the camera and render state, the point positions, colors and
transparency the viewer is drawing with, that view’s own filters, and its legend
— so an export cannot stamp a figure with a view it did not draw. That snapshot
carries the view itself into the figure rather than an approximation of it: the
atmospheric fog that carries depth and, under **Background: Match viewer**, the
viewer’s own paper with the grid, floor or look it draws. The paper’s luminance
chooses the ink for the title, axes, legend, and selection badge.
The bounded differences are listed in {doc}`06_edge_cases`.

:::{important}
**Provenance is per panel.** A multi-panel export makes one provenance claim for
a file that shows several different views, so the record carries **one entry per
rendered panel** — its own view, color field, and filters. There is no top-level
`view`, `field`, or `filters` value that could be read as applying to the whole
figure. A single-view export is simply the one-entry case.
:::

### PNG metadata (UTF-8 iTXt chunks)

PNG exports include standard uncompressed `iTXt` fields:
- `Software`: `Cellucid (cellucid.com)`
- `Website`: `https://cellucid.com`
- `Creation Time`: ISO timestamp
- `Dataset` and `Dataset ID` (when known)
- `Color Field`: **only when every exported panel uses the same color field.**
  A single-view export always carries it (when a field is active); a multi-panel
  export whose panels use different fields omits the key entirely rather than
  claiming one panel's field for the figure. The per-panel record below is then
  the only truthful answer.
- `Source File` — a URL for a remote dataset, or, for a local one, just the
  **name** you gave the folder or file. It is never an absolute path: a browser
  does not hand a page one, so nothing above that name can appear here. See
  {ref}`figure-export-source-file-privacy` below.
- `Description`: a human-readable summary, one clause per panel
- `Comment`: a compact JSON blob with the structured record

PNG exports also record their resolution: a `pHYs` chunk of the chosen DPI (300
dpi is 11,811 pixels per meter), so Word, Illustrator, Inkscape and journal
checks place the figure at its intended size instead of assuming 72 dpi.

### What `Description` looks like

Every panel appears with the letter it is drawn with, its field, and its own
filters. A single-view export drops the letter (there is only one panel):

```text
Views: Live (Field: cell_type; Filters: none) • Source: https://example.org/pancreas
```

A grid names each panel separately, as its title says it: a view you named
(double-click its row in **Compare views**) by its name, any other by its label:

```text
Views: A. Live (Field: cell_type; Filters: total_counts: 500.00 – 12000.00) | B. Endoderm (Field: leiden; Filters: none) • Source: pancreas
```

A figure of a subsample ({doc}`../b_data_loading/21_subsampled_loading`) says
so between the views and the source, with the cells' digest the Session panel
shows:

```text
Views: Live (Field: cell_type; Filters: none) • Cells: a subsample, 228,245 of 2,282,447 (uniform, seed 0; cell set 3f2a00c1d2e3f405) • Source: …
```

What a view draws beside its cells' colors stands between its field and its
filters: a vector field, a PAGA graph, the connectivity edges (how many of them
the figure holds), the image of a tissue, and a view drawn as a smoke cloud:

```text
Views: Live (Field: cell_type; Connectivity edges: 250,000 of 1,204,113 visible edges; Filters: none) • Source: …
Views: Live (Field: cell_type; Tissue image under the cells at 40%, as on screen; Filters: none) • Source: …
Views: Live (Field: cell_type; Drawn as a volumetric smoke cloud (a density of the visible cells), as on screen; Filters: none) • Source: …
```

Read it as: `Views:` then one `Panel. Name (Field: …; Filters: …)` clause per
panel joined by ` | `, then (for a subsample) the cells, then the source. `none` means exactly that — no color
field, or no active filter. A panel's filters are the ones in force in that
view, including a gene range filter, whether or not the view is the focused
one; a filter you disabled in Filters hides nothing and is not listed. The SVG `dc:description` is built by the same code,
so it is identical text for the same export.

### What `Comment` looks like (structured JSON)

```json
{
  "generator": "https://cellucid.com",
  "exporter": { "name": "Cellucid", "website": "https://cellucid.com" },
  "exportedAt": "2026-05-14T09:12:44.108Z",
  "dataset": {
    "name": "Pancreas", "id": "pancreas", "sourceType": "link",
    "baseUrl": "https://example.org/pancreas", "userPath": null,
    "source": { "name": null, "url": null },
    "citation": null,
    "cells": null
  },
  "views": [
    {
      "panel": "A", "id": "live",
      "label": "cell_type • total_counts: 500.00 – 12000.00", "name": null,
      "field": { "key": "cell_type", "kind": "category" },
      "filters": ["total_counts: 500.00 – 12000.00"],
      "vectorField": null
    },
    {
      "panel": "B", "id": "view_2", "label": "leiden", "name": "Endoderm",
      "field": { "key": "leiden", "kind": "category" },
      "filters": [],
      "vectorField": null
    }
  ],
  "export": {
    "format": "png", "width": 692, "height": null, "dpi": 300,
    "strategy": null, "includeAxes": true, "includeLegend": true,
    "legendPosition": "right", "background": "white",
    "backgroundColor": "#ffffff", "crop": null
  }
}
```

Notes on reading it:
- `dataset.source` is where the data comes from and `dataset.citation` how to
  cite it, as one line (the text, then its address unless the text carries
  it), both from the dataset's `uns['cellucid']`; `null` when it has none.
- `dataset.cells` is `null` when every cell is open; for a subsample it is
  `{"open", "of", "method", "digest"}`: the cells shown, the dataset's, how
  they were chosen, and their cell-set digest.
- `views` always has one entry per rendered panel, in drawing order.
- `panel` is the drawn panel letter (`A`, `B`, … `AA`) in a multi-panel export
  and `null` in a single-view export, where no letter is drawn.
- `label` is the view's own label (its field and filters, as its title chip
  says them); `name` is the name the view was given, which titles its panel,
  or `null` when it has none (the panel is then titled by `label`).
- `field.key` / `field.kind` are `null` when the panel has no active color
  field; `kind` is `"category"` or `"continuous"`.
- `filters` lists only real restrictions; the app's “No filters active”
  placeholder never enters the record, so an unfiltered panel gets `[]`.
- `vectorField` is the vector field drawn as arrows, as `{"name", "drawn"}`
  (`drawn` says how the arrows were made), or `null`.
- Four keys stand in a panel's entry only when it draws the thing: `edges`,
  the connectivity edges, as `{"drawn", "visible", "total"}` (`visible` is
  `null` while the visible ones are still counted); `paga`, the PAGA
  graph and what it was computed on; `tissueImage`, how strong the image of the
  tissue stands under its cells, up to 1; and `drawnAs`, which says that the
  panel shows the volumetric smoke cloud in place of its points.
- `export.dpi` is `null` for SVG jobs, and `export.strategy` is the explicit SVG
  point strategy (`null` for PNG-only requests).
- `export.width` is the figure's width in figure pixels (1/96 inch: 692 is a
  183 mm double column), which the figure fills, and `export.height` its height,
  or `null` where its plots make it. A picture of a view asked for in
  a box (`view.picture`) records the box's width and height.

### SVG metadata (RDF / Dublin Core + Cellucid JSON)

SVG exports include a `<metadata>` block with:
- Dublin Core fields: creator, publisher, relation, date, source, identifier,
  and a `dc:description` that is the same text as the PNG `Description`
- `cellucid:colorField` — present under the same rule as PNG `Color Field`:
  only when every panel shares one field
- `cellucid:sourceFile` — the same value as the PNG `Source File`: a URL for a
  remote dataset, or the folder/file name for a local one, never a path
- `cellucid:json` — the same structured blob as the PNG `Comment`, differing
  only in `export.format` (`"svg"`) and `export.dpi` (`null`)

Because both formats are built from one source — including the source line —
the SVG and the PNG of a single export cannot disagree about what they show.

### PDF metadata (XMP)

A PDF is made of the figure's SVG and holds the SVG's record whole, as its XMP
metadata: the same Dublin Core fields and `cellucid:json`, whose
`export.format` says how the figure was drawn (`"svg"`). Its document
properties say the figure's title and the version of Cellucid that made it.

### Filenames (also part of provenance)

Exports are named conservatively:
- `<dataset>_<color-field>_<view>_<timestamp>.svg`
- `<dataset>_<color-field>_<view>_dpi300_<timestamp>.png` (when exporting multiple DPIs)
- `<dataset>_<color-field>_<view>_batch_<timestamp>.zip` (multi-file export)

Two segments behave differently for a multi-panel export:

- `<view>` is the exported view's name for a single-view export (its label
  when it has no name), and the literal `multiview` for a grid. A view whose label is just its color field
  (one you never renamed) adds no segment of its own, so the field is not
  written twice: `<dataset>_<color-field>_<timestamp>.png`.
- `<color-field>` is **omitted** when the panels do not all share one color
  field, for the same reason `Color Field` is: a filename may not name a field
  that only some panels use. A grid where every panel shares the field keeps the
  segment.

This makes it easier to tell “what is this file?” even without opening it.

A batch ZIP adds no alternate scientific representation: each entry is the
same native artifact, with its own embedded metadata, that the corresponding
single-file renderer produces.

:::{important}
The embedded metadata is useful, but it does not replace version control. For long-term reproducibility, also record:
- the Cellucid app version/commit (if you have it), and
- the dataset version you used.
:::

---

## Recommended “methods text” template (for papers)

Use this as a starting point and adapt to your norms/journal requirements:

> “Figures were generated in Cellucid (cellucid.com; version/commit: ___) from dataset ___ (dataset id/version: ___). The exported view used color-by field ___ with filters ___ applied. The interactive state (camera, fields, and filters) was saved as a session bundle (___). Figures were exported ___ mm wide using ___ format (___ DPI for PNG) and ___ strategy (full/optimized/hybrid).”

If you used point reduction (optimized vector), add:

> “For SVG export, points were reduced using density-preserving sampling to keep approximately ___ points for visualization.”

If you used a crop (Frame export), add:

> “Figure framing used an export crop without changing the interactive camera view.”

For a multi-panel figure, state each panel separately — the embedded
`Description` already lists them in that form, so you can copy it:

> “Panel A shows ___ colored by ___ (filters: ___); panel B shows ___ colored by ___ (filters: ___).”

---

## How this relates to sessions and sharing

### Is a session bundle sufficient?

A session bundle is the best way to preserve the interactive state (views, cameras, filters, fields, highlights).
However:
- figure export UI settings are **not** stored in sessions,
- so you still need to record export settings (or recover them from embedded metadata in the exported file).

### What if the dataset changes?

If the dataset changes between exports (common in iterative pipelines):
- field keys can change,
- category ordering can change,
- legends can change,
- filters can target different distributions,
- and a “re-export” may not match.

For manuscript figures, treat the dataset file as immutable once you start final export production.

### How to package for collaboration

To make a figure reproducible for a collaborator, share:

1) the dataset file (or a stable URL), plus
2) the session bundle, plus
3) the exported artifact(s) (SVG/PDF/PNG), plus
4) (optional but recommended) a short README describing export settings and any post-processing.

:::{important}
If you need to share figures publicly, inspect embedded metadata first. It can
contain the name you gave a local folder or file, and the URL a remote dataset
was fetched from — which for a GitHub source names the account, repository and
branch. See {ref}`figure-export-source-file-privacy` below.
:::

---

## Say it plainly: what an exported file can carry that you did not intend to share

Every Cellucid figure — PNG, SVG and PDF, every time, with no opt-out in the panel —
carries a machine-readable provenance record. Some of what goes into it is
information a reader would not think of as part of a picture. Before a figure
leaves your machine, know that it can contain:

- **Where the data came from.** The address the dataset was opened from. For a
  GitHub repository that names the account, repository and branch; for a
  Google Drive or OneDrive file, its share page — including for a private file
  you were signed in to read.
- **A name from your own disk.** If you opened a local file or Zarr folder, the
  file or folder name you chose is embedded, and it is the *first* thing used for the
  human-readable source line.
- **What you colored by — including gene symbols.** The color field key of
  every exported panel. For a gene, that is the gene symbol.
- **Your filters, in words.** Each panel's active filter lines, including the
  names of the categories you hid.
- **Every panel, not just the one you were looking at.** A multiview export
  stamps all its panels' fields and filters.
- **The names you gave things.** View labels and user-created field and category
  names — which, if you built a categorical field from highlight pages, are
  names you typed.
- **When.** A UTC timestamp in the metadata and a local-clock timestamp in the
  filename. Comparing the two reveals your time zone.

Two of these also land in the **filename**, before anyone opens the file: the
color field key and the view label.

What is **not** embedded, which is worth knowing so you do not over-worry: no
session identifier, no serialized app state, no page URL, no `localStorage`, no
browser or user-agent string, and no GitHub credential or token of any kind.

And one thing that is not metadata at all but travels just as far — the **Title**
box is pre-filled for you, from the dataset name and the colored field (and any
categories of it you hid), and it is *drawn into the image*:

```{figure} ../../../_static/screenshots/figure_export/labels-annotations.png
:alt: The Figure export section with its Labels and annotations group open and Framing, Style and Download folded: the Title box pre-filled, starting with the dataset name; the Annotations checkboxes Axes, Legend, Reference grid, 3D orientation and Depth sort; the X and Y axis labels; Legend: Right; Emphasize selection, unchecked; and the Export button at the bottom.
:width: 532px

The **Title** box is not empty by default. It is pre-filled with the dataset
name and the colored field, and, when you have hidden some of its categories,
which ones as the Filters list says it (the smaller side: "hiding B1 cells" or
"showing only B cells, T cells"). Clear it if you do not want the dataset's name
printed on the figure.
```

(figure-export-source-file-privacy)=
### What the file can and cannot reveal about you

Every dynamic value was traced to the code that produces it:

- `Creation Time` is UTC, so it does not reveal your timezone.
- `Source File` carries a **name** or a web address, never a local path.
  Opening a file or folder from your computer contributes its name (a `.zarr`
  folder's name; an `.h5ad`, `.zarr.zip` or other file's name). Any other
  dataset contributes the source URL its file states in
  `uns['cellucid']['source']`, when it states one, or else the page it was
  opened from: a link's record or share page (a GitHub, Zenodo, Google Drive
  or OneDrive page, for example), a catalog entry's URL, or, for
  `cellucid serve` and a browser-tab viewer, the server's route for that
  dataset (`http://127.0.0.1:<port>/_cellucid/anndata/…`), and for a notebook
  widget the same route under the reserved address the widget answers
  (`https://host.cellucid.invalid/_cellucid/anndata/…`) — never a filesystem
  location.
- There is no access token in any of these: a Google Drive or OneDrive sign-in
  token is never part of an address, and the viewer token of a Python or R
  viewer never enters the figure.
- No session identifier, page URL, browser storage, or user-agent string is
  written.

The one identifying thing that **is** written is the name you chose for your
folder or file. That is deliberate — it is what makes the figure traceable to
its data — but if that name is itself sensitive, rename the folder before
loading it, or strip the record as below.

### If you need a figure with none of this

Strip it after export rather than hunting for a switch that does not exist:

- **PNG** — the record lives in `iTXt` chunks. `exiftool -all= figure.png`
  removes them; `exiftool figure.png` lists them first so you can see what you
  are removing.
- **SVG** — the record is one `<metadata>` element at the top of the file, plus
  a `cellucid:json` element inside it. Both are plain text and can be deleted in
  any editor.
- **PDF** — the record is the file's XMP metadata, and its title and version are
  its document properties. `qpdf --remove-metadata --remove-info figure.pdf
  clean.pdf` writes the file without both.

Removing the record does not change a single drawn pixel. Re-check the **Title**
separately: that one is pixels.

Related pages:
- {doc}`../l_sessions_sharing/index`
- {doc}`../o_accessibility_privacy_security/02_privacy_model`
- {doc}`01_figure_export_goals_wysiwyg_and_reproducibility`

---

## Next steps

- {doc}`07_troubleshooting_figure_export` (missing metadata, unexpected outputs)
- {doc}`06_edge_cases` (datasets/legends that stress the export pipeline)
