# Quick tour (60 seconds)

**Audience:** first-time users (wet lab + computational)  
**Time:** 1–3 minutes  
**What you’ll do:** enter → move → color → keep a snapshot → highlight → export/save

:::{tip}
If you prefer to learn by definition-first, read {doc}`04_ui_glossary_terminology` before this tour.
:::

---

## What a visit begins with

```{figure} ../../../_static/screenshots/web_app/welcome-startup.png
:alt: The window a first visit to Cellucid begins with: Open a file, Open a folder, and the sample datasets, each with its maps and its cells.
:width: 1440px

A first visit opens no dataset by itself: a file, a folder and the samples are
one click each. Beside a sample stand the maps it has (2D, 3D; *No map yet*
where Cellucid makes the first one) and how many cells it holds.
```

- **Open a file…** and **Open a folder…** take your own data; every other way
  is in {doc}`../b_data_loading/01_loading_options_overview`.
- A **sample** opens with one click.
- {kbd}`Escape`, or a click outside the card, closes the window; the same ways
  to open data then stand where the cells will be.
- **When you come back**, your last dataset opens behind the window with your
  work on it. The filled button says how far it is and takes you to it; the
  others you opened stand below, under **My datasets**. A file the browser may
  not read again by itself is first in that list instead: one click opens it
  (Firefox and Safari ask you to choose it again), as it does a sample you
  opened last.
- **Start over** closes what is open, or stops what is opening. Your work on it
  is kept, and it stays first in the list.
- The **logo** at the top of the panel shows the window again at any time.

A link that names its data, `cellucid serve` and a viewer from Python or R open
that data at once, without the window.

```{figure} ../../../_static/screenshots/web_app/startup-loaded-build.png
:alt: The Suo atlas loaded, with every sidebar section collapsed so the footer shows, ending in the Version and Build line.
:width: 1440px

The Suo sample on the light **Studio** backdrop, with every sidebar section collapsed so the footer shows: its last
line is the version and the exact web build. Yours will read a later build than this capture — the value changes
with every web release, which is why bug reports should quote your own.
```

---

## One screenshot “map” (recommended)

This tour references UI areas by name (the app labels). One screenshot makes
the rest of the docs much easier to follow.

```{figure} ../../../_static/screenshots/web_app/window-orientation-map.png
:alt: The whole application window with the Pancreas sample loaded, the sidebar showing Coloring & filtering with the embedding colored by clusters, and the eight-row legend beside the matching colors on the canvas.
:width: 1440px

The whole app on the Pancreas sample. **Left**: one scrollable sidebar of
collapsible accordions — every control in Cellucid is in there. **Right**: the
canvas. The legend swatches and the point colors are the same palette, which
is the single most useful correspondence to internalize: the sidebar and the
picture are always describing the same thing.
```

```{figure} ../../../_static/screenshots/web_app/app-overview-cell-type.png
:alt: The whole Cellucid window with the Pancreas sample colored by cell_type: the sidebar shows Coloring and filtering with the categorical field selected and its eight-row legend, and the 3D embedding fills the canvas in the matching colors.
:width: 1440px

The same sample colored by `cell_type`, with the other sections collapsed so
**Coloring & filtering** sits at the top: the three field selectors, the
legend's eight rows (point at one for its cell count), and **Filters** reading *Showing
all 3,696 cells*. The published counts of every built-in sample are listed in
{doc}`../b_data_loading/12_sample_dataset_provenance`.
```

---

## Fast path (click-by-click)

### 1) Open a sample

1) Choose a sample in the window, then look at the **Session** section, the
   first of the sidebar. (With the first dataset you open, the sidebar moves a
   little further down, to **Coloring & filtering**: scroll it up.) It holds the **Dataset** box, **Open data**, **Stored** (what this
   browser keeps: *No results stored* on a first visit), and two sections collapsed to one line each: **Subsampling**, the share
   of the cells open ("100% cells"; while a large sample such as Suo is still
   reading its cells, "100% cells · reading 197K"), and **Data mapping**, the
   embeddings each dimension opens on ("4 embeddings · UMAP 3D/2D/1D" for
   Suo); click a header to open it.
2) To see another one, choose it under **Sample dataset**. **Pancreatic endocrinogenesis (scVelo)** is the standard
   1D/2D/3D velocity example; see
   {doc}`../b_data_loading/10_standard_pancreas_dataset`.
3) Wait for the **Dataset** box at the top of **Session** to name the dataset
   and its cells and genes.
   Every sample opens each dimension on its default embedding; Pancreas also
   carries a 2D PCA embedding beside its 2D UMAP.

**What success looks like**

- The canvas shows points on the default light studio floor.
- The **Dataset** box shows non‑zero cell and gene counts.

:::{note}
You can also open your own data with **Open…** (**File…** for an `.h5ad`,
`.zarr.zip`, `.h5mu`, `.loom`, 10x `.h5` or R `.rds` / `.rda`; **Folder…** for
a Zarr folder, a Cell Ranger `outs/` folder, a Xenium output folder, a SpatialData store or a
MatrixMarket folder), or a link or a running server through the **Link or server** bar, but those
workflows are documented in
{doc}`../b_data_loading/index`.
:::

### 2) Move the camera

1) Open the **Navigation** accordion.
2) Check the dimension-specific default (each view keeps its own mode):
   - 1D or 2D starts in **Planar**;
   - 3D starts in **Orbit**.
3) In Planar, drag to pan and use the wheel or trackpad to zoom.
4) In Orbit, drag to rotate, use the wheel or trackpad to zoom, and
   right-drag (or Shift-drag) to pan.

The app does not start camera motion by default. **Camera path** starts
collapsed, its top transport is absent until at least two keyframes exist, and
playback begins when you select **Play**. If you explicitly enable
**Autoplay**, a ready path starts immediately and starts again when that
setting is restored from a session.

### 3) Color by a field (metadata or gene expression)

1) Open **Coloring & filtering**.
2) Pick one:
   - **Categorical fields** (clusters, batch, sample),
   - **Numeric fields** (QC metrics, scores), or
   - **Gene expression** (type a gene name into the search box).
3) Look for the legend changing on the left.

```{figure} ../../../_static/screenshots/web_app/field-selectors-three-routes.png
:alt: The Color by heading with its (i), above the three field selectors stacked in order — Categorical obs holding clusters, Continuous obs holding None, and an empty Gene expression search box — the Categorical obs row followed by six small icon buttons, the Continuous obs row by five and the gene row by four, with the pointer pressing the first selector.
:width: 504px

The three ways in, in the order they appear. Only one can be active at a time —
choosing in one clears the other two.
```

**What success looks like**

- The points change color.
- A legend appears/updates (categories or a color scale).

Coloring by a gene looks like this:

```{figure} ../../../_static/screenshots/web_app/window-color-by-gene-ins1.png
:alt: The whole window colored by expression of the gene Ins1 on a Viridis scale from 0 to 1260, almost every cell dark and a small patch at the foot of the lower-right arm bright, with the continuous legend in the sidebar.
:width: 1440px

`Ins1` on the Pancreas sample, on a linear scale: dark means little or none of
the gene, bright means much.
```

Counts open on a **Log color scale** (its switch is in the legend), with the cells
that have none of the gene in gray. That tells little from much; on the linear
scale of the picture only a small patch at the foot of the beta-cell arm is bright.

The legend says `Values: raw counts`: this sample stores the counts, and a cell
sequenced deeper has more of every gene. The **Normalize + log** button there
shows the genes corrected for that, the usual scale for comparing cells
({doc}`../b_data_loading/13_data_mapping`).

### 4) Keep a snapshot (small multiple)

1) Open **Compare views** → **Views**.
2) Click **Keep view**.
3) You should see a new numbered badge/panel.

This is how you compare hypotheses side‑by‑side without losing your current view.

### 5) Make a highlight (selection)

1) Open **Highlighting**.
2) Under **Tool**, choose **Lasso**.
3) Hold {kbd}`Alt` and draw around some cells on the plot, then release: the
   panel shows the step (*Step 1: … cells*).
4) Click **Confirm**: the cells become a highlight group in the list.

Every tool draws with {kbd}`Alt` held, so a plain drag still moves the camera
({doc}`../f_highlighting_selection/02_selection_tools_document_each_tool`);
the **Keyboard shortcuts** section near the foot of the sidebar lists every key.
To go to anything by its name (a gene, a field, an analysis, a setting), press
{kbd}`Ctrl+K` ({kbd}`⌘K` on a Mac) and type it.

On a phone or tablet, turn on **Select mode** on the selection bar at the
bottom of the plot (or in the Highlighting panel) and draw with one finger
instead; two fingers still zoom and pan. The bar then confirms, cancels or
clears the selection without the menu.

### 6) Export or save what you did

Pick one:

- **Save…** under **State › Session** to download a `.cellucid-session` file holding the steps you took, to reopen later. Every step is also kept in this browser as you go, and **State › History** undoes any of them ({doc}`../m_state_history/index`).
- **Figure export** to export a publication‑ready figure of the current view(s).

For a bug report, scroll to the sidebar footer and include its exact **Build**
value. It identifies the web files you exercised and is separate from the
Python package version.

---

## Troubleshooting (quick tour blockers)

### “The canvas is blank” / “WebGL2 required”

Go to {doc}`02_system_requirements`.

### “I can’t rotate/zoom/pan”

Go to {doc}`../c_core_interactions/06_troubleshooting_core_interactions` (focus, pointer lock, nav mode confusion).

### “Keep view does nothing”

You are likely in smoke mode (multiview is points‑only). See {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples`.

---

## Next steps

- Do a first analysis, step by step: {doc}`../h_analysis/11_screenshots`
- Open your own data: {doc}`../b_data_loading/03_browser_file_picker_tutorial`
- Learn navigation + multiview properly: {doc}`../c_core_interactions/index`
- Learn the language of the UI: {doc}`04_ui_glossary_terminology`
