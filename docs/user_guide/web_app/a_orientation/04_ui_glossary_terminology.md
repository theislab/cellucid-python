# UI glossary (terminology)

**Audience:** everyone (this is the shared vocabulary)  
**Time:** 10–20 minutes (skim now, return later)  
**What you’ll get:** exact meanings of UI terms so the rest of the docs feel predictable

---

## How to use this page

- If you’re new: read the **bold terms only**.
- If you’re debugging something subtle: read the “Scope / persistence” notes under each section.

:::{tip}
This glossary is written to match the app UI language, even when a “technical” term might be more precise. The goal is: when the docs say “view” or “snapshot”, you know exactly what screen element/state is meant.
:::

---

## UI map (one screenshot you’ll reuse everywhere)

```{figure} ../../../_static/screenshots/web_app/window-orientation-map.png
:alt: The whole application window with the Pancreas sample loaded, the sidebar showing Coloring & filtering with the embedding colored by clusters, and the eight-row legend beside the matching colors on the canvas.
:width: 1440px

The vocabulary below maps onto this picture. **Sidebar** on the left,
**canvas** on the right, **legend** in the sidebar's *Legend* section, and the
**count line** in the *Filters* section of *Coloring & filtering* telling you
how many of the dataset's cells are currently drawn.
```

---

## Panels and windows

- **Sidebar sections**, top to bottom: Session, Coloring & filtering (right
  under Session, so the legend of the field a dataset opens colored by is
  near; a browser's first visit opens the sidebar scrolled to it, later
  visits at the top), State, Agents, Visualization, Navigation, Compare views,
  Community annotation, Highlighting, Analysis, Camera path, Figure export,
  Keyboard shortcuts and Benchmark.
- **Docked / floating panel**: a sidebar section is docked in the sidebar. Its
  ⧉ button (or dragging its header off the sidebar) undocks it into a floating
  window over the plot; the dock button in that window's header puts it back
  where it was.
- **`Dock all`**: while any section floats, a button at the top of the
  sidebar, below the logo, docks every floating section back into its place in
  one step ("Dock all 3 panels"; with one, it names it: "Dock Navigation").
  It is gone when nothing floats. Analysis windows are not sidebar sections and
  stay where they are.
- **Inside the screen**: a floating window — a sidebar section, an analysis
  window or an analysis's expanded view — is never wider or taller than the
  visible screen (below the sidebar's toggle and beside or above the open chat;
  on a phone, above the panel's bar and the on-screen keyboard); a taller content scrolls inside it. When
  the window shrinks or the phone turns, every window is moved and cut to fit,
  and widening it again gives each its own size back.

---

## Startup and build identity

- **Empty viewer**: what stands where the cells will be while no dataset is
  open: the datasets you opened last (**My datasets**), **Open a file…**, **Open
  a folder…** and the samples. A visit begins with it, or with your last dataset
  where the browser can open that by itself. A startup whose address already
  names its data (a Python or R viewer, a `cellucid serve` server, or a `?data=`
  link) opens that data.
- **Start over**: beside **Open data** in the Session section, closes the dataset
  that is open, or stops the one that is opening, and goes back to the empty
  viewer. Your work on it is kept. It shows only while there is something to
  close; a viewer in a notebook or in another page has none.
- **Logo**: at the top of the sidebar, leads to
  [www.cellucid.com](https://www.cellucid.com) in a new tab.
- **Default background**: **Studio (light)** in a fresh browser profile. A user-selected
  background remains an explicit preference (see [Background](#background)).
- **Version**: the release version printed first in the sidebar footer. The
  web app, the Python package and the R package share it and are released
  together, so one number names the three.
- **Build**: the web build identity printed after the version in the sidebar
  footer. Include this exact value in bug reports so maintainers can identify
  the HTML, JavaScript, CSS, and asset inventory you exercised; it changes on
  every deployment, the version only at a release.

```{figure} ../../../_static/screenshots/web_app/startup-loaded-build.png
:alt: The Suo atlas loaded, with every sidebar section collapsed so the footer shows, ending in the Version and Build line.
:width: 1440px

The Suo sample on the light **Studio** backdrop; with every section collapsed, the footer at the bottom of
the sidebar names the version and the build. The capture shows the build it was taken from, not the one you are
running — read yours off your own footer.
```

---

## Compact help (`i`) buttons

- **`i` help button**: opens supplemental guidance for the nearby control. It
  does not replace the control's visible action label or current-state text.
- Click the button, or focus it with {kbd}`Tab` and press {kbd}`Enter` or
  {kbd}`Space`, to open its help dialog. Only one help dialog opens at a time.
- Press {kbd}`Escape`, move focus outside the dialog, or click elsewhere to
  close it.

See {doc}`../o_accessibility_privacy_security/01_accessibility` for the complete
keyboard and screen-reader behavior.

---

(names-shown-whole)=
## Names longer than their place

A field, a gene, a category or a file can have a name longer than the sidebar is
wide. Its place then shows the beginning and "…". One rule holds for every
select, search box, button and row:

- **Point at it** and rest there for a moment: the whole name shows beside it.
  On a touch screen, tap a row's name; a second tap puts it away.
- **Go to it with the keyboard:** the whole name shows while the control has the
  focus. For a row it is the control on its line, such as a category's checkbox.
  {kbd}`Escape` puts it away.
- **Open the list:** it has every name whole. Nothing shows beside it then.

What is not part of a name stands beside the select, at the end of its label,
so it is never the part cut off: **voting** or **voting closed** (a field of a
{doc}`community annotation <../j_community_annotation/index>`), **renamed** (a
field you gave another name) and **missing** (a choice that is no longer there).
In the open list, a heading says the same over the names it holds for.

---

(job-cards)=
## Job cards

Everything that takes longer than a second and can be followed -- a save, an
export, a read, a computation, a session load -- shows one **job card**, at the
bottom right (an analysis also shows it in its own panel). Every card has the
same parts, whatever the job:

- **the title**, which names the job (`Save AnnData with this state`, `Export the
  figure`; a computation or an analysis by its own name, `UMAP`) and stays when
  it ends. Several jobs can run at once, each on its own card;
- **the bar**: how far the job has come. While that is not known the bar only
  moves back and forth, and no percentage is shown;
- **one line**: the share done, the speed of its reads and the time left, as far
  as each is known (`53% · 12 MB/s · ~13 s left`; the time once the pace holds). A job that is not moving says
  why in a word (`Queued`, `Waiting`, `Stopping…`), one that says nothing
  measurable yet reads `Working…`;
- **the (i)** beside the title: the step under way (`Writing the copy`), the
  amount read or done (`162 MB read`) and what else there is to know. It keeps
  up with the job while it is open;
- **Cancel**, where the job can be stopped.

When the job ends, the bar goes and the line says how it ended: `Done in 45 s`
(or what came of it, `Saved in 45 s · 9.8 GB`, `412 significant genes`),
`Canceled after 12 s`, or that it failed and why, in the words that fit (`Failed: No cell list beside the matrix`). The (i) holds
the outcome in a full sentence, what to do next and a failure's technical details. A finished or canceled card leaves by itself after a few seconds, unless
its (i) is open; a failed one, and any card with **Details**, stays until you close it, and a failed one goes when
you start the same work again. An error, and the notice of a session that left something out, stay until you close them
too. No card leaves while
the pointer is over the cards or the keyboard focus is in them.

Five cards show at once, two on a phone. One more puts the oldest under the line `Show 1 earlier message`, with what
it offered; one that stays until you close it is back as soon as a running job's card has left its place.

While a dialog is open (Save, Open, a confirmation, an agent's), the cards stand beside it, never over it: to
its right, left, below or above it. Where there is no room for all of them, those that wait for you (a failure, a
choice) come first, and one line, `Show 3 earlier messages · 1 failed`, holds the others and says when one of them
waits; in a small window the line stands alone under the dialog, and over an analysis's expanded view that fills
the window it stands in the view's header: a message never changes the view's size. Press it to see them all over
the dialog, and press it again, or `Esc`, to put them back. When the dialog closes, every card is back at the
bottom right. On a phone the open panel, an analysis window and the open chat fill the screen as a dialog does, and the
cards or their line stand beside them in the same way. An agent's question asked while a dialog is open stands beside it the same way, or as a button
(`Claude asks…`) where there is no room for it.

---

## Render mode and maturity tags

- **`Render mode`**: the dropdown that decides how points are drawn. It has
  exactly two options: `Points`, the default, which draws one point per cell;
  and `Volumetric smoke cloud (beta)`, which draws a continuous density cloud,
  colored by the active field, instead. **“Smoke mode”** in these pages always
  means the second one.
- **Maturity tag**: a small pill beside a control's label naming how finished
  the currently selected option is. It describes the option you chose, not the
  control it sits next to.
- **`Beta`**: the only maturity tag in the app. It sits beside `Render mode`
  and appears only while `Volumetric smoke cloud (beta)` is the selected mode;
  `Points` never wears it, and nothing else in Cellucid is tagged.
- Its hover text reads
  `Volumetric smoke cloud is in beta: it is slower than points, and a figure draws it in PNG and Hybrid SVG only.`

See {doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke` for
what beta means in practice for that mode.

## Background

- **`Theme`**: the **Visualization** dropdown that sets the colors of the
  interface: `Light` (the default), `Dark`, or `System`, which is as your
  computer is set and changes with it while the page is open.
- **`Background`**: the **Visualization** dropdown that sets what is drawn
  behind the cells. Its twelve options sit in two groups, **Light** (`White`,
  `Grid (light)`, `Studio (light)`, `Atelier (light)`, `Abyss (light)`,
  `Aurora (light)`) and **Dark** (`Black`, `Grid (dark)`, `Studio (dark)`,
  `Nebula (dark)`, `Abyss (dark)`, `Aurora (dark)`); the two lists pair up
  line by line, so `Nebula` is `Atelier`'s dark twin. The category labels and a
  tissue's scale bar are written dark on a light one and light on a dark one,
  whichever theme the page has:
  - `White` and `Black`: a plain color, nothing drawn.
  - `Grid (light)` and `Grid (dark)`: a matplotlib-style grid box
    of ruled walls around the data.
  - `Studio (light)` (the default) and `Studio (dark)`: a calm stage on a neutral gray or
    charcoal. A 3D view in Orbit or Free-fly stands on a **floor**: one plane
    just under the lowest cell, ruled with hairlines that fade out long before
    its edge and with a soft pool of shade (light) or light (dark) under the
    data. It is the same ruled floor from every angle, straight down
    included; it fades only where the camera sees it nearly edge-on, and once
    the camera has gone below it the stage is plain, as under a real floor. A
    1D or 2D view, and any view in Planar navigation, sits on a **dot
    surface** instead, like dotted paper behind the cells. Which of the two a
    view shows follows its embedding's dimension and its navigation mode,
    never the camera angle, so rotating a view never swaps them. Rules and dots
    keep the same on-screen size at every zoom and screen density, and their
    spacing steps by fives as you zoom, crossfading so the pattern never
    crowds or empties.
  - The **looks** are painted, three-dimensional settings. Each turns with
    the camera like the sky around a room, and a nearer layer (a dust shell,
    marine snow, a sea of clouds, the studio floor) slides against it as you
    orbit, pan or zoom, so the stage has depth in 3D and in 2D:
    - `Atelier (light)`: an endless paper studio. The cells cast a soft
      contact shadow on the floor (in 2D, on the paper behind them) that
      follows filters and representation changes; seen from below the floor,
      the paper glows with the shadow showing through.
    - `Nebula (dark)`: deep space, a nebula and a star field whose colors are
      taken from the colors the cells are colored by.
    - `Abyss (light)` and `Abyss (dark)`: sunlit shallows over a caustic-lit
      sea floor, and the deep ocean with light shafts and glowing marine snow.
    - `Aurora (light)` and `Aurora (dark)`: a dawn sky with clouds and sun
      haze, and a night sky with aurora curtains over a sea of clouds.

    The cells stay the brightest (dark looks) or darkest (light looks) things
    on the stage: every look keeps its large areas outside the lightness range
    of the category palettes, and stars behind the cells are dimmed. A look is
    prepared in the background the first time you choose it (a fraction of a
    second; the stage shows the look's base color meanwhile, then the look
    fades in) and costs nothing while the scene is still. The sky is prepared
    coarse first and sharpened in steps while the graphics processor keeps up,
    so it appears quickly on every machine and reaches full detail on a
    capable one; a figure always has the full detail. With the system's *reduce motion* setting it appears without
    the fade.
- The choice applies to every view of a grid compare, is remembered in the
  browser, and is saved in sessions. Figure export reproduces the grid box,
  the studio backdrop and the looks; see
  {doc}`../k_figure_export/06_edge_cases`.

---

## Data model terms

- **Dataset**: the loaded data bundle (points + metadata + optional gene expression + optional connectivities/vector fields).
- **Cell**: one row (observation) of the dataset, drawn as a point. The app counts
  cells ("1,234 cells"); *point* names only the drawn mark (**Point size**, the
  performance panel's **Points drawn**).
- **Gene / feature**: one variable/feature; used for gene expression coloring and some analyses.
- **Embedding** (also *representation*): coordinates for points in 1D/2D/3D
  (UMAP/tSNE/PCA/etc). A dataset may carry several embeddings of one dimension
  (the Pancreas sample has a 2D UMAP and a 2D PCA view); each view shows one of
  them, and each dimension has one **default embedding**, which keys `1`, `2`
  and `3` show first.
- **Data mapping**: which stored arrays the dataset is drawn from — the
  embeddings that are turned on and the default of each dimension; under
  **Genes** the modality (of a MuData or a multi-assay object), the expression
  matrix, gene names, values and highly variable genes; the neighbor graph,
  the latent space and the vector fields. Set under **Session › Data mapping**,
  a section collapsed by default whose header says what is mapped in one
  line ("3 embeddings · UMAP 2D")
  ({doc}`../b_data_loading/13_data_mapping`).
- **Best guess**: the default embeddings a file without a UMAP opens on, marked
  *guessed* in the Data mapping checklist.
- **View embedding**: the embedding one view shows, chosen in **Map**,
  at the top of **Coloring & filtering**; the view's row in **Compare views** then reads e.g. `t-SNE · 2D`.
- **Dimension (1D / 2D / 3D)**: the dimension of the embedding a view shows.
- **Connectivity**: a neighbor graph (edges). When enabled, edges are drawn between visible points only.
- **Vector field / velocity overlay**: an optional overlay that visualizes per-cell vectors, bound to the embeddings it was computed on.

---

## Data and loading terms

Every word here appears on a button, a label, or a page in
{doc}`../b_data_loading/index`. Read the short definition; the linked page owns
the detail.

**What the Session panel calls things**, top to bottom: **`Dataset`**;
**`Open data`** (the next four); **`Stored`**;
**`Subsampling`** and **`Data mapping`**, two sections collapsed by default
whose header says what they hold in one line (click it to open; whether each
is open is remembered in this browser, never in a session or the address)

- **`Dataset`**: the box at the top of the panel that describes the dataset
  that is open, and only that one: its name, its cells and genes, its format
  and host (`h5ad file · this computer`), its description, how much has been
  read for data read in place from a host, and a collapsed **`Details`** list.
  With nothing open it says "No dataset open"
  ({doc}`../b_data_loading/01_loading_options_overview`).
- **`Sample dataset`**: the dropdown listing the catalog Cellucid was
  configured to read. On app.cellucid.com that is the twelve built-in samples
  ({doc}`../b_data_loading/12_sample_dataset_provenance`); on a copy you host
  yourself it is whatever catalog you pointed it at. While a linked catalog
  that holds several datasets is connected, it lists that catalog's datasets
  instead and its label reads "Dataset from <host>". A dataset opened from a
  file, a single-dataset link or a server is not listed there; while one is
  open the dropdown reads "Choose a sample…" ("Choose a dataset…" while it
  lists a catalog), as **`My datasets`** reads "Choose a dataset…".
- **`My datasets`**: the datasets you opened in this browser (links, servers,
  files, folders and samples), most recent first; its
  menu offers the five most recent and **`All…`** lists every one, with
  **`Open`**, **`Continue`** and **`Forget`**. While it lists none, its menu
  offers **`All…`** alone, for **`Import…`**
  ({doc}`../b_data_loading/01_loading_options_overview`).
- **`File or folder`**: the **`Open…`** button, which reads a file or folder
  off your own computer. Its menu has **`File…`** (an `.h5ad`, `.zarr.zip`,
  `.h5mu`, `.loom`, 10x `.h5`, or an R `.rds` / `.rda` / `.RData`) and
  **`Folder…`** (a `.zarr` store folder, a Cell Ranger `outs/` folder, a Xenium output folder, a
  SpatialData store or a MatrixMarket folder): a browser's file dialog picks files or a folder,
  never both. Dropping a file or folder
  anywhere on the page does the same. Nothing is uploaded.
- **`Link or server`**: one address bar with an **`Open`** button (Enter works
  too). A port (`8765`), `localhost:8765` or `host:port` connects to a running
  `cellucid serve`; a link or id of data that already lives somewhere (a
  CELLxGENE dataset, a GEO series `GSE…`, a Zenodo or Figshare record, a
  Hugging Face, Dropbox, Google Drive or OneDrive link, the `owner/repo/path`
  shorthand of a public GitHub folder, or a web address of a file, a Zarr
  store folder or a dataset catalog folder) opens it. While
  something is connected and its dataset is shown, one line under the bar
  reads **`Server`** or **`Link`**, the address and **`Disconnect`**
  (**`Forget`** for a link to one file)
  ({doc}`../b_data_loading/14_open_from_link`).
- **`Stored`**: what this browser keeps for later visits, in one line beside
  **`Manage…`** ("1 dataset · 99 MB kept"; every kind on hover, listed and
  removed in Manage…). It says *Reading…* until that is read; while nothing is
  kept, *Nothing stored yet*, and Manage… is off; *No results stored* when only My datasets, files to reopen or
  decoder choices are ({ref}`stored-in-this-browser`).
- **`Subsampling`**: how much of the dataset is read, its header saying it
  while collapsed ("100% cells · genes read for 6%"). It holds **`Cells to open`**
  (which of the dataset's cells are on the map: every one, or a seeded
  subsample) and **`Genes read for`** (of the open cells, how many each gene
  is read for, for a file stored cell by cell; 100% is every open cell),
  with their **`Details`** ({doc}`../b_data_loading/21_subsampled_loading`).
- **`Data mapping`**: which stored arrays the dataset is drawn from (above).

**What the State section calls things**, top to bottom
({doc}`../m_state_history/index`):

- **`Session`**: **`Save…`** writes the history of the dataset shown (or the
  current state only, or the steps only) to a `.cellucid-session` file, or
  keeps it in this browser under a name; **`Open…`** lists every history this
  browser keeps and opens or replays a session file.
- **`History`**: the steps as a graph, with search, **`Undo`**, **`Redo`**,
  **`History settings`** and the **`⋯`** menu (**`Play as a tour`**,
  **`Compare two steps…`**, **`Branch map…`**, **`Recently deleted…`**,
  **`Copy pseudocode`**, **`Copy script`**, **`Save script (.py)`**,
  **`Copy methods`**, **`Print report…`**,
  **`Replay a saved history…`**, **`Start another history…`**, **`Show the
  state at…`**, **`Clear history, keep the state…`**).
- **`Recording`**: the switch that pauses and resumes recording steps.
- **`Main ▾`**: the branch shown; opens the branch picker (branches,
  **`Map ⤢`**, and the history shown, with start another, rename and remove).
- **Branch**, **history**, **turn**, **group**, **bookmark**, **note**:
  {doc}`../m_state_history/index`.

The words behind them:

- **Step**: one change you (or an agent, or a notebook) made, kept in the
  history. **Opened**, the first row, is the dataset as it opened.
- **Branch**: a line of steps; acting after an undo starts a new one and keeps
  the old one. The first is **Main**.
- **History**: one line of work on a dataset, with its own steps and
  branches; a dataset can have several.

**What the data itself is called**

- **Cellucid-ready AnnData**: the AnnData `prepare()` (Python) or
  `cellucid_prepare()` (R) writes — a `.zarr` folder by default, or a
  `.zarr.zip` or `.h5ad` — with a gene-major expression matrix and its name,
  citation and defaults in `uns['cellucid']`. Any AnnData opens; this one
  reads fastest.
  See {doc}`../b_data_loading/07_file_format_expectations`.
- **Dataset catalog**: a folder holding a `datasets.json` file plus the AnnData
  files it lists. Opening the folder's address offers its datasets in the
  dataset picker.
- **`datasets.json`**: the catalog file, listing each dataset's id, its file's
  path inside the folder, and optionally how many cells it holds, the
  dimensions of its maps, a starting view and which one opens by itself.
- **Dataset id**: the stable identifier that decides whether two loads are “the
  same dataset” for sessions and annotation.
  See {doc}`../b_data_loading/06_dataset_identity_why_it_matters`.
- **AnnData**: the single-cell object Scanpy works with. Its parts that matter
  to Cellucid are `obs` (one row per cell — the metadata you color by), `var`
  (one row per gene), `obsm` (per-cell coordinate arrays, where embeddings and
  vector fields live), and `obsp` (per-cell-pair matrices, where the neighbor
  graph lives).
- **H5AD**: one AnnData saved as a single HDF5 file (`.h5ad`).
- **Zarr store**: one AnnData saved as a directory of chunked arrays (Zarr v2
  or v3). The browser reads the folder itself (**Open… › Folder…**, or a
  drop) or zipped as one `.zarr.zip` (**Open… › File…**), a link can name a
  store folder on a web host, and
  the Python server and Jupyter serve the directory itself.
- **Range request**: how the viewer reads an `.h5ad` or Zarr store (and the
  other HDF5 formats: `.h5mu`, `.loom`, 10x `.h5`), opened in the browser or
  served by `cellucid serve` and `show_anndata()` — only the bytes a view
  needs are read, so the expression matrix is never held in memory whole. An
  R object (`.rds`, `.rda`) or a MatrixMarket folder is read once from start
  to end instead.
- **Lazy loading**: gene expression is fetched only when you ask for a gene,
  rather than up front. Which paths are truly lazy is tabulated in
  {doc}`../b_data_loading/01_loading_options_overview`.

---

## Fields, coloring, and legends

- **Field**: something you can color by.
  - **Categorical fields**: discrete labels (clusters, batch, sample).
  - **Numeric fields**: numeric values (QC metrics, scores).
  - **Gene expression / var**: expression of a selected gene/feature.
- **Active field**: the currently selected field that drives coloring (per view).
- **Legend**: the UI element that explains the current coloring.
  - Categorical legend shows categories and their colors.
  - Continuous legend shows a numeric color scale.
- **Color-by**: the act of selecting a field to drive coloring.

The two legends look nothing alike, and telling them apart at a glance is the
fastest way to know what kind of field you are looking at:

```{figure} ../../../_static/screenshots/web_app/legend-categorical-clusters.png
:alt: The categorical legend for clusters: Show all, Hide all and Palette above eight rows, each holding a checkbox, a color swatch and a label; the Ductal row, under the pointer, also shows its 916 cells, a rename pencil and a delete bin.
:width: 488px

**Categorical legend** — checkboxes and swatches.
```

```{figure} ../../../_static/screenshots/web_app/legend-continuous-sscore.png
:alt: The continuous legend for S_score: the Color scale (Viridis) bar with its two end values, Log color scale off and Rescale to range on, each with its (i), and below a rule the Visible range block with Live filtering on, Minimum and Maximum sliders, and Reset (Filter appears only with Live filtering off).
:width: 488px

**Continuous legend** — a color bar and Min/Max sliders. A gene uses this one
too.
```

Scope note:

- In multiview, the “active field” is typically **per view** (each view can show a different coloring).

---

## Views, snapshots, and “small multiples”

These terms are the most important for understanding Cellucid.

- **View**: one panel that renders the dataset with its own state (embedding, camera, navigation mode, coloring, filters); highlights belong to cells and show in every view.
- **Live view**: the view a dataset opens with, *View 1* in the interface.
- **Snapshot view** (also “kept view”): a view created by clicking **Keep view**, *View 2*, *View 3*, … in the interface; used to compare multiple states side-by-side.
- **Multiview**: the overall feature of having multiple views/snapshots.
- **View layout**
  - **Grid compare**: shows all views in a grid.
  - **Edit selected view**: shows only the active view so you can edit it precisely.
- **Active view**: the view you are editing/configuring (the row selected in **Compare views**).
- **Focused view**: in grid mode, the view under your last click; this determines which view the camera controls target.
- **View row**: the row representing a view in **Compare views**: its number, what it shows (`UMAP · 3D`), its field, `linked`, its navigation mode (`Orbit`/`Pan`/`Fly`) and `×`.
- **Link cameras**: views that show the same embedding share one camera and navigation mode; views of different embeddings always keep their own.

Scope note:

- Cellucid stores camera state and navigation mode **per view** and switches to them when you focus a different view.

---

## Navigation and camera terms

- **Orbit**: rotate around an anchor (best for 3D).
- **Planar**: pan/zoom as if looking at a flat map (best for 2D).
- **Free-fly**: first-person navigation (immersive; supports pointer lock).
- **Pointer lock / Capture pointer**: a browser feature that hides the cursor and reports raw mouse movement (needed for FPS-style looking).
- **Orbit anchor**: a visual compass/anchor indicator shown in orbit mode (optional).
- **Reset camera**: returns the camera to the one the dataset opened with (its session's or preset's), or to the default framing (every open cell in the picture) where it had none or in a dimension it did not open in; the look and the navigation mode stay (the same as {kbd}`R`).
- **Dimension-specific navigation default**: a view showing a 1D or 2D
  embedding starts in Planar; a 3D one in Orbit. A mode chosen for a view is
  remembered for that view in that dimension and takes precedence.
- **Camera path**: a collapsed-at-start panel for user-created keyframes. Its
  transport appears only after two valid keyframes. Playback is stopped by
  default; explicit **Autoplay** starts a ready path immediately and after a
  successful session restore.

---

## Highlighting and selection terms

- **Tool** (under **Highlighting › Selection**): the active interaction tool for selecting points (e.g., lasso).
- **Highlight group**: a named set of highlighted cells (used for comparison/analysis).
- **Highlight page**: a collection of highlight groups (useful when you want multiple “sets” of groups).

Scope note:

- Highlights can be global or per-view depending on the feature; always check the page you’re using (highlighting is documented under {doc}`../f_highlighting_selection/index`).

---

## Analysis and export terms

- **Analysis**: computations driven by the current dataset state (often highlights/groups).
- **Compute**: the group of the Analysis panel whose methods calculate new data and add it to the dataset, as scanpy does: QC metrics, a gene selection, PCA, a neighbor graph, a UMAP, Leiden clusters, a pseudotime and its fates ({doc}`../h_analysis/14_compute_methods`).
- **Computed result**: what one run of a Compute method made, named by where it is found in the dataset (`obs/leiden`, `obsm/X_umap`, `obsp/connectivities`) and listed in the panel's **Computed** row. It is kept in this browser's storage and used like data the file stores; it is **ready**, **not made yet** (named by the state, its values not in this browser: computed when first needed) or **out of date** (something it was computed from changed).
- **Recipe**: everything a computed result's values depend on (the method, its options, what it read, the cells, the seed). A session file can carry a result as its recipe alone; it is then computed again, with the same values, where the file is opened.
- **Figure export**: export an image/vector figure of the current view(s) suitable for papers.
- **Save… / Open…** (under **State › Session**): write or open a `.cellucid-session` file that holds the history of the dataset, or keep one in this browser and open it again.

---

## Scope & persistence vocabulary (used throughout the docs)

- **Global**: one value shared across the entire app/dataset (not specific to a view).
- **Per view**: stored separately for each view/snapshot.
- **Session file**: a `.cellucid-session` file written by **Save…** (explicit user action) holding the history of a dataset, its current state only, or its steps only.
- **Saved state**: a history this browser keeps, written at every step (**Autosave**) or saved under a name ({doc}`../m_state_history/03_saved_states_and_autosave`).
- **Local storage**: persistent browser storage used for small preferences (e.g., theme, background, and the antialiasing preference under the key `cellucid_antialias`).
- **Session storage**: storage that is cleared when the tab closes (used for sensitive tokens like GitHub OAuth in community annotation).
- **Device preference**: a setting that describes the machine you are viewing on rather than the picture you made. A session bundle does not record it, and loading a session never changes it. `Antialiasing` is the only one; the theme, by contrast, travels with a session (`System` as `System`), and the one you picked comes back on your next visit.
- **Automatic (`auto`)**: a stored preference that is a deferral rather than a value. The antialiasing preference has three states — `auto`, `on`, and `off` — and `auto` is the default, and what an absent key means. Cellucid resolves it from the open dataset's cell count and the view's dimension (on below 5,000,000 cells in a 3D view and below 200,000 in a 1D or 2D view, off at or above) and decides again every time a dataset is opened or the view changes dimension. Ticking or unticking the checkbox replaces `auto` with your choice, permanently and in both directions. This is also the second reason a session does not record the setting: a checkbox cannot express `auto`, so restoring a captured tick would turn "let the dataset decide" into a choice you never made.

See {doc}`../l_sessions_sharing/02_what_gets_saved_and_restored` for what a
session file carries.

---

## Next steps

- Choose a workflow: {doc}`05_which_workflow_is_for_me_decision_tree`
- Learn navigation + multiview: {doc}`../c_core_interactions/index`
