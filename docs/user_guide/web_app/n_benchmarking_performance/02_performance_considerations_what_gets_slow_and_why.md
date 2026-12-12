# Performance considerations (what gets slow and why)

**Audience:** computational users + power users (still readable for everyone)  
**Time:** 15–30 minutes  
**What you’ll learn:**
- Which actions are “hot paths” (and why they get slow)
- The biggest multipliers (`n_cells`, `n_views`, pixels, categories)
- The highest-leverage knobs in the UI (and which bottleneck they target)
- Safe performance workflows that preserve scientific intent

**Prerequisites:**
- A dataset loaded (small is fine; large helps you *feel* the differences)

---

## Start here: “what is the expensive thing?”

Cellucid slowdowns usually come from one of these:

- **Compute something for every cell** (CPU, often `O(n_cells)` or worse),
- **Draw too much every frame** (GPU, often scales with pixels and views),
- **Load too much data** (I/O, often scales with bytes requested and latency).

This page maps *common user actions* to their likely bottleneck and the most effective knob.

If you haven’t read the mental model yet, start with {doc}`01_performance_mental_model`.

---

## The “cost model” by interaction (what scales with what)

### Loading data (dataset + fields + genes)

**What tends to scale with bytes:**
- initial dataset load (embeddings + metadata),
- loading gene expression chunks on demand (for a dense `X` read directly from
  Zarr or a chunked `.h5ad`, decoded chunks are kept in a cache of up to
  a 32nd of what the drawn cells leave of the memory allowance (up to
  256 MiB on a 16 GB machine), so genes in the same chunk column strip reuse
  them, also after a pause; they are let go when memory runs short or the
  page is hidden; a matrix chunked
  by rows, one strip spanning every gene, is still the slow case, since the
  first gene decodes the whole strip),
- remote server latency (each request has overhead even if data is small).

**Big practical reality:**
- a large cell-major (CSR) `.h5ad` answers its first genes only once the browser has indexed the matrix by gene; this holds whether the file is opened in the browser or served by `cellucid serve` / `show_anndata()`, which hand the same reader the file's bytes.

What one machine measured for a served `.h5ad` (one Mac, localhost; 562,000
cells × 8,192 genes, CSR, gzip): the server started in 0.16 s; the obs fields
loaded in about 90 ms and the 2D and 3D UMAP in about 40 ms each; the gene
index was built once, in the background from the moment the dataset opened
(about 2 s: the browser measured the localhost link as fast as a disk), after
which a gene took a few ms and 100 genes about 20 ms (a gene asked for before
the index was built waited for it, 1.3 s); 1,000 cell rows took 0.55 s and the
neighbor graph 0.65 s when first drawn. Data passed to `show_anndata()` as an
in-memory object is served in priority order, so a subsample transfers only its
cells (measured in
{doc}`../../python_package/d_viewing_apis/14_performance_scaling_and_lazy_loading`).

Publishing an opened dataset to the viewer is one step the interface cannot
interleave with anything (state, renderer and every panel move to the new
dataset together), so it is kept small: its GPU stores are allocated in a task
of their own just before it (a WebGL allocation is checked by a round trip
that waits for the GPU), its positions and colors go to the GPU with the first
frame, and each per-cell array is written once. Chromium on an Apple M1 Pro
(ANGLE Metal), a 10,000,000-cell 3D Cellucid-ready Zarr: no task over 50 ms
while it opens or when switched to (one of 227–349 ms before 0.9.5).

Best practices and alternatives:
- {doc}`../b_data_loading/01_loading_options_overview`
- {doc}`../b_data_loading/03_browser_file_picker_tutorial` (browser-only limits)
- {doc}`../b_data_loading/04_server_tutorial` (data on a remote machine)

---

### Rendering points (navigation smoothness)

**What tends to scale with GPU work per frame:**
- number of points *actually drawn* (and whether LOD/frustum culling reduces it),
- point size, because it sets how many pixels each sprite covers,
- window size and device pixel ratio (retina screens are expensive),
- antialiasing, which multiplies the cost of every pixel the scene covers: with
  it on, the frame is drawn into a multisampled buffer of the app's own and
  resolved onto the canvas once per frame. With it off nothing extra is
  allocated and the frame is drawn straight to the screen.

Three things that are commonly assumed to cost per frame, and do not:

- **Hidden points.** A cell that filters have hidden is rejected before
  rasterization — it is pushed outside the clip volume in the vertex shader, so
  no fragment is ever produced for it. A heavily filtered view is therefore
  *cheaper* to navigate than the same dataset unfiltered, not more expensive.
- **Standing still.** When nothing changes, the frame transfers no data to the
  GPU at all and nothing is redrawn. Holding a view steady does not accumulate
  cost — with or without a highlighted selection, except in `Full` shader
  quality, whose highlight ring pulses and so keeps drawing while anything is
  highlighted. A frame drawn only for the pulse waits until the browser has
  finished the frames before it and the page has then been free for as long as
  they held it, so on a slow renderer (software WebGL, a weak GPU under
  millions of points) the pulse slows down, to at most half of the main
  thread, instead of taking it from analyses and input. A pulse frame draws
  only the highlights and what lies over them (edges, centroids, the orbit
  anchor) over a kept copy of the rest of the pane, so its cost follows the
  highlighted cells, not the dataset (10 million cells with 20,000
  highlighted: about 0.5 ms of GPU time a frame, against 10 ms drawn whole).
  With antialiasing on, the multisampled samples of the rest of the pane
  cannot be copied (WebGL2 cannot copy or read them back, and a resolved copy
  would change the pixels where a ring's edge and a point's edge share a
  pixel), so the frame keeps its own samples and draws again only the samples
  the rings cover: every point is still submitted, but only those under a ring
  are shaded. Its cost follows the screen area the rings cover. Measured at 10
  million cells: 20,000 highlighted cells in one region, 40 against 7.5 ms of
  GPU time a frame drawn whole; 300,000 in one region, 70 against 16 ms;
  20,000 scattered over the whole embedding, whose rings cover most of it, 37
  against 25 ms. The frame is the frame drawn whole, pixel for pixel.
- **Shader quality.** `Full`, `Light` and `Ultra-light` measured the same on the
  machine below in 3D views, at every point size tested — see the next section.
  A **2D view** draws without depth testing and shades every overlapping point;
  `Light` once took about half of `Full`'s antialiased frame there, because
  only `Light` avoided a fragment `discard`. Since 0.9.2 every quality draws a
  2D view without one, and on a dense 1,000,000-cell 2D embedding with
  antialiasing on (device pixel ratio 1) the three measured within a few
  percent of one another (Apple M1 Pro, interleaved runs). `Density ink` is
  the exception: it adds every point into a float image the size of the
  canvas and resolves it in two more passes, so its cost grows with the
  canvas's pixels and with how many points overlap. On the same machine, with
  every one of Suo's 561,947 cells drawn, a frame took 1.9 ms more than
  `Full` in 2D (4.2 ms more at device pixel ratio 2) and 0.4 to 2.0 ms more
  in 3D; at 10,000,000 cells with every point drawn, 25.7 ms against 14.0
  ({doc}`../p_developer_docs/28_decisions_rendering_layers`).

High-leverage knobs:
- **Make the window smaller** while exploring (fewer pixels) — *usually the biggest immediate win*.
- **Filter down to what you are actually looking at** — hidden points stop costing anything to draw.
- **Level of detail (LOD)** (points mode) — reduces draw cost when zoomed
  out, at every dataset size. It and frustum culling turn on by themselves
  when the GPU's time for a frame of every cell is measured over 33 ms on
  this device, and stay on only where frames drawn with them are measured
  faster (`rendering/full-detail-frame-cost.js`; where the browser cannot
  time the two apart, they go off and the Performance tip says so); a view where neither could draw
  fewer cells (fewer than 1,000 cells and every cell in view) is not
  measured at all, and culling is tried only where cells lie outside the
  view; otherwise tick them yourself. A reduced level draws a uniform random sample of
  the open cells (their priority order, the order subsamples are taken in), so
  it shows the same density and the same mix of colors as all cells do, up to
  sampling noise; full detail draws every cell. `Auto` has a floor, and the floor is the coarsest
  level still holding at least `min(2,000,000, total points ÷ 8)` points: it may
  never reduce a cloud by more than 8×, and it may never take a large one below
  two million points. The ladder is discrete — fixed counts, 1,000 cells and a
  quarter more at each level — so the floor lands on a rung: an
  18,142,044-cell dataset stops at 2,462,928 points, a 7.4× reduction. Below
  the absolute budget the 8× cap is what binds, so a 200,000-cell dataset still
  gets ten levels for the camera to move through. That rung is only a *floor*:
  `Auto` falls to it when you pull back and draws more as you move in. The forced
  level slider is deliberately *not* bounded by either limit, so asking for a
  coarser level explicitly is still honored.
- **Reduce `Point size`** once points are big enough to overlap — the one
  rendering setting that measurably moves frame time, and it is measured below.
- **Turn off `Antialiasing`** under **Visualization →
  Performance** — measured below, and the largest single lever left on the
  plain path once filtering and window size have been used. It applies to the
  next frame. Check the box's state before reaching for it: on a 3D view of
  5,000,000 cells or more, or a 1D/2D view of 200,000 or more, it is already
  clear unless you turned it on yourself, so there is nothing left to win there.
- **Change the layout shape, not just the view count** — a two- or three-view
  row is the expensive arrangement; one view and the 2×2 four-view grid shade
  about the same number of pixels. See {doc}`01_performance_mental_model`.

Where a frame's time actually goes, what the point-size curve is, and what
antialiasing measurably costs are all below, under
**Rendering points, measured** — this list is the comparison, that section is
the evidence behind it.

---

### Volumetric “smoke” mode (cinematic density rendering)

Smoke mode is intentionally heavy and can dominate GPU time.

Separate build cost from frame cost:

- **Visible-cell count** scales density-build validation and GPU submission
  approximately linearly. A build runs on entering smoke and again after every
  visibility, color, or dimension change while smoke is active.
- **Grid density** scales the build's splat and normalization work with the
  cube of the grid width, but its memory is capped: 128³ is the largest grid on
  every device, an 8 MiB volume, with under 50 MiB of temporary atlases during
  the build. Through the voxel size it also sets how many samples each ray
  takes.
- **Render resolution** and **Ray quality** are the main steady-state
  per-frame costs: a frame costs about rays × samples per ray. Render
  resolution runs from 0.25× to 1.00× of the canvas and a frame never marches
  more than 2560×1440 rays; Ray quality is 0.5 to 2 samples per voxel.
- **Animation speed** decides whether smoke costs anything while you are not
  interacting: at 0 (`Still`) a settled view is not redrawn.

Practical consequences:
- The exact grid choices are 32³, 48³, 64³, 96³, and 128³; 128³ is the
  initial and maximum setting on every supported WebGL2 implementation.
- Smoke can look “blank” if density is low or if few points are visible (filters/outliers).
- Smoke can cause “context lost” when one frame runs past the GPU watchdog
  (about two seconds): lower render resolution, then ray quality, then noise
  detail. Grid size is not the memory problem it once was.

---

### Recoloring (switching the colored field or gene)

Changing what the points are colored by recomputes one RGBA color per cell on
the CPU and then uploads only colors: positions and colors are separate GPU
streams, so a recolor sends 4 bytes per cell and never touches the positions.
When a view's points are stored in their spatial tree's order (any view whose
tree exists: the hover index counts), the GPU gathers the uploaded colors into
that order in one pass; the CPU does no per-cell work for it, and Level of
Detail adds nothing, because every level draws from the same store. Each kept
view recolors its own store the same way when its colors change.

Measured renderer cost of one recolor (upload issued and completed), Chromium on
an Apple M1 Pro through ANGLE Metal, synthetic 3D clusters, median of seven,
with LOD off or on; the color computation itself is not included:

| Cells | Bytes sent | Recolor |
| --- | --- | --- |
| 1,000,000 | 4 MB | 1.0–1.3 ms |
| 10,000,000 | 40 MB | 5–8 ms |

At 10,000,000 cells about 5 ms of that is the upload into the transient
source texture the gather reads (the same bytes as a plain buffer upload,
which takes about 2.5 ms) and about 1.5 ms the gather pass. That is the known
trade-off of the stored order: a view is kept in tree order even with LOD
and culling off, because it then draws a full-detail frame about three times
faster (10,000,000 points: 3D 10 ms against 30, 2D 21 ms against 67), and
each recolor pays a few milliseconds once for it.

Coloring by a category also counts the cells of each category and places its
labels at the categories' centroids: one pass over every cell and its
position, done once per field and representation. For a large dataset that
pass runs in slices of about 8 ms before the colors change, so the interface
keeps answering; the visible counts are then read from the category totals
whenever the only filter is the field's own. On a 10,000,000-cell 3D dataset
(Chromium, Apple M1 Pro): no task over 50 ms when coloring by a 30-category field (one of about
190 ms before 0.9.5), and hiding one category from the legend about 40 ms (330
ms before).

---

### Filtering (visibility recomputation)

Filtering is a classic CPU hot path — and the CPU half is the *whole* cost.

Separate the two halves, because they scale completely differently:

- **Deciding what is visible (CPU).** Every filter change re-derives visibility
  for every cell, testing each enabled filter. This is roughly
  **`O(n_cells × n_enabled_filters)`** and it does **not** get cheaper when the
  filter hides almost everything — narrowing a range to eight cells costs the
  same pass as narrowing it to eight hundred thousand.
- **Telling the GPU (upload).** Only the parts of the visibility texture whose
  bytes actually moved are re-uploaded, in at most a few dozen contiguous
  regions. A change that touches one small region of the dataset moves
  kilobytes; a change scattered across the whole dataset touches every region
  and costs a full re-upload. A filter edit that changes nothing at all uploads
  nothing and does not disturb the highlight buffers either.

So the upload is rarely what you feel. The thing you feel is the per-cell
recomputation, repeated once per slider frame.

The most common performance mistake is **scrubbing sliders** while Live filtering is on.

Best practices:
- for continuous filters: turn **Live filtering** off and click **Filter** once,
- avoid stacking many enabled filters if you can disable/remove no-op filters,
- tune filters in a single view first, then create snapshots after you stabilize the filter state.

Related docs:
- {doc}`../e_filtering/05_performance_considerations`
- {doc}`../d_fields_coloring_legends/03_color_by_behavior` (Live filtering vs Filter)

---

### Highlighting and selection (large sets)

Highlighting is often cheap for moderate sizes, but there are “cliffs”:

- huge selections/highlight groups (hundreds of thousands → millions of cells),
- many highlight groups/pages that must be merged/resolved per draw,
- the highlight upload behind each selection preview while dragging over
  millions of points (the lasso, proximity and KNN queries themselves cost
  only the cells near each change).

What it feels like:
- selection tools lag while dragging,
- highlight updates stutter,
- sessions get very large (saving/restoring takes longer).

A highlight costs the highlighted cells, not the dataset: a page with one
group is painted and counted from that group's cell list as it is, and the
highlight layer packs one record per highlighted cell. What remains is
proportional to the selection and is large only for a large one: on a
10,000,000-cell 3D dataset (Chromium, Apple M1 Pro), highlighting 1,000,000
cells takes about 23 ms and the next frame about 21 ms; highlighting all ten
million about 70 ms and 145 ms (177 ms and 164 ms before 0.9.5).

Related docs:
- {doc}`../f_highlighting_selection/05_edge_cases_highlighting` (large highlights)
- {doc}`../l_sessions_sharing/index` (sessions size and restore behavior)

---

### Analysis (group computations)

Analysis cost depends on the mode, but the big drivers are usually:

- group sizes (how many cells are in A and B),
- the number of features involved (e.g., genes),
- repeated reruns caused by changing inputs frequently.

Differential expression and Marker Genes stream genes from the AnnData file.
The reader worker reads and decompresses them off the page's thread and their
statistics run in the analysis worker pool, so the page stays responsive during
a run. How many bytes a gene costs depends on how the file stores its matrix:
in a gene-major (CSC) matrix — what `prepare()` and `cellucid_prepare()` write
— one gene is one small range read, and genes asked for together go out as one
set of coalesced, parallel requests. A cell-major (CSR) matrix is first indexed
by gene, which over a slow link means reading the matrix's indices once (see
{ref}`reading-anndata-directly`). A gene you choose while a run is reading goes
first.

Per-page statistics are linear in the number of cells: medians, quartiles and
ranks (Quick, Detailed summaries and tests, Spearman correlation, Kruskal–Wallis,
high-cardinality Wilcoxon) come from linear-time radix ordering (a short list
from the browser's own numeric sort, which is faster there). At one million cells a Detailed summary and its tests take
tens of milliseconds; at ten million they take a few hundred. For large pages
that work runs on the analysis workers rather than the thread that draws the
interface: the Detailed and Gene signature summaries and tests, the Quick
Insights median and quartiles, a histogram's bins, and the box statistics,
violin densities and density curves of plots. A plot's main-thread work is
therefore mostly drawing, and the loops that must stay on the main thread —
gathering a page's values, aligning two variables for a scatter plot, scoring a
gene signature, counting a Quick composition — hand the interface back
every few milliseconds. Measured in Chromium on a ten-million-cell page, no
summary, test, histogram, density, violin, bar, pie or Quick step
holds the interface for more than 50 ms at a time (a violin used to hold it for
1.5 s). Box and violin plots are drawn from statistics computed before the draw
at every size and with every option, and their points are drawn as one image a
box, so a box of a million values without points draws in about 20 ms.

A gene that is about to be chosen starts loading early: in a gene search list,
the option kept under the pointer or highlighted with the arrow keys for
150 ms is fetched and decoded in the background, so choosing it usually draws
at once. Moving to another option cancels that load, and choosing the option
joins it rather than starting another.

Practical workflow:
- define groups carefully (avoid “everything vs everything” when you don’t need it),
- keep analysis scope small while iterating,
- export results for offline analysis when needed.

Related docs:
- {doc}`../h_analysis/01_analysis_mental_model`
- {doc}`../h_analysis/10_troubleshooting_analysis` (includes performance symptoms)

---

### Figure export (large artifacts)

Export can be expensive because it may:
- render at high resolution (many pixels),
- capture many points/legends/text elements,
- produce very large SVGs for huge datasets.

Practical guidance:
- treat “publication export” as a separate step from exploration,
- expect export time to scale with output size and scene complexity,
- if an export mode warns about huge outputs, follow the recommendation (often “optimized/hybrid”).

Related docs:
- {doc}`../k_figure_export/index`

---

## Rendering points, measured

The cost model above ranks the knobs. This section is where the numbers behind
that ranking live: where a frame's time actually goes, why point size is the
one rendering setting that moves it, and what antialiasing costs. It is here
rather than inside the cost model because it is evidence for one item in that
list, and reading it is optional.

### Where the frame time actually goes, and why shader quality is not a lever in 3D

All the figures in this section and the next were measured on **one machine** —
an Apple M1 Pro driving WebGL2 through ANGLE Metal, 1440×1000 at device pixel
ratio 1, 10,000,000 synthetic points in 3D, LOD and frustum culling off, camera held
fixed. A 2D view behaves differently — see the end of this section. Treat the absolute milliseconds as belonging to that machine. What
carries across hardware is the *shape*: which term scales with what.

Split by GPU timer query, at point size 0.75. The shares are read against the
presented frame time for that same configuration, which the antialiasing table
below measures at 52.7 ms with antialiasing on and 42.5 ms with it off:

| Stage | Cost | Share of the frame |
|---|---|---|
| Vertex processing | 2.62 ms, and **flat** — identical at every point size | a few percent of a frame that runs 42–53 ms at this point size |
| Fragment shading | rises 1.82× for **190×** the fragments | small, and mostly hidden |
| Per-sprite rasterization | the remainder | the bulk of the frame |

Two consequences follow, and both contradict advice that used to appear on this
page:

- **Simplifying the fragment shader buys nothing.** Depth writes are on and
  submission order is uncorrelated with depth, so at point size 0.75 only
  about **5%** of rasterized fragments survive to be shaded at all. Removing fog,
  removing lighting, removing the alpha texture fetch, removing the round
  discard, and stepping the whole quality ladder down — 43 shader statements to 9
  to 2 in the compiled Metal — each stayed inside its own measurement noise band,
  at every point size tested. The fragment shader runs on a rounding error's
  worth of the fill, so making it cheaper changes nothing you can see.
- **The floor is the per-sprite rasterization footprint**, not shading and not
  vertex work: binning, rasterizer setup and raster operations, measured at about
  **5.7 ns per sprite (~175 million sprites/s)** and reproduced three times by
  three independent instruments. `GL_POINTS` is the cheapest way to reach it —
  instanced quads and every triangle arrangement tried came out **1.41× to 2.12×
  slower**, and the quad arms were shading a fragment count matched to the point
  arm to five decimal places, so the gap is the primitive and not extra work.
  Halving the primitive count with one triangle per point made it *worse*, so
  there is no arrangement left to try. At 10 million points that floor alone
  accounts for most of a ~50 ms frame, which is the ~19 FPS in the antialiasing
  table below.

:::{note}
The **Analyze performance** tool used to report a "Shader overhead" figure and
suggest switching to `Ultra-light`. Both are gone, and the sidebar's
`Shader quality` tooltip no longer claims a speed benefit either — it describes
what the setting changes about how points *look*. The tool reports point-size
response in that row now. Reach for point size, window size, filtering or
antialiasing.
:::

### Point size: the control that does respond

Point size is the one rendering setting with a measurable effect on frame time,
and the reason is geometric rather than arithmetic: a sprite's area grows with
the square of its size, so it changes how much the rasterizer has to cover
rather than how much arithmetic runs per pixel.

A dataset already opens at a size chosen from its cell count, so most of this
work is done before you touch anything. The opening size holds the total drawn
area roughly constant, which means the diameter falls with the square root of
the count: 100,000 cells open at about 1.5, 3,696 cells at about 7.7, and 18,142,044
cells at about 0.112. It is applied on every dataset publication, but *before* a
saved session or a published preset is replayed, so an explicit choice you
stored still wins.

Two things happen after the square-root law, and both are load-bearing if you
are reproducing the number: the curve is capped at 8
(`MAXIMUM_AUTOMATIC_POINT_SIZE`), so a few-hundred-cell dataset does not open as
a field of overlapping discs, and the chosen position is snapped to the slider's
own 0.5 step — which is why 100,000 cells land on 1.48 rather than exactly 1.5.

`Point size` runs from position -24 to position 100 in steps of 0.5. The
positions are exponents of a curve anchored at 0.25 (position 0) and 160
(position 100), the largest sprite a cell is drawn at, so the reachable sizes
run from 0.053 to 160 and no travel at the top draws the same sprite.

It does not respond everywhere on its range. Below roughly **`gl_PointSize` 15**
— `Point size` at position 50, a point size of about 6.3, or a point size
of 0.75 after zooming in about sixfold — the frame is bound by the per-sprite
cost, and shrinking points further buys very little. Above it the frame becomes
fill-bound and point size becomes the dominant term. In practice:

- If points already overlap heavily on screen, **reduce point size first**.
- If points are tiny specks and the frame is still slow, point size is not your
  problem — you are paying per sprite, so **draw fewer sprites**. Filter, and let
  `Auto` LOD reduce as you pull back; a forced level goes coarser than `Auto`'s
  8× floor when you need it to.

Both thresholds are hardware rates, so the crossover position moves with the
GPU; the ordering does not.

:::{note}
The bottom of the slider buys less than it looks like it does. A point is
clamped to a rendered floor of 0.5 device pixels, so sizes under about 0.5 all
draw the same sprite — and cost the same — except where perspective size scaling
lifts the rendered size back above that floor. Below the floor you are paying
per sprite and nothing else.
:::

### Antialiasing: what it costs and what it buys

Antialiasing lives under **Visualization → Performance** and follows your
dataset until you tell it otherwise. It is not a cosmetic setting, so both
halves of the trade are stated here.

Until you click the checkbox, the choice is automatic and made from the cell
count and the active view's dimension: **in 3D, on below 5,000,000 cells; in a
1D or 2D view, on below 200,000 cells; off at or above**. It is re-decided every
time a dataset is published, because datasets are switched in place — so opening
an atlas after a small dataset clears the box on its own — and whenever the
active view switches between 2D and 3D. While the choice is automatic the first
line of the control's (i) says so, naming the count and the dimension
(`Chosen automatically: 18,142,044 cells in 3D.`). Clicking the checkbox ends automatic
selection permanently, in both directions: from then on the box holds your answer
on every dataset, and that line is gone. This is why the 10,000,000-point
workload measured below is *not* the default configuration — at that size the
automatic answer is already off.

The setting applies **to the next frame**. Nothing about it needs a reload.

Measured on the same machine as above — 10,000,000 synthetic points, one Apple
M1 Pro through ANGLE Metal, 1440×1000 at device pixel ratio 1, camera held
fixed, four independent browser windows per configuration — and on the frames
actually presented to the screen, not in an offscreen buffer:

| Point size | Frame time, antialiasing on | off | Change |
|---|---|---|---|
| 0.75 | 52.7 ms (19.0 FPS) | 42.5 ms (23.6 FPS) | **19% faster** |
| 2.0 | 69.7 ms | 48.9 ms | **30% faster** |
| 4.0 | 93.1 ms | 61.6 ms | **34% faster** |

A GPU timer query over the same runs agreed within three points at every size
(22%, 32%, 36%), so read the saving as **about a fifth at point size 0.75
and about a third at large ones**. Note that the saving *grows* with point size:
antialiasing costs per pixel covered, so it is worth least in exactly the
millions-of-tiny-dots case that most needs the frames.

**2D views.** Everything above is a 3D measurement, where depth testing discards
about 95% of fragments before they are shaded. A 2D embedding is drawn without
depth: every overlapping point is shaded and blended in order, and under
antialiasing that happens per sample. There, antialiasing costs about
**twice** the GPU time of a frame: orbiting a 1,000,000-cell 2D embedding
(Apple M1 Pro, ANGLE Metal, 1440×1000, 0.9.3 development build), the GPU timer
totals were 25.5 ms on against 11.6 ms off with `Full` (2.2×) and 17.5 against
9.9 ms with `Ultra-light` (1.8×). The timers of the passes overlap on that
tile-based GPU, so read these as ratios; the frame rate dropped from 119 to
109 frames a second at 120 Hz with `Full` and stayed at 119 with
`Ultra-light`. That cost, against about a fifth to a third in 3D, is why
automatic antialiasing uses a much lower limit for 1D and 2D views (200,000
cells) than for 3D (5,000,000).

What you give up, on the same frames: **18% of pixels change at point size
0.75** and 32% with `Ultra-light (square points)`. Small dots are almost
entirely edge, so this is the setting that changes what a dense cloud looks
like, not merely how fast it is drawn. Larger points are affected far less,
which is the opposite of the speed table — at point size 4 the picture barely
changes while the saving is largest.

One device-level caveat: a GPU that cannot multisample at all gets no
antialiasing whatever the setting says, and the line under the control reads
`This browser is not providing antialiasing for this view.`

Related docs:
- {doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke`
- {doc}`../a_orientation/02_system_requirements` (WebGL context lost = GPU memory pressure)

---
## Symptom → likely cause → best knob (cheat sheet)

Use this when you just need the “one thing that helps”.

| Symptom | Most likely bottleneck | Best first knob (safe) | Why it works |
|---|---|---|---|
| Camera movement is choppy | GPU | Reduce window size | fewer pixels shaded per frame |
| Choppy only in a two- or three-view row | GPU | Go back to one view, or add a fourth | the 2×2 grid halves point diameter; a row does not |
| Everything is slower on retina | GPU (pixels) | Reduce window size | fewer pixels shaded per frame |
| Filter sliders stutter | CPU | Live filtering off → `Filter` once | avoids repeated per-cell recompute |
| Lag increases with more filters | CPU | Disable/remove no-op filters | fewer tests per cell |
| Switching genes is slow | I/O | Keep data local, or serve it where it lives; store the matrix CSC | reduces bytes/latency |
| Overlay is slow | GPU | Lower overlay density / disable bloom | reduces per-frame GPU load |
| App crashes / “context lost” | GPU memory | Reduce smoke/overlays/snapshots | reduces VRAM pressure |

---

## “Safe workflows” that keep you fast (and honest)

These habits reduce lag without compromising scientific meaning.

### 1) Work in one view, then snapshot

When exploring:
- keep one live view while tuning filters/fields,
- create snapshots only when you want a stable comparison.

Why this works:
- one view is unambiguously the cheapest state to iterate in, and it keeps the
  comparison you eventually build deliberate rather than accidental. You can
  keep any number of snapshots, but each one shown is drawn every frame and
  holds about 5 bytes per cell of GPU memory (its colors and visibility;
  positions are shared), so keep the ones you compare.

### 2) Stage expensive actions

If an action is known to be expensive (filter recompute, big analysis, export):
- make the *decision* first (what range? what groups? what output size?),
- then apply once.

Examples:
- continuous filtering: Live filtering off → move sliders → `Filter`.
- analysis: define groups → run once → export results if needed.

### 3) Reduce pixels intentionally

If you are GPU-bound:
- shrink the browser window while exploring,
- then return to full-size when you need a “final view”.

This sounds silly, but it is one of the fastest no-risk fixes for GPU-bound workloads.

### 4) Separate “exploration settings” from “presentation settings”

For performance and reproducibility:
- keep a conservative preset (fast, stable),
- keep a separate “presentation preset” (higher quality, slower),
- don’t mix them while debugging performance.

This is especially important for smoke mode and vector overlays.

---

## When the fix is “change the data” (not the UI)

Some problems are best solved upstream:

- **Category explosion** (tens of thousands of categories) loads and its legend scrolls, but one color per category carries little information.
- **Pathological filters** (dozens of stacked filters) means you’re doing data cleaning in the UI.
- **Huge feature sets** (very large var/gene tables) can make gene search and loading heavy.

If you hit these repeatedly, treat it as a data preparation issue:
- pre-filter obvious QC failures in Python,
- choose a smaller set of fields to export,
- collapse/rename categories to a human-usable set.

---

## Interface reference

```{figure} ../../../_static/screenshots/benchmarking_performance/benchmark-panel-controls.png
:alt: The Benchmark panel before any run: Synthetic data with six presets from 500K to 40M, Point count, Pattern and Embeddings, the Load synthetic data button, and Diagnostics with Analyze performance and Copy situation report; the live performance readout is omitted.
:width: 532px

Every knob in this section that produces a number lives in one place: the
**Benchmark** accordion in the left sidebar. Use it to find the
shape of *your* machine’s limits — the answer is different on every GPU, so
there is no number here to copy, and the live readout is omitted from this
picture for the same reason. {doc}`05_benchmark_tools` explains each control
and lists every field of that readout.
```

---

## Next steps

- {doc}`03_large_dataset_best_practices` (a “do this in order” playbook for very large datasets)
- {doc}`06_edge_cases_performance` (performance cliffs and surprising slowdowns)
- {doc}`07_troubleshooting_performance` (symptom → diagnosis → fix)
