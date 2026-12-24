# Large dataset best practices

**Audience:** everyone (especially laptop users and teams sharing large datasets)  
**Time:** 20–45 minutes  
**What you’ll learn:**
- A “large dataset survival checklist” that keeps Cellucid responsive
- Which loading workflows are safe for large `.h5ad`/`.zarr`/`.zarr.zip` files
- How to avoid the most common performance cliffs (views, pixels, overlays, category explosion)
- What to ask your computational collaborator to change upstream when the UI can’t save you

**Prerequisites:**
- Ideally: a dataset large enough to notice performance differences
- Optional: access to server mode (for a large `.h5ad` or Zarr store on a remote machine)

---

## First: what do we mean by “large”?

“Large” is not a single number—it depends on:
- your GPU (VRAM and driver quality),
- your window size and device pixel ratio,
- whether you use overlays/smoke,
- and how many views you keep open.

Practical (very rough) intuition:
- **< 100k cells**: usually fine on most modern machines.
- **100k–500k**: you need good habits (avoid recompute loops, keep the window modest).
- **500k–2M+**: drawing is usually still fine; what bites first is the *CPU* cost
  of each filter change and the memory footprint of large highlight groups.
- **Beyond that**: the built-in benchmark offers presets up to 40 million points
  precisely because the renderer is not the first thing to give way. Run it on
  your own machine before assuming a dataset is too big — the answer is a
  property of your GPU, not of the cell count.
- **At 100 million cells and above**, turn levels of detail on: each level is
  a uniform random sample of the cells, so a moving view stays representative.
  Measured on a 16 GB Apple M1 Pro in Chromium with 100M 3D cells: levels of
  up to 2.4M cells draw in 17 ms a frame, 86M in 75 ms and all 100M in 85 ms
  once the spatial order is taken, after a first frame at 22 s. Cells in
  priority order (a file Cellucid wrote, a subsample) draw their first level
  0.3 s after levels of detail are turned on; any other file draws them once
  the spatial index is built (about 30 s at 100M); 150M 2D cells draw a 3.4M
  level in 53 ms. The most measured is 250 million synthetic 3D cells in
  Chromium on a computer with an NVIDIA Tesla V100 of 32 GB: 38 ms a frame with
  every cell, 17 ms with levels of detail and frustum culling, after an
  opening of four and a half minutes. What runs out first is memory (see
  {doc}`05_benchmark_tools` for the footprints), which is why a dataset larger
  than the device holds opens as a subsample sized to fit.
- **Connectivity edges** cost 8 bytes an edge and 4 a cell while shown,
  whatever the slider shows: about 11 edges a
  cell at k = 15, so 0.6 GB at 10M cells and 3.0 GB at 50M (built in the
  reader with at most 4 bytes a cell more; measured on a 16 GB Apple M1 Pro
  in Chromium, 50M cells' 349.7M edges build and show in 40 s, 10M cells'
  69.9M in 8 s). Only the edges shown reach the
  GPU: 250,000 by default, 31 MB a view (124 bytes each; 40 bytes each from
  about eight million shown). A graph whose edges need more than
  the memory Cellucid may use on this device is refused with its size, and
  the dataset stays open without it. The Neighbors tool checks the graph once
  (building its edges and letting them go) and then reads each degree's
  neighbors from the file, so it holds nothing per cell or edge.

If you hit “WebGL context lost”, jump to {doc}`07_troubleshooting_performance` and {doc}`../a_orientation/02_system_requirements`.

:::{tip}
The single most useful habit on a large dataset is to **filter early**. Cells
that filters have hidden are rejected before they are drawn, so a working view
that shows the population you care about costs less to navigate than the full
atlas — the reverse of what most people expect.
:::

---

## Fast path: large-dataset survival checklist (copy/paste mental defaults)

If you only do one thing from this page, do this list in order.

### 1) Use the right loading workflow

- A large `.h5ad` or Zarr store opens *directly in the browser*, read from disk as each view needs it (an R object or a MatrixMarket folder is read once from the start instead). A cell-major (CSR) matrix is indexed by gene first; a file written by `prepare()` or `cellucid_prepare()` is gene-major and skips that.  
  See {doc}`../b_data_loading/03_browser_file_picker_tutorial` → “How a direct `.h5ad` is read”.
- Opening a share of the cells drawn in blocks (the default for a file other tools wrote) reads about that share of every per-cell array and of a cell-major matrix; a uniform share of such a file reads nearly every chunk, since its cells are spread through all of them. A gene-major (CSC) matrix written by other tools reads each gene's **whole column at any share**, because each of a gene's stored chunks spans many cells and a representative sample has a cell in nearly every one. With a gene's entries in *C* chunks and a share drawn as *m* separate blocks of cells, about 1 − exp(−m / C) of its chunks hold a kept cell (uniform sampling: all of them). A file written by `prepare()` or `cellucid_prepare()` stores its cells in priority order, so every share reads only its own part of each gene.
- For data on another machine: **server mode** over an SSH tunnel, so only the bytes a view needs cross the network. A served file is read by the same browser reader, so serving a local file does not make it faster.  
  See {doc}`../b_data_loading/04_server_tutorial`.

### 2) Start in the lowest-risk render configuration

- Prefer **Points** render mode while exploring (smoke is cinematic and heavy).
- Keep the browser window modest (pixels matter; retina is expensive).
- Close other GPU-heavy tabs (video calls + WebGL + Cellucid = sadness).
- Two of the biggest levers have already been pulled for you, and are worth
  checking rather than assuming: `Antialiasing` starts off
  at or above five million cells in 3D, or 200,000 cells in a 1D or 2D view, and
  the point size starts small, both chosen from the cell count. Turning antialiasing off saved 19–34% of the frame in 3D
  and about 90% in a dense 2D view, in the measurements on
  {doc}`02_performance_considerations_what_gets_slow_and_why`; it applies to the
  next frame either way.
- `Level of detail (LOD)` and `Frustum culling` start off and **turn on by
  themselves** when a frame of every cell is measured over 33 ms on your
  device (30 frames a second), soon after the dataset opens, and stay on
  only if frames drawn with them are then within those 33 ms, or at least twice
  as fast (otherwise every cell is drawn again); the Performance tip says what was
  measured, as a range where this browser can only time the frames that
  closely ("closer than this browser can time" when the ranges overlap). A small dataset stays at full
  detail. Turning either box off yourself is a choice that stands for the
  page. LOD works at every dataset size. Every reduced level is a uniform
  random sample of the open cells, so what it shows (density, the mix of
  categories) is what all cells show. The levels are fixed counts — 1,000
  cells, then a quarter more at each level, up to every open cell — so a
  level shows the same cells whatever share you open. A file Cellucid wrote,
  or a subsample, draws its levels as soon as it opens; any other file draws
  them once its spatial index is built in the background. `Auto` draws fewer points the
  further back you pull, down to a floor of `min(2,000,000, cells ÷ 8)` points:
  never more than an 8× reduction, and never below two million on a large atlas.
  If you want fewer than that on weak hardware, set `Force LOD level` yourself
  (the slider spans the levels of the cells open):
  the forced level is deliberately not held to that floor. The exact rule, and why the reduction lands where it does, is in
  {doc}`02_performance_considerations_what_gets_slow_and_why`.

### 3) Tune in one view, then choose a layout deliberately

Cellucid keeps the live view plus any number of snapshots; every view shown is
drawn every frame.

Workflow:
1) Tune fields/filters in the live view — it is unambiguously the cheapest state
   to iterate in.
2) Only then add snapshots for the comparison you actually want.

Do not assume “fewer views = faster”. Two and three views are laid out as a row
and keep full-size points; four are laid out as a 2×2 grid with half-size points
and often cost about the same as one view. See {doc}`06_edge_cases_performance`.

### 4) Filter like a grown-up (avoid recompute loops)

On large datasets:
- turn **Live filtering** off for numeric fields,
- move the sliders,
- click **Filter** once.

Why: repeated recomputation is the most common CPU bottleneck.  
See {doc}`../e_filtering/05_performance_considerations`.

### 5) Treat overlays as “optional modules”

Vector field overlays can be amazing—but they are GPU-expensive.

For large datasets, start with a laptop-safe preset (low particle density, no bloom).  
See {doc}`../i_vector_field_velocity/05_performance_and_quality`.

### 6) Be intentional about categories (avoid “category explosion”)

If a categorical field has thousands–tens of thousands of unique values:
- the legend still scrolls (only the rows in view are drawn),
- but colors stop being distinguishable and counts take longer,
- and the field is cognitively overwhelming as a coloring.

If you see this, treat it as a **data preparation problem**, not a “tweak a knob” problem.

### 7) Separate “exploration” from “publication/export”

Exporting publication figures can be expensive (large output sizes, huge SVGs).

Best practice:
- explore with performance-safe settings,
- then switch to an export-focused workflow once your view is final.

### 8) Save sessions intentionally

On large datasets, sessions can become large if you:
- keep many views,
- create huge highlight groups,
- or accumulate many artifacts.

When collaborating, prefer:
- fewer views,
- fewer huge highlights,
- and documented “what this session represents”.

See {doc}`../l_sessions_sharing/index`.

---

## Wet-lab friendly workflow (what to do, what to ask for)

This is written for the situation:
“I just want to explore the data, but I’m not the one exporting it.”

### What you can do in the UI (no code)

1) Open the file directly (**Open…** or drop it); use Server Mode when it stays on another machine (ask your collaborator to run it if needed).
2) Start by coloring with a simple categorical field (clusters, sample, batch).
3) Make one snapshot only after you find an interesting view.
4) If filters feel slow: turn Live filtering off and use Filter.
5) If the app becomes choppy: clear snapshots and disable overlays.

### What to ask your computational collaborator for (copy/paste request)

Ask for one of these deliverables:

- **A server endpoint** you can open in the web app (when the data stays on their machine), or
- **A file written by `prepare()`** (gene-major, fast to read, no Python needed to open it).

Ask them to also provide (if possible):

- a “human-friendly” cluster/sample label (no 20,000-unique-ID fields as your primary categorical),
- a short list of “recommended fields” (QC + biology),
- a “lite” subset if the full dataset is too large for your laptop.

If you can only ask for one improvement: ask for a **lite version** of the dataset that is guaranteed to run smoothly on a normal laptop.

---

## Computational workflow (how to write datasets that stay fast)

This section is intentionally practical and non-dogmatic: it’s about what actually helps users.

### Principle 1 — Write two versions when the dataset is huge

For million-cell datasets, a single “one size fits all” file often fails.

Write two files with `prepare()`, each with its own `dataset_id`:

1) **Lite** (interactive-first)  
   - fewer fields (only what people actually use),
   - simplified categories (collapsed labels),
   - conservative quality defaults.

2) **Full** (everything, slower)  
   - complete field coverage,
   - full-resolution expression,
   - intended for power users and final figures.

This is often the fastest way to reduce “it’s slow” support load while still preserving access to the full dataset.

### Principle 2 — Treat category explosion as a correctness issue

Even if the app could render it, a categorical field with tens of thousands of unique values is rarely usable.

Best practice:
- collapse rare categories into “Other”,
- use stable, human-readable labels (avoid raw UUIDs),
- keep the “primary” categorical fields to a manageable size.

### Principle 3 — Do coarse filtering upstream

UI filtering is great for interactive refinement, but it is not a substitute for data cleaning.

If users consistently apply the same heavy gate:
- remove obvious QC failures upstream,
- write fewer “junk” fields (`prepare(obs_keys=...)` lists only those that matter),
- and keep the UI workflows focused on discovery.

### Principle 4 — Document the intended workflow

Many performance problems are really “workflow mismatch” problems.

If your team expects:
- “use server mode, then open in browser”,
- “always start in points mode”,
- “keep 2–4 views”,

write it down and link it in your lab’s internal handoff doc.

---

## Performance patterns for very large data (how to stay productive)

### Pattern A — Coarse-to-fine exploration

1) Start with a coarse categorical field (clusters, sample).
2) Use a *small number* of filters to isolate a region.
3) Only then inspect gene expression or run heavier analysis.

Why this works:
- early steps are mostly GPU drawing + light UI,
- you avoid repeatedly recomputing on “the entire dataset”.

### Pattern B — “One view while tuning, snapshots only for comparison”

Use the live view to tune settings, then snapshot for the final state you want to compare.

Why this works:
- avoids multiplying expensive updates across many views.

### Pattern C — Export artifacts instead of pushing the UI further

If a task is inherently heavy (huge DE, massive export, complex overlays):
- do it once,
- export the result (tables/figures),
- and iterate offline or with smaller subsets.

This is often more reproducible than doing many incremental heavy operations in the UI.

---

## Common “performance cliffs” to avoid

These are so common that it’s worth recognizing them immediately.

- **Multiview without Level of detail**: every view draws every point again,
  so on a large dataset each kept view adds about one view's frame time (four
  views of 10,000,000 cells: 30 → 147 ms a frame). With Level of detail on, the
  same four views took 13.5 ms.
- **High-DPI + large window**: smooth on an external monitor, choppy on a laptop retina display.
- **Smoke mode on a laptop**: looks great, then crashes (context lost) when render resolution and ray quality push one frame past the GPU watchdog.
- **Overlay across views**: overlays scale with pixels × views in every layout.
- **Huge highlight groups**: highlighting costs GPU memory per highlighted cell
  per view, and it does not go away when you look elsewhere.
- **Category explosion**: the field loads and scrolls, but colors stop being distinguishable.

For a deeper list, see {doc}`06_edge_cases_performance`.

---

## Mini-troubleshooting (fast)

If large datasets are unusable, triage in this order:

1) Confirm WebGL2 + hardware acceleration: {doc}`../a_orientation/02_system_requirements`.
2) Reduce pixels: make the window smaller and retry.
3) Clear snapshots and retry.
4) Disable smoke mode and overlays and retry.
5) Change filtering workflow: Live filtering off → Filter once.
6) Clear large highlight groups and retry.
7) If still slow: move the data to a local disk (or serve it from the machine that holds it) and retry.
8) If still slow: treat it as a dataset issue; go to {doc}`09_reporting_performance_bugs`.

---

## Interface reference

```{figure} ../../../_static/screenshots/web_app/multiview-two-panels.png
:alt: The whole window in Grid compare with the sidebar open: two equal panels to the right of the sidebar show the Pancreas 3D embedding from the same linked camera — view 1 colored by cell_type, view 2 recolored by S_score on a Viridis scale — each under a title chip naming its embedding and field. The sidebar shows Compare views with the two view rows, each marked linked and Orbit, View 2 shows UMAP · 3D, Keep view, Link cameras, Layout Grid compare and Clear, and Coloring & filtering with S_score in the Continuous obs select.
:width: 1440px

Two kept views support side-by-side comparison while retaining one dataset
identity. Both panels are the full canvas height and split the width to the
right of the sidebar equally: this row layout keeps points at full size, which
is why it is the costliest arrangement per panel.
```

---

## Next steps

- {doc}`04_benchmarking_methodology_and_metrics` (measure the impact of a change reliably)
- {doc}`06_edge_cases_performance` (catalog of performance cliffs)
- {doc}`07_troubleshooting_performance` (symptom → diagnosis → fix)
