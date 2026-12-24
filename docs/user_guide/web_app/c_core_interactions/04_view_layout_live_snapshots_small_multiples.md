# Multiview: Live view and kept snapshots

**Audience:** everyone
**Time:** 10 minutes

Multiview makes controlled side-by-side comparisons of one loaded dataset.
Cellucid supports the live view plus any number of kept views (GPU memory, not
a count, is the limit; see below), and each view can show any embedding the
dataset has turned on.

## A useful comparison

For a differentiation dataset, keep one view colored by cell type, then change
the selected view to a cell-cycle score or another measured covariate. Views of
one embedding can share one camera (**Link cameras**), so the same region stays
under the cursor in both panels. This helps answer "is this apparent branch
associated with biology or with a technical/continuous covariate?" without
relying on memory.

Views can also show different embeddings of the same cells: UMAP beside t-SNE,
two 3D embeddings side by side, a 3D view beside a 2D one. A highlight or a
selection made in one view marks the same cells in every view.

Multiview compares render state; it does not perform a statistical comparison.
Use {doc}`../h_analysis/index` for quantitative follow-up.

## Exact controls

Open **Compare views**. The **Views** group lists the open views, and the
controls under the list edit the view you select. The small `i` buttons say
what each control does.

| Control | Current behavior |
|---|---|
| Views list | One row per open view: its number, what it shows (`UMAP · 3D`), and under that the field it is colored by. Select a row to edit that view. |
| `Keep view` | Adds a view: a copy of the selected one, with its own colors, filters and embedding. The new view is selected, and what you do after the press applies to it, even before it is drawn. A field or gene still loading is waited for first, so the copy holds it: a card says **Waiting for 1 change**, with **Cancel**. |
| `Split by` | Keeps one view for each category of the field you choose, showing that category's cells alone and named by it, beside the selected view, which stays as it is. See [One view for each condition](#one-view-for-each-condition). |
| `Link cameras` | Views that show the same embedding share one camera and navigation mode. Available only when two open views show the same embedding; see [Linked cameras](#linked-cameras). |
| `Layout: Grid compare` | Shows the visible views together. |
| `Layout: Edit selected view` | Shows only the selected view at full canvas size for editing. |
| `Clear` | Removes every kept view and returns to the live view. |

What the selected view shows is chosen at the top of **Coloring & filtering**,
in the line `View 2 map` ({doc}`05_dimension_switching_1d_2d_3d`).

`Layout` and `Clear` appear once a view has been kept. `Keep view` and `Split` are
available only in `Render mode: Points`. Smoke disables them and forces the live,
single-view layout; see {doc}`03_render_modes_points_vs_volumetric_smoke`.

You can keep any number of views. A grid takes the arrangement whose panels
are largest along their shorter side (a plot is fitted by it) in the area the
sidebar leaves: on a wide window two or three views share one row; on a
1440 × 900 screen beside the open sidebar three views take two rows of two; on
a phone held upright they stack, each the full width. Ties go to the fewest
empty cells. GPU memory, not a count, is
the limit: views that are not on screen give up their colors and visibility
on the GPU when memory runs short and are rebuilt, unchanged, when shown
again. Only a set of views shown at once that does not fit in the device's
memory is refused.

## Create a reliable comparison

1. In the live view, choose the embedding, navigation mode, coloring, category
   transparency, and filters you want to preserve.
2. Frame the cells of interest.
3. Click `Keep view`. View 2 is added and selected.
4. In `View 2 map` (**Coloring & filtering**), choose the embedding it should
   show, or change its field or filters. Each change applies to view 2 only.
5. Select row 1 to go back to editing the live view.

After step 3 the layout is `Grid compare`.

(one-view-for-each-condition)=
## One view for each condition

A UMAP split by condition, sex or donor:

1. Color the view as every panel should be (a cell type, a gene).
2. In **Compare views**, choose the field under **Split by** and click **Split**.

Each category that the selected view shows cells of gets a view of its own: the
same coloring, filters, embedding and camera, with the other categories of that
field and the cells without one hidden. It carries the category's name on its row,
on its panel and in an exported figure (`B. Treated`). The selected view stays as
it is; remove it with its `×` when the figure needs the conditions alone. One undo
takes all the new views back.

A view keeps its own coloring from then on, so to see the split in another color,
press **Clear**, color the view and split again.

## What a kept view preserves

A kept view starts as a copy of the selected view's:

- active categorical or numeric field and its rendered colors;
- category transparency and filter-derived visibility;
- continuous/outlier filter state and filter summary;
- embedding (see {doc}`../b_data_loading/13_data_mapping`);
- camera and navigation mode;
- centroid points and labels, shown or not.

From then on these belong to that view: coloring, filtering or switching the
embedding of one view does not change the others. A gene that takes a while to
load colors the view it was chosen in, also when you select another view meanwhile.
The fields themselves are
the dataset's: renaming, deleting or restoring a field, or editing the
categories of a field you made (merging or deleting a category, rebuilding a
consensus column), changes it in every view, and each view keeps its own
colors and hidden categories. Highlight pages are a
separate feature: they belong to cells, not to views, and every view shows
them.

## Where the panels sit

`Grid compare` lays the panels out in the part of the window the sidebar does
not cover. With the sidebar open, the panels start at its right edge; every
panel has the same size, so the left panel is never partly hidden under the
sidebar. Closing the sidebar (the `☰`/`✕` tab or `H`), dragging its edge to
resize it, resizing the window, or moving the window to a screen with another
pixel density re-lays the panels out at once. While the sidebar slides open or
closed, the panels keep the area beside the open sidebar and take the full
width when the closing slide has finished, so no frame shows a covered panel.
On a phone the menu is a full-screen sheet that you close to reach the plot,
and the panels then use the whole screen.

Everything you do on the plot follows the same layout: a click or tap focuses
the panel under it, picking, hover, every selection tool, projectiles, the
panel title chips, and the selection bar all use the panel rectangles you see.

A single view (one panel, or `Edit selected view`) still draws across the whole
window, but the camera center - the orbit or pan target, or the free-fly look
direction - sits at the center of the uncovered part, so the data is centered
where you can see it.

## Select and edit the intended panel

Select a row of the Views list (click it, or focus it with `Tab` and press
`Enter`) to make that view active. Field selectors, filters, `View N map`
and **Navigation** then describe the selected view; the label of the line
`View N map` names the view it edits. Clicking inside a panel in
`Grid compare` selects it too. A drag or a wheel zoom that starts in another
panel moves that panel's camera at once; the sidebar switches to the panel
when the gesture ends (on release, or once the wheel has rested), so the
gesture never waits for the sidebar to redraw.

`Grid compare` is best for inspection. `Edit selected view` is best for
changing one panel, because it removes ambiguity about which view owns the
sidebar changes. Returning to the grid does not merge view state.

## Each view's camera and navigation

Every view has its own camera and navigation mode. A view showing a 3D
embedding orbits; a 1D or 2D view pans (**Planar**). Clicking or starting a
drag inside a panel focuses it: the drag moves that panel, and the
**Navigation** panel (with its **Applies to** row) and the `O`, `P` and `G`
keys edit its mode. A 3D view beside a 2D view keeps orbiting while the 2D
view pans. See {doc}`01_navigation_modes_orbit_planar_free_fly`.

## Linked cameras

**Link cameras** is on by default. While it is on, views that show the same
embedding share one camera and one navigation mode: turning, panning or zooming
one moves them all, and their rows are marked `linked` (hover the mark to see
which views it links). Views that show different embeddings always keep their
own cameras, even while it is on: one camera cannot frame a 3D and a 2D layout,
or two embeddings of different shape.

So the button is available only when two open views show the same embedding.
Otherwise it is disabled and shows as off, and its tooltip says why ("No two
views show the same embedding"). The setting itself is kept: as soon as two
views show the same embedding again, they are linked.

When you link cameras, each group of views of one embedding takes one camera:
the focused view's for its group, the first view's (the live view first) for
the others. When you unlink them, every view keeps what it shows.

## Read and operate the view rows

Each row contains:

- a number;
- a `⌖` mark on the view whose camera has focus;
- the view's name, when it has one (see below);
- what the view shows, `UMAP · 3D`, and under it the field it is colored by
  (hover for the exact embedding key);
- `linked` when the view shares its camera with views of the same embedding;
- its navigation mode, `Orbit`, `Planar` or `Free-fly`; press it to switch the
  mode (Orbit → Planar → Free-fly) for that view;
- `×` when that view can be removed.

### Name a view

Double-click a view's row, or select it and press `F2`, to give the view a
name of its own: `Early`, `Day 7, treated`. Type it and press `Enter` (or click
elsewhere); `Escape` leaves the view as it was, and an empty name takes the
name away. The name shows beside the view's number wherever the view is shown:

- its row (`2 · Early`);
- its panel's title chip on the plot (`2 • Early • cell_type`); where the open
  views show different embeddings, the row and the chip say which after the
  name (`2 • Early • UMAP 3D • cell_type`), and,
  where the view is filtered, its first filter that the name does not say
  already: a view split off for a category is named by it;
- the **Applies to** row of **Navigation**, and the **Map** line of
  **Coloring & filtering**, which reads `View 2 map` and names the view when you
  point at it;
- the history: `Named View 2 "Early"`, and every later step on that view
  (`Moved the camera of View 2 "Early"`);
- a figure: each panel of **Export all views** is titled by its view's name
  (`A. Early`, `B. Mid`, `C. Late`), and a named view exported alone is titled
  `<dataset> • Early` until you write a title of your own (see
  {doc}`../k_figure_export/02_export_ui_walkthrough`).

The number stays the view's address: actions, scripts and agents still name
the view `View 2`, so a name never has to be unique. A name is one line of
text, and it cannot be of the form `View 3` (that is how views are numbered).
Naming is one step of the history, so **Undo** takes it back. A view you keep
starts without a name; removing a view removes its name with it.

```{figure} ../../../_static/screenshots/web_app/multiview-two-panels.png
:alt: The whole window in Grid compare with the sidebar open: two equal panels to the right of the sidebar show the Pancreas 3D embedding from the same linked camera — view 1 colored by cell_type, view 2 recolored by S_score on a Viridis scale — each under a title chip naming its embedding and field. The sidebar shows Compare views with the two view rows, each marked linked and Orbit, View 2 shows UMAP · 3D, Keep view, Link cameras, Layout Grid compare and Clear, and Coloring & filtering with S_score in the Continuous obs select.
:width: 1440px

Grid compare with the sidebar open. Each row under **Views** names the
embedding the view shows and its field: view 1 (cell_type) and the selected
view 2, recolored by S_score, sit in two equal panels to the right of the
sidebar, framed by one linked camera, and each panel keeps its own coloring.
```

A row's `×` removes the view that row shows. On a kept view it deletes that
view (and its name). On the live row it hides the live panel and keeps every
kept view, however many there are; when the live view had focus, the first
kept view is selected. The last open view has no `×`: with the live view
hidden and one kept view left, that view shows alone, and `Clear` brings the
live view back.

## Session and export behavior

A matching-dataset `.cellucid-session` saves and restores:

- `Grid compare` versus `Edit selected view`;
- active view and whether live is hidden;
- whether **Link cameras** is on, and every view's own camera and navigation
  mode;
- every view's embedding (as the embedding key and columns, so it is restored
  onto the same array), field and filters;
- whether each view shows centroid points and centroid labels;
- each view's name, when it has one.

A view's label and filter summary are recomputed from its field and filters.
Restoration recreates each kept view once rather than storing GPU buffers. The
dataset itself is never embedded in the session. See
{doc}`../l_sessions_sharing/02_what_gets_saved_and_restored` and
{doc}`../l_sessions_sharing/07_versioning_compatibility_and_dataset_identity`.

Figure Export can render the current multiview grid (**Export all views**);
each panel is drawn with the embedding it shows, its own projection and its own
centroid labels, and is titled by its view's name (or, for a view with no
name, by its field and filters). Verify panel order and legends in
{doc}`../k_figure_export/02_export_ui_walkthrough`.

## Failure and recovery

### `Keep view` is disabled

Set **Visualization → Render mode:** to `Points`. With **Sample dataset** set
to `None` there are no cells to keep: load a dataset first (the button's
tooltip names the reason). If the button is enabled but the new view reports
`Keep view failed` (the device ran out of memory for the views shown at
once), preserve the current live view, show fewer views at once (Layout:
single) or remove an unneeded kept view, and retry.

### A change affected the wrong panel

1. Stop changing controls.
2. Select the intended row.
3. Choose `Edit selected view`.
4. Confirm its embedding (`View N map`), field and filter summary before
   continuing.

### The wrong panel moves

Click (or, on a touch screen, start dragging) inside the intended panel first:
a camera press focuses the panel it lands on. A selection gesture (`Alt`, or a
finger with **Select mode** on) never moves focus. Views of the same embedding
move together while **Link cameras** is on; views of different embeddings
never do.

### Performance drops

Every visible panel adds rendering work, and vector-field trails allocate
per-view buffers. Views of one embedding share its position buffer and spatial
tree, so a second view of an embedding costs no extra point memory. Hide live
when at least two kept views exist, remove unused views, or return to a single
panel. See
{doc}`../n_benchmarking_performance/03_large_dataset_best_practices`.
