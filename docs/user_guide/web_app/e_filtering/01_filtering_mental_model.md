# Filtering mental model

**Audience:** everyone (wet lab + computational + power users)  
**Time:** 15–25 minutes  
**What you’ll learn:**
- What “filtering” means in Cellucid (visibility, not deletion)
- Where filters come from (legend controls, outlier slider, gene range filters)
- How the filter stack behaves (AND semantics, enable/disable vs remove)
- How filtering interacts with views/snapshots, highlights, and exports

**Prerequisites:**
- A dataset loaded in the web app (any embedding)

---

## Mental model (one sentence)

In Cellucid, a filter is a **rule that decides whether each cell is visible right now**.

:::{important}
Filtering is **not deletion**.

- Filtered-out cells still exist in the dataset.
- They can reappear instantly when you disable/remove/reset filters.
:::

---

## What “hidden” looks like

This is the single most useful thing to know before you touch a control.

```{figure} ../../../_static/screenshots/filtering/window-clusters-all-visible.png
:alt: The whole application window with the Pancreas embedding colored by clusters, every legend row checked, and the Filters block reading Showing all 3,696 cells above No filters active.
:width: 1440px

**Before.** All 3,696 cells drawn, every category ticked.
```

```{figure} ../../../_static/screenshots/filtering/window-clusters-three-hidden.png
:alt: The same window after unchecking Ductal, Ngn3 high EP and Ngn3 low EP: those points are absent from the canvas, their legend rows are unchecked, the row under the pointer reads 0 / 916 cells, and the Filters block reads Showing 1,876 of 3,696 cells above one clusters row.
:width: 1440px

**After.** Three categories unchecked. The cells are *gone from the picture*,
not faded — and the legend row for each still remembers how many cells the
category holds (point at one: Ductal reads `0 / 916 cells`), which is how you
know nothing was deleted.
```

---

## Where filters come from (the three surfaces)

Cellucid creates filters through three UI surfaces, all of them inside
**Coloring & filtering**.

### 1) Categorical legend — checkboxes

```{figure} ../../../_static/screenshots/filtering/type-category-visibility.png
:alt: The categorical legend for clusters: Show all, Hide all, Palette and Order above eight rows of a checkbox, a color swatch and a label, three of them (Ductal, Ngn3 low EP, Ngn3 high EP) unchecked; the Ductal row, under the pointer, reads 0 / 916 cells beside its rename pencil and delete bin.
:width: 488px

Unchecking a row creates a **category visibility** filter. `Show all` and
`Hide all` act on every row you are currently allowed to toggle.
```

The same legend's **cell counts** are buttons too: click a category's count
and type a number to keep only that many of its cells, a random sample
(**filter by cell count**; type `all` to show them all again). See
{doc}`04_common_filter_types_document_every_filter_the_ui_exposes`.

### 2) Continuous legend — Min/Max sliders

```{figure} ../../../_static/screenshots/filtering/type-numeric-range.png
:alt: The Visible range block of the continuous S_score legend with Live filtering switched off: Minimum and Maximum sliders with their values, and the Filter button beside Reset enabled, with the pointer on Filter.
:width: 488px

Narrowing the range creates a **numeric range** filter. The same block appears
for a numeric field and for a gene.
```

### 3) Legend — Outlier filter

```{figure} ../../../_static/screenshots/filtering/outlier-slider-95.png
:alt: The Outlier filter with its (i), its slider moved left of the end stop and its readout showing 95 percent, with the pointer on the slider.
:width: 496px

Lowering the percentage creates an **outlier** filter that hides the cells
furthest from their own category's center in a latent space (scVI, PCA), never
in the 2D/3D layout. The control is present for every categorical field of the
file; until a latent space is chosen it is a **Choose latent space** button
instead of the slider ({doc}`02_outlier_filtering_per_active_field`).
```

Every filter applies until you remove it, whatever the view is colored by:

- a **gene expression range filter** set while the gene was colored keeps
  hiding cells after you color by a cluster or another gene;
- an **outlier filter** keeps applying after you color by another field.

Each is listed under **Filters** with its field (`CD3E: 1.00 – 4.00`,
`cell_type: outlier ≤ 90%`, `cell_type: keeping 200 of Beta`), where it can
be disabled or removed, and **Visible cells** in an analysis or a computation is
exactly the cells the view shows with all of them applied. Both take them by
themselves while the view hides any, those of a highlight page or a category too,
and say how many above Run
({ref}`which-cells-a-run-takes`). **Quick** and **Detailed**, which have no Run, draw
the visible cells too, and have **Draw again** for the ones shown later.

Every filter you set is a step of the history: **Undo** takes it back
({doc}`../m_state_history/01_the_history`), and a session file or a saved
state keeps it.

If you ever feel “the plot is lying to me”, the debugging rule is:
**trust the Filters panel** (it lists every filter you can create in the
UI that currently affects visibility in the active view).

:::{note}
**One more visibility source exists, and it is not a UI control.** From a
notebook, `viewer.cells_visibility_set(cells=..., visible=...)` (the
`cells.visibility.set` action) sets a per-cell mask
directly. That mask is tested *before* every filter on this page, no filter can
make a cell it hides visible again, and it deliberately produces **no Active
filters row** — there is no UI configuration for a row to reset.

So a notebook session can legitimately read `Showing 1,200 of 3,696 cells`
above the words `No filters active`. If you see that, the mask is the
explanation; call `viewer.cells_visibility_set(cells=None, visible=True)` to clear it. See
{doc}`../b_data_loading/05_jupyter_tutorial`.
:::

---

## Fast path (wet lab / non-technical): “hide what I don’t want to see”

1) Pick what you want to look at in **Coloring & filtering**:
   - clusters / cell types (categorical), or
   - QC metrics / scores (continuous), or
   - a gene (gene expression).
2) Apply a simple filter:
   - **categorical:** uncheck categories you want to hide,
   - **continuous:** narrow the Min/Max slider range,
   - **outliers (if available):** set outlier slider to `95%` to hide the most outlier-like cells.
3) Look at **Filters**:
   - confirm your filter is listed,
   - confirm “Showing X of Y cells” matches your expectation.
4) If you “lost” cells:
   - disable filters one-by-one (checkbox next to each filter),
   - or remove them (×) to reset fully.

---

## Practical path (computational users): exact semantics

### A filter stack is an AND

Within a view, Cellucid’s filter stack is effectively:

> **A cell is visible only if it passes every enabled filter.**

This means:
- adding a filter can only keep the same number of cells or reduce it;
- disabling/removing a filter can only keep the same number of cells or increase it.

### What each filter type considers “missing”

These are easy-to-miss gotchas:

- **Continuous range filters**: a cell whose value is `NaN` is treated as
  “outside range” and becomes invisible whenever that filter is active.
  :::{note}
  A file written by `prepare()` or `cellucid_prepare()` stores a missing value
  of a continuous obs column or of a gene as `NaN`, so you meet this whenever a
  column does not measure every cell.
  :::
- **Categorical visibility filters**: a cell without a category (the
  missing-value code) is drawn in the neutral “None” gray and has a legend row
  of its own, **Missing**, under the categories, with its count (`visible /
  available`, like a category's) and a checkbox: untick it to hide those
  cells, a filter like a hidden category (listed as `<field>: hiding
  Missing`, saved in sessions). Unticking categories never hides them;
  **Hide all** and **Show all** include them.
- **Outlier filtering**: a cell without an outlier quantile is never removed by
  outlier filtering. This happens for every cell in a category smaller than
  `centroid_min_points` (default `10`), and for a cell with no category.

### Enable/disable vs remove (two different workflows)

Cellucid supports both:

- **Disable a filter** (checkbox in Filters):
  - keeps the filter configured (useful for “what if?” comparisons),
  - but stops it from affecting visibility.
- **Remove a filter** (× in Filters):
  - resets it to its default “no filtering” state (e.g., show all categories, full numeric range, outlier = `100%`),
  - and re-enables it, so a removed filter usually disappears from the list entirely.

```{figure} ../../../_static/screenshots/filtering/active-filters-row-disabled.png
:alt: The same three-row Filters list with the clusters hiding row unchecked under the pointer: that row is grayed and struck through while the other two stay black, and the count line above has risen.
:width: 496px

**Disabled**, not removed. The row keeps its configuration and its `×`, and it
is drawn grayed and struck through so it is obvious at a glance which rows are
still doing work. Ticking the box puts the filter back exactly as it was.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-remove-button.png
:alt: A one-row Filters list with the pointer resting on the remove cross at the right edge of the row.
:width: 496px

**Removed.** The `×` resets that filter to its no-op state — show all
categories, full numeric range, outlier back to `100%` — and the row then
vanishes because there is nothing left to report.
```

:::{tip}
Use **disable** first when debugging. Use **remove** once you’re sure you don’t need that filter state anymore.
:::

### Per-view vs global (live view vs snapshots)

Filtering is **view-scoped**:

- In the normal “single view” workflow, you have one active view (live) so it feels global.
- In **Live + Snapshots** (small multiples), each view/snapshot keeps its own filter state.

Practical implication:
- If a snapshot looks “wrong”, click/select that snapshot first and then check **Filters** (the panel reflects the currently active view).

---

## Deep path (power users / developers): what filtering costs

Filtering recomputes visibility by scanning all cells.

High-level performance model:
- A change of one filter is one pass over the cells: what the other filters
  show is kept, and only the filter that moved is judged again. The first move
  of another filter reads every enabled filter once more.
- Some UI interactions are intentionally optimized:
  - continuous filtering can be applied only on demand (turn off Live filtering → click Filter),
  - sliders recompute at most once a frame while dragging.

:::{note}
**Filtering now makes drawing cheaper, not more expensive.** Hidden points are
rejected before rasterization, so a heavily filtered view draws faster than an
unfiltered one. This has not always been true; see
{doc}`05_performance_considerations` for what changed and why it also fixed a
correctness bug.
:::

For practical guidance, see {doc}`05_performance_considerations`.

---

## Common misconceptions (FAQ-style)

### “Filtering deleted my cells.”

No—filters are reversible visibility rules. Remove or disable them to bring cells back.

### “I cleared the active field (set it to None), but my cells are still missing.”

Clearing the active field affects **coloring** (points become neutral gray), but it does **not** clear filters.

### “My gene filter still hides cells after I colored by clusters.”

That is intended: a gene-range filter keeps applying until it is removed,
whatever is colored. Remove or disable it under **Filters** (see
{doc}`04_common_filter_types_document_every_filter_the_ui_exposes`).

---

## Next steps

- {doc}`02_outlier_filtering_per_active_field` (how outlier filtering is computed and when to use it)
- {doc}`03_filter_stack_ui_active_filters` (how to inspect/disable/remove filters safely)
- {doc}`07_troubleshooting_filtering` (symptom → diagnosis → fix)
