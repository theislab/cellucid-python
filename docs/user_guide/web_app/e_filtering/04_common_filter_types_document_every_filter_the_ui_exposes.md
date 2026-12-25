# Common filter types

**Audience:** computational users + power users (still readable for wet lab)  
**Time:** 20–30 minutes  
**What you’ll learn:**
- Every filter type Cellucid currently exposes in the UI
- Where each filter comes from (legend vs dedicated slider)
- Exact semantics: inclusivity, missing values, and scope

**Prerequisites:**
- A dataset loaded

---

## Quick reference (what exists today)

Cellucid’s current “visibility stack” is built from these filter types:

| Filter type | Created in the UI by… | Applies to… | Typical use |
|---|---|---|---|
| Category visibility filter | Categorical legend checkboxes | obs categorical fields | Hide clusters/samples/batches you don’t want to see |
| Filter by cell count | Categorical legend: click a category's count, type a number | one category of a categorical field | Keep a random N cells of a category that crowds out the others |
| Numeric range filter | Continuous legend Min/Max sliders (Filter / Live filtering) | numeric fields | QC gating (e.g., `n_counts`, `pct_mito`, scores) |
| Gene expression range filter | Gene legend Min/Max sliders | the active gene (var) | “Show only cells expressing gene X above Y” |
| Outlier filter | Legend → **Outlier filter** slider | categorical fields of the file, once a latent space is chosen | Hide fringe/outlier-like cells within categories |

:::{important}
Every filter applies until it is removed, whatever the view is colored by:
a gene's range filter and a categorical field's outlier filter keep hiding
cells after you color by another field, and **Filters** lists each of them.
:::

---

## 1) Category visibility filter (categorical legend)

### UI name / where it lives

- Categorical legend (checkboxes next to category labels)
- Buttons: `Show all`, `Hide all`

### What it does

For a categorical field (clusters, sample, batch, etc.):

- a category checkbox unchecked → cells in that category become **not visible** (when category filtering is enabled)
- checked → cells in that category can be visible (subject to other filters)

### Semantics (exact)

- Category filtering is **inclusive**: “visible categories are kept”.
- The filter stack is an **AND** across all enabled filters.
- Cells without a category are a row of their own, **Missing**, which the legend
  lists only when some open cell has no category: unticking it hides them,
  **Hide all** hides them with every category and **Show all** shows them again.

```{figure} ../../../_static/screenshots/filtering/type-category-visibility.png
:alt: The categorical legend for clusters: Show all, Hide all, Palette and Order above eight rows of a checkbox, a color swatch and a label, three of them (Ductal, Ngn3 low EP, Ngn3 high EP) unchecked; the Ductal row, under the pointer, reads 0 / 916 cells beside its rename pencil and delete bin.
:width: 488px

Three categories hidden. Note what a hidden row keeps: its swatch position, its
label, and its total (`0 / 916 cells`). Nothing was deleted.
```

### “Show all / Hide all” behavior

In the categorical legend, `Show all` / `Hide all` affect **only categories that are currently available** after other filters.

Practical implication:
- if a category has `0 available` cells (because of other filters), its checkbox is disabled and **Show all** / **Hide all** skip it entirely.

### Filters list entry

Shows up in **Filters** when **at least one category is hidden**, even if you later disable the filter:

- `Field: hiding A, B, C +N more` when fewer categories are hidden than shown,
  `Field: showing only A, B` when fewer are shown (after **Hide all** and a few
  ticked again), `Field: hiding every category` when none is; at most four names, then
  ` +N more`. **Missing** is counted like a category, and only when some open
  cell has no category, as the legend lists it.

### Enable/disable vs remove

- **Disable** the category filter in Filters:
  - cells from hidden categories can reappear,
  - but they may appear visually “de-emphasized” (e.g., grayed) because the legend still considers them hidden.
- **Remove** the category filter:
  - resets the field to “show all categories”
  - and restores default visibility state.

---

## 2) Numeric range filter (continuous legend)

### UI name / where it lives

In the continuous legend:

- the **Visible range** section with `Minimum` / `Maximum`, each a slider
  and a number box
- `Live filtering` toggle
- `Filter` and `Reset` buttons

### What it does

For a numeric field (QC metric/score):

- sets a visible range `[min, max]`
- cells are visible only if their value is inside the range

```{figure} ../../../_static/screenshots/filtering/type-numeric-range.png
:alt: The Visible range block of the continuous S_score legend with Live filtering switched off: Minimum and Maximum sliders with their values, and the Filter button beside Reset enabled, with the pointer on Filter.
:width: 488px

The complete numeric-range control, with `Live filtering` switched **off** so
`Filter` is clickable.
```

### Semantics (exact)

- **Inclusive range**: values `min ≤ v ≤ max` are kept.
- **Missing values**: `NaN` is treated as “outside range” and is filtered out whenever the filter is active. A `NaN` in a continuous obs column or in a gene is a missing value (both writers store one as `NaN`).
- The filter stack is an **AND** with other filters (categories, other numeric fields, etc.).

### Sliders and number boxes

Each bound has a slider and a number box beside it, and the box always holds
the exact bound applied:

- **Type a bound** in the box (a decimal point or a decimal comma; `1e-3`
  works too) and press Enter or leave the box: it is applied exactly as
  typed, so `≥ 1500` on `total_counts` from 500 to 100,000 is one entry
  (*1,500* too: a comma before three digits separates thousands in a field
  that reaches 1,000).
  A value past the data's minimum or maximum is that end; text that is not
  a number is not applied: it stays in the box, framed, with the reason on
  it, until you type a number or the bound changes.
- **Drag a slider** for the feel: it moves in thousandths of the track, and
  the bound it sets is the shortest decimal that tells one step from the
  next (`1500`, `50250`, `0.0485`), which the box then shows. The track's
  ends are the field's minimum and maximum exactly. With **Log color scale**
  on, the track is spaced in log units from the smallest positive value to
  the maximum, with the zeros (and anything below the smallest positive
  value) at its first step, so most of the track is no longer the top decade.
- Only the bound you move or type changes: the other keeps its exact value,
  also one restored from a session. The two cannot cross: setting `Minimum`
  past `Maximum` pushes `Maximum` to it, and vice versa.

### Live filtering vs Filter button

`Live filtering` starts **On**.

- `Live filtering = On`: changing sliders recomputes visibility immediately,
  so there is no `Filter` button; only `Reset` sits under the sliders.
- `Live filtering = Off`: changing sliders updates the displayed values only;
  `Filter` appears beside `Reset`, and you click it to apply.

The toggle holds for the page: turned off, it stays off for every continuous
field, view and palette until you turn it on again or reload the page. It is
not stored in a `.cellucid-session` (see {doc}`05_performance_considerations`).

### Reset

`Reset` returns the filter to the full range (equivalent to “no filter”). It
also returns both sliders to the track's ends and the boxes to the field's
minimum and maximum.

### Filters list entry

Shows up in **Filters** when the range is not the full range:

- `Field: min – max`, each bound to six significant figures (scientific
  notation below 0.01 and from 1,000,000), so a typed or slider bound reads
  exactly as applied; figure provenance writes it the same way

(with `(disabled)` appended if you turned the filter off via Filters —
though on a narrow sidebar that suffix is usually past the ellipsis, so read
the grayed, struck-through row instead).

```{figure} ../../../_static/screenshots/filtering/window-continuous-range-applied.png
:alt: The whole window colored by S_score with the Minimum slider raised: only the higher-scoring cells are drawn, and the Filters block reads a reduced count above one S_score range row.
:width: 1440px

An `S_score` range filter in effect. Coloring and filtering are driven by the
same field here, which is the common case — but they are separate: with
**Rescale to range** on (the default) the color scale follows the slider
range; turn it off to keep the colors spanning the full data range.
```

---

## 3) Gene expression range filter (var field)

Gene expression filters behave like numeric range filters — same block, same
`Live filtering` / `Filter` / `Reset` controls — and like them they keep
applying when you color by another field: "filter by gene, color by
cluster" works. The filter is listed under **Filters** as
`<gene>: <min> – <max>`; remove or disable it there, or color by the gene
again to change its range.

The range is in the values the gene is shown in (**Session › Data mapping ›
Expression values**: as stored, normalized, `log1p` or both), and when they
are not as stored the row names them: `Ins1 · log1p(norm.): 0.5 – 2.1`.
Changing them removes every gene's range filter and color range — a range of
counts says nothing of log-normalized values — and one notice says which; the
view stays colored by its gene, read again in the new values. Another matrix or
other gene names keep a gene's filter where they can, whatever the view is
colored by: see {doc}`../b_data_loading/13_data_mapping` (Genes and
expression). A highlight made from a range keeps
the cells it took, and its name keeps the units it was made in
(`Ins1 · log1p(norm.): 0.5 – 2.1`; an annotation group drawn on a gene,
`Ins1 · log1p(norm.) 0.5 – 2.1`).

```{figure} ../../../_static/screenshots/filtering/window-gene-range-active.png
:alt: The whole window colored by the gene Ins1 with the Minimum raised to 1.23, so only the cells at or above it are drawn, and the Filters block reading Showing 329 of 3,696 cells above the row Ins1: from 1.23.
:width: 1440px

Colored by `Ins1`, its range filter is listed and hides every cell outside
the range; colored by another field afterwards, it is still listed and still
hides them until you remove or disable it.
```

---

## 4) Outlier filter

### UI name / where it lives

When the active field is a categorical field of the file, the **Legend**
box shows, below the categories:

- the `Outlier filter` label with its (i), and then one of:
  - a single **Choose latent space** button, with no slider, until a latent
    space is chosen;
  - a line saying the field's categories are too small to measure;
  - the slider with a percent readout and at most one short line: what the
    first use reads (for example "First use reads X_scVI (12 MB)."), or the
    progress of that read with **Cancel**.

```{figure} ../../../_static/screenshots/filtering/outlier-slider-95.png
:alt: The Outlier filter with its (i), its slider moved left of the end stop and its readout showing 95 percent, with the pointer on the slider.
:width: 496px

The slider runs `0`–`100` in whole steps and starts at `100`.
```

### What it does

At `p%`, the outlier filter hides cells whose latent outlier quantile is above `p/100`.

Interpretation:
- `100%` = no outlier filtering
- `95%` ≈ removes the top 5% most outlier-like cells (often per category)

### Data requirements

The filter measures in a latent space (an `obsm` array such as `X_scVI` or
`X_pca`), named by the file (`prepare(latent_key=...)`,
`cellucid_prepare(latent_key = ...)`), by the launch (`--latent-key`,
`latent_key=`), or by you under **Data mapping › Latent space**. Without one
the control is its label, its (i) and one **Choose latent space** button
([Turning it on](02_outlier_filtering_per_active_field.md#turning-it-on-choose-a-latent-space)).

Its quantiles are either stored in the file for that latent space (read at
once, one field at a time) or computed in the browser on the slider's first
move below `100%`, with progress and **Cancel**
([Stored or computed](02_outlier_filtering_per_active_field.md#stored-or-computed)).

A field you create by merging or deleting categories has no outlier
quantiles, so the control is hidden for it.

### Filters list entry

When active and set below 100%, Filters shows a line like:

- `Field: outlier ≤ 95%`

It keeps applying when you color by another field, as every filter does, and
stays listed under **Filters** until you remove or disable it.

### Enable/disable vs remove

- **Disable** keeps the slider value but stops it from filtering.
- **Remove** resets the outlier slider to `100%`.

See {doc}`02_outlier_filtering_per_active_field` for a deeper explanation and troubleshooting.

---

## 5) Filter by cell count (the legend's count)

### UI name / where it lives

In the categorical legend, each category's **count** (`1,200 cells`) is a
button. Its tooltip reads *Keep only some cells of Beta*.

### What it does

It keeps only N cells of one category shown, a random sample, and hides the
rest of that category. Use it when one large category crowds out the others,
or to compare categories at the same size.

1. Click the category's count. A small box takes its place, reading `all`.
2. Type a number, for example `200`, and press {kbd}`Enter` (clicking elsewhere
   applies it too; {kbd}`Escape` cancels).
3. The count now reads `200 / 1,200 cells` in the link color; its tooltip
   says *Keeps a random 200 cells of Beta (seed 0); click to change, or type
   all*.

To show every cell again, click the count and type `all`, or any number at
least as large as the count.

### Semantics (exact)

- **A seeded random sample.** The N cells are a random sample drawn with a
  seed (0 from the legend): the same count and seed always keep the same
  cells, whichever cells are open and in whatever order.
- **A larger count adds cells**: every cell a smaller count kept stays, and
  more join it; a smaller count keeps some of those shown.
- **Drawn from the category's open cells**, before any other filter: a filter
  on another field still hides some of them, so fewer than N can be shown
  ({doc}`06_edge_cases_filtering`).
- The filter stack stays an **AND**: these cells are shown only if they pass
  every other enabled filter too.

### Filters list entry

On the field's row, after its hidden categories:

- `Field: keeping 200 of Beta` (at most two categories named, then ` +N more`),
  or `cell_type: hiding Alpha; keeping 200 of Beta` with both

### Enable/disable vs remove

- **Disable** the field's row: every cell of the category comes back, and the
  count is kept, to apply again when you tick the row.
- **Remove** (×), **Show all** or **Hide all**: every count of the field is
  cleared.

### Undo, sessions and the history

Each count you type is one step of the history (*Kept 200 cells of Beta in
cell_type*): **Undo** takes it back ({doc}`../m_state_history/01_the_history`).
A session file and the saved states this browser keeps hold the count and its
seed, so the same cells are shown when they are opened. From a notebook,
`viewer.filter_category_cell_count(field={"source": "obs", "key":
"cell_type"}, category="Beta", count=200, seed=1)` sets one with any seed
(`count=None` shows every cell again).

---

## Next steps

- {doc}`05_performance_considerations` (what gets slow and why)
- {doc}`06_edge_cases_filtering` (failure modes and surprising states)
