# Legend behavior

**Audience:** everyone (basic legend use) + power users (category editing workflows)  
**Time:** 25–40 minutes  
**What you’ll learn:**
- Where the legend lives and when it appears
- Everything you can do in a **categorical legend** (hide/show, keep only some cells, recolor, rename, merge, delete-to-Unassigned)
- Everything you can do in a **continuous legend** (colormaps, log scale, rescale, filters)
- How counts and disabled rows behave when other filters are active
- What extra controls exist (centroids, latent outlier filter) and how they interact with views

---

## Where the legend lives (Legend)

The legend appears under:

- **Coloring & filtering → Legend**

It is hidden until you select an active field (a categorical field, a numeric field or a gene).

:::{note}
The sidebar legend reflects the **currently active view** in multiview.
If you have multiple snapshots, click a panel to activate it before editing legend settings.
:::

---

## Categorical legend (checkboxes + swatches + category tools)

You see a categorical legend when the active field is a categorical field.

### Anatomy of one category row

Each category row contains:
- a **checkbox** (show/hide the category)
- a **color swatch** (click to choose a color)
- a **category label**
- a **cell count** (how many cells are visible/available); click it to keep
  only some of the category's cells ([below](#keep-only-some-cells-of-a-category-the-count))
- optional tools: **rename** (pencil) and **delete** (trash)

The label takes the row's whole width. The
count and the tools show over the label's end while the pointer is over the
row or the row holds the focus (Tab to it, or tap its name on a touch
screen); a count that keeps only some of the category's cells always shows.
In voting mode a row is two lines (the name, then its consensus and highlight
button), and its count stays beside them.

```{figure} ../../../_static/screenshots/web_app/legend-categorical-clusters.png
:alt: The categorical legend for clusters: Show all, Hide all and Palette above eight rows, each holding a checkbox, a color swatch and a label; the Ductal row, under the pointer, also shows its 916 cells, a rename pencil and a delete bin.
:width: 488px

One row, read left to right, the pointer over it: **checkbox · swatch ·
label · count · rename · delete**. The pencil renames the category; the bin merges it into
`Unassigned` and does **not** delete any cells. The rows run in the
[order of the categories](#the-order-of-categories).
```

### Labels a model gave

Under the field of cell types a model predicted ({ref}`compute-celltypist`) the legend says
which one: `Predicted · Immune_All_Low`. Where the data holds under half of the genes the
model reads, a second line says so: `Only 13% of its genes are here`. A figure's legend is titled with the same words, so
a prediction does not leave the app as if it were checked. Rename or merge a
label, and the labels are yours: the line goes, and Undo brings it back.

### Show all / Hide all

Buttons in the **Legend** heading, in reach however far the list is scrolled:
- **Show all**: checks all currently available categories
- **Hide all**: unchecks all currently available categories

“Available” matters when other filters are active:
- Categories with **0 available cells** are disabled (you can’t toggle them via **Show all** / **Hide all**).

### Category counts: “visible / available”

Counts are shown as:
- `1,234 cells` when visible equals available
- `visible / available cells` when they differ

Interpretation:
- **available** ≈ cells remaining after *other* filters (but before hiding this category)
- **visible** ≈ cells currently shown after applying category visibility

A category that keeps only some of its cells shows its count in the link
color (`200 / 1,200 cells`); see
[Keep only some cells of a category](#keep-only-some-cells-of-a-category-the-count).

If a category has `0 available` cells, its checkbox and color picker are
disabled, the row is grayed out, and hovering it shows
`No cells available in this category after other filters`.

On a subsample the counts are of the open cells, and a line above them says
so: *Counted on the 240 of 1,200 cells open.*
({doc}`../b_data_loading/21_subsampled_loading`).

```{figure} ../../../_static/screenshots/filtering/legend-category-unavailable.png
:alt: The clusters legend under a narrow S_score range filter: Alpha, Ductal, Ngn3 high EP and Ngn3 low EP stay ticked, while Beta, Delta, Epsilon and Pre-endocrine are grayed out with disabled checkboxes; the Beta row, under the pointer, reads 0 cells.
:width: 488px

Four rows with nothing left are disabled; the one under the pointer reads
`0 cells`. A row that still has cells reads its plain count, and
`visible / available` only when the two numbers differ *and* available is
above zero.
```

(choose-a-palette)=
### Choose a palette

The **Palette** menu above the categories draws every category
in one palette, in the view in focus (each view keeps its own):

- **Default**: the colors the field opens with (its file's, else Cellucid's);
- **Cellucid**: Cellucid's own palette, even when the file brings colors;
- **Okabe–Ito**, **Tol bright** and **Tol muted**: every two of their colors
  stay apart for a red–green colorblind reader (Okabe–Ito without its black,
  which a dark background hides);
- **Tableau 10**: matplotlib's `tab10`.

A palette recolors every category, one you colored by hand too. Past its last
color it goes on around the color wheel, as Cellucid's does past its 66; the
colors past the end are not chosen for colorblind readers. A category a field
gains later takes the chosen palette's colors too: one more cells opened
hold, a new `Unassigned`, a group that must step aside, a label a notebook's
column pushed again adds, the new clusters of a refinement (Leiden restricted
to some categories). A field an edit or a grouping makes, and a refinement,
keep the palette's name, which their **Palette** menu shows.
A palette is one step of the history, saved in a session as the colors it
gave (so a session applied by `cellucid` in Python or R colors the column
alike) and the palette's name, which the menu shows again. A figure draws
the categories in the colors shown. The agent and a notebook choose one with
the action `color.category.palette` ({doc}`../p_developer_docs/30_action_reference`).

(small-groups-on-top)=
### Small groups on top

Where cells overlap, chance decides which lies on top, whatever their group
({ref}`which-cell-lies-on-top`). A large group can therefore cover most of a
small one, and a rare cell type can be on the map without being seen. **Small
groups on top**, a switch above the categories, draws the groups from the largest to
the smallest instead: each over every larger one.

- It is off until you turn it on. It is set per field and per view, one step of
  the history, and saved with the session.
- A group's size is its number of open cells, so a filter does not change the
  order. Missing values stay beneath every group.
- A small group looks denser than its share of the cells where it lies over
  others. Use the switch to find a group, not to judge how many cells it has.
- In 3D a group shows over the larger ones on the same surface; a cell well in
  front still hides what is behind it.
- Figures (PNG, SVG, PDF and hybrid), kept views, the level of detail and the cell
  found under the pointer follow it. The smoke cloud and density ink add up
  their cells, so no cell lies over another and the switch changes nothing.
- With more than 253 groups the largest ones are drawn together, beneath the
  252 smallest.

The agent and a notebook set it with the action `color.category.small-on-top`
({doc}`../p_developer_docs/30_action_reference`).

(the-order-of-categories)=
### The order of categories

The **Order** menu beside **Palette** says how the categories are listed:

- **Default**: as the file stores them;
- **By name**: A to Z, `T2` before `T10`;
- **Most cells first**: by the open cells each holds;
- **By hand…**: opens **Order categories**, one row a category. Drag a row by
  its grip, or focus the grip and press the arrow keys. The buttons above the
  rows start from one of the orders above, or reverse the one shown. **As
  text** shows the names one a line: paste the order a paper or a script
  uses. The categories you leave out follow in the order they had, and a name
  the field does not have is said. **Apply** gives the order.

The order belongs to the field, so there is one place to set it. Every place
that lists the categories follows: the legend in every view, the figure's
legend, the plots, tables and CSV files of the analyses, the groups to choose
from, **Split by**, and what an agent reads. A result already shown is drawn
again and not computed again. Nothing else changes: each cell keeps its
category, and each category its color. An order taken from the data keeps its
own: a dot plot by its dendrogram, bars by their counts. The plots under a
result in Compute list the groups as its run found them, and
{ref}`Sections in a grid <compute-arrange-sections>` lays the sections in the
order listed when you press its **Run**; press it anew for another order.

The first category of an order you made by hand is also what the others are compared with, in every analysis of
two groups where you choose no reference. In the other orders the names say which it is
({ref}`how it is chosen <which-group-is-the-reference>`).

The order is one step of the history, and a session keeps it. A field you
make from this one (a copy, a merge) starts with its order. An `.h5ad` of the
highlighted cells and a field's CSV are written in it, so a plot made from
them lists the categories so; a column the file marks as ordered keeps its
own order there, because that order is part of its meaning. A session applied
in Python or R, and a copy of the dataset, say the order and leave the
column as it is, because the column's colors and the records about its groups are
read by its own order. An agent and a notebook set it with the action
`category.order` ({doc}`../p_developer_docs/30_action_reference`).

### Change a category color (swatch)

Click a swatch to open a color picker and choose a color.
This updates:
- point colors in the viewer,
- centroid colors (if shown),
- and the saved session state (if you save a session bundle).

:::{tip}
Pick high-contrast colors for categories you plan to compare side-by-side in multiview.
:::

### Hide/show categories (checkboxes)

Unchecking a category:
- makes those cells invisible (fully transparent),
- and adds a categorical filter entry to **Filters**.

This is why hiding categories is a powerful workflow tool (not just cosmetic).

### Keep only some cells of a category (the count)

A large category can crowd out the others. Its count is a button: click it
to show only some of its cells.

1. Click the category's count (for example `1,200 cells`). A small box takes
   its place, reading `all`.
2. Type how many cells to keep, for example `200`, and press {kbd}`Enter`
   (clicking elsewhere applies it too; {kbd}`Escape` cancels).
3. The category now shows 200 of its cells, chosen at random. Its count reads
   `200 / 1,200 cells` in the link color, and hovering it says *Keeps a
   random 200 cells of Beta (seed 0); click to change, or type all*.

To show every cell of it again, click the count and type `all` (or any number
at least as large as its count). **Show all**, **Hide all**, and removing the
field's row under **Filters**, also show every cell again.

What to expect:

- **A seeded random sample.** The cells are drawn at random with a seed (0
  from the legend), so the same count always shows the same cells, whichever
  cells are open and in whatever order.
- **A larger count adds cells.** Raising 200 to 500 keeps the 200 shown and
  adds 300 more; lowering it keeps some of those shown.
- **It is a filter.** It hides cells as unticking a category does, and is
  listed under **Filters** with its field (`cell_type: keeping 200 of Beta`);
  unticking that row turns it off ({doc}`../e_filtering/03_filter_stack_ui_active_filters`).
- **It is undoable and saved.** Each count you type is one step of the
  history, so **Undo** takes it back
  ({doc}`../m_state_history/01_the_history`); a session file and the saved
  states this browser keeps hold it.
- **On a subsample**, the cells are drawn from the category's open cells.

From a notebook, `viewer.filter_category_cell_count(field={"source": "obs",
"key": "cell_type"}, category="Beta", count=200, seed=1)` does the same, with
any seed.

---

### Cells without a category (Missing)
When some cells have no category (an unlabeled cell, a classifier that gave
none), a **Missing** row under the categories counts them (`visible /
available`) and shows or hides them with its checkbox. They are drawn in the
neutral “None” gray. Hiding them is a filter like hiding a category: listed
under **Filters**, applied whatever is colored, saved in sessions. The row is
absent when every cell has a category. An exported figure that draws such cells
lists them as **Missing** too, for a number's cells without a value as well.

### Categories with no name: (empty) and (blank)
A category whose name is empty is shown as *(empty)*, and one made of spaces
alone as *(blank)*, in a quieter style, so its row can be told apart and
found; a name with spaces at an end is shown in quotes (`" x "`), so it is
told from `x`. The same names appear wherever a category is named: the hover
card, the filters, menus, the Group categories dialog, figure legends,
analysis groups and what an agent reads (an agent can name the category so).
Only the display changes: the value in the data, in sessions and in exported
values stays what the file holds.

## Editing category labels (rename, merge, delete)

These operations are designed for “clean up labels for interpretation/figures”.
Cellucid tries to keep the workflow safe by preserving originals.

:::{important}
Editing behavior depends on whether the current field is a **source field** or a **user-defined derived field**:

- For source fields: destructive edits usually create a **new derived field** and move the original into **Deleted fields** (restorable). The new field takes the original's place in every view, a kept view included, with that view's own colors and hidden categories; a view that never showed the original gives each category the color it has where you edited it, while neither was recolored.
- For already derived fields: repeated edits typically happen **in place** (faster, less clutter).

An edit in place changes the field in every view at once: a kept view that
shows the field is drawn again with its new categories, and keeps its own
colors and hidden categories for the categories it already had.
:::

:::{tip}
To put several categories together at once (a lineage from cell types),
use *Group categories…* ({ref}`new-field-from-this-one`) instead of merging them one pair at
a time: it makes a new field of the groups in one step and leaves this one as
it is ({ref}`group-categories-into-a-new-field`).
:::

### A long category name

Each category keeps one line in the sidebar, so a long name is cut with "…", and
gives more room while the row shows its cell count and buttons.
What is cut is what the names share: *Haematopoietic lineage, CD4 T (annotated
2026)* and *Haematopoietic lineage, CD8 T (annotated 2026)* read
*Haematopoi… CD4 T…* and *Haematopoi… CD8 T…*. A wider sidebar shows more of
each. Every list of names in the app does the same, and so do a plot's axes.
Point at the name (or tap it) to see it whole, or go to its checkbox with the
keyboard ({ref}`names-shown-whole`).

### Rename a category

Two ways:
- click the pencil icon, or
- double-click the category label, or press `F2` on it

Type the name and press {kbd}`Enter`, or click elsewhere; {kbd}`Escape` leaves
it as it was. A name the rules below refuse is said on the box, which stays
open until you change it.

Rules (the same for every label you give: a rename, a merged category's
label, a group of **Group**, a page's label in **Create categorical**):
- label cannot be empty
- one line, with no leading or trailing whitespace and no control or
  zero-width character (`U+200B`, `U+2060`, `U+FEFF`) —
  `"<label>" cannot be a category label: …`
- label must be unique in the field

A label a dataset brings is shown as it is, whatever it holds.

Each rename is one step of the history: **Undo** (`Ctrl+Z` / `⌘Z`) takes it
back. An analysis or a Compute form set to the category stays set to it
({ref}`a category you rename <analysis-names-followed>`).

### Merge categories (drag-and-drop)

To merge `A` into `B`:
1) drag the label for `A`
2) drop it onto the row for `B`
3) confirm in the dialog

The merged category is named by the two it holds, `A + B` (made unique if needed).

The merged bucket color comes from the **dragged** category.

An agent (or a notebook, `merge_categories(..., label=...)`) merging `A` into
`B` can name the merged category: given `label` `B`, the merged category
keeps the name `B` (the color is still the dragged one's); without a label it
is named as the drag names it.

In a column you made, whose categories merge in place, a highlight of either
category follows into the merged one: it holds the visible cells of both, except
any you took out of it by hand. The same holds when you delete a category into an
`Unassigned` that is highlighted.

### Delete a category label (merge into “Unassigned”)

Click the trash icon to “delete” a label.

This does not delete cells. It changes the category assignment by merging that category into:
- `Unassigned` (a special catch-all bucket, made when the field has none; the
  same spelling **Create categorical** gives the cells on no page). An agent
  or a notebook can name another (`unassigned_label`). A new `Unassigned`
  takes the color of its place in the field's palette (the one chosen in
  **Palette**, else Cellucid's) when it can be told apart from the
  categories' colors, else the next color of that palette that can: it never
  shares a kept category's color.

Colors the app picks (a new `Unassigned`, a category a relabel adds, a
group, the categories **Create categorical** adds beyond its pages, a new
highlight page) are told apart by one rule: two colors closer than 0.08 in
OKLab, a color space in which equal distances look equally different, are
taken for one, and the next palette color that is far enough from all the
others is used instead (of the palette chosen for the field, if one was). Scanpy's default ten colors are all farther apart than
that. Colors you or a file chose are never changed by it; a file's categories
keep the color of their place, so a share of the cells and all of them show
one color.

This is useful for:
- removing junk labels like `doublet`/`unknown`/`low_quality`,
- iteratively collapsing labels while keeping a reversible history.

A merge and a delete are each one step of the history: **Undo** (`Ctrl+Z` /
`⌘Z`) takes either back, whether it edited a field of your own in place or
made a new field and moved the file's field to **Deleted fields**. The
confirmation says which of the two it does.

---

## Continuous legend (colorbar + palette + range sliders)

You see a continuous legend when the active field is:
- a numeric field, or
- **Gene expression**

### Color scale (palette / colormap)

At the top, you’ll see:
- `Color scale (<ColormapName>)`
- a gradient bar you can click
- for a gene shown in transformed values, a line naming their units, as
  `Values: log1p(norm.)` (`norm.`, `log1p` or `log1p(norm.)`); for a gene of a
  matrix of counts shown as stored, `Values: raw counts`; none for other values
  as stored or an obs field. Its **(i)** says the values in full (a median
  target's number included) and where they are set (Data mapping › Expression
  values)
- on `Values: raw counts`, when the file names each cell's total (an obs
  column such as `total_counts` or `nCount_RNA`), a **Normalize + log** button:
  one click shows every gene normalized to the cells' totals and log1p, as
  Data mapping › Expression values does. It reads no gene, the totals being
  in the file; without such a column the button is not offered, since
  normalizing would first read every gene. A protein's button is **CLR**, its
  centered log ratio within each cell, which reads every protein once, and
  **DSB** beside it where the proteins have such values
  ({ref}`values-of-proteins`). Shown in one of the two, a protein's legend
  offers the other. Until the values are shown the button says
  *Normalizing…* (cells still being added are waited for)

Click the gradient bar to open the **colormap menu**, then click a palette to apply it.
Each is matplotlib's colormap of that name, so a map drawn here and one drawn by
scanpy with the same name give a value the same color (**Heat** and **Blue-Red**
are Cellucid's own).

The numbers under the bar are the scale's ends, written as every measured
value in the app is: three significant figures, in scientific notation below
0.01 and from a million (`0.0123`, `1,230`, `79,500`, `1.23e6`), the notation
chosen after rounding (`999,600` is `1e6`). Exported figures write their
color bars and axis ticks by the same rule (ticks with as many figures as
tell them apart).

```{figure} ../../../_static/screenshots/web_app/legend-colormap-menu-open.png
:alt: The colormap list open under the S_score color bar: seven named gradients, Viridis, Plasma, Inferno, Magma, Cividis, Turbo and Twilight, with Viridis marked as the active one.
:width: 488px

The colormap menu, open. The active palette is marked, and the heading above
the bar always names it — `Color scale (Viridis)` — so you can read the current
palette without opening the menu.
```

Practical guidance:
- Prefer **Viridis** / **Cividis** for scientific readability (especially colorblind-friendly workflows).
- A result of Compute whose sign says something opens in **Coolwarm**, 0 in its
  middle: an activity, a module score or a mean z-score, the cell cycle's two
  scores, a condition's log fold change. Every other field opens in Viridis. The
  palette you choose stays, for that field in that view.
- Use diverging palettes (e.g., **RdBu**) only when your values have a meaningful “center” (like 0).
  A diverging palette (Coolwarm, Blue-Red, Spectral, RdYlBu, RdBu, PiYG,
  PRGn, BrBG, Seismic) on a linear scale whose range spans 0 is **centered at
  0**: the scale runs from −m to m, m the larger of |minimum| and |maximum|,
  so 0 is drawn in its neutral middle (z-scores, scores, fold changes). The
  legend says *Centered at 0* under the bar, and exported figures note it
  under theirs. Where the numbers compare two conditions, the two ends say whose cells are
  more there: *more control … more stimulated*. Over data of one sign, or with a sequential palette, the scale
  spans the data's own range.

(gray-for-zero)=
### Gray for zero

**Gray for zero** sits above **Log color scale**, with an (i) that explains
it. It is shown for a gene with no negative value (a scaled layer has none of
this, nor has an obs field: a zero there is a value).

- **On** (the default: most cells of most genes are 0 and would hide the few
  that express the gene): the cells where the gene is 0 are drawn in a gray made from the
  background (a step darker than a light one, a step lighter than a dark one;
  over a tissue's image, a step from the image's own color), beneath the cells
  that express it, so the colors show only where the gene is expressed.
- **Off**: a gene's 0 is a value like any other and is drawn in the color
  scale's lowest color.
- On a **log scale** a 0 has no logarithm and is gray either way; the switch is
  then grayed out and says so on hover.

**The color scale starts later while the zeros are gray.** A cell with a little
of the gene should be easier to see than a cell with none. So on a background
where the first colors of a scale are fainter than the gray, the scale starts at
its first color that stands out more: Magma and Viridis a little above their
darkest on a dark background, Reds and Blues past their palest pink and blue on
a light one. The numbers, the ticks and the range do not change, only the
color the lowest value is drawn in, and the color bar shows the colors as drawn.
A figure on a paper of its own starts its scale for that paper, so on white it
can start elsewhere than on a dark screen.

With Gray for zero off, and for every field where 0 is a value as any other (a
score, a percentage, a signed number), the scale is whole. So it is in a dot
plot, a heatmap and every other plot of an analysis, which have a color bar of
their own.

Two things stay as they are. The *end* of a scale is never moved, so Viridis'
yellow is faint on a light background while the cells are drawn very small
(choose another palette, or a larger point size). And a diverging palette is
pale in its middle, where a value means neither of its two sides.

It is per field, like the log scale and Rescale to range: each gene keeps its
own setting, kept views and multiview keep the setting of the view it was set
in, and a `.cellucid-session` saves it (when it differs from the gene's
default). Everything that
draws the coloring follows it: 2D and 3D, smoke, kept and compared views,
the cell info card's swatch, and exported figures (PNG, SVG, PDF and hybrid). A
figure whose zeros are gray says **Gray: 0** under its color bar (with a gene
sample, **Faded: not read · gray: 0**).

### Log scale toggle

**Log color scale** changes the color mapping to log10 for positive values.
It is on from the start for a gene shown as raw counts (the legend says
**Values: raw counts**), whose few highest cells would leave every other one in
the scale's darkest colors, and off for every other field. One click turns it
off, and what you set stays with the gene; **Normalize + log** shows other
values, and those are colored on a linear scale.

Notes:
- Zeros, negatives, and missing values render as neutral “None” gray.
- Log scale affects coloring only; filtering remains in original units. With
  **Rescale to range** on, a slider range that holds no positive
  value simply draws its cells gray; the range filter still applies.

### Rescale to range

**Rescale to range** controls whether the colormap spans:
- the full data range (Off), or
- your current slider range (On).

On is best for bringing out contrast in a filtered subset; Off is best for consistent cross-view comparisons.
A color range that an agent, a notebook or an R session sets turns it on.

---

## Filtering controls inside the continuous legend

Under **Visible range** you’ll see:
- **Live filtering** toggle
- **Minimum** and **Maximum**, each on one row: its label, a slider and a
  number box, the two rows aligned in columns. Type an exact bound, or drag
  (thousandths of the range; log-spaced on a log color scale). Only the bound
  you change moves. The box shows the bound in as many figures as fit it (at
  most seven characters: `5.65685` of 5.656854249492381, `1.23e11`), never cut
  off; hovering it shows the exact bound applied, and a bound you type is
  applied exactly as typed.
- **Reset**, and **Filter** beside it while Live filtering is off

Behavior summary:
- With Live filtering on, visibility updates as you drag sliders, and there is
  no **Filter** button: there would be nothing for it to do.
- With Live filtering off, **Filter** appears: you drag first, then click
  Filter to apply.
- Reset works in both states and restores the full numeric range for that field.

Filtering notes:
- `Live filtering` starts `On`. Turned off, it stays off for the page — for
  every numeric field and gene, every view and palette — until you turn it
  on again or reload the page. It is a way of working rather than something
  shown, so a `.cellucid-session` does not save it.
- Missing (`NaN`) values are excluded when a numeric filter is active.
- These filters appear in the **Filters** box and (for obs fields) stack with other obs filters.

The complete filter inventory is in
{doc}`../e_filtering/04_common_filter_types_document_every_filter_the_ui_exposes`.

---

## Extra controls in the Legend section

### Outlier filter

When the active field is a categorical field of the file, you’ll see, below
the categories:
- the **Outlier filter**: until a latent space is chosen, only its label,
  its (i) and one **Choose latent space** button; then the slider, with at
  most one short line under it saying what its first use reads (for example
  "First use reads X_scVI (12 MB).") or, while that read runs, a progress bar
  and **Cancel**

See {doc}`03_color_by_behavior` for semantics and edge cases.

### Centroids (categorical fields only)

When the active field is categorical, you’ll also see, side by side under the
**Legend** heading:
- **Show centroids**
- **Show labels**, and while they are shown **Label size** (8 to 40 px)

These controls toggle additional overlays that summarize categories in the embedding.

```{figure} ../../../_static/screenshots/web_app/window-centroids-and-labels.png
:alt: The Pancreas embedding colored by clusters with Show centroids and Show labels both ticked, so each cluster carries a marker at its center with its category name printed on it.
:width: 1440px

**Show centroids** puts a marker at each category's center; **Show labels**
prints its name there. Together they turn a color legend you have to
cross-reference into a picture you can read directly — which is usually what
you want in a figure.
```

No label lies on another. A label that would moves aside, as little as it can, and
a thin line leads to its cells when it stands away from them; the category with
more cells is placed first. A label with no room waits until you zoom in or make
the labels smaller. A name longer than about 45 letters, or than half of a small
view, is cut where it is like the others; the legend has it whole. The labels find their places when the view comes to rest:
while you turn or drag it each stays beside its cells, and then on the side it
stood on where it still fits. A figure places its labels the same way at its own
size, so there they may stand elsewhere.

**Label size** is one size for the labels of every view: enlarge them for a
projector or a lecture hall. A figure's labels follow it, from 6 pt at 11 px, while
its **Auto text** is on. A session and the history keep it, and `label-size` sets
it from Python, R or an agent (`viewer.setting_set(setting="label-size", value=24)`).

A marker is shaded as the view's cells are: in 2D and 1D, where cells are flat,
a disc of its category's legend color in a thin outline; in 3D, a lit sphere. A
figure draws the same marker in every format.

Where the centers come from:
- a dataset's own categorical fields get each category's center computed in
  the browser from its codes and the cells' positions, once per embedding the
  first time a view draws it, and cached on the field;
- a field you create — with `Create categorical`, by merging or deleting a
  category, by duplicating a field — gets each category's center as the plain
  mean of its cells' positions in the embedding the view draws. Centers are
  computed when the field is made, for every embedding already loaded; an
  embedding loaded later gets its centers the first time a view draws the
  field on it. Merging
  or deleting its categories recomputes them, and a saved session stores the
  field's codes, from which its centers come back exactly where they were.

Notes for multiview users:
- centroid visibility is tracked per view, so different snapshots can show/hide centroids independently.

Notes on counts:
- a category no cell belongs to has no center, so it gets no marker and no
  label: a field whose category list is far longer than the categories its
  cells use draws only the ones they use. A category that gains its first
  cell (a merge, a rebuilt consensus column) gets its centroid then;
- a centroid disappears when its category has no visible cells left, so
  centroids follow your filters rather than the raw data.

---

## Optional variant: legend behavior in Community Annotation voting mode

If community annotation voting is enabled for the current categorical field:
- category labels become clickable to open a voting modal,
- rename/merge/delete label tools are disabled (to keep votes stable),
- additional per-category summary lines can appear (consensus suggestions),
- a small `◉` button can appear to quickly create/remove a highlight for that category. It highlights the category's currently visible cells, so it is disabled while the category has none (for example while its checkbox is cleared).

If you don’t use Community Annotation, you can ignore this.

---

## Next steps

- For selection/rename/delete/restore behavior around fields, read {doc}`02_field_selector_ux`.
- For a symptom-driven debug guide, read {doc}`05_troubleshooting_fields_legends`.
