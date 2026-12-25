# Verified highlighting captures

Every image below was captured from the running web app against the
**Pancreatic endocrinogenesis (scVelo)** sample (3,696 cells), colored by
`cell_type`, at a 1440×1000 viewport with a device pixel ratio of 2, in the
light theme. Each one is a named scenario in `docs/_tooling/screenshots/`
(`highlighting-…` in `scenarios.mjs`) and can be regenerated and re-verified
byte for byte with `node capture.mjs check`. The selection gestures are real
gestures: `Alt` held while the mouse presses, drags and releases over the plot.
The pointer glyph marks where the pointer was and whether the button was down,
and every gesture is checked against the step readout the panel wrote for it,
so nothing here is a mock-up.

The 2D embedding is shown in **Planar** navigation because a flat projection
makes the geometry of a gesture legible. Everything on this page behaves the
same way in 1D and 3D; the 3D-specific caveats are in
{doc}`02_selection_tools_document_each_tool`, and the two-panel capture below is
taken in 3D.

## The toolbelt

```{figure} ../../../_static/screenshots/highlighting_selection/choose-highlight-mode.png
:alt: The Highlighting panel before anything is selected: the Selection (i) and the five Tool buttons — Same category (active), Neighbors, Within radius, Lasso and Box — ringed, with the pointer on Lasso, and the line that says the active one's gesture under them; the Select mode switch, off; Highlights with one page tab reading Page 1 (0), the empty list reading No cells highlighted, and Tint the other cells, on; and the collapsed Create categorical.
:width: 532px

The **Highlighting** accordion before anything is selected. Five tools (the
**Selection** (i) describes each); the **Select mode** switch, which stands in
for a held `Alt` on a touch screen ({ref}`select-mode`); one page tab reading
`Page 1 (0)`; and `No cells highlighted`. **Clear** is not drawn at all
while the page is empty.
```

## One lasso, start to finish

```{figure} ../../../_static/screenshots/highlighting_selection/01-draw-lasso.png
:alt: The 2D planar Pancreas embedding mid-lasso: Alt is held, the pointer is pressed at the end of a dotted path drawn most of the way round the upper part of the left lobe, and the cells the path already encloses are drawn in the highlight color and the others pale, while the panel shows no step yet.
:width: 1440px

**Step 1 — draw.** `Alt` is held and the button is down. The enclosed cells are
already repainted in the highlight color: that is the *preview*, which shows
the set a release would commit under the modifier you are holding. The path
does not have to be closed by hand — releasing closes it.
```

```{figure} ../../../_static/screenshots/highlighting_selection/02-review-lasso-step.png
:alt: The Highlighting panel after the lasso was released, showing the step readout "Step 1: 826 cells" with the help line "Alt to intersect, Shift+Alt to add, Ctrl+Alt to subtract", and the ringed Confirm, undo, redo and Cancel step controls with the pointer on Confirm; the page tab still reads Page 1 (0) and the list still reads "No cells highlighted".
:width: 532px

**Step 2 — read the step.** Releasing over the plot records a step. The readout
names the step number and the candidate count; the step controls appear beneath
it. Nothing is stored yet — `Page 1 (0)` and `No cells highlighted` are still
true.
```

```{figure} ../../../_static/screenshots/highlighting_selection/03-confirm-lasso-group.png
:alt: The Highlighting panel after Confirm: the page tab reads Page 1 826, and the ringed group list shows the summary "826 cells highlighted", CSV, .h5ad and Clear buttons, and one group row labeled "Lasso" with a checkbox, its count 826 and a remove control.
:width: 532px

**Step 3 — confirm.** **Confirm** turns the candidate set into one group on the
active page. The page tab, the summary line and the group row now all carry the
same count, and **CSV**, **.h5ad** and **Clear** have appeared.
```

```{figure} ../../../_static/screenshots/highlighting_selection/04-view-highlighted-cells.png
:alt: The whole window after confirming the lasso group: the 826 enclosed cells in the upper part of the left lobe are drawn in the highlight color, and the Highlighting panel reports 826 cells highlighted with one Lasso group.
:width: 1440px

**Step 4 — the result.** The group survives everything that is not a filter:
change the colored field, move the camera, switch embedding, and these 826
cells stay members.
```

## Same category, Within radius and Neighbors

```{figure} ../../../_static/screenshots/highlighting_selection/select-category-by-click.png
:alt: The Same category tool after Alt+click on a cell of the green Beta arm: all 591 Beta cells are drawn in the highlight color, a tooltip by the pointer names Beta, 591 cells and cell_type, and the panel reads Step 1: 591 cells with the help line "Alt to replace, Shift+Alt to add, Ctrl+Alt to subtract" above the Confirm, undo, redo and Cancel controls.
:width: 1440px

**Same category.** One `Alt+click` on one cell selected all 591 visible cells
of that cell's `cell_type` category, `Beta` — including the ones far from the
pointer. The help line changes to *Alt to replace* on a categorical field,
because intersecting one category with another is almost always empty.
```

```{figure} ../../../_static/screenshots/highlighting_selection/drag-proximity-radius.png
:alt: The Within radius tool mid-drag on the 2D embedding: a dashed circle centered on a dot at the seed cell in the left lobe, the cells inside it drawn in the highlight color, and the pointer pressed inside the circle, below and to the right of the seed.
:width: 1440px

**Within radius.** The dashed circle is the radius in *embedding* space, not
screen space; the small dot at its center is the seeded cell. In 3D the same
gesture is a sphere. The step readout appears only on release, so mid-drag the
panel shows no step yet.
```

```{figure} ../../../_static/screenshots/highlighting_selection/drag-knn-degree.png
:alt: The Neighbors tool mid-drag from the same seed cell, dragged upward by the same distance: a small dashed circle labeled 3° around the seed, and the highlighted cells spreading through the left lobe along the neighbor graph rather than filling a disc, with the pointer pressed above the seed.
:width: 1440px

**Neighbors.** The same first cell and the same drag distance as the picture
above, dragged upward. Compare the shape: the selection follows the
neighbor graph, so it spreads along the manifold instead of filling a disc.
Drag distance sets the degree in whole steps, and the label beside the dashed
circle (`3°`) names the degree reached.
```

## Two pages

```{figure} ../../../_static/screenshots/highlighting_selection/compare-highlight-pages.png
:alt: The Highlighting panel with two page tabs ringed — Page 1 with a blue swatch carrying 826, and the active Page 2 with a red swatch carrying 267, each with a combine (⋈) and a delete (×) control — the list reading 267 cells highlighted above CSV, .h5ad and Clear buttons and one group row, Within radius, with its count 267, and the pointer on the button that adds another page.
:width: 534px

Pages are alternative workspaces. Each carries its own color, its own count and
its own group list; only the active one is rendered. The `⋈` control on a tab
combines it with another page by intersection or union.
```

```{figure} ../../../_static/screenshots/highlighting_selection/share-highlight-across-views.png
:alt: Two 3D panels of the same dataset side by side with the sidebar closed, each under a title chip (1 · UMAP 3D · cell_type, 2 · UMAP 3D · cell_type): the left panel at its default camera, the right panel zoomed out and rotated; the cells confirmed by one lasso drawn in the left panel are drawn in the highlight color in both.
:width: 1440px

Highlight membership is one list for the whole dataset, so both panels draw the
same members. What each panel draws is still its own business: a cell a panel is
filtering out is not highlighted there. See
{doc}`04_selection_synchronization`.
```

## What the app says when a gesture fails

```{figure} ../../../_static/screenshots/highlighting_selection/read-missed-click-notice.png
:alt: An Alt+click of the Within radius tool on empty space: the pointer is pressed above the embedding where no cell is drawn, and the ringed line in the Highlighting panel, under the tool buttons, reads "That click did not land on a cell, so there is nothing to select. Zoom in or raise Point size to make cells easier to hit: only the cells the viewer is currently drawing can be clicked."
:width: 1440px

A click that hits nothing says so, in one line, under the **Tool**
buttons. That line is the only place these messages appear — no toast, no
history. The full list is in {doc}`06_troubleshooting_highlighting`.
```

```{figure} ../../../_static/screenshots/highlighting_selection/read-no-active-field-notice.png
:alt: The Highlighting panel with the Same category tool chosen and no field colored, and the Selection (i) tip open, its first line ringed: "Color by a field first (Coloring & filtering), then Alt+click a cell."
:width: 760px

With no colored field, **Same category** has no rule to apply, so the
**Selection** (i) leads with an instruction instead of the usual invitation.
```

```{figure} ../../../_static/screenshots/highlighting_selection/read-annotation-step.png
:alt: The Highlighting panel after an Alt+click on a Beta cell with Same category, with the ringed step readout "Step 1: 591 cells" and the help line "Alt to replace, Shift+Alt to add, Ctrl+Alt to subtract" above Confirm, undo, redo and Cancel.
:width: 532px

The help line under the step readout is tool-specific *and* field-specific. Read
it before you press a modifier: it is the only place the app tells you that
`Alt` means **replace** here and **intersect** everywhere else.
```

## A named page

```{figure} ../../../_static/screenshots/highlighting_selection/highlighting-selected-page.png
:alt: The Highlighting panel with one page renamed "Left lobe" carrying 826 cells, the summary "826 cells highlighted" above CSV, .h5ad and Clear buttons, and one group row labeled "Lasso" with its count 826.
:width: 532px

The confirmed lasso group from above, on a page renamed by double-clicking its
tab. Highlighted cells are stored on a named page, and that page is the explicit
group later analysis and session workflows use. The Python guide reuses this
capture.
```
