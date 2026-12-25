# Selection tools (Same category, Neighbors, Within radius, Lasso, Box)

A selection tool builds a **temporary selection**: cells you have picked but
not saved. **Confirm** saves it as a highlight group on the active highlight
page. This page says which tool to use, how a selection is made, and what each
tool does.

## At A Glance

**Audience**
- Wet lab / beginner: read [Tool overview](#tool-overview-choose-quickly) and [How a selection is made](#universal-rules-apply-to-all-tools), then the tool you need.
- Computational users: the exact set operations, the 2D and 3D differences, and what each tool costs.

**Time**
- ~15 minutes

**Prerequisites**
- A dataset loaded with at least one embedding shown (while no view shows
  one, Select mode is off and says why; compute one with
  {doc}`../h_analysis/14_compute_methods`)
- For **Neighbors**: a neighbor graph in the dataset

---

## Tool overview (choose quickly)

The five **Tool** buttons, in the order the panel shows them:

| Tool | Gesture | Best for | In 3D | Needs |
|---|---|---|---|---|
| **Same category** | Click a cell; on a numeric field, drag up or down | All cells like this one: the same category, or a range of values | The same | A view colored by a field |
| **Neighbors** | Press a cell and drag up | Growing along the neighbor graph (KNN) from one cell | The same: it follows the graph, not the picture | A neighbor graph in the dataset |
| **Within radius** | Press a cell and drag outward | A local blob around one cell | A sphere | Nothing |
| **Lasso** | Draw around cells | Any shape you can see | Takes everything behind the shape too; rotate and draw again | Nothing |
| **Box** | Drag from corner to corner | A rectangle, or drawing by keys | As Lasso | Nothing |

Hold `Alt` for each gesture, or turn on **Select mode** (below). A plain drag
always turns the camera, whichever tool is chosen.

---

## Universal rules (apply to all tools)

### The keys

| Hold | What the gesture does to the selection in progress |
|---|---|
| `Alt` | **Intersect**: keep only the cells in both. With no cell selected, it starts the selection |
| `Shift+Alt` | **Add** |
| `Ctrl+Alt` or `Cmd+Alt` | **Subtract** |

One exception: with **Same category** on a categorical field, `Alt` **replaces**
the selection. Intersecting "category A" with "category B" is empty, which is
never what you want.

Without an `Alt` key (a touch screen), turn on **Select mode**: a one-finger tap
or drag makes the same gestures, and its **Intersect / Add / Subtract** buttons
stand in for the keys. Two fingers still zoom and pan ({ref}`select-mode`).

`Esc` cancels a selection in progress.

### Build it in steps, then confirm

Each gesture is one step, and the line under the **Tool** buttons counts the
cells (`Step 1: 826 cells`). Below it:

- **Confirm** saves the selection as **one new highlight group**. Finish adding
  and subtracting first; confirming twice makes two groups.
- **Undo** and **Redo** go back and forward through the steps. There is no limit
  on their number: the oldest are dropped only when the steps together
  outgrow a share of the device's memory.
- **Cancel** discards the selection.

The **selection bar** on the plot shows the same count with **Undo**, **Cancel**
and **Confirm** ({ref}`selection-bar`).

You can change tools in the middle: take a category with **Same category**, cut
a corner off with **Lasso**, add a blob with **Within radius**, then confirm.
The selection stays; the steps you can undo start again with the new tool
(**Lasso** and **Box** share one list).

### Only cells a filter leaves can be selected

A cell filtered out of the view cannot be picked by any tool. It can still
belong to a group you made earlier.

Nothing else limits a gesture. On a large dataset with **Level of detail** on, a
zoomed-out view draws only some of the cells, and a gesture still takes the
undrawn ones, so a group can hold more cells than the dots you drew around. One
exception: the cell you press to *start* Same category, Neighbors or Within
radius must be drawn. If a press finds no cell, zoom in.

### Multi-view behavior

In a grid of views a gesture belongs to the panel you press: it reads that
panel's field, its filters and its cells, even when another view has the focus,
and the focus does not move. The part of a lasso that strays into a neighboring
panel, or under the sidebar, selects nothing there.

### A gesture that selects nothing says why

It writes one line under the **Tool** buttons: the click hit no cell, the panel
is colored by no field, the mouse was released outside the plot, or the
selection did not change. Such a gesture is no step, and your selection stays as
it was. Every message, with what to do: {doc}`06_troubleshooting_highlighting`.

Release the mouse over the plot. A gesture released over the sidebar, a
notification or outside the window is dropped on purpose, since it would select
cells you cannot see.

---

## Same category

Selects the cells like the one you click, on the field the view is colored by:
the field its legend shows.

- **On a categorical field**, a click selects all visible cells of the clicked
  cell's category.
- **On a numeric field or a gene**, a click selects a small range around the
  clicked value, and a drag up or down widens or narrows it. A label shows the
  range while you drag.

While `Alt` is held (or Select mode is on), the pointer shows what a press would
do in the panel under it: a cell cursor over a categorical field, a vertical
resize cursor over a continuous one, a not-allowed cursor over a panel with no
field.

```{figure} ../../../_static/screenshots/highlighting_selection/select-category-by-click.png
:alt: The Same category tool after Alt+click on a cell of the green Beta arm: all 591 Beta cells are drawn in the highlight color, a tooltip by the pointer names Beta, 591 cells and cell_type, and the panel reads Step 1: 591 cells with the help line "Alt to replace, Shift+Alt to add, Ctrl+Alt to subtract" above the Confirm, undo, redo and Cancel controls.
:width: 1440px

One `Alt+click` on one cell, and every visible cell sharing its `cell_type`
becomes the candidate set — including cells nowhere near the pointer. The count
in the step readout (`591`) is the candidate set; `No cells highlighted` below
it is still true, because nothing has been confirmed.
```

If it selects fewer cells than you expect, filters are hiding some of the
category: turn them off first to take all of it. If the panel says *Color by a
field first*, choose a field under **Coloring & filtering**.

---

## Neighbors

Grows a selection from one cell along the dataset's neighbor graph (KNN, the
k-nearest-neighbor graph), so it follows the shape of the data instead of
filling a disc.

Press a cell and drag up. The further you drag, the more steps through the graph:
0 is the cell alone, 1 adds its neighbors, 2 their neighbors. The label beside
the circle names the step (`3°`), and so does the line under the buttons
(`Step 1: 90 cells (2° neighbors)`). A selection can grow very quickly.

```{figure} ../../../_static/screenshots/highlighting_selection/drag-knn-degree.png
:alt: The Neighbors tool mid-drag from the same seed cell, dragged upward by the same distance: a small dashed circle labeled 3° around the seed, and the highlighted cells spreading through the left lobe along the neighbor graph rather than filling a disc, with the pointer pressed above the seed.
:width: 1440px

The same first cell and the same drag distance as the **Within radius** picture below,
dragged upward, and a visibly different result: the selection follows the neighbor
graph, so it grows along the manifold rather than filling a disc.
```

**The graph.** Choosing **Neighbors** reads the dataset's graph
(`obsp['connectivities']`) under a *Read the neighbor graph* notification. A
press before it is ready selects nothing; press again once it is. If the dataset
holds no graph, a notification says *This dataset has no neighbor graph, so
Neighbors cannot select; use Within radius or Lasso.* Compute one
({doc}`../h_analysis/14_compute_methods`), or write the dataset again with its
connectivities.

**Filters cut the graph.** A filtered-out cell is not walked through, so a
filter can change which neighbors are reached.

**What it costs.** Each step reads the neighbors of the cells the last one
reached, so the tool holds no memory per cell of the dataset. On a local file a
step takes a few milliseconds; over a link the first visit to a region waits for
its bytes. If the file can no longer be read, the drag stops with *Neighbors
stopped selecting: the neighbor graph could not be read*.

---

## Within radius

Selects every cell within a distance of the cell you press. Drag outward to
widen the radius: a dashed circle shows it. The distance is measured in the
embedding's own coordinates, so in 3D the selection is a sphere, and zooming
changes how far you drag for the same radius.

```{figure} ../../../_static/screenshots/highlighting_selection/drag-proximity-radius.png
:alt: The Within radius tool mid-drag on the 2D embedding: a dashed circle centered on a dot at the seed cell in the left lobe, the cells inside it drawn in the highlight color, and the pointer pressed inside the circle, below and to the right of the seed.
:width: 1440px

Mid-drag. The dashed circle is the current radius and the dot at its center is
the seeded cell. Note that the panel shows no step yet: the tool publishes its
step on release, not while you drag.
```

**If you press empty space** with nothing selected, there is no center and
nothing starts. With a selection in progress, the center is the place you
pressed, at the depth of that selection, so you can add or cut a blob in 3D
without hitting a cell. The blob is centered on your pointer, not on the
selection.

**What it costs.** The distances are measured once, when you press. After that
each move tests only the cells between the old radius and the new one.

---

## Lasso

Selects the cells inside a shape you draw. You need not close it: releasing the
mouse does. While you draw, the cells shown as selected are exactly what a
release would give with the keys you hold.

```{figure} ../../../_static/screenshots/highlighting_selection/01-draw-lasso.png
:alt: The 2D planar Pancreas embedding mid-lasso: Alt is held, the pointer is pressed at the end of a dotted path drawn most of the way round the upper part of the left lobe, and the cells the path already encloses are drawn in the highlight color and the others pale, while the panel shows no step yet.
:width: 1440px

Mid-draw. The path does not have to be closed by hand — releasing closes it. The
cells already repainted inside the path are the **preview**: the exact set the
release would commit under the modifier currently held.
```

```{figure} ../../../_static/screenshots/highlighting_selection/02-review-lasso-step.png
:alt: The Highlighting panel after the lasso was released, showing the step readout "Step 1: 826 cells" with the help line "Alt to intersect, Shift+Alt to add, Ctrl+Alt to subtract", and the ringed Confirm, undo, redo and Cancel step controls with the pointer on Confirm; the page tab still reads Page 1 (0) and the list still reads "No cells highlighted".
:width: 532px

`Step 1: 826 cells`, then **Confirm**, undo (`↩`), redo (`↪`) and **Cancel**.
Undo reaches every earlier step: the oldest steps are dropped only when the
recorded selections together outgrow a share of the device's memory. Redo is
grayed out until you have used undo at least once.
```

**In 3D a lasso takes everything behind the shape too**, because many cells at
different depths fall inside one outline on the screen. To take a true 3D region:

1. Lasso it from one angle.
2. Turn the camera a good way round.
3. Lasso it again with `Alt`, which keeps only the cells in both.
4. Repeat until only the region is left.

**What it costs.** The cells are projected onto the screen once, when you press.
After that each move tests only the cells near the new piece of line, so the
preview follows however long the line is. On a very large dataset the preview
appears a moment after you start; releasing earlier still selects exactly the
enclosed cells.

---

## Box

Selects the cells inside a rectangle you drag from one corner to the opposite
one. It is a lasso in the shape of a box: the same cells, the same steps and the
same behavior in 3D. A drag of only a few pixels is a click and selects nothing.

**By keys.** Box is the one tool you can use without a mouse. Choose **Box** and
focus the plot (`Tab` to it):

| Press | What happens |
|---|---|
| `Enter` | A box starts at the center of the focused view (`Shift+Enter` to add, `Ctrl+Enter` to subtract) |
| The arrow keys | Its other corner moves (with `Shift`, in larger steps) |
| `Enter` again | The cells inside are selected |
| `Esc`, `Tab` or a click on the plot | The box is dropped |

Bring a region to the center first with the camera's keys (`W` `A` `S` `D`).

**By the agent.** The in-app agent can draw a box on a picture it took of a view;
its cells become a group named **Box** ({doc}`../g_agents/01_chat_bar`).

---

## “I selected cells — now what?”

Click **Confirm**. A new group appears in the list of the active page, named for
its category or for the tool that made it.

```{figure} ../../../_static/screenshots/highlighting_selection/03-confirm-lasso-group.png
:alt: The Highlighting panel after Confirm: the page tab reads Page 1 826, and the ringed group list shows the summary "826 cells highlighted", CSV, .h5ad and Clear buttons, and one group row labeled "Lasso" with a checkbox, its count 826 and a remove control.
:width: 532px

After **Confirm**. The group is named for the tool that made it, `Lasso`, and
its live membership count stands in a column of its own beside the name. Groups cannot be renamed or recolored; see
{doc}`03_highlight_ui`.
```

- To keep a rough version while you refine, confirm it, go on, and confirm again.
  The checkbox of each group turns it on and off.
- To compare two ideas, make each on its own highlight page and switch between
  the pages.

Both are in {doc}`03_highlight_ui`.

---

## Related pages
- {doc}`01_highlight_mental_model`
- {doc}`03_highlight_ui`
- {doc}`04_selection_synchronization`
- {doc}`05_edge_cases_highlighting`
- {doc}`06_troubleshooting_highlighting`
