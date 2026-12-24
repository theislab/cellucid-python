# Cell info

**Audience:** everyone  
**Time:** 2 minutes  
**What you'll learn:**
- How to see the values of the cell under the pointer
- What the card shows, in one view and in a grid of views
- Why it stays fast on millions of cells

---

## Turning it on

**Show cell info** is in **Coloring & filtering**, between **Legend** and
**Filters**. It is on by default; untick it to turn the card off. A
saved session remembers it.

Rest the pointer on a cell and a card appears beside it. Move to
another cell and the card follows. Move off the cells, or start moving the
camera, and it goes away.

On a touch screen, press and hold a cell for about half a second. The card
stays until your next touch, so a quick tap still selects or moves the camera
as before.

## What the card shows

From top to bottom:

- **The value the view is colored by**, beside a dot in the cell's own color.
  For a category it is the category label; for a gene or a numeric field it
  is the number, to six significant figures (a count up to 999,999 is
  written whole). The field's name is under it; a gene's carries the units of
  its values when they are not as stored (`Ins1 · log1p(norm.)`: Data mapping ›
  Expression values).
- **What a model said of the cell**, where the view is colored by cell types a model
  predicted ({ref}`compute-celltypist`): the cell's own label, how sure the model is,
  and what came next: `Predicted: Tcm/Naive helper T cells · 0.93, then Treg · 0.21`. The
  category above it may be another one: it is the label the cell's cluster voted for. Once
  you rename or merge a label the labels are yours, and the line goes.
- **Where that value sits on the color scale**, for a numeric field or a
  gene: the active color map with a marker at the cell's value and the scale's
  ends below it. A log color scale is placed on the log axis.
- **How many cells of that category are visible in the view**, for a
  categorical field: exactly the cells that selecting the category there would
  pick, so filters, hidden categories and the outlier filter are all taken into
  account. In a grid of views, the name of the view the pointer is over.
- **The cell's other categories**, only when **Show recent fields** (under
  **Show cell info**) is ticked: every other categorical field that is
  already loaded, each with its color dot. A cell with no value for a field
  shows *Missing*, the word the legend and the filters use, for a category
  and for a number alike (never `NaN`); a category with no name shows as
  *(empty)* or *(blank)*, quietly. When there are more fields than the window is tall, the card
  adds columns; only when even the window's full width is used up does it name
  how many more fields there are instead of showing them.

Each view of a grid is read on its own terms: the card describes the field and
colors of the view under the pointer, which may differ from the view you are
editing. Hidden cells (filtered out, or outside the current level of detail) are
never picked.

## Cost on large datasets

The card is designed to cost nothing you can see, even on millions of cells:

- **It downloads nothing.** It reads only fields that are already in
  memory. A field that is not loaded is not shown, rather than fetched. What a
  model said of the cells is the one thing it asks for: short columns this browser
  computed and keeps, read once, when the page is idle.
- **It never redraws the plot.** The card is a page element moved over the
  canvas; the scene is not rendered again for it.
- **A lookup only when the pointer rests.** Moving the pointer only records
  where it is; the cell is looked up once the pointer has been still for about
  60 ms, like a tooltip. Sweeping across the plot does no work at all, so frame
  times while moving are the same with the card on or off.
- **Nothing while the camera moves.** During a drag, a touch gesture, a held
  navigation key, inertia or a zoom that is still easing, there is no lookup
  and no card. It returns when the camera settles.
- **The index is built in the background.** On a view of 250,000 cells or
  more the lookup walks a spatial index. It is built in a worker, off the main
  thread, so the page never pauses for it. The first hover starts it (as a
  click does) and the card reads *Preparing cell lookup…* until it is ready,
  then names the cell under the pointer without another move.
  Level of detail, frustum culling and the selection tools use the same index.
  The worker receives the positions in slices, so the page never holds a second
  full copy of them, at any size. On a smaller view the lookup scans its cells
  directly and nothing is built.
- **Counts are made in idle time.** The per-category count is one pass over the
  view's cells (about 25 ms at ten million), run when the page is idle rather
  than on a hover, and kept until that view's coloring or visibility changes.
  The number appears on the card a moment after the card itself.

See {doc}`../n_benchmarking_performance/02_performance_considerations_what_gets_slow_and_why`
for what does make a large view slow.
