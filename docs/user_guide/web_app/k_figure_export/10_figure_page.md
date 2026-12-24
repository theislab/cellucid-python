# The figure page: panels of one figure

**Audience:** everyone who puts several plots into one figure of a paper  
**Time:** 5–10 minutes  
**What you’ll learn:**
- What the figure page is and what a panel keeps
- How to make one in its window, with an agent, from a notebook or from R
- How it is laid out, saved and written to a file
- What "out of date" means for a panel

**Prerequisites:**
- A dataset loaded

---

## What it is

A paper's figure is rarely one plot. The **figure page** holds several of them
at the size they are printed: views, the plots of **Analysis**, the
diagnostics of **Compute** and lines of text, in rows, lettered **a**, **b**,
**c**, and written as **one file**. Nothing is left to do in a drawing program
but what you want to do there.

A dataset has one figure page. It is part of the state: every change of it is
a step you can undo, and a session you save holds it with its pictures.

## A panel keeps its picture

A panel is drawn when you add it, and stays as it was. Color the view by
something else, run the analysis again, close it: the panel does not move. So
one view, colored five ways, makes five panels.

What it shows is taken with it: when its place on the page changes size, it is
drawn again **at that size, of the same data and with the same look**, so its
text stays at its printed size. A page opened from a session has the pictures
but not what they were drawn from, and a smoke cloud is gone once its cells or
its settings change; there a panel is scaled into a narrower place, and the
page says so until you draw it again.

### Out of date

A panel is **out of date** when the data under it is another now: other cells
are open, a field it shows has other values, a category it names was renamed, put in another order or
given another color, the
highlight page it compares or draws highlighted holds other cells, a result it shows, or was
read from, was computed again, or gene values are read differently. The page says which. It never
changes a panel by itself: **Update** draws every such panel again when you want
what is true now. Put the change back and the panel is up to date without it.

Only what the panel shows counts: a new color of a category that is not in it
leaves it up to date. So does another camera, filter, theme or setting, for every
panel: how it looks is yours.

## Make one

1. Show what the first panel is to show, and open **Figure export**. Set its
   text sizes, legend and axes there: they are the panels' too.
2. Press **Add to figure**. The **Figure page** window opens with the view as
   panel **a**.
3. Color the view by something else, or show another one, and press it again.
   For a plot of an analysis or a diagnostic of Compute, press **Expand**
   under the plot, then **Add to figure** under its Export row.
4. Drag the panels where they belong, and press **PNG**, **PDF** or **SVG**.

**Figure page**, beside *Add to figure*, opens the window at any time; what
stands on the page stays when you close it.

### The window

| To | Do |
|---|---|
| Move a panel | Drag it: onto the left or right part of another to stand beside it, onto its upper or lower edge, or below the last row, for a row of its own. A blue line says where it goes; **Esc** gives the drag up |
| Share a row's width | Drag the border between two panels; the readout says both widths |
| Set a row's height | Type it, in millimetres (10 or more), in the box beside the row; empty (*auto*), the row is as high as its plots come. Where the plots come to another height than the one typed, the box shows theirs, and both on hover |
| Draw a panel again, or take it off | Its two buttons, at its upper right corner while you point at it |
| Bring everything up to date | **Update**, there while a panel is out of date |
| Write a text | **Add text**; double-click one to change it. A click elsewhere, or **Ctrl/⌘ Enter**, keeps it; **Esc** leaves it as it was |
| Add a view as it is now | **Add view**; with several views it asks which |
| Choose the page's width and letters | The two menus at the upper right |

By keyboard: on a panel's grip press **Enter**, choose its new place with the
arrow keys, and press **Enter** again; on a border, the arrow keys move it by a
millimetre. On a touch screen a panel is dragged by its grip, so the page
itself still scrolls.

The line under the page says how many panels it has, its printed size,
which are out of date and in which there was no room for every name: a heatmap
of many genes names every second one, a view leaves out the labels of its
smallest groups. Behind its **(i)** stands what to know of each panel, such as
"33 of 65 names fit below the plot". A larger share of the row, a wider page or
fewer genes names them all.

### With an agent, from Python or from R

Ask the agent in the chat bar, or one you connected, for the figure you want:
"put the view by cell type and by CD3E side by side, the dot plot under
them, and save it as an SVG". It uses the same actions as a notebook, and the
window follows what they do:

| | |
|---|---|
| `figure_panel_add` | A view (`view`), an analysis's plot (`analysis`, `in`), a computed result's plot (`result`, `diagnostic`), or a `text`; in a row there is (`row`), or in one of its own |
| `figure_panel_set` | Its share of its row's width (`share`), a text, or `draw` to draw it again |
| `figure_panel_remove` | Takes it off the page |
| `figure_page_set` | The page's `width`, its `letters`, its `rows`, their `heights` and their panels' `shares`; `draw` draws everything out of date again |
| `figure_page_get` | The page: every panel, its size, whether it is out of date, and what to know about its picture |
| `figure_page_export` | Writes the file |

From Python:

```python
viewer.color_by(field={"source": "obs", "key": "cell_type"})
viewer.figure_panel_add(panel="types")
viewer.color_by(field={"source": "var", "key": "CD3E"})
viewer.figure_panel_add(panel="cd3e", row=1)
viewer.figure_panel_add(analysis="dotplot", panel="dots")
viewer.figure_page_set(heights=[50, 70])
viewer.figure_page_export(format="svg")
```

From R:

```r
cellucid_color_by(viewer, field = list(source = "obs", key = "cell_type"))
cellucid_figure_panel_add(viewer, panel = "types")
cellucid_figure_panel_add(viewer, analysis = "dotplot", panel = "dots")
cellucid_figure_page_export(viewer, format = "svg")
```

A view is drawn in the style of the **Figure export** panel: its text sizes,
legend, axes and point style, on white. Its title is left out unless you typed
one. A frame set there by **Fit the cells** is made again around the panel's own
cells, whichever view you pressed it for; one you drew by hand is taken as it is,
and the page says how many of the view's cells it leaves out. A plot is drawn as its own **SVG** button writes it
({doc}`../h_analysis/09_exporting_analysis_results`).

## The layout

- The page is **183 mm** wide, a journal's two columns; 89 mm is one.
- Panels of a row share its width by their `share`: 2 is twice as wide as 1.
  4 mm stand between panels and between rows.
- A row's height is what its pictures are drawn to fit: 60 mm until you say
  another. The row ends with its highest picture, so a view that is narrow
  for its height leaves no blank band. A plot whose names need more room makes
  its row higher; one that needs more width is scaled down, and the page says to
  how much.
- A view with many groups is laid out for its map. Its legend stands where
  **Legend position** puts it while the map keeps half of the width it has
  without one, below the map where only that leaves it so, and else the row grows:
  the map is as large as without a legend, or as high as the legend under it.
  With 68 cell types at 183 mm that is most of a page; hide the legend and show the
  labels for a small panel.
- Letters are 8 pt and bold, in reading order; a text has none. Lower case is
  Nature's way, upper case Cell's and Science's (`letters="upper"`).
- A text is set at 7 pt and broken at its panel's width and at your own line
  breaks.

## The file

- **SVG**: in millimetres, at the page's size. Text is text and lines are
  lines, so a drawing program can change them; the points of a view are one
  image inside it, as in a **Hybrid** SVG ({doc}`03_export_formats_and_renderers`).
  Each panel is one group, named as the panel.
- **PDF**: the same page with its fonts inside, for a manuscript or a journal's
  upload ({ref}`figure-pdf-file`).
- **PNG**: at 150, 300 or 600 dpi, which the file says.

---

## Related pages

- {doc}`02_export_ui_walkthrough`: one view, or a grid of views, as a figure
- {doc}`../h_analysis/09_exporting_analysis_results`: one plot's file
- {doc}`../l_sessions_sharing/index`: saving the page with the state
