# Figure export edge cases

**Audience:** computational users + power users  
**Time:** 10–20 minutes  
**What you’ll learn:**
- Edge cases that commonly break or mislead figure exports
- How to recognize “this export is not trustworthy”
- Practical workarounds for pathological states (0 visible points, huge legends, smoke/fog)

**Prerequisites:**
- A dataset loaded

---

## Data/state edge cases

### Exporting with 0 visible points (all cells filtered out)

What you may see:
- an empty plot region (no points) with the notice "No visible cells" in place of axes,
- the legend and title still render,
- the exported artifact is “valid” but scientifically meaningless unless intentional.

How to handle:
- If you expected points: check filters and visibility first (see {doc}`../e_filtering/index`).
- If this is intentional (e.g., demonstrating a filter failure mode): consider adding an explicit caption note.

### Exporting while the plot is changing

An embedding being read again (a section turned over, a result computed again), a data mapping being applied, a step of
the history being put back, or the browser restoring its graphics: the export waits until the plot is whole and draws it
as it is then. **Cancel export** ends the wait.

### Exporting tiny groups (rare populations, single-cell highlights)

Common failure mode: the “important” points disappear in an optimized export or become visually insignificant.

Best practices:
- Use **Emphasize selection** (mute non-selected points) rather than relying on the rare points being obvious.
- Avoid **Optimized vector** if the exact presence of rare points matters; prefer **Hybrid** or **PNG**.
- Export at a higher DPI, or frame the region (**Frame export**) so single points are larger in the plot, and anti-aliasing is not lost.

### NaN/Inf and invalid values

If positions/colors contain NaN/Inf:
- exact export validation terminates before rendering.

If you see odd axes or missing regions:
- verify your dataset file does not contain NaN/Inf in embeddings,
- try exporting a smaller subset or a different view to isolate the issue.

### Missing/renamed/deleted fields

Exports rely on the **active color-by field** and its legend model.
If the field was renamed/removed:
- a panel with no active field is drawn with no legend (there is nothing to
  explain) and its provenance record carries `field: {key: null, kind: null}`,
- your export may not match what you thought you were exporting.

If the field merely *differs across panels*, nothing is lost: each panel is
drawn with its own legend instead of one shared legend (see
{doc}`02_export_ui_walkthrough`). What changes is the figure-level metadata —
`Color Field` and the filename's color-field segment are omitted, because no
single field describes the figure.

Workarounds:
- confirm the active field immediately before exporting,
- for multiview exports, keep the same field *and* the same hidden categories
  across panels when you want one shared legend instead of per-panel legends,
- give the grid enough size for its panel legends, or the figure comes out
  larger than the size you typed: a panel legend is never dropped or cut, and
  one wider than its plot (or every one, when beside their plots they would
  not fit the size) stands below it.

---

## Scale edge cases (big dataset, huge legends)

### An export that is simply too large

There are three ceilings, and they fail at different moments.

**The field's own limit.** `W` and `H` take millimetres, at least
**10** (a plot and a line of text), with no largest. A side below that never
starts an export; the box rejects it in place with `Figure width (mm) must be
at least 10.`, or `Figure width (mm) must be a decimal number.` for one that
is not a number.

**The GPU's limit.** The point layer is re-rendered through WebGL at export
resolution, so the *scaled* plot rectangle has to fit in a drawing buffer the
graphics driver will allocate. This is the one that catches people, because the
number that must fit is not the width you typed — it is the plot's width in
inches times the DPI. A 1600 mm plot at 600 DPI asks for 37,795 px, and a
typical limit is 16,384. When it does not fit, the **Export the figure** card
ends red and its (i) reads:

> Figure export 37500×… exceeds this GPU's exact 16384×16384 raster limit.

and, in the rarer case where the buffer is accepted but comes back short:

> Figure export could not allocate the exact …×… WebGL2 drawing buffer.

The limit is the machine's, not Cellucid's, so the same settings can succeed on
one computer and fail on another.

**The browser's canvas limit (PNG).** A PNG is composed on one browser canvas
the size of the whole figure, legend included, at `DPI / 96`. Every browser
refuses a canvas past a side length or an area of its own, lower on a machine
short of memory, and none of them says so. Cellucid asks the browser directly
— it allocates the canvas and checks that a pixel drawn in its far corner is
really there — and refuses the export before anything is rendered when it is
not. When the figure would fit without its legend, the card's (i) reads:

> The legend of 4,000 categories needs a …×… px figure, more than this browser can draw; turn the legend off or show fewer categories.

and otherwise:

> This figure is …×… px, more than this browser can draw; choose a smaller size or a lower DPI.

with the figure's size in device pixels. The legend is never shrunk or cut to fit instead. An
SVG or a PDF is written as text and has no such limit.

**The graphics card's memory.** The graphics card draws the smoke cloud and the
look backgrounds (Atelier, Nebula, Abyss, Aurora) at the figure's own pixels; an
SVG or a PDF holds them as images. One the card has no memory for is refused rather than
left blank:

> The figure's smoke cloud is …×… px, more than this graphics card has memory for; choose a smaller size or a lower DPI.

**What to do.** Lower DPI before lowering the width: 300 DPI is the usual journal
requirement and 600 DPI doubles every dimension for no gain in a raster figure
that is already oversampled. Or export **SVG** or **PDF**, which have no DPI stage and no
raster ceiling for the vector strategies.

### Millions of points (a large vector file)

If you have hundreds of thousands to millions of visible points:
- **Full vector** can become enormous and slow or impossible to open: about 75 MB
  as SVG and 57 MB as PDF for a million points. The Download group says the size
  before you export.

Recommended approach:
- Use **Hybrid** or **PNG**.
- If you need a fully vector file, use **Optimized vector** and explicitly disclose point reduction when appropriate.

### Category explosion (legend overflow)

Categorical legends with hundreds/thousands of categories often produce:
- huge file sizes,
- legends that dominate the layout: every entry is drawn whole, so the legend
  (and the figure) grows to hold them all, and past the browser's canvas limit
  a PNG export is refused (see above).

Strategies:
- Switch legend position to **Bottom**: the legend then fills the plot's width
  and grows downwards instead of sideways.
- Disable legend for the figure and mention in the caption how to interpret colors.
- Reduce categories upstream (merge, filter, or focus on a subset) if scientifically appropriate.

:::{note}
Hiding categories does **not** shrink the legend: hidden categories keep their
entry, marked `(hidden)` with a hollow swatch, so the figure cannot be mistaken
for an unfiltered one. Merging or deleting categories reduces legend size;
hiding them does not.
:::

### Many views/snapshots (multi-panel export too large/slow)

Multi-panel export can become huge when you combine:
- many panels,
- wide figures,
- and high DPI PNG export.

Strategies:
- Export fewer panels at a time.
- Reduce DPI for drafts (150 DPI), then re-export final at 300 DPI.
- Widen the figure only as needed so each panel remains readable (a double column holds a 2 × 2 grid well).
- Remember that panels which disagree each carry their own legend inside their
  cell, which costs plot area (or makes the figure larger) and adds vector
  content per panel. Making the panels agree (same field, same hidden
  categories) collapses them back to one shared legend beside the grid.

---

## Rendering edge cases (smoke/fog/overlays)

### Export blocked: the view contains something the figure cannot

Some things the viewer draws have no representation in an exported figure. When
one of them is on, **Export** does not produce a degraded figure and does not
warn afterwards — it stops before rendering anything and says what is in the
way.

```{figure} ../../../_static/screenshots/figure_export/read-export-blocked-dialog.png
:alt: The Export blocked dialog over the app in Volumetric smoke cloud mode with the download set to SVG in Full vector: "Cellucid will not create an export that differs from the active view", The smoke cloud cannot be drawn as vector circles with its reason, and the Back button.
:width: 1440px

Pressing **Export** in the Volumetric smoke cloud mode with a file of
circles. One heading, one reason per blocker, and **Back** — there is no “export anyway”.
```

The blockers, and what each one wants you to do:

| Blocker | What to do |
|---|---|
| **The smoke cloud cannot be drawn as vector circles** | The view is drawn as a volumetric smoke cloud and the strategy is **Full vector** or **Optimized vector**, which write each cell as a circle. Choose **Hybrid** or **PNG**, which draw the cloud as the screen does, or set `Render mode` to `Points`. |
| **Density ink cannot be drawn as vector circles** | The view is drawn in the `Density ink` shader quality and the strategy is **Full vector** or **Optimized vector**, which write each cell as a circle. Choose **Hybrid** or **PNG**, which draw the ink as the screen does, or another shader quality. |
| **Velocity overlay state unavailable** (whether the vector field is shown cannot be read, so whether to draw its arrows) / **PAGA overlay state unavailable** (the same for the PAGA graph) / **Active viewer background unavailable** | The exporter could not read the state it needs in order to reproduce the view faithfully, so it refuses rather than guessing. Reload before exporting. |

This is a different mechanism from the **Never exported** line in the Labels &
Annotations group. That line names four interaction aids — orbit compass, lasso
and selection radius indicators, multiview panel title chips, projectile sandbox
— which are dropped silently by design because they are aids, not measurements.
A blocker is something that would change what the figure appears to *say*.

### Reference grid

The viewer's **Background** control decides two things at once: the color the
canvas is cleared to, and which reference layer is drawn behind the data: the
matplotlib-style grid box (`Grid (light)` and `Grid (dark)`), the studio floor
and dot surface (`Studio (light)` — the default — and `Studio (dark)`), a
painted look (`Atelier`, `Nebula`, `Abyss` and `Aurora`, light and dark), or
nothing (`White` and `Black`).

A figure starts on white paper with none of it. **Background: Match viewer**
takes both, and **Reference grid** in the Annotations block draws a grid or floor
on another background, or leaves it out of the viewer's.

Exports reproduce that layer. The grid box is drawn as **vector rules** in SVG
(editable `<line>` elements you can recolor or delete in Illustrator or
Inkscape) and as the same geometry on the canvas in PNG, so both formats carry
the identical grid. The rules take their color, spacing, line weight, and
per-plane fade from the viewer's active background, so a light-grid view
exports a light grid and a dark-grid view exports a dark one.

The studio backdrop is reproduced from the same constants and functions its
shader is built from, with the floor height, stage center and screen density of
the view it was drawn in:

- floor rules are `<line>` elements stroked with a gradient sampled along each
  rule, because a rule fades with distance from the stage, with the viewing
  angle, and as its spacing family crossfades;
- dots, of the dot surface (also the one a level 3D view sees behind the
  data) or of a floor seen from straight above, are circles;
- the soft glow at the center of the view and the pool under the data are
  radial gradients. The glow lightens the viewer's own surface color, so it is
  drawn only with **Background: Match viewer** (or a custom color equal to
  it); the pool is drawn over any background.

The known differences are below one 8-bit color step or a quarter of a CSS
pixel: the gradient between a rule's 24 color stops is interpolated linearly,
a rule's width is the one it has where it is strongest, and the screen's
sub-step dither is not drawn, so in Firefox, whose canvas paints a gradient
without one, the glow and the pool can show faint rings. After a dimension or navigation change the screen
crossfades between floor and dots for 0.3 s; an export shows the settled
surface. The handover between floor and dot surface as a 3D view levels
depends on the camera alone, so an export taken mid-handover matches the
screen.

**Reference grid** is disabled when the viewer background draws no layer.

If the background control cannot be read at all, export is blocked with
**Active viewer background unavailable**: an export that cannot tell whether
the viewer draws a reference layer can neither include nor omit it honestly.


#### Background looks

A look (`Atelier`, `Nebula`, `Abyss`, `Aurora`) is a painted picture, not line
geometry, so it cannot become vector elements. The export draws it again with
the viewer's own renderer and shaders, for the figure's plot area, from the
exact state the view shows: the same look, the same colors taken from the
cells, the same contact shadow (Atelier) and the same camera, with each pixel
placed exactly as the points are placed, so the look stays registered with the
cells under any crop. PNG carries it at the file's resolution; SVG embeds it as
one image under the points, at twice the plot size. Star cores, paper grain and
marine snow keep the size they have on screen.

The look is drawn only when the figure's **Background** is **Match viewer**: on
**White**, **Transparent** or a custom color the figure keeps the paper you
asked for. The fade after choosing a look is not part of the figure.

### 3D shader-accurate points and SVG limitations

Pure SVG circles cannot represent certain “shader-accurate” point appearances (e.g., 3D sphere shading).
Cellucid never changes the selected strategy:
- **Full vector** and **Optimized vector** encode the explicitly requested SVG
  circles.
- **Hybrid** and **PNG** use the shader-rendered point pass and require WebGL2
  plus complete camera matrices.

If you need the exported points to match the on-screen appearance:
- export **PNG** or **Hybrid SVG**,
- ensure the current environment exposes WebGL2 before exporting.

### Density ink: PNG and Hybrid only

In the `Density ink` shader quality the cells are not dots: their ink is added
up into a density and inked against the view's typical density
({doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke`).
**PNG** and **Hybrid** draw it with the screen's own passes, in the
screen's order, with the same `Ink strength` and `Mix`. On a `White` or
`Black` background with no grid, a figure at the view's size is the view's
pixels; on a grid, studio or look background the ink is drawn over the
background the figure draws. A larger figure looks the same, because the ink
follows the typical density of what it shows.

**Full vector** and **Optimized vector** have no circle that is a density, so
the export is blocked (above). With **Emphasize selection** on, the cells that
are not selected are inked in the gray beneath the selected ones, since the
ink has no per-cell transparency to fade them.

```{figure} ../../../_static/screenshots/figure_export/read-export-blocked-density-ink.png
:alt: The Export blocked dialog over a view in Density ink with the download set to SVG in Full vector: "Density ink cannot be drawn as vector circles" with its reason (choose Hybrid or PNG, or another shader quality), and the Back button.
:width: 1440px

Asking for a **Full vector** SVG of a `Density ink` view: the dialog says why
it cannot be, and what to choose instead.
```

### Atmospheric fog and 3D lighting in vector exports

**Atmospheric fog** is a depth cue, not decoration: it fades and thins points
with distance from the camera, and it is on by default in 3D. Every export carries
it — PNG and Hybrid through the shader, Full Vector and Optimized Vector
through the same Beer-Lambert arithmetic applied to each circle — so a vector
figure reads its depth axis the same way the screen does.

**3D lighting** (the sphere-impostor shading) has no flat-disc equivalent and is
reproduced only by **PNG** and **Hybrid**. It is applied equally to every point
regardless of depth, so a vector figure differs in overall shading but never in
the relative reading of one cell against another.

### Depth ordering in dense 3D views

If points look “inside out” or layering seems wrong:
- ensure **Depth sort** is enabled for export. Without it, the vector SVGs draw
  the cells in the order of a flat view, near and far alike, with the highlighted
  cells and the centroids over all of them. PNG, Hybrid and the preview keep the
  screen's depth either way.

### Axes on a 3D view

A 3D view has no axes, and no axis margins, whatever **Axes** says; nor does a
1D or 2D view tilted by orbiting. Axes are drawn only where they are rulers:
on a 1D or 2D view seen flat (planar navigation), whose cells all lie on the
plane the camera looks straight down at. A perspective picture shows cells at
many depths, so one length on the plot is a different distance at every depth,
and ticks would be read as UMAP coordinates the picture does not have. Keep
**3D orientation** on to show a 3D view's directions, and export a 2D view in
planar navigation when the figure needs embedding coordinates.

### The volumetric smoke cloud: PNG and Hybrid only

In the **Volumetric smoke cloud** render mode a figure holds the cloud the view
shows: from the same camera, at the moment shown (an animated cloud is caught
as it was when you pressed **Export**), with the same **Smoke shape** and
**Smoke lighting**. **PNG** and **Hybrid** draw it with the screen's
own renderer at the figure's resolution. On a `White` or `Black` background, a
figure at the view's size with `Antialiasing` on is the view's pixels. The
preview draws it the same way.

The cloud replaces the points on screen, and what the screen does not draw with
it is not in the figure either: highlighted cells and their legend entry,
connectivity edges, the vector field, the PAGA graph and the centroids' points.
The color legend, the axes and the centroid labels are drawn as for points, and
the file's metadata says that the panel is a smoke cloud.

**Full vector** and **Optimized vector** write each cell as a circle, and no
circle is a cloud, so the export is blocked (above).

### Level of detail: a figure draws every cell

**Visualization › Performance › Level of detail (LOD)** is for the screen: with
it on, the view draws fewer, larger points when it is far out, so that the
camera moves smoothly, and it turns itself on when a frame of every cell takes
too long. A figure draws every cell the view shows, at the size the view
draws them with level of detail off, whether it is on or off and whatever level
is on screen. So are its connectivity edges and the count of its selected
cells. Where dots of a flat map overlap, the one on top is the one on top on
screen.

### The connectivity edges: drawn as on screen

With **Show connectivity edges** on, a figure draws the edges the view shows:
the visible ones up to **Max edges** (between every visible cell, whatever
**Level of detail** is),
in the same **Edge color**, **Line width** and **Edge opacity**, each at its
strength and, in 3D, through the fog, over the cells and under the vector
field, the PAGA graph and the centroids.

- **PNG and Hybrid** draw them in the figure's point pass with the
  screen's own program, so a figure of a view at the view's size is the
  view's pixels. A larger figure draws each line as many times wider as it is
  larger; a smaller one draws a line thinner than a pixel fainter, not wider.
- **Full vector and Optimized vector** write them as one group
  (`cellucid-edges` in an SVG), a line per edge, its ends where the cells are drawn,
  cut where the view's near and far planes cut it. A line whose two ends are at
  different opacities (fog in a 3D view) strokes a gradient between them (in a
  PDF, pieces of even opacity, each at most 1/64 from the next); the
  screen spreads that change by depth, the gradient evenly along the line, so
  in 3D the two can differ along a line slightly. In 3D the lines also lie
  over every cell, where on screen a cell nearer than an edge covers it: a
  vector file holds no depth. **Hybrid** hides them as the screen does. Every edge is an element:
  hundreds of thousands of edges make a file of tens of megabytes, where
  **Hybrid** keeps them in its raster.
- **Preview.** It sketches the edges over its dots (in 3D too), each at its mean opacity
  and no thinner than a pixel; the file keeps the exact widths and
  opacities.
- **Metadata.** The description says how many each panel draws
  (`Connectivity edges: all 9,800 visible edges`, or `250,000 of
  1,204,113 visible edges` with **Max edges** below the visible count), and
  the provenance JSON carries the same three counts (`edges`: `drawn`,
  `visible`, `total`). A figure with no edges is written exactly as before.

### The vector field: arrows on a grid

The velocity overlay animates particles, which no figure can hold. With
`Show overlay` on, a figure (PNG, SVG, the preview and an agent's export
picture alike) draws a still picture of the same flow instead: arrows on a
grid over the plot, as scVelo's `velocity_embedding_grid` draws them.

- **Same field, cells and camera.** The arrows come from the field the overlay
  shows, for every panel whose embedding it is bound to, from the cells the
  panel shows (its filters and hidden categories) with a vector, carried
  through the panel's own camera onto the plot. A panel showing another
  embedding draws none, as on screen, and so does one where the overlay
  stopped because its rendering failed (the switch stays on and its line says
  why).
- **How each arrow is made.** The plot is covered by a grid of 40 nodes along
  its longer side. Each node takes the Gaussian-weighted mean of nearby cells'
  vectors (a width of half a grid step), divided by the larger of 1 and the
  weight it gathered, so a node few cells reach draws a short arrow; a node
  that gathered under 1% of the 99th percentile weight draws none. Arrows
  are scaled by their mean length (half a grid step), as matplotlib's quiver
  autoscale that scVelo uses, so a fast region draws arrows longer than a step.
- **Place.** The arrows lie over the cells and the connectivity edges and
  under the PAGA graph and the centroids, as the flow does on screen.
- **Colors.** An arrow is colored as the overlay colors a particle: its mean
  speed over the field's largest, through the overlay's `Color scheme`.
  Arrows are outlined in the paper's color so they read on any background.
- **Key.** The key names the field and how it is drawn (`velocity: mean
  arrows of nearby cells`) and gives the colors' speed range in the
  embedding's units (`speed 0 – 1.23`). With **Legend** on it is two rows of
  the legend — an arrow and what it is, the colors' ramp and their speed —
  under the entries and the highlight's row, laid out with the legend so it
  never covers a cell. In a grid, panels that draw one field with one speed
  range share it in the shared legend; panels whose keys differ each list
  theirs in their own legend. With **Legend** off the key stands in the plot's
  bottom-right corner, its line wrapped at its words to a narrow plot.
- **Provenance.** The figure's description and its JSON record name the field
  each panel draws (`Vector field: velocity (arrows: …)`).

The overlay's look (particle size, trails, bloom, color grading) is the
animation's and does not change the figure.

### The PAGA graph: drawn as on screen

With **Show PAGA graph** on ({doc}`../c_core_interactions/09_paga_graph_overlay`),
a figure (PNG, SVG, the preview and an agent's `view.picture` alike) draws the
graph each panel draws on screen, from the same plan: the same nodes at the
groups' centroids, in the legend's colors, a hidden group as a ring, the same
edges above the threshold (or the tree, or a stored PAGA's transitions as
arrows) at the same widths and opacities.

- **Placement and size.** Each node and edge end is carried through the
  panel's own camera onto the plot, as the cells are; sizes follow the pane,
  so a node is as large beside the cells as on screen. A node or an edge end
  behind a 3D camera is not drawn; one past the plot's edge is cut there.
- **Ink.** Edges and node outlines take the ink of the figure's paper, as the
  screen takes its background's: a figure on white paper exported from a dark
  screen draws dark edges.
- **In the SVG** the graph is one group (`cellucid-paga`), each edge and each
  node a group of its own named by its categories, so an editor can select a
  node or an edge.
- **Key.** The legend gains a row naming the graph (`PAGA graph: paga of
  clusters, edges ≥ 0.01`); with **Legend** off the key stands in the plot's
  bottom-left corner (the vector field's key takes the bottom-right one).
- **Provenance.** The figure's description and its JSON record name the graph
  each panel draws (`The PAGA graph paga of clusters is drawn as on screen:
  8 groups, …`). A figure with no PAGA graph is written exactly as before:
  no graph member is added to its record.

The graph blocks an export only when its switch cannot be read (**PAGA
overlay state unavailable**), as for the vector field: then whether the view
draws it is unknown, and the export is refused rather than guessed.

```{figure} ../../../_static/screenshots/figure_export/figure-paga-graph.png
:alt: The Figure export panel's preview of the Pancreas UMAP colored by clusters with the PAGA graph at threshold 0.1, and its row in the legend.
:width: 962px

A figure with the PAGA graph, and its key in the legend.
```

### Viewer chrome is never exported

Navigation aids are not measurements and no figure carries them. The orbit
compass, lasso and selection-radius indicators, multiview panel title chips,
the ring that marks a root cell being chosen or a result's root
({ref}`compute-root`), and the projectile sandbox are always absent from an
export. The Annotations block
states this so it is not discovered only after the file is opened. These do
**not** block an export — the compass in particular is on by default in orbit
mode, and blocking on it would make ordinary 3D exports impossible.

### Dark-background figures

Titles, tick labels, axis labels, panel letters, legend text, the plot frame,
and the selection badge take their color from the figure's own background. A
figure exported with **Background: Match viewer** from `Grid (dark)` or `Black`, or
with a dark **Custom** color, is written in light ink and stays readable. A
transparent figure keeps the light ink, because the page it will be placed on
is unknown and paper is the safe assumption.

---

## Environment edge cases

### WebGL2 / GPU differences

PNG and Hybrid SVG exports try to use WebGL2 for shader-accurate point rendering.
If WebGL2 is unavailable or restricted (common in locked-down environments):
- export is blocked with **Exact point export unavailable**.

### Fonts and text layout differences

A PDF holds its fonts, so it looks the same everywhere. SVG exports reference font families. If the font is missing on another machine:
- the editor substitutes a font,
- text widths change and legends may shift.

Mitigations:
- export **PDF**,
- use common fonts (Arial/Helvetica),
- or convert text to outlines during final figure production (after you are confident in the layout).

### Browser download restrictions

If clicking Export produces no file:
- your browser may be blocking downloads (popup/download settings),
- a corporate browser policy may restrict file creation,
- extensions can interfere.

Use deterministic diagnostics:
- check the site download permission and the browser download list,
- inspect `[FigureExport]` console errors,
- submit one small PNG request to separate rendering capacity from file size,
- for a batch, expect exactly one ZIP download rather than multiple automatic
  downloads.

### Privacy/provenance surprises

Exports can include:
- dataset names/ids in filenames,
- embedded metadata that may include source URLs or the name of the local folder
  or file you loaded. Never a filesystem path — see
  {ref}`figure-export-source-file-privacy` for the exact inventory.

If you plan to share figures publicly, review {doc}`05_metadata_and_provenance` for inspection/stripping workflows.

---

## Next steps

- {doc}`07_troubleshooting_figure_export` (symptom → diagnosis → fix)
- {doc}`04_quality_knobs_and_best_practices` (large dataset strategies)
