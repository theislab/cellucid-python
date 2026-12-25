# Figure export architecture

This page documents the Cellucid **Figure export** subsystem: how a figure (SVG, PDF, PNG) reproduces the current view (WYSIWYG), how large datasets are handled safely, and where to add new export renderers. Why it is built this way (the decisions with their dates and what each replaced) is {doc}`36_decisions_figure_export`.

## At a glance

**Audience**
- Computational users: read “Export modes” + “Troubleshooting”.
- Developers: read fully before changing rendering buffers, legend models, or export code paths.

**Time**
- 20–40 minutes

**Prerequisites**
- {doc}`06_state_datastate_and_events` (state needed for WYSIWYG)
- {doc}`07_rendering_pipeline_webgl_and_performance_notes` (render buffers and projection)

---

## Code map (where export lives)

The figure export module is a dedicated UI module under:
- `cellucid/assets/js/app/ui/modules/figure-export/`

Start with:
- `cellucid/assets/js/app/ui/modules/figure-export/README.md`

Key files (high-level):
- `ui/modules/figure-export/index.js`: module entry point (wires UI + engine)
- `ui/modules/figure-export/figure-export-ui.js`: sidebar panel + controls + preview UX
- `ui/modules/figure-export/figure-export-engine.js`: snapshots the current view state and orchestrates rendering/download

Renderers:
- `ui/modules/figure-export/renderers/svg-renderer.js`
- `ui/modules/figure-export/renderers/png-renderer.js`
- a PDF is made of the finished SVG, by the module every other figure of the app uses:
  `app/exports/figure/figure-pdf.js` and `app/exports/figure/pdf/README.md`

Several panels as one figure are the figure page's
(`cellucid/assets/js/app/figure-page/README.md`). It asks this module for one
thing: a view captured as it is, to be drawn at any size later
(`captureView()`, an SVG laid out as a panel, `sizeOf: 'panel'`). The plots of
an analysis come from the plots' own engine ({doc}`11_analysis_architecture`).

---

## Design goals (why the module is structured this way)

- **WYSIWYG**: exports reproduce the current interactive view (camera/zoom/rotation/filters/colors).
- **Performance-safe**: heavy work runs only when the user explicitly previews/exports (not on every render frame).
- **Extensible**: shared layout/components are reused across SVG and PNG; a PDF is made of the SVG.

---

## What a figure is of: one state of the views

The engine copies every input of a figure, or of a view added to the figure
page, in one turn of the page (`takeSnapshot`, `getViewSnapshot`), and only when every view is whole
(`state/managers/views-change.js`; the decision in
{doc}`36_decisions_figure_export`):

- what changes what the views show over several turns says so while it lasts
  (`beginViewsChange`), and the engine waits for it (`viewsSteady`): a figure
  asked in the middle of a change is of the views after it, or as they were
  when the change fails and is undone. **Cancel export**, or the caller's
  signal, ends the wait;
- the overlays that have to be read are read before that turn
  (`readBesideViews`), and again when the views changed under them;
- a figure is of the dataset and of the view in focus when it was asked for:
  another view in focus by then changes nothing, another dataset ends it
  (`figure-dataset-replaced`), and so does the view closed
  (`figure-view-closed`);
- what the viewer draws for a figure (the images of a tissue, the smoke cloud)
  is drawn again when the browser resets the graphics under it. The cloud is
  not copied: when it changed before it was drawn, the figure is taken again
  whole (`whileSmokeHolds`);
- the preview keeps the frame and the scale bar with the cells of its sample,
  and draws them together.

A new export of a view takes it the same way (`takeViewsWhole`), and a new
change of the views that waits between two of its steps begins and ends one,
as the vector field and the PAGA graph do from the start of their draw until
it ends or a newer one takes its place, and the smoke while its noise is made
(`viewer.prepareSmokeNoise`). A change put off to a later frame, as the smoke
cloud built again of other cells is, hands over what makes it at once: a
page may draw no frame. A background look's shadow and tints are made of
the view's cells beside the frames, and so is the color of a tissue's image
under them, which the gray of the cells with no value is made from. The engine
also waits until these are of the cells it takes (`viewer.isBackdropBehind`,
which begins that work if no frame has).

Nothing a figure waits for is a frame. A hidden page draws none, and neither
does a viewer in a page of another origin that is scrolled out of sight or not
displayed (a notebook), though `document.visibilityState` calls it visible.
What is made beside the frames goes on in their place there
(`assets/js/utils/next-frame.js`): the smoke's noise, a look's shadow, tints and
sky. `tests/browser/viewer-out-of-sight.spec.mjs` holds a figure of such a
viewer to the one it gives in sight.

A picture of the screen (`view.picture`, source `screen`) also waits for what
the frames have still to bring (`viewer.getArrivingIn`): a background that is
baked or fades in, a vector field until its particles are those of its cells
and settings. Where the page draws no frame, or stops drawing them meanwhile, it
is refused (`viewer-draws-nothing`). A figure waits for none of it: it draws the background itself
and the field as arrows. The screen's sky is as fine as the GPU's speed allows;
a figure's is always the finest, baked where the figure looks at it
(`bakeStill`, `rendering/backdrops/backdrop-look-renderer.js`), so two figures
of one view are the same however busy the machine was.

`tests/browser/switched-pictures.spec.mjs` holds this for every setting the app
lists: the screen pictured in the same breath as it is changed, and again at
rest, is the same. A new setting is asked there without a line of its own. A
figure is asked there of what it waits for: the smoke, a background's shadow,
tints and sky.

---

## Export modes (SVG and PDF)

A vector file supports multiple modes to balance fidelity vs scalability:

- **Full vector** (`full-vector`)
  - Every point is a vector element.
  - Best fidelity, worst scalability on very large datasets.

- **Optimized vector** (`optimized-vector`)
  - Uses density-preserving reduction so the SVG stays editable but smaller.

- **Hybrid** (`hybrid`)
  - Points are rasterized into an `<image>`; annotations remain vector.
  - Best for huge datasets while keeping labels/legends editable.

Large dataset safety:
- An SVG opens on Full vector at any size, and the app never changes the choice: on a large dataset the person picks
  Optimized vector or Hybrid ({doc}`36_decisions_figure_export`).

In the density ink (the shader quality `ink`) and in the Smoke render mode only
Hybrid draws the view: Full vector and Optimized vector have no circle that is
a summed density or a marched volume, and the export is blocked before
rendering (`app/exports/figure/vector-fidelity.js`; "Density ink in a figure"
and "The smoke cloud in a figure" below).

---

## PNG export (and why it uses WebGL)

PNG export uses Canvas2D for composition, but rasterizes points via WebGL2:
- this preserves shader-accurate appearance (e.g. 3D sphere shading)
- avoids maintaining two independent point renderers

Every per-cell pass and every encode runs in the export worker
(`utils/figure-export-worker.js`, reached through
`utils/figure-export-worker-client.js`), never on the page's main thread:

- the point passes draw on an OffscreenCanvas WebGL2 context the worker keeps
  for the page's lifetime (`webgl-point-rasterizer.js`), single-sampled; a pass
  the viewer draws multisampled draws into the viewer's own multisampled target
  (`rendering/scene-msaa-target.js`), never through the `antialias` context
  attribute, which a browser may grant with other samples than the pane's; a
  pass returns its frame with `transferToImageBitmap()` and the
  canvas shrinks to one pixel. A context is never made and lost per pass:
  that costs a context and a shader compile every time, and WebKitGTK/WPE
  abort the page on a GL call made without a current context during the
  teardown;
- the page copies each frame onto the plot's device pixels, then hands the
  composed canvas's pixels to the worker as an ImageData whose buffer is
  transferred (`pagePixels` in `figure-export-worker-client.js`; never an
  ImageBitmap of a page canvas, which Linux WebKit encodes without the
  canvas's pixels), where `OffscreenCanvas.convertToBlob` encodes it (the encoder
  `toBlob` uses, so the bytes are the same) and the metadata chunks are added;
  the pixels and every canvas drawn from them are freed once the encode has
  answered, as the worker runs nothing after it that would collect them;
- axis bounds and the vector strategies' circle markup are computed there too;
  the markup returns as one Blob, so the SVG is assembled from Blob parts and
  never exists as one string.

Each rendered file opens a worker session: a typed array is copied to the
worker once per session, and closing the session releases it. An export that is
canceled (**Cancel export**, the button's label while an export runs; or
closing the panel) rejects its pending requests at once. The worker hears the
session's `cancel` ahead of its queue and skips every request of that session
still queued. The pass already running ends (one synchronous draw) and its late
answer is discarded.

### Where the point pass is drawn

The point passes (`gpuPointSizeMax`, `rasterizePoints`) need a WebGL2 context
on an OffscreenCanvas, and not every browser offers one in a worker:

- WebKitGTK and WPE (GNOME Web/Epiphany, and Playwright's Linux WebKit) have no
  WebGL in workers: [WebKit bug 209809](https://bugs.webkit.org/show_bug.cgi?id=209809).
- Safari 16.4–16.6, and 17.0–17.1 on macOS Ventura, returned no WebGL context
  to an OffscreenCanvas in a worker while the same context worked on the page:
  [WebKit bug 253431](https://bugs.webkit.org/show_bug.cgi?id=253431),
  [WebKit bug 183720](https://bugs.webkit.org/show_bug.cgi?id=183720).

So before the first point pass the client asks the worker once whether it can
create such a context (`webgl2`, answered by `webgl2RasterAvailable()`), and
keeps the answer for the page's lifetime. Where the worker can, every pass is
drawn there. Where it cannot, the client runs the same handler
(`createFigureExportWorkerHandler`) on the page for the point passes only; the
bounds, the vector markup and every encode stay in the worker. There is one
rasterizer and no setting: the placement follows the measured capability.
`setFigureExportWorkerWebgl2(false)` states the answer for tests, and
`CELLUCID_FIGURE_EXPORT_POINT_PASS=page` runs a browser suite with every
point pass on the page.

Both placements draw the same pixels only where their two contexts are the
same: `rasterContext` (a point-pass operation, so it runs where the passes
run) describes the context of a placement (`describeRasterContext`: the
renderer and vendor, the attributes the browser granted, the drawing buffer's
samples). `figure-export.spec.mjs` compares the two descriptions before the
two rasters, and attaches both with the differing pixels when either
differs (the one difference seen so far, on hosted macOS Firefox, is an open
item of {doc}`28_decisions_rendering_layers`).

### Density ink in a figure

A view in the density ink is drawn by the screen's own passes, not a copy of
them ({doc}`28_decisions_rendering_layers`, "Density ink"; the decisions in
{doc}`36_decisions_figure_export`):

- the engine's snapshot carries the view's ink as `renderState.ink`
  (`figure-export-engine.js`): the strength, the mix (`inkMixOf` of the view's
  coloring and the person's mix), whether no field colors the cells, the
  level's two sizes, and for the mix of values the color map and a copy of
  each cell's position on it; the payload contract checks it key by key, and
  it is null in every other look;
- the point pass (`rasterizePointsWebgl`, in the worker or on the page) picks
  `INK_VS` / `INK_FS` (`pickShaderSources('ink')`) and draws inside an
  `InkPass` (`drawInkPass`): the cells packed in the pane's `drawnSequence`
  with their layer bytes, at `inkPassWeights`' weights, the positions on unit
  6 (`INK_POINT_UNITS`), then the screen's resolve;
- where nothing lies beneath the points (an opaque background and no reference
  layer) the pass takes the figure's paper (`pointPassPaper`, the `paper`
  option): it clears to it and resolves over it in GL, as the screen resolves
  over its clear color, so a figure of a whole pane at its size is the pane's
  bytes. The part beside the sidebar, or a framing crop, is the same draw at
  other pixels of its canvas than the pane's: a renderer that rounds a pixel's
  place in its sprite (`gl_PointCoord`) by where the pixel lies then gives a
  pixel on a dot's rim, or of the ink's blur, a value a few of 255 apart from
  the pane's (measured: {doc}`36_decisions_figure_export`);
  otherwise it is drawn over transparent and composited like every pass;
- the centroids are drawn with the screen's centroid program, since the ink's
  point program draws no opaque disc.

### The smoke cloud in a figure

The cloud's volume is a texture of the page's own WebGL2 context, so the
viewer draws it, on the page, and the figure places what it is given
(`components/smoke-figure.js`; the decisions in
{doc}`36_decisions_figure_export`):

- the engine's snapshot carries the cloud the view shows as `data.smoke`
  (`figureSmokeOf`): its camera and moment, held by the viewer
  (`viewer.getPresentedSmoke`), as a function that draws a still of it. With
  it the snapshot carries no edges, vector field, PAGA graph, centroid points
  or highlighted cells, since the screen draws none of them with the cloud;
- `requestPlotPoints` draws the still in place of the point pass, for the PNG,
  the Hybrid SVG and the preview alike: at the plot's pixels (no side longer
  than the GPU's largest renderbuffer, else scaled up), for the pane or the
  framing crop (`paneNdcTransform`), over the figure's paper where nothing
  lies beneath (`pointPassPaper`), so a figure of a whole pane at its size is
  the pane's bytes (of a part of it, the same cloud with its grain, laid from
  the picture's corner, elsewhere), else over nothing and composited;
- each panel's metadata says it shows the cloud (`smoke` in its provenance
  record, `drawnAs` in the JSON).

The PNG exporter also embeds metadata via UTF-8 PNG `iTXt` chunks:
- `Software`, `Website`, `Creation Time`, `Dataset`, `Dataset ID`, `Color Field`,
  `Source File`, `Description` and a compact JSON `Comment` blob.

This is useful for provenance (“how was this figure made?”) and reproducibility.

---

## Shared components (legends, axes, orientation)

The module includes shared builders:
- axes builder (1D/2D; planar camera mode)
- legend builder (categorical + continuous)
- orientation indicator (3D widget)
- centroid overlay builder (the labels in every format, the discs of the preview's
  sketch; a vector SVG's discs are written with its cells, which cut them)
- the PAGA graph (`components/paga-figure.js`): the plan the screen draws
  (the PAGA controls' `planFor`), projected with the figure's camera and
  drawn as vector shapes over the vector field and under the centroids; its
  key a legend row, or the plot's bottom-left box without a legend
- the connectivity edges (`components/connectivity-figure.js`): the edges the
  figure's cells have (`viewer.getFigureConnectivityEdges`), taken in the atomic
  snapshot as the selection's records (two cells and a strength an edge) and
  read in the worker with the cells' positions; the point pass gathers them
  into the screen's draw records (the GPU gather's bits) and draws them
  with the screen's own edge draw (`drawConnectivityEdges` of
  `rendering/connectivity-edge-layer.js`) after the highlight rings and before
  the centroids; the Full and Optimized vector SVG hold one `<line>` each,
  written into Blob parts (`renderers/svg-edge-markup.js`)

Each renderer draws a plot in one function, from the plots
`renderers/figure-plots.js` lists (a single view is the one plot of its
figure), and both walk the layers of `rendering/pane-layers.js`
(`FIGURE_LAYERS`, the screen's own order) from the lowest to the highest, cut
at the plot, with the plot's frame after them. Where the vector field or the
PAGA graph lies between the edges and the centroid points, the point pass
gives two pictures, one under them and one over, from one pass and one depth
({doc}`28_decisions_rendering_layers`, "The order of a pane's layers"). The
images of a tissue lie under the point pass's picture: the viewer, whose context
holds them, draws them again at the plot's pixels
(`components/tissue-image-figure.js`), and an SVG holds them as one `<image>`.

Key design constraints:
- Legends should be sourced from the same model as interactive legends so colors match exactly.
- **A legend entry is never cut.** A legend is as
  large as its entries need: `planLegend()` (`components/legend-builder.js`)
  plans each entry's whole text, its columns (each as wide as its longest
  entry, `(hidden)` marker included) and the box, with the one text
  measurement of `utils/text-measure.js` (the canvas's `measureText` for the
  figure's font); `utils/layout.js` reserves exactly that box and the figure
  grows around it; the SVG and Canvas builders draw the plan and measure
  nothing.
- **Axes are laid out once, from their text.**
  `planFigureAxes()` (`components/axes-builder.js`) places every axis line,
  tick, tick label and axis label of a plot and gives the margins they need on
  each side, from the measured tick labels and the fonts: the y-axis label past
  the widest y tick label, a corner tick label or an over-long axis label
  reserved where it reaches. The layout plans each plot's axes and reserves
  those margins; `renderSvgAxes()` and `drawCanvasAxes()` draw that plan and
  measure nothing.
- **One layout call per export.** `computeFigureLayout(payload)`
  (`utils/layout.js`) reads each panel's axes, legend and the highlight's
  legend entry from the payload and lays the figure out; the PNG and SVG
  renderers both call it, so they cannot place anything differently.
- **Highlighted cells are in the legend.** A figure draws the active highlight
  page's cells in the highlight's color (`HIGHLIGHT_COLOR`,
  `rendering/shaders/high-perf-shaders.js`, the one color the viewer, the point
  raster and the vector rings use); `utils/highlight-legend.js` gives the
  legend entry for them (that color, the page's name from
  `payload.selection.pageName`, its cell count) and which panels draw them
  (`highlightedCellsDrawn`, `rendering/highlighted-cells.js`: shown by the
  panel's filters, placed by its embedding, admitted by the level of detail),
  and `planLegend({ highlight })` plans it as one more legend row.
- **Grid geometry has one owner.** `computeGridFigureLayout()` lays out the
  whole multi-panel figure for both renderers. A panel legend that cannot name
  its entries in half its cell beside the plot moves below the plot; rows grow
  to the tallest need, so the figure can come out larger than the requested
  size.
- **The only size limit is the browser's canvas.** A figure the browser
  cannot draw is refused before rendering, with one sentence naming the size
  and the remedy (`utils/figure-canvas.js`; how it is checked and why there is
  no other cap: {doc}`36_decisions_figure_export`).

---

## State, history and sessions

The Figure export section is excluded from the sidebar's control inventory
(`data-state-serializer-skip="true"` in `cellucid/index.html`): its controls
are not settings one by one, and its transient state (a preview, an open
dialog) is never kept. Its settings are instead one record of the `settings`
state domain (`figureExport`: `exportSessionSettings()` captures it,
`importSessionSettings()` puts it back, both validated by
`app/exports/figure/session-settings.js`), so a history step and a session
file hold them with every other setting
({doc}`29_action_layer_domains_and_history`).

The record changes through one action, `figure-export.set`
(`app/actions/definitions/settings.js`: effect `view`, touching `settings`;
an agent, a notebook or a script sets the options by name, and
`figure-export.get` reads them back by the same names). A person's change in
the panel is recorded by observation as one `figure-export.set` step, from
the event that made it (`figure-export-ui.js`), as the sidebar's settings
are; a control added to the panel later is recorded with no code of its own.
Consecutive changes of the same options coalesce into one step (a width
typed, a frame dragged, a title typed). The events a history restore or the
action itself causes are not steps.

The figure renderer also draws the read `view.picture` (a PNG of any open view,
one the single layout does not show included, returned as data and never
downloaded), which the printable history report
uses for its pictures (`app/history/exports/report.js`). What a figure cannot
draw (the vector field's moving flow) is in a picture with
`source: "screen"`: the view's pane of the viewer's canvas as drawn now
(`app/reads/views.js`; the drawing buffer is kept between frames), with the
categories' names the page shows above it (`getPresentedCentroidLabels`), so
an agent sees what you see. A figure picture taken while an
overlay is on says so and names the screen picture.

See:
- `cellucid/assets/js/app/state-serializer/README.md` (the control inventory)
- `cellucid/assets/js/app/state/domains/settings.js`
- {doc}`10_sessions_persistence_and_serialization`

---

## Troubleshooting (export)

### Symptom: “Export is blank / missing points”

Likely causes (ordered):
1) Visibility mask was not applied consistently (filters/outliers).
2) Projection mismatch (the view shows another embedding, or the wrong view was exported).
3) Large dataset reduction produced an unexpected downsample.

How to confirm:
- Compare export preview vs the interactive view at the moment of export.
- Confirm which export mode is selected (full/optimized/hybrid).

Fix:
- Ensure export engine snapshots the correct view id and uses the same visibility/transparency logic as the viewer.

### Symptom: “SVG export freezes the tab”

Likely cause:
- Full vector export on too many points.

Fix:
- Use optimized-vector or hybrid mode.
- Consider filtering to a subset before exporting.

---

Next: {doc}`18_extension_point_add_export_renderer` (how to add a new export renderer safely).
