# Decision record: rendering layers, the gene-sample look, levels of detail and density ink

This page answers: **"Why does a gene read for a sample of the open cells look
the way it does, why is the gray for 0 an option taken from the theme, how do the alpha
layers and levels of detail fit together, how does density ink decide how
dark a crowded place is, and how are rendering timings taken?"** It records decisions, their evidence and what was replaced. The
rules of the renderer (buffers, passes, culling, frame cost) are in
{doc}`07_rendering_pipeline_webgl_and_performance_notes`; this page holds what the
code does beyond a rule, the reasons and the numbers. Update this page in the same
change as the code it describes.

## At a glance

**Audience**
- Developers changing point colors, layers, sizes,
  levels of detail, picking, figure export, smoke or the density ink, or
  measuring the renderer.

**Time**
- Not read whole: start at What it does now; each table can be read alone.

**Prerequisites**
- {doc}`07_rendering_pipeline_webgl_and_performance_notes`, the sections
  "Point vertex streams" and "Levels of detail are fixed counts in priority
  order".

---

## What it does now

All paths below are under `cellucid/assets/js/` unless they name another
repository.

1. **A color's alpha byte is its layer, never its visibility.** Visibility
   is the view's transparency (an R8 texture). A field's RGBA8 color
   carries the layer in its alpha byte (`rendering/alpha-visibility.js`):
   - 255: colored, on top;
   - `BENEATH_ALPHA_BYTE` = 254: the no-value gray (a missing value, a
     non-positive value on a log scale, and a gene's 0 when gray for zero is
     on), drawn beneath;
   - `UNREAD_ALPHA_BYTE` = 253: a cell the gene sample did not read, drawn
     at the bottom;
   - `RAISED_ALPHA_BYTE` = 252 and below: a group of a categorical field
     drawn over the larger ones (Small groups on top), the smallest at the
     lowest byte.

   `cellLayerRank` is the one order of the layers. Every consumer states what an alpha byte means:
   `requireColorAlphaMeaning` returns `'layer'` for cells and `'opacity'`
   for markers of their own (centroids). `colorLayersOf` reads a colors
   array once, as whole RGBA words, and reports how many cells are beneath
   and not read, and the uppermost byte. The kernels a change of color, filter
   or view runs over every cell read four or more bytes at a time the same way
   (`visibilityMoved`, `writeVisibilityTexels`).
2. **The color kernel writes the layer.** `app/state/managers/continuous-colors.js`
   writes whole RGBA words. No value becomes `MISSING_WORD` (alpha 254), and
   a cell past the read rows becomes `UNREAD_WORD` (alpha 253). Both carry
   the RGB of the gray 211 for any reader that draws no layers. A sparse gene
   costs one word fill plus its stored entries (`data/column-forms.js`).
3. **Passes, bottom first** (`rendering/high-perf-renderer.js`): one pass for
   a single layer; with layers, the gray (pass 1) and then the colored cells
   (pass 2). When some cells are not read, those come first (pass 3):
   - flat (no lighting), at the level's size, without depth writes, in
     `u_unreadColor`;
   - then the gray in `u_zeroColor`;
   - then the colored cells at the read size. In 3D a lower layer yields in
     depth by up to one point diameter, the gray by one more
     (`cellLayerYield`, `u_yieldDepth`).

   While groups are raised, the colored cells are drawn from a list of their
   slots, group by group, the largest first
   (`rendering/high-perf/grouped-cell-index.js`): one indexed draw at full
   detail, so each cell is drawn once as without it, and at a level of detail
   the prefix of each group the level holds. The list (4 B a cell) exists only
   while the switch is on; refused by the graphics card, the groups are drawn
   as without it and the person is told.

   Each pass owns its blend state.
4. **Gray for zero is an option, on by default for a gene.** A
   gene's 0 is a value: off, it takes the color scale's lowest color, opaque.
   The legend's **Gray for zero** switch (`DataState.setContinuousZeroGray`,
   the field's `_zeroGray`; until it is set, `_zeroGrayOn` answers the
   default: on for a gene of the data, off for every other field; a session or
   step records it
   whenever the person set it, on or off, `colors.js`) gives the kernel a
   floor at 0 (`neutralAtOrBelow: 0` in `_continuousCellsOf`), so a
   gene's zeros take `MISSING_WORD` and are drawn beneath. It applies to a
   gene with no negative value only (`_zeroGrayApplies`; an obs field or
   scaled data has no floor, and the switch is hidden); on a log scale a 0
   has no logarithm and is the gray either way (the switch is disabled). The
   legend model says it as `zeroGray: {enabled, applies, drawn}` (`drawn`:
   the zeros are gray now). It is per field like the log scale: kept views
   clone it (`_cloneFieldState`), another matrix or gene list keeps what was
   set, by gene (`carried-choices.js`), a duplicated field keeps it, and the
   switch is the
   action `color.continuous.zero-gray`, one history step. It is a color of
   the field, held by the `colors` state domain (`state/domains/colors.js`:
   `zeroGray: true` or `false` in the field's entry once set, absent while the
   default holds), so a step, an undo and a session file hold it. The log color
   scale (`setContinuousLogScale`, the field's `_useLogScale`, the entry's
   `log`) is kept the same way: until it is set, `_logScaleOn` answers the
   default, on for a gene shown as the counts its matrix holds and off for every
   other field, so it follows the data mapping and the values shown. Python and R read a session's `colors`
   value only as data (an apply writes the `cells`, `field-overlays`,
   `highlights` and `gene-sets` values to an object and reports `colors` as
   presentation, not applied), and the shared golden history
   (`history-golden.cellucid-session`) holds no `zeroGray`. Everything that
   draws a colors array follows from the alpha byte alone (views, smoke,
   figures, the cell card). A figure whose zeros are gray says `Gray: 0`
   under its color bar (`buildColorScaleNote`).
5. **A cell that has the gene stands out more than one that has none**, on
   every background, with every scale, in dots of every size. Two steps make
   it so:
   - *The gray for 0 is made from what the cells lie on*
     (`rendering/read-cell-layer.js`, `zeroCellColor` of `groundUnderCells`):
     that color moved `ZERO_LIGHTNESS_STEP` (10 CIE L\*) toward the middle
     lightness by the same light in each channel, so it keeps the hue. On
     white it is 226, on the dark grid 42, 43, 45, on black 27. What cells lie
     on is the background, a figure's own paper, or a tissue's image over it
     (`rendering/tissue-tone.js`, under Tissues below).
     Its channels, and those of the fade below, are whole bytes: a view
     shades the color and a figure's raster reads it from a texture, so both
     start from one color.
   - *The scale starts where it stands out more than that gray*
     (`rendering/scale-on-background.js`, `colormapOnBackground`): at its first
     color of 257 whose difference from the background is `SCALE_START_MARGIN`
     (1.25) times the gray's, and it ends where it always does. A diverging
     scale is cut by as much at both ends, so its middle stays its middle. The
     range, the ticks and the values are not touched.

   **The scale is cut only while the zeros are gray** (`zeroGray.drawn`). The
   state answers that for everyone in `drawnColormapOf(field, {background})`:
   the colors array and the ink's record, the legend's `colorStops`, the cell
   card, and a figure on its own paper (`coloringOnBackground`). With Gray for
   zero off, and for a field whose 0 is a value (an obs field, scaled data), it
   is the whole colormap. A dot plot, a heatmap and every other plot of an
   analysis take the colormap itself (`plotColorScale`) and never ask. When the
   background changes, a view whose scale starts elsewhere on the new one is
   colored again (`followCellBackground`); no other is touched.

   *How much a color stands out* is asked of a dot one pixel wide, the hardest
   case: the eye blurs it into the background, and of its color little but the
   light is left. The blur is S-CIELAB's (Zhang and Wandell 1997): in the
   opponent space of XYZ (0.279, 0.72, −0.107; −0.449, 0.29, −0.077; 0.086,
   −0.59, 0.501), each channel is spread by a sum of Gaussians
   exp(−r²/s²), of weight and s in degrees: light 0.921 at 0.0283, 0.105 at
   0.133, −0.108 at 4.336; red to green 0.531 at 0.0392, 0.330 at 0.494; blue to
   yellow 0.488 at 0.0536, 0.371 at 0.386, the weights scaled to sum to 1. At 47
   pixels a degree (a CSS pixel at the reference distance) a disc one pixel wide
   keeps at its middle Σ w (1 − exp(−(0.5 px)²/s²)) of its difference: 13.3% of
   the light, 4.4% of red to green, 2.2% of blue to yellow. Opponent⁻¹ · those
   three · opponent · (linear sRGB to XYZ) is the one matrix `SEEN_XYZ_OF_RGB`.
   A plain contrast ratio, or a difference in L\* alone, misjudges the yellows
   and the darkest blues. The margin is what a dot of 3 to 5 pixels needs, where
   the eye weighs hue otherwise.
6. **The fade** (`unreadCellColor`). A cell not read is drawn half that step
   (5 L\*) from what it lies on. The map keeps its shape and recedes,
   and a cell not read never looks like a 0.
7. **The read size** (`readCellSizeMultiplier`). Each frame projects up to
   8,192 map cells and as many read cells, and measures the map's on-screen
   area with an occupancy grid. It then picks the diameter at which the
   shown read cells cover `READ_CELLS_COVERED_FRACTION` (40%) of that area.
   The multiplier stays between 1 and √(drawn ÷ read): a sample of every
   cell draws at the normal size. A highlight is as large as the dot of its
   cell: the ring's shader has both sizes (`u_pointSize`,
   `u_unreadPointSize`) and takes the one of the cell's layer, a byte of its
   record or, for highlights drawn from the point store, the alpha byte in
   the view's own color store.
8. **Read cells at every level of detail** (`rendering/high-perf/read-cell-index.js`).
   When the level draws at least as many cells as were read, the read cells
   are drawn from their own element buffer of slots (4 B per read cell),
   using `drawElements` over the store's own vertex arrays. Nothing is
   copied. When more cells were read than the level draws, the level draws
   its own share of them by rank, and the size multiplier is computed with
   that share (`readShare`).
9. **One set of layer colors for every surface.** `cellLayerColors` and
   `drawnCellRgb` are used by:
   - the views (`setLayerBackground`; a pane over a tissue's image brings its
     own two, `renderParams.lowerLayerColors`), and the CSS variables
     `--cell-zero-color` and `--cell-unread-color` that the legend dots use,
     which are the focused view's;
   - smoke, whose density splat substitutes the layer colors for bytes 254
     and 253 and rebuilds when the background changes
     (`rendering/smoke-cloud/smoke-density.js`, `rendering/shaders/density-shaders.js`);
   - figure export and its preview, which take them from the figure's own paper
     (`ownFigurePaper`, `utils/figure-ink.js`) and the image it draws
     (`FigurePointLayers` in
     `app/ui/modules/figure-export/utils/drawn-cells.js`; `drawnSequence`
     orders the layers), its preview too;
   - the cell info card's swatch (`app/ui/modules/cell-info.js`).

   The legend and the figure share one note, `geneSampleLayersNote`
   (`data/gene-read-plan.js`): "Faded: not read", and "Faded: not read ·
   gray: 0" when the zeros are gray (`zeroGray.drawn`). The legend writes it
   in one line beside a dot of each color, under the color bar, only for a
   gene read for a sample; under it, one line naming the sample links to
   Genes read for (`ui/modules/gene-read-control.js`, `createGeneReadLink`).
10. **Picking at the drawn size** (`rendering/picking.js`, fed by
   `getCurrentPointLayers`). An upper layer wins (in 3D, any read cell over
   a cell not read, and among those read the nearest at the depth each is
   drawn at). Read cells are found at their drawn size and, when they
   are drawn at every level, outside the level too. In a 1-D or 2-D view,
   drawn without depth, a highlighted cell wins, then the upper layer, then
   the cell the map's order draws last (`HighPerfRenderer#getLastDrawn`).
11. **A level of detail is the first `m` cells of the priority order**
    (`data/cell-priority.js`, `rendering/high-perf/draw-order.js`,
    `rendering/high-perf/lod-levels.js`). The priority is the subsampling
    rank of a cell's identity (its original position) under the opening's
    seed, so every level is a uniform random sample. Level counts are a fixed
    ladder: 1,000, then ×5/4, then every open cell. That fixed ladder is what
    lets growth append ranks in place. Adaptive selection stops at 2,000,000
    drawn points or an 8× reduction, whichever is smaller. The forced-level
    slider is not bounded. Points grow as √(reduction) × 0.2 + 0.8, up to a
    44× reduction.
12. **Levels of detail and culling turn on by measurement**
    (`rendering/full-detail-frame-cost.js`). They turn on only when a frame
    of every cell, the page's own code and the GPU's work together, is
    proven over `INTERACTIVE_FRAME_BUDGET_MS` (33 ms). The page's share is
    read from the clock; the GPU's is timed exactly by the GPU timer
    where the browser offers one, else bounded by fence polls, or, once a
    fence was looked at too late to bound its frame, by waiting for each
    frame with a one-pixel read. The frames an opening or a person draws
    anyway are measured first; one more is asked for only while it could
    change the answer, and is drawn once the page is idle. They are kept
    only when the bounds prove frames with them faster by more than the
    frames' proven spread, and within the budget or at least twice as fast;
    otherwise they go off, and the tip says which. The answer stands for
    every embedding of that dimension until the cells change; what a frame
    takes whatever it draws is kept longer, for frames of the same make-up
    on the same GPU, and where that alone rules the choice out, it is not
    tried. See
    page 07, "Level of detail and culling turn on when they are needed".
    Only frames of points are measured: an opening shown as the smoke cloud
    waits for its points (`showRenderMode`).

### The point stores in detail

The rules are in {doc}`07_rendering_pipeline_webgl_and_performance_notes`, "Point
vertex streams". What the code does beyond the rule:

- **Positions.** A 2D embedding costs 8 bytes a point of positions instead of 12 on
  both the CPU and the GPU, and is normalized in place on load instead of being
  expanded into a padded copy. WebGL supplies 0 for the axes a 1D or 2D stream does
  not carry, which is exactly the value of an axis the embedding does not have;
  `readPositionXYZ` writes the missing axes as zero without allocating. Because a
  view's dimension is its position layout, it changes dimension only by publishing
  that dimension's positions.
- **Unread cells and the read size.** The unread pass is flat (no lighting), at the
  level's size, without depth writes, so every cell read shows over them in 3D too.
  `unreadCellColor` moves the background half the way to the gray for 0, so the map keeps
  its shape, recedes, and never looks like a 0. `readCellSizeMultiplier` projects up to 8,192 cells of the map and as many
  read cells each frame (under a millisecond at any size), measures the map's area on
  screen as the cells of an occupancy grid that hold a probe, and takes the diameter at
  which the read cells shown would cover 40% of that area; it never goes below 1 (the
  normal size) nor above the square root of the drawn cells over the read ones, so a
  sample of every cell draws at the normal size. The read cells are drawn at every level
  of detail from their own slot list (`high-perf/read-cell-index.js`): an element buffer,
  4 bytes a read cell, drawn with `drawElements` over the store's own vertex arrays, so
  nothing is copied; it is used when no more cells are read than the level draws, and is
  made again when the colors, the store's order or its segments change. A level with
  fewer cells than that draws its own share of the read cells, by range. Picking (an
  upper layer wins; in 3D, any read cell over a cell not read) finds read cells at their
  drawn size and, when drawn at every level, outside the level too. Figure export draws
  the faded color made from the figure's own background in PNG, Hybrid and both vector
  strategies.
- **Linear textures.** A count that fits one row gets one row exactly as wide as the
  count, so its first upload covers the whole image (Firefox clears an image a first
  upload covers only in part). A shader finds item `i` with a shift, a mask and one
  division; the velocity overlay's per-cell textures are the vector field, positions,
  visibility and spawn table.
- **Panes that keep their pixels.** Time-driven effects other than the camera's own
  motion (fades, smoke, the velocity overlay, the highlight pulse, projectiles) advance the
  scene generation every frame they run. Orbiting one pane of
  four redraws one pane, and a frame that would repeat what a single view already shows
  (the settle frame after a change) draws nothing.
- **Input and the frame order.** Animation-frame callbacks run in the order they were
  registered, and the viewer re-registers its own at the start of every frame; while no
  viewer drives frames, each `runBeforeNextFrame` / `runAfterNextFrame` callback runs
  from an animation frame of its own.
- **Draws.** `drawPointsInSegments` covers the point passes, the permute pass, the
  highlight pass and figure export; a 100M-point frame costs at most 6 extra calls. Draws
  execute in submission order, so the image (and transform-feedback output) is that of
  one draw.
- **Segments.** Full detail, a reduced level's prefix and frustum-culled ranges (one
  `multiDrawArraysWEBGL` a segment) are split at segment boundaries. Highlights drawn from
  the store bind one VAO a segment too, and figure export's own context uploads each of
  its passes (points, centroid overlay, highlight rings) as segmented stores; a store the
  export's GPU refuses fails the export by name instead of drawing nothing. The same
  points are submitted in the same order, so the picture is the one-buffer picture byte
  for byte (`tests/browser/segmented-point-stores.spec.mjs` compares every pixel and every
  stored word); a store of up to 16,777,216 points is one buffer. A refused allocation is
  one segment, and `PointStore`'s layout makes growing a store an append. Per-point
  textures are addressed by signed 32-bit shader integers, so they hold up to 2^31 − 1
  items; the highlight renderer's slot-word buffer (4 bytes a slot) stays one buffer.
- **The next cells' stores.** Every change of the cells shown (a dataset opened, the
  benchmark's generated cells) makes and fills their stores before anything is replaced
  (`makeStoresAhead`, `app/dataset/stores-ahead.js`). Whether the card had memory for them
  is told only by an answer that waits until it has made them and done all before them, so
  the page waits for that between tasks and asks then; the positions follow, 8 ms a task.
  A refusal makes them once more, each allocation asked about on its own: that lets go of
  memory kept only for speed, or names the dataset too large, the one shown still standing.
  The publication adopts the stores (`loadData`) and the first frame sends the colors alone.
- **Large arrays.** Only arrays the engine refuses take a memory, and every consumer reads
  them as any other `Float32Array`: picking, lasso, projectiles, figure export, kept
  views, sessions (the cell-order digest), the velocity overlay, edges. Memories made are
  positions, vector fields, layouts grown or reordered in place, copies for figure export
  and the read-only facades. A memory's buffer cannot be transferred, and cloning a typed
  array copies its whole buffer, so such an array crosses threads in pieces (the AnnData
  reader worker posts any array of a reply it cannot transfer that way, `{event: 'piece'}`
  before the reply; the generator worker its positions and colors; the figure-export
  client its uploads; the tree worker assembles the slices it is sent). Embeddings and
  vector fields are made in pieces of 2^24 cells, each posted as it is made, so the worker
  never holds a whole one and a float64 `obsm` of any size is read. A piece is empty where
  it was made once it is posted, so its offset is taken before; two pieces that would fill
  the same element are refused (`array-piece-overlap`), since a count of elements alone
  passes pieces laid over each other and leaves the rest at 0. Past 4 GiB (357.9M 3D
  cells) no page can hold one array.
- **Kept views.** A kept view's color store is RGBA8, 4 bytes a point like the live one,
  and is written the same way, one word a point (its alpha byte is never read: a kept
  view's alpha is its R8 texture). Nothing proportional to the point count is gathered on
  the CPU, and no frame is kept alive for it. A view is kept with the color array of the
  view it is kept from; where a store on the card holds that array in the order the new one
  needs, the new store is a copy of it made on the card, and the page sends nothing
  (`_storeHoldingColors`). A recolor rewrites the view's color store in place when the view
  alone owns its store and the store holds the order it draws with. A view that switches to
  another representation keeps the color store it leaves (keyed by that order).

### Levels of detail, the draw order and the order's adoption

The rules are in {doc}`07_rendering_pipeline_webgl_and_performance_notes`, "Levels of
detail are fixed counts in priority order" and the sections after it. What the code does
beyond the rule:

- **Levels.** A level's count, and therefore its cells, does not depend on how many cells
  are open. Every reduced level draws the cloud's density and its mix of categories as all
  cells do, up to sampling noise, and where a cell is or what it is never decides whether
  it is drawn: `tests/lod-priority-order.test.mjs` holds every level of a category-sorted
  atlas, culled and not, within five standard errors of the population's shares, and
  `tests/browser/lod-priority-sample.spec.mjs` does the same for the drawn indices in the
  browser. A level of `m` cells is exactly the uniform subsample of size `m` with the same
  seed. A ranked cell's rank is that of its identity, so its levels of detail, picking and
  the levels a figure exports draw the same cells first.
- **Levels of cells in priority order.** A level is its count alone: its cells are the open
  cells `[0, count)`, in whatever order the store holds them, so the same record serves
  every band of the tree's adoption (a consumer that iterates the cells in draw order,
  figure export, reads the store's order, `getViewDrawOrder`). The tree is built in the
  worker meanwhile, and its order is adopted afterwards. `LodMembership`:
  `admissionLevels` null means the level is the first `count` cells (`RankLevels`, and a
  tree over cells in priority order), else one byte a cell (the draw order of cells ranked
  by hash); `indices` are the level's cells in their draw order. Picking sizes a dot with
  the level's own size multiplier, as it is drawn (`getCurrentLODSizeMultiplier`).
- **Draw order.** Band boundaries are the same ranks whatever the cell count. A subtree
  wholly inside the frustum is one run, read from its node. When the ranges exceed the
  budget, the gaps between runs that hide the fewest points, counted band by band, are
  bridged first, so the drawn total stays close to the exact cull. Which gaps those are
  is found by counting them by their bytes (`nthLargest`), since a sort of every gap was
  the dearest part of a culled frame on the page's thread.
- **Cells dealt by priority.** One pass over the cells in their priority order puts each at
  the end of its unit in its band (`dealToUnits`), so bands, units and the rank order inside
  a unit come out together. Cells ranked by hash are sorted by it first (`cellsByPriority`:
  the longer part, which needs no positions); cells open by rank are in it already. The pass
  also writes the first reduced level that admits each cell (`admissionLevels`), so
  highlights, picking, the edges and the export find it made and the page reads no cell for
  it. Frustum culling draws each unit's own share of the same sample, and full detail draws
  every cell. Orders made under another priority are dropped and made again. Colors are per
  view, and each view's color store is gathered into the order of the geometry it shows;
  alpha stays in source order in its R8 texture, read through the store order's R32UI slot
  map (`u_orderedSlots`: texel `k` is the cell stored in slot `k`, below that count), so a
  visibility change still touches neither stream.
- **An order made without a tree** (`high-perf/map-orders.js`) is kept by its positions and
  goes with them, so a flat map come back to, a kept view of it and a restored graphics
  context find it. A 3D embedding's goes when its tree's has taken its place, 5 bytes a cell.
  Cells resized in place leave a 3D store part of its order: it takes the new map's where
  neither culling nor level of detail asks for a tree, else its new tree's.
  The areas are the halvings the tree's own splits make of the same box (`treeBounds`), so a
  tree of the map names its nodes' runs in the order that is there (`numberDrawAreas`) and
  brings none. The worker is the tree worker's script in an instance of its own
  (`GeometryWorker`), ended when it has been idle.
- **Band by band (3D).** A store holds slots `[0, adopted)` in the tree's order, slots of an
  earlier order below `orderedSlots`, and every later slot in rank order; the GPU reads the
  same mapping from one R32UI slot map (texel `s` is the cell of slot `s`) below
  `u_orderedSlots`, and takes slot `s` itself from there on. Each band is gathered in place
  from its own cells (`GpuPermuter#writeWordsRange`): its slot map texels are written, then
  its positions and the colors of every view presented on the store, copied from the store
  itself on the GPU (a band is at most 2,097,152 cells, one gather pass). That holds too for
  a band still in an earlier tree's order (cells kept by an Apply below a cut, or below the
  cells added): it holds the same ranks in another order, so for the gather its map texels
  first name the slot of that order holding each cell (`earlierSlotsOf`), then the cell; 4
  more bytes a cell instead of the band's positions and colors from page memory. The earlier
  order's slot map already holds that order below its `orderedSlots`, so it is taken over
  when it is large enough (a cut, or a new tree over the same cells) instead of a new map
  being written. Only a band wider than one pass (a store segment forced smaller in tests)
  is read from page memory.
- **Nothing in an adoption waits for the GPU.** The slot map and the gather's source texture
  are allocated with their check read in a later frame when nothing kept by choice could be
  evicted to make room (a refusal could then only be reported); the bands' checks are read
  once, when the store holds the order whole or no longer takes it, because in Chromium every
  `getError` is a round trip that waits for all commands queued before it, a whole frame of a
  large view, even after the fence passed (`deferWebGLErrorCheck`'s `readAfter`). A store no
  longer takes an order when its own is a step of another adoption or of none (each state
  names its adoption, `StoreOrder#adoption`; a store resized in place names none), and when
  the last frame did not take the adoption further (`HighPerfRenderer._adoptionsUnderWay`:
  the adoptions a frame took a step of and left unfinished, or left waiting for its budget,
  emptied as each frame begins). Every way an adoption stops is one of the two, whatever
  stopped it: given up, cells resized, another order begun (a new tree's, or the map's where a
  change of the cell priority dropped the tree and none is needed since), the views that draw
  the store no longer shown, a later band refused. The rule must not ask what a later frame would do: a hold that waits
  for an end nobody brings keeps every check of the context unread (one read covers them all),
  and the scene never settles while their poll runs every frame. Both defects this replaced
  were that: an Apply that resized the cells before their checks were read (a 561,947-cell Suo
  subsampled to 4% a moment after its tree was adopted), and a 5,000,000-cell store whose tree
  was dropped after the first of its three frames. The gather's source texture is given back
  when an adoption ends, when a resize ends them all, and as a frame begins after one that
  took none further. The permute pass reads the generic value of its attribute from the
  state shadow (`gl-state-shadow.js`, read where the context is made and again where it is
  restored) instead of `getVertexAttrib`, which waited the same way.
- **Cells added or removed in place.** `PointStore#resize` copies the one partial segment on
  the GPU and writes only the new slots; where the store holds a tree's order past a cut, the
  band the cut falls in (at most 2,097,152 cells) is rewritten in rank order, so the first
  `n'` slots hold exactly the first `n'` cells. Colors are compared with the published ones
  over the kept cells and sent whole only if they differ (a color scale over every open cell
  can change). The alpha texture, one byte a cell, keeps its storage whenever that holds the
  new count, and only the rows that change are sent: the kept cells' rows whose bytes moved,
  and every row from the one where the old and new counts meet (`_resizeAlphaTexture`,
  `resizedLinearPlan`: the same shape, so the same shader addressing). A progressive
  opening's `capacity` comes from its plan's target; the highlight byte texture and the read
  cells' slot list follow the same rule: storage that holds the new count is written in
  place. The spec compares full detail, culled, a reduced level and culled frames in 2D and
  3D, a raise and a lower across 4,096-point segments.
- **Trees in the worker.** A build whose positions were replaced before it returned is
  dropped. The viewer asks the worker for every large pane's index when cell info is on and
  when a selection tool is armed. A build that runs on the page's thread is admitted with its
  whole peak, since a heap that cannot hold it collects forever instead of failing; a build
  in the worker is admitted with what the page receives of it, the decoded tree's nodes (2 B
  a point, measured 1.1–1.5); the draw order and leaf ids are typed arrays, outside the heap
  the limit bounds. In 3D the tree keeps no leaf ids (`dropLeafIds`, 4 bytes a cell
  that neither cross from the worker nor stay on the page; the draw order's runs are read
  with `forEachLeafRun`: one run of the order a band); a 1D or 2D unit is an area over many
  leaves, so those keep their ids. Positions of any size go to
  the worker in transferred slices of 64 MiB, one task each, so no main-thread task copies a
  whole geometry and the page never holds a second copy; a geometry's positions are sent only
  once the worker has answered the build before (`GeometryWorker#queue`).
- **Unplaced cells.** A draw order ends each band with its unplaced cells, after the last
  unit's range (`dealToUnits`); bounds are read by `readPositionBounds`. Every upload
  of positions takes the stand-in `positionsForGpu` (a position store, a kept view's geometry
  store, the edge position texture, the velocity textures and the figure-export upload) and
  only for a geometry that has unplaced cells; the vertex shaders that reject it are points,
  highlight rings and edges. The smoke volume leaves them out; the edge slider's first K
  counts only edges whose both ends are placed in the pane (`connectivityVisibleCells`), so
  the count and the lines drawn agree; the velocity spawn table skips them.
- **The adoption in the first frame.** A cell lookup's tree (`prepareCellPicking`) counts. The
  source-order words go into a transient R32UI texture, one texel a word, and one
  transform-feedback pass writes each stored slot's words, fetched through the order's R32UI
  permutation texture. A store still in source order is its own source: its words are drawn
  into the texture on the GPU (one point a word, at its texel, into the texture as a color
  attachment), so nothing is uploaded from the page; only a store in another order, or whose
  first upload is still pending, uploads its words. Above `GATHER_CHUNK_POINTS` the gather
  uploads the source one chunk of points at a time from page memory, and every target range of
  at most a chunk of slots takes, in each pass, the slots whose source point is in that chunk,
  keeping the rest (read back as a vertex attribute, written to a chunk-sized scratch store and
  copied over the range on the GPU). The scratch store is made once a write. The source texture
  is made once a chunk and deleted after its pass: words written into a texture the GPU still
  reads for the chunk before hold the page until it has (the card gives a deleted texture's
  memory back once it has read it). The vertex attribute that read a range lets go of it after the passes onto the
  gather's own anchor buffer, which also frees a dormant kept view's color store when it is
  released for memory; `tests/vertex-attribute-release-contract.test.mjs` rejects a pointer
  made with no buffer bound. The error queue is read once a write, after its last pass; a write whose passes raised an error
  is run again with every call checked, so the error names the call, the pass and the segment.
  Writes a person waits for (a view's colors, its highlight words, a draw order adopted a band a
  frame) are checked later
  (`deferWebGLErrorCheck`): a fence goes after the write, each frame asks whether the GPU
  passed it (which never waits), and the queue is read once it has. A failure then goes to the
  earliest outstanding write whose run, call by call, names it, and says which writes the read
  covered; a write whose source is its own store is never run again. A synchronous check that
  reads such an error first names the writes still outstanding, and the GPU gather hands one
  its own calls did not raise to them. The tree crosses from the worker as typed arrays
  (`encodeSpatialTree`). A recolor is one upload of 4 bytes a point and one GPU pass, whether
  or not the store is in a draw order; kept color stores count against the retention budget
  with retained geometry and are evicted first.
- **Automatic level of detail and culling.** The measurement is armed once the publication it
  measures has committed, and samples the frames that are drawn anyway: the opening's, a
  person's. A frame that kept a pane as it was (`panesKeptThisFrame`) did not draw its cells and
  is no sample. Where a sample leaves the answer open, one more frame is asked for, and the viewer
  draws it once the page is idle (`askFrameCostFrame`); one drawn for another reason meanwhile
  takes its place. A frame of every cell not proven over the budget ends the measurement: the
  cheapest frame is fast, whatever the others take. Otherwise two are enough where what lies
  between them could not turn the answer (`decide`: less than the least a choice worth it would
  save, or less than the choice is too long by) and the last is not clearly the shortest
  (`areFalling`: one-off work running out), but for frames of every cell over twice the budget:
  a choice is judged by half of those, so an error in them would turn the verdict. Else three are taken, and while the two cheapest are
  proven apart by more than an eighth of the cheapest, one more at a time, up to six
  (`isSteady`). A fence polled in tasks (an eighth of the frame's age apart once
  that is longer than a task) says the GPU finished after the last poll that found it unsignaled and by the poll that found it signaled, so its share is at most the
  time from the frame's start to that poll and at least the time from the frame's last command
  to the poll before (`gpuShareOf`). A fence
  last seen unfinished within the budget of the frame's end and next looked at more than the
  budget later (`isHeld`) bounds nothing at the budget and is no sample; the frames after it, of
  later openings too, are read instead (`waitForFrame`), until one of every cell keeps the
  budget, but for the first frame of other cells, which carries their uploads: done by the
  first one-pixel read's return, still running until that less what a second read takes. The GPU
  timer is a `TIME_ELAPSED` query around the frame's commands, exact whenever it is read. A
  measurement's answer bounds its cheapest frame (the least lower bound and the least upper
  bound of its samples, so a first frame or a stall does not count), and its spread is how far
  the next-cheapest frame is proven to lie above it. Below the ladder's first count, 1,000
  cells, every level is every cell, so level of detail is not turned on there. `faster` is
  when the chosen frames' upper bound lies below the frames of every cell's lower bound by more
  than either spread and is within the budget or at most half of it (`isWorthwhile`), `too-little`
  when it is lower by less than that; `not-faster` when the frames of every cell's upper bound is not above the
  chosen frames' lower bound by more than it; `unresolved` when the bounds overlap, which no
  exact instrument reaches. Not proven worth it, they go off again and the tip
  says which ("no faster here", "not enough faster to leave cells out", or "closer than this
  browser can time", with the bounds measured as ranges). With *d* of *n* cells drawn, a cell
  left out saved at most (full − chosen) / (*n* − *d*), so a frame of no cells takes at least
  chosen − *d* times that (`fixedShareOf`): not worth it either, no framing is tried again. That
  share is kept for frames of the same make-up (each pane's dimension, the canvas, the shader
  quality, the backdrop, the overlays, antialiasing) until the graphics context is lost: where it
  rules the choice out for the next dataset's frames, the choice is not tried, and the tip says
  what every frame takes at least. A
  frame of every cell takes at most chosen × *n* / *d* (`refutes`): within the budget, the
  frames of every cell are measured once more for that make-up. Answers are kept by what the
  frame is made of (`known`, `frameCostBasis`). Frames are measured with culling possibly on (a frame of the whole view
  still draws every cell). An opening that starts with level of detail on, or where it is
  turned on, is not measured even if it is turned off again, and an answer that lands after it
  was turned on is dropped: the choice is made. On a restore the measurement starts once the
  viewer accepts changes again. A query that finds no tree (a click-time pick on a pane whose
  index has not arrived) scans, as above, and projectiles wait; the viewer asks the worker for
  every large pane's index when cell info is on and when a selection tool is armed, so this is
  rare.

### The frame, shaders and sprites

The rules are in {doc}`07_rendering_pipeline_webgl_and_performance_notes`, "What a frame
actually costs". What the code does beyond the rule:

- **The studio backdrop** is drawn by the program of the surfaces it shows
  (`STUDIO_FS_SOURCES`, `shaders/studio-shaders.js`). Which surfaces those are is constant in
  each program, so nothing of the other is computed, also where the renderer runs both sides of a
  branch (SwiftShader).
- **What keeps frames going.** Any mutating viewer or renderer call except a republication of
  what is already drawn (an unchanged view label, or a highlight with the same cells, which is
  what a selection preview sends on most pointer moves), any viewer input that changes
  something (a drag, free-look, a selection gesture, `Alt`, navigation keys outside text
  fields, releasing a held key), and any canvas resize marks the next frame for drawing.
  Hovering or typing into a sidebar field draws nothing. The causes that keep frames drawing:
  held navigation keys, inertia, smooth zoom, a grid fade, smoke mode while its cloud flows
  (while the noise volumes are made the points on screen stand still, and the frame that shows
  the cloud is asked for when they are ready), an overlay while it draws something that moves
  (velocity particles flowing in a presented view, or a spawn table being built for one; with
  no field for the layout, nothing visible, a particle count of 0, or in smoke
  mode it keeps no frames going), visible highlights in a quality whose highlight style
  animates (only `full`: its ring pulses and shimmers; every other quality draws a still ring,
  and a selection there costs nothing while the view is idle), live projectiles and a camera
  motion still waiting for its `camera-settled` event.
- **How far a frame moves things** (`rendering/frame-clock.js`). A drawn frame advances
  everything by the time since the frame before; after the loop stopped (its last animation
  frame found nothing to draw) there is no frame before, and the frame counts from when it was
  asked for (the wheel turn, key press, toggle or landed bake that started it). A loop the
  ambient pacer holds has not stopped. Camera motion (held keys, inertia, free-fly, the zoom's
  easing, velocity particles, projectiles) takes at most 0.25 s of that, so a stall (a background
  tab, a debugger pause) never makes the camera leap. A transition (the grid's and the studio's
  fade, a backdrop look's fade-in, the studio surface's crossfade) takes all of it: a fade lasts
  its duration on any renderer, and on one slower than the fade it ends in the frame after its
  time.
- **A rest after a held frame** (`rendering/frame-rest.js`). Without a GPU the browser holds
  the page's thread, or its next animation frame, until a drawn frame is done, then runs that
  animation frame late and at once, before what waited meanwhile. So where two drawn frames in
  a row held the animation frame after them for more than 1.25 times the 33 ms budget, that
  animation frame is run without drawing and arms the next: it costs a display frame, and what
  waited (input, a worker's reply, a timer) is in the frame after it. One stall rests nothing.
  A canvas its resize cleared and an ambient frame are not rested.
  The rested frame draws nothing, so work queued for after a drawn frame (`runAfterNextFrame`:
  the agents' picture of the screen, the opening's cost) waits for the next one, and the live
  performance readout counts the two as one frame.
- **Ambient pacing.** A frame that only an ambient animation asks for (a backdrop's ambient
  motion, smoke that animates, flowing velocity particles, the highlight pulse) waits until the
  main thread has been free as long as the last frames held it, and, once the page's frames
  have run a display frame late or more while the GPU was still running the viewer's last frame
  (a fence read when a frame is due, then every half display interval until the GPU finishes,
  so a page that stopped meanwhile, a hidden tab or a long task, is not counted as GPU time),
  waits as long again, the viewer timing the frames in between without drawing; the display
  interval is measured on an idle GPU before the first ambient frame; an overlay's frames that
  converge (a spawn table being built or not yet taken up) are drawn at once. A browser that
  starts animation frames on time however far its GPU process is behind (Firefox) makes no frame
  late, so there the GPU is read from the drawn frames' fences (the viewer keeps one per drawn
  frame until it passes, and polls the oldest once a task at most, an eighth of its wait apart).
  Ambient frames wait while the oldest frame still on the GPU was drawn longer ago than an
  allowance, until the GPU has caught up: four display intervals until the GPU has shown anything;
  250 ms once it has shown it keeps up (outside a backlog, a read found finished a frame drawn
  less than four display intervals before it, or a backlog's frames were found finished several
  at a time); one frame on the GPU once it has shown it cannot (it finished a backlog's frames one
  at a time, more than a display interval apart, or kept the oldest of several queued frames
  through every poll its fence may take, about 9 s at 120 Hz, after which the fence is replaced by
  one that passes with every frame queued). On a GPU that cannot keep up, ambient frames then wait as long
  again as the oldest frame waited.
- **What moves over still cells.** While only the highlight pulse, a vector field's flow or
  projectiles move, each pane's base layer, everything under the highlights, is kept in a
  framebuffer (`rendering/base-layer-cache.js`) and a frame draws only the highlights and the
  layers over them ("The order of a pane's layers", below), pixel for pixel the frame drawn
  whole. A change of the base is drawn into the kept framebuffer at once; a base that changes in
  two frames running (the camera turns, a fade runs) is drawn straight to the canvas, without the
  copies, until it stands still. A frame whose cost the opening measures
  (`full-detail-frame-cost.js`) draws its cells. A multisampled frame keeps the scene target's own
  samples instead: a frame that only moves the pulse resets and draws again only the samples the
  rings cover, which the ring pass of the frame before marked in the stencil; a flow or a
  projectile may cover any sample, so under them every multisampled frame is drawn whole.
- **Settling.** After the last cause the viewer draws two more frames, so the floor only covers
  the frame that shows a change; there is no wall-clock window on top.
- **Error reads in the frame.** After an allocation `_allocateGpu` retries only
  `OUT_OF_MEMORY`, once, after releasing memory kept for speed. An order or a gather (the slot
  map, its source texture) reads nothing there: the store it writes was itself sized unread,
  and a refusal found then would be taken for the gather's. Its check in a later frame lets
  the memory kept go and has the store ordered once more. Highlight buffers check once,
  after the store is sized, on the first allocation and when it grows past the size already
  verified. A highlight of many cells (when its color words, 4 bytes a slot of the view's point
  store, are fewer bytes than its own records, 16 bytes a cell) is drawn from the point store
  itself: positions from the store, the words written on the GPU from the highlight and
  visibility bytes, the slots not admitted rejected by the vertex shader; this form keeps its
  word store when it fits. The live and kept views' centroid buffers and the velocity overlay's
  per-view tables (visibility and spawn table, packed textures) are rewritten in place when the
  new data fits the storage they hold, with no read; only new storage reads the error queue,
  once (the velocity overlay reads it for both tables a slice after allocating them, before
  publishing). A filter change, a category toggle or a kept view's recolor with the velocity
  overlay on reads nothing; restoring a session of seven views reads once per new table, not
  four times per view. An error nobody reads where it happens is read by the next owner that
  does, so no owner may raise one: WebGL keeps a deleted program current
  (`deleteProgramReleasingUse` in `gl-utils.js` unbinds it first), and Chrome keeps reporting a
  texture deleted while bound to `TEXTURE_3D` or `TEXTURE_2D_ARRAY` on some units as still bound
  there; every texture is deleted through `deleteTextureTracked`, and every owner that saves and
  restores bindings (smoke density and noise builds, the draw-order permute, the edge gather,
  packed textures) restores through `restorableTexture`, which drops a deleted one. A program
  whose link was started and whose status nobody has read (`startLink`, `readLinkStatus`) is
  deleted only once the GPU has linked it: until then `deleteWhenLinked` keeps it and asks for
  its completion once a frame, which waits for nothing. Work that reads the queue at its end
  begins with `settleEarlierWebGLErrors` (`gl-errors.js`): an error already there goes to the
  deferred checks outstanding, or is said once, and the work goes on; only a lost context stops it.
- **Targets at the drawing buffer's size.** Every target made at the drawing buffer's size is
  made in the first frame at each new size (a window resize, a phone turned) and when it is
  first needed: the scene's multisample target (`scene-msaa-target.js`), the two
  framebuffers of the kept base layers (`base-layer-cache.js`), the density ink's float targets and their
  reduction levels (`ink/ink-pass.js`, `density/reduce.js`, sized by `high-perf/ink-look.js`),
  the velocity overlay's trail and bloom targets (`overlays/velocity/velocity-render-targets.js`) and
  the smoke's offscreen target (`smoke-cloud/smoke-renderer.js`). Making one asks the context
  nothing synchronous: limits are read once a context (`glStateOf(gl).limit`,
  `gl-state-shadow.js`, where the context is made and again once it is restored), formats come
  from the context's extensions (float where the float extensions say it can be drawn into,
  filtered and blended, else RGBA8; nothing is made to try one), and whether memory held the
  target is read by `deferFramebufferCheck` (`gl-errors.js`), a deferred error check whose read
  waits for the fence of the frame that made the target. The viewer says how to know that frame has
  run, and draws again after a refusal (`setFrameOwner`); a context nobody draws frames for (a
  figure's) reads its checks once the GPU passed their own fence. A target the GPU refused
  makes every draw into it raise an error; the read finds it, the check asks the target's
  framebuffers their status, and the owner lets it go: antialiasing is off, every pane is drawn
  directly at that size, the trails are made at the next quality tier, the smoke gives way to
  points with the refusal said (`setSmokeRenderFailureHandler`), and the density ink lets the
  renderer's kept memory go and makes its targets once more; refused again, the view goes back
  to the look the ink was entered from, said once in the words a refusal on entering the look
  has (`InkTargetsRefused`, `setInkRenderFailureHandler`). A restored context that refuses the ink
  the view was drawn in is left the same way, with everything else restored. Entering the ink still reads its answer at
  once, so the refusal is said to the press that asked for it. A picture read back in the turn
  that made its targets (the smoke's still, a figure's background) cannot wait for a later read:
  it reads the error queue once the picture is read, and refuses it in words where the GPU had no
  room (`requirePictureDrawn`, `pictureMemoryRefusal`). A backdrop look that cannot be made
  (a program not linked, a bake that fails) is told to who waits for it, a figure, else to the
  viewer, which says it (`onBakeFailed`, `setBackdropLookFailureHandler`): the panes keep the
  look's plain surface, and choosing it again makes it afresh. A frame that changes size, or a
  pulse that starts, therefore issues no call that waits for the GPU (`checkFramebufferStatus`,
  `getError`, `readPixels`, `finish`, `getBufferSubData`, `getParameter` of anything but a
  binding, a `clientWaitSync` with a timeout): `webgl-deferred-error-check-contract.test.mjs`
  drives the real viewer through a resize with antialiasing on and off, under a pulse, and
  with each of the ink, the trails and the smoke on, on a recording context, and through each
  owner's refusal.
- **What a person publishes.** A dimension or embedding switch, a kept view (made, recolored,
  filtered or shown again), the centroids of a field, a highlight store that grows, a view's
  color store for another geometry's order, the slot list of a gene's read cells (made inside a
  frame), and the velocity overlay's fields, positions, particles and colormap are uploaded
  without reading the error queue: each is checked by a
  deferred check (`deferWebGLErrorCheck`) whose diagnosis, run only after an error was read,
  asks each store its `BUFFER_SIZE` and names the one the GPU did not hold. The renderer's
  point stores are then made again after the memory it keeps for speed is let go
  (`_checkStoresLater` in `high-perf-renderer.js`; a kept view's color store is let go with
  the stores of the views not shown and rebuilt from its colors when next drawn); a highlight
  store refused fences that view's highlights until a generation changes and is reported where a
  publication's own failure is; a refused read-cell list is made once more after
  the kept memory is let go, then not at that size (the level of detail draws its share of the
  cells read); the overlay is turned off; each failure is said in words. The deferred checks are read at the start of a frame and only once every frame
  drawn has passed its fence (the frame owner's `idle`): a read while frames are queued would
  wait for them. A scene with a check unread is not settled
  (`getFrameScheduleState().settled`): what it finds changes what is drawn. The error a culprit's
  diagnosis is reported with names the code the read found. A switch therefore issues no call that waits for the GPU;
  `webgl-deferred-error-check-contract.test.mjs` drives each of these on a busy recording
  context, and each refusal. Still read at once: a dataset's publication, the smoke's density
  build and its noise, entering the density ink (its refusal is said to the press), and cells
  opened in place.
- **The no-depth point shaders.** They write a zero-alpha fragment where the depth variant
  discards, which leaves the pixels byte-identical; the disc's coverage of the pixel is a
  one-pixel ramp across the rim, narrowing below a radius of four pixels so the smallest
  points stay crisp, computed from the sprite radius the vertex shader passes (`v_radiusPx`;
  screen-space derivatives are undefined along a sprite's edge). Depth passes keep the hard
  edge: a partially covered rim fragment would still write depth, and in a dense cloud every
  disc grew a ring of background color where later points behind it were rejected.
- **Per-draw frame values.** The model-view product, the point-size projection factor
  (`u_pointScale`) and the Blinn half vector (`u_halfDir`) are formed once per draw by
  `writePointShaderFrame`; the specular `pow` is five squarings; the point fragment shaders are
  `mediump`. Depth is formed by the same two products in every quality, so the same point wins
  a near-tie whichever quality is selected.
- **Fog.** `u_fogScale` is `log2(e) · density² · 0.6 / span`, derived per pane by
  `writeFogUniforms`, and zero when fog is off. The transmittance is an `exp2` evaluated once
  per point or edge endpoint and passed on as a varying. Over a backdrop of the fog color the
  thinning is exactly the picture the color-mixing law drew, and over anything else (a grid, a
  vignette, the points further back) a fogged point fades into what is really behind it; the
  figure export's vector strategies apply the same opacity, so a circle fades into the paper.
  With fog off a point is drawn at full opacity. The fog parameters are two `uniform1f` calls
  per program per pane.
- **The sprite cap.** `POINT_SPRITE_MAX_PX` is 160 CSS pixels (320 drawn pixels on a 2× screen); a figure export sets `u_pointSizeMax`
  times its raster scale. The point-size slider is anchored at 0.25 at position 0 and the
  largest sprite drawn, `POINT_SPRITE_MAX_PX` (160), at position 100, so no slider travel lies
  past what can be drawn, with the domain extended down to position -24 below the anchor.
  `tests/browser/point-near-camera-solid.spec.mjs` checks, on the GPU, that a cell at 0.13 and
  at 0.52 of the orbit radius is drawn whole at exactly the cap, picked, and in the figure.
- **`sculpted`.** It lights each sprite as a sphere in linear light (the color squared, encoded
  back with a square root, so the round trip is exact) and multiplies by `u_invCenterShade`,
  the reciprocal of the lighting at the sphere's center for the scene light, so the center
  shows exactly the legend color (`sculptedCenterShade` mirrors the shader's constants). The
  gloss fades in between sprite radii of two and six pixels from the vertex shader's
  `v_radiusPx`. In a 3D pass `enterOpaquePointBlending` replaces the color
  (`blendFuncSeparate(ONE, ZERO, ONE, ONE_MINUS_SRC_ALPHA)`) and, when the pass draws into the
  multisampled scene target (`renderParams.multisampled`, from
  `sceneMsaaTarget.isMultisampledThisFrame()`), enables `SAMPLE_ALPHA_TO_COVERAGE`, so the
  antialiased rim becomes a per-sample mask that keeps its own depth: the only way to soften an
  edge with depth writes on without the background showing through a nearer point.
  Single-sampled, the coverage floor of 0.5 gives the same hard edge as every other quality.
  The points are opaque, so fog cannot thin them; they alone still mix toward `u_fogColor`,
  which the figure export sets to its paper. In 1D and 2D views they blend like the other
  qualities. `sculpted` draws `full`'s torus ring with `animated: false`.

### The order of a pane's layers

What is drawn over what is said once, in `rendering/pane-layers.js`
(`PANE_LAYERS`), for the screen and for every figure. From the lowest to the
highest:

| Layer | What it is | In a figure |
|---|---|---|
| the backdrop | the clear color, the studio or a backdrop look, the reference grid; drawn before the walk | yes |
| `tissue-image` | the images of a tissue's sections | yes |
| `cells` | the points, in their own passes (above) | yes |
| `highlights` | the rings of the highlighted cells | yes |
| `edges` | the connectivity edges | yes |
| `vector-field` | the velocity overlay's flow | as arrows on a grid |
| `paga` | the PAGA graph | yes |
| `cell-marker` | the marks around the cells a form or a result names | no |
| `centroids` | the centroids' points | yes |
| `projectiles` | the projectiles in flight | no |
| `orbit-anchor` | the orbit mode's compass | no |

The centroids' labels lie over all of them, on the page. Smoke mode draws the
cloud in place of every layer; the labels stay.

- **The screen** walks `PANE_LAYERS` (`viewer.js` `drawPane`), in the live
  pane and in every kept view's, in a frame drawn whole, in one over a kept
  base and in one under the pulse's sample mask alike.
- **A figure** walks `FIGURE_LAYERS`, the layers it carries in the same order,
  in each of its drawers: the point pass (`webgl-point-rasterizer.js`), the
  PNG, the SVG of each strategy, and the preview.
- **What the point pass draws and what the page draws interleave.** The cells,
  rings, edges and centroid points are the point pass's; the vector field's
  arrows and the graph are the page's or the SVG's, and lie between them. With
  one of them and centroid points in the figure, the pass gives two pictures
  in place of one, what lies under them and the centroids, each put where its
  layers stand. They are one pass: the depth is kept between the two and only
  the color is cleared, so a cell in front of a centroid covers it as on the
  screen. Without either, the pass gives its one picture.
- **Depth, in 3-D.** The rings, the edges and the centroids are tested against
  what was drawn before them, so a cell in front of an edge hides it. The
  overlays are not tested: they lie over the cells and the edges whole. The
  vector SVGs hold no depth: they write the cells and the rings back to
  front, each ring at its own depth, and cut a centroid where a nearer cell's
  dot lies over it; the edges lie whole over the cells.

### Overlays: the cell marker and the PAGA graph

The overlays (`rendering/overlays/`, `README.md`) are updated once a pane and
drawn each in the layer it names (`OverlayBase` `layer`; the order above).
Beside the velocity overlay (`vector-field`):

- **The PAGA graph** (`overlays/paga/`, layer `paga`) draws each view's plan
  (`paga-plan.js`): edges first, in one instanced draw of nine vertices an
  edge (a screen-space quad from `LINE_QUAD_GLSL`, trimmed at the nodes'
  rims, and an arrow's head), then the nodes as discs of the shared disc
  program, with no depth test and no fog, never animated. A view draws its
  plan only while it shows the plan's layout. Records are uploaded when the
  plan or the ink changes, and in 3-D the nodes again, back to front, when the
  camera moves; a frame makes no array. A draw that fails is reported to the
  page's controls (`setPagaOverlayFailureHandler`), which draw nothing and
  say why, the switch left as set.
- **The cell marker** (`overlays/cell-marker/`, layer `cell-marker`) rings the
  cells a form or a result names, in every view that places them: two discs
  of the shared disc program (`overlays/shared/disc-program.js`) a cell, drawn
  over the other overlays with no depth test and no fog, never animated,
  inked black or white by the background. Its discs are uploaded only when
  their bytes change. Figure export does not draw it.
- **One batch helper.** The disc program and the PAGA edge program are their
  shaders and records over `overlays/shared/instanced-batches.js`: a batch
  made, uploaded in place or into storage of exactly its size, drawn with the
  pane's matrices, deleted, forgotten on a lost context.
- **A frame only for a change.** The viewer's public setters ask for a frame
  before they run unless they are listed as invalidating themselves
  (`viewer.js` `SELF_INVALIDATING_VIEWER_METHODS`). `setPagaOverlay` and
  `setCellMarker` are listed, and each asks for a frame only when it changes
  what is drawn (the plans compared by view and plan; a cell marked again):
  unlisted, the PAGA controls' `null` after every Compute landing cost a
  redraw of every cell (about 250 ms at Suo) with no graph shown
  ({doc}`40_decisions_compute/17_trajectory_on_the_page`, the trajectory on the page).

### Tissues: which way up, the scale bar, and the image

- **One transform** (`data/display-transform.js`): `{center, scale}`, with
  `turned: true` where a layout is a tissue (`data/tissue.js`). The reader
  worker applies it as it makes the coordinates, so the GPU, the spatial tree,
  picking, smoke, vectors and centroids are given shown coordinates and know
  nothing of tissues; what goes back to the file's numbers (a figure's axes)
  inverts the same record.
- **Half a turn about x**, y and z negated together: in the plane it is the
  y axis alone, in space a rotation, so a tissue in three columns keeps its
  handedness.
- **The scale bar** (`rendering/scale-bars.js`) is a page element a pane,
  placed as the centroid labels are, on every drawn frame. The state gives
  the length of a micrometer in shown units by layout
  (`getScaleBarLengths`); the bar is drawn only while the pane's matrix shows
  the plane at one scale. A figure plans its own by the same functions at its
  own size. The bar and the centroid labels are written in the plot's ink
  (`rendering/plot-ink.js`), as the figure's are.
- **The image** (`rendering/tissue-images.js`) is drawn in the plane z = 0
  with the pane's own matrix, below the cells, without a depth test. The state
  says where: the corner of the first pixel and the length of a unit along
  each axis, through the same transform as the cells (`getTissueImages`), so a
  tissue turned over takes its image with it.
- **An image is drawn from levels**, from the coarsest: one small enough to be
  read whole (2,048 pixels a side), and the finer ones the file keeps, in
  tiles. `tilesShown` (`rendering/tissue-image-tiles.js`) cuts the part a pane
  shows into rectangles that never overlap, each from the finest level of
  which a pixel still covers half a pixel of the screen, so a pane asks for at
  most about four pixels of image a pixel of its own, whatever the image's
  size. A tile being read is stood in for by a coarser one. Tiles no pane
  shows are kept up to four screens of pixels, and a read no pane wants is
  stopped.
- **A figure** draws the same rectangles at its own pixels, a tile at a time
  (`drawStill`), so it needs its target and one tile, whatever its size.
- **The gray for 0 over an image** is made from the image's typical color under
  the cells, mixed with the background by how strong the image is drawn
  (`rendering/tissue-tone.js`, `toneUnderCells`; the background's gray would
  be a pale or a dark disc on the tissue). It is the median, channel by channel,
  of the image at up to 8,192 cells, so the bare glass around a section does not
  count, read from a copy of 128 pixels a side made when the coarsest level
  arrives. That level is read for the color of every image of the layout,
  whether or not a pane shows it, so the color is the same at every zoom, over
  whichever section, and in a figure of a view nobody has seen, which waits for
  it (`viewer.isBackdropBehind`). A pane reads the level first anyway. The scale stays the background's: a photograph
  is dark here and pale there, and a scale cannot start in two places.
- **The spots** are as wide as the file says while no point size is chosen and
  a view shows their tissue (`getSpotWidth`, `pointSizeSliderPositionForWidth`
  of `rendering/point-size-scale.js`): the size the page finds is a function of
  what the views show, never of the order they were opened in.

### Density ink

The fifth shader quality, `ink` (`rendering/shader-quality.js`; its trait
`ink: true` with fog and fog opacity, no sphere), draws no cell over another:
each cell adds ink, and a place is inked by how dense it is against the
view's typical density. Its code is in `rendering/density/` (what it
shares with the smoke), `rendering/ink/` (the passes the screen and the
figure export both draw, `README.md`) and `rendering/high-perf/ink-look.js`
(the look in the renderer).

1. **Accumulate.** The renderer's point passes (`_drawPoints`: the cells not
   read, the cells beneath, the colored cells, as in every look) draw with the
   ink's point program (`INK_VS` / `INK_FS`, `ink/ink-shaders.js`) into two
   float32 targets the size of the drawing buffer, blended ONE, ONE, with no
   depth test and no sort: an RGBA32F target holding `(Σ w·sample, Σ w)` of
   the colored cells and an RG32F target holding `Σ w` of the cells beneath
   and of the cells not read. The layer is the color's alpha byte, as in every
   look (`CELL_LAYER_GLSL`, `density/layer-glsl.js`). The sample is the cell's
   color in linear light, or, for the mix of values, its position on the color
   map, read from an R32F linear texture (`u_valueTex`). A cell deposits the
   pass's weight (`u_inkWeight`) times fog's opacity times its disc's coverage
   (`discCoverage`, the rim chunk `POINT_RIM_GLSL` every disc shader shares in
   `rendering/point-sprite.js`); a hidden cell adds nothing. A sprite whose
   disc is under one pixel's area (π d²/4 < 1) is drawn as one whole pixel
   carrying its true area.
2. **The weights** (`ink/ink-weights.js`, `inkPassWeights`). A level of detail
   that draws `drawn` of a view's `cells` points, each `s` times a cell's size,
   deposits `(cells / drawn) / s²` a point, so every level holds the same mass
   of ink. While some cells are not read, the read cells (drawn larger,
   `readCellSizeMultiplier`) stand for every cell and deposit
   `(cells / readDrawn) / s_read²`; the cells not read keep the level's weight;
   the resolve takes the read share `read / cells`.
3. **The typical density.** `INK_BLOCK_FS` writes one texel `(S, S·ln(S/n))`
   for each block of `INK_BLOCK_CSS_PX` × `INK_BLOCK_CSS_PX` (8 × 8) CSS pixels
   of the pane (`inkBlockTexels`: 16 × 16 texels on a 2× screen), `S` the block's ink over its `n` pixels in the pane, the read cells' ink
   counted at the read share; `ReductionChain('sum')` (`density/reduce.js`)
   folds that `REDUCTION_FOLD` × `REDUCTION_FOLD` (4 × 4) texels at a time down
   to one texel, in a tree fixed by the size: six passes at 2880 × 2000. The
   typical density is `W_typ = exp(Σ S ln(S/n) / Σ S)`, the geometric mean of
   the blocks' densities weighted by their ink: the density of the block the
   typical cell lies in. Nothing is read back to JavaScript.
4. **The resolve** (`INK_RESOLVE_FS`, over the pane, premultiplied,
   ONE, ONE_MINUS_SRC_ALPHA, into the frame's own framebuffer):
   `k = strength · −ln(1 − TYPICAL_INK) / W_typ`, `TYPICAL_INK` 0.85, so the
   typical block is inked to 0.85 at strength 1; each layer is inked
   `1 − exp(−k·W)` of its own ink and composited bottom up: the cells not read
   in `unreadCellColor`, the cells beneath in `zeroCellColor`, the colored
   cells in their weighted mean color (linear light, encoded back) or the color
   map at their mean position (`colorMapAt`: the map's stops as an RGBA32F
   texture, linear between stops as `data/palettes.js` samples them). A view no
   field colors is inked in `neutralInkColor` (`read-cell-layer.js`: a neutral
   gray of L\* 15 on a background lighter than L\* 50, of 92 on a darker one).
5. **The look in the renderer** (`InkLook`). Entering the look asks
   `missingFloatAccumulation` (`density/float-accumulation.js`) first and
   refuses in words naming the missing extension, leaving the quality the
   person had; it links the ink's point program the first time (a session that
   never uses the look compiles nothing for it), and makes the passes and the
   targets at the drawing buffer's size, made again only when that size
   changes. Leaving deletes them and every view's positions. The renderer
   counts their bytes in its GPU total (`reportAllocations`; `InkLook` says
   when a values texture or a color map it made in a frame changed them). A
   lost context drops them and the viewer restores the ink's strength, mix and
   colorings with its other graphics settings. The ink's point program reads
   its samplers on units 4 to 6 (`INK_POINT_UNITS`), clear of units 0 to 3,
   which the ink's own passes bind. Each pane is one `beginPane` / `endPane`
   with its own scissor and its own typical density, so the panes of a layout
   share one pair of targets; a pane whose draw fails is cancelled
   (`InkPass.cancel`).
6. **What colors a view.** The state records what colored each colors array
   as it writes it (`per-cell-array-ownership.js`: `recordInkColoring`,
   `inkColoringOf`; published with the colors by `publishInkColoring`): no
   field, a categorical field, or a continuous field with its color map's
   stops and a reader of each cell's position on the map (`ink/ink-coloring.js`).
   The positions are written by the rule that writes the colors
   (`continuous-colors.js`: `continuousPositionRule`, `writeContinuousPositions`)
   and read only when the ink draws values, one float a cell on the GPU then.
   `inkMixOf` gives the person's mix for a continuous coloring of the view's
   cells, and the mix of colors for any other.
7. **Highlights, picking and the orbit anchor.** The highlight renderer draws
   after the resolve in `HIGHLIGHT_STYLES_BY_QUALITY.ink`, `light`'s flat
   circle held still, so a selection never redraws the ink. Picking is the
   same CPU projection at the drawn size as in every look: the cell the points
   would show under the pointer. The orbit anchor draws the flat compass (`sphere:
   false`).
8. **The controls** (`index.html`, `app/ui/modules/render-controls.js`). The
   option `ink` reads "Density ink". Under the quality select, `#ink-controls`
   is shown only while the quality the viewer accepted has the trait `ink`:
   `#hp-ink-strength` (positions 0 to 100, strength `2^((p − 50) / 25)`,
   `inkStrengthAt`; its readout `1.00×` through `defineControlReadout`, which
   `settings.list` and the history read) and `#hp-ink-mix` (`values` |
   `colors`) in `#ink-mix-row`, shown only while the focused view's coloring
   is continuous, read again on the state's `visibility:changed`. Both are
   settings by markup: sessions, `setting.set` and `settings.list` reach them
   with no new action, and no shared file names them. The info tips are
   `shader-quality` and `density-ink`.
9. **Figures and `view.picture`** draw the ink through the same `InkPass`, in
   the export's worker or on the page; vector SVG is blocked in this look
   ({doc}`36_decisions_figure_export`, "Points, color and the layers of the
   viewer").
10. **Shared with the smoke** (`rendering/density/`, `README.md`): the
    float-accumulation check (the smoke's `detectSmokeSupport` asks it, then
    checks its own texture limits), a cell's layer in GLSL, the fold of a
    texture to one texel (the maximum for the smoke's normalisation, the sums
    for the ink), the full-pane triangle and the GL state a pass borrows
    (`capturePipelineState` / `restorePipelineState`). The splat and the
    resolve are each their own.
11. **The benchmark's pass profiler** (`app/ui/modules/benchmark/pass-profiler.js`)
    names the ink's passes `ink-reduce` (the block pass and its fold) and
    `ink-resolve`; the ink's point draw is `points`, comparable with every
    other look's. The fold is one program the smoke and the ink share, so a
    program with only its uniform (`SHARED_PROGRAM_UNIFORMS`) counts in the
    pass of the program drawn before it: `smoke-build` or `ink-reduce`.

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-10-21 | GPU-heavy work adapts to the measured GPU speed; macOS Firefox CI GL is about 2,500× slower than Metal | No browser preference changes it; giving a spec more time hides the cause | Fixed timeouts; one GPU budget for every machine |
| 2026-10-21 | Pixel-parity specs copy cameras only after the scene settles (`getFrameScheduleState().settled`), assert camera equality, and never use a pixel tolerance | A camera copied mid-ease differs by a few edge pixels on slow GL | Tolerances that hide which input differed |
| 2026-11-12 | A leap of the smoke ray march over an empty block lands on a sample the march without leaps takes, computed the same way (`rendering/shaders/smoke-shaders.js`) | The leap restarted the march at a new sample position, so the march with leaps and the march without sampled different places: 9,953 pixels differed, by at most 8, in Chromium (`smoke-volume-reconstruction`, once its hosted-runner bound was removed, record 38). Now the two give the same pixels, the skipped samples all reading zero | A leap that restarts the sample lattice; a bound on the difference |
| 2026-10-28 | Non-expressing cells are drawn beneath expressing ones, in a neutral color | Sparse expression must not be covered by the gray around it | One pass with arbitrary overlap |
| 2026-10-28 | A color's alpha byte is its layer; filters write only the transparency | A filter never copies or re-uploads colors a kept view shares | Alpha as visibility |
| 2026-10-28 | Levels of detail are fixed counts in priority order; ranks by count, with no admission table | A level is a uniform sample, and growth is in place (per band 10–20 ms and 48 MB → 0 at 10M; 66–79 ms and 229 MB → 0 at 50M) | Spatially chosen levels; per-dataset ladders |
| 2026-10-28 | Levels of detail and culling turn on automatically only when measured too slow, and are kept only when measured faster | Small data never needs them; a 2D full framing got slower with culling | Turning them on by cell count or by dimension |
| 2026-10-29 | Gene on a sample: unread cells fade almost to the background, distinct from the gray for 0; read cells drawn on top at a size set by the sample's on-screen density; no extra downloads | The expression pattern must read at once on a map of all cells | Drawing unread cells as no-value gray; reading more to fill the map |
| 2026-12-23 | A cell that has a gene stands out more than one that has none, on every background: the gray for 0 is 10 L\* from the background (it was 15.44), and while the zeros are gray a color scale starts at its first color that stands out more (`colormapOnBackground`); with Gray for zero off, and where 0 is a value, it is whole. Over a tissue's image the gray is made from the image's own color | On the dark theme a zero stood out from the background by 1.44 : 1 and Viridis' lowest color by 1.28 : 1, so weak expression, most of a gene's cells, was the hardest thing to see; Magma there, and Reds and Blues on a light theme, were worse. A person first sees where the gene is | The gray made from each scale's faint end (Magma's on dark and Reds' on light are the background, and the map's shape goes with them); the scale alone, with the gray as it was (Viridis loses 24% on the dark theme and Magma 39%, where 10% and 17% do); squeezing a scale's lightness (weak cells turn gray and beige themselves); a contrast ratio as the rule (blind to what a small dot loses) |
| 2026-10-30 | The gray for 0 and missing values comes from the theme (fixed L\* contrast; since 2026-12-23 a smaller one, and the scale follows it) | On a dark background gray 211 outshone the darker colormap cells (seen on a real atlas) | One fixed gray on every theme |
| 2026-11-07 | Ambient animations (smoke, flowing velocity particles, backdrop motion, the highlight pulse) are paced by how late the page's own frames run behind the GPU, confirmed by a fence read only when a frame is due, with the display interval measured | On a slow GPU (CI software GL; hosted macOS Firefox) an endless animation saturated the GPU and every click waited behind it (overlay on: 17.7 page fps under SwiftShader, clicks of 10–15 s on hosted macOS Firefox); a GPU that keeps up is never held back | Pacing every frame by fence latency, which throttled fast GPUs |
| 2026-10-31 | Gray for zero is a per-field switch, off by default (superseded in part on 2026-12-21: on by default for a gene of counts, and on 2026-12-23: for every gene, the rows below); off, a gene's 0 takes the scale's lowest color (as before 2026-10-28); on, the theme's gray beneath. The verbose legend note under the color bar is removed; a gene sample keeps one line naming its states | Owner, on HLCA and Suo: a 0 is a value, and the gray should be a choice, explained by an (i), not a fixed rule and a paragraph | Gray for 0 always on; a note under every gene's color bar |
| 2026-12-21 | A gene of a matrix of counts opens with Gray for zero on, its legend line says "Values: raw counts", and, when the file names each cell's total, the line offers Normalize + log in one click; raw counts stay the values shown by default and the samples' presets are unchanged (`zeroGrayDefault`, `_rawCountsOfLegend`) | First-time walks: on counts the first gene colored looked empty, its zeros drawn over the few cells that express it, and normalizing was three folds away. Owner: as recommended, raw counts kept as the default | Normalize + log on by default (reads every gene's totals on a first look); the samples' presets turned to normalized values |
| 2026-12-23 | Gray for zero is on by default for every gene with no negative value, and a gene shown as raw counts opens on a log color scale (`_zeroGrayOn`, `_logScaleOn`); both are one click off, and what is set stays with the gene | Owner. On logged values the zeros lay over the cells that express a gene, as they did on counts; on counts a few cells hold most of the range, so on a linear scale nearly every expressing cell was in the lowest color. One rule for every place that draws a gene: the page, agents, figures, sessions, notebooks and R | Log color for logged and normalized values too (they are spread already); a range cut at a high percentile (it hides values, and says so nowhere) |
| 2026-10-30 | A level ranks a cell by its identity under the share's seed, whatever order it is open in | The same cells come first in every order, step, view, revisit and session | Ranking by open position |
| 2026-10-30 | Rendering and app timings only on a real GPU (Chromium `--use-angle=metal` on macOS); software renderers are refused unless asked for (`--software-gl`, never a timing) | SwiftShader draws on the CPU and holds the main thread on synchronous GL calls | Any timing from SwiftShader or llvmpipe |
| 2026-11-01 | A store's draw order is an input of the picture. A view is not settled (`isPresentedGeometrySettled`) while a tree for its positions is being built or is published but not adopted, a cell lookup's tree included; a pixel-parity spec draws the frames it compares in one order (or chooses level of detail and culling by hand) and records it | `unplaced-cells.spec.mjs` drew its reference in a lookup tree's order (the cell info card's idle request ran after the spec changed the positions) and the unplaced frame in source order: 82,845 pixels apart on Linux Chromium and 83,440 on Linux Firefox, reproduced exactly on SwiftShader by building the tree for the reference. `graphics-context-restore.spec.mjs` captured before the automatic choice turned culling on and after it (3 pixels, macOS Firefox) | Comparing frames drawn in different orders; treating a lookup tree as changing nothing on screen |
| 2026-11-01 | The page's own automatic level of detail and culling are verified again whenever their measurement basis changes (a restored context, cells grown or cut, another representation, a new framing), exactly as at an opening: off, frames of every cell measured, on, verified, kept or off. One path: the viewer says `measuring` before each measurement and the render controls turn their choice off then (`applyDatasetPerformance`, which did it for a new dataset only, is removed). A person's or a caller's choice is left alone | Kept across a re-measure, the choice was never checked on the new basis: after a restore its measurement measured frames with culling on as frames of every cell and turned nothing new on, so nothing verified it (found in `graphics-context-restore.spec.mjs` on macOS Firefox); a re-measure with level of detail on was not measured at all | Keeping an unverified choice; a restore-only special case |
| 2026-12-22 | The studio backdrop is three programs from one source, by the surfaces shown: the floor, the dots, and both while a pane crossfades (`STUDIO_FS_SOURCES`) | A renderer without a GPU runs both sides of every branch, so the surface not shown was computed at every pixel and thrown away: on SwiftShader at 1440 × 1000 the backdrop took 38 to 62 ms of every frame, by the node, and takes half of that, every pixel equal. On a V100 the two more programs link in 1.5 ms and a frame is as fast as before | A branch around each surface (what it was); one loop over the surfaces shown, slower than both, because neither surface's constants fold; the backdrop drawn once and kept, which a turning camera never reuses |
| 2026-12-22 | A flow synced with the level of detail thins to a quarter of its particles and no further | It ended at none, six levels below full detail, with no message: on a computer without a GPU, where the page chooses the level, the Pancreas sample's velocity was switched on and nothing flowed | Saying in the panel why nothing flows; leaving the level of detail out of the flow |
| 2026-12-22 | Automatic level of detail and culling stay on only where their frames are within the 33 ms, or at least twice as fast (`WORTHWHILE_SPEEDUP`); where a frame of no cells would not be either, no framing is tried again; the answer is kept for every embedding of that dimension; and frames of every cell that a part of them proves fast enough are measured once more | On SwiftShader (8 threads of an EPYC 9745, 1440 × 1000) a dataset of 11,769 cells showed 1,952 of them to go from 105 to 96 ms a frame, where 50 of the 67 ms of a turning frame were the studio backdrop and the antialiasing; a dataset of 3,696 lost its flow for 65 to 54 ms. Each embedding switch, and each stop of the camera, drew every cell, a part and every cell again: on 560,646 cells the final picture came after 1.1 to 1.3 s with the page held four times for up to 306 ms, now after 0.14 s in the dimension it was measured in. On a V100, 20 M cells were cut to 3 M in one opening of six, because the first frames, on a GPU at its idle clock, took 46 ms; they take 10 to 12 | Any proven gain (what it was); a fixed cell count below which nothing is left out, which says nothing of the device; measuring again at each representation |
| 2026-11-01 | A frame-cost sample is bounds, not a number: the page's share (exact, from the clock) and the GPU's (exact from the GPU timer where the browser offers one, else between two fence polls). The verdict on the automatic choice is `faster`, `not-faster` or `unresolved` from the bounds and the proven spread, and the tip says which | The rule that added the larger of the spread and the poll interval to the cheapest sample counted the resolution twice and called a frame measured 150 ms faster "no faster" (Linux Chromium) | A noise constant; adding an instrument's resolution to a bound that already holds it; a tip that says "no faster" where the numbers show faster |
| 2026-11-01 | A measurement is armed only once the state it measures is committed (a publication of cells or positions, a restored context), asks for its frame at once (superseded on 2026-12-23: below), and keeps the scene unsettled until it has answered (`frameCostOwesFrames`) | A publication that failed had armed it first and its `measuring` report turned the page's own culling off (`camera-defaults.spec.mjs`); a measurement armed for the next framing of a still scene waited for whatever drew next and could turn level of detail on under it | Arming before a commit; a measurement that answers at a time something else decides |
| 2026-12-21 | A frame-cost fence last seen unfinished within `INTERACTIVE_FRAME_BUDGET_MS` of its frame's end and found passed more than the budget later is no sample (`isHeld`, `rendering/full-detail-frame-cost.js`); from then until a frame of every cell keeps the budget the measurement reads each sampled frame right after its last command (`waitForFrame`): a one-pixel read of the drawing buffer, done once the GPU has run the frame, then a second read, the GPU idle, whose time is taken off the first's return for the lower bound. The read framebuffer and pack buffer bindings are put back | Automatic level of detail never turned on with software rendering. SwiftShader holds the page's thread while it draws: on the synthetic million-cell atlas every fence was found passed at its first poll, 1.3 to 2.5 s after its frame, so each lower bound was 0 and nothing was too slow. In Firefox's software GL one fence of three was found passed 242 ms late after a 297 ms hold, and its lower bound of 0 made the answer's (the least of three) 0 against frames of 240 to 360 ms. On SwiftShader a one-pixel read waited 1.56 s for a frame of 400,000 large points, the next read 0.2 ms | The time between animation frames as a bound (the page's own long tasks, 36 to 125 ms at an opening, would count as the GPU's); reading every frame everywhere (a read holds the page for what the GPU has left of a frame a fence would have bounded without holding it); `finish` (waits no more surely than a read) |
| 2026-12-21 (owner) | Too slow is the whole frame proven over `INTERACTIVE_FRAME_BUDGET_MS`, the page's own code included, whichever share makes it long (`isOverBudget`, `rendering/full-detail-frame-cost.js`). Level of detail and culling still stay on only where the frames drawn with them are proven faster | WebKit on Linux without a GPU draws within the page's own calls (Mesa's llvmpipe): on the synthetic million-cell atlas a frame's script ran 418 to 745 ms, its fence was first polled 129 ms later and a one-pixel read after its last command returned at once, so the drawing is in the page's share and nothing tells it from the page's other work. The verification does tell: a page slow for another reason is measured no faster, and they go off again until the view moves | The GPU's share alone (every cell stayed drawn there, at two frames a second); a case for that engine; timing the draw calls apart from the rest of the script (a renderer may run them at any later call, so the split is not a measurement) |
| 2026-12-21 | A frame-cost measurement whose two cheapest samples are proven apart by more than an eighth of the cheapest, the resolution a fence's polls keep of a frame, takes one more frame at a time, up to twice the three, while its answer would still decide something: frames of every cell too slow, or a choice not measured faster (`isSteady`; which frames need this at all: the next row) | Several of an opening's first frames can carry one-off work (stores uploaded, programs compiled), and their distance from the cheapest then counted as the variation a gain must beat. In Firefox's software GL at a million cells the opening's first three frames took 277–312, 473–546 and 448–774 ms, and in another opening a choice that drew 80–92 ms a frame against 218–245 ms was called no faster and turned off | More frames in every opening (on a GPU that takes seconds a frame, most of an opening's time); a constant for noise; a verdict that ignores how the frames vary |
| 2026-12-23 | The frame-cost measurement samples the frames drawn anyway and asks for one more only while it could change the answer, drawn once the page is idle (`askFrameCostFrame`, `requestIdleCallback`; a timer where the engine has none). One frame of every cell within the budget ends it; two are enough where the choice is judged by the budget and what lies between them could not turn it (`decide`, `areFalling`); frames of every cell over twice the budget keep the three to six. The first frame of other cells, which carries their uploads, is not waited for. What a frame takes whatever it draws is kept for frames of the same make-up until the graphics context is lost (`fixedShares`), and where it alone is too long the choice is not tried | Without a graphics card in Chromium most of the page's script of an opening was the wait for these frames: 371 of 609 ms for 10,000 cells of a `.zarr.zip` (SwiftShader, 1 of 13 formats traced, EPYC 9745), of about seven frames nobody had asked for. Now every cell is drawn and all at rest 87 ms sooner for 10,000 cells and 124 for 100,000 (middle of 78 pairs each over 13 formats; the middles went from 1,194 to 1,046 ms and from 1,116 to 970 ms); the first picture comes when it did, and the longest time without a frame is as long as it was. A drag from the first picture on gets as many frames in its first second in the three engines | Two frames wherever they agree: at 100,000 cells, 72 to 92 ms a frame, the opening's bustle in them turned the verdict to `faster` in 3 of 5 openings, and in none of 5 before. No measurement until the view is moved: the first drag would pay. The answer kept from visit to visit: a device's speed changes with what else runs. Calling the scene settled while the measurement still owes frames |
| 2026-11-01 | Every browser spec runs on a fixed device (`tests/browser/helpers/device.mjs`, the `device` option of the `test` fixture), so the page's own measurements of its device (level of detail, culling, a progressive opening) never change under a spec; what the device holds and the CI rounds that showed it are in {doc}`38_decisions_testing_and_hosted_runners/02_waiting_and_fixed_device` | Five successive CI failures were each patched in one spec; the cause was one | Per-spec holds of the automatic choices; specs that pass or fail by the runner's GPU |
| 2026-11-11 | One sprite rule for every cell (`rendering/point-sprite.js`): the cap is 160 px (superseded in part on 2026-12-21: 160 CSS pixels, below) within the GPU's `ALIASED_POINT_SIZE_RANGE`, for every point shader, the highlight ring, the centroids, picking and the figure export. Nothing else depends on the camera's distance: a cell near the camera is drawn whole, opaque and picked. Owner decisions | Close-ups (camera paths, `camera.framing`) drew the cells between the camera and the subject at the 128 px clamp, and four shader copies of the clamp could drift apart; the owner chose the larger cap and rejected any fade of near cells | A near fade (in 3-D orbit panes opacity falling by a smoothstep from 0.5 to 0.2 of the orbit radius, as an ordered dither; near cells under half seen not picked): shipped and removed the same day, the owner: near cells must not fade out as the camera approaches; shrinking near cells (a shrinking ball reads as a far one); a cap of the screen's share (flattens depth among near cells); a fixed limit above the GPU's |
| 2026-11-11 | A highlighted cell is a dot of `HIGHLIGHT_COLOR` (cyan) inside a ring of `highlightRingColorFor` it: black or white, whichever has the higher WCAG contrast with the dot (black around the cyan). One rule in `rendering/shaders/high-perf-shaders.js` for every shader quality (torus and flat rings), 2-D and 3-D, every view, the figure's raster (PNG, Hybrid) and its vector points (`highlightRingRadii`, the shader's ring geometry). Coordinator decision, reversible | Garcia colored by `LVL1` with its 10,993 germ cells highlighted looked exactly as before: dot and ring were both cyan (the flat ring 0.75 of it) and the germ cells sky blue (#4CAFEE), 0.12 OKLab from the dot and 0.07 from the ring (two colors under 0.08 read as one); the black ring is 0.73 from it. The ring cannot know the cells' colors (a highlight is drawn over every coloring), so the pair must read against all of them: any color is at least 0.42 OKLab from the cyan or the black, five times the distance two colors need to be told apart (`tests/highlight-ring-contrast.test.mjs`) | Dimming the other cells while a highlight shows (every highlight page would gray the map for every coloring; the figure keeps it as its opt-in Emphasize selection); a ring in a contrasting color per cell (the highlight pass does not carry the cells' colors); a dot in the page's color (the page color is the category's: the same failure) |
| 2026-12-22 | The ring fades as its dot shrinks from 4 CSS pixels to 2, and a smaller dot has none (`highlightRingOpacityAt`, `HP_VS_HIGHLIGHT`), on the screen and in every figure by the size on the screen | Suo's cells open one to three drawn pixels wide: the ring was less than a pixel around each and lay on the dots beside it, so a highlighted cell type was a black region with a few cyan pixels, and a box on 4 million cells noise of the two; the other cells' tint toward the background is what the cyan reads against there | Thresholds in drawn pixels (a figure and a denser screen would then differ from the screen); a ring outside the group only (needs to know which cells are at its edge) |
| 2026-12-22 | A centroid is lit by its pane's lighting strength; flat, it is its category's color in an outline of the figures' text ink, 0.12 of its radius, inside the disc (`CENTROID_FS`, `centroidOutlineColorFor`), and the vector figures draw the same | It was a lit sphere in every view: among the flat cells of a 2-D view its half in shadow was a color the legend has not, and a name printed on it could hardly be read; a full-vector figure drew a flat disc and a PNG of the same figure a ball | A flat disc in every view: in 3-D the cells beside it are lit |
| 2026-11-01 | Every fence poll carries `SYNC_FLUSH_COMMANDS_BIT` (`fenceHasPassed`, `rendering/gl-utils.js`). Replaced by the next row | Firefox warns at the hundredth poll of an unsignalled fence made without it, whatever `flush` followed the fence; a GPU that takes seconds a frame reaches that count (`renderer-smoke.spec.mjs` velocity slider, macOS Firefox); reproduced on an Apple M1 Pro with slow fragment work, where the flagged poll stays silent. | `getSyncParameter(SYNC_STATUS)` or an unflagged `clientWaitSync` as a poll |
| 2026-12-15 | Every fence goes through `placeFence`, `fenceHasPassed` and `deleteFence` (`rendering/gl-utils.js`): `placeFence` flushes once after the fence, except after a frame drawn into the page's canvas (each drawn frame's fence and the frame-cost measurement's: `presented`), which the browser presents and so flushes as the animation frame ends; a poll is an unflagged `clientWaitSync(sync, 0, 0)`; a fence still unsignalled after 50 polls (`FENCE_POLLS_BEFORE_REPLACEMENT`) is deleted and a fresh one placed after every command issued so far and flushed once, and each replacement doubles the calls per poll. The users are the deferred error checks, the frame-cost measurement (now polled an eighth of the frame's age apart), `whenGpuIdle` and the drawn frames' fences, smoke noise batches and backdrop bakes; a backdrop job cancelled while its bake was in flight now deletes its fence | In Firefox the flag runs `Flush()` at every poll (Gecko `ClientWebGLContext::ClientWaitSync`), and on a software renderer that flush waits for the renderer: measured in Firefox 159 (Playwright r1572) on the Apple Software Renderer, polled once a task, the flagged poll held the page's thread 725–745 ms of a fenced job of about 990 ms (and 62.5 s of a 62.7 s one), and in GPU noise generation (32³ and 64³ on two contexts) one poll held it 2.2–2.3 s; unflagged polls never held it 1 ms and saw the same jobs pass at the same moment. The unflagged poll's warning counts per sync object (`mNumQueriesWithoutFlushCommandsBit`; 99 polls of each of two fences drew none), so a fresh fence starts at zero; half of 100 keeps every fence far from it. A fence must be flushed: with nothing flushing, an unflagged fence on a canvas outside the document never passed in Firefox on the GPU (2,325 polls in 10 s) or in WebKit (1,260), and passed once flushed or with the canvas in the document; Chromium and the software renderer passed either way. A flush is not free either: Firefox sends a context's commands at each one and, after 70 the GPU process has not answered, waits at the next until it has caught up (Gecko `WebGLChild::FlushPendingCmds`); a flush every task held the page 723–725 ms of a 1 s job, and a replacement every 50 polls held it 52 s of a 67 s job, so the doubling keeps a wait of N polls to about log2(N / 50) replacements (8 in a 64 s job of 15,822 polls) and notices the GPU at most about a fiftieth of the wait late. With the helper, on the software renderer the placing flush and every poll held the page 0–1 ms, the 64 s job drew no warning and left no sync object alive, noise generation held it nowhere (two `getError` reads at 103–112 ms remain), and the fence on a canvas outside the document passed in Chromium, Firefox on the GPU and in software, and WebKit. The frame-cost measurement polls an eighth of the frame's age apart so a frame of about 4 s takes 49 polls and its bounds come from the frame's own fence. On Linux Firefox (llvmpipe) the flagged poll is the one cause found for a page that stopped answering: in `renderer-smoke.spec.mjs` "smoke noise resolution remains isolated between renderer instances" (nightly on 2ed7348b8, job 152239001590) both renderers had started noise generation, polled every millisecond with a flush each, and the page answered nothing for 85 s past the 90 s timeout; 70 flushes the GPU process has not answered make the next one a synchronous ping that waits until the GPU process has run everything queued (`WebGLChild::FlushPendingCmds`), so the page waited on llvmpipe's whole queue. Not reproduced on macOS, and no Linux machine is at hand. With unflagged polls the test ran in 0.9–1.3 s in each of the seven Linux Firefox runs since (b300d386f to 801220c79: runs 49596234216, 49596257416, 49709332065, 49741902104, 49741969014, 49790110701, 49790160914), as in the run before the hang (1.3 s); the hang took 215 s | The flagged poll; an unflagged poll of one fence past Firefox's warning; a fence with no flush; a flush after every drawn frame's fence too (a second flush each frame, which the benchmark's per-frame synchronous-call count, zero at rest, reports); a flush at every poll; a replacement at a fixed count with no spacing |
| 2026-12-15 | In a browser that starts animation frames on time however far its GPU is behind (Firefox), the ambient pacer reads the GPU from the drawn frames' fences (`gpuBacklogFrom`, `gpuBacklogReplaced`, `rendering/ambient-frame-pacing.js`; the viewer keeps a fence per drawn frame until it passes, `viewer.js` `drawnFrameFences`, and polls the oldest once a task at most, an eighth of its wait apart, `FENCE_POLL_SPACING_DIVISOR`). Ambient frames wait, while an animation frame came on time, as long as the oldest frame still on the GPU was drawn longer ago than an allowance, until the GPU has caught up. The allowance follows what the GPU has shown: four display intervals (`BACKLOG_INTERVALS`) until it shows anything; 250 ms (`BACKLOG_MS`) once it has shown it keeps up: outside a backlog, a read found finished a frame drawn less than four display intervals before it, or a backlog's frames were found finished several at a time; one frame on the GPU once it has shown it cannot, by finishing a backlog's frames one at a time more than a display interval apart, or by keeping the oldest of several queued frames through every poll its fence may take, about 9 s at 120 Hz (the replacement fence passes with every frame queued, so the frames would look finished together). On a GPU that cannot keep up, ambient frames then wait as long again as the oldest frame waited. A frame that leaves the canvas as it was (a retained settle frame, an empty canvas) is not presented, so its fences are flushed where they are placed (`presented`) | On Firefox's Apple Software Renderer (Firefox 159, Playwright r1572, Apple M1 Pro), once fence polls no longer carried `SYNC_FLUSH_COMMANDS_BIT`, the highlight pulse kept the GPU running a drawn frame 98 % of the time: 606 frames were drawn before the Abyss look was ready. Firefox's animation frames came on time throughout, so the late-frame rule saw nothing; the flagged poll had held the page whenever the GPU process fell 70 flushes behind (Gecko `WebGLChild::FlushPendingCmds`) and so paced the pulse by accident. A drawn frame's fence on a GPU that keeps up still passes late now and then: p99 22–67 ms and at most 83–101 ms in Firefox on the GPU, p99 30 ms and at most 192–204 ms in WebKit. An allowance of four display intervals throughout held WebKit's pulse back (58.3–60.1 drawn frames a second of 60.1–60.2 animation frames, against every frame drawn without the rule) and Firefox's at 120 Hz (112.8–116.6 of about 120). A version that started at 250 ms and judged a GPU only by spacing let a slow GPU's first frames queue 250 ms of frames, and on a GPU slower than about 0.7 s a frame held nothing back: the oldest fence outlasted its polls (polled two or three times a frame, a second poll in one task seeing nothing new), its replacement passed with the whole queue, and the frames looked finished together (a simulation over the real fence helpers: 95 % of the GPU at 1 s a frame with changes waiting 3–7 s, 99 % at 4 s with 27–62 s). Taking a replaced fence as a GPU that cannot keep up, with the oldest polled at each read, then held a GPU that keeps up after a stall of 400 ms (on a 120 Hz display its fence was replaced within the stall): about 400 ms more, and every frame after, until it showed again that it keeps up. Now, in the same simulation over 400 s, the page's frames take 45–49 % of a GPU at 0.5, 1 and 4 s a frame, four frames queue before the first wait, and a change is on screen 0.5 s, 1.0–1.5 s and 4.0 s after it is made; a GPU that keeps up draws every frame after a 400 ms stall. In the browser, with the highlight pulse running: WebKit drew 61.7–62.7 frames a second of 61.8–62.7 animation frames; Firefox on the GPU 119.1–131.3 of 120.1–132.5 in four runs of five (in the fifth the page's own frames ran late, 115.4 a second, and it drew 110.6); and on the software renderer the pulse drew 1.2 frames a second with waits of 440–855 ms. A version that took only an idle GPU as having shown it keeps up never saw WebKit's GPU idle (each frame's fence passes about a display frame later) and held its pulse back again (57.8–59.6 of 60.1–60.5). `tests/ambient-frame-pacing-contract.test.mjs` drives the real fence helpers over a fake context and holds both: a GPU that keeps up draws every frame, through a 200 ms stall too, and GPUs of 280 ms, 1 s and 4 s a frame run ambient frames about half the time while a change waits for one of their frames at most | The late-frame rule alone (blind where frames are never late); four display intervals throughout (held a GPU that keeps up after a stall); 250 ms from the start (a slow GPU queues 250 ms of frames first); counting frames that finish together as a GPU that keeps up when the oldest fence was replaced; pacing every frame by its fence in every browser (a fence measures latency, which throttled fast GPUs: the 2026-11-07 row) |
| 2026-12-16 | A target made at the drawing buffer's size (the scene's multisample target, the highlight pulse's kept layers, the density ink's targets and reduction levels, the velocity trails, the smoke's target) asks the context nothing synchronous when made: limits are read once, and whether memory held it is read once the GPU has run the frame that made it (`deferFramebufferCheck`, `setFrameOwner`, `rendering/gl-errors.js`). One refused then is let go: antialiasing or the kept layer off at that size, the trails at the next quality, the smoke giving way to points, the ink made once more after the kept memory is let go; and the scene is drawn again | Each was checked with `checkFramebufferStatus` inside the first frame at a new size, a synchronous round trip that waits for every command queued before it. With Firefox on Apple's software renderer (what hosted macOS runners give Firefox), turning a phone at device pixel ratio 3 (`mobile-sidebar-geometry.spec.mjs`, 1170×2532 to 2532×1170) held the page 4.6 s in that one call (0.5 s at ratio 1) and the frame 9.3 s in all, while a full redraw at the same size held it 0 to 1 ms: the call waited for the frames queued before it, about 3 to 5 s each of GPU time at that size. GPU engines were not held (Chromium, Firefox and WebKit on an Apple M1 Pro: the turn 0.13 to 0.30 s, the frame 1 to 2 ms). The ink (2 framebuffer checks and a `getError` a size, plus one check a reduction level), the trails (a `getError` and a check for each of four targets) and the smoke (three `getError` reads and a check) did the same at every resize while they were on. Now no animation-frame callback of the turn runs longer than 6 ms (was 4,590 ms) and the frame costs 1 ms at ratio 3 and 1; the turn still takes about 13.5 s there, all of it the software renderer drawing full frames at that size, and `mobile-sidebar-geometry.spec.mjs` on that renderer passes five runs in five, each phone in 24 to 32 s against its 90 s budget | A completeness check in the frame; checking only the first allocation (a size is what changes, and only the GPU knows whether it holds the memory); reusing a larger target across sizes (a turn grows a side, and a target larger than the canvas costs every frame's clear) |
| 2026-12-20 | A program let go of while the GPU links it is deleted once its link is complete (`deleteWhenLinked`, `rendering/gl-utils.js`; the owners link with `startLink` and read with `linkIsSettled` and `readLinkStatus`): smoke's noise programs, the pulse mask's, the backdrop looks', and a batch that fails partway | With KHR_parallel_shader_compile enabled, Chromium on ANGLE over OpenGL goes on asking a program it links for its completion after the page deleted it (`glGetProgramiv: Program object expected`) and leaves INVALID_VALUE (0x501) in the error queue. On a Tesla V100, smoke entered, left while its noise was made and entered again stopped, in every run: the second start read that error as its own. Not deleting, deleting after completion, or not enabling the extension each raised nothing; keeping only the shaders still did | Reading LINK_STATUS before deleting: it holds the page for the whole link (110 ms for one noise program there); not enabling the extension: every status read would wait |
| 2026-12-20 | Work that checks the error queue at its end settles what it finds there at its start and goes on (`settleEarlierWebGLErrors`, `rendering/gl-errors.js`): the steps of smoke's noise, smoke's programs, density, derived volumes and density texture, and the point stores made ahead of a dataset | The work has made no call yet, so the error is not its own: refusing took smoke, or a dataset, from the person for an earlier fault, and did not undo it. The error is not lost: the deferred checks outstanding run again and name the call, or the page says it once. A check at the end of work still fails it, since the error may then be its own | Draining the queue silently; refusing the start |
| 2026-12-21 | Until smoke's cloud-noise textures exist, smoke mode draws the cells as points: the smoke renderer's call that frame only starts or settles the frame-batched build (`renderSmokeCloud`, `rendering/viewer.js`), and the first frame after the build draws the cloud | The viewer cleared the plot and drew the backdrop alone until the textures were ready: at the default 128³ noise the plot was blank 14 s on SwiftShader, 10.7 s in Chromium and 4.1 s in WebKit on the fixture of `renderer-smoke.spec.mjs`. Smoke draws the live view alone and refuses kept views, so the points path draws the same single view | A blank plot while the cloud is prepared |
| 2026-12-22 | On a renderer slower than the display, the animation frame right after a drawn frame that held the page is run without drawing (`rendering/frame-rest.js`) | Chromium on SwiftShader drew frames back to back and each turn of the wheel waited two to five of them: on 11,769 cells at pixel density 2 (180 to 217 ms a frame), 40 turns of the wheel in 2.5 s took 23 s to be drawn, each about 1.0 s after it was made, and now 9 s, 0.42 s after; at density 1 (50 ms a frame) 6.2 s and 0.26 s after, now 2.7 s and 0.12 s; on 560,646 cells 19 s and now 10 s. The time between two pictures is the same or one display frame longer. Firefox and WebKit on Linux without a GPU are no worse, and on a V100 no frame reaches the bound | Waiting until the last frame's fence has passed (it has, when that animation frame starts, and Firefox's frames came further apart); resting only from 58 ms on, which left the 50 ms frames queued; drawing at a lower resolution while the view moves |
| 2026-12-22 | No frame is asked for while the noise of a flowing cloud is made, and an opening is not measured on the cloud's frames | The points drawn meanwhile are the same picture: at the default speed they were drawn again in every display frame until the noise was ready, every cell of them, on the GPU that was making the noise. The cloud's march says nothing of a frame of every cell: measured as one, a slow cloud turned level of detail on for points that needed none | Asking for frames at a lower rate; measuring the points behind the cloud, a frame nobody sees |
| 2026-12-23 | A backdrop look the screen cannot draw is said in a notice with its reason; the select keeps the choice | The plot stayed at the look's plain color and only the console knew why, while a figure of the same view was refused in words | Going back to the background before: the choice is kept in the session, and another GPU, or the next try, draws it |
| 2026-12-22 | A restored context with no room for the density ink's targets keeps the view, in the look the ink was entered from | The refusal ended the restore, and the whole viewer stayed lost until a reload, for a look the view can do without | Leaving the ink before every restore: most contexts come back with the room they had |
| 2026-12-23 | What changes the plot over several turns waits while the graphics are away (`rendering/graphics-return.js`): before an action begins and before each step that follows a read. It asks the context itself (`isContextLost`) and not only its event | A result that landed in the second between a loss and its restore was refused with "Connectivity dataset cleanup failed.", the chain a person had left running ended there, and putting back what was shown was refused too. The context is lost some time before `webglcontextlost` arrives | A viewer that queues the calls it cannot run (each would be of a state since replaced), a second try of what was refused (a step half done is not undone), and waiting inside an action already in flight at the gate: the session captured at the loss waits for those (`whenApplied`) |
| 2026-12-15 | A backdrop bake's GPU time per texel is the median of its bands' (`texelRateOf`, `rendering/backdrops/backdrop-look-renderer.js`), not the level's total time over its texels | A band's fence also waits for the work the GPU ran before it. On Firefox's Apple Software Renderer, the first band of the Abyss sky waited behind a frame of about 4 s the page drew as the bake began: the 128² level measured 4.6 s, the tile was cut into 512 bands one row high, and the look took 112–174 s to show. The median leaves that band out: on the same renderer the Abyss look now shows after 6.6–7.1 s, against 112–174 s before (6.3–6.9 s with flagged polls on the same code); on the GPU the bake is as fast as with flagged polls (median of six alternating runs: Firefox 87.5 ms, 80–89, against 97 ms, 84–98; Chromium 374.5 ms, 358–388, against 367.5 ms, 345–400), in six sky bands and 128 tile bands | The mean over the level (one held band sizes every later band); the smallest band's rate (a band that passed early by chance sizes bands too large) |
| 2026-12-25 | A band of a backdrop's bake is of columns 128 texels wide, or of a still's cells, never of a face's whole width (`wholeOf`, `bakeAreas`, `rendering/backdrops/backdrop-look-renderer.js`), and what has no level before it to measure the GPU is measured by its first three bands alone (`texelsPerBandIn`) | A software rasterizer shares a draw out among its threads by rows. On a slow one a band within its 16 ms was one row across a face, the work of one thread: 47 µs a texel of Aurora in Chromium's SwiftShader on 4 CPUs, and 10 µs in cells. Measured by every band so far, such bands made the next ones smaller still, and so would a busy page, which looks at a fence late | A larger budget (66 ms brought rows to 11 µs, and holds the screen's frames for as long) |
| 2026-12-16 | A frame after the loop stopped counts from when it was asked for, every other frame from the frame before; a transition (a backdrop look's fade-in, the grid's and the studio's fades, the studio surface's crossfade) takes that time uncapped, camera motion at most 0.25 s (`rendering/frame-clock.js`) | On hosted macOS Firefox (Apple Software Renderer) `graphics-context-restore.spec.mjs` waited 60 s for the Nebula look and saw its fade stop at 0.8686 (run 49790160914; 0.9257, 0.8771 and 0.24 in three earlier runs): the bake landed after 36 s, its first frame advanced the fade by the 54 ms since the frame before (0.154), the next frame came 18 s later and advanced it by the cap, 0.25 s (0.869), and the third would have come after the wait. With each frame's step capped, a 0.35 s fade lasted three frames wherever a frame takes longer than 0.25 s. The cap guards the camera against a stall; a fade's end is its target, and reaching it after a stall is right. And the first frame after a still page counted from the last frame before it, capped: a fade asked for after a quarter second of stillness started 71 % (a look) or 75 % (the grid) through, on every GPU, and a wheel turn's first frame closed 91 % of the zoom (`updateSmoothZoom`, 15 % per sixtieth of a second over a quarter second). A loop the ambient pacer holds is not stopped: a flow or a pulse keeps its time. Measured on a local Mac's Apple Software Renderer (Firefox, `webgl.forbid-hardware`): the look's bake lands after 22 s, the second frame of its fade comes 33 ms after the first and the third 12.2 s later, at opacity 1 (the capped step would have needed a fourth); the spec passed 20 of 20 there and 3 of 3 per GPU engine. On a GPU a fade now runs its 0.35 s instead of the remaining tenth of a second after stillness | A longer wait in the spec; the cap for transitions; a fade advanced by uncapped time since the last frame before a stop (it would end in its first frame after any stillness) |
| 2026-12-22 | A tissue is turned in the coordinates, not in the camera, and by its array's name | Views share a camera and a tissue's pane stands beside a UMAP's; a camera turned over would mirror every overlay, pick and figure path on its own. `spatial` is what every tool names the array, and a person can say otherwise | A flipped projection; reading the way up from the values |
| 2026-12-22 | A tissue's image is drawn from the tiles of its stored sizes, by one rule for a small image and a full-resolution one | One path holds a Visium `hires` of 2,000 pixels (one tile) and a `fullres` of 25,000 (a gigabyte, of which a pane shows a few megabytes). Rectangles that never overlap let the image be faded without seams | One texture an image: a `fullres` is past every device's largest texture; a second path for large images |
| 2026-12-25 | The gray of cells with no value over a tissue's images is made from every image of the layout, and the coarsest size of each is read for it whether or not a pane is drawn (`readForTone`, `rendering/tissue-images.js`); a figure waits for that, and the figure preview is told when it comes | Only a drawn pane read the images. A figure of a view nobody had seen drew these cells in the gray of its black background, 27, and the same figure in sight in that of the image, 226. Of several sections the gray was of those that had been in view, so it depended on where the camera had been | Making the color in the figure: the screen's would still depend on what had been in view |
| 2026-12-22 | A finer size of the image is used from half a pixel of the screen a pixel on, not from two pixels of the screen a pixel of the coarser one | Files keep sizes far apart: 12 times between `hires` and `fullres`. By the coarser pixel, a pane would ask for `fullres` where six of its pixels, each way, share one of the screen: a hundred tiles for one pane | Waiting for the coarser pixel to cover two |
| 2026-12-22 | An image lies only under the coordinates its scale is counted in, and under the sections laid side by side from them | The scale of `uns['spatial']` says nothing of coordinates moved elsewhere. Images of several sections at one origin would lie on each other, as the sections do | Drawing the images of the section filtered to: it hides the others only where the view does |
| 2026-12-22 | While no point size is chosen, spots of a known width are drawn at it, in every view, as long as one view shows their tissue | The size that covers the data's area once makes the spots of a full slide touch, and the image under them cannot be seen. One size for all views is the point size's rule everywhere; following the focused view would change every pane at a click | A size a view; a button for the true size: the first look would still hide the tissue |
| 2026-12-22 | No scale bar without a known unit, and none on a plane seen at an angle | A bar in "units" says nothing a reader can use, and one length is right at one depth only | A bar of unnamed units; a bar in 3-D |

### Stores, orders, trees and the frame

A date written "by 2026-11-12" is the day the entry was first written into this record,
where the day of the decision itself was not recorded.

| When | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-11-12 | Positions are never padded to XYZ: a stream holds the embedding's own components | A 2D embedding costs 8 bytes a point instead of 12 on both the CPU and the GPU and is normalized in place instead of copied | A padded copy of every 2D and 1D stream |
| by 2026-11-12 | A color store is RGBA8, 4 bytes a point, in the live and the kept views | A kept view's store was once packed RGB, 3 bytes a point, but Metal needs a 4-byte vertex stride, so ANGLE kept a converted 4-byte copy of that store and converted it again after every write | Packed RGB for kept views |
| by 2026-11-12 | Position and color streams are not merged into one interleaved record | A recolor would have to repack and re-upload the positions beside every color, four times the bytes it needs | An interleaved vertex record |
| by 2026-11-12 | Per-point textures are linear textures (`TEXTURE_2D_ARRAY`) | A single 2D texture capped them at `MAX_TEXTURE_SIZE²` items: 67,108,864 on a GPU that reports 8,192 (Firefox on macOS), so a 3D position gather (three words a point) failed there above 22.4M points, and the velocity overlay refused datasets above 67.1M cells there (268M where the engine reports 16,384) | One 2D texture for per-cell data |
| by 2026-11-12 | No draw submits more than 2^24 vertices (`drawPointsInSegments`) | Firefox refuses a draw over 30,000,000 vertex ids with `INVALID_OPERATION` and draws nothing; a 100M-point frame costs at most 6 extra calls | One draw a pass |
| by 2026-11-12 | No buffer holds more than one segment of points (16,777,216 slots: 192 MiB of 3D positions, 64 MiB of colors) | A WebGL buffer is capped by bytes (Chromium 2^31 − 2^21, Firefox 2^31 − 1, WebKit 2^32 − 1), so one buffer of 3D positions (12 bytes a point) would stop at 178.8M points on Chromium, and Direct3D 11 caps one resource lower still. The highlight renderer's slot-word buffer (4 bytes a slot) stays one buffer, which binds at 536M points on Chromium | One buffer a store |
| by 2026-11-12 | A per-cell array an engine refuses as an `ArrayBuffer` is made in a WebAssembly memory | An engine grants one `ArrayBuffer` up to a size of its own, which has changed between builds ({doc}`27_decisions_memory_model`; on Chromium 151 it was 2,145,386,496 bytes, where 3D positions would stop at 178.8M cells). Nothing assumes a size: an array the engine refuses is made in a WebAssembly memory, which a typed array views whole (2^32 bytes in a 32-bit one; more in a 64-bit one where the engine makes those). Chromium keeps about 120 memories alive in one page, so only arrays the engine refuses take one. A memory's buffer cannot be transferred, and cloning a typed array copies its whole buffer, so such an array crosses threads in pieces of at most 192 MiB | A page limit at the engine's `ArrayBuffer` cap |
| by 2026-11-12 | A 3D store of cells in rank order takes its tree's order band by band; a tree built under a stale priority is dropped when it lands | A culling tree requested before a priority-ordered dataset's priority was set landed after it, was taken whole in one frame, and made the next tree's order be taken whole too (a 3.1 s frame at 100M 3D) | Taking an order whole in one frame for cells in rank order |
| by 2026-11-12 | Adoption checks are read late (`deferWebGLErrorCheck`) and the permute pass reads its attribute's generic value from the state shadow | In Chromium every `getError` is a round trip that waits for all commands queued before it; on Firefox and WebKit the read waits for the GPU (10-13 ms after a 10M-point write; Chromium under 1 ms) | A synchronous `getError` after every write |
| by 2026-11-12 | The vertex attribute that read a gather range lets go of it onto the gather's own anchor buffer, never onto no buffer (`releaseVertexAttribute`) | Chromium's command-buffer client never sends a vertex attribute pointer made with no `ARRAY_BUFFER` bound to its GPU process, so the vertex array kept the store's last segment, and the next gather writing that segment with it bound drew `INVALID_OPERATION` ("a transform feedback buffer that would be written to is also bound to a non-transform-feedback target"): a kept view of more than one segment (16.7M cells) could not be recolored. Releasing also frees a dormant kept view's color store when it is released for memory: on Chromium its vertex arrays kept every segment allocated (128 MiB measured for 32M cells) | A pointer made with no buffer bound |
| by 2026-11-12 | The gather takes its source one chunk at a time above 16,777,216 points (`GATHER_CHUNK_POINTS`) | A whole-source texture was 1.2 GB beside the 1.2 GB store at 100M 3D points; Chromium refuses it (`INVALID_OPERATION` on its storage; the 800 MB texture of 100M 2D points is accepted), the refusal threw in every frame, and the view drew all 100M points at every forced level with no message. The transient memory is now 2 × 192 MiB at any size. An adoption the GPU refuses says so once, draws at full detail and tries again when LOD or culling is toggled | A whole-source gather texture; a silent refusal |
| by 2026-11-12 | The gather uploads from page memory with a texture, not from a `PIXEL_UNPACK_BUFFER` | An upload from the store bound as `PIXEL_UNPACK_BUFFER` is the obvious copy, but Firefox on macOS warns on every one | `PIXEL_UNPACK_BUFFER` uploads |
| by 2026-11-12 | The tree crosses from the worker as typed arrays (`encodeSpatialTree`) | A structured clone of a 10M-point octree's 38,568 node objects took 35 ms on the main thread; decoding and installing it takes 10-11 ms | Structured clone of tree nodes |
| by 2026-11-12 | Trees are built in the worker, one at a time, from slices | Building on the main thread took about 2.2 s at 10M points. Levels of detail come up for 100,000,000 points, where the whole-build projection refused them (6.2 GB projected over a 4.1 GiB cap). Four panes of four 3D representations used to post all four position copies into the worker's queue at once; now it holds one | A tree build on the main thread; every position copy queued at once |
| 2026-12-22 | A field's category colors are written and given to the GPU only when they differ from those the view holds and has published (`holdsPublishedCategoryColors`, `state/managers/per-cell-array-ownership.js`), and an unchecked category is gray only while its filter is off | A legend click wrote gray into the cells it hid and gave every cell's color to the GPU again. At 20,000,000 cells it uploads 20 MB instead of 100, and its picture comes in 147-234 ms instead of 244-374 (V100S); without a GPU, 560,646 cells take 115-128 ms instead of 279-323, and six clicks in 0.7 s are drawn 0.1 s behind instead of 1.7 | Uploading only the cells of the category clicked: they lie all over the store |
| 2026-12-23 | The viewer is sent nothing it holds: a view's transparency and the live view's colors only when their array is another or was written since (`_pushTransparencyToViewer`, `_pushColorsToViewer`, `state/managers/view-context-viewer-sync.js`), a kept view's colors only when the array is another (`updateSnapshotAttributes`, `rendering/viewer.js`) | Making a view active sent all its colors again, 4 bytes a cell, changed or not: at each click on another pane, a second time after keeping a view, and once a view for every change that visits all views. Four views, Tesla V100, Xeon 8280L, colors no longer sent: the page's longest frame at the first change of the active view after three were kept 148 to 206 ms before and under 1 ms after at 10 million cells (three rounds), 512 to 524 ms and under 1 ms at 30 million (two rounds) | Comparing the bytes at each focus: the transparency's, compared so, held the page 55 to 86 ms at 10 million cells and 138 to 169 ms at 30 million when all four views were visited in turn |
| 2026-12-23 | A draw order has its levels' bands from the start, whether level of detail is on or off (`dealToUnits`, `rendering/high-perf/draw-order.js`), and a view builds one tree for its positions (`rendering/high-perf/spatial-tree-builds.js`) | One order is one picture: an order without bands until level of detail was asked for changed the picture at the switch. A second tree was once built over the same positions for it: on a V100 (Xeon 8280L, 3-D) the view was at rest after 4.2 s at 10 million cells and 16 s at 30 million, against 0.4 s and 1.6 s with the bands made of the tree that is there. The bands' price where both are off, 10 million cells of a file in its own order in 3-D, V100, Xeon Gold 6226R, the GPU's time a frame: 2.2 ms with and 2.3 without for the whole cloud turning, 1.5 and 1.4 for a near view, 0.5 and 0.3 for a near view culled | The leaves' own order until a person asks for level of detail |
| 2026-12-23 | Which of the cells at one place is seen is said by their priority, never by their row: a draw order is band, then an area of the map or a leaf of a 3-D tree, then priority rank, one order for the screen, picking, kept views and figures, and no map is drawn before it has it (`mapDrawOrder`, `rendering/high-perf/map-orders.js`) | Two samples of equal size on the same places, one stored after the other: of the places both cover, the second showed on all as the file was opened, on 99% after a hover had built the tree, and on 57 to 61% with level of detail on. A figure of two joined samples said which one was stored last, and the switch of a drawing setting changed it. Now each shows on half in every one of these | The file's order. Priority rank alone, with no areas: a culled near view of a flat map costs more (V100, 10 million cells: 1.07 ms against 0.72; 16 CPUs of an EPYC 9745 and no card, 4 million: 333 against 200). Drawing at once and putting the cells in order when it is made: a picture that changes by itself. In 3-D, fixed boxes in the leaves' place, one order before the tree and after: to deal 10 million cells to them takes 2.5 s in the worker (Xeon Gold 6248R, busy) where their priority order takes 0.5 s, and the first picture waits for it; so dots of two leaves may blend the other way round at their soft edges once the tree is there |
| 2026-12-23 | The next cells' stores are asked about once the card has made them, and filled 8 ms a task, before anything is replaced; made-up cells go the same way as a file's (`makeStoresAhead`, `app/dataset/stores-ahead.js`) | The page waited for the card to make the stores (89 ms at 10 million cells of a file), the first frame sent every position, and the benchmark's cells did both in the task that showed them, after a walk over all of them in the page for their bounds and one more for values that are no numbers: their worker does both now. V100, Xeon 8280L, the page's longest task of an opening: made-up cells 78 ms before and under 50 ms after at 1 million, 264 and 68 ms at 5 million, 464 and 90 ms at 10 million, at rest as soon as before. A file of 10 million cells: its first frame 83 and 49 ms, all holds over 50 ms together, the app's start among them, 1,021 and 881 ms (five rounds each) | A way of its own for the benchmark: what it measures would be no opening a person has |
| 2026-12-23 | The frames that try the automatic level of detail and culling are measured and not seen: the canvas's picture is kept before them and put back after each (`rendering/held-picture.js`) | Where the choice was not worth it a part of the cells vanished and came back: on software graphics (EPYC 9745, 8 CPUs) 3,696 cells, then 1,000 for 3 frames, then 3,696 again at the first switch to two dimensions, and 131,636, 18,175 for 3 frames and 131,636 on another file; on such a machine again at every framing measured afresh | Drawing them into a target of their own: another path than the frame being measured. Fewer frames: three is what an answer needs (`answerOf`) |
| 2026-12-23 | A view takes the level of detail its camera asks for in one frame, however far it is (`selectLodLevel`, `rendering/high-perf/lod-levels.js`); the hysteresis (0.7 of a level) only keeps a level | One level a frame showed a camera that jumped (a reset, a view opened, a session) through every level between, a quarter more or fewer cells each, and could stop one level short of what the same camera draws in a fresh view: from a quarter of the opening distance to three times it, 60,000 cells changed over seven frames after the jump's own | A step a frame, and the frames the viewer asked for to finish them |
| 2026-12-23 | A recolor's gather is checked once the GPU has run it, and each chunk of it has a source texture of its own (`_writeOrderedColors`, `high-perf-renderer.js`; `_gatherByChunks`, `high-perf/gpu-permute.js`). A gather found refused puts its store in source order, in which colors are written with no gather | The page read the error queue after each chunk, and wrote the next chunk into a texture the GPU still read: both wait for the GPU. V100, Xeon 8280L, level of detail and culling on: the page's longest frame of a new color at 30 million cells was 191 ms (152 to 244) and is 147 ms (108 to 168); at 10 million, one chunk, 40 and 38 ms | One source texture for all chunks (it waits as above), and reading the errors sooner |
| 2026-12-23 | A view kept takes its colors from a store on the card that holds them (`_storeHoldingColors`, `high-perf-renderer.js`; `PointStore#copyFrom`), and its transparency is sent once: the viewer made the view of it (`applySnapshotConfigToView`, `state/managers/view-context-core.js`) | The page sent all the colors again, for the card to put in the store's order, though the view kept from holds the same array in the same order; and the transparency went twice, as the view was made and as it became active. V100, Xeon 8280L, three views kept one after another: the page's longest task 82 to 103 ms before and under 55 ms after at 10 million cells (six rounds), 235 to 317 ms and 139 to 148 ms at 30 million (four rounds). What is left at 30 million is mostly the sending of the transparency, once a view | One color store for views that show the same colors: a view keeps its own when the other is colored anew, so the first new color would make a store while the person waits |
| by 2026-11-12 | An Apply of a larger or smaller share writes into storage sized for its target (`capacity`) | A step that allocated or read the error queue waited for every command before it: at 10M cells the read-backs of each step cost 144 ms, with 100 ms more for the new texture | A new allocation, a GPU copy or a `gl.getError` a step |
| by 2026-11-12 | One record of a level (`LodMembership`) with one validator; consumers check the fields they read, never the set of keys | Six hand-made copies that pinned the key set made picking and the KNN edges throw at every rank-order level | Hand-made copies of the record |
| 2026-12-22 | A lookup under the pointer reads the leaves whose own dots can reach it: each box of the tree is held to the reach of a dot at its nearest corner (`SpatialIndex#visitDotCandidates`), and a flat layout's missing dimensions count as 0, not as the depth the tree pads them with | It read every leaf within the widest sprite a view may draw, 160 CSS pixels, around dots of two or three: millions of cells under a pointer that moves or rests. Over 121 places of a 2-D layout of 20,000,000 cells a lookup held the page 258 ms at the median and 1.7 s at most, now 0.2 and 10 ms; in 3-D 291 ms and 1.4 s, now 2.3 and 25 ms (Chromium, Xeon 8280L with a V100); at 4,000,000 cells 106 and 195 ms, now 0.3 and 1.5 ms. A press before the tree has landed still reads every cell; cells too far for any dot are left out by products before their dot is sized, and 20,000,000 take 0.5 s instead of 2.4 to 3.0 (Node, EPYC 9745) | One rectangle for the whole pane, as wide as its largest dot: in 3-D that is the cell nearest the camera, often at the cap |
| 2026-12-22 | Where dots overlap in a 1-D or 2-D view, picking takes the one drawn last, found in its own draw unit's run of a band by bisection (`lastDrawnOf`, `rendering/high-perf/draw-order.js`) | The nearest center decided, though the dots are painted in the store's order: at a point size of 16 the cell named was not the one seen at 59 % of the places tried | The slot of every cell kept beside the order: 4 bytes a cell for a question asked of a few cells under a pointer |
| 2026-12-24 | A wait for the page's next frame that something else depends on goes through `utils/next-frame.js` (`inNextFrame`, `yieldToFrame`), which ends with the frame or as soon as the page draws none: hidden, out of sight (an `IntersectionObserver` of the page's root) or not displayed. What a background look makes of the cells is begun by whoever needs it (`follow`, `backdrop-look-renderer.js`), and its slices run on macrotasks while the page draws none | A browser calls a frame of another origin that is scrolled out of sight `visible`, and Chromium and WebKit draw no frame of it, Firefox one a second. A figure with a baked background, or of the smoke, waited there without end, as did a computation, whose workers start one a frame. A hidden page gives timers and idle moments about once a second: a figure's *Nebula* had not come after two minutes (Chromium, its timers held to that by the test) | `document.visibilityState` alone; a limit on the wait, which a slow frame reaches too; drawing a frame nobody sees, whose cost no display holds back |
| by 2026-11-12 | Input that changes what is drawn is queued with `runBeforeNextFrame` | Animation-frame callbacks run in registration order and the viewer re-registers its own at the start of every frame, so a control that waited for its own animation frame ran after the viewer and showed every slider step a frame late: 50 to 90 ms of latency at 10M cells in four views | An animation frame of a control's own |
| by 2026-11-12 | The frame loop draws two more frames after the last cause, with no wall-clock window | A wall-clock window kept a fast display drawing 60-120 identical frames after every change; a renderer that takes seconds per frame now spends two frames on a change, not a dozen | A time window after a change |
| by 2026-11-12 | `getError` and `isTexture` run only where a failure can appear | `gl.getError()` is a synchronous round trip that waits for every queued command, the previous frame's point draws included: a filter tick at 10M points in four views spent 40 of its 75 ms waiting there. A highlight word store sized anew is cleared by the GPU process before the check can answer (160 MB: 42 ms), so it keeps its store when it fits. Re-binding a deleted texture raised `INVALID_OPERATION` (0x502) that a later dataset switch reported as its own | A read of the error queue at every write |
| by 2026-11-12 | Hidden vertices are pushed outside the clip volume as well as sized to zero, in every vertex shader that draws per-cell geometry, with no exception list | The driver's minimum aliased point size is one pixel (`ALIASED_POINT_SIZE_RANGE` starts at 1.0 on ANGLE Metal, Apple M1 Pro), so a zero-size point is still assembled, rasterized and shaded: a shipped-shader point with alpha 0 lit 1 pixel with multisampling off and 4 with it on, where the same point moved outside the clip volume lit none; at ten million points with everything hidden the GPU frame cost 12 times what it needed and hiding 90% of the dataset rendered no faster than showing all. The ultralight fragment shader has no `discard`, so hidden points were writing depth and occluding visible ones, and a centroid of a category with no visible members occluded real points (1024x768, single-sample, 4,096 visible points with 4,096 hidden in front: without the rejection hidden points took 4,096 pixels from visible ones, with it none, and the framebuffer digest is the same with and without it) | Zero size as the only rejection |
| by 2026-11-12 | One sprite-size function for every shader quality (`pointSpriteSize`) | A higher ceiling in the lighter shaders once made them draw larger sprites than `full`, so the "faster" quality was up to 1.93× slower at close range, and a ring sized by its own copy of the clamp sat inside its dot | A copy of the clamp in a shader |
| 2026-11-11 | The sprite cap is 160 px (128 before; superseded in part on 2026-12-21: 160 CSS pixels, the row below) and the slider ends at the cap (before any session was saved with it; a position stored under the old anchor means a size at most 3.4% smaller) | The slider's top was 200: a size above the 160-pixel cap draws the cap for every cell nearer the camera than the perspective scale, so the travel from position 96.5 to 100 drew 160 px for every cell while the readout climbed to 200. The curve was once a `0.25` in the sidebar module and a second `0.25` in `viewer.setPointSize`; lowering the reachable minimum in one place and not the other made the slider throw at its own low end. The reachable minimum, 0.053, is well below the `0.5` clamp floor because sizes under about 0.5 device pixels are distinguishable only where perspective size scaling lifts the rendered size back above the clamp | Two copies of the curve; a slider range past what can be drawn |
| 2026-12-21 (owner) | A point size counts CSS pixels. The cap: `pointSpriteCap(gpuMax, pixelRatio)` is 160 times the canvas's drawn pixels per CSS pixel (`getPresentedLayout`), within the GPU's largest point, which the viewer reads once per context (a frame that changes size asks the GPU nothing); a figure's raster zoom is bounded by the export GPU's largest point over the pane's own cap (`spriteZoomLimit`, `utils/plot-fit.js`). Below the cap: the plain part of the sprite is the point size times the pane's pixel ratio (`u_pointPixelRatio`, set by every pass that sizes a point: the renderer's, the highlight, the centroids, the projectiles, the figure export from `renderState.pixelRatio`; picking and the read-cell estimate use the same ratio); the perspective part already followed the drawn viewport. The velocity overlay's particles follow the same rule: their size and bounds are CSS pixels, the ratio applied in the shader (`u_pointPixelRatio`), where the size had been multiplied by the ratio before a perspective part that already followed the drawn viewport, twice as wide on a 2× screen | At 160 device pixels the largest cells were half as wide on a 2× screen (WebKit, a Retina display) as on a 1× one, and below the cap a cell was `(1 − a) · p / 2` CSS pixels narrower there, so one session looked different by screen | A cap in device pixels documented as such; a zoom limit computed for a 160-pixel cap whatever the screen; folding the ratio into `u_pointSize` and `u_pointScale` (the depth yield of the read-cell layer reads `u_pointScale` as drawn pixels) |
| 2026-12-21 | A line's width counts CSS pixels, as a point size does: every line program takes its half width from `lineHalfWidth(widthCss, pixelRatio)` of `LINE_QUAD_GLSL` (`rendering/shaders/edge-grid-shaders.js`), the connectivity edges at the canvas's drawn pixels per CSS pixel (`u_pixelRatio`, the ratio the points take), the PAGA graph's edges at the page's; a line is never under one drawn pixel. The edge controls show the viewer's line from the start (its color, opacity and width: `getConnectivityColor`, `getConnectivityAlpha`, `getConnectivityLineWidth`), the markup holding no value of its own | The connectivity edges took their width in drawing-buffer pixels, so a 1.0 line was half as wide on a 2× screen as on a 1× one (the PAGA graph's lines already counted CSS pixels); the Edge color swatch had no value and showed black while the edges were drawn #4d4d4d, and a session recorded that black | A floor of one CSS pixel (a line thinner than a drawn pixel loses fragments); a second home for the line's defaults in the markup |
| 2026-12-22 | Nothing the page draws has a length in drawn pixels, except a dither, whose grain is one drawn pixel by design. The velocity overlay's glow: its targets are sized in CSS pixels (`BLOOM_TEXEL_CSS_PX`, 2, never finer than two trail texels), the threshold pass reads every trail texel under a glow texel (`bloomTaps`), and the blurs step by CSS pixels as shares of the pane (`bloomBlurSize`), so the same trails glow the same, to the texel, at ratios 1 and 2 (`tests/browser/velocity-pass-pixels.spec.mjs`); the composite reads the target the last pass wrote (`glowIdx`), with no pass to copy it back; its film grain is one grain a CSS pixel; the overlays take the points' ratio, the canvas's own drawn pixels per CSS pixel, where they took `window.devicePixelRatio`. The Abyss's motes: at most `MOTE_SPRITE_MAX_CSS_PX` (64) CSS pixels wide, within the GPU's largest point, and a figure's look is drawn no larger than its motes fit that point (`spriteScaleLimit`), then scaled up. The 3-D compass's crosshair: two quads one CSS pixel wide by the line programs' `LINE_QUAD_GLSL`, in the compass's own program. The density ink's blocks: below | The glow was half as wide on a 2× screen and its passes cost four times as much there; the widest motes were half as wide on a 2× screen, and in a figure drawn twice the pane's size; the compass's crosshair was a GPU line, one drawn pixel wide | Scaling the glow's blur by the ratio over targets that grow with it (the same picture for four times the work, and gaps between samples 8 texels apart); a cap for the motes in drawn pixels |
| by 2026-11-12 | Fog is one model: one GLSL, two uniforms, thinning instead of color mixing | Before, each layer restated the law inline with its own terms (the anchor by eye depth, the velocity overlay squared, edges with their own alpha floor), so the layers of one scene faded at different rates. Thinning is exactly the picture the color-mixing law drew over a backdrop of the fog color, and fades a fogged point into what is really behind it elsewhere. With fog off a point is drawn at full opacity | A law restated per layer |
| by 2026-11-12 | The 2D no-depth point shaders antialias the disc edge by coverage | MSAA cannot smooth a point sprite's edge: the fragment shader usually runs once per pixel (not on every GPU: 2026-12-14 below), and a discard or zero alpha removes every sample of it | A hard disc edge in 1D and 2D |
| by 2026-11-12 | Antialiasing is the app's multisampled target, not a context attribute | It is worth about a fifth of the frame at point size 0.75 and a third at large sizes in 3D, and about twice the GPU time in a dense 2D view where nothing is depth-rejected, the one measured lever; `antialias` is a context-creation attribute and the app has no path to a second context, so the setting is the app's own multisampled renderbuffer (`rendering/scene-msaa-target.js`): live, with three states, applying to the next frame with no reload (the control used to say it applied on the next load), and `auto` follows the cell count and the dimension (`AUTOMATIC_ANTIALIAS_CELL_LIMIT_FLAT`, 200,000 cells for a 1D or 2D view, where the antialiased frame fits a 120 Hz budget on far smaller GPUs). A click is the choice even where the browser keeps no storage (it was rolled back there), and a session restore must not dispatch `change`: that made a session the last writer of a device preference, so antialiasing could never stay off after a reload | A context-creation attribute |
| by 2026-11-12 | `sculpted` is opaque by design | The only way to soften an edge with depth writes on, without the background showing through a nearer point, is alpha to coverage on a multisampled target | A translucent `sculpted` |
| by 2026-11-12 | Smoke volume memory does not depend on the grid | The transient float atlases peak below 50 MiB at 128³ | A grid cap as a memory lever |
| by 2026-11-12 | Fixed-function GL state (`isEnabled`, `getParameter` of `ACTIVE_TEXTURE`, `VIEWPORT`, `SCISSOR_BOX`, `COLOR_WRITEMASK`, the blend functions and equations, `COLOR_CLEAR_VALUE`, the enable capabilities, a generic attribute's value) is read from a shadow of the context (`rendering/gl-state-shadow.js`), never asked of it per frame | In Firefox and WebKit these reads are round trips to the GPU process that first run every queued command: behind one 64 MB texture upload 6-8 ms in Firefox and 16-24 ms in WebKit, 0 ms for a binding or a pixel-store parameter in every engine. Chromium answers `getVertexAttrib(CURRENT_VERTEX_ATTRIB)` the same way. The backdrop look asked three of the waiting kind per pane per frame, the GPU gather one per draw-order change | Reading state from the context in a frame |
| by 2026-11-12 | The shadow is primed again after `WEBGL_lose_context` and a restore (`primeGlState`), and the viewer sets its clear color again in `restoreLostGraphics` | In Firefox 159 the shadow kept answering with the values from before the loss (clear color the background, the context's own transparent black), and the highlight pulse's sample reset drew the former where whole frames cleared to the latter; a restored page cleared every frame to transparent black under a black, white or grid background | Keeping the shadow across a context restore |
| 2026-11-22 | Each setter the shadow wraps (`viewport`, `scissor`, `colorMask`, `clearColor`, `blendFunc`, `blendFuncSeparate`, `blendEquation`, `blendEquationSeparate`, the generic vertex attributes) writes the value it keeps in place; the getters answer copies, so a value read before a later setter keeps what it read (`gl-state-shadow-contract`) | Every pane calls `viewport` each frame (a grid `scissor` too) and every pass sets blending, so the setters made a new array or object a call: a steady frame made an `Int32Array` a pane, 24 arrays over 24 single-pane frames and 96 over 24 frames of a two-pane grid; none now ({doc}`38_decisions_testing_and_hosted_runners/01_contract_suite`, a steady frame makes no array) | A new value a call |
| 2026-11-22 | Every retirement drain notes GPU memory released (`high-perf-renderer.js` `_noteGpuMemoryReleased()` after each deletion: the live cells' drain and a kept view's, `_drainSnapshotRetirements`, its vertex array, color store and alpha texture) | A tree build refused for memory is tried again once GPU memory has been released since it failed (`_requestSpatialIndex`, by `_releaseEpoch`). Only the live cells' drain advanced the epoch, so removing a kept view to free memory never let the refused tree (culling, levels of detail, picking) be tried again | — |
| by 2026-11-12 | The viewer draws only after something can have changed: pointer and focus input, cell lookups and viewer calls that change nothing drawn (preview borrowing, listener registration, input preferences) are not mutations | The viewer redrew every animation frame, a full GPU pass sixty times a second for an untouched dataset; each such call invalidated the frame and so kept drawing for a settle window | Drawing every animation frame; a mutation count that includes calls that change nothing |
| 2026-11-15 | The viewer calls that release the neighbor graph (`setShowConnectivity`, `clearEdgesV2`, `clearKnnEdges`) invalidate the frame themselves, and only when edges were drawn or a k-NN gesture was on screen | Every replacement of the graph makes all three calls (`connectivity-controls.js` `prepareDatasetReplacement`), and each, a public call that is no reader, counted as a change and drew the whole scene again though no pixel changed: the one long frame of a graph mapped, unmapped or landed by a computation (measured: {doc}`24_decisions_graph_edges_at_scale`). `idle-frame-scheduling.spec.mjs` holds that they draw nothing on a scene without edges | Counting the graph's release as a change whatever was on screen |
| 2026-11-18 | `setViewLayout` marks a frame only when the layout or the active view changes, beside the other setters the app pushes unchanged (`SELF_INVALIDATING_VIEWER_METHODS`) | The view controls push the layout and the active view on every refresh of the interface, and a computed gene column landing republished the gene list, whose refresh pushed the layout: a frame of every cell for nothing, 0.7 to 1.9 s on Suo where WebGL is drawn in software. `idle-frame-scheduling.spec.mjs`'s step "viewer calls that change nothing drawn" fails on the viewer as it was (20 draws, each from `setViewLayout`) | `setViewLayout` under the blanket rule that every public setter marks a frame |
| 2026-12-15 | A selection gesture's pointer move asks for no frame (`viewer.js` `handleMouseMove`, and the touch path's): its path, ring or rays are drawn on the selection overlay, and its preview reaches the scene through `updateHighlight`, which redraws only when the highlighted cells changed | Every move of a lasso, proximity, KNN or annotation drag invalidated the frame, so each move redrew every pane for its settle frames whether or not the preview changed. Firefox delivers each mouse move in a frame of its own, and a hosted macOS Firefox runner draws a frame every 1 to 2 s: `highlight-selection-feedback.spec.mjs` ran past its 90 s in nightly and full-matrix runs, in a lasso's moves. With Firefox at one frame a second, the 24 moves of a lasso each drew the scene (2 to 4 draw calls) before; after, the moves that leave the preview as it is draw nothing (`idle-frame-scheduling.spec.mjs`) | A frame for every move of a gesture |
| 2026-12-15 | `setViewportLeftOcclusionRatio` marks a frame only when the part of the plot the sidebar covers changes, beside the other setters the app pushes unchanged (`SELF_INVALIDATING_VIEWER_METHODS`) | The sidebar publishes the part it covers on every toggle, at the end of every slide and on every resize of its box or the canvas (`sidebar-controls.js`). A phone's sheet covers the plot whole, which counts as covering none of it, so there every publication is the ratio already presented, and each drew the scene again for its settle frames. With Firefox on Apple's software renderer at a phone's 2.625 device pixels a CSS pixel, such a frame holds the GPU about 4 s, and the page's own frames (the sheet's slide, a tap's wait for a still target) wait behind it: each toggle took 4 to 8 s, every redraw of the toggles traced to this setter, and `mobile-sidebar-geometry.spec.mjs`'s phone tests took 68 to 102 s against their 90 s on hosted macOS Firefox (nightlies from 2026-11-14 on, failing on 2026-12-01, and the full matrices of `b6148552d`, `2ed7348b8` and `b300d386f`). Measured on a Mac with Firefox on the same renderer (`webgl.forbid-hardware`), the phone test's steps with the viewer's invalidations traced: before, 57 to 60 s with the scene unsettled through all three toggles; after, each toggle 0.4 s with no frame drawn, the whole 24 s, and the only frames asked for by the sidebar are those of the turn, whose ratio does change. `idle-frame-scheduling.spec.mjs` holds that the ratio presented, set again, draws nothing | `setViewportLeftOcclusionRatio` under the blanket rule that every public setter marks a frame |
| 2026-11-18 | A clock's "nothing yet" is `-Infinity`, not 0: the projectiles' shot cooldown (`rendering/projectiles.js` `lastShotTime`) and the viewer host's hover throttle (`app/viewer-host/host-view.js` `lastHoverAt`) | A 0 counted the time origin as a shot and as a hover sample, so a first shot within 50 ms of a page's time origin was refused and a first hover sample in a page's first 50 ms delayed; `projectile-orbit-lifecycle-contract` failed whenever its process reached its spawn that early. Its case now holds the page's clock at 0 and asserts that a first shot at the time origin is taken | 0 as "never" |
| by 2026-11-12 | A backdrop fade moves toward its target in either direction | A grid whose target dropped (Grid light 0.85 to Grid dark 0.75) stayed above it, and the scheduler redrew every frame for good | A fade that only rises |
| 2026-11-22 | The Atelier contact shadow's map is a square window centred on the stage whose half size holds, on each axis, the farthest point of each channel (the half-extent, plus the light's whole reach from the highest cell for the cast shadows), plus the texels its splat and blur spread it by, short of the band the draw fades (`rendering/backdrops/backdrop-look-renderer.js` `shadowWindowHalf`, the channels' blur radii in `SHADOW_CHANNELS`; `SHADOW_FADE_BAND` in `backdrop-looks.js`, read by the shader). The blur radii and the fade band each have one home | The window held 60 % of the highest cell's reach plus a fixed 0.35 units, so a tall narrow cloud's soft shadow reached the map's edge and was cut by the fade; even a cube's blur tails reached into the faded band (740 texels) | A window that grows by a fixed margin; the fade band written in the shader and the renderer apart |
| 2026-11-22 | Leaving a look lets go of everything it held (`rendering/backdrops/backdrop-look-renderer.js`): its bakes; the Abyss motes' vertex buffer, which is the family's (`state.motes`, `createMotes`, `releaseMotes`), counted in its diagnostics (`motesBytes`) and released with its bakes; and a pane's contact shadow maps, their packed copy and figure export's upload of one (counted in `textureBytes`), released when the look on screen draws no shadow (`releaseShadows`, `releaseShadow`; `FAMILY_PROGRAMS.atelier.shadow`, which replaces the two checks of the family's name) and baked again from the pane's cells when Atelier comes back | The motes' 51,200-byte buffer stayed counted and resident after the looks were left; the shadow maps (1 MiB a pane, two while one is baked) stayed resident under every other look until the pane went, and figure export's upload of one was neither counted nor released | Keeping a look's state across looks (the bakes, larger, were already released) |
| by 2026-11-12 | Adaptive level of detail names its convergence as a frame cause (`'lod'`), and the floor after a change covers only the frame that shows it | The viewer covered a multi-level jump of level of detail with a blanket floor of twelve frames after every change | A blanket floor of frames after a change |
| by 2026-11-12 | The highlight pulse draws only the layer over the points; the pane's base layer is kept and reused (`rendering/base-layer-cache.js`) | Every pulse frame drew the whole pane, every point included | Drawing the whole pane for each pulse frame |
| by 2026-11-12 | A scene is not settled while the opening's frame-cost measurement awaits a sampled frame's fence, or is armed and the loop can draw (`getFrameScheduleState().settled`, `frameCostOwesFrames`); a disposed viewer cancels its deferred WebGL error checks; a context loss inside a frame is told from a defect | On a GPU that takes seconds a frame the measurement's next frame comes seconds after the loop stopped, and `idle-frame-scheduling.spec.mjs` counted those frames as idle draws (hosted macOS Firefox, a nightly run). The polls of the deferred error checks otherwise went on after the last frame's fence (`viewer-terminal-disposal.spec.mjs`, same runner). Rethrowing a loss reached `window.onerror` and reported a handled loss as a crash, which a page-error assertion in the terminal-disposal spec caught | Counting a measurement's frames as idle draws; rethrowing a context loss |
| by 2026-11-12 | The late-frame count of ambient pacing covers the display frames up to the first frame after the GPU's last busy read (one more for rounding) | A page hidden for 10 s right after a slow ambient frame held its ambient animation for 10 s once shown | Counting the whole gap as GPU lateness |
| by 2026-11-12 | An ambient pacer decides a frame from the frame just drawn, not the one before the last | Deciding from the frame before the last drew pulse frames back to back when the next animation frame runs before queued tasks: on Firefox 450 ms frames came in pairs and the page was held 900 ms at a time | Deciding a frame from older frames |
| by 2026-11-12 | Memory, not a count, decides what stays on the GPU for kept views; the layout change to one view presents a frame before views are dormant | There used to be room for four views; on WebKit, 1 run in 7, nothing was dormant, so the refused allocation had nothing to release and was thrown | A fixed number of views on the GPU |
| by 2026-11-12 | The camera's held keys are credited with the share of each frame they were held (`rendering/navigation-keys.js`), not "is it down now" at frame time | Sampling at frame time lost a tap shorter than a frame and credited a held key with the whole frame it was seen in: on a slow frame (1 to 8 s a frame for 562K cells) equal 400 ms holds moved the camera -0.586 against +0.034 rad | Sampling key state once per frame |
| by 2026-11-12 | A view's geometry is its layout, not its dimension: a switch to another layout of the same dimension publishes that layout's positions and drops every per-view cache derived from the previous geometry | Keyed by dimension the switch was a no-op, and a view kept level-of-detail, frustum and spawn state describing the embedding it no longer showed | Caches keyed by dimension |
| by 2026-11-12 | The positions of an array are scanned once for their per-axis bounds (`POSITION_BOUNDS`), and a representation switch back to a layout the viewer has shown costs no pass over the cells | The viewer, the projectile system, the renderer and every snapshot of the same geometry each scanned the same array: three to four full passes on each dataset publication, 100 ms at 10,000,000 2-D cells (machine not stated); a full scan is 30 to 60 ms at 10M 3-D cells (`assertCellPositions`), so a switch back to a shown layout skips it | A scan of the positions by each consumer |
| by 2026-11-12 | One embedding, one set of displayed coordinates: the payload route hands its array over to the dimension manager and forgets it | The adapter handed the manager the very array it kept in its own cache, so the in-place display normalization rewrote the adapter's cache, a reload after an eviction normalized that array again, and the eviction released nothing while the adapter still held it | Two owners of one array |
| by 2026-11-12 | A row is left out when any value of it is NaN or infinite (`data/embedding-payload.js`), for positions and vectors alike, and the notice (`app/unplaced-cells-notice.js`) names both: "NaN or infinite in the file" | A vector field whose row held an infinity said "(NaN in the file)" | A notice that names NaN alone |
| 2026-12-23 | The notice of an array of a modality of a part of the cells says the others are *not among the cells of* it, and *or NaN or infinite in the file* only where more are left out than it is without; it is told once the dataset's mapping is published (`tellUnplacedCells`, `app/state/managers/mapping-manager.js`), whose catalog counts each modality's cells | A sketch's or a protein panel's embedding holds no row of the others, and "NaN in the file" sends the person looking for a fault in it; before the mapping is published the state still holds the catalog of the dataset shown before | Telling it from the reader with every read; counting the modality's cells a second time |
| by 2026-11-12 | The centroid pass returns exactly the categories with cells | It had returned one entry per category of the inventory, so a category without cells got a centroid at the origin with `n_points` 0 and every consumer built a point and a label for it: a field with 70,000 categories of which three hold cells drew 69,997 labels stacked at (0, 0, 0) | One centroid per category of the inventory |
| by 2026-11-12 | Adaptive level of detail is bounded by a point budget and a ratio together (2,000,000 drawn points or an 8× reduction, whichever is smaller) | A fixed ratio made a large dataset unusable on Auto: the coarsest step of the ladder is 44× whatever the cell count, so pulling the camera back on 18.1M cells discarded 97.7% of them. An absolute budget alone broke the other end: no level of a 200,000-cell cloud holds two million points, so Auto answered full detail at every distance and the forced-level slider was the only control that did anything | A ratio alone; a budget alone |
| by 2026-11-12 | Every vertex shader pins its attributes, one of them to location 0 | With the locations left to the linker, attribute 0 was whichever input it chose, and a program drew without it whenever no earlier pass had left location 0 enabled (the instanced connectivity edges did once the default background stopped drawing the grid first); Firefox on desktop OpenGL then emulates the attribute for every vertex and warns | Locations chosen by the linker |
| by 2026-11-12 | The field of view applies 45 degrees to the presented area's shorter side, and a pane of a kept view takes its own field of view the same way | It was 45 degrees vertically on every screen, so on a phone held upright a camera framed to the data's height cut the data off at both sides | A vertical field of view fixed on every screen |
| 2026-11-11 | The rows of the grid for a pane count are chosen by the largest shorter pane side; each pane's own field of view follows its own shape | A 390 px phone laid three panes of about 120 px in one row. A kept view cropped the Pancreas 2-D UMAP when two views side by side made portrait panes under the presented area's landscape field of view | Always side by side; one field of view for every pane |
| 2026-11-17 | A live view with no layout loads the renderer with no point; the per-cell arrays are kept in the viewer and given to the renderer with the first layout (`updatePositions` from no layout is `loadData`). One gate, the live layout key (`liveShowsLayout`) | A file with no embedding has nothing to draw: drawing it at zeros or at random would be a picture of nothing. The viewer already published `layoutKey: null` for the scene with no dataset, so that scene is now the no-layout scene with no cells, and the renderer keeps one path ({doc}`40_decisions_compute/15_prepare_methods`, "Opening a file with no embedding") | Cells drawn at made-up positions; a second flag beside the layout key |
| 2026-12-12 | A view changes layout only with positions published since its last layout (`setViewEmbedding` refuses one otherwise); the publication, not the naming of the layout, moves every per-view cache derived from the geometry (level of detail, culling, picking, a gesture under way) | `setViewEmbedding` invalidated the view's state and ended its gestures a second time on a layout change, after `setViewPositions` or `updatePositions` had done it: removing the second invalidation changed nothing a person or the app sees. The one case it could have covered, a layout named over positions of another layout, showed the old cells under a new name, which no invalidation makes right | Invalidating in both places; a layout key that can change without its positions |
| 2026-12-12 | One home of a camera's view matrix and eye (`viewer.js` `writeCameraView`), in float64, for the focused view (from the live camera) and every stored view (from its camera state) | The focused view's matrix was made from an eye held in float32, a stored view's from one in float64: for the same state they differed by up to 1e-6, so a pane that stopped following the live camera moved by a bit, and a contract compared panes with a tolerance | Two computations of one matrix; a tolerance on equal cameras |
| 2026-12-12 | The smoke volume answers a request identical to the volume shown from what it was built from alone (`_builtInputs`), which every change of the volume shown forgets | It also compared the texture the inputs were built into with the one shown, a condition that never decided: no path changes the volume without forgetting its inputs | A second key that repeats the first |
| 2026-12-12 | What a shader draws is read back from the GPU, never matched in its text: the point programs' hidden cells, discards, zero writes, colors and sculpted rim (`point-sprite-pixels.spec`), the velocity passes' clamp, blur taps, tone curve, attribute zero and still-picture weight (`velocity-pass-pixels.spec`), the edge gather's bit copy and the strength drawn as opacity (`connectivity-edge-gather-parity.spec`). The Node tests' context (`tests/helpers/fake-webgl2.mjs`) answers a uniform's location only for a name the linked program declares | A test that matched a shader's text passed while the drawing broke and failed when the shader was only reworded; a number the shader takes from a constant (the march's steps, the blur weights, the still speed) was checked twice. The context answered a location for any name, so a contract counted uniforms the Full program does not declare (`u_mvpMatrix`, `u_fogColor`, `u_invCenterShade`) as published. Two properties no picture can show stay checked in the text, each with its reason: the smoke march reads every mipmapped sampler with `textureLod`, and the sculpted gloss uses no screen-space derivative (both undefined in GLSL ES 3.00 where they would be used) | Regular expressions over GLSL; a context that answers any uniform name |
| 2026-12-14 | Every shader that antialiases an edge by a distance it reads in the fragment (the overlays' disc program, `overlays/shared/disc-program.js`; the points' rim, `point-sprite.js` `spriteCoordAtPixelCentre`) measures it at the pixel's centre, from `floor(gl_FragCoord.xy) + 0.5`, wherever in the pixel the GPU shades | A multisampled scene may be shaded once a sample, each at its own place in the pixel: macOS Firefox on the hosted runners does (`compute-cell-pick.spec` failed there in both full runs that reached it, the same way each time: the ring towards 1,0 had no pixel exactly the ink). The failure screenshot fits a 2 px stroke shaded at four sample places and resolved (RMS 4.2 levels over the ring) and does not fit one shaded at the pixel's centre (RMS 11.6): each edge was antialiased by the shader and again by the resolve, so the ring's pixels on that side read 42 and 21, not 0. Measured at the centre, every sample of a pixel holds the same value, the resolve is that value, and the disc is the same byte for byte on every GPU; where the GPU shades at the centre (every engine on Apple silicon and SwiftShader, measured; the other runners, where the spec passes) the correction is zero and nothing changes | A tolerance in the spec; ringing only on GPUs that shade once a pixel; a stroke wide enough that a doubly smoothed edge still leaves a pixel of ink |
| 2026-12-14 | `point-shader-no-depth-parity.spec` proves that a no-depth point shader's zero alpha draws what a discard draws with one program drawn twice: the shipped shader with a discard where it writes zero, which a uniform turns on | The spec compared each shader with a second program compiled from a rewritten copy (`if (!covered) discard;` in place of the zero). Two programs from two sources need not round alike: on macOS Firefox on the hosted runners `light` at 7.3 px, single-sampled, had 2 of 12,181 painted pixels one level apart, the same in both full runs that reached it, and every other case (`full`, `sculpted`, every size, 4x multisampled) equal. A zero alpha leaves the destination exactly (the blend keeps `dst · 1`), so those pixels were covered ones whose alpha or color the two compiled programs computed differently, not the zero. One program runs the same instructions for every covered pixel in both draws, so the draws can differ only in the zero and the discard, which is the claim | A tolerance; comparing two programs compiled from two sources; `highp` in the point shaders to narrow the difference (it would only make it rarer) |
| 2026-12-14 | A connectivity edge's four corners are offset along the normal of its source-to-destination segment at both ends (`EDGE_LINE_VS_SOURCE`), so its two triangles tile the edge's rectangle once; `connectivity-edge-gather-parity.spec` adds an edge's pixels up and requires each covered once | Each end took the normal toward the other end, which flips at the destination, so the strip folded: the triangles (source −, source +, destination +) and (source +, destination +, destination −) covered the triangle from the source's and the destination's + corners to the edge's middle twice and left the one on the − side out (in Chromium a 3 px edge had 13 pixels blended twice and 13 missing). On hosted macOS Firefox the GPU-gathered and CPU-gathered draws of the parity spec differed in 123 pixels, the same in two full runs (49310692175, 49379068634); its first eight are exactly the first eight pixels one edge (slot 5897, its destination below the view) covers twice, so that GPU blended part of a twice-covered region differently in the two draws. A Firefox on this machine, on the GPU or on the Apple Software Renderer, drew both alike with the folded strip | A tolerance in the parity spec; a CPU gather |
| 2026-12-15 | The pulse sample mask makes its reset triangle (a vertex array and a 24-byte buffer of corners) when it is made, with the viewer and again after a context restore, beside the reset program `prepare()` already starts (`rendering/pulse-sample-mask.js`); it is kept for the viewer's life and deleted in `dispose` | The triangle was made at the first pane drawn over its kept samples, which needs two pulse frames over an unchanged base before the highlight goes: whether that happens depends on when frames fall. On a slow runner one more round of the same use made it for the first time (`day-of-use-lifecycle.spec`: one buffer and one vertex array more), so what the page held depended on machine speed | Making a kept GPU object at a first use that frame timing decides; releasing the triangle with each pulse (it would be made again for every highlight) |
| 2026-12-21 | While the active page highlights a cell a view shows by its filters, every point of that view is drawn in its own color mixed `HIGHLIGHT_TINT` (0.75) of the way toward the background (`rendering/shaders/high-perf-shaders.js`): the point programs' vertex shaders mix by the uniform `u_tint` (background, share), the density ink's resolve mixes its premultiplied color the same way, and a figure mixes toward its paper in its raster, its vector circles and its preview (`tintedChannel`), unless it emphasizes the selection. **Tint the other cells** (Highlighting panel, a saved setting) turns it off (`viewer.setHighlightTint`; the pane's share is `viewer.js` `highlightTintOf`, the render state's `highlightTint`) | The owner chose the tinted look of the probe over dimming or hiding the other cells. One uniform a pane, no per-cell state: a highlighted cell's own point lies under the highlight's disc, so tinting every point draws the same picture as tinting the others only. The ink is linear in its colors, so one mix at the resolve is the mix of every cell's color. The rule follows the view's filters, not its level of detail, so the camera's motion never turns the tint on or off | A tint texture a cell; a tint by what a level draws; a path for one engine |
| 2026-12-23 (owner) | The default camera of a 3D view stands where the ball around the center that holds every open cell (`readPositionReach`) fills the picture's shorter side up to 7% (`createDefaultCameraPose`). Reset takes it again, of the cells open and the embedding shown then, unless a starting view put another camera (`captureOpenedCameras`). Where the page turns level of detail on by itself it turns culling on with it (`fewerCellsBy`), though no cell of an opening lies outside the view now: the view is moved into later | One distance for every dataset cut off the cells of a cloud that fills its box in any window wider than high. A ball, so that a cloud turned stays in the picture; its center stays the box's, so the view turns around the middle of the cells | The nearest camera that holds the cells from the opening direction alone (nearer, and cut off again after a turn); the box the layout is scaled to (its corners are empty in most clouds, so every cloud looked small) |
| 2026-12-23 | What is written on a plot, the centroid labels and the scale bar, takes its ink from the plot's background (`rendering/plot-ink.js` `plotInkFor`; the custom properties `--plot-ink` and `--plot-halo`, set with the background), by the rule and in the two inks a figure's text has | The background is chosen apart from the page's theme. In the theme's ink the labels were dark on `Black` in the light theme, and light on `White` in the dark one, with a halo of the page's color, while the figure of the same view was written right | The theme's ink on the plot; a second rule for figures |
| 2026-12-23 | While some cells are not read, a highlight is as large as the dot of its own cell (item 7 of "What it does"), on the screen and in the raster of a figure, as in a vector figure | Every ring took the size of the cells not read: on a cell read, which is drawn larger, it lay inside its dot, a small disc on it, and a vector figure of the view showed another picture | One size for every ring, the larger one (a ring on a cell not read would claim the size of a cell read); the layer read back from the colors at every draw on the CPU |
| 2026-12-23 (owner) | **Small groups on top**, off by default: a categorical field's groups are drawn from the largest to the smallest, by their open cells, whatever is filtered | The draw order knows no groups (where cells overlap, each is as likely to lie on top as another), so a type of a few hundred cells lying under one of many thousands is on the map and not seen. Off, because on it a small group looks denser than its share. The order is a byte a cell (its color's layer), so views, figures, picking and kept views draw it alike | A threshold of what is small (a number no one can defend; the order needs none); drawing the raised groups again over a full pass (almost twice the cells drawn); writing the store in that order (the levels of detail are its prefix, a uniform sample) |
| 2026-12-22 | A pane that shows at most `EDGES_AS_VERTICES` connectivity edges (2,097,024) draws them as indexed triangles, four vertices an edge with the edge's draw record in each; past it an edge is one instance of a quad (`rendering/connectivity-edge-layer.js`). Both forms run one shader on one record and draw the same bytes (`connectivity-edge-gather-parity.spec`), in every engine | A renderer without a GPU runs every instance as a draw of its own: turning Suo took 3.7 s a frame with 250,000 edges and 8.3 s with 569,000, now 0.38 and 0.8 (Chromium on SwiftShader, 8 cores of an EPYC 9745). A V100 draws the two forms in the same time. The price is GPU memory: 124 bytes an edge shown instead of 40, 31 MB a pane instead of 10 at the default 250,000 and at most 176 MB a pane more (260 instead of 84, at the limit); 310 MB instead of 252 for Suo's 6.3 million; from 8.4 million on nothing, so the largest graphs (69.9 million edges at 10,000,000 cells, 2.8 GB) cost what they did | Vertices for every edge: 124 bytes each at any size, 781 MB for Suo's 6.3 million and 8.7 GB at 10,000,000 cells. Vertices gathered in parts at every frame past the limit: on a V100 the picture ran 0.15 to 0.3 s behind the hand with 6.3 million edges instead of 0.02. A strip with restarts, far slower on SwiftShader. Batches of 16,384 edges: index 65,535 restarts the primitive in WebGL 2, and one triangle a batch was lost |
| 2026-12-22 (owner) | The PAGA graph and the vector field are drawn over the neighbor edges, on the screen and in every figure, and the centroid points over both ("The order of a pane's layers"). One list says the whole order (`rendering/pane-layers.js`): the screen walks it, every figure drawer walks the part of it a figure carries, and an overlay names its layer where it had a priority | Edges are many and cover whatever lies under them, and a graph or a flow is read on them. The order had been written once for the screen, in the calls of `drawPane` and the overlays' priorities, and once for figures, and the two had parted: the screen drew the edges over the graph and the flow, a figure drew them under, and a PNG drew the graph over the centroids' points. The highlight rings lie under the overlays with the edges, as figures had them. An overlay is now over the highlights, so with antialiasing off a frame that only moves the pulse draws the graph and the marks again over its kept base (Known limits) | The edges over the overlays in figures too; a second pass over the cells for the centroids of a figure (the one pass keeps its depth and gives two pictures); a priority beside the list |
| 2026-12-23 | A vector field's flow and projectiles draw over the kept base as the highlight pulse does (`rendering/base-layer-cache.js`, `viewer.js` `keepsBasesThisFrame`), and a pane whose base changes in two frames running is drawn directly | With the overlay on, every frame of the flow drew every cell again under it, for as long as it flowed, though a flow lies over cells that stand still ("Measurements that justify it", "What moves over still cells"). A turning camera wrote and copied a base each frame that no later frame could use. With antialiasing on nothing changes: WebGL2 cannot put kept samples back under a flow | Drawing the whole pane for each frame of a flow |

### Velocity overlay, shader quality and the analyzers

| When | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-11-12 | One tone map for the velocity trail keeps the hue: the luminance is mapped and the color scaled with it. Every pass reading the trail clamps it to a finite ceiling (a half-float sum can overflow), and every blur takes its weights from one normalized Gaussian | A flow blown out at the dials' far ends drew magenta and cyan rims on a light backdrop. Mapped channel by channel, a saturated color's largest channels reached white first and its smallest lagged: a purple flow (the slow end of viridis, green near 0) turned magenta before white and a teal one cyan; its contrast curve and the bloom's screen blend assumed display values on HDR ones. The hand-typed bloom kernel summed to 1.0008, a 0.08% gain every pass, and its zero last tap read two texels for nothing. The trail held no NaN or infinity | Per-channel tone mapping; hand-typed kernels |
| by 2026-11-12 | The newest operation owns the velocity overlay's loading block; of several fields only the one bound to the shown embedding is chosen, none is guessed | A field chosen while the overlay was turning on left it "loading" for good, from every way in (`setting.set`, a session or history restore): the field change took the operation over and returned because a load was under way, and the load, no longer the owner, returned without clearing its loading state; the switch and select grayed and no particle drew | An operation that returns while another owns the block |
| by 2026-11-12 | The velocity spawn table is refilled each respawn epoch from where the last one stopped, so every visible cell becomes a spawn source (owner decision, the 50M to 100M scale work) | A fixed 65,536 sources | A fixed spawn set |
| by 2026-11-12 | A field whose every vector is zero is said, and a field that could not be read says its failure once | A zero field turned on silently and drew nothing, though the read knows its longest vector; a failed read was said twice (the loading notice failed with it and the overlay's caller said it again) | Two voices for one failure |
| by 2026-11-12 | Shader quality is a look choice, not a speed control: no tooltip says it reduces GPU work, and the bottleneck analyzer prints no `Shader overhead:` line | Full, Light and Ultra-light are within noise at every point size, term by term, because about 95% of rasterized fragments are killed by the depth test before the fragment shader runs (depth writes are on and submission order is uncorrelated with depth). A 1D or 2D view draws without depth, so every overlapping fragment is shaded and blended; any frame-time difference quoted for it is scoped to 2-D views and names the machine. The tooltip had said lowering it "reduces GPU work for smoother interaction", and the analyzer printed a delta of full minus ultralight; both were removed. Point size is the real control (per-sprite rasterization) | Presenting quality as a speed lever |
| by 2026-11-12 | The bottleneck analyzer draws through the renderer's public `render()`, and its contract is checked against the renderer's; its level-of-detail sweep orders levels by points drawn | `pointSizeMax` was added to the contract and the analysis hung for the person's Analyze performance. The sweep ordered levels by index (level 0 is the smallest sample), so a frame that did not follow the point count scored about 10,000 and was named "Vertex Processing" on every run, smooth or not | A private draw path for the analyzer; levels ordered by index |
| 2026-12-04 | One projection for every gesture on the plot (`selection-gesture-queries.js` `ProjectedCells`): the lasso, a stroke's band and the cells near a point read a pane's drawn cells projected once under the camera of the press, bucketed in 4 px screen tiles, each cell's position kept beside the tile order; the pane capture is one method (`HighlightTools.capturePaneAt`) | The lasso computed the same positions again for every triangle it was near; the stroke would have been a third copy of the capture. The lasso's answers are the same bit for bit (same float64 arithmetic) and its moves about three times cheaper at Suo (a 120-vertex lasso 14.6 → 4.8 ms); a cut's band over every Suo cell costs about 13 ms in slices of at most 8 ms | A projection per gesture; a per-cell array of positions filled in the counting pass (twice the memory at its peak) |


### Density ink: the look and its controls

The owner approved the look from review sheets of Suo, Pancreas and PBMC 10k
in light and dark ("ink seems nice"), and chose its two controls; the numbers
are under "Measurements that justify it".

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-12-09 | The ink is summed into float32 targets (RGBA32F for the colored cells, RG32F for the cells beneath and not read), which needs `EXT_color_buffer_float` and `EXT_float_blend`, as the smoke does | Half floats were measured wrong for it in Chromium, Firefox and WebKit: a half-float sum stops taking small additions from 512 and saturates at 2,048 (a fixture whose densest pixel holds 18,578 read 2,048, 43 levels off once resolved), and on a fixture of Suo's density (densest pixel 637) 42,197 of 135,692 inked pixels differed from float32, by up to 10 levels. Firefox offers no half-float color buffer at all. Float32 sums repeat byte for byte, on the page, an OffscreenCanvas and a worker | Half-float targets; half floats where the engine offers them and float32 elsewhere |
| 2026-12-09 | `k = strength · −ln(1 − 0.85) / W_typ`: the typical cell's place is inked to 0.85 at strength 1, whatever the zoom, point size or dataset | A fixed `k` fits one zoom: framed on Suo's NK cells the typical pixel went from 95% to 98% ink and the outskirts saturated. A `k` from the densest pixel (`3 / max`) let the densest 0.1% set it and left the typical cell at 48% ink; from the 95th percentile it was still pale and needs the pane sorted and read back. The typical density is one texel reduced on the GPU, and along a zoom path it moved from 27.5 to 7.5 while the typical cell stayed at 0.85. 0.75 read pale and 0.9 heavy, in light and dark | A fixed `k`; `k` from the maximum or a percentile |
| 2026-12-09 | The typical density is taken over blocks of 8 × 8 pixels (CSS pixels since 2026-12-22, below), not per pixel | A coarse level of detail draws fewer, larger points, which makes the field lumpier: per pixel the typical density rose 22% at the 86,658-point level Suo draws at rest and 43% at 35,496 points, so the ink paled whenever the camera moved; over 8 × 8 blocks it moved 1.8% and 5.4%, in the same number of passes. 16 × 16 blocks moved 0.4% but are coarser than a small cluster at a device pixel ratio of 1 | The per-pixel statistic; 16 × 16 blocks |
| 2026-12-09 | Each level of detail deposits every cell's ink once: a point deposits `(cells / drawn) / s²`, and a sprite under one pixel's area deposits its true area | The ink then holds one mass at every level (Suo, within 0.15% from 1,000 to 561,947 points). The rasterizer draws no sprite under one pixel, so without the true area a level of sub-pixel sprites deposited `s²` times too little: at 10,000,000 synthetic cells the level drawn lost 21% of the mass (5.25 against 6.61 million) | A weight that ignores the sprite's true area |
| 2026-12-22 | The blocks are 8 × 8 CSS pixels, `inkBlockTexels(pixelRatio)` texels a side; the ink's targets are made for a size and a pixel ratio, a figure's at the pane's ratio times its raster's scale | Blocks of 8 drawn pixels cover a quarter of the picture on a 2× screen or in a figure drawn twice the pane's size, where the typical density of the same view comes out a few percent higher (the table under Measurements) and the ink paler | Blocks of a fixed number of drawn pixels |
| 2026-12-09 | While some cells are not read, the read cells' ink stands for every cell and is counted at the read share in the typical density | The colors then cover the whole cloud, and the statistic counts every cell once: with 70% of Suo's cells not read, `k` was 0.100 without the share (the read cells counted twice) against 0.240 with it | Drawing only the read cells' share of the colors |
| 2026-12-09 | Colors are mixed in linear light and encoded back once resolved | Mixed as display values, two groups that overlap meet in a color darker than either (the review sheets' sRGB panel); in linear light red and green over each other give yellow, not brown | Mixing display values |
| 2026-12-09 (owner) | A continuous field mixes its **values** by default: each cell deposits its position on the color map and the resolve draws the map at the mean position. **Mix: Values \| Colors** lets the person mix the cells' colors instead; a categorical field always mixes colors | The mean of two colors of a map can lie off the map (viridis's purple and yellow mean a gray-green no cell has), which the legend cannot read back. The owner chose values ("values") and then asked for the choice ("maybe it should be an option. color or values?"). The control is spelled "Colors", as every label of the app spells it | Colors only; values only; a categorical field mixed by its codes |
| 2026-12-09 | The cells with no value and the cells not read are their own layers beneath the colored ink, in the colors every look gives them | Mixed into the mean, the gray of the cells with no value would gray every color where they mingle | One mixed layer |
| 2026-12-09 | A view no field colors is inked in a neutral gray of the theme: L\* 15 on a light background, 92 on a dark one (`neutralInkColor`) | The gray 211 those cells carry is the fill of a dot drawn whole; as ink it is too pale to read, the typical cell inked to 85% of a light gray. Dark on light and light on dark, as text is, the two lightnesses read against the light theme's near-white and the dark theme's near-black | The cells' own gray |
| 2026-12-09 | No special case for a dark background | On black, dark palette colors (navy, dark green, brown) fade where the cells are sparse and bright ones read well; the strength control covers taste. Shown to the owner in the dark sheets | A higher typical ink on dark (0.92); a palette for dark backgrounds |
| 2026-12-09 | One control beside the look, **Ink strength**, from ×0.25 to ×4 on a logarithmic slider, ×1 in the middle (`2^((p − 50) / 25)`); it and **Mix** show only in the look, Mix only for a continuous field | A linear scale would spend three quarters of the track above ×1; on a log slider equal movements make equally noticeable changes either way. A control that means nothing for the view is not shown | A linear ×0.5 to ×2; controls always shown |
| 2026-12-09 | The two controls are settings by markup (`hp-ink-strength`, `hp-ink-mix`), with no new action | Sessions, `setting.set`, `settings.list` and the history reach every sidebar input with an id; the action catalog, the agents' tool list, the history model and the golden history name no setting id, so no shared file changed. The published sample presets record the whole settings inventory, so they were captured again | A new action for the look |
| 2026-12-09 | The option reads "Density ink"; that overlapping cells add up is said in its (i) | No control's text carries an explanation (the compact interface); the longer "Density ink (overlaps add up)" also wrapped its history step to three lines | An explanation in the option |
| 2026-12-09 | The Mix row follows the state's `visibility:changed` | Every way a view's coloring changes (a field chosen, a kept view focused, a dataset opened, Load State, a host's command) reaches the page as that event, after the view's colors and coloring are published | A listener on the viewer, which would also wake the camera, cell-info and figure listeners for nothing |
| 2026-12-09 | The ink's targets are made on entering the look and deleted on leaving it, and its point program is linked the first time the look is entered | 24 bytes a drawing-buffer pixel is paid only by the look that uses it; a session that never uses the look compiles nothing for it | Targets or programs made with the renderer |
| 2026-12-09 | The antialiased rim of a disc is one GLSL chunk (`point-sprite.js` `POINT_RIM_GLSL`), which every disc shader and the ink include | The ink's sprite edge is then the points' edge | A copy of the rim in the ink's shader |
| 2026-12-09 | The looks are listed once (`SHADER_QUALITIES`): the scenario driver (`scripts/render-scenarios.mjs --quality`) reads the list, and the Node tests of the render controls share one harness (`tests/helpers/render-controls-harness.mjs`) | The driver held a copy of four looks, and three tests each a copy of the controls' inventory, one already missing a look | A copy a script and a test |
| 2026-12-09 | Highlights are drawn over the ink in `light`'s flat ring, held still | A look with no lighting takes the flat ring; a still ring costs nothing while the view is idle and never makes the ink redraw | The pulsing torus |
| 2026-12-09 | The smoke and the ink share the float-accumulation check, a cell's layer in GLSL, the fold of a texture to one texel, the full-pane triangle and the GL state capture (`rendering/density/`), not the splat or the resolve | The smoke splats each cell at one texel into a 3-D voxel atlas, normalises by its maximum and ray-marches; the ink splats screen-space sprites with coverage and composites in 2-D: their geometry and output differ. The smoke's pixels did not change (a maximum is exact in any tree, and the triangle covers the fragments the quad did) | One splat for both |
| 2026-12-09 | The benchmark's pass profiler counts a program several passes share in the pass of the program drawn before it | The shared fold carried the smoke build's signature (`u_inputSize`), so every ink frame counted a smoke build | Naming a pass by a uniform two passes share |
| 2026-12-09 | In a summing look, `point-near-camera-solid` hides the subject while it counts the near cell's pixels, and shows it again for the pick | The spec counts pixels whose red stands well above green and blue; the ink adds the subject's blue to the near cell's red, so no pixel was red although the cell was drawn whole at the cap. The size, share and pick it asserts are unchanged | A colour census that a summing look cannot pass |
| 2026-12-09 | A figure in the look is drawn by the screen's passes; vector SVG is blocked | {doc}`36_decisions_figure_export`, "Points, color and the layers of the viewer" | — |

## Measurements that justify it

- **Ambient pacing** (2026-11-07, Apple M1 Pro; page fps is the page's own rAF rate): SwiftShader with the velocity overlay, page 17.3–17.9 → 34–38 fps, overlay 17.9 → 17.5–17.8 fps, clicks 111–148 → 30–121 ms; SwiftShader smoke, page 25 → 41 fps; default headless Chromium overlay, page 17.6 → 45 fps, clicks 650 → 22–94 ms; native Metal (Chromium 60, Firefox 120, WebKit 60 fps) unchanged.
- **Real atlas walk** (2026-10-30, Chromium on Metal, Apple M1 Pro, HLCA
  full, 2,282,447 cells): opening 12.9–17.0 s, a gene 4.6–5.4 s on a sample
  of 1,759–2,273 cells, read-size multiplier 8.6–10.35 at a base point of
  0.32, and a PNG figure with the three layers in 0.77–0.8 s. On the light
  theme the pattern showed at once. On the dark theme gray 211 outshone the
  darker viridis cells, which led to the 2026-10-30 gray decision. The
  rerun had 0 page errors.
- **The rule of the gray and the scale** is held by
  `cellucid/tests/read-cell-layer.test.mjs` for the 44 colormaps on the 12
  backgrounds of the app, in dots of 1 to 40 pixels, with S-CIELAB written out:
  the least a scale's start stands out is 1.006 times the gray (Heat on black,
  4 pixels). What the start gives up (2026-12-23): on the dark grid 12
  scales, Viridis 10%, Magma 17%, Inferno and Cividis 16%, Copper and Heat 21%, Bone 24%;
  on the light grid 16, Reds 23%, Blues 27%, Oranges 32%, YlOrBr 40%, GnBu 41%;
  Viridis, Magma and Inferno nothing there. A scale of which less than a third
  would be left stays whole; no background of the app comes near it (GnBu on the
  Abyss look keeps 50%).
- **Lightness of the cut scales** (2026-12-23): looked at for each, since it is
  what a reader who tells colors apart poorly goes by. Each that rose or fell all
  the way still does, being a part of itself, and its steps are as even as before
  or more so (spread of the steps in L\*, over their mean: Viridis 0.09 to 0.08,
  Magma 0.19 to 0.13, Blues 0.28 to 0.16, Greens 0.37 to 0.19), but for Hot
  (0.63 to 0.68) and PRGn (0.34 to 0.36). Twilight, Turbo, Cool and the
  diverging scales turn in lightness, cut or whole.
- **What it costs** (2026-12-23, EPYC 9745, Node): the start of all 44 scales on
  a new background 8.5 ms, one asked again 0.03 ms; the small copy of an
  image of 2,048 by 2,048 pixels 1.4 to 3.1 ms, once an image; its color
  under a million cells 1.5 to 5.2 ms, once a layout; coloring a view again after
  a change of background, where its scale starts elsewhere, 14 ms for a million
  cells and 88 ms for ten. A frame does none of these.
- **Growth without re-allocation** (2026-10-30, real-GPU page profile at
  10M). Each step of a progressive opening used to rebuild the alpha texture
  and read GPU errors back synchronously, about 250 ms of page time per
  step. Stores and textures are now sized for the growth target and kept.
- **Page color cost on Metal** (10M): a gene shown in about 90 ms before
  sparse forms crossed to the page, 60–78 ms after on every source, with no
  long task. Local 10M: 78–84 → 65–66 ms. See {doc}`27_decisions_memory_model`
  and {doc}`23_decisions_partial_reading` for the reading side.
- **macOS Firefox CI GL** (2026-10-21, GitHub-hosted runners, a 1024²
  fragment pass): Chromium headed on ANGLE Metal 22 ms; WebKit 31–154 ms;
  Chromium headless on SwiftShader about 500 ms; Linux Firefox on llvmpipe
  about 330 ms; Linux Chromium and every Windows engine 930–1,770 ms;
  macOS Firefox (Apple's software OpenGL renderer, record 38) 55,000–69,000 ms.
- **Specs:** `gene-expression-layering` passes in 2D and 3D at every level
  of detail on Chromium, Firefox and WebKit, with the passes and alpha bytes
  verified by a draw probe. The growth specs (open cells in place,
  progressive subsample, subsample control, unplaced cells) passed 15/15 on
  all three engines on 2026-10-30.
- **Software-GL caveat.** The orbit timings that motivated the automatic
  levels of detail were taken on headless Chromium with software GL: 3D 1M
  433 → 213 ms, 3D 10M 1,200 → 600 ms, 2D 1M 438 → 721 ms. Under the
  2026-10-30 rule they show direction only. Re-measure on a real GPU before
  citing them as absolute numbers.
- **Where the GPU time goes** (one Apple M1 Pro through ANGLE Metal, 1440×1000 at device
  pixel ratio 1, 10,000,000 synthetic points, LOD and frustum culling off, GPU timer queries,
  counterbalanced arms with a byte-identical twin in every set; the absolute milliseconds belong
  to that machine, the ratios are the durable part):

  | Stage | Measured | Verdict |
  | --- | --- | --- |
  | Vertex | 2.62 ms, flat at every point size, 4.2% of the frame | fetch-bound; hoisting the redundant matrix product and the per-vertex `tan()` had no effect |
  | Fragment | 190× the fragments costs 1.82× the time | only about 5% of rasterized fragments survive the depth test to be shaded |
  | Per-sprite rasterization | about 5.7 ns a sprite, about 175M sprites a second | the floor |

  Fill reaches parity with the per-sprite cost at `gl_PointSize` ≈ 15 px: below that the frame
  is primitive-bound, above it fill-bound.
- **Fragment-shader simplification, 3D** (same machine): fog, lighting, the alpha `texelFetch`,
  the round `discard`, the mere presence of `discard`, and the whole `full` → `light` →
  `ultralight` ladder (43 → 9 → 2 statements in the translated Metal) each stayed inside its own
  twin band at every point size, because depth testing rejects hidden fragments before shading.
  In 2D, which draws without depth, every overlapping fog-translucent fragment is shaded and
  blended in order, per sample under MSAA: at 1,000,000 cells with antialiasing the no-depth
  variants took `light` from 30.7 to 17.0 ms and `full` from 33.8 to 30.6 ms.
- **What 0.9.2 moved out of the per-vertex and per-fragment work**: none of it measurable on the
  machine above, and all of it work a smaller GPU pays for. `u_pointScale` replaced
  `u_viewportHeight` and `u_fov`; the model-view product, `u_pointScale` and the Blinn half
  vector `u_halfDir` are formed once per draw by `writePointShaderFrame`; fog is evaluated once
  per point instead of an `exp` per fragment.
- **Fog off** (10,000,000 points, device pixel ratio 2): 2D 99.7 → 92.4 ms, 3D 87.8 → 80.4 ms a
  frame; with fog on the frame is unchanged. A compile-time variant for fog off would remove one
  `exp2` per vertex and was not added; a shared uniform block would save microseconds a frame and
  add a buffer binding to every program, so it was not adopted.
- **Edges as a strip**: every vertex projects both endpoints, so four vertices are a third less
  vertex work than six.
- **The smoke ray march** does less arithmetic per sample (the density-texture coordinate map and
  the volume normalization once per pixel, the three multiple-scattering octaves share one `exp`,
  the blue-noise jitter fetched once): 17.2 against 14.5 ms a frame on the 562,000-cell Suo
  sample, same pixels (median of three interleaved runs, Apple M1 Pro, device pixel ratio 2).
- **A different primitive**: `GL_POINTS` beat instanced quads and both triangle arrangements by
  1.41–2.12× at one sample and by up to 1.90× with MSAA enabled at 4 samples, with the quad arms'
  rasterized and shaded fragment counts matched to five decimal places. Halving the primitive
  count with one triangle per point was the worst arm. Order-independent transparency, a depth
  prepass, storage reordering and the vertex-ALU hoist were all measured; none won.
- **Antialiasing** is worth about a fifth of the frame at point size 0.75 and a third at large
  sizes in 3D, and about twice the GPU time in a dense 2D view, where nothing is depth-rejected:
  orbiting 1,000,000 cells, GPU timer totals 25.5 ms on against 11.6 ms off with `full`, 17.5
  against 9.9 ms with `ultralight` (`scripts/render-scenarios.mjs --antialias on|off`).
- **Multiview** (Apple M1 Pro through ANGLE Metal): every view pays about 5–7 ns for every
  on-screen point sprite, whatever its size; a 10,000,000-point 2D embedding took 30 ms for one
  view and 147 ms for four, and 13.5 ms for the same four views with level of detail.
- **The stored order** (Apple M1 Pro; standalone WebGL2 harness on the real draw order,
  translucent 2-px points, all cases in one run on a loaded machine): 10,000,000 points drew in 18
  ms against 68 ms in source order on Chromium (15 against 57 on WebKit, 14 against 57 on Firefox),
  a reduced level of 8,000,000 points in 15 ms against 14 ms for the compact copy it replaced, and
  a zoomed-in culled frame in 7–8 ms against 21–31 ms for the per-point index buffer it replaced.
  Adopting the order of a 10M-point frame draws it about 3× faster in 3D and in 2D (21 ms against
  67 ms, no vsync, Apple M1 Pro).
- **A ranked order** is two radix passes: 82 ms for 10M cells in Node on an Apple M1 Pro.
- **Adoption at 10M 3D points**: 14–19 ms of CPU, once (it uploaded 120 MB of positions and 40 MB
  of colors: 32–35 ms); turning LOD on used to block the page for 2.3 s. At 100M 3D points before
  the chunked gather every forced level drew 100M points at 383 ms a frame; now the levels draw
  2.3M–51M points.
- **Cells and arrays past one `ArrayBuffer`**, measured in Chromium (151): 178,956,971 3D cells (2^29 +
  1 floats, refused as an `ArrayBuffer`) generated in the worker, assembled in a memory on the
  page, their bounds (1.0 s) and cell-order digest (3.0 s) read, and their tree built in the
  worker from slices (50 s).
- **Connectivity edges**: a k = 15 graph of 50M cells holds 3.0 GB of forward adjacency. The
  selection gives the records of the old ordered-records layout bit for bit, proved against it on
  synthetic graphs (648 selections, 12.3M records). At 10M cells (70M edges, K = 250,000): no
  hidden cell 0 ms after the prefix (about 0.1 s once, when K is set); a filter leaving half the
  cells 4–11 ms; one leaving a fifth about 0.2 s (the cell walk).
- **The read size**: on a whole-screen map, 2,000 of 2.3M cells draw about ten times larger; 1M
  of 10M are dense already and draw normally.
- **Frame-cost instruments** (2026-11-01): the GPU timer (`EXT_disjoint_timer_query_webgl2`) is
  in Chromium on a hardware GPU; Chromium's software GL, Firefox and WebKit do not have it. A
  fence polled in tasks answers within 6 to 10 ms in WebKit and 4 to 6 ms in Chromium on an idle
  Apple M1 Pro, and within up to 150 ms on a loaded hosted runner. A 2D view at full framing is
  measured no faster with culling (721 against 438 ms a frame at 1M cells on software GL) and
  keeps every cell.
- **Waits and costs that set a path** (Apple M1 Pro through ANGLE Metal unless stated; no date is
  kept for most of them):

  | What | Measured | What it set |
  |---|---|---|
  | The first read of a shadowed GL value during a frame of a large view | Waits for that whole frame: 0.2 s for `colorMask`, first read by the GPU permute's source draw during a 100M-point adoption; Chromium's `getVertexAttrib` was asked once a pass and waited for the frame before it, 2.3 s over the adoption | `primeGlState` where the context is made |
  | The error queue read after an allocation at the start of a 100M 3-D adoption | 0.7 s | an order's allocations are checked in a later frame (`onError` of `_allocateGpu`) |
  | `getError()` read after in-place writes by an overlay | An overlay rebuilding the tables of seven restored views spent 112 ms there; two error reads in the allocating slice cost up to 90 ms a view on the Suo atlas | `requireLiveContext` for sub-uploads; one read, a slice later, for both textures |
  | A highlight of every cell at 10M points | Gathering millions of positions on the CPU 72 ms, the store cleared by the GPU process before it is written 54 ms more; three `getError()` checks in a publication cost 104 ms of a 199 ms highlight | A highlight draws from the view's point store when that writes no more bytes; one check, after the store is sized |
  | A lasso's preview at each move (1,078,316 cells, half and 90 % of them in it; Chromium, Firefox, WebKit, one thread of an Intel Xeon Gold 6248R) | Counting the marked cells a filter lets show 9 ms in each engine cell by cell, 0.7 / 1.3 / 0.7 ms four at a time; writing the marks 5.4 / 5.6 / 3.8 ms by stretches of neighbors, 1.7 / 2.1 / 1.7 ms cell by cell; showing again that the list ascends 1.6 / 2.2 / 3.5 ms at each reader | `countShownMarks` (`rendering/alpha-visibility.js`) reads whole words; only a list without a gap is filled in one stretch; a list a cell set makes is ascending by how it is made and is not checked again (`data/cell-set.js` `isCellList`) |
  | A shader program compiled on first use | Holds that frame for about 100 ms (the pulse's reset program is compiled ahead in `prepare()`); the permute and highlight programs took 90 to 190 ms the first time a machine compiled them (a 10M tree's adoption, or a highlight of millions of cells) | Programs are compiled ahead of first use (`prewarm` in `high-perf/gpu-permute.js`), and those that order a map have their status read before its cells are sent (`ready`): asked for in the first gather, Firefox answered only once the GPU had taken every cell in |
  | The gather's source texture | Metal has no three-channel 32-bit format, so an RGB32UI texture would be converted on the CPU: 50 ms against 13 ms for 10M 3-D points | One-channel R32UI, one texel a word |
  | Tree transfer to the main thread | Tens of thousands of per-leaf transfers made the receiving task cost about 50 ms at 10M points; a structured clone of the node objects costs about a microsecond a node on the receiving thread (35 ms in one task for the 38,568 nodes of a 10M-point octree) | One shared leaf-id buffer; `encodeSpatialTree` |
  | Adopting a draw order band by band | With 8M 3-D cells, 8M in one frame held the main thread 29 ms (Chromium), 54 ms (Firefox) and 104 ms (WebKit), mostly writing the slot map's texels; at 2^21 points a frame the adoption takes a median 12.5 / 3 / 23 ms (the first, which allocates the map and the source, up to 22 / 40 / 65 ms) | `STORE_ORDER_POINTS_PER_FRAME`, 2^21 points a frame |
  | Frustum-culled draws without `WEBGL_multi_draw` | At 10M points, 252 coarsened ranges drew a zoomed view in 7 ms on all three engines, against 21 to 31 ms for the per-point index path they replaced | `MAX_CULLED_DRAW_RANGES` (256) |
  | Separate position and color streams | With 5M points on Chromium/Metal the split full-detail draw was within noise of the interleaved one (positions and colors used to share one 16-byte record, so every color change repacked and re-uploaded the positions) | Two streams |
  | The draw order's units in 1D and 2D | In 3D the leaf order makes a 10M-point full-detail frame about 4 times cheaper than source order. With no depth, every point blended and multisampling, leaf order is the slowest order: 10M 2-D points drew in 300 to 500 ms against 145 to 195 ms in source order (Chromium, benchmark harness); in the app a 10M-point 2-D full-detail frame drew in 21 ms with 64 coarse units against 67 ms in source order (no vsync, GPU-bound) | 64 areas for 1D and 2D (`AREA_DEPTH`) |
  | Firefox's limit on one draw | It refuses any draw over 30,000,000 vertex ids (`webgl.max-vert-ids-per-draw`) with `INVALID_OPERATION`: 30,000,000 is accepted and 30,000,001 is not (probed on Chromium, Firefox and WebKit); Chromium and WebKit drew 200M points in one call (the 50M to 100M scale probe) | The segment limit of `drawPointsInSegments` |
  | Ambient animation on the main thread | Under a software renderer or a headless browser that reads every WebGL frame back, a marker run of 400 genes (32 ms of statistics) took over 40 s, because its worker's replies only ran between frames | Ambient pacing |
  | Pacing under SwiftShader | A pipeline hides the cost of the first two or three frames of a burst: the lateness of three frames came two frames after them (why the loop times the frames it runs without drawing). Pacing every frame by a fence took smoke on Metal from 60 to 45 frames a second. The velocity overlay of `data-mapping-multi.h5ad` on 2026-11-07: page 34 to 38 frames a second instead of 17, a change shown in 60 ms instead of up to 112 | Pacing on the page's own lateness |
  | The display interval | 2026-11-07: two animation-frame periods measured 14.5 ms in WebKit (60 Hz) and 7.5 ms in Firefox (120 Hz); WebKit's timestamps are the callbacks' own times, up to a third of an interval apart from the display's | The interval is the mean of eight periods (`INTERVAL_PERIODS`); only the first and last timestamp count in it, so the two ends' third each over eight periods leaves it within a twelfth of an interval, far inside the half a late frame is told by (`LATE_AT_INTERVALS`, 1.5) |
  | The frame-cost measurement on a GPU that takes seconds a frame | The frames it asked for were most of an opening's time (macOS Firefox on hosted runners) | It stops where no presented pane would draw fewer cells (`nothing-fewer`) |
  | The smoke noise volumes | 256³ cost 146 MiB of GPU memory as a pair (18 MiB at 128³); GPU generation (`startCloudNoiseGenerationGPU`) is about 100 to 200 times faster than CPU generation (machine not stated). A generation turn that took one phase each made a generation some twenty-five animation frames long, well over a minute for a 32-cubed volume where a frame takes seconds (a software renderer) | `MAX_SMOKE_NOISE_RESOLUTION` 128; phases batched by `batchBudgetMs` |
  | A discard in the no-depth fragment shader | Two separate discards cost 12% of a dense antialiased 2-D frame (1M points, 4x multisampling): 35.6 ms against 31.4 ms for the same pixels | One discard in `HP_FS_FULL_NO_DEPTH` |
  | A point-size ceiling in the lighter shaders | A ceiling of 192 measured 1.23 times the GPU frame time at point size 40 and 1.90 times at 60 | One sprite-size function for every quality |
  | Edge draw inputs | The same vertex arithmetic on texture-fetched positions rasterized some 3-D connectivity lines differently from attribute-fetched ones on Metal (measured 2026-10-23) | The edge draw keeps attribute inputs, and the GPU gather copies bits into draw records |
  | The backdrop figure lattice (`backdrop-looks.spec.mjs`) | The share of a figure PNG's lattice darker than 192, 0.16 in WebKit and 0.12 in Chromium, and the PNG that held no point (measured in {doc}`36_decisions_figure_export`, Measurements) | The spec measures the lattice, not the count of colors |
  | The no-depth point shaders against a discarding twin | They were compared within one rounding step per channel, after hosted macOS Firefox drew one pixel of Light differently once it gained a rim; since 2026-11-12 they are compared exactly (record 38) | The tolerance of `point-shader-no-depth-parity.spec.mjs` |
  | Antialiasing on a flat view | Orbiting a 1,000,000-cell 2-D view, the GPU timer total went from 11.6 to 25.5 ms a frame with `full` (2.2 times) and from 9.9 to 17.5 ms with `ultralight` (`scripts/render-scenarios.mjs --antialias`), against 20 to 35% in 3-D, where depth testing rejects most fragments first | `AUTOMATIC_ANTIALIAS_CELL_LIMIT_FLAT` |

- **What moves over still cells** (2026-12-23; the GPU's time a frame from a timer query, the
  median of 64 frames, 160 at a million; Chromium on ANGLE, a Tesla V100-SXM3 and a Xeon Platinum 8280L; a
  1440 × 1000 window at ratio 1, antialiasing off; synthetic cells in one job, the two builds
  turn about, three rounds, two for the flat map; the rounds within 0.1 ms):

  | The camera still, a vector field flowing (ms) | The base drawn each frame | The base kept |
  |---|---|---|
  | 10,000,000 cells in 3-D, one view | 1.89 | 0.26 |
  | 10,000,000 in 3-D, four views | 6.98 | 0.67 |
  | 10,000,000 in 3-D, level of detail and culling on, one view | 0.89 | 0.24 |
  | 10,000,000 in 3-D, level of detail and culling on, four views | 2.94 | 0.77 |
  | 10,000,000 on a flat map, one view | 2.89 | 0.24 |
  | 1,000,000 on a flat map, one view | 0.51 | 0.24 |

  With the camera turning the flow's frames cost the same (7.08 and 7.07 with four views), and
  a pulse's less than when each turned base was copied (1.76 and 1.67 with one view, 6.79 and
  6.53 with four).

- **Density ink** (2026-12-09, one Apple M1 Pro; Chromium 158 on ANGLE Metal,
  Firefox 159 and WebKit 27.2, Playwright's builds; every browser run alone in
  a heavy-job slot, the timings with no other heavy job and a one-minute load
  of 3.0 to 7.5). The capability, precision, cost and level-of-detail numbers
  were measured on the design's prototype of the passes, before the build; the
  shipped passes are those passes and were not timed again.

  - **Capability.** `EXT_color_buffer_float` and `EXT_float_blend` in every
    engine, headed and headless, on the page, an OffscreenCanvas and a worker;
    `EXT_color_buffer_half_float` not in Firefox. Every float32 format
    rendered, blended and read 5,000 additions of 0.3, 0.7 and 1 (one a
    channel) as 1,500, 3,500 and 5,000; the half-float formats stopped at 512,
    1,024 and 2,048, where a half float's spacing (0.5, 1 and 2) passes the
    weight added: small additions stop landing from 512, and additions of 1 at
    2,048.
  - **Precision** (pixels that differ in the resolved 8-bit image, on a sparse,
    a Suo-like and a dense fixture: 433,072, 135,692 and 25,486 inked pixels):

    | | Chromium (GPU) | Chromium (SwiftShader) | Firefox | WebKit |
    |---|---|---|---|---|
    | The same draw twice | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
    | The draw order reversed | 0 / 1 / 0 (by 1) | 0 / 0 / 0 | 2 / 1 / 0 (by 1) | 0 / 1 / 0 (by 1) |
    | The page against an OffscreenCanvas and a worker | 0 | 0 | 0 | 0 |
    | Half floats instead of float32 | 73,210 (by up to 2) / 42,197 (10) / 12,646 (43) | 22,197 / 18,038 (3) / 9,268 | as Chromium on the GPU | as Chromium on the GPU |

    The densest pixel read 135, 637 and 18,578 in float32 against 134, 621 and
    2,048 in half floats. The order matters only in the last bit, so the screen
    and a figure draw one order.
  - **Cost of a frame** (frame start to a one-pixel read-back once the frame is
    drawn, median of 90 frames after 30; Suo with every one of its 561,947
    cells drawn, 1440 × 1000 CSS pixels; the 10,000,000-cell cloud synthetic):

    | Case (ms) | `full` | `ink` | More |
    |---|---|---|---|
    | Suo, 2-D, device pixel ratio 1 | 4.8 | 6.7 | 1.9 |
    | Suo, 2-D, device pixel ratio 2 (median of three runs) | 6.5 | 10.7 | 4.2 |
    | Suo, 3-D, device pixel ratio 1 | 6.8 | 7.2 | 0.4 |
    | Suo, 3-D, device pixel ratio 2 (median of three runs) | 9.5 | 11.5 | 2.0 |
    | 10M, level of detail on (3,848,325 points drawn), ratio 2 | 11.6 | 13.1 | 1.5 |
    | 10M, every point, ratio 2 | 14.0 | 25.7 | 11.7 |

    The reduction to the typical density is about 1 to 2 ms of it (a fixed
    `k` against the typical rule, Suo 2-D at ratio 2). The page's own part of
    a frame was 1.3 to 1.7 ms at Suo in both looks. The ink's extra cost is the
    full-pane work (two float targets cleared and written, the reduction, the
    resolve), which grows with the pixels, plus the float blending of every
    fragment, which grows with overdraw and dominates at 10M with every point
    drawn. In 3-D `full` already pays a depth test and a multisample resolve,
    so the ink's margin is smaller. A 60 Hz frame (16.7 ms) holds for every
    Suo case and for 10M with the level of detail on; with every point drawn at
    10M it does not. GPU timer queries were not used for the totals: on ANGLE
    Metal their per-pass sums exceeded 16.7 ms while the page drew 60 frames a
    second, so they are relative only.
  - **The typical density along a camera path** (Suo, 2-D; the prototype took
    it per pixel): the whole view at a fill of 0.2, 0.4, 0.6, 0.8 and 1.0 gave
    `W_typ` 27.5, 9.4, 8.8, 8.4 and 8.4, and the five largest groups framed one
    by one (Mid erythroid, Iron recycling macrophage, LYVE1+ macrophage,
    Monocytes, NK) 7.6, 10.7, 9.5, 7.5 and 11.8, with `k` from 0.069 to 0.254.
    At their default views Pancreas gave 2.29 (`k` 0.83), Suo 8.59 (0.22) in
    2-D and 10.2 (0.19) in 3-D, PBMC 10k 12.9 (0.15) and 15.0 (0.13). On
    Suo's whole view the rules gave `k` 0.076 (from the maximum), 0.153 (the
    95th percentile) and 0.161, 0.221 and 0.268 (the typical rule at 0.75,
    0.85 and 0.9). Over 8 × 8 blocks Suo's typical rule at 0.85 gives `k`
    0.248 against 0.223 per pixel: slightly stronger ink.
  - **Levels of detail** (Suo 2-D, ratio 1, forced levels):

    | Points drawn | Size `s` | Weight | Ink mass | `W_typ` per pixel | 4 × 4 blocks | 8 × 8 | 16 × 16 |
    |---|---|---|---|---|---|---|---|
    | 1,000 | 2.13 | 124.3 | 1,676,912 | 106.3 | 49.4 | 23.7 | 12.0 |
    | 5,956 | 2.13 | 20.9 | 1,673,081 | 23.2 | 14.0 | 9.95 | 7.89 |
    | 35,496 | 1.60 | 6.22 | 1,675,257 | 12.1 | 9.08 | 8.06 | 7.30 |
    | 86,658 (the level at rest) | 1.31 | 3.78 | 1,676,632 | 10.3 | 8.38 | 7.79 | 7.21 |
    | 211,565 | 1.13 | 2.10 | 1,677,522 | 9.19 | 8.06 | 7.69 | 7.19 |
    | 561,947 (every cell) | 1 | 1 | 1,677,648 | 8.49 | 7.90 | 7.65 | 7.18 |

    At 10M (sprites under a pixel) the level of 3,848,325 points (`s` 1.122,
    weight 2.06) held 5,246,038 against 6,605,570 with every point drawn: 79.4%,
    `1 / s²`, before sprites under a pixel deposited their true area. The
    shipped weights hold the mass at every forced level and at the automatic
    one, in the live view and a kept one, to 1e-12 relative
    (`tests/ink-look-contract.test.mjs`, 60,000 cells).
  - **Memory.** 24 bytes a drawing-buffer pixel for the two targets, plus the
    blocks and the reduction's levels: about 35 MB at 1440 × 1000, 138 MB at
    2880 × 2000 and 354 MB at 5120 × 2880. In the app (Chromium, Pancreas, a
    1440 × 900 window at ratio 1) the renderer counted 0.06 MB of GPU memory
    in `full`, 29.9 MB in `ink`, 0.014 MB more once a gene was inked by values
    (3,696 floats and the map's stops), and every ink byte freed back in
    `full`.
  - **Exactness of the shipped passes.** `tests/browser/ink-passes.spec.mjs`
    draws a seeded cloud (sprites of 0.5 to 14 px, three layers, two panes,
    both mixes) and finds it the same bytes twice and equal, byte for byte, to
    a float64 reference of the passes, in Chromium, Firefox and WebKit.
    `tests/browser/figure-export.spec.mjs` finds a figure of a pane at the
    pane's size equal to the pane, with no tolerance, in the three engines, in
    the worker and on the page, for a categorical field, a continuous field's
    values and its colors.

## Tried and reverted

- **Pacing every ambient frame by a GPU fence's latency** (2026-11-07). A fence measures latency, not occupancy, so it held back GPUs that keep up: smoke on Metal went from 60 to 45 fps. Replaced by pacing on the page's own lateness, confirmed by the fence only when a frame is due.
- **Unread cells as the no-value gray** (design of 2026-10-28). Cells not
  read were NaN and drawn in the gray beneath, with the difference stated
  only in text. On a large map a 0 and "not read" looked the same. It was
  replaced on 2026-10-29 by the fade and the larger read cells.
- **One gray (211) on every theme.** It was replaced on 2026-10-30 by
  `zeroCellColor`.
- **The gray as far from every background as 211 is from white** (15.44 L\*,
  2026-10-30 to 2026-12-23). It took no account of the scale, whose faint end was
  then fainter than the gray: seen by a dot of one pixel, Viridis' start on
  the dark grid had 0.60 of the gray's difference, Magma's 0.33, and Reds' on the
  light grid 0.05.
- **`hasBeneathCells`** was replaced by `colorLayersOf` when the third layer
  arrived.
- **Ranking a share's cells by open position.** A share not open in its priority
  order, chunk steps included, was ranked by open index under the default seed, so the
  cells drawn first changed with the order the cells were open in. Since 2026-10-30
  ranks follow identity.
- **An earlier fixed ladder of 18 reductions** was replaced by fixed counts
  in priority order. The coarsest reduction, 44, survives as the farthest
  camera's size cap.
- **Automatic culling on a 2D full framing** made frames slower (above). It
  led to the rule that an automatic choice is verified and turned off again
  when it is no faster, and later when it is not worth the cells left out.
- **A growth fix counted capacity as held bytes.** `PointStore#byteLength`
  briefly reported capacity, so recoloring was refused during growth. It
  now reports the cells held, and `allocatedByteLength` reports the storage.
- **A layering spec set up wrongly.** Its "2D" view still had depth and its
  3D sheet faced away at an angle. The spec now uses `setViewEmbedding` and a
  sheet facing the camera. The lesson: prove the inputs of a pixel
  comparison before trusting it.
- **Fragment-shader simplification in 3D views, per-vertex arithmetic hoists**: measured no
  effect ("Measurements that justify it"); not to be re-opened without a new measurement.
- **Instanced quads, two triangles or one triangle a point** instead of `GL_POINTS`:
  measured slower (above).
- **Order-independent transparency, a depth prepass, storage reordering for fill, the
  vertex-ALU hoist**: measured, none won.
- **A compile-time variant for fog off, a shared fog uniform block**: not added (above).
- **A packed RGB kept color store** (3 bytes a point): replaced by RGBA8 because Metal needs a
  4-byte vertex stride and ANGLE kept a converted copy that it converted again after every write.
- **A whole-source gather texture**: Chromium refuses it at 100M 3D points (see "Stores, orders,
  trees and the frame").
- **A near fade or shrink of cells by distance, a higher point-size ceiling in the lighter
  shaders, a slider range past the cap**: see the 2026-11-11 rows and "Stores, orders, trees and
  the frame". The near fade (an ordered-dither opacity from 0.5 to 0.2 of the focus
  distance in 3-D orbit panes; cells nearer than 1.5 of a camera 3 from the target were left
  unpicked while it lasted) shipped and was removed the same day, 2026-11-11, on the owner's
  decision that near cells must not fade; the sprite cap went from 128 to 160 px the same day at
  the owner's request. `tests/browser/point-near-camera-solid.spec.mjs` fails if any
  distance-based fade or shrink returns (it also caught the orbit anchor's compass, whose red
  mark showed as one red pixel beside the near cell once the target came close to the eye:
  "310 px against the cap 160" on WebKit). It would need the owner's word.
- **A frame-time verdict on shader quality from the wall-clock interval between
  `requestAnimationFrame` callbacks.** That interval is quantised to the display refresh and
  mixes CPU, GPU, compositor and scheduling; an implementation that measured one quality twice
  and used the twin difference as a noise floor was observed live to pass a 22 ms "separation"
  over a 7.5 ms floor on a machine whose frames were 100% janky and whose true effect is zero.
  The instrument now emits no verdict (`tests/shader-quality-look-not-speed-contract.test.mjs`),
  and the feature-toggle analysis restores no shader quality and has no shader-quality sweep:
  the three qualities measure the same on instrumentation that can resolve a difference.
- **A verdict that overrode a caller's own setting**: a verdict landing after a caller's
  `setAdaptiveLOD` or `setFrustumCulling` turned the caller's culling off or level of detail on
  again, mid-benchmark and mid-test (a hosted runner's software GL measures most openings too
  slow). Every report and every such call now names the opening it belongs to.
- **A rule that added the spread and the poll interval** to the cheapest sample: see the
  2026-11-01 rows.

- **Density ink: what its prototype and its build tried and dropped**
  (2026-12-09). Half-float targets (the first plan; measured wrong, above). A
  fixed `k`, and `k` from the densest pixel or the 95th percentile (above).
  The typical density per pixel (it paled the ink at every coarse level). A
  deposit that ignored a sprite's true area under one pixel (a level of
  sub-pixel sprites lost 21% of its ink). The typical density counting the
  read cells in full while some cells were not read (`k` 0.100 against 0.240).
  Mixing in display values. The mean of colors as the only mix of a
  continuous field (built first; the owner chose values, then the choice of
  both). The option text "Density ink (overlaps add up)". The benchmark's pass
  profiler naming the shared fold by the smoke build's uniform.

## Known limits and open items

- **The velocity overlay's drop chance between its two speeds** follows the
  frame rate slightly. A particle's chance of being dropped each frame is
  mixed in the particle-update shader between two per-frame chances, one for
  the slowest and one for the fastest speed (`PARTICLE_UPDATE_VS`
  `dropChance = mix(u_dropChanceSlow, u_dropChanceFast, speedNorm)`), each of
  which the CPU normalizes to the frame's length
  (`normalizeVelocityDropChance`). At the two speeds a particle's survival
  over a second is the same at every frame rate (the contract test drives the
  real viewer at 30, 60 and 144 Hz and compares); between them a mix of two
  normalized chances is not the normalized mix: at a speed of 0.4 of the
  range a particle survives a second with probability 0.4854 at 30 Hz against
  0.4846 at 60 Hz (0.17 %). Exact invariance would need a power a particle a
  frame in the shader, which it avoids by design (the per-frame powers are
  uniforms made on the CPU). How much of its velocity a particle keeps and how
  much of a trail is left are uniforms with no mix, and match at every rate.
- **A pulse frame draws the PAGA graph and the cell marks again** where it
  draws over a kept base (antialiasing off, highlights pulsing or a vector
  field flowing): they lie over the rings, so the base cannot hold them. It costs
  their own pass, nothing by the number of cells
  ({doc}`40_decisions_compute/17_trajectory_on_the_page`, "Numbers now"). A
  frame drawn whole, or under the pulse's sample mask, draws what it drew.
- **Highlight rings** are drawn at the level's point size, not the read
  size, so a ring around an enlarged read cell is too small
  (`rendering/highlight-renderer.js` sizes rings by
  `getCurrentLODSizeMultiplier` only).
- **Smoke** substitutes layer colors, but a volume has no layers or sizes:
  read cells are not enlarged there.
- **The zero-gray walk on a real atlas** (light, dark, zoom, coarse level,
  kept view, figure) has not been done. The first attempt stalled while the
  atlas was still opening, before the rendering code ran.
- **Planned renderer work:**
  - draw PNG and Hybrid figures from the GPU stores in the page's context,
    so they get layers, LOD and read cells for free;
  - let kept views share the live color store and R8 alpha (copy-on-write);
  - give edges and velocity one shared position texture;
  - reduce typed-array allocation sites;
  - split what is left of `rendering/viewer.js` (the views' records, the
    camera, the frame loop) and `rendering/high-perf-renderer.js` (the point
    stores, the passes).
- **`full-detail-frame-cost` on Firefox** read a 65 ms frame once while two
  heavy jobs ran. Measure on a quiet machine.
- **Automatic level of detail and culling: a verdict is what the bounds
  prove** (2026-11-01). A fence polled in tasks says only that the GPU
  finished between two polls: 6 to 10 ms apart in WebKit and 4 to 6 ms in
  Chromium on an idle Apple M1 Pro, up to 150 ms on a loaded hosted runner.
  Three samples' spread alone (0 to 2 ms) once called choices measured 2 to
  8 ms faster inside one poll interval faster (culling for 120 cells, 67
  against 61 ms, macOS WebKit). The fix of
  that added the larger of the spread and the poll interval to the cheapest
  sample, which counted the resolution twice: a 150 ms poll called frames
  measured 174 ms against 324 ms "no faster" (Linux
  Chromium), an untrue tip. Each sample is now bounds (the GPU's share
  between the poll before and the poll that saw it done, beside the page's
  share, which the clock measures exactly), the answer bounds the cheapest
  frame, the spread is only what the samples prove, and the verdict compares
  bounds: faster, no faster, or unresolved, said as such. Where the browser
  offers the GPU timer (Chromium on a hardware GPU), a frame's GPU time is
  exact and no verdict is unresolved. Still open, a product question: frames of every cell
  are measured right after an opening and the choice's frames later, so
  work of the opening that delays the polls widens the first bounds.
  Measuring both in the same window would remove that, at the price of a
  few frames drawn at full detail once the choice is on.
- **The browser suite on hosted runners** (2026-11-01): the page's own measurements made
  specs depend on the runner's GPU, which is why every spec runs on a fixed device, and a few
  pixels differ on hosted macOS and Windows Firefox that no local GPU shows. Both stories are in
  {doc}`38_decisions_testing_and_hosted_runners/index`.
- **Unchanged since the 2026-10-28 commit, still open:**
  - after a session restore, a kept view with labels on shows no centroid
    labels until labels are switched off and on;
  - on a phone, opening the panel while an analysis sheet covers 75–100%
    of the screen puts the panel underneath it; which one comes to the front
    is still to be decided.
- **Changes in flight:** colors and the legend were being changed on
  2026-10-30, and `data/cell-priority.js` changed that day (ranks by
  identity). Re-check the legend note text, the layer colors and the rank
  rule against the code before relying on this page for them.

- **Density ink is relative to the view.** Its darkness compares places
  within one pane: each pane's typical place is inked to 0.85 at strength 1,
  so a sparse dataset and a dense one look alike, and the ink is no density
  estimate to compare across views.
- **Density ink on a dark background**: dark palette colors fade where the
  cells are sparse (no special case, by decision).
- **Density ink at 10,000,000 cells with every point drawn** took 25.7 ms a
  frame on the machine measured (13.1 ms with the level of detail on): the
  float blending of every fragment grows with overdraw.
- **Density ink's memory**, 24 bytes a drawing-buffer pixel while the look is
  on (354 MB at 5120 × 2880), is counted and freed when the look is left, and
  a device that cannot hold it refuses the look naming the bytes.
- **Density ink and the draw order.** Float32 sums are exact only for one
  order: drawn in reverse, up to 2 pixels moved by 1 level. The screen and a
  figure draw the one order the look has; a second order would need its own
  proof.
- **The Mix row follows `visibility:changed`.** A future path that changes a
  view's ink coloring without that event would leave the row as it was until
  the next field change; the viewer's `setInkColoring` announces nothing
  itself. A coloring published for another number of cells than the view's
  mixes colors until the view's own is published.
- **Density ink was timed on its prototype**, in Chromium only; the shipped
  passes and Safari on real hardware are not timed yet.

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| Alpha-byte layers | `cellucid/assets/js/rendering/alpha-visibility.js` | `cellucid/tests/read-cell-layer.test.mjs`, `cellucid/tests/alpha-word-kernels-contract.test.mjs` |
| Small groups on top (the switch, the groups' layers, the list drawn from) | `cellucid/assets/js/app/utils/small-groups.js`, `cellucid/assets/js/app/state/managers/filter-manager.js` (`setSmallGroupsOnTop`), `cellucid/assets/js/rendering/high-perf/grouped-cell-index.js` | `cellucid/tests/small-groups-on-top-contract.test.mjs`, `cellucid/tests/browser/small-groups-on-top.spec.mjs`, `cellucid/tests/browser/gene-expression-layering.spec.mjs` |
| Gray for zero (the switch, its floor and legend model) | `cellucid/assets/js/app/state/managers/color-manager.js` (`setContinuousZeroGray`, `updateColorsContinuous`), `cellucid/assets/js/app/state/domains/colors.js` (`zeroGray`), `cellucid/assets/js/app/actions/definitions/coloring.js` (`color.continuous.zero-gray`), `cellucid/assets/js/app/ui/modules/legend-renderer.js` | `cellucid/tests/legend-continuous-filter-independence.test.mjs`, `cellucid/tests/session-filter-restore-full-state-contract.test.mjs` (restored; a value without it is off), `cellucid/tests/state-domains-contract.test.mjs` (the colors value), `cellucid/tests/gene-sample-contract.test.mjs` (figure note) |
| Where a scale starts while the zeros are gray | `cellucid/assets/js/rendering/scale-on-background.js`, `cellucid/assets/js/data/palettes.js` (`colormapPart`), `cellucid/assets/js/app/state/managers/color-manager.js` (`drawnColormapOf`, `coloringOnBackground`, `followCellBackground`) | `cellucid/tests/read-cell-layer.test.mjs` (every scale on every background), `cellucid/tests/legend-continuous-filter-independence.test.mjs` (the switch), `cellucid/tests/browser/gene-legend-zero-gray.spec.mjs` (cells, legend and figure) |
| Gray for 0 over a tissue's image | `cellucid/assets/js/rendering/tissue-tone.js`, `cellucid/assets/js/rendering/tissue-images.js` (`toneOf`) | `cellucid/tests/tissue-image-contract.test.mjs`, `cellucid/tests/backdrop-looks-contract.test.mjs`, `cellucid/tests/browser/tissue-section.spec.mjs` |
| Gray for 0, fade, read size | `cellucid/assets/js/rendering/read-cell-layer.js`, `cellucid/assets/js/rendering/neutral-gray.js` | `cellucid/tests/read-cell-layer.test.mjs`, `cellucid/tests/browser/gene-expression-layering.spec.mjs`, `cellucid/tests/browser/gene-sample.spec.mjs` |
| Color kernel (layer words) | `cellucid/assets/js/app/state/managers/continuous-colors.js`, `cellucid/assets/js/data/column-forms.js` | `cellucid/tests/continuous-color-table-contract.test.mjs`, `cellucid/tests/page-pipeline-contract.test.mjs` |
| Layer passes, read slot list | `cellucid/assets/js/rendering/high-perf-renderer.js`, `cellucid/assets/js/rendering/high-perf/read-cell-index.js`, `cellucid/assets/js/rendering/shaders/high-perf-shaders.js` | `cellucid/tests/high-perf-draw-order-contract.test.mjs`, `cellucid/tests/browser/render-blend-contract.spec.mjs` |
| Priority order and levels of detail | `cellucid/assets/js/data/cell-priority.js`, `cellucid/assets/js/rendering/high-perf/draw-order.js`, `cellucid/assets/js/rendering/high-perf/map-orders.js`, `cellucid/assets/js/rendering/high-perf/lod-levels.js`, `cellucid/assets/js/rendering/high-perf/store-order.js` | `cellucid/tests/spatial-index-draw-order-contract.test.mjs`, `cellucid/tests/map-orders-contract.test.mjs`, `cellucid/tests/lod-priority-order.test.mjs`, `cellucid/tests/browser/lod-priority-sample.spec.mjs`, `cellucid/tests/browser/lod-rank-order-resize.spec.mjs` |
| Picking at drawn size | `cellucid/assets/js/rendering/picking.js`, `cellucid/assets/js/rendering/viewer.js` | `cellucid/tests/picking-spatial-query.test.mjs` |
| Sprite size and cap | `cellucid/assets/js/rendering/point-sprite.js` (spliced into `shaders/high-perf-shaders.js` and `shaders/centroid-shaders.js`; read by `picking.js`, `read-cell-layer.js` and the figure export's `app/ui/modules/figure-export/utils/point-size.js` and `app/ui/modules/figure-export/utils/webgl-point-rasterizer.js`) | `cellucid/tests/point-sprite-contract.test.mjs`, `cellucid/tests/browser/point-near-camera-solid.spec.mjs` |
| Figure export layers | `cellucid/assets/js/app/ui/modules/figure-export/utils/drawn-cells.js`, `cellucid/assets/js/app/ui/modules/figure-export/utils/webgl-point-rasterizer.js`, `cellucid/assets/js/app/ui/modules/figure-export/utils/point-projector.js`, `cellucid/assets/js/app/ui/modules/figure-export/renderers/svg-point-markup.js` | `cellucid/tests/figure-export-drawn-cells-contract.test.mjs`, `cellucid/tests/figure-export-viewer-layer-fidelity.test.mjs`, `cellucid/tests/browser/figure-export.spec.mjs` |
| Smoke layer colors | `cellucid/assets/js/rendering/smoke-cloud/smoke-density.js`, `cellucid/assets/js/rendering/shaders/density-shaders.js` | `cellucid/tests/read-cell-layer.test.mjs` |
| Legend note, cell card | `cellucid/assets/js/data/gene-read-plan.js`, `cellucid/assets/js/app/ui/modules/legend-renderer.js`, `cellucid/assets/js/app/ui/modules/gene-read-control.js`, `cellucid/assets/js/app/ui/modules/cell-info.js` | `cellucid/tests/legend-renderer-terminal-ownership.test.mjs`, `cellucid/tests/read-cell-layer.test.mjs`, `cellucid/tests/gene-read-control-contract.test.mjs` |
| Automatic LOD and culling | `cellucid/assets/js/rendering/full-detail-frame-cost.js`, `cellucid/assets/js/rendering/viewer.js` (`measureFrameCostAfresh`, `reopenFrameCostMeasurement`, `askFrameCostFrame`, `frameCostBasis`, `frameCostOwesFrames`), `cellucid/assets/js/app/ui/modules/render-controls.js`, `cellucid/assets/js/app/ui/modules/benchmark/pass-profiler.js` (shares the GPU timer) | `cellucid/tests/full-detail-frame-cost.test.mjs`, `cellucid/tests/render-controls-exact-contract.test.mjs`, `cellucid/tests/benchmark-render-probes-contract.test.mjs`, `cellucid/tests/browser/full-detail-frame-cost.spec.mjs`, `cellucid/tests/browser/graphics-context-restore.spec.mjs` (verified again after a restore), `cellucid/tests/browser/helpers/device.mjs` (the simulated GPU timer every spec runs on) |
| Real-GPU launch for timings | `cellucid/scripts/lib/browser-launch.mjs`, `cellucid/assets/js/rendering/renderer-identity.js` | `cellucid/tests/browser-launch-contract.test.mjs`, `cellucid/tests/benchmark-renderer-identity-contract.test.mjs` (what each engine's renderer string says on each platform) |
| Pixel parity after settle | `cellucid/tests/browser/snapshot-compact-lod-parity.spec.mjs`, `cellucid/tests/browser/figure-export-multiview-parity.spec.mjs`, `cellucid/tests/browser/frustum-culling-parity.spec.mjs`, `cellucid/tests/browser/unplaced-cells.spec.mjs`, `cellucid/tests/browser/graphics-context-restore.spec.mjs` | (the specs themselves) |
| Settled includes every pending draw order | `cellucid/assets/js/rendering/high-perf-renderer.js` (`isPresentedGeometrySettled`) | `cellucid/tests/high-perf-draw-order-contract.test.mjs` (a lookup tree without culling or LOD) |
| Fence polls | `cellucid/assets/js/rendering/gl-utils.js` (`placeFence`, `fenceHasPassed`, `deleteFence`): deferred error checks, the frame-cost measurement, `whenGpuIdle` and the drawn frames' fences (`viewer.js`), smoke noise batches, backdrop bakes | `cellucid/tests/webgl-deferred-error-check-contract.test.mjs`, `cellucid/tests/full-detail-frame-cost.test.mjs`, `cellucid/tests/smoke-noise-generation-transaction.test.mjs` (their fakes refuse a flagged poll; the first also holds the replacement and its spacing) |
| Programs let go of while they link, errors an earlier call left | `cellucid/assets/js/rendering/gl-utils.js` (`startLink`, `linkIsSettled`, `readLinkStatus`, `deleteWhenLinked`), `cellucid/assets/js/rendering/gl-errors.js` (`settleEarlierWebGLErrors`) | `cellucid/tests/gl-deleted-object-contract.test.mjs`, `cellucid/tests/smoke-noise-generation-transaction.test.mjs` (smoke left and entered again), `cellucid/tests/webgl-deferred-error-check-contract.test.mjs`, `cellucid/tests/browser/renderer-smoke.spec.mjs` (shows it on a real GPU) |
| Point stores, segments, large arrays | `cellucid/assets/js/rendering/high-perf/point-store-segments.js`, `cellucid/assets/js/rendering/gl-utils.js` (`drawPointsInSegments`), `cellucid/assets/js/utils/large-arrays.js`, `cellucid/assets/js/rendering/linear-texture.js` | `cellucid/tests/browser/segmented-point-stores.spec.mjs`, `cellucid/tests/large-arrays-contract.test.mjs` |
| Adopting a tree's order | `cellucid/assets/js/rendering/high-perf/gpu-permute.js`, `cellucid/assets/js/rendering/high-perf/store-order.js`, `cellucid/assets/js/rendering/gl-errors.js` (`deferWebGLErrorCheck`) | `cellucid/tests/high-perf-draw-order-contract.test.mjs` (band by band, resized, stopped part way), `cellucid/tests/vertex-attribute-release-contract.test.mjs`, `cellucid/tests/webgl-deferred-error-check-contract.test.mjs`, `cellucid/tests/browser/lod-rank-order-resize.spec.mjs` |
| The frame loop and its pacing | `cellucid/assets/js/rendering/viewer.js`, `cellucid/assets/js/rendering/frame-phases.js`, `cellucid/assets/js/rendering/ambient-frame-pacing.js`, `cellucid/assets/js/rendering/frame-rest.js`, `cellucid/assets/js/rendering/frame-clock.js`, `cellucid/assets/js/rendering/base-layer-cache.js` | `cellucid/tests/ambient-frame-pacing-contract.test.mjs`, `cellucid/tests/frame-phases-contract.test.mjs`, `cellucid/tests/backdrop-looks-contract.test.mjs` (a fade timed by the frame clock), `cellucid/tests/browser/frustum-culling-parity.spec.mjs` |
| The images of a tissue | `cellucid/assets/js/rendering/tissue-images.js`, `cellucid/assets/js/rendering/tissue-image-tiles.js`, `cellucid/assets/js/rendering/shaders/tissue-image-shaders.js`, `cellucid/assets/js/data/tissue.js` (`imageLevels`, `imagesUnder`), `cellucid/assets/js/data/anndata/reader/tissue.js`, `cellucid/assets/js/app/ui/modules/figure-export/components/tissue-image-figure.js` | `cellucid/tests/tissue-image-contract.test.mjs`, `cellucid/tests/pane-layers-contract.test.mjs`, `cellucid/tests/browser/tissue-section.spec.mjs` |
| Tissues: the transform, the rule, the settings, the scale bar | `cellucid/assets/js/data/display-transform.js`, `cellucid/assets/js/data/tissue.js`, `cellucid/assets/js/data/anndata/reader/tissue.js`, `cellucid/assets/js/app/state/managers/tissue.js`, `cellucid/assets/js/rendering/scale-bars.js`, `cellucid/assets/js/app/ui/modules/tissue-controls.js`, `cellucid/assets/js/app/ui/modules/figure-export/components/scale-bar.js` | `cellucid/tests/tissue-contract.test.mjs` |
| The order of a pane's layers | `cellucid/assets/js/rendering/pane-layers.js`, walked by `cellucid/assets/js/rendering/viewer.js` (`drawPane`), `cellucid/assets/js/app/ui/modules/figure-export/utils/webgl-point-rasterizer.js`, `cellucid/assets/js/app/ui/modules/figure-export/renderers/png-renderer.js`, `cellucid/assets/js/app/ui/modules/figure-export/renderers/svg-renderer.js` and `cellucid/assets/js/app/ui/modules/figure-export/figure-export-ui.js` | `cellucid/tests/pane-layers-contract.test.mjs`, `cellucid/tests/browser/paga-overlay.spec.mjs`, `cellucid/tests/browser/velocity-reduced-motion.spec.mjs`, `cellucid/tests/browser/highlight-pulse-layer-parity.spec.mjs` |
| Overlays: the PAGA graph, the cell marker, their shared programs | `cellucid/assets/js/rendering/overlays/paga/`, `cellucid/assets/js/rendering/overlays/cell-marker/`, `cellucid/assets/js/rendering/overlays/shared/` (`disc-program.js`, `instanced-batches.js`), `cellucid/assets/js/rendering/cell-pick-gesture.js` | `cellucid/tests/paga-plan-contract.test.mjs`, `cellucid/tests/paga-overlay-contract.test.mjs`, `cellucid/tests/cell-pick-contract.test.mjs`, `cellucid/tests/browser/paga-overlay.spec.mjs`, `cellucid/tests/browser/compute-cell-pick.spec.mjs` |
| Shader quality, fog, point-size curve | `cellucid/assets/js/rendering/shader-quality.js`, `cellucid/assets/js/rendering/shaders/fog-shaders.js`, `cellucid/assets/js/rendering/point-size-scale.js`, `cellucid/assets/js/rendering/shaders/high-perf-shaders.js` | `cellucid/tests/vertex-attribute-location-contract.test.mjs`, `cellucid/tests/high-perf-hidden-point-rejection-contract.test.mjs`, `cellucid/tests/browser/point-shader-no-depth-parity.spec.mjs`, `cellucid/tests/browser/sculpted-point-pass-state.spec.mjs` |
| Density ink: the passes, the rule, the weights, the coloring and the mix | `cellucid/assets/js/rendering/ink/` (`ink-shaders.js`, `ink-pass.js`, `ink-weights.js`, `ink-coloring.js`), `cellucid/assets/js/rendering/high-perf/ink-look.js`, `cellucid/assets/js/rendering/read-cell-layer.js` (`neutralInkColor`), `cellucid/assets/js/app/state/managers/per-cell-array-ownership.js` (`recordInkColoring`, `inkColoringOf`, `publishInkColoring`), `cellucid/assets/js/app/state/managers/continuous-colors.js` (`writeContinuousPositions`) | `cellucid/tests/ink-k-rule-contract.test.mjs` (against `cellucid/tests/helpers/ink-reference.mjs`), `cellucid/tests/ink-look-contract.test.mjs`, `cellucid/tests/browser/ink-passes.spec.mjs`, `cellucid/tests/browser/ink-look.spec.mjs` |
| What a density pass shares (float accumulation, the fold to one texel, the full-pane triangle, a cell's layer in GLSL, the GL state it borrows) | `cellucid/assets/js/rendering/density/` | `cellucid/tests/ink-k-rule-contract.test.mjs`, `cellucid/tests/smoke-transaction.test.mjs`, `cellucid/tests/benchmark-render-probes-contract.test.mjs`, `cellucid/tests/browser/ink-passes.spec.mjs`, the smoke specs |
| Density ink's controls (the option, Ink strength, Mix) | `cellucid/index.html` (`#hp-shader-quality`, `#ink-controls`), `cellucid/assets/js/app/ui/modules/render-controls.js` (`inkStrengthAt`, `syncInkControls`), `cellucid/assets/js/app/ui/components/info-tips.js` (`shader-quality`, `density-ink`) | `cellucid/tests/render-controls-exact-contract.test.mjs`, `cellucid/tests/session-renderer-control-publication-contract.test.mjs`, `cellucid/tests/browser/ink-look.spec.mjs` |
| What the shaders draw, read back | `cellucid/assets/js/rendering/shaders/`, `cellucid/assets/js/rendering/overlays/velocity/velocity-shaders.js`, `cellucid/assets/js/rendering/shaders/edge-grid-shaders.js` | `cellucid/tests/browser/point-sprite-pixels.spec.mjs`, `cellucid/tests/browser/velocity-pass-pixels.spec.mjs`, `cellucid/tests/browser/connectivity-edge-gather-parity.spec.mjs`, `cellucid/tests/browser/smoke-composite-pixels.spec.mjs`, `cellucid/tests/browser/point-shader-no-depth-parity.spec.mjs` |
| The pass profiler's passes | `cellucid/assets/js/app/ui/modules/benchmark/pass-profiler.js` (`PASS_SIGNATURES`, `SHARED_PROGRAM_UNIFORMS`) | `cellucid/tests/benchmark-render-probes-contract.test.mjs` |
## Related pages

- {doc}`07_rendering_pipeline_webgl_and_performance_notes` (the renderer:
  passes, culling, frame cost, footguns)
- {doc}`12_figure_export_architecture` and {doc}`36_decisions_figure_export`
  (density ink in a figure)
- {doc}`19_subsampling_specification` (the uniform rank behind levels of
  detail) and {doc}`20_read_path_architecture`
- {doc}`23_decisions_partial_reading` (the gene sample and its size)
- {doc}`27_decisions_memory_model`
- {doc}`26_decisions_served_store_and_widgets`
- {doc}`01_codebase_map_and_entry_points`
- {doc}`../d_fields_coloring_legends/03_color_by_behavior` (what a user sees:
  the gray for 0, the fade, the legend note)
- {doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke`
  (what a user sees of density ink and its controls)
