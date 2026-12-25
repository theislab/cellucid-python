# Render modes: Points or Volumetric smoke

**Audience:** everyone
**Time:** 10 minutes

Cellucid starts in **Points**. Choose **Volumetric smoke cloud** only when a
density-shaped overview is more useful than individual-cell inspection. The
dropdown labels it `(beta)` and the sidebar tags it `Beta`: it is slower than
points, and a figure draws it in PNG and Hybrid SVG only.

## Choose the representation before tuning it

| Question | Choose **Points** | Choose **Volumetric smoke cloud** |
|---|---|---|
| Do individual cells, rare populations, exact selections, or counts matter? | Yes | No |
| Do you need kept views for a side-by-side comparison? | Yes | No; smoke is single-view only |
| Is the goal to read a dense manifold's broad occupied shape? | Possible | Often clearer |
| Is the result intended as quantitative density evidence? | Use cells and an explicit analysis | No; smoke appearance depends on rendering controls |

A useful biological example is a densely sampled developmental atlas. Smoke can
make the occupied shape of a broad differentiation manifold easier to see before
you return to Points to inspect progenitors and terminal populations. It does
**not** establish that intermediate cells exist, estimate a probability density,
or turn an embedding into a physical tissue volume.

## Open the relevant controls

Use **Visualization → Render mode**:

- `Points` is the default.
- `Volumetric smoke cloud (beta)` reveals **Smoke quality**, **Smoke shape**
  and **Smoke lighting** and hides the points-only shader, point size, depth,
  level-of-detail, connectivity, and vector-field controls. `Antialiasing` (in
  **Performance**) stays, in both modes, because both renderers draw into the
  same application-owned multisampled scene target rather than into a buffer of
  their own.

A pill reading `Beta` sits beside the `Render mode` label and is shown only
while smoke is the selected mode. It names the maturity of the selected option,
not of the control, so `Points` never wears it, and its hover text reads
`Volumetric smoke cloud is in beta: it is slower than points, and a figure draws it in PNG and Hybrid SVG only.`
Smoke is the only thing in Cellucid carrying a maturity tag; see
{doc}`../a_orientation/04_ui_glossary_terminology`.

The small `i` button beside **Smoke quality** explains the mode without
keeping extra prose open in the sidebar.

```{figure} ../../../_static/screenshots/web_app/render-mode-select.png
:alt: The Render mode select reading Points, ringed and with the pointer pressing it, above Shader quality, Point size and the Depth cues sliders (3D lighting, Atmospheric fog, Perspective size scaling).
:width: 496px

`Render mode`, under **Cells** in **Visualization**, is the switch that
decides which of the controls beneath it exist at all. **Shader quality**,
**Point size** and the **Depth cues** block under it are among those that
disappear in smoke mode.
```

## Points mode

Points renders one sprite per displayed cell and is the working mode for
coloring, filtering, highlighting, connectivity, vector fields, and multiview.
Its relevant controls are:

- `Point size`, then **Depth cues:** `3D lighting`,
  `Atmospheric fog`, and `Perspective size scaling`. `Point size` is a
  logarithmic slider, not a percentage, and a dataset opens at the size whose
  cells, together, cover the embedding's area once (unless its saved session
  or published view sets one) rather than at a fixed default — which is why the
  same slider position looks different on a 3,696-cell trajectory and on an atlas.
  While a view shows a tissue of spots whose width the file says, they are drawn
  at their true size ({doc}`10_tissue_sections`).
  Likewise, until you move `3D lighting` or `Atmospheric fog` yourself, each
  view has those of the dimension it shows: 0 in 1D or 2D, so its cells are
  flat dots of exactly the legend's colors, and 60 and 50 in 3D, where both
  are depth cues. They change with the view when you switch its dimension, and
  the sliders show the selected view's. Once you move a slider, your value
  holds in every view until you undo it, reset the display or open another
  dataset. A saved session or published view keeps
  what it was saved with.
  With `Perspective size scaling` a cell is a ball of one size in the
  embedding's space, so a cell near the camera is drawn larger, up to
  160 pixels across on any screen (or the GPU's own largest point, where that is smaller).
  However near the camera comes, every cell is drawn whole and opaque and can
  be picked, on screen and in a figure alike.
- **Shader quality** `Full (lighting + fog)`, `Sculpted (soft 3D light)`,
  `Light (circular, no lighting)`, `Ultra-light (square points)`, or
  `Density ink` — a **look** choice. `Density ink` is not a dot at all: it
  adds the cells up into a density, and has its own section below
  ([Density ink](#density-ink)). Of the four dot looks, in 3D views `Full`, `Light`
  and `Ultra-light` measured the
  same frame time at every point size tested and `Sculpted` 3–5% above `Full`,
  and in 2D views all four measured within a few percent of one another
  (Apple M1 Pro). In 1D and
  2D views the round qualities draw a smooth one-pixel edge, which
  antialiasing cannot give a point sprite. Note that `Ultra-light` draws
  squares rather than round dots, so it also changes far more pixels when
  antialiasing is off.

  `Sculpted` shades every cell as a soft-lit, glossy ball: a wrapped key
  light, a sky-and-ground ambient, a broad gloss in place of a hard white
  highlight (no glitter on dense clouds, and none at all on dots too small to
  show it), and darkening toward each ball's edge, so touching cells stay
  separate. The lighting is computed in linear light and normalized so that
  the **center of every ball is exactly its legend color**. Its points are
  opaque: fog fades their color toward the fog color instead of thinning
  them, and with antialiasing on in a 3D view their edges are smoothed per
  sample against the depth of what is behind, so a soft rim never shows the
  background through a nearer cell. Highlighted cells get the same 3D ring as
  `Full`, held still instead of pulsing, so a selection costs nothing while the
  view is idle. `Sculpted` is not the default; `Full` is.
- **Performance:** `Level of detail (LOD)` draws a coarser subset of the
  cells when you are zoomed out; `Frustum culling` skips cells the camera is not
  pointing at. Both are checkboxes; **both start off, and turn on by
  themselves** when a frame drawing every cell is measured slower than 33 ms
  (30 frames a second) on this device, once per opening, and stay on only if
  the frames drawn with them are then within those 33 ms, or at least twice as
  fast. Otherwise every cell is drawn again, and they are tried again once the
  view moves, unless the cells are not what makes frames slow here (the
  Performance tip says what was measured). A small dataset stays under it on ordinary
  hardware, and below 1,000 cells level of detail stays off whatever is
  measured (every level would be every cell), and culling is tried alone, only
  where some cells lie outside the view, so a small dataset shown whole is not
  measured at all. Turning either
  on or off yourself is a choice: it stands until you open a session or a
  published view, which brings its own, and it is saved with your work. What the
  page turned on by itself is saved as automatic, so a session or a link opened
  on another device is measured there. Ticking
  `Level of detail (LOD)` makes the `Force LOD level` slider directly beneath
  it usable; while the checkbox is clear the row stays where it is, grayed out
  (it does not appear and disappear, so nothing under it moves when the page
  turns level of detail on or off by itself). The slider sits at its lowest position,
  reading `Auto`, until you move it. `Auto` follows the camera at every dataset
  size, down to a floor of `min(2,000,000, cells ÷ 8)` points; an explicitly
  forced level is not held to that floor and can go coarser.
- `Antialiasing`, also under **Performance** — a live setting, like
  every other: a change reaches the next frame. Unlike the two checkboxes above
  it, it is not hidden in smoke mode, because it governs the whole scene target,
  which both renderers share. Until you click
  the checkbox yourself it follows the dataset, and the first line of its (i)
  says so — `Chosen automatically: 3,696 cells in 3D.` on the Pancreas sample, or
  `Chosen automatically from the size of the dataset.` before a dataset is
  open. Clicking it ends automatic selection.

Every measured number behind those four bullets — the point-size curve and its
reachable range, when shader quality is and is not a speed lever, the two-million-point
LOD budget, and the dataset size at which antialiasing switches itself off —
lives in one place:
{doc}`../n_benchmarking_performance/02_performance_considerations_what_gets_slow_and_why`.
For why a `.cellucid-session` neither records nor changes the antialiasing
setting, see
{doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`.

For large datasets, begin here and use
{doc}`../n_benchmarking_performance/03_large_dataset_best_practices`.

(which-cell-lies-on-top)=
### Which cell lies on top

Where dots lie over each other you see the one on top. In 3D that is the one
nearest to you. In 1D and 2D none is nearer, nor in 3D of cells at one place, so
chance decides: each cell has a place in one random order, the one that also says which cells a level of detail
draws first. Of cells at one place each is as likely to lie on top as another,
whatever its group, its value and its row in the file: two samples of equal
size that cover the same places each show at about half of them, also when one
is stored after the other.

The random order is fixed, so the same cells on the same map give the same
picture at every opening: with `Level of detail` on or off, after a filter was
set and removed, in every view beside the first, and in figures. A click names the cell you see.

Three things lie above that order, whatever it says:

- highlighted cells, over all others;
- the cells a field has a value for, over the gray ones without;
- small groups over larger ones, if you turn on {ref}`small-groups-on-top`.

In a crowded place most cells are still covered. `Density ink`, next, shows them all.

## Density ink

`Density ink` is the fifth choice of **Shader quality**, in **Visualization**
under **Cells** while `Render mode` is `Points`. It shows **where the cells are
many**. The other looks draw each cell as a dot over the dots drawn before it,
so in a crowded place you see only the dots drawn last: a pile of a thousand
cells can look like a pile of fifty, and where two groups overlap you see
whichever was drawn last. In `Density ink` no cell covers another. Each cell
adds a little ink where it lies and overlapping cells add up, so a place is
darker the more cells it holds, and its color is the mix of their colors.

Use it:

- to see how the cells are spread in a crowded embedding: a large dataset, or
  a 2D UMAP whose clusters overlap, where dots hide one another;
- to see where two groups meet: where the cells of two categories overlap, the
  ink takes a color between theirs, not the color of the group drawn last;
- to see a gene over a dense map: each place shows the color of its cells'
  mean value (see **Mix** below), not of the cell that happens to be on top.

Choose `Full` or `Light` instead to pick out single cells or a rare population
of a few cells (a lone cell is a pale touch of ink), and treat the picture as a
picture: how dark a place is depends on the view, as the paragraph after the
figures says. It is not a density estimate you can quote.

```{figure} ../../../_static/screenshots/web_app/window-density-ink.png
:alt: The whole window in Density ink: the Suo atlas in 2D, colored by cell type, drawn as ink that adds up where cells crowd, each type's ink its color, and the sidebar showing Shader quality at Density ink with the Ink strength slider at 1.00× below it.
:width: 1440px

A whole atlas in `Density ink`: the dark places are where most of its cells
lie, and where two cell types overlap the ink is between their colors.
```

```{figure} ../../../_static/screenshots/web_app/window-density-ink-dark.png
:alt: The same window in the dark theme: the cell types' ink glows where the cells crowd on the dark background, and the sidebar shows Shader quality at Density ink with Ink strength at 1.00×.
:width: 1440px

On a dark background the same ink is light: the crowds glow.
```

**How dark is dark.** The ink is relative to what the view shows. Cellucid
finds how dense the place around a typical cell of the view is (over small
blocks of the screen, 8 × 8 pixels each) and sets the ink so that this typical
place is 85% inked at the default strength. Denser places go darker toward
solid color; sparser places stay lighter. So the picture keeps the same weight
when you zoom in on one cluster, change the point size or open a larger
dataset: zoom in and the ink follows the cells you now see. Each view of a
side-by-side layout inks against its own typical density. The consequence: the
darkness of two places compares them within one view, not across views or
datasets.

### Its controls

Two controls appear under `Shader quality` while `Density ink` is chosen, and
go away with it:

| UI label | Initial value | Meaning |
|---|---|---|
| `Ink strength` | 50 / `1.00×` | How deep the ink is, from `0.25×` to `4.00×` on a logarithmic slider: the middle is `1.00×`, where the typical place is 85% inked, and the strength doubles every quarter of the track (`0.50×` at 25, `2.00×` at 75). Below `1.00×` the ink is paler and only the most crowded places are dark; above it every cell is darker and the crowds saturate. The readout is the strength. The (i) beside it explains the look. |
| `Mix` | `Values` | Shown only while the view is colored by a numeric field or a gene. `Values` colors a place with the color map at the **mean value** of its cells, so every color you see is on the legend. `Colors` mixes the cells' own colors instead, which can fall between the map's colors: the mean of viridis's purple and yellow is a gray-green no cell has. A categorical field always mixes the colors of its categories (the row is hidden then). |

Colors are mixed in linear light, as light mixes: where a red group and a green
group overlap the ink is yellow, not a muddy brown.

```{figure} ../../../_static/screenshots/web_app/window-density-ink-strength-low.png
:alt: Density ink on cell type with Ink strength at its lowest, 0.25×: the ink is pale and only the most crowded places are dark.
:width: 1440px

`Ink strength` at `0.25×`: only the crowds are left.
```

```{figure} ../../../_static/screenshots/web_app/window-density-ink-strength-high.png
:alt: Density ink on cell type with Ink strength at its highest, 4.00×: every cell is darker and the crowds saturate.
:width: 1440px

At `4.00×` the sparse cells show too, and the crowds no longer differ.
```

```{figure} ../../../_static/screenshots/web_app/window-density-ink-mix-values.png
:alt: Density ink on the gene CD14 (Gray for zero on, colors spanned over 1 to 26) with Mix at Values: where cells overlap their expression is averaged and the average colored, so every color is on the viridis map; the sidebar shows Ink strength and the Mix select at Values.
:width: 1440px

A gene with `Mix` at `Values`: every color is on the legend, the mean of the
cells there.
```

```{figure} ../../../_static/screenshots/web_app/window-density-ink-mix-colors.png
:alt: The same CD14 view with Mix at Colors: the cells' own colors are mixed where they overlap, so where purple and yellow cells crowd the ink is a gray-green no cell has; the sidebar shows the Mix select at Colors.
:width: 1440px

The same view with `Mix` at `Colors`: the gray-greens are mixtures, not values
on the legend.
```

### What each kind of cell adds

- **Cells colored by the field** make the top layer, in the mix described
  above.
- **With no field chosen** the cells are inked in a neutral gray of the
  background: dark on a light background, light on a dark one.
- **Cells with no value** (a missing value, or a gene's zeros when
  `Gray for zero` is on) make their own layer beneath the colored ink, in the
  same gray the other looks give them, so they do not gray the colors above.
- **Cells not read yet**, while a gene is read for a sample of the cells, make
  the bottom layer in the faded color. The cells that were read stand for all
  the cells, so the colors cover the whole map.
- **Filtered-out cells** add nothing.
- **In 3D** nothing hides behind anything: the ink shows how many cells lie
  along each line of sight. `Atmospheric fog` makes distant cells add less ink;
  `3D lighting` does not apply.
- **Highlighted cells** are drawn over the ink, with `Light`'s flat ring, held
  still. **Clicking** picks the cell the points would show under the pointer, as in
  every look.
- **Level of detail** draws fewer, larger points; each carries the ink of the
  cells it stands for, so the picture keeps its weight at every level.

### Saved, set by agents, exported

- A `.cellucid-session` saves the look, `Ink strength` (its slider position)
  and `Mix`, and restores them. Each change is a step of the history
  (`Shader: Density ink`).
- An agent sets them like any other setting, with `setting.set` on
  `hp-shader-quality` (value `ink`), `hp-ink-strength` (a slider position from
  0 to 100) and `hp-ink-mix` (`values` or `colors`), and reads them with
  `settings.list`, which gives the strength's readout (`2.00×`) beside its
  position. A picture of the view an agent asks for (`view.picture`) shows the
  ink.
- **Figure export** draws the ink as **PNG** or as **Hybrid** SVG, with the
  screen's own passes, so the figure shows what the view shows (on a `White`
  background, a figure at the view's size is the view's pixels exactly). A
  larger figure looks the same, since the ink follows the typical density.
  **Full vector** and **Optimized vector** SVG write each cell as a circle, and a density is not a set of
  circles: Export is blocked with `Density ink cannot be drawn as vector
  circles`, which names Hybrid, PNG or another shader quality as the way out
  ({doc}`../k_figure_export/06_edge_cases`).

### What it costs, and where it runs

`Density ink` adds every cell's ink into two high-precision (float32) images
the size of the canvas, which needs the same float blending as the smoke cloud
(`EXT_color_buffer_float` and `EXT_float_blend`). On a browser without it, as
Safari on iPhone and iPad and many Android browsers, choosing it shows a notice
titled **Renderer setting unavailable** that names the missing extension, and
`Shader quality` stays on the look you had.

While it is on it holds 24 bytes of GPU memory for each pixel of the canvas
(about 35 MB for a 1440 × 1000 canvas, 138 MB on a screen of device pixel ratio
2), all freed when you choose another look. It is the one shader quality with
a real cost in frame time: measured on one Apple M1 Pro with every one of 561,947 cells
drawn, a 2D frame took about 2 ms more (4 ms more on a screen of device pixel
ratio 2) and a 3D frame 0.4 to 2 ms more, well inside a 60-frames-a-second
frame. At 10,000,000 cells it stays inside that frame with `Level of detail
(LOD)` on; with every point drawn it took about 26 ms a frame against 14 ms
for `Full`. The numbers are in
{doc}`../p_developer_docs/28_decisions_rendering_layers`.

## What the smoke cloud shows

Smoke draws the **currently visible** cells as a lit, semi-transparent cloud,
colored by the active field: each region of the cloud takes the mean display
color of the cells there, so a categorical field tints each cluster in its
legend color and a numeric field blends its colormap. Density sets how
opaque a region is; the color says which cells produced it.

```{figure} ../../../_static/screenshots/web_app/window-smoke-cloud.png
:alt: The whole window in Volumetric smoke cloud mode: the Pancreas cells drawn as a soft cloud tinted with the colors of their clusters, and the sidebar showing Render mode set to Volumetric smoke cloud (beta) with its Beta tag above the Smoke quality, Smoke shape, Smoke lighting and Performance controls, Animation speed at Still.
:width: 1440px

The Pancreas sample colored by `clusters` and switched to smoke, with every
control at its initial value except `Animation speed`, which is at 0
(`Still`). The cloud keeps each cluster's legend color; where two clusters
overlap, their colors mix.
```

A 2D or 1D embedding, or a 3D one that happens to be flat, has no thickness
along its missing axes. Smoke spreads such a cloud into a soft slab (a soft
tube for 1D) of fixed thickness rather than drawing a sheet a ray would step
straight over, so a 2D embedding renders as a thin, evenly lit layer.

Centroid labels stand over the cloud where they stand over the points, and
follow the camera. Everything else drawn on or between cells is left out while
smoke is on: highlighted cells, connectivity edges, centroid points, the vector
field and the PAGA graph. A figure of the view holds the same, as PNG or Hybrid
SVG ({doc}`../k_figure_export/06_edge_cases`).

## Smoke controls: exact current inventory

Every smoke slider has a 0–100 control position. The value printed beside it is
the render value, and each slider maps its position through one fixed scale: no
slider rescales another, so a readout means the same thing at every grid and
noise resolution, and a recorded readout reproduces an appearance.

### Smoke quality

| UI label | Initial position/readout | Meaning |
|---|---|---|
| `Grid density` | 80 / `128³` | Resolution of the density volume: 32³, 48³, 64³, 96³, or 128³, in five equal bands of the slider. 128³ is the maximum on every device: its float splat atlas is 1536×1408, inside WebGL2's guaranteed 2048 `MAX_TEXTURE_SIZE`, and the published volume is 8 MiB. Changing it rebuilds the volume. Because rays take a fixed number of samples per voxel, a finer grid also means proportionally more samples per ray. |
| `Ray quality` | 75 / `High` | Samples per voxel along each ray, 0.5 to 2 on a logarithmic scale (1.41 at the initial position). Frame cost is about proportional to it; empty space costs the same at every setting. The readout names the band: `Fast` (below 33), `Balanced` (33–65), `High` (66–89), `Ultra` (90 and above). |
| `Render resolution` | 33 / `0.50×` | Fraction of the canvas the ray march runs at, 0.25× to 1.00× in steps of 0.05; the result is upsampled into the scene. Whatever the setting, one frame marches at most 2560×1440 rays, so a 4K or high-DPI canvas at 1.00x is rendered at that size and upsampled. Lowering it is usually the fastest recovery from a poor frame rate. |
| `Noise detail` | 80 / `128³` | Resolution of the two procedural noise volumes: 32³, 48³, 64³, 96³, or 128³, in five equal bands. At 128³ they take about 18 MiB of GPU memory together. Changing it regenerates the noise, not the density volume. |

### Smoke shape

| UI label | Initial position/readout | Meaning |
|---|---|---|
| `Cloud density` | 65 / `1.00` | Opacity, logarithmic from 0.05 to 5, so equal slider movements make equally noticeable changes, from thin haze to solid cloud. |
| `Fine detail` | 40 / `2.0` | Strength and frequency of the high-frequency noise, 0 to 5. |
| `Turbulence` | 10 / `10%` | Curl-noise warping, 0% to 100%; it changes appearance, not the data. |
| `Animation speed` | 40 / `1.00` | Procedural smoke motion, 0 to 2.5. At 0 the readout is `Still`: the smoke stops moving, and once the view has settled it is not redrawn at all, so the GPU stays idle until the camera or a setting changes. Use it when motion distracts from structure. |
| `Edge softness` | 15 / `0.3` | Noise erosion of thin regions, 0 to 2; 0 turns it off. |

### Smoke lighting

| UI label | Initial position/readout | Meaning |
|---|---|---|
| `Light absorption` | 50 / `1.0` | Shadow depth, 0 (no shadows) to 2. |
| `Light scattering` | 50 / `1.0` | Forward-scattering glow toward the light, 0 to 2. |
| `Direct lighting` | 50 / `1.00×` | Key-light intensity, 0× to 2×. |

Only `Grid density` rebuilds the volume and `Noise detail` regenerates the
noise; every other control applies on the next frame.

The noise is made over many frames, seconds at `128³` on a software renderer.
Until it is ready the cells stay drawn as points, and a line under
`Render mode` says how far it is (`Preparing the smoke… 40%`, then
`Drawing the smoke…` until the first frame of the cloud, when the line goes).
A figure asked for meanwhile waits for the cloud.

## What is rebuilt, and when

Smoke is lazy: no density volume is built during ordinary Points startup. The
first switch to smoke builds a GPU volume from the **currently visible** cells
and their current colors. The volume is a function of three things — which
cells are visible, where they are, and what color they are drawn in — so each
of these marks it dirty:

- a visibility change: filtering, outlier thresholds, view-scoped visibility;
- a color change: switching the active field, a colormap, a category color,
  or the log scale;
- a position change: switching dimension (3D, 2D, 1D), or a new dataset.

While smoke is active, a dirty volume is rebuilt once the newly published
counts and controls have had a paint opportunity; changes from the same
publication are coalesced. While Points is active, the volume only stays dirty
and the next switch to smoke rebuilds it. Only direct `Grid density` slider
movement uses the approximately 300 ms debounce, so dragging the slider does
not rebuild on every input event.

The build stays on the GPU. Cellucid scans the existing position, color, and
visibility arrays without making a full-size copy, streams visible cells
through one bounded staging batch (positions plus 8-bit colors, at most
262,144 cells), and splats each batch twice: density into a 32-bit float atlas
and color into a four-channel float atlas. It reduces the density maximum on
the GPU and normalizes both into one 8-bit RGBA volume — red is density, the
other three channels the mean color premultiplied by that density — and
publishes the native 3D texture as one ordered transaction. From that volume it
then derives a half-resolution lighting volume (the depth of cloud toward the
light, and the sky occlusion) and a small occupancy volume that lets each ray
leap over empty space. No pixel data or normalization crosses into JavaScript.
The previous volume remains published until the replacement commands,
validation, and notification publication succeed. If a replacement fails,
Cellucid keeps that volume, reports the exact failure, and returns the visible
mode controls to Points so stale smoke is never presented as current.

This has three practical consequences:

1. A smoke cloud after filtering describes only the visible subset.
2. If no cells are visible, Cellucid clears the smoke volume instead of showing
   stale density.
3. Returning to Points is the reliable way to verify which cells produced a
   surprising shape.

## Multiview and session behavior

Smoke and kept views are mutually exclusive:

- **Keep view** is disabled in smoke.
- While views are kept, the `Volumetric smoke cloud (beta)` choice is
  dimmed; its tooltip, and an agent asking for smoke, say why:
  `volumetric smoke draws one view; remove the kept views first (Clear, beside Layout)`.
- Smoke forces the live, single-view layout.

A `.cellucid-session` saves `Render mode` and the smoke slider/select values.
It stores slider positions, and because every scale is fixed, the same
positions restore the same readouts. The session does not contain the dataset
or a frozen GPU volume; loading it with the matching dataset rebuilds smoke from
that dataset's restored visible cells and colors. The built-in samples' saved
views carry the initial values in the tables above. A session saved in smoke and
opened on a device that cannot run smoke restores everything else and opens in
`Points`, with the message below. See
{doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`.

## Failure and recovery

### Smoke is not available on this device

Smoke builds its cloud by adding every cell into high-precision (float32)
buffers on the GPU, which needs float blending. Safari on iPhone and iPad, and
many Android browsers, do not offer it. Cellucid checks this before building
anything: choosing smoke there shows a notification titled **Volumetric smoke
unavailable** — “Volumetric smoke isn't available on this device: its graphics
driver can't blend high-precision color, which the smoke cloud needs to add up
the cells. Points rendering works as usual.” — and `Render mode` stays on
`Points`. Other missing capabilities get the same headline with their own
reason. Use a desktop browser for smoke.

### The cloud is blank

1. Return to `Points`.
2. Confirm that cells are visible: the **Filters** line `Showing X of Y cells` is not `Showing 0 of …`.
3. Relax categorical, continuous, and outlier filters.
4. Select `Volumetric smoke cloud (beta)` again.
5. Increase `Cloud density` only after visible cells are confirmed.

### Interaction is slow or the WebGL context is lost

A smoke frame costs about rays × samples per ray: rays are set by the window
and `Render resolution` (never more than 2560×1440 of them), and samples per
ray by `Ray quality` and, through the voxel size, `Grid density`. A frame that
runs past the GPU's watchdog — about two seconds on Windows and macOS — loses
the whole WebGL context. Memory is rarely the cause: the density grid is capped
at 128³, an 8 MiB volume (under 50 MiB of temporary atlases while it is built),
and the noise volumes at about 18 MiB.

Recover in this order:

1. Lower `Render resolution`.
2. Lower `Ray quality`.
3. Lower `Noise detail`.
4. Lower `Grid density` if entering smoke, or rebuilding it after a filter or
   recolor, is the slow part; it also cuts the samples every ray takes.
5. Return to `Points`; after a context loss, reload the page before retrying.

If nothing needs to move, set `Animation speed` to 0 (`Still`): a settled
still view draws no frames at all. Changing lighting first rarely addresses
the dominant cost. For platform and GPU checks, see
{doc}`../a_orientation/02_system_requirements`; for general interaction
failures, see {doc}`06_troubleshooting_core_interactions`.

## Related workflows

- {doc}`04_view_layout_live_snapshots_small_multiples` — points-only multiview
- {doc}`../i_vector_field_velocity/index` — points-only directional overlay
- {doc}`../e_filtering/01_filtering_mental_model` — the visible subset used to
  build smoke
- {doc}`../k_figure_export/index` — explicit, reproducible figure output
