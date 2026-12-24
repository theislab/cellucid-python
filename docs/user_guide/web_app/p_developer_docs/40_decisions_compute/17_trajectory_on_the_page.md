# Decision record: Compute, the trajectory on the page: the root, the controls, the diagnostics and the PAGA overlay

## At a glance

- **What it is.** The page's side of the trajectory: the option kinds a root, terminal states and a pseudotime are
  chosen with (`cell`, `categories`, `required`, `x-cell`), the pick of a cell on the plot and its marker, the root's
  controls, the Trajectory row's diagnostics (gene trends' heatmap of every gene), the PAGA graph drawn over the cells
  on screen and in figures, the agents' lean tools, and the overlays' settings as the person's.
- **Where it lives.** `app/analysis/options/option-schema.js`; `app/ui/modules/cell-pick.js`,
  `rendering/cell-pick-gesture.js`, `rendering/overlays/cell-marker/`; `app/analysis/ui/components/cell-control.js`,
  `categories-picker.js`; `rendering/overlays/paga/`, `app/ui/modules/paga-overlay-controls.js`,
  `app/ui/modules/velocity-overlay-controls.js`; `app/compute/methods/define-method.js` (`isToolOption`). Tests:
  browser `compute-cell-pick.spec`, `compute-option-kinds.spec`, `paga-overlay.spec`; `paga-overlay-contract`,
  `compute-tools-budget`.
- **What binds it.** `x-cell`, not `x-cells`: replayed elsewhere the root runs from its category's earliest cell
  (2026-11-24, the owner). The PAGA overlay's nodes stand at the groups' centroids and only an aligned PAGA is drawn
  (2026-11-24). A tool takes the options that say what they mean to an agent (2026-11-25). Gene trends' diagnostic
  draws every gene (2026-12-01, the owner). A failed overlay draw leaves its switch on and says "Not drawn" (2026-12-02).
- **Numbers now.** The PAGA overlay of 500 groups and 2,000 edges adds about 0.1 ms to a frame at Suo on the GPU; a
  name lookup takes 188 ms the first time and 5.6 ms after.
- **Related.** The trajectory's methods: {doc}`16_trajectory_methods`. Workflow 2, the walk of the Pancreas tutorial:
  {doc}`02_budgets_and_acceptance`. The PAGA overlay's rendering: {doc}`../28_decisions_rendering_layers`.

(compute-record-trajectory-page)=
## The trajectory on the page: the root, the controls, the diagnostics and the PAGA overlay

### What it does now

The page's side of the trajectory methods: the option kinds a root, terminal
states and a pseudotime are chosen with, the pick of a cell on the plot and
its marker, the controls of a Compute form, the Trajectory row's diagnostics
and the Computed list, and the PAGA graph drawn over the cells, on screen and
in figures.

#### The `cell` and `categories` option kinds, `required` and `x-cell`

- **Two option kinds** (`app/analysis/options/option-schema.js`):
  - `cell`: one cell, a root. Its value is `{field, category, cell}`: a
    categorical field as the page presents it, a category of it as the
    legend shows it, and the cell by its original position, or `cell: null`
    for the cell of that category the method finds (its earliest). Null while
    nothing is chosen. `normalize` writes it in one form of three keys, so an
    agent's `{field, category}` and a record that says `cell: null` compare
    equal (`sameOptionValue`) and price as one recipe. Every fact only the
    data knows (the field is categorical, the category exists, the cell is
    open, it is in that category, it is among the cells the run is computed
    on) is `context.cellRefusal(value, record)`'s to say.
  - `categories`: some categories of one categorical field,
    `{field, categories}`, or null for what the method finds by itself
    (Palantir's terminal states). The shape check is the one the `cells`
    kind's `{field, categories}` form uses (`isCategoriesOfField`). A rule
    between two options (a terminal state cannot hold the root's category) is
    the method's `check`, not the kind's.
  - `comparison`: two categories of one field compared, `{field, reference,
    test}`, each by what it is; null is none chosen yet. One of two is the
    reference by name and never by its place in a list: the list of
    `categories` is handed on in the field's order, whichever was checked
    first, so an order there says nothing.
  - In words: "Not chosen"; "Ductal (clusters), its earliest cell"; "A cell of
    Ductal (clusters)"; "Found automatically"; "Alpha, Beta (clusters)";
    "after against before (time)". The
    position is never said as a number a person reads.
- **`required`** (a generic flag of an entry): allowed on a kind whose null
  means "nothing chosen yet" (`REQUIRABLE_KINDS`: `cell`, `variable`), with a
  default of null. `validate`, `normalize` and `refuse` take `{draft}`: a
  draft (a form being filled, a session saving one) may hold the null; a
  record that runs may not, and is refused with "<label> is needed: <what the
  kind needs>". The default is strict, so the one dispatch path (`resolve.js`
  `requireOptions`, and the price through it) refuses a missing root with no
  change of its own; the form passes `{draft: true}`.
- **The action parameter** (`actions/definitions/analysis.js`
  `optionParamShape`): `cell` is an object of `field` (`OBS_FIELD_KEY`),
  `category` (`CATEGORY_LABEL`) and `cell` (an integer from 0 or null,
  `x-cell: true`, null by default (`ONE_CELL`), so a root named by its
  category alone, an agent's or a notebook's, reaches the plan in the form's
  one form `{field, category, cell: null}`); `categories` is `{field, categories: [CATEGORY_LABEL, …]}`;
  `comparison` is `{field, reference, test}`.
  The field is an `obs` array the step reads and a replay maps; each category
  is a label beside it, mapped by the sibling rule of `param-names.js`.
- **The annotation `x-cell`** (`actions/schema.js`): `true` on one integer
  from 0, or null, that is one cell by its original position; refused on
  anything else and beside `x-cells` or `x-values`. Agents read it in words
  (`mcp-tools.js`: "A cell by its original position in the dataset
  (0-based).").
- **Replay** (`history/replay.js`): a parameter annotated `x-cells` keeps its
  whole step to the dataset it was recorded on; `x-cell` does not. On another
  dataset `withoutCellsElsewhere(definition, params, {cellsNamed})` sets every `x-cell`
  value to null (at any depth, arrays and `oneOf` forms included), keeps an obs name
  beside it in a `oneOf` where an open cell of that dataset has that name (else sets it
  to null too), and returns the paths it cleared with how each named its cell; the step then applies from the earliest cell of its
  category, whose field and category the replay maps as any other name. The
  report's entry carries a note (`ReplayEntry.note`, null otherwise), shown
  beside "Applied". On the dataset it was recorded on, the cell is kept. The
  clear runs after the parameters are brought to this catalog's version.
- **Python and R** convert a nested `x-cell` by their own conventions,
  through the one-cell form of the conversion they have for `x-cells`: Python
  a 0-based row or an obs name, R a 1-based position or a cell name; both send
  the 0-based original position and refuse what a list of cells refuses.

#### The pick of a cell on the plot, and the root marker

A form that takes one cell asks the page for a **pick**:
`app/ui/modules/cell-pick.js` `requestCellPick({viewer, state, label,
accept, onPicked, onEnded, announce})`. The viewer arms it
(`rendering/viewer.js` `armCellPick`, its state in
`rendering/cell-pick-gesture.js`); the next click on a cell in any view
offers that cell; the form says whether it takes it; the pick ends.

- **The press is the viewer's, the meaning the page's.** While a pick is
  armed a press on the plot is a camera press: the mouse and touch paths hand
  it to no selection tool, and select mode, the lasso, proximity and k-NN keep
  their state. `isSelectionGestureActive()` stays false.
- **A click picks, a drag does not.** A press released within its slop (4
  CSS px for a mouse, 8 for a finger or a pen) is a click; the slop is the
  farthest the pointer went during the press, so out and back is a drag. The
  cell under the release is found by the viewer's exact pick
  (`pickCellRecordAtScreen`) against the camera as it is at the release,
  before the release hands the camera any inertia. No cell there is a miss:
  the pick stays armed. A drag turns or pans the view as always.
- **Touch and pen**: one pointer down and up within the slop picks at the up
  point; a second pointer makes a pinch, and nothing is picked from it.
  **Free-fly**: an armed press neither asks for the pointer lock nor charges a
  shot; under a pointer lock already held, the click picks at the crosshair.
  **Multiview**: a click in any pane picks from that pane's own layout; the
  cell is the same cell in every view.
- **The canvas shows it** (the class `picking-cell` and a crosshair cursor).
- **The page's side** names the cell by its original position
  (`state.cellIdentity.originalAt`) and asks the form's `accept(original)`:
  null takes the cell; a sentence refuses it, is said in the form's live
  region, and the pick stays armed. **Escape** cancels, claimed only when no
  dialog, menu or text field claims it (`utils/key-ownership.js`
  `isPageKey`), and stopped, so select mode's own Escape does not also fire.
- **It ends by itself** when another pick is armed (`replaced`), the
  dataset's cells are replaced (`dataset`), the person switches select mode or
  a selection tool (`tool`, only on a real change), or the viewer is disposed
  (`disposed`). Every end is heard once (`onEnded`). It records nothing and
  moves no camera: the form holds the cell as a draft until it is run.

The **root marker** (`rendering/overlays/cell-marker/cell-marker-overlay.js`):
`viewer.setCellMarker(key, cell | null)` marks one open cell for each owner
(a form, a result's details), and every distinct cell marked is drawn as a
ring 14 CSS px across, 2 px wide, with a 1 px halo, and a dot at its centre,
in every view whose layout places the cell. `cell-pick.js` `markCell` takes
the original position and marks the cell when it is open. The marker is
drawn over the other overlays (its layer, `cell-marker`), with no depth test and no fog,
and never animates; inks black or white, whichever contrasts more with the
background (`highlightRingColorFor`), in a halo of the other; marks a cell
that is filtered out or not drawn at the level of detail, not one the view's
embedding does not place; is chrome (never recorded, never in a session,
never drawn by figure export); and follows the cells (another dataset drops
every mark; through a lost context the marks are kept).

The disc it is drawn with is the **disc program**
(`rendering/overlays/shared/disc-program.js`): instanced screen-space discs,
each a fill inside a stroke inside a halo, sized in CSS pixels, one 36-byte
record a disc. PAGA's nodes draw with it too (a hollow node: a fill of no
colour). Each band is antialiased over one device pixel, so a pixel wholly
inside a band is exactly that band's colour. A batch is uploaded when its
discs change, never per frame.

#### The root and terminal-state controls

A Compute form draws an option of kind `cell`, `categories` and `pseudotime`
as controls of its own (`render-options-form.js`), each generic over its
kind: nothing is keyed to a method or to the word "root"; the words are the
option's label.

- **One cell of a category** (`analysis/ui/components/cell-control.js`):
  three lines at the narrowest sidebar. A field select and a category select
  side by side; under them **Pick on the plot**, **By name**, a state word
  and **Clear**. While nothing is chosen the field select shows the field the
  view in focus is colored by and commits nothing; the category select
  starts at a disabled "Choose…". Choosing a category commits
  `{field, category, cell: null}`. A pick takes the cell clicked with its
  category in the field shown; **By name** finds a cell by its obs name in the
  reader's worker (several cells of one name take the first by original
  position, and the (i) says how many share it). The file's own root
  (`uns['iroot']`, the reader's `storedRoot`) is the category select's last
  choice, under "This file". The state word is one of a known length
  (Earliest cell, Picked cell, Named cell, File's root, "Click a cell · Esc");
  its sentence is the (i)'s "Now" row. Another category clears the cell;
  another field keeps the cell and takes its category there. Clear goes back
  to the earliest cell. Each choice is said in the control's own polite live
  region, so the row's status line keeps saying the price.
- **Some categories of a field** (`categories-picker.js`): a field select
  and the field's categories in the group picker. The `cells` kind's
  "Categories of…" uses it too (moved, not copied). Terminal states open on
  the root's field with nothing checked; unchecking the last one hands back
  null (found automatically).
- **Two categories compared** (`comparison-control.js`): the field select,
  then **Reference** and **Test**, two selects of its categories side by side.
  A field chosen takes the category its legend lists first as the reference
  and, of two, the other as the test; of more, the test is the person's to
  name. Choosing for one side what the other holds exchanges them, so a field
  of two categories is turned in one choice.
- **A pseudotime** is one select like a labeling: Automatic first, in the
  words of what it reads now, then the numeric fields, stored and computed
  (`candidates.js` `pseudotimeCandidates`). Automatic
  (`automaticPseudotimeKey`) is the newest computation's field named like a
  pseudotime, else the file's best named one. A pseudotime is never made
  first: where none is found and none is named, the line says "Needs a
  pseudotime" before any price, and Run is off.
- **A select of the data's choices lists a computed column under a heading**
  (`render-options-form.js` `choiceChildren`: a choice's `group`, drawn as an
  `<optgroup>`), "Computed", after the file's own, and the option is the
  column's name alone. The words "(computed)" after a name made
  `palantir_pseudotime (computed)` wider than the Pseudotime select at the
  sidebar's narrowest (280 px); any computed key a few letters longer did the
  same. Gene trends' Pseudotime and every gene-column choice (QC metrics'
  genes, PCA's mask) take it.
- **The row** (`app/compute/ui/family-row.js`) gives these controls their
  context: the categorical fields, their categories through the counted
  groups the `cells` kind uses, a cell's category from the field's codes, the
  obs name of one cell, the cells of a name (`adapter.cellsNamed`, a scan of
  the kept obs index, `findObsNames`), and the pick with the page's viewer.
  Before any price, a required option left unchosen makes the line "Needs a
  root", and Run is off with the option's own refusal ("Root is needed: a
  category (its earliest cell) or one cell of it."). While the row is in
  sight, the cell its form holds is marked under the owner
  `root-form:<family>`.
- **What needs a view to place the cells follows the view taking its first
  embedding.** The PAGA switch (`paga-overlay-controls.js`) is synced on
  `view:representation-changed` as well as on the presented layout's change;
  the root's "Pick on the plot" (`family-row.js`, `cell-control.js`) is
  checked again on the live view's representation change. A view taking its
  first embedding (a file with none: a computed one shown, or turned on in
  Data mapping) changes no pane and nothing computed, so both stayed off with
  "No view shows an embedding yet". Every other control of that rule (the
  edges, the camera, view and figure controls, Select mode, the vector field)
  is told on that event already.
- **Steps only** (`session/share-scope.js` `withoutCells`): one cell named by
  its position (`x-cell`) is left out (null) beside its category, which stays,
  so the shared step runs on the category's earliest cell. The same pass reads
  a parameter of several forms (`oneOf`) as the form its value is, so the
  cells of `cells.visibility.set` are left out too.
- **A `cells` option's categories** are a form of `CATEGORY_LABEL`, so a
  replay on another dataset maps each category beside its field.

#### The Trajectory row: diagnostics and the Computed list

- **Diagnostics** (`app/compute/diagnostics.js`, one builder a diagnostic):
  - `eigenvalues` (the diffusion map, a bar plot): one bar a component, named
    DC0, DC1, … as scanpy's plots count them; the largest gap marked on the
    last component before it; where the graph has several connected parts, a
    note says which components are their stationary ones. Table `component,
    eigenvalue, gap_after`.
  - `by-group` (DPT, Palantir, and the density grouped; a box plot): the
    values of each category of the field of the one labeling or root input
    the diagnostic reads, a root's category first and outlined where there is
    a root, the others by their median, the cells in no category last. Several value columns (a
    pseudotime and its entropy) are one pick above the plot; the table is
    always the first one's: `group, cells, mean, median, q25, q75, without_value`,
    then `<key>_mean` of each other. Quartiles are numpy's linear rule over
    two order statistics each, selected on an analysis worker.
  - `connectivity` (PAGA, a heatmap of a given matrix): groups × groups, the
    diagonal blank, the tree's edges dotted, the groups in a depth-first walk
    of the tree from the largest group. Table `group_a, group_b,
    connectivity, tree`, every pair joined at all, by falling connectivity.
  - `fates` (Palantir's): the mean fate probability of each group of the
    root's field, the groups by mean pseudotime. Table `group, cells,
    fate_<state>…`. A frame of no column draws "No fate was found."
  - `trends` (gene trends'): the lineage chosen above the plot (one instance
    of each family over the recipe's list), every gene with a trend, each
    scaled to its own range, the strongest first or (**Order**) by the
    pseudotime of its peak, in a heatmap that scrolls its genes (the section
    after this one); the table every gene of the lineage by strength. A
    diagnostic reads a family over a list by its role (`instances(family)`).
- **Plot types** (`gene-heatmap.js`, `boxplot.js`), each extension off by
  default (the plain figures of both are fixed in
  `tests/fixtures/plot-figures.json`): `valueLabel` and `emptyText` on a
  heatmap's page; `marks: [{row, column}]`, `scale: 'row-range'` and
  `scrollRows` (the section after this one); a box plot's `emphasis`. None
  joins `defaultOptions`, so no saved analysis changes.
- **Show-actions** (`landing.js`): a diffusion map's "Show" (the view in
  focus showing columns 1 and 2, or 1 to 3 in 3-D, with `mapping.set`
  enabling them first when the mapping has not); a graph of groups' "Show"
  (`setting.set` of the overlay's result, then of its switch). A show-action
  carries `before`, the actions it needs first, each its own step; when a Show
  records two steps or more, they become one group of the history named by
  the show ("Show X_diffmap", a free name: `dispatchShowAction`, used by the
  Computed list's buttons and the run's notification), so the History panel
  lists one Show as one run of steps, and one Undo takes it back
  (`Group.asOne`, [why](../33_decisions_actions_domains_and_history.md#history-one-press-one-undo)).
- **The Computed list**: a result with a root (`uns['iroot']`) marks that
  cell while its details are open (`markCell`, owner `computed-details`), the
  details opened last winning. The root marker follows the store's record of
  the element (`about.value`), so a result not made in this browser marks its
  root as well.
- **The labeling select** says "Automatic: computes one" where its input
  makes one (PAGA's groups on a file with no categorical field).
- **Two titles**: Leiden's method is "Leiden" and `palantir-diffmap`'s
  "Palantir map", so every status and queue line they make fits the
  narrowest sidebar (`compute-status-line.spec.mjs` measures each).

#### Gene trends' diagnostic: every gene, scrolled, at the plot's resolution

- **What it draws.** The `trends` diagnostic draws every gene the lineage has
  a trend for (a finite strength), the strongest first, or by the pseudotime
  of its peak (a gene with none last, ties by strength) when **Order** says
  "By peak". Each gene is scaled to its own range. The table is every gene by
  strength, whatever the order; the agent's `compute.result` answers it as
  one table a lineage (`page`), `top` rows of `of`.
- **No copy.** The heatmap is handed the trends frame as it was read (genes ×
  bins, a gene a row) with the order of its rows (`matrix.order`, an
  `Int32Array`); nothing is transposed or copied. Before, 50 genes were
  copied into a bins × genes matrix.
- **The plot type, extended.** `gene-heatmap.js` gains `scrollRows: true`:
  the matrix's rows run down the plot in `matrix.order`, a window of them at
  a time (`app/analysis/plots/row-window.js`). The other heatmaps (markers,
  PAGA's connectivity, fates by group) draw as before; their plain figures
  are fixed in `tests/fixtures/plot-figures.json`. No other plot gained a
  mode, and no second heatmap was written.
- **The window and the level of detail.** The window opens on the first
  rows, each 14 px tall (`READABLE_ROW_PX`) so its name stands beside it.
  Where the window holds more rows than the plot has pixel rows, a band is
  the mean of a run of rows (the finite values; a band of none is missing),
  one band a pixel row at most; band edges are multiples of the band's
  length, so a band holds the same genes while it scrolls. Columns are
  grouped the same way when there are more bins than pixel columns. Rows are
  named where a row has 11 px or more, else the axis carries ranks at round
  numbers.
- **Levels.** A band of 16 rows or more (`LEVEL_BLOCK_ROWS`) is summed from
  block sums (16 rows a block, a float32 sum and a uint8 count a block and
  column), built once a matrix in slices of the page's thread
  (`finishStepsInSlices`, the analyses' steps) the first time a draw needs
  them. A draw then reads at most a sixteenth of the rows; without them (let
  go under memory pressure) a draw sums the rows themselves, the same means
  to float32 rounding. The levels take 5/16 of a byte a value of the matrix
  (0.94 MB at 30,000 genes × 100 bins), counted in the analysis pages' share
  (`registerResidentHolder`) and trimmed, least recently used first, like any
  cache; a matrix's levels are held by a weak reference to it, so they go
  with it.
- **Gestures.** The wheel scrolls (a wheel the window cannot follow, at the
  first or last gene, is the page's); Ctrl with the wheel (a trackpad's
  pinch) zooms about the pointer; the arrow keys move a band, Page Up and
  Page Down a window less a band, Home and End to the ends, plus and minus
  zoom about the middle; Plotly's drag over rows and its zoom buttons zoom to
  the rows they show, its double click and reset go back to the first rows.
  The figure takes the focus (tab), with an `aria-label` that says the
  window and the keys. Draws are one at a time and one a frame, the newest
  window wins; the window is page chrome, held by the drawn figure, never
  recorded.
- **What each view says.** A line above the plot ("Genes 1–15 of 5,103", and
  "· 32 a row" zoomed out), the row axis's title (the order: "by strength",
  "by peak") and a bar right of the plot (the window's place in the whole).
  These are the figure's own layout, and the window is of the view a file is
  shown in (`plots/plot-view.js`), so the PNG and SVG say and show the same; the color bar is placed from the
  figure's foot (`yref: 'container'`) so it keeps its place at any size. The
  CSV is the table: every gene.
- **The class.** The other diagnostics and previews of the wave draw every
  value they hold: `by-group` (a box a group), `fates` and `connectivity`
  (every group, every fate), `eigenvalues` (every component), the Computed
  list's tables (filled 250 rows a task, every row), its lists of numbers.
  `compute.result`'s `top` is the agent's own page size, with `of` the count.
  The heatmaps' sparse tick labels thin names, never cells.
- **What a draw costs, and its bound.** A draw is the band grid (a few ms)
  and Plotly's heatmap. Plotly draws a heatmap whose cell edges are evenly
  spaced as one image of a pixel a cell (its fast path) and any other cell
  by cell, several times slower. So the band and column edges are evenly
  spaced: the last band may reach past the last gene (it holds the genes
  there are; the axis ends at the last). Plotly's work still grows with the
  cells, so a draw holds at most 150,000 cells (`DRAWN_CELLS`): where a band
  a pixel row would hold more (many bins on a large plot), the bands are
  longer. This is a level of detail, not a limit: nothing leaves the plot,
  every gene is in a band and reached by zooming.

**Measured** (Chromium, alone, a measuring spec outside the suite). A
synthetic lineage (a bump a gene at its own peak, a tenth with a missing
tail), random strength order, drawn by the plot type into a box of the preview's size (520 × 320) and of the expanded view's
(1100 × 700). Gestures: 30 wheel moves at the opening zoom, the minus key
until every gene is in view (the levels built on the first draw that needs
them), 30 wheel moves at an eighth of the genes, 30 pinches in and out with
every gene in view, four plus keys. Long tasks by `PerformanceObserver` (50
ms or more); a gesture's time is from its event to its draw, one frame's
wait included. Load 6.8–7.6 through the runs.

| Genes × bins | Box | Long tasks | Longest frame | Gesture median (max), wheel / every gene in view | Cells of a draw of every gene |
| --- | --- | --- | --- | --- | --- |
| 5,103 × 100 | 520 × 320 | none | 17 ms | 17 (18) / 17 (18) ms | 16,000 |
| 5,103 × 100 | 1100 × 700 | none | 33 ms | 24 (28) / 19 (37) ms | 56,700 |
| 30,000 × 100 | 520 × 320 | none | 17 ms | 17 (18) / 17 (28) ms | 20,900 |
| 30,000 × 100 | 1100 × 700 | none | 50 ms | 29 (38) / 20 (34) ms | 46,900 |
| 30,000 × 500 | 1100 × 700 | none | 50 ms | 32 (41) / 29 (43) ms | 134,000 |

The first zoom-out that needs the levels waits for them (built in slices, no
task over a slice): at 30,000 × 500 its gesture took 112 ms, in no long task.
Before the even edges and the cell bound (the same driver): at 30,000 × 500
on the large box a draw of 312,500 cells took 56 ms of Plotly and every
gesture was a 52–75 ms task; with uneven edges and 134,000 cells, 104 ms
(cell by cell). With even edges and no bound, 234,500 cells, 42 ms of Plotly
and 51–75 ms tasks: the bound is what keeps it under a frame. At 100 bins no
run had a long task in any variant.

**Tried and dropped.**

- A native scroll box around the plot with a spacer of every row's height:
  the plot is the slot's candidate (`PlotlyRenderSlot`), which exports,
  resizes and purges the Plotly graph div itself, so a wrapper would have
  needed a second path through each; and Plotly cannot draw 30,000 rows at
  once.
- Sampling a gene a band in the overview: it hides genes by count. A band is
  the mean of all of its genes.
- One prefix sum of every row: exact per band in two reads, but twice the
  matrix's bytes in float64.
- Per-cell hover texts thought to slow Plotly: a probe drew 300,000 cells
  with and without them in the same time.
- Bands of exactly the pixel rows (an uneven last band): Plotly draws them
  cell by cell (above).

#### The PAGA overlay: the plan and its drawing

The PAGA graph is drawn over the cells of each view from a **plan**, the one
geometry the screen and a figure share
(`rendering/overlays/paga/paga-plan.js` `planPagaGraph`). The page makes a
plan for each view that shows the graph and hands the viewer the plans by
view id (`viewer.setPagaOverlay(Map<viewId, plan> | null)`); the overlay
(`paga-overlay.js`, `id: 'paga'`) draws them.

- **A plan** is made of a graph of groups as the reader decodes it, the
  categories of its groups field (only an aligned record is planned), the
  groups' centroids in the view's embedding (the centroid labels' function),
  the record's sizes or none, each group's legend colour, each group's
  visible cells in the view, the style, the layout key and the view's
  dimension.
- **Nodes**: one per category with a centroid, at the centroid. A category
  with none there has no node, and is counted (`dropped.groups`). Radius
  `nodeSize × (4 + 14 × √(cells / most cells))` CSS px, as `sc.pl.paga` scales
  nodes by group size; fill the legend colour, opaque; outline 1.25 px in the
  ink. A group none of whose cells the view shows is **hollow**: a ring of its
  colour (2.5 px) with ink on both sides and nothing inside, its edges at half
  their opacity.
- **Edges**: of the kind chosen (the connectivities, their spanning tree, or
  a stored scVelo PAGA's transitions as arrows, from `j` to `i` for entry
  `[i, j]`). Kept when the weight is at least the threshold, **float32
  weights compared in float32** (`Math.fround(threshold)`), as numpy compares
  scanpy's float32 weights with a Python float: a stored 0.01 stays at the
  threshold 0.01. Width `edgeWidth × max(0.75, 6 × w)` CSS px, opacity
  `opacity × (0.35 + 0.65 × w)`, `w` held to [0, 1]. Each edge runs from rim
  to rim; an arrow's head ends at its target's rim.
- **The ink**: `pagaInk(background)`: `#30353c` on a light surface, `#d7dbe0`
  on a dark one, by the highlight ring's contrast rule.
- **The defaults** (`PAGA_DEFAULT_STYLE`): every connectivity edge, threshold
  0.01 (`sc.pl.paga`'s), node size and edge width 1, opacity 85 %. Opacity
  applies to the edges; nodes are opaque.
- **3-D order**: the nodes back to front by the depth of their centre after
  the projection (`orderPagaNodes`, a stable merge sort in room made once).
- **Drawing**: per view, the edges' records (48 bytes an edge) and the
  nodes' discs (36 bytes a node), uploaded when the plan or the ink changes,
  and in 3-D the nodes again when the camera moved; a frame makes no array.
  Edges are one instanced draw of nine vertices an edge (the line's two
  triangles and the head's one), then the nodes in one instanced draw; no
  depth test, no fog.
- **The shared line quad**: the screen-space quad of a line is one GLSL chunk
  (`shaders/edge-grid-shaders.js` `LINE_QUAD_GLSL`), included by the
  connectivity edges' program and PAGA's; the connectivity program's
  expressions are unchanged, in the same order.
- **When a view draws**: only while it shows the plan's layout in the plan's
  dimension; each view draws its own plan. Another dataset drops the plans; a
  kept view that goes takes its plan; a lost context makes the overlay again
  from the plans kept; a new background re-inks it. A draw that fails turns
  the overlay off, restores the overlays' GL state and is reported to the
  page's handler (`setPagaOverlayFailureHandler`).
- **Its place**: priority 500, after the vector field (30), before the cell
  marker (1000). The overlays are drawn after the points and before the
  selection highlights, the connectivity edges and the centroid points; the
  graph's names are the centroid labels of the groups field.
- **One batch helper**: the disc program and PAGA's edge program are their
  shaders and their record over `overlays/shared/instanced-batches.js`
  (`createInstancedProgram`, `createInstanceRecords`).

#### The PAGA overlay: its controls and its sources

The block **Visualization › PAGA graph** (after Vector field;
`index.html` `#paga-overlay-controls`) is the page's side of the overlay. Its
controller (`app/ui/modules/paga-overlay-controls.js`,
`initializePagaOverlayControls`) is made once with the page by the dataset
publication and told each publication's stored graphs of groups.

- **Sources**: every graph of groups the dataset has, each by its `uns`
  element: the file's own, listed once when the dataset is **staged**
  (`publication.js` `storedAbstractions`, metadata only), so the result select
  holds them the moment the dataset is shown and a session restored onto it
  finds its choice there; and each computed PAGA the `computed` value mounts
  now, listed after every mount, synchronously, each read with its own
  result's sizes key. The block is hidden while there is none: on a file with a
  neighbor graph and no PAGA, and after Undo of the only one computed, when the
  switch is off and nothing is drawn on screen or in a figure; Redo offers and
  draws it again (`paga-overlay.spec`). The result
  select shows only with two or more. Its first choice is **Automatic** (the
  first source); a choice whose result left takes Automatic.
- **Only an aligned PAGA is drawn**: a record whose groups are no longer the
  categories it ran on draws nothing, the line says "Not drawn: see (i)" and
  the (i) says why in `pagaAligned`'s words. A PAGA by a field of the person's
  own is drawn by that field as it is now ({doc}`10_actions_and_computed_domain`,
  `own-groups.js`), and one by numbered clusters while the column shows those
  (`clusters-read.js`); else the line names the field: "Not drawn: Lineage changed".
  A record with no tree (or no
  transitions) for the Edges chosen says so; the options a record lacks are
  disabled.
- **Nodes at centroids**: computed by the one function the centroid labels
  use, over the resident positions of the embedding each view shows, sliced
  at 8 ms; on a scope, over a copy of the codes with every cell outside the
  scope given the missing code. A centroid's category is the group's index, so
  a rename of a category needs no pass.
- **Colours and hollow nodes**: a node is its group's legend colour; a group
  a view hides every one of its cells is hollow, counted from that view's own
  visibility bytes (`viewer.getViewTransparency(viewId)`), so each view of a
  grid says its own. The count is the category counts' tally
  (`state/managers/field/summary.js` `tallyByCodeInSlices`), sliced at 8 ms.
- **Page-wide settings**: one set for every view:
  `paga-overlay-enabled`, `-result`, `-edges` (Above threshold, Tree,
  Transitions), `-threshold` (0 to 1 by 0.01, 0.01), `-node-size` and
  `-edge-width` (×0.25 to ×4 by 0.05), `-opacity` (10 to 100 %, 85 %). Each
  is a setting with no code of its own: recorded by observation, set by
  `setting.set`, saved in the session; the settings domain restores the block
  after the embeddings and the computed results, the select before the
  switch.
- **When it draws**: a plan is made again (coalesced to a frame) when a
  setting, the source, the computed results, a view's embedding, the views,
  the groups field's categories or colours, or the visibility change. A
  slider moved makes no read and no pass over the cells: the record is kept
  until the dataset or its results change, and the centroids and each view's
  counts while the arrays they are made from stay; the counts are made again
  only when the page says the visibility changed. The newest draw owns the
  outcome; a draw superseded stops waiting at once and leaves a pass under
  way to the draw after it.
- **The status line** (one line, its detail behind its (i)): "12 groups · 14
  of 41 edges", "Reading paga…", "Computing centroids…", "Not drawn: see
  (i)", "No view shows an embedding".
- **Failures**: a source that cannot be read, and a draw the viewer could not
  make, draw nothing and say why on the line ("Not drawn: see (i)"), its (i)
  and one notice; the switch stays as it is set, and only a change of a
  control of the graph or of the computed results tries again
  (The overlays' settings are the person's, below).
- **Show when done**: the controller is the landing's overlay port
  (`createLanding({overlay})`): `show({key, modality}, {signal})` sets the
  result select and the switch as a restore sets them (no step of its own),
  so the settings change is in the computation's step, and resolves once the
  graph is drawn or said not to be.

#### The PAGA overlay: what it keeps

**What it does.** Everything the controls make from the cells lives in one
object, `createPagaPlacements` (`app/ui/modules/paga-overlay-controls.js`):

| What | Kept by | Made again when |
| --- | --- | --- |
| The groups' codes over a scope (a copy, one code a cell) | the field's codes array, weakly, for the scope's rows drawn now | the rows or the codes change; let go whenever nothing is drawn |
| Each group's centroid in an embedding | the positions array, then the codes array, both weakly | either array changes |
| Each group's cells a view shows | the view's visibility array, then the codes array, both weakly | either changes, or the page says the visibility changed (`visibility:changed`) |

The scope's open rows are kept by the open cells' identity, weakly, for the
scope drawn now, and let go whenever nothing is drawn. The PAGA records read
are kept by source until the dataset or its results change (a few numbers a
group and an edge).

**Why weak keys, and not a resident holder.** The arrays these are made from
already belong to an owner the memory model counts: an embedding's positions
to the dimension manager (`positions` share, `trimUnshown`), a field's codes
to the state (`inactiveFields`), a view's visibility to the viewer. What the
overlay makes from them is a few numbers a group. Keyed weakly by the arrays,
the overlay holds none of them, so what the memory model releases is freed,
and what was made from it goes with it; registering the overlay as a second
holder would count the same bytes twice. The one array a cell the overlay
makes, a scope's codes, lives only while it is drawn.

**Why an event for the counts.** The viewer writes a view's visibility in
place (`updateTransparency`, a kept view's `updateSnapshotAttributes`), so
the array alone does not say its bytes changed. Every write of the state's
transparency is followed by `visibility:changed`, the event the controls
already replanned on; it also marks every view's counts stale, and stops a
count under way, whose cells are gone. A count is made at most once for each
change, for each view shown.

**What was measured.** Before, every slider move counted each view's visible
cells in one task: in Node (a probe of the controls' counts), 3 views of 69 groups, Uint16 codes, a slider move took
8.2 ms at 1M cells, 37.0 ms at 5M and 73.3 ms at 10M, in one task. After, a
slider move counts nothing (0.002 to 0.005 ms at every size), and a
visibility change counts each view once, in slices: 2.9 ms in all at 1M,
14.3 ms at 5M and 28.4 ms at 10M, its longest task 1.0, 4.8 and 8.9 ms. The
tally is the category counts' slot table, faster than the loop it replaces
(about 9.5 ms a view at 10M against 24). A view's count begins on a task of
its own: without that, the counts of views that each fit one slice ran in
one task (14.5 ms for three at 5M), and more views would have made it
longer. At Suo (561,947 cells) in Chromium, three views drawing the graph of
`cell_type` (69 groups), four sliders dragged one input a frame (164
frames): before, the longest frame 16.8 and 33.4 ms in two runs (median
16.7, no task of 50 ms or more); after, 16.8 ms (median 16.7, none of 50
ms); ten visibility changes, the longest frame 16.7 ms. At Suo the count was
already inside a frame (about 1.3 ms a view); the change bounds a larger
file. Machine load 6.6 to 8.2 through the runs.

**Considered and not taken.** A per-view generation from the viewer (its
data generation moves on every colour and transparency write) would key the
counts without the event, but needs a new viewer interface for a signal the
page already gives. Counting only the scope's rows (no scoped copy) would
save the copy for a scope much smaller than the dataset, but makes a second
tally beside the category counts' one; the copy is made once while drawn.

#### The PAGA overlay: figures and pictures

A figure (PNG, SVG, the panel's preview, `view.picture` and a report's step
pictures) draws the PAGA graph a view shows, as vector shapes, from **the
plan the screen draws**: it never makes a plan of its own.

- **Where the plan comes from**: the controls keep the plans they last
  handed the viewer, with what names them; `planFor(viewId)` answers a
  view's once the draw under way or asked for has ended, so a figure exported
  right after `setting.set` draws what the screen is about to draw. The
  engine asks for each exported view's (`readFigurePagaGraphs`) and keeps it
  only while the view still shows the plan's layout and dimension.
- **What the figure decides** (`components/paga-figure.js`
  `planPagaFigure`): placement (a node's centre through the figure's camera,
  placed on the plot as every layer is; `projectOntoSource` the one unbounded
  projection, which the vector field's arrows use too); size (the plan's CSS
  pixels times the plot units a CSS pixel of the pane covers; a line never
  thinner than one pixel of the pane, and in the preview never thinner than a
  CSS pixel of the screen, `leastLine`); opacity (the byte the screen draws an
  edge's alpha in); ink (`pagaInk` of the figure's paper).
- **Shapes**: edges first, rim to rim, then the nodes back to front under the
  figure's camera. SVG: `<g class="cellucid-paga">`, a `<g data-edge="A – B">`
  an edge (`A → B` a transition), a `<g data-group="A">` a node, named by the
  categories as the legend names them. Both renderers draw it over the vector
  field and under the centroids.
- **The key**: "PAGA graph: paga of clusters, edges ≥ 0.01", a legend row, or,
  without a legend, a box in the plot's bottom-left corner (`wrapWords` in
  `utils/text-measure.js`).
- **What the figure says**: its provenance names each panel's graph ("PAGA
  graph: paga of clusters (12 groups, 14 edges ≥ 0.01)" and a JSON member),
  present only where a panel draws one, so a figure without a graph is byte
  for byte what it was. `view.picture` says what it drew.
- **Fidelity**: the graph never blocks an export; only an unreadable switch
  is a blocker. The marker of a cell being picked is interaction chrome,
  never exported, disclosed with the compass and the lasso.

#### Agents

- **Lean tools.** A Compute method's tool takes the form's essentials, the
  options methods share (said once in the agents' instructions) and
  each More option that says what it means to an agent (`means`: what a result
  is computed from, what null reads, a start). Every other More option is
  marked `x-tool: false` in the action's schema (`actions/definitions/
  compute.js` `paramsOf`, by `define-method.js` `isToolOption`), and
  `agent/bridge/mcp-tools.js` leaves it out of the tool: a seed of every
  method that has one; gene selection's `min_cells`, `n_bins`, `span`,
  `theta`, `clip`; PCA's `values`, `zero_center`, `scale`, `theta`, `clip`;
  UMAP's `spread`, `maxiter`, `alpha`, `gamma`, `negative_sample_rate`;
  Leiden's `n_iterations`; Palantir's `num_waypoints`, `max_iterations`,
  `use_early_cell_as_start`, `n_components`; gene trends' `n_bins`, `span`. A
  call that leaves one out takes its default; a call that names one is run
  (the action's schema is unchanged), and a tool that leaves parameters out
  does not say `additionalProperties: false`. The form, the Python and R
  methods and the docs keep every option. `x-tool` is a word of the schema
  (`catalog.js` `SCHEMA_WORDS`), so no action version moves.
- **`compute.options`** (a read, one parameter `method`) answers every option
  of a method in the form's order, the options methods share last: key,
  label, kind, the values it takes in words and, where only some, those, a
  number's bounds, the default and what it stands for, the (i) help, whether
  the method's tool lists it (`in_tool`) and whether it is one methods share
  (`shared`). It is derived from the registry (`methods/index.js`
  `optionAnswers`), and the values an option takes in words are said once
  (`option-schema.js` `optionValuesWords`), for the methods' reference and the
  read. Python's `viewer.compute_options(method=...)` and R's
  `cellucid_compute_options(viewer, method = ...)` are generated from it.
- **The instructions** name every compute method by its title, from the
  registry ({ref}`compute-record-methods`), say that a tool lists a
  method's main options and that `compute_options` lists every one, how a
  pseudotime's root is given (`{field, category}` for the earliest cell,
  `cell` beside it for one cell), that its result orders the categories
  (`compute_result`'s by-group table), and that PAGA's graph is drawn by
  `setting_set` `paga-overlay-enabled` and in a figure or picture.
- **The data guard.** A root's field (kind `cell`) and terminal states' field
  (kind `categories`) are fields a computation groups cells by: one an agent
  shaped by naming cells is refused, as a labeling and a computation's cells
  are (`INPUT_KINDS` `groups`, read by `data-guard.js`). The root a run found
  (`root_cell`, and Palantir's `start_cell`) is withheld under "names and
  summaries only" by the one-cell-value rule; a by-group table's `median`,
  `q25`, `q75` by the column rule.
- **`compute.result`**: a table of several pages answers one table a page,
  `tables[].page` (gene trends: one a lineage, in the lineages' order; null
  for a table of one). The page is the diagnostic's own (`diagnostics.js`
  `table.page`: the pick that chooses it, its value, every value), so the
  CSV, the details and the agent read one implementation. A PAGA's elements
  no longer list its groups as categories of 0 cells: categories with cells
  are said only where the element counts them (`about.sizes`).

#### The overlays' settings are the person's

`Show overlay`, the vector field select, the PAGA switch, its result, edges
and sliders are settings of the `settings` domain. Only the person, an agent,
a restore, a computation's Show when done, a data mapping change that takes a
field away, and the removal of a result the overlay names change them. Where
they draw nothing (a read or a draw that failed, no field chosen, a field bound
to another embedding than the one the view shows) the status line says why
("Not drawn: see (i)", "Not drawn here: velocity is bound to UMAP · 2D; show it
in this view.", "Not drawn: the vector field could not be shown.", "Not drawn:
velocity rendering stopped."), a failure is said once in a notice, and the
switch stays as it is set. A draw that did not happen is no step, so no
"Changed outside the history" step follows.

- **The PAGA graph** (`paga-overlay-controls.js`): a failure holds until a
  control of the graph or the computed results change; what only moves the
  graph (a view, the coloring, the visible cells) does not try again, so one
  failure is one notice.
- **The vector field** (`velocity-overlay-controls.js`): the select lists
  every field of the dataset, whatever the view shows, so showing another
  embedding changes no setting; what is drawn is decided again when the
  embedding shown, the open cells or the fields change, each of which tries
  again after a failure. Only other fields change the select (its choice stays
  while it is still a field, else the dataset's default, else the only field);
  a dataset with no field turns the switch off, so the next dataset opens with
  it off. The other settings reach the viewer only while it draws.
- **Steps that change them say so.** `compute.remove` touches what any
  result's landing acts on (`settings` too): removing the PAGA the overlay
  names moves its select to Automatic in the removal's own step, and Undo puts
  the choice back. `mapping.set` names `settings` among what it touches: a
  mapping change that unbinds the chosen field moves the select, and one that
  leaves no field turns the switch off, both while the mapping commits, so the
  change is in its step and Undo restores it. Bindings that keep the field
  change no setting; binding arrays again after a mount keeps the same mapping
  and changes none either.
- **A picture says what the figure drew.** What `view.picture` and an export
  picture say of an overlay comes from the figure's own record of its panels
  (`metadata.views[].vectorField`), for the vector field as for the PAGA
  graph, never from the controls: the switch can be on where nothing is drawn.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-24 | A new annotation `x-cell`, not `x-cells`; replayed elsewhere the cell is cleared and the step runs from its category's earliest cell, with a note (owner, 2026-11-23) | `x-cells` keeps a step to the dataset it was recorded on; the root replays everywhere, losing only the one cell. The annotation is read where it stands, so no list of actions exists anywhere | `x-cells` |
| 2026-11-24 | The category travels beside the cell, by the legend's label, mapped to the stored categories when the run is planned | What the person chose from, what a replay's category mapping and "Use instead" already work on | A stored code |
| 2026-11-24 | `required` is strict by default, `{draft: true}` to fill; limited to kinds whose null is no choice | A forgotten flag at a run fails loudly, in a form at its first render; on a labeling or terminal states a null is a choice (Automatic, found automatically) | A separate check in the compute layer |
| 2026-11-24 | `ReplayEntry.note`, not `reason` | `reason` says why a step was not applied; the root is applied, with less than it was recorded with | |
| 2026-11-24 | Each package converts the nested cell its own way: Python 0-based or a name, R 1-based or a name | Each language's convention for one row; both send the original position | One convention for both |
| 2026-11-24 | The press state lives in its own module (`cell-pick-gesture.js`); `armCellPick({onPick, onMiss, onEnd})`, `onPick` answering whether the cell is taken | One small state machine with its own contract tests through the real viewer; a refused cell keeps the pick armed without a second arm | The state in the viewer's closure |
| 2026-11-24 | One marker per owner (`setCellMarker(key, cell)`) | The root form and a result's details can each show their cell | One marked cell |
| 2026-11-24 | The slop is the farthest travel; the pick is at the release against the camera then | A drag that comes back is still a drag; what is under the pointer when let go is what is picked | The release's distance |
| 2026-11-24 | The marker settles its own failures (turns itself off and is reported) | The viewer's catch around the overlay pass turns the vector field off; a marker failure must not | |
| 2026-11-24 | A name is found by a scan of the kept obs index | At Suo the first lookup reads the index once (168 ms, 36.7 MB held, the index exports keep too) and a scan then takes 3.3 ms, where a name → positions map takes 229 ms and holds 29.4 MB more, paid back only after about 70 lookups | A hash of names in the worker |
| 2026-11-24 | The control's own live region, not the row's status line; "Needs a root" before the price | The line is the price; no price is worth asking without the root | |
| 2026-11-24 | A computed pseudotime is known by its name | No structure marks a column as a pseudotime; the methods write their packages' keys, which the rule names | A declared mark |
| 2026-11-24 | Terminal states start with nothing checked | A fate is named, never assumed | All categories checked |
| 2026-11-24 | "Steps only" leaves out a root's cell and keeps its category | The share promises "without cells"; the same pass fixed an older leak: `cells.visibility.set` kept its cells | Keeping the cell |
| 2026-11-24 | The diagnostics' tables are their one home: what the CSV writes and what `compute.result` answers | The browser walk compares the downloaded CSV with the agent's answer | |
| 2026-11-24 | The tree walk orders PAGA's heatmap; Plotly's Blues reversed | Joined groups stand next to each other, so the tree reads as a band near the diagonal; Blues runs from its darkest at 0, which made a pair joined by nothing the darkest cell | Order by name |
| 2026-11-24 | Show is steps a person would take, each one Undo | No catalog action shows a graph of groups or enables-and-shows an embedding in one step | A new action |
| 2026-11-24 | Leiden is titled "Leiden" and `palantir-diffmap` "Palantir map" | "Needs Leiden clusters · about 60 min" overflowed the narrowest sidebar | Shortening the line |
| 2026-11-24 | Plans by view, not by layout; no style setter; only plans `planPagaGraph` made (`isPagaPlan`) | Hollow nodes are per view; the style is in the plan's CSS pixels so the figure projects exactly what the screen draws; one check of a plan's shape | `setPagaOverlay(byLayout)`, `setPagaOverlayStyle` |
| 2026-11-24 | Positions, not cells: the overlay never reads the view's positions | The plan holds the centroids, so an overlay frame touches nothing per cell | |
| 2026-11-24 | Nodes at the groups' centroids, by the existing centroid labels; hollow nodes for hidden groups; arrows for a stored velocity PAGA's transitions; page-wide settings | The owner's answers (2026-11-24) | Nodes at `pos`; per-view settings |
| 2026-11-24 | Only an aligned PAGA is drawn; the rule is the apply's, and the overlay says why it draws nothing otherwise | The overlay, the figure and the saved file never disagree | Drawing a misaligned PAGA |
| 2026-11-24 | The file's own PAGA is listed at staging; computed sources from the `computed` value; Automatic is a choice, not a held value | The select's options must exist when the settings domain restores its value; a history move mounts the results of both states before it settles, so the value saved before a PAGA existed (empty) must be a choice | Listing after the dataset is shown; a held, marked value |
| 2026-11-24 | Visible counts from each view's visibility bytes | The legend's counts are the view in focus's; a grid's other views hide other cells. One pass a view, under a millisecond at Suo | The active legend's counts |
| 2026-11-24 | One plan for the screen and the figure, read from the controls (`planFor`), which wait for the draw a setting started | Agreement is structural; a figure drawn between a setting and the frame that replans would disagree | A figure's own plan |
| 2026-11-24 | The figure's opacity byte and one-pixel least line are the screen's; its JSON member only where drawn | A pixel of a PNG and of the screen match; existing figures keep their bytes (36 of 36 SVGs identical) | |
| 2026-11-25 | A Compute tool takes the form's essentials, the options methods share and each More option that says what it means to an agent (`means`); the rest are marked `x-tool: false` in the action and left out of the tool, and a call takes their defaults | Each word of a tool is sent with every request of every turn. The rule is `means`, not a list: an option the method's author gave words for an agent is one a call depends on, so a new method gets the rule for free. The tool is a subset and the action is not: leaving an option out of the action would break replay, sessions, Python and R | Every option in every tool (1,953 characters more); a hand list per option (drifts); words alone (Compute stays at 30,620 characters) |
| 2026-11-25 | The root's cell defaults to null at the schema, not where it is read | Every reader (the plan, the recipe, the label, replay, the packages) sees one form | |
| 2026-11-25 | A Show of several steps is one named group of the history; Undo still takes one step at a time | The History panel lists one Show as one run of steps; a group is a folder, not one step | A new action that shows in one step |
| 2026-11-25 | `compute.options` answers every option of a method, derived from the registry (`optionAnswers`) | The lean tools leave out a solver's tuning; everything a person can do in Compute, an agent can do. One read of 718 characters, against 1,953 for every option in every tool | A longer description in each tool |
| 2026-11-25 | A tool that leaves parameters out does not say `additionalProperties: false` | Its schema said a call may name no other parameter, while the action takes them and the instructions say to name them; a client that checks a call against the tool's schema would have refused it | Keeping it |
| 2026-11-25 | Which options a tool takes is one predicate (`isToolOption`); the values an option takes in words are said once (`optionValuesWords`), for the methods' reference and the read | Two homes drift | |
| 2026-11-24 | `setPagaOverlay` and `setCellMarker` invalidate themselves and ask for a frame only on a real change | At Suo every Compute result that landed (PCA too) cost one redraw of every cell (about 250 ms) with no graph shown: the viewer's setters ask for a frame before they run unless listed as self-invalidating, and the PAGA controls hand the viewer their plans (`null` when none) after every change they hear, a mount included | A frame on every call |
| 2026-12-01 | The PAGA switch and the root's Pick on the plot are checked again when a view takes its first embedding (`view:representation-changed`) | On a file with no embedding both stayed off after a diffusion map was shown or an embedding turned on in Data mapping: that change moves no pane and nothing computed, the two events they listened to | A check at each draw; a timer |
| 2026-12-01 | A computed choice is listed under a "Computed" heading by its name alone | "(computed)" after a name cut `palantir_pseudotime` at the sidebar's narrowest (280 px) | A wider select; a shortened name |
| 2026-12-01 | Gene trends' diagnostic draws every gene, in a heatmap that scrolls and zooms (`scrollRows`, `row-window.js`); zoomed out a row is a band's mean; `DRAWN_CELLS` is a level of detail, every gene reached by zoom (owner, 2026-12-01) | Fifty genes hid the rest by count, and the table already held every gene; a band's mean shows every gene at the plot's resolution, and evenly spaced edges under 150,000 cells keep a draw inside a frame | The 50 strongest genes; a scroll box of every row's height; a gene sampled a band; a prefix sum of every row |
| 2026-12-01 | What the PAGA overlay makes from the cells is kept by the arrays it is made from, weakly (`createPagaPlacements`); each view's counts are made again on `visibility:changed`, sliced, on a task of their own | The arrays belong to owners the memory model counts, so a resident holder would count them twice; a slider move counted every view's cells in one task (73.3 ms at 10M cells) | A resident holder; a per-view generation from the viewer; a tally of the scope's rows beside the category counts' |

#### The overlays' settings are the person's

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-02 | A failed overlay draw leaves the switch on and says "Not drawn"; the vector field's switch and field are kept across embeddings | The overlays turned their switch off (PAGA on a failed read or draw; the vector field on a failed load, a stopped renderer, and an embedding with no field, where it also cleared the field) after the step that asked had been recorded, so the next action touching `settings` recorded a "Changed outside the history" step. The status line already said why nothing was drawn | A step of its own for a failed draw; turning the switch off |
| 2026-12-02 | After a PAGA failure, only a change of its controls or of the results tries again | With the switch left on, every visibility, coloring or view change would read or draw again and say the same failure in a new notice | Retrying on every replan |
| 2026-12-02 | The vector field select lists every field; among several with no default none is chosen for the person | The select listed only the fields of the embedding shown and chose the only one bound there, which changed the setting whenever the view showed another embedding | Choosing the only field bound to the embedding shown |
| 2026-12-02 | `compute.remove` touches `settings` | Removing the PAGA the overlay names moves its select to Automatic inside the removal; without `settings` among what the step touches, that change was recorded as made outside the history | |
| 2026-12-03 | `mapping.set` touches `settings` | A mapping change that takes the overlay's field away moves the select (or turns the switch off) while the mapping commits; it belongs to the mapping's step | |
| 2026-12-03 | A picture says an overlay from the figure's own record of its panels | The switch can be on where nothing is drawn | Reading the controls |

### Measurements that justify it

- **The agents' tool list** (`tests/fixtures/mcp-tools.json`, compact JSON;
  `compute-tools-budget`'s `CEILING` was then 29,095, what was measured once
  `compute_options` joined; {doc}`01_methods_and_registry` has today's and the trail):

  | | Tools | Characters | Compute tools | Compute characters |
  | --- | --- | --- | --- | --- |
  | The trajectory's start (`a5ac1f71b`) | 203 | 230,267 | 14 | 18,633 |
  | The trajectory without Palantir, before the lean rule | 208 | 241,232 | 19 | 27,741 |
  | With Palantir, before the lean rule | 209 | 244,375 | 20 | 30,884 |
  | The lean rule and shorter words | 209 | 242,158 | 20 | 28,667 |
  | The same words with every option in the tools | 209 | 244,111 | 20 | 30,620 |
  | With `compute_options` (+718), each of the ten lean tools 29 shorter (no `additionalProperties`) | 210 | 242,586 | 21 | 29,095 (the ceiling) |
  | At the trajectory's end (Palantir map's `n_eigs` 10 characters shorter) | 210 | 242,576 | 21 | 29,085 |

  Compute is 13.62 % over the other 189 tools; the list grew by 12,309
  characters over the trajectory's start (+5.3 %, about 3,000 tokens a
  request). Per tool at the trajectory's end: `compute_palantir` 2,698, `compute_dpt` 1,990,
  `compute_highly_variable_genes` 1,810, `compute_umap` 1,749,
  `compute_qc_flags` 1,734, `compute_gene_trends` 1,657, `graph_push` 1,611,
  `compute_qc_metrics` 1,579, `compute_palantir_diffmap` 1,545,
  `compute_pca` 1,430, `compute_price` 1,432, `compute_neighbors` 1,355,
  `compute_paga` 1,331, `embedding_push` 1,228, `compute_leiden` 1,128,
  `compute_diffmap` 1,115, `compute_result` 952, `compute_remove` 839,
  `compute_options` 718, `compute_cancel` 687, `compute_list` 497. The largest
  single part is the `cells` schema (342 characters in each of 14 tools); its
  category's `examples` is what a replay maps it by, so it stays.
- **The name lookup** in Chromium (load 10.5–11): the first lookup takes
  188 ms (the index read and one scan), a later one 5.6 ms, both in the
  reader's worker.
- **The by-group builder** at 561,947 cells and 40 groups drew in 15 to
  35 ms in Node (load 16 to 20); it holds a copy of the pseudotime by group
  (4.5 MB) while drawn.
- **The PAGA overlay** at Suo (its 3-D UMAP, 1280 × 720) with a plan of 500
  groups and 2,000 edges, Chromium on the GPU (ANGLE Metal), alone, load
  7.5–8.6: the page's frame work with the camera turning 2.0 / 2.8 ms (median
  / p90) off and 2.1 / 3.1 ms on; the overlay's own draw 0.002 ms still and
  0.074 ms with the camera moving (nodes ordered and uploaded each time). In
  software GL (SwiftShader) frames were 250 ms off and 283 ms on: not a
  budget (timing runs use the GPU).
- **The connectivity edges unchanged by the shared line quad**: the same
  3-D graph of 20,000 edges, drawn from the same records before and after,
  gave identical pixels at line widths 1 and 2.5 in Chromium, Firefox and
  WebKit.
- **The centroid pass** at Suo (`cell_type`, 69 categories, 3-D UMAP;
  Chromium, alone, load 6.8–7.8, 9 runs): every cell 3.0 ms; a scope of half
  the cells 1.7 ms plus 0.6 ms to copy and mask the codes.
- **Figures without a graph** are byte for byte the same before and after: 36
  of 36 SVGs.

### Tried and reverted

| What | Why it went |
| --- | --- |
| The clear of `x-cell` before the upgrade of a step | The recorded version's schema may not carry the annotation |
| "Loading <field>…" on the pick button | A field's name has no known length; the category select says "Reading…" |
| A plot option `order: 'given'` on the box plot | The boxes already stand in the pages' order |
| Two markers on the eigenvalues | Their labels ran into each other; one marker and a note |
| "Show on the plot" as a button's words | With Run again and Remove it ran out of the row at 280 px |
| Marking a DPT of this map on the eigenvalues | DPT's recipe records no columns of the map it reads |
| A failure handler for the PAGA overlay before its caller | Added with its caller, the controls |
| The arrow as two extra quads | One triangle suffices |
| Listing the file's PAGA after the dataset is shown | A session restored at opening could reach the settings domain first |
| A held value marked missing in the result select | Undo of a PAGA's step showed a warning |
| Matching a centroid to its node by its category's label | A rename relabels the categories |
| Trimming the `cells` schema's validation keywords in the tools | They are what the action validates and what replay reads |

#### The overlays' settings are the person's

| What | Why it went |
| --- | --- |
| Keeping the vector field's "only field bound to the shown embedding is chosen" by deriving it without writing the select | The figure export and the agents' reads name the field from the select, so a derived choice would disagree with what they read |

### Known limits and open items

- A press under a pointer lock picks at the crosshair. The pick reads only
  cells that are drawn and pickable at the click; the category select and "By
  name" reach every cell.
- A name lookup on a remote file downloads the whole obs index the first time
  (about 4.4 MB at Suo); the (i) does not price it beforehand. The pick's
  `accept` checks what the page knows at once; whether the cell is inside the
  run's cells is the plan's to refuse, said by the price.
- Showing a PAGA is no step when the overlay draws it already, one (the
  switch) when it is off, two when it was set to another result.
- Zoomed out, a band of the gene trends' heatmap is the mean of a run of
  genes ranked by strength, which mixes trends of different shapes: the
  overview shows where the strong trends are, and zooming in shows each. "By
  peak" makes the overview a cascade.
- A visibility change marks every view's PAGA counts stale, not only the
  view whose visibility moved (the event does not say which); each is
  recounted once, sliced.
- One Undo does not take back a grouped Show: Undo walks its steps, one at a
  time.
- An agent cannot set an option its tool leaves out through the tool's
  advertised schema where a client checks calls strictly (OpenAI's strict
  mode refuses it, so the lean tools are not sent to it as strict); the action
  still takes it from a client that sends it.
- The overlays are drawn over the highlights and the connectivity edges, and
  under the centroids ({doc}`../28_decisions_rendering_layers`, "The order of
  a pane's layers"). Node colours are the view in focus's legend's. A computed PAGA on a scope
  whose cells this browser no longer knows draws nothing and says so.
- The preview asks for the graph at each of its draws; a change of a PAGA
  setting alone does not redraw an idle preview until its next draw. With no
  legend, the bottom-left key and the vector field's bottom-right key can meet
  on a plot narrower than both.

#### The overlays' settings are the person's

- A figure reads the vector field again by the switch
  (`figure-export-engine.js` `readFigureVectorFields`, through
  `readShownVectorFieldOverlay`, which means "set to draw"). After a draw that
  failed on screen, a figure whose own read succeeds draws arrows the screen
  does not.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| Option kinds, `required`, `x-cell` | `app/analysis/options/option-schema.js`, `app/actions/definitions/analysis.js`, `app/actions/schema.js`, `app/history/replay.js`; cellucid-python `jupyter/_actions.py`; cellucid-r `R/actions.R` | `analysis-options-schema-contract`, `compute-history-contract`; browser `compute-option-kinds.spec` |
| The pick, the marker | `app/ui/modules/cell-pick.js`, `rendering/cell-pick-gesture.js`, `rendering/viewer.js`, `rendering/overlays/cell-marker/`, `rendering/overlays/shared/disc-program.js` | `cell-pick-contract`; browser `compute-cell-pick.spec` |
| The controls | `app/analysis/ui/components/render-options-form.js`, `cell-control.js`, `categories-picker.js`; `app/compute/ui/family-row.js`, `app/compute/candidates.js`; `data/anndata/reader/names.js` (`findObsNames`); `app/session/share-scope.js` | browser `compute-option-kinds.spec`, `compute-cell-pick.spec`, `compute-status-line.spec` |
| Agents | `app/compute/methods/define-method.js` (`isToolOption`, `isSharedOption`), `methods/index.js` (`optionAnswers`), `app/actions/definitions/compute.js` (`paramsOf`, `compute.options`), `app/agent/bridge/mcp-tools.js`, `data-guard.js` (`SHAPED_INPUTS`, from `INPUT_KINDS` `groups`), `app/agent/instructions.js`, `app/compute/actions.js` (`compute.result`'s pages) | `compute-tools-budget`, `agent-bridge`, `agent-data-guard`, `mcp-tools-document-contract` |
| Diagnostics, the Computed list | `app/compute/diagnostics.js`, `landing.js`, `ui/computed-list.js`; `app/analysis/plots/types/gene-heatmap.js` (`scrollRows`), `app/analysis/plots/row-window.js`, `boxplot.js` | `compute-diagnostics-contract`, `compute-computed-list-contract`, `plot-types-contract`; browser `compute-rows.spec` |
| The PAGA overlay | `rendering/overlays/paga/`, `rendering/overlays/shared/instanced-batches.js`, `rendering/shaders/edge-grid-shaders.js`; `app/ui/modules/paga-overlay-controls.js` (`createPagaPlacements`), `app/state/managers/field/summary.js` (`tallyByCodeInSlices`), `app/dataset/publication.js` | `paga-plan-contract`, `paga-overlay-contract`, `paga-overlay-controls-contract`; browser `paga-overlay.spec` |
| Figures | `app/ui/modules/figure-export/components/paga-figure.js`, `app/exports/figure/overlay-fidelity.js` | `figure-export-paga`, `figure-export-viewer-layer-fidelity` |

#### The overlays' settings are the person's

| What | Code | Tests |
| --- | --- | --- |
| The overlays' settings | `app/ui/modules/paga-overlay-controls.js`, `velocity-overlay-controls.js`; `app/actions/definitions/compute.js` (`LANDING_DOMAINS`), `definitions/mapping.js`; `app/compute/computed-data.js` (`land`); `app/exports/figure/overlay-fidelity.js` | `paga-overlay-controls-contract`; browser `paga-overlay.spec`, `compute-pushes.spec` |

