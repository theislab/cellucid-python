# Decision record: Compute, the Compute rows, the forms, the diagnostics and the agents' tools

## At a glance

- **What it is.** The Compute rows of the Analysis accordion: one row a method family, written once and filled from
  the registry (a Method select, the method's options as one form, one status line from the price, Run and Cancel);
  the Computed list with each result's details; a method's diagnostics, declared as plots and drawn by the analyses'
  plot panel; and the Prepare row's agents' tools with the data guard of one-cell numbers.
- **Where it lives.** `app/analysis/options/analysis-rows.js`, `app/compute/rows.js`, `app/compute/ui/`
  (`install.js`, `family-row.js`, `computed-list.js`), `app/compute/candidates.js`, `app/compute/diagnostics.js`,
  `app/analysis/ui/components/render-options-form.js` and `plot-panel.js`; the agents' side in
  `app/agent/bridge/data-guard.js` and `app/history/describe.js`. Tests: browser `compute-rows.spec`,
  `compute-status-line.spec`, `compute-never-blocking.spec`; `compute-diagnostics-contract`, `agent-data-guard`.
- **What binds it.** A row that is not an analysis is drawn by a renderer its owner registers (2026-11-15). A choice
  the data rules out is disabled with its reason, never hidden (2026-11-17). A one-cell number is withheld from an
  agent by saying the text again at read time, never by storing a second label (2026-11-18). A diagnostic reads what
  it declares and nothing else (2026-11-19).
- **Numbers now.** A Prepare form's price takes about 8 ms a change after the first ask; QC metrics' scatter of all
  561,947 cells draws with no task over 50 ms.
- **Related.** The median target of the expression values, first recorded with the Prepare row, is on
  {doc}`15_prepare_methods`. The Trajectory row's controls and diagnostics: {doc}`17_trajectory_on_the_page`. The tool
  list as it is now: {doc}`21_pictures_and_figure_cards`.

(compute-record-rows)=
## The Compute rows and the Computed list

### What it does now

**One registry draws the Analysis accordion's rows**
(`app/analysis/options/analysis-rows.js` `analysisRows({families,
computedTip})`, made from `ANALYSIS_MODES`): the analyses' rows, then a
Compute section with one row a method family that has a method, then
**Computed**. The sections are built once (`app/compute/rows.js`
`ACCORDION_SECTIONS`) for the page and for `analysis.open`, whose
enumeration is the rows' names. A row that is not an
analysis is drawn by a renderer its owner registers with the accordion
(`comparisonModule.registerRowRenderer(rowId, {mount, shown, unmount})`;
`app/compute/ui/install.js`); it is the open row of the `layout` domain
(`layout.analysis.row`) like any other, restored with it. The families are
`METHOD_FAMILIES` (`methods/define-method.js`), their methods `METHODS`
(`methods/index.js`): a family's first method brings its row, its name in the
enumeration of `analysis.open` and that action's next version. What the
Trajectory row adds (a root picked or named, terminal states, a pseudotime, "Needs a root" before
the price, its diagnostics, the root marked while a result's details are
open) is {ref}`compute-record-trajectory-page`'s.

- **A family row** (`ui/family-row.js`) is written once and filled from the
  registry: a Method select (hidden for a family of one), the method's
  options through `renderOptionsForm`, one status line with its (i), Run,
  as wide as the form, and Cancel on its right end while a run of the family is under way. The form is
  a draft; Run dispatches `compute.<id>` with every option. A method's
  further options stand open under "More options".
- **The status line** is one line that never wraps, at any sidebar width,
  because it holds only words of a known length (`priceLine`): what is made
  first (one step is named, "First PCA"; one made again, or two or
  more, are counted, "Updates 1 step first", "First 2 steps"; where
  Automatic passed over a stored latent space, the choice alone, "First PCA, or
  a latent space"; "Needs" is kept for what a person has to choose, with Run off), how many of the genes the result rests on the data hold where
  some are missing ("1,204/2,000 genes"; under half of a library file's, before what is computed first), a download only when the passes
  fetch over the network ("Reads 1.4 GB"), or the cells, and the time in its
  largest unit, rounded up under a minute (`price-said.js` `timeSaid`: "about 2 s", "about 12 min", "about
  1.3 h", a ceiling "up to 2 s" in the same room, or "about 2 s" where most runs' time
  is known; the exact time, and the most, behind the
  (i); a time not known yet is left off the line and said behind the (i)); "Cannot run as set" for a form Run would refuse; "May
  not fit in this browser" for a limit; "Could not price this run" for a price
  that failed without a refusal (a read that does not come back), with its
  sentence behind the (i), nothing of the earlier price kept and Run still
  offered; "<Method> failed" after a failure; while a run is under way its
  title, percent and the time left in one unit, its largest (`timeLeft`:
  "~45 s", "~12 min", "~1.3 h", "~99 h", off by at most half that unit), or
  "Queued, 2nd · <method>"; what the run is doing (its phase, "Reading
  <key>", which can name an array) and the time left in full ("~99 h 24 min")
  are behind the (i). With the longest title, "Reference mapping · 99% · ~99 h
  24 min" took 214 of 192 px and "Reference mapping · Storing the result" 200.
  The whole percents passed are taken from
  the product rounded to 12 significant figures (`Math.floor(0.29 × 100)` is
  28). `tests/browser/compute-status-line.spec.mjs` lays out every line
  `priceLine` and `queueLine` can say, with the longest words of each branch
  (each price an estimate, a ceiling and most runs' time, the time left at the widest of each
  unit), in a copy of the open row's line at 280 px; a line that is not laid
  out fails it.
- **The line's (i)** is the tip `compute-status` of the method registry
  with two parts the row keeps current under its title: the sentence (a
  refusal's, a failure's, a limit's with the number of cells that would
  fit), and a table of the steps (as priced: what is made first, what is
  found computed already, each one's time, the cells, the memory, what is
  read from the file, the workers; while a run is under way: each step and
  which one is running, with what it is doing, and the time left in full).
- **What is read out.** The line is a polite live region. While a run is
  under way it holds two parts: what a person sees (the percent, moving
  several times a second; `aria-hidden`) and what is read out (the run's
  title, its step, each quarter of its way). A run is announced a few times,
  never at every change.
- **Computed** (`ui/computed-list.js`) lists the runs under way (an ordered
  list, each its row's line with its Cancel; not a live region; what a run
  is doing and its time left in full are in its row's (i)) and one row a result: its
  name on a line of its own, its method under it with its state in words
  beside it. A row opens its buttons on one line (quiet buttons: the
  actions `compute.showActions` gives, Run again or Make, Remove) and its
  details (what it was computed from, its numbers, the scanpy line, the
  differences from scanpy; for a Prepare result first its diagnostics,
  {ref}`compute-record-prepare-ui`). A result with more than one show-action
  has one "Use ▾" menu (`openMenu`, keyboard as every menu), so the line holds
  three buttons. A value longer than 16 characters stands on a
  line of its own under its label (`LONG_VALUE`), so a number or a name is
  never broken in the middle at the narrowest sidebar. The header counts the
  results (`ComparisonModule.provideRowCount`).
- **A pushed array** (a notebook's embedding or graph) has details of its
  own: its kind, its dimensions, who pushed it (the author of the step that
  added it, as the State panel names one) and where it is written. It has no
  Run again and no scanpy line.
- **The list and the rows follow the history** (`history.subscribe`): a
  step or a move changes what is out of date and what a run would read.
- **A press that has nothing to compute is answered** (`ui/computed-already.js`):
  Run or Run again on a result that is there as it would be made runs nothing
  and records no step (`ran: false` in the outcome), so one notification says
  *Computed already*.
- **The keyboard keeps its place**: when Cancel leaves it is on Run; after Run
  again it is on that button of the result in its place; when a
  result is removed it is on the result that took its place, the last one,
  or the Computed row's header.
- **A mount answers only while it stands.** The Analysis panel takes a
  renderer's row down and draws it anew when what its rows computed from is
  gone (another gene list: `resetForDatasetReload`), and what the gone drawing
  started still answers afterwards: a run's dispatch ends when its result
  lands, minutes later; a read of gene names or a category count returns; a
  price returns. Each of those does nothing once its mount is gone
  (`whileMounted` in `ui/family-row.js`; the Computed list's draws check
  `alive`), and a refusal of a run whose row is gone is said where every
  control's refusal is (the notification). The method the row is set to and
  each method's options (the drafts) live with the row, not the mount; a
  mount's form writes the options of the method it was drawn for only
  (`formOf`), and a price says something only for the form it was asked for,
  on its success path and on its failure path alike. A change of the highly
  variable genes alone takes no row down ({doc}`../37_decisions_analysis`).
- **The Computed list draws a row anew only when its own facts change**
  (`rowDrawnFrom`: its id, name, state, cells, keys, stale reasons and what
  was computed from it); another row keeps its node and its open details. That
  it is of other cells than are shown, and that it goes with the visit, is
  written in place (`say`): the first changes with every step of a filter, the
  second when the browser's storage answers, which is no act of the person who
  has the row's plot expanded or a name in it half typed. A
  diagnostic's draws go one at a time (`diagnosticDraws`): a newer pick stops
  the read under way (superseded) and closing the details stops the last
  (closed), through the signal `compute.diagnostic` takes to the reader and the
  analysis worker.
- **The arrays, matrices, labelings, gene columns and results a method can
  read, and the automatic choice of each**, are said once
  (`app/compute/candidates.js`) for the form's selects and for the run's
  resolver; every option kind has its control
  ({ref}`compute-record-prepare-ui`).

(compute-record-prepare-ui)=
#### The Prepare row, the median target, diagnostics and the agents

##### The Prepare row and its form

- **Every option kind has a control** (`app/analysis/ui/components/render-options-form.js`).
  The kinds whose value names what the data holds (`latent`, `graph`,
  `expression`, `labeling`, `genes`, `result`) are one control: a native select,
  first choice Automatic in the words of what Automatic reads now ("Automatic:
  layers['counts']", "Automatic: computes one"), then what the data offers. Which
  context call lists the choices is the table `DATA_CHOICES` (`arrayChoices`,
  `matrixChoices`, `labelingChoices`, `genesChoices`, `resultChoices`); a context
  without the call throws, naming it. A value the data no longer offers is listed
  as held, under "Missing", and the select marked invalid, with "missing" beside its label; so are the categories an
  option names, a cluster of another run's number among them
  (`app/analysis/options/named-groups.js`). What the person renames is the same
  choice under its new name (`app/analysis/options/followed-names.js`). A choice
  the data rules out
  stays visible and disabled with its reason (a select's option label, a
  segment's or chip's title), and a held one is refused by Run with
  `"<label>: <reason>"`. A select's `auto` choice says what it resolves to now
  (`resolvedChoice`, from the last price: "Automatic: Binomial deviance"). A gene
  family's chip shows its count on the matrix read (`familyCounts`). A form read
  again keeps a select's options and a chip row's buttons when the choices are
  the same, so the keyboard stays where it was.
- **One list for the form and the run.** What each select offers and what
  Automatic reads are the lists the resolver resolves an input by, in
  `app/compute/candidates.js` (`matrixCandidates`, `labelingCandidates`,
  `geneColumnCandidates`, `resultCandidates`, …), so a form
  cannot say "Automatic: X" while a run reads Y.
- **The status line** keeps one line of words of known length: a limit first,
  else the chain (one step named, "First PCA"; two or more counted, "First 2
  steps"; one made again counted, "Updates 1 step first"; where Automatic
  passed over a stored latent space, "First PCA, or a latent space"), how many of
  the genes the result rests on the data hold where some are missing ("1,204/2,000
  genes": what the labels or scores rest on comes before what the run costs), a download ("Reads 1.4 GB", only when the passes fetch over the
  network), the cells; then the time in its largest unit, left off where it is not known
  ({ref}`compute-record-rows`). Its (i) adds the rows Genes held (of a method that
  reads a library file; Component genes held of one with a reference, wherever the
  plan knows them), Reads (the
  matrix, its modality, "(counts)" or "as stored (not counts)"), Values,
  Normalized to, Genes, Passes over the matrix, Held while it runs, Read from the
  file and Kept by this browser. Values says them by the recipe's `values` where it
  has one (`family-row.js` `valuesWords`): `stored` "as stored", `normalized` "counts
  normalized to …", `log1p` without a target "log1p of the values as stored", and a
  target alone (gene selection, PCA, gene trends) "counts normalized to …, log1p".
  Size factors' recipe holds `values: 'stored'` beside its target: their totals are of
  the values as stored, divided by the target. Before 2026-12-10 any recipe holding a
  target was said normalized and log1p, which was wrong for scores of `normalized`
  values. The price answers what these need (`fetchBytes`,
  `resolved`, `genes`; `compute.price` adds `passes`, `matrix_reads`,
  `kept_bytes`, `keeps_bytes`, `resident_bytes`, `reads`).
- **The genes a result rests on** are said by one module before a run and after it
  (`data/gene-overlap.js`): a plan's library input carries how many of the file's
  genes the data hold (`library-inputs.js` `overlap`), counted by the matching the
  run does, and a reference's kernel gives its own (`geneOverlap`). Of a file not
  here yet the price knows how many genes it names and no more, and says that
  ("Up to 6,147 genes"): downloading one to price a run nobody asked for would
  break the rule that nothing is fetched before a method asks. Under half of a
  file's genes held, the line warns and comes before what is computed first, since
  a first prediction always has clusters to make first and would never say it; the
  result's own warnings read the same share. A reference's genes are never warned
  of ({ref}`why <compute-record-reference-mapping>`).
- **Normalized to** is a segmented control above a method's options while its
  values normalise (the last price's recipe holds `target_sum`): the session's
  Expression values target, dispatching the same action as Data mapping's seat
  and following `expression:changed`.

##### Diagnostics

A method declares its diagnostics as plots (`{id, title, plot, reads, axes,
when}`). A diagnostic reads what it declares and nothing else: `diagnosticOf`
hands its builder reads that refuse, by name, any element, input, gene axis or
summary key the declaration does not name (`reads`; `reads.ranked: true` for the
selection and the statistics the recipe ranks genes by, `method.ranked(params)`);
which element is the record, the flags or the grouping follows from its
structure and its input's kind, never a role's spelling. A diagnostic drawn as
points declares its `axes` (`x`, `y`, a `color`, the axes on a `log` scale; `x:
null` is the genes by the rank of `y`), each an element it reads, and
`defineMethod` refuses a plot of points without them. A diagnostic's medians and
median absolute deviations are selected on an analysis worker
(`COMPUTE_ORDER_STATISTICS`, the same order statistics `numerics/order-stats.js`
takes), and a column is handed to its histogram or scatter as it was read
(missing cells NaN). Its CSV is the app's one CSV rule (`csv-export.js`
`toCSVCell`: a missing number is a blank cell, an endless one `Inf`). A
scatter plot with the point layer hands Plotly no point: its trace holds the range of each axis
(two points, which Plotly's autorange takes as every point, the markers being of
one size, found on the page's thread in one pass over the typed values,
`scatterExtent`), the color values with their range and the names; the layer is
handed the values (`_cellucidPoints: {x, y}`) and its raster worker lays every
marker out at Plotly's pixel, colors it as Plotly's color scale would
(`point-layout.js` `plotlyScaleColor`) and indexes the markers by cells of 16 px
for the hover (`hoverIndex`); Plotly's scatter hover asks the layer for the
nearest marker (`cellucidClosest`, the vendored bundle's one new patch), found as
Plotly's own loop would. The volcano draws its genes the same way, so the scatter
layer has one path. A diagnostic's preview is as wide as the panel at every
sidebar width, and an expanded view offers a pane only while it holds
something (`app/analysis/ui/components/modal.js` `offerPanes`): with no option
the Export row stands above the plot, which takes the view's width, and a footer
with nothing to show is not shown. Generic Compute code reads a method's
declaration, never its name: PCA's variance marks the columns every result
computed from its components reads, and Make a UMAP offers the first method
that writes a layout, in its family's row (`no-embedding.js` `layoutOfferOf`).
`app/compute/diagnostics.js` `diagnosticOf(result, diagnostic, reads)` answers a
drawing of an existing plot type (`histogram`, `scatterplot`, `barplot`, through
their page data and options), a table, the picks above the preview (metric,
group) and notes, or null with nothing read when the result is not made. A
method's diagnostic with no builder is named by the contract test. They are
drawn by the one plot panel the analyses use (`app/analysis/ui/components/plot-panel.js`,
{doc}`../37_decisions_analysis`): a preview in the Computed list's details, Expand
with the numbers beside the plot and notes under it, PNG, SVG and PDF at the printed size set,
CSV `<result>_<diagnostic>.csv`. A diagnostic declares every input it reads and nothing else reaches its
builder: a matrix is read a gene at a time and a graph as its joined cells (`diagnostic-reads.js`), and one that
draws its cells in the view's colors says `reads: {colors: true}`, for the details to draw it again when those
change. A pick over genes is a list to type in (`search`), as the gene lists of the analyses are. The plot types gained what the diagnostics draw:
reference lines on the histogram and scatter plot, the scatter's point layer
(every point drawn as one image), point names, a continuous colour and curves,
and the bar plot's given bars, second-axis line and markers. A result's inputs
are read at its scope through `fillObsValues` (as the reader presents them now);
gene names by the mapped gene-names column. `compute.result` answers the same
tables (at most `top` rows each, with how many there are in all), so the CSV and
the agent read one implementation; `rankedGenes` is the one order of a
selection's genes. A diagnostic's arrays are counted in the working set while
its details are open (`compute diagnostic <id>`) and let go when they close,
when the list redraws and when the row unmounts.

The Computed list's details hold, in order: Before relying on it (the
diagnostics), Numbers (a list of numbers reads "50 values" and opens a table),
Written as, Computed from, In <the name of what the recipe stands for>,
Where it differs from it (`compute.result`'s `reference`: `define-method.js`
`referenceName` of the reference the recipe's Method row names, a package by
its authors' spelling from its row of `REFERENCE_PACKAGES`, a paper by its
name). A result not made says
"Not made yet" with Make where its plot would be. A result with more than one
show-action has one "Use ▾" menu ("Use as latent space", "Use as highly variable
genes", …), so the line holds three buttons. Open details stay open across a
move, and for the result that Run again puts in the place of the one opened:
they are kept by the result's name.

##### The agents

- **Four tools**, `compute_qc_metrics`, `compute_qc_flags`,
  `compute_highly_variable_genes` and `compute_pca`, made from the registry like
  wave 0's; `compute_result` reads them back (the numbers, the diagnostics'
  tables, a selection's genes in rank order, with `component: k` the top genes of
  PCA's k-th component by absolute loading).
- **The data guard.** Under "Agents see names and summaries only", a number that
  is one cell's own value is left out: QC metrics' medians (`median_total`,
  `median_genes`, in the outcome and in `compute_result`) and the columns
  `median`, `mad`, `lower` and `upper` of QC's tables (the table-column rule,
  which `compute.result` now applies to its tables as `analysis.result` does). A
  Compute step's outcome names the obs fields its groupings read, an Automatic
  one as it resolved (`labelings`), and the guard's shaped-groups rule reads them
  once the run has ended: a grouping left to Automatic that resolves to a field an
  agent made by naming cells is refused as a named one is.
- **One-cell numbers, declared.** A summary entry that is one cell's own value
  says so (`cellValue: true`: QC metrics' two medians, neighbors' 1st percentile
  recall); the guard's rules (`data-guard.js` `SINGLE_CELL_STATISTICS`) read
  that declaration, never the key's spelling (a table's columns are still
  classified by name). A rule may also null a value at a path when it holds
  (`paths: [{at, when}]`): the median target in `dataset.summary`, in a transform
  step's outcome, and in a computation's `resolved.target_sum`
  (`define-method.js` `medianTargetSum`: a sum other than 10,000 is a median).
- **Words said for their reader.** A step's label and sentence are said once,
  for a person, when it is recorded, and every history text is built from
  them; the median target belongs in its sentence and must not reach an agent
  under the switch. What an agent under the switch is told is said again at
  read time from what the guard lets out, never stored a second way:
  `data-guard.js` `stepAsSent(definition, step)` (the outcome without what is
  withheld, the label and the sentence said again by the action's own
  `describe` and `sentence`), and `history/describe.js` `historyAsSent(history,
  catalog)`, from which every history read for such a reader is built
  (`history.get`, `.step`, `.stale` and the stale reasons that quote a step, also
  in `compute.list` and `compute.result`, `.search`, `.methods`, the report as
  text, and the reports of the moves that replay; `history.diff` and
  `history.verify` ask each domain's owner for its lines `withheld`). The words
  that hold a median target outside a step take `withheld` too
  (`data/expression-words.js` `describeValues`, `transformKeyWords`,
  `transformFormula`; `analysis/shared/result-provenance.js`
  `describeProvenance`, `staleReasons`). The dispatcher's meta carries
  `summariesOnly`, set only by the tool call; the actions that say words for
  their reader are listed once (`SAID_FOR_THE_READER`), and one that ran while
  the switch was turned on is not sent. A name the history makes from a label (an
  agent's branch "Claude: …", "Without …") is made from the label as sent.
- **The instructions** name the Prepare methods and say once that a dataset may
  open with no embedding: nothing is drawn until `compute_umap` makes one,
  computing gene selection, PCA and neighbors first when the file has no latent
  space.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Compute is rows of the Analysis accordion: one a family, and one listing what was computed | Organised and reachable, not bloated, never blocking: compact, one short status line per control, the detail behind an (i) or a click-to-open table, nothing that wraps or truncates | A panel of its own; a dialog a method |
| 2026-11-15 | One list of the analyses makes the accordion's rows, the UI registrations and what `analysis.open` names | Before, the rows were written in three places and a spec held a fourth; the registrations carried page counts, icons and tooltips nothing read (and the counts disagreed with each analysis's own requirements). Nothing a person sees changed: pictures before and after are byte-identical | A list of rows in `main.js` beside the action's enumeration |
| 2026-11-15 | A row that is not an analysis is drawn by a renderer its owner registers | The accordion imports nothing of Compute; a later owner of a row needs no change to it | Compute's rows written into the analyses' module |
| 2026-11-15 | The family rows and Computed are rows of the one accordion, one open at a time, recorded through `analysis.open` / `analysis.close` (page layout since 2026-12-23: {doc}`../33_decisions_actions_domains_and_history`) | A row that opens is a step like any other row's | A second accordion with a state of its own |
| 2026-11-15 | The count in "Computed (n)" is set from outside the row's renderer | A renderer exists only once its row was opened; the header must count while it is closed | A count the row draws for itself |
| 2026-11-15 | The further options of a method stand open under "More options" (a `flat` group) | A schema whose every further option is one group needs no second thing to open | A disclosure inside a disclosure (the first walk needed two clicks to reach "Neighbor graph") |
| 2026-12-23 | How many cells a run takes is a line of its own above the status line, there only while cells are hidden or fewer than the open ones are taken ({ref}`which-cells-a-run-takes`) | The count belongs before a run on a part of the cells, and the status line has no room for it beside the time and what is made first. With every open cell taken and shown it would repeat the view | The count in the status line, cut in a narrow sidebar; a line that is always there |
| 2026-11-15 | The status line holds no array key and no sentence | A key is as long as its author made it and a sentence is longer than the narrowest sidebar: either would wrap or be cut. What a run reads is in the form above the line and in the steps behind its (i) | The price's one-line words in the row (they stay the line of the notification and of an agent's estimate); a refusal that wraps |
| 2026-11-15 | A refusal, a failure and a limit are a short line with the sentence behind the (i), on Run's title and on the line's title | One short status line per control, the detail behind an (i) | A sentence under the form |
| 2026-11-15, 2026-12-22 | Run is as wide as the form, as an analysis's is, and Cancel is laid on its right end, not in the status row | Both kinds of form stand in one accordion; the line, its (i) and a Cancel do not fit 280 pixels together; Run keeps its width and its word its place, and no row below moves, as Cancel comes and goes | A line that is cut off while a run is under way; a Run that narrows for Cancel; a line of its own for Cancel, which moves the rows below |
| 2026-11-15 | A run is read out at its start, its steps and each quarter of its way | A live region that changes five times a second is read out five times a second | `role="status"` on the moving percent |
| 2026-11-15 | A result's row is its name, its method and its state; its cells are in its details | "Leiden clusters · 561,947 cells" beside "out of date" is wider than the narrowest sidebar; a method's title and a state always fit | A second line that wraps on a large dataset; a third line a result |
| 2026-11-15 | A result's buttons are quiet buttons at the row's text size, on one line, Remove at the far end | Three pills wrapped onto a second row; quiet buttons are what a list row's actions are elsewhere (a note's Edit and Remove) | An overflow menu for three actions |
| 2026-11-15 | A result not made yet offers Make in place of Run again | Make computes the values of that result and records nothing; Run again would record a step for the same values; four buttons do not fit | Two buttons that compute the same thing |
| 2026-11-15 | A button of the list dispatches as every control does | A refusal is said once, where the app says refusals | A status line of the list's own |
| 2026-11-15 | Remove asks only when other results were computed from the one removed | Otherwise it removes at once and Undo brings it back | A question before every removal |
| 2026-11-15 | A pushed array's details are not its recipe's rows | A digest is not a person's detail; what it is, how large and who handed it over are. The digests are for the store and for an agent (`compute.result`) | The record's text in the sidebar |
| 2026-11-15 | The control walk (the test that operates every control) operates a draft's control back itself, and knows a chain | A form that is a draft keeps its choice through the history's moves, so a method's Run was never reached; and "one Run computes the missing steps, each as its own history step" is two steps by design: several new steps pass when they follow one another, share one group and as many undos put every domain back | A control listed as unreached; "exactly one step a control" judged against a run that computed its neighbors first |
| 2026-11-15 | The first-class matrix has a fixture of its own (`compute-first-class.h5ad`: the full data-mapping fixture with a stored `uns` record) | The matrix needs a stored twin of every structure, and the full fixture is read by many other tests | Changing a fixture other contracts hold bytes of |
| 2026-12-22 | Run again stays on a result that is ready, and says *Computed already* | What the options left to Automatic read may have changed since (another graph mapped), so the press can compute something; where it cannot, it is answered | Run again only on a result out of date |
| 2026-12-22 | The card of a run that colored the view by a column of a table names the column | Nobody chose it: the pathways' first by name looked like the run's answer | The name only in the Computed row |
| 2026-11-17 | A result with more than one show-action has one "Use ▾" menu | A Prepare result can be a latent space, highly variable genes and colours at once; three buttons on a line is what fits the narrowest sidebar | A button a show-action |
| 2026-11-17 | The first-class matrix's Prepare rows have a fixture of their own (`compute-counts-first-class.h5ad`, the counts fixture with scanpy's stored twin of each Prepare structure), and the spec has a test a fixture | A Compute run on it numbers its keys as on a person's file that already holds QC and PCA | Adding counts to the latent-space fixture |
| 2026-11-17 | The control walk holds the reads a run owns (they name its `owner`), of every kind | It held a run by the reads of a latent space and a graph only, so a Prepare run (the matrix stream, gene families) ran past it; holding by read name would also hold a price's or a plot's reads | Holding by the kind of read |
| 2026-11-18 | A failed price without a refusal is a state of the line ("Could not price this run"), and nothing of the earlier price stays | The line kept the previous price's text, steps, Automatic's resolution and Normalized to after a price failed | Keeping the last price |
| 2026-11-19 | Every status line fits the 192 px a row's line has at 280 px, held by laying out every line the price and the queue can say | The line's rule (words of a known length) was never checked against the room it has: 106 lines ran past it, among them "Needs gene selection and PCA · about 1.8 s" (227 px), "Updates neighbors first · about 59.9 s" (196), "Needs 3 steps first · time not known yet" (207) | A line that names two steps beside a time; a compact remaining time on a run's line (it held the line still for a minute) |
| 2026-11-19 | A stored latent space of no recognized name is offered where Automatic plans PCA, as "Needs PCA or a latent space", the key behind the (i) | Neighbors' Automatic planned gene selection and PCA over a latent space the file already stores (`obsm['X_custom']`), and nothing read the plan's `passedOver`; it also held every obsm array usable by shape, so a file holding only `X_umap` would have been offered its UMAP | "Needs gene selection and PCA, or pick X_custom" (a key as long as its author made it, beside a time, runs past the line) |
| 2026-11-19 | Every callback a row's mount starts (a run's end, a read, a price) does nothing once the mount is gone; a form writes the drafts of the method it was drawn for only | Landing a gene selection took the Prepare row down and drew a new one; the gone mount's Run handler then priced again with the row's method of the moment (PCA, chosen in the new drawing) and stored its destroyed gene-selection form's options as PCA's draft, so every later PCA price and run was refused ("PCA: compute.pca options have no option "flavor"."). It failed 8 of 13 alone walks of the PBMC sample | A wait or a retry around the race in the walk; a guard on one callback |
| 2026-11-19 | A refusal of a run whose row is gone is said as any control's refusal (a notification) | The row that would say it is gone, and the one drawn after it did not run anything | Saying nothing |
| 2026-11-19 | The Computed list draws a row anew only when its own facts change (`rowDrawnFrom`) | Every change of any row released every open panel and drew it again: a QC result's plot of every cell was drawn again at each landing and staling of a chain | A list drawn whole on any change |
| 2026-11-19 | A diagnostic's draws go one at a time: a newer pick stops the read under way, closing the details the last | A superseded or closed draw went on reading whole columns (about 4.5 MB and 100 ms a column at Suo), uncounted | The draw left to finish and its result dropped |
| 2026-12-04 | Opening a row of Compute (a family's form, the Computed list) records no input (`analysis.open` `reading`: none for a row that is not an analysis; since 2026-12-23 none for any row opened in the panel) | It computes nothing, yet its steps recorded the open cells, the mapping, the expression values, the fields, the pages and the coloring: after the embeddings walk on Pancreas both "Opened Neighbors and embeddings" steps were out of date, "Data mapping changed at step 6" and "Active field changed at step 7" | Every row of the panel taking the inputs an analysis's opening takes |
| 2026-11-17 | One control for the six data kinds, one context call a kind | The six differ only in which list they read; one shared call would draw a matrix option with graphs in it until the row learned the kind | One control a kind; one `arrayChoices` |
| 2026-11-17 | Disabled with its reason, not hidden; a ruled-out value held is not rewritten | A flavour that vanished leaves the person wondering where it went; the state a history step or a session holds is put back as it was | Hiding choices |
| 2026-11-17 | The lists live in `candidates.js`, which the resolver calls | The form's context is synchronous and called on every refresh, the resolver asynchronous; pure lists serve both | The form asking the resolver |
| 2026-11-17 | `resolvedChoice` from the price | The kernel's `resolve` is the only rule of what `auto` is, and the price runs it already | A second rule in the form |
| 2026-11-17 | The line's download fact is the passes' fetch, not `downloadBytes` | `downloadBytes` also counts arrays a run is handed from the dataset, which a local file never fetches | "Reads 34 KB" on a local file |
| 2026-11-17 | Normalized to is laid out as the form's segmented options (label and (i) on a line, the control under it) | Beside its label it was cut off and wrapped at 280 px | A one-line seat |
| 2026-11-17 | The thresholds table's columns are `group, metric, cells, median, mad, lower, upper`; the mitochondrial logit is in the table, not drawn; seurat_v3's diagnostic has no trend | A per-metric flag count or a drawn logit would compute the program's comparison a second time (exporting it would move every kept QC flags result); the record keeps no fit | A second implementation of the rule |
| 2026-11-17 | A long table is drawn in chunks of 250 rows | Every gene is listed; the page is not held | A truncated table |
| 2026-11-17 | Table columns are classified for the data guard by name, at run time; the contract fails a summary read whose result holds a table with no column rule | A diagnostic's columns depend on the flavour and the data, so no schema names them | A declaration a column |
| 2026-11-17 | A count is not named like a statistic (QC flags' `no_deviation`, not `mad_zero`) | The name rule would have withheld a count as one cell's value | Exceptions to the name rule |
| 2026-11-17 | Options whose words no call depends on carry them in the packages' help (`x-doc`), not in the tool (PCA's `n_comps`, gene selection's `flavor`) | The tools measured 18,816 characters against a projection of about 17,700; the run caps the components and the recipe records the flavour | Words a call never needs, sent every turn |
| 2026-11-17 | The tools' ceiling is the measured 18,633 characters | Raised on purpose, by what this wave measured | A ceiling with slack |
| 2026-11-18 | A one-cell number is withheld from every text an agent reads under the switch by saying the text again at read time from the guarded summary (`stepAsSent`, `historyAsSent`), not by storing a second, guarded label | The methods text Python and R write is the recorded label, and the methods must say the number every value was scaled to; every read already takes a history, so one view covers them all and a read added later is covered by building it from the view; the guard can null whole words, never a number inside a sentence | Labels without the number; a label function threaded through every read |
| 2026-11-18 | A summary's one-cell numbers are declared (`cellValue`), and a path rule nulls the median target | The guard read the key's spelling; a median target lives at paths no key name says | Rules by key name |
| 2026-11-19 | A diagnostic reads what it declares and nothing else; a plot of points declares its `axes` | The builders read literal roles and kept their own table of each gene plot's axes (`GENE_PLOTS`), and drifted from the declarations: seurat_v3 and Pearson residuals read `highly_variable_rank`, batched recipes `nbatches`, none declared; PCA's elbow is a summary number its declaration did not name. A declaration that falls behind its builder now fails at once, and the contract draws every diagnostic for every recipe of the grid and every flavour from reads that answer only what is declared | The roles listed again beside each builder; axes guessed from the order of `reads` |
| 2026-11-19 | A scatter with the point layer hands Plotly no point, and the layer lays out, colors and indexes every marker on its raster worker | Drawing QC metrics' Total counts against genes at Suo's 561,947 cells held the page's thread 466 to 589 ms in one task: Plotly's calc made a record a point and colored each, and the layer took each point's pixel and a string key a point on this thread | Plotly's calc in a worker; a sample of the points; the scatter's calc patched to skip its records (more of the bundle patched, the hover still needing records) |
| 2026-11-19 | The ranges are found on the page's thread in one pass over the typed values | 3.9 ms at 561,947 points and 13 ms at 2,000,000 (Node, load 4): within a frame, where a worker's round trip would copy the arrays once more before Plotly lays its axes out | A worker request before the draw |
| 2026-11-19 | A diagnostic's medians and MADs are selected on an analysis worker; columns handed as read | The distributions table selected two medians a column on the page's thread (55 to 65 ms at Suo), and every builder copied each column twice or more | Selection on the page in slices |
| 2026-11-19 | A diagnostic's CSV is the app's one CSV rule | `tableCsv` restated the quoting and wrote `NaN` and `Infinity` | Its own rule |
| 2026-11-19 | Generic Compute code reads a method's declaration, never its name (`cellTotals`, the obsm input from a result, the first method that writes a layout) | `CELL_TOTALS = {method: 'qc-metrics'}`, `other.method === 'neighbors'` and `EMBEDDING_METHOD = 'umap'` would each leave out a second method that sums totals, reads the components or writes a layout | Names kept with a test that lists them |
| 2026-11-19 | A diagnostic's preview is as wide as the panel at every sidebar width; the bar plot's line axis keeps its room with Plotly's `automargin`, its title and ticks in the theme's tokens | At 280 px the preview was drawn 260 px wide in about 215 px and scrolled, PCA's cumulative axis off the side | A least width kept with a scroll |
| 2026-12-23 | What a run makes first is said "First …" ("First gene selection · about 13 s", "First 3 steps", "First PCA, or a latent space"), on the line and in the price's words; "Needs …" is only what a person has to choose | One word said both: BBKNN's "Needs a batch field" with Run off, and beside it ComBat's "Needs gene selection · about 13 s" with Run on, after which a person looked for a gene selection to make | "Makes gene selection first" (longer than the room beside a time) |
| 2026-12-23 | A status line writes a time as the line of a run under way does ("~12 s"), and a method whose title is too wide there has a title for the line (`lineTitle`: "Neighbor change" for Neighborhood change); what is read out and the line's own title say the full one | "Needs tissue neighbors · about 1 min" (195 px) and five titles beside a share and a time (194 to 220 px) ran past the 192 px | Shorter names everywhere (a person knows these methods by them); a line that wraps or is cut |

### Measurements that justify it

**The rows' states** are walked by `compute-rows.spec` on a 300-cell file
and held, at the sidebar's narrowest (280 px) and widest (560 px) widths, in
three engines, to: no one-line part wider than its box or on two lines, no
row of controls on two rows or running out of its row, nothing outside the
sidebar (`tests/browser/helpers/walk.mjs` `lookAt`, the one walk helper of
the browser specs, which takes its pictures before it asserts, so a state
that breaks the rule leaves its picture; a look changes no state while the
history reads one: it starts once every change asked is recorded and waits
again once its own are put back, and it moves the pointer off the page first).
The family row's
states: priced, "First neighbors", refused, running with percent, queued,
cancelled, failed; the Computed list's: empty, ready, queue, out of date,
input changed, not made, pushed, details; a result held back by Show when
done (its row with Show first, and the card, whose Show is pressed from the
keyboard and described by the card's words), and a lasso drawn and not let
go while a result asked with Show lands (the gesture stays under way, the
view and the mapped graph are unchanged, Show is offered). With
`CELLUCID_WALK_DIR` set the walk saves a picture of each state at both
widths in the light and the dark theme, in a folder per test
(`<engine>/<spec>-<line>-<title>/`); the late interface was looked at in
about 75 such pictures in three engines, on 2026-11-16. The line is read out 5 times for 101 shares of a run in the
contract, and at most 12 times in the browser.

**The first-class matrix** (`compute-first-class*.spec`, three spec files over one walks module, a test a computation, three engines; {ref}`compute-record-trajectory-structures`)
holds, for each structure a method writes, that the same actions answer the
same way for a stored twin and the computed element:

| Structure | Walked |
| --- | --- |
| `obs.labels` | listed, counted, color, filter, rename, summary, undo and redo, Marker genes and Composition kept across other clusters under the key, a re-read of the cells, a session, a saved AnnData |
| `obsm.embedding` | enabled, shown, undo and redo, a figure, a re-read, a session, a saved AnnData |
| `obsp.connectivities` | mapped, read by a method, edges drawn, a re-read, a session, a saved AnnData |
| `obsp.distances` | mapping it is refused for both twins alike; a session, a saved AnnData |
| `uns.record` | read as a neighbors record against the stored one; listed by its result; a re-read; a saved AnnData |
| `obs.numbers` | listed continuous, color, a visible range (the cells it shows are those a summary within the range counts, and its reset shows every cell), summarized by another field, a session, a saved AnnData |
| `obs.counts` | listed continuous, color, a session, a saved AnnData |
| `obs.flags` | listed, color, filter, a highlight page made from its flagged value, a session, a saved AnnData |
| `var.numbers` | mapping it as highly variable genes is refused for both twins alike; a session, a saved AnnData |
| `var.selection` | mapped as highly variable genes; Marker genes with "Only genes in: Highly variable" tests only the genes it marks, and the run goes out of date when another selection is computed under the key; its gene plot, the stored twin's drawn from the file's columns (`readVarColumn`); a session, a saved AnnData |
| `var.selection` on a raw-mapped file | a highly variable candidate of `raw.var`, and mapped; a session and a saved AnnData |
| `var.flags` | mapped as highly variable genes, a session, a saved AnnData |
| `obsm.latent` | mapped as the latent space; the latent outlier filter hides as many cells of each category in either space and shows them again; neighbors computed in it; its first two columns enabled from Data mapping and shown in a view, every cell placed; a session, a saved AnnData |
| `varm.loadings` | listed by its result; a session (the reopened dataset saved again holds it as it holds the stored one); a saved AnnData |
| `layers.corrected` | mapped as the expression matrix, a gene colored by it; listed by its result, whose menu maps it; a re-read; a session; a saved AnnData, and both packages' copies |
| `layers.normalized` | shown as the proteins' values, a protein colored by it beside the genes and mapped; listed by its result, whose menu shows the proteins so; a re-read; a session; a saved MuData, and both packages' copies |
| `uns.decomposition` | read as a decomposition record; the variance plot drawn from it through `diagnosticOf` (for the computed twin, the plot the Computed details draw is that plot); listed by its result; a saved AnnData |

It compares answers in forms that do not depend on values (a stored
clustering and a computed one hold other clusters); the reader's contract
holds values against stored twins. The spec has three tests, one a fixture
(`FIRST_CLASS_FIXTURES`: the latent-space rows, the Prepare rows, a raw-mapped
row; `compute-counts-raw.h5ad` stores the `seurat` selection of its genes in
`raw.var['highly_variable']`, so the computed one there is
`highly_variable_2`), and the two Prepare-style tests share one runner
(`walkOnce`). Every walk runs and must pass. There is no mark for a walk the
app cannot do yet: a mark hid every other failure behind the one it named (the
gene plot's walk had stopped finding its diagnostic once diagnostics declared
the genes they rank, and the mark kept that from being seen), so a walk that
cannot pass is a defect of the app, fixed at its cause. The diagnostic walks
draw through `diagnosticOf`, the entry the Computed details use, and find the
diagnostic that reads a selection by its declared `elements` and the genes it
ranks (`reads.ranked`), reading a table's flag column by the element's own key
(`highly_variable_2` for a computed twin). A session of recipes is
made before it is saved: the copy writes no recipe, so the `varm.loadings`
session walk saves the reopened dataset after Make, as a person would.

**The control walk** of Compute's rows alone: 117 controls, 90 change
nothing, 19 make a step, 5 links are left out, 3 are unreached (the three
Cancel buttons, each of which exists only while a run is under way; the
rows' spec presses them by pointer and from the keyboard).

**An agent's walk**: one test runs the tools `compute_price`,
`compute_leiden` with nothing mapped, `compute_list`, `compute_result`,
`field_categories`, `view_picture` before and after, and `compute_remove`
(refused naming the dependant, then removed with it), in three engines.

**While a layout of the 561,947-cell dataset runs**
(`compute-never-blocking.spec`): with a UMAP of every cell under way (900
epochs on 8 workers) the walk opens another row, colors the view by another
field, takes that back, queues Leiden behind the layout and cancels it.
Every one answers while the layout runs and the row's line keeps moving; the
layout lands without changing what the view shows (Show when done off), and
Leiden with Show when done on colors the view. The spec draws on the
machine's GPU and opens the app as a deployed site, as a person's browser
gets it, and holds each of those actions to a longest frame of 100 ms and
the frame rule to its count. On the code as it is, an action during the run
costs what it costs at rest in every engine: on the deployed page 17 ms in
Chromium, 17 to 18 ms in Firefox, 18 to 49 ms in WebKit (Undo the longest),
with the run to its landing at 17, 67 and 42 ms; the tables, and the same
walk on the page's sources, are in {ref}`compute-record-frames`.

The first walk ran in Chromium as the suite launches it (shared memory, load
14 to 18, the layout under way for 94 s, the row's line taking 123 to 126
values) and reported the page's longest frame by what was being done, in two
runs (ms):

| | first run | second run | with nothing running (second run) |
| --- | --- | --- | --- |
| the run alone | 33 | 300 | |
| opening another row | 317 | 300 | |
| coloring by a field | 1,700 | 17 | 17 |
| Undo | 2,233 | 2,550 | 300 |
| queueing a second method | 1,483 | 33 | |
| cancelling the waiting one | 17 | 2,067 | |
| the run to its landing | 1,333 | 2,283 | |

None of these was the product's. They are frames of a page whose WebGL is
drawn on the CPU: the suite launches Chromium without the machine's GPU, and
a frame of every cell of this dataset holds the page's thread 265 to 288 ms
there with nothing running. Undo is the one that repeats (about eight times
its own cost while the layout holds every core). The others are the
coloring's and the Undo's frames counted under the next thing done (the walk
changed its label when an action answered, before the frame the action asked
for was drawn) and the walk's own looks (a resized sidebar's last frames; a
retrying assertion's script in the page). The spec was rewritten for each of
the three ({ref}`compute-record-frames`,
{doc}`../38_decisions_testing_and_hosted_runners/02_waiting_and_fixed_device`).

#### The Prepare row, diagnostics and the agents

**The price a Prepare form asks on every change** (Chromium, Suo served from
this machine, first ask then 30 more; load 8.8–9.0): QC metrics first 357 ms,
then a median of 8.3 ms (90th percentile 12.3 ms, one of 30 at 630 ms); QC flags
7.7 ms; gene selection 7.1 ms; PCA with gene selection first 14.0 ms. The first
price of an opening waits for the matrix's facts (84 ms, then held), the keys the
file stores (272 ms, once an opening) and the computed store's first filing of
the opening (632 ms).

**The first diagnostic's open** (QC metrics' 561,947-value histogram at 260 ×
180): Plotly's load 230 ms, the diagnostic read and built 63 ms, drawn 57 ms;
again with Plotly loaded 49 + 13 ms. `compute.result` with its tables 61 ms. The
plot panel added no measurable time to the analyses (every difference within the
spread of five runs); a scatter of 562,000 points drawn as one image costs 632
ms (890 with a continuous colour), what the density path took to draw a 500-point
sample.

**A diagnostic of every cell** (2026-11-19, Chromium; QC metrics' scatter
`counts-genes-mt` at 561,947 cells drawn by the scatter plot type with the
point layer in a 900 × 600 host): before, one long task each draw (545, 531,
466 ms; frames blocking 497, 484, 419 ms) and 931 to 985 ms to the image (load
2.6 to 2.9); after, warm, no long task and 489 to 619 ms to the image (load 4
to 8.2); the first draw of that size in a page one task of 67 ms (the new code's
first compilation). Opening a QC metrics result's details at Suo, choosing
another metric, then Total counts against genes, with QC flags landing beside
the open details (`compute-never-blocking.spec`, alone, on the GPU): no task
over 50 ms. The scatter step had one task of 62 to 78 ms, which was the page's
`:has()` selectors restyling about 146 elements for each label Plotly measured
({doc}`../35_decisions_interface`); after, the step's longest task 36 to 39 ms. The
plotting library's first plot of a page evaluates the vendored bundle once
(about 50 ms in one task) whatever it draws.

**The agents' tools** (counts of the generated list; no timing):

| Tool | Projected | Measured | After two options' words moved |
| --- | --- | --- | --- |
| `compute_qc_metrics` | about 1,450 | 1,556 | 1,556 |
| `compute_qc_flags` | about 1,500 | 1,711 | 1,711 |
| `compute_highly_variable_genes` | about 1,950 | 2,193 | 2,119 |
| `compute_pca` | about 1,650 | 1,925 | 1,816 |
| `compute_price` | +66 | 1,342 | 1,342 |
| `compute_result` | +95 | 952 | 952 |
| Compute's tools | about 17,700 | 18,816 | 18,633 |
| The whole list | about 228,800 | 230,450 | 230,267 |

Compute's tools went from 11,327 characters at the end of wave 0 to 18,633, 8.80
% over the other 189 tools (an agent's request carries about 7,300 characters,
roughly 1,800 tokens, more). The tools are larger than projected mostly because
each carries the shared `cells` schema (about 370 characters) and the generated
description says every key a method writes. The instructions grew by 358
characters on each surface.

### Tried and reverted

| What | Why it went |
| --- | --- |
| An "Advanced" disclosure inside "More options" | Two clicks to reach an option |
| A refusal as a sentence in the status line | It wrapped onto three lines at 280 px |
| Cancel in the status row | With the (i) the row was wider than the narrowest sidebar |
| Method, cells and state on a result's second line | Wider than the narrowest sidebar from about 100,000 cells with any state but "ready" |
| Name and state on one line of a result's row | WebKit cut a long key off there |
| A neighbors result named by its first output (`obsp/…distances`) | A person thinks of it as the neighbor graph: a result is named by the element that lands |
| Following the history with `history.on(event, …)` | The history has `subscribe`; the list never heard a step, so a result that went out of date said "ready" until something else redrew it |
| Comparing the stored and the computed twin by value in the browser | A stored clustering and a computed one hold other clusters |
| The walk remembering the option a select chose, to reach a draft's Run | Five more controls became unreached; the walk operates a draft's control back itself |
| Reusing `arrayChoices` for the new kinds | A row that did not offer a kind drew another kind's arrays silently |
| The reason of a disabled select choice in a second line beside the select | The option's label carries it to the eye and to a screen reader |
| Classifying a method's summary numbers by a declaration | The tables cannot be declared, so a second rule would stand beside the name rule |
| Shortening the words of data-chosen options to reach 18,000 | They say what null reads, which a call depends on |

### Known limits and open items

- **`compute-never-blocking.spec` needs a machine with a GPU** (it refuses
  a software renderer) and the 561,947-cell dataset beside the checkout, so
  no hosted runner runs it; it runs at the end of a larger change with
  nothing else heavy beside it.
- **A stored column of an `.h5ad` says no category count before it is
  read**, where a computed clustering does ({ref}`compute-record-mounted`);
  the matrix compares the twins' counts once both are read.
- **The control walk walks Compute's rows when its Analysis part is walked
  whole**; alone they are walked with `CELLUCID_CONTROL_WALK_KEYS`. The
  rule that puts a draft's control back and the chain's judgement apply to
  every part of the walk; the other parts were not run again after them by
  the change that added them.
- **The Show walk failed once in six runs in WebKit** (load 39): a click
  pressed on the Computed row's header right after Run was released on
  another element, because the Analysis panel had grown from 542 to 559 px
  in between. In Chromium the Clustering row changes by 0.3 px around a run
  (its status line arriving); what grows 17 px was not found. Three reruns
  passed.
- **The status line's words are not held by a test** (no test pins prose);
  its states and that it stays one line are. A run's phase says "Reading
  <key>" (`run.js`), so it is behind the (i), not on the one-line status. The
  compact time left says "~1 h" from 59 min 30 s to an hour.
- **No page of the app draws a stored gene selection's plot yet**: the read is
  there for the figure cards, and the first-class walk draws it through the
  diagnostics' own builder.
- **A row is still taken down and drawn anew when the gene list changes**
  (another matrix, gene names, modality or log1p): what it computed from is of
  the earlier list. A run under way then goes on; its result lands, and the row
  drawn anew shows the queue's line and prices from the drafts the row kept.
- **`analytics/controls.js` and `analytics/schema.js` still list the
  analyses by hand**: an allowlist by design.

#### The Prepare row, diagnostics and the agents

- The first price of an opening waits for the computed store's first filing
  (about 0.6 s on Suo); the fix is the store's (file it when the reader opens the
  dataset, or answer `record` from the catalog before the folder is held).
- A chip of a gene family no gene matches is counted 0 but not disabled: QC
  metrics' `qc_vars` choices declare no `unusable`.
- While a ruled-out flag is held, turning another flag on is refused; the status
  line says why, and the person turns the ruled-out flag off first.
- The table-column rule is by name: a future diagnostic whose column is one
  cell's value must be named as one (`min`, `max`, `median`, `mad`, `lower`,
  `upper`, a quantile).
- Journal entries' labels ("Deleted step 9 "…"") are recorded from the
  person's label; they reach no agent's result (a move answers with the entry's
  id).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The accordion's rows, the renderer seam | `app/analysis/options/analysis-modes.js`, `analysis-rows.js`, `app/analysis/ui/analysis-types/factories.js`, `app/analysis/comparison-module.js` (`registerRowRenderer`, `provideRowCount`), `app/analysis/actions.js` | `analysis-single-type-registry-contract`, `analysis-session-results-contract`, browser `analysis-accordion-rows.spec` |
| Compute's sections and what draws them | `app/compute/rows.js`, `app/compute/ui/install.js`, `family-row.js` (`whileMounted`, `formOf`, `priceLine`), `computed-list.js` (`rowDrawnFrom`, `diagnosticDraws`), `app/compute/candidates.js`; `assets/css/components/_analysis.css` | browser `compute-rows.spec` ("Prepare's steps run one after another from its row…": each landing leaves the row open and drawn as it was, each next method priced and run with its own options; "a row drawn anew while its run is under way…"; the failed price), `compute-status-line.spec` (every line at 280 px), `ui-reachability.spec`; `first-view-gene-names-contract` (the analyses reset when the genes change, and kept when only the highly variable genes do) |
| The form's controls for `cells`, `latent`, `graph` | `app/analysis/ui/components/render-options-form.js`, `option-schema.js` | `analysis-options-schema-contract`, browser `compute-rows.spec` |
| Tips | `app/compute/methods/index.js` (`methodTips`), `app/ui/components/info-tips.js` | `info-tips-contract`, `compute-methods-contract` |
| First class | `tests/browser/helpers/compute-first-class.mjs` (`FIRST_CLASS_MATRIX`), `compute-first-class-walks.mjs` | browser `compute-first-class*.spec`; `compute-methods-contract` (a row for each structure) |
| While a run is under way | | browser `compute-never-blocking.spec`; the control walk (`tests/browser/helpers/control-walk.mjs`) |
| The form's controls | `app/analysis/ui/components/render-options-form.js`, `option-schema.js` | `analysis-options-schema-contract`, browser `compute-option-kinds.spec` |
| The row, the lists, the line | `app/compute/ui/family-row.js`, `app/compute/candidates.js`, `app/compute/price.js` | `compute-run-contract`, browser `compute-rows.spec` |
| Diagnostics | `app/compute/diagnostics.js` (`diagnosticOf`, `DIAGNOSTIC_BUILDERS`, `rankedGenes`), `app/compute/diagnostic-marks.js` (`diagnosticsOf`, `DIAGNOSTIC_MARKS`), `app/compute/ui/computed-list.js`, `app/analysis/ui/components/plot-panel.js`, `app/analysis/ui/components/modal.js` (`offerPanes`), `app/analysis/plots/point-layer.js`, `point-layout.js` (`scatterExtent`, `plotlyScaleColor`, `hoverIndex`), `point-raster-worker.js` | `compute-diagnostics-contract` (every diagnostic of every recipe and flavour from reads that answer only what is declared), `plot-panel-contract`, `plot-types-contract` (each plot type with no drawing option against the figures `main`'s plot types drew, `tests/fixtures/plot-figures.json`), `plotly-point-layer-contract`, browser `compute-rows.spec`, `compute-never-blocking.spec` (opening, a metric and a landing beside the open details hold no task over 50 ms at Suo) |
| The agents | `app/agent/bridge/data-guard.js` (`SINGLE_CELL_STATISTICS`, `stepAsSent`, `SAID_FOR_THE_READER`), `app/history/describe.js` (`historyAsSent`), `app/agent/bridge/mcp-tools.js`, `app/agent/instructions.js` | `compute-tools-budget`, `agent-data-guard` (every history read, the search, the diff, the methods text, the report and a replay's report send none of the withheld numbers under the switch and hold them with it off), browser `expression-values.spec` (a median target read through the tool call), `compute-rows.spec` |
