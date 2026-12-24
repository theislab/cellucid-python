# Extension point: add an analysis mode

This guide explains how to extend Cellucid’s **Analysis** subsystem.

There are multiple “kinds” of analysis extensions; pick the right one before you start:

1) Add a **new analysis UI mode** (new accordion “type” like Quick/Detailed/etc.)
2) Add a **new plot type**
3) Add a **new compute operation / stat test**

## Prerequisites

Read first:
- {doc}`11_analysis_architecture`

Then decide what you’re actually adding.

---

## Option A: Add a new analysis UI mode (most common)

### Step A1: Create a new UI factory

Add a new file under:
- `cellucid/assets/js/app/analysis/ui/analysis-types/`

The factory should return an object that follows the expected UI interface.
At minimum, analysis UIs typically implement:
- `onPageSelectionChange(pageIds)`
- `destroy()` (strongly recommended)

### Step A2: List it once

An analysis is one entry of `ANALYSIS_MODES` in:
- `cellucid/assets/js/app/analysis/options/analysis-modes.js`

The entry holds:

- `id`: the panel's mode key (stable: a saved state names it)
- `name`: what actions, agents and notebooks call it (`analysis.open`, `analysis.<name>.set`)
- `title`: its row's header, and its window's title
- `section`: the section of the accordion its row stands in (`genes`, `cells` or `explore`; the sections and their headings are in `options/analysis-rows.js`)
- `tip`: the entry of `cellucid/assets/js/app/ui/components/info-tips.js` its (i) opens
- `options`: its options schema (Step A3b), or `null` for an analysis that follows its settings, with no form
- `draws`, of an analysis with options: what it draws, in the words people ask for a plot by ("a volcano plot of …"). Its `set` action says it, and an agent's search for a plot finds the analysis by it
- `shows`, only for an analysis that draws what a Compute method keeps: the method's id (Communication: `liana`; Genome heatmap: `copy-number`). Such an analysis has options and no Run (`runsItself`), and keeps no result: it reads the kept one when it is opened, set, or told of another. The method's results then offer **Show**, which opens it on them (`app/compute/landing.js` `showActions`). Its UI extends `ui/analysis-types/base/computed-result-analysis.js`, which follows the results; what reads them is made by `app/compute/table-reads.js`

Then add its factory, by `id`, to the map in:
- `cellucid/assets/js/app/analysis/ui/analysis-types/factories.js`

An analysis that is listed and has no factory is refused by name when the
panel starts, so its row never opens on nothing.

### Step A3: What follows from the entry

Nothing else lists the analyses:

- **The row.** `analysisRows()` (`options/analysis-rows.js`) groups the
  entries into the accordion's sections, a section's rows in the order of
  the entries, and `ComparisonModule` (`comparison-module.js`) draws them:
  the header, the (i), the copy-to-window button and the region the UI is
  made in. There is no markup to add.
- **The UI.** `ComparisonModule` registers every entry with the UI manager
  (`ui/analysis-ui-manager.js`) under its `id`, with its `title` and its
  factory; the floating windows are made from the same registration. A
  callback only the panel's own instance takes (Detailed's `onConfigChange`)
  is given there, in `_registerAnalysisTypes()`.
- **The actions.** `analysis.open` names every row of the accordion, and the
  actions that take an analysis name every entry
  (`cellucid/assets/js/app/actions/definitions/analysis.js`). The action
  catalog changes with the list: regenerate it
  (`node scripts/generate-action-catalog.mjs`) and what the Python and R
  packages build from it; {doc}`29_action_layer_domains_and_history` says
  when an action's version moves.

**What its result says.** A mode says its shown result through one call,
`_showResultSummary({text, tone, facts, actions})` (`ui/base-analysis-ui.js`):
`text` a few words of a known length that fit the 280 px sidebar ("23 groups vs
the rest"), `tone` the most pressing of what the run decided, `facts` one
label and sentence each for the line's (i), `actions` the buttons that act on
the result. The base puts it on the result line under Run beside out of date,
a first pass, the cells used and how the open cells were chosen; a mode draws
no chip or line of its own. A pane of its expanded view with nothing to say is
left empty, never given a placeholder sentence, and the view does not offer it.

**When it has no Run.** An analysis that draws as it is set extends
`FollowingAnalysisUI` (`ui/analysis-types/base/following-analysis.js`) and says
what it `follows` and which choice of `cells` its settings make in its entry of
`ANALYSIS_MODES`. The base gives it the rule of the visible cells, *of other cells
than are shown* and **Draw again**, and its actions what they say of the cells
drawn; there is nothing to add for them.

**What it says when it has no result.** Why Run is off (`_getRunBlocker`) and
why a run failed begin with a sentence of a few words that names nothing of the
data ("Too few samples."): it is all that the line above Run and a failed run's
card show in the narrowest sidebar. What it lacks, with names and numbers, and
which option to change follow it, behind the (i). A run that finds the data can
give no result throws `runRefusal(code, facts)`, its words beside the others in
`cellucid/assets/js/app/analysis/shared/run-refusals.js`. Say what a person
chooses of the new analysis in one line of `CHOSEN` in
`tests/analysis-awkward-data.test.mjs`, which asks for it: the analysis is then
run on data without values, of one value, of one group and of one cell.

The optional usage analytics count only what they list by name: to count the
openings of a new analysis, add its header's id (`analysis-header-<id>`) to
`CLICK_CONTROLS` in `cellucid/assets/js/analytics/controls.js` and its value
to `FEATURES.analysis` in `cellucid/assets/js/analytics/schema.js`.

Code pointers:
- the rows: `cellucid/assets/js/app/analysis/options/analysis-rows.js`
- UI manager contract: `cellucid/assets/js/app/analysis/ui/analysis-ui-manager.js`
- held by `tests/analysis-single-type-registry-contract.test.mjs` (the rows,
  the factories, what `analysis.open` names) and
  `tests/browser/analysis-controls-accessibility.spec.mjs` (what is drawn)

### A row that is not an analysis

The accordion can hold rows that are no analyses: given the method families
(`analysisRows({families, computedTip})`), a **Compute** section follows the
analyses, with one row a family and then the row **Computed**. Such a row has
the same header, (i) and open state as an analysis (one row open at a time;
opened and closed through `analysis.open` and `analysis.close`; the open row
of the `layout` state domain) and no window. What it shows is drawn by a
renderer: `ComparisonModule.registerRowRenderer(rowId, {mount(container),
shown(inSight), unmount()})`. `mount` fills the row's region when the row
first opens, `shown` says when it opens and closes after that, and `unmount`
lets go of what was drawn when the open dataset is replaced or the panel
leaves. The page gives the panel its rows
(`createComparisonModule({rows})`); without them the accordion holds the
analyses alone.

Compute's rows are that seam in use. `app/compute/rows.js` builds the sections
once (`ACCORDION_SECTIONS`: the analyses, a row a method family that has a
method, then Computed) for the page and for `analysis.open`, whose
enumeration is those rows' names. `app/compute/ui/install.js` registers what
draws them: `ui/family-row.js` (a family's Method select, its options from
`renderOptionsForm`, one status line from `compute.priceRun` and the queue,
Run) and `ui/computed-list.js` (the queue, a row a result, its details and
buttons). A row's header can say how many things it holds
(`ComparisonModule.provideRowCount(rowId, count)`: "Computed (3)"); it is
told from outside the renderer, which exists only once its row was opened, and
asked again when another dataset is shown. A
method family gains its row with its first method: its title and its (i) tip
are in `METHOD_FAMILIES` (`app/compute/methods/define-method.js`). A method's own
tip opens from the (i) beside **Method**, or from the row's while it is the
family's only one (`familiesWithMethods`).

### Step A3b: Declare its settings once

Every setting of a mode is one entry of its options schema under
`cellucid/assets/js/app/analysis/options/` (`option-schema.js` defines the
entry: `key`, `kind`, `label`, `tip`, `group`, `default`, …; for example
`marker-options.js`, `de-options.js`). The form is rendered from the schema
(`render-options-form.js`, used by `ui/analysis-types/base/form-based-analysis.js`),
the mode's `analysis.<mode>.set` action takes it as its parameters (one per
option, typed by its kind, with no code of its own), the `analysis` state
domain, and so every history step and session, holds the record it
validates, and each `tip` names an entry of
`cellucid/assets/js/app/ui/components/info-tips.js`. The user guide's options
table is held to the schema by `tests/analysis-options-schema-contract.test.mjs`,
so a new or changed setting updates the matching `h_analysis` page in the same
change.

An agent sees each option as a parameter described by its `label`. Where the
label and the values do not say what a choice does, or the values come from
the data (a cell scope's `all`, `visible`, `page:<page name>`; a sample field
that makes the test pseudobulk), give the entry `means`: a short phrase
appended to the description. It is sent with every call an agent makes, so
add it only where it earns that.

### Step A3c: Say how a result was computed

A mode with a Run button implements `_resultTable(result, top)`, what an
agent reads (`analysis.result`, and the head a run answers it with): the top rows, their columns and, as
`about`, how the result was computed as the expanded view's statistics say
it: the groups and their cells, the test and correction, the expression
matrix, what the rows are (the `about` properties are declared in
`actions/definitions/analysis.js`; null when the mode has nothing to say). An
agent without it guessed that values were raw counts from their being whole
numbers, and could not weigh a marker without its group's size.

What a person has to know before trusting the result is not written there. It is a
fact of the result's line (`_resultSay`) with a `tone`: `warning`, which turns the
line amber, or `info`, which leaves it gray. The line takes the color of its most pressing fact, and the
base form puts every fact with a tone into `about.cautions`, in the words of the
page. A fact without a tone is a description and stays on the page; say it to
agents in `about` where they need it.
`tests/analysis-session-results-contract.test.mjs` runs every mode with a result
that has a caution and one that has none, and fails for a mode it has no result of.

### Step A3d: Say which code decides its numbers

A result a mode keeps says which version of the mode made it
({ref}`compute-record-analysis-code`). Put what tests, sums and corrects, and what
picks the cells and values, in modules that import no interface and hold no
sentence (a run that cannot go on answers a code, and the module that asked says
it), and list them under the mode's name in `ANALYSIS_RUNS`
(`cellucid/scripts/kept-code-fingerprints.mjs`). The base form does the rest: the
record, the reason under the result, the word in a file.
`tests/kept-code-fingerprints-contract.test.mjs` names a mode with a result and no
entry, and any module its form imports that no fingerprint covers.

### Step A4: Wire data access through `DataLayer`

Do not read raw `DataState` internals from the UI directly.
Use:
- `cellucid/assets/js/app/analysis/data/data-layer.js`

This ensures:
- consistent missing-value handling
- consistent caching
- consistent page/highlight semantics

### Step A5: Implement cleanup (mandatory for large additions)

If your UI creates:
- Plotly plots
- WebGL resources
- large cached arrays

…you must provide a cleanup path:
- call `purgePlot(...)` when replacing plots
- stop counting a cache you registered with the memory model (`registerResidentHolder` returns the unregister)
- clear timers and event listeners

Memory model:
- `cellucid/assets/js/data/memory-budget.js`

---

## Option B: Add a new plot type

A plot type is one module of `cellucid/assets/js/app/analysis/plots/types/`,
which registers its definition as it is imported and exports it as its default.

Steps:
1) Add your plot module under `analysis/plots/types/`.
2) Register its definition (`PlotRegistry.register`; see the existing plot type
   files). It says what one of its marks stands for (`marks`: `'cells'` or
   `'groups'`), which the agents' data guard reads.
3) List it in `analysis/plots/types/index.js`: its import and its place in
   `PLOT_TYPES`, which is the order the panel offers the types in. The panel and
   a picture taken off the page both read that list, so nothing else imports the
   module. `tests/plot-marks-contract.test.mjs` fails while a registered type is
   not listed, or does not say its marks.
4) Add UI affordances if users need to choose it.

Remember:
- Plotly theming requires resolved colors (see `analysis/shared/plot-theme.js`).

---

## Option C: Add a compute operation / stat test

This is the deepest extension point and the easiest to get wrong.

Steps (high level):
1) Define the operation metadata in:
   - `analysis/operations/operations.js`
2) Implement the handler in:
   - `analysis/operations/operation-handlers.js` (or a specialized module)
3) Decide where it can run:
   - Worker-capable, CPU-capable, or both?
4) Add validation for payload schemas (avoid silent corruption).
5) Update UI factories to use the new operation through the compute manager.

Stat tests typically live under:
- `analysis/stats/statistical-tests.js`

---

(adding-a-compute-method)=
## Option D: Add a Compute method

A Compute method calculates new data and adds it to the dataset, from QC
metrics to a trajectory: {doc}`../h_analysis/14_compute_methods`, and every
method with its options in {doc}`../h_analysis/15_compute_method_reference`
(generated from the method registry). It is not an
analysis mode: it has no UI factory and no result panel. A method is declared
once, and its form, its action (so its agent tool, its Python method and its
R function), its kept results, its page of the docs and its place in the data
guard follow from the declaration. Why Compute is built this way is
{doc}`40_decisions_compute/index`.

A method is these places, in this order:

1. **Its programs**, if it needs a kernel no method has yet: one file in
   `numerics/programs/` and one line in `numerics/programs/index.js`
   (`numerics/engine/README.md`, "Writing a program"). A program that reads
   the expression matrix uses `numerics/pass/` (`pass/README.md`): its shape
   and its stream are `pass/stream.js`'s (`streamShape`, `streamBuffers`), it
   finds its grain or gene unit of a block there and in `pass/grain.js`, and
   it sums in the pass's orders. `numerics/programs/matrix-totals.js` is the
   smallest such program, by cells and by genes. A value every later
   traversal of a resident stream reads is made once, in place over the
   block's `val`, by a phase that overwrites it (`overwrites`;
   `pca-krylov.js` `values`); the shape's `resident` says when. Every phase
   names the scratch it uses and the most one call sends (`scratch`, `sends`),
   makes nothing in its units or its declarations (a unit reads its ranges as
   numbers, tells its writes, reads and tiles to the sink it is handed, and
   runs a long piece of work in steps; `numerics/engine/README.md`, rule 9),
   and says what each unit reads of a stream's block (`reads`); a sum over
   owned parts folds (`Fold`) rather than sharing
   ({doc}`40_decisions_compute/05_engine_and_worker_gang`, the engine).
2. **Its numbers**: `app/compute/kernels/<id>.js`, an object with `programs`,
   `resolve(params, shape)` (every value the result depends on: this is the
   result's recipe; an `auto` choice is resolved here into the choice taken),
   `chain(resolved, shape, fed)` (the engine steps, what each input fills and
   each output is read from; `fed` names the inputs a step of the same run
   makes, with their widths), `elements(made)` (what each output holds) and
   `summary(made)` (the numbers it answers), and where they apply:
   `widths(resolved, shape)` (the columns of an output that is an array of
   rows), `marked(resolved, shape)` (the most genes a gene selection marks),
   `reads` (outputs read into the page once the steps ran, never cells-sized),
   `ended(made)` (values read that the method cannot compute from, which refuse
   the run: `kernels/counts.js` `notCountsOf`), and `examples` (the shapes the
   comparison and the determinism spec run). A method that reads the
   expression matrix declares an `expression` input and, in its `chain`, the
   steps that read it as `streams: {X: {matrix: <role>, order: <its u32 order
   input>, genes: <its genes input>}}`; it does not list that input in
   `takes`, and what the reader read is `filled[role].matrix`. This module and
   what it imports are the method's code fingerprint: changing it makes kept
   results of the method again, so it holds numeric decisions only. List it in
   `kernels/index.js`, which gives each method its kernel when the engine's code
   arrives beside the page's start. What the method's words read too (a rule of
   its recipe, a fixed number) is `kernels/facts/<id>.js`, which imports no
   program: a method that imported its kernel would have it in the start.
3. **Its words**: `app/compute/methods/<id>.js`, one `defineMethod({...})`
   (`methods/define-method.js` documents every part): its family and scanpy
   function, its options with their help, what it reads (`inputs`, one of
   `INPUT_KINDS`, with `makes` for an input another method computes when it is
   missing), what it writes (`outputs`, each by its `structure`; an output
   written only for some options says `when` and `writtenWhen`, one written
   once a value of a flags option says `each` (or of a list its recipe
   resolves, `each: {list}`: one element a value of the data, its key the
   set's function of the value); the column of each cell's
   total of the matrix read, which a median target may be taken over, says
   `cellTotals: true`, and that of a matrix the method makes the role of that
   output), the form of its name (`named`,
   scanpy's `key_added`, or `set`, scanpy's fixed keys that a given name
   suffixes; a set's key may be derived from an option,
   `{from: params => key}`), its summary's labels (a list of numbers says its `length`), its
   diagnostics (plots that read the result alone, each with a builder in
   `app/compute/diagnostics.js`; each declares what it reads, `reads` with
   `ranked` for the genes its recipe ranks and `colors` for the view's
   colors of its cells, and a plot of points its `axes`,
   and its builder reaches nothing else) and `notes`, its step's label, the lines
   that ask for the same in what it stands for (`code(params, read)` reads the asked params with the recipe's over them
   and what the run read: write it with the pieces of `methods/lines.js`, add a
   chain to `scripts/lib/method-line-cases.mjs` and run
   `scripts/generate-method-lines.py`), what it
   stands for where that is not one scanpy function (`reference`; a package
   joins by its row of `REFERENCE_PACKAGES`, keyed by the name its language
   loads it by, with its name as its authors write it, the title of those
   lines; the chain of its lines runs in the first reference environment that
   has the package installed), the citation and the differences from what it
   stands for. A select, segmented or flags option keeps
   fixed choices; what the data rules out is `unusable(context, record)`, and
   `auto` is a choice the kernel resolves. A title reads as it does inside a
   sentence ("gene selection"), and short enough that its status and queue
   lines fit the narrowest sidebar (`compute-status-line.spec`). A change to
   the shape of its options moves its action's `version`; a step recorded at
   another version is shown and not applied again. A gesture or a value
   no option kind names (a root cell, terminal states, a pseudotime) is an
   option kind of its own (`analysis/options/option-schema.js`, its parameter
   in `app/actions/definitions/analysis.js`, its control in
   `render-options-form.js`); an option a run cannot go without is
   `required` (a draft may hold its null), and a labeling or an optional
   embedding may offer an explicit none (`explicitNone`, the value `false`:
   "One sample", layout quality's second layout "None"); an embedding left to
   Automatic may read the other dimension of the layout another option reads
   (`automatic: {otherDimensionOf}`). A method whose result follows the order
   of a labeling's categories names it (its input's `order`, an option of kind
   `order`): left alone it is the order the field's legend lists, which the
   step and the recipe then record. A correction for batches says so in its
   declaration, and the rest follows: its input of the batches is `batches:
   true` (the note where another field splits the cells alike,
   `app/compute/batches-alike.js`), its latent space `uncorrected: true`
   (Automatic passes over what an integration made), the output the next steps
   read `mapped: 'replace'` (the data mapping, Carry over, and what batch mixing
   compares with by `against`). A refusal a person can meet by choosing options
   may have a few words for the status line beside its sentence
   (`refusalLines`). A kernel whose chain follows the values
   of a field's codes (a labeling's, the field of named categories: the design
   of condition enrichment's samples) reads them before the chain
   (`kernel.sizedBy`). A phase whose work the data decide (label propagation's
   steps) says `atMost`, so its price says "up to" and a run is noted at the
   work it did. A
   gene list is an input of kind `geneList`, named by a `gene-sets` option of
   one set (`single`). Several values of one number option in one run, one
   result a value, is a `sweep: {list, each}` (Leiden's ladder; its kernel
   lays the chain out, `sweepChain`, and splits what it made, `sweepSplit`);
   the plot's drawing tools a method offers are `gestures`, each refused at
   declaration where the method lacks what it fills (`GESTURE_NEEDS`); a
   search the gestures ask is the kernel's `searchChain` and `searched`. A
   labeling output that keeps a field's categories in their colors says
   `carries`. A chain whose later steps follow what its earlier steps found
   (each sample's genes) gives a `second: {inputs, make}` part.
4. **One line** in `METHODS` of `app/compute/methods/index.js`.
5. **A structure**, only if it writes a kind of element no method writes yet.
   It is a five-place change: the slot table `data/anndata/element-slots.js`
   if its slot is new; an entry of `app/compute/structures.js` (its slot,
   whose axis it takes, its form there when it is not the slot's first (a
   data frame in `obsm` or `varm`, one cell or cells in `uns`), anndata's
   encoding of it (one its form may be written in), what a cell outside
   the result's cells holds, what a gene the method did not use holds
   (`unused`), what landing does with it, the structure it is written with
   (`with`) and the labeling its values follow (`follows`); `checkStructure`
   holds the rules; then `node scripts/sync-shared-files.mjs`: the packages
   read the table as `computed-structures.json`, schema 5, with each
   structure's form and axis); a form no slot takes yet is a row of
   `element-slots.js` `forms`, of `structures.js` `FORM_ENCODINGS`, its kept
   form in `data/kept/computed-format.js` and its node in
   `data/anndata/views/mounted.js`;
   a result of it in the golden history (`scripts/generate-history-golden.mjs`,
   the branch "Computed", "Prepare" or "Quality"); a row of the first-class matrix
   (`tests/browser/helpers/compute-first-class.mjs` `FIRST_CLASS_MATRIX`: what
   the same actions answer on a stored twin and on the computed element, on the
   fixture the row names); and, only where its slot's pair of form and axis is
   new, a writer in each package (cellucid-python `anndata_session/_computed.py`,
   cellucid-r `R/session-computed.R`).
   A method that writes only structures that exist reaches the landing, the
   saved AnnData, Python and R with no code of its own.
6. **Its validation test**: `tests/compute-validation-<id>.test.mjs`, which
   imports the kernel and holds the method to a reference (what its recipe
   records, the elements and `uns` records as scanpy writes them, its summary
   recomputed independently).
7. **Its section of the guide**: the target `(compute-<id>)=` in
   {doc}`../h_analysis/14_compute_methods` with, on the next line, the
   heading its (i) tips link to (`## ` and the method's title with a capital
   first letter: `methods/index.js` `guideHeading`), and a row of the guide's
   table of methods that links it.

Nothing else is written by hand for a method whose options and inputs are of
kinds that exist, except the ceiling of the tool budget (below): a family gains its row in the Analysis
panel with its first method (which moves `analysis.open` to a new version,
since its row names follow the families that have a method), the form is drawn
from the options (every option kind has a control but `order`, which a field's
legend sets; a kind naming what the data
holds is one row of `DATA_CHOICES` and a list in `app/compute/candidates.js`),
the price,
the queue, the run, the landing and the Computed list are the same code for
every method (`app/compute/run.js`, `price.js`, `landing.js`), a method
that needs another's output first says so in its input (`makes`), the agents'
instructions name the methods from the registry (`app/agent/instructions.js`),
the data guard checks the fields a method's inputs group the cells by from
their kinds (`INPUT_KINDS` `groups`), and the generated reference names each
method's agent tool, Python method (`viewer.compute_<id>()`) and R function
(`cellucid_compute_<id>()`), which the Python and R pages point to.

**A new option kind** (a value no kind names yet: a root, terminal states and
a pseudotime were each one) is a kind of `OPTION_KINDS` with its validation
(`analysis/options/option-schema.js`, with its words, `optionValuesWords`),
its action parameter (`actions/definitions/analysis.js` `optionParamShape`)
and its control (`render-options-form.js`); the first two throw, naming the
kind, until they have it, and `tests/browser/compute-option-kinds.spec.mjs`
draws every kind. The test below asks an option of the kind to tell an agent
what it names (`means`) unless the kind is one a person types (a number, a
switch, a name) or the option lists its values, and asks for a value other
than its default (`otherValue`).

**A new input kind** (something read that no kind names) is an entry of
`INPUT_KINDS` (`methods/define-method.js`) that says whether the field it
names groups the cells (`groups`, read by the data guard), and an entry in
each list the resolver keeps of every kind: the order a plan resolves inputs
in (`resolve.js` `KIND_ORDER`) and what a file must hold for a recipe's input
of it to be made again (`FILE_HOLDS`). Each is checked as its module loads
(`requireEveryInputKind`): a kind left out fails every import, naming the
list and the kind. The resolver's plan of a run and of a recipe and the run's
fills (`run.js`) take the kind where it reads otherwise than the others, and
each throws, naming the kind, when a run reaches one it does not read; the
price (`price.js` `readsOf`, `readWords`) reads any kind's key unless told
otherwise.

Then regenerate what is derived, in this order: `node scripts/sync-shared-files.mjs` (the action catalog and the
agents' tools, here and in both packages),
`node scripts/generate-action-versions.mjs`,
`node scripts/generate-relay-bundle.mjs`,
`node scripts/generate-action-reference.mjs`,
`node scripts/generate-compute-reference.mjs` (the method reference,
{doc}`../h_analysis/15_compute_method_reference`) and
`node scripts/generate-web-asset-inventory.mjs` (the kept kind
`compute:<id>`), then the packages' own generators.

**The test that says what is missing** is
`tests/compute-methods-contract.test.mjs`: it walks `METHODS` and fails with
one sentence a gap, each naming the method (a program not listed, no kept
kind, an option with no tip or default, an option naming what the data holds
that does not tell an agent what (`means`), a tip the tip registry lacks, an
action that is not what the options derive, agents' instructions that do not
name it, a structure no saved history holds, a scanpy line that leaves an
option out, no validation test, a price that falls as the cells grow, no
section of the guide, no row of its table or no section of the reference, no
data-guard class or a field its input groups by that the guard does not
check, a structure with no row of the first-class matrix). It walks
each method's parameter grid (`parameterGrid`: every option moved alone to each
value its declaration names, resolved as a run resolves it), so an output never
written, an `auto` left in a recipe, or lines that do not call what the recipe
stands for or a reference with no name, fails too. `tests/compute-diagnostics-contract.test.mjs`
names a diagnostic with no builder, and draws every diagnostic for every
recipe of the grid and every gene-selection flavour of the flavour table from
reads that answer only what it declares.
`tests/compute-tools-budget.test.mjs` holds what the methods cost every
agent turn: the characters of the Compute tools against a stated ceiling,
which the change that adds a method or an option raises to what it
measured. A new option adds its parameter to the tool with no words unless
it gives `means`; every word there is sent with every call.

---

## Testing and validation

Because analysis interacts with highlights, pages, datasets, and caching, validate:

- dataset switch resets caches cleanly
- page add/remove/rename does not corrupt selection state
- plots are purged when replaced
- a memory-model trim (`releaseResidentMemory('caches')`) does not break active UI

See:
- {doc}`14_testing_ci_and_release_process`

---

## Troubleshooting

### Symptom: “My new mode never appears”

Likely causes:
- it has no entry in `ANALYSIS_MODES` (`analysis/options/analysis-modes.js`)
- its entry names a `section` the accordion does not have, or it has no
  factory in `analysis-types/factories.js`: the page refuses it at start,
  and the console names the analysis

Fix:
- add the entry and the factory (Step A2); the row is drawn from them

### Symptom: “Mode works once then gets slower”

Likely causes:
- plots not purged
- caches accumulate with no cleanup

Fix:
- add `destroy()` and purge/clear resources
- count what it keeps in the memory model (`registerResidentHolder`) if it keeps memory by choice

---

Next: {doc}`18_extension_point_add_export_renderer`.
