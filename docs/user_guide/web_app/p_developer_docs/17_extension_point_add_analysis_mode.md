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
- `options`: its options schema (Step A3b), or `null` for an analysis without a Run button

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

The optional usage analytics count only what they list by name: to count the
openings of a new analysis, add its header's id (`analysis-header-<id>`) to
`CLICK_CONTROLS` in `cellucid/assets/js/analytics/tracker.js` and its value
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
of the `analysis` state domain) and no window. What it shows is drawn by a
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
(`ComparisonModule.setRowCount(rowId, count)`: "Computed (3)"); the count is
told from outside the renderer, which exists only once its row was opened. A
method family gains its row with its first method: its title and its (i) tip
are in `METHOD_FAMILIES` (`app/compute/methods/define-method.js`).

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
agent reads (`analysis.result`): the top rows, their columns and, as
`about`, how the result was computed as the expanded view's statistics say
it: the groups and their cells, the test and correction, the expression
matrix, what the rows are (the `about` properties are declared in
`actions/definitions/analysis.js`; null when the mode has nothing to say). An
agent without it guessed that values were raw counts from their being whole
numbers, and could not weigh a marker without its group's size.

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

Plot types are usually registered by importing the module:
- `cellucid/assets/js/app/analysis/plots/types/*.js`

Steps:
1) Add your plot module under `analysis/plots/types/`.
2) Ensure it registers with the plot registry (see existing plot type files).
3) Import it from `comparison-module.js` (the file currently imports plot types to register them).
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

A Compute method calculates new data and adds it to the dataset (neighbors, an
embedding, clusters): {doc}`../h_analysis/14_compute_methods`. It is not an
analysis mode: it has no UI factory and no result panel. A method is declared
once, and its form, its action (so its agent tool, its Python method and its
R function), its kept results, its page of the docs and its place in the data
guard follow from the declaration. Why Compute is built this way is
{doc}`40_decisions_compute`.

A method is these places, in this order:

1. **Its programs**, if it needs a kernel no method has yet: one file in
   `numerics/programs/` and one line in `numerics/programs/index.js`
   (`numerics/engine/README.md`, "Writing a program").
2. **Its numbers**: `app/compute/kernels/<id>.js`, an object with `programs`,
   `resolve(params, shape)` (every value the result depends on: this is the
   result's recipe), `chain(resolved, shape)` (the engine steps, what each
   input fills and each output is read from), `elements(made)` (what each
   output holds) and `summary(made)` (the numbers it answers). This module
   and what it imports are the method's code fingerprint: changing it makes
   kept results of the method again, so it holds numeric decisions only.
3. **Its words**: `app/compute/methods/<id>.js`, one `defineMethod({...})`
   (`methods/define-method.js` documents every part): its family and scanpy
   function, its options with their help, what it reads (`inputs`, with
   `makes` for an input another method computes when it is missing), what it
   writes (`outputs`, each by its `structure`), its names, its summary's
   labels, its step's label, the scanpy line, the citation and the
   differences from scanpy.
4. **One line** in `METHODS` of `app/compute/methods/index.js`.
5. **A structure**, only if it writes a kind of element no method writes yet:
   an entry of `app/compute/structures.js` (its slot, anndata's encoding of
   it, what a cell outside the result's cells holds, what landing does with
   it; then `node scripts/sync-shared-files.mjs`: the packages read the
   table as `computed-structures.json`). A new structure also needs a result
   of it in the golden history (`scripts/generate-history-golden.mjs`, the
   branch "Computed"), a row of the first-class matrix
   (`tests/browser/helpers/compute-first-class.mjs` `FIRST_CLASS_MATRIX`:
   what the same actions answer on a stored twin and on the computed
   element), and, where its pair of encoding and outside rule is new, a
   writer in each package (cellucid-python
   `anndata_session/_computed.py`, cellucid-r `R/session-computed.R`).
   A method that writes only structures that exist reaches the landing, the
   saved AnnData, Python and R with no code of its own.
6. **Its validation test**: `tests/compute-validation-<id>.test.mjs`, which
   imports the kernel and holds the method to a reference (what its recipe
   records, the elements and `uns` records as scanpy writes them, its summary
   recomputed independently).
7. **Its section of the guide**: the target `(compute-<id>)=` in
   {doc}`../h_analysis/14_compute_methods` with, on the next line, the
   heading its (i) tips link to (`## ` and the method's title with a capital
   first letter: `methods/index.js` `guideHeading`).

Nothing else is written by hand: a family gains its row in the Analysis
panel with its first method, the form is drawn from the options, the price,
the queue, the run, the landing and the Computed list are the same code for
every method (`app/compute/run.js`, `price.js`, `landing.js`), and a method
that needs another's output first says so in its input (`makes`).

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
kind, an option with no tip or default, a tip the tip registry lacks, an
action that is not what the options derive, a structure no saved history
holds, a scanpy line that leaves an option out, no validation test, a price
that falls as the cells grow, no section of the guide or the reference, no
data-guard class, a structure with no row of the first-class matrix).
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
