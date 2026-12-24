# Decision record: Compute, a computing step in the action layer, and the `computed` domain

## At a glance

- **What it is.** A Compute action is an ordinary catalog action with `prepares: true`. Its plan runs in order with
  every other action. Its numeric work runs holding no state, and the result lands as one step at the head. Its
  results are one state domain, `computed`, plain JSON that names each result by its recipe and holds no bytes. A
  step is out of date when a part of an input it read differs at the head.
- **Where it lives.** `app/actions/catalog.js`, `app/actions/dispatcher.js`, `app/actions/param-names.js`;
  `app/history/history.js`, `provenance.js`, `parts.js`; `app/compute/computed-value.js`, `computed-data.js`,
  `refs.js`. The rules of the action layer itself are in {doc}`../33_decisions_actions_domains_and_history`.
- **What binds it.** The plan is ordered and the work is not. Required steps stay when a later one fails.
  Staleness is by part of a keyed domain. What a step's parameters name is read from the parameter schema by one
  walk.
- **Numbers now.** A prepared action's stages cost what an ordinary dispatch does: 0.104 ms against 0.105 ms
  median.
- **Related.** The run that a `prepare` stage is: {doc}`11_run_queue_and_price`. The mount the domain asks for:
  {doc}`09_mounted_view_and_reads`.

(compute-record-actions)=
## The action layer's parts for a computing step

The rules of the action layer itself (stages, readings, staleness by part,
required actions, the groups of a chain) are recorded where the action layer
is: {doc}`../33_decisions_actions_domains_and_history`, "Work that takes
minutes: required actions and prepared results", with their measurements and
limits, and {doc}`../29_action_layer_domains_and_history` says how to use them.
This part is what Compute takes from them and why they exist.

### What it does now

A Compute action is an ordinary catalog action with `prepares: true`.

- **Its plan runs in order** with every other action and reads the cells,
  the inputs and the keys from one state. Its numeric work (`prepare`) then
  runs holding no part of the state, so the person keeps working, undoing
  and branching. The result lands as one step at the head as it is when the
  work ends.
- **What a method needs first** (neighbors before clusters) is other Compute
  actions (`requires`), each dispatched and recorded as a step of its own
  under one go-ahead. A chain's steps are one group of the history when they
  are consecutive on one branch and the person's; every required step says
  what it was for in its label (", for <the action that required it>").
- **The step records the inputs its plan read**, as they were then, and only
  those (`planned.reads`, a subset of the declared ones): a filter change
  during the work makes the result out of date from the start and names the
  step that changed it; clusters of every cell are not out of date when a
  filter moves.
- **Results are out of date one by one.** An owner may say which part of its
  value a step made and which it read (`partRead(of)`, `partMade(of)`,
  `part(value, which)`); the `computed` owner answers by result
  ({ref}`compute-record-domain`). A later unrelated result leaves earlier
  ones up to date; a replaced input makes its dependants out of date and
  names the step that replaced it; Undo makes them up to date again.
- **A step that names a stored array reads it.** One schema walk
  (`app/actions/param-names.js`) says what a step's parameters name: a field
  of the cells, an embedding, an analysis variable, a string annotated
  `x-array`. A replay maps those names to the arrays made on the other
  dataset (`namesMapped`); the history adds as an input any domain whose
  owner `holds` a named array (`arraysNamed`, resolved in the state the step
  found: `parts.js` `arraysOfStep`). A definition may also say
  what its step names beyond its parameters (`names(params, before)`: an
  analysis run names what its settings do).
- **A replay follows the keys it wrote.** An action names the arrays it
  made in its outcome (`arrays: [{slot, key}]`); a replay on another dataset
  pairs the two lists output by output and renames them for its later steps
  only.
- **An owner may `settle()`**, called once every domain of a restore is
  back: the `computed` owner drops there what the restored value does not
  name.
- **`idle()` does not wait for a computation**; `whenPrepared()` does.
- **A loaded history ends the work planned in the one it replaces**
  (`dispatcher.closePlanned`, a cancellation of kind `closed`), as closing
  the dataset does; an undo, a redo, a jump and a history switched end
  nothing.
- **What wave 1 added to the actions.** `compute.result` takes `top` and
  `component` and answers each element's `modality` and `axis`, a selection's
  `genes` in rank order (or a component's genes by absolute loading), and the
  diagnostics' `tables`; a result whose values are not here answers `genes:
  null` (reading never computes). `compute.remove` names a result by a
  modality's element (`rna:var/highly_variable`) or raw's gene axis
  (`raw.var/…`). `compute.price` takes any option's value but the cells and
  answers the matrix facts ({ref}`compute-record-prepare-ui`).
  `expression.transform.set` is version 3 (`target`), `mapping.set` version 2
  (`embeddings.enabled` may be empty) and its `highly_variable` an `x-array:
  'var'` name, `analysis.open` version 3 (its row names follow the families
  that have a method, so Prepare's first method added a row). `x-array` names
  `raw.var` and `raw.varm`; an `x-array: 'var'` parameter names a column of the
  gene axis the step reads (`geneAxisSlot`: `raw.var` for a step on `raw.X`).
- **`compute.result` says what its numbers are of** (`of: {fields, pages}`,
  `candidates.js` `groupsNamedNow`), each by its name now: the obs fields its grouping
  inputs read (a labeling, a cell's or a category's field), and the field or the highlight page
  its `cells` option named (the recipe keeps the scope's digest only, so the name
  comes from what was asked). A diagnostic's plot target carries the same `of`.
  The data guard reads it after the run (`app/agent/bridge/data-guard.js`
  `SHAPED_INPUTS`), as it reads `labelings` of a step's outcome.
- **A step's outcome** names a modality's array with its modality (`{slot,
  key, modality}`), the dataset's own without one, and a replay pairs a
  modality's arrays by slot and modality as a later step names them; it names
  the obs fields its groupings read (`labelings`), an Automatic one as it
  resolved, which the data guard reads once the run ended, and what each input
  read by its role (`reads`: `{graph: {words: "obsp['connectivities']
  (computed)", slot: 'obsp', key: 'connectivities', by: 'neighbors', of:
  ['X_pca_harmony']}}`, `compute/describe.js` `recipeReads`: the words of its
  recipe row, the element, the method that made it and the space that was
  computed from, the nearest in its chain),
  beside the data mapping's roles it followed (`followed`: "knn"), which name no
  element and are what the step is compared by. `shown: true` is
  answered when the view in focus shows an embedding the result wrote after its
  landing (the first embedding computed on a file with none).
- **What a step reads of `views`** is that the view it acted in is there
  (`views.js` `viewShownRead`), not the view's entry: what a view shows (its
  embedding, centroids, name) decides none of the cells a step takes, which the
  per-view filters and hidden cells decide. A step of `compute.*` reads only the
  `target` part of `expression` ({ref}`compute-record-prepare-ui`).

(compute-record-domain)=
#### The `computed` domain and the page's side of a mount

The results of computations a dataset is shown with are one state domain,
`computed`, put back second (after the open cells, before the data mapping).
Its value is plain JSON (`app/compute/computed-value.js`):

```js
{ results: [{ id, code, method, asked: { type, v, params }, recipe,
              elements: [{ slot, key, modality, role, structure, digest, about }], summary,
              own?: { [input role]: { field, values, categories } } }],
  inputs:  { [id]: { method, recipe } } }
```

A result is named by the hash of its recipe (`id`), and its values by the code
behind them too (`code`: {ref}`compute-record-result-code`), so a step made after a
method was mended holds another value than one made before. It is listed with the elements
it still presents: another result made under one of its keys takes that key,
and a result left with none is listed no more. `inputs` keeps the recipe of
every result the listed ones were computed from that is listed no more, so
any of them can be made again. The value holds no array of values and
nothing a machine decides (where the bytes are, whether they are in this
browser), so two machines hold the same value, and the same hash, for the
same state.

**A result of a person's own field** (one made from highlight pages, merged,
duplicated, or pushed from a notebook). The recipe names what it read by its
digest, `from: {own: <digest>}` (`recipe.js` `INPUT_FORMS`): the SHA-256 of the
field's codes on the run's cells and its category names, or of a numeric field's
values there (`own-fields.js`). The recipe holds the field's name beside it, as
it holds a column's, so the same labels on the same cells under the same name are
one result, whichever field holds them. `own` notes, for each input that read such a
field, the field's id (null where no field of the person's held the labels), the
digest of its codes without the names, and what its categories were called. It is
what the recipe cannot say: whether the field is still the one read, under
another name, or another field. The plan reads the field from the page; making a result
again takes the field of that digest, then a column of the file (a saved AnnData
opened again), then the labels the History keeps for the step.

**What a result was asked of, as it is called now** (`candidates.js` `askedNow`:
**Run again**, and a result made anew because it is out of date). An option that
names a field of the person's own is followed by the field's id in `own`, and its
categories by their place. The cells a result was computed on are only a digest in
its recipe, so where categories of a field named them the result notes that field
and its categories too (`cellsBy`: a field of the person's own by its id, a column
by its key). A root or a restriction in a column of the dataset is followed by the
stored category, which the recipe holds. The data guard names a result's groups by
the same rule (`groupsNamedNow`), so what it checks and says is a field the person
can see.

**What a person reads of a field** is what the page calls it (`candidates.js`
`nameShown`, and `shown` of each candidate): the form's lists with what Automatic
reads, its status line and (i), the cautions of two fields that split the cells
alike or of samples that share a donor, and a refusal with the fields it offers.
What a step and a recipe hold is the name a computation knows the field by
(`fieldNames`): the dataset's key, so one recipe is one result whatever the column
is called. An action takes either (`fieldNamed`). A result's details say what it
read by the dataset's key, as its line of code does.

What is drawn by such a result's groups follows one rule (`own-groups.js`
`ownGroupsNow`: the PAGA graph on the plot, a diagnostic, a plot ordered by a
dendrogram): the field noted, while its codes on the result's cells have the
digest noted, else another field that says the same of them; category `k` of the
run is its category `k`, under the name it has now. With neither, nothing is
drawn by group and a line says so: the PAGA graph is left out, a diagnostic
shows every cell together, a plot is ordered as without the dendrogram.

**A column of numbered clusters follows the same rule**
({ref}`below <compute-clusters-came-out-different>`). Another run may put its clusters
under the key a result read, with as many numbers. So the result notes the digest
of the clusters it read (`clusters`, by input; on `cellsBy` for what named its
cells), and `clusters-read.js` `showsGroupsRead` says whether the column still
shows them. While it does, each is called what the page calls it, its column read
or not (`calledNow`). When others take the column, or it goes, the result keeps in
that step what they were called last (`keptNames`), since the page forgets the
names with the clusters. Every reader asks this: the cell types of an interaction,
a diagnostic, the PAGA graph, the dendrogram of a plot and the names of
`askedNow`. The result's reasons say that its groups were replaced, and it is not
asked again on the others: **Run again** is off with the reason, in the list and at
the step in the history (`stepAgain`), Carry over leaves it out, and a run that
would make it first is refused (`rerun-clusters-changed`). A PAGA or a dendrogram
that came with the file has no such note: it is of the file's own column, never of
a computed one that stands in its place.

`app/compute/computed-data.js` holds two sets: the state's (the value) and
what the reader presents. They differ only while a history move is under
way. A move **arrives** (one mount of both states' results: what the target
names is there before the data mapping, the views, the colorings and the
filters that name it are put back) and, once every other domain is back,
**settles** (a second mount, of the state's results alone). After every
mount the page follows the reader: the data mapping's choices, the layouts'
bindings, and the obs fields in every view's lists. A result this browser
does not hold is mounted and listed like any other; a read of its values is
answered in one place (`make(id)`, the reader client's not-made handler),
which has it made by the maker the run provides and mounts again, so no
caller of the reader knows a result can be missing.

An array leaves by one road (`present`): the data mapping and the views move
off it, one mount presents the rest, the page follows. A landing that replaces
a result, a removal and a settle all take it.

What the page offers of it: `land(prepared, {show})` for any action that
touches `computed`, `remove(ids)`, `holders()` (every result that holds keys,
those of runs under way among them: `expect(results)`), `statusOf(id)` (`{made, reason, bytes,
digests}`, with `stored: true` for a result the open file holds), `value()`,
`mounted()`, `subscribe(fn)`, and `provide({make, lands})`, the seam the run
fills.

`app/compute/refs.js` says which results this tab and each saved state refer
to, which is what keeps their bytes ({ref}`compute-record-store`).

##### What a step read, and when it is out of date

A history step is out of date when a part of an input it read differs at the
head. Each domain's owner says which part a step read (`partRead(of)`) and gives
that part of a value (`part(value, which, names)`); the owner contract's facts
are a step's parameters, the arrays it names (`of.arrays`), any domain as the
step found it (`found(domain)`: as the step read it, else as it was before it
changed it) and the genes its parameters name (`genes`, from the parameter
schema by `namesMapped`).

- **What a step names is resolved in the state it found**, by one rule for the
  recording and for every comparison after it (`app/history/parts.js`
  `arraysOfStep(definition, params, {reads, before}, shapeOf)`): each domain as
  the step read it (an input; for an action that prepares, as its plan read
  it), else as it was before the step changed it. Recording (`history.js`
  `withNamedArrays`) passes the inputs it is about to record and the values it
  captured of the domains the action changes, so what the record says a step
  read and what a comparison reads of it are the same arrays by construction. A
  run kept to the highly variable genes names the column the data mapping it
  read marks them with (`var/highly_variable_2`), so it goes out of date when
  another selection is computed under that key. A step that made a result reads
  each field of the cells the result was computed from (`methods/index.js`
  `fieldsReadBy`), an Automatic one as it resolved, and one of the person's own by
  its id: cells that change category there put the step out of date, and a rename
  does not (`state/domains/field-overlays.js`). A domain a step neither read nor
  changed is at hand to neither: an action whose names resolve in a domain
  declares it among its inputs (every catalog action that does reads or changes
  the mapping).
- **A computation says everything it read, in one place** (`resolve.js`
  `planInto`): the state domains (`reads`), each role of the data mapping it
  followed (`followed`), and the computed arrays it read. The mapping is compared
  by those roles alone (`state/domains/mapping.js` `mappingPartRead`), so every
  read of the mapping says its roles:

  | Read | Roles |
  | --- | --- |
  | the matrix, named or Automatic (which matrix is the mapped one, its modality, whether the mapping marks it log1p) | `expression`, `modality`, `log1p` |
  | a latent space or graph left to Automatic, a graph's latent space found by the mapping | `latent`, `knn` |
  | a gene selection left to Automatic with none computed | `highlyVariable`, `expression`, `modality` |
  | gene families, by the mapped gene names | `geneNames`, `expression`, `modality` |
  | a result read made first on the mapped modality | `modality` |

  A plan that followed no role read none of the mapping. Before, a run on a named
  matrix followed nothing and was compared by the whole mapping (an embedding
  turned on marked it out of date), while a run left to Automatic followed
  `expression` alone and missed its modality, its log1p and the gene names its
  families were matched by.
- **A result holds the cells it ran on** (2026-12-23, owner; {ref}`a-result-keeps-its-cells`).
  `compute.<method>` and `analysis.run` capture which cells the view showed
  (`captures: VIEW_SHOWN`: `filters`, `visibility`, `views`): recorded for a
  replay, followed by nothing, so hiding cells makes no result out of date, applies
  no step again and leaves what was made from it. A result of other cells than are
  shown is a fact beside its state, never one of the states (`results.js`
  `otherCells`, `cells-taken.js` `cellsApart`): it is told by the set's size first and
  its digest only where that is the same, and by the cells the view showed
  (`MountedResult.cellsShown`) where a modality measured only some of them. Before,
  hiding a cluster to look at the rest put every step computed on the visible
  cells out of date, and the next run made the whole chain again.
- **A result says what it was made first for** (2026-12-23;
  `MountedResult.neededBy`: `compute.umap`). A graph, a latent space or a diffusion
  map is computed on the way by its structure (`role: 'intermediate'`), whether a
  person ran it or another action required it, so a notebook's `pull()` named none
  of them among what it leaves. It names those with no `neededBy`. A step applied
  again keeps what its record says; a run that finds the result there records
  nothing, so a graph made for a UMAP and asked for afterwards stays the UMAP's.
- **The visible cells a step follows are read by one rule** (`definitions/params.js`
  `visibleCellsFollow`), for every action whose result follows them (a highlight
  of them, Show or hide every category). It answers the mapping's
  roles (`latent` while an outlier filter of the view in focus is on; `modality`,
  `geneNames`, `expression`, `log1p` while a gene's range filter is on), the
  latent array (`arraysOfVisibleCells`: the mapped latent space while an outlier
  filter measures cells in it), the fields the view's filters hide cells by, and
  the domains read: always the open cells, the filters, the cells hidden by hand
  and the views; the data mapping while a role is followed, the expression values
  while a gene's range hides cells, the fields and labels while a filter names a
  field. `followsVisibleCells(of)` tells a step that took them and does not
  capture them, `visibleCellsFound(found)` reads the rule from the state the step found. A step
  that made a result reads, beside its recipe's inputs and its own keys, what is
  under the keys of the arrays it names (`computed-value.js`
  `computedPartRead`).
- **What an analysis run follows of the mapping**: its genes' roles (modality,
  gene names, matrix, log1p, highly variable genes).
  It declared `latent` always before, so a latent space mapped since made every
  run out of date whatever its cells.
- **What a step records it took.** An action whose steps take only some of what
  it declares says which (`reading(params, before)`, a key of the catalog, from
  its parameters and the state it found), and the history records those alone,
  as a prepared action's plan narrows its reads; it is checked to be among the
  declared inputs. The analyses say it from their settings (`tookTheVisible`):
  the view's filters, its cells hidden by hand and the view itself only for
  options on "Visible cells", or on Automatic while the view hides any; never for opening an analysis, choosing its pages,
  or Quick and Detailed. The answer is the step's record, so the history's tools,
  the session and the packages see what it read.
- **A part a step reads through its cells is what decides them**, never a name,
  a color or an order:
  - *Fields and labels* (`field-overlays`): a step reads the fields its
    parameters or settings name (`of.arrays`, resolved by the name it found them
    under) and, for a step that follows the visible cells, each field and gene a
    filter of the view hides cells by; of each it compares whether it is deleted
    (and for good) and, for a user field, its kind and values (codes, values, or
    the field a copy reads), never its name, its categories' labels, its palette
    or the labels it was made with. Renaming a field or a category, shown or
    hidden, leaves every result up to date; changing a filtered user field's
    values, merging or deleting a category in it, or deleting a filtered field
    (whose filter then hides nothing: the `filters` value itself does not change)
    makes it out of date.
  - *Filters*: the entry of the view the step acted in, each category it hides
    or keeps named by what no rename changes, in the names of the value's own
    state (`filtersPart`): a category of a file's field by its own label (a
    rename's original), one of a user field by its place among the field's
    categories (its code). The owner says `named: true`; `parts.same` hands it the
    `field-overlays` value beside each value, and provenance looks for the cause
    among the steps that changed either domain.
  - *Highlight pages*: the cells of the pages (each page by id, its groups
    switched on by id, their cells), never names, colors, labels, order or the
    page shown.
  - *Expression values*: a computation reads the target. An analysis reads the part its
    options read genes in, which it declares once for its form and its step
    (`analysis-modes.js` `values`): the target for one that tests counts
    normalized and log1p whatever is shown (Marker genes, Differential
    expression, Dot plot, Gene signature), nothing for one that reads values as
    stored or no gene (replicates, UCell, Enrichment, Composition), the whole
    value for one that reads them as shown (Correlation of a gene). A highlight of the visible cells
    reads them only where a gene's values decide what it took.
  - *The data mapping*: a step that says nothing it followed and took the
    visible cells (a highlight of them) follows what those follow and what a gene
    it names is read through.
  - *The open cells* (`cells`): a computation reads `open` alone (its values are
    its source's), as does a highlight of the visible cells that no gene's values
    decide, and an analysis that reads no gene; how many cells genes were read for decides only the genes' values as
    shown.

##### What a session file says is out of date

A session file carries the history's own reading of what is out of date, so
Python and R read it rather than compare values themselves.

- **The manifest's `stale`** (the history model's `Session.stale`):
  every step stale at its history's head in the file, history by
  history in the file's order, then in path order. Each is a `StaleStep`
  `{history, step, cause, inputs}`, and each input a `StaleInput` `{input,
  cause, during, reason}`: the input that changed (a state domain, or `history`
  for the branch a kept view shows), the step since which it is not what the
  step read, whether it changed while the step's result was computed (its cause
  before the step), and the sentence `history.stale` says. The step's `cause`
  is the earliest of its inputs' causes. The file holds the key only when a step
  is stale (`history-file.js` `staleOf`, as `computed`), so a file of a history
  no comparison makes stale, and every starting view the datasets publish, is
  byte for byte as before.
- **One rule, one home.** `app/history/provenance.js` `staleSteps(history,
  headId, options)` turns `staleOnPath` into those records; `stalenessOptions`
  says once what staleness asks of a history (captures, prepares, the owners'
  parts, a kept view's branch), and the history's own actions use it. A writer
  is given the reading and never computes its own. A Save or a Share
  (`share-scope.js` `writeSharedHistory`) asks `staleAt(history, head)` of
  `history.readWhole()`, read with the snapshot it writes, at the head the file shows of each history (a history cut to some branches may
  show another head than the history) and writes `sharedStale(shared,
  staleAt)`; a state shared alone holds none. It is read on the history's own
  histories and pool: a share stores some values under other hashes (results left
  out, times mapped), which name the same parts, and only the history holds the
  parts' cache. A library export (a saved state of this browser written as a
  session chunk, with no history in memory) reads it by the same rule over the
  saved state's values and the page's state owners (`staleOfRecords`). A
  starting view holds one root and no step: none. `writeHistoryFile` takes
  `stale` with no default, so no writer says "nothing is stale" by omission.
- **Checked whole, in three languages.** `validateSession` (`checkStale`),
  Python's `_history_rules._check_stale` and R's `.history_check_stale` refuse a
  stale list that does not hold on the file's steps: a history it does not hold,
  histories or steps out of order or twice, a step off the path to its head or no
  longer applied, no input, inputs out of order or twice, an input the step did
  not read, a cause off the path or the step itself, `during` that disagrees with
  where the cause is, `history` with a cause, a step cause that is not the
  earliest; and each reader refuses a `stale` key present and empty (a file of
  no stale step leaves it out). The web reader leaves unchecked
  an entry naming a domain this version lacks (another version's reading) and
  derives staleness itself.
- **The packages read it.** Python's `history.stale()` answers `[{"step",
  "cause", "inputs", "reasons"}]`, `step.stale` `{"cause", "inputs", "reasons"}`
  or `None`, the step table's `stale` column follows it, and `session.stale`
  holds the records; R's `cellucid_stale()` answers `list(step, cause, inputs,
  reasons)` each, `cellucid_steps()$stale` follows it, and `session$stale` holds
  the records. `inputs` can name `history`, which is no domain.

**A delete applies again only what needs it** (`app/history/delete-restore.js`).
A step's inputs are the ones it recorded (what its action's `reading` or its plan
took) and the catalog's `context`, never every declared input. Each is compared
by the part its owner names (`parts.js` `partIn`): in the names of each state for
a `named` owner (the filters' categories), and with the part's user-field ids put
into each state's canonical form (`history.js` `canonicalIds`).

**Steps of another version on import** (`app/session/app-stamp.js`
`foreignActions(stamps, catalog)`). For a step it answers the sentence when this
catalogue cannot replay it as recorded (a type it lacks; a version newer than its
own; the version it is at, which the file did not stamp or stamped with another
parameters shape), else null. An import (`importHistories`' `stamps`) keeps those
steps in memory by history and step id (its Recently deleted too), counts them in
its notice ("2 steps: Recorded with another version (0.9.8): shown, not
replayable."), and restores their values; a replay of the file
(`readReplayPlan`'s `stamps`) or of the imported history, and a delete's
re-apply, keep each one flagged with the sentence and never dispatch it.

### Decisions and why

The rows are in {doc}`../33_decisions_actions_domains_and_history`. The ones a
reader of this page needs, in short (2026-11-15 unless the row says 2026-11-17):

| Decision | Why | Rules out |
| --- | --- | --- |
| The plan is ordered, the work is not | A history move restores domain by domain; a scope read outside the order could be the cells of no state. The plan is milliseconds; the minutes hold nothing | Reading the inputs outside the order; holding the domains (and every Undo) through the work |
| Required steps stay when a later one fails | Each is a valid result a retry reuses and Undo takes back alone | A chain that leaves nothing behind when its last link fails |
| A chain is one group only when its steps are consecutive, on one branch and the person's | A group is consecutive steps and holds whole turns; the person may act in between | Groups that cut a turn or span branches |
| Staleness by part of a keyed domain | With every result in one `computed` value, comparing whole values would show only the latest Compute step as out of date, and any later result would read as a change of every earlier step's input. The step record, the history model and the session file are unchanged: the owner answers from the step's own facts | A second record of what a step read |
| A `prepares` action may declare a domain it also touches (`computed`, `mapping`, `filters`, `views`) | Such an input is compared with the value the step landed on and, from the value it left, with the head | A catalog rule that forbade what every method does |
| What a step's parameters name is read from the parameter schema, by the one walk a replay maps names with | No action is listed anywhere: a coloring, a filter, a view's embedding, `mapping.set`, a method's inputs and `compute.remove` are found by it, and so is an action added later | A list of actions that name an array |
| A replay's renamed arrays live in the mapping the replay applies while it runs, never in the mapping a history keeps | A pair holds only from the step that made the array; a kept list would be applied from the first step by the next replay, and would change the session's model in three repositories | `arrays` in the model's `Mapping` record |
| A loaded history ends the work planned in the one it replaces | A computation under way was planned on a state of a history that is gone; landing in the loaded one, it would be a step nobody asked for there, on inputs it never held, written into a saved state the load continues | Letting the result land in the loaded history flagged out of date |
| A step applied again in place (a deleted step's dependant) never computes and adds no required step | A delete's walk rewrites records in place: a step before the one it rewrites has no place in it; and a delete must not turn into minutes of work | A re-apply that adds steps or runs kernels while it walks the tree |
| (2026-11-17) The part of `views` a step read is that the view it acted in is there, not that view's entry | A computed UMAP that became the view (Show when done) marked the gene selection, PCA and neighbors computed on the visible cells out of date ("Views changed"), and the UMAP "input changed" | Comparing the view's whole entry |
| (2026-11-17) A step of `compute.*` reads the `target` part of `expression`, recorded only when the plan's values normalise | Turning normalize or log1p on or off changes no Prepare result; another target does | The whole expression value as an input of every Compute step |
| (2026-11-17) An outcome's arrays omit `modality` for the dataset's own element | Every recorded outcome and reader keeps its shape | `modality: null` everywhere |
| (2026-11-17) `analysis.open` is at version 3; versions 1 and 2 upgrade unchanged (superseded on 2026-12-20: a step of versions 1 and 2 is shown, never replayed; {doc}`../33_decisions_actions_domains_and_history`) | Its row names follow the families that have a method | A new action a family |
| (2026-12-23) A list and a sentence name a field as the page does; a step keeps the dataset's key | A person who renamed `leiden` to "My clusters" found "My clusters" in every list of the panel but Compute's, and a refusal there named a field the page no longer shows | The new name in a recipe: a rename would make every result another one |

#### The `computed` domain

All of 2026-11-15, but where a line says another date.

- **A result notes the person's own field it was computed from, beside its
  recipe** (2026-12-22). A recipe that named the field by its id would make labels
  pushed again a second result; one that names it by its labels cannot tell a
  rename from another field, so what a result is by could not follow its field. With the
  note, what is by group takes the names the field and its categories have now,
  and stops where a cell has another category. The name at the run stays in the
  recipe, so a run after a rename is a new result of the same numbers.
- **A field's category names are in the digest** (2026-12-22): results hold them
  (a graph's groups, a dendrogram's leaves), so one result cannot stand for two
  namings.
- **A move adds first and drops last.** The domains after `computed` name
  its arrays as the file's own, with no value of their own changed. Dropping
  at the restore would leave the data mapping naming an array that is gone
  until its own restore; adding at the settle would have it restore onto an
  array that is not there yet. A layout whose array is dropped is refused
  while it is enabled, a default or shown, and with this order that never
  has to happen. A result one of whose keys the target's takes keeps its
  others until the settle (`unionOf`, 2026-12-22): a mapping run again with
  another embedding replaces the first under the labels' key, and undoing it
  found the second one's embedding gone while it was still enabled.
- **A landing withdraws as a removal does** (2026-12-22). A result replaced
  under one key takes its others with it, which no key of the new one is
  under: a layout or a mapped graph on one of them named what was gone.
- **Nothing that reads is awaited inside a mount.** Mounts take turns. The
  page's side of one is synchronous; what must be read because of it (a view
  showing an embedding another array replaced, the mapped graph) follows
  after the turn. A read that waits for a result to be made ends with a
  mount, so a mount that waited for a read could wait for itself.
- **A move, a restore and a landing never compute.** Only a read of values
  does, through the one handler. A state that names a result this browser
  does not hold is shown as it is, at once.
- **Made or not is the reader's word** (the snapshot's `made` and `reason`),
  not a catalog lookup by the owner.
- **What names a computed array follows `computed`.** The data mapping, the
  views, the coloring, the filters, the colors and the highlights are
  captured with it (`DERIVED_DOMAINS`) after an action, a restore and a
  settle. An array that leaves, or that another result replaces under its
  key, takes with it what was held of it, and that change is then part of
  the step that caused it. Without it every action that lands or removes a
  result would have to declare six more domains, and a restore that replaced
  a key would leave the history believing a filter was still there. (A
  `compute.<id>` action still declares its full `touches`: the dispatcher
  orders by what is declared.)
- **A replaced key is another field.** The old column's filter and colors
  go, and a highlight group made from one of its categories keeps its cells
  and its label and names the field no more. A view colored by the old
  column is colored by the new one: when a result lands, the landing reads
  the new column and colors the view again; in a history move the coloring's
  own domain, put back after `computed`, does (the move itself reads no
  column). Carrying a hidden category over by its label was weighed and
  dropped: cluster 3 of another run is not cluster 3.
(compute-clusters-came-out-different)=
- **What is said of numbered clusters is said of one run's.** A session that
  holds recipes only, opened where a method's code differs, has its clusters
  computed with other values. Its filter on cluster 3, that cluster's color and
  the name "T cell" given to it would then stand on other cells, and nothing
  would say so. So a value that names a numbered cluster names the digest of
  the values it is of, and where the clusters here are others it is left out,
  in one sentence: `The filter on "leiden" is left out: its clusters came out
  different here.` A highlight keeps its cells and its label, which are what
  the person marked, and names the cluster no more. Compared with the digest
  the state's result names, a name given to the clusters computed here would
  be dropped at the next opening, since the state goes on naming the values
  it was saved with; the digest is therefore on what was said, not on the
  result. A labeling of names (cell types carried over, predicted or spread)
  applies by its names, whatever cells they are on now: "B cell" means the same
  in any run. The method says which of the two it writes (`groups` on the
  output), and a labeling that carries another's categories is of numbers
  where that one is. Matching the clusters of one run to those of another by
  the cells they share was dropped: a cluster that split in two has no one
  match, and a filter moved by a guess is worse than one left out.
- **What an option names of numbered clusters is one run's too**
  (`app/analysis/options/named-groups.js`; {doc}`../37_decisions_analysis`,
  {ref}`the analyses' <analysis-option-names-category-gone>`). A Compute form keeps
  the digest beside its draft, and says that the clusters of a root or of a
  refinement are others before it asks for a price. A recipe needs no digest of
  its own: it names the result it read, whose element names the values. Once
  another run has put other clusters in their place, it is made again on the
  ones it read, computed first as they were
  ({ref}`compute-record-remade-from-replaced`), never on the new ones; where they
  come out different it is not made (`rerun-clusters-changed`), since the
  pseudotime would start at other cells under the name of the old root. A
  recipe that reads every cluster (PAGA) and whose clusters are the same
  result's, come out different, is made again on them, and says that its input
  changed. What a result says
  of its own clusters, once others stand in their place, is above: it notes their
  digest (`clusters`), as an option and a filter do.
- **A result that was made is the same array.** The reader reports a key as
  replaced whenever what reads it changes, also when a result that stood in
  gets its values. The page treats a key as replaced only when another
  result is under it or the same result holds other values than the last
  that were here, the only ones the page can have read. Otherwise the very
  load that had the result made would be cancelled as superseded by it. The
  values the state names do not count: a session or continued work whose
  result other code makes differently was closed without a word, since its
  coloring was that load. It opens with the values made here; the making's
  card ends with "Different from the saved values", and the Computed list says that the
  values changed. The column is read by the categories just made, which may
  be others than the state's.
- **A file's own fields never move.** A computed column is listed after the
  file's and before a person's own in every view's list, whatever its kind,
  in the order its result was mounted, on a mount and after the cells are
  read again. A field load names its place in the list; moving the file's
  fields would end loads of them under way as superseded each time a result
  landed.
- **Staleness by part.** A step is compared by the result it made (by id,
  with the digests of the elements it presents) and by the results it was
  computed from and the keys it was mounted under, found through an index
  kept with the value object. A step that followed the data mapping says
  which of its roles it followed (its outcome's `followed`: "knn latent",
  words of `MAPPING_ROLES`) and is compared by those alone, so an embedding
  turned on later leaves it up to date.
- **The session fingerprint identifies the dataset, not the session.** Its
  cell order is taken over an embedding the file stores (the live view's
  when it is one, else the first enabled one that is), and a key the
  session's own computed elements carry is not asked of the dataset it is
  opened on. A recipe-only result has no values to digest when a session
  opens.
- **The computed data is a reader's, not an adapter's.** Reading the open
  dataset's cells again (a share of them, more of them, in place or as a new
  reading) gives it a new adapter over the reader it had. The state's set
  stays through it, and what the reader presents is what the reader kept.
  Another reader is another dataset and starts with nothing computed. Keyed
  on the adapter, a read in place emptied the state's set while the reader
  still presented every result: the column stayed a field, `compute.list`
  named nothing, and the `cells.open` step recorded the results as gone.
- **A result the open file holds is the file's.** A copy saved with its
  computed results records them in `uns['cellucid']['computed']` (each id
  with the code of its values and the keys written), which the reader reads at
  opening. A state that names one of those results by the same code on that file
  (a session restored onto the copy)
  is not mounted over the file's arrays: the elements the file holds are
  left out of the mount, the result counts as made (`statusOf` says
  `stored`), every reference by key reads the stored array, and when the
  state names the result no more the array stays, as any array of the file.
  One that names it by other code shows its own values in the element's place.
  The value is unchanged, so the session's hashes are the same on the copy
  as on the original. Weighed against mounting under another key (two
  columns of the same values, and every step that names the key would name
  the wrong one) and against dropping the result from the value on restore
  (the state would differ from the one saved).
- **A step that names a computed array reads it.** Whatever inputs its
  action declares, a step whose parameters name an array the `computed`
  value shown holds records `computed` as an input, and is compared by what
  is under that key: out of date once another result is under it, or none,
  naming the step that did it ({ref}`compute-record-actions`). A step that
  names only the file's arrays records nothing more than before.
- **An analysis on computed clusters reads them, set and run.** An
  analysis's field options are selects whose choices are made from the
  dataset when the form is drawn, so the kind alone never said what the
  string names. An option entry says it (`names: 'obs'`), its action
  parameter carries the annotation, and `analysis.<mode>.set` is found like
  any action. A run names no array in its own parameters: what it computes
  on was chosen by the steps before it. Its definition says where
  (`names(params, before)`), so the run's step is out of date once other
  clusters are under the key, or none, and not when another result lands.
  For the last to hold a run also says which roles of the data mapping it
  read (its outcome's `followed`), as a Compute run does: a layout that
  lands is turned on in the mapping, and a run that read the mapping whole
  was out of date from that step. Weighed against a new option kind for a
  field (the form, the validation and the docs table of every option would
  change for one word of schema) and against reading the run's inputs out of
  its result (the step must know before the result exists, and a run that
  fails has none).
- **An analysis result is the groups it ran on.** Its groups are in it
  under the names the column gave them when it ran, and no capture, save,
  drawing or restore reads the column again or asks the dataset for the
  field. The analyses are captured after every Compute landing, removal and
  move; a result that asked the live column for its groups threw there once
  the column was another one. The record is
  {doc}`../37_decisions_analysis`.
- **A run of an analysis stays compared** (2026-11-16). The `analysis`
  owner says which part a step of `analysis.run` made (its analysis and
  where it ran: the panel, or a window by its number) and what that part is
  in any value: the keys of the result's payload its analysis declares as
  computed (markers `stats`, dot plot `summary`, composition `composition`,
  correlation `data` and `metadata`, differential and signature every key),
  with every shared value written out. So a run's step is still looked at
  after another analysis was opened, set or run and however its result is
  drawn, and is out of date once what it was computed on changes. The part
  cannot be the result's kind and provenance (provenance holds nothing of
  the column's content, so after "other clusters under the key, then Run
  again" the old run's step would stay out of date for good), nor the whole
  saved result (it holds how the result is drawn, so a display option would
  end the look at the run's step). A reference in an encoded result counts
  every value before it, so the part is taken with the references written
  out (`writeOutResultRefs`).
- **Quick and Detailed are found by the same rule** (2026-11-16). An
  analysis without options says what it follows (`follows` on its entry of
  `ANALYSIS_MODES`); the parameters of `analysis.quick.set` and
  `analysis.detailed.set` are built from it, and `analysis.open`,
  `analysis.pages.set` and `analysis.window.copy` name what such an analysis
  reads when it is opened in a window or given pages. A Quick or Detailed step on a computed column is
  out of date once the column is replaced, and both follow `field:changed`,
  so a column computed again under the same name is shown at once.
- **A data change never rewrites what a person chose of the data**
  (2026-11-16). An analysis option that names a computed column keeps it
  when the result is replaced or removed; the form says the field is gone
  and only a run is refused. Before, restoring settings that named a column
  that had left was refused, so with Quick set to a computed column,
  `compute.remove`, one more Quick setting and then Undo failed, and every
  Undo after it. The record is {doc}`../37_decisions_analysis`.
- **A view carried over a reading of other cells settles what it put back**
  (2026-11-15). `session/view-carry.js` gives the carried domains back
  owner by owner, `computed` among them, then calls `domains.settle` for
  them, as the history does after a move: the computed data presents the
  carried results alone and lets go of the carry's `heavy`. Without the
  settle it kept the ended `cells.open`'s heavy-work question and handed it
  to any result made later, and the reader went on presenting whatever
  stood beyond the carried set.
- **The computed results are back before the names given to them**
  (2026-12-23). A name, an order or a color of numbered clusters holds only
  where the column is known to show those clusters
  (`state/domains/fields.js` `adoptNumberedGroups`), and a reading lists the
  dataset's fields anew, with nothing said of them. So the carry gives the
  computed results, the fields and the highlights back first (`giveBack`), and a session,
  which opens its cells and then puts back only the domains that differ from
  what is shown, has what the reader presents mounted again in between
  (`computed.readAgain`). Without it the names were dropped, and the notice
  said that the clusters had come out different.
- **References.** The tab refers to every result any step of the open
  history names, so undo, redo and a restore from Recently deleted find the
  bytes. A saved state keeps what a person asked for wherever a step names
  it, and what was computed on the way (a neighbor graph) only where work
  goes on from: each branch's tip and the head. The rest is made again from
  its recipe when a move needs it.
- **A step's names are resolved as it found the state, once for the record and
  every comparison** (2026-11-20). Recording resolved them in everything shown,
  a comparison in the step's `before` alone (the domains it changed): a Marker
  genes run changes the analyses and reads the mapping, so at a comparison the
  mapping was not at hand, the run named the grouping column and not
  `var/highly_variable_2`, and another selection under that key left it up to
  date. One function for both (`arraysOfStep`) makes them the same arrays.
- **A computation's plan records what it read, the visible cells included, and
  its roles as it reads them** (2026-11-20; since 2026-12-23 it records which
  cells the view showed and follows none of what hid the others). `positionsOf('visible')` recorded
  the filters, the hidden cells and the views only, so a run on the visible cells
  stayed up to date when another latent space was computed under the mapped key
  with an outlier filter on. The roles are decided as the plan reads them, not
  declared statically: a run on the visible cells with no outlier filter is not
  marked out of date by a latent space mapped later; and `followed` names every
  role read, not only the inputs left to Automatic.
- **Every part a step reads through its cells is what decides them**
  (2026-11-21). With the visible cells' reads declared whole, a computation on
  them read `field-overlays`, whose owner gave no part, and the history compared
  it whole: "Renamed 0 to type1 in leiden" made workflow 1's gene selection, PCA,
  graph, UMAP and Leiden out of date, against provenance's own rule that a rename
  makes no result less current. The owner gains `partRead`/`part`, and the
  visible cells' plan reads `field-overlays`, `expression` and `mapping` only
  while the filters make them decide; the second alone could not serve the
  actions that are not prepared (a highlight, an analysis), whose reads are
  declared. A deleted field keeps its filter in the `filters` value and the
  visibility pass skips it, so deletion is part of what a field decides. A
  category a filter hides, renamed, changes `filters` and `field-overlays` in
  one step and moves no cell: compared in the names of their own state, the
  filters do not see the label, and a filter whose labels come back to the same
  text after renames and other hides names other categories, which only the
  names tell. A user field's categories are renamed in place, so they are named
  by their place, the code its cells hold. Weighed against naming the filtered
  fields as stored arrays by the name shown (a filter can name a deleted field,
  whose name a live field may then carry) and against a gate on "found the
  filters" alone (`filter.outlier` changes the filters and reads its own field).
- **A step records the inputs it took** (2026-11-21). An analysis declared
  `RESULT_INPUTS` for every step, so one on every cell was out of date after a
  category was hidden; `reading(params, before)` narrows a step's record to what
  it took, as a prepared action's plan does.

- **The app writes its reading of what is out of date; Python and R take it**
  (2026-11-21). The part a step read of a value is told by the web app's state
  owners (the field a filter hides cells by, the categories it hides by their
  identity, the pages' cells, the roles a computation followed). Python and R
  compared whole values, so a notebook reported a Marker genes run out of date
  after a merge that makes a column of its own, which the app shows up to
  date, and a highlight stale from a rename, which the app reads stale only
  from the later step that changed its cells. Porting the owners' parts to
  two languages would make three homes of the rule and could not work on a
  session shared as its steps only, which holds no values to compare; a field on
  the model's `History` or `Step` would make every autosaved record carry
  derived state that a move makes wrong. The reading is taken at the head the
  file shows, on the history's own values, and each input carries the app's
  sentence, as a step carries its label, so the words have one home.
- **A delete reads the record** (2026-11-21). The record holds what `reading`
  took and what a plan read, the one thing every later comparison asks. A delete
  that re-applied every declared input ran a Marker genes run on every cell again
  for a filter it never read; one that compared canonical values (user fields
  renamed `user_1`, …) by a part naming a user field by its real id found no
  field on either side, so deleting a step that changed the values of a column a
  filter hides cells by left a highlight of the visible cells showing the old
  cells. Calling `reading` again at the delete would need the state the step
  found, which the record already names.
- **Steps a file recorded with another version are known for the page's life**
  (2026-11-21). Only the file's stamps tell an equal version with another
  parameters shape apart, so the import keeps the steps by id in memory and
  writes nothing into their records: a sentence in each step's `reason` would be
  wrong once this browser runs the version that wrote the file, and the stamps
  in the import's link would be a model change in three languages for a case
  only two builds of one version can make.

### Measurements that justify it

In {doc}`../33_decisions_actions_domains_and_history`, "A prepared action
against an ordinary one" (Node 26.11.1, M1 Pro, 2026-11-15): the stages cost
what an ordinary dispatch does (0.104 ms against 0.105 ms median), an open
reading costs nothing measurable to the actions beside it (0.048 ms against
0.050 ms), and comparing by part costs a walk of 20,000 steps what comparing
whole did (15.5 ms against 15.2 ms).

#### The `computed` domain

2026-11-15; Node, the reader worker in process over a storage on disk, 120
cells, one element a result. They say what the page's side and the history
cost a result, not what a read of a million cells costs.

| A move between two states of | every result another | one result more or less |
| --- | --- | --- |
| 5 results | 2.5 ms (the two mounts 2.3 ms, the page's side 0.3 ms) | 0.6 ms |
| 50 results | 15 ms (14.4 ms, 0.6 ms) | 1.0 ms |
| 200 results | 54 ms (52 ms, 1.6 ms) | 2.5 ms |

The value is about 530 bytes of JSON a result (107 KB at 200).
`history.stale()` over 200 steps that each landed a result: 2.6 ms the first
time, 0.3 ms again, 0.6 ms after one more step. Landing one result into a
state of up to 200, with its step and the captures of the domains that
follow: 2.8 ms median, 4.7 ms for the last ten. No constant came out of
these.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A progress callback into the dispatcher | It shows none and nothing would have read it: the work's owner reports progress where it is shown |
| Array pairs kept in the history's mapping | Wrong for steps before the one that made the array, and a model change in three repositories |
| One function of a value and a step for a part (`readPart(value, views)` widened) | A comparison kept by step would be wrong after a step's record is rewritten in place; "which part" first and "that part of a value" second is kept by two hashes and a small key |
| The cause of an out-of-date input as the first step that moved it away | For a result replaced and made again under its key it named a change that was undone; the cause is the step since which the input has not been what was read |
| Telling the dataset by its adapter | Right until the cells were read again (Decisions) |
| Listing the fields in the reader's order (every numeric column, then every categorical one) | A computed score moved every categorical field of the file, and each move ended a load under way as superseded |
| Waiting for field loads under way before listing the fields again (as a new latent space does) | A load that waits for a result to be made is waiting for the mount that waits for it |
| Recoloring a view from inside the mount when the column it showed was replaced | The same cycle. It follows after the turn, and in a restore the coloring's own domain puts it back |
| Holding the page to "replaced" as the reader says it | A result made on first need cancelled the read that needed it |
| Letting a computation under way land in a history loaded meanwhile | `computed` and `mapping` then differed from the loaded tree's head (Decisions; {ref}`compute-record-actions`) |

### Known limits and open items

- **A delete applies again every Compute step below a deleted step that
  changed a domain Compute may write** (by the action's declared `touches`).
  The work itself is found under its recipe, not computed again; a step
  whose recipe the delete changed is kept, flagged
  ({ref}`compute-record-run`).
- **Steps that set or open an analysis make no part** of the `analysis`
  value, so they are compared whole; a run's step is compared by the result
  it made ({ref}`compute-record-domain`).
- **The comparisons kept are never let go** while the dataset's history
  lives.
- **A reading is taken from what the history shows**: a change made outside
  an action and not yet kept is not in it.
- **Three kinds of history defect found only beyond the seeds the suite
  runs** (a 9,000-seed run of the property test, on the code before this
  work too) are not fixed: a step in a turn its history does not hold; a
  group cutting a turn after `group.create`; a gesture's first value held in
  the pool until the next prune. Three that the widened test brought
  inside the suite's 2,100 seeds were fixed with it (a branch delete that
  joins two lines; undoing "Set as main" after the old main was archived;
  a note on a squashed step), recorded in
  {doc}`../33_decisions_actions_domains_and_history`.

#### The `computed` domain

- **A result the open file holds is taken on the file's word**
  (`uns['cellucid']['computed']`: the id, the code and the keys). A file edited
  since, with the record kept and the column dropped, is not noticed; and a file
  that stores a key its record does not name keeps its own
  array and refuses a computed one under that key (the state's `computed` is
  then not restored, and the load says so). Checking digests at opening
  would read every such array.
- **Steps that set or open an analysis make no part**, so they are compared
  whole.
- **A run in a window is compared by the window's number**; closing an
  earlier window ends the look.
- **A list of records with an item met before the list** is stored item by
  item in an encoded result, so its part reads differently.
- **Before a choice Quick shows the first two fields of each kind**; no step
  names those.
- **Options that name a page still reset inside the page change's step**
  (an analysis's cells set to a page, Differential expression's Group A and
  Group B).
- **An analysis's result line says Out of date without saying that other
  clusters were computed under a result's key**: a result's provenance holds
  nothing of the column's content. The history does (the run's step).
- **Gene signature colors its category groups from the field as it is now**,
  by name.
- A saved state's holder is told once the state is listed among this
  browser's saved states; a holder of a state removed by another tab's page
  is dropped by that page.
- `var`, `varm` and `uns` elements are mounted and carried by the value;
  the page's side follows them only through the data mapping's choices.
- **The one order of fields is held by a contract with a computed numeric
  column**; no method writes one yet, and the reader lists categorical
  columns last, so a browser cannot show a difference.
- **An analysis reads every highlight page** (by their cells): the pages it
  compares are named by id inside each UI's settings record, which no shared rule
  reads, so one page's cells changed marks an analysis of other pages out of
  date.
- **The steps a file recorded with an action this catalogue cannot replay are
  known while the page that imported it is open.** After a reload, a type the
  catalogue lacks and a newer version are still caught by the catalogue
  (`replayableParams`), and an equal version with another parameters shape (only
  two builds of one version can make one: the action-versions contract holds
  every shape change to a new version) is refused by the dispatcher's parameter
  check when dispatched. A line in the State panel's step details would need the
  panel to ask the history.
- **A library export reads staleness with the page's state owners**
  (`getStateDomains()`): it runs from the page, where they are installed at
  start. The golden generator and the test helpers make the page's owners over no
  page (`tests/helpers/owners-without-page.mjs`): settings and layout read the
  page's document when made and name no part, so they are compared whole, as on
  the page.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| `prepares`, `requires`, `plan`, `prepare`, `closePlanned`, `whenPrepared` | `app/actions/catalog.js`, `app/actions/dispatcher.js` | `action-prepare-contract` (toy actions, `tests/helpers/prepared-actions.mjs`), `action-dispatch-stop-contract` |
| The reading, the step's recorded inputs, the chain's group | `app/history/history.js` | `action-prepare-contract`, `history-group-autosave-contract`, `history-v2-turns` |
| Staleness by part, the cause | `app/history/provenance.js`, `app/history/parts.js`, `app/actions/domains.js` (`partRead`, `partMade`, `part`, `holds`, `settle`) | `history-v2-stale`, the history's property test (`tests/history-tree-properties.mjs`: a toy keyed domain held against an independent reading) |
| What a step's parameters name | `app/actions/param-names.js` (`geneAxisSlot`, `geneAxisModality`, `mappedGeneSlot`; the slot of a gene axis and the axis of a slot: `data/anndata/element-slots.js` `slotOnGeneAxis`, `geneAxisOfSlot`, `geneSlotOfMatrix`), `app/actions/schema.js` (`x-array`), `app/history/replay.js` | `computed-domain-contract` (a walk of the catalog over every action with an array-naming parameter), `analysis-options-schema-contract` |
| A delete's re-apply | `app/history/delete-restore.js`, `app/history/history.js` (`reapplyMs`) | `history-v2-restore`, `compute-history-contract` |
| What a step reads of the views and of the expression values | `app/state/domains/views.js` (`viewShownRead`), `app/state/domains/expression.js` | `history-stale-per-input` |
| The value | `app/compute/computed-value.js` | `computed-domain-contract` |
| A person's own field as an input | `app/compute/own-fields.js`, `app/compute/own-groups.js`, `app/compute/recipe.js` (`INPUT_FORMS`), `app/compute/resolve.js`, `app/compute/methods/index.js` (`fieldsReadBy`), `app/state/domains/field-overlays.js` | `compute-resolve-contract`, `compute-methods-contract` (every method that takes a field, run by a column and by a copy of it), `compute-history-contract`, browser `compute-own-fields.spec` |
| Which numbered clusters a result read | `app/compute/clusters-read.js`, `app/compute/own-groups.js` (`keptNames`, `columnNow`), `app/compute/candidates.js` (`askedNow`, `clustersReplaced`, `columnsReplaced`), `app/analysis/shared/dendrogram-order.js` | `changed-clusters-contract`, `analysis-communication`, `dendrogram-order-contract`, browser `paga-overlay.spec`, `compute-rows.spec` |
| The order the cells' values reach a run in | `app/compute/run-order.js`, `app/compute/obs-read.js`, `app/compute/chain.js` (`givenAt`) | `compute-cell-order-contract` (every method, on every order a page can hold the cells in), `kept-code-fingerprints-contract` |
| The page's computed data | `app/compute/computed-data.js` | `computed-domain-contract` (a move, a re-read, a load over a real computation, a result the file holds), browser `computed-domain.spec` (on `compute.neighbors`, `compute.leiden`, `compute.umap`, `compute.remove`) |
| The owner; the mapping by roles | `app/state/domains/computed.js`, `app/state/domains/mapping.js` (`MAPPING_ROLES`, `partRead`, `part`), `app/actions/domains.js` (`DERIVED_DOMAINS`) | `computed-domain-contract`, browser `state-domains-roundtrip.spec` |
| What is said of clusters that came out different | `app/state/domains/fields.js` (`groupsRef`, `showsGroupsOf`, `adoptNumberedGroups`), `app/state/domains/left-out.js`, `app/compute/computed-data.js` (`numberedGroupsOf`), `app/history/history.js` (`restoreTo`, `showLoaded`), `app/compute/resolve.js` (`requireSameClusters`) | `changed-clusters-contract`, browser `computed-session.spec` |
| Fields entering and leaving the lists | `app/state/managers/field/dataset-fields.js` (`adoptObsFields`) | `computed-domain-contract`, browser `compute-first-class.spec` |
| References | `app/compute/refs.js`, `app/history/dataset-history.js`, `app/history/autosave.js` | `computed-domain-contract`, browser `compute-long-day.spec` |
| The session fingerprint | `app/session/session-context.js` (`verifySessionFingerprint`) | `computed-travel-contract`, browser `computed-session.spec` |
| What a session file says is out of date | `app/history/provenance.js` (`staleSteps`, `stalenessOptions`, `staleAmong`, `staleOfRecords`), `app/history/history.js` (`readWhole`), `app/history/model.js` (`StaleStep`, `StaleInput`, `checkStale`), `app/session/history-file.js` (`staleOf`), `app/session/share-scope.js` (`writeSharedHistory`, `sharedStale`), `app/library/library-file.js`; cellucid-python `history.py`, `_history_rules.py`; cellucid-r `R/history.R`, `R/history-rules.R` | `history-model-contract` (every refusal of `checkStale`), `computed-domain-contract` (the saved session's reading after renames and after a filtered column's values change), `session-history-file`; Python `test_sessions.py`, `test_history_model.py`; R `test-sessions.R`, `test-history-model.R` |
| A delete's re-apply; steps of another version | `app/history/delete-restore.js`, `app/history/parts.js` (`partIn`), `app/history/history.js` (`canonicalIds`, `importHistories`), `app/session/app-stamp.js` (`foreignActions`) | `computed-domain-contract` (a delete applies again only the steps whose part it changed), `session-history-file` (`foreignActions` a step), `history-replay-other-dataset` (a step of another shape flagged by a replay, counted on import, flagged by a delete's re-apply, never dispatched) |
| An analysis's option that names a column; a run's `names` and `followed` | `app/analysis/options/option-schema.js`, `*-options.js`, `app/actions/definitions/analysis.js`, `app/analysis/actions.js` | `analysis-options-schema-contract`, `computed-domain-contract` |
| An analysis result is the groups it ran on | `app/analysis/shared/analysis-result-session.js`, `app/analysis/genes-panel/marker-groups.js` (`markerGroupId`) | `analysis-session-results-contract`, browser `compute-first-class.spec` (`markers-kept`, `composition-kept`) |
| The analyses' part of a run; what Quick and Detailed follow; settings kept over a data change | `app/state/domains/analysis.js` (`analysisPartMade`, `analysisPart`), `app/analysis/options/analysis-modes.js` (`follows`, `computed`), `app/analysis/shared/analysis-result-codec.js` (`writeOutResultRefs`), `app/analysis/ui/base-analysis-ui.js`, `app/analysis/ui/analysis-ui-manager.js` (`followPages`) | `analysis-session-options-roundtrip`, `analysis-session-results-contract`, `computed-domain-contract`, `analysis-options-schema-contract`; browser `compute-first-class.spec`, `actions-settings-layout-analysis.spec` |
| A carried view settles what it put back | `app/session/view-carry.js` | `computed-domain-contract` |
| What a step read; the parts that decide its cells | `app/history/parts.js` (`arraysOfStep`, `foundBy`), `app/history/history.js` (`withNamedArrays`, `reading`), `app/actions/definitions/params.js` (`VIEW_SHOWN`, `visibleCellsFollow`, `arraysOfVisibleCells`, `followsVisibleCells`, `visibleCellsFound`), `app/compute/resolve.js` (`planInto`), `app/compute/computed-value.js` (`computedPartRead`), `app/state/domains/` (the owners' `partRead`, `part`; `filtersPart`) | `computed-domain-contract` (a run kept to the highly variable genes; a highlight of the visible cells and a run on them; a computation on categories of a computed column), `compute-history-contract`, browser `compute-workflow-counts.spec` (a rename makes no result out of date), `compute-first-class.spec` |
