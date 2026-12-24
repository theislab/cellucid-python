# Decision record: Compute, the methods and the registry

## At a glance

- **What it is.** A Compute method is declared once, by `defineMethod({...})`: its words in
  `app/compute/methods/<id>.js`, its numbers in `app/compute/kernels/<id>.js`, and one line in `METHODS`
  (`methods/index.js`) and in `kernels/index.js`, which gives it its numbers when the engine's code is here. The action, the agents' tool, the Python and R calls, the form and its tips, the kept kind,
  the data guard and the user guide's method reference are derived from that declaration.
- **Where it lives.** `app/compute/methods/define-method.js` and `methods/index.js`, `app/compute/kernels/`,
  `app/compute/structures.js`, `keys.js`, `recipe.js`; `app/actions/definitions/compute.js`. Tests:
  `compute-methods-contract`, `compute-resolve-contract`, `compute-tools-budget` (the table at the end of the page
  has the rest).
- **What binds it.** All numeric code is the repository's own (2026-11-11). scanpy's own keys and `uns` records,
  and a key the file has is never overwritten (2026-11-11). Words and numbers live in separate modules, so the
  kernel's closure is the code fingerprint of its results (2026-11-15). A result's bytes are a function of its
  recipe (2026-11-15).
- **Numbers now.** What Compute's tools cost each turn of an agent is the ceiling `compute-tools-budget.test.mjs`
  states. Each method is measured against its reference (scanpy 1.11.5, umap-learn 0.5.12, networkx's Louvain) under
  Measurements.
- **Related.** How to add a method: {doc}`../17_extension_point_add_analysis_mode`. The run that executes a method:
  {doc}`11_run_queue_and_price`. The numeric code: {doc}`03_numeric_library`.

(compute-record-methods)=
## The methods and the registry

### What it does now

A Compute method is declared once: `defineMethod({...})` in
`app/compute/methods/<id>.js` (its words) with `app/compute/kernels/<id>.js`
(its numbers), and one line in `METHODS` (`methods/index.js`) and in
`kernels/index.js`. The declarations are part of the page's start; the kernels,
the programs they name and what plans, prices and runs them are the engine
(`app/compute/engine.js`), loaded once the first view stands
([why](#compute-engine-beside-the-start)). They stand in
families (a method's `family`): Prepare's `qc-metrics`
(scanpy's `pp.calculate_qc_metrics`), `qc-flags` (Single-cell Best Practices'
outlier rule), `normalize-total` (`pp.normalize_total`'s size factors), `dsb` ({doc}`30_surface_proteins`), `highly-variable-genes` (`pp.highly_variable_genes`, five
flavours) and `pca` (`pp.pca`), {ref}`compute-record-prepare`; Integration's
`harmony`, `bbknn` and `combat` ({doc}`23_integration`); Neighbors and
embeddings' `neighbors` (`pp.neighbors`), `weighted-neighbors`
({doc}`30_surface_proteins`), `umap` (`tl.umap`), `tsne`,
`draw-graph`, `embedding-density`, `diffmap` and
`palantir-diffmap`; Tissue's `tissue-neighbors`, `neighborhood-enrichment`, `co-occurrence`, `neighborhood-change`, `spatial-genes`, `niches` and `arrange-sections`
({doc}`26_tissue`);
Clustering's `leiden` (`tl.leiden`), `dendrogram`, `label-propagation` and
`label-agreement`; Trajectory's `dpt`, `paga`, `palantir`, `gene-trends` and `velocity`
({doc}`33_rna_velocity`);
Scores' `score-genes`, `score-genes-cell-cycle`, `ulm`, `gene-programs`
({doc}`28_gene_programs`) and `copy-number` ({doc}`29_copy_number`); Quality's `scrublet`,
`decontx` ({doc}`27_ambient_rna`), `layout-quality`, `label-purity` and `batch-mixing`; Conditions'
`condition-enrichment`; Perturbation's `edistance` and `mixscape`
({doc}`31_perturbation_screens`); Cell types' `celltypist`
({doc}`25_cell_type_prediction`) and `ingest`; and Ligand-receptor's `liana`
({doc}`24_communication`). The first build had seven, in two families: Prepare's
four, and `neighbors`, `umap` and `leiden`. Everything else that knows a method
reads the declaration:

| What | Derived by |
| --- | --- |
| The action `compute.<id>`, its parameters, its description, its result | `app/actions/definitions/compute.js`, from the options (`optionParamSchema`), from `does`, `writes` and `inputs[].makes` (`methodSentence`), from `summary` |
| The agent tool, the Python method (`viewer.compute_<id>`), the R function (`cellucid_compute_<id>`), the action reference ({doc}`../30_action_reference`) | the generators that exist, from the action catalog |
| The form of its row, and the (i) tips | `renderOptionsForm` (`app/analysis/ui/components/render-options-form.js`) from the options; `methodTips()`, which the UI's tip registry imports from the methods (a downward import: the methods' words have one home, and no compute module but Compute's own rows reaches `info-tips.js`) |
| What it needs first (a graph the dataset lacks) | `inputs[].makes`: the action's `requires`, the price, the row's status line and the tool's description read the same entry |
| The kept kind `compute:<id>` (the code stamp of its results) | `scripts/kept-code-fingerprints.mjs`, from `METHODS`: the kernel module and what it imports, and, by what the method reads, the modules that hand it the cells, the genes and the library files ({ref}`compute-record-code-covers`) |
| The user guide's method reference ({doc}`../../h_analysis/15_compute_method_reference`) | `scripts/generate-compute-reference.mjs` |
| The data guard's classes (what an agent's tool may answer) | `app/agent/bridge/data-guard.js`, from `METHODS` |
| How the saved AnnData, Python and R write an element | `STRUCTURES` (`app/compute/structures.js`), shared with the packages as `computed-structures.json` |

A method's **recipe** is every value its numbers depend on (the kernel's
`resolve`: the options asked for and the values a rule derives from the
data's size), its inputs (each by slot, key and where it comes from: the
file, or another result's id), its cells (a digest of their original
positions, null for every cell), its seed and its keys. The result's id is
the SHA-256 of the recipe's canonical JSON (`app/compute/recipe.js`). Two
runs with one recipe are one result, computed once.

A result's **name** and the key of each element are decided before anything
is computed (`app/compute/keys.js` `decideKeys`), one rule for two forms of a
name. A **named** method (scanpy's `key_added`: neighbors, UMAP, Leiden, PCA)
takes the name given, else its usual one (`leiden`, `leiden_r0.5`, `X_umap`,
`X_umap_3d`, `neighbors`, `X_pca`), with scanpy's own keys for each output. A
**set** method (scanpy's fixed keys: QC metrics, QC flags, gene selection)
writes scanpy's keys, and a name given is a suffix every key takes
(`total_counts_raw`). `keysAt(method, {params, number})` is the one place keys
follow from a name. A key the dataset holds is never replaced: the usual name
takes the first number free over the method's whole superset of keys (every
output any recipe can write), so a result's keys move as one set (QC on a file
that stores `total_counts` writes `total_counts_2`, `n_genes_by_counts_2`, …
together, whichever families run), and a given name is refused with the one
that is free. Names are compared as a file system compares them (Unicode NFC,
letter case folded: `write/names.js` `folderKey`), so a computed `Means` beside
a stored `means` takes `_2`. A computed element never takes a name Cellucid or
anndata writes for itself (`data/anndata/reserved-names.js`,
`write/names.js` `computedKeyRefusal`: `cellucid_original_position`,
`cellucid_prefix_counts`, the copy's `cellucid_highlight__` and
`cellucid_gene_set__` column starts, `uns['cellucid']`, a frame's index). A
modality's element of a slot a modality has its own of is that modality's:
another modality's key does not hold it, but the global column a MuData stores
for it (`obs['rna:total_counts']`) does, because the page presents both under
one name (`element-slots.js` `presentedRef`, `modalityKey`: the one rule the page,
the mounted view, the MuData view, replay and the names rule read).
`takenKeys({stored, holders})` is the one maker of the keys in use. A computed
result gives its keys only to a run of its own method (`givesWay`), and then
the option *When the key exists* decides: Replace (the default: it leaves
whole, and the notes say so of one computed on other cells), or Keep both. A key held by another method's result, by a run that has
not landed (`computed-data.js` `holders`, `expect`) or by an earlier step of
the same run moves the name to the next number, a given name too, and the
step's notes say whose it is (`beside`). A landing holds to the same rule: one
whose key came to be another method's while it was computed (a history move) is
refused, and nothing is added.

Each element a method writes names its **structure** (`STRUCTURES`): its slot
(`data/anndata/element-slots.js`: where an element is, its form and its axis),
anndata's encoding of it, what a cell outside the result's cells holds (a
missing category, a row of NaN, a masked value, no edge), what a gene the method
did not use holds (`unused`), what landing does with it, and the structure it is
written with (`with`: PCA's loadings and record only with its scores). Fourteen
exist: `obs.labels`, `obs.numbers`, `obs.counts`, `obs.flags`, `var.numbers`,
`var.selection`, `var.flags`, `obsm.embedding`, `obsm.latent`, `varm.loadings`,
`obsp.connectivities`, `obsp.distances`, `uns.record`, `uns.decomposition`
({ref}`compute-record-mounted`).

The methods of a run share one chain of kernel programs
(`app/compute/chain.js` `runChain`): a method after the one it needs reads
that one's arrays where they lie.

Methods share options of the registry's own (`SHARED_OPTIONS`): `cells`
(Automatic, every open cell, the visible ones, a highlight page, or categories
of a field), `key_added` and `if_exists`, which every method has, and `show`, which
a method has where one of its outputs has something to show
(`structures.js` `showsWhenDone`: it lands as a colour, an embedding,
components, a graph, a gene selection or an overlay). A latent space, or an
output the data mapping takes when it names none, is taken whether asked or
not, and a record is read elsewhere: such a method asks no question whose
answer changes nothing.

**What a declaration can say** (`define-method.js`):

- **Option kinds of the data**: `expression` (a matrix as Data mapping names it,
  `X`, `raw`, `layer:<name>`, or null for the counts), `labeling` (a categorical
  obs key, or null for what its `automatic` says: `none`, `sample`, `cluster`, or
  `identity`, cell types before a clustering by the one ranked order of
  `field-roles.js`), `genes` (a
  boolean column of the gene axis read, or null for the newest gene selection)
  and `result` (a computed result as `slot/key`, `<modality>:slot/key` for a
  modality's own element). Each has one validation, one `describeValue` case, one
  action-parameter case, words in the reference and a refusal by the context.
- **A choice the data rules out** stays a choice: `unusable(context, record)` on
  a fixed choice, refused with `<label>: <reason>`, drawn disabled with its
  reason, listed in the reference as "when the data allows it". **Automatic is a
  real choice** (`auto`) that the kernel's `resolve` turns into the choice it
  takes and writes into the recipe; the drift test fails a recipe that keeps
  `auto`.
- **Inputs of every kind** (`INPUT_KINDS`: latent, graph, labeling, labelings,
  genes, families, expression, result), each with its slot, option kind and words; a
  `labelings` input is a list of labelings, planned as one labeling input a key
  (`<role>.<i>`, `inputOfRole` and `inputsAt` give each instance as a labeling), so
  every reader of a labeling reads each unchanged; a
  `result` input names the method whose result it reads (`of`) and the roles read;
  `makes` is allowed on latent, graph, genes and result inputs
  ({ref}`compute-record-mounted` has how each is found).
- **Outputs by the parameters**: `when(params)` with its clause `writtenWhen`;
  `each: '<flags option>'`, written once a value as the instance role
  `<role>.<value>`, or `each: {list: '<labelings option>'}`, once a labeling as
  `<role>.<i>`; a key that `follows` another output's family with the same `each`
  follows it instance by instance. `method.superset` is every output any recipe writes;
  `outputsOf(method, params, {varAxis})` is one recipe's, in the slot of its gene
  axis (`raw.var`, `raw.varm` for a run on `raw.X`).
- **Summary lists** (`numbers`, with `length(params)`, a function of the recipe)
  and numbers answered only for some recipes; `compute.result`'s summary is one
  type a key across every method.
- **Diagnostics** name plots: `{id, title, plot, reads: {summary, elements,
  inputs, ranked?}, axes?, when?}`, a plot reading the result alone and only what
  it declares; a plot of points declares its `axes`
  ({ref}`compute-record-prepare-ui`); `notes(summary)` are its sentences. An
  output may declare `cellTotals` (each cell's total of the matrix read), which a
  median target is taken from; `cellTotals: '<role>'` is of the matrix the method
  makes as that output, which divides it too.
- **References**: `scanpy` may be null or an `experimental.` function;
  `reference(params)` says what a method stands for where that is not one scanpy
  function (`{package, function}`, or a paper `{paper, words, call}`), and
  `referenceWords` writes it in the method's sentence, the recipe and the
  reference page.
- **Kernel parts**: `widths(resolved, shape)` for an output that is an array of
  rows; `marked(resolved, shape)` for a method that writes a gene selection (the
  most genes it marks, which a price reads instead of the values);
  `chain(resolved, shape, fed)` told which inputs the run makes and their widths;
  `reads`, outputs read into the page once the steps ran; `ended(made)`, values
  read that the method cannot compute from, which refuse the run; `examples`,
  the shapes the comparison and the determinism spec run.
- **The drift test walks a parameter grid** (`parameterGrid(method)`): each of a
  method's own options moved alone to each value its declaration names, each
  point resolved as a run resolves it. Over the grid every output written is in
  the superset and every superset output is written somewhere, an output with
  `when` is written by one recipe and not another, no recipe keeps `auto`, and
  the scanpy line calls what the recipe stands for. The same checks run on a
  method that uses every part (`tests/helpers/compute-example-method.mjs`) and on a
  broken copy of it.

**What a step says is said of the recipe that ran.** A Compute step's label
(`describe`, one line of a history row: "PCA: 50 components"), its sentence
(`sentence`, what the methods text says: the cells it ran on, `cellsWords`;
the values it read, `normalizedWords`; its results), its lines (`code`: the Computed details' block titled by the
name of the package or paper the recipe stands for, *In scanpy*, *In
Palantir*, and `compute.result`'s `reference_line` beside that name,
`reference`), what it stands for (`reference`) and what it
cites (`cite`) all read one set of params, `define-method.js`
`resolvedParams(method, asked, recipe)`: the recipe's params (every Automatic
choice as it was taken, the total the values were normalized to) over the
options asked, over the method's defaults. Before a run (a declined
confirmation, a pending agent action, an outcome of null) the same function
gives the options asked, and an Automatic choice is said as one. A step's
outcome holds what it needs to be said again from its record alone: `resolved`,
the recipe's choices, numbers and lists (scalars and lists only, so the action's
result schema stays closed: `definitions/compute.js` `resolvedSchema`), kept by
the history beside `arrays`; `methods/index.js` `recipeOutcome(method, asked,
recipe)` is the one place the run and the golden generator take `resolved` and
`cite` from. A step's sentence and its pseudocode line name what the run read as
well: `saidParams(method, asked, outcome)` gives each input option left to
Automatic the element its role read (the outcome's `reads`), so both say
`X_pca_harmony` where the person left the space alone, and the line
(`compute_neighbors(use_rep="X_pca_harmony")`) is a call that asks for the same
again. What a method's own sentence does not say is added to it
(`definitions/compute.js` `sentenceOf`): each option asked away from its default,
by its label and value. The contract test holds every method to it, option by
option. Gene selection's and PCA's labels name the values
they read ("Selected 4,000 genes by seurat dispersion of values normalized to
10,000 · log1p", "Computed PCA of values normalized to 2,471.5 · log1p", "… of
Pearson residuals", "… of the values as stored"), and the column each cell's total
was read from where it was not summed ("… normalized to 10,000 by
obs['total_counts'] · log1p": `storedTotalsName`, which `resolved.totals` holds); QC flags' label says its
mitochondrial outliers wherever the recipe flags them. A cite entry is `{text,
doi, when?}`, `when(params)` saying the recipes it applies to:
`define-method.js` `citesOf(method, params)` picks a recipe's, `methods/index.js`
`citeText` joins them with "; " (the outcome's `cite`, the methods text, the
pseudocode's `# Cite:`, the report) and `citeLines` gives them a line each. Gene
selection's flavour rows carry their papers (deviance Townes; Pearson residuals
Lause; seurat_v3 Stuart and Cleveland's loess; seurat Satija; cell_ranger Zheng),
PCA cites Lause et al. only for Pearson residuals, and neighbors cites Dong et
al. (NN-descent) only where the search is not exact.

**The lines run as they stand.** A method's lines (`code(params, read)`) are
written from the recipe's params and from what its run read: the recipe's
inputs by role (`methods/lines.js` `inputsRead`), since an input left to
Automatic (the mapped graph, the latent space, the matrix, a gene selection,
another method's result) is in the recipe only. They run on the dataset's
AnnData (`adata`) with its earlier results in it, after `import numpy as np,
pandas as pd, scanpy as sc` (and `palantir`). The pieces are said once in
`methods/lines.js`:

- the cells: `adata`, or a copy of the rows in `subset`, since scanpy writes
  into the object it is handed, and two lines on `adata[mask]` would each
  write into a view that is thrown away; cells only the page knows are asked
  for in a comment;
- a category: by what its column holds, since pandas finds no cell by the text of
  a number, and neither it nor R by that of yes and no. A recipe holds each category as its column
  does (`1`, `2.5`, `true`), under the name the file has for it where the page calls it
  otherwise (`kernels/labeling.js` `chosenRecipe`), and `pythonLiteral` and `rCategory`
  write it so. What a result names by such a category is its text (`chosenNames`). The
  cells of a run are not in its recipe by name: the result notes them as the
  dataset holds them (`cellsBy`), and `candidates.js` `cellsHeld` gives them to
  the lines. A function that takes text only (`sc.tl.leiden`'s `restrict_to`,
  Palantir's `find_terminal_states`) is given a column of text beside the one of
  the file (`asTextCode`). An action takes a category by its text, so what is
  asked again (`askedNow`: Run again, Carry over, a replay) names it by that;
- the matrix: a layer by its argument, `adata.raw` as an object of its own;
- the object of a MuData, before a method's own lines (`codeOnFile`): the
  modality its matrix, or else its graph or array, is of (`adata =
  mdata.mod["rna"]`), else the whole object (scanpy's functions that read no
  genes take a MuData). What the run read of the cells is put on it under the
  name Cellucid shows: a modality's own `rna:n_counts` is `n_counts` in the
  modality, and a column of the MuData's own is in no modality. What an earlier
  run made has two places: where that run's lines wrote it, which is the
  modality, and the whole object, where Cellucid's own files hold it, since a
  graph or a clustering is of the page's cells; the lines ask which (`held`).
  Of a result every element read comes along (a diffusion map's eigenvalues
  with its array). So no method asks what the file
  is, and one that names a new column is right on a MuData too, as long as the
  column is one of its inputs;
- the graph, by scanpy's neighbors record. What scanpy 1.11.5 needs of one:
  `tl.diffmap`, `tl.dpt` and `tl.paga` build `Neighbors`, which reads
  `params["n_neighbors"]` of every record that has params; `tl.umap` reads
  `params` (and its `method`); all four refuse a graph that has no record.
  None computes from `n_neighbors` here. A record is added with `setdefault`
  where the file may have none, not at all where a neighbors result wrote it,
  and under the graph's own key where no name says a record; PAGA on a graph
  with no distances gets one whose distances are the graph, which is what the
  app counted. The record's `n_neighbors` is the graph's entries a cell.
  `tl.leiden` takes the graph itself;
- the root: the row of an original position
  (`obs["cellucid_original_position"]` where the file has it), or the earliest
  cell of a category, in the cells the line runs on;
- Palantir's cells: its line runs Palantir on the cells with coordinates
  (`palantir_of`, the rows of the multiscale space that are finite) and writes
  its results back on every cell, none on a cell left out: Palantir's
  neighbour search stops on a row of NaN ("Input X contains NaN"), which
  Cellucid's maps hold for a cell with no edge (the chain "Palantir, and gene
  trends along its lineages" runs it on Pancreas with four such rows);
- what is run first, as a comment, when what is read is another method's
  result;
- an option the package has not, set to another value than its usual one: by a
  line that computes it, else by a comment that says the package takes none, so
  the lines never pass for a recipe they leave part of out
  (`compute-methods-contract` walks every method's options).

`scripts/generate-method-lines.py` runs chains of lines
(`scripts/lib/method-line-cases.mjs`) on Pancreas and the PBMC, and on a MuData
of two modalities made of Pancreas, and keeps the lines that ran, each with the
packages it ran on. A chain is in Python or in R and runs
in the first reference environment that holds its references
({ref}`compute-record-quality-graph-tools`, "Where the methods' lines run");
`compute-method-lines-contract` holds the methods to them with no Python. The
lines are drawn with their breaks (`white-space: pre-wrap`), so a copied block
is Python or R, as the method's reference. scry's R line is not run (scry is in no environment). PAGA's and
Leiden's lines ran on scanpy 1.12 (`palantir-ref`; igraph is GPL and in neither
1.11.5 environment): scanpy's `_paga.py` of the two versions differ in one line
of model v1.0, which the app does not use. The normalisation lines change the object they run on, as scanpy's
do, so a chain that normalises twice needs the counts back.

**A kernel refuses by code.** A kernel throws `KernelRefusal(code, facts)`
(`numerics/refusal.js`, a `RangeError`, so the reference's `recipeAt` still reads
it as "this recipe is refused"), and so does a program whose plan meets data it
cannot compute; a method words each code in `refusals`, and the plan
(`resolve.js`) refuses the run with `refusalSentence(method, refusal)`, or the
run (`run.js`) says one a program met in the same words. The
plan refuses a scope of no cells before any kernel is asked. Data that can give
no result (no neighbor, one place, one value, no category, no gene left) are
such a refusal, never a result of missing values with a note, and never an
engine's `RangeError`: a sentence says why, and which option to change.
`compute-awkward-data` runs every kernel example with its inputs emptied, made
constant, made `NaN` or infinite, or cut to one cell or one group, and fails on
an end that is neither a result nor a code its method words.
`kept-code-fingerprints-contract` holds that no module of a method's kept-code
closure holds a phrase of three words or more of any of its refusals, so
rewording a refusal remakes nothing kept.

**A kernel gives examples** (`examples`: small runs of the whole method, each
`{name, params, run(rng) → {shape, inputs}}`, `inputs` by role, drawn from
`numerics/rng.js` `makeStream(1)` and the numerics' example helpers):
two or more a method. `tests/helpers/kernel-examples.mjs` turns an
example into a run's entry (`exampleEntry`), runs it through the page's engine
path (`runOnChain`: `runChain`, `openChain` on the pool, the fills, the outputs
read before the chain closes, `elements`, `summary`) and says it as digests
(`recordOf`); it imports only the app's modules, so Node and a page run the same
code. `compute-kernel-examples` (in `npm test`) holds every example to one record
in one thread with its units reversed and its matrix in blocks of 97 entries and
by genes, and on the page's pool on 2 and 3 workers on both transports;
`compute-properties` draws the examples by other seeds and holds all a method
writes, its graphs, tables and records too, to the same answer with its cells or genes in another order, its categories listed
otherwise, its counts at another scale where it normalizes them, and every cell
twice where a cell's number is of itself, shares and means;
the `compute-determinism-methods-*` specs run them in every engine (a test a
kernel in each configuration, beside the programs' and the analyses' statistics) and `scripts/compare-determinism.mjs`
holds the engines to one result in each section. A method added without examples
fails by name; an example's edit moves the kernel's kept-code fingerprint, as a
program's does. The inline mirror refuses what the engine refuses: `computeInline`
refuses a handed array longer than its planned input (neighbors with `n_pcs` 5 of
9 columns, handed the whole latent, had run inline on 54,000 values read as
10,800 cells of 5 columns).

`tests/compute-methods-contract.test.mjs` walks `METHODS` and fails with one
sentence for each thing a method lacks: a kept kind that covers its kernel
and no words, its options' labels and help, its tips, its action as the
options derive it, a recipe it can say in words, a result of each structure
it writes in the golden history, its scanpy line, a validation test, a price
that never falls with the cells, its section of the reference and of the
guide, its data-guard class, and a row of the first-class matrix for each
structure; `compute-diagnostics-contract` names a diagnostic with no builder.
Adding a method is {ref}`adding-a-compute-method`.

**What follows from the registry.** A method, an option kind or an input kind
added later reaches every place that names them, or a test fails naming what
is missing:

- **The agents' instructions** name the compute methods from the registry
  (`app/agent/instructions.js` `COMPUTE_METHODS`, from `familiesWithMethods()`:
  each method's title in the order of its family's row). The drift test holds
  that every surface's instructions name every method by its title.
- **The docs.** The generated method reference names each method's agent tool,
  Python method (`viewer.compute_<id>()`) and R function
  (`cellucid_compute_<id>()`). The Python and R pages and the user guide's "In
  Python and R" and "For agents" paragraphs give the naming rule and point to
  the reference, enumerating no method. The guide's table of methods is held by
  the drift test: every method's section must have a row that links it.
- **Options that name data.** The drift test asks for `means` of every option
  whose values come from the data: every option kind but those a person types
  (number, boolean, text), unless the option lists its values or is one every
  method has. A kind added to `OPTION_KINDS` is treated as data until it is
  listed with the typed kinds, so it cannot pass unseen.
- **Input kinds.** Every entry of `INPUT_KINDS` says whether the field it names
  groups the cells (`groups: true|false`, checked as the module loads). The data
  guard derives a Compute step's grouping fields from it (`groupingFields`). The
  resolver's lists of every kind (`KIND_ORDER`, and `FILE_HOLDS`, what a file
  must hold for a recipe's input to be made again, read by
  `fileInputMissing`) are held to `INPUT_KINDS` by `requireEveryInputKind` as
  the module loads; gene families have their rule (nothing to find: they are
  patterns of gene names). The recipe planner's chain over kinds throws on a
  kind it does not plan, as the run planner's and the run's fills do.

#### A reference is named as its authors write it

Each row of `define-method.js` `REFERENCE_PACKAGES` holds the package's name in words (`name`:
scanpy, Palantir, SciPy, scry) beside its language and call prefix; a paper's name is its `words`.
`referenceName(reference)` gives either. `compute/actions.js` `details()` names what a result stands for from the
same params its lines are written from (`resolvedParams`), so the title and the line cannot disagree, and both the
Computed details and `compute.result` read that one value. The details title the lines "In <name>" and the
differences "Where it differs from <name>"; the reference page (`generate-compute-reference.mjs`) titles a method's
differences by the names of every reference its recipes stand for on the stated shapes ("scry and scanpy" for gene
selection; the paper's name for QC flags).

#### A maker's options have one rule

`define-method.js` `makerParams(maker, input, params, cells)` is the options a maker made first runs with: its
defaults, the options handed on (`makes.pass`), those the method sets (`makes.sets`). `resolve.js` `defaultsOf`, the
golden generator and the method contract call it; the contract's own copy is removed. The golden generator's copy
left out the scope option (`cells`), which its `run` replaces with the golden's cells anyway: the golden is byte for
byte the same (`generate-history-golden.mjs --check`: current; a planted change on that path is caught: stale).

#### Two errors no defined method can reach

`resolve.js` threw "its kernel is sized by the input '<role>', which it does not read" and "its kernel is sized by
what it reads, which a step of the same run never makes". `defineMethod` refuses both definitions (`requireSizedBy`:
a role that is no input; a role made first when missing), and only an input with `makes` is fed by a step of the run
(`fedBy`, `feedOf`), so both are removed; a comment names where the rule is held.

#### A pin that said nothing

`tests/compute-resolve-contract.test.mjs` pinned the layout method ids with a bare `deepEqual`. The list is now
every method that lays a graph out from its latent with `n_components` and `init_pos` (what the walk asks), with a
guard that names what to give when it is empty; a new layout is walked with no edit.

#### Words of a result, a push and the annotation's start

- **A recipe's rows name each thing once.** An input named by an option the
  recipe records (DPT's and Palantir's root, Palantir's terminal states,
  PAGA's groups, gene trends' pseudotime, QC metrics' gene families, gene
  selection's batches) is said in that option's row, after its value:
  "Groups: clusters; obs['clusters'] (stored in the file)". An input of no
  option, or of one the recipe does not record, keeps a row of its own. The
  details table and `compute.result` said the root (and the groups,
  pseudotime, gene families and batches) twice, under one label.
- **Whether a landed result is shown** has one home, `computed-data.js`
  `land`: shown as asked, or the view in focus shows an embedding the result
  wrote. A push and a computation read it alike: `embedding.push` and
  `graph.push` answer `notes` (why the landing showed less than asked) and
  `shown`, and a pushed embedding the view takes unasked (it showed none) says
  `shown: true`, as a computation does. The catalog's result schema declares
  both, and Python's and R's requests hand them back unchanged. The time of a
  landing is counted as a shown one only when it was asked to be shown, which
  is how the price predicts it.
- **Manage annotation starts on a categorical obs column** (the one the view is
  colored by, else the first), never on a column of an obsm frame, which no
  other default does (`first-coloring.js`, the analyses); a frame's column is
  listed and can be chosen.

#### One home for each rule

- **The layout of a graph of groups.** `numerics/force-layout.js` holds the
  whole rule: the parameters' check (`requireGroupsLayout`), whether a pair is
  laid out and counted as an edge (`reachesThreshold`: at the threshold it
  is), the edges in the record's order, each pulled by its connectivity
  (`layoutEdges`), and the steps the iterations run in (`forceLayoutStep`:
  about 2²⁰ pairs of nodes a step, one iteration at least). `paga` reads its
  pairs off the upper triangle of its connectivities and keeps the edges in
  place; `paga-start` reads a record's list. A test lays one record out by
  both, in 2 and 3 dimensions and at three thresholds, and holds the places to
  the same bytes.
- **What two kernels share is a small module of its own**, never an export of
  one of them, because a kernel's code fingerprint covers every module it
  imports, whole: `kernels/eigen-recipe.js` (`SMALL_SEGMENT`, 160, a property
  of the solver where one thread's two costs cross, taken by the diffusion
  map, Palantir's diffusion maps and UMAP's spectral start; `DIFFUSION_EIGEN`,
  9 columns beyond the components, degree 20, 8 rounds, taken by the first
  two; UMAP's start keeps its own block, degree and rounds, 8, 20 and 10,
  measured apart and changed apart), `kernels/root.js` (`rootRecipe`,
  `originalOf`: DPT, Palantir) and `kernels/palantir-knn.js`
  (`PALANTIR_METRIC`, `listedOf`: Palantir's two methods). A step's label
  says its root by `methods/lines.js` `rootWords`.
- **The original position of each open cell.** `data/cell-priority.js`
  `openOriginalsOf(subset)`: the opening's own order, else its kept cells,
  else null. `anndata-file-source.js` `sharedOpenCells` (how many first open
  cells two identities share) and the reader's mounted elements
  (`reader/mounted.js`: the open cells' rows, and a modality's rows on them,
  through `_openOriginals`) take it from there. The mounted elements read
  `openOrder ?? fileRows`, the same value: every opening with file rows has an
  open order, set as it is resolved or read beside the structure and settled
  before the open finishes, so before anything is mounted. The identity's own
  per-cell form (`cell-identity.js` `originalAt`) stays the definition the
  helper names: that module is in the converted stores' fingerprint (a change
  to it makes every store a browser converted again), and `cell-priority.js`
  imports it.

#### What a method declares reaches its recipe, and drift says what is missing

- **Every option reaches the recipe.** A result's id is its recipe's, so an
  option a kernel's `resolve` drops would give two different results one id.
  `compute-methods-contract` walks each method's parameter grid: at every point
  that shows an option and is not refused, another value of it must change
  what the kernel resolves or show or hide an input's option; an option that
  names an input or is handed on to an input's maker is held there. One point
  that passes is not enough: a kernel can drop an option with one flavour
  alone. No method needs an option outside its recipe, so there is no
  declaration for one.
- **One example method.** A root, terminal states and a pseudotime are in the
  example the plan and the form are walked with. A labeling made first stays
  a variant in the registry contract, and the example's labeling reads every
  cell together (its role's entry of `shape.labelings` null).
- **A drift failure names the method and the command** that makes what is
  missing.
- **A withheld number is found in a text as a number of its own.** Matching
  its digits anywhere found them inside a step's time in milliseconds, about
  0.14% of the times in a month.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | All numeric code is the repository's own, written from the papers and from permissively licensed references | The readers of HDF5 and Zarr are the app's own for the same reason: one result in every engine needs code the app controls to the last operation. `leidenalg`, `igraph` and `louvain` are GPL and cannot be ported into a BSD-3 project | A third-party numeric library, at run time or compiled in |
| 2026-11-11 | scanpy's own keys and `uns` records; a key the file has is never overwritten | scanpy, scVelo and CellRank read the saved file as their own | A `cellucid_` prefix on what Compute writes |
| 2026-11-14 | A key another computed result holds is replaced by default, with Keep both as the other choice | Running a step again must replace what it made, as scanpy does; side-by-side results are asked for, not accumulated | "The next free number" on every run |
| 2026-11-15 | Words in `methods/<id>.js`, numbers in `kernels/<id>.js`; a kernel imports numeric code only | The kernel module and what it imports are the method's code fingerprint. A label or a tip in that closure would make every kept result again when it is reworded | A method in one file |
| 2026-11-15 | A kernel's `elements` reads what the recipe holds (resolved values, inputs, keys), never the options as asked | A result's bytes are then a function of its recipe, so one id is one result | A record that holds a seed nothing drew from |
| 2026-11-15 | An exact neighbor search records no seed | It draws nothing: under every seed it is one result, computed once | A second result for a seed that changed nothing |
| 2026-11-15 | The `uns` records are scanpy's own, key for key (`uns['umap']` holds `random_state` only when it is not 0; a named neighbors result prefixes its matrices) | scanpy's readers take a saved copy as their own; `tl.umap` and `tl.diffmap` were run on the record | A record of Cellucid's own shape |
| 2026-11-15 | A given UMAP name is the key of the embedding and of its record; only the usual names leave `X_` off the record | scanpy's `key_added` writes both under the name given | `uns['mine']` beside `obsm['X_mine']` |
| 2026-11-15 | A file's key moves a usual name to a number; `if_exists` then decides among computed keys | Run again on a file that stores `leiden` must replace `leiden_2`, not add `leiden_3` | The first rule written: the next number free of the file's and the mounted keys, on every run |
| 2026-11-15 | A resolution other than 1 is a column of its own name (`leiden_r0.5`); three dimensions are `X_umap_3d` | Several resolutions and both layouts stand side by side; the data mapping already reads `X_umap_3d`. scanpy writes `X_umap` for either: a documented difference | A second run replacing the first |
| 2026-11-15 | `n_neighbors` has scanpy's meaning: it counts the cell itself | One number means one thing in the form, the scanpy line and the saved record | Counting the other cells only |
| 2026-11-15 | A row of the latent space with a value that is not finite stays in the cells asked for; the programs leave it out themselves (no neighbors, no position, no cluster) and the result counts such rows | The cells of a result are then what was asked, read once, and the count is a function of the recipe and the data | Reading the latent first to take such cells out of the scope (a second read, and a count that belonged to one run) |
| 2026-11-15 | An edgeless cell is in no cluster (a missing category); a cell a layout did not place has a row of NaN | The same value a cell outside the result's cells holds, by the element's structure; scanpy makes singletons, a documented difference | A cluster of one cell for every cell without an edge |
| 2026-11-15 | The options methods share carry no words in a tool; an annotation (`x-doc`) carries their words for the Python docstrings and the R help pages | They are said once in the agents' instructions: each word in a tool is sent with every request of every turn. The packages' pages still say what `cells`, `key_added`, `if_exists` and `show` do | A description of `cells` in every tool; help pages that give only a default |
| 2026-12-23 | The shared options have a version of their own (`SHARED_OPTIONS_VERSION`), which every method's action version counts from | `cells` starts on Automatic ({ref}`which-cells-a-run-takes`; why is in {doc}`../37_decisions_analysis`): one default changed in every method's action. A version in each declaration would be the same edit in every method, and forgotten by the next one | A bump in every declaration |
| 2026-12-22 | *Show when done* is an option of the methods whose outputs have something to show, by one rule over the declared outputs (`showsWhenDone`) | PCA, the three corrections of Integration, the dendrogram, gene trends and Ligand-receptor asked it and nothing followed: a question whose answer changes nothing | A switch each declaration sets, which could say other than its outputs do; the option shown off |
| 2026-12-22 | A library file is called in a sentence by the title the library's list gives it, which the step's outcome holds | The methods repeated the titles: a new network or list had to be named in two repositories | Reading the list when a sentence is said, which would need it at every replay and in every package |
| 2026-11-15 | A method's tool carries every option it has (since 2026-11-25 a tool is lean and `compute.options` lists every option, {ref}`compute-record-trajectory-page`) | An agent can do what a person can | Options hidden from agents |
| 2026-11-15 | A string parameter that names an array says its slot (`x-array`), left out of a version's shape and of the tools; a result named as `slot/key` in one string is annotated `x-array: 'slot/key'` | A replay on another dataset names the array made there under another key; the annotation changes no value a parameter accepts, so it is no new version of an action | A list of such parameters kept beside the replay; an object form of a result's name |
| 2026-11-15 | The best latent space is ranked by name only (`utils/field-roles.js` `latentRepresentation`), and a name no convention holds is not guessed | A 30-column array of unknown meaning is not a latent space to compare cells in; the method asks which | Neighbors of spatial coordinates or of a batch-effect matrix |
| 2026-11-15 | A kernel checks its programs' parameters and a run of the real size in `resolve` | A run the programs would refuse (a curve with no power, more entries than a row pointer counts) is refused when it is planned, not after its inputs are read | A refusal minutes in |
| 2026-11-15 | UMAP's `alpha` is scanpy's learning rate, the rate its epochs start at (default 1): a parameter of the layout program, recorded in the recipe, an option of the method under More options | scanpy has it, and a layout that starts nearer rest is asked for. An epoch's rate is `alpha * (1 - epoch / epochs)`; times 1 it is the same double, so every layout made with the default has the bytes it had before the option (checked by digest, below). The first build offered none, since the program's step fell from 1 to 0 and took no rate | No option; an option the numbers ignore |
| 2026-11-15 | A method's own option carries its words (its tip in the form) to the Python and R help through `x-doc`, wherever its parameter has no description | The generated help said only "Default 2" for `n_iterations`, `random_state` or `resolution`; a tool is not sent `x-doc`, so the tools' size does not move | Words in every tool; help pages that give only a default |
| 2026-11-15 | A method's sentences on how it differs from scanpy say what was measured | Leiden's said "the modularity reached is as high" as igraph's; at resolution 2 it is 0.0001 to 0.0002 under igraph's on two of four seeds, inside the spread between seeds ({ref}`compute-record-numerics`). It now says so. The tip of `n_iterations` said two iterations give clusters as good as running to the end, which nobody measured; it says what scanpy advises for its igraph flavor | A claim of quality no run holds |
| 2026-11-17 | A select, segmented or flags option keeps fixed choices; the data only says which it rules out (`unusable`) | A choice list made from the context loses the tool's enum, the reference's list and the drift test's grid: an agent could not name a flavour, and a flavour nobody checks could pass | Choices made from the data (apart from a select of the dataset's fields or pages) |
| 2026-11-17 | A family of an `each` output is expanded in its choices' order, whatever order the values were given in | One set of values is one list of outputs and one recipe | The order given |
| 2026-11-17 | Numbering is over the superset of keys | A set of keys moves as one whichever flavour or family runs; a QC run without `mt` on a file storing `pct_counts_mt` lands under the same number as one with it | Numbering the keys one recipe writes |
| 2026-11-17 | A name that does not move with its number is refused at definition (two probe bases must give two keys for every role); a key that would number for ever throws, naming the method, the output and the key | Numbering a stored key must always end; the guard catches what the probe cannot (a base that ignores numbers, a reserved usual key) | A loop with a cap |
| 2026-11-17 | Names are folded where the keys in use are built (`takenKeys`), not at the mount; reserved names are compared folded too | The mount keeps its exact "never takes a stored key" check, so a session restored onto a file whose keys differ only in letter case still shows its elements; each reserved name is a folder of the group it is written in, so `uns['Cellucid']` would be one folder with `uns['cellucid']` on macOS, Windows and a folding ZIP reader | Folding at the mount; reserved names compared exactly |
| 2026-11-17 | The reserved names live in a leaf with no imports (`data/anndata/reserved-names.js`), read by every module that writes or reads one | The `computed` code fingerprint covers the names rule; importing them from the reader's layout would pull its code into the closure, and before, four modules restated them | Constants in `priority-layout.js`; copies |
| 2026-11-17 | `_index` is reserved in every frame slot, whatever the frame's index is called | anndata refuses a column of that name when it writes a frame | Reserving the frame's own index name only |
| 2026-11-17 | A pushed embedding or graph follows the names rule of every computed key | Before, a push compared keys exactly and only against the mapping's candidates | A second rule for pushes |
| 2026-11-17 | `code(params)` gets the asked params with the recipe's over them (since 2026-11-25 also what the run read, below); a paper reference names the call its code makes | A recipe holds no `cells` or `key_added`, and the resolved flavour is the one that ran; the drift test finds the call in the scanpy line as it finds `sc.<f>(` | The asked params alone |
| 2026-11-25 | A method's lines read the recipe's inputs (`code(params, read)`) | From the options alone an input left to Automatic was said as scanpy's usual one: another latent space, another matrix, a graph with no record | The graph's key added to each recipe's params (every id of a result changes) |
| 2026-12-24 | The lines compare a category with what its column holds, one maker a language | They named every category by its text, so `isin(["1"])` on a column of whole numbers, or `isin(["true"])` on one of yes and no, chose no cell and said nothing; and a result of such a column could not be run again, its action refusing the number it was handed | The column turned to text in every line: right too, and every reader of the lines would meet it for the few files that need it |
| 2026-12-24 | One maker of the categories a recipe holds, and one of what a result calls them (`chosenRecipe`, `chosenNames`) | The fates of RNA velocity and copy number recorded the names asked, so their lines named a group by what the page calls it; Mixscape named its control by the number its column holds, which no labeling takes, and the run was lost; label propagation sought that number among names and kept the group read as no label, empty | Text everywhere in the recipe: then the lines, and a run made again from its recipe, would have to find out what the column holds |
| 2026-11-25 | A record scanpy needs is added by the line, with `setdefault` | A comment that asks for it leaves the person to know the record's form; overwriting would lose the file's own | `"n_neighbors": 15`, a number nothing measured |
| 2026-12-23 | An option the package has not is said by the lines where it is not at its usual value | The lines of a reference mapping with a weighed vote or its own epochs, of gene trends with other bins, of a purity, an enrichment or a batch mixing with another threshold or fewer columns were the package's default call, which gives other numbers, and said nothing | Saying it at the usual value too: a comment on every run that no choice of the person's made |
| 2026-11-25 | The lines are proved by running them, offline (`generate-method-lines.py`) | Their text was asserted, and two of the guide's lines ran into `KeyError: 'n_neighbors'` | scanpy at test time |
| 2026-11-25 | A UMAP of three dimensions from PAGA starts from an array | scanpy's PAGA start makes two columns whatever `n_components` says, and the layout comes out two-dimensional with no error (found by running it) | Leaving the line as scanpy's own two-dimensional start |
| 2026-11-17 | `compute.result` has no version; `compute.remove` names a result by a modality's element or raw's gene axis too (version 1: no version of it was released before) | A read records no step; a removal's parameter widened | A version for a read |
| 2026-11-17 | A method's title reads as it does inside a sentence ("gene selection") | The status line, the action's title and the guide put it in a sentence ("Needs gene selection") | Capitalised titles |
| 2026-11-17 | A computed result that a newer run takes a key of leaves whole (since 2026-12-22 only a run of its own method takes one): `decideKeys` names the results it displaces (`replaces`), and `withResult` drops each one with every element it presents; Undo brings it back whole | A result's keys are one set: a partial result left beside the new one would be wrong data under the dataset's names (a seurat_v3 `variances_norm` beside a deviance selection, a modularity of clusters that are gone), whichever method wrote it | A per-element replacement (the first build, which left two flavours' columns mixed); a same-method `leaves` list beside `replaces` (it needs the computed index to answer a result's method and still leaves another method's partial set) |
| 2026-11-18 | Every Compute method's kernel gives examples of whole runs, run in Node on the page's engine path and in every engine | A method added later without one fails by name, and its examples reach Node and every engine with no other edit; one runner for Node and the page means only where the arrays come from differs between the witness and a person's run | Examples only of programs; a runner of the test's own |
| 2026-11-18 | What a step says (its label, scanpy line, what it stands for and cites) is said of the recipe that ran, through one function (`resolvedParams`); the outcome carries `resolved` | `describe(params, outcome)` is the action layer's one interface for every action, and a step said again (for an agent under the data guard) needs nothing the step does not hold. The methods text never said the number every value was scaled to when Expression values was left at its default, and an Automatic choice was said as asked | The recorder passing the recipe; a label without the numbers |
| 2026-12-23 | A step's sentence and pseudocode line name the inputs its run found (`saidParams`), and every option away from its default is in the sentence (`sentenceOf`) | A methods text said "computed neighbors" and "Leiden clusters" of a study with two graphs, one of them batch corrected: a reader could not tell which the clusters rest on, nor that the genes were selected by sample | The method's own sentence alone: a method added later forgets an option and nothing fails; the line as the options asked: it named nothing where everything was left to Automatic |
| 2026-11-18 | A cite is of the recipes its `when` says | A gene selection cited every flavour's paper; PCA cited Pearson residuals' paper for log1p values | One citation a method |
| 2026-11-18 | A kernel refuses by a code, worded by its method; the plan refuses an empty scope | A refusal's words in the kernel's closure made every kept result again when reworded; the kernels kept their own copies of the zero-cell refusal | Words in the kernel; wrapping `kernel.resolve` (it made `method.kernel` another object than the kernel's export) |
| 2026-12-12 | A kernel's refusal met while a run is planned or sized is refused as `ActionRefused` (`bad-params`, the method's words) with the refusal itself as its `cause` (`resolve.js` `kernelRefused`), as `run.js` `ended` keeps one met while the run runs | What reads an action's refusal (an agent, a test) tells one from another by `error.cause.code` and its facts, never by the words; one rule now holds at planning and at running | A code field of its own on `ActionRefused` |
| 2026-12-01 | What names every method, option kind or input kind is derived from the registry where the words can be derived (the agents' instructions, the data guard, the method reference), and held by a test where the text is a person's (the guide's table and sections) | A method added later was missing from the instructions, the Python and R pages and the guide's list, and a new input kind could slip past the data guard's own table and `fileInputMissing`'s switch, whose `default` answered "held" | A test that asks the instructions for an exact list (it would pin prose) |
| 2026-12-01 | Lists keyed by input kind are checked as their module loads (`requireEveryInputKind`); `groups` lives on the kind | JavaScript has no exhaustive switch; a module that fails to load fails every test that imports it, with a sentence naming the list and the kind, once a load and at no measurable cost. Whether a kind's field groups the cells is a fact of the kind, and the guard is one of its readers | A table in the guard; a test of each list |
| 2026-12-04 | A kernel's parts are one list (`define-method.js` `KERNEL_PARTS`), a part outside it is refused where the method is defined, and so are a `sizedBy` whose roles are not inputs of the kinds a plan reads values of (`SIZED_BY_KINDS`: an embedding's rows, a labeling's codes) or are made first, whose `sizes` is no generator or whose `measured` is no function, and a `roomFor` that is no function | A malformed `sizedBy` or `roomFor` was kept, and failed only when a run sized its kernel (a TypeError in `resolve.js`) or was refused (`run.js` calling a number); a misspelt part (`sizeBy`) was read by nothing at all. Wave 3 adds about ten methods that lean on these parts | Checks of a kernel's parts only at run time |
| 2026-12-04 | The parts of a method, an input and its `makes` are lists too (`METHOD_PARTS`, `INPUT_PARTS`, `MAKES_PARTS`, with `NAME_FORMS`), which `defineMethod` refuses by and the contract compares with the two example methods | The example method claimed to use every part of the vocabulary and no longer did (no embedding, no `makes.sets`, no `sizedBy`/`roomFor`, no named form). A comparison makes a part added to a list fail until an example uses it | A claim held by nothing |
| 2026-12-04 | Two example methods (`tests/helpers/compute-example-method.mjs`): the set-of-keys example as it was, with its kernel's `ended`, and a second of the named form (with its `argument`) holding an embedding, a graph of its own made at options it sets and read by its distances, the latent that graph was made from, a gene selection it ranks, a version with its upgrader, refusals, and a kernel with `marked`, `sizedBy` and `roomFor` | A name is of one form, so the named form needs a method of its own; the first example's inputs and outputs are what the run contract's plans, three browser specs' forms and the registry contract's variants are written against, so the parts it lacked are held by the second rather than by changing what those read | One example whose named and set forms cannot both be |
| 2026-12-04 | The contract's made-first checks (the chain link and the share-monotone price) resolve each maker at the options a run gives it: its defaults, the options handed on, and those the method sets (`makes.sets`), as `resolve.js` plans them | They resolved the maker at its defaults and never applied `makes.sets`: t-SNE's chain was checked with neighbors at k = 15 under `neighbors`, not its own k = 91 under `tsne_neighbors`. The rule is the plan's; the contract holds it as the plan says it until `resolve.js` exports it | Checking a maker at options no run gives it |
| 2026-12-04 | The drift grid sizes a kernel sized by what it reads (planted embedding rows, and each cell's group where a labeling is named) and prices its chain at those sizes; `measured` gives a series and a time a cell over 0 at every shape | No shape of the grid carried `sized`, so nothing over `METHODS` exercised `sizedBy` | |
| 2026-12-04 | The price reads an input's kind from `INPUT_KINDS`: rows of an obsm element where its slot is `obsm` (`readsObsmRows`), a gene axis read whole where it is `var`, codes where its field groups the cells | Each was a hand list of kinds; a later obsm kind would have been priced as a non-row read with no failure | Hand lists of kinds in the price |
| 2026-12-04 | t-SNE's start is the PCA start of `layout-start.js` (`latentStartSteps`, `checkLatentStart`, `LATENT_START_PROGRAMS`), the steps and check UMAP's and ForceAtlas2's `pca` start take | t-SNE built the same steps from a copy, which followed a change of the start's rule only because both called the same programs. Its results are byte for byte the same (the history golden's `--check` and the kernel examples) | A copy of the start in a layout that offers no choice |
| 2026-12-12 | Compute's actions are version 1 (`compute.dpt`, `compute.umap`, `compute.leiden`, `compute.palantir`, `compute.remove`), with no upgrader | Compute is new in 0.9.8: no step was ever recorded at an earlier version, so an upgrader of one is code for a history that cannot exist | Keeping each change made before the first release as a version |
| 2026-12-22 | A computed result gives its keys to a run of its own method alone; under another method's name the new result is numbered, one a person typed too, and says so. Runs under way hold their keys | Neighbors and Leiden given one name both write `uns[<name>]`: the clusters took the graph they were computed on with them, and the data mapping went on naming it, so the next run failed on an array that was not there. Reference mapping's projection and PCA share `X_pca`, its placement and UMAP `X_umap`. Carry over already numbered past what it did not make | A typed name refused, as for a key the file stores (among computed results *Keep both* already numbers a typed name, and nothing of the person's is at stake); a run replacing whatever has its key; keys decided against the mounted results alone, which two runs queued together passed |

#### A reference is named as its authors write it

- The name lives on the package's row, not in each method: a package a method stands for joins by its row, and the
  method contract fails a recipe whose reference has no name, so a later package (scikit-learn, scib,
  miloR) cannot join without one.
- The name is computed once, in `details()`, not in the list's UI (the earlier `computed-list.js` `referenceNameOf`
  is removed): the agent and the person read the same value.
- `compute.result` answers `reference` (the name, or null for a pushed array), `reference_line` (the lines; empty for
  a pushed array) and `differs_from_reference`, in place of `scanpy` and `differs_from_scanpy`. No alias: there are no
  users. `compute.result` is a read (`version: null`), so no version moves. Its summary was kept within the Compute
  tools' ceiling at the time.
- The line's element class is `compute-reference-line` (was `compute-scanpy`).
- The method part is `differsFromReference` (renamed from `differsFromScanpy`, no alias kept): where a method's results
  differ from what it stands for.

#### Words of a result, a push and the annotation's start

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | Whether a landed result is shown has one home (`computed-data.js` `land`), for pushes and computations | A push answered `shown` only when asked, while a computation said `shown` for an embedding the view took unasked | A rule of its own in `run.js` |
| 2026-12-02 | An input named by a recorded option is said in that option's row | The details table and `compute.result` said "Root" (and Groups, Pseudotime, Gene families, Batches) twice, once by the option's value and once by the input's provenance | Dropping the provenance |
| 2026-12-02 | Manage annotation never defaults to an obsm frame's column | Where a dataset had no categorical obs column it started on a frame's column, which no other default does | |
| 2026-12-02 | A push answers `notes` and, with `show`, `shown` | An agent never heard why a pushed result asked to be shown was not; the catalog's result schema refused both keys | |

(compute-engine-beside-the-start)=
#### The engine is loaded beside the start

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-23 | The page starts with the methods' declarations only. What resolves, prices, runs and searches them, with every kernel and program, is one import (`actions.js` `loadComputeEngine`), asked for once the first view stands or by whatever needs it sooner | No first view needs it, and over a slow link its code was fetched before the page could paint | A static import of a kernel or a program from a module of the start (`startup-code-graph-contract`) |
| 2026-12-23 | What the start needs of a kernel or a program stands in a module of facts beside it (`kernels/facts/`, `numerics/facts/`), which the kernel or the program itself imports | The declarations name a kernel's id, its reads and its sizes; one home keeps the two from drifting | A copy of a number in the declaration |

#### One home for each rule

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | The layout of a graph of groups is one rule in `force-layout.js`, which `paga` and `paga-start` call | Two copies of the threshold, the edges' order and the step size could drift: a record laid out by a start and by PAGA must be placed alike | |
| 2026-12-03 | What two kernels share is a module of its own, never an export of one of them | A kernel's code fingerprint covers every module it imports: `listedOf` in `kernels/palantir.js`, imported by `palantir-diffmap`, would make every diffusion map again on a change to the fates | Exporting from a kernel |
| 2026-12-03 | `openOriginalsOf` lives in `cell-priority.js`, not `cell-identity.js` | `cell-identity.js` is in the converted stores' fingerprint; a change to it makes every store a browser converted again | |
| 2026-12-22 | What a page holds of the cells is laid out in a run's order in one module, `run-order.js`, which is in the code fingerprint of every method that reads a field of the cells | A page holds the cells in the order it opened them (a file stored in priority order, an order of blocks, a share), a run in ascending original position. Codes read in the first and handed over as the second gave condition enrichment, ComBat and BBKNN each cell another cell's sample, under the id of the right result. Which cell a value is of decides a result's bytes as its kernel does | The whole of `resolve.js` in the fingerprint (every refusal reworded would make every result again); a second reader of codes or values, also where only a count is taken |
| 2026-12-22 | A kernel names an array of the cells as one (`given: {ofCells}`), and the chain holds it to the count it is laid out on | A price laid a chain out on every cell and handed it the codes of a part: ComBat, BBKNN and condition enrichment were refused on a part of the cells and on an opened share | A length each kernel checks by itself |

#### What a method declares reaches its recipe, and drift says what is missing

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-03 | Every option of a method must reach what its kernel resolves, at every point of its grid | Two recipes that differ in an option the kernel drops would share one id | A declaration for an option outside the recipe |

### Measurements that justify it

Node 26.11.1, M1 Pro, 2026-11-15.

- **The agents' tools.** `compute-tools-budget.test.mjs` states what Compute's tools take now, in characters of
  compact JSON, and holds them to it: the ceiling is
  raised on purpose, in the change that adds a method or an option, by what that change measured. The
  trail: 11,016 characters for ten tools at wave 0 (10,957 before UMAP's `alpha`), 11,327 with the
  registry's vocabulary, 18,633 for fourteen after wave 1 ({ref}`compute-record-prepare-ui`), 29,085 for
  21 after the trajectory, 54,559 for 34 after wave 3, 58,351 for 36 after wave 4
  ({ref}`compute-record-pictures-cards`), 59,645 with size factors (`compute_normalize_total`, 1,258), 59,772
  with reference mapping's neighbours left to Automatic, 59,828 for 37 with its list of labelings, 66,776 for 40 before
  ligand and receptor inference (`compute_liana`, 2,865), 74,150 for 43 with Harmony (`compute_harmony`, 2,065) and
  cell type prediction (`compute_celltypist`, 2,177), 78,567 for 45 with perturbation strength
  (`compute_edistance`, 1,972), and 80,999 for 46 with perturbed cells (`compute_mixscape`, 2,432). Copy number added
  4,116 (`compute_copy_number`: its positions may be a table of the agent's own, which is a third of it); {doc}`ledger`
  keeps the wave 0 figures tool by tool.

- **`alpha` at its default changes no byte.** One SHA-256 before and after
  the option for every example of the layout program and for the reference
  fixture's three 300-epoch layouts; at the 561,947-cell dataset's size the
  nine elements of a scale run have the digests of the earlier records. With
  `alpha` 0.25 on the fixture the cells are nearer their start after 1, 2, 4
  and 8 epochs (not by an exact share: a cell with several firings in an
  epoch moves from where the last left it).
- **The kept kinds.** `compute:neighbors` covers 6 modules and both
  WebAssembly binaries, `compute:umap` 7 modules, `compute:leiden` 5; none
  reaches a module of `methods/`. Rewording a method's label left its
  fingerprint as it was.
- **Prices of the methods' chains** from the programs' stated rates, 8
  workers on shared memory, 24 dimensions: neighbors 39 ms at 5,599 cells
  (exact) and 51 ms at 5,600 (approximate), 5.3 s at 562,000. No price falls
  from 560 to 562,000 cells, across the size where the exact search gives
  way. Neighbors then UMAP was 76 s at 562,000 with the rates first stated
  and is 37.7 s with the rates as they are stated now
  ({ref}`compute-record-run` has the table).
- **Against scanpy 1.11.5.** On the reference latent the method writes
  scanpy's `obsp['distances']` (same structure, values within 4e-6 relative)
  and `obsp['connectivities']` (same structure, weights within 2e-5), and
  scanpy's `uns['neighbors']`. `tl.umap` and `tl.diffmap` ran on both forms
  of the record the method writes.
- **Against umap-learn 0.5.12.** The method's layout of the reference latent
  (1,200 cells, its own graph, 300 epochs) has a trustworthiness at 15
  neighbors of 0.9467 in 2 dimensions and 0.9594 in 3, against umap-learn's
  0.9466 and 0.9612 at its default epochs.
- **Against networkx 3.6.1 Louvain** run to convergence on scanpy's graph of
  the same latent: the method's modularity is 0.88259 at resolution 0.5
  (Louvain's 0.88259), 0.76846 at 1 (0.76819) and 0.63642 at 2 (0.62326);
  its adjusted Rand index against the planted groups is 0.9775 at 0.5 and
  at 1.
- **The page.** The registry, the kernels and their programs added 95,849
  bytes of JavaScript to the page's bundles (+1.6%).

**The start without the engine** (Chromium with software GL on an EPYC 9745, a link of 40 ms and 10 Mbit/s, five
rounds, turn about; median, least and most): a first visit's first paint 2,980 ms (2,960 to 3,060) with the engine in
the start and 2,604 (2,576 to 2,708) beside it. On a fast link, and on a later visit, nothing changed by more than the
spread. A run asked for right after opening landed no later in any engine (Chromium 2,293 and 2,242 ms, Firefox 2,376
and 2,332, WebKit 2,623 and 2,712).

**t-SNE's price by its own neighbours** (Node, 50 columns, `holdMachine({cores: 8})`), at 40,000 / 100,000 /
200,000 / 400,000 cells: with its own neighbours (k = 91) and at k = 15:
  - k = 91: 21.3 s 2.35 GB 6 workers; 47.3 s 4.11 GB 4; 312.1 s 1.80 GB 1; 565.9 s 3.57 GB 1.
  - k = 15: 15.4 s 0.97 GB 6; 18.9 s 1.50 GB 6; 26.6 s 2.24 GB 6; 40.0 s 3.85 GB 6.
Where a share was planned on fewer workers than a smaller one (k = 91 at 400,000 cells: 25% on 4 workers, 50% on 1),
the share rule now holds for memory too ({ref}`compute-record-engine`).

#### One home for each rule

**`openOriginalsOf`'s last callers**: the digests of every program's and
kernel's examples are identical before and after, and no code fingerprint
moved.

### Tried and reverted

| What | Why it went |
| --- | --- |
| The suffix rule as first written (the next number free of the file's and the mounted keys) | A step run again added a result instead of replacing its own |
| `uns['umap']` named by stripping `X_` from any name | scanpy writes a given name as it is |
| Cells with a latent row that is not finite taken out of the scope before the search | A second read of the latent, and a count in the summary that was no function of the recipe: a result found again by its recipe would have kept the number of the run that made it |
| Working the type of an empty engine input out from the program | The handoff a fill is handed says its type |
| Validation tests in a folder of their own | The contract runner lists the files of `tests/` only: they are `compute-validation-<id>.test.mjs` |
| A `{field, categories}` branch of `compute.price`'s option value | The cells have their own parameter, and the branch cost 300 characters a turn |
| `unusable` as a string on a choice | A string cannot depend on the data |
| Folding inside `decideKeys` from lists | `resolve.js` passes predicates; `takenKeys` folds the lists into them once |

#### One home for each rule

| What | Why it went |
| --- | --- |
| `listedOf` in `kernels/palantir.js`, imported by `palantir-diffmap` | Every diffusion map would be made again by a change to the fates |

### Known limits and open items

- **scanpy's Leiden was not run as a reference**: igraph and leidenalg are
  GPL and not in the test environment. Its `uns` record is taken from its
  documentation; the clusters are held to modularity (above, and
  {ref}`compute-record-numerics`).
- **Only the `umap` weighting of a neighbor graph and Euclidean distance**
  exist; scanpy's `gauss` weights and its other metrics do not.
- **A notebook pushes an embedding of 2 or 3 dimensions and a graph**, not a
  latent space: `obsm.latent` exists (PCA writes it), but no push action writes
  it ({ref}`compute-record-pool`).
- **A float parameter whose value is whole** (`resolution: 1`, `mt_percent: 8`)
  is written into a saved record as an int64 by the web copy and both packages,
  where scanpy writes `resolution` as a float: the dtype follows the value, not
  the option's kind. A typed scalar in the recipe's record would fix it in the
  three repositories.
- `geneAxisSlot` names a `var` column for a step left to Automatic on the mapped
  matrix's axis; a `mapping.set` step that changes `expression` and names
  `highly_variable` together names the column on the axis the mapping had before
  the step.
- **The kernels and their programs are in the page's bundles as well as the
  workers'**: what plans and prices a run on the page reads them.
- `compute-registry-contract` still lists the keys of `INPUT_KINDS` itself,
  which the checks at load already hold. `price.js` `readsOf` and `readWords`
  read any kind's key by default, and `run.js`'s fills and the two resolver
  chains throw on a kind they do not plan at run time, not as they load.
- `t-SNE`'s code fingerprint (`compute:tsne`) now covers `layout-start.js` and what it imports (the spectral and PAGA
  starts' programs among them): a change to either start remakes kept t-SNE results too. A module of the PCA start
  alone would keep it narrower; the entry's fix named `layout-start.js`, and the start has one home either way.
- Output parts (`cellTotals`, `lineages`), summary parts (`cellValue`) and diagnostic parts (`reads.ranked`, `axes`)
  are not in the comparison with the examples: the first example's outputs are what other contracts read, and
  neither example uses them.

- **A method's differences are one list for all its recipes**, so a gene selection by the deviance shows
  its scanpy differences under "Where it differs from scry" too. The reference page lists only the references its
  recipes reach on the stated shapes: a 3D density (SciPy) is refused on a 2-column embedding there, so its page says
  "scanpy".

#### One home for each rule

- A start read a PAGA record's connectivities as float32
  (`data/anndata/paga-record.js`), PAGA's own layout as float64. The layout of
  groups now reads them as float32 wherever the pair comes from, so a stored
  record and a computed one lay out alike ({ref}`compute-record-embeddings`).
- `app/state/domains/cell-positions.js` tests the open-order rule's null case
  by its two fields (`identity.kept === null && identity.openOrder === null`),
  which is `openOriginalsOf(identity) === null`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a method is, and every method | `app/compute/methods/define-method.js` (`resolvedParams`, `citesOf`, `refusalSentence`), `methods/index.js` (`recipeOutcome`, `citeText`, `citeLines`), `methods/<id>.js`, `methods/shared.js`; `numerics/refusal.js` (`KernelRefusal`) | `compute-methods-contract` (the parameter grid; `tests/helpers/compute-example-method.mjs`; what a step says is said of the recipe that ran; every recipe cites something, a cite with `when` is of some recipes and not all), `compute-registry-contract`, `kept-code-fingerprints-contract` (no refusal's words in a kept-code closure) |
| A kernel's examples | `app/compute/kernels/<id>.js` (`examples`), `tests/helpers/kernel-examples.mjs` | `compute-kernel-examples`, browser `compute-determinism-methods-*.spec` with `scripts/compare-determinism.mjs` |
| A method's numbers | `app/compute/kernels/<id>.js` | `compute-validation-neighbors`, `compute-validation-umap`, `compute-validation-leiden` (against `tests/fixtures/compute/scanpy-records.json`, written by `scripts/generate-compute-fixtures.py`) |
| Structures, names, recipes, the chain | `app/compute/structures.js`, `keys.js`, `recipe.js`, `describe.js`, `chain.js`; `data/anndata/element-slots.js`, `reserved-names.js`, `write/names.js` | `compute-registry-contract`; `shared-files-contract` (the packages' copies of `computed-structures.json`) |
| The actions | `app/actions/definitions/compute.js`, `app/actions/schema.js` (`x-array`, `x-doc`) | `compute-methods-contract`, `action-reads-contract`, browser `action-catalog-coverage.spec` |
| The option kinds `cells`, `latent`, `graph`, `expression`, `labeling`, `genes`, `result` | `app/analysis/options/option-schema.js`, `render-options-form.js`; `utils/field-roles.js` | `analysis-options-schema-contract`, `field-roles` |
| The tools' size | `app/agent/bridge/mcp-tools.js`, `app/agent/instructions.js` | `compute-tools-budget` |
| The method reference | `scripts/generate-compute-reference.mjs` | `compute-methods-contract` |

#### After the trajectory: a result's words, the single homes, drift

| What | Code | Tests |
| --- | --- | --- |
| A result's rows, a push's answer | `app/compute/methods/lines.js`, `app/compute/pushes.js`, `app/actions/definitions/compute.js` (`PUSHED_RESULT`) | `compute-method-lines-contract`, `compute-pushes-contract` |
| The single homes | `numerics/force-layout.js`; `app/compute/kernels/eigen-recipe.js`, `root.js`, `palantir-knn.js`; `data/cell-priority.js` (`openOriginalsOf`) | `numerics-trajectory`, `cell-identity-mapping`, `mounted-elements` |
| Drift | `app/compute/methods/` (the registry) | `compute-methods-contract`, `compute-registry-contract` |

