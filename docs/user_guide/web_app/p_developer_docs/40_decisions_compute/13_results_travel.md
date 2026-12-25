# Decision record: Compute, how results travel: element forms, the session file, the AnnData copy, Python and R

## At a glance

- **What it is.** How a computed result leaves the browser that made it: the session file (`manifest.computed`, each
  result's elements and the digests of their arrays), Save AnnData (each element under scanpy's key, the recipe in
  `uns['cellucid']`), and Python's and R's apply of a saved session. The second part adds the trajectory's elements
  (a data frame, one cell, cells, a graph of groups), their forms and structures, what a file stores of a
  trajectory, the apply plan's rules, and any column of `obsm` as a field. The third is the round-trip matrix, one table
  of every AnnData round trip that the three repositories run, with the R objects the web app reads whole.
- **Where it lives.** `app/session/history-file.js`, `app/history/model.js` (`validateCarried`),
  `app/history/exports/anndata-copy.js`, `data/anndata/write/`, `app/compute/structures.js`,
  `data/anndata/element-slots.js`, `data/anndata/paga-record.js`, `data/obsm-column-fields.js`; cellucid-python
  `anndata_session/` (`_computed.py`, `_apply.py`), cellucid-r `R/session-computed.R` and `R/session-apply.R`. Tests:
  browser `compute-first-class*.spec`, the history golden (`scripts/generate-history-golden.mjs`) and both packages'
  golden tests.
- **What binds it.** Final results travel as values, heavy intermediates as recipes; a saved AnnData holds results
  under scanpy's keys; Python and R apply stored results and implement no method (2026-11-11). A save never computes,
  and a key the object holds that Cellucid did not write is never replaced (2026-11-15). Any column of `obsm` is a
  continuous field (2026-11-24, the owner). Every round trip is a case of one shared table (2026-12-09); the records
  that name a column follow its rename (2026-12-10), and those that name its categories follow theirs (2026-12-22).
  An Enrichment result is one table in `uns['enrichment']` (2026-12-22).
- **Numbers now.** A session file with Suo's labels and a 2-D UMAP is 4.3 MB, written in 0.20 s; with the neighbor
  graph 82.6 MB in 4.9 s (Node).
- **Related.** Saving into the opened folder instead of a copy: {doc}`14_writing_in_place`. How a kept result is
  stored: {doc}`08_computed_store`. A feed read stored and a modality with no matrix: {doc}`09_mounted_view_and_reads`.

(compute-record-travel)=
## How computed results travel: the session file, Save AnnData, Python and R

### What it does now

A computed result is named in the state by its recipe; its values are in the
computed store of the browser that made it. Three things take a result out
of that browser.

**The session file.** `manifest.computed` (`app/session/history-file.js`,
checked by `app/history/model.js` `validateCarried`) lists every result a
`computed` value of the file mounts:

```js
{ results: [{ id, code,                       // code: the code behind the values here, '' for a pushed array
              scope,                          // a key of `scopes`, or null for every cell
              elements: [{ slot, key, modality, role,
                           literals,          // what is no array: a column's categories, a shape, an uns record
                           arrays }] }],      // part name -> the digest of an `array` chunk
  scopes:  { [cellSetDigest]: arrayDigest },  // the cells a result was computed on, ascending
  genes:   { [geneAxis]: digest } }           // whose genes the rows on that axis are, in their order
```

The list is sorted by `id`, then `code`. A result a history holds by two codes (a
method mended between two of its steps) is two entries, and a step's result is the
one of its own code ({ref}`compute-record-result-code`). The code is that of the
values the browser held: where it kept only another version's, the entry says that
one, and the step shows it as that.

`computed` is in the manifest only when the file names a result, and the
scope's `intermediates` only when they are included, as `cells` and `genes`
are there only when used. So a file written before they existed reads, and a
file of a history nothing was computed in is byte for byte what it was.

A result that travels with its values has `literals` and `arrays` on every
element; one that travels as its recipe has both null, and the recipe itself
is in the `computed` value as for any result. The arrays are ordinary
`array` chunks, stored once whatever names them, on the rows of the result's
cells. A scope's cells are always among the first chunks; a result's arrays
are among the first chunks when the step the file opens on mounts it.

Values stored by gene (`var` and `varm`, of the matrix, of raw's or of a modality) are
arrays on the genes' positions. `genes` names each axis such values lie on
(`X`, `raw`, `mod/<modality>`, `mod/<modality>/raw`) with the digest of its gene
names in their order (`data/anndata/var-axes.js` `geneOrderDigest`; the packages'
`gene_order_digest` and `.gene_order_digest` make the same). A session is of a
dataset by its cells and the number of its genes
({ref}`how <history-dataset-told-by-content>`), and two files of as many genes can list
others, or the same ones in another order. Where the dataset answers another
digest, the page leaves such a result as its recipe and says so (`keepCarried`,
`describeOtherGenes`), and an apply writes none of those
(`OTHER_GENES_NOTE`). Values a cell need none of it: the session's cells are the
dataset's, or it does not open.

What travels with values is the share's choice (`share-scope.js`): a result
with an element a person asked for follows **Results**, a result of
intermediates only (a neighbor graph) follows **Intermediates**. The Share
dialog opens on Results included and Intermediates computed again; a full
save and the session a notebook collects carry both. A result this browser
does not hold travels as its recipe whatever is chosen. A file of steps only
names no result. An embedding or a graph a notebook pushed always carries
its values when the file holds values at all: nothing computes it again.

On opening (`session-serializer.js`), the dataset check runs first and does
not ask the dataset for a key the file's own results present. Then each
scope's cells are checked against the dataset and named to the reader, each
carried result is checked against its recipe and put into this browser's
computed store (`keepCarried`), and only then is a state that mounts them
shown. A recipe-only result is mounted as any other and made the first time
its values are read.

What a session carries is found by the page's name for it (`pageKey`: a
modality's own latent space is `rna:X_pca`, the name the mapping uses), and a
mapping's highly variable genes are not asked of the dataset when a carried
result holds a column of that key on the gene axis and modality the saved
mapping reads. Share's What's inside names the intermediates by their methods'
titles, each once ("Intermediates | 2 (neighbors, PCA), computed again when
first needed"). A share without times leaves out an analysis result's
`computedAt` inside its encoded payload too. A dataset shown with no stored
embedding is bound to its cells by their obs names
({ref}`compute-record-no-embedding`).

**The history model** (`app/history/model.js`, version 3, copied to both
packages' reading models) took wave 1's shapes in one version: the element
slots of the slot table and `modality` on a `ComputedElement`; a gene-axis
element on every gene of its axis; the apply plan's `analysis-result` row and
`AppliedAnalysis {kind: 'markers', key, code, provenance: {cells, scope,
gene_sample}}` (`code`: {ref}`compute-record-analysis-code`; `clusters`: the
follows rule, below); a modality's element named `<modality>:slot/key`; `CellOrder`
with `embedding` and `dimension` both null (the names basis);
`ExpressionValues.target`. Unknown structures stop a package's plan before any
row ("update the package").

**The golden histories** (`scripts/generate-history-golden.mjs`, the dataset in
`scripts/history-golden-dataset.mjs`): 600 cells of three types with the counts
of 40 genes drawn by the counter-based generator (so every machine draws the
same integers), planted marker genes, mitochondrial and ribosomal genes and one
gene no cell expresses. A branch "Prepare" sets the median target and runs QC
metrics, QC flags, gene selection (with batches, so `var.flags` is written) and
PCA, each by the methods' kernels on the scope's counts, then Marker genes; the
Marker genes results are real version-2 envelopes made by the markers' own
statistics. Every structure of `STRUCTURES` is in the golden. The expected file
holds `apply.with` (the Prepare tip applied to an object holding a foreign
`X_pca`), `apply.analyses`, both cell-order bases and the names' hashes. A MuData
golden (`rna` and a 12-antibody `adt` measured on 500 cells) holds QC metrics
and PCA of `rna` and gene selection of `adt`. The golden's numbers are made by
the app's own code; the web's planner, Python's and R's are compared with the
rows the generator writes by rule.

**The copy** ("Save AnnData with this state…",
`app/history/exports/anndata-copy.js`). The plan has one row an element,
before every other row. The copy is written from the reader's presented
root, where a mounted result is an element beside the file's own, so each is
streamed from the computed store onto the file's rows by the code that reads
it. `uns['cellucid']['computed']` records each result written: `{id, code,
method, recipe, keys, tables, follows}`, as JSON text. A file opened later says
by that record which results it holds and by which code
({ref}`compute-record-domain`), and which of the elements are tables.

- **One row an element, named by `elementKey`** (`rna:obsm/X_pca`,
  `raw.var/highly_variable`), planned against what the file holds **in that
  slot of that modality** (or of raw's genes): `readCopyTarget` lists the keys
  of every slot of the slot table by modality, and the plan asks
  `keysOf({slot, modality})`. A modality's computed `obs`, `obsm` and `uns`
  elements are written into the modality from its mounted group; the global
  `<m>:<key>` columns are left out, as for a stored modality column.
- **A modality's own column is changed in the modality.** Every obs column has
  one name in a plan, the page's (`rna:leiden`; `element-slots.js`
  `presentedRef`): in the rows, the provenance and the records at the root.
  Its new name, labels and colors are written in the frame it lies in
  (`mod/rna/obs`, `mod/rna/uns`), on the cells the modality measured, and the
  modality's own records (PAGA, a dendrogram, a table) name it by its key
  there. A new name stays the modality's: "Cell type" for `rna:leiden` is
  `rna:Cell type`. The packages write the same: Python by `_columns.py`
  `ShownColumns`, where a global column mudata pulled from the modality is
  changed with it; R by `R/session-view.R` `.shown_columns()`, which names the
  one cell frame's `<key>_<modality>` columns as the page does, their colors
  beside the others as `<key>_<modality>_colors`.
- **Letter case folded.** A key the file holds that differs from a computed
  element's only in letter case or Unicode form (`x_pca` beside `X_pca`) is a
  `not-applied` row ("The object has obsm['x_pca'], which differs only in
  letter case from obsm['X_pca']; it is never replaced."): a file system takes
  the two for one folder.
- **The `with` rule.** An element whose structure is written only with a latent
  of its result (PCA's loadings and record) is `not-applied` when that latent
  is ("Written with obsm['X_pca'], which is not applied."); a not-applied row's
  element is left out of the copy.
- **`cells` on every axis**: an element on the cells or on the genes counts the
  cells its result was computed on; an `uns` record keeps null.
- **Marker genes as scanpy keeps them.** For each Marker genes result of the
  step's `analysis` value (the docked panel's, then each window's in order), one
  `analysis-result` row and one record, `uns['rank_genes_groups']`, the next
  `rank_genes_groups_2`, …, made by the one conversion
  `app/analysis/shared/rank-genes-groups.js` `rankGenesGroupsOf`: `params`
  (`groupby`, `reference`, `method`, `use_raw`, `layer` when it read one,
  `corr_method`; for Wilcoxon `cellucid_pvals`, the convention its p-values and
  scores follow, and `tie_correct`, whether ties count in the scores, by the
  table's: scanpy with that `tie_correct` on the same values gives the record's
  scores, ranking and p-values under `normal` and `normal_tie`, and others under
  `exact`, a test scanpy does not have); `names`, `scores` and `logfoldchanges` (`<f4`), `pvals` and
  `pvals_adj` (`<f8`) as record arrays (one field a tested group, one row a
  gene; a group's tested genes by score, then those it has no test for with NaN;
  text fixed-width `<U<n>`); `pts`, `pts_rest` as data frames. Gene names are
  the var index's: a name the index repeats (10x symbols) is written each
  time, in `names` and `pts`' index, as scanpy writes its own record on those
  var names, and scanpy's `sc.get.rank_genes_groups_df` reads it back as it
  reads its own. cellucid-r alone writes such a record without its shares, and
  says so: R holds `pts` as a data frame named by its rows, which zellkonverter and the
  web app's R reader carry as scanpy's frame, and whose row names cannot
  repeat. Bioconductor's `S4Vectors::DataFrame`, whose row names may repeat,
  reaches no reader as a frame: reticulate, by which zellkonverter's
  `SCE2AnnData` converts `metadata(x)`, makes it an R object that anndata
  cannot write (`IORegistryError`), and the web app's R reader leaves an S4
  object in `uns` unread. An R object rarely names a gene twice (Seurat
  makes its feature names unique). Statuses: `write`, `unchanged` (the record
  `uns['cellucid']['analyses']` lists the key and the file's record holds the
  same values: read back and compared, a number at any width, since an R
  object holds the `<f4` fields as doubles), `replace`, `not-applied` (other values
  and no overwrite, a result a shared session left out, an envelope of another
  layout, a group of no name); a key the file holds
  that the record does not list is the file's own, and the result takes the next
  number. What it was computed on is never in scanpy's `params`, which stays what
  scanpy writes: the row's `cells` and its note ("Computed on 350 of the 600
  cells (the cells genes were read for). Tested on X normalized to 10,000, then
  log1p."), and `uns['cellucid']['analyses']` holds `{kind: 'markers', key,
  provenance: {cells, scope, gene_sample, matrix, modality, values,
  fold_change}}`, `scope` the digest of the open cells it was computed among.
- **The record says the values tested, so scanpy can repeat it** (an exact
  Wilcoxon test aside, which scanpy does not have). A test of
  counts reads them normalized and log1p, and the file holds the counts: with
  scanpy's `params` alone, a rerun ranks other genes. `values` is
  `{normalize, log1p, target, totals}` (null: as stored), `target` the
  Expression values target with its frozen median, `totals` the obs column the
  cells' totals came from, or null for the matrix's own rows summed, which is
  what `sc.pp.normalize_total` does; a column's totals may cover more genes than
  the matrix, so the two cases are told apart. The result itself names the
  matrix (`metadata.matrixRead`): the step's data mapping may show another one
  by the time it is saved. `cellucid.analyses_applied` and
  `cellucid_analyses_applied()` read it, with the lines that make the values.
  `fold_change` is the result's own `foldChange`, `{mode, base, by}` (null for an
  enrichment of gene programs, whose loadings are no change): scanpy's
  `params` have no place for the base a log1p was undone in, nor for whether one
  was. The note says it where nothing else in the object does: a log1p that was
  undone though the file records none, and a change with none undone, which lies
  under scanpy's name `logfoldchanges` all the same.
  The other records a result leaves already say theirs: a computed result's
  recipe holds the matrix (`inputs`), its scale (`values`, `target_sum`,
  `totals`) and its cells, for gene scores, highly variable genes, PCA, gene
  trends and ingest, and the counts themselves for the methods that model them
  (QC, seurat_v3 and Pearson selection, Scrublet). Dot plots, differential
  expression and pseudobulk leave no record in a file: their statistics and an
  agent's `analysis.result` (`about`) name the matrix and the values, and their
  CSV has no place for them beyond the units in a mean's column name.
- **Two leaves JSON has no form for**: `CopyChanges.uns` values take
  `{$records: {rows, fields}}` (a record array, `encoding-type: rec-array`,
  packed by `write/records.js`, the one packing loop, through the memory model)
  and `{$frame: {index, columns}}` (a data frame of numbers), checked whole
  before a byte is written.
- **A record's arrays keep their dtype end to end**: an array leaf of an `uns`
  record is written in the dtype of the part the session carries, in the store,
  the session, the copy and both packages (QC flags' threshold `cells` are
  float64 from the kernel on); a scalar leaf as JSON gives it (a whole number
  int64, any other number float64, a boolean bool).

**Python and R** (`anndata_session/_computed.py`, `R/session-computed.R`)
plan the same rows from the same value and `manifest.computed`, and write
each element by its structure from `computed-structures.json` (schema 5):
one writer for each pair of a structure's form and its slot's axis. They compute
nothing. A row's status is `write`, `unchanged` (the object records the same
result by the same code under that key), `replace` (an earlier apply's key, with
`overwrite`), or `not-applied` (the key is the object's own, or held in
another letter case; or an earlier apply's without `overwrite`; or only the
recipe is at hand; or written with a latent that is not applied; or a place the
object has not). Both plan and write every structure and the Marker genes
results row for row as the browser's copy does, held by the shared golden
history, a MuData golden and two small shared fixtures (the analysis result
codec's cases, a folded row):

- **Python** (`anndata_session/_computed.py`, one function `_place`; `_mudata.py`;
  `_rank_genes_groups.py`; `_analysis_codec.py`, a port of the web's analysis
  result codec): a modality's per-cell element is written on the modality's own
  rows in `mdata.mod[m]` through the MuData's `obsmap`; raw's gene axis in place
  (`adata.raw.var[key] = …`; anndata 0.12 accepts only an AnnData for
  `adata.raw =`), kept through `write_h5ad` and `write_zarr`; a record array as
  an `np.recarray`; the names basis of the cell order checked by MurmurHash3 of
  each name, vectorised by byte length, sharing one implementation of the lane
  sums with the embedding digest.
- **R** (`R/session-computed.R` `.computed_place`; `R/analysis-codec.R`;
  `R/rank-genes-groups.R`): an R object has one cell frame, so a cell column is a
  `meta.data`/`colData` column and a modality's is `<key>_<modality>` there
  (Seurat's `nCount_RNA` convention); a gene column is the feature metadata of
  the genes it is of (a Seurat assay, Assay and Assay5 alike; `rowData` of the
  main experiment or an altExp); a gene selection also sets the assay's
  `VariableFeatures()` when the assay holds none of its own or exactly what the
  replaced column marked; an embedding or latent is a Seurat reduction (lower
  case, `pca`) or a `reducedDim` under scater's names (`PCA`, `UMAP`, `TSNE`),
  `<name>_<modality>` for a modality other than the default; PCA's loadings are
  the reduction's `feature.loadings` or the reducedDim's `rotation` (the genes
  the method used, named by gene), its variance the reduction's `stdev` or
  `percentVar`; a record goes to `misc`/`metadata`; Marker genes' record arrays
  are data frames. An object with no place for an element (a SummarizedExperiment
  for an embedding; any R object for `raw.var`) is a row that says so.

**Gene-set columns follow the step's mapping.** A gene set an apply or a
browser copy writes is one boolean column, `cellucid_gene_set__<name>`, on the
gene axis of the matrix the **step's** data mapping reads: `var` for `X` and
every layer, `raw.var` for `raw.X` (whose genes are `raw/var`, often more than
`var`'s after `adata.raw = adata`), of the mapping's modality in a MuData:
where a computed gene-axis output of the same matrix goes, so the two cannot
disagree. A mapping that reads no expression matrix marks nothing: the sets stay
in `uns['cellucid']['gene_sets']`, said in one line. The web copy decides the
frame once (`anndata-copy.js` `geneSetFrame(mapping)`: `varAxisOf` of the
mapping's matrix, `slotOnGeneAxis('var', axis)`), checks the frame's own
columns through the target's `keysOf({slot, modality})`, and emits
`CopyChanges.varAxis` (`'var'|'raw'`) beside `varModality`; `changes.js`
checks the columns against that frame ("The dataset has no raw.var frame to
add columns to." when it has none) and `copy.js` writes every data frame of an
AnnData group (`obs`, `var`, `raw/var`) through one `copyFrame`, which writes
the order of the columns actually written. Python places the frame with
`_computed._place` and writes each column with `_computed.write_column` (the one
frame-column writer `write_computed` uses too; the raw matrix's frame in
place). R has no raw matrix (an R object's view has `X` and layers, so only a
session saved on an AnnData can read `raw`): it keeps such a step's sets
in the record and says why, as its computed `raw.var` elements are not applied.
All three read the step's mapping (the saved one when the step holds none);
the golden history's branch "Raw genes" (`mapping.set` to `raw`, then a set
naming a gene only the raw matrix has) holds it, and every apply entry says its
`var_axis`.

**Two name tables, each with one home.** Tables the web app and both packages
must agree on are rendered by `scripts/generate-protocol-documents.mjs` from
their modules and copied by `scripts/sync-shared-files.mjs`, as the input
formats and the structure table are:

- **scater's reducedDim names** (`tests/fixtures/reduced-dim-names.json`, from
  `data/anndata/transcode/sce.js` `SCATER_REDUCED_DIMS`; cellucid-r's
  `inst/reduced_dim_names.json`): `X_pca` is `PCA`, `X_umap` `UMAP`, `X_tsne`
  `TSNE`; any other reducedDim `<name>` is `X_<name>`, its case kept. The web's
  SingleCellExperiment transcoder and cellucid-r's `.dataset_from()` read a
  reducedDim `PCA` as `obsm['X_pca']` (a Seurat reduction `PCA` too: `as.Seurat()`
  keeps a SingleCellExperiment's names), and cellucid-r's apply writes `X_pca` as
  `reducedDim(x, "PCA")` and decides whether the object holds it by the same
  rule (`.computed_held`), so an object a session was applied to, viewed again,
  shows the session's keys. Of two reductions read as one key (a `umap`
  beside `UMAP`), the first in the object's order is read and the other named
  in a note, in the web and in R alike.
- **An enrichment as one table.** Each Enrichment result of the step is
  written beside the Marker genes results, by the same rows, keys, statuses
  and record (`app/analysis/shared/analysis-records.js` `ANALYSIS_RECORDS`:
  what each kind reads, its groups' column, its record and why none can be
  made; Python `_analyses.py`, R `R/session-analyses.R`). No package writes
  such a record in an AnnData, so the form is Cellucid's: `uns['enrichment']`
  with `params` (the source, its column, its contrast or the key of its table of
  programs, the method and the options that decided the numbers), the library file's own record
  (`gene_sets`, `network` for an activity) and `table`, a data frame of the
  CSV's rows and columns (`enrichment-record.js`, Python `_enrichment.py`, R
  `R/enrichment-record.R`). The names of the options and numbers are one table
  (`tests/fixtures/enrichment-record.json`, shipped by both packages as
  `enrichment_record.json`).
- **scanpy's names of a Marker genes result's test and correction**
  (`tests/fixtures/rank-genes-groups-names.json`, from
  `app/analysis/shared/scanpy-names.js` `SCANPY_METHODS` and
  `SCANPY_CORRECTIONS`; shipped by cellucid-python as
  `rank_genes_groups_names.json` and cellucid-r as
  `inst/rank_genes_groups_names.json`). The three writers of
  `uns['rank_genes_groups']` read it (`rankGenesGroupsOf`, Python's
  `scanpy_names()`, R's `.scanpy_names()`), each taking only the table's own
  rows (the web's `Object.hasOwn`), and the Marker genes and Differential
  expression forms take their choices from its rows, keeping their own labels;
  the statistics' test list is its keys (`gene-statistics.js` `TEST_METHODS`).
  The scanpy parity test reads the table backwards: each scanpy reference case
  runs the Cellucid test and correction its scanpy names map to, and the cases
  cover every row, so the table is checked against scanpy itself.

**Methods, pseudocode and the report** say a Compute step with what to cite
(`history/exports/step-text.js`; the outcome's `cite`).

**A published starting view holds nothing computed.** `computed` is one of
the domains a starting view does not hold (`session/published-default.js`
`STARTING_VIEW_OMITTED_DOMAINS`, beside the open cells, the expression
values and the layout): its one state has no `computed` value and its
manifest names no computed result. Publishing refuses a capture whose kept
values name a computed array, in one sentence that names the array
(`computedArraysNamed`); a capture in which things were computed and the
view shows none of them publishes without them.

(compute-record-trajectory-structures)=
#### The trajectory's elements: forms, structures, stored trajectories and columns of `obsm` as fields

The trajectory methods write elements no earlier method wrote: diffusion
components, a multiscale space, a data frame of named columns of the cells
(fates) or of the genes (trends), eigenvalues, one cell (a root), cells
(waypoints), a graph of groups (PAGA) and its groups' sizes. This part says
what those elements are, how they are kept, presented, copied and applied,
how a file's own trajectory is read, and how any column of `obsm` becomes a
field.

##### Forms and structures

- **A slot takes forms.** `data/anndata/element-slots.js` `ELEMENT_SLOTS`
  gives each slot `forms` beside `form`: `obsm`, `varm` and `raw.varm` take
  an `array` or a `frame` (anndata's data frame); `uns` a `value`, a `table`
  (a data frame of rows of its own), a `cell` or `cells`; every other slot its one form. `form` stays the slot's first,
  so no reader of a slot's form changes. `ELEMENT_FORMS` holds each form's
  words; `formOf(structureOrSlot)` answers the form an element is written in
  (a slot's first, or the form a structure names, refused when the slot does
  not take it). A form never moves an element: its path is its slot's.
- **A structure names its form only when it is not its slot's first**
  (`obsm.table`, `varm.table` a `frame`; `uns.table` a `table`; `uns.cell` a
  `cell`; `uns.cells` `cells`). `STRUCTURES[id].form` is always the resolved form.
- **Each form has the encodings it may be written in** (`FORM_ENCODINGS` in
  `app/compute/structures.js`): a column categorical or an array, an array an
  array, a frame and a table `dataframe`, a sparse matrix `csr_matrix`, a value `dict` or
  `array`, a cell `numeric-scalar`, cells `string-array`. `checkStructure`
  refuses a structure whose encoding is not its form's.
- **`follows`** (`labeling` or null): an element whose values are by the
  categories of the labeling its result read. Only an `uns` structure may
  follow (an element on an axis is placed by its rows). `uns.abstraction`,
  `uns.sizes`, `uns.hierarchy`, `uns.pairs` and `uns.table` follow.
- **`with`** is checked against the other structure's own form: it names an
  array of the cells (`uns.eigenvalues` with `obsm.components`; PCA's
  loadings and record with `obsm.latent`). A frame of the cells is not one.
- **Nine structures**: `obsm.components` (lands `components`), `obsm.space`,
  `obsm.table`, `varm.table`, `uns.eigenvalues` (with `obsm.components`),
  `uns.cell`, `uns.cells`, `uns.abstraction` (lands `overlay`, follows the
  labeling), `uns.sizes` (follows the labeling); and two landings,
  `components` and `overlay`.
- **The shared document.** `computed-structures.json` writes its `schema`, the words of
  every form (`forms`) and of every `follows` rule, and each structure as
  `{slot, form, axis, encoding, outside, unused, lands, with, follows}`,
  `form` the structure's own; with each structure's home in
  an R object and the scanpy and Seurat calls that read it, and `groupings` (The apply
  plan's rules, below). cellucid-python (`computed_structures()`,
  `STRUCTURES_SCHEMA`) and cellucid-r (`.computed_structures()`,
  `.computed_structures_schema`) read schema 5 and refuse any other with
  "update the package".

##### A table of rows of its own

`uns.table` is a long table on neither the cells nor the genes: the
interactions between cell types, a row each. A kernel gives it by column, and
nothing about it is one method's:

- **Given** as `{table: {columns}}` (`data/kept/computed-format.js`
  `ElementSpec`), each column one `kind`: `numbers` (`values`, NaN where a row
  has none), `text` (`codes` into its `texts`, each once), or `labels`
  (`codes` into the categories of the labeling the run read). A row names a
  text always: one with nothing to say names the empty text, so a reader joins
  text columns without a missing value. The columns are of one length, and
  their names are ones a store holds beside each other
  (`requireFrameColumns`); a name of the data is made one first
  (`write/names.js` `portableColumnNames`).
- **Kept** as a group of the result's Zarr store with one array a column, text
  as codes at the narrowest signed width beside its texts, each kept once. Its
  index is not kept: it counts the rows. A column is one array, so a reader takes the columns and
  the rows it shows and no other (`computedRead(id, element, {columns, rows})`).
- **Presented** (the mounted view, a copy, the packages) as an anndata data
  frame: the index counts the rows from 0, a text column is an array of text
  and not a categorical, because the packages that read such a table join its
  text columns (LIANA's plots add `ligand_complex` and `receptor_complex`),
  which pandas refuses of categoricals.
- **Its categories follow the column.** `about.labels` names the columns whose
  text is a category of the labeling. A table written has each category under
  the name its column has once the apply is made; one an earlier apply wrote is
  named anew by the apply that renames a category, whether or not the step
  mounts its result, by the `columns` the object's record keeps beside the
  labeling (`follows`). All names are changed at once, so two categories may
  change places; a text column a person made a categorical (a factor) stays
  one. Two categories made one take the table off, as they do a graph of
  groups.
- **In an R object** it is a `data.frame` in `misc` or `metadata`. The web
  app's reader of an `.rds` takes a `data.frame` that is an entry of its own as
  a data frame, text as text, and one inside a record (scanpy's names a group)
  as the record array it is (`transcode/r-uns.js` `rUnsEntry`).
- **Held by** `tests/fixtures/computed-table.json`
  (`scripts/generate-history-golden.mjs`), copied to both packages: one table as a
  session carries it, as each writer writes it, and its names after a rename
  that gives one category the name another gives up.

##### The registry's vocabulary

- **Inputs of a root, terminal states and a pseudotime**
  (`define-method.js` `INPUT_KINDS`): `cell` (slot `obs`, option kind `cell`:
  `{field, category, cell}`), `categories` (option kind `categories`:
  `{field, categories}`, or null: "found by the method") and `pseudotime`
  (option kind `pseudotime`: any numeric obs key, stored or computed, or a
  column of `obsm`, or null for Automatic). A kind whose option's value is a
  record says which part of it names the element read (`key: 'field'`): a
  root and terminal states are read as their field's codes.
- **Clusters made for a grouping** (`MADE_KINDS`): an input of kind
  `labeling` may say `makes` (Leiden, when the dataset has no categorical
  field, for PAGA). A root, terminal states and a pseudotime are never made.
- **An output for each value of a resolved list** (`each: {list: '<param>'}`):
  the list is a param the recipe resolves (the lineages). Its instances are
  `<role>.<i>` by index, in the list's order; the key is the set's function of
  the value (`trend: lineage => \`gene_trends_${lineage}\``). `outputsOf` and
  `supersetOf(method, params)` give them at a recipe; `method.superset` stays
  every output whose role the declaration fixes, so every structural
  question reads the declarations. A diagnostic may read a family over a list
  whole, by its role.
- **A set key derived from an option** (`{from: params => key}`: PAGA's
  `<groups>_sizes`), read of the recipe's params and suffixed with the set
  (`paga_2`, `leiden_sizes_2`). The definition check probes it over the whole
  parameter grid, so a derived key that lands on another output's key at some
  option is refused where the method is defined.
- **A key made of the data is written as a store can hold it.** A key of a
  set made of the data (PAGA's `<groups>_sizes`, gene trends'
  `gene_trends_<lineage>`, `gene_trend_strength_<lineage>`,
  `gene_trend_peak_<lineage>`) is the data's name made portable by the one
  rule of `data/anndata/write/names.js` (`portableNames`): a name that already
  is one keeps it; any other takes its `portableElementName` (each
  `/ \ < > : " | ? *` as `_`, a trailing space or dot as `_`, cut to 255
  bytes with the set's suffix kept whole after it), numbered `_2`, … past the
  names beside it in its slot, a fixed key of the set among them. So PAGA by
  an `.h5ad`'s grouping `louvain:0.5` writes `uns['louvain_0.5_sizes']`, and
  a stored fates frame's column `a:b` gives `gene_trends_a_b`. A MuData
  modality's grouping (`rna:cell_type`) needs no renaming: its PAGA is the
  modality's own, under the modality's key (below). `keysAt` is where it is
  done and says which keys it renamed (`renamed`); `decideKeys` hands them to
  the plan, whose notes say each ("uns['louvain:0.5_sizes'] is named
  'louvain_0.5_sizes' …"). A
  given name stays the person's: one no store can hold refuses the run with
  `requireElementKey`'s reason, never renamed. The definition check reads the
  keys before the store's naming, so a key function that ignores its value,
  or a derived key equal to a fixed one, is still refused where the method is
  defined.
  - Why not refuse (as before): the person named nothing; the name came from
    their data (a column of their file), so "rename it" asked them to change
    the file.
  - What scanpy does differently: `sc.pl.paga` reads `uns[f"{groups}_sizes"]`;
    on the copy it looks for `uns['louvain:0.5_sizes']` (said in PAGA's
    differences). The record's `groups` keeps the field's own name.
- **A computed frame's columns are names a store holds.** Palantir's fates are
  named by categories (`NK/T`, `CD14: mono`) and gene trends' columns by the
  grid's centres as Python prints them. Each list goes through
  `portableColumnNames` when the elements are made (distinct from each other
  and from the frame's index `_index`), a function that cannot fail, so the
  store's check (`kept/computed-format.js` `requireFrameColumns`) never meets a
  run that already ran. Before, a terminal category with `/` or `:` made
  Palantir compute to its end and then fail to store ("could not be stored …
  Free space …"), the run lost. Palantir's summary counts the fates named
  otherwise than their category (`renamed_fates`) and a note says the rule. A
  grid whose centres print alike (a range narrower than the floats tell apart)
  numbers the second `_2`.
- **A method's action version** (`version` on `defineMethod`, handed on by
  `methodAction`): a method released at one version that changes its
  parameters' shape moves to the next version, and a step recorded at another
  version is shown and not applied again (`stepOfAnotherVersion`); a shape
  changed before its first release stays version 1.
- **The domains a landing acts on** (`definitions/compute.js`
  `LANDING_DOMAINS`): every compute action keeps its touches, and a method
  whose outputs land as the PAGA overlay also changes `settings`.
- **Python's float text** (`utils/format-units.js` `pythonFloatText`): a
  number as `repr(float)` writes it, for the names of a frame's columns that
  Python reads back with `float(name)` (a pseudotime grid as Palantir writes
  it): JavaScript's shortest round-trip digits in Python's form (fixed
  notation while the point stands from 4 places before the first digit to 16
  after it, `.0` on a whole number, a signed exponent of two digits at least,
  `nan`, `inf`, `-0.0`), held to `tests/fixtures/python-float-text.json`.
- **The option kinds** `cell`, `categories` and `pseudotime`
  ({ref}`compute-record-trajectory-page`); the three key-valued kinds
  (labeling, pseudotime, genes) share one table of their words and refusals
  (`KEYED_KINDS`).

##### Kept forms and the mounted view

- **An element spec is given as one of its slot's forms, under the form's
  name.** `computed-format.js` `ElementSpec` takes `frame: {values, shape:
  [rows, k], columns}`, `cell: <original position>` and `cells: <source of
  original positions>` beside `column`, `array`, `sparse` and `value`.
  `requireElementSpec` takes the one form key present and refuses it unless
  `ELEMENT_SLOTS[slot].forms` holds it, and refuses a part it does not keep.
  A frame's columns are as many as its width, each an element's name, distinct
  by more than letter case and Unicode form (one folder of a Zarr group on
  macOS and Windows) and none `_index`; a cell is a whole number from 0; cells
  are a source of whole numbers, each checked as it passes and kept as `<u4`
  (`originalPositions`), so one element has one digest whatever integer type
  its kernel handed.
- **What the store keeps** (`computed-store.js` `put`): a frame as its rows,
  one 2-D array, its column names an attribute (`about = {encoding:
  'dataframe', dtype, shape, columns}`); a cell as its original position, a
  numeric scalar held whole in its record (`about = {encoding:
  'numeric-scalar', value}`); cells as their original positions in their own
  order, a `<u4` array (`about = {encoding: 'string-array', shape: [k]}`).
  Each element of a record lists the form it was given as; `read` reads it by
  that form and answers the form's literals, which `specOfRead` puts together
  again, and a session carries the same literals.
- **The labeling a value is by.** Beside a value whose entries are by a
  labeling's categories the store keeps that labeling
  (`ElementSpec.labeling = {key, categories}`, `about.groups`,
  `about.categories`, and in the element's digest: the same numbers by other
  groups are another value). `elementsOf` gives it to every output of a
  `follows: 'labeling'` structure, from the input's key and the categories its
  fill answered; a method with such an output reads exactly one labeling.
- **The mount request says each element's form** (`computed-value.js`
  `mountRequestsOf`); the reader takes `formOf({slot, form})` and refuses a
  request whose form is not the one the made result's record lists.
- **One node kind a form** (`views/mounted.js`, built by `reader/mounted.js`
  `_mountedNode`):
  - `framedRows`: a frame of the cells is its rows placed on the base as an
    array of rows is (NaN rows outside the scope), presented as a `dataframe`
    group whose `_index` is the base's own index of its cells (the open
    cells' names on the open root, the file's on the stored root, a
    modality's on its rows), each column `view-nodes.js` `columnOf`, a 1-D
    view of the rows; a frame of the genes is indexed by its gene axis's
    frame;
  - `cellRow`: the kept position as its row on the file's rows (a modality's
    own on the modality's rows), a `numeric-scalar` `<i8`, as scanpy writes
    `iroot`;
  - `cellNames`: the kept positions as the names of their rows, in their kept
    order, a `string-array`, read from the index at those rows alone;
  - a modality's frame of the cells is presented on the cells
    (`obsm['<m>:<key>']`) by `modalities.js` `placedFrame`, which the MuData
    view uses for a stored modality frame too;
  - `notMadeElement`: a frame stands in as a 2-D refusing array carrying its
    `columns`; cells as a refusing `<u4` array; a cell is placed from
    `about.value` while its result is not here.

##### What a file stores of a trajectory

- **One decoder of a graph of groups** (`data/anndata/paga-record.js`, pure).
  A record of `uns` is a graph of groups by its shape, never its name: a
  sparse `connectivities` and a text `groups` (scanpy's `paga`, scVelo's with
  `transitions_confidence`, Cellucid's `paga_2`, a modality's own).
  `abstractionProblem` says once, over what a record's metadata shows, why one
  cannot be drawn; `pagaRecord` applies the same rule to the values and turns
  them into edge lists: the connectivities' upper triangle, checked by the one
  check of a neighbor graph (`connectivity-edges.js` `symmetricCsrFromLines`),
  the tree's edges once a pair, the transitions as directed edges (entry
  `[i, j]` from group `j` to group `i`), and `pos`. A group's edge to itself
  and a stored zero are no edge. A record's defect is said as a `problem`,
  never thrown.
- **Whether it is by its column's groups** (`pagaAligned`): a stored record
  must have one group a category of its column; a computed one recorded the
  categories it ran on and must find them in order.
- **The reader's calls** (`reader/compute-reads.js`, through the worker
  table, the client and the adapter): `listAbstractions()` (every graph of
  groups of `uns` and of each modality's `uns`, stored or computed, from
  metadata and the one text naming its groups, kept for the dataset as
  presented; a computed one whose values are not here listed from its record);
  `readPaga(key, {modality, sizes})` (one record whole, decoded, with its
  column's categories now, each group's size, the cells it was computed on and
  why it is not drawn); `storedRoot({key, modality})` (scanpy's `uns['iroot']`
  as a cell: its row, its original position, its obs name; a value that is no
  row is said, not offered); `storedElementFits(ref, structure)` (whether an
  element the file stores is the shape a structure is, by its form and
  encoding).
- **The file's own result in every group** (`app/compute/candidates.js`
  `storedResultKeys`): the set of a method's usual keys is looked up in the
  group of each output read, each element checked by `storedElementFits`. A
  set held in part (a diffusion map without its eigenvalues) is none. A plan
  reads it through one reader of the file kept for the opening (`resolve.js`
  `storedFileOf`), and the form's "Automatic: the file's own" through the
  same.
- **A pseudotime by its name** (`app/utils/field-roles.js`
  `pseudotimeFields`): Palantir's, scanpy's DPT, scVelo's latent time and
  velocity pseudotime, a plain `pseudotime`, then any name holding the word.

##### Text in pandas' own strings

From pandas 3, text is pandas' own string type, and anndata 0.13 writes it as
a `nullable-string-array`: a group of `values` (a `string-array`) and `mask`,
with `na-value` `NaN`. It does so for every index (`obs`, `var`, `raw.var`,
each data frame of `obsm`, `varm` and `uns`), for a text column whose values
are all different, and for any text a person keeps in `uns` (Palantir's
waypoints, which Palantir stores as `index.values`; colors). Categories stay
a `string-array`.

One place says where the text of an element is: `elements.js` `textArrayOf`
(the array, or the values of a nullable one), `frameIndexNode`, `frameRows`;
and one reads it with its missing values: `dataframe.js` `readText`. Every
reader of text uses them: the index, the names and their digest, the stored
root, stored waypoints, colors, `uns` lists, a copy's plan and its records, a
data frame's shape in the data mapping, the strata of a share, a store's cell
count. A computed data frame is indexed by the object's own index *node*, so a
copy writes the frame's names in the encoding of `obs` or `var` themselves,
as anndata does, and the bytes of the frame's index are the object's.

A missing name is refused in words as the file opens ("Observation index
cannot contain missing names", or Variable), as it always was for plain text,
though pandas, anndata and scanpy accept one (anndata 0.13.4 with pandas 3.1.1
writes and reads it, `sc.tl.dpt` runs on it): a name is what a session without
an embedding is bound by, and what waypoints and exports are written as. A
modality's own index is not read at opening, so there the refusal comes where
a result names an unnamed cell. Checked on two files of one object
(`generate-trajectory-fixtures.py`, anndata 0.13.4, pandas 3.1.1), one of plain
text and one of nullable text (`compute-trajectory-nullable-text.h5ad`): every
request that reads text answers alike; the twins of mounted elements in every
form, on a priority-ordered file, a MuData and raw's genes; the trajectory
computed and copied in three engines, and read by anndata.

##### The apply plan's rules and the landings

- **The `follows` rule.** An element whose structure follows the labeling
  its result read (`uns['paga']`, `uns['<groups>_sizes']`, a dendrogram) is
  written by "Save AnnData with this state" only where the grouping column,
  as the apply leaves the object, holds exactly those categories in order. The
  column is the one the object holds that the session calls so
  (`sessionColumnOf`, by the names below), and for an element the object holds the one its
  record calls so (`recordColumnOf`); a rename the apply makes takes the element
  along, which then names the column by its new name. A
  category renamed counts as itself, whether this apply renamed it or any
  earlier apply did (`categoryLists`: what the categories of the column the
  object holds now were called, now and before each apply `history_applied`
  records that renamed one, by the same places; the element is by any of them).
  Otherwise the row is `not-applied`, with a
  note: the grouping is a computed column this apply does not write; the
  object has no such column; the column holds other categories (the overlay's
  own rule, `pagaAligned`: "Computed by the 12 groups obs['leiden'] had; it
  now has 11. Compute it again on the column as it is now.", the same for every
element that follows its groups, a dendrogram as a PAGA; the overlay's own words
say "Compute PAGA again on it."); the column is not categorical. An
  element by a person's own field, which the same save writes as a column,
  follows the field instead of the name: it is written under the names the field
  and its categories have now, as long as every cell of the run is in the
  category it was in (the digest the result notes,
  {doc}`10_actions_and_computed_domain`). Otherwise its row says that the groups
  are of other cells now, or that another field has had the old name since
  (`ownUnfollowed`). An
  element the object already holds from the same result (`unchanged`) is held
  to the same rule against the column as the apply leaves it (the object's own
  column where the grouping is not applied): the apply that replaces or
  relabels that column takes it off the object, its row `remove` with the same
  note (a copy leaves it out, `CopyChanges.uns` or `modalityUns` naming it
  null; Python and R delete it), and the record of computed results drops its
  key. The rule holds every element by a grouping the object holds, whether or
  not the step mounts its result: the record of computed results keeps, with
  each entry, the grouping of each such element (`AppliedComputed.follows`,
  `{key, groups, categories}`, as its result recorded them), and an element
  the record lists that no result of the step decides (a result the step no
  longer mounts, or one under a key another result of the step is not
  applied to) is held to that grouping; a `remove` row for it follows the
  step's results' rows (cells null). A save into the folder removes one only where an earlier save into it
  wrote it; the folder's own is a `not-applied` row only a copy carries out
  ("A save into the folder never removes its own …; a copy does."). A
  modality's own element is held to the modality's column the same way, a
  category renamed there counting as itself. The plan is
  `decideComputed` (each element's status, then `with`), `followLabelings`
  (after the labels plan) and `computedRows` (rows, what is written, held and
  left, and the record).
- **A data frame a session file names** is held to the frame rules before
  its row is written (`requireFrameColumns`, the store's own rule). A failure
  is the session's defect and refuses the copy; a column is never renamed.
- **A column renamed, in the records.** A rename of an obs column renames it
  in every record of `uns['cellucid']` that names a column: the launch
  defaults' `obsKeys` (each in its place), `totalCounts`' `field` (a
  MuData's per modality), the columns of `outlierQuantiles['fields']` and of
  `pulled`, and the keys of `computed` (`obs/<column>`). The copy renames
  the stored records as it copies them (`write/copy.js`
  `copyCellucidRecord`), the plan writes `computed` with the new names
  (`computedRows`); Python (`rename_column_records`, `computed_rows`) and R
  (`.apply_rename_column_records`, `.computed_plan_rows`) do the same.
  `history_applied` is a log, copied as written: its readers follow each
  later record's `renamed` (the planners' owners of a column, the reader's
  `writtenObsKeys`). A computed column of a result the step renames, which
  the object holds under the new name from that result, is `unchanged`.
- **The records that name a column follow its rename**, the object's own as
  well as Cellucid's: scanpy's, and an enrichment's. scanpy finds a column by the
  name its records keep, so every writer renames them with it, by one table in one place:
  `data/anndata/structure-homes.js` `GROUPINGS`, written to
  `computed-structures.json` as `groupings` for cellucid-python
  (`anndata_session/_groupings.py`) and cellucid-r (`R/groupings.R`):

  | The record | Names the column in | Told by | Its key |
  | --- | --- | --- | --- |
  | Marker genes (`rank_genes_groups*`) | `params['groupby']` | `names` | given |
  | an enrichment of a field's groups (`enrichment*`) | `params['groupby']` | `table` | given |
  | a dendrogram | `groupby` | `linkage` | `dendrogram_<column>` |
  | PAGA | `groups` | `connectivities` | given |
  | PAGA's sizes | its key alone | | `<column>_sizes` |
  | an embedding density's parameters | `covariate` | `components` | given |
  | doublet scores | `batched_by` | `batches` | given |

  A name is kept in its form (a text, or a list of one, as scanpy keeps a
  dendrogram's `groupby`); a record keyed by the column moves to the key of the new
  name and replaces what was there, as a renamed column's colors do. A record of no
  kind in the table is left as it is, and the `column-renamed` row's note says so in
  the same words in the three writers. A save into the folder renames no column, so it
  moves no key.
- **The records that name the categories follow theirs.** scanpy keeps a group
  by its name in some records and by its place among the categories in the others
  (read in scanpy 1.12.6); an enrichment names its groups:

  | The record | A category by its name | By its place |
  | --- | --- | --- |
  | an enrichment | `table['group']`, once a row | |
  | an enrichment of gene programs: a column of `obsm[params['programs']]` | `table['group']`, once a row | |
  | Marker genes | the fields of `names`, `scores`, `logfoldchanges`, `pvals`, `pvals_adj`; the columns of `pts`, `pts_rest`; `params['reference']` (`rest` names none) | |
  | a dendrogram | `categories_ordered`, `dendrogram_info['ivl']` | `categories_idx_ordered`, `linkage`, `correlation_matrix`, `dendrogram_info['leaves']` |
  | doublet scores | the keys of `batches` | |
  | PAGA and its sizes | | every matrix, `pos`, `<column>_sizes` |
  | an embedding density | | |
  | a column's colors | | `<column>_colors` |

  The names' places are the table's too (`GROUPINGS`, `categories`: each member's path,
  how it holds the names and the text that is no name). A category renamed keeps its
  place, so only the names need a rule, one for the three writers
  (`data/anndata/grouping-names.js` `categoryNamesAfter`, Python `category_names_after`,
  R `.category_names_after`): a record's names are read by the one of the column's lists
  of names that holds the most of them, in order where several do (two categories that
  took each other's names are told apart by their places), and each is written as its
  place is called once the apply is made. The lists of a record a result brings are
  `categoryLists`, or, by a person's own field, the categories the result notes; the
  object's own records are read by the names it holds. A record is renamed whole or not at
  all: one that would name two groups alike, or a `pts` column by a name no store holds as
  a path, keeps its names, and so does every record by a column two of whose categories the
  apply makes one. A Marker genes result notes the place of each of its groups
  (`metadata.groupCategories`) and, by a person's own field, the digest of the codes of
  every cell of the file (`readGroupingOfField`), and an Enrichment result keeps both from
  the result it read (`source.grouping`, each column's `category`): it takes the field's names of now while
  the cells are grouped as they were. An Enrichment result of gene programs keeps the id of the computed result it read
  (`source.result`), and names a program as that very result's table names the column once the apply is made: another
  result may hold the table's key in the object. A row of `GROUPINGS` whose names are a table's columns says so (`of:
  'obsm'`), so an object's own record of one follows a program renamed since. A save into the folder relabels no column of the
  folder's own, so the record it writes by one names the groups as the folder does.
- **Numbered clusters are told by their values, not by their numbers**
  (`clustersAfter`, Python `ClustersAfter`, R `.clusters_after()`). A result
  notes the digest of the clusters it read (`clusters`, by input; an analysis's
  `metadata.grouping.columns[].of`), which is the digest of the column's element.
  *Of what the apply would write*: the column the session calls so must be one
  this apply writes or finds unchanged, of that digest. One it does not write
  is the object's own, whose clusters are not the session's. *Of what the object
  holds already*: it was by the clusters beside it, so it goes only where this
  apply writes others. Where the digest is not known, the names decide, as for a
  column whose categories have names of their own. The rule reaches three kinds:
  the elements of the follows rule (`AppliedComputed.follows[].of`); a record
  that names a column and no categories (`uns.record`: an embedding density, the
  doublet scores), by the input its recipe names; and a Marker genes or
  Enrichment result, whose entry keeps `clusters: {groups, of}`. A result that a
  save finds unchanged by the new clusters is theirs from then on.
- **An element under a name that changed since.** `uns['dendrogram_<column>']`,
  `uns['<column>_sizes']` and a computed column are held, after an apply that renamed the
  column or the field, under the new name. The step that brings them again finds them
  there (`decideComputed`, by the step's own renames and its fields' names), so the row is
  `unchanged`, and a `remove` takes off the key they are held under.
- **Which category a name is, in an object that holds an earlier apply's names**
  (`app/history/names-held.js`, Python `anndata_session/_names.py`, R
  `R/session-names.R`; the copy planner, the two applies and the replay). A step's
  `field-overlays` hold the dataset's own names of when its history began and what each
  is called at the step; the object holds the names some earlier apply left. Undoing the
  records of `history_applied` one after another gives the names the object had at every
  time (the renames of one apply are made at once, so names that changed places come
  back). The history speaks of a time before its own first apply, if it has one; of the
  times left, of those that held the most of the names the step uses; and in the dataset
  open in the page, which shows its names of now, of now when that is one of them. A name
  those times read as one column or category is that one, whatever it is called now; as
  two, it is `not-applied` (`severalColumns`, `severalCategories`); as none, it is the one
  another rename of the step calls so, else the one any time called so. What the step does
  not name keeps its name, but for one an apply on the step's own line of the history gave:
  the person took that rename back, and the object goes back to the name before it, as a
  row of its own. A step the history no longer has is on the line of its branch. An
  apply records a category whose name others take as renamed to itself, so a merge is
  known whole: those categories stay one, and a step that calls them two names is
  `not-applied` (`categoriesTogether`). A pull from a live viewer is one more reader
  (Python `anndata_session/_viewer_names.py`, R `R/viewer-names.R`): the page sends its
  names by the dataset's own (`names`, `app/viewer-host/results.js`), the pull plans them
  with the apply's labels plan and writes with the apply's writer, and its record has no
  `session_sha256`. The object is the one the page shows, so its names of now are read
  first, as in the page; and it is left called what the page calls it, so a name any
  record of that history gave and the page no longer says goes back, whatever branch
  gave it. A pull that renames nothing records nothing.
- **A category's name as a key** (`NK/T`). A store keeps a mapping's keys and a frame's
  columns as paths: Zarr refuses a `/` there, and an `.h5ad` writes a mapping's key as
  nested groups, which anndata reads back as another record. A record array's fields are
  no paths: anndata writes and reads any name in `.h5ad` and in both Zarr formats. So of
  scanpy's records two have no form for such a group. The doublet scores' `batches` are
  under `portableNames` of the categories, at the run (`sampleKeysOf`) and after every
  rename (`grouping-names.js`, Python `portable_names`, R `.portable_names`: read by the
  category's own name or by its key, written by the key), and the result counts them
  (`renamed_samples`, with a note). A Marker genes record is written without `pts` and
  `pts_rest`, scanpy's own form without `pts=True`, and its row's note says so
  (`sharesLeftOut`); one the object holds with them keeps its names, whole. The row of a
  category given such a name says what the records call it (`unheldKey`), where the object
  or the step has one.
- **Which name.** `columnNamesAfter` gives, for one apply, each name a record may hold
  that names another column once the apply is made: each column this apply renames, and
  each name an earlier apply renamed (chained through later renames) that the object no
  longer holds, to the column's current name. So a branch that renames `leiden` to
  `cluster`, then an apply of another branch that never renamed it and writes a Marker
  genes result grouped by `leiden`, leaves a record that says `cluster`. The plan uses
  the map for the records it writes, for comparing one the object holds with the one
  planned (renamed first, so a held record is `unchanged`), and for the record of
  computed results. Python and R run the renaming after the computed elements are
  written and before the Marker genes records are, so two swapped names cannot be
  renamed twice.
- **A person's Save replaces what an earlier apply or copy wrote.** The copy planner
  replaces an element an earlier apply or copy wrote of another result only with
  `overwrite`, as Python's and R's applies do. `history.anndata.save` takes it: left
  out, it is true for a person's own Save (what is shown is what is saved, and a copy is
  a new file) and false for an agent or a script.
- **A category is named by its label's text** (`app/history/model.js`
  `categoryLabelText`; `x-categoryLabels` in the history model's schema, with its rule in
  words and examples that each package's tests read back through its own function): text
  is itself, a flag `true` or `false`, an integer its digits, any other number as
  JavaScript writes it (`1e-7`, `1e+21`). The viewer shows and a session records a label's
  text, so the rename of an integer category `2` is applied, and the relabeled column's
  categories are written as text, which `.h5ad` can hold. Two categories whose labels read
  alike are one name: a rename takes both.
- **One kind of number at any width is the same value** when a copy compares what the
  object holds with what it would write: floats are one kind, integers of every width and
  sign another (a 64-bit one by its value), and a float is never the same as an integer.
  An R object holds every float as a double. The rule and its examples are the history
  model's `x-sameNumbers`, which the web app, cellucid-python (a column and a record's
  field alike) and cellucid-r each check themselves against.
- **What `prepare()` wrote beside the dataset is the file's own.** `prepare()` writes
  `obs['total_counts']` over every cell and no computed record names it, so a
  quality-control result of some cells under the same key is "not applied (taken)", in the
  page's mount and in the plan alike: the two columns differ.
- **The landings.** `components` (a diffusion map's eigenvectors) changes
  nothing unless the run was asked to show it; then it is enabled in the data
  mapping as an embedding of its columns from the second on (the first is the
  stationary vector, which scanpy's `basis='diffmap'` skips), as many as the
  view in focus has dimensions, and the view in focus shows it; the price of a
  shown landing counts it (`shownElements`). `overlay` (a graph of groups)
  changes no mapping; with Show when done it is handed to the page's overlay
  (`createLanding`'s `overlay` port, `show({key, modality}, {signal})`),
  which turns itself on with that result in the computation's own step.

##### Python's and R's apply

Both packages write every structure a session carries by structure (its form
and its slot's axis), never by method, and plan in three passes as the web
copy does: each element on its own and by the `with` rule, its value made
once (Python `decide_computed`, R `.computed_decide`); the `follows` rule once
the labels plan and the person's own fields are known (`follow_labelings`,
`.computed_follow`: an element by such a field is held to the digest its result
noted, as in the web copy, with its words); then the
rows, the writes and the object's record (`computed_rows`,
`.computed_plan_rows`). The Marker genes results are planned after the
follows rule, so a PAGA left out takes no key. The follows rule's notes are
the web app's sentences; a modality's grouping is its own column (Python
`mdata.mod[m].obs[groups]`, R `<groups>_<modality>`). A
frame's or a table's columns are checked where the value is made, as the store checks
them, and a session's defect (a frame's bad column, a table's row that names no
text, a cell past the object, waypoints the object does not hold) is refused with its count before
anything is written; nothing is renamed.

- **cellucid-python** (`anndata_session/_computed.py`): `(frame, cells)` a
  pandas data frame in `obsm`, indexed by `obs_names`, its columns named as
  the session names them, float32, NaN at a cell outside the scope;
  `(frame, genes)` the same in `varm` (or the raw matrix's), indexed by that
  axis's `var_names`; `(cell, None)` one cell as its row from 0, an `int64`
  (scanpy's `uns['iroot']`); `(cells, None)` the object's `obs_names` in the
  session's order (Palantir's `uns['palantir_waypoints']`); `(table, None)` a
  pandas data frame, its index counting the rows, text as text. A modality's cell
  and cells are its own rows and names, through the MuData's `obsmap`. The
  labeling of a `follows` element comes from the state value's `about`, as
  the browser and R read it. `data_mapping.describe_obsm` takes a data frame
  whose every column is a plain numeric array as usable, as the array of its
  columns, and `obsm_entries` as what a file opens on only where its key names
  an embedding (`names_embedding`). `prepare()`
  writes an embedding given as a data frame of numbers as an `obsm` data frame
  (`ObsmTable`) where the object's record says its key holds a table, or its
  column names are a table's (the shared positional rule: not one text followed
  by 1..k or 0..k−1), never a launch default, the latent space or a vector
  field's embedding; `data=` passes an `obsm` data frame of numbers by the same
  rule.
- **cellucid-r** (`R/session-computed.R`):

  | Structure | Seurat | SingleCellExperiment / SummarizedExperiment | data frame |
  | --- | --- | --- | --- |
  | `obsm.components`, `obsm.space` | a reduction (`X_diffmap` is `diffmap`; `DM_EigenVectors` as it is) | a `reducedDim` (`X_diffmap` is scater's `DiffusionMap`) / not applied | not applied |
  | `obsm.table` | a reduction; the frame's column names in its `misc$columns` | a `reducedDim` whose `colnames` are the frame's / not applied | not applied |
  | `varm.table` | `misc[[key]]`, genes × grid with dimnames | a matrix column of `rowData` (both) | not applied |
  | `layers.corrected` | a layer of the assay (`Assay5`; an older `Assay` holds none of another name: not applied, with how to convert it) | an assay of the experiment (both) | not applied |
  | `layers.normalized` | the same, of the proteins' assay, dense | the same, of the proteins' `altExp`, dense | not applied |
  | `uns.eigenvalues` | `misc` (with its eigenvectors only) | `metadata` (with its eigenvectors only) | not applied |
  | `uns.cell` | `misc[[key]]`: the cell's row from 0 | `metadata` | the attribute |
  | `uns.cells` | `misc[[key]]`: the object's names of the cells | `metadata` | the attribute |
  | `uns.table` | `misc[[key]]`, a `data.frame` | `metadata`, a `data.frame` | the attribute |
  | `uns.abstraction`, `uns.sizes`, `uns.hierarchy`, `uns.pairs` | `misc`, the graph's matrices as `dgRMatrix` (csr, as the record holds them) | `metadata` | the attribute |

  A reduction the object's record says an apply wrote is read back under its
  own key (`R/dataset-from.R` `.recorded_reduction_keys`), so a second apply
  is `unchanged` (`.computed_held`); a Seurat reduction with `misc$columns`, a
  reducedDim the record says is a table and one whose `colnames` are not
  positional (`.positional_column_names`) are read as an obsm data frame.
  `cellucid_prepare()` and `cellucid_view()` write each of them, and an
  embedding given as a numeric data frame with a table's column names, as an
  obsm data frame, as Python's `prepare()` does.
  `R/obsm-fields.R` holds the obsm column rule for the apply's required
  fields, its check of an object and a copy of a column.

  An R object's reductions (Seurat `reductions`, SingleCellExperiment
  `reducedDims`) are obsm keys by one rule, whichever object holds them,
  cellucid-r's and the web app's `.rds` reader's alike (`sce.js` `reductionKey`, the shared
  `reduced-dim-names.json` cases): a reduction `<name>` is `X_<name>` (case
  kept; scater's `PCA`, `UMAP`, `TSNE`, `DiffusionMap` are `X_pca`, `X_umap`,
  `X_tsne`, `X_diffmap`); one already named `X_<name>` (zellkonverter's names,
  an AnnData's obsm keys as they are) is that key; one an apply wrote from a
  key without `X_` (`DM_EigenVectors`) is that key again, by the object's
  record. The write rule is many to one (`X_scanvi` and `scanvi` are both the
  reduction `scanvi`): read alone, `scanvi` is `X_scanvi`. Read for a session
  (`cellucid_apply_session()`, `cellucid_pull()` of a session file), each
  reduction is read under the key the session names that it is written as
  (`R/session-view.R` `.session_obsm_keys`, `R/dataset-from.R`
  `.named_reduction_keys`), so a session saved on the file (Suo's latent
  `scanvi`) applies to the object made from it, as cellucid-python applies it
  to the file. The session's keys are its data mapping's (the fingerprint's
  and the steps': embeddings, vector fields, the latent), the cell-order
  embedding, and the element of each obsm column field the state uses or
  copies (`scanvi[3]`). A key the reduction is read as alone wins: a session
  naming both `X_scanvi` and `scanvi` finds the one reduction as `X_scanvi`,
  and `scanvi` absent (the file held two arrays, the object one).
- **The web app's R-object reader** (`data/anndata/transcode/sce.js`,
  `seurat.js`) reads scater's `DiffusionMap` as `X_diffmap`
  (`SCATER_REDUCED_DIMS`, shared with cellucid-r as `reduced-dim-names.json`
  with the positional rule's cases), a reduction an R apply wrote under its
  own key, and a table's columns as an obsm data frame; a gene table is read
  from its own home before a reduction's loadings are looked at, since a
  result can hold both (ComBat's); and it carries cellucid-r's records of applies and
  computed results into `uns['cellucid']` as the JSON text an AnnData keeps
  (`annDataCellucidRecord`).
- **A table's columns keep their names, whatever they say.** Clusters are often
  `1`, `2` and batches `s1`, `s2`: the names scater and Seurat give the columns
  of an embedding too. What an element is, its names cannot say, so the record
  does: `tables` lists each element whose structure is encoded as a data frame
  (`computed_structures.json` `encoding`; `obsm.table`, `varm.table`,
  `uns.table`), written by the copy (`computedRows`) and the applies
  (`_computed.py`, `.computed_plan_rows`) from the structure alone, so a method
  that declares such an output has it with no code of its own. The readers of an
  R object (`r-homes.js` `recordedTables`, `.recorded_tables`) and both prepares
  (`computed_tables`, `.place_embeddings`) ask it first. The positional rule
  (`positionalColumnNames`, `.positional_column_names`,
  `positional_column_names`) reads only what no record speaks of; a Seurat
  reduction needs neither, since cellucid-r writes `misc$columns` for a table
  only.

##### Rows, copies and types: the three writers agree

- **A cell named by its row moves with the cells.** A `uns.cell` element
  (scanpy's `iroot`, a computed DPT root) names a cell by its row, and a row
  names a cell only in the order it was written in. Three places change the
  order of an object's rows, and each moves such a row with the cells, by one
  rule held twice (cellucid-python `prepare_data/_priority.py`
  `cell_row_keys` and `with_cell_rows`; cellucid-r `R/priority.R`
  `.cell_row_keys` and `.with_cell_rows`): putting a priority-ordered file
  back in the order given (`restore_original_order`,
  `cellucid_restore_original_order`), in the root and in each MuData modality
  (a modality's own rows, through its own position column); and serving an
  object or a file in priority order (the Python served store), root and
  modalities. Which keys: scanpy's `iroot`, and each `uns` element the record
  of computed results (`uns['cellucid']['computed']`, in R the object's
  `cellucid$computed`, or the JSON text an importer carries) names, a
  modality's under the name an apply writes it. Which of them is a row is
  decided by its value: of the structures a computed result writes in `uns`,
  only `uns.cell` is one whole number (a test reads
  `computed_structures.json` and holds that). A value that is no row of the
  object (out of range, not whole) is left as it is, as the web app offers it
  as nothing. `prepare()` and `cellucid_prepare()` write no `uns` element but
  the title, the dataset's record, the written graph's `neighbors` record and
  colors, never an `iroot`, so no row crosses their reorder. The web
  app reads a stored root by its stored row and the file's original
  positions, and its copy keeps the file's rows, so it needed no change.
- **A person's copy of a numeric field holds its own numbers, unless it is of a
  column of the dataset or of a gene, which it names.** A pushed or a computed
  field may be replaced, renamed or deleted, and another may take its name, so a
  copy of one is what a person makes to keep it: `duplicateField` stores its
  numbers as a pushed column's are, in the type the page holds them. A column
  of the dataset never changes, so a copy of one costs a session its name
  only. The name is the dataset's (`fieldIdentity`,
  `app/utils/field-identity.js`), found among the dataset's own fields
  alone by the page (`copiedFieldIndex`), Python (`_Copies`) and R
  (`.copied_values()`): neither a field of the person's own nor one a result of
  the step made (`is_computed_field()`, `.is_computed_field()`) is ever
  read for it, though it has the same name. The copy of a copy names the first
  column. A copy whose column the object does not have is one row not applied,
  with why; the rest of the session is applied. The pull (`session_columns`,
  `.session_columns`) reads the same, and names such a copy in its summary's
  `skipped`.
- **A copy of a field of the cells names its source by key alone.** Its
  `sourceIndex` is its place in the viewer's list of the cells' fields
  (`getObsFields`: the continuous columns first, then the categorical ones,
  the obsm columns, the computed ones), which no object holds, and the viewer
  itself finds the source by key. Python and R compared it with the column's
  position in `obs`, so a copy of a stored continuous column that is not the
  first column of `obs` (`dpt_pseudotime`, third in the trajectory fixture,
  first in the viewer's list) refused the whole apply; no test had copied an
  obs column. That comparison is gone for every field of the cells; a gene's
  `sourceIndex` (its place among the genes the mapping names, the same list in
  the viewer and the packages) is still compared.
- **The type of a copy.** A continuous field holds float32, or float64 for an
  integer type wider than 16 bits (`data/continuous-values.js`), and the
  viewer's copy is an alias of its source's values. So a copy is written in
  that type by the three writers: Python `continuous_type` by the type the
  source is stored in (a pandas nullable integer by its own, a MuData
  modality column by the modality's, an obsm array or frame column by its
  own, a gene always float32); R by R's type (an integer exactly, any double
  and every gene rounded to float32). Python had kept float64 for a float64
  source and float32 for every integer; R kept every double. A float64 obs
  column (Palantir's `palantir_pseudotime`) and a float64 obsm column
  (`DM_EigenVectors_multiscaled`) were therefore copied float64 by the
  packages and float32 by the browser. The first-class matrix copies every
  stored number.

##### A MuData modality's PAGA, graph and stored results

- **A PAGA by a modality's own grouping is that modality's.** Run on
  `rna:cell_type` (the page's name for `mod['rna'].obs['cell_type']`), PAGA
  writes `mod['rna'].uns['paga']` (its `groups` is `cell_type`) and
  `mod['rna'].uns['cell_type_sizes']`, as `sc.tl.paga(mdata['rna'],
  groups='cell_type')` does. The plan's modality is decided first
  (`resolve.js` `planModality`): after the expression matrix and a result
  read, a method whose elements follow its labeling (`structures.js`
  `follows: 'labeling'`) is of the modality whose column the labeling is.
  The kernel and the elements are told the modality's own key
  (`define-method.js` `labelingKeyIn`); the recipe keeps the key the page
  reads (`rna:cell_type`), so a recipe made again decides the same modality.
- **Which cells.** A plan of a modality is cut to the cells the modality
  measured (`cutToModality`) where it reads the modality's matrix or writes a
  value a cell of the modality's own. PAGA by a modality's grouping writes
  neither (a graph of groups and its sizes have no row a cell), so it runs on
  the cells asked: a cell the modality did not measure is in no group of the
  placed column, which PAGA leaves out with its edges, so its numbers are
  scanpy's on the modality; and a graph it makes first is of the same cells,
  so the chain can feed it.
- **One inverse of the presented name.** `element-slots.js` `ownRef` is
  `presentedRef` the other way: a per-cell `<modality>:<key>` of one of the
  dataset's modalities is that modality's own `key` (the longest modality
  prefix decides). The resolver, the run's labeling record and the colors
  reader (`uns.js`) use it.
- **A modality's graph.** A stored `obsp['rna:connectivities']` has its
  scanpy record in `mod['rna'].uns['neighbors']`: its distances
  (`rna:distances`) are counted by PAGA (scanpy's v1.2 model), and its
  `use_rep` names the modality's own latent space (`rna:X_pca`) for UMAP's
  start (`storedGraphRecord`, `distancesOf`, `latentOfStoredGraph`).
- **A result a modality stores.** `candidates.js` `storedResultKeys` looks in
  the dataset's own groups first, then in each modality's, in the file's
  order; a set is one group's whole. It answers the keys as the page names
  them and the modality. A plan that reads it is of that modality (DPT from
  `mod['rna'].obsm['X_diffmap']` writes `mod['rna'].obs['dpt_pseudotime']`;
  UMAP from `mod['rna'].uns['paga']` writes `mod['rna'].obsm['X_umap']`).
- **A result read of a modality.** A plan's result input keeps the modality
  of the result it reads (`resultModality`, not in the recipe: derived again
  from the recipe by `ownRef` of the element it is named by). Its `uns` parts
  (eigenvalues, a graph of groups) are read of that modality (`run.js`
  `fillUnsArray`, `fillAbstraction`), a graph of groups' cells by the
  modality's column as the page names it.
- **Gene trends along a modality's pseudotime** find its lineages:
  `lineagesOf` matches the result's own key and names the fates frame as the
  page does (`rna:palantir_fate_probabilities`).
- **The follows rule on a modality's column, in all three writers.** The
  copy (`followLabelings`, reading the placed column through
  `copy-target.js`), Python (`follow_labelings`, `mdata.mod[m].obs[groups]`)
  and R (`.computed_follow`, `<groups>_<modality>`) hold a modality's graph
  of groups to the column's categories, as written by the apply or as
  stored, in order. The MuData golden holds the three to one answer: rna's
  own `cell_type`, neighbors of `rna:X_pca` and PAGA by `rna:cell_type`, with
  two cases of the follows rule (`apply.follows`).

Nothing new was measured: the reads added are one `storedKeys` a modality
group (asked once an opening, `storedKeysOf`) and one `readUns` of a
modality's record, the same as at the root.

##### The golden history's Trajectory branch, and the three writers held to it

- **The branch "Trajectory"** (`scripts/generate-history-golden.mjs`
  `computeTrajectory`) starts from the tip of "Computed" (its graph, its
  distances, its first clustering `leiden_2`, the stored `X_umap`), on the
  same 400 T and NK cells, each method a step run by its own kernels in one
  thread (`tests/helpers/compute-inline.mjs`), every input handed over as the
  page hands it: a graph as `fillGraph` checks one (`symmetricCsrFromLines`,
  each cell's weight to itself apart; PAGA's distances through
  `directedCsrFromLines`), a labeling's codes with its categories, a PAGA read
  whole (`paga-record.js` `pagaRecord`). The steps: a diffusion map; DPT from
  the first T cell named outright; PAGA by `leiden_2`; UMAP from that PAGA and
  from the graph's spectral layout (each kept beside the others, `if_exists:
  'keep'`: `X_umap_3`, `X_umap_4`); Palantir's diffusion maps of `X_umap`;
  Palantir from the same cell with the clusters `1` and `2` named (columns named
  as places are, which only the record says are a table's); gene trends of
  every gene along Palantir's pseudotime (a lineage a fate: `gene_trends_1`,
  `gene_trends_2`); then cluster `7` renamed `Late`. A branch
  "Trajectory merged" from its tip records cluster `2` renamed to the label
  `1`, two groups made one. With it the golden holds a result of every
  structure, and every element's values on the dataset's rows
  (`expected.computed.elements`): a frame as `{shape, columns, rows}`, a cell
  as its row, cells as names, a graph of groups with its sparse matrices whole.
- **The applies.** `apply.sequence` applies the trajectory's tip, and that
  again, after the other tips, on the same object; `apply.follows` holds four
  cases on a fresh object, each with its computed rows: the grouping not
  applied (the object holds `obs['leiden_2']` of its own), the categories
  merged, the categories renamed (applied), and the eigenvalues' `with` rule
  (the object holds `obsm['X_diffmap']` of its own). The three writers are
  held to them (`history-anndata-copy.test.mjs`, `test_session_computed.py`,
  `test-session-computed.R`), and the browser's copy at the trajectory's tip to the
  element values (`computed-copy-contract`).
- **The cell references** (`tests/fixtures/computed-cell-refs.json`, copied to
  both packages): 12 cells, a root and five waypoints by original position,
  and what each writer writes: on an object in original order (the packages'
  applies, which refuse an object in a stored order) the root's row is its
  position; on a file in priority order under seed 11 (the browser's copy) its
  row there; the waypoints are names in their order either way.
- **The trajectory fixture** (`scripts/generate-trajectory-fixtures.py`,
  `tests/browser/fixtures/compute-trajectory-first-class.h5ad`): 400 cells of
  a planted branching path with scanpy's stored twins and Palantir's outputs in
  Palantir's shapes, rows in priority order; `TRAJECTORY_RUNS`
  (`tests/browser/helpers/compute-first-class.mjs`) are the computations that
  make the computed twins.

##### The first-class matrix

The matrix (`tests/browser/helpers/compute-first-class.mjs`
`FIRST_CLASS_MATRIX`) holds a row a structure a method writes, on four
fixtures; its walks are one module (`helpers/compute-first-class-walks.mjs`)
and three spec files call it: `compute-first-class.spec` (the latent space),
`compute-first-class-prepare.spec` (Prepare and raw) and
`compute-first-class-trajectory.spec`. Each computation of a fixture is a test
of its own (its page opens the fixture, runs the computations up to it, then
walks the rows of what it writes), and each fixture has three more: its session
with values and its session of recipes only (each opened in a browser that
computed nothing), and its copy (Save AnnData, read by the app and by anndata, applied
by cellucid-python and, for the trajectory, by cellucid-r onto a
SingleCellExperiment and a Seurat object, each written object opened again in
the app). Undo and the reading of the cells again are one test a fixture, and
two of the trajectory, whose computations are the most. A
test's time is its own computation's walks, and a new method adds a test and
moves no other.

- **The trajectory's rows**, on `compute-trajectory-first-class.h5ad`:
  `obs.numbers` (DPT's pseudotime, Palantir's pseudotime and entropy),
  `obsm.components` (`X_diffmap`, `DM_EigenVectors`), `obsm.space`,
  `obsm.table` (the fates), `varm.table` (a lineage's trends),
  `uns.eigenvalues` (`diffmap_evals`, `DM_EigenValues`), `uns.cell`,
  `uns.cells`, `uns.abstraction`, `uns.sizes`; and the obsm column fields on
  `obsm.latent` (`X_pca[3]`). A column of an obsm element is walked as a field
  (listed, coloured with its legend, a range filter, summarized, a highlight
  from a range, Quick, renamed and deleted nowhere, copied). Palantir's
  diffusion maps run as a step of their own before Palantir, so the fixture
  makes their twins.
- **What a stored and a computed twin may differ in.** Where a method chooses
  an extent for itself (the columns a multiscale space keeps, a trend's bins,
  the waypoints found) the copy's shapes are compared without it (`own`);
  Palantir writes its pseudotime and entropy as float64, Cellucid as float32,
  as scanpy's pseudotime is (`floats`).
- **R's names.** An R object reads a reduction named without `X_` back under
  `X_<name>` unless an apply recorded it or a session names it, so a copy of a column of
  `DM_EigenVectors` names a field an R object made from the same cells lacks;
  the matrix copies the columns of elements named with `X_`, and compares an
  object R wrote with the stored twins it holds.
- **The extra datasets** of the trajectory spec: a share of the cells (nothing
  on the others, the root kept), a file with no embedding (its diffusion
  components the first view; an obs column `X_pca[0]` keeps its name; the copy
  opens again), a MuData modality (Palantir on the cells the RNA measured;
  mudata reads the fates and the modality's trends of the copy, and
  cellucid-python applies them), and scanpy on the copy (`sc.tl.dpt` from the
  written root agrees, `sc.pl.paga` draws the written places), with an apply
  leaving out eigenvalues beside a foreign diffusion map and a PAGA after a
  merge, and writing it after a rename.

##### Columns of `obsm` as fields: the rule and the reader

- **One name rule** (`data/obsm-column-fields.js`, pure; Python
  `_obsm_fields.py` and R `obsm-fields.R` hold the same rule, by
  `tests/fixtures/obsm-column-fields.json`, which
  `scripts/generate-protocol-documents.mjs` writes from the module's answers
  and `shared-files.mjs` copies into both packages):
  - column *i* of an array is `<key>[i]`, from 0 (the spelling of the
    layouts the app shows, and NumPy's indexing); a one-dimensional array is
    one column, `<key>[0]`;
  - a data frame's column is `<key>[<name>]` (pandas' indexing);
  - an array whose columns the file names in `uns` is named as a data frame
    is (`denoised_proteins[CD3]`), and is read by place: `obsmNameLists`
    says which `uns` keys may name it (`<key>_columns`, Palantir's; totalVI's
    three), `obsmColumnNames` which list does (one name a column, each once).
    Only declared keys are read. A list of the right length under another
    key is no evidence of being the names: a wrong name on a protein is worse
    than a number;
  - a name `obs` holds (stored, computed, pulled from a modality, or a
    person's own field) is that column, and the obsm column is not offered
    under it;
  - a field key names an obsm column when exactly one split of it at a `[`
    before its final `]` names one; a name two columns make is offered for
    neither. No order of the `obsm` keys is consulted, so three languages
    agree;
  - `obsmColumnFields(entries, obsKeys) → {fields, unlisted}`,
    `parseObsmColumnKey(fieldKey, entries)`, `unlistedObsmColumnWords`,
    `obsmNameLists(key)`, `obsmColumnNames(list, width)`.
- **What the reader offers** (`reader/obsm-fields.js`): every column of every
  `obsm` element it can read as a value a cell, listed from metadata alone
  (but for the names `uns` keeps of an array's columns, read with the
  structure, `readObsmNames`): a
  dense numeric array of one row a cell; a data frame, every column whatever
  its kind; a sparse matrix of one row a cell, its column read into a dense
  column; a mounted computed element from what its record says (so a frame
  whose bytes are evicted still lists its columns). Each element that offers
  nothing is named with why. The listing travels in the snapshot of an
  opening and of a mount (`obsmFields: {fields, unlisted}`), and is made the
  first time it is asked after the root changed and again when the person's
  own fields change (`setOwnFieldKeys`).
- **How it is read.** Every obs call takes an obsm column field's key as it
  takes an `obs` key (`getObsFieldKind`, `getObsFieldInfo`, `getObsField`,
  `subsampleRepresentation`, `detachObsField`, `releaseObsField`):
  `fields.js` `_obsFrame` answers the frame holding a key, `obs` or a frame of
  one column presented as an `obs` column of its kind (an array's column, a
  frame's own column, a sparse matrix's column through `sparseColumnOf`, in
  pieces of 4M entries, a row's entries in the column summed as scipy's
  `toarray()` does). A computed element's column is read through its placed
  node, so a cell outside its scope is NaN and a not-made element's read is
  `ComputedNotMade`.
- **A replaced element takes its fields** (`_forgetObsmColumnFields`): what
  was cached under any key the element names is forgotten. A diffusion map of
  10 components replacing one of 15 lists `X_diffmap[0…9]`; `X_diffmap[12]` is
  not found, `X_diffmap[3]` is read anew.
- **A data frame of numbers is a mapping candidate**: it is drawn, mapped,
  read as a latent space and exported as an array is (`view-nodes.js`
  `columnsArray`); a frame of other columns is still "obsm table, not an
  array"; a sparse matrix is still not drawn; and a frame is what a file
  opens on only where its key names an embedding (`isEmbeddingName`: an
  `X_umap` written from an R data frame, a `UMAP_LSI`), as an array is.

##### Columns of `obsm` as fields: the page, sessions and inputs

- **The field list** (`data/base-anndata-adapter.js`) has two orders.
  *Listed*: the columns of `obs` (the shown ones, continuous, then
  categorical, the file's before the mounted), then the obsm column fields in
  the reader's listing order (the file's `obsm` order, then mounted elements,
  each element's columns in order). *Position* (`fieldIndex`, what a load's
  descriptor and an outlier route name): the file's columns of `obs`, the
  file's obsm columns, then each mounted element's fields in the order of its
  mount, `obs` and `obsm` alike (`fieldsInMountOrder`), so a result that lands
  moves no field's position. Each metadata record and each descriptor
  carries `obsm`: null for a column of `obs`, `{key, column}` for an obsm
  column field (`checkObsFields` requires it exactly). An array's (or a sparse
  matrix's) column is described as continuous from the listing alone, so an
  element of 20,000 columns is described in one pass; a frame's column as an
  obs column of its kind. The dataset's identity counts the columns of `obs`
  alone: `n_obs_fields`, the dataset card's counts and the session fingerprint
  do not change when a result lands. A mount names the obsm column fields that
  joined, left (`removed`) or whose element changed (`replaced`) in
  `changed.fields`.
- **The page** (`app/compute/computed-data.js`,
  `app/state/managers/field/dataset-fields.js`): the columns of a computed
  element are computed fields, so a landing never moves a field of the file;
  an obsm column field counts as replaced only when its element is another
  one; the person's own field keys (`DataState.ownFieldKeys()`) are told to
  the reader with every mount, and a change of them mounts again.
- **The Display panel** (`field-selector.js`) lists the columns of `obs`
  and the person's fields, then one `<optgroup>` an obsm element
  (`obsm['X_pca']`). Rename and Delete are off for an obsm column field, but
  for the Rename of a numbered one (below); Duplicate is on. The Color by (i) names first, under its title, each obsm
  column the list does not offer and each element that offers none, with why
  in one sentence (an obs column or another element's column has its name;
  the element holds no numbers, or another count of rows: the reader's
  listing, `adapter.unlistedObsmColumns()`).
- **Refusals** (`app/actions/definitions/fields.js` `readOnlyFieldRefusal`,
  checked in `state/actions/field-actions.js` `requireUnlocked`):
  `field.rename`, `field.revert-name`, `field.delete`, `category.rename`,
  `category.merge` and `category.delete` refuse an obsm column field with one
  sentence (code `unusable`): "X_pca[3] is column 3 of obsm["X_pca"]: it is
  read as a field, and only a column of obs is renamed, deleted or edited.
  Duplicate it to make a field of your own." A feature of a modality that is
  not mapped (`prot:CD3`) is refused by the same function, with its own code
  (`field-other-modality`): mapping that modality makes it a gene of the
  dataset, which can be renamed.
- **The one rename of an obsm column: one a computation could only number**
  (`isNumberedColumn`; `X_cnmf[Program 3]`, a method's output that declares its
  `groups`). A person learns what it is by looking, and says so. The rename is an
  entry of `field-overlays`' `renamedFields` as any other, with the digest of the
  values it was given for (`of`), as a numbered cluster's name has: where the
  programs came out otherwise the name is left out and a line says so. The key the
  field is shown by is `X_cnmf[Interferon]`; the history, the views and a session
  keep the one its run gave.
- **A renamed column in what is written.** The usages and the scores of the genes
  are two tables of one result with the same columns, so a copy, a save in place
  and both packages' applies name both by place (`planTableColumns` of
  `history/exports/anndata-copy.js`, Python `anndata_session/_table_columns.py`, R
  `R/session-tables.R`; `tests/fixtures/computed-column-names.json` holds the three
  to one table of cases). A name no file holds as a column's is written as one it
  does, and the row says so; a column the person named in the object themself is
  never renamed. An element the object holds already is not read again for its
  names: only its columns' names are written.
- **Sessions** (`session-context.js` `collectRequiredFields(state,
  computed)`): the manifest's `requires` leaves out what the session carries
  (a column a computation made, a column of an `obsm` element a computation
  made). A column of a stored element is asked of the dataset by name.
- **Agents**: `fields.list` lists the columns of `obs` one by one and the
  obsm column fields once an element and kind (`{obsm, kind, count, columns}`,
  an array's columns as runs `0-49`, a frame's by name); `dataset.summary`
  counts `obsm_columns` apart.
- **An obsm column as a method's input**: a pseudotime option given
  `X_diffmap[1]` records the input as `{slot: 'obsm', key: 'X_diffmap',
  columns: [1, 2], from}`, and the run reads the element's rows at that column
  (`fillObsmRows`). Labelings (and the root's field) are columns of `obs`.

(compute-record-round-trip)=
#### The round-trip matrix: every AnnData round trip, one case table

One table, `tests/fixtures/anndata-round-trip.json`, says every AnnData round trip Cellucid must survive: an input (each
format a reader opens), one writer or a chain of writers each applying its share of a golden history, and the readers of
what they write. `scripts/generate-round-trip-cases.mjs` makes it from the registries (the input formats, the golden
histories, the structure table with its R homes), and `sync-shared-files.mjs` copies it into cellucid-python and
cellucid-r. Each repository's driver runs the cases its writers and readers can, in the tier the case names (core, full,
heavy).

| Driver | Runs | Where |
| --- | --- | --- |
| The web's, in Node | the page's own stack: copies in core (`anndata-round-trip`), saves into a folder (`…-in-place`, in `npm test` only: a save of the golden's entries rewrites about two thousand files), every full case (`…-full`), and Suo's store (`…-heavy`) only where `CELLUCID_ROUND_TRIP_TIER=heavy` asks | `cellucid/tests/` |
| The web's, across languages | every case another repository writes or reads, with cellucid-python and cellucid-r run from their checkouts and each package's own reader helper; beside the matrix, what the table has no axis for: every corpus file copied and read by anndata and mudata, ZIP64 archives, and every folder a save leaves, whole and cut short at each operation | `anndata-round-trip-cross-language`, beside it `-copies` and `-folders-<k>-of-3` |
| Python's | `cellucid`'s apply of each entry of a golden, written as `.h5ad`, Zarr v2 or v3 or `.h5mu`, and `prepare()`, read by anndata, mudata and scanpy | cellucid-python `tests/test_anndata_round_trip.py`; the core case in `pytest -m core`, the rest in every `pytest` |
| R's | each entry of a golden applied to a SingleCellExperiment or a Seurat object, and `cellucid_prepare()`, read by the object's own accessors, Seurat's calls and anndataR | cellucid-r `tests/testthat/test-anndata-round-trip.R`; the core cases in `tools/test-core.R` (`core_set`, `tests/testthat/sets.R`), the full tier in `tools/test.R` and `R CMD check` with `NOT_CRAN=true`; CRAN's set runs none (it needs the web checkout), and every case skips without that checkout |

**The web writes a case by the code a person's page runs**: the reader in process, the adapter, the session's carried
values, the copy planner with each entry's `overwrite`, `writeAnnDataCopy`, and `writeInPlace` through a folder handle
that behaves as Chromium's. A copy is planned once what a person waits for has arrived (a MatrixMarket folder's matrix is
read after its map).

**What a case compares.**

- The plans, row for row, with the golden's for each entry, so a wrong row shows at the entry that made it.
- What was written, read back, with the case's expectation: each element by value, cells by name, a graph entry by entry
  (with the session's own copy of it, placed on the result's cells), an analysis by its records and frames. A record of
  `uns['cellucid']` that names an element the case does not hold is a failure, and a one-step apply's provenance is the
  golden's.
- A copy with no session: what the input holds by value, every other element of the input written with the same dump row.
- A save into the folder has rows of its own: its plan is projected on the folder's own columns as the input holds them at
  every entry, and a rename or a relabel of one says that a save into the folder never makes it, whatever a copy's plan
  says.
- The obs columns an apply or a save wrote are listed beside a launch that names one of the file's own columns.
- A MuData file is read twice, by anndata element by element (`anndata.io.read_elem`) and by mudata, both held to the same
  expectation, so a difference between them is mudata's own handling of its columns.
- What was read back is applied already: the case's last entry applied once more writes nothing.
- Every other reader's dump of the same file equals the web's, row for row (a sparse matrix's layout aside).

**The dump** is one row an element, `{path, encoding, dtype, shape, digest}`, sorted by path
(`tests/helpers/anndata-dump.mjs` holds the exact rules, which cellucid-python's `tests/round_trip_dump.py` `dump_path` and
cellucid-r's `helper-round-trip-dump.R` follow). The digest is SHA-256 over the values in one form: numbers little-endian
in their own dtype, every NaN the one quiet NaN, text UTF-8 joined by NUL, a composite element the digest of its parts'.
Declarations (encoding, dtype, shape) come from the file, values from the reader: a value a reader reads otherwise than
the file declares, or not at all, is a row whose digest says `unreadable`, which equals no other reader's. What a MuData
view places on the MuData's cells (`<modality>:<key>`) and mudata's masks of the cells a modality measured are no rows. No
digest is written anywhere: each is made at test time and compared with another. `zarr_reads` opens a store with
zarr-python and reads every array, listed and through the consolidated metadata, so a save that left that metadata stale
is found.

**Readers are named consumers.** Each structure names the scanpy and Seurat calls that read it, or `none` with the reason,
and its home in a Seurat, SingleCellExperiment and SummarizedExperiment object (`data/anndata/structure-homes.js`). The
drivers run each named call on what was written, as a person runs it:

- on the cells it can (`pp.neighbors` on the cells whose rows hold values; `tl.rank_genes_groups` on the groups of two
  cells or more, without `groups=`, which scanpy matches by a category's text and so finds no group of numbers);
- a call that reads genes, on each modality of a MuData, its column placed there by name;
- a table in `obsm` by its first column's name, a matrix by column 0;
- a call with a fixed `uns` key only for an element of that key, so `pl.dendrogram` finds the record the file holds and
  never computes one in its place.

A call the R driver does not know fails, so a structure that gains a consumer is exercised with no edit there. A Marker
genes result is a record of the session, not a structure: the table states its calls on the element, from the grouping
of scanpy's record (`GROUPINGS.rank_genes_groups`: `pl.rank_genes_groups(key=)`, with its violin plot, which groups the
cells by the record's `params.groupby`, and `get.rank_genes_groups_df(key=)`). A prepared file's own elements carry the structure the web app would
give them (a categorical column a labeling, an `obsm` array a latent space where the one ranked order takes it, else an
embedding or a space), so scanpy's calls run on them too.

**Marks.** A case may carry a mark (`open`) for a defect known when the table was made, or for an outside tool's limit
(`outside:<limit>`, with the tool, its version, the limit and the evidence). A marked element must still fail: one that
passes fails the case with "drop the mark", so a fix is never left unrecorded. Where a writer refuses, the case stops there
as the first reader's failure.

**The highlighted cells' `.h5ad`** is a writer of the table. It holds the page as that step shows it, not the copy's
elements: the dataset's own columns as the step's fields say, the step's computed columns as the page holds them, the
user's fields, the embedding, and one boolean column a highlight group. It keeps no `uns['cellucid']`, so no record is
compared.

**An R object holds no float32.** What cellucid-r writes into one, and what a copy of that object writes, holds a double of
each float32 value; a graph read after an R step may hold doubles, each of which must be a float32 value.

#### An R object read whole by the web app

The web app's readers of an `.rds` or `.rda` (`data/anndata/transcode/seurat.js`, `sce.js`) read every element cellucid-r
writes into an R object, from the home the structure table names, by one rule (`transcode/r-homes.js`):

| Home | Read as |
| --- | --- |
| `misc` or `metadata(x)`, each entry but `cellucid` | root `uns` (`<column>_colors` among them); an entry the object's record lists as a modality's, that modality's `uns` |
| `misc$<key>` the record lists as `varm/<key>` (Seurat); a `rowData` matrix column (SingleCellExperiment), whatever wrote it | `varm['<key>']`, genes placed by name (NaN for a gene the table has no row of) |
| a reduction's `feature.loadings`, a reducedDim's `rotation` | `varm['<key>']` the record lists with the reduction (`varm/PCs` with `obsm/X_pca`), every gene a row, 0 for a gene the method did not use |
| a reduction the record lists as a modality's | that modality's `obsm` |
| a cell column `<key>_<modality>` in an object of several modalities | that modality's `obs['<key>']`; Seurat's own `nCount_<assay>` and `nFeature_<assay>` stay the dataset's |
| `<key>_<modality>_colors` of such a column in `misc` or `metadata(x)` | that modality's `uns['<key>_colors']`, as `cellucid_prepare()` writes it |

An R value becomes the `uns` value it is (`transcode/r-uns.js`): `NULL` null, a named list a mapping, a vector of one with
no `dim` a scalar, any other vector a 1-D array, a numeric matrix a 2-D array, a `dgCMatrix` or `dgRMatrix` a csc or csr
matrix, a data frame with automatic row names a record array, one named by its rows a frame of numbers. What `uns` cannot
hold (a factor, text with NA, a list of mixed members, another S4 object) is left out and named in the conversion notes.
A `uns` key that names a cell by its row (`iroot`, and each element the record lists that holds one whole number) moves
with the cells when the store is written in priority order, as both packages move it. The object's record
(`uns['cellucid']`) keeps its `NULL` members as null, since the history model requires some of them.

anndataR keeps `X_pca` with `varm['PCs']` as a `LinearEmbeddingMatrix` and an `obsm` data frame as a `data.frame`, both
under their AnnData names; `sce.js` reads both (`reducedDimEntry`), with the loadings found under the name of the
reducedDim read, as cellucid-r does, and `seurat.js` looks loadings up the same way.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-11 | Final results travel as values, heavy intermediates as recipes, and the Share dialog lets a person change either | A clustering and an embedding are small and are what was asked for; a neighbor graph is tens of megabytes and can be made again from its recipe with the same values | Every array in every file; recipes only |
| 2026-11-11 | A saved AnnData holds computed results under scanpy's keys, with the recipe recorded in `uns['cellucid']` | scanpy, scVelo and CellRank read the file natively, and Cellucid recognises its own results | Keys of Cellucid's own |
| 2026-11-11 | Python and R apply stored results; no method is implemented in the packages | One implementation of each kernel; the packages write what the browser computed, exactly as the browser's copy does | A second Leiden in Python and a third in R |
| 2026-11-15 | The bytes travel beside the history, never inside a value | A value with arrays in it would sit in the value pool on opening, and the file's hashes would differ from the page's | A file form of the `computed` value with the arrays inside |
| 2026-11-15 | The two additions to the file are keys it may leave out | Built first as required keys, they made every earlier file unreadable, the published starting views of the sample datasets among them, which are republished only after a person has looked at them. Left out at their defaults, no file changes that names no computed result | A new required key in the session file |
| 2026-11-15 | Every element of a result has values, or none has | A result half here cannot be mounted as made, and making the rest would compute what the file already holds | A result carried in part |
| 2026-11-15 | A scope's cells are always carried and always read first | A recipe cannot be made again without its cells, and a result cannot be placed on the dataset's rows without them | A recipe whose cells stayed in the sender's browser |
| 2026-11-15 | A save never computes | A result that is not in this browser is written as its recipe, and the copy leaves it out and says how to get its values. Computing for a save would turn a button that writes a file into a job of minutes | A save that starts kernels |
| 2026-11-15 | The dataset check reads the manifest, before any chunk | A session that shows its own UMAP names it in its data mapping; refusing it for a key the dataset lacks would refuse every session Compute was used in | A fingerprint over arrays the session itself brings |
| 2026-11-15 | The copy does not carry arrays in its changes; it is written from the reader's mounted view | The reader already presents a mounted result as an element, placed on the file's rows with what a cell outside holds: one placement for reading and for the copy, and no array held whole | Each computed array passed to the writer as a change |
| 2026-11-15 | `unchanged` is decided by the recorded result id | Comparing values would read every array of the object to say that nothing changes. A key recorded under another result is another result's values | A comparison of every value at every apply |
| 2026-11-15 | A key the object holds that Cellucid did not write is never replaced, whatever `overwrite` says | `overwrite` is for what an earlier apply wrote | An apply that overwrites a person's own column |
| 2026-11-15 | The record is JSON text | A recipe holds nulls and lists of records, which an AnnData `uns` mapping does not keep | A nested `uns` mapping |
| 2026-11-15 | R writes where `cellucid_view()` reads | A clustering is a factor column, an embedding `X_<name>` the reduction or `reducedDim` `<name>`, a graph a Seurat `Graph` or a `colPair`, a record in `misc` or `metadata`. An object with no place for an embedding or a graph (a SummarizedExperiment, a data frame) gets a row that says so | A place only the apply knows |
| 2026-11-15 | A pushed result always carries its values | Nothing computes it again; "Cellucid computes it again" would be untrue. One the saving browser no longer held gets a note of its own ("push it again"), and the Share dialog counts pushed arrays apart | A pushed array left to a recipe that cannot be run |
| 2026-11-15 | A published starting view holds no `computed` domain | A starting view is a view of the file as published, and opening a published dataset must never start a computation. The published starting views of the sample datasets stand as they are, byte for byte | Capturing the reviewed views again with an empty value (new bytes and digests for no change a person sees); starting views that carry computed results (every visitor would compute or download them on opening) |
| 2026-11-17 | A computed element is never written over a key the file holds in another letter case; the planner folds, the targets list keys as they are | A file system takes the two for one folder, so writing both breaks the file, and replacing the person's element is not allowed either | Exact keys; folding in each target |
| 2026-11-17 | Marker genes results are written on save as scanpy's `uns['rank_genes_groups']` (a workflow ends with markers) | `sc.get.rank_genes_groups_df` and `sc.pl.rank_genes_groups` read the copy as their own | A record of Cellucid's own shape |
| 2026-11-17 | What a Marker genes result was computed on is in the row and in `uns['cellucid']['analyses']`, never in scanpy's `params`; the record's `scope` is the open cells' digest | scanpy's readers own `params`. A Marker genes result keeps its groups' counts, not its cells, and Python and R plan from the session alone: the open cells' digest is the one all three can make | The digest of the run's own cells |
| 2026-11-17 | `unchanged` reads the earlier record back and compares values | Only a key the record lists is read, once a copy | A hash of the bytes |
| 2026-11-17 | Record packing is one function outside the element writer (`write/records.js`), through the memory model | An uncounted `new Uint8Array` was refused by the allocation contract, and counting it in the writer would have pulled its imports into the `computed` code closure | Packing in `element-writer.js`; the copy's own loop |
| 2026-11-17 | The names basis of a session only when no stored embedding is enabled | Every existing session keeps its bytes, and a dataset with a stored embedding keeps the stronger check | A names digest always |
| 2026-11-17 | One rule for "the gene axis the mapping reads" (`mappedGeneSlot`, in `app/actions/param-names.js` since 2026-11-20), read by the session code | Not a second copy in the sessions | Its own rule in the session |
| 2026-11-17 | Python writes raw's gene axis in place; R names reductions by scater's names (`PCA`, `UMAP`) and Seurat's (`pca`) | anndata 0.12 has no setter for `Raw`'s frame and refuses `adata.raw =` an AnnData built from it; scater and Seurat keep those names | Rebuilding `Raw`; one name for both |
| 2026-11-17 | R's `VariableFeatures()` follows only a selection Cellucid owns | A person's own variable features are never replaced, and a replaced selection's genes are not left stale | "Only when the assay has none" |
| 2026-11-17 | PCA's loadings in R hold only the genes the method used | Seurat's `RunPCA` and scater keep only those; a row of zeros would read as a gene with no loading | Every gene a row |
| 2026-11-17 | The golden's numbers are made by the app's own code, and its expected rows are written by rule | A planner change and a rule change disagree loudly | A golden written by hand |
| 2026-11-18 | A gene set is marked on the gene axis of the matrix the step's own mapping reads, in the web copy, Python and R | The web planner read the step's mapping, the packages the session's saved one (but the step's for a Marker genes result's matrix): a step that changed the mapping (to `raw`, or to another modality, as the MuData golden does) had the same set placed on different axes. On a raw-mapped dataset a set was kept in `uns` only | The saved mapping; the record only |
| 2026-11-18 | `varAxis`, not a slot name, in `CopyChanges`; every frame copied by one `copyFrame` | The copy's vocabulary for a gene axis is `element-slots.js`'s, and the frame's path comes from `ELEMENT_SLOTS`, so no slot list is restated. `raw/var` was copied node by node, its `column-order` as stored even when a child was renamed for a store | `varColumns` kept beside a new `varAxis` (it restates `elements` and adds a parameter to three pass-through layers) |
| 2026-11-18 | scater's reducedDim names and scanpy's test and correction names each have one home in the web repository, rendered for the packages; every generated home is checked byte for byte against its module (`shared-files-contract`) | R's apply wrote `PCA` and both readers read it back as `X_PCA`; the test and correction table was written by hand four times (web, Python, R, the form) and compared with nothing, and `computed-structures.json` had no check of its own | Hand-written copies |
| 2026-11-18 | Of two reducedDims read as one key, the first is read and the other named; a key differing from a table key only in case (`X_UMAP` given as `key_added`) is written as `UMAP` and reads back as `X_umap` | It keeps the object openable in the web and in R alike; an AnnData cannot hold both keys anyway (their folders are one on macOS and Windows) | R's refusal of names that differ in case |
| 2026-11-24 | A structure carries its resolved form; `formOf` is the one place "absent means the slot's first" is said; naming a slot's first form aloud is refused | A slot of several forms no longer says what an element of it is, so every reader that keys by form reads the structure's; one spelling for one thing | Resolving the form at each reader |
| 2026-11-24 | One table of encodings by form, checked for every structure; every form a slot takes is some structure's | The design's freeze rules and wave 1's implicit ones are one table; a form no structure writes would be vocabulary no writer runs on | Three freeze rules |
| 2026-11-24 | A family over a list has no constant superset: `method.superset` keeps the declared roles and `supersetOf(method, params)` adds the recipe's instances; instances by index, keys by value; a list of fixed choices is said as `each: '<option>'` | Its instances are the data's; a placeholder role would be a role no recipe writes. A lineage name is any text the data holds; a role is a role | A placeholder role; a second field |
| 2026-11-24 | A data key that is not portable refuses the run; it is not renamed | A key is decided before the run, and scanpy would write the same key, which no store can hold | Renaming |
| 2026-11-24 | Frames give no widths | A frame's columns are the data's (the terminal states a run finds), so nothing can read them before it is made | Declared frame widths |
| 2026-11-24 | A method's touches follow from its landings (`LANDING_DOMAINS`) | A new method that writes a PAGA needs no line | Touches per method |
| 2026-11-24 | A form key a form, not a `value` read by its structure | The store never knows an element's structure and its checks differ by form; one key a form keeps "given as its form, and as nothing else" and lets `put`, `read`, `specOfRead` and the session file decide by the form | A value told apart by structure |
| 2026-11-24 | A cell and cells are presented on the file's rows in both roots | A stored `uns['iroot']` is the file's row in both roots (a subsample's view leaves `uns` as stored); a computed one presented otherwise would be a second kind of `iroot`. Whoever needs the open cell maps the file row through the opening's rows | The open row on the open root |
| 2026-11-24 | A frame's index is the base's own index node | The copy then writes the object's names as the frame's index, which anndata requires of an `obsm`/`varm` data frame | A copy of the names |
| 2026-11-24 | A not-made cell is placed from its record; the positions of cells are kept as `<u4` | Its position is JSON alone, so `uns['iroot']` reads while its result is gone; the digest does not depend on a kernel's integer type | |
| 2026-11-24 | A modality's frame on the cells, stored and computed alike (`placedFrame`) | Presenting only a computed one would be data the twins cannot hold; presenting neither would leave "any obsm column" short for a modality | Skipping a modality's frame |
| 2026-11-24 | A graph of groups is told by its shape; the shape rule lives once, over metadata; the connectivities' check is the neighbor graph's | A listing must not read matrices, and a read must judge a record as the listing did; a second symmetry check would be a second definition of a graph the app trusts. The tree is stored in one row an edge, so it is read as undirected pairs | A rule by name; a second check |
| 2026-11-24 | Transitions follow scanpy's convention: entry `[i, j]` is a transition from `j` to `i` | `tl.paga` stores `transitions_confidence.T` and `sc.pl.paga` draws `nx.DiGraph(adjacency.T)` (read in scanpy 1.12.6, BSD-3), held by a record written from a planted velocity graph | |
| 2026-11-24 | The sizes' key is named by the caller; `storedResultKeys` is asynchronous | A computed PAGA's set is numbered and suffixed, which only its recipe knows; the keys of `uns` and `varm` are in no page state, and one reader of the file per opening keeps the answers | A guessed key; listing `uns` at opening |
| 2026-11-24 | A stored `uns['iroot']` is offered as the root | The file's own root is a choice a person can make | |
| 2026-11-24 | A PAGA follows its groups: written only where the column, as the apply leaves it, holds the recorded categories in order; one check of alignment (`pagaAligned`) for the overlay, the figure and the saved file | A merge recorded in the session is applied by the same apply, and a PAGA beside it would be indexed by categories the column no longer has; the three never disagree | Writing it always |
| 2026-11-24 | The labeling travels with the element, not with the method; `requireElementSpec` refuses a part it does not keep | Any later method that writes a `follows` structure gets it with no code of its own. PAGA's `categories` had never reached the store, because unknown spec parts were dropped silently: that drop was the cause, and it is now a refusal | A method's own `categories` |
| 2026-11-24 | Diffusion components are shown in as many dimensions as the view in focus has, from the second column | A 3D view stays 3D; scanpy's `basis='diffmap'` skips the stationary column | Always 2D |
| 2026-11-24 | Any `obsm` column, stored or computed, dense, a frame's or a sparse matrix's, is a continuous field that can colour and filter; Palantir's `obsm['palantir_fate_probabilities']` is kept as it is; no duplicate `obs` columns (owner, 2026-11-23) | "Any obsm column": fates, diffusion components, PCs | Copying fates into `obs` |
| 2026-11-24 | The field source stays `obs`; descriptors carry `obsm` | Colour, filters, legends, highlights, the analyses, agents, the history and sessions take an obsm column field with no branch of their own | A source `obsm` |
| 2026-11-24 | `X_pca[3]` counted from 0 and `table[Name]`; an obs column of the same name wins; an ambiguous name is offered for neither | The spelling of the layouts and of NumPy and pandas; no language consults an order of keys | Counting from 1; an order rule |
| 2026-11-24 | Listed from metadata, read on demand; the person's own fields are told to the reader | A file of 20,000 obsm columns opens as fast as one of none; the rule needs every name `obs` holds in one place | Reading columns to list them |
| 2026-11-24 | Columns of `obs` first in the list, obsm columns after | Listing by kind across both would put an element's columns between the continuous and the categorical obs columns, and every landing of a diffusion map would move every categorical column of the file (a job that names a field by its place is cancelled by a move) | One list by kind |
| 2026-11-24 | Renaming or deleting an obsm column field is refused, in `requireUnlocked` | The reason is a fact of the field, not of the interface, so it is checked whatever installed the actions | A refusal in the menu only |
| 2026-11-25 | Python and R plan in three passes, as the web copy does; values are made in the decide pass | The follows rule needs the labels plan, which needs the computed cell columns written first; a session's defect is refused before any row is planned or anything written | One pass |
| 2026-11-25 | A cell is its row, cells are names, on a saved object | The store keeps original positions; the object an apply writes is in original order (an object in a stored order is refused first); scanpy's `dpt` indexes rows by `iroot`, Palantir reads its waypoints by name | Positions on the object |
| 2026-11-25 | scater's name for `X_diffmap` is `DiffusionMap` | Checked against scater's reference manual (Bioconductor, scater 1.40.2): `runDiffusionMap()` is defunct there, and `plotDiffusionMap(object, ..., dimred = "DiffusionMap")` still reads a reducedDim of that name | `diffmap` |
| 2026-11-25 | A key without `X_` comes back under itself in R; a reducedDim or reduction with a table's column names is read as an obsm data frame; R writes gene trends as a `rowData` matrix column (Seurat: `misc`) | `DM_EigenVectors` must come back as Palantir's key; fates are named columns; a Seurat object's feature metadata holds no matrix | The `X_` prefix rule for every key |
| 2026-12-05 | cellucid-r reads an object's reductions for a session under the keys the session names; a reduction already named `X_<name>` is that key in R and in the web app's reader | cellucid-r refused "latent uses obsm['scanvi'], which this dataset does not have" on a Seurat object and a SingleCellExperiment of Suo's cells holding every embedding: no reduction name read as an obsm key without `X_`, and an apply's record covers only what an apply wrote. A session's keys are what the file held, the one place the many-to-one rule can be undone; the view is read under them, reusing the record's path (a name to a key), not a second reader | A rule that maps both ways (a marker for "no prefix" in the reduction's name: it renames every Seurat and scanpy convention and still misses other converters' objects); aliasing missing keys in the mapping check only (the cell-order check, obsm column fields and copies read the view's `obsm` by key too) |
| 2026-11-25 | Numeric frames are plain numeric columns only (Python) | A nullable column is a group in anndata's encoding, which the web's probe does not read as numbers, so the three agree on what a frame of numbers is | Nullable columns as numbers |
| 2026-11-25 | A data frame passed as an embedding whose column names are a table's is written as an obsm data frame by `prepare()` and `cellucid_prepare()` | So a session made in a viewer of an applied object names `palantir_fate_probabilities[Beta]`, the name the apply's check knows; a frame named `x`, `y` is a table now (name its columns positionally, or pass a matrix) | Writing every frame as an embedding |
| 2026-11-25 | The golden runs each trajectory method as a step of its own, every input handed over as the page hands it; its expected rows are written by the generator's own rules, never by the copy plan | That is how a person makes them, each step reading the result before it from the computed store, with the same numbers either way; the golden is the check that the three writers agree, so it must not be one of them | One chain; rows written by the copy |
| 2026-11-25 | The golden's merge case is a recorded rename onto a label the column holds | The app's own merge of a dataset column makes a new column and leaves the grouping as it was, and a rename onto a held label is refused by the action; the overlays an apply reads can still hold one (a session another writer made), so the three writers must read it alike | |
| 2026-12-06 | The follows rule holds an element the object already holds (`unchanged`) to the column as the apply leaves it, in the three writers and the save into the folder: one whose groups the apply changed is taken off the object (`remove`, with the follows note) | Applying the golden's cut tip after the clusterings' (the cut's `leiden_R`, 13 categories, over the sub-clustering's 11, with overwrite) left `uns['dendrogram_leiden_R']` of the 11, and `sc.pl.dotplot(…, dendrogram=True)` refused it ("Incompatible observations"); a second save into the folder did the same. The rule had been written for the elements an apply writes. Seen failing before and passing after in the web, Python (scanpy's dot plot draws after the cut) and R | Keeping it (a file scanpy cannot plot); refusing the apply (the column change is what the person asked for) |
| 2026-12-06 | A plan's rows (the copy's, the apply's in Python and R) carry no key of why beside their note; a unit test compares a row's note with the rule that writes it, given the facts (`pagaAligned`, `unaligned_note`, `.computed_unaligned_note` over the categories recorded and those the column holds now), or with the module's own note (`REPLACED_IN_PLACE_NOTE`, `REMOVED_IN_PLACE_NOTE`) | A row's shape is the history golden's, which compares the three languages' rows with each other, words included; compared with its rule, a test fails when the decision or its facts change, never when the words do | A `reason` on every plan row (a shape shared by three languages, for a test's sake, where the golden already compares the rows) |
| 2026-11-25 | The follows rule reads the column through the labels each earlier apply of the session gave it, in the three writers | The tip of "Computed" writes `leiden_2` with a category renamed; applying the trajectory's tip after it planned the PAGA `not-applied` ("its categories changed since"), since the rule compared the recorded categories with the column before this apply's renames only. Seen failing before and passing after in the web, Python and R | |
| 2026-12-07 | An earlier apply's category rename counts as the category itself by the object's history (`history_applied[].renamed`), whatever step renamed it, in the three writers; the labels plans' `restored` (only the renames the step being applied repeats) is gone | With the record's followers held to their grouping, cellucid-python's "Computed again after all branches" took the trajectory's PAGA off: the step applied last does not repeat the trajectory branch's rename, so the column's `Late` read as other than the recorded `5` | Restoring only the renames the step repeats |
| 2026-12-22 | A session's `computed` and a saved AnnData's `uns['cellucid']['computed']` say the code behind each result's values, required; an entry of the record without it is passed over by the reader and refused by an apply, and an apply takes the object's elements as its own only by id and code | A file that says no code gives an earlier version's values back as today's: the browser's store took them under today's stamp, Run again was answered by them, and an apply after a mend said `unchanged` over the old values | A default for a file without it (nothing says which version made its values, so any default would call them something they may not be); the app's version (it moves with every release, and says nothing of a method) |
| 2026-12-22 | The goldens say made-up codes (`method:` and a digest of its name) | The golden's bytes stay the same when a kernel is mended, and the three readers compare text they cannot derive | The kernels' own fingerprints (every mend would rewrite the goldens of three repositories) |
| 2026-12-07 | `uns['cellucid']['computed']` records, with each entry, the grouping each of its elements by a grouping was computed by (`AppliedComputed.follows`, required); the follows rule holds every such element the record lists, mounted by the step or not | A step that no longer mounted PAGA's result and merged two of its groups kept `uns['paga']` and `uns['leiden_2_sizes']` of the groups before, in the three writers: the rule only saw the results the step mounts. The golden's `apply.chains` "held" pins it in the three suites | Reading the grouping from scanpy's own `uns['paga']['groups']` (no categories; a file's own PAGA has no recipe); dropping an unmounted result's elements whatever their grouping |
| 2026-12-22 | `uns['cellucid']['computed']` says, with each entry, which of its elements are tables (`AppliedComputed.tables`, required): those whose structure is encoded as a data frame. Every reader and both prepares keep the column names of one; the positional rule is for what no record speaks of | Palantir's fates of the clusters `1`, `2`, and ComBat's scales of the batches `1`, `2`, came back from a SingleCellExperiment, from Seurat and through `prepare()` as arrays counted from 0: `palantir_fate_probabilities[1]`, saved as the fate of cluster 1, was that of cluster 2, or was not found. Seen failing before and passing after in the web, Python and R | A list of methods or keys that write tables (each new one would have to be added in three languages); the structure id of every element in the record (a reader asks one question of it); names marked so that they never look like places (they would no longer be the clusters') |
| 2026-12-07 | A column rename renames the column in every record of `uns['cellucid']` that names one, except the log `history_applied`, whose readers follow later `renamed` entries | A renamed column left `defaults.obsKeys`, `totalCounts`, `outlierQuantiles['fields']`, `pulled` and `computed`'s keys naming a column the file no longer holds: a launch listed a column that is not there, the totals were read from nothing, and a second apply wrote the computed column again beside its renamed self. The golden's `apply.chains` "renamed" pins it | Rewriting `history_applied` (it is the record of what each apply did) |
| 2026-12-07 | The golden's analyses are written as the page exports them (the docked panel's id `genesPanel`, each settings value its analysis's `exportSettings`), and the fixture test restores every analysis of every golden through the page's own analysis classes | The golden stored the Marker genes panel under `markers` (no panel has that id) and the signature's settings without `view`/`customPageColors`: a page refused five of its analyses, and the packages' tests read a shape no page writes | A schema check of the analysis values |
| 2026-11-25 | Text is found and read in one place (`textArrayOf`, `frameIndexNode`, `frameRows`, `readText`), a plain or a nullable `string-array` alike; a computed frame is indexed by the object's own index node | anndata 0.13 with pandas 3 writes every index as a `nullable-string-array`, which a reader of an array alone refused ("has no index to name its rows by") | A nullable index presented as a plain array of its values (the mask would be lost in a copy's frame, and the frame's index would be in another encoding than the object's) |
| 2026-11-25 | A field's position follows the mount, whatever slot its element is in (`fieldsInMountOrder`); the listed order is unchanged | A load ends as superseded, and an outlier job is cancelled, when the field's position changes; with every column of `obs` positioned before every obsm column, each landing of an obs column moved each obsm column, so a column of `X_pca` being read was cancelled when a clustering landed | Positions in the listed order; keeping a moved field's old descriptor (the outlier route names the position) |
| 2026-11-25 | The first-class matrix is a test a computation, in three spec files over one walks module | The one test that walked every row grew with the matrix to 480 s; a test a row (37 more) moved Playwright's equal-count shards so that Chromium's shard 8 of 10 planned 49 files, over the bounded runner's 48 | One test a fixture; a test a row |
| 2026-11-24 | A pseudotime from an obsm column records the element and its column | A recipe is read without the name rule and goes stale when the element is replaced | Recording the field's name |
| 2026-12-01 | A key of a set made of the data is written under its portable name (`portableNames`), and the plan's notes say which; a name the person gave still refuses | The person named nothing: the name came from a column of their file (an `.h5ad`'s `louvain:0.5`), so "rename it" asked them to change the file | Refusing every name that is not portable |
| 2026-12-01 | A computed frame's columns are made portable when the elements are made (`portableColumnNames`), a function that cannot fail | A terminal category with `/` or `:` let Palantir compute to its end and then fail to store, the run lost | Checking the names before the run; renaming in the store |
| 2026-12-01 | A `uns` row of a cell moves with every reorder of the rows, by one rule in each package; which `uns` keys are rows is read from their values | `restore_original_order()` left `iroot` a row of the stored order, so the root became another cell; recording each key's structure in `uns['cellucid']['computed']` would change the history model's shape for one structure | A structure recorded per key |
| 2026-12-01 | Python and R plan a person's copies against the object as the apply leaves it, and find a copy's source by key alone | A copy of a computed column refused the apply, and a copy of any continuous obs column but the first did too (`sourceIndex` compared with a position in `obs`, which no object holds) | Comparing `sourceIndex` with a list rebuilt in each package |
| 2026-12-23 | A copy of a pushed or a computed field brings its numbers in the session, and Python and R look for the source of a copy that brings none among the object's own columns alone (over the row above) | A copy found by the name of its source took what had the name then: a result made again, a column pushed since, or the object's own | Reading a copy through a result of the step, or through another field of the person's own |
| 2026-12-01 | A PAGA by a modality's own grouping is the modality's (`mod['rna'].uns['paga']`, `cell_type_sizes`): a method whose elements follow its labeling is of the labeling's modality (`planModality`) | scanpy's own layout, so the keys need no portable renaming and every writer's existing modality rule places it; at the root under a portable key, Save AnnData and the Python and R apply left it out | The root under a portable key (`rna_cell_type_sizes`) |
| 2026-12-01 | A stored result is looked for in the dataset's groups first, then in each modality's, in the file's order | Deterministic, and the dataset's own wins as it does for a column the MuData view shows | Only the dataset's groups |
| 2026-12-01 | Only a labeling the elements follow, an expression matrix or a result read decides a plan's modality; a method that reads only a graph or a latent space stays the dataset's | A diffusion map, Leiden, neighbors or Palantir's diffusion maps on a modality's graph or latent space write no element of the modality | Every input deciding the modality |
| 2026-12-01 | A copy is written in the type the viewer holds its source (float64 for an integer wider than 16 bits, else float32) by all three writers | The viewer's copy is an alias of its source's values; the packages kept float64 sources and integers each in their own way | Each writer's own type |
| 2026-12-10 | scanpy's records that name a column follow its rename, the object's own included, by one table the three writers read (`GROUPINGS`); a record of unknown structure is left, and the row's note says so | An apply that renamed a column and left these naming the old one made scanpy's calls fail on its own output (a `KeyError` in `pl.rank_genes_groups_violin`). Each writer kept its own idea of what to rename, and the round-trip table's mark was a fourth | A list a writer; only the records Cellucid wrote; every text equal to the old name taken for a column's |
| 2026-12-10 | A person's own Save replaces what an earlier apply or copy wrote (`overwrite` on `history.anndata.save`, false for an agent or a script unless it asks); the dialog has no new control | Without it a later step could not be saved on a copy of an earlier one: every replaced element was "not applied". What is shown is what is saved, and a copy never touches the dataset's own file | `overwrite` false for everyone, as the packages' default; a switch in the dialog |
| 2026-12-10 | A category is named by its label's text, in the three writers (`categoryLabelText`) | The planners told categories apart by type and text, so a session's rename of the integer category `2` was "not applied", while the viewer shows and a session records its text | Names by type and text |
| 2026-12-21 | cellucid-r keeps `pts` and `pts_rest` as data frames named by their rows and refuses (`not-applied`) a Marker genes record of a gene the var names repeat; the web app and cellucid-python write it as scanpy does | A numeric matrix with repeated row names reached the web app's R reader and zellkonverter as a bare array, which `sc.get.rank_genes_groups_df(pts=True)` cannot index; `S4Vectors::DataFrame` (repeated row names allowed) reaches reticulate, and so zellkonverter's `SCE2AnnData`, as an R object capsule that anndata cannot write (`IORegistryError`), and the web app's R reader leaves it unread | A matrix for `pts`; `S4Vectors::DataFrame`; making the names unique, which would name genes the var index does not hold |
| 2026-12-22 | In a saved AnnData, and in an object a session is applied to, an element by a person's own field follows the field, not the name: held to the digest of the codes its result noted | The field is written by the same save under the name it has now, so a graph under the name it had would point at no column, or at another field that took the name; the categories' names alone would keep a graph whose cells moved between groups | Matching the categories by name, as for a column of the dataset (two groups that trade names, or cells moved between them, would pass) |
| 2026-12-22 | scanpy's records that name a category are given its name of now by every writer, the object's own among them, by the shared table (`GROUPINGS`, `categories`) and one rule | scanpy looks a dendrogram's leaves, a Marker genes record's groups and the doublet scores' samples up by name: after a category was renamed, `sc.pl.dotplot(dendrogram=True)` and `sc.pl.scrublet_score_distribution` failed with a `KeyError`, and `sc.pl.rank_genes_groups_violin` drew the group with none of its cells, without a word | Telling people to compute the dendrogram again (the values are the same); taking a renamed category for a stale record; renaming the dendrogram alone |
| 2026-12-22 | A name is read in the object at the time its history speaks of, from the renames every apply records, by one rule in the three writers and the replay; a name of two readings is not applied | A step's names are the dataset's own, and the object holds an earlier apply's: a category renamed again after an apply was `not-applied` ("no category"), a rename taken back stayed, and names that changed places were read as each other | Looking a name up among the names of now, then of before (a swap reads as itself); recording the dataset's own name beside every column (an object applied to by an earlier release has none, and two histories have two); taking the likelier of two readings |
| 2026-12-22 | A Marker genes record of a group no file has a column for (`NK/T`), or, in R, of a gene named twice, is written without its shares and says so | The whole result was left out for two tables scanpy itself writes only when asked; its record arrays hold any name, and `sc.get.rank_genes_groups_df` reads it | Refusing the record; the shares under another column name, which scanpy's plots by share do not find; the group renamed in every table, which the column does not have |
| 2026-12-22 | Doublet scores name a sample by its category's name as a store can hold it, at the run and after every rename, and the result says how many differ | There is no other form: anndata refuses or misreads the key, and scanpy takes the category's own | Refusing the run; the exact name in `.h5ad`, which reads back as nested groups |
| 2026-12-22 | An Enrichment result is written as `uns['enrichment']`: its settings, the library file's record, and one data frame with a row a group and set, under the CSV's names | A row is read by one filter, whatever the method; the genes behind a set stand in its row; the file read in the viewer and the one read from the CSV are the same table. The library's version, license and paper go with the numbers they decided | An array a statistic, groups by sets (decoupler's `obsm` layout, whose rows are cells; no place for a set's genes; the sets of each group differ); a frame a group (a group's name would be a path); the running score's points, which the viewer makes from the genes |
| 2026-12-23 | Values stored by gene travel with the digest of their genes' names in their order (`computed.genes`), and are used only where the dataset lists the same: the page leaves the result as its recipe, an apply writes none of them, and each says so. Names are compared as R's objects write them (`HLA_A` as `HLA-A`) and without what makes a repeated one unique (`-1`, `.1`) | A dataset is known by its cells and the number of its genes, and these values are kept by position: on a file that lists other genes, or the same ones in another order, highly variable genes, loadings and trends landed on other genes without a word | Refusing the whole session on other genes (its cells, fields and layouts are right, and a gene is asked for by name); keeping the names themselves in the session (tens of thousands a file); the digest of the exact names (an object that went through Seurat would have lost them) |
| 2026-12-23 | A result by numbered clusters is written, and stays in the object, only beside those clusters, told by the digest of their values, in the three writers | Another run under the same name has the same numbers: PAGA, the sizes, a density and the markers of the old cluster 2 stood under the new cluster 2 in the saved file, where nothing says so any more. The file outlives the page that could have said it | The names and their number (they agree for any two runs of as many clusters); writing it with a warning in the row (the file keeps the record and loses the warning); a column for the old clusters (an array the person did not make) |

#### The round-trip matrix

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-09 | The cases are a product of axes with rules, made from the registries | A method, a structure or a format added later joins every case its axis takes with no edit to the generator, and a pair that applies without a case fails a contract test that names it | A list of cases kept by hand |
| 2026-12-09 | A case's expectation is the golden projected through its entries; values are read from the golden at run time | Nothing a case expects is written by hand, so the table cannot agree with a wrong writer | Expected values in the table |
| 2026-12-09 | A writer that applies a golden takes only inputs that hold the golden's dataset whole | Loom loses the categories' order, Cell Ranger and MatrixMarket hold no obs columns, and a file with its own neighbor graph holds keys the golden also writes: those are copied and prepared for what they hold | One expectation bent to each format |
| 2026-12-09 | The categoricals golden is a session of its own | Ordered, unused, empty, numeric, missing, single and Unicode categories would change every other reader of the main golden. Its expected file states each apply's columns apart from the copy planner | Those columns in the main golden |
| 2026-12-09 | The inputs are committed fixtures, checked by decoding them | The Node job covers every input with no Python or R | Inputs made at test time |
| 2026-12-09 | The web writes a case through the page's own stack in Node | A driver that called the writer with changes made by hand would test a page nobody opens | The writer alone |
| 2026-12-09 | A marked case is run and must fail | A fix that turns it green says to drop the mark, so no mark outlives its defect | Skipped cases |
| 2026-12-09 | An apply's report on an R object keeps the plan's rows, whether the apply wrote and its record, and replaces the report before it | The plan it kept held the object the plan was made on, which held its own report: each apply nested every object before it (Measurements). A report's plan has no such context, so `cellucid_apply_plan()` refuses it and says to make a plan with `dry_run = TRUE`. cellucid-python returns its report and stores none | The plan with its context on the object |
| 2026-12-10 | The writers keep numcodecs' `shuffle` filter in Zarr v2 (the owner) | anndata, zarr-python, scanpy and the web app read it; anndataR 1.2.3 (Rarr 2.0.1) does not, which the table marks as that tool's limit. The `.h5ad` legs, and cellucid-r on its own stores, read everything | Writing stores one reader needs |

#### An R object read whole

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-10 | The reader keeps a `NULL` member of the object's record as null | The history model holds `cells` and `scope` as nullable and required, and cellucid-r keeps them as `NULL` members; left out, the model's check refused the record | cellucid-r writing another value |
| 2026-12-10 | A cell column `<key>_<modality>` is the modality's, in the web app's reader and in cellucid-r's own | An R object has one cell frame, so cellucid-r writes a modality's column so; read at the root, a copy planned the modality's PAGA as not applied for want of its column | Moving Seurat's per-assay counts too (the library-size names hold them at the root) |
| 2026-12-10 | Loadings are read as `varm` only where the record lists them with their reduction | A Seurat object's own PCA loadings have no `varm` key the object names, so none is made up; they are listed with the parts not read | A key invented for them |
| 2026-12-10 | An array of one value is kept in R as `array(x, 1)` | R holds no scalar apart from a vector of one; with a `dim` it reads back as an array | Every vector of one read as a scalar |
| 2026-12-10 | `prepare()` in both packages keeps to the Cellucid-ready subset | Carrying every `uns` record and graph would change both packages and the specification; the R object itself opens whole in the web app | Every record carried through `prepare()` |

### Measurements that justify it

2026-11-15; Node 26.11, the M1 Pro, the computed store on disk as a browser
keeps it; not a browser page. The 561,947-cell dataset; its neighbor graph
has 12,558,296 entries.

| A session file carrying | Written | File | Peak while writing | Opened into another store | Peak while opening |
| --- | --- | --- | --- | --- | --- |
| labels (69 categories) and a 2-D UMAP | 0.20 s | 4.3 MB | 22 MB | 0.04 s | 10 MB |
| the same and the neighbor graph | 4.9 s | 82.6 MB | 306 MB | 0.61 s | 167 MB |

Peaks are JavaScript memory (heap and buffers) beyond what was held before.
The graph's arrays are 102 MB as stored: the writer holds an array and its
compressed bytes at once, and the reader holds the file's arrays until the
load ends. This is why Intermediates is left out of a share unless asked
for.

| A copy of the dataset (reader in process, 256 MB for the gene-major block) | Time | File | Peak beyond the open dataset |
| --- | --- | --- | --- |
| nothing computed | 37.7 s | 223.2 MB | 129 MB |
| a computed clustering | 22.6 s | 223.6 MB | 138 MB |
| a computed clustering and a computed neighbor graph | 28.9 s | 288.9 MB | 153 MB |

The graph adds 65 MB to the file and 15 MB to the peak: it is streamed, not
held. The first row's time includes reading the store from a cold disk.

In two browsers on real computations (`computed-session.spec`): a file that
carries a clustering as its recipe alone computes the clusters again in the
other browser, with the sender's values cell for cell.

**The copy with Prepare results** (2026-11-17, Node, the reader in process
over Suo's store on disk, the computed store on disk as a browser keeps it,
seeded values of the methods' dtypes; each variant twice in its own process,
alone, load 3.6–14):

| A copy of Suo with | Time (two runs) | File | Peak beyond the open dataset |
| --- | --- | --- | --- |
| nothing computed | 23.1 s, 22.0 s | 223.2 MB | 194 MB, 132 MB |
| QC metrics (14 obs, 6 var columns) and PCA (50 components) | 39.9 s, 30.8 s | 337.8 MB | 80 MB, 112 MB |
| the same and a Marker genes result (30 groups × 5,103 genes) | 32.3 s, 31.5 s | 342.7 MB | 121 MB, 115 MB |

`X_pca` (112 MB of float32 at Suo) is the bulk of what the Prepare results
add; it is streamed, so the peak does not grow with it. The Marker genes record
adds 4.9 MB and no measurable time. The spread of one variant (22 to 38 s with
nothing computed across runs) is the disk and the machine's load.

**A session with Prepare results** (Node, Suo, 26 elements of the methods'
shapes and dtypes; load 3.9–5.5):

| Share | Genes | Arrays held | Write | File | Write peak | Open in another browser (peak) |
| --- | --- | --- | --- | --- | --- | --- |
| QC finals (the defaults) | 5,103 | 35.6 MB | 1.91 s | 12.8 MB | 20.7 MB | 0.28 s (37.4 MB) |
| QC finals | 36,601 | 36.9 MB | 1.97 s | 14.1 MB | 21.5 MB | 0.27 s (42.6 MB) |
| QC finals and PCA included | 5,103 | 143.7 MB | 5.60 s | 120.9 MB | 474.5 MB | 0.44 s (440.9 MB) |
| QC finals and PCA included | 36,601 | 151.1 MB | 7.14 s | 127.7 MB | 478.6 MB | 0.67 s (446.8 MB) |

PCA's scores are float32 noise to a compressor (121 MB of 144 MB) and the writer
holds each carried array whole with its compressed bytes: an included PCA costs
about three times its bytes at the peak, which is why PCA is an intermediate and
travels as its recipe by default.

**The golden generator**: 0.88–0.95 s and 217–228 MB with the Prepare branch,
both Marker genes runs and the MuData golden (0.76 s and 154 MB before); the
expected file grew from 243 kB to 1.1 MB.

#### The trajectory's elements

Nothing in the structures, the registry's vocabulary, the kept forms or the
apply rules sets a budget: `cellRow` and `cellNames` make one pass over the
rows of their base once a node, and a frame adds no pass.

**Listing columns of `obsm`** (Node, median of 9; load 9.9–10.5): the rule
alone, 2,000 columns 0.5–0.6 ms, 20,000 columns 5.5–7.6 ms; the reader's
listing from an open store's metadata 0.8 ms and 8.6 ms; copied across the
worker boundary 0.9 ms and 9.2 ms. No step is near a frame (50 ms).

**Reading one column of Suo's stored latent** (`scanvi[3]`, 561,947 × 24
float32, chunks of 2,730 rows; Chromium, alone, every cell open; five fresh
pages, load 7.5–8.6): the first column of the element on a page 169–257 ms,
median 217 ms; the next column of the same element (its chunks in the
decoded-chunk cache) 3 ms; an `obs` column of numbers 9 ms.

**Landing obsm column fields** (Node, the smoke fixture's 120 cells, two
views, median of 5; alone, load 7.5): 2,000 columns land in 9.7 ms and leave
in 5.8 ms; 20,000 land in 72 ms (`applyMount` 5.4, `getObsFields` 1.1, the
check 9.2, `adoptObsFields` 23.4 ms) and leave in 48 ms, the one synchronous
stretch about 34 ms: under a frame's 50 ms, so the list is not split. The
check's obsm column test takes a fast path for the usual record.

#### The round-trip matrix

- **The table** (2026-12-10): 183 cases (9 core, 170 full, 4 heavy), 583 KB; its inputs 3.3 MB on disk. No defect of
  Cellucid's is marked: 48 marks name outside tools' limits (36 of them `shuffle`). When it was first made (2026-12-09) it had 185 cases and marked four defects, each since fixed: scanpy's
  records left naming a renamed column, an R object read in part, an R apply's report, and the neighbor record of a
  prepared file; and it found two more, a session that could not be replayed on its own copy and an integer category
  not renamed.
- **The dumps agree**: Python's equals the web's on all thirteen AnnData and MuData inputs and on files with every
  structure the matrix writes (2026-12-10); cellucid-r's rows equal them where anndataR reads the element.
- **scanpy reads the golden applied**: 161 calls on `.h5ad`, about 13 s, and 4 s on Zarr.
- **An R apply's report.** On the golden's SingleCellExperiment the object grew from 263 KB to 9.5 MB after the first
  apply, 122.5 after the fifth and 124.7 after the sixth, where the measurement was stopped; `saveRDS()` did not end
  within 150 s. Now all 17 applies leave 1.8 MB, and one more adds nothing.
- **An R object read whole**: for the golden, 32 `uns` elements and three of `varm` that the web app did not read before,
  in each of the five cases where R writes and the web reads.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Arrays in the copy's changes (`obsm`, `obsp`, `varm`, nested `uns`) | Replaced by the mounted view (Decisions) |
| A file form of the `computed` value with the arrays inside it | The page memory this design avoids, and other hashes in the file than in the page |
| `manifest.computed` and the scope's `intermediates` as required keys | Every earlier file became unreadable (Decisions) |
| A not-applied row for a Marker genes key the file holds of its own | The result takes the next number instead: a person's own `rank_genes_groups` and Cellucid's sit side by side |
| Rebuilding Python's `Raw` with `anndata.Raw(adata, X=…, var=…)` | Refused by anndata ("Can only init raw attribute with an AnnData object") |
| Building `pts` frames from dicts keyed by group name | Two groups whose names read alike would merge into one column and hide the collision the check must report |
| Regenerating every SingleCellExperiment corpus file with SingleCellExperiment 1.34.0 | It would have changed `sce.rds`'s bytes, which other tests open, for no gain: only `sce_dense.rds` (with `TSNE` and a `umap` beside `UMAP`) was regenerated |
| The resolved form kept out of `STRUCTURES` | Every reader would repeat `formOf` |
| Saying the docs reference's keys at placeholder params for every option | A `when` or a flavour table reads the options; the reference says a derived key of `<option>` values and a list as `<list>` |
| `cell` presented on the open root as the open row | Above |
| Placing a MuData modality's integer column as a pandas nullable integer so its type survives | The stratified subsample reads the same view; a map of the stored types (`obs_types`, `stored_dtype`) changes nothing else |
| `placedFrame` in `views/mounted.js` | Moved to `modalities.js`, where the MuData view places every modality element, so the stored frame uses it too |
| `extractConnectivityEdges` for PAGA's connectivities | It keeps relative strengths, and PAGA's threshold is on absolute weights |
| A table keyed on the previous root to find what to forget on a replace | The table is made lazily; a scan of the caches by name is exact |
| Reading a sparse column through the subsample's CSR view | It needs the view's row pointers read first by the gene-index machinery |
| Listing obsm columns by kind with the obs columns | Above |
| Testing the own-keys path through a later mount | It passed with the listener removed; the contract waits for the listener's own mount |
| A PAGA by a modality's grouping cut to the modality's cells | A neighbor graph made first, its own action on the cells asked, was then of other cells than PAGA's, and the chained run refused ("the graph is of 480 cells and the labeling of 400") |
| A result read named by its elements' own keys and the result's modality in the recipe | It changes every recipe of a modality's result read and the page-key lookups; the plan-only `resultModality` keeps the recipe as it was |
| Every column in each apply of the categoricals golden | 1.46 MB; only the columns each apply wrote are kept (772 KB) |
| The neighbor-graph inputs written from the golden's graph | Its expected file holds a fingerprint, not the graph; the inputs hold scanpy's `pp.neighbors` (Python) and a nearest-neighbor graph of the embedding (R) |
| `pl.rank_genes_groups_dotplot` as a call that reads a Marker genes result | It fails inside scanpy on these records (a `TypeError` aggregating an object column) whatever the writer, so it says nothing about the file |
| An `obsm` data frame read by column 0 | scanpy's `get.obs_df` raises `KeyError`; a person passes its first column's name |
| The object's record read as any `uns` value in R | `history_applied` is a list of records, which is no `uns` value; the record keeps its own reader |

### Known limits and open items

- **The session writer holds each carried array whole with its compressed
  bytes**, and the page puts carried arrays into the store by copy and holds
  the file's until the load ends (the table's peaks). Streaming an array
  between the file and the store is not built. Page memory in a browser was
  not measured.
- **A save is refused with a sentence when nothing knows the cells of a
  scope a carried result was computed on**: the reader holds them for
  mounted results and the computed store for the rest. A result that
  arrived as its recipe alone has its cells kept in the catalog beside the
  reference that names it, so a reload finds them; only in a window that
  keeps nothing do they die with the page ({ref}`compute-record-store`).
- **The library file carries recipes only**, and no scope's cells.
- **The copy's peak is measured on one dataset** (0.24 GB) only.
- **`scanpy.tl.umap` and `scanpy.tl.diffmap` were run on the applied golden
  object's cells; `scanpy.tl.leiden` and `scanpy.tl.paga` were not** (the
  test environment has no igraph).
- **Python and R hand a session's manifest on with the two defaults filled
  in**; the web reader hands it on as written.
- **A pushed graph or embedding a SummarizedExperiment or a data frame has
  no place for** is a row that says so, not a write.
- **`pts` covers the genes a Marker genes result tested**, as `names` does, not
  every gene of the file.
- **`X_UMAP` stays among the UMAP keys** (`data/data-mapping.js` `UMAP_KEYS`,
  Python's `data_mapping.py`, R's `.umap_keys`, the conformance fixture):
  neither reader makes it of an R object's `UMAP`, which is `X_umap`; it stays for
  a file written elsewhere.
- **A gene-set column's name is compared with the frame's own columns
  exactly**: a column held in another letter case is refused by `changes.js` in
  one sentence rather than reported as the dataset's own, as a computed
  element's folded clash is; the same holds in the packages, and one rule would
  need the three writers.
- **A session opened on a saved copy** shows its names literally: the state is put back by
  the dataset's own names, so where the copy's `obs` holds a rename of the same history, a
  renamed column the session uses is refused as missing. An apply and a replay read such
  names (above); putting a state back does not.
- **R has no int64**: an int64 part reads as doubles, exact to 2^53 (none is
  written today).
- **The MuData golden's expected `requires`** is the session header's, while its
  tip colours by `cell_type`; R asserts the plan's own `requires`.

#### The trajectory's elements

- The listing judges a computed PAGA record against its column by count; a
  column renamed in the file to the same count is caught by the read, which
  compares names. A record's sizes are read only when they are one whole
  number a group; otherwise the overlay counts them.
- An element of the cells made first on other cells than the plan it feeds
  (a modality's PCA read by neighbors of every cell) is read stored through
  the reader's scope ({doc}`09_mounted_view_and_reads`); a result made
  again that read one is refused, since only a result the page shows can be
  read through another scope.
- A global column literally named `<modality>:<key>` (mudata before 0.4
  copied a modality's columns so) is taken as the modality's, as the copy
  target takes it; its values are the modality's in such files.
- `pagaAligned`'s words name `obs['cell_type']` for a modality's column (the
  overlay, the copy, Python and R alike).
- A computation reading a computed frame as an input reads its rows from the
  result; no method reads a frame as an input yet.
- A data frame's categorical obsm column is not a labeling input (a
  labeling fill reads `obs`). A frame column's place is not known while
  another of its columns is not listed: such a column is refused as a
  pseudotime with that reason.
- A sparse column on a subsample reads the stored column whole for each slab
  of 8M rows.
- cellucid-python pins `anndata <0.13` and `pandas <3`, so it reads a file of
  nullable text as pandas' `string` type; writing the object again with
  anndata 0.12 needs `anndata.settings.allow_write_nullable_strings = True`
  (anndata's own rule).
- A computed element the apply does not write (the object holds its key of its
  own) is not in the view Python and R plan a person's copies against, so a
  copy of it reads the object's column of that name, by the same rule as the
  labels.
- R's apply keeps a data frame's `uns` records as its attributes;
  `uns.eigenvalues` is not applied there, by the `with` rule.
- A `reducedDim` of a person's own, or a data frame in their own `obsm`, whose
  column names happen to be positional (`A1`, `A2`) is read as an array: no
  record says that it is a table.
- The web app's `.rds` reader has no session in hand when it opens a file: a
  Seurat `.rds` of Suo opened in the browser shows its latent as `X_scanvi`.
  A session is restored on the dataset it was saved on, so no walk needs it.
- `cellucid_prepare()` in R does not carry the object's `computed` record
  into `uns['cellucid']`, so a file it writes does not say which of its
  elements are Cellucid's.
- An R object a session was applied to and saved with `saveRDS()` was
  refused on opening in the browser (its records are lists, which `uns`
  cannot hold); the reader now carries them as JSON text. The defect predates
  the trajectory.
- Kept data this made again, said once: the `computed` fingerprint moved with
  the forms, the kept forms and the labeling of a value; the gene indexes'
  fingerprint with the mounted view's node pieces, PAGA and the obsm column
  fields; `compute:paga` with its kernel's lost `categories`; the
  `transcode` fingerprint with the R-object reader's names and records (R
  objects converted and kept in a browser are converted again once); the
  `store` and `computed` fingerprints and the gene indexes' again with the
  store's names (`write/names.js`).

#### The round-trip matrix

- A category's colors (`<column>_colors`) are not in the expectations.
- A method's coverage counts an element a later apply took off as read; the dendrogram's element is held only that way
  by the cases that apply the whole sequence.
- A copy of a prepared input applies the golden only up to the entry that would write a key `prepare()` wrote
  (`total_counts`), since the page cannot show the rest.
- **Outside tools, each marked in the table**: anndataR 1.2.3 reads no `shuffle`-filtered Zarr array (and then drops the
  frame that holds one), no record array but as a list of fields (so a Marker genes record does not survive it), no
  `raw`, no Zarr v3 record array, and a Zarr v2 scalar equal to 0 that anndata wrote with a null fill value as NA;
  Seurat's `RunUMAP` on a graph passes umap-learn an argument it does not take; and scanpy's `tl.umap` reads the method
  of the graph's record, which a record an R user keeps does not name.

#### An R object read whole

- A `character(1)` in R is a scalar: a list of one gene reads as text, not as a list of one.
- Record arrays and frames are written as float64 where scanpy wrote float32.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The file | `app/history/model.js` (`ComputedCarried`, `validateCarried`), `app/session/history-file.js` (`computedOf`), `share-scope.js` (`carriedComputed`), `session-serializer.js` (`computedSource`, `keepCarried`) | `computed-travel-contract`, browser `computed-session.spec`, `history-share-results.spec` |
| The copy | `app/history/exports/anndata-copy.js` (`planAnnDataCopy`, `computedRows`, `planAnalyses`), `app/history/anndata-copy-save.js`, `app/analysis/shared/analysis-records.js`, `rank-genes-groups.js`, `app/analysis/enrichment/enrichment-record.js`, `data/anndata/write/copy-target.js`, `write/changes.js`, `write/records.js`, `write/element-writer.js`, `data/anndata-cellucid-metadata.js` | `computed-copy-contract`, `anndata-copy-contract`, `history-anndata-copy`, `history-anndata-copy-save`, browser `history-anndata-copy.spec` |
| Starting views | `app/session/published-default.js` | `session-starting-view-contract`; cellucid-datasets `tests/session-presets-contract.test.mjs` |
| The two name tables | `data/anndata/transcode/sce.js` (`SCATER_REDUCED_DIMS`), `app/analysis/shared/scanpy-names.js` (`SCANPY_METHODS`, `SCANPY_CORRECTIONS`); `scripts/generate-protocol-documents.mjs`, `scripts/shared-files.mjs`; cellucid-r `R/dataset-from.R` (`.reduction_obsm_keys`), `R/session-computed.R` (`.computed_reduction_name`, `.computed_held`); cellucid-python `_rank_genes_groups.py` (`scanpy_names`) | `shared-files-contract` (each generated home its module's text), `analysis-scanpy-rank-genes-parity` (every row against scanpy), `rds-corpus-conformance`; cellucid-r `test-dataset-from.R`, `test-cross-writer.R` |
| Gene-set columns | `app/history/exports/anndata-copy.js` (`geneSetFrame`), `data/anndata/write/changes.js`, `copy.js` (`copyFrame`); cellucid-python `_apply.py`, `_computed.py` (`write_column`); cellucid-r `R/session-apply.R` | `anndata-copy-contract`, `history-golden-fixture` (the branch "Raw genes"), both packages' session tests |
| The golden histories (branches "Computed" and "Prepare", the MuData golden, the analysis codec's cases, the folded row), made by the real kernels | `scripts/generate-history-golden.mjs`, `scripts/history-golden-dataset.mjs` | `history-golden-fixture`, `compute-methods-contract`; both packages read it |
| Python | cellucid-python `src/cellucid/session.py`, `anndata_session/_computed.py`, `_apply.py`, `_mudata.py`, `_analyses.py`, `_rank_genes_groups.py`, `_enrichment.py`, `_analysis_codec.py` | cellucid-python `tests/test_session_computed.py`, `tests/test_sessions.py` |
| R | cellucid-r `R/session-file.R`, `R/session-computed.R`, `R/session-apply.R`, `R/session-analyses.R`, `R/analysis-codec.R`, `R/rank-genes-groups.R`, `R/enrichment-record.R` | cellucid-r `tests/testthat/test-sessions.R`, `tests/testthat/test-session-golden-apply.R`, `tests/testthat/test-session-computed.R` |
| Every structure through a session and a saved AnnData | | the `session` and `anndata` walks of browser `compute-first-class*.spec` (anndata reading the copy, cellucid-python applying the saved session) |
| The record's followers, the history's renames | `app/history/exports/anndata-copy.js` (`followLabelings`, `computedRows`), `app/history/exports/names-after.js` (`categoryLists`); Python `anndata_session/_computed.py` (`follow_labelings`, `computed_rows`), `_groupings.py` (`category_lists`); R `R/session-computed.R` (`.computed_follow`, `.computed_plan_rows`), `R/groupings.R` (`.category_lists`) | `history-anndata-copy` ("the golden chains"), Python `test_the_golden_chains_give_the_shared_rows_and_records`, R "the golden chains give the shared rows and records"; the golden's `apply.chains` |
| Which elements are tables | `app/history/model.js` (`AppliedComputed`), `app/history/exports/anndata-copy.js` (`computedRows`), `data/anndata/cellucid-records.js`, `data/anndata/transcode/r-homes.js` (`recordedTables`); Python `anndata_session/_computed.py`, `prepare_data/_data.py` (`computed_tables`); R `R/session-computed.R` (`.computed_plan_rows`), `R/dataset-from.R` (`.recorded_tables`) | the golden histories (Palantir's fates of the clusters `1` and `2`), `rds-corpus-conformance`; Python `test_prepare_anndata_contract.py`; R `test-session-computed.R` |
| A column renamed in the records | `data/anndata/write/copy.js` (`copyCellucidRecord`), `data/anndata-cellucid-metadata.js` (`writtenObsKeys`); Python `anndata_session/_columns.py` (`rename_column_records`); R `R/session-apply.R` (`.apply_rename_column_records`) | `anndata-copy-contract`, `anndata-cellucid-metadata-contract`; the totalCounts tests in Python and R |
| What a history's names are in an object | `app/history/names-held.js`, `app/history/replay.js` (`mappingOverRenames`, `mappingAfter`), `data/anndata-cellucid-metadata.js` (`appliesRecorded`); Python `anndata_session/_names.py`, `_viewer_names.py`; R `R/session-names.R`, `R/viewer-names.R` | the names golden (`history-golden-names`, one session applied step after step: `history-golden-fixture`, `history-anndata-copy`, Python `test_sessions.py`, R `test-session-golden-apply.R`); `history-replay-other-dataset` |
| The records that follow a rename | `data/anndata/structure-homes.js` (`GROUPINGS`, `movedGroupingKey`), `data/anndata/grouping-names.js` (`categoryNamesAfter`), `app/history/exports/names-after.js` (`columnNamesAfter`), `data/anndata/write/copy.js`; Python `anndata_session/_groupings.py`; R `R/groupings.R` | the golden histories (`followed`, `renamed`), the round-trip cases, `computed-copy-contract` and Python's `test_session_computed.py` (scanpy reads and draws each); Python `test_session_computed.py`; R `test-session-golden-apply.R`, `test-session-computed.R` |
| The round-trip matrix | `scripts/generate-round-trip-cases.mjs`, `generate-round-trip-inputs.py`, `generate-round-trip-inputs.R`; `tests/helpers/anndata-round-trip.mjs`, `anndata-dump.mjs`; cellucid-python `tests/round_trip_dump.py`, `tests/_golden_elements.py`; cellucid-r `tests/testthat/helper-round-trip-dump.R` | `compute-methods-contract` (every input format, method and structure has a case for each writer and reader that apply to it), the five `anndata-round-trip*` files, browser `anndata-copy.spec`; cellucid-python `tests/test_anndata_round_trip.py`; cellucid-r `tests/testthat/test-anndata-round-trip.R` |
| An R object read whole; an R apply's report | `data/anndata/transcode/r-homes.js`, `r-uns.js`, `seurat.js`, `sce.js` (`reducedDimEntry`), `anndata-model.js`; cellucid-r `R/session-apply.R` (`.apply_report`), `R/dataset-from.R` (`.modality_columns`) | the round-trip cases R writes and the web reads; cellucid-r `test-session-golden-apply.R` (a third apply weighs what the second did) |
| Forms and structures | `data/anndata/element-slots.js`, `app/compute/structures.js`; cellucid-python `anndata_session/_computed.py`; cellucid-r `R/session-computed.R` | `element-slots-contract`, `compute-registry-contract`; cellucid-python `test_session_computed.py`; cellucid-r core run |
| The registry's vocabulary | `app/compute/methods/define-method.js`, `keys.js`, `app/actions/definitions/compute.js`, `utils/format-units.js` (`pythonFloatText`) | `compute-methods-contract`, `compute-registry-contract`, `python-float-text-contract` (fixture from `scripts/generate-format-fixtures.py`) |
| Keys and columns made of the data | `data/anndata/write/names.js` (`portableNames`, `portableColumnNames`), `app/compute/methods/define-method.js` (`keysAt`), `app/compute/keys.js` (`decideKeys`) | `element-names-contract`, `compute-registry-contract`, `compute-methods-contract`; browser `compute-first-class-trajectory.spec` (the MuData modality) |
| Kept forms, the mounted view | `data/kept/computed-format.js`, `computed-store.js`; `data/anndata/views/mounted.js`, `view-nodes.js`, `modalities.js`; `data/anndata/reader/mounted.js` | `computed-store-contract`, `mounted-elements-contract` |
| Stored trajectories | `data/anndata/paga-record.js`, `data/anndata/reader/compute-reads.js`, `app/compute/candidates.js`, `app/utils/field-roles.js` | `paga-record-contract` (fixtures from `scripts/generate-paga-records.py`), `compute-reads-contract`, `field-roles` |
| The apply plan, the landings | `app/history/exports/anndata-copy.js`, `app/compute/landing.js` | `computed-copy-contract`, `compute-history-contract` |
| A modality's PAGA, graph and stored results | `app/compute/resolve.js` (`planModality`, `cutToModality`, `storedGraphRecord`, `latentOfStoredGraph`, `storedFileOf`), `app/compute/candidates.js` (`storedResultKeys`), `app/compute/run.js` (`fillUnsArray`, `fillAbstraction`), `data/anndata/element-slots.js` (`ownRef`), `app/compute/methods/define-method.js` (`labelingKeyIn`), `data/anndata/write/copy-target.js`; cellucid-python `follow_labelings`; cellucid-r `.computed_follow` | `compute-validation-paga`, `computed-copy-contract`; the MuData golden's `apply.follows`; browser `compute-first-class-trajectory.spec`, `history-anndata-copy.spec`, `computed-session.spec` |
| Python's and R's apply | cellucid-python `anndata_session/_computed.py`, `_computed.py` (`is_computed_field`), `_fields.py` (`_Copies`, `continuous_type`), `data_mapping.py`, `prepare_data/_store.py` (`ObsmTable`), `prepare_data/_priority.py` (`cell_row_keys`, `with_cell_rows`); cellucid-r `R/session-computed.R`, `R/session-apply.R` (`.copied_values`), `R/priority.R` (`.with_cell_rows`), `R/dataset-from.R`, `R/obsm-fields.R`; web `data/anndata/transcode/sce.js`, `seurat.js` | cellucid-python `test_session_computed.py`, `test_obsm_fields.py`, `test_prepare_anndata_contract.py`; cellucid-r core run; browser `r-objects-and-mtx.spec` |
| Text in pandas' own strings | `data/anndata/elements.js` (`textArrayOf`, `frameIndexNode`, `frameRows`), `dataframe.js` (`readText`) | `nullable-text-contract` (`tests/browser/fixtures/compute-trajectory-nullable-text.h5ad`, from `scripts/generate-trajectory-fixtures.py`) |
| The golden's Trajectory branch, the cell references | `scripts/generate-history-golden.mjs` (`computeTrajectory`), `tests/helpers/compute-inline.mjs`, `tests/fixtures/computed-cell-refs.json` | `history-anndata-copy`, `computed-copy-contract`; cellucid-python `test_session_computed.py`; cellucid-r `test-session-computed.R` |
| The names of a computed table's columns | `app/history/exports/anndata-copy.js` (`planTableColumns`), `data/anndata/write/table-names.js`; cellucid-python `anndata_session/_table_columns.py`; cellucid-r `R/session-tables.R` | `history-anndata-copy`, `anndata-in-place-contract`, `changed-clusters-contract` (`tests/fixtures/computed-column-names.json`); cellucid-python `test_session_computed.py`; cellucid-r `test-session-computed.R` |
| The first-class matrix | `tests/browser/helpers/compute-first-class.mjs` (`FIRST_CLASS_MATRIX`, `TRAJECTORY_RUNS`), `compute-first-class-walks.mjs`; `scripts/generate-trajectory-fixtures.py` | browser `compute-first-class*.spec` (three files) |
| obsm column fields | `data/obsm-column-fields.js`, `data/anndata/reader/obsm-fields.js`, `fields.js`, `data/base-anndata-adapter.js`, `app/compute/computed-data.js`, `app/ui/modules/field-selector.js`, `app/actions/definitions/fields.js`, `app/session/session-context.js`, `app/reads/dataset.js`; cellucid-python `anndata_session/_obsm_fields.py`; cellucid-r `R/obsm-fields.R` | `obsm-column-fields-contract` (cases `tests/fixtures/obsm-column-fields.json`), `data-mapping-panel-contract`, `action-fields-contract`; browser `obsm-column-fields.spec`, `data-mapping.spec`; cellucid-python `test_obsm_fields.py` |
