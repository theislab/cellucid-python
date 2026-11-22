# Compute: the methods

**Audience:** wet lab + computational users (anyone who would otherwise run scanpy first)
**What you’ll learn:**
- What each Compute method calculates, and what it adds to the dataset
- Which options matter, and what the numbers and plots a result answers mean
- Which expression matrix a method reads, and what reading it costs
- Where a result differs from scanpy’s, and why

**Prerequisites:**
- A dataset loaded. It needs no embedding and no latent space: a count matrix
  with its cells and genes is enough (a 10x `.h5`, a MatrixMarket folder, an
  AnnData with nothing in `obsm`), and Prepare computes the rest

---

## What Compute is

The analyses of this panel answer a question with a table or a plot. **Compute
is different: it calculates new data and adds it to the dataset**, as scanpy
does: quality numbers of each cell, a gene selection, principal components, a
neighbor graph, an embedding, a column of clusters. What it adds is data like
any the file stores. You color and filter by a computed column, show a
computed embedding in a view, draw a computed graph’s edges, run Marker genes
on computed clusters, save it in a session and write it into a saved AnnData.

Each method stands for one scanpy function (or, where scanpy has none, one
published rule) and takes that function’s parameters under their scanpy
names, so a result can be said in one line of code. The exact list of options,
defaults, keys and numbers of every method is
{doc}`15_compute_method_reference`, which is generated from the app’s own
method list. {doc}`16_tutorial_counts_to_clusters` walks the methods in order
on a raw 10x file, from counts to named clusters.

| Family | Method | Stands for | Adds |
|---|---|---|---|
| Prepare | {ref}`QC metrics <compute-qc-metrics>` | `sc.pp.calculate_qc_metrics` | Each cell’s and each gene’s quality numbers: `obs['total_counts']`, `obs['n_genes_by_counts']`, `obs['pct_counts_mt']`, …, `var['n_cells_by_counts']`, … |
| Prepare | {ref}`QC flags <compute-qc-flags>` | Single-cell Best Practices’ `is_outlier` | Outlier flags: `obs['outlier']`, `obs['mt_outlier']`, `uns['outlier_thresholds']` |
| Prepare | {ref}`Gene selection <compute-highly-variable-genes>` | `sc.pp.highly_variable_genes` (and scry’s deviance) | `var['highly_variable']` with the flavor’s statistics, `uns['hvg']` |
| Prepare | {ref}`PCA <compute-pca>` | `sc.pp.pca` | A latent space: `obsm['X_pca']`, `varm['PCs']`, `uns['pca']` |
| Neighbors and embeddings | {ref}`Neighbors <compute-neighbors>` | `sc.pp.neighbors` | The neighbor graph: `obsp['distances']`, `obsp['connectivities']`, `uns['neighbors']` |
| Neighbors and embeddings | {ref}`UMAP <compute-umap>` | `sc.tl.umap` | An embedding: `obsm['X_umap']` (`X_umap_3d` in three dimensions) |
| Clustering | {ref}`Leiden clusters <compute-leiden>` | `sc.tl.leiden` | A column of clusters: `obs['leiden']` |

**A method computes what it needs first.** UMAP and Leiden clusters are
computed from a neighbor graph; neighbors from a latent space; PCA from a
gene selection. When the dataset has none of what a method reads, it is
computed first with its defaults, on the same cells, each as a step of its
own in the history: on a raw count matrix, UMAP alone computes a gene
selection, PCA and neighbors before it. QC flags compute QC metrics first in
the same way. Run a step yourself only to choose its options (the flavor of
the gene selection, the number of components, the latent space neighbors
compare cells in).

**The same result everywhere.** A result depends on the data, the options and
the seed, and on nothing else: not on the browser, not on the number of cores,
not on whether the page shares memory with its workers, not on whether the
file stores its matrix by cells or by genes. That is what lets a result be
found again instead of computed again, be replayed on another machine, and be
named in a methods section.

**Each result answers numbers** about itself (how many cells, how many
outliers, how many genes were candidates, how much variance the components
explain, how well the neighbor search did), **draws the plots** its options
are chosen by ({ref}`compute-diagnostics`), and says in a sentence when
something about it should be known before building on it.

(compute-running)=
## Running a method

Compute is the last section of the Analysis panel. It has **one row a family
of methods** (Prepare, Neighbors and embeddings, Clustering) and a last row,
**Computed**, that lists what was computed. One row of the panel is open at a
time, as for the analyses.

```{figure} ../../../_static/screenshots/analysis/compute-prepare-row-pca.svg
:alt: Placeholder for a screenshot of the Prepare row open on PCA on the 10k PBMC sample: the Method select, Normalized to with 10,000 and Median, the Components and Only the selected genes options, the status line and Run.
:width: 480px

The **Prepare** row open on PCA: its method, **Normalized to** (shown because
PCA normalizes the counts at its options), the options that matter most, and
the status line with its (i) above **Run**.
```

An open family row shows, top to bottom:

1. **Method**, when its family has more than one (Prepare offers QC metrics,
   QC flags, Gene selection and PCA; Neighbors and embeddings offers
   Neighbors and UMAP).
2. **Normalized to** (*10,000* or *Median*), when the method at its options
   scales each cell’s counts to a common total: gene selection by seurat or
   cell_ranger, PCA on log-normalised values. It is the session’s
   **Expression values** target ({ref}`compute-reading-the-matrix`), not an
   option of the method, so it is shown once, above the options.
3. **The options that matter most**, then **More options** for the rest.
   Every option has an (i) that says what it does. Nothing is recorded while
   you change options: the form is a draft. An option chosen from the data
   (a matrix, a sample field, a gene selection, an earlier result) is one
   list with **Automatic** first, and Automatic says what it reads now:
   `Automatic: layers['counts']`, `Automatic: sample`. A choice the data
   rules out stays in the list, off, with the reason beside it: on a matrix
   that holds no counts, the gene-selection flavors that model counts say
   `needs counts`. The gene-family chips of QC metrics say how many genes of
   the matrix each family names (`Mitochondrial (13)`).
4. **The status line**: one short line that says what a run would need and
   what it would cost on this computer, before you start it. The time is
   rounded to its largest unit (`about 12 min`); the (i) has it exactly.
   - `11,769 cells · about 4 s`: it runs on these cells, in about this time.
   - `Needs neighbors · about 12 s`: the dataset has no neighbor graph, so
     neighbors are computed first; the time is for both.
   - `Needs PCA · about 9 s`: one step is computed first, named.
   - `Needs 3 steps first · about 25 s`: two steps or more are computed
     first (a UMAP of a raw count matrix: gene selection, PCA, neighbors);
     their names are behind the (i).
   - `Needs PCA or a latent space`: neighbors would compute PCA first
     (with the gene selection it reads), but the dataset stores an `obsm`
     array that could be the latent space under a name Cellucid does not
     recognize (`X_custom`); the (i) names it and says how long PCA would
     take, and choosing it in **Latent space** computes nothing first.
   - `Updates 1 step first · about 15 s`: what it reads (the graph, say)
     was computed from something that has changed since, so it is computed
     again first; the (i) names it.
   - `Reads 1.4 GB · about 40 s`: its passes over the expression matrix
     download this much of a file opened from a link (what this browser
     keeps of it already is not counted).
   - `11,769 cells · computed already`: the result is kept in this browser;
     Run shows it.
   - `Cannot run as set`: Run would be refused (no latent space to read and
     none can be computed, a name the file stores). Run is off until the form
     changes.
   - `May not fit in this browser`: a price is never a refusal; Run stays
     yours to press.
   - `Could not price this run`: something the price reads could not be read
     (a matrix whose first values did not come back); the sentence is behind
     the (i), Run stays, and the next change of the form prices it again.

   The **(i)** at the end of the line opens the detail: a table of the run
   as it stands (each step, what is made first, what is found computed
   already, the time of each, the cells, the most memory it holds, how many
   workers it runs on) and, for a run that reads the expression matrix,
   which matrix it **Reads** and whether that holds counts, the **Values**
   computed from, the total they are **Normalized to**, the **Genes**, the
   **Passes over the matrix**, what is **Held while it runs**, what is **Read
   from the file** and what this browser keeps of it; when Run is off or a
   run may not fit, the whole sentence that says why and what would fit.
5. **Run**. Run records one step in the history when the result arrives (and
   one for each thing computed first). Undo takes it back.

**While it runs** the status line says so instead: `Leiden clusters · 42% ·
~5 s`, and **Cancel** stands beside Run. The line's (i) lists the run's
steps and which one is running. A second run waits its turn and says where
it stands: `Queued, 2nd · UMAP`. One computation runs at a time, on every
core. A run that fails says so on the line (`Neighbors failed`), with the
reason behind the (i).

**You keep working while it runs.** Open another row, color by a field, run
an analysis, undo: nothing waits for a computation. The result arrives as a
step at the point the history is at then. With **Show when done** on (it is
on in the form) the result is shown in the view in focus when it arrives
(the new embedding, the view colored by the new clusters), if you are still
where you were when you pressed Run. If you did something else in the view
meanwhile (colored by another field, filtered, selected cells, moved the
camera, changed what a view shows, moved to another view, undid a step), or
are drawing a lasso or dragging a selection when it arrives, the result is
added, nothing you are looking at changes and your gesture goes on: a
notification says
`UMAP computed` with a **Show** button, and the result's row in the Computed
list shows it the same way (its first button: **Show**, **Color by**, or the
**Use** menu). Opening another row of the panel or changing a setting is
not doing something else. Turn Show when done off before Run to
have the result added with nothing shown changing in any case; you show it
later from the Computed list. Cancel stops a
computation at once and adds nothing; what it had already computed first
(the neighbors) stays.

**The time on the status line is an estimate.** It adds up each part of the
run: the computation on its workers, reading the matrix and the run's inputs,
the run's own steps (planning it, claiming its result, recording its step),
storing the result and showing it in the dataset. The first time a method runs
on a computer, each part is worked out from rates Cellucid ships with: what it
took on one reference machine, on a full set of workers, in the middle of the
largest and a mid-sized sample dataset; on another computer the first estimate
can be off by its speed. From then on it follows what this browser measured on
this computer, on the number of workers the run will take. On a file stored
cell by cell, gene selection's estimate counts every gene until the file's gene
index, built in the background after the file opens, has counted the genes that
hold a value; the line's details say the time is an estimate until then. The
first run that reads the expression matrix from a web host this browser has not
read a whole pass from is priced at the host's round trips, and its details say
the time is an estimate; after that run, and on later visits to the same host,
its time follows what the host took.

**From the keyboard**: a row's header opens it with Enter, Tab reaches the
options, the line's (i), Run and Cancel in that order, and Enter presses the
one in focus. A screen reader hears the line when a run starts, at each
step and each quarter of its way, and when it ends, not at every percent.
The notification's **Show** is reached with Tab and pressed with Enter; a
screen reader hears what it shows (`Show, UMAP computed`).

(compute-reading-the-matrix)=
## Reading the expression matrix

QC metrics, gene selection and PCA read the expression matrix itself, every
gene of every cell they are computed on. The analyses read it gene by gene;
these methods read it whole, in **passes**, and never write a copy of it:
what they add are columns, arrays and records, as scanpy’s functions do when
they are told not to change `X`.

**Which matrix.** Each of them has a **Matrix** option (under More options).
Left to Automatic it reads **the counts**: a layer named as counts
(`layers['counts']`, `raw_counts`, a layer of UMIs), else `raw.X`, else `X`,
whichever first holds whole numbers of 0 or more. A layer of whole numbers
under another name (scVelo's `spliced` and `unspliced`) is not taken for the
counts. When none of these holds counts, Automatic reads the matrix the data
mapping shows, **as stored** (`Automatic: X as stored`), and the method says
so: QC metrics computes its totals and shares of the stored values, gene
selection offers seurat and cell_ranger only (the flavors that model counts
say `needs counts`), and PCA computes from the values as stored. The form
rules a choice out by the very matrix a run would read, so what it offers is
what Run takes. A run asked while the dataset is still opening waits until the
data mapping has read the matrices' first values, so it reads the same matrix
as one asked a moment later; if those values cannot be read, it reads the
matrix the data mapping shows and its notes say why. A matrix read as counts
whose values turn out not to be counts is refused with how many values are not, and nothing is added. Read as
stored, a value that is not a number (NaN, infinity) is left out of its
gene's or its cell's numbers by QC metrics and gene selection, which say how
many (*Values left out*); PCA refuses such a matrix. On a MuData the matrix
is one of the modality the data mapping names, and the run is on the cells
that modality measured.

**Normalized to.** Gene selection by seurat or cell_ranger and PCA on
log-normalised values scale each cell’s counts to a common total before
taking log1p, as `sc.pp.normalize_total` then `sc.pp.log1p` do. The total is
the session’s Expression values target
([Expression values](../b_data_loading/13_data_mapping.md#expression-values)): **10,000**
(scanpy’s usual `target_sum`), or **the median** of the cells’ totals
(Single-cell Best Practices’ choice, `target_sum=None`), taken once when
chosen and kept as that number. **Normalized to** above the method sets the
same target as Session › Data mapping › Expression values; the step records
the number it used, so a result computed to another target says it is out of
date. Each cell’s total is its counts over every gene of the matrix: the
file’s own totals where they are of that matrix, else summed in a pass of
their own first. A QC metrics column computed here is never taken as the
cells’ totals. QC metrics and the flavors that model counts (the deviance,
Pearson residuals, seurat_v3) read the counts themselves and are not
normalized.

**Passes, and what they cost.** A pass reads the whole matrix once, in
blocks, in whichever order the file stores it (by cells or by genes), with
the same result either way. QC metrics takes one pass; gene selection one or
two; PCA, on the selected genes, about thirteen by cells or twenty-three by
genes. Where this browser’s memory room holds the selected genes of one
pass, PCA reads the matrix once and holds it for the run (the (i) says
**Held while it runs**); where it does not, it reads the matrix again on each
pass, with the same result. Where the page does not share memory with its
workers (a notebook's frame), each worker holds only the part of the matrix
its own share of the work reads. What it held is given back when the run ends,
however it ends, and is never stored; so is everything else a computation
holds, the moment its workers are done. Of a file opened from a link, a pass
downloads the parts of the matrix the cells need; a file whose host gives it
a version keeps what was downloaded in this browser, so a second pass, and
the next run, read it from there (**Read from the file**: `310 MB (120 MB
kept already)`; **Kept by this browser**: what the run adds).

(compute-diagnostics)=
## Diagnostics

A Prepare result draws the plot its options are chosen by, in its details in
the Computed list: drawn from the result alone, so nothing is computed to
draw it. **Plot** chooses among a result’s plots when it has several, and a
pick above the plot (**Metric**, **Group**) chooses what is drawn; nothing is
recorded. A new pick stops the reading of the one before it, and closing the
details stops what they still read. The plot is as wide as the panel at
every sidebar width, its axes whole; a plot of every cell (half a million
of them) draws without holding the page, and a result that lands or goes
out of date beside open details leaves their plot as it is.

| Method | Plot | What it shows |
|---|---|---|
| QC metrics | Counts and genes per cell | A histogram of `log1p_total_counts` or `log1p_n_genes_by_counts` (**Metric**): a second peak low down is the empty and broken droplets. |
| QC metrics | Total counts against genes | Each cell, its total counts against its genes, colored by its mitochondrial share when that family was asked: cells with few counts, few genes and a high share are dying. |
| QC flags | Thresholds per sample | A histogram of one metric (**Metric**) in one sample (**Group**, with how many cells it flags), its lower and upper bounds dashed. |
| Gene selection | The flavor’s statistic against the mean | Each gene, selected apart from the rest: seurat’s and cell_ranger’s normalised dispersion (their cut-offs dashed when they select by them), seurat_v3’s variance, Pearson residuals’ residual variance, or the deviance against its rank (the last gene selected dashed). |
| PCA | Variance by component | Each component’s share of the variance, with the cumulative share on its own axis, the **elbow** where it flattens and, for each result computed from the components (a neighbor graph, a UMAP that starts from them), the components it read, named by its method (**neighbors**). |

**Expand** opens the plot large, with its numbers beside it, and saves it as
PNG or SVG, or its numbers as CSV (each cell as every CSV of the app writes
it). It shows the plot's picks as its options and its notes beside its
numbers, and no pane where a plot has none. A result whose values are not in
this browser says **Not made yet** with **Make** instead. An agent reads the
same numbers through `compute_result` (each plot’s table).

```{figure} ../../../_static/screenshots/analysis/compute-qc-metrics-counts-against-genes.svg
:alt: Placeholder for a screenshot of a QC metrics result's details on the 10k PBMC sample, its plot Total counts against genes with each cell colored by its mitochondrial share, Expand below it.
:width: 480px

QC metrics’ **Total counts against genes**, each cell colored by its
mitochondrial share: the cells low on both axes and bright in color are the
dying ones QC flags will mark.
```

(compute-computed-list)=
## The Computed list

The **Computed** row's header counts the results: **Computed (3)**. Open, it
lists them, the computations under way first.

Each result is two short lines: its name, then its method with its state
beside it (the cells it was computed on are the first of its numbers, in its
details). The name is where the result is found in the dataset,
as scanpy would write it: `obs/leiden`, `obsm/X_umap`, `var/highly_variable`,
and for neighbors the graph itself, `obsp/connectivities` (its distances and
its `uns` record are listed in its details and go with it). A result of
several columns is named by its first (`obs/total_counts` for QC metrics);
its details list every element it wrote. The same name is what an agent,
Python and R give to read or remove a result.

| State | Means |
|---|---|
| ready | Its values are here. |
| not made yet | The dataset names it (a session, a history move) but its values are not in this browser. They are computed when first needed, or with **Make**. |
| out of date | Something it was computed from has changed since: the cells shown, a filter, the data mapping, the Expression values target. Its details say what, and at which step. |
| input changed | A result it was computed from is out of date or was computed again. |
| values changed | It was computed again by a newer version of Cellucid and came out different. |

Click a result (or press Enter on it) for its buttons, on one line, and its
details:

- **Show** or **Color by**, by what the result is: an embedding is shown in
  the view in focus, a column colors it. A result with more than one use, or
  one the data mapping takes, has a **Use** menu instead: *Color by* each of
  its columns, *Use as graph* (a neighbor graph becomes the data mapping’s
  graph), *Use as latent space* (a PCA), *Use as highly variable genes* (a
  gene selection of the genes the data mapping reads). Each is the ordinary
  action, and a step you can undo.
- **Run again**: the same method with the same options, on the data as it is
  now. It replaces the result under its name. A result **not made yet** has
  **Make** here instead: it computes the values from the result's own recipe
  and records no step.
- **Remove**: takes the result out of the dataset. When other results were
  computed from it, a dialog lists them and removes them with it. Undo brings
  a removal back; what the file stores is never removed. An analysis set to a
  result you remove keeps the setting and says the field is not in this
  dataset; what it already shows stays.
- **Diagnostics**: the result’s plot ({ref}`compute-diagnostics`).
- **Before relying on it**: what is out of date and why, and anything the
  method itself reports (a neighbor search under its recall, cells left out,
  a metric whose deviation is 0, fewer candidate genes than asked).
- **Numbers**: what the method answers about the whole result (cells,
  outliers, genes selected, variance explained, clusters, recall). A list of
  numbers (PCA’s variance ratio by component) opens as a table of its own
  with a click.
- **Written as**: every element the result wrote, as the dataset holds it
  (`obs['total_counts']`, `var['mean_counts']`, …; a modality’s with its
  modality first, `rna:obs['total_counts']`).
- **Computed from**: every value the result depends on, as a table: its
  options as they were resolved, the matrix and arrays it read, the total it
  normalized to, its cells, its seed.
- **In scanpy**: the line that asks scanpy for the same, and **where it
  differs from scanpy**.

An embedding or a graph a notebook pushed is listed here too, with **Show**
or **Use as graph** and **Remove**; it was computed by no method, so it has
nothing to run again. Its details say what it is (an embedding or a neighbor
graph), its dimensions, who pushed it and where it is written.

(compute-names)=
## Where results are written

**The keys are scanpy’s**, so scanpy, scVelo and CellRank read a saved result
where they expect it. A method writes its keys in one of two forms:

- **One name** (neighbors, UMAP, Leiden clusters, PCA): the result is written
  under its name, scanpy’s `key_added`. Left blank it is the usual one
  (`leiden`, `X_umap`; PCA’s `X_pca` with `varm['PCs']` and `uns['pca']`); a
  name `K` you give is the key, as scanpy writes it (`K_connectivities`,
  `obsm['K']`).
- **A set of fixed keys** (QC metrics, QC flags, gene selection): scanpy writes
  these columns under fixed names (`total_counts`, `n_genes_by_counts`, …,
  `highly_variable`, `means`, …). A name you give is a suffix every key of the
  set takes: `raw` writes `total_counts_raw`, `n_genes_by_counts_raw`, ….

**A key the dataset holds is never replaced.** When any key of a result is
taken, the whole result takes the next number, every key together: on a file
that stores `total_counts`, QC metrics writes `total_counts_2`,
`n_genes_by_counts_2`, `pct_counts_mt_2`, …, so the set stays one. The number
is taken over every key the method can write, not only those asked: a file
that stores `pct_counts_mt` moves QC metrics to `_2` even when the
mitochondrial family is not asked. A name you type that the file stores is
refused with one that is free. Among computed results **When the key exists**
decides ({ref}`compute-shared-options`); a result replaced under its key
leaves whole: no column of an earlier gene selection of another flavor stays
beside the new one.

**Names are compared as a file system compares them.** A computed key never
differs from one the dataset holds only in letter case or Unicode form
(`x_pca` beside `X_pca`), since a Zarr store on a disk that folds case would
hold the two in one folder. A few names are Cellucid’s or anndata’s own and
never taken: `obs['cellucid_original_position']`,
`varm['cellucid_prefix_counts']`, columns starting `cellucid_highlight__` or
`cellucid_gene_set__`, `uns['cellucid']`, and `_index`. A name that is one of
these is refused with the reason.

**A MuData modality’s results are its own.** A method run on a modality (the
one the data mapping names) writes into that modality: its columns are shown
on the cells as `rna:total_counts`, as a column the MuData stores in the
modality is, missing on the cells the modality did not measure, and a saved
MuData holds them in `mod['rna']`. A modality’s keys are numbered against
what that modality holds. A gene-axis result of a run on `raw.X` (a gene
selection of every gene of `raw`) is written on raw’s genes, `raw.var`.

**In a shared session**, a result is either a **result** (QC metrics, QC
flags, a gene selection, an embedding, clusters: what you asked for) or an
**intermediate** (a neighbor graph, a PCA: computed on the way to one). The
Share dialog decides for each kind whether it travels with its values or as
its recipe ({ref}`compute-kept`).

(compute-kept)=
## Where results are kept, and where they go

**In this browser.** What a method computes is written to this browser's
storage, not kept in the page's memory, and read from there like data the
file stores. Come back to the same dataset and its results are still there.
**Session › Stored › Manage** lists a dataset's computed data as one row,
with each result behind *Results*, and removes what you tick. When the
browser needs room, results nothing refers to go first, and among those
the cheaper to make again (a result is weighed by what making it again would
cost, the download of its file's matrix counted); one a step of your history
still names is **not made yet** from then on and is computed again, with the
same values, the first time something reads it. A dataset
whose file gives no version (for example a web address whose host says
neither a date nor a strong `ETag` for it, so a later visit could not tell
the same bytes from others) keeps its results for as long as it is open.

**In the history.** Every computation is a step: undo, redo and branch
across it; a step whose input changed is flagged, with the step that changed
it. A step says what its run did, not only what was asked: a choice left to
Automatic is named as the one the run took (gene selection *by binomial
deviance*, PCA *of values normalized to 10,000 · log1p*), and the total the
values were normalized to is the number every value was scaled to
(*normalized to the median (2,471.5, of 40,000 cells)* when Expression values
is set to the median). The methods text, the pseudocode and the report say
each computation with what to cite for that run: the papers of the flavour
or the values it used, apart by semicolons ({doc}`../m_state_history/index`).
The Computed details' *In scanpy* line is the same run's.

**In a session file.** A saved or shared session carries each result either
with its values or as its recipe (what it was computed from); the Share
dialog's **Results** and **Intermediates** choices decide which
({doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`), and
**What’s inside** names the intermediates by their methods (`2 (neighbors,
PCA), computed again when first needed`). A result shared as its recipe is
computed again where the file is opened, with the same values; a PCA computed
again reads the expression matrix again, so it is priced and asked first.

**In a saved AnnData.** *Save AnnData with this state* writes every computed
result under the keys above, so scanpy reads the file as its own
(`sc.tl.leiden(adata)`'s `obs['leiden']`, `obsm['X_umap']`,
`obsp['connectivities']`, `uns['neighbors']`; `sc.pp.pca`’s `obsm['X_pca']`,
`varm['PCs']`, `uns['pca']`; `var['highly_variable']`), and records what
Cellucid computed in `uns['cellucid']['computed']`
({ref}`history-save-anndata`). PCA’s loadings and record are written only with
its `X_pca`. A gene-axis element (a gene selection, PCA’s loadings) holds a
value for every gene of its axis; a column of the cells holds no value for a
cell it was not computed on. A result that is **not made yet** is left out of
the copy, which says so: **Make** it first.

**In Python and R.** `viewer.compute_qc_metrics()`,
`viewer.compute_qc_flags()`, `viewer.compute_highly_variable_genes()`,
`viewer.compute_pca()`, `viewer.compute_neighbors()`, `viewer.compute_umap()`
and `viewer.compute_leiden()` (R: `cellucid_compute_qc_metrics()`, …) run a
method in the open viewer; `apply_cellucid_session_to_anndata()` and
`cellucid_apply_session()` write a session's computed results onto your
object (in R, a gene selection also becomes the assay’s `VariableFeatures()`
and PCA the reduction `pca` of a Seurat object or the `reducedDim` `PCA` of a
SingleCellExperiment). Nothing is computed in Python or R.

**For agents.** An agent has a tool for each method (`compute_qc_metrics`,
`compute_qc_flags`, `compute_highly_variable_genes`, `compute_pca`,
`compute_neighbors`, `compute_umap`, `compute_leiden`) and for what surrounds
them (`compute_price` before a run, `compute_list`, `compute_result`,
`compute_remove`, `compute_cancel`). It sees the same price you do and reads
a result's numbers and its plots’ tables; a long run asks you first, like any
heavy work. On a dataset set to "Agents see names and summaries only", a
number that is one cell's own value is left out of what agents are sent,
each named in a note: QC metrics' medians, the 1st percentile of neighbors'
recall, QC flags' medians, deviations and thresholds, and a median target of
Expression values. The step an agent's call makes is sent with its label
said without them (*Computed QC metrics: 400 cells*, *normalized to the
median (of 40,000 cells)*).

(compute-no-embedding)=
## A file with no embedding

A file that stores no embedding opens to an **empty view**: one line, **No
embedding yet · Compute one** and an (i), and under it, for a kind of file
that keeps an embedding elsewhere, where it does (a Cell Ranger `.h5`: the
`outs/` folder beside it holds UMAP and t-SNE projections; a Loom file: its
cell attributes). Its cells, fields and genes are all there: color,
filter, highlight and run the analyses as on any view. While no view shows an
embedding, what needs positions is off and says why: keeping a view, figure
export, Select mode, the camera path, camera reset, the dimension keys, the
edges toggle and the spatial subsample.

**Compute one** opens Neighbors and embeddings on UMAP, with Run in focus. On
a raw count matrix its line says what it computes first (`Needs 3 steps
first`: gene selection, PCA and neighbors), and the first embedding computed
becomes the view. Prepare is there to set each step yourself first: QC metrics
and flags to find the cells to hide, the flavor of the gene selection, the
components of PCA. Turning off every embedding in Session › Data mapping
returns a dataset to the empty view, and removing (or undoing) the only
embedding of a file that stores none does too.

```{figure} ../../../_static/screenshots/analysis/compute-empty-view.svg
:alt: Placeholder for a screenshot of the empty view of the 10k PBMC sample just opened: the line No embedding yet with its Compute one button and (i), and the sidebar's Analysis panel closed.
:width: 480px

The 10k PBMC sample just opened: a raw Cell Ranger file, with no embedding.
**Compute one** opens UMAP, which computes what it needs first.
```

(compute-shared-options)=
## Options every method has

- **Cells**: what the method is computed on. *All open cells* (the default),
  *Visible cells* (the cells the view in focus shows, after its filters), a
  highlight page, or some categories of a categorical field. The cells it is
  not computed on get no value: a missing label, a row of NaN in an
  embedding, no edge in a graph, no QC number or flag. Computing Leiden
  clusters on the categories `T cells` of `cell_type` is how one cluster is
  split further; computing a gene selection and PCA on the visible cells, once
  the QC outliers are hidden, leaves them out.
- **Name** (scanpy’s `key_added`): the name the result is written under. Left
  blank, it is the method’s usual name: `neighbors`, `X_umap`, `leiden`,
  `pca`. For a method that writes scanpy’s fixed columns (QC metrics, QC
  flags, gene selection) a name is a suffix every column takes
  (`total_counts_raw`). **A key the file stores is never replaced**: on a
  file that already has `obs['leiden']`, the usual name becomes `leiden_2`
  (every key of a set together: `total_counts_2`, `n_genes_by_counts_2`), and
  a name you type that the file stores is refused with one that is free
  ({ref}`compute-names`).
- **When the key exists**: what happens when an earlier *computed* result has
  the name. *Replace it* (the default): the earlier one leaves with this
  step, and Undo brings it back. *Keep both*: the new one gets the next free
  number.
- **Show when done**: color by the new clusters, show the new embedding or
  draw the new graph in the view in focus once it is computed. Without it the
  result is added and nothing shown changes. If you do something else in the
  view meanwhile, or are drawing a lasso or dragging a selection when it
  arrives, the result is added without being shown; its notification offers
  **Show**, and so does its row in the Computed list.

(compute-qc-metrics)=
## QC metrics

**What it computes.** The numbers poor cells stand out by, as scanpy’s
`calculate_qc_metrics`, in one pass over the counts. For each cell: its total
counts and its number of genes (with their log1p), the share of its counts
its 20 largest genes hold, and the counts and share of its mitochondrial,
ribosomal and hemoglobin genes. For each gene: the cells it is in, its mean
and total counts, and the share of cells without it. Color and filter by
them, or flag the outliers with {ref}`QC flags <compute-qc-flags>`.

**Options that matter.**

- **Gene families** (`qc_vars`; all three by default): whose share of each
  cell’s counts it writes. A family is found by the gene names the data
  mapping shows, human or mouse: mitochondrial genes start `MT-`, ribosomal
  `RPS` or `RPL` and a digit, hemoglobin genes are the `HB` genes of the
  hemoglobin chains. Each chip says how many genes it names; a family with
  none says so in the result (the gene names may be ids: choose the symbols
  in Data mapping › Genes).
- **Top genes** (`percent_top`, 20): for each number N chosen, the share of
  each cell’s counts its N largest genes hold. Best Practices flags outliers
  by the top 20.
- Under More options: the **Matrix** ({ref}`compute-reading-the-matrix`).

**What it writes.** `obs['total_counts']`, `obs['log1p_total_counts']`,
`obs['n_genes_by_counts']`, `obs['log1p_n_genes_by_counts']`,
`obs['pct_counts_in_top_20_genes']`, and for each family `total_counts_mt`,
`log1p_total_counts_mt`, `pct_counts_mt` (`ribo`, `hb`); `var['n_cells_by_counts']`,
`var['mean_counts']`, `var['log1p_mean_counts']`, `var['pct_dropout_by_counts']`,
`var['total_counts']`, `var['log1p_total_counts']`. A file that already
stores any of these keys gets the whole set numbered (`total_counts_2`). The
computed `total_counts` is a column like any other: it is never taken as the
cells’ totals the expression values or a later method divide by, which keep
their own rule.

**Reading its numbers.** *Cells*, *Genes*, the *median total counts* and
*median genes*, *cells with no counts* (whose shares are no number), the genes
each family names, whether it *read counts*, and *values left out* (values of
the matrix that are not numbers, left out of every sum). Its plots are
{ref}`compute-diagnostics`.

**How it differs from scanpy, and why.**

- *The gene families are found by name.* scanpy reads `var` columns you write
  first (`adata.var['mt'] = …`); here the families are Cellucid’s patterns of
  the gene names, so a file of counts needs nothing written first.
- *A number of top genes above the genes is computed* (100%), where scanpy
  raises.
- *Its types do not follow the matrix’s:* `n_genes_by_counts` and
  `n_cells_by_counts` are int32 and `total_counts` float32 on every matrix.
- *A value that is not a number* is left out of every sum and counted, where
  scanpy’s sums become not a number.

**Cite.** McCarthy et al. (2017) for the metrics (scater), and Heumos et al.
(2023) for their use; the full references are in the
{ref}`method reference <compute-reference-qc-metrics>`.

(compute-qc-flags)=
## QC flags

**What it computes.** Which cells are outliers, by the rule of Single-cell
Best Practices’ quality-control chapter: a cell whose `log1p_total_counts`,
`log1p_n_genes_by_counts` or `pct_counts_in_top_20_genes` lies more than 5
median absolute deviations (MADs) from the median, on either side, is an
`outlier`; a cell whose mitochondrial fraction lies more than 3 MADs above
the median (on the logit scale) **and** whose mitochondrial share is above 8%
is an `mt_outlier`. The deviations are unscaled, as the chapter takes them,
so 5 is a wide margin that flags only clear outliers. **A flag removes
nothing**: filter the flagged cells out of the view (Coloring & filtering, the
`outlier` field), or compare them with the rest, and compute what follows on
the visible cells.

**Options that matter.**

- **Deviations** (5) and **Mitochondrial deviations** (3; left blank, no
  `mt_outlier` is written), and **Mitochondrial share above** (8%): the
  cut-off a cell must also pass, since the share differs between cell types.
- **Per sample** (on): the medians and deviations are taken within each
  sample, so a sample sequenced deeper is not flagged as a whole. **Samples**
  is the field: left to Automatic, the one the data names as its sample by
  its name (`sample`, `donor`, `batch`, `library_id`, …), else every cell
  together: with no sample field, Samples says **Automatic: every cell
  together**, and the thresholds are taken over every cell, as with Per sample
  off: the same result, whose recipe and scanpy line say so. Off, every cell is
  held to one set of thresholds.
- Under More options: the **QC metrics** read. Left to Automatic, the newest
  QC metrics computed, else the columns the file stores under scanpy’s
  names, else QC metrics are computed first. A new threshold never reads the
  matrix again.

**What it writes.** `obs['outlier']` and `obs['mt_outlier']` (true or false;
no value for a cell with no total, or outside the cells computed on), and
`uns['outlier_thresholds']`: for each metric and sample, the median, the
deviation, the lower and upper bounds and the cells.

**Reading its numbers.** *Outliers* and *mitochondrial outliers*, how many
were flagged by each metric (*total counts*, *genes*, *top 20 share*), the
*groups*, and *metrics with no deviation*: a metric whose MAD is 0 in a
group (most cells alike) flags nothing there, and the result says so.

**How it differs, and why.** scanpy has no outlier flags; this is Best
Practices’ rule as its chapter stood when it was read (its notebook of
2026-09-29).

- *Per sample by default*, where Best Practices takes one set of thresholds
  over every cell: a deeper sample would otherwise be flagged whole.
- *The medians and deviations are over the values that are numbers*, where
  Best Practices’ code gives no number and flags nothing; and they are
  float64, where its columns are float32, so a cell within float32 rounding of
  a cut can differ.
- *A MAD of 0 flags nothing.*

**Cite.** Germain, Sonrel & Robinson (2020) for the rule, and Heumos et al.
(2023); the full references are in the
{ref}`method reference <compute-reference-qc-flags>`.

```{figure} ../../../_static/screenshots/analysis/compute-qc-flags-thresholds.svg
:alt: Placeholder for a screenshot of a QC flags result's details on the 10k PBMC sample: the plot Thresholds per sample, a histogram of log1p_total_counts with its lower and upper bounds dashed, and the Metric and Group picks above it.
:width: 480px

QC flags’ **Thresholds per sample**: one metric’s histogram in one sample,
with the bounds a cell is flagged outside dashed.
```

(compute-highly-variable-genes)=
## Gene selection

**What it computes.** The genes that vary most across the cells: the genes
PCA, and everything after it, is computed from. Most genes add only noise to
the distances between cells; a selection of a few thousand keeps the
structure and makes PCA fast.

**Options that matter.**

- **Flavor**: how a gene’s variation is measured. Automatic is the
  **binomial deviance** of the counts when the matrix it reads holds counts
  (Townes et al., the method Single-cell Best Practices advises; scry’s
  `devianceFeatureSelection`), and **seurat** when that matrix holds no
  counts or when no number of genes is given. Once priced, the list says
  which (`Automatic: Binomial deviance`), the options shown are that
  flavor’s, and the step’s scanpy line is that flavor’s. **Pearson residuals** (Lause et
  al.) and **seurat_v3** also model the counts; **seurat** and **cell_ranger**
  read the counts normalised to the Expression values target and log1p, as
  scanpy’s do.
- **Genes** (`n_top_genes`, 4,000): exactly this many genes are selected, the
  most variable first. Left blank, seurat and cell_ranger select by their
  cut-offs of mean and dispersion (**Least mean**, **Most mean**, **Least
  dispersion**, **Most dispersion**) instead, as scanpy does.
- Under More options: **Least cells of a gene** (20): a gene in fewer cells
  is not selected, as Best Practices filters genes before it selects (its
  statistics are still written); **Batches** (`batch_key`): a field whose
  batches are each measured apart and then combined, so genes that differ
  between batches are not taken for variable ones; and each flavor’s own
  (**Bins of the mean** for seurat, whose bins are of equal width;
  **Loess span** for seurat_v3; **Overdispersion** and **Clip residuals at**
  for Pearson residuals; cell_ranger bins by percentiles and reads none),
  and the **Matrix**.

**What it writes.** `var['highly_variable']` (true for the genes selected) and
the flavor’s statistics under scanpy’s names: `means`, `dispersions` and
`dispersions_norm` (seurat, cell_ranger); `variances`, `variances_norm` and
`highly_variable_rank` (seurat_v3); `residual_variances` (Pearson residuals);
`binomial_deviance` (the deviance); with batches,
`highly_variable_nbatches` and `highly_variable_intersection`; and
`uns['hvg']` with the flavor. It becomes the data mapping’s highly variable
genes when the mapping names none of the genes it reads (or with **Use as
highly variable genes**), so Marker genes and the analyses kept to the
highly variable genes read it. A new selection under the same key replaces
the earlier one whole, whatever its flavor.

**Reading its numbers.** *Genes*, *Candidates* (genes in enough cells, with
the flavor’s statistic), *Selected*, *Asked*, and *tied at the cut and left
out*: when genes tie with the last one selected, the genes first in the file
are taken, so the selection holds exactly the number asked. *Batches* and
*Batches left out*: a variance needs two cells, so a batch of a single cell
is left out (with no batch field, every cell is one batch). When no batch
holds two cells, no gene has a statistic and none is selected, and a
sentence says so. *Values left out*: values of a matrix read as stored that
are not a number. Its plot is the flavor’s statistic
against each gene’s mean ({ref}`compute-diagnostics`).

**How it differs from scanpy, and why.**

- *The deviance by default*, which scanpy does not have: Best Practices finds
  it selects genes better on counts, and it needs no normalisation.
- *Exactly the number asked*, in every batch too, where scanpy takes every
  gene tied with the last.
- *Genes in fewer than 20 cells are not selected*, as Best Practices filters
  them first; scanpy selects among every gene.
- *seurat reads the normalised counts directly*, not `expm1` of float32 log
  values; *cell_ranger merges percentile bins* that share an edge, where
  scanpy fails; *seurat_v3’s loess is fitted at every gene*, not interpolated
  on a k-d tree, which can move genes at the cut; *Pearson residuals clip each
  batch at the square root of its own cells*.
- *A batch of a single cell is left out*, where scanpy’s variance of it is no
  number; with no batch of two cells, nothing is selected.
- *A value that is not a number is left out and counted*, where scanpy’s
  statistics of its gene become no number.

**Cite.** A run cites the paper of the flavour it ran: Townes et al. (2019)
for the deviance, Lause, Berens & Kobak (2021) for Pearson residuals, Stuart
et al. (2019) with Cleveland (1979)'s loess for seurat_v3, Satija et al.
(2015) for seurat and Zheng et al. (2017) for cell_ranger; the full
references are in the {ref}`method reference <compute-reference-highly-variable-genes>`.

```{figure} ../../../_static/screenshots/analysis/compute-gene-selection-deviance.svg
:alt: Placeholder for a screenshot of a gene selection result's details on the 10k PBMC sample: the plot Deviance of each gene, every gene's binomial deviance against its rank, the 4,000 selected genes apart from the rest and the cut dashed.
:width: 480px

The deviance of each gene against its rank, the selected genes apart and the
last one selected dashed.
```

(compute-pca)=
## PCA

**What it computes.** The principal components of the selected genes: the
latent space neighbors, UMAP and clustering are computed from when the
dataset has none. Each cell gets its coordinates on 50 components, and each
gene its loading on each.

**Options that matter.**

- **Components** (`n_comps`, 50): how many. They are capped at one fewer than
  the cells and than the genes, where scanpy would refuse; the result says how
  many it holds.
- **Only the selected genes** (on) and **Gene selection** (`mask_var`): the
  genes the components are computed from. Left to Automatic, the gene
  selection computed last on this matrix’s genes, else the highly variable
  genes the data mapping names; with neither, a gene selection is computed
  first with its defaults. Off, every gene is used, which is slower and lets
  genes that only add noise in.
- Under More options: **Values**: Automatic is the counts normalised to the
  Expression values target and log1p (*Log-normalised*), as the values shown
  are, or the values as stored on a matrix that holds no counts; *Pearson
  residuals* model the counts instead. **Centre each gene** (on), **Scale each
  gene** (off, as Best Practices advises: scaling lifts genes that only vary by
  noise), the **Matrix** and the **Seed**.

**What it writes.** `obsm['X_pca']` (the cells’ coordinates), `varm['PCs']`
(the genes’ loadings, 0 for a gene outside the selection) and `uns['pca']`
(the variance and variance ratio of each component, and its parameters),
scanpy’s keys; with a name `K`, all three are `K`. It becomes the data
mapping’s latent space when the mapping names none (or with **Use as latent
space**), and it is a matrix of components the views can show at any two or
three of its columns (Session › Data mapping › Embeddings).

**Reading its numbers.** *Components*, *components that vary* (fewer when the
cells hold less structure than asked for), *variance explained* by all of
them and by *the first*, the **elbow** (the component after which the
variance flattens) and the *variance ratio by component*, a list that opens
as a table. Its plot is the variance by component, with the elbow and the
components neighbors read ({ref}`compute-diagnostics`): neighbors read all
of them unless told how many (**Columns used**).

**What a run reads.** PCA passes over the selected genes thirteen times when
the file stores its matrix by cells, twenty-three times by genes. Where this
browser’s memory room holds one pass of the selected genes, PCA reads the
matrix once and holds it for the run (its price says how much); otherwise it
reads it again on each pass, with the same result
({ref}`compute-reading-the-matrix`).

**How it differs from scanpy, and why.**

- *Randomized block Krylov iteration, not ARPACK.* ARPACK is compiled Fortran
  that does not run in a browser. The block Krylov method reaches the same
  components in a fixed number of passes over the matrix, which matters when
  each pass reads a file: against scanpy’s ARPACK the subspace overlaps above
  0.9999 and each cell keeps over 99.5% of its 15 nearest neighbours.
- *Not scaled by default*, where scanpy’s tutorials scale first: Best
  Practices advises against it. Scaling, when asked, never clips (scanpy’s
  `max_value` is not offered).
- *Each component’s sign makes its largest loading positive*, as
  scikit-learn does since 1.5.
- *Centred without a copy of the matrix*: the mean is taken out inside the
  products, so the matrix stays sparse.
- *Pearson residuals* are of each cell’s total over every gene, not over the
  selected genes, and are never stored as a dense matrix.

**Cite.** Halko, Martinsson & Tropp (2011) and Musco & Musco (2015) for the
method; Lause, Berens & Kobak (2021) too for a run of Pearson residuals. The
full references are in the {ref}`method reference <compute-reference-pca>`.

```{figure} ../../../_static/screenshots/analysis/compute-pca-variance.svg
:alt: Placeholder for a screenshot of a PCA result's details on the 10k PBMC sample: the plot Variance by component, a bar for each of the 50 components with the cumulative share as a line, the elbow and the components neighbors read marked.
:width: 480px

PCA’s **Variance by component**: the elbow where the variance flattens, and
the components a neighbor graph computed from it reads.
```

(compute-neighbors)=
## Neighbors

**What it computes.** For every cell, its nearest cells in a latent space, and
from them the weighted neighbor graph (UMAP’s fuzzy simplicial set, the graph
scanpy computes) that UMAP, clustering and the later methods read.

**Options that matter.**

- **Latent space** (`use_rep`): the `obsm` array cells are compared in. Left
  to Automatic it is the latent space the data mapping names, else the best
  one by its name: a batch-integrated latent (`X_scVI`, `X_scANVI`,
  `X_pca_harmony`, `X_scanorama`, …) before `X_pca`, `X_pca` before `X_lsi`.
  An array named as an embedding (`X_umap`, `X_tsne`), or of three columns or
  fewer, is never taken. With none, PCA is computed first; an array of no
  name Cellucid recognizes (`X_custom`) is never guessed, but the status line
  says there is one (`Needs PCA or a latent space`) and its (i) names it, so
  you can choose it here instead. `compute_price` answers the same as
  `passed_over`.
- **Neighbors** (`n_neighbors`, 15): how many neighbors a cell has, the cell
  itself counted, as in scanpy. Fewer keep small groups apart; more give a
  smoother graph and broader clusters.
- Under More options: **Columns used** (`n_pcs`, the first columns of the
  latent space only; PCA’s elbow is a guide) and the **Seed**.

**What it writes.** `obsp['distances']` (each cell’s neighbors with their
distances), `obsp['connectivities']` (the weighted, symmetric graph) and
`uns['neighbors']` (scanpy’s record of how the graph was made), under
scanpy’s own keys and in scanpy’s own form, so scanpy’s functions read them
as they read their own (`sc.tl.umap` and `sc.tl.diffmap` were run on the
record with scanpy 1.11.5). With a name `K` the
keys are `K_distances`, `K_connectivities` and `uns['K']`, as scanpy writes
them.

**Reading its numbers.** *Recall* says how many of each cell’s true nearest
neighbors the search found, measured on 2,000 cells searched exactly: the
mean, and the value for the hardest hundredth of the cells. The search aims
for a mean of 95% and 80% for the hardest hundredth; a result under that says
so. *Cells left out* counts cells whose latent row holds a value that is not
a number: they have no neighbors.

**How it differs from scanpy, and why.**

- *Its own search.* scanpy searches with pynndescent, compiled code that does
  not run in a browser and whose result depends on the threads it runs on.
  Cellucid’s search follows the same method (a forest of random-projection
  trees, then rounds of neighbor exchange), written so that the result is one
  result on any number of cores and in every browser. Under 5,600 cells it
  compares every pair, which is exact and cheaper there.
- *Wider lists.* The search keeps more candidates a cell than it returns,
  because recall follows the width of the lists, more so in latent spaces of
  many dimensions.
- *Exactly symmetric weights*, and a cell with fewer neighbors than asked for
  is weighed by the ones it has.
- *Euclidean distance and UMAP weights only*: the one combination every later
  method here reads.

**Cite.** McInnes, Healy & Melville (2018) for the graph’s weights, and Dong,
Charikar & Li (2011) for the search where it is not exact (more cells than
the exact search is run on); the full references are in the
{ref}`method reference <compute-reference-neighbors>`.

(compute-umap)=
## UMAP

**What it computes.** A layout of the cells in two or three dimensions in
which cells joined in the neighbor graph lie near each other. Read which
cells are together; distances between far groups, and the sizes of groups,
mean little.

**Options that matter.**

- **Dimensions** (`n_components`, 2 or 3). Each is a result of its own:
  `X_umap` and `X_umap_3d`. A view shows either.
- **Minimum distance** (`min_dist`, 0.5): how tightly neighbors are packed.
  Smaller values draw dense, separate clumps; larger values keep the broad
  shape.
- Under More options: the **Neighbor graph** it is computed from, **Spread**,
  **Epochs** (`maxiter`, 300), **Learning rate** (`alpha`, 1),
  **Repulsion** (`gamma`), **Negative samples** and the **Seed**.

**What it writes.** `obsm['X_umap']` (or `obsm['X_umap_3d']`) and
`uns['umap']` with the curve parameters scanpy records. The embedding is
enabled in the data mapping at once, so every view can show it; *Show when
done* shows it in the view in focus. A dataset that had no embedding to show
shows this one ({ref}`compute-no-embedding`).

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a spectral layout.* The start is the
  principal components of the latent space the graph was made from. A
  spectral start needs an eigendecomposition of the whole graph, which is the
  slowest part of a UMAP at millions of cells and differs between libraries;
  the principal components are read once and give the same start everywhere.
- *Every epoch moves all cells from the positions the epoch before left.*
  umap-learn moves cells in place in whatever order its threads reach them,
  so its result changes with the thread count. Here an epoch is a function of
  the epoch before, on any number of cores.
- *300 epochs at every size.* umap-learn runs 500 for small datasets and 200
  for large ones. On the reference datasets the layout keeps each cell's
  neighbors as well as umap-learn’s does, within 0.005 of its
  trustworthiness (the measurements are in the developer docs’ Compute
  decision record).
- *Three dimensions are `X_umap_3d`.* scanpy writes any UMAP as `X_umap`, so
  a 3D run replaces the 2D one. Here both stand side by side, under the names
  the data mapping already reads.
- A cell whose latent row holds a value that is not a number gets no
  position.

**Cite.** McInnes, Healy & Melville (2018); the full reference is in the
{ref}`method reference <compute-reference-umap>`.

(compute-leiden)=
## Leiden clusters

**What it computes.** Clusters of cells that are densely joined in the
neighbor graph: the usual step before naming cell types. It writes one
categorical column, with the clusters numbered `0`, `1`, … from the largest.

**Options that matter.**

- **Resolution** (1): how fine the clusters are. Higher values give more,
  smaller clusters. **Each resolution is a column of its own**: 1 writes
  `leiden`, 0.5 writes `leiden_r0.5`, so several can be compared side by
  side, colored by, and tested for markers.
- **Cells**: computing on some categories of a field clusters those cells
  alone, on the part of the graph that joins them.
- Under More options: the **Neighbor graph**, **Iterations** (2) and the
  **Seed**.

**What it writes.** `obs['leiden']` (or `leiden_r<resolution>`), a categorical
column, and `uns['leiden']` with scanpy’s record of the parameters.

**Reading its numbers.** *Clusters*, the *largest* and the *smallest* cluster
in cells, and the *modularity*: how much denser the clusters are inside than
chance would make them, the quantity the algorithm maximizes. Modularities
compare runs at one resolution, not across resolutions. *Cells in no cluster*
counts cells that have no edge to another of the cells clustered.

**How it differs from scanpy, and why.**

- *Its own implementation.* scanpy calls leidenalg or igraph, which are
  compiled libraries under the GPL. Cellucid implements the published
  algorithm (Traag, Waltman & van Eck) so that it runs in the browser and
  gives one result on every machine. Cells are not grouped label for label
  as either library groups them. The modularity reached was higher than
  igraph's and leidenalg's at the same two iterations at resolutions 0.5
  and 1 on a dataset of half a million cells, and at resolution 2 within
  the spread between its own seeds of igraph's (the numbers are in the
  developer docs’ Compute decision record).
- *Two iterations by default*, as scanpy recommends with its igraph flavor;
  scanpy’s older default runs until an iteration changes nothing.
- *A cell with no edge is in no cluster.* scanpy makes such a cell a cluster
  of one. Here its label is missing, so a thousand cells without neighbors
  do not become a thousand clusters.
- *A resolution other than 1 has its own column name*, where scanpy writes
  every run as `leiden`.

**Cite.** Traag, Waltman & van Eck (2019); the full reference is in the
{ref}`method reference <compute-reference-leiden>`.

---

## Related pages

- From a raw 10x file to named clusters, step by step: {doc}`16_tutorial_counts_to_clusters`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- Marker genes of computed clusters: {doc}`08_analysis_mode_genes_panel`
- The Expression values target and which stored arrays are the embeddings,
  the neighbor graph and the latent space: {doc}`../b_data_loading/13_data_mapping`
- Sessions and what they keep of a computed result: {doc}`../l_sessions_sharing/index`
