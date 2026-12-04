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
- For a trajectory, a starting point you can name: a category of a field (a
  progenitor type) or a cell you can click

---

## What Compute is

The analyses of this panel answer a question with a table or a plot. **Compute
is different: it calculates new data and adds it to the dataset**, as scanpy
does: quality numbers of each cell, a gene selection, principal components, a
neighbor graph, an embedding (UMAP, t-SNE, ForceAtlas2), the density of cells
in an embedding, a column of clusters, a pseudotime with the fates
of each cell, a graph of the clusters, the genes that change along a process.
What it adds is data like
any the file stores. You color and filter by a computed column, show a
computed embedding in a view, draw a computed graph’s edges, run Marker genes
on computed clusters, save it in a session and write it into a saved AnnData.

Each method stands for one scanpy function (or, where scanpy has none,
Palantir's or one published rule) and takes that function’s parameters under
their scanpy or Palantir names, so a result can be said in a line or two of
code. The exact list of options,
defaults, keys and numbers of every method is
{doc}`15_compute_method_reference`, which is generated from the app’s own
method list. {doc}`16_tutorial_counts_to_clusters` walks the methods in order
on a raw 10x file, from counts to named clusters, and
{doc}`17_tutorial_trajectory_pancreas` walks the trajectory methods on the
Pancreas sample, from a root to the genes that switch on along each lineage.

| Family | Method | Stands for | Adds |
|---|---|---|---|
| Prepare | {ref}`QC metrics <compute-qc-metrics>` | `sc.pp.calculate_qc_metrics` | Each cell’s and each gene’s quality numbers: `obs['total_counts']`, `obs['n_genes_by_counts']`, `obs['pct_counts_mt']`, …, `var['n_cells_by_counts']`, … |
| Prepare | {ref}`QC flags <compute-qc-flags>` | Single-cell Best Practices’ `is_outlier` | Outlier flags: `obs['outlier']`, `obs['mt_outlier']`, `uns['outlier_thresholds']` |
| Prepare | {ref}`Gene selection <compute-highly-variable-genes>` | `sc.pp.highly_variable_genes` (and scry’s deviance) | `var['highly_variable']` with the flavor’s statistics, `uns['hvg']` |
| Prepare | {ref}`PCA <compute-pca>` | `sc.pp.pca` | A latent space: `obsm['X_pca']`, `varm['PCs']`, `uns['pca']` |
| Neighbors and embeddings | {ref}`Neighbors <compute-neighbors>` | `sc.pp.neighbors` | The neighbor graph: `obsp['distances']`, `obsp['connectivities']`, `uns['neighbors']` |
| Neighbors and embeddings | {ref}`UMAP <compute-umap>` | `sc.tl.umap` | An embedding: `obsm['X_umap']` (`X_umap_3d` in three dimensions) |
| Neighbors and embeddings | {ref}`t-SNE <compute-tsne>` | `sc.tl.tsne` | An embedding in two dimensions: `obsm['X_tsne']`, `uns['tsne']`, from neighbors of its own (`tsne_neighbors`) |
| Neighbors and embeddings | {ref}`ForceAtlas2 <compute-draw-graph>` | `sc.tl.draw_graph` (`layout='fa'`) | An embedding: `obsm['X_draw_graph_fa']` (`X_draw_graph_fa_3d` in three dimensions), `uns['draw_graph']` |
| Neighbors and embeddings | {ref}`Density <compute-embedding-density>` | `sc.tl.embedding_density` | Each cell's density in an embedding: `obs['<basis>_density']` (by groups `<basis>_density_<groups>`), `uns['<basis>_density_params']` |
| Neighbors and embeddings | {ref}`Diffusion map <compute-diffmap>` | `sc.tl.diffmap` | Diffusion components: `obsm['X_diffmap']`, `uns['diffmap_evals']` |
| Neighbors and embeddings | {ref}`Palantir map <compute-palantir-diffmap>` | Palantir’s `utils.run_diffusion_maps` and `utils.determine_multiscale_space` | Palantir’s diffusion maps: `obsm['DM_EigenVectors']`, `obsm['DM_EigenVectors_multiscaled']`, `uns['DM_EigenValues']` |
| Clustering | {ref}`Leiden <compute-leiden>` | `sc.tl.leiden` | A column of clusters: `obs['leiden']` |
| Trajectory | {ref}`DPT <compute-dpt>` | `sc.tl.dpt` | A diffusion pseudotime from a root: `obs['dpt_pseudotime']`, `uns['iroot']` |
| Trajectory | {ref}`PAGA <compute-paga>` | `sc.tl.paga` | A graph of the groups of a labeling: `uns['paga']`, `uns['<groups>_sizes']` |
| Trajectory | {ref}`Palantir <compute-palantir>` | Palantir’s `core.run_palantir` | A pseudotime with each cell’s fates: `obs['palantir_pseudotime']`, `obs['palantir_entropy']`, `obsm['palantir_fate_probabilities']`, `uns['palantir_waypoints']` |
| Trajectory | {ref}`Gene trends <compute-gene-trends>` | Palantir’s `presults.compute_gene_trends` | Each gene’s trend along a pseudotime: `varm['gene_trends_<lineage>']`, `var['gene_trend_strength_<lineage>']`, `var['gene_trend_peak_<lineage>']` |

**A method computes what it needs first.** UMAP, ForceAtlas2, Leiden
clusters and a diffusion map are computed from a neighbor graph, and t-SNE
from neighbors of its own; neighbors from a latent
space; PCA from a gene selection. When the dataset has none of what a method
reads, it is computed first with its defaults, on the same cells, each as a
step of its own in the history: on a raw count matrix, UMAP alone computes a
gene selection, PCA and neighbors before it. QC flags compute QC metrics
first in the same way; t-SNE its own neighbors (`tsne_neighbors`, three
times its perplexity), kept and read again while only its layout's options
change; DPT a diffusion map, Palantir its diffusion maps, PAGA
Leiden clusters when the dataset has no categorical field, gene trends a gene
selection. Run a step yourself only to choose its options (the flavor of the
gene selection, the number of components, the latent space neighbors compare
cells in). Two things are never computed first, because only you can say
them: a pseudotime's **root** ({ref}`compute-root`) and, for gene trends, a
pseudotime where the dataset has none (the row says `Needs a root` or
`Needs a pseudotime`).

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
of methods** (Prepare, Neighbors and embeddings, Clustering, Trajectory) and a
last row, **Computed**, that lists what was computed. One row of the panel is open at a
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
   Neighbors, UMAP, t-SNE, ForceAtlas2, Density, Diffusion map and Palantir
   map; Trajectory offers DPT,
   PAGA, Palantir and Gene trends).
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
   the matrix each family names (`Mitochondrial (13)`). A pseudotime's
   **Root** is a control of its own ({ref}`compute-root`), and so are
   Palantir's **Terminal states** ({ref}`compute-terminal-states`).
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
   - `Needs a root`: the method starts from a root and none is chosen yet
     (DPT, Palantir). No price is asked until one is, and Run is off with
     the same words ({ref}`compute-root`).
   - `Needs a pseudotime`: gene trends follow a pseudotime and the dataset
     has none, computed or stored. One is never computed first, since it
     needs a root: compute DPT or Palantir first, or name a numeric field in
     **Pseudotime**.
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

**While it runs** the status line says so instead: `Leiden · 42% · ~5 s`,
and **Cancel** stands beside Run. The line's (i) lists the run's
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

A Prepare or Trajectory result, and a diffusion map, draws the plot its
options are chosen by or its result is read on, in its details in the
Computed list: drawn from the result alone, so nothing is computed to draw
it. **Plot** chooses among a result’s plots when it has several, and a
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
| t-SNE | KL divergence by iteration | The divergence every 50 iterations, the exaggerated ones first: whether the last iterations still lowered it. |
| ForceAtlas2 | Movement by iteration | The mean step of every tenth iteration and the last, relative to the layout's size, on a log scale where the values span more than a power of ten (as a layout's movement does): a layout still moving in its last iterations takes more. |
| Density | Density by group | Grouped only: each group's density, on its own 0-to-1 scale, as a box, the groups by their median: which groups gather tightly and which spread. Cells with no density are counted in the table. |
| Diffusion map | Eigenvalues by component | One bar a component (`DC0`, `DC1`, …), the **largest gap** marked on the last component before it: the components worth keeping for DPT. Where the graph falls into several connected parts, a note names their stationary components. |
| DPT | Pseudotime by group | The pseudotime of each category of the root’s field as a box, the root’s category first and outlined, the others by their median: a process read in order. Cells the root does not reach have no value. |
| PAGA | Connectivity of the groups | The connectivities as a groups × groups heat map, the spanning tree’s edges marked with a dot, the groups in the order a walk of the tree from the largest group meets them; its table lists every pair joined, strongest first. |
| Palantir | Pseudotime by group | As DPT’s; **Values** draws the pseudotime or the entropy, and the table gives the mean of the other. |
| Palantir | Fates by group | For each category of the root’s field, the mean probability of each fate over its cells, the categories in the order of their mean pseudotime: each terminal type should be led by its own fate. |
| Gene trends | Gene trends | For the lineage chosen in **Lineage**, every gene’s trend over the pseudotime, each scaled to its own range, the strongest first (**Order**: by where each peaks, the order genes switch on in). The heat map opens on the first genes, each named; scroll it (the wheel, the arrow and page keys) and zoom it (Ctrl with the wheel, plus and minus, a drag over genes): zoomed out, a row of it is the mean of a run of genes. The line above it says which genes it shows. Its table is every gene followed, by strength. |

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

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-diagnostics.svg
:alt: Placeholder for five screenshots of trajectory diagnostics on the Pancreas sample, each expanded: a diffusion map's Eigenvalues by component, DPT's Pseudotime by group, Palantir's Fates by group, PAGA's Connectivity of the groups, and Gene trends' Gene trends on the Beta lineage.
:width: 480px

The trajectory's diagnostics: eigenvalues, pseudotime by group, fates by
group, PAGA's connectivity, and gene trends.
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
  the view in focus, a column colors it. A diffusion map's **Show** turns its
  components on as an embedding (from `X_diffmap[1]` on, since column 0 is
  the stationary one: two of them, three in a 3D view) and shows it in the
  view in focus; a PAGA's **Show** draws the graph on the plot
  ({doc}`../c_core_interactions/09_paga_graph_overlay`). A Show that takes
  more than one step (the components enabled, then shown; the graph set to
  this result, then turned on) is one group in the History panel, named by
  the show (*Show X_diffmap*); Undo takes its steps back one at a time. A result with more than one use, or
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
  outliers, genes selected, variance explained, clusters, recall, the root
  cell and the cells it reached). A list of numbers (PCA’s variance ratio by
  component) opens as a table of its own with a click.
- **Written as**: every element the result wrote, as the dataset holds it
  (`obs['total_counts']`, `var['mean_counts']`, …; a modality’s with its
  modality first, `rna:obs['total_counts']`).
- **Computed from**: every value the result depends on, as a table: its
  options as they were resolved, the matrix and arrays it read, the total it
  normalized to, its cells, its seed.
- **In scanpy**: the lines that ask scanpy for the same of what the run read.
  They run as they stand on the dataset's AnnData (`adata`) with its earlier
  results in it, after `import numpy as np, pandas as pd, scanpy as sc` (and
  `palantir`); a comment says what is run first. And **where it differs from
  scanpy**.

**The root on the plot.** While the details of a result that records its
root as one cell (DPT's `uns['iroot']`) are open, that cell is ringed on the
plot, in every view that places it, as the form rings the root it holds
({ref}`compute-root`).

An embedding or a graph a notebook pushed is listed here too, with **Show**
or **Use as graph** and **Remove**; it was computed by no method, so it has
nothing to run again. Its details say what it is (an embedding or a neighbor
graph), its dimensions, who pushed it and where it is written.

(compute-names)=
## Where results are written

**The keys are scanpy’s**, so scanpy, scVelo and CellRank read a saved result
where they expect it. A method writes its keys in one of two forms:

- **One name** (neighbors, UMAP, t-SNE, ForceAtlas2, the density, Leiden,
  PCA): the result is written
  under its name, scanpy’s `key_added`. Left blank it is the usual one
  (`leiden`, `X_umap`; PCA’s `X_pca` with `varm['PCs']` and `uns['pca']`;
  the density's is made of its embedding and groups, `umap_density_clusters`); a
  name `K` you give is the key, as scanpy writes it (`K_connectivities`,
  `obsm['K']`).
- **A set of fixed keys** (QC metrics, QC flags, gene selection, and every
  trajectory method): scanpy and Palantir write these under fixed names
  (`total_counts`, `n_genes_by_counts`, …, `highly_variable`, `means`, …;
  `X_diffmap` and `diffmap_evals`, `dpt_pseudotime` and `iroot`, `paga`,
  `palantir_pseudotime`, …). A name you give is a suffix every key of the
  set takes: `raw` writes `total_counts_raw`, `n_genes_by_counts_raw`, ….
  Two keys are made of the data: PAGA writes its groups' sizes under
  `<groups>_sizes` (`clusters_sizes`), as scanpy does, and gene trends write
  one set of keys a lineage (`gene_trends_Beta`, `gene_trend_strength_Beta`,
  `gene_trend_peak_Beta`), as Palantir names a lineage's trends.
  A name the data gives that a store cannot hold (a column `louvain:0.5`, a
  category `NK/T`) is written under its portable form (`louvain_0.5_sizes`,
  `gene_trends_NK_T`), and the step's notes say which.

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
PAGA by a modality’s own grouping (`rna:cell_type`) is that modality’s too:
its record and sizes are in `mod['rna'].uns`, by the modality’s column
`cell_type`, as `sc.tl.paga(mdata['rna'], groups='cell_type')` writes them. A
graph a modality stores is read with the record and distances scanpy keeps
beside it in the modality, and a diffusion map or a PAGA a modality stores is
read as the file’s own result; what reads it is the modality’s.

**In a shared session**, a result is either a **result** (QC metrics, QC
flags, a gene selection, an embedding, clusters, a pseudotime, a PAGA, gene
trends: what you asked for) or an **intermediate** (a neighbor graph, a PCA,
a diffusion map, Palantir's diffusion maps: computed on the way to one). The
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
({ref}`history-save-anndata`). A trajectory is written as scanpy and Palantir
keep it: `uns['iroot']` is the root's row in the saved file, counted from 0,
so `sc.tl.dpt(adata)` reads it (scanpy also asks for `uns['neighbors']`, the
record of the graph, which a neighbors run writes; the *In scanpy* lines add it
where a file has none); `uns['palantir_waypoints']` holds the
waypoints' cell names; Palantir's fates are a data frame in `obsm` and each
lineage's gene trends a data frame in `varm`, their columns named. PCA’s
loadings and record are written only with its `X_pca`, and a diffusion map's
eigenvalues only with its components. A PAGA and its groups' sizes are
written only where its groups' column, as the copy leaves it, still holds the
categories PAGA was computed on, in order (a category you renamed counts as
itself): after a merge of two clusters, or another column under that key, the
copy leaves the PAGA out and says why. A gene-axis element (a gene selection, PCA’s loadings) holds a
value for every gene of its axis; a column of the cells holds no value for a
cell it was not computed on. A result that is **not made yet** is left out of
the copy, which says so: **Make** it first.

**In Python and R.** `viewer.compute_<method>()` (R:
`cellucid_compute_<method>()`), with the method's id written with underscores
(`viewer.compute_qc_metrics()`, `cellucid_compute_dpt()`), runs a method in
the open viewer, each named in {doc}`15_compute_method_reference`; a root
is `{"field": "clusters", "category": "Ductal"}`, with `"cell"` beside them
for one cell (in Python its row counted from 0 or its obs name, in R its
position counted from 1 or its name); `apply_cellucid_session_to_anndata()` and
`cellucid_apply_session()` write a session's computed results onto your
object (in R, a gene selection also becomes the assay’s `VariableFeatures()`
and PCA the reduction `pca` of a Seurat object or the `reducedDim` `PCA` of a
SingleCellExperiment). Nothing is computed in Python or R.

**For agents.** An agent has a tool for each method (`compute_<method>`:
`compute_qc_metrics`, `compute_umap`, …, each named in
{doc}`15_compute_method_reference`) and for what surrounds
them (`compute_price` before a run, `compute_list`, `compute_result`,
`compute_options`, `compute_remove`, `compute_cancel`). A method's tool lists
its main options (the form's essentials, the four every method has, and those
an agent must know: what a result is computed from, UMAP's start); the rest
(a seed, a solver's tuning) keep their defaults unless the call names one,
and `compute_options` lists every option of a method with its default and the
values it takes. An agent gives a pseudotime's root as a category of a field
(its earliest cell), or one cell beside it. It sees the same price you do and
reads a result's numbers and its plots’ tables (gene trends: one table a
lineage); a long run asks you first, like any heavy work. On a dataset set to "Agents see names and summaries only", a
number that is one cell's own value is left out of what agents are sent,
each named in a note: QC metrics' medians, the 1st percentile of neighbors'
recall, QC flags' medians, deviations and thresholds, a pseudotime's root
cell and start cell, and a median target of Expression values. A root's
field or terminal states' field an agent made by naming cells is refused
there, as a clustering it made would be. The step an agent's call makes is sent with its label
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
- **Show when done**: color by the new clusters or pseudotime, show the new
  embedding (a diffusion map's components), draw the new graph or the PAGA
  graph in the view in focus once it is computed. A result that writes
  several columns colors by its first (Palantir: the pseudotime); its other
  columns are one click away in the Computed list. A column with no value in
  any cell (Palantir's entropy when no terminal state stands out) leaves the
  view as it was, and the run's notes say why. Without it the
  result is added and nothing shown changes. If you do something else in the
  view meanwhile, or are drawing a lasso or dragging a selection when it
  arrives, the result is added without being shown; its notification offers
  **Show**, and so does its row in the Computed list. A run asked while a
  large dataset is still opening is shown when it lands: what the opening
  shows is no one's doing. Where part of a result is not shown (its values
  are not in this browser, an embedding the views cannot show, another view
  came into focus meanwhile), the run's notes say why, and its notification
  offers **Show** where Show can still show it.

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
  **Repulsion** (`gamma`), **Negative samples**, the **Start** (below) and the
  **Seed**.

**Where it starts** (**Start**, `init_pos`, under More options):

- **PCA** (the default): the principal components of the latent space the
  graph was made from, one a dimension. A layout of more dimensions than that
  latent has columns (3D from a graph made from 2 columns) is refused before
  anything runs, as umap-learn and scanpy refuse it: start from Spectral or
  PAGA, or make the graph from more columns. The latent space a graph was made
  from is the one its neighbors computation read: of a graph computed here,
  its recipe's; of a graph the file stores, the one its neighbors record names
  (`uns['neighbors']['params']`: `use_rep` and `n_pcs`; `X_pca` where it names
  none, as scanpy writes it). A graph stored with no record is taken as made
  from the latent space the data mapping names, else the best one by its name,
  of the graph's own modality.
- **Spectral**: the graph's own leading eigenvectors, as umap-learn's spectral
  layout and scanpy's default. Each connected part of the graph is laid out
  on its own and placed where its cells' principal components put it, at
  their size; a part too small for a spectral layout, and a cell with no
  edge, keep their principal components. A layout of more dimensions than the
  latent has columns takes the graph's eigenvectors along every axis: along an
  axis the latent has none for, each part lies about the latent's centre, as
  deep as it is wide along its widest axis. On the largest sample dataset (Suo,
  561,947 cells) it added about 5 s to a UMAP of about 28 s, and its layout
  kept each cell's neighbors as well, but the cell types ended up arranged
  less faithfully to the latent space. That is why PCA stays the default.
- **PAGA**: each cell near its group's place in a PAGA result (**PAGA**,
  `init_paga`, shown with this choice; Automatic: the newest PAGA computed,
  else the one the file stores). The groups keep the arrangement PAGA gives
  them, which helps a trajectory read as one. A PAGA is never computed for
  it: compute PAGA by the groups you mean first ({ref}`compute-paga`). A UMAP
  started from a computed PAGA is made again from its recipe even after that
  PAGA was replaced; it is refused, with why, only when the groups the PAGA
  was computed by were replaced too. A PAGA
  that was never laid out (scanpy's `tl.paga` alone writes no places), and
  any PAGA start in 3 dimensions, has its groups laid out first, by the same
  layout PAGA uses for its own places.

The same three starts are ForceAtlas2's ({ref}`compute-draw-graph`).

The result's numbers say how the start went: for Spectral, the parts laid
out spectrally, the cells left at their principal components and the
largest residual of its eigenvectors; for PAGA, the groups, the cells of no
group (which start at the middle of the groups) and whether the groups were
laid out by the start.

**What it writes.** `obsm['X_umap']` (or `obsm['X_umap_3d']`) and
`uns['umap']` with the curve parameters scanpy records. The embedding is
enabled in the data mapping at once, so every view can show it; *Show when
done* shows it in the view in focus. A dataset that had no embedding to show
shows this one ({ref}`compute-no-embedding`).

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a spectral layout, unless asked.* The
  default start is the principal components of the latent space the graph
  was made from. A spectral start needs an eigendecomposition of the whole
  graph, which is the slowest part of a UMAP at millions of cells and differs
  between libraries; the principal components are read once and give the
  same start everywhere. On Suo the spectral start arranged the cell types
  less faithfully than the PCA start (the measurements are in the developer
  docs’ Compute decision record), so it is an option.
- *A spectral start places each connected part of the graph where its
  principal components put it.* umap-learn places the parts by a spectral
  layout of their centres. Its eigenvectors come from Cellucid's own block
  solver with a fixed amount of work, not from ARPACK, and no noise is added
  to them; they span umap-learn's to within 10⁻³ on the reference datasets.
- *A PAGA start in 3 dimensions lays the groups out in 3 dimensions.*
  scanpy's PAGA start is 2-dimensional and needs `sc.pl.paga` to have laid
  the groups out; here a PAGA never laid out is laid out first. The draws
  that spread a group's cells are Cellucid's, and a cell in no group starts
  at the middle of the groups.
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

**Cite.** McInnes, Healy & Melville (2018); with a spectral start Belkin &
Niyogi (2003), with a PAGA start Wolf et al. (2019); the full references are
in the {ref}`method reference <compute-reference-umap>`.

(compute-tsne)=
## t-SNE

**What it computes.** A layout of the cells in two dimensions in which each
cell's nearest cells in the latent space stay near it: local groups come out
sharp and apart. Read which cells are together; the sizes of groups and the
distances between them mean little.

**Options that matter.**

- **Perplexity** (`perplexity`, 30): about how many neighbors each cell is
  held near. Larger values keep more of the broad structure and draw groups
  less apart. t-SNE reads neighbors of its own, `⌊3 × perplexity⌋ + 1` of them
  (91 at 30), computed first as a neighbors step named `tsne_neighbors` and
  kept: run it again with other layout options and they are read again;
  change the perplexity, the latent space, the seed or the cells and they are
  made again in their place. They are never the dataset's neighbor graph:
  other methods go on reading the mapped one, or compute neighbors at their
  defaults where none is mapped (the neighbors' row in the Computed list
  offers **Use as graph**). A file saved with them (`tsne_neighbors` and its
  record) has them read again where the record says they were made as asked
  (the neighbors, the latent space and its columns, every cell, the seed);
  otherwise the run is refused, since a name the file holds is never
  replaced: name them under **Neighbors** to read them as they are, or
  compute neighbors under a name of your own and name those. Where the
  perplexity is more than the other cells, it is lowered to a third of them
  (as openTSNE lowers it: 25 cells take 8, 40 cells keep 30), and the result
  says so and the value used. Cells whose perplexity is out of reach are
  counted and noted by why: fewer neighbors than it asks, or more neighbors
  tied at their nearest distance than it (copies of one cell, or a perplexity
  under 1).
- Under More options: **Early exaggeration** (12) and **Early iterations**
  (250), **Iterations** after them (500), **Exaggeration** after them (1;
  values over 1 draw broader structure, nearer a UMAP), **Learning rate**
  (Automatic: the cells over the exaggeration in force, openTSNE's `auto`),
  **Neighbors** (Automatic: its own; a graph named is read as it is and must
  have distances beside it), the **Latent space** and **Columns used** of the
  neighbors computed first, and the **Seed** of the neighbor searches (the
  layout itself draws nothing).

**Where it starts.** From the latent's first two principal components,
scaled to a spread of 0.0001 (openTSNE's start, and Kobak and Berens'). A
latent space of one column has no two principal components and is refused, as
openTSNE and scanpy refuse it.

**Its numbers and details.** The result says the cells placed, the
iterations, the perplexity used, the final KL divergence (estimated as
openTSNE estimates it), and the share of each cell's 15 nearest cells in the
latent space that stay among its 15 nearest in the layout. Its details plot
the **KL divergence by iteration**: whether the last iterations still moved
it. On Pancreas (3,696 cells) the exact KL divergence is 1.332 and the layout
keeps 42.1% of the 15 nearest; openTSNE at the same settings over five seeds:
1.335 ± 0.008 and 42.1% ± 0.1%. On the largest sample dataset (Suo, 561,947
cells) a t-SNE took about 69 s with its neighbors computed first and about
56 s reading them again, on the reference machine (8 workers), the page
responsive throughout.

**What it writes.** `obsm['X_tsne']` and scanpy's record `uns['tsne']`
(`params`); with a name, both under it. Its neighbors are
`obsp['tsne_neighbors_distances']`, `obsp['tsne_neighbors_connectivities']` and
`uns['tsne_neighbors']`. The embedding is enabled in the data mapping at once,
so every view can show it.

**How it differs from scanpy, and why.**

- *FIt-SNE with openTSNE's optimiser*, not scikit-learn's Barnes–Hut t-SNE: the
  repulsion is interpolated on a grid and convolved by FFT, so a large dataset
  costs about what its layout's span asks, not the square of its cells.
- *openTSNE's and Kobak and Berens' defaults*: a start from the principal
  components, 250 iterations exaggerated by 12 then 500, momentum 0.8, a
  learning rate of the cells over the exaggeration in each phase. scanpy runs
  1,000 iterations at a learning rate of 1,000, which leaves a large dataset
  unconverged.
- *Its neighbors are a step of their own, kept.* scanpy's t-SNE searches its
  neighbors inside the call and keeps none.
- *Two dimensions only.*
- *The same result in every browser and on any number of cores.*
- A cell whose latent row holds a value that is not finite gets no position.

**Cite.** Linderman et al. (2019), Kobak & Berens (2019), Poličar et al.
(2024); with the learning rate left to Automatic, Belkina et al. (2019). The
full references are in the {ref}`method reference <compute-reference-tsne>`.

(compute-draw-graph)=
## ForceAtlas2

**What it computes.** A force-directed drawing of the neighbor graph in two
or three dimensions: cells joined in the graph pull together and every cell
pushes the others away (ForceAtlas2, Jacomy et al. 2014). It keeps continuous
paths between groups readable, which is why trajectories are often drawn with
it; started from PAGA, the groups keep the arrangement PAGA gives them. As
with UMAP, read which cells are together, not how far apart groups are.

**Options that matter.**

- **Dimensions** (`n_components`, 2 or 3). Each is a result of its own:
  `X_draw_graph_fa` and `X_draw_graph_fa_3d`.
- **Start** (`init_pos`): **PCA** (the default: the principal components of
  the latent space the graph was made from), **Spectral** (the graph's own
  leading eigenvectors, each connected part at its principal components' place
  and size) or **PAGA** (each cell near its group's place in a PAGA result;
  **PAGA**, `init_paga`, shown with this choice). They are UMAP's starts
  ({ref}`compute-umap`); a PAGA is never computed for it.
- Under More options: the **Neighbor graph**, **Iterations** (`maxiter`, 500),
  **Scaling** (2: how strongly cells push apart against the graph's pull),
  **Gravity** (1: the pull towards the centre that keeps parts of the graph
  near each other), **Barnes–Hut θ** (0.7) and the **Seed** (for the spectral
  and PAGA starts).

**Its numbers and details.** The result says the cells placed, the
iterations, the dimensions and the movement of the last iteration, with the
start's numbers (as UMAP's). Its details plot the **movement by iteration**:
the mean step of every tenth iteration and the last, relative to the layout's size, on a log scale
where the values span more than a power of ten, as a layout's movement does. A
layout that still moves in its last iterations takes more; a note says so
when the last moved more than 1% of the layout's size. Settled layouts of
Pancreas end near 0.001.

**What it writes.** `obsm['X_draw_graph_fa']` (or
`obsm['X_draw_graph_fa_3d']`) and scanpy's record `uns['draw_graph']`
(`uns['draw_graph_3d']` in 3D), which `sc.pl.draw_graph` reads; with a name,
both under it. The embedding is enabled in the data mapping at once, so every
view can show it.

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a random start.* A random start gives another
  picture for every seed and settles slowest; the principal components give
  the same start everywhere. Spectral, which scanpy does not offer, and PAGA,
  which it does, are options.
- *Barnes–Hut θ is 0.7, not 1.2.* The repulsion between far cells is summed
  region by region. The bar is fa2-modified with the exact repulsion: over five
  starts it keeps 0.2595 of each cell's 15 nearest latent neighbours on
  Pancreas, and the bar is that less two standard deviations, 0.2590.
  fa2-modified's own θ of 1.2 keeps 0.2612, more than its exact sum, by its own
  approximation. 0.7 is the largest θ that meets the bar (0.2593); 1.2 is one
  option away and faster (at Suo about 37 s against 60 s in 2D). The scaling
  and the gravity, which scanpy fixes, are options.
- *Three dimensions are offered.* scanpy lays ForceAtlas2 out in two only;
  `X_draw_graph_fa_3d` and its record `draw_graph_3d` stand beside the 2D
  layout.
- *A PAGA start in 3 dimensions lays the groups out in 3 dimensions*, and one
  from a PAGA never laid out lays its groups out first, as UMAP's does.
- *Every iteration moves all cells from the positions the iteration before
  left*, its sums in one order: the result is the same in every browser and on
  any number of cores. The speed rule is the paper's; the constants the paper
  leaves open are chosen so the first steps match fa2-modified's.
- A few cells the graph barely joins can end far out (on Pancreas, two about
  five times the layout's usual radius from its centre), so a view that fits
  every cell shows the layout small. fa2-modified places them as far, and
  scanpy's `sc.pl.draw_graph` shows the same: it is ForceAtlas2's balance for
  such cells. Zoom in on the layout, or hide those cells.
- About one start in ten of Pancreas ends in another arrangement of the
  endocrine tips (alpha and beta swapped); fa2-modified's exact sum reaches it
  from the same starts. It is a second layout of the method, not an error.
- A cell whose start holds a value that is not a number gets no position, and
  pushes and pulls no other.

On the largest sample dataset (Suo, 561,947 cells) a layout takes about 67 s
in 2D and 76 s in 3D on the reference machine (8 workers), the page responsive
throughout.

**Cite.** Jacomy et al. (2014), Barnes & Hut (1986); with a spectral start Belkin & Niyogi (2003),
with a PAGA start Wolf et al. (2019). The full references are in the
{ref}`method reference <compute-reference-draw-graph>`.

(compute-embedding-density)=
## Density

**What it computes.** How crowded each cell's neighbourhood is in an
embedding: a Gaussian kernel density over the cells' positions, scaled to 0
(the sparsest cell) to 1 (the densest). With **Groups**, each category gets a
density of its own, scaled within it, so two conditions are compared by where
their cells gather, not by how many there are. It is a numeric field to color
and filter by.

**Options that matter.**

- **Embedding** (`basis`): any obsm array of 2 or 3 columns, stored or
  computed (a UMAP, a t-SNE, a ForceAtlas2 layout, spatial coordinates).
  Automatic: the embedding the view in focus shows, else the first the data
  mapping enables. It is never computed first.
- **Groups** (`groupby`): a categorical field; None (the default) takes every
  cell together.

**Its numbers and details.** The result says the cells with a density and without one,
the groups with a density, those too few or too flat for one, and the grid's
nodes. With **Groups**, its details plot **Density by group**: each group's
density, on its own 0-to-1 scale, as a box, the groups by their median, so
which groups gather tightly and which spread; its table gives each group's
cells, mean, median, quartiles and cells with no density. Over every cell it
has no plot: color by it.

**What it writes.** `obs['<basis>_density']` (or `…_<groups>`), the `X_`
prefix left off as scanpy does (`umap_density`, `umap_3d_density_clusters`),
and scanpy's record `uns['<name>_params'] = {covariate, components}`, which
`sc.pl.embedding_density` reads for a density of a 2D embedding (`covariate` is
`None` over every cell, as scanpy writes it). scanpy cannot draw a density of a
3D embedding (its density plot takes 2 components);
`sc.pl.embedding(adata, basis=..., projection='3d', color=...)` draws the
column.

**How it differs from scanpy, and why.**

- *It is a binned kernel estimate*: the cells are spread onto a grid of 5
  points to a kernel width, the grid is convolved with the Gaussian out to 4
  widths, and each cell reads its density back. On the [0, 1] scale it is
  within 0.01 of scipy's exact `gaussian_kde` over every cell and within 0.015
  within a group, its cells in the same order within 0.9995 of rank
  correlation, in a time that grows with the cells, where the exact sum grows
  with their square. On the largest sample dataset (Suo, 561,947 cells) it
  takes about half a second over every cell, and about 3.5 s by 69 cell types
  in 3D.
- *3D as well as 2D*: scanpy takes exactly 2 components.
- *Any obsm key*: scanpy reads `obsm['X_<basis>']` only.
- *A cell of no group has no density* (NaN), where scanpy gives it 0. A group
  of fewer cells than the dimensions plus one, or whose cells lie on a line or
  a plane, has none, where scanpy's `gaussian_kde` fails; a cell with a
  position that is not finite has none and is left out of its group's kernel,
  where scanpy's gives every cell NaN.
- *float32*, where scanpy writes float64.
- *The same result in every browser and on any number of cores.*

**Cite.** Scott (1992), Wand (1994). The full references are in the
{ref}`method reference <compute-reference-embedding-density>`.

(compute-diffmap)=
## Diffusion map

**What it computes.** The leading eigenvectors of the neighbor graph's
diffusion operator (scanpy's density-normalised transition matrix, made
symmetric): coordinates in which cells a few random steps apart along the
graph lie near each other. The first component of each connected part of the
graph is its stationary one; the next ones are the diffusion components, the
second varying most slowly along the graph. Diffusion pseudotime is computed
from them ({ref}`compute-dpt`).

**Options that matter.**

- **Components** (`n_comps`, 15, at least 3 as in scanpy): how many
  eigenvectors are computed.
- Under More options: the **Neighbor graph** it is computed from, and the
  **Seed** of the iteration's start.

**What it writes.** `obsm['X_diffmap']` (cells × components) and
`uns['diffmap_evals']` (the eigenvalues, falling), under scanpy's keys, so
`sc.tl.dpt` reads them as scanpy's own. Both are intermediates: kept while
something reads them, and made again from their recipe when needed. Each
component is a numeric field to color and filter by (`X_diffmap[1]`,
{ref}`obsm columns as fields <obsm-columns-as-fields>`). With **Show when
done** (or **Show** in the Computed list) the components from `X_diffmap[1]`
on are turned on as an embedding, two of them (three in a 3D view), and shown
in the view in focus; column 0, the stationary one, is left out as scanpy's
`basis='diffmap'` leaves it out. Without it no embedding picker fills with
diffusion maps.

**Reading its numbers.** *Cells* with coordinates, the *components* made and
those *the graph does not hold* (a graph too small for them), the *connected
parts* of the graph and the *cells with no edge*, the *first diffusion
eigenvalue* (the first below 1), the *components before the largest gap*
between eigenvalues (how many are worth keeping), and the *largest residual*
and the *products* of the iteration. Its plot, **Eigenvalues by component**,
marks the largest gap ({ref}`compute-diagnostics`).

**How it differs from scanpy, and why.**

- *Cellucid's own eigen solver, a fixed amount of work.* scanpy calls
  ARPACK, which iterates until a tolerance is met and runs on one core.
  Cellucid runs a Chebyshev-filtered subspace iteration with a fixed number
  of products (at most 161), on every core, and reports the largest residual
  of the pairs it answers. On the reference datasets every eigenvalue is
  within 10⁻⁶ of scanpy's and every leading subspace within 10⁻⁴ (the sine of
  the largest angle); the measurements are in the developer docs' Compute
  decision record. A residual above 10⁻⁴ is said in the result's notes.
- *The largest eigenvalues, not the largest in magnitude.* A graph that is
  nearly bipartite has eigenvalues near −1; scanpy's ARPACK can return those,
  which mean nothing as diffusion components.
- *Each connected part its own stationary component.* A graph of several
  parts has the eigenvalue 1 once a part. Here each such component is its
  part's vector, 0 off it, the largest part first; ARPACK returns some
  mixture of them. A note says when the parts outnumber half the components.
- *A cell with no edge has no coordinates* (a row of NaN), and the result
  counts it; scanpy divides by zero there.
- *More components than the graph holds* (a tiny graph) are NaN, with a
  note; scanpy asks for fewer.
- The eigenvalues are float64, where scanpy writes float32. The result is the
  same in every browser and on any number of cores.

**Cite.** Coifman & Lafon (2006); Haghverdi, Buettner & Theis (2015); the full
references are in the {ref}`method reference <compute-reference-diffmap>`.

(compute-palantir-diffmap)=
## Palantir map

**What it computes.** Palantir's diffusion maps of a latent space, as
Palantir's `utils.run_diffusion_maps` and `utils.determine_multiscale_space`:
each cell's nearest neighbors in the latent space, weighed by Palantir's
adaptive kernel (a cell's scale is its distance to its neighbor a third of the
way down its list, so dense and sparse regions are weighed alike; copies of a
cell, at distance 0, are no neighbors of each other, as in Palantir), and the
leading eigenvectors of the random walk on that kernel. From them, the
multiscale space: the diffusion components before the largest gap between
their eigenvalues, each weighed by how slowly it diffuses (`λ / (1 − λ)`), so
that a distance in it is the diffusion distance summed over every number of
steps. Palantir's pseudotime and fate probabilities are computed in this
space ({ref}`compute-palantir`), which computes these maps first when the
dataset has none.

**Options that matter.**

- **Latent space** (`pca_key`): the `obsm` array the neighbors are found in,
  every column of it. Left to Automatic, the mapped latent space, else the
  best by name (a batch-integrated latent before PCA); PCA is computed first
  when there is none.
- **Components** (`n_components`, 10): the eigenvectors computed, the
  stationary one included.
- **Neighbors** (`knn`, 30, the cell itself counted as Palantir and scanpy
  count it).
- Under More options: **Multiscale components** (`n_eigs`, left blank: by the
  largest eigengap, as Palantir takes it; Palantir's count, the stationary
  component included, so the space has one column fewer, of each connected
  part), and the **Seed**.

**What it writes.** `obsm['DM_EigenVectors']` (cells × components),
`obsm['DM_EigenVectors_multiscaled']` (cells × the multiscale components) and
`uns['DM_EigenValues']` (falling), under Palantir's keys, so
`palantir.core.run_palantir` reads them as Palantir's own. All three are
intermediates: kept while something reads them, and made again from their
recipe when needed. Each component is a numeric field to color and filter by
(`DM_EigenVectors[1]`).

**Reading its numbers.** *Cells* with coordinates, the *components* made, the
*multiscale components*, the *first diffusion eigenvalue*, the *connected
parts* of the kernel graph and the *cells with no edge*, the *largest
residual* and the *products* of the eigen iteration, the neighbor search's
*recall* (as {ref}`neighbors <compute-neighbors>` reports it), and the *cells
left out* for a latent value that is not finite.

**How it differs from Palantir, and why.**

- *Cellucid's own implementation.* Palantir is not run. The kernel, the
  normalisation of the eigenvectors and the eigengap rule follow Palantir
  1.4.6 (read as a reference, cited in the decision record). On Pancreas, the
  eigenvalues and the multiscale space are within Palantir's own spread over
  its seeds, with the same number of multiscale components.
- *Cellucid's own neighbor search and eigen solver.* The neighbors are found
  as {ref}`neighbors <compute-neighbors>` finds them (exact under 5,600
  cells, approximate from there, with its recall reported). The eigenvectors
  come from a Chebyshev-filtered subspace iteration with a fixed amount of
  work, not ARPACK: the largest eigenvalues, not the largest in magnitude,
  and each component's sign set by a rule.
- *A kernel graph of several connected parts.* Each part has its own
  stationary component (eigenvalue 1), which the multiscale space leaves out:
  its scale `λ / (1 − λ)` would be infinite. Palantir's ARPACK returns a
  mixture of them with eigenvalues next to 1 and scales them by numbers that
  are nearly infinite. Each part keeps the multiscale components its own
  eigenvalues choose by the eigengap, as Palantir would on that part alone;
  Palantir's rule runs over every part's eigenvalues at once and can keep only
  other parts' components. A note says when the graph falls apart; a
  pseudotime then reaches only the cells of its root's part.
- *A cell with a latent value that is not finite* has no neighbors and no
  coordinates (a row of NaN), and is counted.
- The result is the same in every browser and on any number of cores.

**Cite.** Setty et al. (2019); Coifman & Lafon (2006); the full references are
in the {ref}`method reference <compute-reference-palantir-diffmap>`.

(compute-leiden)=
## Leiden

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

(compute-root)=
## Choosing a root

DPT and Palantir order the cells from a **root**: the cell where the process
starts. Their status line says `Needs a root` until one is chosen, and no
price is asked until then. The **Root** control has three lines: its label
with a word that says how the root is held, a field and a category, and two
buttons.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-root-ductal.svg
:alt: Placeholder for a screenshot of the Trajectory row open on DPT on the Pancreas sample at the narrowest sidebar: Root with the word Earliest cell, its field clusters and its category Ductal, Pick on the plot and By name under them, and the status line above Run.
:width: 280px

The **Trajectory** row on DPT, its **Root** set to the Ductal cells of
`clusters`: the earliest of them starts the order.
```

- **A category** (the usual way): choose a categorical field and one of its
  categories, the start of the process (a progenitor type: Ductal in a
  pancreas). The word says **Earliest cell**: the run finds the category's
  earliest cell on the first diffusion component, the end of the category
  facing away from the other cells of its connected part of the graph. It is
  the cell a scanpy tutorial picks by hand with `np.argmin` or `np.argmax`,
  found by a rule that reads no sign, since an eigenvector's sign is its
  solver's convention. Where every cell of the part is in the category, it is
  the end farther from the category's median. The cell a run found is the
  result's: **Root cell** in its numbers, and `uns['iroot']`.
- **Pick on the plot**: the next click on a cell, in any view, takes it, with
  its category in the field. While the pick is armed the word says
  **Click a cell · Esc** and the pointer is a crosshair over the plot. A drag
  still turns the view and picks nothing, select mode and the selection tools
  keep their state, `Escape` cancels, and **Pick on the plot** pressed again
  cancels too. On a touch screen a tap picks. The word then says **Picked
  cell**.
- **By name**: type a cell's obs name and press **Find** (or `Enter`;
  `Escape` closes the line). A name several cells share takes the first of
  them, and the (i) says so. The word says **Named cell**.
- **The file's root**: where the file stores one (scanpy's `uns['iroot']`),
  the category list offers it last, under *This file*, as **The file's
  root**. The word says **File's root**.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-pick-armed.svg
:alt: Placeholder for a screenshot of the pick armed: the pointer a crosshair over the Pancreas UMAP and the Root control's word Click a cell · Esc.
:width: 480px

A pick armed: a click on a cell takes it as the root, `Escape` cancels.
```

**The marker.** While the row is open, the root its form holds is ringed on
the plot in every view that places it: the cell picked or named, or the
earliest cell once a price has found it. The ring is drawn in black or white
by the background, over a cell a filter hides too; figure export never draws
it. A DPT result's root is ringed the same way while its details are open in
the Computed list.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-root-marker.svg
:alt: Placeholder for a screenshot of the root marker: a ring around one Ductal cell of the Pancreas UMAP.
:width: 480px

The root marker, around the picked cell.
```

**Changing it.** The **×** beside the word goes back to the earliest cell of
the category. Another category drops a picked cell; another field keeps the
cell and takes its category there (a cell with no category there refuses the
change). A root's cell is checked when the run is planned: a cell that is not
open, is of another category, or is outside the run's **Cells** is refused
with the reason, as is a category none of whose cells the run is computed on.

**Replayed elsewhere.** The step records the field, the category and, for a
picked or named cell, the cell. Replayed on the dataset it was recorded on,
it starts from the same cell. Replayed on another dataset, a cell's position
there is another cell, so the step starts from the **earliest cell of the
same category** instead, and the replay report says so beside **Applied**
(the category is mapped like any category, with **Use instead** where its
name differs). A session shared with **Steps only** leaves a root's cell out
and keeps its category for the same reason.

**From Python and R** a root is `{"field": "clusters", "category":
"Ductal"}`, with `"cell"` beside them for one cell: in Python its row counted
from 0 or its obs name (`viewer.compute_dpt(root={"field": "clusters",
"category": "Ductal", "cell": "AGCTTGAAGGTGATAT"})`), in R its position
counted from 1 or its name (`cellucid_compute_dpt(viewer, root =
list(field = "clusters", category = "Ductal", cell = "AGCTTGAAGGTGATAT"))`);
each is sent as the cell's original position.

(compute-terminal-states)=
## Terminal states

Palantir's fates are the probabilities of reaching each **terminal state**,
where the process ends. **Terminal states** has two ways:

- **Automatic** (the default): the terminal states are the waypoints a walk
  along the pseudotime ends in most (their stationary probability stands out
  of the others by Palantir's rule), each taken to the nearest edge of the
  multiscale space. Each fate is named by its cell's category in the root's
  field (two of one category are `Beta` and `Beta_2`).
- **Named by categories**: choose a field, then the categories the process
  ends in (on Pancreas: Alpha, Beta, Delta and Epsilon of `clusters`). Each
  category is one terminal state, and its fate takes its name. Its cell is
  the one Palantir's `find_terminal_states` takes: the category's cell at an
  end of a diffusion component, the components in order, each one's largest
  before its smallest. A category no component ends in takes its cell latest
  in the pseudotime, and the notes say so. The root's own category cannot be
  one.

When Automatic finds fewer than two, the run still lands and says so in its
notes: with none, the fates have no column and the entropy is not a number;
with one, every cell's fate is that one and its entropy is 0. Name the
terminal categories then. On Pancreas the rule found none from four of five
seeds' maps and one from the fifth (Palantir itself finds none to two), which
is why the tutorial names them.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-palantir-terminal-states.svg
:alt: Placeholder for a screenshot of Palantir's form on the Pancreas sample, Terminal states set by categories of clusters with Alpha, Beta, Delta and Epsilon chosen.
:width: 280px

Palantir's form with **Terminal states** named: four endocrine types of
`clusters`.
```

(compute-dpt)=
## DPT

**What it computes.** Each cell's diffusion distance from a root: how many
random steps along the neighbor graph lie between the cell and the start of
the process, over the first components of a diffusion map, each scaled by
how slowly it decays. The pseudotime is that distance over the largest one,
from 0 at the root to 1 at the farthest cell reached. It is scanpy's
`tl.dpt` with no branchings.

**Options that matter.**

- **Root** (required): a category of a field, or one cell of it
  ({ref}`compute-root`).
- **Diffusion components** (`n_dcs`, 10, as scanpy): the first components
  of the diffusion map the distances are taken over.
- Under More options: the **Diffusion map** read (the newest computed, else
  the file's own `X_diffmap` with `diffmap_evals`, else one computed first
  with its defaults on the same cells and graph), and the **Neighbor graph**
  whose connected parts decide what the root reaches.

**What it writes.** `obs['dpt_pseudotime']` (a numeric field to color and
filter by) and `uns['iroot']`, the root, under scanpy's keys: on a saved
AnnData `iroot` is the root's row there, so `sc.tl.dpt` reads it as its own.

**Reading its numbers.** *Cells*, the *root cell* (its original position),
the *cells reached* and those *not reached*. Its plot, **Pseudotime by
group**, draws the pseudotime of each category of the root's field, the
root's category first: a process reads as categories in order.

**How it differs from scanpy, and why.**

- *A cell the root cannot reach has no pseudotime* (a missing value), and
  the result counts it; scanpy writes infinity. A graph of several connected
  parts reaches only the root's part. A root whose part none of the
  diffusion components read varies on is refused, where scanpy writes NaN:
  read more components, or make a diffusion map of more.
- *A root given as a category is its earliest cell by a rule that reads no
  sign* ({ref}`compute-root`). On Pancreas it finds the cell the reference
  finds on scanpy's map and on Cellucid's own.
- *Branchings are not offered* (`n_branchings` above 0): a branching process
  is ordered by a pseudotime with fates ({ref}`compute-palantir`).
- *The distances are summed in float64*; scanpy sums float32. Against scanpy
  on the same eigenpairs each cell's pseudotime is the same formula to the
  last bit; on Cellucid's own diffusion map it correlates with scanpy's at
  Pearson 1.000 on Pancreas and the PBMC.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas from the earliest Ductal cell, the share of
cells whose RNA velocity points up the pseudotime's gradient is 0.637, as
scanpy's from the same root, and the clusters' medians follow Ductal, Ngn3
low EP, Ngn3 high EP, Pre-endocrine, then the endocrine types.

**Cite.** Haghverdi et al. (2016); the full reference is in the
{ref}`method reference <compute-reference-dpt>`.

(compute-paga)=
## PAGA

**What it computes.** A graph of the groups of a labeling (clusters, cell
types): two groups are joined as strongly as their cells are neighbors more
often than chance would make them, given how many cells each group has and
how many neighbors its cells list. A connectivity of 1 means at least as
joined as chance; near 0, hardly at all. Its strongest edges, and the
spanning tree through the strongest of them, show which groups lead into
which: the map a trajectory is read on (Wolf et al. 2019, scanpy's
`tl.paga`, model v1.2).

**Options that matter.**

- **Groups**: the categorical field whose categories are the groups. Left to
  Automatic it takes a clustering by its name (`leiden`, `clusters`, …),
  else the first categorical field; when the dataset has no categorical
  field at all, **Leiden clusters are computed first** (Automatic says
  `Automatic: computes one`). Every category is a group, one with no cell
  too, so the rows of the result are the field's categories in order.
- **Cells**: computing on some cells counts their edges among themselves; a
  category with none of those cells is a group of none.
- Under More options: the **Neighbor graph** and the **Seed** of the layout.

**What it reads.** The **distances** of the neighbor graph, an edge from each
cell to each of its nearest cells, as scanpy does: those a neighbors run made
the graph with, or those the file's neighbors record names beside it
(`uns['neighbors']['distances_key']`). A graph stored with no distances
beside it (many published files, the Pancreas sample among them) has each of
its entries counted as an edge both ways; the result says so in its numbers
and its notes.

**What it writes.** `uns['paga']`, scanpy's record: `connectivities` (a
symmetric sparse matrix of the groups), `connectivities_tree` (the spanning
tree, each edge once), `groups` (the field's key) and `pos` (a place for each
group, which `sc.pl.paga` draws), and `uns['<groups>_sizes']`, the cells of
each group. **Show when done** (or **Show** in the Computed list) draws the
graph over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`.

**Reading its numbers.** *Groups*, *pairs of groups joined* (any
connectivity above 0), *edges at 0.01 or more* (what the overlay and
`sc.pl.paga` draw by default), *tree edges* (one fewer than the groups when
every group is joined), *cells in no group* (cells with no category, left
out with their edges) and *counted the distances*. Its plot, **Connectivity
of the groups**, is the groups × groups matrix with the tree's edges marked.

**How it differs from scanpy, and why.**

- *The groups' places* (`pos`) are made with the result by Cellucid's own
  Fruchterman–Reingold layout, where scanpy makes them in `sc.pl.paga` with
  igraph's: the groups are placed elsewhere and joined alike.
- *Ties in the tree.* Connectivities are capped at 1, so equal ones are
  common; of two pairs of the same connectivity the tree takes the pair of
  the smaller groups first, where scipy takes the one its sort puts first.
  The connectivities themselves are scanpy's to the last bit (checked on
  Pancreas on two graphs).
- *Without distances* each entry of the graph is counted both ways; scanpy
  needs the distances.
- *Cells in no category* are left out with their edges, and a *category with
  no cell* is a group of none; scanpy counts a group for each category up to
  the last that has cells.
- The result is the same in every browser and on any number of cores.

**A PAGA follows its groups.** It is drawn, saved into an AnnData and written
by Python and R only while its groups' column still holds the categories it
was computed on, in order (a category renamed in the session counts as
itself). After the clusters are computed again or two categories merged, it
says why it is not drawn or written: compute PAGA again on the groups as
they are.

**Cite.** Wolf et al. (2019), and Fruchterman & Reingold (1991) for the
groups' places; the full references are in the
{ref}`method reference <compute-reference-paga>`.

(compute-palantir)=
## Palantir

**What it computes.** A pseudotime from a root that follows branching
processes, with the probability that each cell reaches each terminal state
(its fates) and the entropy of those probabilities, as Palantir's
`core.run_palantir` (Setty et al. 2019). Cells are ordered by their
shortest-path distance from a start along a neighbor graph of Palantir's
multiscale diffusion space, refined by the view of waypoints sampled across
the data; the waypoints form a Markov chain directed along the pseudotime,
whose absorbing states are the terminal states. It reads Palantir's
diffusion maps (`DM_EigenVectors`, `DM_EigenVectors_multiscaled`,
`DM_EigenValues`): the newest computed, else the file's own, else they are
computed first ({ref}`compute-palantir-diffmap`).

**The root** is chosen as for DPT ({ref}`compute-root`), its earliest cell
found on the first diffusion component of Palantir's map. The start of the
pseudotime is the cell at an edge of the multiscale space nearest the root,
as Palantir takes it, unless **Start at the root** is on. **Terminal
states** are found automatically or named by their categories
({ref}`compute-terminal-states`).

**Options that matter.**

- **Root** (required) and **Terminal states** (Automatic, or categories of a
  field).
- Under More options: **Waypoints** (1,200), **Neighbors** (30, the cell
  itself counted; also the neighbors of diffusion maps made first),
  **Refinements at most** (25), **Start at the root**, the **Diffusion maps**
  read, and for maps made first the **Latent space** and **Components** (10),
  and the **Seed**.

**What it writes.** `obs['palantir_pseudotime']` and
`obs['palantir_entropy']` (numeric fields), `obsm['palantir_fate_probabilities']`
(a data frame, one column a fate: each is a field of its own,
`palantir_fate_probabilities[Beta]`, to color and filter by) and
`uns['palantir_waypoints']` (the waypoints' cell names on a saved AnnData),
under Palantir's keys.

**Reading its numbers.** *Cells*, the *root cell* and the *start cell*, the
*waypoints*, the *cells reached* and those *not reached* (and of them, those
*in another connected part* of the diffusion map), the *refinements* and
whether they *settled*, the *terminal states* and the *terminal categories
not reached*, the *cells with no fate*, the *bandwidth* and the neighbor
search's *recall*. Its plots: **Pseudotime by group** (the pseudotime or the
entropy of each category of the root's field) and **Fates by group** (each
category's mean probability of each fate).

**What a run costs.** The shortest paths from every waypoint are the longest
part. Their distances (waypoints × cells) are held in memory where this
browser has room, and otherwise kept aside in this browser's storage while
the run goes on and read back as needed, with the same result; the price,
planned at the most waypoints a run can make, says when they may be kept
aside, and how much at most, and the storage is given back when the run ends,
is cancelled or fails. On the largest sample dataset (561,947 cells) a run with its diffusion
maps already made took about 18 s in Chromium (about 40 s with them made
first), holding at most 2.9 GiB.

**How it differs from Palantir, and why.**

- *Palantir is not run*: this is Cellucid's own implementation from the
  paper, with Palantir 1.4.6's weights, refinement, chain and terminal-state
  rule read as a reference.
- *The parts of the graph are never joined.* A cell in another connected
  part of the neighbor graph than the start, or of the diffusion map than
  the root, has no pseudotime, fate or entropy, and the result counts it;
  Palantir joins the parts with made-up edges. A root whose part the
  diffusion maps hold no component of is refused: make them with more
  components. A cell whose diffusion map row is not finite is no cell of the
  run, and is counted as not reached (Palantir stops on such a row).
- *No terminal state is chosen when none stands out*; Palantir's own rule
  then also finds fewer than two, and its fates are of what it found.
- *A named category no diffusion component ends in* has its cell latest in
  the pseudotime as its terminal state; Palantir's `find_terminal_states`
  skips it. A terminal state found is named by its category, not by its
  cell's name. Fates are named by their categories as a store can name a
  column: `/ \ : * ? " < > |` become `_` (`NK/T` is `NK_T`), and a name met
  again ends `_2`; the notes say how many were renamed.
- *Diffusion maps with no diffusion component* (as many connected parts as
  components) are refused: make them with more components. A scope of fewer
  cells than the components runs; a scope of one cell, or of copies of one
  cell, has no diffusion component and is refused.
- *The stationary distribution of the chain is a fixed number of steps*
  (10,000 lazy steps from the uniform distribution), not an iterative
  eigensolver's vector; on Palantir's own chains it finds the same terminal
  states.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas, from the earliest Ductal cell (Palantir's
early cell in its tutorials), with Palantir's own diffusion maps or
Cellucid's: the pseudotime's rank order is Palantir's to a Spearman
correlation of 0.9999, within Palantir's own spread between seeds; the share
of cells whose RNA velocity points up its gradient is 0.749 (Palantir's own
0.750–0.755 from the same root); the clusters follow Ductal, Ngn3 low EP,
Ngn3 high EP, Pre-endocrine, then the endocrine types. With Alpha, Beta,
Delta and Epsilon named, the terminal cells are Palantir's own four, and at
each of Palantir's five seeds the leading fate agrees with Palantir's on
0.83–0.98 of the cells and the entropy's Spearman correlation is 0.82–0.94,
within Palantir's own spread between seeds (0.81 and 0.68 at the least); each
type's cells are led by their own fate.

**Cite.** Setty et al. (2019), and Dijkstra (1959) for the shortest paths;
the full references are in the {ref}`method reference <compute-reference-palantir>`.

(compute-gene-trends)=
## Gene trends

**What it computes.** Each gene's trend along a pseudotime: its expression
averaged in bins of equal width along the pseudotime, and those means
smoothed by a local linear regression over the bins, each bin weighed by its
cells. With it come two numbers a gene: its **trend strength**, the share of
the gene's variation among the cells that the trend explains (1 for a gene
the pseudotime orders completely, near 0 or below for one it does not order), and its
**peak**, where along the pseudotime its trend is highest. Ranked by
strength, the genes are those that switch on or off along a process; ordered
by peak, the order they do it in.

**Lineages.** A pseudotime with fates (a Palantir pseudotime) has a trend for
each lineage: every cell is weighed by its fate probability in that lineage,
and the lineage's trend ends where its own cells end (those with a fate above
0.7), so the Beta lineage of a pancreas ends on Beta cells and the Alpha
lineage on Alpha cells. Any other pseudotime is one lineage, `all`, of every
cell.

**Options that matter.**

- **Pseudotime**: the order the trends follow. Left to Automatic, the
  pseudotime computed last (DPT, Palantir), else the one the file stores
  named best like one (`palantir_pseudotime`, `dpt_pseudotime`, scVelo's
  `latent_time`, …). Any numeric field may be named, a column of `obsm`
  (`X_diffmap[1]`) among them; the recipe records the element and its column.
  Computed columns are listed under a *Computed* heading, by name. A
  pseudotime is never computed first: it needs a root, so with none the
  row says `Needs a pseudotime`.
- **Only the selected genes** (on) and **Gene selection**: the genes followed.
  Left to Automatic, the newest gene selection, else the highly variable genes
  the data mapping names; with neither, one is computed first. Off, every gene
  is followed.
- Under More options: **Bins** (100) and **Smoothing** (0.1, the share of the
  bins each point of a trend is smoothed over). Larger smoothing blurs a short
  peak; on planted trends 0.1 follows a peak a tenth of the pseudotime wide
  within 2 % to 4 % of its height from 800 to 20,000 cells, where 0.3 misses
  it by 10 % to 14 %. And the **Matrix** read.

**What it writes**, for each lineage: `varm['gene_trends_<lineage>']`, a data
frame of a row a gene and a column a bin, named by the bin's centre on the
pseudotime as Python writes the number (Palantir's key and form);
`var['gene_trend_strength_<lineage>']` and `var['gene_trend_peak_<lineage>']`.
A gene that was not followed holds a missing value. The values followed are
the ones the analyses show: counts normalised to the Expression values target
and log1p taken, or, on a matrix of no counts, the values as stored.

**Reading its numbers.** *Cells*, *genes* followed, *lineages*, *bins*, the
*cells with a pseudotime* and those *weighed* in some lineage, and the
*values left out* (not finite). Its plot, **Gene trends**, draws one lineage
at a time (**Lineage**): every gene followed, each scaled to its own range,
the strongest first or (**Order**) by its peak, in a heat map that scrolls.

**How it differs from Palantir, and why.**

- *Binned means smoothed by local regression, not a Gaussian process (mellon)
  or a GAM fitted to every cell*: one pass over the matrix and a fit of a
  hundred points a gene, so every gene of a large dataset can be followed.
- *On the values the analyses show, not MAGIC-imputed values*: no imputed
  matrix is made.
- *A lineage weighs every cell by its fate*, as Palantir's earlier gene trends
  do (`compute_gene_trends_legacy`), where its current ones keep the cells of
  a lineage's mask.
- *Any numeric field may be the pseudotime*; one with no fates is one lineage
  of every cell.
- *Each gene's trend strength and peak* are written beside the trends; Palantir
  writes the trends alone.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas along Palantir's own pseudotime and fates, each
endocrine hormone peaks where Palantir's trends put it (Gcg in Alpha 0.938
against 0.942, Ins2 in Beta 0.995 against 1.0, Sst in Delta 0.897 against
0.901, Ghrl in Epsilon 0.704 against 0.726), Neurog3 peaks before each of
them, and each lineage ends on its own hormone; 11 to 13 of Palantir's 20
widest trends of each lineage are among its 20 strongest. Along scanpy's DPT,
Neurog3 peaks at 0.455 and Ins2 at 0.945.

**Cite.** Setty et al. (2019), and Cleveland (1979) for the local regression;
the full references are in the {ref}`method reference <compute-reference-gene-trends>`.

---

## Related pages

- From a raw 10x file to named clusters, step by step: {doc}`16_tutorial_counts_to_clusters`
- A trajectory on the Pancreas sample, from a root to the genes along each lineage: {doc}`17_tutorial_trajectory_pancreas`
- The PAGA graph drawn over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`
- Columns of `obsm` (diffusion components, fates) as fields: {ref}`obsm-columns-as-fields`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- Marker genes of computed clusters: {doc}`08_analysis_mode_genes_panel`
- The Expression values target and which stored arrays are the embeddings,
  the neighbor graph and the latent space: {doc}`../b_data_loading/13_data_mapping`
- Sessions and what they keep of a computed result: {doc}`../l_sessions_sharing/index`
