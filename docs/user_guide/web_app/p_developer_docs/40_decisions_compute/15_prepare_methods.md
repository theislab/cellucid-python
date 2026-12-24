# Decision record: Compute, Prepare: QC metrics, QC flags, gene selection, PCA, and a file with no embedding

## At a glance

- **What it is.** The Prepare family's five methods: QC metrics, QC flags, gene selection (five flavours) and PCA, which
  take a count matrix to a latent space under scanpy's keys, and size factors; they are validated against scanpy (or the paper, or
  Single-cell Best Practices); the median target of the expression values; and opening a file with no embedding, to
  an empty view from which the first embedding is computed.
- **Where it lives.** `app/compute/methods/` and `app/compute/kernels/` (`qc-metrics.js`, `qc-flags.js`,
  `normalize-total.js`, `highly-variable-genes.js`, `pca.js`), `numerics/programs/` (`qc-pass.js`, `hvg-pass.js`, `hvg-select.js`,
  `pca-krylov.js`), `numerics/programs/hvg-flavors.js`, `app/utils/field-roles.js` (`countsMatrix`),
  `data/expression-transform.js` and `app/state/managers/expression-values.js` (the target); the references'
  generators in `scripts/` with one lock, `scripts/compute-references.lock`. Tests: the `compute-validation-*` files
  of each method, browser `expression-values.spec`.
- **What binds it.** A file with no embedding opens everywhere to an empty view that points to Compute (2026-11-16,
  the owner). "To the median" is a choice beside "To 10,000", whose default stays (2026-11-16, the owner), a number
  frozen when chosen. A recipe records what the run did, not what was asked (2026-11-22).
- **Numbers now.** Gene selection at Suo takes 2.5 to 4.8 s shared (seurat_v3 to the deviance, 8 workers); seurat,
  cell_ranger and seurat_v3 select scanpy's genes (Jaccard 1). The scale rows and budgets are on
  {doc}`02_budgets_and_acceptance`.
- **Related.** Workflow 1, the walk from counts to clusters that holds these methods to the reference chain, and its
  tutorial's contract: {doc}`02_budgets_and_acceptance`. Why these genes and components are the defaults, and what was
  tried against them: {doc}`34_first_analysis_defaults`. The Prepare row and its diagnostics:
  {doc}`12_rows_forms_and_diagnostics`. The matrix pass they read through: {doc}`07_matrix_pass`.

(compute-record-prepare)=
## The Prepare methods: QC metrics, QC flags, gene selection, PCA

### What it does now

Four methods of the family Prepare (`family: 'prepare'`) take a count matrix
to a latent space: `qc-metrics`, `qc-flags`, `highly-variable-genes` ("gene
selection") and `pca`, in that order in `METHODS`; a fifth, `normalize-total`
(size factors, after QC flags there), writes each cell's factor. Each is a method like
wave 0's ({ref}`compute-record-methods`); each but QC flags reads the
expression matrix as a pass ({ref}`compute-record-pass`). Their results go
under scanpy's keys and are validated against scanpy (or, where scanpy has no
function, against a transcription of the paper or of Single-cell Best
Practices) on planted and real data.

#### Ground the four share

- **Which matrix is read: the counts.** `app/utils/field-roles.js`
  `countsMatrix(matrices)` names the counts by name and content: a layer named
  as counts (`counts`, `raw_counts`, `raw`, a UMI layer, then any name with `counts`
  as a word), then `raw`, then `X`, each only when its stored values are
  counts. A layer named otherwise is never the counts. The method's Matrix
  option overrides it (`MATRIX_OPTION`). On a matrix that is not counts, the
  flavours that need counts are drawn disabled with "needs counts"
  (`methods/shared.js` `ruledOutWithoutCounts`, by the matrix a run reads:
  `candidates.js` `matrixRead`), Automatic reads the matrix as stored, and the
  status line says so.
- **Where the cells' totals come from** (one rule, `data/library-sizes.js`
  `totalsSourceOf`): the file's `uns['cellucid']['totalCounts']` field, then a
  field named like a total (`field-roles.js` `librarySizeFields`) that agrees
  with the matrix (`named-totals.js`), each only for the **mapped** matrix; any other matrix's totals are summed. A computed
  `total_counts` is never a library-size source (no feedback loop). A stored
  total is read from its obs field beside the matrix with no traversal; summed
  totals are a `matrix-totals` step in the chain.
- **The values a method computes from** are its flavour's: counts, the
  log-normalised counts (each cell scaled to the target by
  `fround(target / total)`, then `fround(log1p(y·f))`, the expression
  transform's arithmetic), Pearson residuals, or the stored values. The target
  is the session's Expression values target (10,000 or the median, frozen as a
  number, {ref}`compute-record-prepare-ui`), recorded in the recipe; a step
  records the expression domain as read only when its values normalise.
- **Values it cannot compute from.** A kernel's `ended(made)` answers what the
  run read that it cannot compute from (`kernels/counts.js` `notCountsOf`: read
  as counts, any entry that is not a whole number of 0 or more, or that a
  float32 rounds; read as stored, any that is not finite). The run is refused
  with them (`methods/shared.js` `notCountsSentence`, code `not-counts`) before
  anything is stored. The rule is in the kernel's closure; the sentence is not.
  `ended` sees the genes a method reads, and totals are summed over every gene,
  so `matrix-totals` itself refuses a value that is not finite
  (`matrix-not-finite`, `methods/shared.js` `TOTALS_REFUSALS`): the rest of the
  cell's genes are not its library, and no chain that takes the totals has
  another use for them.

#### QC metrics

`compute.qc-metrics` (program `qc-pass`) writes scanpy's
`pp.calculate_qc_metrics` columns in one read of the matrix. On the cells:
`total_counts`, `log1p_total_counts` (float32), `n_genes_by_counts` (int32),
`log1p_n_genes_by_counts` (float64), `pct_counts_in_top_<N>_genes` (float64,
one an N of `percent_top`: 20, 50, 100, 200, 500; default 20),
`total_counts_<f>`, `log1p_total_counts_<f>`, `pct_counts_<f>` (float32, one a
family of `qc_vars`: `mt`, `ribo`, `hb`; default all three). On the genes of
the axis read (`raw.var` for `raw.X`): `n_cells_by_counts` (int32),
`mean_counts`, `log1p_mean_counts`, `pct_dropout_by_counts` (float64),
`total_counts`, `log1p_total_counts` (float32). Every column is a final; the
name is the set form (a file that stores any key of the set gets every key
numbered together). The gene families are `GENE_FAMILIES` under scanpy's keys
(`QC_FAMILY_KEYS`), matched against the gene names the data mapping names on
the axis read (`candidates.js` `geneNamesColumn`: the axis it maps, and `raw.var`
beside `var` where that has the column too); a family's chip shows how many genes it matched. Diagnostics:
`distributions` (histograms of the log1p totals and genes) and the scatter of
totals against genes, coloured by each cell's mitochondrial share where that
family was asked (`counts-genes-mt`, Best Practices' quality plot), else plain
(`counts-genes`).

By cells, a grain unit makes every number of its rows, gene units make each
gene's; by genes, a row unit owns its cells' state across blocks. A row's
largest `max(percent_top)` values are kept in one bounded min-heap in both
forms (`pushLargest`) and summed the same way (`sumsOfLargest`: largest first,
then the row's implicit zeros, then negative values), so the order the entries
arrive in changes no bit. The per-cell state is gathered on the first worker
and placed at scope rows by one unit, which also takes the medians.

#### QC flags

`compute.qc-flags` (program `qc-flags`) writes `obs['outlier']`,
`obs['mt_outlier']` and `uns['outlier_thresholds']` by Single-cell Best
Practices' rule, read again on 2026-11-17 (its notebook of 2026-09-29):

- `outlier`: beyond `nmads` (5) median absolute deviations (unscaled), either
  side, of `log1p_total_counts`, `log1p_n_genes_by_counts` or
  `pct_counts_in_top_20_genes`;
- `mt_outlier`: beyond `mt_nmads` (3) deviations above the median of the logit
  of `(total_counts_mt + 1) / (total_counts + 2)`, **and** `pct_counts_mt >
  mt_percent` (8). `mt_nmads` null writes no mitochondrial flag.

The flags are plain booleans, as scanpy's, unless the program counted a cell
with no total (then a nullable boolean column, the cell holding no flag).
Thresholds are per group of `groupby` when `per_sample` (default true);
`groupby` left to Automatic is the sample field by its name (`field-roles.js`
`captureField`: the sample, the library, then the donor, where the analyses'
replicates are the donor first), else every cell together, which is what `per_sample` off
computes: the form's Samples then says "Automatic: every cell together", and a
result's "Computed from" table says the same of a labeling that read no field
(`define-method.js` `INPUT_KINDS[kind].none`, read by the form and by
`describe.js`); cells of no category are one more group. The recipe records
`per_sample` as the run takes it (`kernels/qc-flags.js` `resolve`: true only
where a sample field was read, `groupsRead(shape) !== null`), so the recipe, its
scanpy line ("# per "<field>", each group on its own", grouping by the field, only where groups were read)
and its recipe id say what was computed, and asked per sample on cells no
sample field groups it is the same result as per sample off, reused across the
switch. A metric whose MAD is 0 flags nothing in that group and says so
(`no_deviation`). The record holds `params`, `groups` and, for each metric,
float64 lists `median`, `mad`, `lower`, `upper`, `cells` (one entry a group and
a last one for the cells no group names). The flags read a QC metrics result:
left to Automatic the newest holding what they need, else the file's own
scanpy-named columns, else QC metrics computed first in the same run with the
newest result's options plus what is missing. In one run they read the metrics
where the run made them. No matrix is read: a changed threshold costs
milliseconds. Diagnostic: `thresholds` (the chosen group's histogram between
its bounds, the group with the most flags first). Which QC metrics role each
metric of the record is the values of is said in one place: the program says
the buffer each metric is of (`QC_FLAG_METRIC_BUFFERS`, read by its own
`metricValues`), the kernel the role each input is read from, and the kernel
exports the metric's role (`THRESHOLD_ROLES`), which the thresholds diagnostic
draws from (a missing column refuses with its name).

Each rule is held where it is made. A metric whose MAD is 0 flags nothing at
every layer: the validation runs the flags per sample on scanpy's metrics with
one sample's top-20 share held at one value in most of its cells and three cells
far from it (a constant group flags nothing with or without the guard, so only
values that differ under a deviation of 0 tell the guard apart), and holds the
program's guard (`qc-flags.js` `beyond`), the summary's `no_deviation`, the
method's notes (counted, never read word by word) and the diagnostic (no
reference line, one note in that group). The mitochondrial rule is the logit's
upper side and a strict cut on the share: two groups (a share of about 30 % and
about 2 %, a cut-off of 10 %) hold that a cell far under the first group's lower
bound with a share of 15 % is not flagged and that a cell above the second
group's upper bound whose share is exactly 10 % is not. Best Practices' own
float32 code may differ from the float64 rule only within 1e-6 of a cut, or
where its float32 cut is no number: the reference generator records, cell by
cell, each rule whose verdicts differ with the cell's distance from the float64
cut, and the cells whose values make a float32 cut no number; the validation
holds every difference to that, those cells to be exactly the cells with no
count, each flag's differing cells to the reference's count and each float64
verdict to the reference's flag. On the seeded matrix 14 cells differ on
`outlier`, all on the top-20 share, whose float32 median is no number because
of the one cell with no count.

#### Size factors

`normalize-total` (`methods/normalize-total.js`, `kernels/normalize-total.js`) stands for the factors of
`sc.pp.normalize_total(adata, target_sum=..., key_added=...)`: each cell's total over every gene (or over the genes kept)
divided by the target, float32, in `obs['size_factor']`. Three programs in one chain:

- `matrix-totals` (the totals every method that normalizes sums): each cell's float64 total in ascending gene order; a
  value that is not finite refuses the run (`matrix-not-finite`).
- `highly-expressed` (only with `exclude_highly_expressed`): one stream of two traversals. The first marks a gene whose
  count in some cell is above `max_fraction` times that cell's total; the second sums each cell's total over the genes
  not marked. It answers the count of genes left out.
- `size-factors`: one unit a grain, `float32(total / target)`, counting the cells of total 0 and of a total that is not
  a number.

The target is the Expression values target (`shape.target_sum`), so the recipe holds `target_sum` and the step reads the
`expression` domain: a new target puts the result out of date. scanpy's `target_sum=None` is a median of its own (of the
totals after the exclusion; on a dense matrix over the cells with a count only, on CSR over every cell), and the method
has no such option.

Differences from scanpy, each said in `differsFromReference`: the target; a matrix with a value that is not a number is
refused (scanpy's factor of that cell is NaN); a gene is compared with the float64 total (scanpy's CSR path compares
with float32 totals, so a gene within float32 rounding of the share can differ); only the factors are written (scanpy
also normalizes the matrix in place). The method writes no mask of the genes left out; it counts them.

#### Gene selection

`compute.highly-variable-genes` selects the genes that vary most in five
flavours, one row each of one table (`numerics/programs/hvg-flavors.js`
`HVG_FLAVORS`, at L0 because the kernel and both programs read it; it holds no
words): whether a flavour models counts (and is refused on a matrix of none),
what it reads of counts it does not model (normalised, or normalised and log1p),
whether values that are not counts are read back through `expm1`,
whether its model reads each cell's total over the genes kept, the pass's mode, its
dispersion rule, how its batches combine (averaged dispersions, the median of
places, the sum), whether it selects by cut-offs, the options it reads, the
statistic a candidate must have, the statistics it writes (and those it writes
with a batch key), the keys it orders genes by and what its summary adds. The
method's choices and which a matrix of no counts rules out, the options'
visibility, the outputs a recipe writes, `ranked`, the summary's and the
diagnostics' `when`s, the kernel's recipe and chain, and the programs' checks
and buffers are all read from the rows; a new flavour is a row, its maths in the
two programs, and its words (the method checks at load that every row has words
and that every option and statistic a row names is declared). Automatic becomes
a flavour in one place, `flavorOf(asked, {holdsCounts, nTop})`: the binomial
deviance when the matrix read holds counts and a number of genes is asked, else
seurat (values that are not counts, values not known, or a selection by
cut-offs). The kernel's `resolve` calls it, and so do the form's `when`s with
the counts of the matrix the form says the record reads, so Automatic shows the
options of the flavour it will be; a recipe never holds `auto`, and the method's
`code` and `reference` read a recipe and refuse a flavour that is no row. The
five: `deviance` (the default on counts: Townes et al. 2019, as Best
Practices advises, 4,000 genes), `pearson_residuals` (Lause, Berens and Kobak
2021), `seurat_v3` (Stuart et al. 2019), `seurat` and `cell_ranger`. On a
matrix that is not counts the default is `seurat` on the stored values. It
writes `var['highly_variable']`, the flavour's statistics under scanpy's names
(`means`, `dispersions`, `dispersions_norm`, `variances`, `variances_norm`,
`residual_variances`, `highly_variable_rank`, `binomial_deviance`; with a batch
key `highly_variable_nbatches` and, for seurat, cell_ranger and Pearson,
`highly_variable_intersection`) and `uns['hvg'] = {flavor}`. A run under keys
an earlier result holds replaces that result whole (the earlier flavour's
columns do not stay beside the new ones). It lands as the mapping's highly
variable genes when the mapping names none on that gene axis.

The chain: a `matrix-totals` step where normalised counts have no stored total,
then `hvg-pass` over every gene, then `hvg-select`. `hvg-pass` reads every
gene's moments in each batch on its first traversal, and marks the genes in at
least `min_cells` cells (`kept`); everything after reads those genes only.
seurat_v3: it fits the loess (log10 variance on log10 mean, dloess's direct
surface, in units of 1,024 points) and each gene's clip, and a second traversal
sums the clipped values. Pearson residuals and the deviance: a second traversal
sums each cell's total over the genes kept (by cells a grain's rows at once; by
genes each row unit its own rows, folded whole for the gene units); between
traversals come Pearson's residuals of the cells with no count over each batch's
distinct totals, or the deviance's log shares and its table of the counts'
logarithms; a third traversal sums the residual corrections or the deviance terms. The recipe says those totals are of
the genes kept (`totals: {source: 'kept'}`). `hvg-select` finishes each flavour per batch,
combines the batches, orders the genes as scanpy sorts them and takes exactly
the number asked among the candidates (genes in at least `min_cells` cells,
default 20), writing the selected positions a later step reads. A candidate is
a gene in enough cells with its flavour's statistic (by cut-offs, with a mean).
**Least cells of a gene** (`min_cells`) is, for every flavour, scanpy's
`filter_genes(min_cells=…)` before its call: the loess, the bins, the models'
totals and every batch's places are of the genes kept, so with no batch key the
rank of seurat_v3 and Pearson residuals marks exactly the genes selected (in
batches it marks, as scanpy's does, every gene some batch ranks among those
asked, more than are selected), and a gene left out has no statistic (no rank,
no batch that selects it). A run's columns of the genes kept have the bits of
the run on those genes alone. The scanpy lines run `filter_genes` on the matrix
read, the call on a copy of the genes kept and put every column back at the
genes' places; scry's take the genes in enough cells of `sce`. Genes the
flavour's keys leave equal keep the file's order, as scanpy's stable sort
leaves them; but with batches its seurat and cell_ranger group by gene name
first, so there scanpy takes the first by name.
**Values that are not counts.** seurat reads them back through `expm1`, as
scanpy does, by the base the data mapping reads the matrix in: the one a person
set, else the one its values show, else the file's `uns['log1p']`, else e
(`log_base`; a line sets `uns['log1p']` where the base is not e, so scanpy
reads the same one). Values known not to be log1p it reads as stored: the step
is there to bring logged values back to normalised ones, and these are. The
recipe then holds no `log_base`, the sentence says so, and the lines log the
matrix first, which gives scanpy the same genes. What is known is the rule the
fold change of an analysis asks too (`data/data-mapping-candidates.js`
`matrixLog1p`, of `data/data-mapping.js` `readingOfLog1p`), which tells *not
log1p* from *not known*. *Not known* are values below 0 with nothing recorded: a
fold change undoes no log1p of them, and seurat takes them through `expm1`, as
scanpy does, and its note counts them. A value that passes float32's largest once read back is
no log1p: of a gene in enough cells, in a batch, the pass refuses it
(`log1p-overflow`), where scanpy's bins fail on the infinity. The result's note says the values were read back, and how many
are below 0. cell_ranger reads them as stored, as scanpy does.
A variance needs two cells, so a batch of one cell is left out for every
flavour, and with no batch used (batched, or a scope of one cell) no gene has
its statistic and none is selected, which the run says; `batches` and
`batches_left_out` are in every summary (with no batch key every cell is one
batch). seurat and cell_ranger on a matrix of no counts leave a value that is not
finite out of its gene's numbers and count it (`non_finite`, said with QC
metrics' sentence, `methods/shared.js` `nonFiniteSentence`). cell_ranger reads
no number of bins (it bins by the means' percentiles); seurat_v3 with batches
orders by its rank, then the batches, as scanpy sorts and as its `ranked` says;
cut-offs keep scanpy's rule (a gene whose normalised dispersion is no number
meets cut-offs as `nan_to_num` makes it). Diagnostics: the flavour's statistic
against the mean (`dispersions`, `variances`, `residuals`) or each gene's
deviance, selected and not apart, each declaring the axes it draws
({ref}`compute-record-prepare-ui`).

#### PCA

`compute.pca` computes the principal components of the selected genes as
scanpy's `pp.pca` and writes `obsm['X_pca']` (float32, cells × k, NaN outside
the scope), `varm['PCs']` (float32, every gene of the axis × k, 0 for a gene
outside the selection) and `uns['pca']` (`params` with `zero_center`,
`use_highly_variable`, `mask_var` and `layer` where a layer was read;
`variance` and `variance_ratio`; `mean`, each selected gene's mean the values
were centred by, when centred, and `std`, the standard deviation they were
divided by, when scaled: float32, one a gene of the axis, NaN outside the
selection). All three are intermediates. `X_pca` is a
latent the mapping can name and a layout candidate, as a stored one is; it
lands as the mapping's latent space when the mapping names none. Neighbors'
latent input makes PCA when the dataset has no latent space, and PCA's mask
input makes a gene selection when there is none: on a file with no embedding a
UMAP plans gene selection → PCA → neighbors → UMAP in one run.

scanpy's record keeps neither `mean` nor `std`; Cellucid's keeps them so
that other cells (a query mapped onto this reference,
{ref}`compute-record-reference-mapping`) are put on the same components by the
numbers these were made with, not by numbers computed again from a matrix that
may have changed. `std` is the divisor itself: the gene's ddof-1 standard
deviation, and 1 for a gene that never varies, as `pp.scale` divides it (a
gene of spread 0 is left as it is), so a projection divides by what the
components did. `mean` is kept only when the values were centred and `std`
only when they were scaled: a record holds the numbers its components were
made with and no other.

The program `pca-krylov` is randomized block Krylov iteration (Halko,
Martinsson and Tropp 2011; Musco and Musco 2015) on `C = X̃ᵀX̃`, the mean taken
out two-sided and implicitly (`X̃B = XB − 1(μᵀB)`, `X̃ᵀỸ = XᵀỸ − μ(1ᵀỸ)`), the
matrix read as a stream and never copied or centred in memory:

- **values** `log1p` (the default on counts), `pearson_residuals` (each cell's
  total over every gene, each gene's over the scope, `theta`, `clip`
  defaulting to √n) or `stored`; optionally not centred (scikit-learn's
  `TruncatedSVD`) and optionally scaled (`x / σ_g`, ddof 1, a σ of 0 kept at
  1), the scaling applied to the basis so the kernels are the same;
- **steps**: each gene's moments and the entries' kinds in the first
  traversal; a start block of Rademacher draws by var position and column, so a
  gene keeps its draws when the selection changes; `q + 1` products, each
  followed by two block Gram–Schmidt passes and two QRs (a column dead below
  `2^−30` of its norm before); Rayleigh–Ritz on the live columns (`tred2` /
  `tql2`); the loadings `V = QW` with scikit-learn ≥ 1.5's sign (the gene of
  largest |loading| positive); one more traversal for the scores;
- **work in scratch**: the start block's orthonormalisation and each product's
  two QR decompositions work in one scratch buffer, `qr` (`householderQrWorkLength(G, l)`),
  the start's Rademacher draws laid where their block is answered; the by-genes
  reader of a product's second traversal keeps its per-gene cursors in the
  scratch `cursor`; the Rayleigh–Ritz eigen problem works in `eigen`
  (`symmetricEigenWorkLength(m)`) and `columns`, named by its phase alone, so
  counted on one member. No phase of PCA makes an array of its own
  ({ref}`compute-record-engine`). On a resident run that keeps nothing each log1p value
  is made once, in place (`values`), and on handed-over buffers the product's second
  traversal folds through the row units that own Ỹ;
- **the first traversal of the products is kept** (`keep` by genes, `keepRows` by
  cells, `pass/tiles.js`), and the
  products and the scores read it there (`keptCells`, `keptGenes`): a piece is a run
  of at most 64 genes in one row unit's rows (at most 512 of them), so that the rows
  of `Y` it touches stay in a core's own cache while all its genes are read. An entry
  is a byte: how many rows were passed over (0 to 14) and the place of its value in
  its cell's table of fifteen; a value that is not there follows in four bytes. The
  value kept is the one the product takes (log1p made once), and of a Pearson
  residual the count. Blocks that found no room are read again on each traversal,
  after those kept, so each sum has the same terms in the same order; the first
  product takes them in the first traversal, beside the moments (unless genes are
  scaled), so what finds no room asks for no traversal of its own;
- **a block of cells is turned as it is kept**: the entries of each row unit's rows are
  laid by gene, a run of genes at a time, into the same pieces, so the
  products are one code for both ways of storing. The sums that a block of genes ends
  in the middle of are the row unit's all the same. The products then go through the
  cells a turn of 64 row units at a time (`TURN_UNITS`: `keptCells`, `centre`,
  `groupFold`, `keptGenes`, then the next turn; for the scores `keptCells` and
  `keptScores`), so the rows of `Y` are held of one turn, 16 MB of sixty columns, and
  not of every cell; the sums run through the turns in the order of the cells, so the
  bits are those of one turn. A worker owns a run of row units of every turn, so the
  rows of a block are several workers' to turn; a block of more rows than a turn makes
  the turn as long as itself, since a unit reads one run of a block's rows. A matrix stored by cells is kept
  whole or not at all (`whole`, `numerics/program.js` `keptOf`): read again, its blocks
  go through `rows` and `gsum`, whose cost is a search of every row by every run of
  genes, and a share of the products in tiles does not repay the room it takes from
  the reader. Where the entries turn out larger than expected, what found no room is
  read again;
- **what is kept is multiplied by WebAssembly kernels**
  (`scripts/wasm-numerics/tiles.c`): one reads a gene of a piece into a list of rows
  and values, one adds the list to the rows of `Y`, one gathers it from them, four
  entries in one turn, in the entries' order. A unit holds its piece, its rows of `Y`,
  its cells' tables and one gene's row in the kernels' memory
  ({ref}`compute-record-engine`). A tile of the second product takes as many runs of
  genes as give a unit about 2^10 entries, since each tile brings the unit's rows of
  `Y` in. The work it states counts that beside the multiplications: a gene's list in
  a unit as 1,000 of them, a number of `Y` brought in as 4. Without the two, one rate
  would be off by up to 5 between 2 % and 40 % stored;
- **entries four at a time** (`numerics/linalg/entry-products.js`): a run's entries
  wait in the unit's own numbers and are added four in one turn of the loop over
  the columns, in the entries' order, so every sum is the bits of one after
  another;
- **sizes** (`krylovSizes`, recorded): `k = min(n_comps, n − 1, G − 1)`,
  `l = min(k + 10, G)`, `q = 10`. The kernel refuses fewer than two cells or
  genes first (`too-small`); `krylovSizes` throws a `TypeError` that names the
  call and no words (a broken invariant, in PCA's kept code). Traversals by cells `q + 3` (13), by genes
  `2(q + 1) + 1` (23), one more by genes when scaled, and one where the whole
  matrix is kept, plus the chain's totals step where the values normalise. The
  rank is the components whose eigenvalue is above `2^−30` of the first; those
  past it are zero.
- Pearson residuals' cells of no entry are summed by distinct totals
  (`R = D + Z0`: `H_t = Σ_g r0(t·p_g)·M_g`), `r0` evaluated where it is used.

The summary answers the cells, genes, components, the components that vary
(`rank`), the variance explained, the first component's share, the elbow (the
component furthest below the chord of the scree, both axes on [0, 1]), the cells
left out (no total) and `variance_ratio`, so an agent reads the scree through
`compute.result`. A kernel's `reads` brings the loadings (genes × k), variance
and ratio into the page once its steps ran; the page places the loadings at
their var positions as float32. Diagnostic: `variance` (variance ratio bars, the
cumulative line, the elbow, and the columns a neighbor graph of this PCA read).

The elbow is told as a fact of the curve and never as a number of components to
keep: neighbors on its components alone lose cell types ({doc}`34_first_analysis_defaults`),
and Germain et al. (2020), who tested the same rule, advise against it. So the note of
PCA and ComBat (`components.js` `componentNotes`) says that smaller cell types
often need the later components, and Neighbors reads every column unless **Columns
used** says otherwise.

#### The median target of the expression values

The Expression values setting (Session › Data mapping › Expression values)
has a third part, the **target**: the total normalizing scales each cell to,
`{rule: 'fixed', sum: 10000, cells: null}` (the default, scanpy's usual
`target_sum=1e4`) or `{rule: 'median', sum, cells}`, the median of the cells'
totals taken once when the person (or an agent, through
`expression.transform.set` version 3, `{target: 'median'}`) chooses it, and
frozen as that number with the count of cells it was taken over. The
`expression` domain's value is `{normalize, log1p, target}`.

- **Where the median is taken** (`app/state/managers/expression-values.js`
  `_medianSource`), the first that applies: the obs field of totals the
  transform reads, over **every cell of the file** through the reader's
  `fillObsValues` with no scope (on a subsample it is still the file's median);
  else a computed QC metrics `total_counts` of the mapped matrix over more cells
  than the transform's totals reach; else the transform's own totals over the
  open cells (the one pass the shown values use, priced and asked for as heavy
  work). The values are the finite totals above 0; with none, the choice is
  refused ("No cell has a total count above 0").
- **Frozen.** A growing opening, genes read for more cells, a cell-order change
  and a modality switch keep the number. A restore, a history move, Undo and
  Redo put the saved number back onto any subsample. Only choosing "To the
  median" again takes it anew (Retake, shown when a median taken now would be
  over more cells). A replay re-dispatches `{target: 'median'}`, so another
  dataset gets its own median. The choice is held while Normalize is off.
- **Keys and words.** `transformKey` is `normalized@<sum>` /
  `normalized-log1p@<sum>` at any total other than 10,000; the fixed keys are
  unchanged, and a median of exactly 10,000 shares them. Every cache keyed by
  the key tells two targets apart. A result keeps `raw-mixed` where values as
  stored are not of one kind in the dataset's samples
  (`data/expression-words.js`). `transformWords` → "Normalized to the median
  (2,471.5) · log1p". A method's scanpy line writes the frozen number
  (`sc.pp.normalize_total(adata, target_sum=2471.5)`): scanpy's own
  `target_sum=None` takes the median of the cells it is handed, which differs by
  layout.
- **Library sizes.** One function, `DataState.libraryTotalCandidates()`, gives the
  obs fields that may hold a matrix's totals (continuous, the file's, neither a
  person's own nor a computed column); the state's source line, the data layer's
  run sizes and stored totals, and Compute's resolve call it. A median of a
  computed total is a frozen number, not a library size.
- **Compute reads the target part only**: the `expression` domain gives a
  `compute.*` step the part `{part: 'target'}` (`value.target.sum`), and the
  resolver records the domain as read only when a plan's values normalise. Turning
  normalize or log1p on or off leaves a Prepare result up to date; another
  target makes it out of date.
- **The packages** read and check the target (fixed exactly 10,000 with no
  cells; a median above 0 over a whole number of cells from 1) and record it in
  the apply's provenance; the history model gains `ExpressionTarget` (version 3).
- **In the history's text.** `expression.transform.set` answers the value it
  set (`state/domains/expression.js` `transformOutcome`: `normalize`, `log1p`,
  `target`, and for a median `target_sum` and `target_cells`, with `shown`), and
  its label is said from that outcome by the function the domain's history line
  uses (`transformLineWords`): "Expression values: normalized to the median
  (2,471.5, of 40,000 cells) · log1p"; a median chosen while the values are not
  normalized is said too, and the fixed target as "normalized to 10,000".
  Python's and R's methods text read the label, so all three name the number.
- **The total's source** is the output a method declares as each cell's total
  of the matrix read, or of one it makes (`cellTotals`, `computedTotalsOf`), not a method's name: a
  result of a method the registry does not list declares none.

#### References and fixtures

- **One reference environment** for every offline generator of the Prepare
  methods: `.environments/compute-references/venv`, built by
  `.environments/bootstrap.sh compute-references` from one lock,
  `cellucid/scripts/compute-references.lock`: the whole `pip freeze` (56
  packages, CPython 3.12.13) of `scanpy==1.11.5 anndata==0.12.19
  scikit-misc==0.5.2 scipy==1.16.3 scikit-learn==1.9.0 statsmodels==0.14.6
  pandas==2.3.3 umap-learn==0.5.12 pynndescent==0.6.0 openTSNE==1.0.4
  scikit-image==0.25.2` with numpy, h5py, mudata and networkx, installed
  `--no-deps` then `pip check`. It is never used at test time; each generator
  has `--check`.
- **One platform for the references of third-party numerics**: these
  generators' and every other Compute family's (25 Python and 3 R, from
  scanpy to miloR) are written and checked only on the maintainers' image with
  the locked reference layers, on an AMD EPYC 9745 node (`amd_epyc_9745`),
  one thread for every library; the maintainers run them there, and
  `scripts/lib/reference_platform.py` stops a generator anywhere else, saying
  so (Decisions, 2026-12-20).
- **A reference made from a store is that store's**: a generator that reads
  one of cellucid-datasets' stores finds it through `reference_platform.store()`,
  which names the store and its catalog version on every run, and the stores
  are rebuilt before the references that read them are regenerated.
- **One counts model** (`scripts/generate-counts-fixtures.py`): six types with
  disjoint markers (log2 fold 2 to 3), log-normal libraries, Gamma–Poisson
  counts (θ = 10), real mitochondrial, ribosomal and haemoglobin symbols, 2 %
  dying cells, ambient counts and near-empty droplets, one gene with no count
  and one with exactly 1 everywhere. It writes `tests/fixtures/compute/synthetic-counts.h5`
  (a Cell Ranger 3+ matrix, 3,000 barcodes × 2,000 genes, written by the
  formats corpus's own Cell Ranger writer and read back with `sc.read_10x_h5`)
  with its truth and the reference chain run on it, and
  `tests/browser/fixtures/compute-counts.h5ad` (600 × 300, three samples) with
  three variants: `-first-class` (scanpy's stored twin of each Prepare
  structure), `-raw` (counts in `raw`, log-normalised values in `X`) and
  `-log1p` (a matrix that is not counts).
- **The references of the methods**: `scripts/generate-prepare-fixtures.py`
  (QC metrics by scanpy, QC flags by the Best Practices rule in float64, gene
  selection's five flavours by scanpy, dloess's direct fit and the binomial
  deviance in two algebras) → `tests/fixtures/compute/prepare-reference.json`;
  `scripts/generate-pca-reference.py` (scanpy's ARPACK on Pancreas and the
  synthetic counts: log1p, not centred, scaled, Pearson residuals) →
  `tests/fixtures/compute/pca-reference/`.
- **The real PBMC.** The sample catalog's sixth sample, `pbmc10k`: 10x Genomics'
  "10k PBMCs from a Healthy Donor (v3 chemistry)" filtered matrix (Cell Ranger
  3.0.0; 11,769 cells × 33,538 genes; 24,825,783 entries; CC BY 4.0, the
  licence confirmed by the owner), published in cellucid-datasets byte for byte
  as 10x serves it, fetched by a pinned build record (URL, bytes, SHA-256),
  opening to the empty view on the names basis ({ref}`compute-record-no-embedding`).
  `scripts/generate-pbmc-reference.py` writes the reference chain on it
  (`tests/fixtures/compute/pbmc10k-reference.json`), on scikit-learn's exact
  neighbours: above 4,096 cells scanpy takes pynndescent's approximate ones,
  whose lists follow its search's draws, so `--check` did not reproduce the
  file. It does now, byte for byte.

(compute-record-no-embedding)=
#### Opening a file with no embedding

A file whose `obsm` holds nothing Cellucid can draw (a 10x Cell Ranger `.h5` on
its own, a Loom file, a MatrixMarket folder with no projection, a Seurat object
with no reduction, a SingleCellExperiment or SummarizedExperiment with no
`reducedDim`, an AnnData or MuData with an empty `obsm`) opens like any other:
its cells, fields, genes and matrices, an empty view that points to Compute,
and every part of the app that needs no positions. Python's `prepare()` and
R's `cellucid_prepare()` write such a dataset, and `cellucid serve`,
`serve_anndata`, `show_anndata`, `cellucid_view()` and `cellucid_serve()` serve
it.

- **No refusal is left.** The reader's refusal of an opening "to be drawn", the
  10x `.h5` and Loom views', the R object and MatrixMarket transcoders' (the
  latter from a table's first lines, before its lists were read), the remote
  host's refusal of a 10x `.h5` and the adapter's "nothing to plot" are gone,
  with their sentences, the `drawn` option and the early table probe. The two
  Python refusals of a served Loom or `.h5` without an embedding are gone too.
- **The identity's embeddings record keeps its shape**: with no embedding it is
  exactly `{items: {}, defaults: {}, default_dimension: null}`
  (`data/data-source.js` `validateIdentityEmbeddings`); anything between is
  refused as before. The dimension manager registers no layout for it,
  `getDefaultDimension()` is null, `setViewLayout('live', null)` is allowed (a
  kept view always shows a layout).
- **The data mapping may enable nothing.** `enabled: []` with every default null
  is valid; an enabled embedding with no default is refused `mapping-no-default`; a
  default with nothing enabled `mapping-default-not-enabled`. `mappingReport(mapping)`
  lists the facts of a valid mapping a person or an agent is told; one today,
  `'no_embedding'`, which nothing refuses on. The shared conformance fixture is
  version 10, and Python (`data_mapping.py`, `mapping_report`) and R
  (`R/data-mapping.R`, `.data_mapping_report`) run every case of it.
  `mapping.set` is version 2 (an empty `embeddings.enabled` allowed).
- **Advice is a function of what was opened**, computed once by the reader
  worker with the opening: `views/refusal.js` `embeddingHintOf({format,
  fromLink, matrixPath})` (10x `.h5`: the `outs/` folder beside it, or download
  it first from a link; an `outs/` folder without projections: run with
  `--nosecondary`; a Cell Ranger MatrixMarket matrix: its `outs/` folder; a Loom
  file: where Loom keeps one; anything else: null). `adapter.noEmbeddingNotes()`
  answers `{hint, detail}`, the detail listing what the file's `obsm` holds
  (`noEmbeddingDetail`: "obsm holds: X_df (table), spatial (2 × 2, not
  representable as float32 at cell 1)."). Both are null for a file that stores
  an embedding whose mapping was emptied.
- **The scene without positions** (`rendering/viewer.js`). The live cells are
  published with `positions`, `layoutKey` and `dimensionLevel` null together or
  none of them. One gate, `liveShowsLayout()`, decides whether the renderer holds
  the live cells. Without a layout the renderer, its spatial trees, its levels of
  detail and its GPU stores hold no point; colors, transparency, the cell
  priority and the highlight are validated against the viewer's `pointCount` and
  kept in the viewer; picking answers null; the frame loop draws the background
  only (it still resolves the presented layout, so what stands over the plot
  follows the sidebar). `updatePositions(positions, dimension, layoutKey)` from no
  layout is the first layout, loading the renderer with the kept arrays and the
  dimension's default framing; `clearPositions()` goes back.
- **The state.** `initScene({positions, pointCount}, obs)` takes the cell count;
  `getViewDimensionLevel` is null exactly when a view shows no layout (only the
  live view can); `clearViewRepresentation('live')` retires every kept view and
  takes the live view to no layout; both directions emit
  `view:representation-changed`.
- **One rule moves the views**: `mapping-manager.js` `planRepresentationMoves`.
  A view with no layout moves to the opening the next mapping names; when a
  view's layout leaves and the next mapping names no default, the live view goes
  to no layout and every kept view is retired (carried out last, after the
  groups have committed). Every change of the embeddings goes through
  `applyDataMapping`, so this one rule covers Compute's landing of a first
  embedding, a notebook's `embedding.push`, an agent's `mapping.set`, the panel,
  a restore of the mapping, and Remove or Undo of the only embedding (which
  returns to the empty view).
- **The empty view** (`app/ui/modules/empty-view.js`, its words in
  `app/compute/no-embedding.js`): one line, "No map yet · Make a UMAP (i)",
  centred in the viewer's presented area, shown exactly while a dataset is open
  and the live view has no layout; the canvas is named "View 1: no map
  yet". Make a UMAP opens Neighbors and embeddings at UMAP with the keyboard on
  Run, its line naming the chain and the time; it runs nothing. Where the file
  stores coordinates that are not on (`storedEmbeddingToShow` in
  `data/data-mapping-candidates.js`), the line reads "No map on · Show
  coords · Make a UMAP (i)": what the file opens on when its mapping was emptied,
  else the best data frame or array of named columns by the ranked names of the
  best guess. A table is never drawn unasked, and one wider than a view is
  offered only by a name that says it is an embedding. The (i) carries
  the hint and the detail.
- **One availability rule for what needs positions**
  (`app/dataset/positions-availability.js`). Positions are missing for one of two
  reasons, and each has its own words and its own way on: no cells at all (no
  dataset is open: "Open a dataset to keep views.", refused as "No dataset is
  open. Open one in Session › Open data to keep a view.") or cells that no view
  places (a dataset with no embedding shown: "No view shows an embedding yet:
  compute one in Analysis › Compute › Neighbors and embeddings to keep
  views."). `positionsOf({cells, layout})` decides the state, in that order
  (without cells there is nothing to compute an embedding of);
  `positionsUnavailableReason(positions, purpose)` gives a control's title and
  `positionsRefusal(positions, purpose)` an action's refusal, always with
  `code: 'no-positions'` (kind `unavailable`). The coordinator decides the state once
  (`ui-coordinator.js` `publishPositions`, from the runtime's cells, told at each
  runtime publication, and the live view's layout, told at each dataset
  publication and each change of the live layout) and tells every part that
  needs it through one method, `setPositions`: Keep view, figure export, the
  Select mode switches (Select mode is left when the positions go), the camera
  path (Save position off, a playing path stopped) and the empty view (shown
  exactly in the "no embedding" state). The parts that act on request read the
  same rule with their own facts: `camera.reset`, the dimension keys and
  `view.embedding.default`/`cycle`, the edges toggle, `view.picture`,
  `camera.framing` and `vector_field.summary`. Select mode with no dataset is
  off with "Open a dataset to select cells on the plot.", as every other control
  that needs positions is, rather than a switch that turns on and does nothing;
  the highlight tools and their gestures' notices are unchanged. The empty view's
  words are said once, by `empty-view.js` from `no-embedding.js`; the tips'
  table keys the empty view's tip by `NO_EMBEDDING_TIP` and its body names the
  place by `EMBEDDING_PLACE`, which `noEmbeddingTo` uses. The spatial subsample
  method keeps its own reason ("needs an embedding to thin"): it depends on the
  embeddings the data mapping enables, not on the live view.
- **The reads.** `dataset.summary` gains `mapping_notes`; the views domain
  records `embedding: null` for a live view with no layout; the viewer
  protocol's `ready` carries `dimensions: null` (a value widened, the document's
  schema unchanged), which Python (`jupyter/_wire.py`) and R
  (`R/viewer-protocol.R`) accept.
- **A session on the names basis.** When the data mapping enables no embedding
  the file stores (the empty view, or only computed embeddings), the dataset
  fingerprint's cell order is `{embedding: null, dimension: null, digest}`, the
  digest taken over the open cells' obs names as stored
  (`data/cell-order-digest.js`): each cell's four little-endian words are its
  original position, `nameHash`, 0 and 0, under the embedding digest's two
  seeds; `nameHash` is MurmurHash3 x86_32 of the name's UTF-8 bytes under seed 0.
  The reader worker computes it (`reader/names.js` `readCellOrderNameDigest`),
  reading the names in steps of 262,144 rows, folding as they arrive and keeping
  only the digest for the opening's cells. The route is the adapter's
  `obs_names` beside `obsm/{i}/{cols}`. A names mismatch has its own refusal ("the
  cell names differ … listed in a different order, or they were renamed").
  Python and R compute the same digest (vectorised by byte length in numpy; by
  16-bit halves in R) and check it when they apply a session.
- **The packages write it.** `embeddings` is optional in `prepare()` and
  `cellucid_prepare()`; such a store is written with an empty `obsm` and the
  writer says once "Written with no embedding: Cellucid opens it with nothing
  drawn and computes one on request." The cells come from the first component
  that names them (the embeddings, `obs`, the expression matrix, then the object
  given), and every later one must agree, a refusal naming both by what they
  are ("obs has 40 rows, but embedding 'X_umap' has 41."). `latent_key` and
  `embedding_defaults` are refused when there is no embedding.
- **The catalog's attribution keys**: a `datasets.json` entry may carry
  `citation: {text, url?}` and `license`; they attribute a file that states no
  citation of its own (a raw 10x `.h5`), shown as the provider citation in one
  line; a file's own citation wins. A catalog entry's `name` names a file that
  names itself nowhere (before, the file name was shown). The PBMC sample's
  starting view is the empty view on the names basis.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | Gene selection is one method with a flavour option (deviance, Pearson residuals, seurat_v3, seurat, cell_ranger) | One method's keys, form and help; a run under the same key replaces the whole earlier selection | One method a flavour; a mix of two flavours' columns |
| 2026-11-16 | QC is two chained methods: QC metrics (the pass) and QC flags (from the metrics, no matrix read) | A changed threshold never reads the matrix again | One method that reads the matrix for every threshold |
| 2026-11-16 | Defaults follow Single-cell Best Practices where it and scanpy differ: deviance with 4,000 genes on counts; unscaled MADs, 5 on the three QC metrics and the mitochondrial rule as the chapter states it; PCA not scaled; flags per sample | The owner's rule that Best Practices usually wins over scanpy's defaults. Measured since against other choices: {doc}`34_first_analysis_defaults` | scanpy's defaults everywhere |
| 2026-11-16 | PCA is randomized block Krylov with implicit centring, 50 components, on the selected genes' log-normalised values | Against ARPACK, block Krylov reached a subspace overlap of 1.00000 and a 15-neighbour graph agreeing 0.998 to 1.000, where power iteration reached 0.84 to 0.88; no copy of the matrix is written | Power iteration (the plan's first wording); a copy of the centred matrix |
| 2026-11-17 | Ten Krylov steps | The smallest q that meets every bar on the validation's datasets: eight steps (enough on Suo and the PBMC with 4,000 genes) fails on Pancreas and the synthetic file, whose flat spectral tail is the hard case; an independent prototype gives the same numbers there, so the shortfall is the method's. It costs two traversals by cells and four by genes over eight | q = 8 |
| 2026-12-23 | The deviance looks up the logarithm of a count, and of a cell's other counts, in a table of the whole numbers under 65,536 that each run makes; past it the logarithm is computed (`hvg-pass.js` `countLogs`, `logOfCount`) | Its terms are Σ y·log y and Σ (n − y)·log(n − y) over every entry, two det-math logarithms an entry, two thirds of the pass's time on it. Both arguments are whole (a value that is no count ends the run before), so the table's entries are the same numbers and no bit changes. 512 KB lie in a worker's own cache; most cells of a droplet file hold fewer counts (Measurements) | A table of the counts under 256 with a logarithm a cell for a count of 1: as fast only where most counts are 1; a cheaper logarithm with other bits |
| 2026-12-22 | A product adds a run's entries four at a time: many rows into one (`gatherFour`: by cells `rows`, by genes `genes`), or one row into many (`scatterFour`: by genes `cells`, the scores); by cells `gsum` and the one traversal of the scores add one at a time | One at a time, most of a turn is counting it and reading and writing the sums. The order of the terms is the entries', so no bit changes. `gsum`'s rows lie apart in memory, and four at a time gained 4 % on one thread | One entry at a time; WebAssembly with SIMD (a third of the time in a prototype, the same bits): a WebAssembly program reads no stream today |
| 2026-12-23 | By genes PCA keeps the matrix itself in its first traversal, a byte an entry and four more for a rare value, cut in tiles of a run of genes and a row unit, given room for the most it can take | The products of a large matrix waited for memory and for the reader: a gene's entries touch every row of `Y`, which leaves the cache before the next gene. In tiles the rows stay in a core's own cache, and what is kept is not unpacked, posted or read again | The reader's packed blocks (3 bytes a count, unpacked and posted on every traversal); one bit a cell and gene (as fast, 12.5 bytes an entry at 1 %) |
| 2026-12-23 | By cells PCA turns each block once, as it keeps it, into the tiles a block of genes gives | Most files are stored by cells. Every run of genes searched every row anew in each of eleven products, one or two entries at a time: half the time of PCA of 841,922 cells, which tiles for a file stored by genes left as it was | Tiles of rows for one product and turned ones for the other (twice the memory); turning in the reader (one thread, and the entries posted again) |
| 2026-12-24 | By cells the products of what is kept go through the cells in turns of 64 row units, one turn's rows of `Y` held | The rows of every cell at once took 404 MB for 841,922 cells, more than the entries of 2,000 genes themselves, where the reader's blocks had needed 9 MB. A block of cells also lay in one worker's rows, or two's, and the others waited while it was turned | Every cell's rows held (0.5 GB more than before at the peak); turns of 128 and of 256 units (as fast on shared memory; handed over a block's rows are fewer workers' to turn, and PCA of 219,731 cells took a twentieth longer at 128) |
| 2026-12-23 | The kept entries are multiplied by WebAssembly kernels on a memory of each worker's own, a tile copied in at a time | The run's arena stays JavaScript's: of any size, owned by units, on both transports, one way in three engines | A WebAssembly program, whose arena holds everything and owns nothing; JavaScript loops, two to three times slower in tiles |
| 2026-11-17 | The sign rule is scikit-learn ≥ 1.5's, by the gene loadings | scanpy's results carry it | Signs by the scores |
| 2026-11-17 | Automatic values: log-normalised on a matrix the probe says holds counts, as stored on any other | Automatic should not choose a refusal | Log-normalising an unknown matrix |
| 2026-11-17 | The size factors are no field of their own | scanpy writes no key for them; the totals are QC metrics' `total_counts` | A Cellucid key |
| 2026-12-10 | Size factors are a method of their own (`normalize-total`): each cell's total over the Expression values target, written to `obs['size_factor']` (float32), never a normalized layer. This replaces the row of 2026-11-17 above, whose reason was wrong | scanpy keeps the factors under `key_added`, and a scanpy function that writes `obs` is wanted unless it is excluded; a factor is what a model that takes size factors reads, and coloring by it shows the cells sequenced deeper | A normalized layer (a cells × genes array, which no result stores); QC metrics' totals as the factors (another target, and no exclusion) |
| 2026-12-10 | Their target is the Expression values target, with no `target_sum` option | One target for every normalizing method and for the values shown, frozen when chosen; the recipe holds it and the step goes out of date when it changes | scanpy's own median as an option (a second median, of other cells) |
| 2026-12-10 | The highly expressed genes are found in one stream of two traversals, after the totals | The mark needs every cell's total before the first gene can be judged; a second stream would read the matrix once more | Marking within `matrix-totals`; a largest share a gene kept and compared afterwards (a division on every entry) |
| 2026-12-10 | Size factors always sum the matrix, never a stored totals column | scanpy's definition is the matrix's sum; a stored `total_counts` may be of another matrix or other cells | QC metrics' totals reused |
| 2026-12-10 | Their lines call scanpy as it keeps the factors (`key_added=`), which also normalizes the matrix read | The line is the reference's own call; that the method writes no layer is said as a difference | `inplace=False` and an assignment (no `key_added`, the argument the name option stands for) |
| 2026-12-10 | `tl.marker_gene_overlap` is not offered | scanpy 1.11.5 stores nothing of it: with `inplace=True` its first lines raise `NotImplementedError`, so it produces no `obs`, `var`, `obsm`, `obsp` or `uns`. It is set arithmetic over a Marker genes record's top names, reading no cell, matrix value or graph, so a method of it would have a Cells option that means nothing and no work to price. It could be built later inside Marker genes | A Compute method of two gene-set options that reads no data; a second rank test in a kernel |
| 2026-12-10 | `tl.filter_rank_genes_groups` is not offered, and no filtered record is saved | Its record (`uns['rank_genes_groups_filtered']`) holds the genes it drops as NaN in an object record array, which anndata 0.12.19 writes neither to `.h5ad` (`TypeError`) nor to Zarr (`AttributeError`); scanpy's readers drop null names, so an empty text in their place makes its plots ask for a gene named "". The filter itself is Marker genes' display filters (Min % expressing in group, Max % in reference, Min \|log2FC\|; `>=` and `<=` where scanpy has `>` and `<`), said on {doc}`../../h_analysis/08_analysis_mode_genes_panel` | A record with "" for the dropped names; NaN names in the Python apply only (an object that then cannot be saved); a record of our own structure, which no scanpy reader reads |
| 2026-11-17 | Every QC metrics column, both orientations, one read and the same bits; scanpy's arithmetic where it fixes the bits (`pct_counts_in_top_N` as `(T / t) · 100` in float64, `pct_counts_<f>` a float32 quotient then a float32 product) | On the seeded reference every column is bit-identical to scanpy's except two float64 log1p columns, at most one ulp (det-math against libm) | A second traversal; our own arithmetic order |
| 2026-11-17 | The finish of QC metrics is one unit on the first worker | On handed-over buffers a parallel finish needs every cell's state shared to every worker; one unit costs under a tenth of a run (Measurements) | A finish split by cell ranges |
| 2026-11-17 | QC flags in float64 over the values that are numbers; comparisons strict; a metric whose MAD is 0 flags nothing in its group | An order statistic is one number whatever order the cells arrive in. The chapter's own code runs on float32 and takes `np.median` with NaN, so a cell with no count leaves the top-20 metric flagging nothing; on the seeded reference that differs in 14 cells, all for that reason | float32 thresholds; NaN in a median |
| 2026-11-17 | The flags are plain booleans unless a cell had no total | A computed `outlier` reads in pandas as `bool`, as scanpy's and the stored twin are; decided from the program's count, since the engine may hand the mask over unread | A nullable column always |
| 2026-11-17 | The flags' record is `uns['outlier_thresholds']`, with one list entry a group | The thresholds are what Best Practices' rule decided, kept with the groups they were taken in | `uns['outlier']` |
| 2026-11-17 | Exactly n genes are selected, ties to the gene first in the file, in every batch | A recipe says how many genes were taken; scanpy takes every gene tied with the last (the summary counts those left out as `tied`) | scanpy's tie rule |
| 2026-11-17 | The candidate floor (`min_cells`, default 20, Best Practices' `filter_genes(min_cells=20)`) masks the selection only; every statistic is over every gene (superseded on 2026-12-21: the genes below it are left out before every statistic, the row below) | The statistics stay scanpy's; the floor keeps genes of a few cells out of the selection | Filtering genes out of the matrix |
| 2026-12-21 | Least cells of a gene is scanpy's `filter_genes(min_cells=…)` before the call, for every flavour: the loess, the bins, the models' totals and the batches' places are of the genes kept, and a gene left out has no statistic. This replaces the row above (owner) | The places counted genes the floor then left out, so a rank marked genes no run selected and the selected genes' ranks had gaps (PBMC 10k, 2,000 asked: seurat_v3, and Pearson residuals' 506); a person who filters genes first, as Best Practices does, got other genes than the lines gave. Now the lines (`filter_genes`, the call on the genes kept, the columns put back) reproduce the run, batches included | The floor masking the selection only; leaving genes out of the numbers with each cell's total still over every gene, which is neither scanpy's nor scry's after `filter_genes` |
| 2026-12-21 | The models' totals are summed inside `hvg-pass`, on a traversal of their own between the moments and the last sums, by genes folded through the row units | Which genes are kept is known once the first traversal has counted their cells. The matrix is walked as often as with a `matrix-totals` step before the pass (three times), in one stream, so a resident matrix is read once rather than twice (Measurements) | A `matrix-totals` step over every gene, less the counts of the genes left out: a second stream; the totals of the genes left out subtracted in the last traversal, which needs them whole before its first entry |
| 2026-12-21 | Genes the flavour's keys leave equal keep the file's order. This replaces the median of every place as the tie-break | scanpy's stable sort keeps them so (but for seurat and cell_ranger with batches, which it groups by gene name first), and the median of every place reordered them by a number no column holds, so the printed lines took other genes | The median of every place; the order of the genes' names |
| 2026-12-22 | seurat reads values that are not counts back through `expm1` always, whether or not the mapping or the file marks them log1p; a value past float32 once read back refuses the run, where its gene is in enough cells and its cell in a batch | scanpy's seurat does so on every matrix, so on a log-normalised matrix with no `uns['log1p']` the printed line selected other genes than the run (24 of 40 on a seeded one); scanpy fails where the run refuses. Values below 0 are counted and said, not refused: scanpy computes from them | The values as stored where nothing marks them; asking the person; a largest plausible value of our own |
| 2026-12-23 | seurat reads values known not to be log1p as stored: the matrix's first values show it or refute the record, or a person set them to As stored in Data mapping (`matrixLog1p`). What nothing is known of is read back still, as in the row above | The genes of one data set do not depend on whether it was logged before it was stored. Taken through `expm1`, values normalised to 10,000, 2,000 or 1,000 counts were refused, and of those normalised to 500 half of the genes selected were others; as stored they are the genes of the same values logged, every one | Another flavour for such a matrix: other genes for the same data |
| 2026-11-17 | seurat reads counts normalised directly (`float32(y · float32(target / total))`), not `expm1` of float32 log values; cell_ranger merges equal percentile edges where scanpy raises; a batch of one cell is left out and said; Pearson clips each batch at the square root of its own cells, and a cell with no count has residual 0 | Each is the definition with no rounding of scanpy's own path, or a case where scanpy fails or reuses another batch's number | Following scanpy where it raises or misplaces |
| 2026-11-17 | The loess fit lives in `hvg-pass`, between its traversals | The clip must be known before the second traversal, and one stream step is what a resident stream can hold | The fit in `hvg-select` |
| 2026-11-17 | `n_top_genes` null is scanpy's cut-offs for seurat and cell_ranger; the ranking flavours then take 4,000 (recorded) | A refusal there would make a recipe of the options' own grid refuse; the number says what is done | Refusing null |
| 2026-11-17 | A run under keys an earlier result holds replaces that result whole, for every method | Before, a seurat_v3 selection followed by a deviance one kept the first's `variances_norm` beside the second's columns, and a Leiden run of other options kept the first's modularity | Replacing key by key |
| 2026-11-17 | One reference lock holding the whole freeze, no GPL package; one counts model for every counts fixture; `--check` compares content | The bars compare numpy's `percentile` and `median` exactly, so a transitive version that moves changes a fixture; HDF5 records write times, so bytes cannot be compared | A top-level request; a model a fixture; byte comparison |
| 2026-12-20 | The references of third-party numerics (scanpy, scikit-learn, SciPy, umap-learn, openTSNE, numba, Palantir, harmonypy, edgeR, limma, miloR) are written and checked on one platform: the image with the locked reference layers on an AMD EPYC 9745 node, one thread for BLAS, OpenMP, MKL, numba and jax's XLA, whatever the job holds; every one was regenerated there once, and a generator run anywhere else stops with code 2, saying so (owner) | Their bytes follow the CPU type (OpenBLAS's kernel, numpy's SIMD loops, numba's target, the C library) and the thread count, not the versions, which are the locks' own: the MacBook's arm64, a Xeon node and an EPYC node write other bytes from one lock, and so do one thread and eight. Two EPYC 9745 nodes write the same bytes, every file of all 27 generators (Measurements). The MacBook that wrote the first ones is gone | References identical on every CPU type (OpenBLAS's kernel and numpy's dispatch pinned still left nine generators apart between a Xeon and an EPYC node); the MacBook's bytes with their checks off, which would no longer show that a reference is what its generator writes; a `--check` that compares within a tolerance, which a chaotic layout (UMAP, t-SNE, ForceAtlas2, Leiden) would not meet either |
| 2026-11-17 | The synthetic `.h5` lives in `tests/fixtures/compute/`, not the formats corpus | The corpus's generator rewrites its index and drops entries it did not write | A corpus entry |
| 2026-11-17 | The deviance is a numpy transcription of the paper's formula (Townes et al. 2019) | No GPL code is read or ported; scry is GPL | Reading scry |
| 2026-11-17 | The PBMC reference takes exact neighbours | scanpy's approximate neighbours fail on the pinned scipy above 4,096 cells, and a reference should be exact | pynndescent |
| 2026-12-22 | The PBMC reference ranks markers by Wilcoxon with no tie correction. This replaces the tie-corrected ranks of 2026-11-17 | It is scanpy's default and the one of the app's Marker genes, whose populations the reference is there to hold; the tie-corrected ranks named two clusters otherwise and found no platelets | The tie correction |
| 2026-12-23 | QC flags' Samples left to Automatic takes the sample before the donor (`field-roles.js` `captureField`), and the lists of a capture's field (QC flags, Doublets, Condition enrichment) begin with it; the analyses' replicates stay the donor first | Medians and deviations are of one capture (Single-cell Best Practices): with a control and a stimulated sample of each donor the thresholds were taken over both, and the answer said "6 samples" of 12 | One order for replicates and captures |
| 2026-11-18 | Gene selection's flavours are one table at L0, the words in the method; Automatic is resolved once (`flavorOf`), also by the form's `when`s; `code` and `reference` read a recipe and refuse `auto` | Seven hand lists restated what a flavour is and drifted: cell_ranger's recipe carried `n_bins`, an option it does not read (two ids for one result, `n_bins=` in its line); seurat_v3's `ranked` with batches left out `nbatches`; Automatic showed no flavour option, so a person on Automatic with Genes left blank could not reach the cut-offs it selects by; the reference page printed scry's R line in a `python` fence, the fence taken from Automatic read one way and the body another | Lists kept in step by a test; Automatic resolved where each reader needs it |
| 2026-11-18 | No gene is selected when no batch has two cells, and the run says why, for every flavour | seurat_v3, Pearson residuals and the deviance took the first genes of the file on a scope of one cell | A selection of the first genes |
| 2026-11-18 | What Automatic reads is said once (`candidates.js` `matrixRead`: named, or a layer by a counts name, then `raw`, then `X`, each when it holds counts, else the mapped matrix as stored), and the form rules out the choices that need counts by it (`ruledOutWithoutCounts`) | A layer of whole numbers under another name (scVelo's `spliced`) beside a log-normalised `X` offered the deviance, Pearson residuals, seurat_v3 and PCA's log-normalised values, which the run then refused | The form's own guess at the matrix |
| 2026-11-18 | QC flags' tests hold each rule at the layer it is made, by values a removed guard would change | Constant columns flagged nothing with or without the MAD-0 guard; one group cannot hold both mitochondrial edges; a count of differing float32 cells would let a far-off difference pass | Constant columns; counts in place of cells |
| 2026-11-19 | QC flags' record metrics map to QC metrics' roles in one place (`QC_FLAG_METRIC_BUFFERS`, `THRESHOLD_ROLES`) | The diagnostic restated the map (`THRESHOLD_METRICS`) and the program kept a `switch` of its own: a renamed role would have drawn an empty histogram silently | Three copies kept in step by a test |
| 2026-11-22 | A recipe records what the run did, not what was asked: QC flags' `per_sample` is true only where a sample field was read | Asked per sample on a dataset that names no sample field, the thresholds were every cell's together while the recipe said "Per sample: yes", its scanpy line "# per sample", and the same flags had two recipe ids across the switch, so a kept result was not reused. Every other kernel's `resolve` was checked for the same: gene selection records `batch_key` as named and reads the batches exactly then, `n_top_genes` as the bound asked (the summary says asked and selected); PCA `n_comps` as `krylovSizes` clamps it, `values` as resolved, `clip` as taken; neighbors the resolved dimensions, `exact` and search parameters, the seed only where the search draws; QC metrics its families and shares in their choices' order; Leiden and UMAP each parameter the program runs | Recording the option as asked (the form says what the run does either way) |
| 2026-11-16 | A file with no embedding opens everywhere, to an empty view that points to Compute; the data mapping reports `no_embedding` instead of refusing, in the web app, Python, R and the shared fixture (owner) | Compute makes the embedding; a count matrix is where workflow 1 starts | A refusal with advice to compute an embedding elsewhere |
| 2026-11-17 | One rule, no format exception: every input with no embedding opens through its own view or transcoder | A 10x matrix file's refusal "because its files never hold one" was a special case of the same fact | Format-keyed refusals |
| 2026-11-17 | The hint is a function of the opening (format, link, matrix path), computed once by the reader worker | A converted store reopened from this browser's storage opens without its converter; the opening's record is the same on every visit (measured), so the sentence is too, and the views stay free of advice | Advice in each view |
| 2026-11-17 | The MatrixMarket map is built as for any folder | The early refusal read only the tables' first lines; now the lists and tables are read whole and, of a matrix larger than them, only its size line (GEO GSE158055's 8.2 GB matrix is still never read at opening) | An early table probe |
| 2026-11-17 | The hint and the detail are not in the identity | The identity describes the dataset; they are advice | New identity keys |
| 2026-11-17 | The renderer holds no point without a layout, rather than the cells at made-up positions | A file with no embedding has nothing to draw; holding the per-cell arrays in the viewer and giving them at the first layout keeps one renderer path (the first layout is `loadData`) | Zeros or random positions |
| 2026-11-17 | The gate is the live layout key | The viewer already published `layoutKey: null` for the scene with no dataset; no second flag | A `hasPositions` flag |
| 2026-11-17 | Panels follow a coordinator publication; reads that act on a named view ask the viewer | As cell presence is published; each control keeps a `layoutShown` | Each panel watching the viewer |
| 2026-11-17 | No step is refused by the view moves; emptying a file that stores an embedding is allowed | The data-mapping panel no longer says "Turn at least one embedding on"; "Make one embedding a default" only when some embedding is on | A mapping that must enable one |
| 2026-11-17 | A computed latent is not drawn as the first view; Compute's landing enables an embedding only | PCA's `X_pca` is a candidate in Data mapping; a stored `X_pca` is drawn by the best guess at opening, so the two differ, and the tip says so | Drawing two columns of PCA |
| 2026-11-17 | The names basis only when no stored embedding is enabled; names as stored, never made unique | Every existing session keeps its bytes, and a dataset that stores an embedding keeps the stronger check; a digest must be what Python and R compute from the file as read | A names digest always; unique names |
| 2026-11-17 | A computed embedding never becomes the basis | A session that carries only its recipe has nothing to digest when it opens | Digesting a computed embedding |
| 2026-11-17 | One routing word for the names basis, not a second method | One path for both bases from the session to the worker | A second digest call |
| 2026-11-17 | No viewer-protocol schema change for `dimensions: null` | No key changed; a reader that refuses null fails on the document's example, which moved the packages | A schema bump |
| 2026-11-17 | One order for the cell count in both writers (embeddings, obs, expression, data), and a refusal names the component | Two writers that must refuse the same inputs take one order; "the embeddings have" was wrong for a modality's obs and meaningless once embeddings are optional | Python's and R's own orders |
| 2026-11-17 | The licence goes in the citation line | CC BY asks for attribution and licence where the data is shown, and every place that shows the dataset shows its citation | A new identity key |
| 2026-11-18 | One availability rule decides every control and action that needs positions: no cells → open a dataset; cells but no layout → compute an embedding; otherwise available. No exception is keyed to one control | The first build published only the live layout, and each part combined it with cell presence itself: two did (Keep view, figure export) and the others did not, so with no dataset open Select mode, `camera.reset`, the dimension keys and the camera path told the person to compute an embedding, which cannot be done without a dataset. No part holds the two facts now, and a new part takes its words from the rule | Select mode usable over an empty plot as before Compute (an exception keyed to one control, and a switch that does nothing) |
| 2026-11-21 | What every part says while no view shows an embedding is Compute's (`app/compute/no-embedding.js`), and whether what needs positions can act is the dataset's (`app/dataset/positions-availability.js`): both left `app/ui/` | The words name the method Compute offers (`layoutOfferOf` over `METHODS`), and the agents' reads, the actions and the data layer read them as the controls do, so from `ui/` they made every one of those import the interface; nothing below the interface imports it now ({doc}`../35_decisions_interface`) | Both under `app/ui/` |

#### The median target of the expression values

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-11-16 | "To the median" is a choice beside "To 10,000"; the default stays 10,000 (owner) | Best Practices and scanpy both use the median; existing results keep their values by default | The median as the default |
| 2026-11-16 | The median is a number frozen when chosen and recorded with its cell count; zero-total cells excluded; taken over the cells whose totals are known when chosen | A target that moved with the open cells would change every normalised value whenever a subsample grew; a restore onto another subsample keeps the saved number | A median recomputed on each change |
| 2026-11-17 | The median is taken in the action's handler, not by `prepares` | A definition with `prepares` must declare reads, and its step would go out of date whenever the cells or the mapping changed: the opposite of a frozen number. The heavier work of the same action already runs in its handler under its `heavy` | A prepared value |
| 2026-11-17 | A computed total is recognised by its method and output name (`qc-metrics`, `total_counts`; since 2026-11-19 by the output a method declares, `cellTotals`, below) | No structure or registry field says "the cells' totals"; one for one reader would be a second vocabulary | A registry flag |
| 2026-11-17 | The fixed target's key stays `normalized` / `normalized-log1p`, and a median of exactly 10,000 shares it | The key names the values, and those values are the same | A key with the rule in it |

### Measurements that justify it

**PCA's quality against scanpy 1.11.5's ARPACK in float64** (Node, one
thread; load 5–15; bars: subspace overlap ≥ 0.9999, 15-NN overlap ≥ 0.995,
variance relative error ≤ 1e-6 where the gap to the next component is ≥ 1 %,
per-component |cos| ≥ 0.9999 there, signs equal):

| Case | q | Subspace | 15-NN | Variance error, gap ≥ 1 % | Elsewhere |
| --- | --- | --- | --- | --- | --- |
| Pancreas log1p (2,000 `seurat` genes) | 8 | 0.9999982 | 0.9989 | 4.4e-6 (fails) | 9.6e-6 |
| | 9 | 0.9999999 | 0.9998 | 2.1e-7 | 4.6e-7 |
| | 10 | 1.0000000 | 1.0000 | 8.4e-9 | 1.5e-8 |
| Pancreas log1p, scaled | 9 | 0.9999465 | 0.9931 (fails) | 3.5e-6 (fails) | 1.9e-4 |
| | 10 | 0.9999946 | 0.9981 | 3.3e-7 | 2.6e-5 |
| Pancreas log1p, not centred | 10 | 1.0000000 | 1.0000 | 1.4e-9 | 1.4e-8 |
| Pancreas Pearson residuals | 10 | 1.0000000 | 1.0000 | 2.6e-13 | 9.8e-13 |
| Synthetic log1p (every gene) | 8 | 0.9984730 | 0.9514 (fails) | 7.2e-6 (fails) | 1.1e-3 |
| | 9 | 0.9998670 (fails) | 0.9850 (fails) | 6.0e-7 | 2.1e-4 |
| | 10 | 0.9999889 | 0.9961 | 4.1e-8 | 2.8e-5 |
| Synthetic Pearson residuals | 10 | 0.9999968 | 0.9980 | 1.3e-7 | 1.1e-5 |

On Suo and the PBMC with 4,000 genes (a prototype, 2026-11-17), q = 6 failed
the subspace and 15-NN bars, q = 7 the variance bar, q = 8 met every bar.
Every run of the prototype and of the program gave one digest per dataset and q
across three engines, both transports, 1 to 8 members, resident or not, and by
cells against by genes.

**PCA through the product's modules** (q = 10, 50 components, Chromium, alone,
load 5–17, a fixed selection, second run): Pancreas (2,000 genes) 2.8 / 2.9 s
shared / handed on 8 workers, 6.6 s on 1; the PBMC (4,000 genes, by cells) 7.9 /
8.4 s, 15.6 / 16.0 s on 1; Suo (4,000 genes, by genes) 31.6 / 42.6 s, about 122 s
on 1. The totals step took 0.1 s, 0.65 s and 2.1 s. With the stream held
resident (2026-11-17, same day, {ref}`compute-record-engine`): the PBMC 5.5 s
and Suo 24.4 s on 8 shared workers. The time in a person's wait (from Run to
the result landed) and the budgets set from it are in {ref}`compute-record-run`.

**A product's entries four at a time, against one at a time** (2026-12-22, EPYC
9745, the same bits in 114 runs of the program's examples under every cut). On
one thread in Node (40,000 cells × 256 genes, 45 % stored, 60 columns, the stream
held; ns a product, the median of three): `rows` 0.68 → 0.43, `genes` 0.85 → 0.52,
`cells` 1.06 → 0.86. In Chromium on 6 workers of 8 CPUs, handed over, turn about:
the PBMC's `genes` 2.08 → 1.43 and `cells` 2.02 → 1.88 (PCA 5.6 → 5.2 s, median of
three); Suo's `genes` 2.5 → 2.1 to 2.2 and `cells` 1.8 → 1.8 (PCA 154.6, 150.4 and
150.7 → 147.9, 139.5 and 135.5 s). Suo's products wait for memory: a block holds
about 8 of its genes and a fold's tile one, so each row of `Y` leaves the cache
after a few products. Blocks of 2^23 entries with tiles of four gene units gave the
same bytes in 112 s where the build before took 152 s (one pair), with 0.3 GB more
at the peak: not built, since entries kept in tiles do more (below).

**What an entry takes, kept** (2026-12-23, the published samples and a made one of
100,000 cells, the genes gene selection chooses by deviance, packed by `pass/tiles.js`):

| Matrix | Genes | Filled | Bytes an entry |
| --- | --- | --- | --- |
| PBMC, 11,769 cells | 500 | 60 % | 2.37 |
| PBMC | 2,000 | 49 % | 1.43 |
| PBMC | 4,000 | 37 % | 1.29 |
| Made, 100,000 | 2,000 | 52 % | 1.42 |
| Suo, 560,646 | 1,000 | 45 % | 2.04 |
| Suo | 1,800 | 30 % | 1.89 |
| Pancreas, 3,696 | 2,000 | 29 % | 1.16 |
| Lung (He), 71,650 | 2,000 | 6.0 % | 1.38 |
| Gonad (Garcia), 219,731 | 2,000 | 5.6 % | 1.41 |
| Heart (Kanemaru), 131,636 | 2,000 | 3.2 % | 1.58 |

A price takes 1.5 for a value made of a whole count and 5.5 for any other, one made
of a corrected count among them. Values that are not in a cell's table are what
differs: on Suo one entry in four to five, on the PBMC's 500 genes one in three. How
filled the genes are does not say it: genes chosen by variance over mean, no more
filled, took 1.2 to 2.8. So where the room lies between a byte an entry and the most,
the price's time is of 1.5 and its words say both ends: "reads the matrix 1 to 23 times".

**PCA with its entries kept and multiplied by the kernels, against the build
before** (2026-12-23, the same bytes, turn about in one job, EPYC 9745; seconds,
median and range):

| Cells | Engine | Shared: before | after | Handed over: before | after |
| --- | --- | --- | --- | --- | --- |
| Pancreas, 3,696 | Chromium | 2.6 (2.5–2.6) | 2.2 (2.1–2.2) | 3.3 (3.2–3.5) | 2.7 (2.7–2.8) |
| Pancreas, 3,696 | Firefox | 3.3 (3.2–3.3) | 2.7 (2.7–2.8) | 4.3 (4.3–4.4) | 3.5 (3.4–3.6) |
| Pancreas, 3,696 | WebKit | 2.2 (2.1–2.2) | 1.9 (1.8–2.0) | 2.7 (2.7–2.8) | 2.4 (2.3–2.4) |
| PBMC, 11,769 | Chromium | 5.6 (5.6–6.0) | 3.6 (3.6–3.7) | 6.9 (6.9–7.1) | 4.3 (4.3–4.5) |
| PBMC, 11,769 | Firefox | 8.0 (7.8–8.0) | 5.2 (5.1–5.3) | 11.0 (11.0–11.0) | 6.5 (6.4–6.6) |
| PBMC, 11,769 | WebKit | 5.1 (4.8–5.1) | 3.6 (3.4–3.9) | 5.9 (5.9–5.9) | 4.2 (4.2–4.2) |
| he, 71,650 | Chromium | 5.5 (5.4–6.1) | 3.7 (3.6–4.6) | 6.7 (6.7–7.6) | 4.5 (4.4–4.6) |
| he, 71,650 | Firefox | 6.6 (6.6–6.7) | 4.3 (4.3–4.3) | 9.0 (8.9–9.2) | 5.4 (5.3–5.4) |
| he, 71,650 | WebKit | 4.5 (4.5–4.7) | 3.3 (3.3–3.4) | 5.0 (5.0–5.1) | 3.9 (3.9–3.9) |
| Kanemaru, 131,636 | Chromium | 6.2 (5.9–6.8) | 4.1 (4.1–4.4) | 7.4 (7.2–7.4) | 4.8 (4.8–4.9) |
| Kanemaru, 131,636 | Firefox | 7.0 (6.9–7.1) | 4.7 (4.6–4.9) | 10.4 (10.0–10.6) | 6.0 (5.9–6.1) |
| Kanemaru, 131,636 | WebKit | 5.2 (5.2–5.3) | 3.6 (3.6–3.7) | 6.2 (6.0–6.8) | 4.2 (4.2–4.5) |
| Garcia, 219,731 | Chromium | 10.9 (10.5–11.7) | 5.7 (5.1–6.2) | 11.7 (11.7–11.8) | 5.6 (5.3–5.8) |
| Garcia, 219,731 | Firefox | 12.5 (12.2–12.9) | 6.7 (6.3–6.9) | 16.3 (16.2–16.6) | 7.3 (6.9–7.9) |
| Garcia, 219,731 | WebKit | 9.6 (9.4–10.1) | 4.7 (4.7–4.9) | 10.0 (9.8–10.6) | 5.3 (5.2–5.3) |
| Suo, 560,646 | Chromium | 144 (140–145) | 36.4 (34.4–36.6) | 148 (145–152) | 41.3 (39.9–41.5) |
| Suo, 560,646 | Firefox | 244 (229–253) | 122 (121–122) | 332 (315–353) | 119 (116–126) |

On Suo in WebKit, against the same code before two other changes: shared 124 (122–134) and 63.2 (62.8–64.2), handed
over 202 (201–206) and 75.1 (74.7–78.9).

**PCA of files stored by cells, against the build before** (2026-12-24, the same bytes, turn about in one job, three
rounds and two of Suo in Firefox, EPYC 9745, 6 workers; seconds, and the most memory the whole browser held in GB,
median and range). A: the 4,000 genes the deviance chooses; B: 2,000 by Seurat's dispersions; C: 2,000 by Pearson
residuals, each gene scaled; D: the same genes, PCA of the residuals themselves.

| Cells, engine | | Shared: before | after | GB before | after | Handed over: before | after | GB before | after |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Miller, 7,405 cells, Chromium | A | 3.3 (3.3–3.4) | 3.2 (3.0–3.2) | 0.64 (0.61–0.72) | 0.68 (0.68–0.74) | 4.0 (3.9–4.0) | 3.8 (3.8–3.9) | 0.87 (0.86–0.88) | 0.90 (0.88–0.92) |
| Miller, 7,405 cells, Chromium | B | 2.0 (2.0–2.1) | 2.2 (2.1–2.2) | 0.65 (0.64–0.72) | 0.68 (0.67–0.76) | 2.4 (2.4–2.5) | 2.5 (2.5–2.5) | 0.78 (0.74–0.88) | 0.82 (0.81–0.87) |
| Miller, 7,405 cells, Chromium | C | 2.3 (2.2–2.5) | 2.0 (2.0–2.2) | 0.66 (0.59–0.72) | 0.68 (0.61–0.76) | 2.6 (2.6–2.6) | 2.7 (2.5–2.7) | 0.81 (0.77–0.90) | 0.78 (0.75–0.85) |
| Miller, 7,405 cells, Chromium | D | 3.0 (2.9–3.1) | 3.0 (2.9–3.4) | 0.64 (0.62–0.73) | 0.70 (0.69–0.73) | 3.7 (3.7–3.8) | 3.8 (3.7–3.8) | 0.82 (0.77–0.88) | 0.84 (0.83–0.89) |
| Garcia, 219,731, Chromium | A | 15.8 (15.8–16.3) | 8.9 (8.9–9.4) | 1.51 (1.47–1.57) | 1.40 (1.33–1.42) | 22.4 (22.1–22.6) | 12.1 (12.0–12.3) | 2.17 (2.17–2.24) | 2.04 (1.97–2.08) |
| Garcia, 219,731, Chromium | B | 5.9 (5.9–5.9) | 4.9 (4.7–5.1) | 1.38 (1.29–1.45) | 1.37 (1.36–1.38) | 8.6 (8.0–8.7) | 6.0 (5.7–6.2) | 1.77 (1.70–1.83) | 1.83 (1.78–1.85) |
| Garcia, 219,731, Chromium | C | 8.8 (8.7–9.1) | 6.0 (5.7–6.1) | 1.46 (1.41–1.53) | 1.36 (1.35–1.40) | 12.7 (12.0–12.7) | 7.1 (7.0–7.5) | 1.86 (1.85–1.86) | 1.81 (1.80–1.81) |
| Garcia, 219,731, Chromium | D | 11.6 (11.4–11.8) | 8.6 (8.5–8.8) | 1.59 (1.53–1.61) | 1.58 (1.52–1.60) | 16.9 (16.8–17.8) | 11.5 (11.4–11.9) | 3.16 (3.12–3.17) | 3.04 (3.02–3.06) |
| Garcia, Firefox | A | 22.3 (21.9–22.7) | 14.3 (11.7–14.9) | 1.62 (1.56–1.64) | 1.45 (1.40–1.45) | 36.6 (34.5–37.4) | 15.5 (14.7–15.6) | 2.28 (2.22–2.29) | 2.05 (2.02–2.06) |
| Garcia, Firefox | B | 8.3 (8.1–10.0) | 6.5 (6.2–6.6) | 1.43 (1.40–1.49) | 1.49 (1.45–1.54) | 13.3 (12.0–14.6) | 7.9 (7.9–8.1) | 1.79 (1.77–1.86) | 1.85 (1.83–1.89) |
| Garcia, Firefox | C | 12.9 (11.9–13.0) | 7.2 (6.8–7.6) | 1.47 (1.46–1.53) | 1.52 (1.48–1.54) | 18.4 (18.0–19.8) | 9.4 (9.2–9.5) | 1.94 (1.87–1.98) | 1.84 (1.78–1.89) |
| Garcia, Firefox | D | 17.5 (16.7–17.6) | 12.7 (12.4–14.3) | 1.76 (1.71–1.77) | 1.61 (1.57–1.66) | 30.9 (27.5–31.0) | 17.7 (17.5–19.1) | 3.08 (3.06–3.15) | 3.03 (3.02–3.06) |
| Suo, 841,922, Chromium | A | 41.2 (40.0–42.1) | 20.3 (20.1–20.4) | 2.84 (2.80–2.87) | 2.31 (2.28–2.32) | 58.5 (57.7–58.5) | 28.6 (27.7–29.8) | 4.48 (4.43–4.56) | 3.65 (3.60–3.72) |
| Suo, 841,922, Chromium | B | 13.8 (13.6–14.4) | 10.7 (10.2–10.7) | 2.47 (2.35–2.56) | 2.29 (2.23–2.36) | 22.0 (20.9–23.2) | 14.3 (13.2–14.3) | 3.49 (3.38–3.51) | 3.30 (3.26–3.54) |
| Suo, 841,922, Chromium | C | 25.9 (25.7–26.5) | 14.3 (14.1–14.4) | 2.77 (2.60–2.83) | 2.29 (2.26–2.33) | 39.1 (37.7–39.2) | 19.6 (19.1–20.8) | 3.88 (3.85–3.93) | 3.44 (3.42–3.55) |
| Suo, 841,922, Chromium | D | 33.2 (32.8–33.8) | 20.7 (20.7–20.9) | 3.38 (3.36–3.41) | 3.07 (3.07–3.08) | 52.6 (50.0–54.1) | 32.3 (30.7–36.7) | 8.66 (8.49–8.93) | 8.13 (8.12–8.21) |
| Suo, Firefox | A | 57.2 (54.8–59.5) | 27.0 (27.0–27.1) | 3.32 (3.26–3.38) | 2.75 (2.70–2.79) | 88.2 (86.2–90.3) | 34.5 (34.2–34.7) | 4.63 (4.58–4.69) | 3.84 (3.68–4.01) |
| Suo, Firefox | B | 18.6 (18.1–19.1) | 13.1 (12.1–14.1) | 2.86 (2.77–2.95) | 2.74 (2.72–2.75) | 29.1 (28.8–29.4) | 17.0 (16.9–17.2) | 3.81 (3.77–3.86) | 3.78 (3.71–3.85) |
| Suo, Firefox | C | 39.2 (36.4–42.0) | 15.8 (15.7–15.8) | 3.24 (3.19–3.29) | 2.75 (2.70–2.80) | 58.9 (54.6–63.3) | 22.9 (22.3–23.4) | 4.12 (4.05–4.18) | 3.77 (3.65–3.89) |
| Suo, Firefox | D | 52.2 (51.4–53.0) | 28.1 (27.1–29.1) | 3.92 (3.84–4.00) | 3.51 (3.50–3.53) | 144.1 (134.2–153.9) | 147.3 (143.7–151.0) | 4.30 (4.17–4.42) | 4.41 (4.32–4.51) |

The same four forms on a file stored by genes (two rounds):

| Cells, engine | | Shared: before | after | GB before | after | Handed over: before | after | GB before | after |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Suo, 560,646, by genes, Chromium | A | 162.4 (160.9–164.0) | 38.6 (37.6–39.6) | 4.75 (4.75–4.75) | 2.76 (2.74–2.78) | 177.1 (172.2–181.9) | 57.2 (56.3–58.1) | 6.37 (6.35–6.40) | 2.97 (2.92–3.02) |
| Suo, 560,646, by genes, Chromium | B | 179.8 (161.6–197.9) | 37.9 (37.5–38.3) | 4.81 (4.80–4.81) | 2.78 (2.74–2.82) | 194.2 (169.8–218.5) | 57.8 (56.6–58.9) | 6.39 (6.33–6.45) | 3.02 (2.95–3.09) |
| Suo, 560,646, by genes, Chromium | C | 164.7 (152.4–177.1) | 40.1 (38.8–41.3) | 4.71 (4.55–4.86) | 2.91 (2.80–3.02) | 201.7 (200.5–202.9) | 60.4 (58.6–62.2) | 6.35 (6.35–6.36) | 2.88 (2.80–2.96) |
| Suo, 560,646, by genes, Chromium | D | 237.7 (229.7–245.7) | 81.6 (80.1–83.0) | 5.28 (5.24–5.33) | 3.65 (3.62–3.68) | 251.3 (240.5–262.2) | 126.5 (124.2–128.9) | 10.25 (10.23–10.28) | 7.00 (6.96–7.04) |

D on Suo in Firefox, handed over, gains nothing: the residuals' tables of every cell (`H`, `A`) leave a page there room for
2 workers and none for the matrix, which is read 14 times by both builds.

With 30 workers on 32 CPUs (two rounds) Suo took 6.7 to 11.4 s on shared memory where it took 7.8 to 15.7, and 13.7 to
22.5 handed over where it took 16.5 to 48.2; handed over B and D then held 1 % more (9.40 → 9.53 GB, 16.42 → 16.62), A and
C less. B on Garcia, handed over, holds 3 % more in both engines, its ranges overlapping. Miller, the smallest, takes the
same time to 0.2 s and holds up to 0.06 GB more. Release 0.9.8 gives the same bytes: on Garcia in Chromium it took 26.9 s
for A, 8.8 for B, 14.1 for C and 18.6 for D handed over, and 19.1, 6.6, 10.3 and 13.4 on shared memory (two rounds).

Where the matrix did not fit (handed over, a page that says 8 GB of memory, Chromium, one round each, against that
same earlier code): a made million
cells × 2,000 genes, 1.04 billion values, 1,936 s before, 1,250 on the same 6 workers, which read it again on each of
the 23 traversals, and 290 on the 2 workers the plan takes, which hold it ({ref}`compute-record-engine`); two million
× 1,000, 1,459, 1,362 on 2 workers and 380 on 1.

**The deviance's logarithms from a table** (2026-12-23; Chromium, 6 workers of 8 CPUs, the builds turn about, four rounds
each, three for Suo on the Xeon's shared memory). Gene selection by the deviance, the reads in it, in seconds, the
median of the rounds, and the ratio of each pair:

| Data | Processor | Handed over | Pairs | Shared memory | Pairs |
| --- | --- | --- | --- | --- | --- |
| The PBMC, 11,769 cells | EPYC 9745 | 3.6 → 3.0 | 0.81–0.86 | 3.1 → 2.8 | 0.88–0.98 |
| | Xeon Gold 6142 | 4.8 → 4.1 | 0.79–0.88 | 4.4 → 3.7 | 0.76–0.88 |
| Garcia, 219,731 | EPYC 9745 | 4.9 → 4.2 | 0.80–0.91 | 4.2 → 3.8 | 0.78–0.95 |
| | Xeon Gold 6142 | 6.9 → 5.3 | 0.76–0.88 | 5.6 → 4.7 | 0.79–0.90 |
| Suo, 560,646 | EPYC 9745 | 39.2 → 31.7 | 0.78–0.86 | 38.6 → 33.7 | 0.84–0.88 |
| | Xeon Gold 6142 | 55.3 → 46.0 | 0.78–0.85 | 50.0 → 41.8 | 0.80–0.89 |

The deviance's own pass (`secondGenes`) took 0.26 to 0.47 of its time: Suo 10.6 → 3.9 s on the EPYC and 17.9 → 7.9 on the
Xeon, handed over. The rest is the reading and the other two passes. Every element of every result had the same digest in
both builds (the PBMC's compared on shared memory only). In Node, cells deeper than the table, whose rests are
computed, took 100 ns an entry where they took 110.

**The deviance's logarithms from a table** (2026-12-23; Chromium, 6 workers of 8 CPUs, the builds turn about, four rounds
each, three for Suo on the Xeon's shared memory). Gene selection by the deviance, the reads in it, in seconds, the
median of the rounds, and the ratio of each pair:

| Data | Processor | Handed over | Pairs | Shared memory | Pairs |
| --- | --- | --- | --- | --- | --- |
| The PBMC, 11,769 cells | EPYC 9745 | 3.6 → 3.0 | 0.81–0.86 | 3.1 → 2.8 | 0.88–0.98 |
| | Xeon Gold 6142 | 4.8 → 4.1 | 0.79–0.88 | 4.4 → 3.7 | 0.76–0.88 |
| Garcia, 219,731 | EPYC 9745 | 4.9 → 4.2 | 0.80–0.91 | 4.2 → 3.8 | 0.78–0.95 |
| | Xeon Gold 6142 | 6.9 → 5.3 | 0.76–0.88 | 5.6 → 4.7 | 0.79–0.90 |
| Suo, 560,646 | EPYC 9745 | 39.2 → 31.7 | 0.78–0.86 | 38.6 → 33.7 | 0.84–0.88 |
| | Xeon Gold 6142 | 55.3 → 46.0 | 0.78–0.85 | 50.0 → 41.8 | 0.80–0.89 |

The deviance's own pass (`secondGenes`) took 0.26 to 0.47 of its time: Suo 10.6 → 3.9 s on the EPYC and 17.9 → 7.9 on the
Xeon, handed over. The rest is the reading and the other two passes. Every element of every result had the same digest in
both builds (the PBMC's compared on shared memory only). In Node, cells deeper than the table, whose rests are
computed, took 100 ns an entry where they took 110.

**Reading's share of PCA** (a prototype at q = 8, shared memory, 6 workers and
2 decoders; seconds; "resident saves" is the share of PCA's time a stream read
once removed):

| Source | Engine | PCA, s | PCA resident, s | Resident saves |
| --- | --- | --- | --- | --- |
| Suo CSC, picked folder | Chromium / Firefox / WebKit | 18.3 / 26.6 / 25.1 | 18.5 / 20.5 / 14.7 | −1 / 23 / 41 % |
| Suo CSC, served | Chromium / Firefox / WebKit | 38.4 / 89.8 / 49.9 | 16.9 / 22.9 / 17.0 | 56 / 75 / 66 % |
| Suo CSR copy, picked | Chromium / Firefox / WebKit | 15.8 / 29.2 / 29.4 | 14.2 / 18.0 / 12.1 | 10 / 38 / 59 % |
| PBMC `.h5`, picked | Chromium / Firefox / WebKit | 6.3 / 17.0 / 5.6 | 3.8 / 5.8 / 3.1 | 40 / 66 / 45 % |
| PBMC `.h5`, served | Chromium / Firefox / WebKit | 6.6 / 16.2 / 5.3 | 3.9 / 5.5 / 3.0 | 41 / 66 / 43 % |

**Kernel rates** (one thread on blocks in memory, ns an entry, load 3.8–4;
Chromium / Firefox / WebKit): by cells the moments 25–28 / 36–39 / 18–20, a
60-wide product `rows` 101–102 / 135–136 / 83, `gsum` 105–109 / 138–139 / 94–95,
the scores 90–92 / 118–125 / 76; by genes `cells` 116–128 / 144–155 / 101–112,
`genes` 113–122 / 143–153 / 100–112. The transform alone costs 18–31 ns a value.
By genes a member walks a block one row unit at a time, keeping the unit's rows
of `Y` in cache: with one row range a member the phases cost about 250 ns an
entry at Suo. A fully dense block costs 0.99 to 1.14 times the same arithmetic
without an index.

**QC metrics and QC flags in one chain** (Chromium, alone, load 7–18, the
second of two runs; "kernel" from blocks the page holds, "product" from the
reader as a run does):

| Dataset | Transport | Kernel ms, 8 / 1 workers | Product ms, 8 / 1 workers | Browser peak MB |
| --- | --- | --- | --- | --- |
| Pancreas (by genes, 2.2 M entries) | shared | 29 / 64 | 113 / 146 | 680 |
| | handed | 58 / 80 | 136 / 154 | 680 |
| PBMC (by cells, 24.8 M) | shared | 114 / 447 | 721 / 715 | 1,110 |
| | handed | 224 / 489 | 783 / 734 | 1,360 |
| Suo (by genes, 43.7 M) | shared | 663 / 1,772 | 2,585 / 2,578 | 1,450 |
| | handed | 733 / 1,914 | 3,071 / 2,643 | 2,120 |

The read dominates (a product run takes its reader's time whatever the
workers); the finish costs about 85 ns a count at Suo (240 ms of 663); QC
flags take 4–108 ms; no frame passed 17 ms. Against the seeded reference: the
integer columns and totals equal, means 0 ulp, float32 log1p 0 ulp, float64
log1p ≤ 1 ulp, shares 0 ulp; the flags exactly equal per sample and over every
cell, thresholds within 1e-12.

**Gene selection** (Chromium, alone, load 3–11; the whole method from the
reader, second run, 8 workers, ms; deviance / Pearson / seurat_v3 / seurat /
cell_ranger): Pancreas 190 / 188 / 195 / 171 / 180 shared, 241 / 233 / 216 /
210 / 219 handed; PBMC 1,554 / 1,560 / 1,735 / 1,359 / 1,473 shared, 2,206 /
1,972 / 3,002 / 1,545 / 1,589 handed; Suo 4,830 / 4,646 / 2,530 / 4,329 / 4,591
shared, 5,693 / 5,092 / 2,949 / 4,537 / 4,588 handed. At Suo the totals step is
2.2 s of the deviance's 4.8 s. Validation: seurat and cell_ranger means and
dispersions 2e-16 from the transcription, normalised dispersions bit-equal as
float32, selection Jaccard 1 against scanpy; seurat_v3 against dloess direct
1.5e-14, against scanpy's interpolated fit 2.9e-3 at worst, Jaccard 1; Pearson
7.9e-15 against the dense transcription; deviance 1.1e-14 against the closed
form. On the synthetic file seurat_v3's 500 genes hold all 240 planted markers,
the deviance's 168 of them, as the reference's own deviance does.

**The reference chain on the synthetic file** (truth of
`synthetic-counts.h5`): 92 cells `outlier` and 69 `mt_outlier`, every dying
cell and near-empty droplet among them, 15 healthy cells too, 2,905 kept;
seurat_v3 (1,000 genes) selects all 240 planted markers; the ARI against the
planted types is 1.0 for each of five Louvain seeds. The file is 3,014,099
bytes (2,919,586 non-zeros, density 48.7 %).

**The references' platform** (2026-12-20; the 27 generators of
third-party numerics, each in write mode into a copy of the tree): on two
EPYC 9745 nodes, one holding 2 CPUs and the other 8, with one thread and
Python's hash seed left random, every file of every generator is the same
bytes (27 of 27). With the thread counts left at the job's 8, 7 of them
write other bytes (PCA, the PBMC chain, the trajectory references, Scrublet,
Palantir and two browser fixtures); jax's XLA left free changes nothing at 8
threads. Against the MacBook's, every one of the 27 differs somewhere
(PCA's variances by up to 75 ulps, scipy.special's values by up to 22,282
ulps, the chaotic layouts wholly); on a Xeon 6248R node, PCA's differ from an EPYC
node's.

**What a run measures, alone** (`compute-scale.spec` "Prepare from its
matrix" per transport: QC metrics, QC flags per sample, gene selection by its
default and by seurat_v3 under its own name, PCA of 50 components on the
deviance's genes, neighbors on `X_pca` at 50 columns with its recall; each step
held to its budget, the five Prepare steps to the chain's; the price to a
factor of two of time and counted memory; no frame over 50 ms; PCA's stored
bytes at most `4nk + 4Gk + 64 KiB`). The budgets and the runs they come from
are in {ref}`compute-record-budgets`; the same recipe gives the same digests on
both transports. `compute-long-day.spec` walks a day of Prepare on a file of
counts (600 × 300): QC metrics, QC flags, seurat_v3 then deviance under one
name (the second replaces the first whole), PCA, neighbors from it, a QC pass
stopped while it runs, PCA removed from the browser and made again; after each
end nothing of a run is counted, the stopped pass lands nothing and keeps no
arena, PCA is kept at rank 0 below every final with a cost to make again, and
made again it gives the same digests. Two more cases show what a pass keeps:
over the counts file served as a remote file with a version (answered through
the browser context's route, `tests/browser/helpers/versioned-host.mjs`, since a
host on this machine sends no version and keeps nothing), QC metrics' pass
writes what it reads through to the file's parts, which Stored lists in use by
the tab, which room made while the tab reads them leaves, which a later visit's
pass (another key, the same counts) reads with no request, and which room made
once the file is closed removes, leaving the person's results; and a MatrixMarket
folder's map and matrix share are kept transcodes (rank 1), read by a later pass
with nothing converted again, nothing of the pass counted once it ends, left by
room made while a tab reads them and removed once none does. Each case compares
what the kept-data catalog counts with the files on disk, and each record
counts every file of its directory in every engine
({doc}`../23_decisions_partial_reading`, the catalog of kept data).

**Least cells of a gene before the numbers** (2026-12-21; Node 26, a gang of 8 on an EPYC 9745, the matrix held;
`hvg-pass` with its totals inside against a `matrix-totals` step and the pass as it was, both runs of each, ms):

| Matrix, transport | Deviance, before → now | Pearson, before → now |
| --- | --- | --- |
| PBMC 10k by cells, shared | 450, 490 → 413, 420 | 520, 585 → 414, 421 |
| PBMC 10k by cells, handed | 615, 685 → 573, 631 | 686, 763 → 584, 667 |
| PBMC 10k by genes, shared | 471, 497 → 411, 436 | 590, 568 → 412, 452 |
| PBMC 10k by genes, handed | 650, 709 → 612, 675 | 728, 781 → 602, 661 |
| 150,000 cells of Suo by cells, shared | 416, 430 → 457, 402 | 401, 414 → 404, 355 |
| 150,000 cells of Suo by cells, handed | 750, 854 → 793, 773 | 737, 798 → 641, 757 |
| 150,000 cells of Suo by genes, shared | 203, 221 → 181, 189 | 170, 180 → 161, 147 |
| 150,000 cells of Suo by genes, handed | 347, 376 → 330, 344 | 262, 260 → 234, 246 |

The rates of the phases new in it (`keep`, `totalRows`, `totalCells`, `totalsFold`, `totalLogs`, `distinct`) are the
geometric means of these runs' two matrices. Against scanpy 1.11.5 on PBMC 10k (2,000 genes, Least cells 20, the lines
the method prints run as printed): Pearson residuals, seurat and cell_ranger 2,000 of 2,000, in two batches too
(Pearson residuals with a clip given);
seurat_v3 1,999, in two batches 1,998 (the loess fitted at every gene); Pearson residuals within 5.9e-8 and every rank
equal, no gene ranked and not selected in one batch. In two batches of 4,707 and 7,062 cells with no clip given,
Pearson residuals share 1,991: scanpy clips the second batch at the first one's √n, and with each batch run in scanpy
at its own the 2,000 genes, the ranks and the batches are the run's. The deviance is within 1.5e-12 of its closed form
on the genes kept, the same 2,000 genes.

**Gene selection's table** (`computeInline`, 20,000 × 2,000 counts at 10 %,
500 genes, median of 7, load 6.3 → 5.6; before / after the flavour table, ms):
seurat 241–244 / 242–259; cell_ranger 342–345 / 342–353; seurat_v3 195 /
189–193; Pearson 431–447 / 425–430; deviance 587–609 / 582–599: no change beyond
noise.

**QC flags' tests against mutants**: before, 29 tests of `numerics-prepare`,
`compute-validation-qc-flags` and `compute-diagnostics-contract` passed under
each of eight mutations (the kernel's `no_deviation` forced to 0, the deviation
note's or the per-group note's condition false, the diagnostic's note removed,
its reference-line guard forced true, the program's deviation guard removed, the
mitochondrial rule two-sided, `>=` for `>` on the share); after, 31 tests and
every mutation fails at least one. A planted entry in a copy of the fixture
fails the float32 test (a mitochondrial difference 1e-2 from the logit cut,
counted or not; an outlier difference 1e-2 from total counts' cut; a cell with
counts among those that make the top share's cut no number); a planted
difference 5e-7 from the cut passes.

**Size factors** (2026-12-10). On 600 cells × 300 genes (targets 10,000 and 2,471.5, shares 0.05 and 0.12, sparse and
dense, stored by cells and by genes) every factor is bit-equal to scanpy 1.11.5's `norm_factor` (the bar is one float32
step), and the genes left out are the same (31 and 5). On Suo, scanpy leaves out 3,249 genes at 0.05 (160,940 cells then
have no total, factor 0) and 1,311 at 0.1 (1,156 cells), and the page's runs answer the same four numbers. The runs at
Suo (Chromium, one run each, load 6.1 to 6.9; no frame over 17 ms):

| Run | Took | Priced | Peak priced / counted |
| --- | --- | --- | --- |
| shared, every gene | 2,290 ms | 1,922 ms | 307 / 282 MB |
| shared, highly expressed left out at 0.05 | 4,444 ms | 4,688 ms | 946 / 619 MB |
| shared, at 0.1 | 4,519 ms | 4,405 ms | 946 / 619 MB |
| handed, every gene | 2,285 ms | 1,711 ms | 401 / 342 MB |
| handed, at 0.05 | 4,422 ms | 4,876 ms | 1,677 / 1,024 MB |
| handed, at 0.1 | 4,521 ms | 4,421 ms | 1,677 / 1,024 MB |

The rates `highly-expressed` and `size-factors` state are borrowed from phases of the same work (`matrix-totals`',
`codes-at`'s) until a page's own runs take their place.

#### Opening a file with no embedding

**Opening** (the reader's open as the worker runs it; median of 7; load 148, so
the bytes are the measure): h5ad 20,000 × 2,000 sparse 1,198,728 bytes with no
embedding against 1,293,952 with `X_umap`; Loom 49,594 against 54,458; a Seurat
`.rds` 11,180 against 16,186; a Cell Ranger 3 MatrixMarket folder 6,636 against
14,219. No opening with no embedding reads more than the same input with one,
and each reads exactly what its refusal had already read.

**The scene** (Suo opened whole, shown on `X_umap_3d`, then its mapping emptied,
then given back; Chromium, load 7.2–7.8): renderer points 561,947 → 0; GPU bytes
11.27 MB → 4 B; frames drawn in 2 s at rest 3 → 0 (122 animation frames, the
longest 18 ms). Emptying the mapping 11.1 ms; the first layout 21.4 ms
synchronous and 27.4 ms to the first frame; a dimension switch 7.2 ms.

**The names digest** (Suo's 561,947 obs names, 35 bytes each, in memory; load
4.8): JavaScript 47 ms, Python 170 ms, R 1,970 ms; the three agree on Suo and on
eight names with every tail length, an empty and a non-ASCII name. Through the
reader on Suo's folder (load 33): every cell 316 ms, a uniform subsample of
100,000 cells 149 ms, a second ask 0.07 ms (kept); the PBMC's 11,769 names 7–8
ms (207 KB read).

**The packages' writers** (`prepare()` / `cellucid_prepare()` to a Zarr folder,
median of three): the PBMC (no embedding) 5.66 s and 31,242,496 bytes in Python,
7.73 s and 31,121,805 bytes in R (load 15–17), where both refused it before;
Pancreas's store is byte for byte the size it was.

#### The median target of the expression values

**The median** (Suo, Node, load 72): `fillObsValues('total_counts')` over every
cell into a shared float64 target 36.3 ms (worst 41.9); the median of those
totals 6.8 ms. Suo's stored `total_counts` median is 136 over 561,947 cells.

### Tried and reverted

| What | Why it went |
| --- | --- |
| A missing value taken as one of a row's zeros when ranking its largest values | It gave a share above 100 % on a row with a missing value |
| Refusing `n_top_genes` null for the ranking flavours | The options' grid made it a refused recipe |
| `hvg-select` reading its own output to write the positions | No unit reads an output; one unit writes both from a local selection |
| Gene selection's finished moments as an output later phases read | On handed-over buffers only the first member holds an output; they are state |
| Tiling PCA's dense passes | The same bits and no faster at 2,000 genes |
| Keeping PCA's entries as one bit a cell and gene, and a byte an entry | As fast, but 12.5 bytes an entry where 1 % is stored |
| Room for the bytes PCA's kept entries are expected to take | Suo took 1.3 times that: a quarter of the matrix found no room and was read 23 times more (405 s where the build before took 174) |
| Keeping each entry's value between PCA's two by-cells phases | Handed over, the buffer would reach every member after each block, doubling the relay |
| Rounding PCA's loadings from the handoff in `elements` | A handed-over output is a port, read once; the few small outputs are read into the page instead |
| The near-empty droplets as extra barcodes beside 3,000 typed cells | The file is the stated size: 2,980 typed and 20 near-empty |
| Summing the names in the page | The page holds no name of a file read in parts; the worker reads them by blocks |
| Asking the obs index through `readObsNames({rows})` a block | A range that is the whole index is read and kept whole by that method, which the digest must not do |
| Positioning the empty view from frames while nothing was drawn | The frame loop returned before it resolved the presented layout; it now resolves it in that branch too (the selection bar over the no-dataset scene had the same defect) |
| A row check inside each of `resolve_obs` and `resolve_expression` | Every count checked twice, and the first refusal depended on the order the components were resolved; one `cells_of` over all of them |
| A wait for the viewer's point count in the catalog check | It is the open cell count in the empty view too; the check reads `hasLayout` |
| One set of references for every node type of the cluster: OpenBLAS's kernel pinned to Haswell, numpy's AVX-512 loops off and one thread | Nine generators still wrote other bytes on a Xeon 6248R node than on an EPYC 9745 one; the references are of one node type instead (Decisions, 2026-12-20) |

#### The median target of the expression values

| What | Why it went |
| --- | --- |
| Taking the median through `prepares` | Its step would go out of date (Decisions) |
| A key with the rule in it (`normalized@median:2471.5`) | Two rules giving one total give the same values |

### Known limits and open items

- The finish of QC metrics is one unit; its cost grows with the cells.
- `percent_top` above the gene count is computed (100 %) where scanpy raises,
  with no note.
- seurat_v3's trend is not drawn in its diagnostic (the record holds no fit).
- **On the seeded matrix no cell lies near a float32 cut**, so the "within
  1e-6" branch of QC flags' float32 bar is held by a planted copy only; the bar
  is checked by every regeneration of the reference.
- Pearson's `H` and `A` are `n × l` each (270 MB each at Suo's size), declared
  before the distinct totals are known.
- The scores of a `zero_center: false` PCA are `X·V`; their variances are those
  of the scores (ddof 0), not ordered.
- `compute-validation-pca` takes about 70–85 s in one thread; it runs in the full
  contract suite, not in the core set.
- The synthetic model is easy for clustering (ARI 1.0): it does not grade a near
  miss, which is what the PBMC is for; its density is far above a real 10x
  file's.
- The PBMC walk runs where a datasets checkout is (locally and at the gate);
  the hosted CI runs the synthetic walk.
- The PBMC's licence could not be read from 10x's page at download (HTTP 429);
  the citation is 10x's standard attribution, the licence the owner's
  confirmation.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

#### Opening a file with no embedding

- A data-mapping transaction that fails after the kept views were retired for a
  move to no layout cannot put them back; only a defect in clearing can fail
  there, and Undo brings them back from its `views` value.
- The names basis cannot tell two exports with the same names in the same order
  but other values apart; it applies only where there is no stored embedding.
  A names digest reads every open cell's name once per save, check or publish,
  never on autosave.
- `noEmbeddingNotes()`'s detail lists the file's `obsm` as opened; a computed
  latent mounted later is not in it.
- The figure's "fit the frame to the cells" keeps its own refusal when no cell
  is drawn, which also covers cells hidden by a filter.
- Kept data this made again: {ref}`compute-record-store`, Known limits.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The methods' words | `app/compute/methods/qc-metrics.js`, `qc-flags.js`, `highly-variable-genes.js`, `pca.js`, `shared.js` | `compute-methods-contract`, `compute-registry-contract` |
| Their numbers | `app/compute/kernels/qc-metrics.js`, `qc-flags.js`, `highly-variable-genes.js`, `pca.js`, `counts.js`; `numerics/programs/qc-pass.js`, `qc-flags.js`, `hvg-pass.js`, `hvg-select.js`, `pca-krylov.js` | `compute-validation-qc-metrics`, `compute-validation-qc-flags`, `compute-validation-highly-variable-genes`, `compute-validation-pca`, `numerics-prepare`, `numerics-programs` |
| The counts and the totals | `app/utils/field-roles.js` (`countsMatrix`, `captureField`), `data/library-sizes.js` (`totalsSourceOf`, `factorsOf`) | `field-roles`, `expression-transform` |
| Size factors | `app/compute/methods/normalize-total.js`, `kernels/normalize-total.js`; `numerics/programs/highly-expressed.js`, `size-factors.js` | `tests/compute-validation-normalize-total.test.mjs` (the reference `prepare-reference.json` `sizeFactors`) |
| Gene families | `app/analysis/shared/gene-sets.js` (`GENE_FAMILIES`, `QC_FAMILY_KEYS`, `countGeneFamilies`) | `compute-validation-qc-metrics` |
| References | `scripts/compute-references.lock`, `generate-counts-fixtures.py`, `generate-prepare-fixtures.py`, `generate-pca-reference.py`, `generate-pbmc-reference.py`; their one platform, `scripts/lib/reference_platform.py` | each generator's `--check`, on that platform |
| Gene selection's flavours | `numerics/programs/hvg-flavors.js` (`HVG_FLAVORS`, `flavorOf`), `app/compute/candidates.js` (`matrixRead`), `app/compute/methods/shared.js` (`formReadsCounts`, `ruledOutWithoutCounts`, `nonFiniteSentence`) | `compute-methods-contract` (the flavours of the table offered, ruled out, shown, recorded, written and ranked by), `compute-validation-highly-variable-genes` |
| Scale and a long day of Prepare | | browser `compute-scale.spec` (alone), `compute-long-day.spec` |
| Opening, the hint, the detail | `data/anndata/views/refusal.js`, `data/anndata-reader-worker.js`, `data/base-anndata-adapter.js`, `data/data-mapping.js`, `data/data-source.js`, `data/dimension-manager.js` | `data-mapping-conformance` (fixture version 10), `anndata-corpus-conformance`, browser `layout-view-formats.spec` |
| The scene and the moves | `rendering/viewer.js`, `rendering/viewer/viewer-contracts.js`, `app/state/managers/mapping-manager.js`, `app/ui/core/ui-coordinator.js` | browser `empty-dataset-state.spec`, `layout-view-formats.spec` |
| The empty view | `app/ui/modules/empty-view.js`, `app/compute/no-embedding.js` | browser `layout-view-formats.spec` |
| What needs positions | `app/dataset/positions-availability.js` (`positionsOf`, `positionsUnavailableReason`, `positionsRefusal`), `app/ui/core/ui-coordinator.js` (`publishPositions`, `setPositions`) | `positions-availability-contract` (the rule over every combination of its facts, its words never mixed, each mounted part told each state in turn: a new part is one row of its table), each refusing read's and action's contract in both states; browser `empty-dataset-state.spec` (with no dataset) and `layout-view-formats.spec` (with no embedding), one list of every control and action that needs positions (`tests/browser/helpers/positions.mjs`) |
| The names basis | `data/cell-order-digest.js`, `data/anndata/reader/names.js`; cellucid-python `anndata_session/_apply.py`; cellucid-r `R/session-apply.R` | `session-cell-order-digest-contract`, cellucid-python `test_session_cell_order_fingerprint_contract.py`, cellucid-r `test-session-golden-apply.R` |
| The packages | cellucid-python `prepare_data/_inputs.py`, `data_mapping.py`, `jupyter/_wire.py`, `session.py`; cellucid-r `R/inputs.R`, `R/data-mapping.R`, `R/viewer-protocol.R` | cellucid-python `test_prepare_anndata_contract.py`, `test_data_mapping_conformance.py`, `test_viewer_channel_contract.py`; cellucid-r core run |

#### The median target of the expression values

| What | Code | Tests |
| --- | --- | --- |
| The target | `data/expression-transform.js`, `app/state/managers/expression-values.js`, `app/state/domains/expression.js`, `app/actions/definitions/mapping.js` | `expression-transform`, browser `expression-values.spec` |

