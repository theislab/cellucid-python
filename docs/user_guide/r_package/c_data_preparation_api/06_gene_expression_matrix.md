# Gene expression (`X`)

**Audience:** everyone who wants gene search and gene coloring
**Time:** 10 minutes
**Goal:** pass expression in the right orientation and know how it is stored.

## What to pass

`gene_expression` is an optional **cells x genes** matrix:

- a sparse `Matrix` matrix (`dgCMatrix` and any other sparse numeric class), or
- a dense numeric matrix, a dense `Matrix`, or a numeric `data.frame`.

It must have one row per cell, in the cell order of the embeddings. With
`data =`, an object's expression is read as it is (Seurat's `data` layer, else
`counts`; a SingleCellExperiment's `logcounts`, else `counts`, else the first
assay), with no transposing by you. Seurat and SingleCellExperiment keep
expression as genes x cells, so a matrix you take out of one yourself is
transposed first:

```r
expr <- Matrix::t(Seurat::GetAssayData(seu, layer = "data"))
```

A wrong row count is refused with a reminder:

```text
gene_expression has 2000 rows, but embedding 'X_umap' has 5000. gene_expression is cells x genes; transpose a genes x cells matrix with t().
```

A square matrix in the wrong orientation cannot be detected from its shape;
check `nrow(expr)` against your cell count yourself.

Which values to pass is your choice: the viewer shows what you store.
Normalized, log-transformed values (Seurat's `data` layer, a
SingleCellExperiment's `logcounts`) are the usual choice for coloring.

(layers-r-prepare)=
## Layers beside `X`

`layers =` stores more matrices of the same cells and genes, each as
`layers/<name>`, laid out as `X` is. The spliced and unspliced counts are what
the viewer computes **RNA velocity** from
({doc}`../../web_app/h_analysis/14_compute_methods`):

```r
cellucid_prepare("pancreas.zarr", "zarr", data = object, dataset_id = "pancreas", dataset_name = "Pancreas",
                 modalities = "RNA", layers = c("spliced", "unspliced"))
```

- **Seurat:** a name is a layer of the written assay (`"counts"`), or another
  assay of that name, as tools that count spliced and unspliced reads leave
  them: its `counts`, else its `data`, put in the order of the written assay's
  genes. An assay that lacks one of those genes is refused.
- **SingleCellExperiment, SummarizedExperiment:** a name is an assay.
- **Several modalities:** name them by modality:
  `layers = list(RNA = c("spliced", "unspliced"))`.
- **Without `data`,** or for a matrix the object does not hold: a named list of
  cells x genes matrices, `layers = list(spliced = s, unspliced = u)`, each
  with a column per column of `gene_expression`. `gene_identifiers` then keeps
  the same genes of each.

The viewer still opens on `X`; **Session › Data mapping** and the methods of
**Compute** read a layer by its name. Each layer adds about as much to the store
as `X` does, and nothing to what opening it reads.

**A viewer needs no `layers` for the counts.** `cellucid_view()` and
`cellucid_serve()` show an object's `counts` beside its `data` (or `logcounts`)
as they are, for each assay that has both: doublets, QC metrics, normalization,
highly variable genes by `seurat_v3` and comparisons of samples read them. Other
layers are named here as for a file.

## How it is stored

Values must be within the float32 range (`Inf` is refused), and are stored as
float32 -- unless they are integer counts float32 cannot hold exactly: when
every value is a whole number and one exceeds 2^24 (16,777,216) in magnitude,
the whole `X` is stored as float64, so every count reads back as it was given.
The rule looks at the stored values (a sparse matrix's non-zeros, a dense
matrix's every value) of the genes that are stored, after `gene_identifiers`
has chosen them; Python's `cellucid.prepare()` applies the same rule. A pattern matrix (`ngCMatrix`, no values) is refused.

**`NA` and `NaN` are a missing value**: a gene not measured in a cell. They
are stored as `NaN` (one entry of a sparse `X`), drawn in the neutral gray of
"no value here", and left out of a gene's mean, fraction and test, which then
count the cells with a value. A missing value is not a zero: write `0` where
the gene was measured and not found. A computation that needs every value
refuses the matrix.

**Sparse input** is stored as `X`, an AnnData `csc_matrix`: column-compressed
with one column per gene, so each gene's values are one contiguous range.

- `X/data`: float32 values (float64 for counts above 2^24, as above)
- `X/indices`: int32 cell indices
- `X/indptr`: int32 offsets, one per gene plus one

(indices and offsets become int64 only if a matrix ever held 2^31 or more
stored values.) `data` and `indices` are chunked at 65,536 values, so reading
one gene fetches the few chunks that hold it. A stored zero is no value and
is dropped (as `Matrix::drop0()` drops it); the matrix stays sparse.

**Dense input** is stored as a dense float32 (or float64, as above) `X` array in tall, gene-major
chunks: each chunk holds up to 262,144 rows of one or a few genes.

See {doc}`09_cellucid_ready_anndata_specification` for every detail.

## Gene names and subsets

Gene names come from `rownames(var)` or `colnames(gene_expression)`;
`gene_identifiers` stores a subset; `var_gene_id_column` picks the names the
viewer shows. See {doc}`05_var_gene_metadata`.

## Each cell's total count

When `X` holds counts (every value a whole number of at least 0),
`cellucid_prepare()` (not `cellucid_view()`, whose page sums the counts once a
normalization asks) writes each cell's sum over the genes stored as
`obs['total_counts']` and records it in `uns['cellucid']['totalCounts']`
(`over = "stored genes"`), so the viewer normalizes a gene (to 10,000 counts
per cell or the median of the cells' totals, **Session › Data mapping ›
Expression values**) from one column instead
of reading every gene. Totals over a gene panel are not the cell's depth: name
the column computed over every gene before any was selected,

```r
cellucid_prepare("pbmc.zarr", "zarr", data = seurat, total_counts = "nCount_RNA")
```

recorded with `over = "all genes"`; it must hold, for every cell, a finite
total at least the sum of its stored genes. Beside
{ref}`estimated counts <estimated-counts>` (RSEM, Salmon, alevin) the totals may
hold fractions as the counts do; for those, only a column you name is recorded.
With several modalities name one
column of the cells' `obs` per modality, `total_counts = c(RNA = "nCount_RNA")`;
without it each counts modality gets `mod/<name>/obs/total_counts`. Where a
cell has a missing value its stored genes do not add up to its library: no
total is computed, and the web app normalizes such counts only by a column you
name. Totals
over every gene of the source's gene panel -- a targeted or integration panel,
more genes than are stored but not the whole transcriptome -- are named with
`total_counts_over = "source panel"` and recorded so (several modalities: one
value, or `c(RNA = "source panel")`). A column of the object's own named
`total_counts` is kept as given. The Python package's
`prepare(total_counts=)` writes the same; the contract is
{ref}`total-counts-spec`.

## Size

Expression is usually the largest part of a store. Each chunk is
zlib-compressed; on simulated data, 10 million stored values took about 33 MB
({doc}`10_performance_and_storage`). To make a store smaller, store fewer genes
(`gene_identifiers`, for example highly variable genes) -- the cell count is
what it is.

## Without expression

`gene_expression` is optional. Without it the store has no `X` and an empty
`var`; the viewer shows embeddings and `obs` fields but no genes.

## Next

- {doc}`07_connectivities_knn_graph`
- The same topic for Python, `cellucid.prepare()`: {doc}`../../python_package/c_data_preparation_api/06_gene_expression_matrix`
