# Connectivities (neighbor graph)

**Audience:** computational users
**Time:** 10 minutes
**Goal:** store a neighbor graph the viewer can draw and use.

## What to pass

`connectivities` is an optional **cells x cells** matrix of edge weights:

- a `Matrix` sparse matrix (recommended; any numeric or pattern class -- a
  pattern matrix gives every edge weight 1), or
- a dense numeric or logical base matrix (needs the `Matrix` package installed).

It is stored as `obsp['connectivities']`, the name scanpy uses, so the viewer
finds it without configuration.

## Rules

- **Shape:** exactly cells x cells.
  `connectivities must be 3 x 3 (one row and one column per cell), got 2 x 2.`
- **Weights:** finite and non-negative.
- **Self-loops are left out:** a cell joined to itself is no edge anyone can
  draw, so the diagonal is dropped (Seurat's `RNA_snn` has 1 there), as the
  viewer and `prepare()` drop it.
- **Exactly symmetric** in topology and weight (an undirected graph).
  `Connectivity matrix must be exactly symmetric: a directed neighbor graph (Seurat's '<assay>_nn', ...) is not one the viewer draws; ...`
- A stored zero is not an edge and is dropped (`Matrix::drop0()`).

With `data =`, the object's graph is chosen for you by the viewer's default
rule: one named `connectivities`, else Seurat's `<active assay>_snn`, else
another shared-nearest-neighbor graph (`<assay>_snn` or `SNN`, a
SingleCellExperiment `colPair` the same); {doc}`../e_integrations_recipes/index`.
Seurat's `seu@graphs[["RNA_snn"]]` can also be passed as it is. A directed
graph needs one step first:

```r
# A directed k-nearest-neighbor graph: make it symmetric (stays sparse).
graph <- (knn + Matrix::t(knn)) / 2
```

Avoid `pmax(knn, t(knn))` on large sparse matrices: `Matrix` turns it into a
dense matrix, which for 100,000 cells needs tens of gigabytes.

## The graph's record

`neighbors` is scanpy's record of how the graph was made, a named list
`list(connectivities_key = , params = list(use_rep = , n_neighbors = , method = , metric = , ...))`.
It is written as `uns['neighbors']`, the record scanpy's `tl.umap`,
`tl.diffmap`, `tl.paga`, `tl.draw_graph` and `Neighbors` read the graph
through; without it they find no graph. `params` are written as given (a
vector of length one as a single value; an integer stays an integer), and
`distances_key` is left out with the distances. With `data =`, the record is
the object's own: `metadata(x)$neighbors` (where zellkonverter carries an
AnnData's `uns`) or Seurat's `misc$neighbors`, or another entry there whose
`connectivities_key` names the graph written. With none, no record is
written: nothing then says how the graph was made.

## How it is stored

`obsp['connectivities']` is an AnnData `csr_matrix` of shape cells x cells:

- `data`: float32 weights
- `indices`: int32 column indices
- `indptr`: int32 row offsets

For a symmetric matrix the column-compressed arrays of R's `dgCMatrix` are
exactly the row-compressed arrays of the same matrix, so they are written
without reordering. Python reads it as `scipy.sparse.csr_matrix`.

## What the viewer does with it

The viewer reads the graph's edges when they are first needed, not when the
dataset opens, so a large graph does not slow opening. `cellucid_prepare()`
stores one graph, under `connectivities`.

## Next

- {doc}`08_vector_fields_velocity_displacement`
- The same topic for Python, `cellucid.prepare()`: {doc}`../../python_package/c_data_preparation_api/07_connectivities_knn_graph`
