# Standard Pancreas sample dataset

Cellucid's public sample catalog includes the pancreas dataset used by the
[scVelo pancreas vignette](https://scvelo.readthedocs.io/en/stable/vignettes/Pancreas.html).
It is a complete known-good example for dimensional navigation, categorical and
continuous metadata, gene coloring, connectivity, and RNA-velocity rendering.
The catalog id is exactly `pancreas`.
It holds exactly 3,696 cells and 3,753 genes.

## Load it

1. Open Cellucid and choose **Pancreatic endocrinogenesis (scVelo)** among the
   samples (with another dataset open: **Session › Open data › Sample
   dataset**).
2. Wait until the name in the **Dataset** box changes to
   **Pancreatic endocrinogenesis (scVelo)**. Its summary line rounds the
   counts to **3.7K cells · 3.8K genes**; **Coloring & filtering** reports the
   exact **Showing all 3,696 cells**, and the box's **Details** list
   **3,753** genes.

The sample opens on its 2D UMAP with **Planar** navigation, restored from the
starting view the sample catalog names for it
(see {doc}`../l_sessions_sharing/04_official_sample_states`). Press **3D** in
the line **Map**, or key `3`, for its 3D UMAP.
Planar is what a 2D embedding gets anyway, so the starting view is not treated as
a mode you chose. Showing the 3D UMAP afterwards therefore moves
**Navigation → Mode** to **Orbit** for you. Pick a mode yourself and it stays
until you set it back to the dimension's own default. No camera path is created
or played automatically.

## Verify the scientific controls

The public dataset exposes:

- source-owned categorical observations `clusters_coarse` (5 categories) and
  `clusters` (8 categories);
- the derived categorical convenience alias `cell_type` (8 categories), whose
  category order and per-cell codes exactly equal source-owned `clusters`;
- source-owned continuous observations `S_score` and `G2M_score`;
- the derived continuous `total_counts`, each cell's total count over every
  one of the source's 27,998 genes, summed before the public selection keeps
  the highly variable ones (`uns['cellucid']['totalCounts']`, `"over": "all
  genes"`): the library size **Data mapping › Expression values** normalizes
  by, read as one column;
- 3,753 ordered, source-marked, nonconstant genes for on-demand coloring;
- 33,476 exact weighted connectivity edges, with scanpy's record of the graph
  (`uns['neighbors']`);
- three UMAP embeddings and the 50-component PCA, which is the dataset's
  latent space (`latentKey`); and
- one vector field, `velocity` (the `obsm` arrays `velocity_umap_1d`,
  `velocity_umap` and `velocity_umap_3d`, scVelo's names for it on
  `X_umap_1d`, `X_umap` and `X_umap_3d`), bound to the three UMAPs.

The embeddings the file holds in `obsm` (the store is
`anndata/pancreas.zarr` in `cellucid-datasets`):

| `obsm` key | Columns | Origin | Shown when it opens | Velocity |
| --- | --- | --- | --- | --- |
| `X_umap_1d` | 1 | derived | yes (1D default) | `velocity_umap_1d` |
| `X_umap` | 2 | source | yes (2D default) | `velocity_umap` |
| `X_umap_3d` | 3 | derived | yes (3D default) | `velocity_umap_3d` |
| `X_pca` | 50 | source | yes, components 1 and 2 as a 2D view, enabled by the starting view (it is the latent space, which the viewer does not show on its own; enable other components under **Data mapping → Embeddings**) | none |

The launch defaults in `uns['cellucid']['defaults']` are `X_umap_1d` for 1D,
`X_umap` for 2D, and `X_umap_3d` for 3D, and the starting view opens on the 2D
one. The `velocity` field carries one vector array for each of the three
UMAPs. Nothing is bound to `X_pca`: the build projects velocity onto the three
UMAPs only.

To inspect velocity, open **Visualization**, keep **Render mode** set to
`Points`, find **Vector field**, and enable **Show overlay**. The field
selector reports `velocity`. The overlay is a qualitative view of the
projected stochastic velocity; it does not replace scVelo's numerical
diagnostics or uncertainty checks.

```{figure} ../../../_static/screenshots/vector_field_velocity/pancreas-velocity-3d.png
:alt: The Pancreas sample in its 3D view colored by clusters with the velocity overlay running, and the Vector field controls open in the sidebar.
:width: 1440px

The standard Pancreas sample in its 3D (**Orbit**) view: `clusters` supplies
eight categories, **Show overlay** is on and the `velocity` field is drawn.
```

## What is source-owned and what is derived

The source is the commit-pinned E15.5 H5AD from the scVelo notebooks:

```text
https://raw.githubusercontent.com/theislab/scvelo_notebooks/f6cad69fd509be44c8453205309f4c3c3c37ba34/data/Pancreas/endocrinogenesis_day15.h5ad
```

Its exact 2D UMAP, 50-dimensional PCA, cell and gene order, four source-owned
observation fields (`clusters_coarse`, `clusters`, `S_score`, and `G2M_score`),
highly-variable-gene marker, expression values, and weighted connectivity graph
are retained as source-owned inputs. The public `cell_type` field is a derived
convenience alias of `clusters`, with exactly the same category order and
per-cell codes; it is not a fifth source-owned field. `total_counts` is
derived too, from the source's whole expression matrix, and pinned by its
digest. The 1D and 3D UMAPs are
independently optimized deterministic embeddings; neither is sliced, padded,
or copied from the 2D coordinates. Velocity is computed on a separate
analysis-only working copy and projected independently onto each exact
embedding. It never replaces the public expression inventory.

The source contains 27,998 ordered genes. The network payload intentionally
ships the exact 3,753 columns that are both marked
`highly_variable_genes == "True"` and nonconstant. This removes unmarked and
constant per-gene requests without changing cell order, selected-gene order, or
the selected expression values.

## Provenance and reproducibility

The canonical provenance is
[`sources/pancreas.json`](https://github.com/theislab/cellucid-datasets/blob/main/sources/pancreas.json)
in `cellucid-datasets`, the build contract of
`cellucid-datasets/scripts/build_pancreas.py`. It pins:

- the source commit, URL, SHA-256, byte size, and biological citation;
- deterministic embedding and velocity parameters;
- semantic digests for coordinates, vectors, metadata, genes, expression, and
  connectivity; and
- the `uns['cellucid']` the store carries, the published expression matrix,
  and the file count, total byte size, and SHA-256 store digest covering
  every file of `anndata/pancreas.zarr`.

The store measurements are recorded in `sources/pancreas.json` rather than
repeated here, because they change whenever the dataset is regenerated. Read them from
that file if you are verifying a build.

The build host and environment — Linux in the `cellucid-dev` container image
on an AMD EPYC 9745 processor, one thread for every numerical library, and the
exact Python and scientific-package set in `requirements-build.lock` — and
the exact Cellucid 0.9.10 producer-source digest, over the modules the build
executes, are pinned once for all ten built stores in
`sources/build-environment.json`. The processor is part of the pin because the
velocity projections and the 1D and 3D UMAPs follow it
({doc}`12_sample_dataset_provenance`, "Where the stores are built").

Every one of the ten built stores has a build contract of this kind (the two
10x PBMC files are published unchanged and pinned by a fetch record instead). The
build refuses to start on another host or in a different environment and
refuses to publish a store that does not match the recorded store digest, so
on that host Pancreas can be rebuilt and checked from the recipe in
`cellucid-datasets`. That pin covers the
producer and the output, not the upstream file itself, which the build
downloads from the URL above unless it is handed a local copy. The four
human atlases are rebuilt from integration outputs the dataset repository does
not redistribute.
{doc}`12_sample_dataset_provenance` states what is pinned for each sample.

The source data correspond to
[GSE132188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132188).
For scientific use, cite
[Bastidas-Ponce et al. (2019)](https://doi.org/10.1242/dev.173849) in addition
to the tools used in your analysis.

## Troubleshooting

- If the sample is not listed, the configured sample catalog is not serving the
  current `datasets.json`; include the footer **Build** value in a bug report.
- If the overlay controls are absent, confirm that the loaded dataset name is
  **Pancreatic endocrinogenesis (scVelo)** and that `Points` is the active
  render mode.
- If **Show overlay** disables after a dimension change, wait for that
  dimension's embedding and vectors to finish loading before retrying. The
  PCA view has no vectors.
- If points or flow look biologically surprising, compare the exact dimension
  with the scVelo analysis and inspect velocity confidence before interpreting
  directionality.

For the complete overlay control reference, see
{doc}`../i_vector_field_velocity/index`. For general sample and remote loading
failures, see {doc}`08_troubleshooting_data_loading`.
