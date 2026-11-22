# Tutorial: from a raw 10x file to named clusters

**Audience:** anyone with a Cell Ranger output and no analysis yet
**Time:** about 15 minutes, most of it reading the results
**What you’ll do:** open a raw count matrix with no embedding, find and hide the
poor cells, select genes, compute PCA, a UMAP and clusters, find each cluster’s
marker genes and name the clusters after their cell types, then save it all,
in the browser, with nothing installed

**Prerequisites:**
- A browser. The data is the **10k PBMCs, healthy donor (10x Genomics)**
  sample; your own Cell Ranger `.h5` works the same way ({ref}`tutorial-own-file`)

This is the first workflow of Single-cell Best Practices, done with
{doc}`Compute <14_compute_methods>`: quality control, gene selection, PCA,
neighbors, UMAP and Leiden clusters, then markers. Every step adds data to the
dataset as scanpy would (`obs['total_counts']`, `var['highly_variable']`,
`obsm['X_pca']`, `obs['leiden']`) and is one step of the history you can undo.
The numbers in bold below are those of the reference chain, scanpy and Best
Practices' rules run on the same file, which Cellucid's own run of these steps
is tested against; the same steps on the same file give the same results in
every browser.

% Each number in bold is the reference's (cellucid tests/fixtures/compute/
% pbmc10k-reference.json); tests/compute-tutorial-contract.test.mjs holds it.

:::{admonition} The data
:class: note

10x Genomics’ public dataset *10k PBMCs from a Healthy Donor (v3 chemistry)*:
peripheral blood mononuclear cells of one donor, the filtered feature-barcode
matrix Cell Ranger 3.0.0 wrote, **11,769 cells × 33,538 genes** of raw counts,
and nothing else (no embedding, no clusters, no cell metadata). Cellucid serves
it unchanged, under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
licence. Cite it as: *10k PBMCs from a Healthy Donor (v3 chemistry), Single Cell
Gene Expression Dataset by Cell Ranger 3.0.0. 10x Genomics. 2018.*
([10x Genomics](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0));
the **Dataset** box shows the same citation. Where it comes from and how it is
pinned: {doc}`../b_data_loading/12_sample_dataset_provenance`.
:::

---

## 1. Open the file

In the **Session** panel, under **Open data**, choose **10k PBMCs, healthy donor
(10x Genomics)** from **Sample dataset**. The **Dataset** box says 11,769 cells
and 33,538 genes.

The view is empty: **No embedding yet · Compute one**. A raw Cell Ranger file
holds counts, not coordinates, so there is nothing to draw yet. Everything
else is there: the cells, the genes and their counts. You could press
**Compute one** now: it opens UMAP, which computes a gene selection, PCA and
neighbors first, with their defaults, on every cell. The steps below do the
same one at a time, so you see each result, and leave the poor cells out first.

```{figure} ../../../_static/screenshots/analysis/compute-empty-view.svg
:alt: Placeholder for a screenshot of the empty view of the 10k PBMC sample just opened: the line No embedding yet with its Compute one button and (i), and the sidebar's Analysis panel closed.
:width: 480px

The 10k PBMC sample just opened: a raw Cell Ranger file, with no embedding.
```

## 2. QC metrics: how good is each cell?

Open the **Analysis** panel, then **Compute › Prepare**. **Method** is **QC
metrics**. Leave its options as they are (the three **Gene families**:
mitochondrial, ribosomal and hemoglobin genes, each chip with the number of
genes it names; **Top genes** 20) and press **Run**.

It reads the counts once and adds, for every cell, its total counts, its
number of genes, the share of its counts its 20 largest genes hold and the
share of each family (`total_counts`, `n_genes_by_counts`,
`pct_counts_in_top_20_genes`, `pct_counts_mt`, …), and for every gene the
cells it is in and its mean. In **Computed**, open the result: half the cells
have more than **6,521 counts** and **1,906 genes** (the medians). Its plot,
**Total counts against genes**, colors each cell by its mitochondrial share:
the cells with few counts, few genes and a high share are dying or broken.

```{figure} ../../../_static/screenshots/analysis/compute-qc-metrics-counts-against-genes.svg
:alt: Placeholder for a screenshot of a QC metrics result's details on the 10k PBMC sample, its plot Total counts against genes with each cell colored by its mitochondrial share, Expand below it.
:width: 480px

Total counts against genes, each cell colored by its mitochondrial share.
```

## 3. QC flags: which cells are outliers?

In the same row, choose **QC flags** and press **Run**. It reads the QC metrics
you just computed, not the matrix, and flags a cell as an `outlier` when its
log1p total counts, log1p genes or top-20 share lie more than 5 median absolute
deviations from the median, and as an `mt_outlier` when its mitochondrial
fraction lies more than 3 deviations above the median and its share is above
8%. This file names no sample, so every cell is held to one set of thresholds.

On this file it flags **915 outliers** and **997 mitochondrial outliers**,
**1,204 cells** in all (a cell can be both). The thresholds are in the
result’s plot, **Thresholds per sample**, one metric at a time: a cell is an
outlier below about **1,271** or above about **33,450** total counts, below
about **552** or above about **6,570** genes, or with a top-20 share outside
**15.0%** to **37.4%**; a mitochondrial outlier above a mitochondrial share of
about **15.5%**.

```{figure} ../../../_static/screenshots/analysis/compute-qc-flags-thresholds.svg
:alt: Placeholder for a screenshot of a QC flags result's details on the 10k PBMC sample: the plot Thresholds per sample, a histogram of log1p_total_counts with its lower and upper bounds dashed, and the Metric and Group picks above it.
:width: 480px

The thresholds of one metric, its bounds dashed.
```

## 4. Hide the flagged cells

A flag removes nothing: you decide what to do with it. Here, leave the flagged
cells out of everything that follows. In **Coloring & filtering**, color by
`outlier` and, in its legend, untick `true`; then color by `mt_outlier` and
untick `true` there too. **10,565 cells** stay visible. (To keep them all,
skip this step and leave **Cells** on *All open cells* below.)

```{figure} ../../../_static/screenshots/analysis/tutorial-pbmc-outliers-hidden.svg
:alt: Placeholder for a screenshot of the Coloring and filtering panel on the 10k PBMC sample, colored by the field outlier, its legend with true unticked and false ticked, and the count of visible cells, 10,565.
:width: 480px

The flagged cells hidden: `true` unticked in the legend of `outlier` (and of
`mt_outlier`).
```

## 5. Gene selection: which genes vary?

Back in **Compute › Prepare**, choose **Gene selection**, set **Cells** to
**Visible cells** and press **Run**. **Flavor** is Automatic, which on counts
is the **binomial deviance**, the method Best Practices advises: it ranks each
gene by how far its counts are from what a gene expressed the same in every
cell would give, and selects the top **4,000**, among the genes in at least 20
of the cells. It writes `var['highly_variable']` and `var['binomial_deviance']`,
and the selection becomes the dataset’s highly variable genes.

Its plot, **Deviance of each gene**, shows every gene’s deviance against its
rank, the 4,000 selected apart from the rest and the cut dashed: a long tail of
genes with little deviance is what the selection leaves out.

```{figure} ../../../_static/screenshots/analysis/compute-gene-selection-deviance.svg
:alt: Placeholder for a screenshot of a gene selection result's details on the 10k PBMC sample: the plot Deviance of each gene, every gene's binomial deviance against its rank, the 4,000 selected genes apart from the rest and the cut dashed.
:width: 480px

Every gene’s deviance against its rank; the 4,000 selected stand apart.
```

## 6. PCA: a latent space

Choose **PCA**, set **Cells** to **Visible cells**, and press **Run**. It reads
the 4,000 selected genes, normalises each cell’s counts to **Normalized to**
(10,000 here; *Median* takes the median of the cells’ totals instead, as Best
Practices advises), takes log1p, centres each gene and computes 50 principal
components. The status line said how long, and its (i) how many times it reads
the matrix and whether it holds the selected genes in memory to read them once.

It writes `obsm['X_pca']`, `varm['PCs']` and `uns['pca']`, and becomes the
dataset’s latent space. Its plot, **Variance by component**, shows how much of
the variance each component explains (the first, **13.9%**), with the elbow
where the curve flattens: the components after it carry little structure.

```{figure} ../../../_static/screenshots/analysis/compute-pca-variance.svg
:alt: Placeholder for a screenshot of a PCA result's details on the 10k PBMC sample: the plot Variance by component, a bar for each of the 50 components with the cumulative share as a line, the elbow and the components neighbors read marked.
:width: 480px

The variance of each component, the elbow marked.
```

## 7. UMAP and Leiden clusters

Open **Compute › Neighbors and embeddings**, choose **UMAP**, set **Cells** to
**Visible cells** and press **Run**. Its status line says **Needs neighbors**:
it computes the neighbor graph of the PCA first (15 neighbors a cell), then the
layout. The UMAP is the first embedding of this dataset, so it becomes the
view.

Then open **Compute › Clustering**, set **Cells** to **Visible cells** and press
**Run**. **Leiden clusters** at resolution 1 divides the visible cells into
clusters, and the view is colored by them (`obs['leiden']`). How many depends
on the resolution and the seed, not on the browser: the populations below are
what they hold.

```{figure} ../../../_static/screenshots/analysis/tutorial-pbmc-umap-leiden.svg
:alt: Placeholder for a screenshot of the 10k PBMC sample's computed UMAP in the view, colored by the Leiden clusters, with the legend of the clusters in the sidebar.
:width: 480px

The computed UMAP, colored by the Leiden clusters.
```

## 8. Marker genes, and names

Markers are compared on log-normalised values, as Best Practices takes them.
In **Session › Data mapping › Expression values**, turn on **Normalize** and
**Log transform**. (The Prepare results stay current: they read the counts.)

In **Analysis › Genes › Marker genes**, set **Group by** to `leiden` and run
it. Each cluster’s top genes name its cell type:

| Population | Markers to look for |
|---|---|
| T cells | `CD3E`, `CD3D`, `IL7R` |
| B cells | `MS4A1`, `CD79A` |
| CD14 monocytes | `CD14`, `LYZ` |
| FCGR3A monocytes | `FCGR3A`, `MS4A7` |
| NK cells | `NKG7`, `GNLY` |
| Dendritic cells | `FCER1A`, `CST3` |

Rename a cluster after its population with the pencil beside it in the legend
of `leiden` (several clusters can be one population: rename each, or merge
them). A rename is a step of the history like the rest.

```{figure} ../../../_static/screenshots/analysis/tutorial-pbmc-markers-named.svg
:alt: Placeholder for a screenshot of the Marker genes result of the leiden field on the 10k PBMC sample, with clusters renamed T cells, B cells, CD14 monocytes, FCGR3A monocytes, NK cells and Dendritic cells in the legend.
:width: 480px

Marker genes of the clusters, the clusters renamed after their populations.
```

## 9. Keep it

Everything you computed is in the history and in this browser: come back to
the sample and it is there. To take it elsewhere:

- **A session** (**State › Session › Share…**, then **Save file**): the whole
  history, with the computed results. The PCA and the neighbor graph are
  intermediates: shared with **Compute on open**, they travel as their recipes
  and are computed again where the file is opened ({ref}`compute-kept`).
- **An AnnData** (the History's **⋯ › Save AnnData with this state…**): the counts with every
  computed column, embedding, graph and record under scanpy’s keys, and the
  Marker genes result as scanpy’s `uns['rank_genes_groups']`. scanpy reads it
  as its own: `sc.pl.umap(adata, color="leiden")`.
- **Python or R**: `cellucid.apply_cellucid_session_to_anndata()` (Python) or
  `cellucid_apply_session()` (R) writes the session’s results onto your own
  object read from the same file (`sc.read_10x_h5`, `Seurat::Read10X_h5`),
  computing nothing.

(tutorial-own-file)=
## Your own 10x file

Every step above works on your own Cell Ranger output. In **Session › Open
data**, press **Open…** and choose the `filtered_feature_bc_matrix.h5` from
your `outs/` folder (or the `filtered_feature_bc_matrix/` folder of
MatrixMarket files). It opens to the same empty view, read in your browser:
nothing is uploaded. A file with an antibody capture or other feature types
beside gene expression reads the gene expression. A file that names its
samples in a column (an AnnData from scanpy, a Seurat object) has QC flags take
the thresholds within each sample.

---

## Related pages

- What each method computes, its options and how it differs from scanpy: {doc}`14_compute_methods`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- Marker genes: {doc}`08_analysis_mode_genes_panel`
- Opening Cell Ranger and Loom files: {doc}`../b_data_loading/18_open_loom_and_10x`
- Expression values: {doc}`../b_data_loading/13_data_mapping`
