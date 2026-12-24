# Tutorial: surface proteins, from CITE-seq counts to gated cells

**Audience:** anyone with RNA and surface proteins of the same cells (CITE-seq, 10x Feature Barcode)
**Time:** about 15 minutes, most of it looking at the results
**What you’ll do:** open a Cell Ranger file with 32 surface proteins, cluster the
cells by their RNA and their proteins together, show a protein beside its gene,
gate CD4 and CD8 T cells on their proteins, and tell each protein from its
background with the raw file of the run, in the browser, with nothing installed

**Prerequisites:**
- A browser. The data is the **5k PBMCs with surface proteins (10x Genomics)**
  sample; your own Cell Ranger output works the same way
  ({ref}`tutorial-own-cite-seq`)
- For step 6 alone, the raw file of the run, 153 MB, from the same page of 10x

If you know the Seurat or muon workflow, each step says what it stands for there.
The numbers in bold are those the R package dsb was run with on the same files,
which Cellucid's own DSB is tested against.

% Each number in bold is the reference's (cellucid tests/fixtures/compute/
% dsb-reference/background.json); tests/compute-tutorial-contract.test.mjs holds it.

:::{admonition} The data
:class: note

10x Genomics’ public dataset *5k Peripheral Blood Mononuclear Cells (PBMCs) from
a Healthy Donor with Cell Surface Proteins (v3 chemistry)*: the filtered
feature-barcode matrix Cell Ranger 3.1.0 wrote, 5,247 cells with the raw counts
of 33,538 genes and of 32 antibodies (TotalSeq-B), three of them isotype
controls. Cellucid serves it unchanged, under the
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) licence
([10x Genomics](https://www.10xgenomics.com/datasets/5-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-with-cell-surface-proteins-v-3-chemistry-3-1-standard-3-1-0)).
Where it comes from: {doc}`../b_data_loading/12_sample_dataset_provenance`.
:::

---

## 1. Open the file

Choose **5k PBMCs with surface proteins (10x Genomics)** among the samples of the
window Cellucid begins with (with another dataset open: **Session › Open data ›
Sample dataset**). The view is empty: a raw Cell Ranger file holds counts and no
coordinates.

The genes are what the dataset opens with. The proteins are there too, as a
second modality of the same cells: the gene search says **Genes or proteins…**.

:::{tip}
On your own data, hide the poor cells first, by their RNA: steps 2 to 4 of
{doc}`16_tutorial_counts_to_clusters`. This tutorial keeps every cell.
:::

## 2. One graph from the RNA and the proteins

A T cell and an NK cell can look alike by RNA and differ clearly by CD3; two
kinds of monocytes can be the other way round. **Weighted neighbors** asks of
each cell which of the two tells its neighbors better, and joins both in one
graph (Seurat’s `FindMultiModalNeighbors`).

1. Open the **Analysis** panel, then **Compute › Neighbors and embeddings**, and
   choose **Weighted neighbors** under **Method**.
2. Press **Run**. The line above it says that it computes what is missing first:
   the gene selection, a PCA of the genes and a PCA of the proteins. The isotype
   controls are left out of the second by themselves.

The message says in how many cells the RNA leads and in how many the proteins.
Each cell keeps its number (`obs['RNA.weight']`, 0 to 1).

## 3. A UMAP and clusters of that graph

1. In the same row choose **UMAP** and press **Run**. The view shows the map.
2. Open **Compute › Clustering** and press **Run** (**Leiden**). The view is
   colored by the clusters.

Both read the joined graph: it is the dataset’s neighbor graph now, and
**Session › Data mapping › Neighbor graph** says so.

## 4. A protein beside its gene

1. In **Coloring & filtering**, type `CD3` in the gene search. The antibody,
   `CD3_TotalSeqB`, and the gene `CD3E` are listed together, each with its modality.
   Choose the antibody.
2. In the legend, under **Values**, choose **CLR**. Raw counts say first how many
   antibodies a cell caught; the centered log ratio takes that out
   ({ref}`values-of-proteins`).
3. Press **Keep view** in **Compare views**, and color the other view by `CD3E`.

The protein colors the T cells evenly. The gene is missing from about three in
ten of them: a cell has few RNA molecules of a gene and thousands of its protein.

```{figure} ../../../_static/screenshots/analysis/tutorial-cite-seq-protein-gene.svg
:alt: Placeholder for a screenshot of the 5k PBMC sample with surface proteins in two views of its computed UMAP: the first colored by the antibody CD3_TotalSeqB as its centered log ratio, the second by the gene CD3E, with the legend of the second in the sidebar.
:width: 480px

CD3 on the same cells: the protein in the first view, its gene in the second.
```

## 5. Gate two populations

1. In **Compute › Neighbors and embeddings** choose **Two values as axes**. Under
   **X axis** choose **Gene or protein** and `CD4_TotalSeqB`; under **Y axis**,
   `CD8a_TotalSeqB`. Press **Run**.
2. The view shows every cell at its two values, as in flow cytometry. Draw around
   the cells high on CD4 and low on CD8a with the lasso
   ({doc}`../f_highlighting_selection/index`).
3. Press **+** beside the page in **Highlights**, and draw around those high on
   CD8a and low on CD4.

Each page is a group of cells for every analysis: Differential expression
compares the two. The cells between them on CD4 are monocytes, which carry some
of it: with the UMAP in a view beside this one, you see where the cells of a gate
lie.

```{figure} ../../../_static/screenshots/analysis/tutorial-cite-seq-gate.svg
:alt: Placeholder for a screenshot of the 5k PBMC sample with surface proteins with every cell at its CD4 and its CD8a, two highlight pages named CD4 T cells and CD8 T cells, and the cells of the second lit in the view.
:width: 480px

CD4 against CD8a as the centered log ratio, the gated CD8 T cells lit.
```

(tutorial-dsb)=
## 6. What is background: DSB

CLR compares the proteins of one cell with each other. It does not say whether
a cell has a protein at all, for antibodies stick to every cell a little. The
droplets that caught no cell say how much: **DSB** reads each protein against
them.

1. Download the raw matrix, *Feature / cell matrix HDF5 (raw)*, from the page of
   the dataset at 10x (above): `5k_pbmc_protein_v3_raw_feature_bc_matrix.h5`.
2. In **Compute › Prepare** choose **DSB**. Under **Raw droplets** press
   **Choose…**, then **Open raw droplets…**, and choose the file. It is read in
   your browser, in some seconds, and sent nowhere.
3. Press **Run**. The message says what it read:
   **32 proteins · 72,093 empty droplets · 3 isotype controls**.
4. In the legend of a protein, under **Values**, choose **DSB**.

Every protein is on one scale now: 0 is its background, and a value counts the
standard deviations above it, so a cell over 3 or 4 has the protein. Run **Two
values as axes** again: the cells with neither CD4 nor CD8a lie around 0 on both
axes.

## 7. Keep it

- **A session** (**State › Session › Save…**) opens elsewhere as it is here, the
  pages and the values of the proteins with it.
- **An AnnData** (the History’s **⋯ › Save AnnData with this state…**) is written
  as a MuData, which muon and scanpy read: the genes, the proteins with
  `layers['dsb']`, and what you computed.
- **Python or R**: `apply_session()` and `cellucid_apply_session()` write the
  same into your own object.

(tutorial-own-cite-seq)=
## Your own data

- **Cell Ranger**: choose the run’s `outs/` folder, and the raw file is found by
  itself in step 6. The `filtered_feature_bc_matrix.h5` alone works for steps 1 to 5.
- **An AnnData with the proteins in `obsm`**, a **MuData** or a **Seurat** object
  with an `ADT` assay opens the same way, the proteins a modality
  ({doc}`../b_data_loading/19_multimodal_mudata`).
- **Several captures**: give every raw file at once in step 6. They share one
  background, as they should when the cells were stained in one pool.

---

## Related pages

- Each method, its options and how it differs from the reference: {ref}`compute-weighted-neighbors`, {ref}`compute-value-axes`, {ref}`compute-dsb`
- Several modalities in one dataset: {doc}`../b_data_loading/19_multimodal_mudata`
- Marker genes: {doc}`08_analysis_mode_genes_panel`
