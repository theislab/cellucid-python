# Multimodal data: MuData and the Modality select

**Audience:** anyone with CITE-seq, multiome or another experiment that
measured several kinds of features on the same cells  
**Time:** 5 minutes  
**What you’ll learn:** how to open a MuData file or an AnnData with its proteins
in `obsm`, how to see a gene beside its protein, how the **Modality** select in
Data mapping works, and what happens to cells a modality did not measure  
**Prerequisites:** none

A **modality** is one feature space measured on the cells: RNA, surface
proteins (ADT), chromatin peaks. The cells, their fields, embeddings and
neighbor graph are shared; the gene search finds the features of every
modality. Dot plot draws genes and proteins together; every other analysis over a
list of genes reads the modality that Data mapping maps ({ref}`features-in-analyses`).

---

## Open a MuData file

**Open… › File…** opens an `.h5mu`; **Open… › Folder…** (or a drop) opens a
MuData Zarr folder, and **File…** a MuData `.zarr.zip`. Links work as for any
file ({doc}`14_open_from_link`). Files written by mudata 0.2 and later open,
`.h5mu` and Zarr v2 or v3 alike, read in place.

| In the MuData file | In Cellucid |
|---|---|
| the global `obs` | the fields |
| each modality's own `obs` columns (`rna` › `leiden`) | fields named `<modality>:<column>` (`rna:leiden`), as mudata names a pulled column; a file `prepare()` writes of one modality calls it `leiden`, or `rna_leiden` ({ref}`why <one-modality-obs-names>`) |
| the global `obsm` (a joint embedding such as `X_wnn_umap`) | embeddings |
| each modality's `obsm` (`rna` › `X_umap`) | embeddings `rna:X_umap`, listed as `UMAP (rna)` |
| the global `obsp`, each modality's `obsp` | neighbor graphs (`rna:connectivities`) |
| `mod/<name>` | one modality each, in the file's `mod-order` |
| the masks mudata keeps of which cells each modality measured | fields `<modality>:measured` |

A `<modality>:<column>` field reads as the global column of its kind does,
with the cells the modality did not measure missing: a categorical keeps its
categories, a text or boolean column (plain or nullable) shows categories with
those cells under **Missing**, an integer column (plain or nullable) stays an
exact integer column with no value there, and a float column is NaN there. Its
new name, labels and colors are saved in the modality it belongs to
({doc}`../m_state_history/06_sharing_and_replay`).

A modality's graph (`rna:connectivities`) joins the cells that modality
measured. Without a global `obsp['connectivities']`, the dataset opens with
the graph of the modality it opens on (see
{doc}`13_data_mapping`, Neighbor graph); it is read from the modality as it is stored, a slab of cells at a
time for the edges and by row for the Neighbors tool, and is never copied
whole onto the dataset's cells.

mudata 0.4 and later keep each modality's columns in the modality only; the
`<modality>:<column>` fields show them, so a recent file's clusters appear as
they do in a file written by mudata 0.3. A MuData whose modalities share
features rather than cells (`axis` 1) is refused: Cellucid shows cells.

The dataset opens on its gene-expression modality: the first named `rna`,
`gex`, `gene expression`, `gene_expression` or `sct` (in any case), else the
first modality. A file written by `cellucid.prepare()` or `cellucid_prepare()`
may name another in its launch defaults (`uns['cellucid']['defaults']['modality']`).

---

(anndata-protein-tables)=
## An AnnData with its proteins in `obsm`

Most CITE-seq datasets published as `.h5ad` keep the RNA in `X` and the
antibodies' counts in an array of `obsm`. Such a table is a modality too: the
file opens as `rna` (its genes) and `prot` (the table), with nothing to
convert.

| In the AnnData | In Cellucid |
|---|---|
| `X`, `raw`, `layers`, `var` | the modality `rna` |
| `obsm['protein_expression']`, `obsm['ADT']`, `obsm['antibody_capture']`, … | the modality `prot` |
| `obsm['HTO']`, `obsm['hashtags']`, … | the modality `hto` |
| `obs`, every other element of `obsm`, `obsp`, `uns` | shared, under their own names |

A table is one when a word of its key names what it measured: `protein`, `prot`,
`ADT`, `antibody`, `CITE`; `HTO`, `hashtag`, `hashing`. A key that also names
something made from the measurements (`protein_pca`, `denoised_proteins`,
`X_totalVI`) stays an element of `obsm`, its columns fields of the cells
({ref}`obsm-columns-as-fields`). The proteins are named by the table's columns
(a data frame) or by the list the file keeps in `uns` (`uns['<key>_columns']`,
totalVI's `uns['protein_names']`); an array whose columns nothing names stays an
element of `obsm`: write the list and it is read
(`adata.uns['protein_expression_columns'] = names`). CELLxGENE's CITE-seq files
that keep the counts in `uns['antibody_raw.X']`, beside
`uns['antibody_features']`, are read the same way.

What Compute makes of a modality is kept with it, and an `.h5ad` has no place
for that. So **Save… › AnnData** writes such a dataset as a MuData, which
scanpy and muon read modality by modality, and **Into the folder it was opened
from** is off for it. `apply_session()` and `cellucid_apply_session()` write
into the object as it is
({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).

---

## A gene beside its protein

The gene search looks through every modality at once and says beside each
result which it is of. Type `CD3`: `CD3_TotalSeqB` *prot* is the antibody,
`CD3E` *rna* the gene.

1. Color by `CD3_TotalSeqB`.
2. **Keep view** in Compare views.
3. In the new view, color by `CD3E`.

Each view shows its own values with its own scale. A feature of a modality that
Data mapping does not map is named with it (`prot:CD3_TotalSeqB`) in the legend,
the view's title, filters and highlights. A session keeps it by that name.

**A protein's values** are its raw counts until you choose **CLR**, one click in
its legend or **Data mapping › Expression values › Proteins**: the centered log
ratio within each cell, which takes out how many antibodies a cell caught
altogether ({ref}`values-of-proteins`). Normalizing the genes never changes a
protein: its cell's total is no measure of depth.

**Where you have the run's raw droplets**, **Compute › Prepare › DSB** tells each
protein's background from the droplets with no cell. Its values are 0 at the background for
every protein, and **DSB** stands beside CLR in the same two places
({ref}`compute-dsb`).

**Gate on two proteins** with **Compute › Neighbors and embeddings › Two values
as axes**: choose `CD4` and `CD8a`, press **Run**, and select a population with
the lasso. The same cells are lit on the UMAP in the view beside it
({ref}`compute-value-axes`).

**Cluster by RNA and proteins together** with **Compute › Neighbors and
embeddings › Weighted neighbors**: press **Run**, then run UMAP and Leiden
clusters. Both read the graph joined from the two
({ref}`compute-weighted-neighbors`).

**Tell pooled samples apart** where each was stained with a hashtag of its own:
**Compute › Quality › Hashtag samples** gives every cell its sample, and says
which are doublets of two ({ref}`compute-hashtags`).

(features-in-analyses)=
### Which analyses take a protein beside the genes

Where one gene is chosen, a protein can be, and Dot plot draws both. Every other
analysis that reads a list of genes reads one modality:

| Reads | Where | A protein beside the genes |
| --- | --- | --- |
| One gene at a time | Color by, filters, highlights, **Detailed**, **Correlation**, **Two values as axes** | Taken as it is named: `prot:CD3_TotalSeqB`, in its own values |
| A list of genes, drawn | **Dot plot** | In a block of their own, with a color scale and a cutoff of their own ({ref}`proteins-beside-genes`). `PDL1` alone is the protein where no gene has the name |
| A list of genes, or all of them | **Marker genes**, **Differential expression**, **Gene signature**, **Samples**, Compute's scores | Map its modality first, below |

So Correlation draws a gene against its protein, and Detailed compares a protein
over your clusters, with the RNA mapped.

Such an analysis reads one matrix, whose genes are ranked, normalized or summed in one
unit. Name a protein in one and it is left out, and the page says whose it is and
what to do:

```text
"prot:CD3_TotalSeqB" is of "prot", and Gene signature reads one modality at a time, "rna" now:
map "prot" in Data mapping to use it here.
```

Once `prot` is mapped the list finds it under either name, `CD3_TotalSeqB` or
`prot:CD3_TotalSeqB`. PCA of the proteins reads every one of them but the isotype
controls and the hashtags ({ref}`compute-pca`).

---

## The Modality select

In the Session panel, open **Data mapping**, then **Genes**. A dataset of
several modalities shows **Modality** above **Expression**; a dataset of one
feature space never does. Each option names the modality, its feature count,
and how many cells it measured when that is not every cell:

```text
prot · 5 features · 36 of 44 cells
rna · 28 features
```

```{figure} ../../../_static/screenshots/data_loading/data-mapping-modality.png
:alt: The Data mapping group of a CITE-seq .h5mu with Genes open: a Modality select reading "rna · 28 features" above Expression, Gene names, Values and Highly variable genes, and Revert and Apply below.
:width: 488px

**Data mapping › Genes** of a CITE-seq `.h5mu`: **Modality** sits above
**Expression**, **Gene names**, **Values** and **Highly variable genes**,
which all follow the modality chosen. Choose one and click **Apply**.
```

Choose a modality and click **Apply**. Expression, Gene names, Values and
Highly variable genes then list that modality's matrices and columns, set to
its defaults, and Marker genes, Differential expression, Dot plot and Compute
read its features. A view colored by a gene of the modality mapped before keeps
it, named with its modality (`rna:CD3E`). Choosing back the modality in use
restores its choices.

A **cell the modality did not measure** has no value, not zero: colored by a
protein, it is drawn as missing, and an analysis does not count it as an
expressed zero. Proteins measured on 36 of 44 cells read NaN on the other 8.
An embedding of that modality has no position for them: a notice counts them as
*not among the cells of prot* when it is first shown. The Dataset box's
**Details** name the modality genes are read of and then the others, each with
its cells where it did not measure all: `rna; also prot (36 of 44 cells)`.

The modality is part of the data mapping, so a saved session restores it, and
a session of a multimodal dataset is refused on a file whose modalities
differ. A dataset of one feature space has no modality in its mapping: every
session saved before modalities existed still applies.

---

## The same select for 10x feature types

A 10x Cell Ranger matrix of several feature types (Gene Expression with
Antibody Capture) shows one modality per type, and a Cell Ranger 2 file of
several genomes one per genome ({doc}`18_open_loom_and_10x`). Each is a range
of the one matrix, so switching between them reads nothing twice.

---

## Where to go next

- {doc}`../h_analysis/27_tutorial_surface_proteins`: a CITE-seq file from its counts to gated cells, step by step.
- {doc}`13_data_mapping`: every group of the data mapping.
- {doc}`18_open_loom_and_10x`: Loom files and Cell Ranger output.
- {doc}`07_file_format_expectations`: every format Cellucid reads.
