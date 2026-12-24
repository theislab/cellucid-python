# Open Loom and 10x Genomics files

**Audience:** anyone with a `.loom` file or the output of Cell Ranger, Space Ranger or a Xenium instrument  
**Time:** 5 minutes  
**What you’ll learn:** how to open a Loom file, a 10x Cell Ranger `.h5`, a
Cell Ranger or Space Ranger `outs/` folder and a Xenium output folder directly, what Cellucid reads from
each, how the samples of a study open as one dataset with what is known of them,
and how a count matrix
with no embedding opens  
**Prerequisites:** none

Cellucid opens these files as they are: there is no conversion step. Each is
read in place, like an `.h5ad`: opening reads the file's structure and the
values the first view needs, and a gene or an embedding is read when you show
it ({doc}`07_file_format_expectations`).

---

## Loom (`.loom`)

**Open… › File…**, drop the file on the viewer, or paste a link to it
({doc}`14_open_from_link`). Loom 2.0.1 and 3.0.0 files open, whichever tool
wrote them: loompy (`loompy.create`, `adata.write_loom`), velocyto, SCENIC and
SCope, LoomExperiment, loomR and SeuratDisk.

| In the Loom file | In Cellucid |
|---|---|
| `/matrix` (genes × cells) | the expression matrix `X` |
| `/layers/<name>` (`spliced`, `unspliced`, …) | the layers, listed under Data mapping › Genes › Expression |
| a cell attribute with one value per cell (`ClusterName`, `nUMI`; also stored as a column vector, n × 1) | an obs field; an integer one named as a clustering (`ClusterID`, `Clusters`, `louvain`, as a text table's columns are read) is categorical, its numbers the categories |
| a cell attribute with one row per cell (`X_umap`, n × 2) | an embedding |
| coordinate columns: `_X` / `_Y`, `_tSNE1` / `_tSNE2`, `tSNE_X` / `tSNE_Y`, `umap_1` / `umap_2` | one embedding each: `X_embedding`, `X_tSNE`, `X_umap` |
| SCope's compound `Embedding`, `Embeddings_X` / `Embeddings_Y` | an embedding each, under the name SCope's `MetaData` gives it (`X_Scanpy UMAP`), else `X_embedding`, `X_embedding_<id>` |
| any other compound of numbers per cell (SCENIC's `RegulonsAUC`) | a table: each member is a field to color by (`RegulonsAUC[Sox2_(+)]`) |
| `CellID` | the cell names |
| `Gene` (repeats allowed) | the gene names, made unique as for any file |
| `/col_graphs/<name>` | a neighbor graph |
| `/attrs` (Loom 3) or the file's attributes (Loom 2) | `uns`; `title` names the dataset |

Loom 2.0.1 stores text as ASCII with character references (`&#233;` for
`é`); Cellucid shows the text it stands for. A file written with the matrix
as cells × genes (loomR's order) is recognized by the length of its
attributes and read without transposing.

```{figure} ../../../_static/screenshots/data_loading/loom-dataset-box.png
:alt: The Dataset box after a Loom file was opened: the title stored in the file, its cells and genes, "Loom (.loom) · this computer", and Details open with the file, its size, how it is read, and what it holds: four obs fields and a UMAP.
:width: 488px

A Loom file opened from this computer, with **Details** open. It is read in
place, as an `.h5ad` is: no *Read once* line and nothing kept. Its `title`
attribute names the dataset, and its `X_umap` cell attribute is the embedding.
```

**A Loom file with no embedding opens to an empty view**: a velocyto output,
for example, has only counts. Every cell, field and gene is there, and the view
says **No map yet · Make a UMAP**, with where a Loom file keeps an
embedding (an n × 2 `X_umap` cell attribute, or `_X` and `_Y`). Compute makes
one in the browser ({doc}`../h_analysis/14_compute_methods`).

A file is recognized as Loom by its attribute groups (`col_attrs`,
`row_attrs`), whatever its name. One without a two-dimensional `/matrix` is
refused as a Loom file that is not laid out as its format requires, naming
what is at `/matrix` (nothing, a group, or an array of another shape). The
same holds for a 10x matrix missing `data`, `indices` or `indptr`, and an
HDF5 file or Zarr store holding none of the formats Cellucid reads is said
to be that, listing them.

---

## 10x Cell Ranger: `filtered_feature_bc_matrix.h5` and `outs/`

A Cell Ranger count matrix holds counts and nothing to draw them with. Cell
Ranger computes a UMAP, a t-SNE, a PCA and clusterings beside it, in the
`analysis/` folder of `outs/`, and **opening the `outs/` folder** shows them:

1. In the Session panel, under **Open data**, click **Open…**, then
   **Folder…** (or drag the folder onto the viewer).
2. Choose the `outs/` folder itself (the one holding
   `filtered_feature_bc_matrix.h5` and `analysis/`).
3. The dataset opens on Cell Ranger's UMAP (`X_umap`, written by Cell Ranger
   3.1 and later), else its t-SNE (`X_tsne`); the PCA (`X_pca`) is listed
   under Data mapping, and each clustering (`graphclust`,
   `kmeans_<k>_clusters`) is a categorical field.

```{figure} ../../../_static/screenshots/data_loading/tenx-outs-window.png
:alt: The whole Cellucid window after a Cell Ranger outs/ folder was opened with Open… › Folder…: the Dataset box reads "Cell Ranger outs/ folder · this computer", and the canvas shows Cell Ranger's UMAP colored by its clustering, gene_expression_clusters.
:width: 1440px

A Cell Ranger `outs/` folder opened with **Open… › Folder…**: the Dataset box
reads *Cell Ranger outs/ folder · this computer*, the view is Cell Ranger's
UMAP, and it is colored by Cell Ranger's own clustering,
`gene_expression_clusters`, chosen under **Categorical fields**.
```

| In `outs/` | In Cellucid |
|---|---|
| `filtered_feature_bc_matrix.h5` (Cell Ranger 3 and later) or `filtered_gene_bc_matrices_h5.h5` (1 and 2) | the expression matrix, read in place |
| `analysis/umap/<…>_components/projection.csv` | `X_umap` |
| `analysis/tsne/<…>_components/projection.csv` | `X_tsne` |
| `analysis/pca/<…>_components/projection.csv` | `X_pca` |
| `analysis/clustering/<name>/clusters.csv` | the field `<name>` |
| `aggregation.csv` (`cellranger aggr`) | the field `sample`, and a field for each further column ([below](#the-table-of-the-samples)) |
| `spatial/` (Space Ranger) | the spots on the picture of the tissue ([below](#space-ranger-the-spots-on-the-tissue)) |
| barcodes | the cell names |
| feature names, ids, types and genome | the gene names; `var` columns `gene_ids`, `feature_types`, `genome` (as `scanpy.read_10x_h5` names them) |

Projections, clusterings and spot positions are matched to the matrix by
barcode. A cell a projection does not list is not drawn in it, and a notice
counts such cells; a cell a clustering does not list has no category. The CSVs
are streamed into typed columns, so their length is bounded by memory alone:
a 10-million-cell folder's analysis (560 MB of CSV) is read in its bytes and a
few bytes a cell.

A folder that holds several runs (`S1/outs/` beside `S2/outs/`, or the
`per_sample_outs/` of `cellranger multi`) opens as one dataset of all of them,
or as one of them ([below](#open-several-samples)).

A `.h5` written by R (DropletUtils' `write10xCounts()`) stores its matrix in
one piece. A large one is read once as it opens, the opening saying how much,
and kept in this browser: the next opening takes a moment
({ref}`which-formats-are-read-in-parts`).

A matrix of several **feature types** (Gene Expression with Antibody Capture
from CITE-seq, CRISPR Guide Capture, Multiplexing Capture) opens on Gene
Expression and shows a **Modality** select under Data mapping › Genes, one
modality per feature type ({doc}`19_multimodal_mudata`). A Cell Ranger 2 file
of several genomes has one modality per genome.

### Space Ranger: the spots on the tissue

Space Ranger's `outs/` folder (Visium, {ref}`Visium HD <open-a-visium-hd-folder>`) opens the same way and holds the slide
too, in `spatial/`. Where the folder has a UMAP or a t-SNE it opens on that, and
**Show tissue** in the notification shows the slide; else it opens on the slide.
Everything on {doc}`../c_core_interactions/10_tissue_sections` works on it: the
picture under the spots, their true size, the scale bar.

| In `outs/spatial/` | In Cellucid, as `scanpy.read_visium` reads it |
|---|---|
| `tissue_positions.csv`, or Space Ranger 1's `tissue_positions_list.csv` | the embedding `spatial`: each spot at its pixel (column, row) in the full-resolution image; the fields `in_tissue` (1 where tissue covers the spot), `array_row` and `array_col` (its place on the slide's grid) |
| `tissue_hires_image.png`, `tissue_lowres_image.png` | the picture of the slide, in two sizes: `uns['spatial'][<library>]['images']` |
| `scalefactors_json.json` | how wide a spot is and how the pictures lie under the spots: `uns['spatial'][<library>]['scalefactors']` |

The library is the name the matrix file gives. The full-resolution photograph
is not in `outs/`; it is the one given to Space Ranger. 10x's download pages
offer the matrix and `spatial/` apart, the matrix named after the sample: put the
two in one folder and call the matrix `filtered_feature_bc_matrix.h5`.

(open-a-visium-hd-folder)=
### Visium HD: bins, and segmented cells

A Visium HD slide is one `outs/` folder with the same slide counted several
ways. Open the folder, and Cellucid asks which:

| Choice | Folder | Its cells |
|---|---|---|
| **8 µm bins** | `binned_outputs/square_008um/` | a square of 8 by 8 µm each; 10x's own starting point, with its UMAP and clusters |
| **segmented cells** | `segmented_outputs/` (Space Ranger 4) | the cells Space Ranger found in the photograph, each at the middle of its outline (`cell_segmentations.geojson`), with their own UMAP and clusters |
| **16 µm bins** | `binned_outputs/square_016um/` | larger squares, a quarter as many |
| **2 µm bins** | `binned_outputs/square_002um/` | the slide's own squares: millions of them, most with a handful of counts |

Or open one of those folders by itself, which asks nothing. Everything above
holds for each: the picture, the scale bar (from the file's
`microns_per_pixel`), a bin's true width. The places are read from
`tissue_positions.parquet`, a row for every bin of the slide whether tissue
covers it or not: for the 2 µm bins 11 million rows, so allow some seconds.

`cellucid serve` takes the folder of one resolution, and for bins needs
`pip install "cellucid[parquet]"`. The outlines themselves are not drawn.

### The `.h5` alone

Opened on its own (**Open… › File…**, a drop or a link), it has no embedding,
and opens to an empty view: every cell and gene, and the line **No map
yet · Make a UMAP**. Under it the view says where Cell Ranger keeps its
projections:

```text
Cell Ranger writes UMAP and t-SNE projections beside it: open the whole outs/
folder (Open… › Folder…), which holds this file and analysis/.
```

Opened from a link (Google Drive, OneDrive, a web address), it says what a
link allows: a link opens one file, never a folder, and no provider shares a
folder Cellucid could read, so to see Cell Ranger's projections, download the
whole `outs/` folder and open it from this computer (**Open… › Folder…**).

Or compute an embedding in the browser: **Make a UMAP** opens UMAP, which
computes a gene selection, PCA and neighbors first, and Prepare finds the poor
cells first if you like. {doc}`../h_analysis/16_tutorial_counts_to_clusters`
walks it on a 10x file from start to named clusters. In Python, the same
steps are:

```python
import scanpy as sc

adata = sc.read_10x_h5("filtered_feature_bc_matrix.h5")
adata.var_names_make_unique()
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
sc.pp.pca(adata)
sc.pp.neighbors(adata)
sc.tl.umap(adata)
adata.write_h5ad("pbmc.h5ad")
```

or in R, with Seurat, then `cellucid::cellucid_prepare("pbmc.zarr", data = seu)`
after `RunUMAP()`; and `cellucid_prepare()` or `prepare()` also write the
counts alone, with no embedding, for the browser to compute one.

(load-tenx-raw)=
### Every droplet: `raw_feature_bc_matrix`

Cell Ranger writes two matrices. The filtered one holds the droplets it called
cells: open that one. The raw one holds every droplet of the run, up to 6.8
million, and most of them caught no cell. Opened by itself, it asks first which
droplets to open:

- **With at least 500 molecules**: type another number, and the button says how
  many droplets have as many. A droplet that caught a cell holds hundreds to tens
  of thousands of molecules, an empty one mostly fewer than a hundred. The number
  is a first cut, not a judgment of each droplet: look at **Compute › Quality**
  afterwards, as after any opening.
- **Open all 6,794,880**: every droplet, empty ones too, a point each.

What opens is a dataset of those droplets alone: its cells are counted, computed
on, saved and read back without the others, and **Details** in the Dataset box
says which they are. {ref}`Ambient RNA <compute-decontx>` reads the empty
droplets it needs from the file itself. Open the file again to choose again. A
session belongs to the droplets it was saved with: open the file with the same
number before you load it.

It is the same question however the droplets are stored: Cell Ranger's one file
(`raw_feature_bc_matrix.h5`), its folder of three (`raw_feature_bc_matrix/`, or a
GEO sample's `…_raw_matrix.mtx.gz` with its two lists), or an `.h5ad`, an AnnData
Zarr or a `.loom` that holds every droplet. Text has no index, so the three files
are read once, whole, before the question. Of a matrix that measured proteins or
guides too, a droplet is told by the molecules of its genes.

What tells such a matrix is its values, never its name: its rows are named by
barcodes, and most of them hold 10 molecules or fewer. A matrix of cells is not
asked about. Neither are these, which open whole:

- **A slide's raw matrix** (Space Ranger's). Its rows are spots, and one beside
  the tissue is not an empty droplet.
- **Droplets whose names are no 10x barcodes**, as those of a combinatorial kit.
- **A run most of whose barcodes caught something**: 10x's low-throughput kit
  (discontinued), or raw droplets someone has cut already.
- **Three files whose list of cells is a table** of several columns: it came from
  an analysis, not from Cell Ranger.

---

(open-several-samples)=
## Several samples as one dataset

A study is often one matrix a sample. Open the folder that holds them all
(**Open… › Folder…**, or drop it), or drop the samples together, and the opening
asks:

```text
study holds 8 samples. Open all of them, or one?
All 8 as one dataset · 26,136 cells
D1_after
D1_before
…
```

**All 8 as one dataset** is chosen: press Enter. One sample opens alone and is
called after the folder and the sample (`study D1_after`). Samples dropped
together are called after their names (`control + treated`).

An `.h5ad` or another file that opens on its own beside a matrix is one more
answer, by its name. It is not joined with the matrix.

| In the folder | The samples |
|---|---|
| Cell Ranger runs, each in its folder (`D1/outs/`, `per_sample_outs/D1/`) | the filtered matrix of each, `.h5` or MatrixMarket |
| MatrixMarket matrices with their lists, each in a folder or under a name of its own (`GSM1_matrix.mtx.gz`) | each matrix |
| 10x `.h5` files side by side, as GEO gives them (`GSM1_…_filtered_feature_bc_matrix.h5`) | each file; `molecule_info.h5` is passed over |
| `.h5ad` files side by side, or `.loom` files | each file |

The matrix of every droplet (`raw_feature_bc_matrix`) is never joined with the
filtered ones: a sample that has only that is named in the question and left
out. Two matrices of the same cells are not two samples.

The result is what `anndata.concat(samples, label="sample", index_unique="_")`
makes in Python:

- **Cells** stand one sample under the other, each named after its sample
  (`AAACCCAAGAAACACT-1_D1_after`), and the field `sample` says which one a cell
  is of. Color by it, or give it to a batch correction, or as the samples of
  differential expression.
- **Genes** are those every sample has, matched by their ids, and by their names
  where a sample has no ids. The Dataset box says how many
  were left out (*1 part not read*, behind its (i)), names the first of them and
  says which samples lack them: a virus
  or a reporter some samples were not counted for (`nCoV` in GEO's GSE145926) is
  one. To see it, open the samples that have it, in a folder of their own. More
  than one in ten means that the samples were counted against different
  references; count them against one if you can.
- **Values** are the samples' own `X`. Where every sample keeps more genes in
  `raw`, as after a choice of variable genes, it is `raw`. A layer every sample
  has is a layer. Counts are joined with counts: where `X` is counts in one
  sample and logged in another, each one's counts are read from where it keeps
  them ([below](#what-differs-between-the-samples)).
- **Fields** are kept. A cell of a sample without the field has no value there,
  and Details names the samples.
- **Each sample's own embeddings and clusters are left out:** cluster 3 of one
  sample is not cluster 3 of another. Compute them on all the cells together:
  the view opens empty with **Compute one**. Those a single table gives all the
  samples (the study's `metadata.csv` above their folders, with `UMAP_1`, `UMAP_2`
  and `seurat_clusters`) are of all the cells already, and stay
  ({ref}`how a table finds its cells <cell-tables-of-a-sample>`).

### What differs between the samples

What the samples do not have in common stands in the question, before you choose.
The (i) says it in full, and it stays with the dataset, in **Details** and behind
the (i) of *1 part not read*.

| It says | It means |
|---|---|
| Counts: X of treated, layer counts of control | One sample's `X` holds counts and another's does not. Every sample has its counts somewhere, so these are read |
| **Not comparable: counts in control, log1p in treated** | A sample has no counts to read. All of them as one dataset is the last answer, and is not chosen for you |
| Left out: raw of treated | Not every sample has a `raw` |
| 3 of 5 genes in both | The rest are left out. **Different references**: more than one in ten |
| Not in both: cell_type, celltype | Fields only some samples have. Two names are two fields, also of one thing |
| Left out: each one's X_umap, leiden | Embeddings and clusters of one sample alone |

Samples that are not comparable can still be opened as one, to see their maps and
fields. A difference in a gene between them is then one of the values, not of the
cells. **Values** in every analysis that reads genes says *not of one kind*, and so
does each result.

### The table of the samples

What the samples are (the condition, the donor, the age, the batch) is usually in
a table of the study with a row a sample. Put it in the folder, beside the
samples or above them (`.csv`, `.tsv` or `.txt`), and it is read with them:

```text
sample_id,condition,donor,age
D1_before,untreated,D1,63
D1_after,treated,D1,63
D2_before,untreated,D2,41
```

Each column is a field of the cells: color by it, or compare by it. Its name
does not matter, nor which column names the samples, nor their order. A sample is
found by its name here, by the same name spelled otherwise (`d1-before`), or by a
word of its path that no other sample has: `GSM1` for `GSM1_D1_before/`, and in the
sheet of `cellranger aggr` `/data/D1_before/outs/molecule_info.h5` for `D1_before/`.

- **Numbers** are numbers, but for those that name: a donor, a batch, a lane or a
  cluster stays a category. A number that can be read in two ways (`1,250` in a
  table parted by tabs) stays a word, and Details says so.
- **Several rows of one sample** are one where they agree. A column in which they
  differ has no value for that sample.
- **A sample the table lacks** has no value in its fields.
- A column of files (`fastq`, `molecule_h5`) is no field, and neither is one whose
  name the cells have already.

**Details** › *Read as* names the table, its columns and the one that names the
samples; what is not read of it is behind the (i) of the Dataset box. Without such
a table, add one later in **Analysis** › **Samples** with **Add facts from a
table…**.

**One matrix `cellranger aggr` made of several runs** needs no joining: the file
says whose each cell is, and the field `sample` holds it. Open the `outs/` folder,
which has `aggregation.csv`, and the groups written there are fields too.

### Time and room

The samples are read once and kept in this browser, as a MatrixMarket folder is
({ref}`which-formats-are-read-in-parts`). The cells are there in seconds. For
their genes, eight samples of 10,000 cells take under half a minute and 0.6 GB of
this browser's storage, fifty about two minutes and 4 GB. Of a very large study
the genes are read for as many cells as this computer has room for, and
**Genes read for** says how many.

These are not offered as one dataset, and the question says why:

| It says | What to do |
|---|---|
| Not one dataset: samples without a common gene | They are of other species, or named another way: open them one at a time |
| Not one dataset: a gene twice in one sample | The lists differ, so which of the two is meant cannot be told: count the samples against one reference |
| Not one dataset: samples of different kinds | Only one has Antibody Capture features, say: keep the samples of one kind in the folder |
| Not one dataset: two files of the same cells | A copy, or two matrices of one sample: open one of them |

Xenium and Space Ranger folders open one at a time, each on its own tissue. So
do samples from a link. `cellucid serve` takes a folder of MatrixMarket
matrices, one of which opens, and no other folder of several samples. There,
join them first. In Python:

```python
import anndata as ad
import scanpy as sc

names = ["D1", "D2"]
samples = {name: sc.read_10x_mtx(f"{name}/outs/filtered_feature_bc_matrix", var_names="gene_ids") for name in names}
adata = ad.concat(samples, label="sample", index_unique="_", merge="same")
```

and in R, with Seurat objects in a named list,
`merge(samples[[1]], samples[-1], add.cell.ids = names(samples))`, which keeps the
genes of every sample, a sample without one having zeros, and names a cell
`D1_AAACCCAAGAAACACT-1`.

---

(open-a-xenium-folder)=
## Xenium: the cells where they are in the tissue

**Open… › Folder…**, or a drop of the folder the instrument wrote (the one
holding `experiment.xenium`). `cellucid serve` takes the same folder. The cells
stand where they are in the tissue, with a scale bar: a unit of their places is
a micrometer ({doc}`../c_core_interactions/10_tissue_sections`).

| In the folder | In Cellucid |
|---|---|
| `cell_feature_matrix.h5` | the counts, read in place. The genes are the modality **Gene Expression**; control probes, control codewords and unassigned ones are modalities of their own, so none is offered as a gene |
| `cells.csv.gz`, or `cells.parquet` where the folder has no other | the embedding `spatial` of the cells' centroids, in micrometers; every other column a field: `transcript_counts`, `total_counts`, `cell_area`, `nucleus_area`, and in later releases `nucleus_count` and `segmentation_method` |
| `experiment.xenium` | the region's name, under which `uns['spatial']` keeps the length of a unit |
| `analysis/`, when `analysis.tar.gz` is unpacked there | the instrument's UMAP and PCA as embeddings, its clusterings as fields |

A folder of several regions asks which one to open. For `cells.parquet`,
`cellucid serve` needs `pip install "cellucid[parquet]"`; the browser needs
nothing.

Not shown: the photograph of the tissue (`morphology…ome.tif`), a JPEG 2000
image, which Cellucid does not read; the Dataset box says so. Nor are the
outlines of the cells and the single molecules. These are the largest files of
the folder, and none of them is read, so a copy without them opens the same.

---

## Molecule tables, and links to 10x's site

`molecule_info.h5` is a table of molecules, not a count matrix: it is refused,
naming the matrix to open. The 10x download site does not let other websites
read its files, so a link to a file there is refused; download it, then open
the file or folder.

---

## Where to go next

- {doc}`22_open_spatialdata`: the store spatialdata-io writes of the same folders.
- {doc}`19_multimodal_mudata`: the Modality select.
- {doc}`13_data_mapping`: which embedding, graph and genes a view shows.
- {doc}`08_troubleshooting_data_loading`: every refusal and what to do.
- {doc}`../h_analysis/16_tutorial_counts_to_clusters`: from a raw 10x file to named clusters.
