# Open R objects and MatrixMarket folders

**Audience:** anyone with a Seurat or SingleCellExperiment object or a matrix
saved from R, or a count matrix in MatrixMarket form  
**Time:** 5 minutes  
**What you’ll learn:** how to open an `.rds`, `.rda` or `.RData` file and a
MatrixMarket folder directly, what Cellucid reads from each and what it
leaves out, how long a large object takes, and what each refusal asks you to
do  
**Prerequisites:** none

Cellucid opens these files as they are: there is no "convert to AnnData
first" step. Unlike an `.h5ad`, a compressed R file or a gzip text file has
no random access, so it **cannot be read in parts**: it is read whole, once,
from the start into this browser's storage (the origin-private file system),
the expression matrix laid out by gene and the cells in priority order as a
Cellucid-ready AnnData's are (so a subsample opened later reads the first rows
of every array), and
every view afterwards reads what was kept there, as it reads any AnnData
store ({doc}`07_file_format_expectations`). The opening says so before it
reads, with how much it reads. What is kept stays for your next visit when
the file has a version (a file on this computer always has one; a linked
file when its host reports one): the same file opened again, in this tab or
another, today or next week, opens from there in seconds and reads nothing of
the file ({ref}`which-formats-are-read-in-parts`). Of a file known only by
its size nothing is used by a later opening: it is read again.

---

## Seurat and SingleCellExperiment objects (`.rds`, `.rda`, `.RData`)

**Open… › File…**, drop the file on the viewer, or paste a link to it
({doc}`14_open_from_link`; a linked R file is read as it downloads, and
nothing is saved to your Downloads folder). A gzipped copy (`.rds.gz`,
`.rda.gz`, `.RData.gz`, as GEO stores R objects) opens the same way: the
file's content, not its name, says how many times it is compressed, and it
is decompressed as it streams. An `.Robj`, as early Seurat tutorials call the
file `save()` writes, is an `.RData` by another name. A file dialog that matches only a file's last
extension may gray out an `.rds.gz`; drop it on the viewer instead.

### Try it with SeuratObject's own sample

In R:

```r
library(SeuratObject)
saveRDS(pbmc_small, "pbmc_small.rds")
```

Open `pbmc_small.rds`. Expected: **80 cells**, **230 genes**, the embeddings
`X_pca` and `X_tsne`, the obs fields of `pbmc_small[[]]` (`orig.ident`,
`nCount_RNA`, `RNA_snn_res.0.8`, `letter.idents`, `groups`, …) plus
`active_ident`, and the `RNA_snn` neighbor graph. The Dataset box says
*Read whole once (it cannot be read in parts), kept in this browser's storage
for next time*, and *5 parts not read*:
`pbmc_small` carries a `scale.data` matrix, PCA loadings and JackStraw
results, and its `commands`, which Cellucid leaves out
([below](dataset-box-conversion)).

A SingleCellExperiment saved the same way (`saveRDS(sce, "sce.rds")`) opens
the same way.

### What is read

| Seurat (SeuratObject 3.0 and later) | SingleCellExperiment, SummarizedExperiment | In Cellucid |
|---|---|---|
| `Cells(obj)`, `obj[[]]` (`meta.data`) | `colnames(sce)`, `colData(sce)` | the cells and their obs fields |
| `Idents(obj)` | | the obs field `active_ident` |
| `Embeddings(obj, "<r>")` for every reduction | `reducedDim(sce, "<name>")` | the embedding `X_<name>` (`X_umap`; scater's `PCA`, `UMAP`, `TSNE`, `DiffusionMap` are `X_pca`, `X_umap`, `X_tsne`, `X_diffmap`, in a Seurat object too; a name already `X_<name>`, as zellkonverter writes them, is itself; any other name keeps its case; two read as one key, the first); a `LinearEmbeddingMatrix` (what anndataR makes of `X_pca` with its loadings) is read as its sample factors, and a `data.frame` of numbers (anndataR's reading of an obsm data frame) as a table of its columns |
| the default assay's `data` layer (else `counts`) | `logcounts` (else `counts`) | the expression matrix `X`; the other is a layer |
| `meta.features` / the Assay5 feature table, `VariableFeatures()` | `rowData(sce)`, row names | the gene table; `highly_variable` marks the variable features |
| other assays (`ADT`, `peaks`, `SCT`) | `altExps(sce)` | modalities ({doc}`19_multimodal_mudata`), listed with the default assay first; the dataset opens on the gene-expression one (`RNA`), else on the first; one kept outside the file (BPCells, HDF5Array, `SaveSeuratRds()`) is left out and named |
| `obj@graphs` (`RNA_snn`, `RNA_nn`) | `colPairs(sce)` (weights: the first metadata column, as `colPair(sce, asSparse = TRUE)` reads them) | neighbor graphs; the default assay's `RNA_snn` opens (its unit diagonal is no edge); the directed `RNA_nn` is listed, and refused as not symmetric if chosen |
| Visium and FOV images | a SpatialExperiment's `spatialCoords(spe)` | the cells' positions as the embedding `spatial` (`X_spatial` where one of several assays or experiments is named `Spatial`, as Seurat names a slide's): the image's column, then its row, in pixels of the full image, whatever order the object keeps them in ({doc}`../c_core_interactions/10_tissue_sections`) |
| a Visium image and its `scale.factors` | `imgData(spe)`: every image held in the object (`readImgData(load = TRUE)`, `addImg(load = TRUE)`); one kept as a file or a link is not in the `.rds`, and is named | the image under the cells, `uns['spatial']` |
| `obj@misc$cellucid` | `metadata(sce)$cellucid` | what the dataset says about itself (`uns['cellucid']`); a column it names, `leiden_ADT`, is the field `ADT:leiden` here too |
| every other entry of `obj@misc` | every other entry of `metadata(sce)` | the `uns` entry of that name: scanpy's records (`neighbors`, `pca`, `paga`, `rank_genes_groups`), a column's colors (`<column>_colors`), a data frame, its text, numbers and factors as columns (LIANA's `liana_res`), what `cellucid_apply_session()` wrote there; one `uns` cannot hold (a function, a factor alone), or of more than 65,536 rows or values (the molecules in a CosMx object's `transcriptCoords`, a copy of a matrix), is left out and named |
| the `feature.loadings` of a reduction an apply wrote; a gene table it wrote in `misc` | the `rotation` (or the feature loadings) of a reducedDim an apply wrote; a matrix column of `rowData` | the gene arrays of `varm` (`PCs`, `gene_trends_<lineage>`) |
| with several assays, a column `<key>_<assay>` (but `nCount_`, `nFeature_`) | with altExps, a column `<key>_<experiment>` | that modality's own field `<key>` |
| `obj@project.name` | | the dataset's title (unless `SeuratProject`) |

So an object a session was applied to with `cellucid_apply_session()`, saved
with `saveRDS()` and opened here, shows every result where the session showed
it ({doc}`../../r_package/d_viewing_loading/06_hooks_selection_and_sessions`).

An object saved by an earlier Bioconductor is read as `updateObject()` reads
it: its assays, its reduced dimensions (a slot of their own before
SingleCellExperiment 1.8) and its size factors.

A sketched object (`SketchData()`: its `sketch` assay holds a part of the
cells and is left the default one) opens with every cell and all of its
`meta.data`. The sketch is a modality of its own cells, listed with how many
they are, and what was computed on it is that modality's: `umap` is the
embedding `sketch:X_umap`, which places the sketch's cells and no other, and
`sketch_snn` the graph `sketch:sketch_snn`. The reductions of every cell that
`ProjectData()` adds (`full.umap`) are the dataset's own, and one of them opens
first. Any other assay of a part of the cells is read the same way.

Seurat v5 objects with split layers (`counts.1`, `data.ctrl`, made by
`split()` or `merge()`) are joined as `JoinLayers()` would. Factors keep
their level order and `NA` stays missing; logical and integer columns with
`NA` stay nullable. A `Date` or `POSIXct` column is read as the text of its
dates and times, categories in time order (`2024-01-02`,
`2024-01-02T09:30:00Z`: a time is always in UTC). A column that holds no value
per cell (a list, a nested data frame) is left out and named behind the
Dataset box's *parts not read*, and the rest of the object opens.

An alternative experiment is an object of its own, and may keep columns of the
cells (`colData`), reductions and `colPairs` beside its assays, and a `cellucid`
record. Those are not
read, and *parts not read* names them. Keep a column where the cells' are,
named after the experiment, and it is that modality's field:
`sce$leiden_ADT <- altExp(sce, "ADT")$leiden`.

**Left out**, and never downloaded twice: `scale.data` (dense, the variable
genes only), `commands`, `tools`, `neighbors`, the feature loadings of a reduction no
`cellucid_apply_session()` wrote, JackStraw results and fitted models. The file still has to be read past them once, but
nothing of them is kept, not even a Seurat v5 `scale.data` layer, whose name
R writes only after its values.
Each one that holds something is counted in the Dataset box (*5 parts not
read*) and listed behind the (i) there, with its size in the file; the empty
`scale.data`, `commands` and `neighbors` every Seurat object carries are not.

Cellucid reads R's own serialization (versions 2 and 3, gzip, bzip2, xz or
zstd (`saveRDS(compress = "zstd")`, R 4.5 and later; decoded by zstd itself,
in WebAssembly), or uncompressed) with its own parser in the browser: R is not needed. An
**uncompressed** file (`saveRDS(obj, file, compress = FALSE)`, or
`readr::write_rds()`, which does not compress) is not copied at all: its
structure is read and every matrix is then read in place from the file, as
from an `.h5ad`. Its cells therefore keep the object's order (a converted
file's are put in priority order), and a subsample reads it in blocks, as any
file read in place.

### A file with several objects

A `.rda` or `.RData` file that holds more than one Seurat object or
SingleCellExperiment (`save(seu_all, seu_tcells, file = "objects.rda")`) is
read once, keeping every one of them, and the opening asks which to open:

> objects.rda holds 2 single-cell objects. Open which one?  
> seu_all (Seurat, 52,113 cells) · seu_tcells (Seurat, 8,201 cells)

```{figure} ../../../_static/screenshots/data_loading/rda-choose-object.png
:alt: The opening panel over the viewer reading "Opening pancreas-objects.rda" and "pancreas-objects.rda holds 2 single-cell objects. Open which one?", with one button per Seurat object, "pancreas (Seurat, 3,696 cells)" and "pancreas_ductal (Seurat, 916 cells)", and Cancel.
:width: 824px

An `.rda` holding two Seurat objects, opened from this computer: the file is
read once, then the opening asks which object to open, with each one's class
and cell count. **Cancel** (or Escape) keeps the dataset that was open.
```

Opening the same file again and choosing the other one reads nothing
again. A list of objects (`saveRDS(list(ctrl = seu1, stim = seu2), file)`)
asks in the same way, by the names of the list, or `[[1]]`, `[[2]]` where it
has none. Other values in the file (data frames, vectors) are passed over as
the file streams, nothing of them kept: the first word of each says what it
is. An `.rds` that holds only a data frame of counts is refused from its
first bytes, without downloading the rest (GEO's 604 MB
`GSE131907_Lung_Cancer_raw_UMI_matrix.rds.gz` was refused only after its
whole download, 194 s).

(a-matrix-alone)=
### A matrix alone

GEO series often hold a matrix and no object around it. A matrix saved with
`saveRDS()` or `save()`, sparse (`dgCMatrix` and Matrix's other sparse
classes) or dense, opens with **its rows as the genes and its columns as the
cells**, the way Seurat and SingleCellExperiment hold one. Nothing in the file
says which way round it is, so *Read as* in the Dataset box's **Details** says
how it was read; if your genes and cells came out swapped, save `t(x)`.

It has no embedding and no cell table: nothing is drawn until you compute an
embedding ({doc}`../h_analysis/16_tutorial_counts_to_clusters`). Cells without
names are numbered from 0. A matrix without row names names no genes and is refused with the line
that gives them.

Several matrices in one file, or in a list, ask which to open. Where the file
also holds a Seurat object or a SingleCellExperiment, the object opens and the
matrices beside it are not offered.

### How long a large object takes

The first opening runs at the speed of the slower of the link and the
decompression; every later one opens what was kept. Measured on an Apple M1
Pro (2026-10-27) with Seurat v5 objects (counts and data, PCA, UMAP, an SNN
graph, meta.data; `scripts/rds-corpus/make_bench.R`):

| Object | First opening | Later visits | A Cellucid-ready AnnData of it |
|---|---|---|---|
| 50,000 cells, 1,500 genes per cell, with `scale.data`; 1.2 GB gzip `.rds` (2.65 GB decompressed) | linked over 25 MB/s and 40 ms: 56 s to the first view, 1.2 GB downloaded, 1.6 GB peak browser memory; from disk (Node): 11 s | 1.2 s to the first view, nothing downloaded; a gene in 0.3 s | 244 MB `.zarr.zip`: 1.3 s, 0.7 MB to the first view; a gene in 0.3 s, 0.2 MB |
| 300,000 cells, 500 genes per cell; 1.05 GB gzip `.rds` | linked over 25 MB/s: 55 s, 1.05 GB, 2.1 GB peak; from disk (Node): 19 s | 1.2 s, nothing downloaded | |
| the 50,000-cell object as xz / bzip2 (0.98 GB / 0.99 GB) | from disk (Node): about 200 s / 115 s (the decompression itself, about 13 / 23 MB/s) | 1.2 s | |

A Seurat object stores its assays first and its reductions near the end
(the 50,000-cell object's embedding starts after 98% of the file), so no
view can be drawn before the whole file is read. The pass holds a bounded
window in memory, whatever the object's size (under 700 MB in Node for
either object). While it reads, the opening shows how far it is and how
fast, then, while it lays the matrices out by gene, how far that is and the
time left, with **Cancel**; a canceled pass leaves nothing behind. To share a large object with others, write it once as a
Cellucid-ready AnnData with
`cellucid::cellucid_prepare(path, data = obj, dataset_id = "my-data", dataset_name = "My data")`
(R) or `cellucid.prepare()` (Python): that is read in place, so a viewer
reads only what a view needs.

```{figure} ../../../_static/screenshots/data_loading/opening-progress.png
:alt: The opening panel centered over the empty viewer while a linked Seurat .rds is downloaded: "Opening" and the file's address, the step "Downloading the whole file (9.4 MB): … does not serve parts of files", a progress bar part-way, how much has arrived with the speed and time left, the note saying the host serves the file only whole, how much is downloaded and that it is kept, and a Cancel button.
:width: 856px

A linked Seurat `.rds` opening while no other dataset is on screen: the panel
over the empty viewer names the file, the step under way (here a host that
sends whole files only) with its size, how much has arrived, the speed and the
time left, then, before anything else, why the file is read whole, how much is
read, that it is kept for next time and what is read in parts instead, and
**Cancel**. With a dataset on screen the opening is a notification instead (how
far it is, how fast and how long is left on its line, the rest behind its
(i)), and that dataset stays until the new one is ready.
```

---

## MatrixMarket folders

**Open… › Folder…** (or drop the folder) on a folder holding a MatrixMarket
count matrix and the two lists that name its rows and columns:

| Written by | Matrix | Features | Cells |
|---|---|---|---|
| Cell Ranger 3 and later | `matrix.mtx.gz` | `features.tsv.gz` | `barcodes.tsv.gz` |
| Cell Ranger 2, STARsolo | `matrix.mtx` | `genes.tsv` or `features.tsv` | `barcodes.tsv` |
| kb-python | `cells_x_genes.mtx` | `cells_x_genes.genes.txt`, named by `cells_x_genes.genes.names.txt` | `cells_x_genes.barcodes.txt` |
| alevin-fry | `quants_mat.mtx` | `quants_mat_cols.txt` | `quants_mat_rows.txt` |
| a GEO upload | `GSM…_matrix.mtx.gz`, or any other last word (`GSE158055_covid19_counts.mtx.gz`, `…_count_matrix.mtx.gz`) | `GSM…_features.tsv.gz`, `_genes`, or `_gene` | `GSM…_barcodes.tsv.gz` or `_cell` |
| the Single Cell Expression Atlas | `….aggregated_filtered_counts.mtx.gz` | `….mtx_rows.gz` | `….mtx_cols.gz` |
| a GEO upload that ends in the sample's number | `<sample>_matrix_S4.mtx.gz` | `<sample>_features_S4.tsv.gz` | `<sample>_barcodes_S4.tsv.gz` |
| R or Python by hand | `<sample>_counts.mtx`, or `counts_<sample>.mtx` | the same with `genes`, `features`, `gene_names` or `var_names` (`.tsv`, `.txt`, `.csv`) | the same with `barcodes`, `cells`, `cell_names` or `obs_names` |
| sci-RNA-seq3 (GEO GSE119945, GSE186069, GSE228590) | `…_gene_count.mtx.gz` (or `_gene_count.run_13.mtx.gz`) | `…_gene_annotate.csv.gz` (`gene_id`, `gene_type`, `gene_short_name`) | `…_cell_annotate.csv.gz`, a table of the cells |

A folder is a MatrixMarket folder when it holds a `.mtx` file (`.mtx.gz`,
`.bz2`, `.xz`; any case), whatever its producer named it. A sample prefix
(`GSM5008737_RNA_3P-`, ending in `_`, `-` or `.`, before the matrix's last
word) pairs each matrix with its own lists, so a folder of a GEO series' extracted
`_RAW.tar`, every sample side by side, opens too: when it holds several
samples, side by side or each in its own subfolder
(`S1/filtered_feature_bc_matrix/`, `S2/filtered_feature_bc_matrix/`), Cellucid
asks whether all of them open as one dataset ({ref}`open-several-samples`) or one
alone, which is called after the folder and the sample. Lists
under a shorter shared prefix
serve every matrix below it (one `GSE1_barcodes.tsv.gz` for
`GSE1_RNA_matrix.mtx.gz` and `GSE1_ADT_matrix.mtx.gz`), but never a matrix
that has lists of its own. A sample whose barcode or feature list is missing,
or that has both a `features` and a `genes` list, is refused naming the
files; lists that are there under names of your own open once renamed to the
ones it asks for. A matrix has no embedding: one of the folder's cell tables gives it
one when a table names one (`UMAP_1`/`UMAP_2` columns, Cell Ranger's
`projection.csv`); a folder without one opens to the empty view, where
Compute makes one. A GEO sample can also be opened from its link without
downloading it ({doc}`14_open_from_link`).

A list's first line is its header when the list has one line more than the
matrix's size line says it names, whatever the line says; when its length
tells nothing, only when it is a column name and nothing else (`barcode`,
`cell_id`, `gene`, `gene_id`, `feature`, `id`, Parse's `bc_wells`): a first
cell named `cell0` or a first gene named `IDH1` is a cell or a gene. The
quotes R writes around a name, and the row numbers `write.csv()` puts before
it, are no part of the name. A
feature list with a header names its columns: the gene names are read from
`gene_short_name`, `gene_name`, `symbol` or `name`, the ids from `gene_id`
or `id`, and the modalities only from `feature_type`; any other column, such as
a biotype (`gene_type`), is a column of the genes. Without a header the third
column makes modalities when it holds a feature type 10x's software writes (Gene
Expression, Antibody Capture, Peaks, …), and is otherwise a column of the genes
too (`column_3`). A cell list that is a
table of the cells (a sci-RNA-seq3 `cell_annotate.csv`, Parse's
`cell_metadata.csv`) is read once, as the list and as a table: its columns
are obs fields and its embedding columns (`tsne_1`/`tsne_2`) embeddings. A
table beside the matrix is joined by the cells' names: one that names none of
them is not read, and *parts not read* says so. A name that several cells have
(the barcodes of two samples put together) takes the table's rows of that name in
their order, when the table has as many of them and its rows are in the order of
the matrix's cells. When it has more or fewer, or its rows are in another order (the
samples the other way round, a table sorted by barcode), nothing says which row is
which cell's, so those cells get no value from it, and *parts not read* says how
many names. Two samples of the very same barcodes in the same order look alike
either way round: give such cells names of their own (`S1_AAAC…`) in both files.

(cell-tables-of-a-sample)=
In a folder of several samples, a table goes to the sample it stands with:

- the matrices in or below the deepest folder that holds the table and any
  matrix: `S1/meta.csv` and `S1/outs/analysis/` are of the matrices below `S1/`;
- of several there, the ones whose names begin like the table's
  (`GSE9_stim_metadata.csv` with `GSE9_stim_matrix.mtx.gz`, `S1_metadata.csv` with
  `S1/matrix.mtx.gz`), or end like it (`metadata_day3.csv` with `counts_day3.mtx`);
- a table that names none of them, such as one `metadata.csv` above them all, is
  joined with whichever sample opens, or with all of them when they open as one
  dataset: each takes its own rows.

Samples have barcodes in common (an unfiltered matrix lists nearly all there are), so
of a table of several samples only the opened one's rows may be read. A column says
which they are, by a value that names the sample's folder or file:

- a column that is a sample by its name (`sample`, `orig.ident`, `library_id`, `donor`,
  `batch`): `S1` in it for the folder `S1/`, whatever its other values are. This also
  serves one sample's folder, opened alone, that holds the table of the whole study.
  Of several such columns a sample comes before a library, a donor or a batch;
- any other column, when its values name every sample the table is of, each by one
  value.

A value names a sample by whole words (`S1` is not `S10`; `ctrl_2` is
`GSM2_ctrl_2_matrix.mtx.gz`). A number does only in a column that is a sample by its
name, for a folder called by that number alone (`1/`). *Read as* in the Dataset box's
**Details** then says which rows were read: *metadata.csv: the rows of S1 in its column
sample*. Where no column names them, or two that do pick different rows, every row is
matched by name and *parts not read* says that a cell may have the values of another
sample's cell; of one folder it says so when most rows of the table are of other cells.
To mend that, add such a column, call the folder as the column calls its sample, or put
the sample into the cells' names in both files.

A GEO link finds a sample's tables, and its rows of them, by the same rules, in the
folder GEO keeps its matrix in.

GEO GSE119945's matrix is named `…_gene_count.txt.gz`, MatrixMarket under a
`.txt` name. A link and a folder picked from this computer tell it by the same
names: a `…_gene_count.txt.gz` (or `.run_13.txt.gz`) is a matrix, and its two
tables go with it. Without them it is refused, naming the missing table
(`…_gene_annotate.csv.gz`, `…_cell_annotate.csv.gz`). Any other `.txt` file
is not a matrix. `cellucid serve` tells such a folder by the same rule.

(several-matrices-of-the-same-cells)=
**Several matrices of the same cells and genes** open as one dataset, without a
question: a Single Cell Portal study's `x.matrix.mtx` and `x.raw.mtx`, the
`spliced.mtx`, `unspliced.mtx` and `ambiguous.mtx` of STARsolo, kb-python's
`cells_x_genes.mature.mtx` and `cells_x_genes.nascent.mtx`, or the counts of
reads that map to several genes (`UniqueAndMult-EM.mtx`) beside `matrix.mtx`.

- It opens on the one whose name says it is normalized (`norm`, `log`), else on
  any other than the counts (`counts`, `raw`), as a file without an `X` does
  ({doc}`13_data_mapping`); of STARsolo's three, on `spliced`.
- Every other one is a **layer**, called by what tells its file's name from the
  others (`raw`, `unspliced`, `nascent`), and is offered under **Data mapping ›
  Expression**. Compute's methods that need counts find `raw` by its name.
- **Details** in the Dataset box says which file `X` and each layer are:
  *Matrices: X is x.matrix.mtx; layers['raw'] is x.raw.mtx*.
- A layer larger than the lists and tables is not read until you choose it, or
  a method reads it: then once, whole, and kept in this browser like the rest.
- A matrix that turns out to be of another size, or damaged, is left out, and
  *parts not read* says so.

Matrices of other cells (`raw_feature_bc_matrix/` beside
`filtered_feature_bc_matrix/`) are datasets of their own. Beside the filtered
one, the raw one is what {ref}`Ambient RNA <compute-decontx-droplets>` reads;
opened alone, it asks which of its droplets hold a cell ({ref}`load-tenx-raw`).

The matrix may be genes × cells or cells × genes; which it is is read from
its size against the two lists. With as many cells as genes, kb-python's file names
and lists of barcodes still say it. Otherwise Cellucid asks which are the cells, each
time the folder is opened, and *Read as* says the answer: open the folder again to
give the other. A filtered matrix is preferred over a raw
one in the same folder. The gene table has `gene_ids` and, for Cell Ranger 3
and later, `feature_types`. Features of several types (`features.tsv`
column 3: Gene Expression with Peaks in a Multiome sample, or with Antibody
Capture) open as one modality per type, Gene Expression first, as a 10x
`.h5` does ({doc}`19_multimodal_mudata`). A matrix written by cell (Cell
Ranger, STARsolo) or by feature (kb-python, alevin-fry) is read as it was
written and one in any other order is sorted in blocks, so the browser's
memory never has to hold the whole matrix.

### The cells first, the matrix after them

The lists and the cell tables are small; the matrix is nearly all of the
bytes, and one gzip stream that can only be read from its start (GEO
GSE119945: a 106 MB cell table, a 3.95 GB matrix). So a folder whose matrix
is larger than its lists and tables opens in two parts:

1. **The cells are drawn first**, from the lists and tables alone: every
   cell, its embeddings and its obs fields. A gene has no value yet: the
   legend says genes are read for none of the cells, and a notification
   says the matrix being read (its size, how far it is).
2. **The matrix is read after it**, in the reader worker, as it arrives,
   keeping only the rows of the cells genes are read for: the first cells in
   priority order, as many as this device's memory holds a gene index of
   (the same rule as a gene sample of a matrix stored by cell,
   {doc}`21_subsampled_loading`), every cell when they all fit. What is kept
   follows that share, never the file: on a 4 GB device GSE119945's 2.06
   million cells keep 165,515 (8%), about 0.8 GB, where every cell's matrix
   would be 10 GB. Once it is read, genes color those cells, analyses use
   them, and the other cells show no value until **Genes read for**
   (Session › Subsampling) reads the matrix again for more (its cost is said
   first).

Reading the share reads the matrix to the share's last cell: a matrix written
by cell is left there, one written by gene (kb-python, alevin-fry) or in no
order is read to its end. The share's cells are spread over the whole file
(a uniform sample: a share of the first cells in the file would be the first
samples or donors only), so a share reads nearly all of a matrix written by
cell too: its time is the matrix's download, whatever the share. So the
matrix is read once an opening: a folder whose cells open progressively (a
first view, then more, {doc}`21_subsampled_loading`) reads it once, for the
cells it grows to, never again a step; when more is asked for, the larger
share replaces the one kept, and a folder keeps one. A matrix
no larger than its lists and tables, or one of several modalities (whose
genes are read for every open cell), is read with the cells, and the folder
opens whole.

A gzip stream has no index, and one cannot be made without reading the
stream: starting in the middle of one (finding a block start by trial and
decoding without the 32 KB that came before it) leaves bytes unknown until
everything copied from before the start has been written over, and on these
files that is never, or only after megabytes (GSE158055: a quarter of the
bytes still unknown after 20 MB of the stream, on every line; GSE119945: 1 to
6.5 MB). So the matrix is read from its start.

Both parts are kept in this browser for later visits, under the files'
versions: a later visit draws the cells and reads genes from what was kept,
without reading the folder again. A visit left while the matrix is read keeps
the cells, not the part of the matrix read so far: the next visit reads the
matrix again.

A count matrix has **no cell embedding**. The folder's own cell tables give
it one:

- Cell Ranger's `analysis/` folder: `analysis/umap/*/projection.csv`,
  `tsne`, `pca` (as `X_umap`, `X_tsne`, `X_pca`) and
  `analysis/clustering/*/clusters.csv` (as obs fields named after the
  clustering);
- any `.csv` or `.tsv` table of the cells in the folder (`cell_metadata.csv`,
  a GEO `metadata.tsv`): its cell column (`barcode`, `cell_id`, `index`, …, else
  the first) is matched to the barcodes; when that one names no cell of the
  matrix, the column that does is taken (the row names `write.csv()` and pandas
  put first, without a name). Columns named like `UMAP_1`/`UMAP_2` or
  `tSNE-1`/`tSNE-2` become embeddings and the others obs fields. A column named for a clustering (`Cluster`,
  `seurat_clusters`, `leiden`, `louvain`, `kmeans_10`, `ClusterID`) is
  categorical even when its labels are numbers, as Cell Ranger's
  `clusters.csv` is, and as a Loom file's integer clustering is.

Without either the folder opens to an empty view, **No map yet ·
Make a UMAP**, with every cell, field and gene; Compute makes an embedding in
the browser ({doc}`../h_analysis/16_tutorial_counts_to_clusters`), and a
folder Cell Ranger wrote is told about the `outs/` folder it came from. A Cell Ranger `outs/` folder that also holds
`filtered_feature_bc_matrix.h5` opens through that file instead, read in
place ({doc}`18_open_loom_and_10x`).

```{figure} ../../../_static/screenshots/data_loading/matrix-market-dataset-box.png
:alt: The Dataset box after a MatrixMarket folder with a cell table was opened with Open… › Folder…: the folder's name, its cells and genes, "MatrixMarket folder · this computer", the line saying where the converted data is kept, and Details open.
:width: 488px

A Cell Ranger 3 MatrixMarket folder with a `cell_metadata.csv` beside it,
opened with **Open… › Folder…**: the table's `UMAP_1`/`UMAP_2` columns are the
embedding and its other columns obs fields. Like an R object, the folder is
read whole once and kept in this browser's storage for next time.
```

---

(dataset-box-conversion)=
## What the Dataset box says

Under the line that names the format and where it is read from
(*R object (.rds) · this computer*, *MatrixMarket folder · this computer*),
one more line says where the converted data is kept and how many parts of
the file were not read:

| The line | When |
|---|---|
| Read whole once (it cannot be read in parts), kept in this browser's storage for next time | the first opening of the file |
| Opened from this browser's storage, read whole on an earlier open | the same file opened again (a file with a version: in any tab, on any later visit; one known only by its size: in its own tab): nothing of the file is read |
| Read whole once (it cannot be read in parts), into this browser's storage for this tab | a file known only by its size (a link whose host reports no version): used by this opening only, and read again by the next. A viewer host's file (`cellucid serve`, a notebook, `cellucid_view()`) is listed with its `ETag`, its version: kept for next time, and read again once it is rewritten |
| Structure read once (arrays read in place), kept in this browser's storage for next time | an uncompressed R file (`saveRDS(compress = FALSE)`) |
| Read whole once (it cannot be read in parts), into memory for this tab | the browser gives the page no storage (a Firefox or Safari private window, a page not served over HTTPS), or its storage gave no answer for five seconds (a slow or busy disk): the converted data is held in memory instead, and is read again on each opening |

When something was left out, the next line says how much, *5 parts not read*,
and its (i) names each part by its place in the R object and says why, for
example *assays$RNA@scale.data (15 KB): Cellucid does not use it.*,
*assays$ADT@counts is kept outside the file (MatrixDir at …) and was not
read.*, or a cell table of a MatrixMarket folder that could not be read. The
**Details** disclosure says the rest:

- **Read**: *Whole, once, from start to end (it cannot be read in parts),
  from this computer; nothing is uploaded*, or *… from* the host of a link;
- **Kept**: where the converted data stays (this browser's storage, the
  origin-private file system, until it is removed in **Session › Stored ›
  Manage…** or the browser needs the room; or memory, until the tab closes);
- **Read in parts**: what is read in parts instead, a Cellucid-ready AnnData
  written with `cellucid_prepare()` (R) or `cellucid.prepare()` (Python).

An `.h5ad`, an AnnData Zarr store and the other formats read in place have
none of these: nothing of them is copied.

**Session › Stored** sums up what is kept in this browser and how
much it takes; **Manage…** lists it by dataset (its file's name and host),
each kind kept with its size and when it was last used, and removes the ones
you choose, a dataset's whole, or all of them, that no tab has open
({ref}`stored-in-this-browser`). When a new file does not fit in the storage the browser
grants the site, kept gene indexes and downloaded parts are removed first, then the files opened
least recently; a gene index being kept never removes a converted file.

Everything kept is written with a checksum of every 16 KB of it (CRC-32), and
every later read of it is checked against them: converted data, and a file
downloaded whole from a host that serves no parts of files. Damaged bytes are
never shown: the read fails saying the kept copy is damaged, the copy is
removed, and opening the file again reads it again.

```{figure} ../../../_static/screenshots/data_loading/rds-dataset-box.png
:alt: The Dataset box after a Seurat object saved with saveRDS() was opened: its cells and genes, "R object (.rds) · this computer", the line "Read whole once (it cannot be read in parts), kept in this browser's storage for next time", and Details open with Read (whole, once, from start to end, nothing uploaded), Kept (the origin-private file system until it is removed), Read in parts (a Cellucid-ready AnnData) and what it holds.
:width: 488px

A Seurat object saved with `saveRDS()` and opened from this computer, with
**Details** open: **Read** says it was read whole, once, from start to end and
nothing was uploaded, **Kept** that the converted data stays in this browser's
storage until it is removed (**Session › Stored › Manage…**), and **Read in parts** what is read in parts
instead.
This object carries nothing Cellucid leaves out, so no line says *parts not read*.
```

---

## When a file is refused

Each refusal says what the file is and what to do; the sections of
{doc}`08_troubleshooting_data_loading` say more.

| Message says | Why | What to do |
|---|---|---|
| … keeps the RNA assay's counts outside the file (MatrixDir at …) | the default assay (or the main experiment) is a BPCells or HDF5Array matrix: its values are not in the `.rds` | in R, `seu[["RNA"]]$counts <- as(seu[["RNA"]]$counts, "dgCMatrix")` (or `assay(sce, "counts") <- as(assay(sce, "counts"), "dgCMatrix")`), then `saveRDS()`; or `cellucid::cellucid_view(obj)` |
| … has no layers in the file (SaveSeuratRds() moved them …) | `SaveSeuratRds(move = TRUE)` keeps the layers beside the file | load it with `LoadSeuratRds()` and save the object with its layers as `dgCMatrix` |
| … keeps its counts assay as a SVT_SparseMatrix, or This matrix is a …, which Cellucid does not read | a matrix class of another package | in R, `assay(sce, "counts") <- as(assay(sce, "counts"), "dgCMatrix")`, or `as(x, "dgCMatrix")` for a matrix alone, then `saveRDS()` |
| This matrix has no row names | nothing names its genes | in R, `rownames(x) <- genes`, then `saveRDS()` |
| This is a Seurat v2 object | Seurat 2 (2017–2018) classes | `UpdateSeuratObject()`, then `saveRDS()` |
| This is an h5Seurat file | SeuratDisk's own format, not read | `SeuratDisk::LoadH5Seurat()`, then `saveRDS()` |
| … saved as text / in R's native binary form | `saveRDS(ascii = TRUE)`, `xdr = FALSE` | save with the defaults |
| … holds an R data frame (or *an R list with a class (a data frame, for one)*, *an R character vector*), not a single-cell object or a matrix Cellucid can show | the file holds some other R value; an `.rds` of one is told so from its first bytes (*nothing more of it was read*) | save the single-cell object or the matrix itself; a data frame of counts as `saveRDS(Matrix::Matrix(as.matrix(counts), sparse = TRUE), "counts.rds")` |
| This MatrixMarket matrix is symmetric / complex / a dense array | not a count matrix | write the counts as a coordinate matrix |

`.qs` and `.qs2` files (the `qs` packages) are not R serialization: save the
object with `saveRDS(obj, file)`.

## Related pages

- {doc}`07_file_format_expectations`: every format Cellucid reads
- {doc}`18_open_loom_and_10x`: Loom, 10x `.h5` and `outs/` folders, read in place
- {doc}`19_multimodal_mudata`: modalities (Seurat assays, `altExps`)
- {doc}`../../r_package/index`: `cellucid_prepare()` from R
