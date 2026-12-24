# Sample dataset provenance and reproducibility

Cellucid's built-in sample picker offers twelve datasets, published in
[`cellucid-datasets`](https://github.com/theislab/cellucid-datasets) and
listed by one dataset catalog, `anndata/datasets.json`, which GitHub Pages
serves at `https://theislab.github.io/cellucid-datasets/anndata/`. Ten are
Cellucid-ready AnnData Zarr stores (`anndata/<id>.zarr/`), which any AnnData
reader opens (`anndata.read_zarr`, and `mudata.read_zarr` for Papalexi, which
holds RNA and proteins). Each of those is built from published
data and names its upstream study, that study's URL, and the citation to use
in its own `uns['cellucid']` (`source` and `citation`), which the **Dataset**
box shows (**Details**: **Source**, **Citation**). The other two, `pbmc10k` and
`pbmc5k-protein`, are raw Cell Ranger files published unchanged, and one of the
ten stores, `pbmc10k-umap`, is built from the first (see "The 10x Genomics
PBMCs" below).

The ten stores carry the same reproducibility guarantee. Each is rebuilt by a pinned
build script that verifies its source file, its environment, the writer's own
code, and everything it writes, and that stops rather than publishes when a
rebuild differs anywhere. What differs between them is where the source comes
from: Pancreas, Kang, Maynard, Papalexi and Wu download public files and the
PBMC store reads the file published beside it, while the four human atlases are built from
integration outputs the dataset repository does not hold and may not
redistribute. This page says exactly what is pinned and what
that does and does not let you do.

## The catalog

| Sample | Catalog id | Cells | Genes | Upstream study |
| --- | --- | --- | --- | --- |
| Blood with and without interferon (Kang) | `kang` | 24,673 | 18,464 | [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) |
| Human prefrontal cortex section (Maynard) | `maynard` | 3,639 spots | 21,842 | [LieberInstitute/HumanPilot](https://github.com/LieberInstitute/HumanPilot), section 151673 |
| CRISPR screen with protein (Papalexi) | `papalexi` | 20,729 | 4,017, and 4 proteins | [scPerturb](https://doi.org/10.5281/zenodo.7041849), of [GSE153056](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153056) |
| Kidney cancer T cells and clones (Wu) | `wu` | 19,967 | 19,808 | [GSE139555](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139555) |
| Developing human immune system (Suo) | `suo` | 560,646 | 1,800 | [E-MTAB-11343](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-11343) |
| Developing human gonad (Garcia) | `garcia` | 219,731 | 8,192 | [E-MTAB-10551](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-10551) |
| Developing human lung (He) | `he` | 71,650 | 8,192 | [E-MTAB-11278](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-11278) |
| Developing human heart (Kanemaru) | `kanemaru` | 131,636 | 8,192 | [Developing Heart Cell Atlas](https://www.heartcellatlas.org/foetal.html) ([doi:10.1101/2024.04.29.591736](https://doi.org/10.1101/2024.04.29.591736)) |
| Pancreatic endocrinogenesis (scVelo) | `pancreas` | 3,696 | 3,753 | [GSE132188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132188) |
| 10k PBMCs, healthy donor (10x Genomics) | `pbmc10k` | 11,769 | 33,538 | [10k PBMCs from a Healthy Donor (v3 chemistry)](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0) |
| 10k PBMCs with a UMAP and Leiden clusters (10x Genomics) | `pbmc10k-umap` | 11,769 | 33,538 | [10k PBMCs from a Healthy Donor (v3 chemistry)](https://www.10xgenomics.com/datasets/10-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0) |
| 5k PBMCs with surface proteins (10x Genomics) | `pbmc5k-protein` | 5,247 | 33,538, and 32 proteins | [5k PBMCs from a Healthy Donor with Cell Surface Proteins (v3 chemistry)](https://www.10xgenomics.com/datasets/5-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-with-cell-surface-proteins-v-3-chemistry-3-1-standard-3-1-0) |

The counts are the cell and gene counts each file holds, as the **Dataset** box
shows them. The sample picker says beside each name which maps a sample has: 2D,
or 2D and 3D. The two raw files have none.

Suo holds the cells of the study's hematopoietic lineage that its public
CELLxGENE release holds too, because that release gives the counts of every gene.
The 1,301 cells of the lineage the release does not hold are left out; all of
them are the cell type *Macrophage phagocytosing pericytes*, which therefore is
not in the sample.

The ArrayExpress accessions are the ones holding each study's single-cell
RNA-seq libraries. For Suo that is E-MTAB-11343; E-MTAB-11341 is the same
study's Visium spatial accession, not the source of this sample. Kanemaru is the
fetal heart of the Developing Heart Cell Atlas (Cranley, Kanemaru et al.,
bioRxiv 2024), whose RNA data have no public archive accession, so it is
identified by its preprint DOI and its data portal; the adult-heart study
E-MTAB-12916 shares none of its donors.

Each store holds its embeddings in `obsm`. The four human atlases each carry a
2D UMAP (`X_umap_2d`), for Suo and Garcia with one in 1D and one in 3D from the
same neighbor graph (`X_umap_1d`, `X_umap_3d`), the first two components of the unintegrated PCA
(`X_pca`), and the integrated latent space the graph was built on (`scvi`, or
`scanvi` for Suo), which is the dataset's `latentKey`. The graph is stored with
scanpy's record of it (`uns['neighbors']`), whose `use_rep` names the latent
space it was built on. Garcia, He, and Kanemaru
also carry the 2D UMAP shipped in their source files (`X_umap`). Kang holds its
authors' t-SNE, Wu its authors' UMAP, Papalexi a UMAP computed for the sample,
and Maynard the spots' places on the tissue (`spatial`) with its picture.
Pancreas has its own set; see {doc}`10_standard_pancreas_dataset`. Every sample
that has a map opens on a 2D one.

The gene count above is the whole gene axis the viewer can search. Kang, Maynard
and Wu publish every gene counted in at least one of their cells. For the
atlases, Pancreas and Papalexi it is smaller than the upstream study's: Papalexi
publishes the 4,000 most variable of its source's 18,649 genes, with every gene
the screen targets and the genes of its four proteins; Suo the
1,800 most variable of its study's 31,867 genes; Garcia, He, and Kanemaru every
gene of integrated files that had already been reduced to 8,192 features
upstream; and `pancreas` the highly variable, nonconstant genes of its
27,998-gene source. None of these reductions is recoverable in the viewer, so if
you are looking for a specific gene, read
{doc}`../d_fields_coloring_legends/07_genes_in_the_built_in_samples` before
concluding it is absent from the study.

## Kang, Maynard, Papalexi and Wu

Four published studies, each chosen for one question. Each store's description,
in the **Dataset** box, says what it holds, and `sources/<id>.json` says what was
taken from where, what was changed, and on what terms.

`kang` (Kang et al., Nature Biotechnology 2018) is blood of eight lupus patients,
each as control and after six hours with interferon beta. It holds the raw counts
of the 24,673 cells the authors call singlets and give a cell type, their labels,
patients and t-SNE. Eight patients in both conditions make it the sample for
comparing conditions patient by patient
({doc}`../h_analysis/06_analysis_mode_differential_expression_de`).

`maynard` (Maynard et al., Nature Neuroscience 2021) is section 151673 of the
study's twelve Visium sections of human dorsolateral prefrontal cortex: the raw
counts of its 3,639 spots, their places, the picture of the stained section and
the layer the authors gave each spot (28 have none). Counts, places, layers and
picture are as published; genes are renamed, and those without a count left out.
The study's repository, LieberInstitute/HumanPilot, is under the Artistic
License 2.0. See {doc}`../c_core_interactions/10_tissue_sections`.

`papalexi` (Papalexi et al., Nature Genetics 2021) is a pooled CRISPR screen of
THP-1 cells with four surface proteins measured in the same cells, as scPerturb
publishes it under CC BY 4.0: RNA and protein counts, each cell's guide and
replicate. The gene a guide is against (`obs['target']`) is read from the
guide's name. The source holds no map; the UMAP is computed for the sample, by
Scanpy's standard workflow.

`wu` (Wu et al., Nature 2020) is the T cells of the study's three patients with
kidney cancer, from tumor, normal adjacent tissue and blood, as the scverse
package scirpy publishes them: raw counts, the authors' clusters and UMAP, and
each cell's receptor chains. The clones (`obs['clone']`, `obs['clone_size']`) are
found by the rule Cellucid reads a table of receptors with; the authors' own
clonotypes are left out. Its starting view colors the cells by the size of their
clone. For a first look open **Clones** and press **Run**: it compares the
clusters over the eight samples. With Groups `tissue`, Samples `patient` and
Show **Shared** it says what the tissues of the three patients have in common:
tumor and blood 0.80, tumor and normal tissue 0.45, blood and normal tissue 0.35.

## The 10x Genomics PBMCs

`pbmc10k` is 10x Genomics' public dataset "10k PBMCs from a Healthy Donor (v3
chemistry)": its filtered feature-barcode matrix, written by Cell Ranger 3.0.0,
published byte for byte as 10x Genomics serves it, as
`anndata/pbmc10k_v3_filtered_feature_bc_matrix.h5`. It holds the raw counts of
every cell Cell Ranger called (33,538 genes, all Gene Expression) and nothing
else: no embedding, no clustering, no cell metadata. Cellucid opens it to an
empty view, from which everything else is computed.

The file is not built, so nothing about it is a build's choice. Its build record,
`sources/pbmc10k.json`, pins the source URL with its byte count and SHA-256,
and `scripts/fetch_source_file.py` downloads it, checks both, and places it
unchanged (`--check` verifies the published file). A file states no name or
citation of its own, so its catalog entry carries them: the dataset's title,
10x Genomics, the year and its page, and its licence, CC BY 4.0, which the
**Dataset** box shows after the citation. Cite it as that entry says.

`pbmc10k-umap` is a store built from that same file, for a first look at the
cells without computing anything: every cell and every gene with its raw counts
unchanged, a 2D UMAP (`X_umap_2d`), the
50-component PCA it comes from (`X_pca`, its `latentKey`), the neighbor graph,
20 Leiden clusters (`obs['leiden']`), and each cell's total counts and number of
genes. Its cells and counts are the raw file's; its gene names are not in every
case, because the build names genes as it does for the atlases
({doc}`../d_fields_coloring_legends/07_genes_in_the_built_in_samples`).

`pbmc5k-protein` is 10x Genomics' "5k Peripheral Blood Mononuclear Cells (PBMCs)
from a Healthy Donor with Cell Surface Proteins (v3 chemistry)", a CITE-seq
dataset: its filtered feature-barcode matrix, written by Cell Ranger 3.1.0 and
published byte for byte (`sources/pbmc5k-protein.json`), under the same licence.
Beside the raw counts of the genes it holds those of 32 TotalSeq-B antibodies, 29
of surface proteins and 3 isotype controls, as a modality of their own
({doc}`19_multimodal_mudata`). It too opens to an empty view.

## How each sample is built

Four build scripts in `cellucid-datasets/scripts/` produce the ten
stores, and all delegate everything that does not depend on the dataset
to one shared module, `pinned_build.py`:

- `build_pancreas.py` builds `pancreas`. It downloads the commit-pinned scVelo
  source file, or reads a local copy passed with `--source`.
- `build_atlas.py --dataset <id>` builds `suo`, `garcia`, `he`, and `kanemaru`
  with one recipe: it reads the integration output, applies the published cell
  subset (Suo only), curates `obs`, computes one neighbor graph on the
  integrated latent space with the UMAPs its record names (2D for He and
  Kanemaru, 1D, 2D and 3D for Suo and Garcia), single-threaded and
  seeded, names the genes, and writes the Cellucid-ready AnnData. Garcia, He, and
  Kanemaru take their counts from the integration output and publish all of its
  8,192 genes. Suo takes its cells' counts from the study's CELLxGENE release,
  where they cover 31,867 genes, and publishes the 1,800 most variable
  (`scripts/gene_selection.py`: analytic Pearson residuals, one batch per donor).
- `build_pbmc10k.py` builds `pbmc10k-umap` from the published Cell Ranger file
  with Scanpy's standard workflow: counts normalized to 10,000 a cell and
  log-transformed, 2,000 highly variable genes, a 50-component PCA, 15 nearest
  neighbors, the 2D UMAP, and Leiden clusters at resolution 1. The store
  publishes the counts, not the normalized values.
- `build_study.py --dataset <id>` builds `kang`, `maynard`, `papalexi` and `wu`:
  it downloads the files the record names, checks the digest of each, keeps the
  cells, labels and maps the record lists, and writes the Cellucid-ready AnnData,
  or the MuData for Papalexi's two modalities.

The genes of the atlases, the PBMC store, Kang and Maynard are named by one rule
(`scripts/gene_symbols.py`): HGNC's approved symbol, else the name Ensembl gives,
else the accession. Every build sums each cell's total count into
`obs['total_counts']` before any gene is selected, and `cellucid.prepare()`
records what the totals cover as `uns['cellucid']['totalCounts']`: `"over": "all
genes"` for Suo, Pancreas, the PBMC store and the four studies, whose sources
hold every gene measured, and `"over": "source panel"` for Garcia, He, and Kanemaru, whose
source holds 8,192 genes and no whole-transcriptome totals, so the totals cover
that panel, not the whole cell. Each store's totals are pinned by digest.

The atlas and PBMC builds read their inputs from `--source-dir`, which defaults
to `$CELLUCID_ANNDATA_DIR` and otherwise to a `.anndatas/` directory beside the
repository.

Each sample has one build record, `sources/<id>.json`, which is the build's
contract rather than a description of it. The environment every sample is built
in is recorded once, in `sources/build-environment.json`, together with
`requirements-build.lock`.

## What the pins cover

- **The environment** — the build host (operating system and machine, C
  library, processor model, container image, and every conda package of the
  build environment; see "Where the stores are built" below), the interpreter
  implementation and version, the zlib runtime version, the BLAS libraries and
  the processor kernels they chose, one thread for every numerical library,
  and the fixed hash seed and random seed, all from
  `sources/build-environment.json`. `requirements-build.lock` is itself pinned
  by SHA-256, every package it lists must be installed at exactly that version,
  and the installed distributions must be exactly that set plus `cellucid`.
- **The producer** — a SHA-256 over each `cellucid` source file
  `prepare()` executes, combined into one manifest digest, plus a check at build time
  that the writing path reached no module the list omits, so the pin cannot
  quietly stop covering the writer. The installed `cellucid` version must equal
  the recorded producer version.
- **The input** — the source file's byte size and SHA-256, verified against the
  actual file before it is read, and digests of every array the build reads from
  it. Garcia, He, and Kanemaru also pin, by size and SHA-256, the upstream gene
  identifier list, and Suo its study's CELLxGENE release. The two releases the
  gene names come from (HGNC and Ensembl) are pinned once, in
  `sources/gene-symbols.json`.
- **The analysis** — the parameters and digests of everything the build
  derives: the neighbor graph and the embeddings, the gene-naming census of the
  atlases and the PBMC store, the genes Suo's selection chose, the PBMC store's
  PCA and clusters, and the velocity projections of Pancreas.
- **The output** — the `uns['cellucid']` the store carries, the published
  expression matrix (shape, stored values and digest), and the file count,
  total byte size, and a SHA-256 store digest over every file of the store.

The environment and producer checks run before the build reads a source,
touches the network, or writes output. The new store is written into a
staging location beside the published one, read back with anndata and
compared element by element with what was written and with everything
`sources/<id>.json` pins, and only then swapped into place. A rebuild that
differed anywhere stops instead of publishing, and a second build reproduces
the store byte for byte. The dataset repository's contract suites re-measure
every published store against the same store digest and open each one with
anndata, so a store that changes under the repository fails there too.

The store digest is also the store's `version` in the catalog
({ref}`dataset-catalog-contract`), written there by the build that records it
and required there by every rebuild: it names the store's content, so what the
viewer reads and computes of a sample (the principal components a reference
mapping makes on it, the parts it read) is kept in the browser for a later
visit, and is dropped once a rebuilt sample opens under another digest.

The store digest covers the dataset's own files, not its starting view
({doc}`../l_sessions_sharing/04_official_sample_states`): the session file's
bytes are pinned by the catalog entry's own `session.sha256` and
`session.bytes` instead, so the view can be republished without moving a
store pin.

## Where the stores are built

The ten stores are built on one host, which `sources/build-environment.json`
records: Linux on x86-64 with glibc 2.43, inside the `cellucid-dev` container
image (Ubuntu 26.04, named by the digest of its base image and the dated
Ubuntu package snapshot it installs from), with a conda environment of
CPython 3.12.13 and zlib 1.3.2 that holds exactly `requirements-build.lock`,
on an AMD EPYC 9745 processor. A build anywhere else stops before it reads a
source and names each way its host differs.

The processor is part of the host because the numerical libraries choose
their code by it. numpy's OpenBLAS runs its Cooper Lake kernels on an EPYC
9745 and its Skylake-X kernels on an Intel Xeon Gold 6248R, and the neighbor
search and UMAP's layout are compiled for the processor they run on. Built
from the same source on those two processors, Pancreas differs in its 1D and
3D UMAPs and in the velocity projected onto them; two EPYC 9745 machines
write the same bytes. The thread count matters the same way: with eight
threads instead of one, the velocity fit keeps 1,038 genes instead of 1,037.
So every library runs on one thread, set by the build itself.

The sample stores are Zarr format 2 compressed with zlib, whose stream names no
operating system; a gzip header does, so Cellucid's Zarr format 3 stores write
one fixed header everywhere. Each catalog `version` is the store's digest, so a
browser drops what it kept of a sample when the sample is rebuilt.

## What the pins do not claim

- **That the upstream file is immutable.** The Pancreas build downloads its URL
  unless it is handed a local copy. It is the recorded digest, not the URL, that
  turns a changed or unavailable upstream into a failure rather than a silent
  difference.
- **That anyone can rebuild the four atlases.** Their sources are outputs of an
  scVI/scANVI integration pipeline — derivatives of the upstream studies above,
  not archive downloads — and are not redistributable. The repository
  never holds them; `sources/<id>.json` records exactly which bytes rebuild each
  one, and the build refuses any others. Without those exact files you can verify
  a published store but not regenerate it.
- **That the build runs anywhere.** It refuses to start on any host but the
  recorded one (another processor, operating system, C library, image, BLAS
  build, interpreter, or installed package set) rather than publishing
  something different under the same name. Anyone can verify a published
  store against its record; rebuilding it byte for byte takes that host.

## What to do with this

- **Citing a sample.** Cite the upstream study, not Cellucid and not the
  dataset repository. Each file carries the study name and URL under
  `uns['cellucid']['source']` and the citation under
  `uns['cellucid']['citation']`. To cite Cellucid
  itself, see {doc}`/citing`.
- **Confirming you hold the published store.** Compare the store you have
  against the output contract in `sources/<id>.json`
  (`anndata_contract.recorded`): its store digest, file count, and total byte
  size. These values change
  whenever a dataset is regenerated, so read them from the file rather than
  copying a digest out of documentation.
- **Rebuilding.** `pancreas` can be rebuilt from the dataset repository alone;
  `pbmc10k-umap`, `kang` and `maynard` also need the two naming releases
  (`gene_symbols.py fetch` downloads them), `papalexi` and `wu` nothing more, and
  the four atlases their pinned source files. Every rebuild needs the
  host and environment `sources/build-environment.json` records.
- **Needing a pinned build of your own.** Write a Cellucid-ready AnnData from
  the upstream study yourself with {doc}`../../python_package/c_data_preparation_api/index`, and
  record the source digest and the environment beside the result as described
  in
  {doc}`../../python_package/b_concepts_mental_models/04_dataset_identity_and_reproducibility`.

## Related pages

- {doc}`10_standard_pancreas_dataset` — what the Pancreas sample contains and
  how to load it.
- {doc}`../d_fields_coloring_legends/07_genes_in_the_built_in_samples` — which
  genes each sample publishes, how they are named, and why the rest are not
  there.
- {doc}`../l_sessions_sharing/04_official_sample_states` — the default
  session the sample catalog names for each sample.
- {doc}`06_dataset_identity_why_it_matters` — what makes two loads the same
  dataset for sessions, sharing, and community annotation.
- {doc}`11_custom_dataset_repository` — publishing and validating a catalog of
  your own.
