# Which genes the built-in samples publish

**Audience:** anyone exploring the built-in sample datasets, especially wet lab
users looking for a specific marker
**Time:** 5–10 minutes
**What you’ll learn:**
- What the **Gene expression** search is searching in a built-in sample
- Why a gene that is genuinely in the underlying study can be absent from a sample
- How many genes each sample publishes and how they are named, and where to check that yourself
- What to do when you need a gene a sample does not carry

---

## The short version

The gene list in **Coloring & filtering → Gene expression** is exactly the list
of gene names the loaded dataset published, and nothing else. A common name
(`CD20`) finds the gene it is a name of ({ref}`common-gene-names`), where the
dataset has it.

The human atlases — **Suo**, **Garcia**, **He**, and **Kanemaru** — publish fewer
genes than their studies measured: Garcia, He, and Kanemaru every gene of an
integrated file that already held only 8,192, and Suo its study's 1,800 most
variable. **Papalexi** publishes the 4,000 most variable genes of its source and
those of its screen. So a real gene, measured in the real study, can produce **No gene
matches** here. And a gene with no approved symbol is listed under its Ensembl
accession. Both are properties of how these demonstration samples were built,
not a limit of Cellucid and not a defect in the studies.

---

## What you see when a gene is not there

Type a name the loaded dataset does not publish and the dropdown replaces the
result list with three lines:

- **No gene matches**, followed by your query in quotes;
- *Searched the N genes of this dataset, named by its var index; another var
  column of the file (symbols) can name them instead.*, where *N* is the
  loaded dataset’s own gene count
  and the source is the one **Gene names** uses (`var['feature_name']` once a
  column is chosen there), with a **Choose gene names…** button that opens it;
  and
- a **Why a gene may be missing** link, which opens
  {doc}`05_troubleshooting_fields_legends`.

When another column of the file holds the name, the last two give way to
**Found in** that column, with a button that names the genes by it.

```{figure} ../../../_static/screenshots/web_app/gene-search-no-match.png
:alt: The Gene expression list after typing a symbol this sample does not publish: No gene matches "CD19", a sentence saying it searched the 3,753 genes of this dataset named by its var index and that another var column (symbols) can name them instead, a Choose gene names… button, and a link Why a gene may be missing.
:width: 496px

The empty state on the Pancreas sample, searching for a human B-cell marker in
a mouse dataset. The number in the sentence under the heading is **this** dataset's own
published gene count, so it is the fastest way to tell a typo apart from an
absent gene.
```

For contrast, a query that does match simply lists the matches:

```{figure} ../../../_static/screenshots/web_app/gene-search-dropdown-open.png
:alt: The Gene expression search box holding the letters Rp with its list open below, naming the genes that contain them.
:width: 496px

Matching is a case-insensitive substring test over the published names; a name
none of them holds is also looked for among the common names of genes.
```

The viewer states that count and stops there on purpose: a dataset file records
the names it holds and nothing about what preparation left behind, so the app
cannot know whether your query was dropped, misspelled, or never measured.

Before concluding a gene is absent, note how the search behaves: it is a
**substring** match and it ignores letter case, so `gata3` finds `GATA3` and the
shorter `gata` matches every published name containing it. Every match is
listed: the list opens with the first 100 and builds the rest as you scroll or
arrow down, and **End** jumps to the last match.
Matching in the Analysis panel is stricter — see
[Where else this list is used](#where-else-this-list-is-used).

---

## The human atlases: which genes they hold

### Garcia, He, and Kanemaru: every gene of an 8,192-gene file

Garcia, He, and Kanemaru are built from integrated files produced upstream of
this project, and each of those files holds exactly **8,192** genes rather than a
whole transcriptome. The selection to 8,192 was made by that integration
pipeline, before any Cellucid step ran, and no record of the criterion travels
with the file. Each sample publishes every one of its file's genes.

That 8,192 is a per-dataset selection, not a fixed panel shared by the three.
The lists overlap only partially: any two of them share between 46.9% and 61.4%
of their genes, 2,877 genes are common to all three, and the three together hold
14,584 different genes.

### Suo: the 1,800 most variable genes of its study

Suo takes its cells and its latent space from an integrated file too, and its
counts from the study's public
[CELLxGENE](https://cellxgene.cziscience.com/) release, which holds all 31,867
genes measured. A store of every one of them would not fit: the samples are
served together from one GitHub Pages site, which may hold 1 GB. So the build
publishes the **1,800** genes that vary most, by scanpy's selection on analytic
Pearson residuals with one batch a donor
(`scanpy.experimental.pp.highly_variable_genes(flavor="pearson_residuals",
batch_key=<the donor>)`), and refuses a selection that leaves out one of six
markers of the sample's cell types (*CD3E*, *CD14*, *LYZ*, *PTPRC*, *MS4A1*,
*NKG7*). Each cell's `obs['total_counts']` still counts all 31,867.

### How the genes are named

The sources of the human samples name genes by Ensembl accession, and a gene's
default name should be the string a reader searches for. So the builds give each
gene its symbol from two dated public releases, with no network lookup:

1. an accession takes the symbol
   [HGNC](https://www.genenames.org/) approves for its gene (the release of
   2025-12-02), else the name Ensembl release 109 gives it;
2. an accession neither release names, or whose name two genes would share,
   stays the gene's name (`ENSG00000004948.16`, say): the gene is published
   under it, never left out;
3. an identifier that is not an accession is a name already and is kept.

Every published gene also keeps its upstream identifier in
`var['ensembl_gene_id']`; switch the gene names to that column under **Session ›
Data mapping › Genes**.

Symbols change. A gene your paper calls by an older symbol is listed under the
one HGNC approves today; if a search finds nothing, look the gene up at HGNC, or
search its accession with the names switched to `ensembl_gene_id`.

### What each sample publishes

| Sample | Catalog id | Genes measured or in the upstream file | Published | Named by symbol | Named by accession |
| --- | --- | --- | --- | --- | --- |
| Developing human immune system (Suo) | `suo` | 31,867 measured | 1,800 | 1,783 | 17 |
| Developing human gonad (Garcia) | `garcia` | 8,192 in the file | 8,192 | 7,046 | 1,146 |
| Developing human lung (He) | `he` | 8,192 in the file | 8,192 | 6,662 | 1,530 |
| Developing human heart (Kanemaru) | `kanemaru` | 8,192 in the file | 8,192 | 5,693 | 2,499 |
| 10k PBMCs with a UMAP and Leiden clusters | `pbmc10k-umap` | 33,538 in the file | 33,538 | 25,589 | 7,949 |
| Blood with and without interferon (Kang) | `kang` | 35,635 in the file | 18,464 | 16,233 | 2,231 |
| Human prefrontal cortex section (Maynard) | `maynard` | 33,538 in the file | 21,842 | 19,260 | 2,582 |

Kang and Maynard publish every gene counted in at least one of their cells.
**Papalexi** (4,017 of 18,649 genes) and **Wu** (19,808 of 30,727, those counted
in at least one cell) name genes by the symbols their source files give.

The two 10x PBMC samples hold the same 33,538 genes and the same counts. The raw
Cell Ranger file (`pbmc10k`) names them as Cell Ranger does, with the Ensembl
ids in `var['gene_ids']`; the store built from it (`pbmc10k-umap`) names them by
the rule above, so a clone name such as `AL627309.1`, which is no approved
symbol, is an accession there
({doc}`../b_data_loading/12_sample_dataset_provenance`). The 5k PBMCs with
surface proteins (`pbmc5k-protein`) are a Cell Ranger file too, named the same
way, their antibodies as 10x names them (`CD3_TotalSeqB`).

:::{note}
Every published count above is the number of rows of `var` in that sample's
own AnnData file in the sample catalog ({doc}`../b_data_loading/12_sample_dataset_provenance`),
which is also the gene count the dataset panel shows. How each gene was named is
counted as `analysis_contract.gene_naming.census` in the sample’s
`sources/<id>.json` in
[`cellucid-datasets`](https://github.com/theislab/cellucid-datasets), beside the
genes' selection for Suo, and the build refuses to publish a rebuild whose
census differs. Read those rather than this page if you are verifying a build;
they change when a sample is regenerated.
:::

---

## Pancreas is filtered for a different reason

The **Pancreatic endocrinogenesis (scVelo)** sample is mouse, and its source
already indexes genes by MGI symbol, so no naming step applies to it and none of
the above is why its gene axis is smaller than its source.

Pancreas publishes the 3,753 of its source’s 27,998 genes that are both marked
`highly_variable_genes == "True"` and nonconstant. That is a separate, pinned
selection made in its build script, and it is described in
{doc}`../b_data_loading/10_standard_pancreas_dataset`. Do not read the rules
above onto it.

---

## Where else this list is used

The published gene axis is the same list every part of the app draws on, so the
same absence shows up beyond the search box:

- coloring by a gene, and every legend and filter that follows from it;
- {doc}`../h_analysis/06_analysis_mode_differential_expression_de` and
  {doc}`../h_analysis/08_analysis_mode_genes_panel`, whose results can only ever
  cover published genes; and
- {doc}`../h_analysis/07_analysis_mode_gene_signature`, where a pasted gene list
  is matched **exactly** and case-sensitively against the published names, with
  no aliasing — a stricter rule than the search box’s substring match.

A marker table or a signature score computed on one of the atlases is
therefore computed over its published genes, not over the study’s full gene
axis. That is worth stating when you report a result from a demonstration
dataset.

---

## What to do if you need a gene that is not there

**First, confirm it is really absent.** Search a short, distinctive substring
rather than the full name, and if the match list keeps growing as you scroll,
narrow the query until it is short enough to read through. Then search its
Ensembl accession, for a gene no symbol names.

**If it is absent, no in-app setting brings it back.** The gene panel is fixed by
the sample's file; the viewer has nothing to re-enable, and reloading the sample
produces the same list.

**Work from a dataset that carries the gene.** The built-in samples are fixed
demonstration datasets, so a full gene axis has to come from data you prepare
yourself:

- Open your own data in the browser (`.h5ad`, AnnData Zarr, `.h5mu`, `.loom`,
  10x `.h5`, a Seurat or SingleCellExperiment `.rds`, and the other formats in
  {doc}`../b_data_loading/07_file_format_expectations`), or through
  {doc}`../b_data_loading/04_server_tutorial` or
  {doc}`../b_data_loading/05_jupyter_tutorial`; any of them opens as it is.
- Or write a Cellucid-ready AnnData of your own with
  {doc}`../../python_package/c_data_preparation_api/index`, choosing
  `var_gene_id_column` so genes are named the way your readers will type them.
  {doc}`../../python_package/c_data_preparation_api/05_var_gene_metadata` and
  {doc}`../../r_package/c_data_preparation_api/05_var_gene_metadata` cover that
  choice, including resolving accessions to symbols in your own preprocessing.

**If you want these exact studies at full depth,** start from the upstream
accession. {doc}`../b_data_loading/12_sample_dataset_provenance` names the study,
URL, and citation behind each sample and states what is and is not reproducible
about each one.

---

## Next steps

- {doc}`02_field_selector_ux` — how the gene search, rename, delete, and restore
  behave.
- {doc}`05_troubleshooting_fields_legends` — the symptom-driven guide the in-app
  **Why a gene may be missing** link opens.
- {doc}`../b_data_loading/12_sample_dataset_provenance` — what to cite for each
  sample and how reproducible each one is.
