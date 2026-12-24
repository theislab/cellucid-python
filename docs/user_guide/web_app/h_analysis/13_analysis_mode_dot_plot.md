# Analysis mode: Dot plot

**Audience:** wet lab + computational users (marker panels, cluster annotation)
**What you’ll learn:**
- What the color and the size of a dot mean
- How to enter gene sets, and what happens to genes the dataset lacks
- How to draw surface proteins beside the genes
- How to plot QC metrics, scores, activities or your own numbers by group
- How the values compare to scanpy’s `pl.dotplot` and `pl.matrixplot`

**Prerequisites:**
- A dataset loaded with gene expression, or with numeric fields of its cells
- A categorical field to group the cells by; a second one to compare conditions inside each group

---

## What a dot plot shows

One dot per gene and group:

- its **color** is the gene’s mean expression in the group’s cells;
- its **size** is the fraction of the group’s cells that express the gene
  (value above the cutoff, 0 by default).

A cell with no value of a gene — a MuData modality that did not measure it
(CITE-seq protein on some cells, a multiome cell without ATAC), a layer holding
`NaN` — is left out of that gene’s mean, fraction and violin, as differential
expression and marker genes leave it out: they are over the group’s cells
**with a value**. A **Cells without a value** row in the result line's
**(i)** says when a gene has such cells, the hover names a group’s cells and how many hold a value, and the
expanded view’s summary counts them.

A dot plot answers “which groups express these genes, and how uniformly?” —
the usual way to check a marker panel against clusters. **Matrix plot** shows
the same means as colored cells, without the sizes; **Stacked violin** shows
each gene’s whole distribution in each group.

As in scanpy, the dot area grows as the fraction to the power 1.5, scaled so the
largest fraction, rounded up to the next 10%, fills the largest dot. The size
key shows 20 to 100% of that fraction, each step as large as the plot draws
it; where the plot has no room for five steps it shows three, or two. The dots
are opaque, so a dot's color is the color bar's at its value.

---

## Group by and genes

- **Group by**: the categorical field whose groups are the rows. The default is
  the field the cells are colored by, when it is categorical and not named
  like a sample; otherwise the best field named like a cell type, then another
  annotation, a lineage, then clusters (the ranks of
  {doc}`../d_fields_coloring_legends/02_field_selector_ux`); otherwise the
  first not named like a sample.
- **Split by**: a second categorical field, or **None**
  ([below](#split-by-a-second-field)).
- **Genes**: one or more named gene sets. Type or paste genes (commas,
  semicolons, spaces, tabs or new lines all separate), take a published set
  (**From the library…**: [Gene sets](07_analysis_mode_gene_signature.md#gene-sets)), import a `.txt`,
  `.csv`, `.tsv` or `.gmt` file, or take **From markers** (one set per group of
  the shown Marker genes result, in the order of the field's legend: with
  **Group by** on the same field, each group's own genes lie along the
  diagonal). Each set is a bracketed, labeled block of columns.

Gene names match exactly, else by case when only one gene matches (`cd3e`
becomes `CD3E`), and a name two genes have is the first of them, which is said
({ref}`gene-names-shared`). A common name (`CD20`) becomes the gene it is a name of as
you add it; one of several genes stays as typed and is said, for you to choose
({ref}`common-gene-names`). Genes the dataset does not have are left out and listed in
the result line's **(i)** (an **n not found** row); they never stop the run. A surface
protein is chosen in the same box ([below](#proteins-beside-genes)). With another **Expression matrix**
the genes are matched against that matrix's own names (`raw.X` has its own), so a
gene only raw has is found there
([Expression matrix](08_analysis_mode_genes_panel.md#expression-matrix)).

```{figure} ../../../_static/screenshots/analysis/dotplot-result.png
:alt: The Dot plot form with Group by clusters and one gene set, Set 1, holding eight pancreatic markers as chips (Krt19, Sox9, Neurog3, Fev, Ins1, Gcg, Sst, Ghrl), the box to add or paste more, Clear, Add set, Import and Export, More options, the Run button, and under it the line the result opens with: 8 genes, 8 groups of clusters and the cell count.
:width: 468px

**Group by** `clusters` and one gene set of eight pancreatic markers, entered
as chips. After **Run** the line under it says what was drawn: genes, groups
and cells.
```

## Split by a second field

**Split by** draws each group once per category of a second field: each cell
type in control and in treated, each cluster in each sex. The rows of one group
stand together under a bracket with the group's name, each named by its
category, so the conditions are compared inside a cell type.

- The mean, the fraction and the violin of a row are over the cells that are in
  the group **and** in the category, as scanpy's
  `pl.dotplot(…, groupby=['cell_type', 'condition'])`. Scaled 0–1 or as a
  z-score, a gene is scaled over all rows.
- A pair with no cell in scope has no row, and a cell without a category of
  either field is in none.
- The groups stand in the order they have unsplit (the legend's, by size, or by
  the dendrogram of the whole groups), and the categories inside each in the
  second field's order.
- The result line says both, `8 genes · 11 groups × 2`.

A difference between two rows is of cells, not of samples: test it with
{doc}`06_analysis_mode_differential_expression_de` on samples.

---

(proteins-beside-genes)=
## Proteins beside genes

In a dataset with surface proteins (CITE-seq: {doc}`../b_data_loading/19_multimodal_mudata`)
the box takes genes and proteins. The list that opens as you type names the
modality of each protein (`CD3 · prot`), and its chip is the whole name,
`prot:CD3`.

- **A name typed or pasted alone** (`PDL1`) is the gene of that name. Where no
  gene of the **Expression matrix** has it, it is the protein, and the chip says so: `prot:PDL1`. Where both
  have it (`CD4`), it is the gene: choose the protein in the list, or type
  `prot:CD4`.
- **Two blocks.** The genes come first, then the proteins, each block under its
  modality's name. With several sets a bracket says both (`prot · T cells`).
- **Two color scales.** Each block has its own color bar with its own unit
  (`Mean of rna · log1p(norm.)`, `Mean of prot · CLR`) and its own **Color map**.
  A red and a blue dot of the same depth are not the same amount: compare
  colors inside a block.
- **One size, two cutoffs.** A dot is the share of the group's cells above a
  cutoff. An antibody that binds nothing still leaves a few counts in most
  cells, so above 0 nearly every protein would be a full dot. **Protein above**,
  left empty, is therefore:

| Values of the proteins | Protein above | The size legend says |
|---|---|---|
| CLR of counts | ln 2, about 0.69 | *above their own mean protein* |
| dsb | 3.5 | *above 3.5* |
| Any other values, as the file stores them | 0 | *above 0* |

CLR is taken here within each cell, over its proteins (Seurat's `margin = 2`;
{ref}`values-of-proteins`): `ln(1 + x / g)`, where `g` is the cell's own mean, the
geometric mean of 1 + count. It is ln 2 where the count `x` equals `g`, so the
share is of the cells that have more of this protein than of their average one.
It does not depend on the other cells. It is a plain default, not a test of who is
positive: a small panel, or one in which most antibodies bind, raises a cell's
mean, so set your own number where your controls give one. For dsb, 3.5 standard
deviations above ambient noise is the threshold its authors apply to every protein
([Mulè, Martins & Tsang 2022](https://doi.org/10.1038/s41467-022-29356-8)); the
methods text cites them.

The proteins are read from their own modality whatever **Expression matrix**
says, which is of the genes. Proteins alone are drawn and counted the same way,
so a protein looks the same with and without genes beside it.
Order by a dendrogram the groups cluster by the genes alone. **Score as signature**
takes the genes and leaves the proteins out.

(numeric-fields)=
## Numeric fields

**Numeric fields** draws numeric columns of the cells as it draws genes, as
scanpy’s dot plot takes `obs` columns beside genes: QC metrics
(`total_counts`, `pct_counts_mt`), module scores, a pseudotime, the activities
an activity method computed (`collectri_ulm[Neurog3]`), or your own numbers.
Choose them in the list (it can be searched, and holds each column of a matrix
of numbers by its name); they stand after the genes, in the order you checked
them, or alone when no gene is given.

- Their values are **as stored**: never normalized or log-transformed. A cell
  without a value is left out, as of a gene.
- The columns of one matrix stand under its name (`collectri_ulm`) and are
  named by their column (`Neurog3`); other fields beside genes stand under
  **Fields**.
- **Color**: a count of 12,000 and a share of 4 % have no common color scale.
  Under **Automatic**, the default, the color is the mean while everything
  drawn has one unit (genes; the columns of one matrix; one field), and the
  mean scaled 0–1 per gene and field over the groups once it has more. The
  color bar says which.
- **Size**: the share of the group’s cells above **Expressed above** (0), which
  the size legend then calls “above 0”: for an activity or a score the share of
  cells where it is positive. For numbers that are always positive every dot is
  full: take **Matrix plot**, or **Stacked violin**, which draws each field’s
  distribution on a scale of its own.
- Where genes are read for a sample of the cells, fields beside genes are of
  the same cells, and fields alone of every open cell. A group with no cell
  among them has no place in the plot: the line above Run and the result's say
  so (`10 of 47 groups`), and its **(i)** names each ({ref}`samples and groups that are not read <samples-and-groups-not-read>`).

---

## Groups and cells

Under **More options → Groups and cells**:

- **Groups to show**: all groups, or a chosen few.
- **Cells**: all cells, the cells the view shows, or the cells of one highlight
  page ({ref}`its visible cells <a-page-while-cells-are-hidden>`); **Automatic**, the default, is the cells the view shows while it hides
  any, else all ({ref}`which cells a run takes <which-cells-a-run-takes>`). A
  group with no cell in scope is left out.

---

## Values

Under **More options → Values**:

| Option | Choices | scanpy |
|---|---|---|
| Expression matrix | Mapped (the matrix the data mapping shows); X, a layer or raw for this plot alone | `layer=` / `use_raw=` |
| Color | Automatic: the mean, scaled 0–1 when [numeric fields](#numeric-fields) of another unit are drawn; the mean; mean scaled 0–1 per gene; mean as z-score per gene | `standard_scale=None` / `'var'`; z as `scipy.stats.zscore` over the groups |
| Expressed above | a number, 0 by default | `expression_cutoff` |
| Protein above | a number; left empty, [by the proteins' values](#proteins-beside-genes) (in a dataset with proteins) | |
| Mean of expressing cells only | off / on | `mean_only_expressed` |

On counts without their ambient RNA ({ref}`Ambient RNA <compute-decontx-corrected>`)
a dot keeps its size, for no corrected count is 0: compare the colors, or raise
**Expressed above** (try 0.5). The result's (i) says so.

The values averaged are counts normalized and `log1p` whatever **Data mapping ›
Expression values** shows (to its target: 10,000 counts per cell unless the
median of the cells' totals was chosen there; scanpy's dot plot of
`normalize_total(target_sum=1e4)` + `log1p` data), as Marker genes tests them,
so the dots agree with the markers they show; a matrix that is not counts is
averaged as stored; see
[Values tested](08_analysis_mode_genes_panel.md#values-tested). The expanded
view's **Values** row and `about.values` say which, and the color bar names
them when they are not as stored (`Mean expression · log1p(norm.)`), as the
CSV's means column does (`mean · log1p(norm.)`) — the values of the run, so a
stale result keeps its own.

The mean, fraction and mean of expressing cells match `pl.dotplot`’s
`dot_color_df` and `dot_size_df` (the web app’s test suite holds them to it,
including a layer with negative values, where zeros are not expressed and the
mean includes the negatives).

---

## Layout

Under **More options → Layout** (these redraw without reading again):

- **Plot**: dot plot, matrix plot or stacked violin. A stacked violin draws,
  in each cell, the gene's distribution in the group: its values run up the
  cell (40 equal bins over the gene's range in the plotted cells, zero
  included) and the share of the group's cells at each value runs across it,
  filled with the cell's color value. Each gene's violins share one value
  scale and one width scale.
- **Genes down, groups across**: swap the axes.
- **Group order**: as in the legend ({ref}`the-order-of-categories`), largest group first, or by a dendrogram
  (below).
- **Color map**: Reds, Viridis or Blues; **Protein color map**, in a dataset with
  proteins, the same for theirs (Blues by default).
- **Largest dot**: automatic (fitted to the room each row and column has) or 12–32 px.

### Ordered by a dendrogram

By a dendrogram, the groups take the order of their field's dendrogram when it
has one, as scanpy's `sc.pl.dotplot(…, dendrogram=True)` does: the
dendrogram you computed of the field last
({ref}`Compute › Clustering › Dendrogram <compute-reference-dendrogram>`),
else the file's own `uns['dendrogram_<field>']` (what `sc.tl.dendrogram`
writes). A field you renamed, or whose categories you renamed, still has its
dendrogram. Groups the plot leaves out (a subset of them, a group with no cell
among the plotted ones) keep the dendrogram's order among those it shows. The
line's **(i)** says which dendrogram ordered them (`By the dendrogram
dendrogram_cell_type.`).

A dendrogram orders the groups only while its leaves are the field's categories
in order. After categories are merged (a merge makes a field of its own, which
is asked for its own dendrogram, then for the one of the field it was made
from), added, removed or reordered, the groups are ordered as without one, and
the line turns amber, its **(i)** saying why: compute the dendrogram again on
the field as it is now. Without a dendrogram, the groups are clustered by the
plotted genes' mean profiles (correlation distance, average linkage, scipy's
leaf order; where no gene is plotted by the fields', each z-scored over the
groups), on the analysis workers, so thousands of groups leave the page
responsive.

When the file holds `dendrogram_cell_type` and you compute another of
`cell_type` (`dendrogram_cell_type_2`, since a file's own key is never
replaced), the plot takes yours; scanpy, reading a saved copy, takes the key
named `dendrogram_cell_type` unless told `dendrogram='dendrogram_cell_type_2'`.

Every gene and group is named, never one name on another: a panel or window too
small for them (many groups, a phone) draws the plot as large as its names need
and scrolls. The color bar and the size key stand beside the plot, or under it
where it is narrow.

---

## Results and export

- **Sidebar**: the plot, one line under Run (`5 genes · 2 fields · 3 groups`) whose
  **(i)** names the genes left out and the dendrogram the groups are ordered
  by (or why not), and
  **Score as signature**, which opens Gene signature with one signature per
  gene set, by the same field and on the same cells.
- **Expanded view** (**Expand**): the plot at full size, with a summary of the run, and
  the Values and Layout options beside it (changed there, they change the form
  too, and redraw without running).
- **CSV** (in the expanded view): one row per group and gene:
  `group, gene, gene_group, mean, fraction_expressing, n_cells, n_measured`,
  and split by a second field the column `split` after `group`
  (unscaled means, the column named with their values when they are not as
  stored, `mean · log1p(norm.)`; `n_measured` the group’s cells with a value of
  the gene, which the mean and the fraction are over). With numeric fields, one
  row more per group and field: the column `field` names it, the fraction is
  `fraction_above`, and without genes `gene` and `gene_group` are left out.
  With proteins, three columns say what each row is: `modality` (`rna`, `prot`),
  `values` (`log1p(norm.)`, `CLR`) and `cutoff`; the means are then the column
  `mean`, and the share `fraction_above`.

```{figure} ../../../_static/screenshots/analysis/dotplot-expanded.png
:alt: The expanded Dot plot of the eight pancreatic markers across the eight clusters: one row per cluster, dot color the mean expression and dot size the fraction of cells expressing it, with its color bar and size legend, Export, and a summary table below.
:width: 1440px

The expanded dot plot: one row per cluster and one column per gene under its
set's bracket, color the mean expression and size the share of cells
expressing it. Each marker lights up its own cell type (Ins1 in Beta, Gcg in
Alpha, Sst in Delta, Ghrl in Epsilon, Neurog3 in the endocrine progenitors).
```

Only the listed genes are read; changing a display option never reads again.
Sessions save the options and the shown result.

---

## Options and defaults

<!-- options:dotplot -->
| Label | Default |
|---|---|
| Group by | The coloring field when it is not named like a sample, else the best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Split by | None |
| Genes | One empty set |
| Numeric fields | None |
| Groups to show | All |
| Cells | Automatic: the visible cells while the view hides any, else every open cell |
| Expression matrix | The mapped matrix |
| Color | Automatic |
| Expressed above | 0 |
| Protein above | Automatic |
| Mean of expressing cells only | Off |
| Plot | Dot plot |
| Genes down, groups across | Off |
| Group order | As in the legend |
| Color map | Reds |
| Protein color map | Blues |
| Largest dot | Automatic |
<!-- /options:dotplot -->
