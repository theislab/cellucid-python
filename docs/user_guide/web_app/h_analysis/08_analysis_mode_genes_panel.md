# Analysis mode: Marker genes

**Audience:** everyone (especially computational users; wet lab-friendly for interpretation)  
**Time:** 25–60 minutes  
**What you’ll learn:**
- How Marker genes finds the markers of every category of a field at once
- How the reference, the groups and the cells are chosen
- What happens to groups that are too small
- How to read score, log2FC, adjusted p, % expressing and AUROC
- How filters and ranking re-apply without testing again

**Prerequisites:**
- A dataset loaded
- Gene expression available
- At least one **categorical** field with two or more categories (e.g., `cell_type` or `cluster`)

---

## What Marker genes is for

Marker genes is the “many groups” marker discovery tool. Use it when you want:
- the marker genes of *each* cell type or cluster of a field,
- a list or heatmap of those markers across groups,
- marker gene sets to score ({doc}`07_analysis_mode_gene_signature`) or to plot
  ({doc}`13_analysis_mode_dot_plot`).

How it differs from DE:
- {doc}`06_analysis_mode_differential_expression_de` compares **two groups** (A vs B).
- Marker genes compares **every group** of a field against the rest, or against
  one reference group, in one run.

The tests are scanpy’s `rank_genes_groups`, with the same column names in the
CSV; see [Test](#test).

---

## The form

| Where | Options |
| --- | --- |
| Essentials | **Group by**, **Compare against** (Rest / Group), **Reference group** |
| More options → Groups and cells | **Groups to test**, **Cells**, **Rest includes**, **Min cells per group**, **Small groups** |
| More options → Test | **Method**, **Wilcoxon p-values**, **Multiple testing**, **Expression matrix**, **Fold change from** |
| More options → Filters | **Direction**, **Max adjusted p**, **Min \|log2FC\|**, **Min % expressing in group**, **Max % in reference**, the gene filters |
| More options → Ranking | **Rank by**, **Top genes per group** |

Nothing runs until you press **Run**. When nothing can be tested, Run is disabled
and the line above it says why (see
[When Run is disabled](#when-run-is-disabled)). Every option of **Direction**,
the filters above the gene filters, and **Ranking** re-applies to the shown
result at once; any other change marks it **Out of date**.

### Defaults

<!-- options:genesPanel -->
| Label | Default |
|---|---|
| Group by | The coloring field when it is not named like a sample, else the best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Compare against | Rest |
| Reference group | The largest group |
| Groups to test | All |
| Cells | Automatic: the visible cells while the view hides any, else every open cell |
| Rest includes | All other cells |
| Min cells per group | 10 |
| Small groups | Skip and list |
| Method | Wilcoxon rank-sum |
| Wilcoxon p-values | Normal (scanpy) |
| Multiple testing | BH |
| Expression matrix | The mapped matrix |
| Fold change from | Automatic |
| Direction | Up |
| Max adjusted p | 0.05 |
| Min \|log2FC\| | 0 |
| Min % expressing in group | 0 |
| Max % in reference | 100 |
| Exclude genes | None |
| Exclude pattern | None |
| Only genes in | All genes |
| Gene list | None chosen yet |
| Rank by | Score (z or t) |
| Top genes per group | 10 |
<!-- /options:genesPanel -->

---

## Group by and compare against

**Group by** is a categorical field; each of its categories with cells is a group.
The plots, the tables and the files list the groups as the field's legend does
({ref}`the-order-of-categories`). Cells whose category is missing belong to no group, and the rest
of a group leaves them out too: a cell nobody has named is no evidence that it is
of another group. scanpy counts them in its rest, so where a field has such cells
its numbers differ; give them a category of their own (`Unknown`) to have them in
here. An
out-of-range category code stops the run with a data-contract error.

**Compare against**:
- **Rest** (default): each group against every cell of the other groups
  (scanpy’s `reference='rest'`, on a field without missing categories).
- **Group**: each group against one **Reference group** (scanpy’s
  `reference='<group>'`), by default the largest. Only the reference and the
  groups to test take part.

---

## Groups and cells

- **Groups to test** — a searchable checklist of the field’s groups with their
  cell counts (All / None / Invert). By default every group is tested.
- **Cells** — **Automatic** (the visible cells while the view hides any, else
  every cell: {ref}`which cells a run takes <which-cells-a-run-takes>`), **All
  cells**, **Visible cells** (what the current filters show) or a page ({ref}`its
  visible cells <a-page-while-cells-are-hidden>`). The groups and their counts are
  taken inside these cells only.
- **Rest includes** — shown when comparing against the rest with a subset of
  groups: **All other cells** (default) or **Selected groups only** (the rest is
  the other chosen groups).

---

## Small groups

A group with fewer cells than **Min cells per group** (10 by default, at least 2)
is never an error. **Small groups** decides what happens to it:

| Choice | The small group |
| --- | --- |
| **Skip and list** (default) | is not tested and stays in the rest; the result's line says **N of M groups tested** in amber, its **(i)**'s **Not tested** row names each group, its cells, the minimum and what tests it, and the notification names them |
| **Pool into one group** | is tested together with the other small groups as `Other small groups (k)` (the **(i)**'s **Pooled** row); a pool still under the minimum is not tested |
| **Test anyway, flagged** | is tested when it has at least 2 cells, and named in the **(i)**'s **Few cells** row |

When genes are read for a sample of the open cells
({ref}`genes-on-a-sample-of-the-cells`), a group's cells are its cells among
that sample, so a common cell type can fall under the minimum there. The
**Not tested** row then says so, with each group's cells among the sample of
its cells (`ionocyte (3 of 1,523)`), and the **(i)** has **Read genes for more
cells**. Reading genes for more cells (**Session ›
Subsampling › Genes read for**, {ref}`genes-read-for`), then **Run**, tests
them on more cells. A group with no cell at all among the sample is in no test
and not in the rest: the line above Run counts it (`10 of 47 groups can be
tested`), and the result's **(i)** names it (**Not read**).

A group is then compared against its reference for one gene when **both sides
hold at least `max(2, Min cells per group)` cells with a measured value** — 2
under **Test anyway**. When either side falls short, the gene is **not tested**
for that group: it has no p-value, is left out of that group’s correction, and
never passes a filter. Each group is its own family, so two groups of one run can
have different numbers of genes tested; the expanded view states each group’s
count.

### When Run is disabled

The line's **(i)** and Run's tooltip say the whole of it.

| Line above Run | Meaning |
| --- | --- |
| `No field to group by` | Marker genes needs a categorical field. |
| `Reading the groups…` | The field is still being read. |
| `Too few groups to compare` | Fewer than 2 groups have cells among the chosen ones: choose another field, or more cells. |
| `Choose the reference group` / `The reference group is too small` | Pick a larger reference. |
| `Choose groups to test` | Groups to test is empty. |
| `Every group to test is too small` | Lower Min cells per group, or choose Test anyway. |

---

## Test

The same options as Differential expression; formulas and conventions are in
{doc}`06_analysis_mode_differential_expression_de` (Statistics).

- **Method**: Wilcoxon rank-sum (default), t-test (Welch), or t-test with
  overestimated variance.
- **Wilcoxon p-values**: the normal approximation (scanpy’s default; the
  default), normal, tie-corrected (scanpy’s `tie_correct=True`), or exact (R’s
  `wilcox.test(exact = TRUE)`). It sets the score too, and so the ranking.
  Choose **Exact** for small clusters and for genes that few cells express: a
  gene in 5 cells of a 40-cell cluster and in none of 9,972 others has
  p = 0.17 by the default and 1.6e-12 exactly
  ([which to choose](06_analysis_mode_differential_expression_de.md#wilcoxon-p-values)).
- **Multiple testing**: BH (Benjamini-Hochberg, the default) or Bonferroni, over the genes
  tested in each group.
- **Expression matrix**: the matrix the genes are read from (see
  [Expression matrix](#expression-matrix)).
- **Fold change from**: Automatic (undo `log1p` when the values are `log1p`:
  counts as a test reads them, or a matrix the data mapping reads as `log1p`),
  Undo log1p (scanpy), or As stored, whose change is named **log2 ratio** (see
  [Values tested](#values-tested)).
- The values tested are not an option of the analysis: counts are tested
  normalized and `log1p` (see [Values tested](#values-tested)).

For each group and gene the result holds:

| Value | Meaning |
| --- | --- |
| **Score** | Wilcoxon: under the normal approximation, the z of the group’s rank sum, scanpy’s `scores`; under Normal, tie-corrected, the same with the tie factor; under Exact, the z of the exact p-value, which scanpy does not have. t-test: Welch’s t |
| **log2FC** (**log2 ratio** of values as stored) | Group against its reference, as **Fold change from** says |
| **Adj. p** | Adjusted p-value |
| **% in** / **% ref** | Share of the group’s / the reference’s cells whose value is not zero |
| **AUROC** | Wilcoxon: the chance a random group cell ranks above a random reference cell |

Each gene is read once and moved to an analysis worker without a copy; the worker
tests every group in one pass over the gene’s non-zero values, and also keeps
every gene’s mean in every group, so the heatmap needs no second read. A run sizes
itself; see {doc}`06_analysis_mode_differential_expression_de`
(How Cellucid sizes a run).

### Expression matrix

**Expression matrix** chooses, for this analysis alone, which matrix of the file
the genes are read from. Nothing shown changes: the embedding, the gene search and
every other analysis keep the matrix the data mapping shows.

| Choice | Reads |
| --- | --- |
| **Mapped (…)** (default) | the matrix the data mapping shows, named in brackets; follows the mapping when it changes |
| **X**, **layers['…']**, **raw.X · N genes** | that matrix, when it is not the mapped one |

A matrix that holds counts (Data mapping lists it with `· counts`) is named
`· counts` in the result's settings, and the result says beside it the values
it tested ([Values tested](#values-tested)). The matrix can be named as the
dataset names it too (`X`, `raw`, `layer:counts`): an agent's
`analysis_markers_set {matrix: "X"}` on a dataset mapped to `X` is the
mapped choice.

Each matrix names its genes on its own axis: `X` and every layer share `var`;
`raw` has `raw.var`, which often holds genes `X` lacks (`X` is frequently the
highly variable subset). The names come from the mapping's gene-name column where
that axis has the column, else from its index. The genes tested are that matrix's
genes, after the gene filters; **Only genes in → Highly variable** keeps the genes
the mapped matrix marks. **Fold change from → Automatic** goes by how the data
mapping reads the chosen matrix. The same option is in Differential expression,
Samples (both read the file's counts by themselves:
[Automatic](06_analysis_mode_differential_expression_de.md#de-expression-matrix)) and
Dot plot, where a gene the chosen matrix lacks is named as not found.

The list holds only **Mapped** when the file has no other usable matrix, or when
the open dataset cannot change its expression matrix; its (i) says so. Every way of
opening a dataset — a file opened here, a link, `cellucid serve`, a notebook — reads
the file in the browser as AnnData, so each offers the file's other matrices.

The expanded view's statistics name the matrix read (**Expression matrix**), and
clicking a gene that only that matrix has says so instead of coloring by it.
Results and sessions record the choice.

### Values tested

A matrix of counts is tested normalized and `log1p` — `x' = ln(1 + x · target / t)`,
scanpy's `normalize_total` then `log1p`, `t` the cell's total count — whatever
**Data mapping › Expression values** shows (see
{doc}`../b_data_loading/13_data_mapping`, Expression values): the values
scanpy's `rank_genes_groups`, Seurat's `FindMarkers` and the single-cell best
practices test, so a score never ranks a gene by the cells' sequencing depth
and a fold change is never a ratio of raw counts' means. The target is
Expression values' own: 10,000 (`target_sum=1e4`, Seurat's `scale.factor`)
unless the median of the cells' totals was chosen there, frozen as a number
when chosen (`target_sum=None` as scanpy takes it, on the cells it was taken
over), the target a Compute method that normalizes counts takes too. The
analysis has no option for it, and raw counts are not tested: the views may
show counts as stored while the test reads them normalized. A matrix that does
not hold counts, or holds `log1p` values already, is tested as stored. A matrix
other than the mapped one ([Expression matrix](#expression-matrix)) follows the
same rule. Its cells' totals are its own genes summed, once, and kept for the
open dataset: an obs column of totals (the file's `totalCounts`, or one named
like a total) is taken for the mapped matrix only, since it need not be over
another. Counts of surface proteins or hashtags are tested as their centered log
ratio within each cell instead (CLR, {ref}`values-of-proteins`): a cell's total
of a chosen panel is no measure of its depth. Proteins normalized by DSB
({ref}`compute-dsb`) are tested as they are, where the matrix chosen is theirs.

**Saved into an AnnData**, a result is scanpy's `uns['rank_genes_groups']`,
whose `params` cannot say the values tested. The save says them beside it: in the
result's row ("Tested on X normalized to 10,000, then log1p.") and in the record
`cellucid.analyses_applied(adata)` reads (`cellucid-r`:
`cellucid_analyses_applied()`), with the total and where the cells' own totals
came from. `sc.pp.normalize_total` to that total, then `sc.pp.log1p`, makes them
from the stored counts
({ref}`Marker genes results in a file <marker-genes-in-a-file>`).

A run fixes its values when it starts: the cells' totals are read first when it
normalizes (for the mapped matrix an obs column, else every gene summed once, kept for the open
dataset and shared with the coloring and every other analysis), genes a view
already shows are taken as shown, and genes read from the file are put in the
run's values where they arrive (zeros stay zeros, so a sparse gene stays
sparse). A result goes **Out of date** when what its test reads would change (its
groups, or the target chosen in Expression values: `The expression values changed since this
result`; {ref}`what-puts-a-result-out-of-date`); switching the views' Normalize or log1p leaves it current.

With log1p values, **Fold change from → Automatic** undoes the `log1p` (natural
log) as scanpy's `logfoldchanges` does. Values that are not counts are taken for logged ones where neither they nor
the file say it, as scanpy takes them, and the form and the result say that it is assumed. Where they show that they
are not logged, or some are below 0, the change is the log2 ratio of the means as stored and is named so
({doc}`06_analysis_mode_differential_expression_de`, *Fold change from*). The line under the form says the values in a few words
(`Values: Normalized · log1p`; its **(i)** says them in full, the target
included, and, when the views show other values, that a test of counts reads
them so), and the heatmap's color bar names them
(`z-score · log1p(norm.)`), with a tick at each of its ends and at 0 (high
red, low blue; an end drawn over a set range says `≥` or `≤` when values lie
past it); the expanded view's statistics (**Values**)
and an agent's `analysis.result` (`about.values`) say the formula and where the
cells' totals came from, or `raw counts as stored`. Differential expression
(cells as observations), Dot plot and Gene signature (its scores, UCell's
excepted, which ranks within each cell) read counts the same way;
pseudobulk differential expression always sums raw counts; Composition counts
cells and reads no expression. Measured against scanpy 1.11.5 on a fixed matrix:
each transform's values, and rank_genes_groups' Wilcoxon and t-test scores,
p-values and (log1p) fold changes on them, agree to 10⁻⁶
(`tests/expression-transform.test.mjs`).

---

## Filters

Filters decide which tested genes each group shows. They apply to the full
result, so changing one never tests again.

| Option | A gene passes when |
| --- | --- |
| **Direction** | Up: score above 0 (higher in the group, default) · Down: below 0 · Both |
| **Max adjusted p** | Adjusted p ≤ the value (0.05) |
| **Min \|log2FC\|** | \|log2FC\| ≥ the value (0) |
| **Min % expressing in group** | % in ≥ the value (0) |
| **Max % in reference** | % ref ≤ the value (100) |

When no group has a gene left, the list says how many genes were tested and offers
**Relax filters**, which sets Direction to Both and the four thresholds to their
loosest.

**scanpy's `tl.filter_rank_genes_groups`** is these filters, against the rest:
**Min % expressing in group** 25 is its `min_in_group_fraction=0.25`, **Max % in
reference** 50 its `max_out_group_fraction=0.5`, **Min \|log2FC\|** 1 its
`min_fold_change=1`, with Direction Up (Both is its `compare_abs=True`) and Max
adjusted p 1, since scanpy's filter reads no p-value. Two differences: a value on
a threshold passes here (`≥`, `≤`) where scanpy needs it strictly beyond (`>`,
`<`), and Up asks for a score above 0 beside the fold change, where scanpy reads
the fold change alone. Against a group, scanpy measures the fraction outside the
group over every other cell, not the reference group. No filtered record is saved:
scanpy keeps the genes it drops as missing names, which anndata cannot write to a
file.

### Excluded and selected genes

These decide which genes are **tested**, so changing them marks the result stale:

- **Exclude genes** — Mitochondrial (`MT-`), Ribosomal (`RPS`, `RPL`) and
  Hemoglobin (`HBA1`, `HBB`, …) genes, each with how many genes of the dataset it
  matches.
- **Exclude pattern** — a regular expression on gene names; an invalid one is
  marked in place.
- **Only genes in** — All genes, **Highly variable** (when the data mapping names
  a highly variable column), or **A gene list** (typed or pasted; names matched as
  in Gene signature, among the genes of the modality tested:
  {ref}`features-in-analyses`).

---

## Ranking

- **Rank by**: Score (scanpy’s order, default), Adjusted p (smallest first),
  log2 fold change, AUROC, or % in group − % in reference. With Direction Down
  the most negative come first; with Both the largest magnitude.
- **Top genes per group**: how many markers each group shows (10).

Ties are broken by gene order in the dataset.

---

## Outputs (what you see)

Under Run one line says what was compared (`12 groups vs the rest`, or
`2 groups vs a reference`), or, when a group was not tested, `23 of 24 groups
tested` in amber. The line is amber too where no donor has cells in two of the
groups, as when they are conditions: their markers are then their donors' as well
([cells of several donors](06_analysis_mode_differential_expression_de.md#cells-of-several-donors)).
Its **(i)** names the rest: each group **Not tested**, with
its cells, the minimum it is under, that its cells stay in the rest and what
tests it (**Pool into one group**, **Test anyway, flagged**, a lower **Min
cells per group**, or on a gene sample **Read genes for more cells**); the
groups **Pooled** and those tested on **Few cells**; and **From memory** with
**Recompute** when the answer came from memory. The line holds counts only, so it stays on one line in the
narrowest sidebar; the expanded view's statistics name the rest: the reference group
(**Compared against**), the test, the correction, the matrix, the values and the genes
tested.

**Show** switches the view without testing again:
- **List** — each tested group and its markers, in rank order;
- **Heatmap** (default) — the tested groups, a row each, against the shown
  markers, a column each, from the group means the run kept; z-scores are drawn as scanpy's
  `bwr` draws them, high red, low blue and a z-score of 0 white;
- **Clustered** — the heatmap with genes and groups ordered by hierarchical
  clustering; the groups take their field's dendrogram when it has one
  ([below](#groups-ordered-by-a-dendrogram)).

**Point at a square** of the heatmap to read the gene's numbers in that group:
the value drawn, log2FC, the adjusted and the plain p-value, and the share of
cells expressing the gene, in the group and in what it was compared against. A
gene not tested in the group says "not tested".

**Click a gene** — in the list or in the expanded view's table — to color the
cells by it: the same as choosing it under **Coloring & filtering → Gene
expression**, whose search box then names it, so the sidebar and the embedding
always agree. A gene the shown expression matrix lacks (a run on another
[Expression matrix](#expression-matrix)) colors nothing; a notification says so.

The result also hands its markers on: **Score as signature** opens Gene signature
with one set per group, and **Dot plot** opens a dot plot of them, both by the
same field and on the cells the result is of. If those are a highlight page you
have deleted since, nothing opens: undo the deletion first.

### Expanded view

**Expand** opens the four-region view:

- **Options:** the filters, ranking and Top genes at the top, then the heatmap’s
  look: Transform (Automatic, z-score, log(1 + x), Mean), Cluster genes, Cluster
  groups, Distance (correlation, Euclidean, cosine), Linkage (average, complete,
  single), the dendrograms and the colors. Clustering choices re-cluster at once.
  **Automatic** draws each gene's z-score over the groups in blue to red, and its
  mean in each group, faint to strong, where only one or two groups are drawn: of
  two values the z-scores are always 1 and −1, a gene ten times higher in one
  group and a gene hardly different alike. The color bar says which it is.
- **Summary statistics:** Group by, groups tested, method, p-values, multiple
  testing, expression matrix, fold change, genes tested, duration.
- **Statistical analysis:** one group at a time (choose it above the table), with
  `n of m tested genes pass the filters`, the markers sortable by any column,
  **Copy genes**, **All genes CSV** and **GMT**.

Clustering is scipy's hierarchical clustering (its linkage and leaf order, ties
as scipy breaks them; a correlation as pandas computes it), in double
precision, in the analysis workers: about 0.15 s for 3,000 genes × 69 groups,
rows and columns, on an M1 Pro. Clustering n genes holds one 8-byte distance per pair (about 4 MB for
1,000 genes, 256 MB for 8,192), which must fit the analysis memory budget (a
thirty-second of the device memory); a larger request is refused with the size it
needs. Show fewer genes, or turn that axis’s clustering off.

### Groups ordered by a dendrogram

Clustered, the groups take the order and the tree of their field's dendrogram
when it has one, as the [dot plot](13_analysis_mode_dot_plot.md#ordered-by-a-dendrogram)
does: the dendrogram you computed of the field last
({ref}`Compute › Clustering › Dendrogram <compute-reference-dendrogram>`), else
the file's own `uns['dendrogram_<field>']` (what `sc.tl.dendrogram` writes).
Its tree is drawn along the groups, cut to the groups tested (each join of two
tested branches at its height); Distance and Linkage then cluster the genes
alone. A field you renamed, or whose categories you renamed, keeps its
dendrogram. After categories are merged, added, removed or reordered, or when
the small groups are pooled into one column, the groups are clustered by the
genes shown as without one, and the result line turns amber, its **(i)** saying
why.

A run's result holds 40 bytes per tested group and gene (each group's
p-values, scores, fold changes, fractions and AUROC): 120 MB for 100 groups
of 30,000 genes. Groups that are not tested (the reference, small groups
skipped) hold nothing of their own. When the groups and genes of a run would
hold more than the analysis memory budget, the Run row says so before you
run, with the size, so you can test fewer groups or genes; it does not
refuse.

### Cache

A finished run is kept in memory (up to a quarter of the analysis memory budget,
least recently used first out). The same run — same field and grouping, cells,
groups, reference, test and expression matrix — is answered from it at once, with no first pass, and marked **Cached**; press
**Recompute** to run it again. Changing the field’s categories, the data mapping
or the dataset makes it a different run. A canceled run is never cached.

---

## Export

From the expanded view:

- **CSV** — the shown markers, one line per group and marker, with scanpy’s
  column names.
- **All genes CSV** — every gene of every group.
- **GMT** — each group’s shown markers as a gene set.

`viewer.analysis_result(analysis="markers", genes=["LYZ"]).result()` in Python,
`cellucid_analysis_result(viewer, "markers", genes = "LYZ")` in R, and an agent asked about a gene
by name read its numbers in every group tested, whatever the filters show.

Columns and formats are in {doc}`09_exporting_analysis_results`.

---

## Edge cases and pitfalls

- **No markers found** — read the line above the table: when no gene could be
  tested for a group, the filters are not the cause; otherwise press **Relax
  filters**.
- **Markers of a mixture** — a group that mixes cell types finds the markers of
  its majority.
- **Scale** — compare with scanpy only under the same matrix and **Fold change
  from**; see {doc}`../b_data_loading/13_data_mapping`.

---

## Troubleshooting (Marker genes)

### Symptom: Run is disabled

Read the line above it; [When Run is disabled](#when-run-is-disabled) lists every
reason.

### Symptom: a group is missing from the result

It was smaller than **Min cells per group** and not tested (the result line's
**(i)**, its **Not tested** row, names it). Choose **Pool into one group** or **Test anyway, flagged**, or lower the
minimum.

### Symptom: “Analysis is slow”

Almost all of a run is reading the expression matrix: test fewer genes (**Only
genes in**), or fewer cells (**Cells**). A large matrix stored column-major (CSC)
is read without a gene index pass first.

---

## Interface reference

```{figure} ../../../_static/screenshots/analysis/marker-genes-ranked.png
:alt: The Marker genes panel grouped by cell_type, with its Run button, and beneath it the result line, the List, Heatmap and Clustered choice on Heatmap, and a heatmap of eight cell-type rows against their top marker genes with a z-score color bar.
:width: 488px

The marker heatmap in the sidebar. Every group is named, but only a handful of
the gene names fit across the bottom, so expand when you need to read which gene
a column is.
```

```{figure} ../../../_static/screenshots/analysis/marker-genes-clustered.png
:alt: A heatmap with cell-type groups down one axis and gene names across the other, dendrograms attached to both axes, and a color bar for the Z-scored expression.
:width: 1192px

**Clustered**, in the expanded view. Genes and groups are each reordered by
hierarchical clustering, and the two dendrograms are drawn along the axes.
```

---

## Next steps

- {doc}`21_analysis_mode_enrichment` (the pathways and processes each group's markers have in common)
- {doc}`06_analysis_mode_differential_expression_de` (two-group DE with volcano plot)
- {doc}`07_analysis_mode_gene_signature` (score the markers as gene sets)
- {doc}`09_exporting_analysis_results` (what each mode exports)
