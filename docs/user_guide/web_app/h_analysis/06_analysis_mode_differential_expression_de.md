# Analysis mode: Differential Expression (DE) (Group A vs Group B)

**Audience:** computational users + wet lab scientists doing marker discovery  
**Time:** 25–60 minutes  
**What you’ll learn:**
- How DE in Cellucid is defined (it compares **two groups of cells**: pages, or categories of a field)
- The exact statistics used (Wilcoxon rank-sum or Welch’s t-test, in scanpy’s and SciPy’s conventions)
- How log2 fold change is computed (as stored, or with `log1p` undone)
- How to read the volcano plot and the gene table without common mistakes
- How Cellucid sizes a run by itself

**Prerequisites:**
- A dataset loaded
- **Gene expression available** (var / genes)
- Two highlight pages, or a categorical field to take the groups from

---

## What DE is for (in Cellucid)

Differential Expression (DE) answers:

> “Which genes differ between Group A and Group B?”

Common uses:
- validate that a selected group has the expected marker genes,
- compare a condition against another inside one cell type (disease against healthy),
- generate a first-pass marker list for follow-up analysis.

DE in Cellucid is **exploratory**:
- it does not fit covariate models (batch, donor, condition),
- it does not replace a full DE pipeline when you need complex designs,
- by default it treats cells as independent observations (see {doc}`01_analysis_mental_model`);
  **Replicates** turns it into a pseudobulk test across samples
  ([Replicates (pseudobulk)](#replicates-pseudobulk)).

---

## The form

Open **Analysis → Differential expression**. The essentials are always shown;
everything else is under **More options**, in collapsed groups whose headers
count what you changed from the defaults (see {doc}`02_analysis_ui_overview`).

| Where | Options |
| --- | --- |
| Essentials | **Compare** (Pages / Categories), **Group A**, **Group B**, **Swap A and B** |
| More options → Cells | **Within**, **Min cells per group** |
| More options → Test | **Replicates**, **Min cells per sample**, **Pair samples across groups**, **Method**, **Wilcoxon p-values**, **Multiple testing**, **Expression matrix**, **Fold change from** |
| More options → Filters | **Max adjusted p**, **Min \|log2FC\|**, **Min % expressing in either group**, the gene filters |
| More options → Labels | **Labeled genes** |

Nothing runs until you press **Run**. When the groups cannot be compared, Run is
disabled and the line above it says why (see
[When Run is disabled](#when-run-is-disabled)). Changing a filter or the labels
after a run redraws the volcano at once; changing anything else marks the result
**Out of date** until you run again.

### Defaults

<!-- options:differential -->
| Label | Default |
|---|---|
| Compare | Pages |
| Group A | The first page |
| Group B | The second page |
| Field | The coloring field when it is not named like a sample, else the best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Group A | None |
| Group B | None |
| Within | All cells |
| Within field | The first categorical field |
| Within categories | All |
| Min cells per group | 10 |
| Replicates | None (cells) |
| Min cells per sample | 10 |
| Pair samples across groups | Off |
| Method | Wilcoxon rank-sum |
| Wilcoxon p-values | Exact or continuity-corrected (R) |
| Multiple testing | Benjamini–Hochberg |
| Expression matrix | The mapped matrix |
| Fold change from | Automatic |
| Max adjusted p | 0.05 |
| Min \|log2FC\| | 1 |
| Min % expressing in either group | 0 |
| Exclude genes | None |
| Exclude pattern | None |
| Only genes in | All genes |
| Gene list | None |
| Labeled genes | 15 |
<!-- /options:differential -->

---

## Groups: pages or categories

**Compare → Pages.** Group A and Group B are highlight pages, or a derived
**Rest of \<page\>** (every cell not in that page), which gives one-vs-rest DE
without building a background page. Pages with no cells are not offered.

**Compare → Categories.** Choose a **Field**, then the categories that make up
Group A and those that make up Group B, each in a searchable checklist with its
cell count. Several categories in one group are pooled: Group A can be
`Disease` and Group B `Healthy`, or Group A three clusters and Group B two
others. A category cannot be in both groups.

**Swap A and B** exchanges the two groups. The sign of every fold change flips
with it.

### Within: compare inside some cells

**Within** (More options → Cells) keeps both groups inside a set of cells:

- **All cells** (default), **Visible cells** (what the current filters show), or
  any page;
- **Categories of a field**: choose a **Within field** and **Within
  categories**, for example `cell_type` = `T cell`, to compare disease against
  healthy inside T cells only.

Groups are always made of page membership or category labels; filters matter
only when **Within** is set to **Visible cells**. See
{doc}`01_analysis_mental_model` for visibility versus membership.

### Minimum group size: flagged, not refused

**Min cells per group** (10 by default, at least 2) does not stop a run. A group
smaller than it is tested all the same: the result's line is amber, and its
**(i)** names the group in a **Low n** row (the notification says the same). Only two things refuse a
run: overlapping groups, and a group with fewer than 2 cells.

Each gene is then tested when **both groups hold at least 2 cells with a
measured value** for it; a gene below that on either side is reported as not
tested (see
[Which genes the correction is applied to](#which-genes-the-correction-is-applied-to)).

### When Run is disabled

| Line above Run | Meaning |
| --- | --- |
| `Choose two pages` | A page group is empty in the form. |
| `Group A and Group B are the same page` | Choose another page for one side. |
| `Choose categories for Group A and Group B` | One side has no category. |
| `A category is in both groups: …` | Take it out of one side. |
| `The groups share N cells` | The pages overlap; a cell can be on one side only. |
| `Each group needs at least 2 cells` | No test says anything about one cell. |
| `Reading the categories…` | The field is still being read. |
| `Each group needs at least 2 samples of … with N cells or more` | With **Replicates**, too few samples on a side. |
| `A paired test needs at least 2 samples of … in both groups; N have` | **Pair samples across groups** is on and fewer than 2 samples have cells in both groups ([Paired samples](#paired-samples)). |

---

## Statistics (exact implementation)

The test options (More options → Test) follow scanpy’s `rank_genes_groups`, so a
Cellucid result can be compared with one computed in Python column for column.

### Method

- **Wilcoxon rank-sum** (default). The score is the z of the rank sum,
  `(R − n(N+1)/2) / sqrt(n·m·(N+1)/12 · f)` — scanpy’s `scores` — where `n` and
  `m` are the group sizes, `N = n + m` and `f = 1 − Σ(t³ − t)/(N³ − N)` the tie
  factor. **AUROC** is `U / (n·m)`: the chance that a random cell of Group A
  ranks above a random cell of Group B.
- **t-test (Welch)**. The score is Welch’s t; means and variances are the exact
  sample moments of each group.
- **t-test, overestimated variance**. Welch’s t with Group B’s variance divided
  by Group A’s size instead of its own (scanpy’s `t-test_overestim_var`).

### Replicates (pseudobulk)

**Replicates → None (cells)** (default) treats every cell as an observation, as
scanpy’s `rank_genes_groups` does. Cells of one donor or sample are not
independent, so with many cells a cell-level test calls even small differences
significant. Choose a **sample field** instead and the run is a **pseudobulk**
fit — the limma-trend pipeline of the limma user’s guide, as pseudobulk
benchmarks recommend (Law et al. 2014, *Genome Biol* 15:R29; Crowell et al.
2020, *Nat Commun* 11:6077; Squair et al. 2021, *Nat Commun* 12:5692):

- each sample’s cells of Group A form one observation, and its cells of Group B
  another (a sample with cells on both sides gives one to each); cells with no
  sample are left out;
- a sample with fewer of a group’s cells than **Min cells per sample** (10 by
  default) is left out of that side: every observation weighs the same in the
  fit, and a handful of cells is mostly noise. The result says how many were (a
  `small samples left out` row in its line's **(i)**, and **Samples left out**
  in the expanded view);
- **every gene of the matrix** is summed per sample, in one pass over each gene’s
  non-zero entries, from the **raw stored values** — whatever the expression
  transform of the Data mapping: normalizing cells before summing them would be
  wrong. The normalization and the variance moderation below take every gene,
  so a run asked for a few genes still reads them all, and reports the ones
  asked for;
- **a matrix of counts** (the Data mapping’s counts flag): each sample’s summed
  counts are normalized as edgeR normalizes bulk samples. Library sizes are the
  sum of the sample’s cells’ stored totals of the mapped matrix (the obs column
  `uns['cellucid']['totalCounts']` names, `obs['total_counts']` as `prepare()`
  writes it, else a column named like a total: `n_counts`, `nCount_RNA`), read
  as one column and never by a pass over the genes; for another matrix (the
  **Expression matrix** set to `layers['counts']` or `raw` while `X` is mapped),
  and with no such column, the sample’s summed counts over every gene of the
  matrix tested (edgeR’s default, `colSums`): a file's totals need not be
  over another matrix. A column Compute made (QC metrics' `total_counts`) is
  never taken. **TMM** factors as
  `edgeR::calcNormFactors(y, method = "TMM")` (`normLibSizes`): genes no sample
  counts left out, the reference sample the one whose upper quartile over its
  library size is closest to their mean, 30% of log-ratios and 5% of
  abundances trimmed, precision weights, factors scaled to a geometric mean of
  1. Then **log-CPM** as `edgeR::cpm(y, log = TRUE, prior.count = 2)` on library
  × factor, `log2((S + p) / (L + 2p) · 10⁶)` with `p = 2 · L / mean(L)`: the
  prior grows with each library, so a gene no sample counts has the same value
  in every sample. **Any other matrix**: each sample’s mean of the values as
  stored;
- a cell with no value of the gene (`NaN`: a modality that did not measure it)
  is left out of the sample’s sum, and **Min cells per sample** counts the cells
  with a value: a sample short of them is **missing** (NA) for that gene only —
  never silently: each gene’s samples fit are `n_a` and `n_b` in the CSV, and a
  `genes with fewer samples` row in the result line's **(i)** (and **Genes with
  samples left out** in the expanded view) counts the genes. TMM takes the samples’ complete sums;
- a gene no cell of the compared samples expresses (no value above 0) has
  nothing to fit: it is left out of the fit and of the prior below — the minimal
  expression filter of an edgeR/limma pipeline — and reported untested;
- each gene is fit with **limma**: `lmFit` of `~ group` (paired: `~ donor +
  group`, below) on its observed samples, then **empirical-Bayes moderation**,
  `eBayes(fit, trend = TRUE)`: the prior degrees of freedom `d0` and the prior
  variance `s0²` (a natural-spline trend of each gene’s mean log-CPM) are
  estimated from every expressed gene, each gene’s variance is shrunk to
  `(d·s² + d0·s0²) / (d + d0)`, and the score is the moderated t of the group
  coefficient on `d + d0` degrees of freedom (p two-sided). limma’s own edge
  cases hold: a gene with no residual degrees of freedom (one sample a side)
  takes the prior variance alone; variances that spread no more than chance give
  an infinite `d0` (every gene’s variance the prior’s); fewer than three genes
  are not moderated. When some genes have fewer observed samples than others,
  limma ≥ 3.61 would estimate the prior with `fitFDistUnequalDF1` and a loess
  trend; Cellucid keeps limma’s `fitFDist` for every fit (which takes unequal
  degrees of freedom as they are) — identical to limma whenever every sample is
  measured for every gene;
- `log2FC` is the group coefficient: of log2-CPM for counts (A − B; paired,
  within donors), else **Fold change from** on the mean of the per-sample means;
  `% A` / `% B` are the share of the group’s cells with a value that are above 0.

Each group needs at least 2 samples with **Min cells per sample** of its cells or
more, else Run says so. **Method** and **Wilcoxon p-values** do not apply and are
hidden. The expanded view's **Method** reads `Pseudobulk limma`, and it states
the field, the samples on each side, how many samples have cells in both groups,
the values (the raw counts summed, where the library sizes came from, the range
of the TMM factors) and the model (design, `d0`, the range of `s0²`); an agent
reads the same as `about.values` and `about.model`. Every number — TMM factors,
log-CPM, coefficients, residual and posterior variances, `d0`, `s0²`, moderated
t and p — is held to R’s edgeR 4.10.7 and limma 3.68.5 at 1e-6
(`cellucid/tests/analysis-pseudobulk-limma.test.mjs`, the reference written by
`cellucid/scripts/generate-pseudobulk-limma-reference.R`).

### Paired samples

When the same donors gave cells to both groups — the liver and the bone marrow
of one fetus, a tumor and the normal tissue of one patient — a donor’s two
observations are not independent: each donor has its own level. **Pair samples
across groups** (shown with **Replicates**; off by default) blocks by donor:

- a sample of **Replicates** with an observation in both groups is fit; a sample
  in one group only is left out (counted in the result), and so are its units’
  library sizes and TMM factors;
- the model is `~ donor + group`: the donor a blocking factor, so each donor’s
  own level is taken out before the groups are compared, then limma’s
  moderation as above; a gene missing one of a donor’s samples is fit on the
  rest;
- `n_a` and `n_b` are the samples of each group the gene was fit on.

**Replicates** must name the field the groups share — the donor, not a sample id
that differs between the two organs. At least 2 donors in both groups are
needed, else Run says so. Whether paired or not, the result says how many
samples are in both groups (`about.pairing` for an agent: `unpaired; 6 samples of
donor are in both groups: paired: true tests them paired`).

### Wilcoxon p-values

| Choice | p-value | Matches |
| --- | --- | --- |
| **Exact or continuity-corrected (R)** (default) | exact when both groups have fewer than 50 values and no ties; otherwise normal, with tie and continuity correction | R `wilcox.test`; SciPy `mannwhitneyu(method='exact')` below 50 values (SciPy's `method='auto'` is exact only up to 8) |
| **Normal approximation (scanpy)** | `2Φ(−\|z\|)` with `f = 1` | scanpy `rank_genes_groups` (default `tie_correct=False`) |
| **Normal, tie-corrected** | `2Φ(−\|z\|)` with the tie factor | scanpy with `tie_correct=True` |

The score uses the tie factor except under **Normal approximation**, as scanpy
does.

Implementation notes:
- The rank pass walks each gene’s non-zero values only: every zero is tied with
  every other zero, so the zeros are one rank block whose size is the zero
  count. Ranks, U, the tie factor and the p-value are exactly the numbers a pass
  over every cell gives. Nothing is binned or sampled.
- Both methods cost about the same: the work grows with a gene’s non-zero
  values, not with the number of cells.

### Expression matrix

The genes are read from the matrix the data mapping shows (**Mapped**, the
default), or from another matrix of the file — `X`, a layer, or `raw` with its own
genes — for this run alone, without changing what is shown. Every gene of the
chosen matrix is tested (after the gene filters). See
[Expression matrix](08_analysis_mode_genes_panel.md#expression-matrix) in Marker
genes for how each matrix names its genes and when only **Mapped** is offered.

The values tested follow **Data mapping › Expression values** (as stored by
default; normalized to 10,000 counts per cell, or the median of the cells'
totals, and/or `log1p`), described in
[Values tested](08_analysis_mode_genes_panel.md#values-tested). Cells as
observations, every gene is tested in those values (with both switches on, the
Wilcoxon and t-test on log-normalized values, as scanpy's `rank_genes_groups`
and Seurat's `FindMarkers` expect them); with **Replicates**, each sample's
**Replicates** (pseudobulk) never normalize cells: they sum each sample's raw
counts and normalize the samples ([Replicates](#replicates-pseudobulk)),
whatever Expression values says; the form says so on its values line
(`Values: raw counts per sample`, the reason in its **(i)**), the result records the raw counts it read (`computed_on.values`: raw values), and
changing Expression values leaves it current.

### Fold change from

| Choice | `log2FC` |
| --- | --- |
| **Automatic** (default) | **Undo log1p** when the values are `log1p` — the expression values' log1p (natural log), or a matrix the data mapping says holds `log1p` values — otherwise **As stored** (values normalized without the log: the ratio of means); pseudobulk of counts: the group coefficient of log2-CPM (limma) |
| **Undo log1p (scanpy)** | `log2((expm1(meanA) + 1e-9) / (expm1(meanB) + 1e-9))`, `expm1` in the base the matrix was logged with — scanpy’s `logfoldchanges` |
| **As stored** | `log2((meanA + 0.01) / (meanB + 0.01))` on the values as stored |

`meanA` and `meanB` are the means over each group’s cells. Whether a matrix holds
`log1p` values is set under **Session › Data mapping › Genes** (guessed from
`uns['log1p']`); see {doc}`../b_data_loading/13_data_mapping`.

Under **Undo log1p**, a mean above about 709 (natural-log units) is past what
`expm1` can hold in double precision; scanpy then returns `inf` or `nan`. Cellucid
takes the same formula in log space there, so the fold change is its finite
value. Means that large mean the matrix is not `log1p` at all, as when a file
records `uns['log1p']` over per-million values: the data mapping reads such a
matrix as stored once its values are read (see
{doc}`../b_data_loading/13_data_mapping`), and **Automatic** then takes the
fold change of the stored values.

Under **As stored**, scaled or z-scored expression can be negative, and a ratio
of negative means has no meaning. For such a gene both means are first shifted
by `m`, the most negative value over the cells of both groups:
`log2((meanA − m + 0.01) / (meanB − m + 0.01))`, so the fold change is always
finite and its sign is the sign of `meanA − meanB`. Read it as a direction and a
strength, not as a biological fold. Marker genes shift the same way: by the
cells of the group and the rest, or of the group and its reference group.

The pseudocount 0.01 is in the data's own units, as published. On data stored
at a small scale (fractions, values around 1e-5) it outweighs the means and
every **As stored** fold change shrinks toward 0; rescale such data, or read
its scores and p-values instead.

Interpretation:
- `log2FC > 0` → higher in **Group A**
- `log2FC < 0` → higher in **Group B**

### % expressing

`% A` and `% B` are the share of each group’s cells whose value is not zero
(scanpy’s `pct_nz_group` and `pct_nz_reference`).

### Multiple testing

**Benjamini–Hochberg** (default) or **Bonferroni** (`min(1, p · m)`), applied over
the genes tested.

### Which genes the correction is applied to

Either correction needs a denominator: the number of tests in the family. Cellucid
uses **only the genes that produced a p-value**.

A gene produces no p-value when one of the two groups has fewer than 2 cells with a
measured value for it. Such a gene was never tested, so it is excluded from the
denominator, its adjusted p-value stays empty, and it can never be counted as
significant. With 20,000 genes of which 8,000 could not be tested, the correction
runs at **m = 12,000**.

:::{important}
When you quote an FDR in a figure caption or a methods section, quote the number
of **genes tested** shown in the summary, not the size of your gene panel.
:::

For analysis-wide scope and assumptions, see {doc}`01_analysis_mental_model`.

---

## Filters and labels

The filters decide which tested genes are called significant, colored and
listed; **Labeled genes** decides how many of them carry a name on the volcano.

| Option | A gene passes when |
| --- | --- |
| **Max adjusted p** | its adjusted p-value is ≤ the value (0.05) |
| **Min \|log2FC\|** | its absolute fold change is ≥ the value (1, a 2-fold change) |
| **Min % expressing in either group** | `% A` or `% B` is ≥ the value (0) |

None of these tests again: the statistics were fixed when the run finished, so
changing a filter — in the form or in the expanded view — redraws at once. That is
also why the same run can report very different counts.

The gene filters in the same group decide which genes are **tested**, so changing
them marks the result stale: **Exclude genes** (mitochondrial, ribosomal,
hemoglobin, each with how many genes it matches), **Exclude pattern** (a regular
expression on gene names), and **Only genes in** (all genes, the highly variable
genes when the data mapping names them, or a gene list).

---

## Outputs (what you see)

### The result line

Above the volcano one line says how many cells were compared (`1,062 vs 2,634
cells`), amber when a group is under **Min cells per group** (its **(i)**'s
**Low n** row names it). The
line holds counts only, so it stays on one line in the narrowest sidebar; the
expanded view's statistics name the rest: **Group A** and **Group B** with their
cells, the **Method**, the matrix, the values and the genes tested.

### While it runs

Run reads `Running…`. A box under it says what the run covers
(`3,753 genes in Beta (1,062 cells) vs Rest of Beta (2,634 cells)`), the step
(`Testing genes`, then `Applying multiple testing correction`), how many genes are
done, how much has been read and how long is left, and offers **Cancel**. See
{doc}`02_analysis_ui_overview`.

```{figure} ../../../_static/screenshots/analysis/de-canceled.png
:alt: The Differential expression panel after Cancel: the Run button enabled again, and under it a box saying the run was canceled, after how long, that nothing was kept, and a Run again button.
:width: 488px

A canceled run keeps nothing and is not an error. **Run again** runs the form
as it stands.
```

### Volcano plot

```{figure} ../../../_static/screenshots/analysis/de-sidebar-result.png
:alt: The sidebar result of a differential expression run: a small volcano plot with the genes up in Page 1 in red on the right, those down in blue on the left and the rest gray, one of its gene labels shown, and the Expand button below it under the pointer.
:width: 440px

The sidebar shows the volcano, headed by how many of its gene labels are shown
("1 of 15 gene labels shown"). The summary, the gene table and the export live
behind **Expand**.
```

Axes:
- **x-axis:** log2 fold change (A vs B)
- **y-axis:** `−log10(adjusted p)`

Coloring: up (positive log2FC, passes the filters), down (negative log2FC, passes
the filters), not significant.

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-a.png
:alt: A volcano plot at a log2 fold-change threshold of 0.5, with broad red and blue clouds of colored points either side of a narrow gray band, and a legend below the axis title counting each color.
:width: 1192px

**Min |log₂FC| 0.5** — 1,588 genes significant, 750 up and 838 down.
```
:::

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-b.png
:alt: The same volcano plot at a log2 fold-change threshold of 3, with the threshold lines pushed far apart and almost every point now gray, and a legend below the axis title counting each color.
:width: 1192px

**Min |log₂FC| 3** — the same run, now 190 significant genes, all down.
```
:::
::::

### The expanded view

**Expand** opens the four-region view (see {doc}`02_analysis_ui_overview`):

- **Options:** the filters and **Labeled genes** at the top (the same values as
  the form), then the volcano’s look: point size, threshold lines, color scheme.
- **Summary statistics:**

  | Row | What it counts |
  | --- | --- |
  | **Genes tested** | Genes that produced a p-value: the correction’s `m`. |
  | **Not tested (fewer than 2 cells with a value)** | Genes a group had fewer than 2 measured cells for (with **Replicates**: **Not tested (fewer than 2 samples with a value)**). |
  | **Replicates** | With a sample field: the field and the samples on each side. |
  | **Samples left out** | With a sample field: the samples of each side with fewer cells than **Min cells per sample**, and their cells. |
  | **Genes with samples left out** | With a sample field: the genes whose test left out a sample for having fewer than **Min cells per sample** cells with a value of the gene. |
  | **Significant (adj p ≤ …, \|log2FC\| ≥ …)** | Tested genes passing the filters (with **Min % expressing in either group** above 0, that one too), the same count the result's status line gives; the label states the values in force. |
  | **Up in A** / **Down in A** | Significant genes with log2FC > 0 / < 0. |
  | **p-values** (Wilcoxon), **Multiple testing**, **Expression matrix**, **Fold change** | What the run used. |

- **Statistical analysis:** every significant gene with its score, log2FC,
  adjusted p, `% A` and `% B`, highest score first (so the genes up in A lead and
  those up in B close the table). Click a gene to color the cells by it, as
  choosing it under **Coloring & filtering → Gene expression** does; the sidebar's
  gene search then names it.

To get every gene, including those that did not pass, export the CSV
({doc}`09_exporting_analysis_results`). Its rows, and a saved session's, are
ranked by p-value; genes with the same p-value — at millions of cells hundreds
of them whose p-value is below the smallest double, exactly 0 — by the size of
their score (|z| or |t|), then of their log2 fold change, larger first; untested
genes last.

**Welch’s t-test** sums each group’s squared deviations over the gene’s non-zero
values, with its zeros’ share added in one product, so a t-test run costs what a
Wilcoxon run does (O(non-zero values) a gene, about 1.6 ms a gene at 10M cells),
and its t agrees with exact rational arithmetic to the last bits.

---

## How Cellucid sizes a run

There are no performance settings: every run sizes itself from what it measures,
and keeps adjusting while it goes. Nothing it decides changes a number in the
result — a fast run and a slow run of the same form return the same statistics.

- **Read-ahead.** A run reads genes ahead of the workers: as many as the workers
  consume while one gene is fetched, from the link’s measured round trip and
  throughput and each gene’s measured size and test time. A slow, distant link
  reads further ahead; a local file barely at all.
- **Workers.** Every analysis worker is used (one per CPU core, less one for the
  page and one for the file reader), each with one gene running and one waiting.
- **Memory.** Read-ahead is held to 30% of the analysis memory budget (a
  thirty-second of the device memory the browser reports, 256 MB on an 8 GB
  machine), and what
  the workers hold to half of it. Memory pressure, or an allocation the browser
  refuses, halves the read-ahead at once. What a run has read and not yet
  computed is counted in the app's memory model while it runs (the `analysis`
  share of `memoryReport()`), so the caches give way to it rather than the tab
  running out.
- **Adapting.** Every quarter second (and at least every 32 genes) the run checks
  itself: workers waiting on reads double the read-ahead; a doubling that did
  not make the run faster is undone and not tried again (past that point more
  reads only wait in the reader); a drop in throughput halves it.
- **Requests.** How many reads go out at once is the file reader’s: its scheduler
  paces them to what the link carries.

How a run reads the data:

- Two groups are read **in their cells only**. Each read takes as many genes as
  the run's memory holds — every gene in one read when they all fit — and the
  file reader reads it by cell (the cells' rows) or by gene (each gene's
  entries), whichever reads less. A run whose genes do not all fit is read in
  several such reads, one after another while the workers test the last, never
  every gene's dense values at once: at 10 million cells and 30,000 genes the
  groups' values alone would be gigabytes. When the cells are read by their
  rows (a file that stores cells as rows, such as a CSR `.h5ad`), each read
  would read the same rows again; from the second read on, the groups'
  stored values for every gene are read once and kept (8 bytes a stored
  value, within the gene-index share of memory), and every later read is a
  copy out of them. Measured on a synthetic 10-million-cell CSR `.h5ad`
  (30,000 genes, 20 values a cell), the two largest of ten types (1.9M
  cells): 1,000 genes read in 3.4 s and 319 MB instead of 18.5 s and 1.5 GB.
- When a gene only the page holds is tested (a user-defined copy), each gene's
  column is read once and moved to a worker without a copy; the groups were
  sent to every worker once at the start, so the page never gathers a group's
  values.

Measured with `npm run bench:analysis` on 2026-10-24 (Suo sample, 561,947
cells, 5,103 genes; Wilcoxon, every gene; a 10-core, 16 GB laptop, Chromium,
median of 5 cold runs): the two largest `LVL1` categories as pages in 1.0 s, the
largest against the rest in 1.1 s; over a simulated 4G link (170 ms round
trip, 9 Mbit/s) the two largest in 53 s, almost all of it reading the matrix.

For publication-scale designs (donors, batches, covariates), export and run a
replicate-aware DE pipeline offline.

---

## Edge cases and “gotchas”

- **Tiny groups**: tested and flagged **low n**; their p-values are unstable and
  many genes may be untestable.
- **All-zero or constant genes**: log2FC near 0 and p-values near 1 (expected).
- **Expression scale**: DE uses the matrix chosen under **Session › Data mapping**,
  or the one its **Expression matrix** option names; check **Fold change from**
  when comparing with scanpy.
- **Missing gene expression**: the mode needs var / gene data.

---

## Troubleshooting (DE)

### Symptom: Run is disabled

Read the line above it; [When Run is disabled](#when-run-is-disabled) lists every
reason. With **Compare → Pages**, create two pages in **Highlighting** (see
{doc}`../f_highlighting_selection/index`), or use **Rest of \<page\>** once you
have one.

### Symptom: “DE is slow”

The read of the expression matrix is almost all of a run. Narrow it:
- compare fewer cells (**Within**, or smaller pages),
- test fewer genes (**Only genes in** → highly variable genes, or a list),
- watch the running box: a run stuck on reading is limited by the link.

### Symptom: “Volcano plot looks wrong / missing points”

Common causes:
- the filters hide most genes (**Max adjusted p**, **Min |log2FC|**, **Min %**),
- many genes were not tested: read **Not tested** in the summary,
- A and B are the other way round: press **Swap A and B**.

---

## Next steps

- {doc}`07_analysis_mode_gene_signature` (score a curated gene set)
- {doc}`08_analysis_mode_genes_panel` (markers of every category at once)
- {doc}`09_exporting_analysis_results` (export DE tables/plots)
- {doc}`10_troubleshooting_analysis` (DE slow, volcano missing points)
