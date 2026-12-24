# Analysis mode: Detailed (variable + plots + statistical tests)

**Audience:** everyone (best for computational users; still accessible for wet lab)  
**Time:** 20–40 minutes  
**What you’ll learn:**
- How Detailed mode compares pages, or the groups of a field, for a chosen variable
- How to choose the right plot type for categorical vs continuous vs gene expression
- What summary statistics and statistical tests are shown (and their limitations)
- How to export plot data as CSV

**Prerequisites:**
- A dataset loaded
- A highlight page, or a categorical field to group by
- For gene variables: gene expression available

---

## What Detailed mode is for

Detailed mode is the “one variable, many groups” workhorse: the groups are
highlight pages, or the categories of a field.

You use it when you want to answer questions like:
- “Does `cell_type` composition differ between these pages?”
- “Is `pct_mito` higher in Page A than Page B?”
- “Is gene `CXCL8` more expressed in this page than the rest of the dataset?”
- “How is `CD3E` expressed in every cell type, in patients and in controls?”

Compared to Quick:
- Quick gives fast **aggregated** summaries.
- Detailed gives **plot choice + customization + side-by-side comparisons + tests**.

---

## Inputs (what you choose)

Detailed mode has three inputs: the variable, what is compared, and the plot.

### 1) Variable

You choose one variable from:
- **Categorical fields** (labels)
- **Numeric fields** (numbers)
- **Gene expression** (a gene, or a protein of a dataset that holds both: each
  is listed with its modality, and drawn in its own values,
  {ref}`features-in-analyses`)

### 2) What is compared

**Group by** says which cells each violin, box or bar stands for:

| Option | What it does |
| --- | --- |
| **Group by** | **Pages** (the default): the highlight pages you choose below. A categorical field: each of its categories with a cell, in the field’s order and in the colors of its legend. No highlight page is needed. |
| **Split by** | A second categorical field, such as disease against control: each group is drawn once for each of its categories. Two become the two halves of one violin (whatever **Violin side** says), or two boxes side by side; more stand side by side. The colors and the legend are then the second field’s. For a numeric variable or a gene. |
| **Groups to show** | All of the field’s categories, or the ones you tick. Those left out are in neither the plot, its table nor its tests. One that is no longer there is said above the plot, and nothing is drawn until you choose again ({ref}`A category that is gone <analysis-category-gone>`). |
| **Samples** | **None** (the default): every cell is a value. A categorical field that names the donors or samples: [one value a sample](#one-value-a-sample). For a numeric variable or a gene. |
| **Cells** | With a field in **Group by**. **Automatic** (the default): the visible cells while the view hides any, else all. **All open cells**: hidden ones too. **Visible cells**. One highlight page: the cells of it the view shows, so a gene by cell type in that page alone. |

While the view hides cells, the pages and the groups are the cells of them it shows
({ref}`a-page-while-cells-are-hidden`), and the line over the plot says how many
(`1,204 of 11,769 cells`). A page or a group with no cell shown is left out, and the
**(i)** of the line names it.

Detailed draws at once, with no Run, and stays as it was drawn when you hide or
show cells afterwards. The line then says *of other cells*; its
**(i)** says how many each is, and **Draw again** beside it takes the cells shown
now. So does another variable, page or group. Another plot type or plot option
draws the same cells again. The figure, the CSV and the expanded view are of the
cells the line says: the view's heading and the figure's file name say which, and
the CSV has a row for each.

To compare a gene across cell types in two conditions: choose the gene, **Group
by** `cell_type`, **Split by** `condition`, then **Expand**.

#### Pages

With **Group by** at **Pages** you select which highlight pages are included in
the comparison.

Detailed also supports derived pages:
- **Rest of \<page\>** (the complement of a page across the whole dataset)

The pages you select stay selected while you highlight, as long as they hold
cells. When none of them holds any more, Detailed compares what it does before
you choose: every page with cells, or **Rest of Page 1** while there is none.

Common workflow:
- select 1–4 pages for comparisons,
- or do one-vs-rest by selecting `Page A` and `Rest of Page A`.

(one-value-a-sample)=
#### One value a sample

With a field in **Samples**, each value is the mean of one sample's cells of a
page or group, and everything follows it:

- a box or a violin shows every sample as a point over it; point at one for its
  name, its mean and how many cells that is of (**Points** says otherwise when you choose it);
- the axis says so: `Mean CXCL8 per donor`;
- the summary table counts the **Samples** beside their **Cells**, and its mean,
  median and SD are of the samples;
- the tests compare samples ([below](#tests-of-one-value-a-sample)), and
  [brackets](#brackets-between-groups) over the boxes can say which groups differ;
- the CSV has one row a sample.

The mean is of the values as they are plotted (`Values: Normalized · log1p`), over
the sample's cells with a value, as `sc.get.obs_df(...).groupby([group, sample]).mean()` has it.
A sample without a cell in a group has no value there, and cells of no sample are in
none; the result line's **(i)** says how many samples there are, of how many cells each.
No sample is left out for having few cells: its point says how many it has.

Where the file names the donors, the line above the tests of cells has a button that
sets **Samples** for you (**Use donor_id**).

### 3) Plot type

Plot types depend on variable kind:

- Categorical variables: bar/pie/heatmap-style comparisons (a pie draws each
  category in the color its legend shows, the categories past
  **Max categories** together as a gray **Other**; the pies of several pages
  hold the same slices in the same order, so they compare slice by slice; in the
  sidebar the legend is left out when it has more names than fit, and a slice
  says its name under the pointer)
- Continuous variables (including genes): violin/box/histogram/density-style comparisons

Plot options live in the expanded/modal view (recommended for real work).

---

## What you get (outputs)

Detailed mode provides three layers of output:

### A) The plot (main visualization)

The plot visualizes the distribution of the selected variable across the selected pages or groups.

Examples:
- categorical → grouped/stacked bar plot
- continuous → violin plot per page
- gene expression → distribution plots per page

### B) Summary statistics (table)

The summary table is meant to be “readable truth” even when plots are ambiguous:

- For categorical variables: per-page category counts/percentages (limited to the most common categories in the table view). Cells with a missing category are left out of the plots, the table, the percentages and the tests, as for every analysis ({doc}`01_analysis_mental_model`).
- For continuous variables: a row for each page or group, with its cells, mean, median, min, max and standard deviation

### C) Statistical annotations (tests)

With at least 2 pages or groups, Detailed shows statistical tests appropriate to the variable kind:

#### If the variable is categorical
- **Pearson chi-squared test** for a general difference in distributions when every expected cell count is at least 5, with **Yates’s continuity correction on a 2×2 table** (the card says so), as SciPy’s `chi2_contingency` and R’s `chisq.test` apply it by default (effect size: **Cramér’s V**, from the uncorrected statistic)
- **Fisher’s exact test** is selected automatically for a 2×2 table when any expected cell count is below 5
  - Fisher reports a two-sided exact p-value (tables no more probable than the observed one, within R `fisher.test`’s relative 1e-7) and a sample odds ratio whose group/category contrast is shown on the result card
- Both come from the one kernel Composition uses, so one table gets one answer in both views
- A larger sparse table is shown as **N/A** rather than given a potentially misleading Pearson p-value; combine scientifically compatible sparse categories or use an appropriate exact test outside Cellucid

#### If the variable is continuous (including genes)

With exactly 2 pages or groups:
- **Welch’s t-test** with Welch–Satterthwaite degrees of freedom (effect size: **Cohen’s d**)
- **Mann–Whitney U** (effect size: **rank-biserial r**)
  - exact two-sided p-value when both groups have fewer than 50 finite values, ties or not
  - otherwise a tie- and continuity-corrected asymptotic p-value
  - both as R 4.6's `wilcox.test` gives them
  - the result card reports the p-value method
- Each names its direction beside its effect: `Cohen's d (after over before)` is above 0 where the values are higher
  after. Which of the two is the reference goes by its name, else by the order they are listed in, as in every
  comparison of two ({ref}`how it is chosen <which-group-is-the-reference>`)

With 3 or more:
- **One-way ANOVA** (effect size: **η²**)
- **Kruskal–Wallis** with tied-rank correction and a chi-squared reference tail (effect size: **ε²**)

With **Split by**, the parts are compared inside each group instead, one row a
group: Mann–Whitney U for two parts, Kruskal–Wallis for more, with the
p-values adjusted over the groups (Benjamini–Hochberg). Of two parts, the
effect is above 0 where the second is higher, the first being the reference. A group that could not be tested
says why in place of its adjusted p.

(tests-of-one-value-a-sample)=
#### With a field in Samples

The tests above are then between the samples' means. Where samples are in more
than one of the groups (the same donors in every cell type, or before and
after), the groups are not independent, so each sample is compared with itself,
over the samples with a value in every group; a line above the tests says how
many those are:

- 2 groups: **paired t-test** (effect size: **Cohen's d** of the differences) and
  **Wilcoxon signed-rank** (effect size: **rank-biserial r**; exact below 50
  pairs, else with tie and continuity corrections, as R 4.6's `wilcox.test`)
- 3 or more: **Friedman's test** (effect size: **Kendall's W**), as R's `friedman.test`

With **Split by**, each group's row names its test: Wilcoxon signed-rank where samples
are in both parts, else Mann–Whitney U.

Non-finite values are excluded before continuous tests. If all remaining
values are identical, variance- or rank-based inference is undefined and the
affected result is shown as **N/A**, rather than as evidence for no difference.

:::{important}
These tests are meant for exploratory, interactive comparison.

Without **Samples** they treat the supplied cell values as observations; they never model batch covariates, and do not correct for running many variables.
Where the file names the donors, a line above the tests says how many the cells of each page or group (with **Split by**, of each part) are of, amber when no donor is in two of them ([why it matters](06_analysis_mode_differential_expression_de.md#cells-of-several-donors)).
To compare one gene or score between samples, choose [**Samples**](#one-value-a-sample); to test many genes, run {doc}`06_analysis_mode_differential_expression_de` with **Replicates**; for other models, export data and use a dedicated statistical workflow.

For analysis-wide scope and assumptions, see {doc}`01_analysis_mental_model`.
:::

(brackets-between-groups)=
#### Brackets between groups

With a field in **Samples**, **Plot options → Brackets** of a box or a violin draws
which groups differ over the boxes:

| Option | What it does |
|---|---|
| **Brackets** | **None** (the default). **Pairs that differ**: every pair is tested, and those with a corrected p of at most 0.05 are drawn. **Chosen pairs**: only the pairs you check under **Pairs** are tested and drawn, `ns` where they do not differ; the correction is then over those alone. A pair stays with its groups when you rename them |
| **Test** | **Ranks** (the default): Mann–Whitney U, or Wilcoxon signed-rank where samples are in both groups. **t-test**: Welch's, or the paired one |
| **Written as** | **Stars**: `*` p ≤ 0.05, `**` p ≤ 0.01, `***` p ≤ 0.001. **p-value**: the corrected p |

A line over the plot says what the brackets are of: the test, that one value is one
donor, the correction and its number of pairs, and what the stars stand for. It is in
the plot's files too. Point at a bracket's stars for its p before and after the
correction and for how many samples it is of.

- Between groups, the p-values are corrected by Holm's method over the pairs, as R's
  `pairwise.wilcox.test` and `pairwise.t.test(pool.sd = FALSE)` do.
- With **Split by**, the pairs are the parts inside each group, and the correction is
  Benjamini–Hochberg over the groups: of two parts, a bracket has the **Adj. p** of the
  table beside the plot.
- With very few samples a test of ranks cannot reach 0.05 whatever the values are (five
  donors compared with themselves: 0.0625 at best). The line then says so in place of
  *No pair differs*.
- Two pages that share cells are not tested against each other: a chosen pair says
  *no test*, and the line over the plot counts them.
- Without **Samples** there are no brackets: a donor's cells are not so many donors, and
  of thousands of single cells nearly every pair differs.

---

## Fast path (wet lab / non-technical)

Goal: “Show me whether these two groups differ in a way I can explain.”

1) Make two pages
   - Example: `Responder` and `Non-responder` (or `Cluster 3` and `Rest of Cluster 3`).
2) Open **Analysis → Detailed**
3) Choose a variable
   - Start with a clear variable like `cell_type` or `pct_mito`.
4) Select the pages to compare (**Pages**)
5) Read the results
   - Plot: “Do the shapes look different?”
   - Summary stats: “Are the medians/means different?”
   - Statistical tests: “Is it likely a real difference?”

If you need gene-level answers, switch the variable type to **Gene expression** and choose a gene.

---

## Practical path (computational users)

### Choosing the right plot type

- **Bar plot**: best default for categorical; use “Percentages” for composition comparisons across different page sizes.
  To see how many cells each cell type has, choose the field as the variable and again as **Group by**: one bar for
  each category, in its color. **Value labels** writes the counts on the bars, **Orientation** lays them down.
- **Violin/Box plot**: best for continuous distributions; violin shows shape, box shows summary.
  A violin spans its values and no further (as scanpy's, `cut=0`): a score or
  an expression that is never negative draws no violin below zero.
- **Histogram/Density**: useful for multi-modal distributions and QC gating.

:::{note}
**How large pages are drawn.** Every plot shows exactly what it would draw from
every cell; nothing is sampled. Every box and violin is drawn from statistics
Cellucid computes before the view is drawn, with every option (points, notches,
the mean, a log axis), and the pictures are the ones Plotly would draw from the
values. For a large page the box and violin statistics, the violin's density,
the density curve, the histogram bins and the summary and tests below the plot
are computed on the analysis workers (a box or violin of 100,000 values or
more), and a smaller page's in short slices between frames, so the page stays
responsive while they run. A histogram bins the values itself and hands the plot a few
values per bin, so its bars and hover ranges are the same however many cells
the page has. The bars of a page add up to its cells with a value: the last bin
holds the largest value too.

Box and violin outliers are drawn on the axis line without jitter, so copies of
one value land on the same spot. A zero-inflated gene whose quartiles are all
zero makes every expressing cell an outlier; box and violin plots draw at most
16 copies of each identical outlier value, which already looks fully stacked,
and every distinct value, the minimum, the maximum and the hover text are those
of the full set. **All** points (jittered) are always drawn one per cell, so on
a page of millions of cells that mode is slow in any plot.
:::

### Reading statistical tests responsibly

Treat the tests as:
- a check for “is there a detectable difference given this subset?”
- not a substitute for a designed experiment model.

If you see significance with tiny effect sizes:
- consider whether sample size is huge (small differences become “significant”),
- and inspect effect size + plot shape, not just p-values.

### Gene expression scale matters

Detailed mode reads a gene in the values **Session › Data mapping ›
Expression values** shows it in: as stored (the default; raw counts, or
whatever the matrix holds), normalized to a target total (10,000 counts per
cell, or the median of the cells' totals), `log1p`, or both (see {doc}`../b_data_loading/13_data_mapping`). The line
under the gene says which (`Values: raw counts`, `Values: Normalized · log1p`),
and its **(i)** where to change them. When they are raw counts or not as
stored, everything that names the gene names them too — the axis title, the
expanded view's heading (`Detailed analysis: Ins1 · raw counts`), its Summary
statistics and the CSV's value column (`Ins1 · log1p(norm.)`). An obs field is
never transformed and keeps its bare name.

Raw counts also follow how deeply each cell was sequenced. To compare a gene
between groups, turn on **Normalize to library size** and **Log transform (log1p)**
there first; the plot is drawn again in the values chosen.

This affects:
- the magnitude of mean/median differences,
- and how you should interpret “fold-like” effects (especially if values are already log-transformed).

---

## Export (CSV)

Detailed exports **one row per cell**, or with a field in **Samples** one row per
sample of each page or group, whatever plot is on screen. The plot type changes the picture, never the file:
columns are `page` (`group` with a field in **Group by**, and `split` beside it
with one in **Split by**), `cell_index` (the cell's row in the whole dataset in
its original order) and the variable you selected. With **Samples**, the sample
(under its field's name) and `cells`, how many its mean is of, stand in place of
`cell_index`.

This *is* the raw per-cell table — you do not need a second workflow to get one.
Because it is per-cell, a large comparison produces a large file; the size
warning and the full column meanings live in {doc}`09_exporting_analysis_results`,
which is the single authority for every analysis CSV schema.

---

## Edge cases and pitfalls

- **No pages selected / no pages exist** → create highlight pages first, or
  choose a field in **Group by**.
- **A group without a cell of a split’s part** → the other part keeps its side
  or its place, so the parts line up across the groups.
- **Tiny pages** → tests are unstable and effect sizes can be misleading.
- **Constant values** (no variance) → tests can return degenerate statistics.
- **Many categories** → tables may truncate; use bar plot + export.
- **Missing gene expression** → gene variables unavailable or error on load.
- **Overlapping pages** → pages that share cells are not independent samples,
  so the tests (Welch's t, Mann-Whitney, ANOVA, Kruskal-Wallis, χ², Fisher)
  are not run: the statistics panel says how many cells the pages share, as
  Differential expression refuses such groups. The summaries and plots stay.
- **On a subsample** → the result says how the open cells were chosen
  ({doc}`../b_data_loading/21_subsampled_loading`).

---

## Troubleshooting (Detailed mode)

### Symptom: “No variable options / gene expression says unavailable”

Likely causes:
- dataset was loaded without gene expression,
- or the dataset holds no gene expression matrix.

Fix:
- load the dataset using a method that includes gene expression (see {doc}`../b_data_loading/index`).

### Symptom: “Plot is empty but pages have cells”

Likely causes:
- the selected variable is missing for those cells (all values are missing/non-finite),
- or categorical field has no values in those pages.

Fix:
- try a different variable,
- verify the field exists and is populated,
- verify pages actually contain cells.

---

## Interface reference

```{figure} ../../../_static/screenshots/analysis/detailed-categorical.png
:alt: The Detailed panel with Variable set to Categorical obs then cell_type, a Compare pages block with Page 1 and Rest of Page 1 both selected, a Plot type select reading Bar plot under a pointer, and a grouped bar plot of cell-type counts beneath it whose horizontal axis carries two category names, Ductal and Delta, at its two ends.
:width: 488px

Detailed with one variable (`cell_type`) across two pages. The plot-type choice
is filtered by the **kind** of the variable, so a categorical field offers **Bar
plot**, **Pie / Donut** and **Heatmap** — and nothing else.
```

:::{note}
**The names on a category axis fit the plot.** Names that do not fit side by
side are turned, half and then fully, and one longer than its share of the plot
is cut with “…”; point at its bar to read it in full. Only where a line of text
a name is still too much are names left out, and the two ends of the axis are
always named. The bars, boxes and violins are all drawn either way: use the full
view, or a wider file, to read every name.
:::

The full view is where the numbers are:

```{figure} ../../../_static/screenshots/analysis/detailed-expanded.png
:alt: The expanded Detailed modal headed Detailed analysis: cell_type with a grouped bar plot top-left whose horizontal axis prints five of the eight category names, an Export row and Plot options column on the right, a Summary statistics table bottom-left, and a Statistical analysis panel bottom-right holding a chi-squared card reading N/A, with a pointer on the CSV button.
:width: 1440px

Expanded Detailed. **Summary statistics** is a per-page table — category counts
and percentages for a categorical variable, or Cells / Mean / Median / Min / Max
/ Pop. SD (of the population) for a continuous one. **Statistical analysis** runs the tests below it.
```

:::{note}
The chi-squared card in that capture reads **N/A**, with the explanation
*“Pearson chi-squared inference is unavailable because an expected count is below
5; use an exact test or combine sparse categories.”* That is the intended
behavior, not a failure: the comparison is one pure cell type against seven
others, so most cells of the contingency table are expected to be empty and a
chi-squared p-value would be meaningless. The app declines to print one rather
than printing a wrong one.
:::

---

## Next steps

- {doc}`05_analysis_mode_correlation_analysis` (relationships between two variables)
- {doc}`06_analysis_mode_differential_expression_de` (gene-level A vs B comparisons)
- {doc}`09_exporting_analysis_results` (what each mode exports)
- {doc}`10_troubleshooting_analysis` (analysis-wide debugging)
