# Analysis mode: Composition

**Audience:** wet lab + computational users (differential abundance of cell types)
**What you’ll learn:**
- How Composition counts cells per cell type, sample and condition
- Which test it runs, and why samples (not cells) are the replicates
- What the plots, the table and the CSV files hold

**Prerequisites:**
- A dataset loaded
- A categorical field of cell types; for a test, a field of samples and a field of conditions, or a number of the samples (age, dose, days)

---

## What Composition answers

*Do cell-type proportions differ between conditions, or change with a number, accounting for samples?*
For example: is the share of regulatory T cells higher in disease than in
healthy donors? Does it rise with age?

Composition counts the cells of every cell type in every sample (or in every
condition, without samples), shows the proportions as stacked bars, and — with
a condition — tests every cell type for a difference between the conditions, or
for a change with a number.

It reads no gene expression: it needs only fields of the cells, and a run
is one pass over the cells in a worker.

---

## Cell types, samples and condition

The fields above **Run**, with **Adjust for** once there are samples and a
condition ([below](#adjust-for-other-fields)):

- **Cell types**: the field whose categories are counted. The default is the
  field the cells are colored by, when it is categorical and not named like a
  sample; otherwise the best field named like a cell type, then another
  annotation, a lineage, then clusters (`cell_type`, `predicted.celltype.l2`,
  `ann_level_2`, `leiden`, `seurat_clusters`…, the ranks the dataset opens
  colored by: {doc}`../d_fields_coloring_legends/02_field_selector_ux`);
  otherwise the first not named like a sample.
- **Samples**: the field that names each cell’s sample, donor or library — the
  biological replicate. The default is the other field named most like one,
  in this order: a donor, patient, individual or subject; a sample;
  `orig.ident`; a library; a batch, plate, lane or other technical unit. A name
  of what the samples have (`donor_sex`) comes after every name of the samples.
  Otherwise None.
- **Condition**: the field whose groups are compared (disease, treatment,
  timepoint), or a number of the samples (age, dose, days), which is followed
  ([below](#follow-a-number)). None by default, which shows the composition without a test.
- **Compare as**, where the categories of the condition write numbers (days `0`,
  `7`, `28`): **Groups**, the default, or **A number**.
- **Reference**, once there is a condition of groups: the one the others are compared with
  ([below](#compare-each-condition-with-a-reference)). Of two conditions it is the one
  the field's legend lists first (`Automatic: before`) until you choose; of more there is none.

Each role takes a different field: a field chosen for one is not offered for
the others. The number beside a category, in every list of this form, is how many of
the cells that would be counted it has.

A sample whose cells fall into two conditions is counted once per condition
(as two units); the result line's **(i)** says so in a `split samples` row.

Several samples of one donor are not several donors. Where another field of the
cells says that some of the samples tested share a donor, the line is amber and
its **(i)** offers the donors in their place, as for [Differential
expression](06_analysis_mode_differential_expression_de.md#samples-of-one-donor-and-samples-of-unequal-depth).

```{figure} ../../../_static/screenshots/analysis/composition-result.png
:alt: The Composition panel on the Kanemaru heart sample with Cell types LVL1, Samples sample_ID and Condition sex, and the stacked bars beneath: one bar per sample, grouped under its condition, split by cell type.
:width: 488px

The Kanemaru heart sample: **Cell types** `LVL1`, **Samples** `sample_ID` and
**Condition** `sex`. The line under **Run** says what was counted and tested;
the stacked bars beneath show one bar per sample, grouped under its condition.
```

---

## Cells

Under **More options → Cells**:

- **Cells**: all cells, the cells the view shows (its filters applied), or the
  cells of one highlight page ({ref}`its visible cells
  <a-page-while-cells-are-hidden>`). **Automatic**, the default, is the cells the view
  shows while it hides any, else all ({ref}`which cells a run takes
  <which-cells-a-run-takes>`).
- **Only these cell types**: count only the chosen cell types. The proportions
  are then of the chosen types (they add up to 100% without the others), which
  is what you want when comparing, say, T-cell subsets within T cells, or the other
  types beside [one that changed much](#a-type-that-moves-the-others). The axis and the
  result then say so: `Proportion of cells without NK cells`, or
  `of 3 of 9 cell types` where more than two are left out.

Cells with a missing value in any of the three fields are not counted.

---

## Tests

With a samples field and a condition, each cell type is tested across the
samples of each condition. **More options → Test** chooses how:

| Test | Values per sample | Two conditions, or a number | More conditions |
|---|---|---|---|
| Logit proportions (propeller), the default | `logit((count + c) / (total + c·K))`, K the types with cells | moderated t-test | moderated F-test |
| Centered log-ratio | `log(count + c) − mean over types of log(count + c)` | moderated t-test | moderated F-test |
| Ranks of proportions | `count / total` | Wilcoxon rank-sum (no number) | Kruskal-Wallis |

- The first two are propeller (Phipson et al., *Bioinformatics* 2022): a linear
  model of each type's transformed proportion over the samples (limma's
  `lmFit`), then limma's empirical Bayes, `eBayes(robust = TRUE)`. With few
  samples, how much a type varies between them is a poor guess from its own
  numbers; the other types say how much is usual, and each type's variance is
  drawn toward that. A type that varies far more than the others keeps its own.
  With fewer than three types that vary there is nothing to share, and each is
  tested with its own variance (the table then reads `t-test` or `F-test`).
- A type that does not vary (the same share in every sample of a condition;
  paired, the same difference in every pair) has no variance to test it with, and
  no part in what the others share: the table reads `No variation` for it.
- `c` is 0.5 in a sample of the average size, and in proportion to its size in
  the others. Where all samples have the same number of cells this is
  propeller's own 0.5 and its numbers. Where they do not, 0.5 in every sample
  would lift a rare type more in a small sample than in a large one, and a type
  with the same share everywhere would look changed when one condition's samples
  are smaller.
- The Wilcoxon rank-sum test is exact when both conditions have fewer than 50
  samples, ties or not, otherwise asymptotic with tie and continuity
  correction (as R 4.6’s `wilcox.test`). Ranks adjust for nothing and follow no number.
- **Multiple testing**: BH (Benjamini-Hochberg, the default) or Bonferroni over the
  cell types.
- A test across samples needs at least two samples in both conditions; with
  fewer the counts are shown without a test, and the result's **(i)** has a
  `Too few samples` row. Of more than two conditions, those with one sample are
  left out of the test, whichever it is, and named there. A number needs three samples with a value.
- With the fewest samples a model can be fitted to, one number is left to judge
  chance by. The test runs, the line is amber, and a `Few samples` row says what
  its p-values then rest on: how much the other cell types vary. With only a few types
  they are too small.
- A cell type with **no cells in scope** (a category the chosen cells, a page
  or a subsample left out) is not tested: its transformed proportions would
  depend only on how many cells each sample has, so it would look changed
  whenever conditions differ in size. It stays out of the centered log-ratio's
  mean, the tests and the multiple-testing correction; the table reads
  `No cells in scope` for it, and the result line's **(i)** has a
  `N types without cells` row.

The linear model is held to speckle's `propeller.ttest` and `propeller.anova`
and to limma's `eBayes`, the ranks to R and SciPy, by the web app's test suite.

### Compare each condition with a reference

Healthy, mild and severe: with no reference, the test of three conditions says
whether any of them differs, and not which. **Reference** (below **Condition**)
takes one of them, such as healthy. Then every other one is compared with it by
itself, for every cell type:

- the expanded view's table says over its headings what the ratios are,
  `log2 ratio: each disease over healthy`, and gains, for each condition,
  `log2 severe` and its own adjusted p; the CSV the statistic and the p-value too;
- **Per sample** marks each box that differs from the reference, in place of one
  mark a type, and draws the reference first, unless you gave the conditions an order in
  their legend, which every plot keeps;
- the result line's **(i)** says how many types differ in each.

The adjusted p-values are corrected over the cell types **within each comparison**, as
speckle, limma, edgeR and DESeq2 give them: a table can be checked against theirs, and
what one condition shows does not change when another is added to the data. The price is
that every comparison brings its own chance finds. When nothing differs, about 1 result in 10
with 2 comparisons still shows a change, 1 in 5 with 4, and 1 in 3 with 8; from 4 on
the line above Run and the result say so. The test of all the conditions at once stays
in the table as **p, any**, and does not grow with their number: a type that passes both is
the safer find.

The linear model stays one model of all the conditions: how much samples differ is
learned from every one of them, and what **Adjust for** takes out is taken out once.
Each comparison is its moderated t-test (limma's contrasts, speckle's
`propeller.ttest`). Ranks take the Wilcoxon rank-sum of the two conditions; without
samples, the 2 × 2 table of the two.

A reference with one sample has nothing compared with it: the counts are shown and
the **(i)** says why.

**Which way a number goes.** The reference is what the others are over: `after against
before`, and a ratio or a statistic over 0 is more after. Of two conditions there is one
comparison whether you choose a reference or not; without one it is the condition whose name says it is the
control, the healthy or the time before, else the one the legend lists first
({ref}`how it is chosen <which-group-is-the-reference>`); the form shows which (`Automatic: before`). To turn it, choose the other as the
reference, or drag it to the top of the field's legend ({ref}`the-order-of-categories`), which turns it in every
analysis that compares the two.

**An example.** Haber and colleagues (*Nature* 2017) sequenced the lining of the gut of 10
mice: 4 healthy, 2 each three and ten days after a worm (*H. polygyrus*), and 2 with *Salmonella*. With
**Condition** the infection, **Samples** the mouse and **Reference** the healthy mice, p and in
brackets the adjusted p:

| Cell type | Any difference | Worm, day 3 | Worm, day 10 | *Salmonella* |
| --- | --- | --- | --- | --- |
| Enterocyte | 0.011 (0.084) | 0.580 (0.681) | 0.056 (0.181) | 0.020 (0.160), more |
| Tuft | 0.021 (0.084) | 0.035 (0.282), more | 0.013 (0.102), more | 0.661 (0.740) |
| Stem | 0.171 (0.314) | 0.240 (0.497) | 0.901 (0.901) | 0.056 (0.222), fewer |

The changes are those the paper describes: enterocytes up and stem cells down after *Salmonella*, tuft cells
up after the worm. The p-values are not. A test that counts each cell as a repeat, as many published ones do, gives the
enterocytes a p-value of 10⁻⁷³ on the same counts. It answers whether these mice differ, and they do. Whether *Salmonella*
does it, in mice at large, is a question for the mice, and two of them say how much mice differ only roughly: after
correction no type passes 0.05. Such a table is a reason to look at tuft cells and enterocytes in more
mice, not yet a finding.

### Follow a number

Age, a dose, days after a treatment: with a number of the samples as the
**Condition**, the test asks how much each cell type's share changes **for one more
of it**, the same amount all along: one steady rise or fall. A share that rises and
falls again (up at day 7, back at day 28) can be missed; compare the days as groups
to see that.

- The number is a term of the linear model, `~ sex + age`, as limma's and speckle's
  authors fit one, and the test is its moderated t. At least 3 samples with a value,
  and 2 different values, are needed. A sample without a value is not drawn, and
  left out of the test; the result's **(i)** says how many.
- A number is **one value in all of a sample's cells**. A number that differs from
  cell to cell (genes per cell) is refused.
- The panel shows one cell type, the one that changes most surely: a point for each
  sample at its number, and the line of the test with its 95% interval. **Cell type**,
  above it, takes another type, or **Every cell type**. The cell types in the
  expanded view's table do the same.
- **The points are the shares as they are; the line is the model's.** Where something
  is adjusted for, or samples are paired, it stands at the average of that, so it can
  pass beside the points. That is no error: with more men among the old, say, the
  points mix sex and age, and the line does not.
- The table and the CSV give the change **per 1 of the number**, in log2 odds (centered
  log-ratio: log2 ratio). 0.05 per year of age is one doubling of the odds in 20 years.

**The same donors at several values.** Days after a vaccination are often measured in
each donor again and again. Those samples are not independent, and a test that takes
them for it is wrong: blind when every donor has the same days, because the donors' own
differences hide the change, and too sure when the days differ mostly from donor to donor.
Choose the donor as **Samples** and turn on **Pair samples**: a donor's cells at each day
are one observation, the donor is a term of the model, `~ donor + days`, and the days are
followed within each. Two things to know:

- A number that is the same in all of a donor's samples (age) has nothing to follow
  within them, and the run says so.
- The model takes the change to be alike in every donor, and the result says so under
  **Rates**. Where donors change at different rates, the test finds too much: with rates that
  differ much, 17 % of the types that do not change on average are at p < 0.05, not 5 %
  ({ref}`how it was measured <a-number-within-donors>`). Look at the donors' own points before you
  build on a type.

With **Samples** the single samples and a field of the cells that says some share a
donor, the result's line is amber, and its **(i)** has the button that chooses the donor
and pairs.

### Adjust for other fields

**Adjust for** takes fields of the samples that change the proportions beside
the condition: sex, site, batch, age. Each is a term of the linear model
(`~ sex + condition`), a category or a number, so the conditions are compared
between samples alike in them. {doc}`Samples <23_analysis_mode_samples>` shows
which fields set the samples apart.

- A field holds **one value in all of a sample's cells**. What is known to differ
  within a sample is not offered: the axes of an embedding, what Compute wrote for each
  cell, and a field already read that does. One not read yet is offered, and where it
  differs it stops the run, which names the sample.
- Each field costs samples. A run with too few left for its fields, or with a
  field that goes with the condition so closely that nothing can tell the two
  apart (every treated sample from one site), says so and tests nothing: take
  the field out.
- A field that says nothing more than the others is left out, and a sample
  without a value of a field is left out of the test and the means; the
  result's **(i)** names both under `Left out`.
- The table gains the change with those fields taken out, beside the plain
  ratio of the means: **Adjusted log2 odds** (centered log-ratio: **Adjusted
  log2 ratio**). The p-value is of this change.
- **Ranks** adjust for nothing: with a field chosen, that test cannot be picked.
- A number adjusted for is not one followed: adjusting for age takes age out of a
  comparison; age as the **Condition** asks what changes with it.

### Paired samples

When the same samples (donors) have cells in several conditions — one
fetus's liver and bone marrow, a patient before treatment and at two visits after it — each donor
has its own composition, and the conditions are better compared within donors.
**Pair samples** (in **More options → Test**, off by default) does that, and a
result that could have been paired says so (**Pairs not used**):

| Test | Paired test of the values per sample |
|---|---|
| Logit proportions | the moderated t of the condition in `~ sample + condition`; of more than two, that of each condition over the **Reference**, and the moderated F of them all |
| Centered log-ratio | the same |
| Ranks of proportions | of two conditions, Wilcoxon signed-rank, as R 4.6's `wilcox.test(paired = TRUE)`: exact below 50 pairs, ties and zero differences included, else normal with tie and continuity corrections |

- A sample with cells in both conditions is a pair (of more than two, one in at least
  two of them); a sample in one condition only is left out of the test. A cell type whose cells are all in samples left
  out has none in the pairs: it is not tested, for the reason above, and the
  table reads `No cells in the pairs` for it (its cells show in the samples'
  own proportion columns). The mean proportions and their log2 ratio are over
  the pairs too, as the test reads them: over every sample, a donor with two
  liver cells and no marrow could turn a ratio against what all six pairs
  showed.
- Each cell type is tested over the **pairs holding any of its cells** (in any
  of their conditions). In a pair with none on both sides, the type's two values are
  the two samples' sizes alone, so their difference is the size ratio of the
  donor's two samples: the same sign for every donor whose liver gave more
  cells than its spleen, which a paired test would read as a change of a type
  that is not there. The signed-rank test leaves it out as the t-tests do. A type with cells in fewer than
  **3 pairs** is not tested: the table reads `Cells in 2 pairs of 7`, the
  result line's **(i)** has a `N types in too few pairs` row, and the type stays out of
  the multiple-testing correction (it still counts in the centered log-ratio's
  mean and the pseudo-proportions, as a type with cells).
- At least 3 pairs are needed. **Ranks** pair exactly two conditions: when the field
  has more, choose another test, or the cells of two (a highlight page holding
  both: **Cells → Liver + BM**), else the run says so.
- Paired or not, the result says how many samples are in both conditions, or in two
  or more of several (the expanded view’s **Samples in both conditions**; `about.pairing` for an agent:
  `unpaired; 6 samples of donor are in both conditions: paired: true tests them
  paired`). Paired, it also says how many samples have one condition only: the
  bars show them, and the test and the means leave them out.

A number measured several times in each sample is paired too:
[above](#follow-a-number).

The paired model is held to propeller's with the sample in its design, along a
number to limma's, the signed-rank test to R.

---

(composition-without-a-type)=
## A type that moves the others

A sample's proportions sum to 100%. Where NK cells become six times as many, the
proportion of every other type falls, though none of their cells left, and the test calls
some of them: rightly so for the proportions, wrongly for the cells.

A result in which that happened says so behind its **(i)**, `Shares sum to 100%`: which
type rose or fell, and for which of the types called no difference is found **among the
other cells alone**. **Test without NK cells** beside it runs Composition again without that type
(**Only these cell types**): the proportions are then of the other cells, and what still
differs there changed by itself. Where two types changed much, both are left out at once.
The result without them says whose proportions it has, and does not ask again. With few
samples a type that did change a little by itself can be among those named: its own
change is in that result's table.

The centered log-ratio is no way around this with few cell types. It reads each type
against the average of all of them, and one type that changes much moves that average, and
with it every other type. In made studies of four pairs of samples and nine types where one common type
became six times as many, the test of proportions called all eight unchanged types, the
centered log-ratio two of them, and the test without that type one in every nine studies. With
twenty types the centered log-ratio calls few
({ref}`the whole table <one-type-moves-the-others>`).

---

## Without samples

With a condition but no samples field, the cells are the only replicates.
Composition then runs a χ² test of cell type × condition and, for each type, a
χ² test of that type against all others across the conditions (Fisher’s exact
test for a 2 × 2 table with an expected count below 5, two-sided as R's
`fisher.test`; Yates’s correction on a 2 × 2 χ², as
`scipy.stats.chi2_contingency` and R's `chisq.test`). These are the Detailed
view's tests too, from one kernel, so one table gets one answer in both.

Treating cells as replicates ignores how much samples differ from one another,
so these p-values overstate the evidence. The result's line is amber, and its
**(i)** has a `Cells as replicates` row; choose a samples field whenever the
data has one.

---

## Display

Under **More options → Display** (these redraw the result without counting
again):

- **Bars per**: one bar per sample (above the name of its condition, the
  conditions in the order of their legend, a line between two) or one bar per
  condition. Along a number the samples stand in its order, each above its
  value. A name longer than its bars are wide runs down and may be cut;
  hover a bar for its condition and its sample in full.
- **Cell type order**: as in the legend ({ref}`the-order-of-categories`), most abundant first, or largest change
  (smallest adjusted p) first, which needs a test: **Samples** and **Condition**.
- **Show**: proportions or cell counts.

---

## Results and export

- **Sidebar**: the stacked bars (along a number, a cell type's samples over it), and
  one line under Run: with a test, how many
  types differ (adj. p ≤ 0.05) and the samples of each condition (`2 of 46 types
  differ · 6 vs 4 samples`, or `· 6 pairs`; along a number `2 of 46 types change · 17
  samples`), else the types and cells counted. Its
  **(i)** says what was compared and what limits the test.
- **Expanded view** (**Expand**): the stacked bars or, with samples, **Per sample** — one
  point per sample and type over a box per condition, with `*` (adj. p ≤ 0.05),
  `**` (≤ 0.01) and `***` (≤ 0.001) above the types, or with a **Reference** above
  each condition's box. Along a number, **Per sample** is the samples over it. The summary lists the
  cells, types, samples, conditions and test; the table lists per type the log2
  ratio of the other condition’s mean over the reference’s (the line over the table
  names them, `log2 ratio: M over F`) and the adjusted p, then the mean proportion
  in each condition, the statistic and p, sorted by the heading you press. The statistic goes the same way as the ratio: a t over
  0, and an odds ratio over 1, is less in the reference. A type with no
  cells in the reference has the ratio ∞, and one with none in the other condition
  -∞; it is tested as the others are.
- **CSV** (in the expanded view) downloads the results when
  there is a condition, one row per cell type, the most significant first: the
  table an agent reads (`analysis_result`) whole — `cell_type`, `cells`,
  `proportion` (pooled), `mean_proportion_<condition>` per condition,
  `ratio_<condition>_over_<reference>` and `log2_ratio_<condition>_over_<reference>` (two conditions: how many times the
  reference's mean the other's is, and its log2), `test`, `p_value`, `p_adjusted` and `proportion_<sample>` per
  sample (or condition) — with `statistic`, `n_samples_<condition>` (the
  samples tested, which that condition's mean is over) and, for a paired test, `n_pairs`
  (the pairs holding the type's cells, which its test took). An endless ratio is
  written `Inf` or `-Inf`. Of two conditions tested by the linear model it has
  `model_log2_difference_<condition>_over_<reference>` too: the change the model finds,
  what it adjusts for taken out. With a **Reference** among more than two, each
  other condition has these three, and `test_`, `statistic_`, `p_value_` and
  `p_adjusted_<condition>_over_<reference>`; the test of them all at once is then named so:
  `test_any`, `statistic_any`, `p_value_any`, `p_adjusted_any`. Along a number it has one
  `mean_proportion` and one `n_samples`, and the change, `model_log2_difference_per_1_of_<number>`.
  Without a condition it downloads the counts.
- **Counts CSV** (under the summary) downloads the counts:
  `cell_type` and one column of cell counts per sample (or condition), ready
  for propeller, scCODA or any other tool. Along a number, **Points CSV** beside it
  downloads each sample's number, share and cells for every cell type, with the
  test's line there (`…, points.csv`).

```{figure} ../../../_static/screenshots/analysis/composition-expanded.png
:alt: The expanded Composition view on the Kanemaru heart sample: the stacked bars per sample by sex, the options beside them, and the table of each cell type's proportions and test result.
:width: 1440px

The same result expanded: the cell-type legend above the stacked bars, the
summary (cells, cell types, samples, conditions, test, multiple testing) with
**Counts CSV**, and per cell type the mean proportion in each condition, the
log2 ratio and the statistic.
```

Sessions save the options and the shown result.

---

## Options and defaults

<!-- options:composition -->
| Label | Default |
|---|---|
| Cell types | The coloring field when it is not named like a sample, else the best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Samples | The other field named most like a donor, patient, sample, library or batch, in that order; else None |
| Condition | None |
| Compare as | Groups |
| Reference | Of two groups the one named like a control, else the first listed; of more, none |
| Adjust for | None |
| Cells | Automatic: the visible cells while the view hides any, else every open cell |
| Only these cell types | All |
| Test | Logit proportions (propeller) |
| Pair samples | Off |
| Multiple testing | BH |
| Bars per | Sample |
| Cell type order | As in the legend |
| Show | Proportions |
<!-- /options:composition -->

---

## Limits and edge cases

- A cell type the test cannot say anything of has no p-value (**—**), and the
  result's **(i)** says why: it is the only type there is, every sample of a
  condition has the same share of it (paired: every pair the same difference), or
  the samples tested hold no cell of it. It is not counted among the types that
  differ or do not, nor in the multiple-testing correction. A run with no cell to
  count, or too few pairs, ends with that on its card.

- On a subsample, the result says how the open cells were chosen
  ({doc}`../b_data_loading/21_subsampled_loading`). Composition does not run
  when the open cells are stratified by the cell-type field at unequal shares
  (balanced, or with a minimum per category): the proportions would be the
  subsample's design, not the data's. Open every cell, or a uniform or
  proportional subsample.

- Composition compares proportions, which are linked: when one type grows the
  others shrink. A significant change in one type can be the reflection of a
  change in another, which the result says where it can tell
  ([above](#a-type-that-moves-the-others)). Where many types change at once, nothing in
  the proportions says which of them did: that takes counts per volume or per gram of tissue.
- Sizes of clones (`clone_size` cut into ranges, or a program's `cloneSize`) are no cell types: the more
  cells of a sample are read, the more of its clones look large. The result says so; ask
  {doc}`Clones <26_analysis_mode_clones>` instead.
- Cell types named by a vote in computed clusters
  ({ref}`Majority voting <compute-celltypist>`, or names given to clusters)
  move a little with the clustering. Before relying on a small difference, cluster with
  another seed or resolution, vote again and run this again.
- Composition compares whole cell types. Where within a type the cells change
  is Condition enrichment's question (Milo, in Compute › Conditions:
  {ref}`compute-condition-enrichment`). Bayesian models (scCODA) are not in the
  web app; export the counts to run them.
