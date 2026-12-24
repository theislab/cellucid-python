# Analysis mode: Differential expression (DE)

**Audience:** computational users + wet lab scientists doing marker discovery  
**Time:** 25–60 minutes  
**What you’ll learn:**
- What DE in Cellucid compares: **two groups of cells** (pages, or categories of a field), **several groups** at once,
  or the change with **a number** such as age; in every cell, or in each cell type by itself
- How to take the donor, the sex or the batch out of a comparison, and when to test across samples
- The exact statistics used (Wilcoxon rank-sum or Welch’s t-test, in scanpy’s and SciPy’s conventions)
- How log2 fold change is computed (with `log1p` undone), and what the change is where the values may be logged
- How to read the volcano plot and the gene table without common mistakes
- How Cellucid sizes a run by itself

**Prerequisites:**
- A dataset loaded
- **Gene expression available** (var / genes)
- Two highlight pages, or a field to take the groups or the number from

---

## What DE is for (in Cellucid)

Differential expression (DE) answers:

> “Which genes differ between Group A and Group B?”

Common uses:
- validate that a selected group has the expected marker genes,
- compare a condition against another inside one cell type (disease against healthy),
- generate a first-pass marker list for follow-up analysis.

Two kinds of test answer it:

- **Cells as observations** (the default): fast, on any two groups, and what scanpy's `rank_genes_groups` does.
  Cells of one donor are alike, so with many cells small differences look certain
  (see {doc}`01_analysis_mental_model`). Use it to describe a group of cells.
- **Samples as observations** (**Replicates**: a pseudobulk test with limma or edgeR): the test to trust for a claim about
  conditions. It alone can compare [several groups](#several-groups), follow
  [a number](#a-number-as-the-condition), [adjust for](#adjust-for-other-fields) sex, batch or age, pair the samples of
  one donor, and run [in every cell type](#each-category-of-a-field) at once.

It fits one linear model: main effects, one level of samples. Interactions (does the
effect of a treatment differ between the sexes?), splines and several random effects
are for limma, edgeR or DESeq2 on the exported counts.

---

## The form

Open **Analysis → Differential expression**. The essentials are always shown;
everything else is under **More options**, in collapsed groups whose headers
count what you changed from the defaults (see {doc}`02_analysis_ui_overview`).

| Where | Options |
| --- | --- |
| Essentials | **Compare** (Pages / Categories / Several groups / A number) with its groups, **Reference** or number, **Swap A and B**, **Replicates**, **Adjust for** |
| More options → Cells | **Within**, **Min cells per group** |
| More options → Test | **Min cells per sample**, **Filter by expression**, **Pair samples**, **Smallest change tested**, **Method**, **Wilcoxon p-values**, **Multiple testing**, **Expression matrix**, **Fold change from** |
| More options → Filters | **Max adjusted p**, **Min \|log2FC\|**, **Min % expressing in any group**, the gene filters |
| More options → Volcano plot | **Strongest genes to name**, **Always name**, **Fold change axis to ±** |
| More options → Enough donors? | **Plot for more donors**, **Fold change to find**, **Found at p below** |

Nothing runs until you press **Run**. When the groups cannot be compared, Run is
disabled and the line above it says why (see
[When Run is disabled](#when-run-is-disabled)). Changing a filter or an option
of the volcano after a run redraws the volcano at once; changing anything else marks the result
**Out of date** until you run again.

### Defaults

<!-- options:differential -->
| Label | Default |
|---|---|
| Compare | Pages when two pages hold cells, else Categories |
| Group A | The first page that is not Group B, or the only one |
| Group B | The page named like a control, else the first, or the rest of the only one |
| Field | The coloring field when it is not named like a sample, else the best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Group A | None |
| Group B | None |
| Groups | All |
| Reference | Of two groups the one named like a control, else the first listed; of more, none |
| Number | None chosen |
| Replicates | None (cells) |
| Adjust for | None |
| Within | Automatic: the visible cells while the view hides any, else every open cell |
| Within field | The best field named like a cell type, annotation, lineage or cluster, else the first not named like a sample |
| Response in | None chosen |
| Less that in | None chosen |
| Within categories | All |
| Min cells per group | 10 |
| Test | limma-trend |
| Min cells per sample | 10 |
| Filter by expression | On |
| Pair samples | Off |
| Keep unpaired samples | Off |
| Smallest change tested | 0 |
| Method | Wilcoxon rank-sum |
| Wilcoxon p-values | Normal (scanpy) |
| Multiple testing | BH |
| Expression matrix | Automatic: the counts of the file where each sample is an observation, else the mapped matrix |
| Fold change from | Automatic |
| Max adjusted p | 0.05 |
| Min \|log2FC\| | 1 |
| Min % expressing in any group | 0 |
| Exclude genes | None |
| Exclude pattern | None |
| Only genes in | All genes |
| Gene list | None chosen yet |
| Strongest genes to name | 15 |
| Always name | None |
| Fold change axis to ± | 0 (as the genes past the filters need) |
| Plot for more donors | Off |
| Fold change to find | 2 |
| Found at p below | 0.001 |
<!-- /options:differential -->

---

## Groups: pages or categories

**Compare** says what is asked: the difference between two groups (**Pages** or
**Categories**), what [several groups](#several-groups) do beside healthy or among themselves,
or the change with [a number](#a-number-as-the-condition).

**Compare → Pages.** Group A and Group B are highlight pages, or a derived
**Rest of \<page\>** (every cell not in that page), which gives one-vs-rest DE
without building a background page. Pages with no cells are not offered, and
the form opens on **Categories** while fewer than two pages hold cells (with
nothing highlighted, only **Rest of Page 1** does). Until you choose the pages or
run, the two groups follow what you highlight: one page against the rest of it,
then the second page against the first, the reference. A page you delete leaves its group at **Choose…**; no
other page takes its place.

**Compare → Categories.** Choose a **Field**, then the categories that make up
Group A and those that make up Group B, each in a searchable checklist with its
cell count. Several categories in one group are pooled: Group A can be
`Disease` and Group B `Healthy`, or Group A three clusters and Group B two
others. A category cannot be in both groups: Group B's checklist lists the
categories Group A has not chosen, and **All** of them is **The rest**, every
cell of another category (a cell without one is in neither group), which the button, the result (`… vs rest`) and the
history step say: one group against the rest, as Marker genes tests each
group. Where the rest is one category, the button and the result call it by its name: `disease vs control`.
The count beside a category is of the cells the run would test: those of **Within**.

(which-group-is-the-reference)=
**Group B is the reference.** Every comparison of two in Cellucid is said and signed one way,
`after against before`: a score, a fold change or a statistic above 0 is more after. Here the
reference is Group B; in [Several groups](#several-groups) and
{doc}`Composition <12_analysis_mode_composition>` it is the **Reference**.

Where you have chosen none, Cellucid takes the group whose name says it is what the other is
compared with, and the form shows which (`Automatic: before`). The names it knows, the best first:

1. a control: `control`, `ctrl`, `non-targeting`, `NTC`, `safe-targeting`;
2. nothing done: `untreated`, `unstimulated`, `no treatment`, `vehicle`, `DMSO`, `placebo`, `mock`, `sham`, `PBS`;
3. a gene no cell needs, as screens target one (`AAVS1`, `LacZ`), then the wild type (`WT`);
4. `healthy`, `normal`, `uninfected`, `unaffected`, `non-diseased`, then `non-inflamed`, `non-lesional`, `NAT`;
5. `before`, `baseline`, `pre`; or the earliest, where every category of the field is a time (`day 0`, `6hr`).

Case and spelling do not matter (`Non-Targeting`, `nontargeting`), and the word may stand among others
(`Normal adjacent tissue`), but a part of a word says nothing (`abnormal`). Where two groups match equally well
(`healthy control`, `treated control`), or none does, it is the first of the two as they are listed: the first page, or the
first category in the field's legend. **An order you made by hand** in the legend is yours
({ref}`the-order-of-categories`): its first category is the reference, whatever the names say. A result, its
table and its step in the history name the reference it was made with, and the step applied again takes the same.

**Swap A and B** exchanges the two groups. The sign of every fold change flips
with it. Swapped, the rest becomes Group A by its categories, and Group A's
categories Group B.

### Several groups

**Compare → Several groups** takes a **Field** and its **Groups**, every category
or the ones you pick: healthy and three infections, the stages of development, five regions.
All their samples are fit in one model, which answers two questions.

**How does each differ from one of them?** Choose that one under **Reference**: healthy, untreated, the first
day. Every other group is then compared with it by itself and has its own change and p-value for every gene. The result
opens on **Every comparison**: how many genes rise and fall in each, as bars, and in the expanded view a row a
comparison with its samples and its strongest gene. Click one, or choose it under **Show**, for its volcano and its
genes: `Salmonella over Control`, red where the gene is higher after Salmonella. Several groups in one model find more
than as many runs of two, since every sample says how much samples of these cells differ. (limma's `topTable(coef = )` of
that group's column, or edgeR's `glmQLFTest(coef = )`.)

**Does any of them differ?** One test asks whether a gene's expression is the same in all the groups (an F over them),
and gives one p-value. It is all there is with **Reference** at None, as it is for three groups or more until you choose
one. With a reference it stands beside the comparisons:
as **p, any** in their tables and as **Any difference** under **Show**. It has no direction, so a gene is **Differs** or it
does not. The change shown is that from the group lowest in the model to the one highest, and the table names both
(**Highest**, **Lowest**). Two groups are one comparison, with the p-values of **Categories**, and open on its volcano: one of them is
the reference (`Automatic: before`, {ref}`by its name <which-group-is-the-reference>`), unless you choose the other.

The adjusted p-values are corrected **within each comparison**, as limma, edgeR and DESeq2 give them: a table can be checked
against theirs, and what one infection shows does not change when another is added to the data. The price is that every
comparison brings its own chance finds. When nothing differs, about 1 result in 10 with 2 comparisons still shows a
change, 1 in 5 with 4, and 1 in 3 with 8. From 4 comparisons on the line above Run and the result say so. **p, any**
does not grow with the number of comparisons: a gene that passes both is the safer find.

- The reference takes part whether **Groups** holds it or not. It needs 2 samples, as every group does; another group
  with fewer is left out and named.
- With [**Each category of a field**](#each-category-of-a-field) every group is compared with the reference in every cell type, in one run.
- [Paired samples](#paired-samples), **Adjust for** and **Smallest change tested** apply to each comparison as they do to two groups.

### A number as the condition

**Compare → A number** takes a number of the samples: age, dose, days since an
infection, a score of the disease. Each gene is asked whether it rises or falls with
the number, in a straight line (of log2-CPM, for counts), and the change shown is that
**for one more of the number**. A gene whose log2 fold change is 0.02 for one more year of age changes by
0.6, or 1.5-fold, over thirty years. Since that size depends on the number's unit, there is no
**Min |log2FC|** here; the volcano's x-axis says `per 1 of age`.

- An age written in labels (*82-year-old stage*) is read by *Take it from
  development_stage…* under **Number**; one you have in a list, by *Add facts from
  a table…* ({ref}`add-facts-from-a-table`).
- **One value a sample:** a number is the same in all cells of a sample; else Run says in which sample it differs.
- **The same donors at several values:** days after a vaccination are often measured in each donor again and again.
  Choose the donor as **Replicates** and turn on **Pair samples**, which follows the number
  [within each donor](#a-number-measured-several-times-in-each-donor).
- A number that changes from one cell to the next, such as genes per cell, is none of the samples, and is refused.
- A sample without a value is left out, and the result says how many were.
- A gene that rises and then falls has no straight line. Make the number a category
  (young, middle, old) and compare them as **Several groups**.

### Within: compare inside some cells

**Within** (More options → Cells) keeps the groups inside a set of cells:

- **Automatic** (default): the visible cells while the view hides any, else
  every cell ({ref}`which cells a run takes <which-cells-a-run-takes>`; the line
  above Run says how many);
- **All open cells**, **Visible cells** (what the current filters show), or any page;
- **Categories of a field**: choose a **Within field** and **Within
  categories**, for example `cell_type` = `T cell`, to compare disease against
  healthy inside T cells only;
  while the view hides cells, a page or some categories are {ref}`the visible
  cells of them <a-page-while-cells-are-hidden>`;
- **Each category of a field**: tests in every one of those categories by itself, in one run
  ([below](#each-category-of-a-field));
- **One category against another**: tests which genes change more in one of them than in
  another ([below](#one-category-against-another)).

Groups are always made of page membership or category labels; filters matter
only through **Within**. See
{doc}`01_analysis_mental_model` for visibility versus membership.

### Each category of a field

A condition rarely changes every cell type alike, and comparing it in all cells
together mostly finds which cell types it made more or fewer. **Within → Each category of a field**
runs the same comparison in each cell type by itself: one reading of the matrix, one
model a cell type. It needs **Replicates**.

The result opens on every category: how many genes of each rise and fall, as bars, and in the
expanded view a row a category with its samples, its genes tested and the strongest one. Click a
category, or choose it under **Show**, for its own volcano and genes; they are the same numbers as a run
within that category alone. A category that cannot be tested, with fewer than 2 samples of a group for example, says why in
its row and stops nothing. Of [several groups with a reference](#several-groups) the rows are the comparisons of every
category, and **Show** and **Within** choose one: `Salmonella over Control` in `Enterocyte`.

Adjusted p-values are corrected within each category (and each comparison of it), as most papers report them. The CSV holds
all of them in one table, the category in the first column, and beside `pvals_adj` a second
correction over the tests of all categories, `pvals_adj_all`. Enrichment run on such a result
has a column a category, or one a comparison of each.

To read a few genes in every category at once, name them to an agent, or call
`viewer.analysis_result(analysis="differential", genes=["ISG15", "CXCL10"]).result()` in Python and
`cellucid_analysis_result(viewer, "differential", genes = c("ISG15", "CXCL10"))` in R: a row a gene and category with its
fold change, p and both adjusted p, or why the gene was not tested there. **A gene without a
test is not a gene without a change:** it may have too few counts in that category's samples to be
tested, and more genes are tested, and found, where there are more cells.

### One category against another

Two lists of genes, one for monocytes and one for T cells, do not say how the two respond differently. A gene
in one list and not in the other may only have been missed there, for want of cells or of counts.
**Within → One category against another** tests the difference itself: the change in **Response in**, less that
in **Less that in**, two categories of **Within field**. It takes two groups or a number, and needs
**Replicates** and raw counts.

The change shown is a difference of two log2 fold changes. The table and the CSV have the change in each category beside it,
and pointing at a gene in the volcano shows them. A gene that rises 300-fold in monocytes and 30-fold in T cells is
significant in both lists, and differs by 3.3. The change in each category is that of its own samples, by the same
model of counts.

**How donors are compared** follows from the samples each gave, before any gene is read:

- a donor with a sample in both groups of both categories is compared with itself: its own level in each category and its
  own strength of response are taken out;
- a donor with several of the four, such as a patient (one group) with both cell types, has a level of its own;
- a donor with a single sample says nothing beside those, and is left out. The result names it;
- where that leaves too few, every sample stands by itself.

The line over Run says how many donors take part and at most how long the run takes, or what their number leaves in doubt. The result's **(i)**
says how they were compared, and the statistics hold the model.

**More genes may differ than it finds, and with few donors more of those it finds are wrong.** A difference of two changes
carries the error of both. In simulated data of donors with all four samples, a tenth of the genes differing twofold, at an
adjusted p of 0.05, where 5 % of the genes found should be wrong:

| Donors | Of the genes that differ, found | Of those found, wrong | Where donors also differ in the difference itself, wrong |
| --- | --- | --- | --- |
| 2 | 7 % | 25 to 30 % | 43 % |
| 3 | 6 % | 16 to 19 % | 29 % |
| 4 | 30 % | 7 to 8 % | 20 % |
| 5 | 51 % | 6 to 7 % | 22 % |
| 6 | 66 % | 5 to 6 % | 15 % |
| 8 | 80 % | 5 % | 11 % |

In the last column donors respond so unlike each other that nearly nothing is found (under 4 % of the genes that differ).
Below 6 donors the line over Run says how many of the genes found may be wrong, as "3 donors: 1 in 5 genes found may be
wrong", and the result says it again: take such genes as candidates. Donors that are each in one group find less (4 a group 38 %, 6 a group 71 %), and
nearly nothing where their level differs by category. Where no donor can be told (each sample is one of its own), next to nothing is found among twofold
differences, and many of the few genes named are wrong. A gene with almost no counts in one group is rarely found either: its fold change could be
almost anything.

**Why only the quasi-likelihood.** limma-trend is not offered here, though it is faster. It tests log-CPM, which holds a small prior count: the same
change is a smaller one where a gene is low. Two kinds of cells express most genes at different levels, so where
nothing differs limma-trend would name genes as responding differently. edgeR's quasi-likelihood takes the
counts as they are ({ref}`the numbers <analysis-responses-measured>`). For the same reason a matrix without counts cannot answer
this, and Run says so: choose a matrix of raw counts under **Expression matrix**.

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

The line's **(i)** and Run's tooltip say the whole of it, with the names and numbers.

| Line above Run | Meaning |
| --- | --- |
| `Highlight cells, or compare Categories` | Only one page holds cells (nothing is highlighted yet): highlight cells in **Highlighting** to make a second page, or compare categories of a field. |
| `Choose two pages` | A page group is empty in the form. |
| `Group A and Group B are the same page` | Choose another page for one side. |
| `Choose Group A and Group B` | One side has no category (or Group A holds every category, leaving no rest). |
| `A category is in both groups` | Take it out of one side. |
| `The pages share N cells` | The pages overlap; a cell can be on one side only. |
| `Too few cells` | Each group needs at least 2: no test says anything about one cell. The message names the group that is short and how many it has among the cells compared: a view that shows one condition holds no cell of the other. |
| `Reading the field…` | The field is still being read. |
| `Too few samples` | With **Replicates**, a side, or the **Reference** of several groups, has fewer than 2 samples with **Min cells per sample** or more; too few samples hold a value of the number, which is followed over at least 3; or too many fields, or categories, are adjusted for, and the model has nothing left to judge by. |
| `Too few pairs` | **Pair samples** is on and fewer than 2 samples have cells in both groups, in two of **Several groups**, or at two values of the number ([Paired samples](#paired-samples)). |
| `Too few groups` | Of **Several groups**, fewer than 2 hold 2 samples each. |
| `Too few samples read` (or `pairs`, `groups`, `cells`) | The open cells hold enough, and those genes are read for do not: read genes for more cells ({ref}`samples and groups that are not read <samples-and-groups-not-read>`). |
| `Choose Replicates` | Several groups, a number, each category of a field and one category against another are tested across samples only. |
| `Choose Response in and Less that in` | **One category against another** has no category yet on one of its two sides. |
| `Choose two categories` | Both sides are the same category. |
| `Compare two groups or a number` | **Several groups** have no single change to compare between two categories. |
| `This needs raw counts` | **One category against another** is a test of counts, and the expression matrix holds none. |
| `Within field must differ from Field` | **Within** names the field whose groups are compared: inside one of its categories there is nothing to compare. |
| `No category can be tested` | Not one category of **Within field** has enough samples; the reason is the first one's. |
| `It differs within a sample` | A field of **Adjust for** changes inside a sample: take it out. Or the number has several values in one: **Pair samples** follows it within each. |
| `Not a number of the samples` | The number changes from one cell to the next. |
| `Cannot be told apart` | A field of **Adjust for** says which group a sample is in: every patient was in one batch, every control in another. No model can tell the two apart. Or, with **Pair samples**, the number is one value in all of each donor's cells (age): there is nothing to follow within them. |
| `One number in every sample` | The number is the same in all of them, so there is nothing to follow. |

---

## Statistics (exact implementation)

The test options (More options → Test) follow scanpy’s `rank_genes_groups`, so a
Cellucid result can be compared with one computed in Python column for column.

### Method

- **Wilcoxon rank-sum** (default). The score is the z of the rank sum,
  `(R − n(N+1)/2) / sqrt(n·m·(N+1)/12 · f)` — scanpy’s `scores` — where `n` and
  `m` are the group sizes, `N = n + m` and `f = 1 − Σ(t³ − t)/(N³ − N)` the tie
  factor. With the **Exact** p-value the score is the z that has that p-value
  ([Wilcoxon p-values](#wilcoxon-p-values)). **AUROC** is `U / (n·m)`: the chance
  that a random cell of Group A ranks above a random cell of Group B.
- **t-test (Welch)**. The score is Welch’s t; means and variances are the exact
  sample moments of each group.
- **t-test, overestimated variance**. Welch’s t with Group B’s variance divided
  by Group A’s size instead of its own (scanpy’s `t-test_overestim_var`).

### Replicates (pseudobulk)

**Replicates → None (cells)** (default) treats every cell as an observation, as
scanpy’s `rank_genes_groups` does. Cells of one donor or sample are not
independent, so with many cells a cell-level test calls even small differences
significant; where the file names the donors, the result
[says so](#cells-of-several-donors). Choose a **sample field** instead and the run is a **pseudobulk**
fit — by default the limma-trend pipeline of the limma user’s guide, as pseudobulk
benchmarks recommend, or [edgeR's quasi-likelihood](#which-test-of-the-samples) (**Test**; Law et al. 2014, *Genome Biol* 15:R29; Crowell et al.
2020, *Nat Commun* 11:6077; Squair et al. 2021, *Nat Commun* 12:5692):

- each sample’s cells of Group A form one observation, and its cells of Group B
  another (a sample with cells on both sides gives one to each); cells with no
  sample are left out;
- a sample with fewer of a group’s cells than **Min cells per sample** (10 by
  default) is left out of that side: every observation weighs the same in the
  fit, and a handful of cells is mostly noise. The result says how many were (a
  `small samples left out` row in its line's **(i)**, and **Samples left out**
  in the expanded view). It is counted on every open cell: a sample with enough
  cells of which too few are read is told apart, `2 of 4 vs 10 of 14 samples`
  ({ref}`samples and groups that are not read <samples-and-groups-not-read>`);
- the matrix read is the file's **counts**, also where the views show another (a
  CELLxGENE file maps the log values of `X` and keeps the counts in `raw`): see
  [Expression matrix](#de-expression-matrix). The mean of a donor's log values is
  no measure of the donor: it gives another fold change, and other genes;
- **every gene of the matrix** is summed per sample, in one pass over each gene’s
  non-zero entries, from the **raw stored values** — whatever the expression
  transform of the Data mapping: normalizing cells before summing them would be
  wrong. The normalization and the variance moderation below take every gene
  (every gene the expression filter keeps), so a run asked for a few genes
  still reads them all, and reports the ones asked for;
- **the expression filter** (**Filter by expression**, on by default; a
  matrix of counts only; for any other its switch is off and says *Needs
  counts*): as the edgeR and limma user’s guides and Best
  Practices’ DE chapter filter before the fit, only the genes
  `edgeR::filterByExpr(y, design)` keeps are tested — a CPM
  (`counts × 10⁶ / library size`, on the library sizes below) of at least
  `10 / median library size × 10⁶` in at least the smallest group’s worth of
  samples (1 / the design’s largest leverage: the smaller group’s samples for
  `~ group`, fewer for the paired design; above 10, eased as edgeR eases it), and
  15 counts over the samples. The others are reported untested (`Left out by
  the expression filter (edgeR filterByExpr)`); library sizes from summed counts
  are then those of the genes kept (`y[keep, , keep.lib.sizes = FALSE]`), stored
  totals stay (they are the whole transcriptome’s), and TMM takes the genes kept.
  The expanded view’s **Expression filter** row (`about.expression_filter`) says
  how many genes were kept and the cut. Off, every gene with a count is fit;
- **a matrix of counts** (the Data mapping’s counts flag): each sample’s summed
  counts are normalized as edgeR normalizes bulk samples. Library sizes are the
  sum of the sample’s cells’ stored totals of the mapped matrix (the obs column
  `uns['cellucid']['totalCounts']` names, `obs['total_counts']` as `prepare()`
  writes it, else a column named like a total of the modality shown that agrees
  with the matrix: `n_counts`, `nCount_RNA`;
  [Expression values](../b_data_loading/13_data_mapping.md#expression-values)),
  read as one column and never by a pass over the genes; for another matrix (`layers['counts']` or `raw` while `X` is mapped),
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
  samples left out** in the expanded view) counts the genes. Of counts, a sample
  is missing too for a gene that only some of its cells have a value of (cells of
  two joined datasets), whatever the minimum: that sum is of fewer cells than the
  library size is. With no stored totals such cells have no library size, and the
  comparison is refused: give the file each cell’s own total (`total_counts`);
- a gene no cell of the compared samples expresses (no value above 0) has
  nothing to fit: it is left out of the fit and of the prior below — the minimal
  expression filter of an edgeR/limma pipeline — and reported untested;
- each gene is fit with **limma**: `lmFit` of `~ group` (paired: `~ donor +
  group`, [below](#paired-samples); with the fields of [Adjust for](#adjust-for-other-fields) before the group) on its observed samples, then **empirical-Bayes moderation**,
  `eBayes(fit, trend = TRUE)`: the prior degrees of freedom `d0` and the prior
  variance `s0²` (a natural-spline trend of each gene’s mean log-CPM) are
  estimated from every expressed gene, each gene’s variance is shrunk to
  `(d·s² + d0·s0²) / (d + d0)`, and the score is the moderated t of the group
  coefficient on `d + d0` degrees of freedom (p two-sided). limma’s own edge
  cases hold: a gene with no residual degrees of freedom (one sample a side)
  takes the prior variance alone; variances that spread no more than chance give
  an infinite `d0` (every gene’s variance the prior’s); fewer than three genes
  are not moderated. Where the samples of a group are alike in every gene (a
  matrix of one value), there is no variance to test against and the run ends
  with *No gene varies by sample*: the differences left are the rounding of the
  means, and a p-value of them would be 0 or anything else. When some genes have fewer observed samples than others,
  limma ≥ 3.61 would estimate the prior with `fitFDistUnequalDF1` and a loess
  trend; Cellucid keeps limma’s `fitFDist` for every fit (which takes unequal
  degrees of freedom as they are) — identical to limma whenever every sample is
  measured for every gene;
- `log2FC` is the group coefficient: of log2-CPM for counts (A − B; paired,
  within donors; with other fields in the model, between samples alike in them), else **Fold change from** on the mean of the per-sample means;
  of any difference and of a number, the model's own change also for a matrix that is not counts, named `Difference`;
  `% A` / `% B` are the share of the cells with a value that are above 0, over the
  group’s samples the gene was tested on: a donor left out of the pairs, or a
  sample without a value of the gene, counts in none of the gene’s numbers.

Each group needs at least 2 samples with **Min cells per sample** of its cells or
more, else Run says so. **Method** and **Wilcoxon p-values** do not apply and are
hidden, **Test** in their place. The expanded view's **Method** reads `Pseudobulk limma`, and it states
the field, the samples on each side, how many samples have cells in both groups,
the values (the raw counts summed, the genes the expression filter kept, where the
library sizes came from, the range of the TMM factors) and the model (design,
`d0`, the range of `s0²`); an agent reads the same as `about.values`,
`about.expression_filter` and `about.model`. Every number — the genes
`filterByExpr` keeps, TMM factors, log-CPM, coefficients, residual and posterior
variances, `d0`, `s0²`, moderated t and p — is held to R’s edgeR 4.10.7 and
limma 3.68.5 at 1e-6
(`cellucid/tests/analysis-pseudobulk-limma.test.mjs`, the reference written by
`cellucid/scripts/generate-pseudobulk-limma-reference.R`).

### Which test of the samples

**Test** (More options → Test; counts only) says what fits the samples' summed counts. Both take the same
samples, filter, library sizes, TMM factors and design, and answer the same questions.

| | **limma-trend** (default) | **edgeR quasi-likelihood** |
| --- | --- | --- |
| What it fits | A linear model of each sample's log-CPM | A negative-binomial model of the counts themselves |
| Samples of unequal depth | One variance for all samples of a gene: too many genes from about 5-fold on | Each sample weighs what its counts tell |
| A gene some sample measured in too few cells | Fit on the other samples | Not tested, and its row says why |
| Smallest change tested | Yes (`treat`) | No |
| Time, once the matrix is read | A second or less for one cell type; 6.6 s for 68 cell types of 560,646 cells | The same again or twice it, on every processor of the machine: 14.5 s for those 68 with 16 processors |

Keep limma-trend, and change to the quasi-likelihood when the result's line says [the depths are
unequal](#samples-of-one-donor-and-samples-of-unequal-depth): its **(i)** has the button. On samples of
about the same depth the two name largely the same genes.

The quasi-likelihood is edgeR 3's, as Milo uses it too:

- **dispersions**: `estimateDisp(y, design)`. Each gene's likelihood over a grid of 21 dispersions,
  adjusted for the model's terms, gives a trend of the dispersion with the mean log-CPM, and each gene is
  fit at the trend's value;
- **fits**: `glmQLFit(y, design, robust = TRUE)` in its edgeR 3 form. A gene's own spread around its fit is its
  quasi-dispersion, moderated by empirical Bayes over every gene; genes that spread far more than the rest are
  moderated less (`robust`);
- **test**: `glmQLFTest` of what is compared. Its F has the tested terms and `d + d0` degrees of freedom. For
  two groups and for a number the score is the root of F with the sign of the change, so genes rank as a t would
  rank them; for any difference it is the F;
- `log2FC` is edgeR's: the coefficient of the fit with a prior count of 0.125, as a log2 fold change. The means
  shown are of log-CPM, as for limma-trend.

Its numbers are held to R's edgeR 4.10.7 (`cellucid/tests/numerics-edger-ql.test.mjs`): for groups without
other terms to 1e-6; with other fields, a number or paired donors in the model, where edgeR stops each fit near its
maximum, a log2 fold change is within 0.0004 of edgeR's and a p-value within 0.00015.

DESeq2 is not offered: it answers the same question from the same counts, and in the benchmarks of tests across samples
(Crowell et al. 2020; Squair et al. 2021) it does about as well as these two.

### Adjust for other fields

**Adjust for** (shown with **Replicates**) adds fields of the samples to the
model: sex, batch, site, age. The comparison is then made between samples alike in them, `~ sex + batch +
group`. A categorical field takes a term for each category but one, a numeric one a term for its value.

- A field must hold **one value in all cells of a sample**. What is known to differ within one is not offered: the
  axes of an embedding, what Compute wrote for each cell, and a field already read that does. One not read yet, such as
  the cell cycle phase of the file, is offered, and refused by its name.
- A sample without a value of a field is left out, and the result says how many were.
- A field that tells the groups apart by itself **cannot be adjusted for**, by any method: if every patient is in
  batch 1 and every control in batch 2, the difference between them is one of the disease and of the batch together. Run
  names the field to take out.
- A field that says nothing the rest of the model does not say already is left out, and the result says so: the
  sex of the donors, when the donors are paired.
- Every term costs samples. Adjust for what is known to matter; with few samples, one or two fields.

The result says what it was adjusted for in its **(i)**, its statistics and to an agent
(`about.adjusted_for`), and the statistics hold the model as R writes it: `~ sex + batch + group`.

### Smallest change tested

With many samples a test finds changes too small to matter. A cut on the fold change afterwards
(**Min |log2FC|**) hides them, but the p-values still answer whether there is any change. **Smallest change tested** (More options → Test; limma-trend of counts only)
asks the right question at once: is the change **larger than this** log2 fold change? It is limma's `treat`
(McCarthy and Smyth 2009, *Bioinformatics* 25:765). 0.26 is a 1.2-fold change and 0.58 a 1.5-fold one;
0 asks for any change. Of **Several groups** it applies to each comparison with the **Reference**; the test of any difference is an F, which has no such test, and stays as it is.

### Enough donors?

A comparison that finds few genes may have few to find, or too few donors to find them. The run has measured how much
your samples differ in every gene, which says what a study of other numbers of such samples would find. The **(i)** of the result line, the
statistics and an agent (`about.enough_donors`) say it in a sentence:

> With 6 vs 4 samples, about 5% of genes that change 2-fold are found (p < 0.001); with 10 a group, about 14%.

**More options → Enough donors? → Plot for more donors** draws it in the volcano's place, from 3 samples a group to four
times today's, with today's marked **now**. **Fold change to find** (2 is twice or half) and **Found at p below** change the question, and
nothing is tested again. Rest on a point for its numbers. The **CSV** stays the table of genes.

- **It is about your next study.** For the genes of this one it says nothing new: a gene that was not found may
  still differ, and one that was found needs no forecast.
- **The p-value is the one before multiple testing.** 0.001 is near what an adjusted p of 0.05 asks when some hundreds of genes
  differ, and more is asked when few do.
- **It says "about".** Where changes were planted in real donors, the forecast was within a few percent of what was found, more often above it than
  below. A pilot of few donors says it less surely than a larger one.
- For two groups with **Replicates**, raw counts and limma-trend, without a **Smallest change tested**. With paired samples it counts pairs.

A gene's test at another number of donors is limma's moderated t with the gene's own variance, which gives the chance to find a change by a
noncentral t; the answer is its mean over the genes tested. A twofold change of a gene with few counts shows as less than twofold in
log-CPM, and such a gene varies more, which are both counted.

### Cells of several donors

Women against men, or patients against controls: each group has its own donors,
and a test of their cells also finds what sets those donors apart. A run with
**Replicates → None (cells)** therefore looks for a field that names the donors
(a donor, patient, individual or subject, by its name, else a sample), and the
**(i)** of its result line says how many each group has: `The cells of F are of 4
donors, those of M of 6 (integration_donor), none of them in both. Cells of one
donor are alike, so counting each cell makes the p-values too small.`

- **No donor in both groups:** the line is amber, and a notification says it once.
- **Some or all donors in both groups:** the **(i)** says how many, and the line
  stays gray: the donors' own levels are on both sides, though the p-values are
  still too small.
- **Use integration_donor** under it sets **Replicates** and runs again, paired
  where every donor is in both groups. Where a group holds one donor only, there
  is no button: no test can tell the groups' difference from that donor's.

The same sentence stands above the tests of
{doc}`Detailed <04_analysis_mode_detailed_analysis>` and
{doc}`Gene signature <07_analysis_mode_gene_signature>`, and, where no donor is in
two groups, behind the result line of {doc}`Marker genes <08_analysis_mode_genes_panel>`.
An agent reads it in `about.cautions`. Donors under any other name are not found.

### Samples of one donor, and samples of unequal depth

Two things in the samples make a pseudobulk's p-values too small. The result
looks for both: its line turns amber and the **(i)** says which, a
notification says it once, and an agent reads the same sentence in
`about.cautions`.

- **Samples of one donor.** Three biopsies of a patient, or two libraries of a
  sample, are not three patients or two samples: their cells are alike, and a
  test that counts each as its own finds differences between donors and calls
  them differences between the groups. Cellucid looks for another field that
  holds one value in every sample and fewer values than there are samples: a
  donor, patient, individual or subject, by its name, or, where **Replicates**
  is a library or a batch, a sample. The row reads `The 12 samples (biopsy)
  are of 4 donors (patient): B1, B2 and B3 are all of P1. … Replicates should be
  patient.`, and **Use patient** under it sets **Replicates** and runs again.
  Where every donor is in both groups the button also pairs them (**Use
  patient, paired**; [below](#paired-samples)), and it is offered for one sample
  a donor and group as well, which is no error but leaves a stronger test
  unused. Of a number that changes within the donors (days), **Use patient, paired** follows it
  within each. Where a group holds one donor only, no choice of samples can help,
  and the row says so. A field under any other name is not found: choose the
  donor yourself. A field of **Adjust for** that differs within a donor is left out of the button's run
  (**Use patient without phase**), and where no run of the donors is possible the row says so.
- **Unequal depth.** A cell type that is rare in one group can leave samples
  of a few hundred molecules there against hundreds of thousands in the other.
  limma-trend takes the samples to be about as deep, and beyond a few fold it
  calls too many genes. From 5-fold between the groups' median library sizes on,
  the row reads `Samples of M hold 294 times fewer molecules than those of F
  (medians 726 and 213,735)`. **Use quasi-likelihood** under it runs again with the
  [test of the counts themselves](#which-test-of-the-samples), which weighs each sample by what it holds. Raising
  **Min cells per sample** leaves the shallowest samples out instead.

### Paired samples

When the same donors gave cells to both groups — the liver and the bone marrow
of one fetus, a tumor and the normal tissue of one patient — a donor’s two
observations are not independent: each donor has its own level. **Pair samples**
(shown with **Replicates**; off by default) blocks by donor. A test that left it off where it applies says
**Pairs not used**, and **Pair them** runs it paired:

- a sample of **Replicates** with an observation in both groups (of [several groups](#several-groups):
  in at least two) is fit; a sample
  in one group only is left out (counted in the result), and so are its units’
  library sizes and TMM factors;
- the model is `~ donor + group`: the donor a blocking factor, so each donor’s
  own level is taken out before the groups are compared, then the
  moderation as above; a gene missing one of a donor’s samples is fit on the
  rest (limma-trend);
- `n_a` and `n_b` are the samples of each group the gene was fit on.

**Donors in one group only.** Where many donors gave cells to one group alone, leaving them out wastes most
of the samples. **Keep unpaired samples** (with **Pair samples**, by limma-trend) fits every sample: the donor is
no term of the model, `~ group`, and two samples of one donor are taken to be as alike as they are over all
genes, one correlation estimated from the donors in both groups (limma’s `duplicateCorrelation`, then `lmFit`
with that `correlation`). The result names the correlation.

It is worth it when pairs are few. Of the genes truly changed 2× in simulated studies where donors differ more in
some genes than in others, each way found (and, of the genes it called, the share that was false):

| Donors in both groups, in one | Pairs alone | Kept, with one correlation |
| --- | --- | --- |
| 4, 8 | 24 % (4 %) | **38 %** (5 %) |
| 6, 12 | 52 % (4 %) | **60 %** (6 %) |
| 6, 6 | **54 %** (5 %) | 49 % (5 %) |
| 8, 4 | **71 %** (4 %) | 62 % (5 %) |

So the result’s (i) offers it, **Keep them**, only when more samples were left out than there are pairs. A pair takes a
donor’s own level out of each gene by itself, which is worth more than a few samples without one. The quasi-likelihood
has no such model and always leaves them out.

(a-number-measured-several-times-in-each-donor)=
**A number measured several times in each donor.** With **Compare → A number**, a donor’s cells at each value (day 0, day 7,
day 28) are one observation, and the model is `~ donor + day`: each donor’s own level is taken out, and the change is followed within
the donors. A donor with one value is left out, or kept with **Keep unpaired samples**. The result line says `6 paired`.

Without the pairing those samples count as different donors, which is wrong in both directions. Where every donor has the same days, the
donors’ own differences hide the change; where the days differ from donor to donor, it finds changes that are none. In a study
of six vaccinated people at eight time points, 52 genes of the CD4 T cells follow the day when paired, and 9 as separate samples.

**The change is taken to be alike in every donor**, and the result says so under **Rates**. Where donors change at
different rates, the test finds too much: with rates that differ much, 13 % of the genes that do not change on average are at p < 0.05,
not 5 % ({ref}`how it was measured <a-number-within-donors>`). Before you build on a gene, look at it donor by donor, as a violin plot of each.

**Replicates** must name the field the groups share — the donor, not a sample id
that differs between the two organs (the result says so where it finds the
donors, [above](#samples-of-one-donor-and-samples-of-unequal-depth)). At least 2 donors in both groups are
needed, else Run says so. Whether paired or not, the result says how many
samples are in both groups (`about.pairing` for an agent: `unpaired; 6 samples of
donor are in both groups: paired: true tests them paired`).

### Wilcoxon p-values

| Choice | p-value | Matches |
| --- | --- | --- |
| **Normal (scanpy)** (default) | `2Φ(−\|z\|)` with `f = 1` | scanpy `rank_genes_groups` (default `tie_correct=False`) |
| **Normal, tie-corrected** | `2Φ(−\|z\|)` with the tie factor | scanpy with `tie_correct=True` |
| **Exact** | the chance itself, counted: twice the smaller tail, at most 1, ties and zeros included | R 4.6 `wilcox.test(exact = TRUE)`; SciPy `mannwhitneyu(method=PermutationMethod())` where it tries every arrangement |

**Which to choose.** Keep the default to compare with scanpy number for number.
Choose **Exact** for a small group, or for genes that few cells express: there a
handful of cells decides, and no normal curve describes a handful. A gene that
some cells of a 40-cell cluster express, and none of the 9,972 other cells:

| Cells of the cluster that express it | Normal (scanpy) | Normal, tie-corrected | Exact |
| --- | --- | --- | --- |
| 1 of 40 | 0.78 | 3.7e-56 | 0.0080 |
| 2 of 40 | 0.58 | 1.9e-110 | 3.1e-5 |
| 5 of 40 | 0.17 | 3.7e-273 | 1.6e-12 |

The exact p-value of the first row can be checked by hand: the one cell that
expresses the gene falls in the cluster with chance 40 in 10,012, and the test
is two-sided, so p = 80/10,012 = 0.0080. Over thousands of genes that is no
marker. The default misses the third row, which is one; the tie-corrected
normal calls all three.

**The score goes with the p-value**, so genes ranked by score are ranked by
p-value too:

- under **Normal (scanpy)** the scores, p-values and ranking are scanpy's
  default ones;
- under **Normal, tie-corrected** they are those of scanpy's `tie_correct=True`;
- under **Exact** the score is the z that has the exact p-value, with the sign of
  the difference (0 where p is 1). scanpy has no such score. It also orders the
  genes whose p-value is too small for a number and reads 0.

A Marker genes record saved into an AnnData says which it holds
(`params['cellucid_pvals']`: `normal`, `normal_tie` or `exact`) and the values it
was tested on. scanpy, run on those values with the record's
`params['tie_correct']`, gives the first two again, and other numbers for an
exact one
({ref}`Marker genes results in a file <marker-genes-in-a-file>`).

**What "Exact" counts.** Most cells do not express most genes: they share the
gene's lowest value (0, or where a scaled matrix puts 0), so a matrix and its
scaled copy have one p-value. How many of the group's cells are above that value
is always counted exactly, whatever the number of cells. How those cells rank
among themselves is counted exactly for a gene that fewer than 99 of the compared
cells express, and where at most two cells of a side do. For a gene that more
cells express, only the ranks are approximated: the p-value is then R's normal
or, further out where the normal goes wrong, a closer approximation of the tail
(a saddlepoint). Its log10 is within 0.25 of the counted one, and within 0.11 in
95 % of the cases the web app's tests hold it to; for a gene that 50 cells or more
express on either side, with a large share of them at one value, within a fifth
(a p-value of 1e-10 may read 1e-8 or 1e-12).

Implementation notes:
- The rank pass walks each gene’s non-zero values only: every zero is tied with
  every other zero, so the zeros are one rank block whose size is the zero
  count. Ranks, U, the tie factor and the p-value are exactly the numbers a pass
  over every cell gives. Nothing is binned or sampled.
- The Wilcoxon and t-tests cost about the same: the work grows with a gene’s
  non-zero values, not with the number of cells. **Exact** p-values take longer: a
  run over many clusters up to about twice as long.

(de-expression-matrix)=
### Expression matrix

**Automatic** (the default) reads the matrix the data mapping shows for a test
of cells. With **Replicates** it reads the file's counts, which alone can be summed
over a sample's cells: a layer named `counts` (or like it), else `raw`, else `X`, where
it holds counts, by the rule of Compute's methods. A file without counts gives
the mapped matrix, averaged. The choice names the matrix it reads (**Automatic:
raw.X**), and so does the line above **Run**. **Mapped**, `X`, a layer, or
`raw` with its own genes is read when chosen, for this run alone, without changing
what is shown. Every gene of the
chosen matrix is tested (after the gene filters). See
[Expression matrix](08_analysis_mode_genes_panel.md#expression-matrix) in Marker
genes for how each matrix names its genes and when no other is offered.

The result says the matrix it read (its statistics, `about.expression_matrix`, the
methods text and what a notebook reads), and is out of date once a run would read
another. Whether a matrix holds counts is read just after a file opens; a run
pressed before that waits for it.

Cells as observations, a matrix of counts is tested normalized and `log1p`
whatever **Data mapping › Expression values** shows (to its target: 10,000
counts per cell unless the median of the cells' totals was chosen there), the
values scanpy's `rank_genes_groups` and Seurat's `FindMarkers` test, as
[Values tested](08_analysis_mode_genes_panel.md#values-tested) in Marker genes
describes; a matrix that is not counts is tested as stored.

**Replicates** (pseudobulk) never normalize cells: they sum each sample's raw
counts and normalize the samples ([Replicates](#replicates-pseudobulk)),
whatever Expression values says; the form says so on its values line
(`Values: counts, summed by sample`, the matrix and the reason in its **(i)**; for a matrix that is
not counts, `Values: averaged by sample`, its **(i)** naming the matrix that
holds them, if one does), the result records the raw counts it read (`computed_on.values`: raw values), and
changing Expression values leaves it current.

### Fold change from

| Choice | `log2FC` |
| --- | --- |
| **Automatic** (default) | **Undo log1p** when the values are `log1p` — the expression values' log1p (natural log), or a matrix the data mapping reads as `log1p` — otherwise **As stored** |
| **Undo log1p (scanpy)** | `log2((expm1(meanA) + 1e-9) / (expm1(meanB) + 1e-9))`, `expm1` in the base the matrix was logged with — scanpy’s `logfoldchanges` |
| **As stored** | `log2((meanA + 0.01) / (meanB + 0.01))` on the values as stored: named **log2 ratio**, see below |

**How Automatic knows.** The data mapping reads a matrix as `log1p` where its values show it, or where the file records
it. Where neither says, values that are not counts are taken for `log1p` ones in base e, as scanpy takes them: its
`rank_genes_groups` undoes a natural log of whatever it is given. The exceptions are values that show they are not
logged, and a matrix with values below 0, which the `log1p` of a count never is: those stay as stored
({doc}`../b_data_loading/13_data_mapping`).

What was taken, and why, is said each time:

- the line under the form, before a run: `Values: log1p`, `Values: log1p (assumed)` or `Values: as stored`, its **(i)** in
  full;
- the result's Statistics and **(i)**, the step in the history and its methods text: **Undo log1p (base e, assumed, as
  scanpy does: the file does not say)**, or *shown by the values*, *recorded in the file*, *set in Data mapping*, *as
  chosen*;
- an agent that reads the result (`foldChange`: `mode`, `base`, `by`), and an AnnData a Marker genes or Enrichment result
  is saved into ({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).

An assumption can be wrong. Of values that never were logged (normalized counts, TPM), undoing a `log1p` gives far too
large a change: a mean of 5 against 2 is a log2 ratio of 1.3, and 4.5 with `expm1`. The result then says what to do: if
you know which it is, set **Values** to **log1p** or **As stored** in **Session › Data mapping** and run again. What you say
there is kept with the session, and nothing is called assumed after it.

**As stored is a fold change only where the values are not logged.** A ratio of means of logged values is smaller
than the fold change: on 10x's Visium section of a mouse brain, scanpy's log2 fold changes of 1.18, 1.68 and 2.27 read
0.47, 1.10 and 1.70. So the result does not call it one. The volcano's axis says **log2 ratio of the means**, the
tables **log2 ratio**, the CSV files `log2_ratio_of_means`. The same holds where you choose **As stored** for counts,
which the test reads normalized and logged.

Pseudobulk of counts has no such choice: its `log2FC` is the group coefficient
of the samples’ log2-CPM (of the fit of [Test](#which-test-of-the-samples)), and the option is not shown.

`meanA` and `meanB` are the means over each group’s cells. Whether a matrix holds
`log1p` values, and in which base, is set under **Session › Data mapping › Genes › Values**.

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
- above 0 → higher in **Group A**
- below 0 → higher in **Group B**, the reference

### % expressing

`% A` and `% B` are the share of each group’s cells whose value is not zero
(scanpy’s `pct_nz_group` and `pct_nz_reference`); with **Replicates**, of the
cells of the samples each gene was tested on.

### Multiple testing

**BH** (Benjamini-Hochberg, the default) or **Bonferroni** (`min(1, p · m)`), applied over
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
listed.

| Option | A gene passes when |
| --- | --- |
| **Max adjusted p** | its adjusted p-value is ≤ the value (0.05) |
| **Min \|log2FC\|** | its absolute fold change is ≥ the value (1, a 2-fold change) |
| **Min % expressing in any group** | `% A` or `% B` is ≥ the value (0) |

None of these tests again: the statistics were fixed when the run finished, so
changing a filter — in the form or in the expanded view — redraws at once. That is
also why the same run can report very different counts.

The gene filters in the same group decide which genes are **tested**, so changing
them marks the result stale: **Exclude genes** (mitochondrial, ribosomal,
hemoglobin, each with how many genes it matches), **Exclude pattern** (a regular
expression on gene names), and **Only genes in** (all genes, the highly variable
genes when the data mapping names them, or a gene list).

Three options draw the volcano, and redraw it at once:

- **Strongest genes to name**: how many of the genes that pass carry their name,
  the strongest first (15);
- **Always name**: your own genes, named whatever their p and fold change, before
  the strongest ones (names or identifiers, separated by commas or spaces; of a name
  two genes have, both: {ref}`gene-names-shared`; of the modality tested:
  {ref}`features-in-analyses`). A line
  over the plot says which of them it does not draw;
- **Fold change axis to ±**: where the x axis ends on both sides. At 0 it ends past
  every gene that passes the filters. Give several volcanoes the same value to
  compare them.

---

## Outputs (what you see)

### The result line

Above the volcano one line says what was found, then how much was compared: the
genes that pass the cutoffs shown and the cells (`412 significant genes · 1,062 vs 2,634
cells`), with **Replicates** the samples tested (`5 vs 6 samples`; paired, `6 pairs`; `5 groups, 24 samples`), and
of a run in each category, or of one with a reference, in how many there are any
(`12 of 18 categories with significant genes · 2 not tested`). It is amber when a group is under
**Min cells per group** (its **(i)**'s **Low n** row names it), when its cells are [of donors in one group
only](#cells-of-several-donors), or when its samples are [of one donor or of
unequal depth](#samples-of-one-donor-and-samples-of-unequal-depth). The
line holds counts only, so it stays on one line in the narrowest sidebar; the
expanded view's statistics name the rest: **Group A** and **Group B** with their
cells, the **Method**, the matrix, the values and the genes tested.

### While it runs

The line above Run says the step (`Testing genes`, with **Replicates** then
`Fitting the samples' linear models`, last `Applying multiple testing correction`),
how far it is and how long is left, and **Cancel** lies on the right end of Run. The
line's **(i)** says what the run covers
(`3,753 genes in Beta (1,062 cells) vs Rest of Beta (2,634 cells)`), how many genes are
done and how much has been read. See {doc}`02_analysis_ui_overview`.

```{figure} ../../../_static/screenshots/analysis/de-canceled.png
:alt: The Differential expression panel after Cancel: the Run button enabled again, and the line above it saying the run was canceled, and after how long.
:width: 488px

A canceled run keeps nothing and is not an error. **Run** runs the form as it
stands.
```

### Volcano plot

```{figure} ../../../_static/screenshots/analysis/de-sidebar-result.png
:alt: The sidebar result of a differential expression run: a small volcano plot with the genes up in Page 1 in red on the right, those down in blue on the left and the rest gray, one of its gene labels shown, and the Expand button below it under the pointer.
:width: 440px

The sidebar shows the volcano. The summary, the gene table and the export live
behind **Expand**.
```

Axes:
- **x-axis:** log2 fold change (or the [log2 ratio](#fold-change-from) of means as stored), group A vs group B. A gene past its end, most often
  one hardly detected in one of the groups, stands at the end; the line under the
  axis counts them, and hovering one gives its own fold change
- **y-axis:** `−log10 adjusted p`; a p-value of 0 stands at +∞

Coloring: up (higher in A, passes the filters) red, down (higher in B, passes
the filters) blue, not significant gray. The legend counts each; a gene that was
not tested is in none of them. With **A number** they are **Rises** and **Falls**; of
any difference among several groups there is one color, **Differs**, right of 0.

A name stands beside its gene, with a line to it where it had to stand further
off. A name that would cover another is left out, and a line over the plot says
how many fit ("9 of 15 gene names fit"); a larger window, or a larger file,
has room for more. The same line names your own genes that the plot does not draw
("not in the plot: VWF"): the dataset has no such gene, it was not tested, or
**Min % expressing in any group** leaves it out.

A run of several comparisons ([several groups with a reference](#several-groups), or [each category of a
field](#each-category-of-a-field)) shows a bar a comparison instead, the genes up to the
right and the genes down to the left. Click a bar, or choose the comparison under **Show**, for its volcano.

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-a.png
:alt: A volcano plot at a log2 fold-change threshold of 0.5, with broad red and blue clouds of colored points either side of a narrow gray band, and a legend below the axis title counting each color.
:width: 1192px

**Min |log₂FC| 0.5** — 914 genes significant, 412 up and 502 down.
```
:::

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-b.png
:alt: The same volcano plot at a log2 fold-change threshold of 3, with the threshold lines pushed far apart and almost every point now gray, and a legend below the axis title counting each color.
:width: 1192px

**Min |log₂FC| 3** — the same run, now 197 significant genes, all but 2 of them down.
```
:::
::::

### The expanded view

**Expand** opens the four-region view (see {doc}`02_analysis_ui_overview`):

- **Options:** the filters, the names and the axis at the top (the same values as
  the form), then the volcano’s look: point size, threshold lines, color scheme.
- **Summary statistics:**

  | Row | What it counts |
  | --- | --- |
  | **Within** | The cells the groups were kept to, where they were. |
  | **Method** | The test; with a **Smallest change tested**, the change it was tested beyond (`Pseudobulk limma, change beyond ±0.58 log2`), and across samples which [test](#which-test-of-the-samples) (`Pseudobulk edgeR quasi-likelihood`). |
  | **Genes tested** | Genes that produced a p-value: the correction’s `m`. |
  | **Not tested (fewer than 2 cells with a value)** | Genes a group had fewer than 2 measured cells for (with **Replicates**, **Not tested (filtered out, unexpressed, or too few samples with a value)**). |
  | **Replicates** | With a sample field: the field and the samples on each side. |
  | **Adjusted for** | The fields the model holds besides the groups. |
  | **Left out** | What was asked for and is not in the model, and why: a field that says nothing more, samples with no value of one, a group with too few samples. |
  | **Samples left out** | With a sample field: the samples of each side with fewer cells than **Min cells per sample**, and their cells. |
  | **Genes with samples left out** | With a sample field: the genes whose test left out a sample for having fewer than **Min cells per sample** cells with a value of the gene. |
  | **Significant (adj. p ≤ …, \|log2FC\| ≥ …)** | Tested genes passing the filters (with **Min % expressing in any group** above 0, that one too), the same count the result's status line gives; the label states the values in force. |
  | **Up in A** / **Down in A** | Significant genes with log2FC > 0 / < 0. Of a number: **Rise with** and **Fall with** it; of any difference there is no side. |
  | **p-values** (Wilcoxon), **Multiple testing**, **Expression matrix**, **Fold change** | What the run used. |

  Of a run of several comparisons, what they all share: what was compared, how many were tested, the method and the
  correction; of one opened, its own, with the other groups **In one model with** it.

- **Statistical analysis:** every significant gene with its score, log2FC,
  adjusted p, `% A` and `% B`, highest score first (so the genes up in A lead and
  those up in B close the table); of any difference its F and the groups highest and lowest; of a run of several comparisons,
  a row a comparison until one is opened, with why under the name of one not tested. A comparison with a **Reference** has
  **p, any** beside its own **Adj. p**. Press a heading to sort by it, again for the other
  way. A gene up in A is red and one up in B blue, as in the volcano. Click a gene to color the cells by it, as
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

A run across samples reads every gene once, whatever is adjusted for and in however
many categories it tests: the models themselves take well under a second.

---

## Edge cases and “gotchas”

- **Tiny groups**: tested and flagged **low n**. Choose **Exact** p-values for
  them ([which to choose](#wilcoxon-p-values)); many genes may be untestable.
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

- {doc}`21_analysis_mode_enrichment` (the pathways and processes the genes have in common)
- {doc}`07_analysis_mode_gene_signature` (score a curated gene set)
- {doc}`08_analysis_mode_genes_panel` (markers of every category at once)
- {doc}`09_exporting_analysis_results` (export DE tables/plots)
- {doc}`10_troubleshooting_analysis` (DE slow, volcano missing points)
