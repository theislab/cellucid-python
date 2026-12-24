# Analysis mode: Compare results

**Audience:** wet lab + computational users (do two results say the same?)
**What you’ll learn:**
- How to put two results side by side: two cell types, two doses, two tests
- What the correlation is of, and why it has no p-value
- How to see many comparisons at once, as a heatmap with stars
- Why two lists of significant genes do not show a difference, and which test does

**Prerequisites:**
- Two comparisons to put side by side: a result of {doc}`08_analysis_mode_genes_panel`
  or {doc}`21_analysis_mode_enrichment` has one a group; of
  {doc}`06_analysis_mode_differential_expression_de` one a run, or one a category

---

## What it is for

You asked what stimulation changes in monocytes, then in T cells. Compare
results draws the two answers against each other: each gene is a point, at its
change in the first and in the second.

1. Run the two comparisons. Each run stays in the history, so the second does
   not take the first away.
2. Press **Compare with another** in the result line’s **(i)**, or open
   **Compare results** and press **Run**. By itself it takes the newest result,
   with the one before it where that is a single comparison.
3. Choose the two under **First** and **Second**, where there are more. They are
   called by what they differ in: two runs of *stim vs ctrl*, one in each cell
   type, by the cell type.
4. **Expand** opens the table of the genes significant in either.

It never reads the cells again and computes no test.

---

## What is compared

**Results** lists every result of the open history, the newest first, each with
its step: also one you ran over, undid, or closed the window of. **Several…**
takes more than one.

| A result of | Holds |
|---|---|
| Marker genes | A comparison for each group tested |
| Differential expression | One, or one for each category it was run in |
| Enrichment | One for each group, of gene sets in place of genes |

- **Genes** are matched by their identifier in the file, not by the name shown;
  **sets** by their name. Genes are not compared with sets.
- A gene **not tested** in one of the two is no point. The **(i)** counts them,
  and the CSV says why for each: not tested is not “no change”.
- **Turn second around** reads B against A in place of A against B, for two
  results that were run in opposite directions.
- The comparison **keeps what it read**. It stays when you run, undo or delete
  those steps. It says that it is out of date when what they were computed on
  has changed, and, where **Results** is the newest, once there is a newer one:
  choose the results by name to compare those two whatever you run next.

---

## Reading the plot

- **On the dashed diagonal**: the gene changes as much in both. The diagonal is
  drawn where both axes are the same number.
- **Near one of the lines at 0**: it changes in one of them alone.
- **Color**: significant in both and in the same direction, in both and in
  opposite directions, in one only, or in neither. **Max adjusted p** and **Min
  |change|** say what counts, by each comparison’s own numbers.
- **Triangles** at an axis’s end are points past it; point at one for its numbers.
  Of two comparisons of cells, a gene that one side does not express stands there:
  its fold change is a ratio over almost nothing, 20 and more.

The line above the plot gives **Spearman’s correlation** over **every gene
tested in both**, and how many those are. Genes chosen because they are
significant in both agree more because they were chosen, so theirs is in the
**(i)** and not in the line. There is no p-value: genes are not independent of
each other, and with thousands of them any correlation would look certain.

Before you read a high correlation as biology, open the **(i)**:

- **They differ in** names what else is not the same: the test, the matrix, the
  values, what was adjusted for.
- **Cells** says whether the two hold some of the same cells. Every group of
  Marker genes is compared with the rest, which holds the other groups; two
  doses are compared with one control. Shared cells alone make two comparisons
  look alike.
- **Low genes**: limma-trend shows the change of a gene with few counts too small
  (under 20 counts a sample, about a fifth of it is missing). A gene that one cell
  type hardly expresses lies nearer to 0 there, though it responds alike. A run
  with **Test: edgeR quasi-likelihood** shows its change whole, and is the one to
  draw where you ask that.

---

## The heatmap of all

**Plot: Heatmap of all** draws every comparison of the results at once: a column
each, a row a gene, its color the change. For one row a cell type and all of them
beside each other, run Differential expression with **Within: Each category**; to
put several runs together, take them under **Results › Several…**.

- **Rows**: the strongest of each comparison (**Strongest of each**, 5), by
  adjusted p and then by the size of the change, or the genes you list under
  **Genes**. Of Enrichment results the rows are the strongest gene sets.
- **Order**: *Shared by most first* puts the genes significant in every comparison
  on top and draws a line where fewer share them. *As chosen* keeps your order, or
  puts one comparison’s strongest after another’s. *By a tree* puts rows, and
  columns, beside those whose changes are alike (average linkage of Euclidean
  distances). *Automatic* is the first, and the second for genes you list and for
  comparisons of cells, where nearly every gene is significant in all of them.
- **Stars** are the comparison’s own adjusted p: `*` at most 0.05, `**` 0.01,
  `***` 0.001. **A comparison of cells has none.** Thousands of cells give nearly
  every gene three stars, however small its change; run it with **Replicates**,
  and the donors are what is counted.
- **Gray with a dash** was not tested there. That is not “no change”; point at it
  for why. In the tree it counts as no change, because a tree needs a number.
- **Colors to ±** sets where the colors end, the same on both sides, so white is
  always no change. By itself that is the largest change drawn; a ratio over
  almost nothing, of a gene one side does not express, does not set it.

One heatmap is of one number: a log2 fold change is not drawn beside the ratio of
values as stored, nor NES beside the score of an activity. The menu says so where
the results you chose differ.

A heatmap shows which genes stand out in which comparison. A star in one column
and none in the next is not a difference between the two, for the reason below.
And where the runs are by limma-trend, a cell type that hardly expresses a gene
looks paler than it is: runs by **edgeR quasi-likelihood** are the ones to draw.

---

## Why two lists are not a difference

A gene that is significant in monocytes and not in T cells may respond the same
in both: it can miss the cutoff in one by a little, or that one has fewer cells
or donors. The colors of the plot show two lists. They do not test whether the
two changes differ.

How far apart the two answers are: in blood cells stimulated with interferon
(Kang and others, 2018), 2,238 genes were significant in only one of two kinds of
monocyte. Tested, 137 of them responded differently. Of the 1,010 genes in both
lists, 233 did.

**Test the difference**, under the plot, does. It is there when the two are
runs of Differential expression with the same two groups, each in one category of
the same field, and opens Differential expression with **Within: One category
against another** filled in. Where it is not there, the **(i)** beside *In one only
is not yet a difference* says what the two lack for it. That test needs
**Replicates** and counts:
[One category against another](06_analysis_mode_differential_expression_de.md#one-category-against-another).

---

## Files and agents

- **CSV** in the result’s row has a row for every gene of the results compared, its identifier
  first, and for each comparison its change, its adjusted p, or why it was not
  tested. Lines behind `#` at its top say what each comparison is.
- An agent asks `analysis_result` with `genes` to read one gene in every
  comparison at once.
