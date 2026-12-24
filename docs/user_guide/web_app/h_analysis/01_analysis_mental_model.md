# Analysis mental model (Pages, Variables, Scope)

**Audience:** everyone (wet lab + computational + power users)  
**Time:** 20–35 minutes  
**What you’ll learn:**
- The 3 core concepts: **pages**, **variables**, and **scope**
- What analysis includes/excludes (especially filters and missing values)
- What “Rest of \<page\>” means and when to use it
- What is cached vs recomputed (and why results can feel “sticky”)
- What is reproducible, and what is “UI-only”

**Prerequisites:**
- A dataset loaded in the web app
- For gene-based modes: gene expression available (var / genes)
- For most analysis: at least one **highlight page** (see below)

---

## Mental model (one sentence)

Cellucid analysis compares **highlight pages** (named groups of cells) by summarizing **variables** (obs fields or gene expression) under a clearly defined scope.

---

## The 3 nouns you must understand

### 1) Dataset = “all cells that exist”

Your dataset defines:
- the complete set of cells (indices `0..n_cells-1`),
- obs fields (categorical + continuous),
- and optionally gene expression (var / genes).

### 2) Page = “a named group of cells”

In Cellucid, the Analysis section is built around **highlight pages**:

- A **highlight page** is a named container that holds one or more **highlight groups**.
- A page’s effective membership is the **union of cell indices** across its **enabled** highlight groups.
- Pages are the “groups” you compare in most analysis modes.

:::{important}
If you do not have highlight pages, most analysis modes have nothing to compare.

Create pages in {doc}`../f_highlighting_selection/index` (the **Highlighting** panel just above **Analysis** in the sidebar).
:::

### 3) Variable = “one value per cell”

Analysis variables come from the same conceptual sources as the rest of the app:
- **Categorical fields**: labels like `cell_type`, `sample`, `cluster`.
- **Numeric fields**: numbers like `n_counts`, `pct_mito`, `score`.
- **Gene expression**: per-cell expression values for a chosen gene.

In the analysis UI you’ll often pick:
- a single variable (Detailed), or
- two variables (Correlation), or
- many genes (Gene signature / Marker genes).

---

## What analysis includes (and what it does not)

### Analysis operates on pages, not on “what I can currently see”

It’s common to confuse these:

- **Filtering** controls *visibility* on the canvas.
- **Pages** store *membership* (a concrete set of cell indices).

In practice:
- If you filtered cells out, they may still be in your page (because the page stores indices, not visibility).
- An analysis takes the visible cells of a page while the view hides any: see the next section. One with a **Run** button, and **Detailed**, have a choice of their own for it, **Cells** (**Within** in Differential expression).

(which-cells-a-run-takes)=
### Which cells a run takes

Marker genes, Differential expression, Correlation, Gene signature, Dot plot,
Samples, Composition, Clones and every method of {doc}`Compute <14_compute_methods>` ask
which cells they are of. One rule holds in all of them: **what is hidden is not
computed**, unless you ask for all cells. The choice starts on **Automatic**:

- while the view in focus hides any cell, the **visible cells**: those its
  filters, its hidden categories and its outlier cutoff leave, the ones it shows;
- while it hides none, every open cell.

The list says which of the two it stands for now (`Automatic: Visible cells`).
A choice you make yourself (**All open cells**, **Visible cells**, a highlight page,
some categories) stays as you made it, whatever the view shows. **All open cells** is
every open cell; a page or some categories are {ref}`their visible cells
<a-page-while-cells-are-hidden>`.

**The line above Run says how many cells that is**, against the open ones,
whenever the view hides cells or the run takes fewer than all:
`10,084 of 11,769 cells`. Where genes are read for some of the open cells and the
run reads genes, a second line says for how many of the run's: `Genes read for
2,540 of 10,084 cells` ({ref}`genes-on-a-sample-of-the-cells`). It stands there in every state of the form, also while
the run waits for an option or computes something first. So hiding the cells that
failed quality control leaves them out of every step that follows, and you can
see that it did.

- In a grid of views with filters of their own, the visible cells are those of
  the view in focus: click another view and the line follows.
- When the view shows no cell, the line says `0 of 11,769 cells` and Run is off,
  with what to do: show some cells, or set **Cells** to every open one. Every
  cell is never taken in their place.
- What ran says which cells it took: the result’s **(i)** (*Computed on*), its
  step in the history, the notebook code and the report name the choice
  (`Visible cells`), never “Automatic”.

(a-page-while-cells-are-hidden)=
### A page or a category while cells are hidden

You hide the cells that failed quality control, then compute on the CD14
monocytes: you mean the ones that are left. So a highlight page, or some
categories of a field, are **the cells of them the view shows**, and the line
says how many of how many: `1,204 of 1,530 shown in Monocytes`. A name too long
for the line stands there as what it is (`1,204 of 1,530 shown in the page`); the
control beside it has the name.

- The same holds where pages are compared (Correlation, and Gene signature by
  pages): each page is its visible cells, and the line counts those of all pages
  chosen. A page or a category with none of its cells shown is left out, and with
  none in any, Run is off and says so.
- **To compute on every one of them**, show the cells again. In Correlation and
  Gene signature, **Cells → All open cells** takes every cell of the pages as well.
- The result and its step record it exactly: *the 1,204 of 1,530 cells of
  Monocytes the view showed*. Running the step again, in a pipeline or from the
  history, takes the visible cells of the page; on the same view that is the same
  cells.
- **Quick** and **Detailed**, which draw at once and have no Run, follow the same
  rule: they draw the visible cells of the pages, or of a field's groups. Quick's
  first line says how many of how many (`Monocytes: 1,204 of 1,530 cells`), and
  the line over Detailed's plot says how many of the open ones.
- An agent and a notebook name it the same way: `"page:Monocytes"` or
  `{"field": "cell_type", "categories": ["CD14 monocyte"]}` are the visible
  cells of it while the view hides any. They can also say it in so many words:
  `"all:page:Monocytes"` and `"among": "all"` beside the categories are every one
  whatever is hidden, `"visible:page:Monocytes"` and `"among": "visible"` the
  ones shown.

(a-result-keeps-its-cells)=
### A result keeps the cells it ran on

Hiding or showing cells leaves every result as it is: nothing is out of date for
that, nothing made from it is, and nothing is computed again by itself. So you can
hide a cluster to look at the rest and carry on.

A run takes its cells as you press **Run**: the visible ones, and those of the
highlight pages it compares. What you hide, show or highlight while it reads
changes nothing of it, and the result says how many cells it took. What it reads
of them is taken then too ({ref}`a-change-while-it-runs`).

While the view shows other cells than a result is of, its line says so: **of
other cells than are shown** under an analysis, **of other cells** in the
{ref}`Computed list <compute-computed-list>`. Its details say how many each is:
*It is of the 10,084 of 11,769 cells the view showed when it ran; the view shows
9,312 now.* **Run again** (or **Run**) takes the cells shown now. Show the same
cells again and the line goes.

**Quick** and **Detailed** stay as they were drawn too. Their line says **of other
cells** and has a **Draw again** button at its end, for the cells shown now. Anything
you choose there (a page, a field, a gene, a group) is drawn of the cells shown at
that moment, and so is an analysis you close and open, or one that **Undo** or a
session brings back; another plot type or plot option draws the same cells again.
**Draw again** changes no setting, so it is no step of the history: each step says
which cells were drawn when it was made.

- A result you asked for on **All open cells** is of those whatever the view hides, so
  nothing is said of it. One of a page or of some categories is of the cells of
  them the view showed, so hiding or showing cells inside them is said, and hiding
  cells elsewhere is not.
- A result on a highlight page is out of date once the page’s own cells change:
  you changed what the page is, not what you look at.
- A session file keeps each result with its cells, and says the same of it when
  you open it.
- What the next computation reads of a result of other cells is in
  {ref}`compute-reads-of-other-cells`.

(what-puts-a-result-out-of-date)=
### What puts a result out of date

A result knows what it was made of: which cells are in which group, the values of
the fields and genes it read, its settings. It is **Out of date** when one of
those is another now, and up to date again when it is back, by **Undo** or by
hand. The panel, a window, the expanded view, the **Computed** list, the **Figure
page** and the **History** say it of the same results.

| You | A result made of it |
|---|---|
| Merge two groups; send a column again with other values; compute clusters again and get others | Out of date |
| Delete the field | Out of date: *The field it was made by, Types, is deleted.* Restore it and the line goes |
| Change the cells of a highlight page it compares or is kept to | Out of date |
| Change a setting that decides its numbers | Out of date until you set it back |
| Rename a field, a group or a highlight page; put the groups in another order; give one another color | Up to date, and says it so at once: the plot, the table, a window and the exports have the names, order and colors of now |
| Rename a gene | Up to date: a result calls a gene by its name in the file |
| Make the same groups again under other names or in another order | Up to date |
| Change something it did not read: another field, or, for a comparison of one group with the rest or within one category, how the other cells are grouped | Up to date |
| Choose another expression matrix, other gene names or another modality | Closed, since its genes are not the ones shown; a notice says how many results closed, and **Undo** brings them back |

An **Enrichment** is made of the marker genes or the comparison it read, so
whatever puts that one out of date does the same to it, and so does running that
one again when its numbers come out different.

The **(i)** of the line names what changed. Where it cannot be told whether
something is still the same, the line says that, never that it is.

(a-change-while-it-runs)=
### A change made while it runs

A run is of what there was when you pressed **Run**: its cells, its groups, the
values it reads. Merge two groups while Marker genes reads the matrix, and you get
the markers of the groups as they were; the result is then out of date, and says so.
A new name, order or color is taken by the result as it lands.

In the **History** the run is the step at which its result came, after your
merge. The methods text, the script and a replay do it **before** the merge, where
it read its groups, so they give the result you have.

### Groups that are not pages

Two modes take their groups from a categorical field instead of pages:
- **Marker genes** compares every category of a **Group by** field against the
  rest or a reference category;
- **Differential expression** can compare categories (**Compare → Categories**),
  and can keep both groups inside some cells (**Within**: visible cells, a page,
  or categories of another field).

:::{tip}
Debug rule: if analysis outputs surprise you, first inspect your pages:
open the **Highlighting** panel → verify which page is active → verify group counts.
:::

### Missing values are dropped per-variable

When analysis extracts values:
- cells with missing/non-finite values for that variable are excluded from that variable’s computation,
- and different variables can end up using different effective `n` (especially in correlation).

This is why you may see:
- a correlation run stop with `Too few cells` for a page that
  looked large enough ({doc}`05_analysis_mode_correlation_analysis`),
- or apparent “shrinking” group sizes for certain fields.

---

## “Rest of \<page\>” (derived pages)

Some analysis modes let you compare a page to its complement:

- **Rest of \<page\>** means: *all cells in the dataset that are not in \<page\>*.
- It is computed as a **set complement** relative to the dataset’s total cell count.

Typical uses:
- **One-vs-rest DE**: `Page A` vs `Rest of Page A`
- **One-vs-rest correlation/summaries**: compare a group against the background distribution

Important caveats:
- If your page is extremely large, “rest of” can be small (and vice versa).
- If pages overlap heavily, “rest of Page A” can still contain many cells from another page (because “rest of” only excludes A).

---

## Caching and recomputation (why results can be fast—or confusing)

Cellucid analysis uses caching at multiple levels:

- **Field loading cache**: obs/gene fields are loaded on demand and kept in memory for responsiveness.
- **Gene read-ahead**: a gene-heavy run reads genes ahead of its workers, as far as it measures it needs, within the analysis memory budget (see {doc}`06_analysis_mode_differential_expression_de`, How Cellucid sizes a run).
- **Marker genes cache**: the same marker run is answered from memory and marked **Cached**, with **Recompute** beside it.
- **Gene signature's scores**: each set's score is a computed field (Compute's gene score, listed under **Computed**); a run whose set and scoring are unchanged reads the field it made, and scoring the set otherwise replaces it.
- **Page data cache**: the per-cell values of each page and variable, kept in their own numeric type with the page cell lists made for them, bounded only by its share of the memory the app's caches may hold (a sixteenth; no entry count, no age), least recently used first out.
- **Density curves**: a density plot's curve is reused across cosmetic option changes and CSV export, and recomputed only when the data or the bandwidth changes.

Quick and Detailed recompute when their inputs change. Every other mode computes
only when you press **Run**; after that, a change that would change the numbers —
options, the pages the result compares or is kept to, their cells, the groups it read — marks the result **Out of date**, even in a
mode you are not looking at, and a change that only changes what is shown
(display filters, ranking, the plot, a name or a color) redraws it at once
({ref}`what-puts-a-result-out-of-date`). Cells hidden or shown
since do not ({ref}`a-result-keeps-its-cells`). A copied (floating) analysis window starts with the settings, not the
result.

Changing the gene names or the expression matrix under **Session › Data
mapping** replaces the genes every analysis reads, so every result closes, in the
panel and in the windows, and every cache above is cleared. A notice says how many
results closed; **Undo** brings them back. The settings stay: press **Run** to
compute on the new values (see {doc}`../b_data_loading/13_data_mapping`).

:::{note}
Caching is a performance feature, not a scientific guarantee.

If you need a stable artifact, export it (CSV/SVG/PDF/PNG) and/or save a session bundle.
:::

---

## Reproducibility: what your numbers “mean”

Analyses read the matrix chosen under **Session › Data mapping › Genes** (`X`,
a layer such as `log1p`, or `raw.X`), but for a comparison of samples:
Differential expression with **Replicates** and Samples read the file's counts,
wherever they are. Marker genes, Differential expression, Dot plot and Samples
can read another matrix of the file for one run with their
**Expression matrix** option (see
[Expression matrix](08_analysis_mode_genes_panel.md#expression-matrix)).

Which values of that matrix they compute on depends on what it holds:

| Analysis | A matrix of counts | Any other matrix |
|---|---|---|
| Marker genes, Differential expression of cells, Dot plot, Gene signature | Normalized to the cell's total and `log1p`, as scanpy and Seurat test them, whatever the views show ([Values tested](08_analysis_mode_genes_panel.md#values-tested)) | As stored |
| Differential expression with **Replicates**, Samples | Each sample's raw counts, summed (pseudobulk) | The mean of each sample's cells |
| Detailed, Correlation | The values shown: as stored, or what **Data mapping › Expression values** sets | As stored |

Every result says the values it was computed on.

This matters for interpretation:
- fold changes follow **Fold change from**: by default `log1p` is undone where
  the values tested are `log1p` (counts, and a matrix the data mapping reads as
  `log1p`, which is any that is not counts unless its values or your choice
  contradict it), as scanpy does; otherwise they are on the stored scale (see
  {doc}`06_analysis_mode_differential_expression_de`),
- and a correlation of raw counts can differ greatly from one of normalized
  values: turn **Expression values** on before you correlate genes of a matrix
  of counts.

---

## Statistical interpretation and assumptions

Cellucid’s statistical results are exploratory comparisons of the cells represented by the selected pages.

Keep these scope limits in mind:

- Missing or non-finite values are removed according to each analysis mode, so the effective sample size can differ by variable.
- Overlapping pages are not independent because the same cell can appear in more than one group.
- Cells from the same donor or sample are not independent biological replicates. Differential expression's **Replicates** and Composition's **Samples** make samples, not cells, the observations, and with **Replicates** Differential expression can pair the samples of a donor and adjust for sex, batch or age; no other test here models them. **Samples** shows beforehand which of these fields the donors differ by (see {doc}`23_analysis_mode_samples`, {doc}`06_analysis_mode_differential_expression_de` and {doc}`12_analysis_mode_composition`).
- P-values are not globally adjusted unless a mode explicitly reports an adjustment, such as Benjamini-Hochberg values in Differential expression or Marker genes.

For categorical comparisons, Cellucid uses Pearson’s chi-squared test only
when every expected cell count is at least 5 (with Yates’s continuity
correction on a 2×2 table, as SciPy and R do). It automatically switches a
sparse 2×2 table to a two-sided Fisher exact test. A larger sparse table is
reported as **N/A** because Cellucid does not implement the corresponding
general exact test; combine scientifically compatible sparse categories or
use a suitable exact workflow outside Cellucid.

For two-page continuous-distribution comparisons, Cellucid reports Welch’s t-test and Mann–Whitney U. Mann–Whitney uses an exact two-sided p-value when both groups contain fewer than 50 finite values, ties or not; otherwise it reports a tie- and continuity-corrected asymptotic p-value. The result card shows which method was used. Multi-page Kruskal–Wallis inference corrects for tied ranks.

Interpret plots and effect sizes alongside p-values. For confirmatory inference, use a replicate-aware statistical workflow that models the experimental design.

---

## Common pitfalls (read this once; it saves hours)

- **Pages overlap**: the same cell can exist in multiple pages. Comparisons are then not independent.
- **Groups are tiny**: many statistics are unstable below ~50–100 cells. Differential expression tests a small group and flags it **low n**; Marker genes skips, pools or flags it, as **Small groups** says. For such a group, or a gene few cells express, choose the **Exact** p-value in both ([which to choose](06_analysis_mode_differential_expression_de.md#wilcoxon-p-values)).
- **Gene expression missing**: if the dataset was loaded without gene expression, gene-based modes will be unavailable/empty.
- **Gene names mismatch**: a name is matched exactly, or else to the one gene that matches it ignoring case (“Tp53” → “TP53”); a name the dataset does not have is left out and reported as **not found**, never guessed.
- **Interpreting p-values as biology**: DE and correlation tests are exploratory; batch/technical confounding can dominate.

---

## Next steps

- {doc}`02_analysis_ui_overview` (where Analysis lives; how modes and windows behave)
- {doc}`03_analysis_mode_quick_insights` (Quick mode: composition + stats at a glance)
- {doc}`10_troubleshooting_analysis` (symptom → diagnosis → fix)
