# Analysis mode: Correlation (X vs Y across pages)

**Audience:** computational users (still usable for wet lab with guidance)  
**Time:** 15–35 minutes  
**What you’ll learn:**
- What Cellucid’s correlation computes (Pearson/Spearman + p-value)
- How scope works (correlation is computed **per selected page**)
- How missing values are handled (paired values only)
- What the plot draws of a very large page

**Prerequisites:**
- A dataset loaded
- At least one highlight page (recommended)
- For gene-based correlations: gene expression available

---

## What Correlation mode is for

Correlation answers the question:

> “Across cells in a page, do these two variables move together?”

Examples:
- `CXCL8` vs `S100A8` (gene–gene co-expression)
- `pct_mito` vs `n_counts` (QC relationships)
- `CXCL8` vs `neutrophil_score` (gene vs score)

What it is *not*:
- causality,
- a model that controls for batch/covariates,
- a replacement for regression/GLMs in downstream analysis.

---

## Inputs (what you choose)

| Where | Options |
| --- | --- |
| Essentials | **X axis**, **Y axis**, then **Pages** |
| More options → Cells | **Cells** (Automatic / All open cells / Visible cells) |
| More options → Test | **Method** (Pearson / Spearman) |
| More options → Display | **Color by** |

Press **Run** to compute. The line above Run says what is missing (`Choose the X
and Y variables`, `X and Y are the same variable`, `Select at least one page`).
After a run, changing any of these marks the result **Out of date** until you run
again (see {doc}`02_analysis_ui_overview`).

### X and Y

Each is a numeric field or a gene, chosen with the same two-step picker
Detailed uses (type, then the field or gene). In a dataset with surface proteins
the genes and the proteins are one list, so a gene can be drawn against its
protein. Each axis is in its own values and says which (`CD3E · log1p(norm.)`,
`prot:CD3 · CLR`), see {ref}`features-in-analyses`.

### Pages

Correlation is computed **separately for each selected page**.

### Cells

Of each page, the cells the view shows while it hides any, else every one
(**Automatic**); **All open cells** takes every cell of the pages whatever is hidden.
The line above Run says how many of the pages' cells that is, and a page with none
of its cells shown is left out ({ref}`a page while cells are hidden
<a-page-while-cells-are-hidden>`).

### Color by

**Page** (default) colors points by page, in the pages' own colors; a
categorical field colors them by category, which can reveal substructure.
Each category is drawn in the color and under the name its legend shows now
(a color you picked, or the palette you chose in the legend's
**Palette** menu), in the legend's order; cells without a category are
**Missing**, in the gray the views draw them in. The categories are listed
beside the plot; a plot too narrow for the list draws without it, and the
expanded view shows it. A new color, name or order of the categories reaches the
plot, its figure and its files at once. The coefficient
is always computed per page, never per color.

### Defaults

<!-- options:correlation -->
| Label | Default |
|---|---|
| X axis | None |
| Y axis | None |
| Cells | Automatic: the visible cells while the view hides any, else every open cell |
| Method | Pearson |
| Color by | Page |
<!-- /options:correlation -->

---

## What is computed (exact semantics)

### Paired values only

Correlation is computed on the set of cells that have:
- a finite X value **and**
- a finite Y value

Cells missing either value are excluded from that page’s calculation.

Minimum size:
- a page with fewer than 3 paired finite values **fails the run**. The whole
  correlation stops with *Too few cells*, and the **(i)** names the page and the
  count it found (`"Page 2" has 2 cells with both values, and a correlation needs
  at least 3`), rather than printing a coefficient for the other pages and a blank for that one.

### Pearson vs Spearman

- **Pearson** measures linear correlation on the raw values.
- **Spearman** computes Pearson correlation on the ranked values (rank correlation).

A gene is read in the values **Session › Data mapping › Expression values**
shows it in (as stored by default; normalized, `log1p` or both: see
{doc}`../b_data_loading/13_data_mapping`). Pearson's `r` changes with them
(`log1p` is not linear), so the form says them (`Values: raw counts`), and the
axis titles, the hover and the CSV's `x_label` / `y_label` name them when they
are raw counts or not as stored (`Ins1 · raw counts`, `Ins1 · log1p(norm.)`); an
obs field keeps its bare name. Two genes' raw counts correlate through the depth
of the cells alone, so normalize them first.

### Reported statistics

Cellucid computes (per page):
- `r` (correlation coefficient), named by its method: **Pearson r** or **Spearman r**
- `R²` (`r` squared)
- `p-value` (two-sided Student t distribution using `n-2` degrees of freedom)
- `n` (number of paired values used)
- `slope` and `intercept` for the trend line (linear regression)

:::{note}
**Spearman's p-value is an approximation, and its ties are not corrected for.**

The coefficient itself is exact: values are converted to ranks with tied values
sharing their average rank, and Pearson's formula is applied to those ranks.
The p-value, however, comes from the *same* Student-t transform used for
Pearson — `t = r √((n−2)/(1−r²))` on `n−2` degrees of freedom — with no
tie correction and no exact permutation branch. `slope` and `intercept` are
always the least-squares fit to the **raw** values, so the trend line drawn on
the scatter plot does not change when you switch to Spearman.

That transform is a good approximation for a moderate `n` with few ties. It gets
optimistic in exactly the case single-cell data produces most often: a sparse
gene where thousands of cells share the value 0, so the ranks are dominated by
one enormous tie group. Read `r` in that situation and treat the p-value as
ordering information, not as a calibrated error rate.
:::

:::{important}
The p-value is per page and is not multiple-testing corrected.
If you run many correlations (many variable pairs, many pages), do not treat “p < 0.05” as a global discovery threshold.

For analysis-wide scope and assumptions, see {doc}`01_analysis_mental_model`.
:::

---

## What the plot draws (large datasets)

The plot draws every cell with both values, however many the page has, and the
statistics (`r`, `p-value`, `n`) are of the same cells. The box on the plot gives
that `n`, and beside it how many points are drawn where they are fewer
(`n = 131,636, 500 drawn`):

- on a log axis, the cells above 0;
- with **Show density contours** (off by default, in the expanded view), about 500
  of a page's cells over its density, which is of all of them.

---

## Fast path (practical)

1) Create/select a page you want to analyze
2) Open **Analysis → Correlation**
3) Choose **X axis** and **Y axis**
   - Start with numeric fields (QC) to confirm the workflow.
4) Select one or more pages
5) Optional: **More options** → Method (Pearson or Spearman), Color by
6) Press **Run**
7) Interpret
   - inspect scatter shape,
   - confirm `n` is large enough to trust,
   - consider whether the relationship is driven by a hidden grouping (Color by helps).

---

## Interpretation pitfalls (don’t skip)

### Zero inflation (gene expression)

Many single-cell expression matrices are sparse:
- many cells have exactly 0 for a gene,
- correlation can be dominated by the “zero cloud”.

Practical tips:
- try Spearman if you suspect non-linearity,
- stratify by cell type (Color by or separate pages).

### Confounding and mixture effects

If your page contains a mixture of cell types, you can see strong correlation simply because:
- cell type A expresses both genes high,
- cell type B expresses both genes low.

That can be biologically real, but it’s not “within cell type” correlation.

### Outliers

Pearson is sensitive to outliers.
If a small number of extreme values drive the relationship, consider:
- Spearman,
- or plotting with a log axis (if valid) and **Show density contours**.

### Log scales

Correlation does not automatically log-transform.
If you enable log axes in the plot options:
- values ≤ 0 cannot be shown on a log axis,
- and the visual can differ from the underlying correlation (which is still computed on raw values).

---

## Troubleshooting (Correlation mode)

### Symptom: the run fails with `Too few cells`

The whole message, behind the card's **(i)**, names the page that failed and the
number of its cells that have both values.

Likely causes:
- one or both variables are missing for most cells in that page,
- you picked a gene that is not present in this dataset,
- the page is tiny.

How to confirm:
- read that number — it is the paired finite count, not the page size,
- try a different variable pair (e.g., two QC metrics),
- check page cell counts in **Pages**.

Fix:
- deselect the offending page, or use a larger one,
- pick variables that exist and are populated for those cells,
- ensure gene expression is available for gene variables.

### Symptom: `r` reads `Undefined` (`r undefined` on the plot)

One variable has no variance inside that page, so there is no correlation to
report: the correlation's denominator is zero. The table reads `Undefined`,
the interpretation names the variable (*CD3E is constant in these cells*),
and the plot says `r undefined`. It is not `r = 0` (which would read as
evidence of no correlation); SciPy's `pearsonr` and `spearmanr` return NaN in
the same case.

Likely causes:
- one variable is constant within the page (an all-zero gene is the usual one),
- after rank conversion, Spearman sees a single tie group and the same thing happens.

Fix:
- choose a gene or field with variance in *this* page, not in the dataset overall,
- split pages by a categorical field and re-run.

---

## Interface reference

```{figure} ../../../_static/screenshots/analysis/correlation-results.png
:alt: The Correlation form with Page 1 and Rest of Page 1 selected, X axis S_score and Y axis G2M_score (Numeric fields), More options open on Display with Color by cell_type, and the Run button.
:width: 468px

Correlation on the two cell-cycle scores, both pages selected and points colored
by `cell_type`. **Color by** changes only the coloring; the coefficient is always
computed per page, never per color.
```

```{figure} ../../../_static/screenshots/analysis/correlation-expanded.png
:alt: The expanded Correlation view of S_score against G2M_score: the scatter with its per-page trend lines, the options beside it, and the summary and statistics tables with r, r², p and n per page.
:width: 1440px

Expanded Correlation. **Summary statistics** gives one row per page: `r`, `R²`,
the p-value in exponential notation, and `n` — the number of **paired finite**
values that actually entered the calculation. **Statistical analysis** restates
the same `r` as a direction and a strength band (the band boundaries are in the
(i) beside the correlation method).
```

:::{important}
Read `n` and `r` together. In the capture above, `Rest of Page 1` reports
`r = 0.4671` over `n = 3,434` with `p = 1.063e-185`. That vanishing p-value says
only that the correlation is not zero; the `R² = 0.2182` beside it says the score
explains about 22% of the variance. With tens of thousands of cells, a
scientifically uninteresting `r` of 0.02 will also carry an astronomically small
p-value. **The p-value answers “is it non-zero?”, never “is it big?”**
:::

---

## Next steps

- {doc}`06_analysis_mode_differential_expression_de` (gene-level A vs B differences)
- {doc}`04_analysis_mode_detailed_analysis` (single-variable comparisons with tests)
- {doc}`10_troubleshooting_analysis` (analysis-wide issues: missing expression, slow compute)
