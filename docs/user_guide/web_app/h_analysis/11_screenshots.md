# Your first analysis, from a click to a table

This page is one continuous walkthrough: a cell group is made, a mode is chosen,
it is configured, it runs, the result is read, one setting is changed, and the
answer leaves the browser. Every screenshot below is a frame of that single
session, in order, on the same dataset.

If you have never used the app before, start here and do the steps as you read
them. Nothing on this page assumes you have read the mode pages first.

:::{admonition} What was captured, exactly
:class: note

- **Dataset:** the built-in **Pancreatic endocrinogenesis (scVelo)** sample —
  3,696 cells, 3,753 genes, 8 cell types. Choose it among the samples of the
  window Cellucid begins with (with another dataset open: **Session › Open data ›
  Sample dataset**).
- **View:** 2D embedding, colored by `cell_type`, light theme.
- **Window:** 1440 × 1000 CSS pixels, captured at 2× pixel density.
- **Group used throughout:** one annotation group — the 262 `Ngn3 low EP` cells —
  as **Page 1**, with its complement **Rest of Page 1** (3,434 cells).

Your own numbers will differ if you select a different group. The shapes of the
screens will not.
:::

---

## Step 1 — Turn a click into a group

Analysis never operates on "what I am looking at". It operates on **pages**:
named, explicit sets of cells. Until at least one page has cells in it, every
analysis mode is empty, and that is the single most common reason a first-time
user thinks analysis is broken.

Making a page takes two actions, and **both are required**:

1. In **Coloring & filtering**, choose a field under **Categorical fields** —
   `cell_type` here. Same category reads the clicked cell's value on the
   active field, so with no active field the tool never starts.
2. In **Highlighting**, leave the tool on **Same category**, then
   **Alt+click** any cell. Every cell sharing that cell's annotation value is
   picked up at once. The panel now reads `Step 1: 262 cells`.

```{figure} ../../../_static/screenshots/analysis/life-01-confirm-a-selection.png
:alt: The Highlighting panel with the Same category tool chosen and a pending step reading "Step 1: 262 cells" with Confirm, undo, redo and Cancel, above Page 1, which still holds no cells. The pointer is on Confirm.
:width: 532px

A selection is a **pending step** until you confirm it. Note that `Page 1` still
reads `(0)` and the group list below still says "No cells highlighted" — the 262
cells are staged, not saved.
```

Press **Confirm**. Only now does Page 1 acquire cells.

```{figure} ../../../_static/screenshots/analysis/life-02-two-pages-ready.png
:alt: The same Highlighting panel after Confirm: Page 1 holds 262 cells, and the list below it reads 262 cells highlighted with CSV, .h5ad and Clear, above the confirmed group, Ngn3 low EP with its count 262, its checkbox and remove button.
:width: 532px

After **Confirm**, `Page 1` holds 262 cells and the group appears in the list
below with its own enable and remove controls. Analysis can now see it.
```

:::{tip}
You get a second page for free. Every base page has a derived complement called
`Rest of <page>` — here `Rest of Page 1`, the other 3,434 cells. That is enough
to run a two-group comparison without selecting anything else.
:::

---

## Step 2 — Choose a mode

Open the **Analysis** section. It lists its modes in three groups (Genes,
Cells, Explore), all collapsed, and the computations in a fourth, Compute.
Opening one closes the others, so exactly one mode is active at a time.

```{figure} ../../../_static/screenshots/analysis/analysis-panel-modes.png
:alt: The Analysis panel with every analysis collapsed, in four groups: Genes (Marker genes, Differential expression, Enrichment, Compare results, Dot plot, Gene signature), Cells (Samples, Composition, Clones, Communication, Genome heatmap), Explore (Quick, Detailed, Correlation) and Compute (thirteen rows, from Prepare to Computed); each row carries a chevron and an (i), and the rows of the first three groups a copy-window button.
:width: 532px

The modes, above the rows of **Compute**. Each mode carries a **copy** button,
which undocks it into a floating window, and a chevron, which opens it in place.
```

| Mode | Runs | Needs | Answers |
| --- | --- | --- | --- |
| **Quick** | automatically | one page with cells | "What is in this group?" |
| **Detailed** | automatically | one variable, over pages or the groups of a field | "How does this variable differ between my groups?" |
| **Correlation** | on **Run** | two continuous or gene variables | "Do these two move together?" |
| **Differential expression** | on **Run** | two groups of cells (pages or categories), gene data | "Which genes separate group A from group B?" |
| **Enrichment** | on **Run** | a Marker genes or Differential expression result (made first when missing), or gene programs | "Which pathways do these genes have in common?" |
| **Compare results** | on **Run** | two results of Marker genes, Differential expression or Enrichment | "Do these two results agree?" ({doc}`25_analysis_mode_compare_results`) |
| **Gene signature** | on **Run** | one or more gene sets | "How strongly does this program score per cell?" |
| **Marker genes** | on **Run** | a categorical field, gene data | "What marks every group at once?" |
| **Samples** | on **Run** | a field of samples; cell types, gene data | "What sets my donors apart, and is it what I compare?" ({doc}`23_analysis_mode_samples`) |
| **Dot plot**, **Composition** | on **Run** | genes and a field / samples and conditions | see {doc}`13_analysis_mode_dot_plot`, {doc}`12_analysis_mode_composition` |
| **Clones** | on **Run** | a field of clones, or a file of receptors | "Which of my T or B cells are expanded, and do my tissues share them?" ({doc}`26_analysis_mode_clones`) |
| **Communication** | nothing: it draws what Compute's **Ligand-receptor** found | a Ligand-receptor result | "Which cell types may talk to each other, and by what?" ({doc}`22_analysis_mode_communication`) |
| **Genome heatmap** | nothing: it draws what Compute's **Copy number** found | a Copy number result | "Which cells are the tumor's, and what do they gain and lose?" ({doc}`24_analysis_mode_genome_heatmap`) |

Quick and Detailed recompute as you change a control, and Communication and
Genome heatmap draw their result again. Every other mode is a form that ends in **Run**: essentials first, everything else under a collapsed **More
options** (see {doc}`02_analysis_ui_overview`).

We will follow **Differential expression**, because it is the mode with the most
moving parts. The others are the same shape.

---

## Step 3 — Configure it

Open **Differential expression**. The essentials ask for three things:
**Compare** (Pages, here), **Group A** and **Group B**.

```{figure} ../../../_static/screenshots/analysis/de-page-selection.png
:alt: The top of the Differential expression form: Compare set to Pages, Group A reading Page 1 and Group B reading Rest of Page 1.
:width: 464px

**Group A vs Group B.** Two different pages that share no cell. The base page
and its `Rest of` complement are the simplest valid pair. Until the pair is
valid, Run is disabled and the line above it says why.
```

**Which page goes in A?** The sign convention follows A: a gene with positive
log₂ fold change is higher in **Group A**. Put the group you are characterizing
in A and the background in B, and "upregulated" then means what you expect;
**Swap A and B** exchanges them.

**Replicates** stays at None (cells) here; a sample field makes it a pseudobulk test.
**More options** can stay collapsed. It holds the cells to compare within, the
test (Wilcoxon rank-sum by default; two t-tests), the p-value convention, the
multiple-testing correction, the expression matrix, the fold change, the filters and the labels — every
default is in the table on {doc}`06_analysis_mode_differential_expression_de`.
There are no performance settings: the run sizes itself.

The form's last line, **Values: Normalized · log1p**, says what is tested: this
sample stores counts, so for the test each cell's counts are divided by its total
and log-transformed, whatever the view shows
([Values tested](08_analysis_mode_genes_panel.md#values-tested)).

---

## Step 4 — Let it run

Press **Run**. The line above it says what the run is doing and how far it is, and
**Cancel** lies on the button's right end; what the run covers is behind the
line's **(i)**.

```{figure} ../../../_static/screenshots/analysis/de-running.png
:alt: The Differential expression panel while it runs: the Run button disabled, the line above it saying Testing genes with the share done, and Cancel on the button's right end.
:width: 488px

The first step, `Testing genes`: every gene is read and tested, counted as it goes.
Step 2, `Applying multiple testing correction`, adjusts the false-discovery rate
across all of them at once and is usually over in an instant.
```

**Cancel** stops the run, its reads and its computations, and keeps nothing; the
line then reads `Canceled after …`, and **Run** is on again.
Changing the form while a run is in flight does not stop it: the result arrives
dimmed, its line saying **Out of date**, so a result that no longer matches the form is
never mistaken for one that does.

---

## Step 5 — Read the preview

When the run finishes, a small volcano plot appears below the form, with an
**Expand** button under it.

```{figure} ../../../_static/screenshots/analysis/de-sidebar-result.png
:alt: The sidebar result of a differential expression run: a small volcano plot with the genes up in Page 1 in red on the right, those down in blue on the left and the rest gray, two of its genes named, and the Expand button below it under the pointer.
:width: 440px

The sidebar preview is a **glance**, not a workspace. At 224 pixels wide the plot
is confirmation that the run produced something; the numbers live in the full
view. There is no legend here because the band under the axis fits the tick
labels and the axis title *or* the legend, and an unlabeled axis is worse than
an unkeyed volcano.
```

:::{important}
The sidebar shows the plot and one line naming what was compared. Summary
statistics, the gene table and every export live **exclusively** in the expanded
view. If you are looking for a number and cannot find it, you have not expanded
yet.
:::

The **Expand** button is the only way in. The preview itself is not clickable,
and the button is a real button: you can reach it with `Tab` and open the full
view with `Enter` or `Space`.

---

## Step 6 — Open the full view

```{figure} ../../../_static/screenshots/analysis/de-volcano-expanded.png
:alt: A large modal headed Differential expression: Page 1 vs Rest of Page 1: a volcano plot with six of its genes named ("6 of 15 gene names fit") over a legend reading Up (303), Down (411) and Not significant (3,039), an Export row of PNG, SVG, PDF and CSV buttons above the Plot options on the right, a Summary statistics table bottom-left, and a Statistical analysis table of the top genes bottom-right.
:width: 1440px

The expanded view has four regions: the **plot**, the **options** column (which
also carries the export row), **summary statistics**, and **statistical
analysis**. Every mode uses this same four-region layout. The dotted seams between
them are drag handles.
```

Read it in this order.

**The volcano.** Horizontal position is log2 fold change: right means higher in
Group A, left means higher in Group B. Vertical position is `−log₁₀` of the
adjusted p-value, so higher up means more statistically confident. Genes that
pass the filters are colored — red on the right, blue on the left — and
everything else is gray. The dashed lines are the filters themselves.

**Summary statistics.** Worth reading carefully.

```{figure} ../../../_static/screenshots/analysis/de-fdr-denominator.png
:alt: The statistics table of an expanded differential expression result: Genes tested, Not tested, Significant at the adjusted-p and |log2FC| thresholds, Up in A, Down in A, the p-value convention, Multiple testing (Benjamini-Hochberg), the expression matrix and the fold change.
:width: 1382px

The multiple-testing correction is applied over **genes tested**, not over the
size of the gene panel. Both numbers are shown so the false-discovery rate can be
reconstructed from this table alone.
```

- **Genes tested** — genes that produced a p-value. This is the number the
  correction divided by.
- **Not tested (fewer than 2 cells with a value)** — genes one of the two groups
  had fewer than 2 measured cells for. They have no p-value and are not part of
  the correction.
- **Significant** — tested genes passing **both** **Max adjusted p** and **Min
  |log2FC|**. The row label restates the two values in force.
- **Up in A / Down in A** — significant genes split by the sign of the fold
  change.
- **Multiple testing**, **Expression matrix**, **Fold change** — what the run
  used (and **p-values** for Wilcoxon, **Replicates** for a pseudobulk run).

**The gene table.** Every significant gene with its score, log₂ fold change,
adjusted p and the share of each group’s cells expressing it, highest score first:
the genes up in A lead, those up in B close the table.

In this run, the genes at the foot of the table include `Cpe`, `Chga` and `Syt13`,
all strongly *lower* in Group A. That is the expected answer: Page 1 is a progenitor
population that has not yet switched on the genes with which the endocrine cells
filling much of the rest process, store and release their hormones.

---

## Step 7 — Change one setting and watch the answer move

Nothing is recomputed when you change a filter. The test statistics were fixed
the moment the run finished; the filters only decide which genes get called
significant, get colored, and get listed. Changing them is instant and lossless,
in the form or at the top of the expanded view’s options.

Change **Min |log2FC|** and compare.

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-a.png
:alt: A volcano plot at a log2 fold-change threshold of 0.5, with broad red and blue clouds of colored points either side of a narrow gray band, and a legend below the axis title counting each color.
:width: 1440px

**|log₂FC| ≥ 0.5** — a permissive cutoff. 914 genes are called: 412 up and
502 down.
```
:::

:::{grid-item}
```{figure} ../../../_static/screenshots/analysis/volcano-threshold-b.png
:alt: The same volcano plot at a log2 fold-change threshold of 3, with the threshold lines pushed far apart and almost every point now gray, and a legend below the axis title counting each color.
:width: 1440px

**|log₂FC| ≥ 3** — a strict cutoff. The same run now reports 197 significant
genes instead of 914, all but 2 of them downregulated.
```
:::
::::

This is worth internalizing: **"how many genes are significant" is a statement
about your thresholds as much as about your data.** If a volcano looks empty,
check the cutoffs before concluding there is nothing there — that is the single
most reported analysis surprise.

The other controls behave the same way:

- **Max adjusted p** — any value from 0 to 1 (0.05).
- **Min % expressing in any group** — hides genes expressed in few cells of
  every group.
- **Strongest genes to name** — how many gene names the plot draws beside your
  own (**Always name**); one that would cover another is left out, and the plot
  says how many fit.
- **Point size**, **Show threshold lines**, **Color scheme** — appearance only.

---

## Step 8 — Take it with you

The **Export:** row sits at the top of the options column, in the expanded view
only.

```{figure} ../../../_static/screenshots/analysis/export-toolbar.png
:alt: The export row of an expanded analysis result: an Export label followed by PNG, SVG, PDF and CSV buttons.
:width: 438px

The same formats in every mode: **PNG**, **SVG**, **PDF**, **CSV**.
```

- **PNG** — a raster image of the plot as drawn.
- **SVG** — the same plot as vector art, for figure assembly.
- **PDF** — the same as the SVG, its fonts inside, for a manuscript.
- **CSV** — the numbers, under the picture’s name. For Differential expression
  the file has scanpy’s column names: `names, scores,
  logfoldchanges, pvals, pvals_adj, pct_nz_group, pct_nz_reference, auroc,
  mean_a, mean_b, n_a, n_b`; the two means' columns also name the values tested
  (`mean_a · log1p(norm.)`).

:::{warning}
The CSV holds **every gene**, not just the ones passing your current filters,
and it does **not** record which groups A and B were, which test you chose, or
what the filters were. Write that down alongside the file
or you will not be able to reconstruct the run later. See
{doc}`09_exporting_analysis_results` for every mode's schema.
:::

To keep the setup and the result, save a session — see
{doc}`../l_sessions_sharing/index`. Settings are restored, and so are the
results of differential expression, marker genes, signatures, correlation, dot
plot, samples and composition; Quick and Detailed views are recomputed from their settings.

---

## The same arc in the other modes

Steps 2 and 5–8 are identical everywhere. Only the middle changes.

| Mode | What you configure | What the preview shows | What the full view adds |
| --- | --- | --- | --- |
| {doc}`Quick <03_analysis_mode_quick_insights>` | nothing | composition bars and a statistics table | — (Quick has no expanded view) |
| {doc}`Detailed <04_analysis_mode_detailed_analysis>` | one variable, plot type, pages or a field to group by | the plot | summary table + statistical tests + export |
| {doc}`Correlation <05_analysis_mode_correlation_analysis>` | X, Y, pages; method and color-by under More options | the scatter | per-page `r`, `r²`, `p`, `n` + strength reading + export |
| {doc}`Gene signature <07_analysis_mode_gene_signature>` | gene sets, pages; method and display under More options | the distribution | per-page summary + between-page tests + gene chips + export |
| {doc}`Marker genes <08_analysis_mode_genes_panel>` | Group by, compare against; groups, test, filters, ranking under More options | a ranked list, heatmap or clustered heatmap | the sortable per-group table, heatmap options + CSV, all genes CSV, GMT |

---

## Next steps

- The vocabulary underneath all of this: {doc}`01_analysis_mental_model`
- Where every control lives: {doc}`02_analysis_ui_overview`
- When a result looks wrong: {doc}`10_troubleshooting_analysis`
