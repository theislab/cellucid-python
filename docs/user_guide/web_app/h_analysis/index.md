# Analysis (Modes, Outputs, Interpretation)

Cellucid’s Analysis panel helps you **turn selections/highlights into interpretable results**:
summary plots, comparisons between groups, and exportable tables/figures.

These pages are written for mixed audiences:
- **Wet lab / non-technical**: click-by-click recipes and “what success looks like”.
- **Computational users**: definitions, assumptions, and interpretation pitfalls.
- **Power users**: caching/state semantics, edge cases, and debugging playbooks.

:::{important}
Analysis results depend on **app state**.

At minimum, always confirm:
- which **view/snapshot** is active,
- what is currently **visible** (filters),
- what groups you’re comparing (**highlight pages** / derived pages),
- and whether the required data (e.g., **gene expression**) is available in your dataset.
:::

:::{tip}
**New here? Read {doc}`11_screenshots` first.** It walks one analysis from a
mouse click to an exported table, in eight numbered steps with a screenshot at
each one, and assumes nothing.

If you’re here because “analysis is empty / missing results”, start with {doc}`10_troubleshooting_analysis`.
:::

---

## Fast path (pick what you’re trying to answer)

| You want to… | Start with | When it’s the right choice | Next page |
|---|---|---|---|
| Get a quick read on a selection/group | Quick | You want a fast “is this different?” summary | {doc}`03_analysis_mode_quick_insights` |
| Inspect distributions and details, a gene in every cell type | Detailed | You need shape/variance/outliers, not just a single number | {doc}`04_analysis_mode_detailed_analysis` |
| See relationships between genes/fields | Correlation | You’re asking “do these move together?” | {doc}`05_analysis_mode_correlation_analysis` |
| Find markers for many groups at once | Marker genes | You want one-vs-rest markers for every group in a categorical field | {doc}`08_analysis_mode_genes_panel` |
| See what sets the samples apart before comparing them | Samples | You have several donors or samples and want to know whether sex, site or depth explains more than your condition | {doc}`23_analysis_mode_samples` |
| Compare genes between two groups | Differential expression | You have gene expression and two pages to compare (A vs B) | {doc}`06_analysis_mode_differential_expression_de` |
| Go from genes to pathways and processes | Enrichment | You have a Marker genes or Differential expression result, or gene programs, and ask what their genes have in common | {doc}`21_analysis_mode_enrichment` |
| Put two results side by side | Compare results | You have the response of two cell types, or two tests of one question, and want to see where they agree | {doc}`25_analysis_mode_compare_results` |
| Check a marker panel across groups | Dot plot | You have genes and want mean expression and % expressing per group | {doc}`13_analysis_mode_dot_plot` |
| Compare QC metrics, scores or activities across groups | Dot plot, with **Numeric fields** | You have numbers of the cells and want each one's mean, share or distribution per group | {doc}`13_analysis_mode_dot_plot` |
| Score a curated gene program | Gene signature | You have a predefined gene set (pathway/module) | {doc}`07_analysis_mode_gene_signature` |
| See which cell types may talk to each other, and by which ligands and receptors | Communication | You ran Ligand-receptor, a method of Compute, on your cell types | {doc}`22_analysis_mode_communication` |
| See which cells are the tumor's, and which gains and losses of chromosome arms they carry | Genome heatmap | You ran Copy number, a method of Compute, against normal cells | {doc}`24_analysis_mode_genome_heatmap` |
| Compare cell-type proportions between conditions, or follow them along a number | Composition | You have cell types, samples and a condition (disease vs healthy) or a number of the samples (age, dose, days) | {doc}`12_analysis_mode_composition` |
| See which T or B cells are expanded, compare it between conditions, and which groups share clones | Clones | You have a field of clones, or Cell Ranger's `filtered_contig_annotations.csv` (or an AIRR table) to make one of | {doc}`26_analysis_mode_clones` |

The names in the second column are the labels the app itself uses, exactly as
they appear in the panel. The panel groups its rows by what they ask about:
**Genes** (Marker genes, Differential expression, Enrichment, Dot plot, Gene signature),
**Cells** (Samples, Composition, Clones, Communication, Genome heatmap) and **Explore** (Quick, Detailed, Correlation).

---

## Compute: calculating new data

The analyses above answer a question with a table or a plot. **Compute**
calculates new data and adds it to the dataset, as scanpy does, in
families: Prepare (from a count matrix to a latent space), Integration (batches
evened out or joined), Neighbors and
embeddings, Tissue (which cells lie side by side in each section, which types and how far that reaches, which genes follow it, and which niches it has),
Clustering, Trajectory, Scores, Quality, Conditions, Perturbation
(how far each perturbation of a screen lies from its control), Cell types
(each cell named by a trained model, or mapped onto a reference dataset) and
Ligand-receptor (the ligands and receptors the cell types express
together);
{doc}`14_compute_methods` lists each method, what it stands for (in scanpy,
Palantir, harmonypy, bbknn, decoupler, cNMF, LIANA, CellTypist, scikit-learn, scib, miloR,
squidpy or pertpy) and what it adds. What it adds is colored by, filtered, shown in views and analyzed
like the data the file stores, and a raw count matrix with no embedding is
where it starts.

- What each method computes, its options and how it differs from scanpy: {doc}`14_compute_methods`
- Every option, default, key and number, generated from the app's method list: {doc}`15_compute_method_reference`
- From a raw 10x file to named clusters, step by step: {doc}`16_tutorial_counts_to_clusters`
- A trajectory on the Pancreas sample, from a root to the genes along each lineage: {doc}`17_tutorial_trajectory_pancreas`
- Refining an atlas at full size on Suo, sub-clustering by drawing on the plot, checking doublets and saving into the folder: {doc}`18_tutorial_refine_atlas`
- An agent clusters the He atlas from its scVI latent, finds markers and PAGA, and shows them as figures you can reopen, export, share and replay: {doc}`19_tutorial_agent_atlas`
- Cell types a model predicts, put to a vote with colleagues, from a file without labels: {doc}`23_tutorial_labels_and_votes`
- Surface proteins beside the RNA: clusters of both, a gate on two proteins, and each protein's background from the raw file: {doc}`27_tutorial_surface_proteins`
- Published gene sets, networks, interactions and models of cell types, what is downloaded and when, and a file of your own: {doc}`20_gene_set_library`

---

## Related concepts (worth skimming first)

- Defining groups: {doc}`../f_highlighting_selection/index`
- Restricting what’s visible: {doc}`../e_filtering/index`
- Loading gene expression (and why it can be missing): {doc}`../b_data_loading/index`
- Exporting plots and publication figures: {doc}`../k_figure_export/index`
- Saving/restoring analysis state (sessions): {doc}`../l_sessions_sharing/index`

---

## Interface reference

```{figure} ../../../_static/screenshots/analysis/analysis-panel-modes.png
:alt: The Analysis panel with every analysis collapsed, in four groups: Genes (Marker genes, Differential expression, Enrichment, Compare results, Dot plot, Gene signature), Cells (Samples, Composition, Clones, Communication, Genome heatmap), Explore (Quick, Detailed, Correlation) and Compute (thirteen rows, from Prepare to Computed); each row carries a chevron and an (i), and the rows of the first three groups a copy-window button.
:width: 532px

The Analysis panel shows its analyses in three groups, each analysis with its own
validated inputs and result area, and the computations under them in **Compute**.
The icon on the row of an analysis undocks it into a floating window; the chevron
opens it in place.
```

---

## Recommended reading order

1) {doc}`11_screenshots` — **one analysis from start to finish**, in eight
   screenshotted steps. Start here if you have not used the panel before.
2) {doc}`01_analysis_mental_model` (what analysis operates on + what is cached)
3) {doc}`02_analysis_ui_overview` (where things live; sidebar vs expanded; copy/restore behaviors)
4) Mode pages (`03`–`08`, `12`, `13`, `21`–`23`, `25`) for the specific analysis you need
5) {doc}`09_exporting_analysis_results` (tables/plots, what is reproducible)
6) {doc}`10_troubleshooting_analysis` (symptom → diagnosis → fix)

```{toctree}
:maxdepth: 1
:hidden:
:glob:

11_screenshots
[0-9]*
```
