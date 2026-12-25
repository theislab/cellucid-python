# R Package Guide

This guide documents the **`cellucid` R package** (repo: `cellucid-r`): how to look at a Seurat, SingleCellExperiment or SummarizedExperiment object in the **Cellucid viewer** from R (`cellucid_view()`, in the RStudio or Positron Viewer pane or a browser with no Python, or in a Jupyter notebook's output), bring what you make there back onto the object (`cellucid_pull()`), and how to write it — or matrices and data frames — as a **Cellucid-ready AnnData** (several assays: a **Cellucid-ready MuData**), a standard Zarr store (a `.zarr` folder or one `.zarr.zip` file) that the **Cellucid web app** opens and Python's `anndata` reads.

```{note}
The viewer runs from R: `cellucid_view()` and `cellucid_serve()` serve the
object from memory (in a Jupyter notebook `cellucid_view()` shows it in the
cell's output as a notebook widget, with no server), one function per action
of the viewer (`cellucid_color_by()`, `cellucid_highlight_cells()`, …,
`cellucid_act()`) acts on it as a step of its history, `cellucid_on()` and its
siblings receive events over the viewer's channel, `cellucid_pull()` writes every highlight, label, score and
gene set made in the viewer onto the object and `cellucid_push()` sends a
column into it, `cellucid_read_session()` reads a saved session's histories
(their branches, steps, notes and turns) and `cellucid_apply_session()`
applies any step of one back onto the object, a plan first
({doc}`d_viewing_loading/index`). There is no Shiny or
htmlwidgets integration.

For the web UI experience after opening a store (filtering, analysis, sessions, community annotation), see {doc}`../web_app/index`.
```

:::{admonition} Active package version — 0.9.10
:class: note
<!-- CELLUCID_VERSION -->

Version **0.9.10** is the active Cellucid for R source and documentation <!-- CELLUCID_VERSION -->
version and the CRAN submission release. The
[CRAN package index](https://cran.r-project.org/web/packages/available_packages_by_name.html)
is authoritative for registry availability. Check an installed environment
with `packageVersion("cellucid")`; the {doc}`installation` page gives the
matching CRAN and official-source installation paths.
:::

## Where to start (pick one)

- “I need to install or verify Cellucid for R” → {doc}`installation`
- “I have a Seurat object” → {doc}`e_integrations_recipes/01_seurat_recipe`
- “I have a SingleCellExperiment” → {doc}`e_integrations_recipes/02_singlecellexperiment_recipe`
- “I just have matrices/data.frames” → {doc}`e_integrations_recipes/03_raw_matrices_and_data_frames_recipe`
- “I want to understand what gets written to disk” → {doc}`b_concepts_mental_models/01_what_is_a_cellucid_ready_anndata`
- “I want to add vector fields (velocity/drift overlays)” → {doc}`c_data_preparation_api/08_vector_fields_velocity_displacement`
- “I want a full end-to-end walkthrough” → {doc}`f_notebooks_tutorials/index`
- “I want what I make in the viewer back in my Seurat or SingleCellExperiment object (and my clusters in the viewer)” → {doc}`f_notebooks_tutorials/08_pull_everything_back` and the other notebooks of {doc}`f_notebooks_tutorials/index` (Jupyter, Colab, RStudio; each with a Python twin)
- “Something failed” → {doc}`i_troubleshooting_index/index`

## Chapters (what each folder contains)

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} {octicon}`download;1.5em;sd-mr-1` Installation
:link: installation
:link-type: doc

Install version 0.9.10 from the source currently available to you, verify the <!-- CELLUCID_VERSION -->
loaded package, and diagnose dependency or environment problems.
:::

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Landing Pages
:link: a_landing_pages/index
:link-type: doc

Quick starts and “what is this?” explanations for mixed audiences.
:::

:::{grid-item-card} {octicon}`book;1.5em;sd-mr-1` Concepts & Mental Models
:link: b_concepts_mental_models/index
:link-type: doc

What a Cellucid-ready AnnData store is, how it reaches the browser, plus dataset identity and reproducibility.
:::

:::{grid-item-card} {octicon}`package-dependencies;1.5em;sd-mr-1` Data Preparation API
:link: c_data_preparation_api/index
:link-type: doc

Deep documentation of `cellucid_prepare()` including shapes, dtypes, edge cases, and the store layout.
:::

:::{grid-item-card} {octicon}`browser;1.5em;sd-mr-1` Viewing & Loading
:link: d_viewing_loading/index
:link-type: doc

`cellucid_view()` in RStudio, Positron, a browser or a notebook, over SSH from a cluster, events and sessions back in R; and how to open and host the stores `cellucid_prepare()` writes.
:::

:::{grid-item-card} {octicon}`versions;1.5em;sd-mr-1` Integrations & Recipes
:link: e_integrations_recipes/index
:link-type: doc

Practical recipes for Seurat and SingleCellExperiment (and “raw matrix” workflows).
:::

:::{grid-item-card} {octicon}`device-desktop;1.5em;sd-mr-1` Notebook Tutorials
:link: f_notebooks_tutorials/index
:link-type: doc

Very detailed, notebook-style walkthroughs with lots of “why”, edge cases, and troubleshooting.
:::

:::{grid-item-card} {octicon}`list-unordered;1.5em;sd-mr-1` API Reference Coverage
:link: g_api_reference_coverage/index
:link-type: doc

A map of what parts of the R API are documented where (useful for maintainers and contributors).
:::

:::{grid-item-card} {octicon}`tools;1.5em;sd-mr-1` Developer Docs
:link: h_developer_docs/index
:link-type: doc

Implementation notes, testing/release guidance, and codebase architecture for `cellucid-r` contributors.
:::

:::{grid-item-card} {octicon}`bug;1.5em;sd-mr-1` Troubleshooting Index
:link: i_troubleshooting_index/index
:link-type: doc

Symptom → diagnosis → fix across installation, data preparation, and web app loading.
:::

::::

```{toctree}
:maxdepth: 2
:hidden:

installation
a_landing_pages/index
b_concepts_mental_models/index
c_data_preparation_api/index
d_viewing_loading/index
e_integrations_recipes/index
f_notebooks_tutorials/index
g_api_reference_coverage/index
h_developer_docs/index
i_troubleshooting_index/index
```
