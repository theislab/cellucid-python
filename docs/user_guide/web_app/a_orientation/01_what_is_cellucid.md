# What is Cellucid?

**Audience:** everyone (wet lab → computational → developer)  
**Time:** 5–10 minutes  
**What you’ll learn:**
- What Cellucid is (and is not)
- The “mental model” that makes the UI predictable
- How the web app relates to `cellucid-python`
- What state exists (and what gets saved)

---

## Cellucid in one sentence

Cellucid is a free, open-source web app to **explore and analyze single-cell data in your browser**: open a count matrix or an annotated file, find cell types, compare conditions and samples, and make figures.

---

## What it does (three explanations, pick your depth)

::::{tab-set}

:::{tab-item} Wet‑Lab / Non‑Technical

You can think of Cellucid as a workbench for your cells:

- you open a dataset (your own file, one someone prepared for you, or a sample),
- you color the cells by a label or a gene,
- you find the cell types and the genes that mark them,
- you compare groups: treated and control, patients and healthy donors,
- and you export a figure or a table, or save a session to share.

Cellucid is designed so you can get results without writing code, but you can still collaborate with computational colleagues who prepare the data.
:::

:::{tab-item} Computational / Power User

Cellucid is an interactive viewer for an **AnnData file** (`.h5ad` or Zarr), opened from your disk, from a link, or through a server. It also opens MuData (`.h5mu`, MuData Zarr), Loom, 10x Cell Ranger `.h5` files and `outs/` folders, Xenium output folders, SpatialData Zarr stores, MatrixMarket folders and Seurat / SingleCellExperiment objects (`.rds`, `.rda`), reading each as AnnData (see {doc}`../b_data_loading/07_file_format_expectations`). It supports:

- multiple embeddings (1D/2D/3D) with fast switching,
- categorical + continuous metadata fields (`obs`) and gene expression (`var`),
- per‑view filters and per‑view highlights (to compare hypotheses),
- analysis modules that operate on the current highlights/selection,
- Compute: new data calculated in the browser, in families (Prepare, Integration, Neighbors and embeddings, Tissue, Clustering, Trajectory, Scores, Quality, Conditions, Perturbation, Cell types, Ligand-receptor), from a raw count matrix or a stored latent space, and added to the dataset under scanpy's and Palantir's keys ({doc}`../h_analysis/14_compute_methods`),
- deterministic exports (figures, sessions) intended for reproducibility.

The core principle is that *the UI is a thin layer over a state machine*: if you know what state is “global” vs “per view”, you can predict the behavior.
:::

:::{tab-item} Developer / Deep

Cellucid (web) is a stateful UI + WebGL viewer:

- **Data model:** dataset → embeddings → fields → per‑view contexts → artifacts (figures/sessions).
- **Performance model:** big arrays (positions/colors/visibility) are GPU‑resident; UI changes try to avoid hot‑path allocations.
- **Persistence:** every change is a step of the dataset's history
  (**State › History**: undo, redo, branches), kept in this browser
  as it is made; **Save…** (under **State › Session**) writes the history,
  the current state only or the steps only as one `.cellucid-session` file
  (session format 5), checked whole when it is loaded, and its steps replay
  on another dataset.
- **Integration:** `cellucid-python` and `cellucid-r` write a Cellucid-ready AnnData (`prepare()` / `cellucid_prepare()`) and serve data to the viewer, driving it from code (commands, events, selections): `show_anndata()` / `cellucid serve` in Python, `cellucid_view()` / `cellucid_serve()` in R.

If you’re trying to reason about edge cases, start from the UI glossary ({doc}`04_ui_glossary_terminology`) and the “Core interactions” section ({doc}`../c_core_interactions/index`).
:::

::::

---

## The Cellucid mental model (learn this once)

Five nouns, in the order they nest. Learning them here is the quickest way to
predict what changes when you click.

- **Dataset**: the loaded data bundle (points + metadata + optional gene expression).
- **Embedding / dimension (1D/2D/3D)**: where points live in space (UMAP/tSNE/etc).
- **Field**: something you can color by (categorical/numeric metadata or gene expression).
- **View**: a panel showing the dataset with one embedding, its own camera, fields and filters; highlights are shared by every view.
- **Live view vs snapshot view**: live is your “working” view; snapshots are “kept” panels for comparison.
- **Artifacts**: exports (figures) and saved sessions (`.cellucid-session`) for sharing/reproducibility.

One dataset carries several embeddings; a view picks one embedding and one
field; artifacts are what you take out of a view. Every term above, plus the
loading vocabulary, is defined against the app's own labels in
{doc}`04_ui_glossary_terminology`.

---

## What Cellucid is not (important expectations)

Cellucid intentionally does **not** try to be everything:

- It is not a full analysis notebook replacement (it’s an interactive viewer with targeted analysis modules; it computes the usual pipeline's steps itself, from QC and gene selection through PCA, batch correction ({ref}`compute-integration`), neighbors, a UMAP and clusters to a trajectory, gene scores, doublets, ambient RNA, quality checks and condition enrichment; what it has no method for is done in Python or R before the file is opened).
- It is not a data-cleaning tool; if your inputs are malformed (NaNs, wrong shapes, mismatched cell order), the correct fix is usually upstream in data preparation.
- It is not a genome browser; gene expression support is for coloring/analysis, not raw read inspection.
- It is not a secure multi-user database by default. For multi-user label workflows, use **Community annotation** (GitHub-backed) rather than “sending a screenshot around”.

---

## Relationship to `cellucid-python` (how data gets into the browser)

Most non-demo workflows look like this:

1) **Have** an AnnData file (`.h5ad`, a `.zarr` folder or a `.zarr.zip`), or
   one of the other formats the app reads (MuData, Loom, 10x, MatrixMarket,
   an R object). Any of them opens; `cellucid.prepare()` writes an AnnData
   laid out for the fastest gene reads, with its name, citation and defaults
   stored in `uns['cellucid']`.
2) **Open** that file in the Cellucid web app — from your disk, from a link,
   or through a server that hands it to the browser.
3) **Explore**: switch embeddings, color by fields, filter, highlight.
4) **Save / export**:
   - figures for papers,
   - a `.cellucid-session` file (the history of every step) for
     reproducibility and sharing, and a methods paragraph or a printed report
     of what you did ({doc}`../m_state_history/04_tour_methods_and_report`).

Step 1 is not Python-only: `cellucid_prepare()` in the R package writes the same
Cellucid-ready AnnData from a Seurat or SingleCellExperiment object (or from
matrices and data frames), and the browser cannot tell which language wrote it.
See {doc}`../../r_package/index`.

If you’re choosing a workflow, use the decision tree: {doc}`05_which_workflow_is_for_me_decision_tree`.

---

## State & persistence (what gets remembered)

Cellucid is a **stateful application**. Most UI actions modify state such as:

- camera position + navigation mode,
- active fields (what you are coloring by),
- filters/outlier thresholds,
- highlight groups/pages,
- view layout and per‑view contexts.

Each of those changes is one step of the dataset's history, which you can
undo, branch from and replay as a tour ({doc}`../m_state_history/index`).
The history lives in three places:

1) **This tab**: the history you are working on.
2) **This browser**: every step, written a moment after you make it (on by
   default), so a crash or a closed tab loses at most the change of its last
   moment; reopening the dataset offers to continue ({doc}`../m_state_history/03_saved_states_and_autosave`).
3) **A session file** (**State › Session › Save…** → `.cellucid-session`):
   the history you choose, to reopen on any machine or share with
   collaborators.

Small browser preferences (for example antialiasing) stay in `localStorage`;
they are conveniences, not a reproducibility mechanism.

If you care about reproducibility, keep the **session file and exported
figures**, and paste the methods paragraph Cellucid writes for you.

---

## Troubleshooting (starter set)

If you’re blocked immediately:

- If you see “This browser cannot run Cellucid” or the canvas is blank: go to {doc}`02_system_requirements`.
- If the UI loads but you can’t move the camera: go to {doc}`../c_core_interactions/06_troubleshooting_core_interactions`.
- If you can move the camera but no data appears: go to {doc}`../b_data_loading/index` (data loading section).

---

## Next steps

- New user: {doc}`03_quick_tour_60_seconds`
- Confused by terms: {doc}`04_ui_glossary_terminology`
- Ready to learn navigation + multiview: {doc}`../c_core_interactions/index`
