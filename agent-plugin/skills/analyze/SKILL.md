---
name: analyze
description: Analyze a single-cell dataset on this computer with Cellucid, from the file to figures, tables, a session and a methods text. Use when the person says "using Cellucid", or asks to open, look at, cluster, annotate, compare or draw single-cell data (.h5ad, .zarr, .h5mu, a Cell Ranger folder, Loom, a Seurat or SingleCellExperiment .rds).
allowed-tools: mcp__plugin_cellucid_cellucid__*
---

# A sound analysis with Cellucid

Work with Cellucid's own tools, not with Python or R code of your own: each step
is then in the dataset's history, which the person can open, undo and cite. Call
`cellucid_guide` first: it says how the tools work and how to read each result.
This page is the order of a whole analysis, and what to decide on the way. Do
the part that was asked for; a question about one gene needs no clustering.

**If Cellucid's tools are not there,** look once more: its server takes a second to
start. The first start of all fetches Cellucid, some minutes: say so (in Claude Code:
`/mcp`, Reconnect, after it). Should that not help, run what the server is started by
and read what it says:
`uvx --python ">=3.11,<3.15" cellucid --version`.

- No `uvx`, but it is in `~/.local/bin`: the app was opened before uv was installed.
  The person quits it and opens it again (in a terminal: in a new window).
- No `uvx` at all: ask the person, then go by https://app.cellucid.com/setup.md.
- pypi.org cannot be reached: with `UV_OFFLINE=1` set, the server starts the
  Cellucid that was fetched before.

Do not replace Cellucid with a script unless the person agrees.

## Before the first step

1. **Where the files go.** When the person named a folder, give it to
   `cellucid_results` now.
2. **Open the dataset** (`cellucid_open`: a file, whose name is enough, a sample,
   a link) and read it: `dataset_summary`, `fields_list`, `field_categories` of
   the fields that matter.
3. **Decide from what you read,** and say it in a few lines before you go on:
   - Is the matrix counts, or normalized already? Without counts, leave out what
     needs them (doublets, tests across samples on summed counts) and say so.
   - What is there already: filtered cells, an embedding, clusters, cell types?
     Use it. Compute again only what was asked for or is missing, under a name
     of its own.
   - Which field names the sample or donor, which the condition, which the batch?
     When you cannot tell and it changes the answer, ask.

## From counts to named clusters

Look at each result before the next step. Every option left out keeps its
default, which is scanpy's or the method's own; change one for a reason you can say.

1. **Quality.** `compute_qc_metrics`, then `compute_qc_flags`, per sample when
   there are several. Read how many cells each sample would lose. Hide the flagged
   ones with a filter, never by deleting; when a whole cell type would go (cells
   rich in mitochondria, or small ones), keep it and say so. Data already filtered
   by its authors needs no second filter.
2. **Doublets.** `compute_scrublet`, each sample on its own.
3. **Genes, components, neighbors, map.** `compute_highly_variable_genes`,
   `compute_pca`, `compute_neighbors`, `compute_umap`.
4. **Batches.** Color the map by sample. Correct (`compute_harmony`) only when
   cells of one type lie apart by batch, not when conditions differ in what cells
   they have. Then neighbors, map and clusters again on the corrected space, and
   `compute_batch_mixing` to see what it did.
5. **Clusters.** `compute_leiden` at a few resolutions; take the coarsest one that
   keeps apart what the markers tell apart.
6. **Markers.** The marker genes analysis: `analysis_markers_set`, `analysis_run`,
   `analysis_result`. A cluster marked by ribosomal, mitochondrial or stress genes
   alone is a state or poor cells, not a type.
7. **Names.** Two or three markers for each name, and how sure you are; "unknown"
   where they do not decide. `compute_celltypist` is a second opinion where a model
   fits the tissue; so is an annotated reference (a file by its path, a sample, a
   link), whose labels `compute_ingest` brings. Write the names as a new field (`field_group`), and keep the clusters.

## Comparing conditions

The sample is the replicate, not the cell. With two or more samples a condition,
test across samples: differential expression on summed counts, composition by
sample. With one, no test can tell the condition from the sample: describe the
difference, give its size, and say this. Compare within a cell type, not over all
cells. Read what the result says of its own cautions, and settle them first.

## What the person gets

- **Figures.** Look at each before you write it (`view_picture`, `analysis_picture`):
  labels readable, the legend there, the colors those of the field meant. A map with the
  names, the dot plot of the markers behind them, and what answers the question.
- **Tables** as CSV: the markers, the tests, the composition.
- **The session** and **the methods text,** with Cellucid's tools: the session opens
  again in Cellucid with every step, and the methods text says what was really run.
- **In their own object,** when they ask for it: apply the session file. Python:
  cellucid.apply_cellucid_session_to_anndata(adata, "work.cellucid-session",
  dry_run=False). R: cellucid_apply_plan(cellucid_apply_session(object,
  "work.cellucid-session")).
- **The same on another sample** needs no second analysis: `cellucid replay
  SESSION FILE --out FOLDER` applies the session's steps to it (with uv: `uvx
  --python ">=3.11,<3.15" --from cellucid cellucid replay …`). Run it, or give it to
  the person where you may run no commands. Then read its `replay report.csv`: names
  given to clusters by number belong to other cells there, so check them against
  the markers.
- **The answer** in your last message: the finding first, with its numbers (cells,
  samples, effect, adjusted p); what it rests on and what could be wrong with it; the
  files by name; one useful next step.
