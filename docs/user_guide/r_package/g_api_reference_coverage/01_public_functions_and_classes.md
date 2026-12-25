# Public Functions

**Audience:** everyone who calls the package  
**Time:** 5 minutes  
**What you'll get:** the complete public surface of `cellucid-r` on one page

`cellucid-r` exports the functions below. The viewer functions return and
take a viewer (an object of class `cellucid_viewer`, printed with its address
and state); there are no S4 classes or methods.

| Function | What it does | Returns |
|---|---|---|
| `cellucid_prepare()` | Writes a Cellucid-ready AnnData (or, for several assays, MuData) store from an R object (`data =`) or from matrices: a `.zarr` folder (`format = "zarr"`) or one `.zarr.zip` file (`format = "zarr.zip"`) | Invisibly, the absolute path of the written store |
| `cellucid_subsample_cells()` | The cells a Cellucid subsample keeps, the cells the web app opens for the same request and Python's `cellucid.subsample_cells()` gives | An integer vector of 1-based positions |
| `cellucid_transition_drift()` | Computes the drift of every cell in an embedding's coordinates from a cell-cell transition matrix, a vector field to pass to `cellucid_prepare(vector_fields = )` | A double matrix as wide as the embedding |
| `cellucid_view()`, `cellucid_serve()` | Open an object or a file in the viewer (Viewer pane or browser), or serve it for a browser elsewhere | The viewer, invisibly |
| `cellucid_stop()`, `cellucid_stop_all()`, `cellucid_viewers()` | Stop one viewer, every viewer; list the running ones | The viewer; the number stopped; a list |
| `cellucid_<action>()`: one function per action of the viewer (the {doc}`action reference <../../web_app/p_developer_docs/30_action_reference>` counts them), generated from the action catalog -- `cellucid_color_by()`, `cellucid_highlight_cells()`, `cellucid_highlight_clear_all()`, `cellucid_cells_visibility_set()`, `cellucid_camera_reset()`, `cellucid_mapping_set()`, `cellucid_gene_set_save()`, `cellucid_category_rename()`, `cellucid_fields_list()`, `cellucid_history_get()`, `cellucid_history_undo()`, `cellucid_history_redo()`, `cellucid_history_jump()`, `cellucid_view_picture()`, … (each has its help page) | Everything a person can do in the viewer, and every read: one step of the viewer's history, labeled as R's; undo, redo and jumps move the history and record no step (Python's generated `viewer.<action>()` methods) | A request, invisibly; `cellucid_action_result()` collects its outcome |
| `cellucid_act()`, `cellucid_action_result()` | Any action named in data, `cellucid_act(viewer, "color.by", field = ...)` (Python's `viewer.act()`); the outcome of a request (a read's result), or a stop with the viewer's reason; a change that made no history step warns why (class `cellucid_action_not_recorded`; `request$unrecorded`, Python's `ActionRequest.unrecorded`) | A request, invisibly; the outcome |
| `cellucid_library_file()` | A file of your own (a CellTypist model, gene sets, a network, ligand-receptor pairs) for a function that reads the library (`cellucid.library_file()`) | Its name and content, of class `cellucid_library_file` |
| `cellucid_on()`, `cellucid_off()`, `cellucid_selection()`, `cellucid_wait_event()`, `cellucid_wait_ready()`, `cellucid_request_session()`, `cellucid_session_result()` | Events from the viewer: hooks (Python's `viewer.on_*()` and `register_hook()`), the last selection, the next event of a kind (`viewer.wait_for_event()`), readiness, the session (the viewer's history) | See {doc}`../d_viewing_loading/06_hooks_selection_and_sessions` |
| `cellucid_turn()`, `cellucid_last_history_change()`, `cellucid_load_session()`, `cellucid_replay_session()`, `cellucid_load_session_result()` | The viewer's history, live: every action sent while the code runs one turn of the history (Python's `viewer.turn()`); the latest `history_changed` (`viewer.history`); a session file pushed into the viewer, its histories added beside the person's (`viewer.load_session()`), or its steps applied again on this dataset (`viewer.replay_session()`) | The turn's id, invisibly; `list(kind, history, head, step, branch)` or `NULL`; a request, invisibly; `list(history = list(id, name), head)`, with `report` for a replay |
| `cellucid_read_session()`, `cellucid_conversations()` | A `.cellucid-session` file (session format 5) read and checked whole (a newer Cellucid's file refused as newer, never as damaged); the agent conversations it kept with a history, each with the pictures of its figures (`figures`) (Python's `read_session()`, `CellucidSession.conversations()`) | A `cellucid_session`; a list of conversations |
| `cellucid_histories()`, `cellucid_history()`, `cellucid_branches()`, `cellucid_branch()`, `cellucid_groups()`, `cellucid_group()`, `cellucid_steps()`, `cellucid_step()`, `cellucid_step_state()`, `cellucid_step_diff()`, `cellucid_stale()`, `cellucid_notes()`, `cellucid_turns()`, `cellucid_journal()`, `cellucid_methods()`, `cellucid_pseudocode()` | The history a session holds: its histories, branches, groups, steps (of each kind, squashed ones included), the state after a step, what differs between two steps, the stale results, notes, turns, the journal, and a branch as a methods paragraph and as pseudocode (Python's `cellucid.history`: `History`, `Branch`, `Group`, `Step`) | Data frames (one row per record, the columns of Python's tables); records; a named list of state values; text |
| `cellucid_apply_session()`, `cellucid_apply_plan()`, `cellucid_history_applied()`, `cellucid_computed_applied()`, `cellucid_analyses_applied()` | The state at any step of a saved session -- what Compute made (clusters, an embedding, a neighbor graph, when the file carries their values), labels, user-defined fields, highlights, gene sets -- planned (one row per change, `dry_run = TRUE` by default), then applied to the object and recorded; the applies recorded on an object, and the computed results it holds with their recipes (Python's `apply_cellucid_session_to_anndata()`, `ApplyPlan.apply()`, `history_applied()`, `computed_applied()`) | A `cellucid_apply_plan`, or the object (attribute `"cellucid_apply_report"`); the object; a list of apply records; a list of computed results. See {doc}`../d_viewing_loading/06_hooks_selection_and_sessions` |
| `cellucid_pull()`, `cellucid_results()`, `cellucid_subset()`, `cellucid_gene_sets()` | Everything made in the viewer -- highlight groups, labels and clusters, scores, gene sets, the names given to the object's own columns and categories -- onto the object's cell metadata in one call, from a viewer or from the web app's exports; the results themselves; the cells of a group or selection; the gene sets (Python's `viewer.pull()`, `cellucid.pull()`, `viewer.subset()`, `viewer.gene_sets()`) | The object with the columns (`list(data, summary)` with `return_summary = TRUE`); a list of results; the subset; a named list |
| `cellucid_push()`, `cellucid_write_gmt()`, `cellucid_read_gmt()` | A column shown in the viewer as a field (the `field.push` action, Python's `viewer.push()`; a gene set is `cellucid_gene_set_save()`); GMT files (`cellucid.write_gmt()`, `read_gmt()`) | The request, invisibly; the file's path; a named list |
| `cellucid_push_embedding()`, `cellucid_push_graph()` | An embedding (a matrix of 2 or 3 coordinates a cell) or a neighbor graph (a symmetric sparse or dense matrix over every cell) shown in the viewer and kept as one it computed (the `embedding.push` and `graph.push` actions, Python's `viewer.push_embedding()` and `viewer.push_graph()`) | The request, invisibly |
| `cellucid_debug_connection()` | Checks what works between R and an open viewer: the server's routes, the store's range reads, a ping and a debug snapshot over the channel | A list, the report |
| `cellucid_clear_web_cache()` | Removes the web app kept on this computer | The folder removed, invisibly |

## Signature

```r
cellucid_prepare(
  out_path,
  format,
  data = NULL,
  embeddings = NULL,
  dataset_id = NULL,
  dataset_name = NULL,
  obs = NULL,
  obs_colors = NULL,
  var = NULL,
  gene_expression = NULL,
  layers = NULL,
  connectivities = NULL,
  neighbors = NULL,
  spatial = NULL,
  fullres_images = FALSE,
  vector_fields = NULL,
  modalities = NULL,
  gene_identifiers = NULL,
  total_counts = NULL,
  total_counts_over = NULL,
  dataset_description = NULL,
  citation_text = NULL,
  citation_url = NULL,
  source_name = NULL,
  source_url = NULL,
  embedding_defaults = NULL,
  latent_key = NULL,
  obs_keys = NULL,
  var_gene_id_column = NULL,
  vector_field_default = NULL,
  normalize_embeddings = NULL,
  centroid_min_points = NULL,
  modality = NULL,
  priority_seed = 0,
  zarr_format = NULL,
  force = FALSE
)
```

`out_path` and `format` have no default; without `data`, neither do
`embeddings`, `dataset_id` and `dataset_name`. With `data`, every other
argument defaults to what the object holds
({doc}`../e_integrations_recipes/01_seurat_recipe`,
{doc}`../e_integrations_recipes/02_singlecellexperiment_recipe`).
Leaving any of them out is reported, all at once, as
`cellucid_prepare() is missing N required argument(s):` followed by each name
and what a valid value is.

## Arguments by purpose

### Where the store goes

| Argument | Default | Meaning | Explained in |
|---|---|---|---|
| `out_path` | required | A folder ending in `.zarr` for `format = "zarr"`, a file ending in `.zarr.zip` for `format = "zarr.zip"`; a mismatch is refused with the path to write instead; missing parent folders are created | {doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification` |
| `format` | required | `"zarr"` or `"zarr.zip"`. No default: a folder of many small files and one file suit different hosts, and only you know where the store goes. `"zarr"` writes a `.zarr` folder, for GitHub (no file over 100 MB, no LFS); `"zarr.zip"` writes the same store as one `.zarr.zip` file, for everything else: single-file hosts (Zenodo, Figshare, Hugging Face, S3, a lab server), local files, `cellucid serve` and Jupyter. There is no `"h5ad"`: this package writes no HDF5, so it needs no HDF5 library; Python's `cellucid.prepare(format = "h5ad")` writes `.h5ad`. | {doc}`../c_data_preparation_api/index` |
| `zarr_format` | `NULL` (2) | `2` or `3`: the Zarr format of the store; anndata 0.8 and later read format 2, anndata 0.11 and later format 3, the web app both equally fast | {doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification` |
| `priority_seed` | `0` | The seed of the priority order the cells are stored in (a whole number in [0, 2^32 - 1]), so a subsample of the store reads only its own cells; `NULL` stores them in the order given, with no priority record and no `obs['cellucid_original_position']` | {doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification` |
| `force` | `FALSE` | `TRUE` replaces an existing store once the new one is complete; never a folder that is not a Zarr store, nor a symbolic link | {doc}`../c_data_preparation_api/01_cellucid_prepare_overview` |

### Data

| Argument | Default | Stored as | Explained in |
|---|---|---|---|
| `data` | `NULL` | A Seurat, SingleCellExperiment or SummarizedExperiment object, or a matrix of genes × cells, whose contents are every other argument's default; several assays or alternative experiments write a Cellucid-ready MuData | {doc}`../e_integrations_recipes/index` |
| `embeddings` | required without `data` | `obsm[<key>]`, float32, every column | {doc}`../c_data_preparation_api/03_embeddings_and_coordinates` |
| `obs` | `NULL` | `obs`, every column | {doc}`../c_data_preparation_api/04_obs_cell_metadata` |
| `obs_colors` | `NULL` | `uns['<column>_colors']`: Scanpy's colors of categorical `obs` columns, `list(cell_type = c("#1f77b4", ...))`, one a category in its order (a modality's own column by the name the viewer shows, `RNA:leiden`, in that modality's `uns`); from `data`, the colors the object holds for the columns written (`misc`, `metadata(x)`), those that cannot color them left out with a message; given, checked; `list()` writes none | {doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification` |
| `var` | `NULL` | `var`, every column (requires `gene_expression`) | {doc}`../c_data_preparation_api/05_var_gene_metadata` |
| `gene_expression` | `NULL` | `X`, cells x genes, gene-major float32, float64 for integer counts above 2^24 (`csc_matrix` for a sparse matrix, stored zeros dropped) | {doc}`../c_data_preparation_api/06_gene_expression_matrix` |
| `layers` | `NULL` | `layers['<name>']`, each as `X` is stored: names of `data`'s layers or assays (`c("spliced", "unspliced")`), a named list of cells x genes matrices, or for several modalities `list(RNA = c("spliced", "unspliced"))` | {ref}`layers-r-prepare` |
| `connectivities` | `NULL` | `obsp['connectivities']`, float32 `csr_matrix` | {doc}`../c_data_preparation_api/07_connectivities_knn_graph` |
| `vector_fields` | `NULL` | `obsm['<field>_<basis>']` for each embedding `X_<basis>` (`velocity_umap`) | {doc}`../c_data_preparation_api/08_vector_fields_velocity_displacement` |
| `gene_identifiers` | `NULL` | Narrows `X` and `var` to these genes, in this order | {doc}`../c_data_preparation_api/05_var_gene_metadata` |
| `total_counts` | `NULL` | The `obs` column of each cell's total count over all genes (`"nCount_RNA"`; several modalities: `c(RNA = "nCount_RNA")`), recorded in `uns['cellucid']['totalCounts']`; `NULL` writes a counts `X`'s row sums as `obs['total_counts']` | {doc}`../c_data_preparation_api/06_gene_expression_matrix` |
| `total_counts_over` | `NULL` | What that column covers: `NULL` is `"all genes"`; `"source panel"`, every gene of the source's gene panel (more than are stored, not the whole transcriptome); several modalities: one value, or `c(RNA = "source panel")` | {doc}`../c_data_preparation_api/06_gene_expression_matrix` |
| `modalities` | `NULL` | The modalities of `data` to write, in order (all, the active assay or main experiment first, when `NULL`); one name writes an AnnData | {doc}`../d_viewing_loading/07_multimodal_assays` |

### What the dataset says about itself (`uns['cellucid']`)

| Argument | Default | Stored as |
|---|---|---|
| `dataset_id` | required without `data` (or its record) | `uns['cellucid']['id']` |
| `dataset_name` | required without `data` (or its record) | `uns['cellucid']['name']` and `uns['title']` |
| `dataset_description` | `NULL` | `uns['cellucid']['description']` |
| `citation_text`, `citation_url` | `NULL` | `uns['cellucid']['citation']` `text`, `url` (a URL needs its text) |
| `source_name`, `source_url` | `NULL` | `uns['cellucid']['source']` `name`, `url` (a URL needs its name) |

See {doc}`../b_concepts_mental_models/03_dataset_identity_and_reproducibility`.

### Launch defaults (`uns['cellucid']['defaults']`, only the ones you set)

| Argument | Stored key | Meaning |
|---|---|---|
| `embedding_defaults` | `embedding1d`, `embedding2d`, `embedding3d` | The embedding each view dimension shows first: an `obsm` key, or `list(key = , columns = )` with 1-based columns (stored 0-based) |
| `latent_key` | `latentKey` | The latent space (an `embeddings` key, such as `"X_pca"`) the viewer's outlier filter measures in; also stores `outlierQuantiles` (below) |
| `obs_keys` | `obsKeys` | The `obs` columns the viewer shows, in order, and after them the columns Cellucid writes into the file later (every column is stored either way) |
| `var_gene_id_column` | `geneIdColumn` | The `var` column that names genes in the viewer |
| `vector_field_default` | `vectorFieldDefault` | The vector field selected first, by its `vector_fields` name (`"velocity"`), which is also the viewer's field id |
| `normalize_embeddings` | `normalizeEmbeddings` | `FALSE` shows embeddings at their own coordinates |
| `centroid_min_points` | `centroidMinPoints` | The fewest cells a category needs to get outlier quantiles (10 when `NULL`) |
| `modality` | `modality` | The modality a multimodal store opens on (else the first named like gene expression, else the first) |

An argument left at `NULL` writes no key, so the viewer keeps its own choice.

### Outlier quantiles (`uns['cellucid']['outlierQuantiles']`, only with `latent_key`)

| Key | Type | Value |
|---|---|---|
| `latentKey` | text | `latent_key` |
| `minPoints` | int64 | `centroid_min_points`, or 10 |
| `fields` | dict | one float32 array of one value per cell for every `obs` column the viewer shows as categorical (a factor, a character column, a logical column with or without `NA`), in `obs` column order; only a column with a category of at least `minPoints` cells |

Each value is the share of the cell's category at its distance from the
category's center in the latent space, or closer; `NaN` for `NA` and for a
category under `minPoints` cells. `?cellucid_prepare` states the rule, which
Python's `cellucid.prepare()` and the web app follow bit for bit.

## `cellucid_transition_drift()`

```r
cellucid_transition_drift(transition_matrix, embedding, normalize_rows)
```

All three arguments are required.

| Argument | Meaning |
|---|---|
| `transition_matrix` | Cells x cells, finite and non-negative: a `Matrix` sparse or dense matrix with numeric values, or a base numeric matrix; row `i` holds the weights of the cells cell `i` moves to (CellRank's transition matrix, for example) |
| `embedding` | The coordinates the drift is computed in, one row per cell, in any form `cellucid_prepare()` takes for an embedding; every column is used, every value finite and representable in float32 |
| `normalize_rows` | `TRUE` divides every row of `transition_matrix` by its sum (a zero row sum is refused); `FALSE` uses it as given |

It returns `T %*% E - E` (the product divided by the row sums first with
`normalize_rows = TRUE`) as a double matrix with the embedding's dimensions
and dimnames, the computation of Python's `cellucid.compute_transition_drift()`.
Store it with `vector_fields = list(T_fwd = list(X_umap = drift))`; see
{doc}`../c_data_preparation_api/08_vector_fields_velocity_displacement`.

## `cellucid_subsample_cells()`

```r
cellucid_subsample_cells(x, n_cells = NULL, fraction = NULL, method = "uniform", seed = 0,
  groupby = NULL, allocation = "proportional", min_per_group = 0,
  block_size = NULL, basis = NULL, columns = c(1, 2), grid_size = 32)
```

| Argument | Meaning |
|---|---|
| `x` | A Seurat object, a SingleCellExperiment or SummarizedExperiment, a `data.frame` of cells, or the cell count |
| `n_cells`, `fraction` | Exactly one: how many cells, or the share (`n × fraction` rounded half up, exactly, at least 1); every cell or more keeps every cell. One cell is a selection here; the web app opens at least 2 ({ref}`one cell has no coordinate variation to draw <fewest-cells-open>`) |
| `method` | `"uniform"`, `"blocks"`, `"stratified"` or `"spatial"` |
| `seed` | A whole number in [0, 2^32 - 1]; the same seed keeps the same cells |
| `groupby`, `allocation`, `min_per_group` | `"stratified"`: a metadata column name or one value per cell; `"proportional"` or `"balanced"`; a first minimum per category |
| `block_size` | `"blocks"`: cells per block (the web app shows the one it used) |
| `basis`, `columns`, `grid_size` | `"spatial"`: a reduction name or a coordinate matrix; one to three columns; boxes per axis |

It returns the kept cells' 1-based original positions, ascending
(`object[, kept]` takes them). An object read from a Cellucid-ready file holds
its cells in priority order, not their original one: it is refused until
`cellucid_restore_original_order()` puts them back, as `cellucid_pull()`,
`cellucid_subset()` and `cellucid_apply_session()` refuse it. The web app, Python and R follow one specification,
{doc}`../../web_app/p_developer_docs/19_subsampling_specification`, held to one
shared conformance fixture; the computation is native code, so the cells are
the same bit for bit. See also
{doc}`../../web_app/b_data_loading/21_subsampled_loading`.

## The viewer

```r
cellucid_view(data, ..., pane = c("auto", "viewer", "browser", "notebook", "none"), port = 8765L,
              host = "127.0.0.1", allowed_hosts = NULL, serve_web_ui = TRUE,
              web_cache_dir = NULL, web_source_url = "https://app.cellucid.com",
              cache_bytes = NULL, quiet = FALSE)
cellucid_serve(data, ..., port = 8765L, host = "127.0.0.1", allowed_hosts = NULL,
               serve_web_ui = TRUE, web_cache_dir = NULL,
               web_source_url = "https://app.cellucid.com", cache_bytes = NULL,
               quiet = FALSE)
```

`...` takes the arguments of `cellucid_prepare()` that choose what is shown
(for a path: the identity and launch defaults, and `knn_key` and
`expression_source` -- the `obsp` graph drawn and the matrix genes are read
from, `"X"`, `"raw"` or `"layer:<name>"`, as Python's `serve_anndata()` takes
them). See
{doc}`../d_viewing_loading/04_view_in_rstudio_positron`,
{doc}`../d_viewing_loading/05_serve_from_hpc_and_ssh` and
{doc}`../d_viewing_loading/06_hooks_selection_and_sessions`; `?cellucid_view`
has every argument.

## The round trip

```r
object <- cellucid_pull(object, viewer)                 # from an open viewer
object <- cellucid_pull(object, "~/Downloads/exports")  # from the web app's exports
cellucid_push(viewer, object$seurat_clusters, key = "clusters")
cellucid_push_embedding(viewer, Embeddings(object, "pca")[, 1:2], key = "X_pca_2d")
cellucid_push_graph(viewer, object[["RNA_snn"]], key = "snn")
cellucid_gene_set_save(viewer, name = "T cells", genes = c("CD3E", "CD3D"))
t_cells <- cellucid_subset(object, viewer, "Lasso")
```

`cellucid_pull()` writes, with the same names and rules as `cellucid-python`'s
`pull()` ({doc}`../../python_package/g_api_reference_coverage/api/round_trip`):
each highlight group as `cellucid_highlight__<page>__<group>` (`TRUE`/`FALSE`),
each user-defined categorical field (labels, annotations, clusters) as a
factor under its name, each continuous field and score as numbers, each obs
column a computation made in the viewer (Leiden's labels, a QC metric) under
its key as the viewer lists it (a factor with its colors, or numbers), the
visible cells as `cellucid_visible` (`visibility = TRUE`), and the gene sets
under `misc$cellucid$gene_sets` (Seurat), `metadata(x)$cellucid$gene_sets`, or
the `cellucid` attribute of a data frame. When the viewer opened a
subsample, a cell it did not open is `NA`. Columns an earlier pull wrote are
replaced (and removed when their result is gone, `prune = TRUE`); any other
column of the same name stops the call unless `on_conflict = "replace"` or
`"suffix"`. Cells are 1-based positions, as everywhere in this package.
Nothing waits: the viewer sends every result once its dataset opens (and
whenever its channel opens again) and each change after, and
`cellucid_pull()`, `cellucid_subset()`, `cellucid_gene_sets()`,
`cellucid_results()` and `cellucid_selection()` read what it sent, so in a
Jupyter notebook a lasso drawn and `cellucid_pull()` run in the next cell
finds the lasso. `cellucid_push()` and `cellucid_gene_set_save()`, like every
action, send at once and return a request (`cellucid_action_result()` collects
its outcome). A session is asked for with `cellucid_request_session()` and
collected with `cellucid_session_result()` (the session, read and checked) or
planned and applied with `cellucid_apply_session(object, request)` -- the one
way, in a notebook (in a later cell) and outside one.
See `?cellucid_pull`, `?cellucid_push` and `?cellucid_on`.

## Messages

`cellucid_prepare()` reports with `message()` (not a warning) when it makes
repeated cell or gene names unique, for example
`Gene names: 1 duplicate name was made unique, e.g. 'A' → 'A-1'.`, and, with
`data =`, each part of the object it leaves out (`From the Seurat object: ...`).
Each such note is a message of class `cellucid_note` carrying `component` (the
argument the part belongs to), `reason` (a code, such as `"no-encoding"` or
`"one-matrix"`, the same as Python's `prepare()` gives the same case),
`elements` (where each part is in `data`) and `text`; a note about a part an
argument replaces is not said. Python's `prepare()` logs each note as a record
of the logger `cellucid.prepare` carrying the same four fields. Every code, its meaning and which package gives
it are listed in `prepare_note_reasons.json`
(`system.file("prepare_note_reasons.json", package = "cellucid")`), the list
the two packages share. Every other problem stops the call with an error; see
{doc}`02_error_messages_and_exceptions_document_patterns`.
