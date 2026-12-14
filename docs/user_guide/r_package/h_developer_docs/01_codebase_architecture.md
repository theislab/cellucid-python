# Codebase Architecture

**Audience:** contributors  
**Time:** 10 minutes  
**What you'll get:** what each source file does, and how one call flows through them

`cellucid-r` has three parts that share one core: the writer
(`cellucid_prepare()`), the viewer (`cellucid_view()`, `cellucid_serve()` and
the functions that talk to an open viewer, one per action of the viewer),
and the session reader (`cellucid_read_session()`, the history's reading functions, `cellucid_apply_session()`). The core is the **dataset plan**: every
component checked once and a function that puts the whole store into a
backend, a folder, a ZIP file or memory. One plan for both writing and serving
is what makes the served store the same bytes as the written one.

Everything is base R plus a hand-written Zarr (format 2 and 3) and ZIP writer
and a few C routines. The imports are `jsonlite` (JSON), and `httpuv`, `later`
and `curl` for the viewer; `Matrix`, `SeuratObject`, `SingleCellExperiment`,
`SummarizedExperiment`, `S4Vectors` and `DelayedArray` are suggested, each
loaded only when an object of its class arrives; so is `BPCells` (not on CRAN,
so not declared), whose matrices are read through their own methods.

## Files

### The writer and the plan

| File | Responsibility |
|---|---|
| `R/cellucid_prepare.R` | The exported `cellucid_prepare()`: reports every missing required argument at once, then checks `format`, `zarr_format` and `force`, resolves `out_path`, builds the dataset components, plans the dataset, and writes it. |
| `R/dataset-from.R` | What a Seurat, SingleCellExperiment or SummarizedExperiment object holds, as the plan's components: `obs`, `obsm['X_<name>']` (scater's `PCA`, `UMAP`, `TSNE`, `DiffusionMap` as `X_pca`, `X_umap`, `X_tsne`, `X_diffmap`: `inst/reduced_dim_names.json`; a reduction the object's record says an apply wrote under its own key, `DM_EigenVectors`, read back under it, `.recorded_reduction_keys`; a reducedDim or reduction with a table's column names as an obsm data frame, `.positional_column_names`, the shared cases of `inst/reduced_dim_names.json`), one modality per assay or experiment, the neighbor graph, and the object's own record (`misc$cellucid`, `metadata(x)$cellucid`). The mapping is the web app's for the same object saved with `saveRDS()`. Seurat v5 split layers are joined on a copy; matrices held outside R's memory (BPCells, DelayedArray backends) are kept as they are (`.readable_matrix()`), read later by `R/backed-matrix.R`. |
| `R/backed-matrix.R` | An expression matrix held outside R's memory (BPCells, DelayedArray backends), read a block at a time in the order the backend stores it (whole cells, or whole genes), never whole: a counting pass (each gene's values and extent; a value that cannot be stored refused), then placing passes of at most a quarter of the machine's memory each, each reading only its genes' rows (`src/backed.c`): each value at its gene's cursor, then each gene sorted by row on every core, its prefix counts read from its sorted rows. A written store places a block of positions per chunk run and lets it go; a served store lays the whole matrix out on R's thread into memory-mapped scratch files before the viewer opens. Positions are doubles: no 2^31 - 1 limit. Bytes equal those of the same `dgCMatrix` (`test-backed-matrix.R`). |
| `R/dataset-plan.R` | `.dataset_components()` (an object's components, replaced by the arguments given), `.plan_dataset()` (every check, the one or several feature spaces, the default modality, `uns['cellucid']`), `.resolve_genes()` and `.resolve_defaults()`; the plan's `write()` puts the AnnData, or the MuData of several modalities, into a store backend. |
| `R/expression-input.R` | One expression matrix with its orientation: a caller's cells x genes, or an object's genes x cells, never transposed or reordered whole: its gene-major indices and values are made block by block (`.gene_major_arrays()`, one binary search a cell, the cells shared among every core; `.renumbered_arrays()`, a cells x genes matrix in priority order, each gene sorted by new row; `src/chunks.c`); a written store holds one block at a time; a served store lays each matrix out once in the background (`.laid_out_arrays()`), and a chunk asked for before is made from the layout's progress (`cellucid_layout_block()`: what is laid out copied, the rest found by one scan of the matrix's values on every core while the layout stands, or the layout waited for when it ends sooner). `.renumbered_arrays()` also makes the neighbor graph's chunks with both axes in priority order (`.ad_graph()` in `R/dataset-plan.R`), each when it is written or read, never a reordered copy of the graph. |
| `R/prepare-notes.R` | What `cellucid_prepare()`, `cellucid_view()` and `cellucid_serve()` say of `data`: a note is a record (`.note()`: the argument the part belongs to, a reason code, the parts named, the sentence), said as a message of class `cellucid_note` carrying those fields (`.say_note()`). The codes are `.note_reasons`, the list `inst/prepare_note_reasons.json` holds for this package (cellucid-python's file, byte for byte; the same case gives the same code in both). |
| `R/mudata.R` | The Cellucid-ready MuData: MuData's own Zarr layout, `mod/<name>` AnnData groups, `obsmap`/`varmap`, the per-modality masks in `obsm`. |
| `R/inputs.R` | Embeddings, `embedding_defaults`, vector fields and their `obsm['<field>_<basis>']` keys (`.resolve_vector_fields()`), the neighbor graph (`.resolve_connectivities()`), and the cell names every input must agree on. |
| `R/matrix-input.R` | What counts as a matrix (base matrix, numeric data frame, `Matrix`; a backed matrix goes to `R/backed-matrix.R`); the finite / float32-range check. |
| `R/var.R` | Which `var` column names the genes (`var_gene_id_column`), and the names it gives them. |
| `R/make-unique.R` | anndata's `make_index_unique()` rule for repeated names, and the one-line note that reports what changed (pinned by the shared conformance fixture). |
| `R/element-keys.R` | Names that become paths in the store: `obsm` keys, `obs` / `var` column names and modality names must be portable file names and differ by more than letter case. Also the vector-field key rule (`.parse_vector_field_key()`), shared with the web app and cellucid-python. |
| `R/data-mapping.R` | A session's data mapping (embeddings, graph, gene names, expression matrix, latent space, vector fields, modality), checked by the web app's and cellucid-python's rules; also the default modality's shared rule. |
| `R/dataset-identity.R`, `R/identifiers.R`, `R/validate-display-text.R` | `uns['cellucid']` metadata: the portable `dataset_id`, text shown verbatim, and `http(s)` links. |
| `R/validate-arguments.R` | Flags, strings, numbers, and the missing-required-arguments message. |
| `R/error-messages.R` | How values are quoted back (`c("a", "b")`), and the count of non-finite values in a refused matrix. |
| `R/encoding.R` | Text that is the same in every R session, whatever its native encoding (Windows R before 4.2 runs in a code page): every message, warning and error is raised as a condition object (`.inform()`, `.warn()`, `.abort()`), so no step re-encodes its text; bytes read as UTF-8 text (`.utf8_text()`); code points and code-point order whatever a string's encoding; environment keys made from a string's UTF-8 bytes (`.symbol_keys()`). |
| `R/anndata-elements.R` | AnnData's encodings (`encoding-type` / `encoding-version`): dataframe 0.2.0, categorical 0.2.0, string-array 0.2.0, nullable-boolean / nullable-integer 0.1.0, csc/csr_matrix 0.1.0, dict 0.1.0, string and numeric-scalar 0.2.0; the column-encoding rules; dense chunk shapes. |
| `R/outlier-quantiles.R` | With `latent_key`, `uns['cellucid']['outlierQuantiles']`: which `obs` columns are categorical and how they partition the cells (`.outlier_partition()`); the per-category rule is in C. |
| `R/zarr-store.R` | The Zarr writer, format 2 (`.zgroup` / `.zattrs` / `.zarray`, `.zmetadata`) and 3 (`zarr.json`, `c/…` chunk keys, consolidated metadata in the root `zarr.json`): little-endian dtypes (each chunk made in one native pass, `src/chunks.c`), `vlen-utf8` strings, the byte shuffle (every array wider than one byte except the expression values; format 3 through the `blosc` codec), deflate in C, a batch of chunks at a time on every core (`src/deflate.c`), edge chunks padded to full size, chunk sizes (2^16 values for arrays with one row per cell, 2^18 for the other arrays read whole, 2^14 for the data and indices of `X`; 2^18 for those in a served store, where a request over loopback costs more than 2^14 values move). Three backends: a folder, a `.zarr.zip`, and memory -- uncompressed, no shuffle (it is served over loopback) -- where a chunk is kept as the function that makes it and run when the viewer asks for it, a `Range` of it making only those bytes; only chunks made by a transform (text, a matrix block) are kept, in a least-recently-used cache (`cache_bytes`); an expression matrix is laid out gene-major once, on a thread of its own, into memory-mapped scratch files (`.laid_out_arrays()`, `src/chunks.c`; a chunk asked for before is made directly from the matrix). |
| `R/zip.R` | The `.zarr.zip` container: stored (method 0) entries with UTF-8 names, fixed 1980-01-01 timestamps, ZIP64 records only where needed; the metadata documents after every chunk, the consolidated metadata last. |
| `R/output.R` | `out_path` rules (`.zarr` / `.zarr.zip`, `force`), and writing the store to a temporary sibling that is moved into place once complete. |
| `R/priority.R` | Priority order, the row order of a Cellucid-ready store: `uns['cellucid']['priority']` (`seed`, `specVersion`, `nObs`, `levels`), `obs['cellucid_original_position']` and, beside a sparse `X`, `varm['cellucid_prefix_counts']` (counted in `src/priority.c`); `.stored_order()`, the one rule that verifies a record before an object's order is trusted (writing, serving, applying a session, pulling); the exported `cellucid_restore_original_order()` (data frame, Seurat, SingleCellExperiment), cellucid-python's `prepare_data/_priority.py` rule for rule. |
| `R/subsample.R` | The exported `cellucid_subsample_cells()`: the subsampling specification's methods (`uniform`, `blocks`, `stratified`, `spatial`) and the exact share-to-count rule, its arithmetic in `src/subsample.c`, pinned by the conformance fixture the web app and cellucid-python share. |
| `R/transition-drift.R` | The exported `cellucid_transition_drift()`: `T %*% E - E` from a cell-cell transition matrix, operation for operation cellucid-python's `compute_transition_drift()` (pinned by the conformance fixture the two packages share). |

### The viewer

| File | Responsibility |
|---|---|
| `R/viewer-api.R` | The exported viewer functions: `cellucid_view()`, `cellucid_serve()`, `cellucid_stop()`, `cellucid_stop_all()`, `cellucid_viewers()`, the events (`cellucid_on()`, `cellucid_off()`, `cellucid_selection()`, `cellucid_wait_ready()`, `cellucid_request_session()`, `cellucid_session_result()`), the history live (`cellucid_turn()`, whose id and label every action sent inside it carries; `cellucid_last_history_change()`, the latest `history_changed`; `cellucid_load_session()` and `cellucid_load_session_result()`, a session file pushed into the viewer) and `cellucid_debug_connection()`. An object is planned once and held as a memory store; a path is classified and served from disk as it is (`.path_order_note()` says, as it starts, when its cells are not in priority order and what a subsample of it then reads), listed in `_cellucid/datasets` with its size and `ETag` read at each request (`.datasets_document()`, `.file_version()`). |
| `R/viewer-server.R` | One `httpuv` server per viewer, with the routes of cellucid-python's AnnData server (`/_cellucid/health`, `info`, `datasets`, `anndata/…`, the web build): exact `Range` answers, a `HEAD` answered with the `GET`'s headers and no body (`.headers_alone()`: httpuv writes every body it is given), the memory store's chunks as they are (no gzip), the `Host` (421) and `Origin` (403) checks, the CORS headers of every answer and the cross-origin isolation headers of every answer to a path of the web app (`.isolation_headers()`: none on `/_cellucid/…`, none on the pages the build's inventory lists; the rule is cellucid-python's, {ref}`server-isolation-headers`), and the channel at `/_cellucid/ws` (hello and welcome, a ping every 20 seconds, events delivered to hooks). |
| `R/actions.R` | The exported `cellucid_act()` and `cellucid_action_result()`, and `.act()`, which every action function calls: the action checked against the catalog (`inst/action_catalog.json`, byte for byte the web app's `tests/fixtures/action-catalog.json`, which the tests compare it with), its parameters converted the same way for every action (cells as 1-based positions, `TRUE`/`FALSE` or cell names, sent as 0-based original positions; per-cell values as their value type), sent as one `action` command, and its request answered by the viewer's `action_result` or `command_error`. |
| `R/actions-generated.R` | One exported function per action of the catalog, `cellucid_<tool>(viewer, …)`, each calling `.act()`: generated, never edited by hand (`Rscript tools/generate-actions.R` writes it, the `man/cellucid_<tool>.Rd` help pages, the NAMESPACE export block and `_pkgdown.yml`'s group of the actions' pages from `inst/action_catalog.json`). |
| `R/viewer-protocol.R` | The channel's commands and events (protocol schema 5), checked exactly (key sets and types), against the shared fixture `tests/testthat/fixtures/viewer_protocol.json`: `action` (a JSON text frame, or one binary frame whose header lists each typed array of its parameters and whose body holds them, little-endian, written in one native pass; `turn` and `turnLabel` name the notebook turn it belongs to, both null outside one), `load_session` (one binary frame: the request and the file's name, then the session file), `requestSessionBundle`, `ping`, `debug_snapshot`, `freeze`, and the agent commands `agent_list`, `agent_call`, `agent_cancel`, `agent_answer` (a local agent connection, `cellucid_mcp()`); selections, results, an action's answer (`action_result`, its outcome as UTF-8 JSON, the step it made, or why a change made none: `unrecorded`, one of `.viewer_action_unrecorded`) and sessions arrive as binary frames; `history_changed` (`kind`, `tracker`, `head`, `step`, `branch`) and `session_loaded` (the tracker shown and its head) as text frames. |
| `R/json.R` | JSON written as JavaScript writes it: an action command's text (compact, keys in their order: the protocol fixture's binary actions are matched byte for byte) and a session value's canonical text (keys sorted by UTF-16 code units, `{"$array": digest}`, `{"$number": "NaN"}`, each `{"$part": name}` the canonical text of the part it names, made once a part), with numbers as `Number::toString` writes them (`src/number_text.c`). |
| `R/viewer-widget.R` | The viewer in a Jupyter notebook (IRkernel): `cellucid_view()` shows the notebook widget cellucid-python's `show_anndata()` shows (`inst/widget/widget.js`, byte for byte the Python package's), whose page requests and viewer channel travel over a Jupyter comm (bodies and the channel's binary frames as the messages' binary buffers, made with IRkernel's reply and wire functions; the page's frames to R as base64, which IRkernel's reader requires), answered by the viewer's own routes with no server or port; in Google Colab's R runtime the display names Colab's widget manager. |
| `R/round-trip.R` | The round trip: the exported `cellucid_results()`, `cellucid_pull()` (the viewer's results, or the web app's CSV, GMT and session exports, written as cell-metadata columns and gene sets; a cell a subsampled viewer did not open is `NA`), `cellucid_subset()`, `cellucid_gene_sets()`, `cellucid_push()` (a column as the `field.push` action), `cellucid_write_gmt()` and `cellucid_read_gmt()`; cellucid-python's `anndata_session/_results.py` rule for rule. |
| `R/web-cache.R` | The web app the viewer serves: one published build of www.cellucid.com, downloaded at first use into `tools::R_user_dir("cellucid", "cache")/web` and checked file by file against its SHA-256 inventory (exactly `{version, build_id, pages_without_isolation_headers, assets}`), with the rules of cellucid-python's web cache; the exported `cellucid_clear_web_cache()`. |
| `R/input-formats.R` | The input-format registry, `inst/input_formats.json`, byte for byte the web app's and cellucid-python's (the tests compare it with the web repository's `tests/fixtures/input-formats.json`): every format the viewer opens, and how `cellucid_view(path)` classifies a file or folder. |

### Sessions

| File | Responsibility |
|---|---|
| `R/session-file.R` | Reading a `.cellucid-session` file (session format 4, the viewer's history): the signature (a format-3 file, or any other format, refused with the viewer's own sentence), the manifest and the trackers, the chunks in their order (eager before lazy; steps, parts, array, values, journal, chat, figure), every chunk inflated to exactly its size (or stored as it is, codec `none`), a tracker's steps read from its steps chunks as one list, every array against its digest, every skeleton walked once before it is joined (its text counted with each part counted once from its own text: a part that names itself through others and a value past 2^29 − 24 characters refused before anything is expanded; the values the head shows from the eager chunks alone) and every value against its hash once joined, every record against the history model, what the share left out absent, no value, part or array nothing refers to; a file written by a newer Cellucid than this package refused as newer, never as damaged; the exported `cellucid_read_session()` and `cellucid_conversations()`. |
| `R/history.R` | The reading model, function for function cellucid-python's `cellucid.history`: the exported `cellucid_trackers()`, `cellucid_tracker()`, `cellucid_branches()`, `cellucid_branch()`, `cellucid_groups()`, `cellucid_group()`, `cellucid_steps()` (the columns of Python's step table), `cellucid_step()`, `cellucid_step_state()` (the after values from the root to a step), `cellucid_step_diff()`, `cellucid_stale()`, `cellucid_notes()`, `cellucid_turns()`, `cellucid_journal()`, and `cellucid_methods()` and `cellucid_pseudocode()` (a branch in the web app's words). |
| `R/history-rules.R` | The history model's rules for every record a session file holds, before anything reads it: its shape against the model's fields, then what the types cannot say (who acted, a step's, a turn's and a journal entry's own rules, and each tracker's whole tree: one root, branches that are lines from their fork step to their tip, unique names, the head on the active branch's path); the messages are the web app's and cellucid-python's, word for word. |
| `R/history-model-generated.R` | The model's fields, constants and enumerations, written by `tools/generate-history-model.R` from `inst/history_model.schema.json` (the web app's `app/history/model.js`, byte for byte: the tests compare it with the web repository's `tests/fixtures/history-model.schema.json`); never edited by hand. |
| `R/session-apply.R` | The exported `cellucid_apply_session()`, `cellucid_apply_plan()` and `cellucid_history_applied()`: the step chosen (by tracker, branch and step), checked against the object (only what that step needs), planned one row per change -- renamed columns and categories, deleted fields, user-defined fields, gene sets, highlight groups, the colors of a dataset column recolored (`column-colors`), each Marker genes result as scanpy's `rank_genes_groups` (`analysis-result` rows), presentation -- with its status (`write`, `unchanged`, `replace`, `not-applied`), then written all at once with a provenance record in `cellucid$history_applied` (the step's expression values with their target among it); the cell order checked by the embedding's digest, or by the cells' names when the session was saved with no stored embedding on (`.apply_cell_order_name_digest`, one digest core for both); cellucid-python's `apply_cellucid_session_to_anndata()` row for row. |
| `R/session-computed.R` | The computed results a session carries, written onto an object: the plan's `computed` rows, each element placed by its structure (`inst/computed_structures.json`, the web app's table byte for byte, schema 4: one writer for each pair of a structure's form and its slot's axis; `.computed_place`, the one placement rule) in its home in the object (the table's `r`), from which the web app reads an `.rds` back: a cell column in `meta.data`/`colData` (a modality's as `<key>_<modality>`), a gene column in the feature metadata of its assay or experiment (a gene selection also `VariableFeatures()` when the assay holds none of its own), an embedding or latent space as a reduction (Seurat's lower-case names) or a `reducedDim` (scater's: `PCA`, `UMAP`), PCA's loadings and variance in the reduction or the `reducedDim`'s attributes, a graph, a record in `misc`/`metadata`, a frame of the cells as a reduction with its column names (Seurat `misc$columns`, a `reducedDim`'s `colnames`), a frame of the genes as a `rowData` matrix column (Seurat `misc`), a cell as its row from 0, cells as names; a key held in another letter case, the `with` rule and the `follows` rule as the web app's copy plans them, in three passes (`.computed_decide`, `.computed_follow`, `.computed_plan_rows`); and the exported `cellucid_computed_applied()` (the record `cellucid$computed`); cellucid-python's `anndata_session/_computed.py` row for row. |
| `R/groupings.R` | scanpy's records that name a cell column (marker genes, a dendrogram, PAGA and its sizes, an embedding density, doublet scores), which follow a column an apply renames, by the structure table's `groupings`; cellucid-python's `anndata_session/_groupings.py`. |
| `R/obsm-fields.R` | The obsm column name rule (`X_pca[3]`, `table[Name]`), held to the shared cases `tests/testthat/fixtures/obsm_column_fields.json`: read by the apply's required fields, its check of an object and a copy of a column. |
| `R/analysis-codec.R` | The decoder of an analysis result as the web app keeps one in a session (`app/analysis/shared/analysis-result-codec.js`'s tagged nodes, refs and records by column; undefined a sentinel apart from `NULL`), checked node by node with the path in the message; held to the shared fixture `analysis_codec.json` the web repository writes. |
| `R/rank-genes-groups.R` | A Marker genes result as scanpy keeps it, `uns['rank_genes_groups']`, in R: `params`, the record arrays as data frames (one column a tested group), `pts` / `pts_rest`; the keys an apply writes (`rank_genes_groups`, `_2`, …), its statuses and the record `cellucid$analyses`, planned by `R/session-apply.R`; the web app's `rank-genes-groups.js` and cellucid-python's `_rank_genes_groups.py` make the same record. |
| `R/total-counts.R` | Each cell's total count, `obs['total_counts']` and `uns['cellucid']['totalCounts']` (what the totals cover: all genes, the source's gene panel, or the stored genes summed when no column is named), as cellucid-python's `prepare_data/_totals.py`. |
| `R/category-colors.R` | The colour the viewer gives category i of a field that brings none of its own (the web app's `getCategoryColor`), which an apply writes as a user field's or a recoloured column's colours; pinned by the shared fixture `category_default_colors.json`. |
| `R/session-view.R` | The object as the viewer showed it, through the same extraction `cellucid_view()` serves, so a session is checked against what it was saved on. |
| `inst/extdata/history_golden.cellucid-session` | The shared golden history (`tests/testthat/fixtures/history_golden/`), which the help pages' examples read. |
| `R/mcp.R` | The exported `cellucid_mcp()`: a local MCP server over stdio (no official R SDK; the stdio subset written here: the handshake, `tools/list`, `tools/call`, progress, form elicitation, cancellation; `tools.listChanged` false, as the list never changes), thin over one connection core like cellucid-python's `_mcp_core`. Tools from `inst/mcp_tools.json` (generated by the web repository, compared with its file by the tests) while no page is open, else the open page's own list; every call is run by the page ({doc}`../../web_app/p_developer_docs/31_local_agent_connection`). |
| `R/agent-link.R` | A viewer's end for local agents: its agent port (agent events never reach `cellucid_on()` hooks), its publication on this computer (a record in the agents folder and a loopback endpoint on the viewer's httpuv server, bearer token, browser and remote requests refused), and finding published viewers again. Shared fixture `tests/testthat/fixtures/local_agents.json`, byte for byte cellucid-python's. |
| `tools/generate-history-model.R` | Writes `R/history-model-generated.R` from `inst/history_model.schema.json` (`Rscript tools/generate-history-model.R` after the model changes; `test-history-model.R` fails while it is stale). In the checkout only. |

### Native code and registration

| File | Responsibility |
|---|---|
| `R/native.R`, `src/init.c` | Every `.Call()` of the package in one place, registered in `src/init.c`. |
| `R/plural.R` | The noun a count takes in every message (`.plural(1, "cell")` is "cell"), held by `tests/testthat/test-count-noun-agreement.R`. |
| `src/priority.c` | The prefix counts of a gene-major `X`: each gene's stored values below each prefix level, for a genes x cells or a cells x genes `dgCMatrix`. |
| `src/subsample.c` | The subsampling specification's arithmetic: uint32 hashes, exact 64-bit allocations, the spatial grid in binary64 operations never fused. |
| `src/crc32.c` | The CRC-32 of a raw vector, for each ZIP entry and each gzip stream of a session file. |
| `src/session_codecs.c` | A session file's codecs (linked against zlib: `-lz` in `src/Makevars` and `src/Makevars.win`): one gzip stream inflated to exactly its declared size, refusing a truncated, longer, shorter or concatenated stream, and the cell-set codec of an array chunk. |
| `src/number_text.c` | The text JavaScript gives a number (`Number::toString`: the shortest round-trip digits, found in exact integer arithmetic), for a session value's content hash, an action command's JSON and a subsample share. |
| `src/stdio.c` | The process's own standard input and output for `cellucid_mcp()`: reading what stdin holds within a timeout so R's event loop keeps serving the viewer (`poll()` on Linux and macOS, `PeekNamedPipe()` on Windows; a Windows console refused), and writing stdout by its descriptor, past R's console and any `sink()`. |
| `src/sha256.c` | SHA-256, which checks every file of the downloaded web build against its inventory. |
| `src/random.c` | Bytes from the operating system's cryptographic generator: the viewer's id and token, never R's own generator. |
| `src/extent.c` | One-pass finite / float32-range / whole-number checks of large matrices, and the `X/indptr` of an object's genes x cells matrix without transposing it. |
| `src/backed.c` | The passes over a backed matrix's blocks (`R/backed-matrix.R`): counting, prefix counts, and placing into a target (in memory, or memory-mapped scratch files) -- the genes shared among threads, each gene radix-sorted by row -- chunks sliced from it; 64-bit positions. The bytes never depend on the number of threads. |
| `src/gene_major.h` | What `src/chunks.c` and `src/backed.c` share: little-endian stores and loads, the radix sort of a gene's (row, value) pairs, memory-mapped scratch files. |
| `src/chunks.c` | A chunk's bytes from an R vector in one pass (canonical NaN, zero padding), one block of the gene-major arrays of a genes x cells `dgCMatrix` (one binary search a cell; the cells cut into one piece a thread, each piece's values of each gene counted, then placed), a chunk cut from a block, a served store's background layouts (one segment of cells or columns a thread; progress published at every step, where a request stands the layout, copies what is laid out and makes only the rest, found by one scan of the matrix's values in its own order), and a binary command frame of the viewer channel. |
| `src/latent_outliers.c` | The outlier quantiles of one column, bit for bit the rule of cellucid-python's `_outliers.py` and the web app's `data/latent-outliers.js` (pinned by the web app's numpy conformance fixture). |
| `src/deflate.c` | DEFLATE of many chunks at once, on every core (`R/zarr-store.R`): each chunk one zlib stream made by `compress2()` exactly as `memCompress(type = "gzip")` makes it, so the bytes never depend on the number of threads; no R object is touched off R's thread. |
| `src/file_version.c` | The version of a file served as it is (`.file_version()` in `R/viewer-server.R`): its size and a strong validator read from the file opened, never from its path, as cellucid-python's `_file_version()` reads them, and a range read with its version from the same open file (`.file_response()`). |
| `src/process.c` | Whether a process runs on this machine, never signaling it (`R/output.R`: staging folders a killed `cellucid_prepare()` left are removed by the next one), as cellucid-python's `_scratch._process_alive()` asks. |
| `R/zzz.R` | Stops every viewer's server, then unloads the shared library. |
| `man/*.Rd`, `NAMESPACE` | Hand-written and authoritative; no roxygen. `NAMESPACE` holds `useDynLib(cellucid, .registration = TRUE, .fixes = "C_")`. |

## One `cellucid_prepare()` call, in order

1. **Required arguments.** Missing `out_path` and `format`, and without `data`
   missing `embeddings`, `dataset_id` and `dataset_name`, are reported together.
2. **Output.** `format`, `zarr_format`, `force`, `out_path` (suffix, existing
   target).
3. **Components.** With `data`, the object's components
   (`.dataset_from()`), each replaced by the argument given; `modalities`
   chooses and orders the feature spaces.
4. **Plan.** `dataset_id` and the displayed text, citation and source;
   `obsm` (embeddings, then vector fields bound to `X_<basis>` embeddings of
   the same width); `obs`; each feature space's `X`, gene names (made unique),
   `gene_identifiers` subset and `var_gene_id_column`; the cell names, which
   must agree across inputs; the neighbor graph; the launch defaults and the
   default modality; with `latent_key` the outlier quantiles.
5. **Write.** The plan's `write()` puts the root group, `X`, `obs`, `var`,
   `obsm`, `obsp`, the empty groups and `uns` (or the MuData groups) into
   `.<name>.<pid>.partial` beside the target, the consolidated metadata last.
   Then the existing target (with `force`) is moved aside, the new store
   renamed into place, and the old one deleted. On any error the partial store
   is removed.

Column-type problems (a `Date` column, an infinite value) are found while
writing, so they exercise the cleanup in step 5. `cellucid_view()` runs steps
3 and 4 the same way and writes into a memory store instead.

## Design rules

- The store must read without a warning in Python's anndata (0.8+ encodings)
  and mudata, and open in the web app; `tests/testthat/test-anndata-interop.R`
  and `test-mudata-interop.R` check the first two.
- The store served for an object is the store written for it, key for key and
  byte for byte (`tests/testthat/test-served-store.R`).
- A change to what the store holds is coordinated with `cellucid-python` and the
  web app; see {doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification`.
- Keeping some genes (`gene_identifiers`) subsets nothing: the kept genes are
  positions the gene-major arrays read, and no value is copied (Measurements).
- The gene-major arrays of a genes × cells `dgCMatrix` are made without its
  transpose (pointers counted from the row indices, then one pass over the
  cells): 8 bytes a value held with float32 data, where `Matrix::t()` would
  make a `dgCMatrix` of 12.
- The help pages under `man/` are the only copy of the help text, written by
  hand; no roxygen comment may appear under `R/` (`test-current-contract.R`),
  so there is no second copy to diverge from the pages (Measurements).

## Measurements

| What | When | Measured |
|---|---|---|
| Reading a block of a BPCells matrix (`R/backed-matrix.R`, `.backed_blocks`) | by 2026-11-01 | BPCells' own conversion to a `dgCMatrix` builds the matrix through `Matrix::sparseMatrix()`, which took two thirds of a pass: for 44M values, 2.2 s, against 0.7 s when the block is written into memory as BPCells' own compressed arrays (`write_matrix_memory()`, values as doubles) and those are read as they are |
| Keeping some genes (`gene_identifiers`) as a row subset of the matrix | until 2026-10-26 | It copied every value; the kept genes are now positions the gene-major arrays read |
| Help text as roxygen comments under `R/` beside the pages of `man/` | by 2026-07-31 | The two copies of the same text had diverged; the pages are the only copy and `test-current-contract.R` refuses a roxygen comment |
