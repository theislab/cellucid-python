# Codebase architecture

This page explains the **architecture of the `cellucid` Python package** (repo folder: `cellucid-python/`): what the core subsystems are, how data flows through them, and which invariants you must preserve when changing code.

:::{admonition} Audience
:class: note

- If you are a wet-lab user trying to “make the viewer appear”: read the *Fast path* and *Troubleshooting* sections only.
- If you are a computational user: focus on the Cellucid-ready AnnData + server behavior.
- If you are a developer: read the whole page before editing `prepare_data/`, `anndata_server.py`, or `jupyter/`.
:::

---

## What the Python package is responsible for (and what it is not)

### Python package responsibilities

`cellucid-python` provides:

- **A Cellucid-ready AnnData writer**: `cellucid.prepare(...)` writes one standard AnnData (`.h5ad`, `.zarr`, `.zarr.zip`), or from a MuData a Cellucid-ready MuData (`.h5mu`, MuData Zarr), laid out for the browser's range reads.
- **One server**: `cellucid.anndata_server.AnnDataServer` serves the bytes of one dataset in any format the web app reads, classified by the input format registry (`input_formats.json`: AnnData, MuData, Loom, 10x `.h5`/`outs/`, Xenium output folders, SpatialData Zarr stores, MatrixMarket folders, R objects), which the web app reads itself — with range requests where the format allows it, once from the start for an R object or a MatrixMarket folder.
- **Notebook embedding + hooks**: `cellucid.jupyter.AnnDataViewer` / `show_anndata(...)` embed the web app in notebooks and enable Python ↔ frontend interaction.
- **Session tooling**: read `.cellucid-session` files (the history of every step: histories, branches, steps, notes, turns, the journal, the state at each step; `read_session`, `cellucid.history`), and plan, then apply, the state at any step onto AnnData or MuData, each apply recorded (`apply_cellucid_session_to_anndata`, `ApplyPlan`, `ApplyReport`, `history_applied`).
- **Convenience utilities**: vector-field derivation helpers, hosted web UI caching helpers.

### Not Python package responsibilities

- Rendering, UI state machines, analysis panels, figure export internals live in the **web app repo** (`cellucid/`).
  Start with: {doc}`../../web_app/p_developer_docs/index`.
- Community annotation workflows are primarily web-app-driven (repo template lives in `cellucid-annotation/`).
- R is owned by `cellucid-r`; its `cellucid_prepare()` writes the same
  Cellucid-ready AnnData the web app reads.

---

## Source tree: the “one screen” map

Most of the public API lives in `cellucid-python/src/cellucid/`:

| File | What it does | Read when you… |
|---|---|---|
| `src/cellucid/__init__.py` | Lazy public API exports via `__getattr__` | want to change public imports without slowing CLI startup |
| `src/cellucid/prepare_data/` | `prepare(...)`: what `data=` (an AnnData or MuData) supplies (`_data.py`), input checks (`_inputs.py`), latent-space outlier quantiles (`_outliers.py`), the element writer with its chunks and codecs, written beside the target and put there once whole, so whatever stops a write the target is the store that was there or the new one (`_store.py`; `ObsmTable`, an embedding given as a data frame of numbers that the object's record says is a table or whose column names are a table's, written as an obsm data frame), the Cellucid-ready MuData layout (`_mudata.py`), the public function (`_prepare.py`) | want to change what a Cellucid-ready AnnData holds or how it is laid out |
| `src/cellucid/_launch_defaults.py` | the launch-default check shared by `prepare()` (`uns['cellucid']['defaults']`) and the server (`/_cellucid/datasets`) | want to add or change a launch default |
| `src/cellucid/data_mapping.py` | the data-mapping rules (validation, unique names, the default UMAP rule, vector-field keys), mirrored by the web app's `data/data-mapping.js` and pinned by a shared conformance fixture | want to change what the viewer plots and reads |
| `src/cellucid/_refusal.py` | `CodedError`, the base of every error class with a `code`: how it is made, copied and pickled out of a worker process; standard library only | want to add an error class |
| `src/cellucid/_contracts.py` | dataset-id and display-text rules, and the errors `ArgumentError`, `WebCacheError` and `ViewerError`, standard library only | want to change what counts as a valid id or name |
| `src/cellucid/_non_finite.py` | the counted NaN/Inf/float32-range diagnosis in refusals | want to change how a non-finite input is reported |
| `src/cellucid/_anndata_files.py` | classifies any file or folder by the input format registry (`input_formats.json`), reads AnnData and MuData metadata (never an array), finds arrays the browser cannot decode, builds missing consolidated Zarr metadata | want to change what input is accepted or how it is handed to the browser |
| `src/cellucid/prepare_data/_gene_major.py` | the one gene-major layout pass (`GeneMajorLayout`): any sparse source, in memory or on disk, in any row order, as `prepare()` stores it (canonical, float32 or float64), with the prefix counts; shared by `prepare()`, the backed path and the served store | want to change how an expression matrix is laid out |
| `src/cellucid/prepare_data/_estimated_counts.py` | whether values that are not all whole are counts a program estimated, by the web app's rule, as cellucid-r judges them (a shared conformance fixture) | want to change beside which matrix a column of totals may be named |
| `src/cellucid/prepare_data/_cell_totals.py` | what a matrix's first cells add up to, said of it as it is written or served by gene (`cellucid_cell_totals`), the numbers cellucid-r and the web app say (a shared conformance fixture) | want to change what is recorded of a matrix's values |
| `src/cellucid/_source_arrays.py`, `src/cellucid/_scratch.py` | arrays of a source read by rows or ranges in any order (in memory, mapped in place, or decoded once into a scratch folder); the scratch folders, removed with their owner, and when a process was killed by the next one on the same computer and process-id namespace, each mapped file taking its disk space when it is made (`Scratch.array()`), so a full disk is refused there and never met by a write into the mapping, which would end the process; the memory and the CPUs the process may use, every size and thread count is taken from (`usable_memory_bytes()`: physical memory, or a cgroup v1 or v2 limit on the process or above it where that is less; `usable_cpu_count()`: the affinity, at most a cgroup CPU quota) | want to change how a source array is read, or what a process on a cluster or in a container may use |
| `src/cellucid/_owners.py` | which process owns what is kept on disk (a scratch folder, a staging store, a viewer's record), and whether it has ended: what a process of another computer or container left is never judged | want to add something a killed process could leave behind |
| `src/cellucid/anndata_server.py` | the data server: checks launch choices against AnnData/MuData metadata, serves the bytes with exact `Range` answers (`sendfile`), lists a folder of files, publishes `/_cellucid/datasets`, hands `/_cellucid/ws` to the viewer channel | want to add/modify server endpoints |
| `src/cellucid/jupyter/` | the viewer API (`_viewer.py`: commands, hooks/event dispatch, results, session capture, notebook turns (`turn()`), `load_session()`, `replay_session()`; a browser-tab viewer), the live history (`_history.py`: `LiveHistory`, `viewer.history`, from `history_changed`; `LoadSessionRequest`), what it says when no code took a refusal (`_notices.py`), what its hooks print, shown under a notebook's viewer (`_printed.py`), its actions (`_actions.py`: `act()` checks and converts an action's parameters by the catalog and sends one `action` command; `_actions_generated.py`: one method per action, written by `scripts/generate_actions.py` from `src/cellucid/action_catalog.json`, the web app's catalog byte for byte, which `tests/test_action_catalog.py` compares with the web repository's file), the notebook widget (`_widget.py` with `static/widget.js`: an anywidget relaying the app's reads and channel over the comm); `_wire.py` checks every message | want to change notebook UX or hooks behavior |
| `src/cellucid/_viewer_channel.py` | the viewer channel: WebSocket upgrade and `Origin` check, `hello`/`welcome`, the per-viewer registry and command outbox, events, session bundles streamed to disk | want to change how the viewer and Python talk |
| `src/cellucid/_websocket.py` | RFC 6455 framing over an upgraded HTTP connection (masked, fragmented, in-place unmasking) | want to change the WebSocket layer |
| `src/cellucid/_protocol_error.py` | the viewer protocol's refusals: `ProtocolError` (exported as `cellucid.jupyter.ProtocolError`; `code` is the web app's code for the rule) and `ViewerProtocolError`, what a viewer sent, which closes its channel; standard library only, as the channel and `jupyter/_wire.py` both raise them | want to change how a broken command or event is refused |
| `src/cellucid/_server_base.py` | the HTTP server base: CORS, `Host` checks, byte ranges, web-asset serving, `405` for `POST` | want to change security/transport behavior |
| `src/cellucid/session.py` | the `.cellucid-session` reader (session format 5, the web app's `app/session/history-file.js`): framing, manifest, the chunks in their order (eager before lazy; steps, parts, array, values, journal, chat, figure), every chunk inflated to its declared size (or stored as it is), arrays checked by digest, parts joined once (`_PartJoiner`, `partJoiner` in `value-parts.js`: a part that names itself and a value past 2^29 − 24 characters refused before anything is expanded; the values the head shows from the eager chunks alone) and values by hash once joined as `app/history/value-pool.js` hashes them, every record against the history model; a file written by a newer Cellucid refused as newer (`newer_session_message`); `read_session()` / `CellucidSession` (the header, `histories`, `history()`, `conversations()`, `save()`, `apply()`) | want to read more of a session, or follow a change of the format |
| `src/cellucid/history.py` | the reading model: `History` (the step table, `step()`, `branch()`, `group()`, `turn()`, `path_to()`, `notes_table()`, `stale()`, `methods()`, `pseudocode()`), `Branch`, `Group`, `Step` (of each kind: root, action, outside, squashed; `state()`, `diff()`) and `Diff`, with the web app's words for diffs, the methods paragraph and pseudocode (`app/history/exports/`) | want to change how a history reads in Python |
| `src/cellucid/_history_model.py`, `src/cellucid/_history_rules.py` | the history model as frozen dataclasses, generated by `scripts/generate_history_model.py` from `history_model.schema.json` (the web app's `historyModelDocument` byte for byte, which `tests/test_history_model.py` compares with the web repository's file); the rules the types cannot say (a history's whole tree, step kinds, squashed steps, groups, names, turns, the journal, what a scope says it holds), in the web app's words | want to follow a change of the history model (regenerate; never edit `_history_model.py` by hand) |
| `src/cellucid/_whole_file.py` | `WriteError`, what every writer of a file or a store raises when the disk refuses it; a file replaced whole (`replaced_whole()`): written beside the target and moved over it, so a write that fails leaves the file that was there; a symbolic link to it stays and leads to the new one, which keeps the old one's permissions and group (`keep_access()`) | write a file for a person that may already exist |
| `src/cellucid/_saved_file.py` | where the file of one action goes (`save_to`): a file's path or a folder, its ending, its name there | want to change what `save_to` takes |
| `src/cellucid/session_codecs.py` | the codecs of a session's array chunks (uvarint, cell sets), mirroring `app/session/codecs/` | want to align a codec with the web app |
| `src/cellucid/anndata_session/` | the round trip: `pull`, results → `obs` columns, GMT, obs-column CSV; and applying one step of a session (`_apply.py`: the dataset checks, the plan, one row per change, the atomic write and its record in `uns['cellucid']['history_applied']`; `_computed.py`: the computed results a session carries, each element written by its structure from `computed_structures.json` (the web app's table byte for byte, schema 5: one writer for each pair of a structure's form (column, array, frame, sparse, value, cell, cells) and its slot's axis: a frame a data frame indexed by the axis's names, a cell its row from 0 as scanpy's `uns['iroot']`, cells the object's `obs_names`; a modality's element on its rows in `mdata.mod[m]`, raw's gene axis in `adata.raw`), planned in three passes as the web copy plans them (`decide_computed`, each element's status and value made once; `follow_labelings`, an element by a labeling's categories written only where the column, as the apply leaves it, holds them in order; `computed_rows`), and their record in `uns['cellucid']['computed']`; `_names.py`: what the names a session uses are called in an object that earlier applies renamed columns and categories of (the web app's `history/names-held.js`); `_table_columns.py`: the names a step gives the numbered columns of its computed tables (a gene program), in every table of the result (the shared `computed_column_names.json` cases); `_groupings.py`: the records that name an obs column and its categories (scanpy's and an enrichment's), by the table's `groupings`, and what an analysis's groups are called now; `_obsm_fields.py`: the obsm column name rule (`X_pca[3]`, `table[Name]`, the shared `obsm_column_fields.json` cases), read by the apply's required fields, its check of an object and a copy of a field; `_analyses.py`: the analysis results an object keeps, each kind by its record: a Marker genes result as scanpy's `uns['rank_genes_groups']` (`_rank_genes_groups.py`), an Enrichment result as `uns['enrichment']` (`_enrichment.py`), decoded by `_analysis_codec.py` and recorded in `uns['cellucid']['analyses']`; the same rules as cellucid-r, both held to the golden histories' expected plans) | want to change how results or a session's state reach AnnData |
| `src/cellucid/vector_fields.py` | CellRank drift → vector fields | want to add helpers for velocity/drift conventions |
| `src/cellucid/web_cache.py` | the web app a server serves: what a start fetches of it, the folder it is kept in, and each file by its digest (`R/web-cache.R` keeps the same folder) | want to change where the app comes from, what is fetched when, or how it is kept |
| `src/cellucid/cli.py` | the `cellucid` command (`cellucid serve`, `cellucid mcp`) | want to add or change a command-line option |
| `src/cellucid/mcp.py` | `cellucid mcp`, the local MCP server for agent apps: the list of tools, a call run in the viewer or by the server itself, the person asked in the app, a call the app gives up | want to change what an agent app is answered |
| `src/cellucid/_mcp_wire.py` | MCP over stdio, without Cellucid: the messages, both forms of the protocol, a thread for each call, begun in the order sent, progress, a question to the person, a cancel, and the pipes kept for the protocol alone. Versions, names, codes and sentences are the web app's (`bridge/mcp-protocol.js`, in `mcp_tools.json`) | want to follow a new revision of MCP |
| `scripts/generate_agent_apps.py` | how AI apps start `cellucid mcp`, on which Python and under which words, said once: it writes the plugin's JSON files, the Claude Desktop extension (`cellucid.mcpb` of the web app's repository, on its site), `setup.md` beside it, which an app reads when it is asked to set Cellucid up, and, with `--repository`, the plugin's own repository. `tests/test_agent_apps.py` holds them to it and to this package | want to change how an app starts the server, or what it shows of Cellucid |
| `agent-extension/main.py` | how the Claude Desktop extension starts: the newest release or, where that cannot be fetched, the one that is there | want to change what a start does |
| `agent-plugin/` | the plugin of Claude Code, Codex, ChatGPT and VS Code, which is the whole of `theislab/cellucid-plugin`; its skill `analyze` says how a sound analysis goes (`skills/analyze/SKILL.md`) | want to change what an agent knows of an analysis |
| `src/cellucid/_mcp_core.py` | one agent connection without the transport: which viewer it drives, the tools (`mcp_tools.json`, generated by the web repository), the app's name, `cellucid_status`, the sentences an agent reads | want to change how a viewer is chosen or what is said when none is |
| `src/cellucid/_agent_viewer.py` | the viewer `cellucid mcp` opens itself: opening a dataset in the place of another, what a call waits for meanwhile, showing its page again, going on in a window | want to change what happens between a dataset asked for and the first call on it |
| `src/cellucid/_replay.py` | `cellucid.replay()` and `cellucid replay`: a saved history applied again on another file in the unseen page, and what it made written into a folder by the page's own exports | want to change what a replay writes; what a step does on another dataset is the web app's (`app/history/replay.js`) |
| `src/cellucid/_agent_find.py` | which tools a request in words means, for an app that cannot search its tools |
| `src/cellucid/_agent_search.py` | a file named without its place, looked for in the folders an agent may open from |
| `src/cellucid/_agent_files.py` | the folders an agent may open from and write into, and the results folder, where a file is written whole and never takes another's place | want to change which paths are allowed or how results are named |
| `src/cellucid/_hidden_page.py` | the viewer's page where nobody sees it: the person's settings and the memory it is told, when it is ready, why it could not start, whether it may be ended | want to change what the unseen page starts with |
| `src/cellucid/_hidden_browser.py` | an installed Chrome, Edge or Chromium without a window, driven over a pipe: finding it, its process, its messages, the files a page hands it, kept in its own folder (knows nothing of Cellucid) | want to change which browser is used or how it is started and ended |
| `src/cellucid/_agent_link.py` | a viewer's end for agents (`ViewerAgentPort`), the agents folder, and a published viewer found and driven from another process (`RemoteViewerLink`) | want to change how `cellucid mcp` reaches a viewer |
| `src/cellucid/_agent_endpoint.py` | a viewer published to the agent apps of this computer: its record in the agents folder and the loopback endpoint another process drives it by. Loaded by a viewer, never by the start of `cellucid mcp` | want to change what a published viewer answers or refuses |
| `src/cellucid/_addresses.py` | the web app's address, and the host and port a viewer is served at by default; no imports, so that the command line knows them without loading a server | want to change a default address |
| `src/cellucid/subsample.py` | `subsample_cells()`: the subsampling specification, implemented as the web app's `data/subsample.js` and R's `subsample.R` (pinned by the shared conformance fixture) | want to change which cells a subsample keeps (change all three) |
| `src/cellucid/_cell_names.py` | whose rows a Series or a DataFrame holds: the names its index gives, and the refusal where two inputs name their cells differently | add a function that takes values or cells: it reads the names, never the places |
| `src/cellucid/_file_versions.py` | strong validators of a file's version, read from the open file: the server's `ETag` and dataset list (R's `.file_version()` builds the same tag) | want to change when a file counts as changed |
| `src/cellucid/_console.py`, `src/cellucid/_plural.py` | encoding-safe console output; the noun a count takes | want to change user-facing console text |

---

## The core contract: the dataset as stored

Every dataset reaches the viewer as the file or folder it is on disk, read as
it is: the web app's own readers (HDF5, Zarr, R serialization, MatrixMarket
text) read it directly, from a server route, a link, or a file picked in the
browser. An in-memory AnnData, and an AnnData file not in priority order, are
served by Python as a Zarr store in priority order made as the viewer reads it
(`src/cellucid/_served_store.py`), and so is an in-memory MuData, as a MuData
store. A file written by
`prepare()` follows the Cellucid-ready AnnData contract
({doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification`):
gene-major, chunked for range reads, and naming itself in `uns['cellucid']`.
A server only adds `/_cellucid/datasets`, which names the dataset and states
the launch choices — see
{doc}`09_server_mode_architecture_endpoints_and_security`.

---

## Data flow diagrams (high level)

### A) Preparing a dataset (fast + shareable)

1) Python: `prepare(...)` checks the inputs and writes one Cellucid-ready
   AnnData (CPU + disk work, once).
2) Anything that opens AnnData opens it: a server (below), the web app's file
   buttons, or a link to wherever it is hosted.

### B) AnnData server workflow (nothing converted)

1) Python: `AnnDataServer` classifies the path by the input format registry
   (`classify_anndata_path`), presents an in-memory AnnData, an AnnData file
   not in priority order, and a MuData, Loom or 10x file as a Zarr store in
   priority order made as the browser reads it (`_served_store.py`,
   `_served_formats.py`; an in-memory MuData as a MuData store), reads its
   metadata (an R object and a MatrixMarket folder are
   read by the browser alone), and checks the launch choices against it.
2) Browser: reads `/_cellucid/datasets`, then opens the store at
   `/_cellucid/anndata/<dataset_id><ending>` (the file's own ending, such as
   `.h5ad`, `.zarr.zip`, `.loom` or `.rds.gz`), `<dataset_id>.zarr/<key>` for a
   Zarr folder, or `<dataset_id>/<file>` for a folder of files, whose file list
   `/_cellucid/datasets` carries.
3) Browser: to show `FOXP1`, its HDF5/Zarr reader issues HTTP range requests
   for exactly that gene's bytes; Python answers each with `206` and the bytes
   on disk.

### C) Notebook embedding + hooks workflow

1) Python: `show_anndata()` prepares the dataset (an `AnnDataServer` that is
   never bound), creates a `viewerId` and `viewerToken`, and shows a `Widget`.
2) Notebook: the widget's output frames `https://app.cellucid.com/?viewer=embedded`
   and hands the page the id, the token and a `MessagePort`.
3) Frontend: the viewer reads the data through the port (the widget relays
   each request to the kernel), opens its channel and says hello with its
   `viewerId` and `viewerToken`.

A browser-tab viewer (`AnnDataViewer`) instead binds the server (port 8765, or
the next free port when another viewer holds it and no port was given), and
the page at `<server>/?viewer=true&viewerId=…&viewerToken=…&anndata=true`
opens its channel at `/_cellucid/ws`.
4) Python → frontend: commands on the channel; frontend → Python: events on
   the same channel.

---

## Architecture diagram (recommended)

If you want a single figure you can refer to in bug reports and onboarding, add an architecture diagram.

---

## Invariants (do not break these without a coordinated frontend change)

### 1) Cell indices are positional

Frontend selections/highlights are expressed as **row indices** (0-based positions).

Implications:
- If you reorder cells, the same indices refer to different biological cells.
- For “transfer state” between datasets, you need stable dataset identity + explicit mapping logic.

### 2) The Cellucid-ready AnnData is a shared contract

Users will:
- prepare a file once,
- host/share it,
- and expect it to keep opening.

If you change element names, layouts, `uns['cellucid']` keys, or launch-default
semantics, you must change cellucid-r's writer, the web app's reader, and the
specification page together.

### 3) Notebook environments are hostile to assumptions

Do not assume:
- the browser can reach `http://127.0.0.1:<port>` (remote kernels, Colab),
- mixed-content is allowed (HTTPS notebooks),
- network access is available (airgapped environments),
- or that the kernel hears the viewer while a cell runs (it does not: a
  widget's messages arrive between cells).

Notebook constraints drive the existence of:
- the notebook widget, which needs no port, address or proxy,
- for browser-tab viewers, the web app served beside the data and the
  explicit `client_server_url` argument,
- and the debugging helpers in `viewer.debug_connection()`.

---

## Troubleshooting (quick routing)

### Symptom: “I changed Python and now the viewer fails to load data”

Likely causes:
- you broke an invariant of the Cellucid-ready AnnData (element names, encodings, codecs),
- Python and the configured web source publish different current contracts,
- you introduced a CORS/origin mismatch.

Start with:
- {doc}`07_prepare_writer_architecture` (writer invariants),
- {doc}`09_server_mode_architecture_endpoints_and_security` (HTTP + CORS checks),
- {doc}`12_debugging_playbook` (how to capture minimal repro).

### Symptom: “Hooks/events stopped working”

Start with:
- {doc}`11_hooks_events_protocol_and_schema`,
- {doc}`10_jupyter_embedding_architecture`,
- then run `viewer.debug_connection()` and follow {doc}`12_debugging_playbook`.
