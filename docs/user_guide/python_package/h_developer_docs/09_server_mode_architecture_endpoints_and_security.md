# Server mode architecture, endpoints, and security

This page documents the Python HTTP server that powers Cellucid: it serves
*one dataset* — a file or folder in any format Cellucid reads, or an in-memory
AnnData or MuData — whose bytes the web app reads itself.

It also covers the web-asset delivery, the viewer channel (hooks), and
security caveats.

---

## The server (`AnnDataServer`)

Every entry point — `cellucid serve`, `serve_anndata`, `show_anndata` — runs
it, with nothing converted, for any format of the input format registry
(`input_formats.json`, shared byte for byte with the web app and cellucid-r):

| `kind` | What | Served as |
|---|---|---|
| `h5ad` | `.h5ad` | one file |
| `zarr` | AnnData Zarr (v2 or v3) | a folder key by key, or one `.zarr.zip` |
| `h5mu` | MuData `.h5mu` | one file |
| `mudata-zarr` | MuData Zarr | a folder key by key, or one `.zarr.zip` |
| `spatialdata` | SpatialData Zarr | a folder key by key, its shapes' Parquet files too, or one `.zarr.zip` |
| `loom` | `.loom` | one file |
| `tenx-h5` | 10x Cell Ranger `.h5` | one file |
| `tenx-outs` | a Cell Ranger `outs/` folder | a folder of files, listed |
| `xenium-outs` | a Xenium output folder | a folder of files, listed |
| `mtx` | a MatrixMarket folder (a `.mtx[.gz]` file of any name: `matrix.mtx.gz`, GEO's `GSM…_matrix.mtx.gz`) | a folder of files, listed |
| `rds`, `rda` | R objects `.rds`, `.rda`/`.RData`, gzipped or not | one file |

A file is taken by its name and is then what its first bytes and HDF5 root
say (an HDF5 root marked `anndata` is an `h5ad`, one marked `mudata` an
`h5mu`); a folder is a Zarr store by its root metadata (a MuData by its
root's `encoding-type`, a SpatialData store by its `spatialdata_attrs` or by `tables` with no
`obs`, `var` or `X`), else what its files make it. An AnnData, MuData, Loom or 10x file not in
priority order, and an in-memory `AnnData` or `MuData`, are served as a Zarr store (a MuData Zarr
store for a MuData) in priority order, made as the browser reads it
(`_served_store.PriorityStore`), so the last column is of a file served as it is. An expression
matrix held in memory, and a cell-major `X` of a file, are laid out gene-major by the store's
background worker (`prepare_data/_gene_major.py`); a key of one not laid out
yet is made from the source as it will be laid out
(`GeneMajorLayout.entries_now`, `count_prefixes`, a dense strip taken from its
rows). What takes longer than 0.75 s to make (a pass over a large
matrix, an array the file stores in chunks), and a key of a file's matrix not
counted yet, is answered `503` with `Retry-After: 1` and how far it is, while
it is made once for every request that asks (`_Makings`).

Implementation:
- `cellucid-python/src/cellucid/anndata_server.py` (routes, launch choices)
- `cellucid-python/src/cellucid/_anndata_files.py` (classifying the path,
  reading AnnData and MuData metadata)
- `cellucid-python/src/cellucid/_served_store.py` (the store in priority
  order: chunks made on request from an object or a file)
- `cellucid-python/src/cellucid/_viewer_channel.py` and `_websocket.py` (the
  viewer channel)

The server is a threaded HTTP/1.1 server with keep-alive connections, because
the browser reads one file with many range requests.

Its shared building blocks:
- CORS rules
- the isolation headers of the web app's answers
- the `Host` check and request draining

Shared code:
- `cellucid-python/src/cellucid/_server_base.py`

---

## Common endpoints

These endpoints are always served:

### `GET /`

Serves the web app's page ({ref}`server-web-app`).

### `GET /_cellucid/health`

Health check for debugging:

```bash
curl -s http://127.0.0.1:8765/_cellucid/health | python -m json.tool
```

### `GET /_cellucid/info`

Server metadata (version, format, counts, the bound address, and the program
serving the viewer):

```bash
curl -s http://127.0.0.1:8765/_cellucid/info | python -m json.tool
```

(python-protocol-capability-endpoint)=
### `GET /_cellucid/protocol`

Where the viewer channel is, and what this installation accepts on it:

```bash
curl -s http://127.0.0.1:8765/_cellucid/protocol | python -m json.tool
```

```json
{
  "schema": 6,
  "channel": "_cellucid/ws",
  "commands": ["action", "agent_answer", "agent_call", "agent_cancel", "agent_list",
               "debug_snapshot", "freeze", "load_session", "ping", "requestSessionBundle",
               "take_files"],
  "events": ["action_file", "action_result", "agent_answered", "agent_asking", "agent_progress", "agent_result", "agent_tools",
             "click", "color_by", "command_error", "data_mapping", "debug_snapshot",
             "history_changed", "hover", "pong", "ready", "result", "result_removed",
             "results", "selection", "session_bundle", "session_loaded"]
}
```

- `schema` — the number of the viewer protocol. A page of another number opens
  no viewer and says which side to update
  ({ref}`why there is a number <viewer-protocol-number>`).
- `channel` — where the viewer opens its WebSocket, relative to the server's
  base address.
- `events` — every event type `_require_inbound_jupyter_event` accepts on the
  channel. A viewer sends only the types named here.
- `commands` — every command this installation may send to the viewer, which
  is also exactly the set of names a `command_error` may report as having
  failed. The `agent_*` commands carry an agent app's tool calls
  (`cellucid mcp`, {doc}`../../web_app/p_developer_docs/31_local_agent_connection`);
  their answers are the `agent_*` events, delivered to the viewer's agent
  port and never to the notebook's hooks.

Under one number the lists may still grow, so a viewer tests for the
capability it needs rather than inferring it from a release number. Read
{doc}`11_hooks_events_protocol_and_schema` for why the route exists at all.

The body is a constant of the installed package — no viewer id, no token, no
dataset — so this route needs no credentials, exactly like `/_cellucid/health`
and `/_cellucid/info`. It is answered from the same declaration the validator
reads, so it cannot announce a capability the notebook would then reject.

Implementation:
- `_protocol_capability_document` in `src/cellucid/jupyter/_wire.py`

### `GET /_cellucid/ws` (the viewer channel)

One WebSocket per notebook viewer, carrying Python's commands to the viewer
and the viewer's events back
({doc}`../e_jupyter_hooks/05_architecture_viewer_channel`):

- the upgrade passes the `Host` check (`421`) and an `Origin` check (`403`):
  the server's own host, a loopback name, or a host in `allowed_hosts`;
- the first frame is `hello` with the viewer's id and token, answered
  `welcome`, or closed with `4401`;
- commands are JSON text frames, and binary frames for an `action` whose
  parameters hold arrays (each array's elements after the header, read in
  place by the viewer), queued in the viewer's outbox until it connects and
  flushed in order;
- events are JSON text frames (at most 1 MiB) and binary frames for
  `selection` (uint32 cell indices, read in place), `result` (a result's
  cells and values), `action_result` (an action's outcome as UTF-8 JSON),
  `action_file` (streamed to where the action's `save_to` says) and
  `session_bundle` (streamed to a temporary file). A binary body is read as
  its bytes arrive, never into a buffer the size a frame or header names; a
  selection longer than the dataset's cells, a cell (a selection's, a
  hover's, a click's) beyond them, or a result for a dataset of another size
  is refused (`1009`, `1008`), the dataset's cell count being the one this
  process serves, else the one the viewer's `ready` reported, as cellucid-r
  checks them;
- the server pings every 20 s; `viewer.stop()` or the server stopping closes
  the channel with `1001`, a newer channel of the same viewer replaces it with
  `4409`, and a frame that breaks the rules closes it with `1008` (`1002`,
  `1007` or `1009` for a frame that breaks the WebSocket framing, is not
  UTF-8, or is a text frame over 1 MiB) before any hook runs;
- every close is the orderly one of RFC 6455 §7.1.1: close frame, then the
  write side shut down, then what the page still sends read and dropped until
  it closes its side (at most `CLOSE_DRAIN_SECONDS`, 5 s), and only then the
  socket closed. A thread waiting to read notices a close made from another
  thread within 0.25 s. Closing with input unread would reset the connection,
  and on Windows the reset discards the close frame before the page reads it.

Implementation:
- `accept_viewer_channel` in `src/cellucid/_viewer_channel.py`, over the
  RFC 6455 framing in `src/cellucid/_websocket.py`

The server answers no `POST`: every one is refused with `405`.

---

## AnnData server details

The server computes nothing per request. The web app's own reader reads the
data; the server names the dataset, serves its bytes, and states the launch
choices.

### Startup

`AnnDataServer(...)` runs three numbered steps before `start()` adds the
fourth:

1. `[1/4] Detecting format` — classify the path (the table above) and resolve
   the dataset identity: `dataset_name`/`dataset_id` as given, else
   `uns['cellucid']['name']`/`['id']` of an AnnData or MuData, else the file's
   name or the object's label (`_resolve_identity`, which prints an id it
   made). An in-memory AnnData or MuData, and an AnnData, MuData, Loom or 10x
   file not in priority order (or in it, but holding an array whose codec the
   browser cannot decode), is planned as a Zarr store in priority order:
   `obs`, `var`, `uns`, `varm`, `varp` written in memory, every per-cell
   array's chunks made on request, uncompressed. It is released when the
   server stops or Python exits.
2. `[2/4] Reading metadata` — for an AnnData or MuData, cell and gene counts
   and the names of the stored elements (a MuData's shared cells, its
   modalities, and the default modality's genes); no array is read. Other
   formats are read only by the browser.
3. `[3/4] Checking launch choices` — every choice named (`embedding_defaults`,
   `knn_key`, `expression_source`, `var_gene_id_column`, `latent_key`,
   `vector_field_default`, `obs_keys`, `normalize_embeddings`,
   `centroid_min_points`, `modality`) must have its exact form, and, for an
   AnnData or MuData, exist in the store with a usable shape (`modality` only
   for a MuData); for the other formats the viewer checks them when it opens
   the data. For a Zarr folder without consolidated metadata, the server
   builds it in memory here.
4. `[4/4] Starting server` — have the web app, and bind.

### `GET /_cellucid/datasets`

One dataset, its store, and the launch choices that were set:

```json
{
  "datasets": [
    {
      "id": "pbmc-demo",
      "name": "PBMC demo",
      "anndata": {
        "file": {"url": "_cellucid/anndata/pbmc-demo.h5ad", "kind": "h5ad",
                 "layout": "file", "size": 2799976,
                 "etag": "\"2ab9e8-18e27b3d58754f73-18e27b3d58754f73-1a058bb9\""},
        "defaults": {"embedding2d": {"key": "X_umap", "columns": [1, 0]},
                     "knn": "connectivities"}
      }
    }
  ]
}
```

- `file.url` is relative to the server's base URL (the server cannot know the
  address a browser reaches it by, through a tunnel or a proxy). `kind` is the
  registry's format id (the table above); `layout` is `"file"`, `"zip"` or
  `"folder"`; `size` and `etag` are given for a file and absent for a
  folder. Both are read from the file when the list is asked for: `etag` is
  the strong validator its bytes are answered with (below), and the viewer
  takes it as the file's version -- what it keeps of the file (its byte
  cache, a kept gene index, a converted store) is filed under it and kept
  across visits, a rewritten file is a new version, and a response with
  another `ETag` than the one listed is refused rather than mixed in. A file
  that is gone is answered `404` (`<name> is no longer readable`).
- A folder of files (`tenx-outs`, `mtx`) also lists them, because a browser
  cannot list a folder: `"files": [{"path": "GSM1_matrix.mtx.gz", "size":
  1234, "etag": "\"4d2-…\""}, …]`, every regular file below it with its
  exact size and validator (hidden files left out). A Zarr store folder lists nothing; its consolidated metadata
  names its keys.
- `defaults` holds only the launch choices given at startup. A choice left out
  is taken from the store's own `uns['cellucid']['defaults']`, else the viewer's
  default rule ({doc}`../../web_app/b_data_loading/13_data_mapping`).

### `GET /_cellucid/health` and `GET /_cellucid/info`

`/_cellucid/health` answers
`{"status": "ok", "type": "anndata", "version", "format", "n_cells", "n_genes"}`,
with `format` the registry's format id. `n_cells` and `n_genes` are `null` for
a format Python does not read (an R object, a Loom, 10x or MatrixMarket
dataset): the browser learns them when it opens the data. All three are `null`,
and `/_cellucid/datasets` lists nothing, where the server serves the page alone
(`cellucid mcp`, when a sample or a link is asked for first). `/_cellucid/info`
carries the same `version`, `type`, `format`, `n_cells` and `n_genes`, plus
`host` and `port`, and `runtime`: what opened the viewer -- `"jupyter"` (a
notebook kernel: `show_anndata()`, `cellucid.Widget`, an `AnnDataViewer` or
`serve_anndata()` there), `"python"` (a script or session outside a notebook),
`"cellucid-serve"` (`cellucid serve`), `"cellucid-replay"` (`cellucid replay`,
`cellucid.replay()`), `"cellucid-mcp"` (`cellucid mcp --open`); the R package's viewer says `"r"` (`cellucid_view()`,
`cellucid_serve()`) or `"r-mcp"` (`cellucid_mcp(open = …)`). The shared
protocol file declares them with each one's label and language
(`viewer-protocol.json`, `runtimes`); the web app's one table of them
(`VIEWER_HOST_RUNTIMES`, `assets/js/data/viewer-protocol.js`) gives what the
person reads: the Dataset box's label ("Jupyter", "Cellucid server", "R"),
the words every viewer sentence names the host by ("the notebook", 'the
"cellucid serve" command', "the AI app's Cellucid"; "the program serving this
viewer" before the host said), how an older package becomes the newest one, how
to open the viewer again, and the language its history steps are labeled with
(`python` or `r`).

### `GET /_cellucid/dataset?name=<path>` (only of `cellucid mcp`'s viewer)

Another dataset of this computer by its path, for the viewer's own page: a
reference to map cells onto. It needs the viewer's token (`Authorization:
Bearer …`; `403` without it) and answers `{"name", "url"}`, the file's place in
the folder the person allows and the address of a server of that file alone, or
`{"refused"}`, a sentence for the reader. Which files it answers is the person's
word ({doc}`../d_viewing_apis/18_local_agents_mcp`). Every other server answers
`404`: `AnnDataServer.dataset_at` is None.

### The store: `/_cellucid/anndata/<dataset_id>…`

The route is named by the dataset id, so the local file name is never
published:

- `/_cellucid/anndata/<dataset_id><ending>` — one file, under the ending its
  format names it by (`.h5ad`, `.h5mu`, `.loom`, `.h5`, `.rds.gz`, …);
- `/_cellucid/anndata/<dataset_id>.zarr.zip` — a zipped Zarr store;
- `/_cellucid/anndata/<dataset_id>.zarr/<key>` — a Zarr store folder, key by
  key. An absent key answers `404`, which a Zarr reader takes as "absent" (an
  unwritten chunk is its fill value, unless its array says
  {ref}`every chunk is stored <every-chunk-stored>`: then the viewer refuses it as
  lost, and so does the server where it lays the store out anew,
  `file-store-incomplete`); a key may not leave the store. So nothing
  else is a `404`: a file that is there but cannot be read answers `500` with
  the system's reason, and every key of a folder that was moved or removed
  `409` (`<name> is gone from disk since the server opened it …`);
- `/_cellucid/anndata/<dataset_id>/<path>` — one file of a folder of files;
  an absent or escaping path answers `404`.

Every answer is exact: `GET` and `HEAD`, a single `Range` answered with `206`
and `Content-Range`, an unsatisfiable or multiple range refused with `416`,
`Accept-Ranges: bytes`, and an `ETag`. CORS exposes `Accept-Ranges`,
`Content-Encoding`, `Content-Length`, `Content-Range` and `ETag`, so the
viewer's reader can see them. The viewer sends nothing but one `Range`
header, a CORS-safelisted request, so no preflight is made.

What a request costs is kept small, because a browser reads a file with
thousands of them:

- a file's bytes go from the page cache to the socket with `sendfile`
  (`socket.sendfile`), never read into Python, and are never compressed;
- `TCP_NODELAY` on every connection, so a small answer is not held back
  waiting for the client to acknowledge its headers;
- the listen backlog is the platform's maximum, so the six connections a page
  opens at once never wait for a retry.

A server takes its address and asks nobody for the name of it
(`CellucidHTTPServer.server_bind`). The standard library's `HTTPServer` asks, and
where nobody answers (a Mac on a VPN, behind a firewall or without a network),
every start would wait until the question is given up. `server_name` is the
address itself.

The browser may keep what it read: store bytes are sent with
`Cache-Control: no-cache` and a strong `ETag` (the file's size, modification
time, status-change time and inode, read from the open file — on Windows the
status-change time is NTFS's change time, read from the file's handle, not
`st_ctime`, which is the creation time there: a file rewritten in place, even
with its modification time put back, or replaced by a copy moved over it gets
a new one; only two writes of the same size within the file system's timestamp
resolution — nanoseconds on APFS, ext4 and NTFS — could share one), so a reload revalidates them (`If-None-Match`, answered
`304 Not Modified` with no body) instead of downloading them again. A file that
changed has a new `ETag`: a range asked with `If-Range` naming the old one is
answered with the whole current file, and the viewer refuses to mix two
versions of a file it has open.

```bash
curl -sI -H 'Range: bytes=0-7' http://127.0.0.1:8765/_cellucid/anndata/pbmc-demo.h5ad
```

Implementation:
- `AnnDataRequestHandler` in `src/cellucid/anndata_server.py`; the web app's
  reader of this document is `assets/js/data/served-anndata.js`.

---

(server-web-app)=
## The web app a server serves

A server serves the web app from its own origin, from a copy kept on the
computer (`web_cache.py`; cellucid-r's `R/web-cache.R` does the same and
keeps the same folder). The web app's address publishes, beside the app,
`cellucid-web-assets.json`: every file of the build with its SHA-256, length
and media type.

**At every `start()`**, before it binds, the server asks for that list. If it
is the one kept (the tag the source gave it says so), nothing else is asked.
Else it fetches what the app needs with no network and the folder does not
hold: `index.html`, `assets/offline-files.json` (the build's own list of
those files, which its service worker reads too) and what that names,
compressed, twelve at once over connections that are kept. Every other file
of the build (source maps, the app's sources, the sign-in pages) is fetched
when a page asks for it, and kept then.

**The folder** holds `files/<sha256>`, or `files/<sha256>.gz` where the source
sent it compressed, and `build.json`:

| Field | What it says |
|---|---|
| `version` | 1 |
| `source_url` | where the build came from: another source's copy is not served for this one |
| `inventory` | the SHA-256 of the list of the build served, which is kept as a file too |
| `etag` | the tag the source gave that list |
| `previous` | the list of the build before, whose files stay for a server that still runs |

A file is written whole and moved into place under the digest of its content,
`build.json` last: a download that is cut short leaves the build that was
there, and the next start fetches the rest. A new build removes what neither
it nor the one before it names, once that is a day old: a younger file may be
of another start, which was given another build and has not written its record
yet.

**A line that stands still is waited for, by one rule in both packages.** A
file whose connection is cut, or sends nothing for 15 seconds, is given up;
when no connection sends anything for that long, every file is. A round that
ends with files given up is followed by another, over new connections, as long
as it brought something: a file, or more of one than the rounds before. So a
line that comes back is used, however often it stands still. A dead one ends
the start after a round that brought nothing, and so does one that is always
cut at the same place, which would otherwise be asked without an end. What the
source refuses (a status, other bytes than declared) is not asked for again.
After 5 seconds of silence one message says that the start waits, unless it is
quiet. When a start ends, its error says how many of the files are here, and
that the next start goes on from there; it says to connect to the internet
only where the source never sent anything. (The 15 seconds are `timeout`, and
the 5 a third of them.)

**A server reads the needed files once**, checks each against its digest and
holds them in memory (7 MB), so it serves the build it started with to its
end, whatever a later start or `clear_web_cache()` does to the folder. A file
goes to the browser as it came, `Content-Encoding: gzip`, under an `ETag` that
is its digest; a client that takes no gzip gets it unpacked, under another.

**Whatever goes wrong at the source** (no network, a build that is being
published, a file with other bytes than the list declares), the build kept
from that source is served, and the start says why. With none, the start stops.
A file that is not kept and cannot be fetched when a page asks for it is a
`503` that says so. An object the list does not name is a `404`.

**A package may be out some minutes before its web app**: a release puts the
packages on PyPI first ({doc}`../../../contributing/releasing`). The list says
which number of the viewer protocol the build's page speaks
(`viewer_protocol`). A build that speaks a lower number than the package, or
says none, is not served, neither from the source nor from the folder. A build
whose list names files the source does not have, or has with other bytes, is
one that is being put up. In each case the start stops at once, writes no
`build.json`, and says in one sentence that the web app of this version is not
published yet and to try again in a few minutes (code
`web-app-not-published`). A build that speaks a higher number is served: its
page says that the package is the older one and how to update it.

**A folder that cannot be written to stops no start.** What was fetched is in
memory, and is served from there; the start says that the next one fetches it
again. A file the folder keeps from this account is fetched like one that is
not there. `build.json` is written only when the folder holds every needed
file. A folder whose `build.json` is another program's is refused, by a start
and by `clear_web_cache()`. The words of all of this are
`web_cache.WEB_APP_*`, the same in both packages.

Why this exists:
- the page and the data share one origin, so a browser tab needs no CORS and
  meets no mixed content (a notebook widget does not use it: its page is the
  app at `web_source_url`, and its reads go through the widget).
- the page is the published build's, byte for byte, so it starts the way a
  deployed site does: the page bundle and the workers' bundles, and the code
  cache registered at the viewer's origin. A page runs the app's source
  modules only where a server of the web app's working tree marked it as its
  own origin's ({doc}`../../web_app/p_developer_docs/03_build_run_and_deployment`); a
  copy fetched from such a server (`--web-source-url
  http://127.0.0.1:<port>`) carries that server's mark, which names another
  origin, and runs the bundle too.

The folder is `--web-cache-dir` or `web_cache_dir=` (see
{doc}`06_configuration_env_vars_and_logging`).

The list of files is read by its `version` alone
(`web_cache.parse_web_inventory`; cellucid-r's `.parse_web_inventory()`): a
field a package does not know is left alone, because the web app is published
more often than a package is updated. What a package needs of it is held to:
paths from the site's root, each once; a digest, a length and a media type for
each; `index.html` and `assets/offline-files.json` among them; and in
`pages_without_isolation_headers` only pages of the build.

(server-refusals)=
### What a refusal carries

An answer by which the server refuses a request for a reason of its own is one
sentence, written for the person (`text/plain`), and the header
`Cellucid-Refusal` with the code of the rule. The page says that sentence as it
is, in place of the general one for a host that fails, wherever the request came from:
a chunk of a store, a range of a file, a document, a notebook's widget. The
header is listed in `Access-Control-Expose-Headers`, so the hosted app reads it too.

| Status | Code | When |
|---|---|---|
| `500` | the error's own, for example `viewer-layout-failed` | A `ViewerError` in Python, `.viewer_refused()` in R: the message says what failed and what to do |
| `500`, `404` | `viewer-file-unreadable` | A file that is there cannot be read, or the served file is gone |
| `409` | `viewer-file-changed` | The file or folder changed or moved since the server opened it |
| `410` | `viewer-stopped` | A widget asks for a viewer that was stopped |
| `500` | `viewer-fault` | Any other error. Its words may name files of the computer, so they go to the log (in R, the console), and the sentence says where to look |

Three kinds of answer carry no code, since they refuse nothing a person asked for: an absent
key of a store (`404`), a chunk that is not made yet (`503` with `Retry-After`), and a
request the page never makes (`400`, `403`, `405`, `416`, `421`, `426`).

In the code: `_refusal_answer` and `_failure_answer` in `anndata_server.py`;
`.text_response(refusal = )` and `.failed_response()` in `R/viewer-server.R`;
`ownFaultOf` in the web app's `formats/io/byte-source.js`. The codes are listed with every
other refusal's in `tests/fixtures/refusal_codes.json`.

(server-isolation-headers)=
### The isolation headers: which answers carry them

A server that serves the web app is the app's host, and sends what a host of
the app sends to make its tabs cross-origin isolated
({ref}`isolation-headers`): `Cross-Origin-Opener-Policy: same-origin`,
`Cross-Origin-Embedder-Policy: require-corp` and
`Cross-Origin-Resource-Policy: cross-origin`, all three or none. One function
decides, for every answer (`CORSMixin.isolation_headers` in `_server_base.py`,
called from the handler's `end_headers()`; cellucid-r's
`.isolation_headers()` in `R/viewer-server.R`, called from
`.finish_answer()`):

| Answer | Headers | Why |
|---|---|---|
| Any path that is not under `/_cellucid`, from a server that serves the web app: the page (`/`, `/index.html`), a script, any other asset, their `HEAD`, a `404` (an undeclared asset, the inventory's own path, a path of nothing), `405`, `204` (a preflight), `421` (a refused `Host`), `500`, a request whose path could not be read | all three | The opener and embedder policies isolate the tab. A page under the embedder policy starts a worker only from a script answered with the policy, and any script may be a worker's. The page reads its own policy from a `HEAD` of its address (`assets/js/utils/embedder-policy.js`). The resource policy lets a page of another site that is itself isolated frame the app. Errors carry them as a proxy's rule would add them: nothing is half of it |
| A page the build's list of files names in `pages_without_isolation_headers`, and its `HEAD` | none | The page must stay outside the policies to do its work (the window Google's sign-in runs in) |
| `/_cellucid/health`, `info`, `datasets`, `dataset`, `protocol`; the store's bytes under `/_cellucid/anndata/…` (`200`, `206`, `304`, `416`, `404`, `409`, `500`, `503`); every error, preflight and refused `Host` on a path under `/_cellucid` | none (CORS as before) | They are read with `fetch`, from the server's own origin or across origins under CORS, which no embedder policy checks. The resource policy `cross-origin` would declare a private dataset's bytes loadable, unread, into any isolated page's process; the CORS allow-list is the one statement of who reads them |
| `/_cellucid/ws`: the `101` of the upgrade and its refusals (`426`, `400`, `403`) | none | No embedder policy checks a WebSocket; the channel has its own `Origin` check and token |
| The agents' endpoint (`/_cellucid/agent/…`: a server of its own in Python, a route of the same server in R) | none | It refuses every request that carries an `Origin`: no page reads it |
| Any answer of a server started with `serve_web_ui=False` | none | It serves no page |
| What a notebook widget's page reads (`AnnDataServer.answer_request`) | none | The answers travel through the kernel, not HTTP, and only the `/_cellucid` routes are answered there |

The list of pages is that of the build the server started with, in Python as
in R. What is compared is the asset the
request's decoded path names, found as the router finds it
(`web_asset_path`, `.web_asset_path()`: the page for `/`), so a listed page
is left out at every address that serves it, with a query or a
percent-encoded spelling too.

The table both packages' tests run, case by case, is one shared file:
`tests/fixtures/isolation_headers_conformance.json` (its home; cellucid-r's
`tests/testthat/fixtures/` holds a byte-for-byte copy).

What follows for a page:

- **The app served by this server, in a tab at a loopback address** is
  cross-origin isolated (loopback is a secure context).
- **The same tab at a plain `http://` network name** (a wildcard bind opened
  from another machine) is not: a browser ignores the opener and embedder
  policies outside a secure context, and the app runs as on a host that
  sends none (measured in three engines:
  {doc}`../../web_app/p_developer_docs/39_decisions_cross_origin_isolation`).
- **The hosted app, isolated or not, reading this server** makes CORS
  requests, which the embedder policy does not check: the CORS headers are
  all it needs, and all it gets.
- **A frame** (a notebook widget, an IDE's viewer pane) is not isolated by
  these headers, and is bound by the embedder policy all the same
  ({doc}`../../web_app/p_developer_docs/39_decisions_cross_origin_isolation`).

---

## Security model (practical, not theoretical)

### Default stance: local/trusted

By default the server binds to `127.0.0.1` (local only). This is the recommended mode for private datasets.

The bind address alone is not the boundary: a page in another tab can re-point
its own DNS name at `127.0.0.1` (DNS rebinding) and the browser then treats this
server as same-origin. Cellucid therefore validates the `Host` header on every
request ahead of routing, accepting only one well-formed authority that names
`localhost` or a loopback IP literal (on any port: a page cannot set `Host`, and
what gives a rebinding page away is its name), and answering anything else with
`421 Misdirected Request` and a sentence that names `allowed_hosts`.

Behind a reverse proxy (a hub's proxy route) the forwarded `Host` is
the proxy's own, which is byte-for-byte what a rebound page sends, so the proxy
must be declared rather than detected:
`--allowed-host hub.example.org` or `allowed_hosts=["hub.example.org"]`. Entries
are bare host names with no port, scheme or wildcard, and are matched on any
port. See
{doc}`../b_concepts_mental_models/06_privacy_security_and_offline_vs_online`.

If you bind to `0.0.0.0` or otherwise expose the server:
- you are making your dataset accessible to anyone who can reach that host/port,
- the `Host` check is off unless you declare `allowed_hosts` (a non-loopback
  bind is an explicit request for exposure whose names the server cannot know),
- while the viewer channel stays closed to anyone without a viewer's token.

### CORS is not full authentication

CORS helps browsers decide whether JS from one origin can read responses from another.
It is not a firewall and does not stop:
- direct HTTP clients (`curl`),
- same-origin attackers,
- or a user with network access.

### The viewer channel uses exact per-viewer authentication

CORS does not apply to WebSockets, so the channel's upgrade checks the page's
`Origin` itself (the server's own host, a loopback name, or a host in
`allowed_hosts`; `403` otherwise), after the `Host` check. Its first frame must
then name a registered viewer and its exact token, compared in constant time;
an unknown viewer or a wrong token closes the channel with `4401` before
anything passes. Every later frame is checked against its closed record.

### The capability route carries no credentials, because it carries no secret

`GET /_cellucid/protocol` answers anyone who can reach the port, exactly as
`/_cellucid/health` and `/_cellucid/info` do. Its body is the same for every
viewer, every dataset and every request — it is a property of the installed
`cellucid` version, not of your data — so there is nothing in it a token would
be protecting. It is also read-only: no state is created, consumed or
authenticated. The `Host` check and the CORS rules above apply to it like any
other route.

### A session file answers one request, once

A `session_bundle` frame is accepted only on an authenticated channel and only
for a request Python registered (`register_session_bundle_request`) and is
still waiting for. The server streams it to a temporary file, validates the
complete bundle structure, consumes the request exactly once, and only then
delivers it; an invalid bundle is removed and reported as a `command_error`.
A bundle nobody is waiting for is read and dropped.

For a deeper threat-model discussion:
{doc}`17_security_privacy_and_networking`.

---

## Troubleshooting

### Symptom: “I can open `/` but dataset files 404”

- read `file.url` from `/_cellucid/datasets` and request exactly that route
  (see `AnnDataRequestHandler`); any other path under `/_cellucid/anndata/` is a
  `404`.

```bash
curl -s http://127.0.0.1:8765/_cellucid/datasets | python -m json.tool
```

### Symptom: “Hooks don’t fire”

Confirm:
- the viewer's channel is open (`viewer.debug_connection()["channel_connected"]`,
  or the `/_cellucid/ws` connection in the browser's Network panel, filter `WS`),
- Python registered the callback (viewer is still alive).

Start with: {doc}`11_hooks_events_protocol_and_schema` and {doc}`12_debugging_playbook`.
