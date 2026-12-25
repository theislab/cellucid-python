# Decision record: served stores and notebook widgets

This page answers: **"How do Python's and R's viewers serve a dataset to the
web app, why is it built that way, what was measured, and what was tried and
replaced?"** It covers `cellucid serve`, `serve_anndata()`, `show_anndata()`
and `cellucid.Widget` in Python, `cellucid_view()` and `cellucid_serve()` in
R, and the web app's side of both. It records decisions and their evidence.
The walkthroughs live on the pages linked at the end. Update this page in the
same change as the code it describes.

## At a glance

**Audience**
- Developers changing the Python or R served store, the
  gene-major layout, either notebook widget, or the web app's served source.

**Time**
- 15 minutes.

**Prerequisites**
- {doc}`20_read_path_architecture` (how the browser reads any store) and
  {doc}`19_subsampling_specification` (priority order, prefixes).

---

## What it does now

1. **The server computes nothing per request.** It names the dataset, serves
   bytes by `Range`, states the launch defaults in `/_cellucid/datasets`, and
   carries the viewer channel over one WebSocket (`/_cellucid/ws`). The
   browser's own AnnData reader reads the store in place, as it reads a
   linked file (`cellucid/assets/js/data/served-anndata.js`). Routes are the
   same in both languages (`cellucid-python/src/cellucid/anndata_server.py`,
   `cellucid-r/R/viewer-server.R`).
2. **What is served as it is, and what goes through a priority store.**
   - *Python.* A file already in priority order (what `prepare()` writes) is
     served as it is. So are R objects and MatrixMarket folders, which the
     browser reads once from the start. An AnnData or MuData object goes
     through `PriorityStore` (`cellucid-python/src/cellucid/_served_store.py`),
     and so do an AnnData file not in priority order, Loom, 10x Cell Ranger
     and MuData files, and any file holding a codec the browser cannot decode.
     The result is a Zarr v2 store in memory, cells in priority order under
     seed 0, with a gene-major `X`. Every chunk is made when the browser asks
     for it.
   - *R.* An R object (Seurat, SingleCellExperiment, SummarizedExperiment,
     matrices) becomes the same store, held in memory
     (`cellucid-r/R/zarr-store.R`, `.serve_object` in
     `cellucid-r/R/viewer-api.R`). A file or folder given by path is always
     served from disk as it is.
   - *Both.* A folder of files (a MatrixMarket folder; in R also an `outs/` or
     Xenium one) is listed in `/_cellucid/datasets`, each file with its size
     and validator. A folder holding a link to a file outside it is refused
     (`argument-folder-link`): the server answers only for what the folder
     holds.
3. **One gene-major layout pass.** `prepare()`, a backed `prepare()` and the
   Python served store share one layout
   (`cellucid-python/src/cellucid/prepare_data/_gene_major.py`,
   `GeneMajorLayout`). It runs a counting pass in the source's stored order,
   then a placing pass that writes each gene's entries in ascending served
   row with no global sort. R does the same in C
   (`cellucid-r/src/chunks.c`, shared kernels in
   `cellucid-r/src/gene_major.h`). The layout goes into memory-mapped
   scratch files (`cellucid-python/src/cellucid/_scratch.py`; R maps files
   it unlinks at once), so the matrix is never held twice in memory. Each
   file takes its disk space when it is made: see the ledger, "A mapped
   scratch file".
4. **The layout runs in the background, `X` first.** The store, its metadata
   and every other element are ready at once, so the viewer opens and draws
   without waiting. Python runs the layout on the store's worker thread. R
   runs it on native threads, one segment per thread: by cells for a
   genes × cells matrix, by columns of about equal values for a renumbered
   one. Each thread publishes its progress every 256 cells
   (`LAYOUT_STEP`).
5. **A chunk asked for before its matrix is laid out costs only the part not
   laid out yet.** The values already placed are copied. The rest come from
   one scan of the source's stored values in their own order: sequential
   memory, on every core in R (`gene_major_scan`), and in `_scanned` in
   Python. The result has the same bytes the layout will write. R's request
   holds the layout threads while it copies (`cellucid_layout_block`).
   Python's pass is not held, because the GIL interleaves the two anyway.
6. **The ski-rental wait.** A request waits for the layout instead of making
   its chunk when, at the layout's own pace, the seconds left are no more
   than the last request took, or than all requests together took
   (`sooner()` in Python, `layout_sooner` in C). A burst of genes therefore
   costs at most twice what waiting for the layout would.
7. **What takes long is made once, and said meanwhile (Python).** A pass over
   billions of values, or over an array a file stores in chunks, can outlast
   what the browser waits for an answer (a second at the least,
   `MIN_STALL_TIMEOUT_MS`). It would take the request for lost and send it
   again, and each would begin the same pass anew. So each pass runs once, on
   a thread of its own (`_Makings`), and a request is held for it three
   quarters of that time (`HELD_SECONDS`), then answered `503` with `Retry-After: 1` and how
   far it is (`NotReady`); the request sent a second later takes what was
   made. Keys of a file's matrix are answered so at once until its counting
   pass ends: where each gene's values go is known only then. For an object,
   counting runs before the store opens, so a value that cannot be stored is
   refused at once.
8. **A file is decoded in its own order (Python).** The rows of the priority
   order lie all over the file, and a network or spinning disk reads a file
   here and there at a hundredth of its rate. The layout decodes the chunks
   from the first to the last before it places a row, and the prefix counts
   are counted in the stored order too.
9. **An object is served from a snapshot.** In Python, while the worker lays
   out or copies an array of the object, numpy marks that array read-only
   (`_ReadOnly`): an in-place change is refused instead of mixing into what
   is served. In R, copy-on-change gives the same result. A change made
   after viewing does not show; view the object again.
10. **Chunk sizes for loopback.** Served expression entries come in chunks of
   2^18 values (`SERVED_ENTRY_CHUNK_ELEMENTS`, `.chunk_elements_served`) and
   are uncompressed, so a `Range` of a chunk makes only those bytes. Files
   that `prepare()` writes have compressed chunks of 2^16 values
   ({doc}`the measurements <../../python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification>`).
11. **`cache_bytes`.** This is what a served store keeps of what it makes,
    least recently used first out. The default is 1/64 of the memory the
    process may use (physical memory, or a cgroup's limit where it is less)
    (256 MiB on a 16 GB machine): at most the share the web app gives its
    decoded chunks (a 32nd of what its working set leaves of half the
    device). `0` keeps nothing. Both languages use the same default
    and the same check (`default_cache_bytes`, `.default_cache_bytes`).
11. **Dataset identity.** A given `dataset_id`/`dataset_name` wins, then
    `uns['cellucid']` (in R, read only from a Zarr store; R has no HDF5
    reader), then the file's name. The id is the file name without its
    extension, made portable by one shared rule (`_label_id`, `.label_id`).
    When an id is made rather than given, it is printed in one line together
    with how to set it, because community annotations go by it. Objects are named
    after a label: in R the call's expression (`deparse(substitute(data))`),
    in Python `AnnData (<n> cells)`.
12. **The browser keeps nothing of a served store across visits.**
    `servedResource` marks a served file `keptParts: false`, and
    `data/kept/kept-parts.js` refuses loopback and the widget's host
    (`sameMachine`). The server already reads the data from beside it, so a
    copy saves no download, and a store made from an object gets a new tag on
    every run.
13. **Notebook widgets.** The page opens with `?viewer=embedded` inside the
    output. Every request and the viewer channel go through the widget's
    comm (`cellucid/assets/js/data/viewer-embed.js`). URLs use the reserved
    origin `https://host.cellucid.invalid`
    (`cellucid/assets/js/formats/io/host-fetch.js`, `routedFetch`), so
    `Range`, `206` and `Content-Range` behave as they do over HTTP.
    - *Python* (`cellucid-python/src/cellucid/jupyter/_widget.py`,
      `_Answers`): each request is answered on a thread pool, so a slow one
      holds back no other. Answers that are ready together share one message
      of at most 8 MiB, with at least 2 ms between messages
      (`_ANSWER_MESSAGE_INTERVAL`, half of Jupyter Server's limit of 1,000
      messages a second).
    - *R* (`cellucid-r/R/viewer-widget.R`): bodies and binary frames go as
      binary buffers of the Jupyter message, not base64. The page keeps at
      most two fetch messages outstanding (`_fetch_messages` = 2); requests
      asked meanwhile join the next message. The answers' JSON is written in
      one pass.
    - What a hook prints, and how it failed, is shown as lines under the viewer
      in the widget's own output (the kernel's message `printed`:
      `cellucid-python/src/cellucid/jupyter/_printed.py`, `.show_printed()` in
      `cellucid-r/R/viewer-widget.R`).
    - Both packages ship the same front end, byte for byte
      (`cellucid-python/src/cellucid/jupyter/static/widget.js`, its home, and
      `cellucid-r/inst/widget/widget.js`), and each test suite compares its
      file with the other package's ({ref}`shared-files`).

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-10-28 | One gene-major layout for `prepare()`, backed `prepare()` and the served store, in both languages | Same bytes everywhere (3,628 files identical before and after); one place to optimize | A separate writer and server layout; `lexsort` of the whole matrix |
| 2026-10-28 | Layout in a background worker, `X` first; `503` + `Retry-After` only for a file matrix not yet counted | The viewer opens without waiting for a pass over every value | Blocking the first view on the layout |
| 2026-12-22 | A pass a request needs runs once beside the requests, each answered `503` with how far it is after 0.75 s (`_Makings`); a file's chunks are decoded in the file's order before its rows are placed | The first gene of a file of 1.8 billion values (45 GB, on Lustre) came after 7 min, under "a request did not complete": the browser sent the request again and again, 19 passes ran side by side, and the file was read here and there at 10 MB/s where it gives 865. It now comes 33 s after the server starts (the file in the file cache by then) | Holding a request silent until its chunk is made |
| 2026-10-28 | Object arrays read-only while laid out or copied | An in-place change must not mix into what is served | Copying the object before serving it |
| 2026-10-28 | The browser keeps no parts of same-machine or served stores; after a hidden tab released memory, a reopen reads loopback again (measured: 15 requests, 4.2 MB, no network) | A copy duplicates data already on this disk; object stores are new every run | A browser cache of served bytes |
| 2026-10-28 | No per-run secret on served data routes; the docs state that other users on a shared machine can read served data | A secret in a URL leaks into logs and sessions; the limit is stated, not hidden | A token in the data route |
| 2026-10-28 | `show_anndata()` names the dataset and makes its id like R does, and prints the id it made | Sessions are keyed by the id; a made id must be visible | Silent random or fixed ids |
| 2026-10-30 | A chunk asked for during the layout copies what the layout placed and makes only the rest, from one scan in stored order | Cost is the share left, and nothing near the end | A second full pass per chunk |
| 2026-10-30 | Ski-rental wait (last request, or all requests together) | A burst costs at most twice the layout's remaining time | Unbounded repeated passes |
| 2026-10-30 | R lays out on every core, one segment per thread | 10M × 10: 7.56 s on 1 thread, 1.15 s on 8 | A single-threaded layout |
| 2026-10-30 | R widget: binary buffers, at most two fetch messages outstanding, one-pass JSON | IRkernel spends about 1.7 ms of its own on each message; base64 cost 60 MB/s on R's thread | One message per request; base64 bodies |
| 2026-10-30 | Python widget: answers on a thread pool, batched, rate-bounded | One 2.74 s answer blocked the opening's 560 requests; Jupyter drops messages past 1,000 a second | Answering in order on the kernel thread |
| 2026-10-30 | One pass size for every gene-major pass: `PASS_ENTRIES` in `prepare_data/_gene_major.py`, sized so a step's temporaries (about 40 B a value) take a 64th of physical memory (6.7M values on 16 GB), imported by `_served_store.py`; one `usable_memory_bytes()` (`_scratch.py`), and in R one `.usable_memory_bytes()` (`R/native.R`) for the default cache and the backed passes | The served store used 2^23 and the layout 2^22 with no reason; layout time is flat from 2^20 to 2^24 at 3M × 10 (0.66–0.69 s) and the bytes are identical | Two constants for one concept |
| 2026-10-30 | R backed matrices (BPCells, DelayedArray) stay on disk: one counting pass, then placing passes of at most ¼ of physical memory, 64-bit positions | The old path joined every block into one double `dgCMatrix` (12–24 B a value, int32 pointers) | The 2^31 − 1 value cap; a dgCMatrix of the whole matrix |
| 2026-10-30 | Speed and less download outrank memory, as long as memory is counted and bounded | Project decision | Trading speed for memory that is already explained |
| 2026-10-30 | App timings are taken on a real GPU only | SwiftShader holds the main thread on synchronous GL calls | Timing on a software rasterizer |
| by 2026-10-21 | A refused request's declared body is drained, for a bounded time, before its socket closes (`_server_base.py`) | A socket closed with received bytes unread is reset, and the client saw a dropped connection (on Windows, WinError 10053) instead of the status it was sent | Closing a refused request's socket at once |
| by 2026-10-26 | Stopping a server shuts down every connection still open, not only the listening socket (`server_close`) | Each kept-alive connection stayed answered by its handler thread: a server started next on the same port had the page read the stopped server's dataset documents over the kept connections, and each idle thread lived until its timeout | Closing the listening socket alone |
| by 2026-10-26 | A failing notebook hook never costs the notebook the event: the event is recorded first, every hook runs, and the failure is raised afterwards for the channel to log | One failing hook dropped the event from `viewer.state` and `wait_for_event`, so a session request timed out behind it | Stopping at the first hook that fails |
| by 2026-11-01 | A notebook cell run again stops the viewer its earlier run showed, when no other cell shows it, and releases its object's matrices and chunk cache; where no cell id is known (a terminal, a console, a front end that sends none), the earlier viewer of the same dataset id is stopped and a line says so. One rule for every viewer shown, in both packages: Python's widget and its browser-tab viewer (`AnnDataViewer`), R's `cellucid_view()`; one never shown (`auto_open=False`, `cellucid_serve()`) stays | Each re-run kept one more viewer and its object alive, and an earlier tab went on showing the data of an earlier run, which a later pull could read | A viewer kept for every run of a cell |
| by 2026-11-01 | A session answer that has not arrived says the viewer has not sent it yet | A tutorial run top to bottom, which had asked in one cell and collected in the next, was told to "ask in one cell and collect it in the next" | Advice the person has already followed |
| 2026-11-07 | A served file is held open only while its body is sent; an answer without a body (`HEAD`, 304, 416, an empty file) is sent after the file is closed (`anndata_server.py`, `_send_file`) | On Windows a file held open cannot have another moved over it: a handle still held after the answer failed a person's `write_h5ad` (a temporary name, then a rename) with "Access is denied" on the package's Windows CI | Holding the file for the length of the request |
| by 2026-11-12 | A file replaced or rewritten while it is served is refused with 409 and the reason, for every key of the store made of the old version, over HTTP and through the widget | A file written again from a notebook beside `cellucid serve` had every chunk answered 500 with an HDF5 error ("wrong B-tree signature"), which the viewer reported as the server failing ("try again later"); the server now answers 409 with what to do, and the store says so as it is and reads nothing more of either version | Serving a store made of a file that is no longer there |
| 2026-12-22 | A served Zarr folder answers 404 only for a key of a folder that is there: any key of a folder that was moved or removed is refused with 409 and the reason, and a file that is there but cannot be read with 500 (both packages) | A Zarr reader takes a 404 as a chunk never written, its fill value: a chunk the system would not open (no permission, too many open files, a network drive's fault), or a folder moved while its metadata was served from memory, read as empty values with no error | A 404 for every file that does not open |
| 2026-12-23 | What a server of the packages refuses reaches the page in the server's own words, with the code of the rule in the header `Cellucid-Refusal` ({ref}`server-refusals`), over HTTP and through the widget, in both packages. The words of an error nobody foresaw stay in the log | With the temporary folder full, the server knew the cause and the remedy (free some space, or set `TMPDIR`) and logged them, while the page, a notebook and an agent read "is not answering (HTTP 500) … It usually passes; try again later" | Knowing a Cellucid server by its address: a proxy in front of it answers there too, and its errors are not Cellucid's. A body in JSON: one more form to read, for the same two values |
| by 2026-11-12 | A binary frame of the viewer channel allocates only what arrives, and a binary first frame is refused from its header; cells and bodies past the dataset the viewer shows are refused before they are read | The buffer was allocated and zeroed at the length a frame named (four bytes can name a 4 GiB header; a frame header a 256 MiB body) before a byte of it came, and a first frame was read to its end before the socket had said who it was | Allocating at a length the other side states |
| by 2026-11-12 | A hook is registered only for an event of the shared protocol, its name matched exactly (Python's `register_hook`, R's `cellucid_on()`); a misspelt one is refused by name | Python took a misspelt event, which then never fired; R's `match.arg()` matched a prefix (`"sel"`) or refused in R's generic words | Prefix matching; an event name nothing sends |
| by 2026-11-12 | What opened a viewer names itself to the page (`runtime` of `_cellucid/info`): `jupyter`, `python`, `cellucid-serve` and `cellucid-mcp` from Python, `r` (`cellucid_view()`, `cellucid_serve()`) and `r-mcp` (`cellucid_mcp(open = )`) from R; an agent's record carries the same | The viewer says its host's name in every sentence: when `cellucid mcp --open` or an agent app's R MCP server ended, the page froze with "The notebook or R session that opened this viewer stopped" | One runtime name for everything a package starts. A host's own stop (a freeze, then a normal close) froze the page in silence and is now said as a stop; a reason that ends its own sentence is not ended twice (a field refusal read "... \"sample\".. The viewer is unchanged") |
| by 2026-11-12 | `cellucid_serve()` of a file states `knn_key` and `expression_source` to the viewer, in the viewer's spelling, as `serve_anndata()` does | R refused both, so a file served from R could not name the neighbor graph or the matrix the viewer should read | A refusal of what a served file may state in R only |
| by 2026-11-12 | `cellucid serve` flushes every line it prints (`console_print`) | With standard output not a terminal (a file, `nohup`, an IDE's run panel) Python block-buffers: the Viewer URL stayed in the buffer while the server ran, and the person could not open the viewer | Printing through a buffered stream |
| 2026-11-15 | Both servers send the cross-origin isolation headers on every answer to a path of the web app they serve (none on the pages the build's inventory lists), and none on `/_cellucid/…` | A server of the app is the app's host: its tab, its workers' scripts and the `HEAD` the page reads its policy from need all three. The dataset's routes are read with `fetch` and a WebSocket, which no embedder policy checks, and the resource policy `cross-origin` would declare private bytes loadable into any isolated page's process ({doc}`39_decisions_cross_origin_isolation`) | The headers on every answer; a list of pages in each package |
| 2026-11-15 | The R server answers a `HEAD` with its `GET`'s headers, the length that `GET` would send, and no body (`.headers_alone()`), and makes nothing for it | httpuv writes whatever body an answer holds, for a `HEAD` too (measured, below): a client that keeps its connection reads those bytes as its next answer | Leaving the body to httpuv |
| 2026-12-19 | Every size taken from the machine starts from what the process may use: memory from the smaller of physical memory and the cgroup limits on the process and its ancestors (`usable_memory_bytes()`, R's `.usable_memory_bytes()`), threads from the affinity mask and any cgroup CPU quota (`usable_cpu_count()`, R's `.usable_cores()`) | A Slurm job held to 100 GiB and 8 cores on a node of 754 GiB and 96 cores sized its passes and cache from 754 GiB and ran 96 threads; the kernel kills a job past its memory limit | Physical memory and every core alone |
| 2026-12-20 | Every viewer the packages open runs the app's page bundle, as a deployed site does. A page runs its source modules only where a server of the web app's working tree marked it with the origin it serves it at (`<meta name="cellucid-sources" content="<origin>">`, `scripts/lib/working-tree-page.mjs`), and the boot and `assets/js/workers/worker-script.js` compare that origin with the page's own. The packages serve the published build as it is and need no rule of their own ({doc}`03_build_run_and_deployment`) | The sources are about 1,900 requests at each opening, the bundle about 150 (measured, below). A package's copy of a working tree's page names that server's origin, so it runs the bundle too. Every viewer keeps its address: the servers' `Host` checks, the addresses registered with Google for Drive, and the storage the browser keeps by origin stay as they were | Choosing by host name (`localhost`, `127.0.0.1` and `[::1]` ran the sources), which gave every package viewer the sources; an address of the packages' own (`cellucid.localhost`), as able in all three engines (secure, isolated, service worker, storage) but refused by both servers (`421`) and not registered with Google |
| 2026-12-20 | R's viewer server sends every answer at once (`TCP_NODELAY` on its listening socket, `src/listener.c`) and compresses nothing, as Python's does (`.finish_answer()`, `Content-Encoding: identity`) | httpuv writes an answer's headers and body separately and has no setting for the option, so each answer's end waited about 40 ms for the browser's acknowledgement; and it compressed every file on the one thread that serves all connections. A small dataset's first visit in Chromium went from 2.5 to 1.0 s, Python's time. On Windows, where a process cannot list its sockets, the wait stays. The listening socket is told from the connections it accepted by having no peer: macOS answers no query of `SO_ACCEPTCONN`, so asking it left the option unset there (2026-12-21, seen first on CI's macOS runner) | httpuv's static paths, which cannot refuse a foreign `Host` (421), answer by origin, or refuse a file that changed |
| 2026-12-20 | An object shown from memory leaves out what no store holds (a date column, a timestamp or a set in `uns`, a layer holding an infinity beside the matrix opened) with a note, by the rule and in the words of `prepare()` (`held_frame()`, `prepare_data/_data.py`); a note names only the `obs_keys` asked for | The server had a list of its own, so an object `prepare()` wrote could not be shown: the person read anndata's "No method registered for writing DatetimeArray", and naming other columns did not help | A second list in the server; leaving out in silence |
| 2026-12-22 | NaN in an expression matrix is a missing value: both writers, the served layout and the web app keep it, and refuse only an infinity or a number past float32 (`require_expression_values()`, R's `.finite_or_missing()`) | The web app always drew it as "no value here" and read it in a file another tool wrote, while `prepare()` and an object shown from memory refused it, so the outer join of two datasets opened by its path and not from the notebook that made it. A color scale has no position for an infinity | Refusing it everywhere; writing it as 0, which is a measurement |
| 2026-12-22 | A mapped scratch file takes its blocks when it is made (`posix_fallocate`; where the file system cannot, the free space is asked), in both packages (`_scratch.py`, `src/chunks.c` `take_space()`) | A sparse file takes a block at the first write of each page, through the mapping: on a full disk that write is no error a program can catch but a bus error, which ended the notebook's kernel or the R session with everything in it | Writing zeros through the file first, which costs a second pass over it; catching the signal |
| 2026-12-23 | A file's matrix that is laid out by gene says what its first stored values are, in an attribute (`cellucid_first_values`: whether all are whole, the smallest, the largest, of whole ones how far they reach past 1 added up, and, of values neither whole nor negative, a few cells' distinct ones: 16 cells, or more where they hold fewer than 1,024 values together, the 16 smallest of each and 48 spread over its larger ones), taken from the file's first chunk when the store is made. The browser's rule (`storedValueFacts`, `expressionRuleInputs`) takes it in place of reading; what a few cells' values show of a log1p is judged there too, the server only says them. No file holds it, and a copy saved from the viewer leaves it out | The browser asks every matrix, as it opens, whether it holds counts, and reads its first values for that. On this store that read lays the matrix out: every layer of a file, looked at or not, and the answer for `X` waited until `X` was counted | Answering the first range without laying out, which takes a pass over the whole matrix; the rule itself in Python, a second one to keep the same. An object of Python's is laid out from the start, every matrix, and says nothing |
| 2026-12-23 | R's viewer is given one matrix without being asked: the `counts` an object keeps beside `data` or `logcounts`, as `layers/counts`, for each assay that has both. It is read from the object's own matrix, laid out when a chunk of it is first asked for (a queue of its own, `expression-input.R` `.laid_out_arrays()`), and says its first values, how far whole ones reach past 1 and a few cells' among them where they are neither whole nor negative. No total is summed for a viewer's cells unless a column is named | Python shows every layer of an AnnData, so Scrublet, the QC metrics, a normalization and `seurat_v3` ran on the counts from Python and on log values, or not at all, from R. The page sums the counts itself, once, when a normalization asks; a `total_counts` the person never made stood among their fields | Every layer of the object: `scale.data` is dense, and an assay's other layers are named in `layers =`; laying the counts out from the start, a pass and their size on the disk for a matrix few sessions read; writing them in a file too, which doubles it |
| 2026-12-23 | Every float matrix written or served by gene says what its first 32 cells add up to, read as they stand and as the `log1p` in e, 2 and 10 (`cellucid_cell_totals`, an attribute of the matrix; {ref}`the specification <cell-totals-spec>`), of the cells in the order the source holds them. `prepare()`, `cellucid_prepare()`, both servers and the browser's copy and transcoders write it, from cells they read anyway or from the first 32 rows; the page alone judges | Logged TPM was read as `log1p` when picked, stored by cell, and as it stands when the same file was served, copied or prepared: its fold changes differed by the way it was opened. By gene the question takes a pass over the matrix, or the writer's word | Recording the answer (`log1p`, base e) in place of the numbers: the rule would be kept in three languages, and a file would keep the answer of an older one. `uns['log1p']` written by the packages: it speaks for every matrix of the file, and is the person's own record. The file's own first cells, in priority order: a file and its copy would total different cells |
| 2026-12-23 | The decoded copy of a source array is removed when the matrix made from it is laid out or has failed, by the last request still reading it (`_DecodedCopies`, `Rows.drop_copy`), once nothing maps it: Windows removes no mapped file | It is as large as the layout, and nothing reads it again: a file held twice on the disk until the viewer stopped | Decoding again for each pass, without a copy: the placing pass takes rows from all over the file |
| 2026-12-23 | A served store nobody closed is closed by a thread of its own, unless the main thread drops it (`PriorityStore._dropped`); `close()` closes in its caller's thread, and either waits for every thread the store started, one whose result was taken too (`_Makings.close`) | Such a thread maps the folder's files until it ends, and Python frees a store in a reference cycle in whichever thread it collects in. In the layout's own, the folder was removed while the pass still mapped its files, which Windows refuses; in Zarr's, which every read of a Zarr file goes through, that thread and the layout waited for each other, and every later Zarr read with them | Skipping the wait for the thread it runs in, which leaves the files mapped; a thread for every drop, which returns before the folder is gone |
| 2026-12-23 | What a notebook viewer's hooks print is drawn by the widget itself, under the viewer; only the thread that runs the hook is heard | A hook runs between cells, where a notebook shows nobody what is printed: JupyterLab lists it in its log console, at a level that is off, so a tutorial's "confirm Python prints" showed nothing. The widget's own text shows wherever the viewer does, in both languages | An ipywidgets `Output` or a `display_id` for the text, which each front end carries out in its own way and IRkernel has not; redirecting the kernel's streams for every thread, which takes a running cell's prints too |
| 2026-12-20 | What a killed process left (a scratch folder, the staging of a write) names its computer, its process-id namespace (Linux; empty elsewhere) and its process, and only a process of that computer and namespace removes it (`_owners.py`; R's `.staging_prefix()`) | A process id means nothing on another node, nor in another container of one host: two nodes sharing a `TMPDIR` or an output folder removed each other's live files, and containers sharing the host's name (`--network host`) could too | Judging by the process id alone; by the folder's age, which says nothing of a long write |
| 2026-12-23 | A start fetches of the web app what the app itself says it needs with no network (`assets/offline-files.json`, the service worker's list), compressed; the rest when a page asks. The folder names a file by the digest of its content and its record is written last; a server holds the needed files in memory; both packages keep one folder ({ref}`server-web-app`) | A person waited for 73 MB of which a page reads a tenth, most of it source maps. A name that says the content needs no staging, no lock and no second copy, and lets two starts, two builds and two packages share it | The whole build at the first start; a staged copy swapped in; a list of the needed files kept in the packages; Brotli (neither Python nor R unpacks it for a client that does not take it) |
| 2026-12-25 | Python's server takes its address without asking for the name of it (`CellucidHTTPServer.server_bind`) | The standard library's `HTTPServer` asks (`socket.getfqdn`). On GitHub's Macs nobody answers, and the first server of each process waited 35 s, of every `cellucid serve` and `cellucid mcp` too; one that listens on every address waited twice. R's server never asked | Asking in a thread beside the start, or for a limited time: nothing here reads the name |

## Measurements that justify it

All on an Apple M1 Pro (16 GB), synthetic 10M cells × 2,000 genes, 10 values
per cell, 2026-10-30, unless stated. R timings taken with
`pkgload::load_all()` run C compiled at `-O0`. An installed package is
`-O2`; one chunk from a parked 4M × 10 layout took 33–38 ms at `-O0` and
9 ms at `-O2`.

**A gene asked during the layout, measured in process (no browser):**

| | Before | After |
|---|---|---|
| R layout alone | 6.8 s (one thread) | 7.56 s (1 thread) → 1.15 s (8) / 1.19 s (10) |
| R first gene during layout | 2.66–2.98 s | 0.64 s (layout at 0%); same chunk next 0 ms; others 0.22–0.30 s |
| R 100 genes during layout | 4.9 s | 1.91 s (to the layout's end, 3.10 s) |
| R written block (`cellucid_prepare()`) | 4.73 s (1 thread) | 1.05 s (10 threads), same bytes |
| Python first gene during layout | 2.02–2.20 s | 0.13 s; later ones 0.13–0.26 s |
| Python 100 genes during layout | (layout already over) | 2.06 s (to the layout's end, 2.59 s) |

At 2M × 10 (light load), the R widget through a real IRkernel took 450 small
requests from 1.12 s (round-trip median 629 ms) to 0.26 s (262 ms). Moving
1M cells' embedding and obs (18.9 MB) went from 0.41 to 0.17 s.

**In Chromium on Metal, gene 1 asked right after the first picture (one run
each):**

| Path | First picture | Gene 1 / next | 100 genes |
|---|---|---|---|
| Python `serve_anndata`, earlier run | 2.58 s | 120 / 96–131 ms | 0.38 s |
| Python `serve_anndata`, this design | 2.60 s | 0.87 s (during layout) / 67–69 ms | 0.22 s |
| R `cellucid_serve`, earlier run | 2.30 s | 1.49 s / 78–101 ms | 1.46 s |
| R `cellucid_serve`, this design | 1.84 s (983,040 cells) | 1.03 s / 113–483 ms | 0.48 s |
| Python widget, earlier run | 6.09 s (3.18M) | 80 / 53 ms | 0.65 s |
| Python widget, this design | 4.91 s (2.29M); every cell 8.81 s | 97 / 72 ms | 1.90 s |
| R widget, earlier run | 11.96 s (2.46M); every cell 26.2 s | 72 / 46 ms | 0.59 s |
| R widget, this design | 12.87 s (1.64M); every cell 21.45 s | 79 / 92 ms | 0.53 s |

The R widget's opening round-trip median went from 974 to 708 ms (Python:
176 ms). Earlier widget figures (100 genes 5.8 s in Python and 7.7 s in R,
22.5 s and 42 s to every cell, a 30× gap to HTTP) were measured on
SwiftShader and do not describe the app. On Metal, before the widget fixes,
100 genes took 0.62 s in the Python widget and 2.13 s in the R widget.

**R backed matrices:**

| Case | Result |
|---|---|
| 1M cells × 2.2·10⁹ values (BPCells, 1.59 GB), `cellucid_prepare()` | 413 s, peak RSS 7.26 GB, 1.22 GB written, verified gene by gene |
| 1M × 4·10⁸ object, served | laid out in 17.8 s, peak 5.4 GB (3.2 GB of it mapped scratch) |
| 100k × 2.2·10⁸, prepared | 64 s / 3.8 GB (through a dgCMatrix: 67 s / 6.1 GB) |
| Real 10x 1.3M neurons, BPCells from its `.h5`, 345 genes (4·10⁸ values), prepared | 324 s, peak 6.9 GB, 423 MB written |
| The same file, served | started in 0.13 s, first keys and a range in 0.36 s |
| The same object, 93 genes (1.2·10⁸ values), served | store ready after 250 s (laid out on R's thread), peak 3.7 GB |
| Parallel deflate, 200k × 200 prepare | 24.2 → 7.7 s; deflate 39 → 295 MB/s on 1 → 10 threads |

**Loopback request cost**, which sets the 2^18-value chunk (Apple M1 Pro,
six connections, by 2026-11-01): Python's `http.server` answers at most about
4,700 requests a second (0.21 ms of the interpreter a request), and R's
handlers, on R's one thread, about 1,600 (0.6 ms each). A browser's `fetch`
from a worker moves 46–79 MB/s in 64 KiB requests and 300–510 MB/s in 1 MiB
requests (Chromium, Firefox, WebKit), and no more in 4 MiB requests
(169–590 MB/s). So in chunks of 2^14 values a pass over a matrix (an
analysis, many genes) was bound by its requests, and 2^18 values (1 MiB of
float32) is the least at which every engine's loopback rate has reached its
plateau.

**A package's viewer, from the app's sources and from its page bundle**
(2026-12-20, AMD EPYC 9745, software GL, Playwright 1.65.0's engines; the
browser tests' `current-ui.h5ad`; from the navigation to the dataset shown,
in a new browser context each time, median of 6):

| Engine | Python, sources → bundle | R, sources → bundle |
|---|---|---|
| Chromium | 2.61 → 1.04 s | 14.45 → 2.58 s |
| Firefox | 3.90 → 1.78 s | 14.52 → 2.44 s |
| WebKit | 3.31 → 2.19 s | 15.41 → 3.63 s |
| Requests of the page | about 1,930 → 170 | about 1,900 → 150 |

A second visit under the code cache (median of 3) took 0.90 s (Python) and
0.88 s (R) in Chromium, 1.57 and 2.18 s in WebKit, the page still cross-origin
isolated. Playwright's Firefox never starts a page under the code cache
({doc}`03_build_run_and_deployment`).

**Other costs that set a constant or a path:**

| What | When | Measured |
|---|---|---|
| Deflate on R's one main thread, the thread that answers every request | by 2026-10-26 | About 20 MB/s, while a browser reads loopback at hundreds of MB/s (above). A served store therefore declares no compressor, and no shuffle filter: the shuffle only helps the compressor and would cost a permutation of every chunk on that thread |
| An action whose parameters hold arrays, sent as one binary frame (`jupyter/_wire.py`) | by 2026-10-26 | Two million cells are 8 MB written in one pass; the same cells as JSON text were 14 MB to build and parse |
| The R widget's fetch messages (`.widget_fetch_messages`) | 2026-10-30 | 450 requests of the page: 1.28 s when each came in its own Jupyter message (450 messages), 0.27 s in 15 messages |
| A matrix probe on the opening's path (`tests/first-view-reads-no-matrix.test.mjs` holds that the first view reads no matrix value) | date not kept | It made the first picture wait for a whole layout: `cellucid serve` of a 1M-cell CSR `.h5ad` took 4.4 s to the first picture against 1.5 s without it |
| A dense matrix stored in chunks of whole rows, read through its rows (`_served_store.py`, `_DenseGeneMajor`) | by 2026-11-01 | 300,000 × 200 in gzip chunks of 1,000 × 200: 1.2 s a gene, each time, every served strip decoding every chunk. Laid out once, a strip is one slice |
| `obs` of an object, cut to the served chunks | by 2026-11-01 | Re-cutting what anndata had chunked cost seconds before the server's first answer on a 10M-cell `obs`; it is cut straight from its columns in served order |
| The priority order of the ranks (`subsample.py`, `_rank_argsort`) | by 2026-11-01 | 10M cells: 0.4 s by two stable counting passes over the 16-bit halves of the ranks, against 6 s for numpy's stable sort of the 32-bit keys |
| The web app a server serves, a first start (`web_cache.py`, `R/web-cache.R`) | 2026-12-23 | The whole build as it is stored was 2,163 files and 73 MB, each over a connection of its own: 40 s at 50 Mbit/s with 30 ms of delay. What the app needs with no network, compressed, over kept connections, is 239 files and 6.9 MB: 1.7 s there, 6.1 s at 10 Mbit/s with 60 ms, 19 s at 3 Mbit/s. Six files at once took 2.5 s where twelve take 1.7 |
| The same, on a line that sends nothing for a while | 2026-12-23 | At 3 Mbit/s and 60 ms, still for 20 s in the middle: one file given up ended the start in Python 4 times of 4 and in R 7 of 9 (curl's low speed rule gives up a transfer that had bytes 21 s after the last of them, and one that had none after 15). Asked for again in rounds, 12 starts of 12 serve, at 12, 20 and 25 s. On a line that never comes back, a start ends some 30 s after the last byte with what it has, and the next one fetches the rest |
| The same, a later start | 2026-12-23 | 1.4 s before (the list fetched whole and 2,163 files hashed), 0.19 s now (one answer that nothing changed, 239 files hashed); with no network 0.52 s and 0.09 s |
| The needed files held in memory (7 MB) for as long as a server runs | 2026-12-23 | A server that read its folder at each request answered with another build after a later start, and with nothing after `clear_web_cache()` |
| Serving a 562k-cell × 8,192-gene `.h5ad` (CSR, gzip) from `cellucid serve` | on one Mac over localhost, no date kept | Startup 0.16 s, obs fields about 90 ms, 2D/3D UMAP about 40 ms each, the gene index about 2 s in the background from the moment the dataset opens (the browser measures a localhost link as fast as a disk), then a gene in a few ms and 100 genes in about 20 ms (1.3 s for a gene asked before the index is built), 1,000 cell rows 0.55 s, neighbor graph 0.65 s when drawn. The same object in memory, when it was still served as a temporary CSC `.h5ad`: 0.8 s to write it (925 MB), then first gene 8 ms and 100 genes 68 ms |
| A `HEAD` answered by httpuv with a body in the answer (`R/viewer-server.R`) | httpuv 1.6.17, 2026-11-15 | The body was written after the headers (a page of the app, a document, a key of the store: 313, 91 and 5,452 bytes after their `HEAD`s on one connection). Browsers took it; a client that reuses its connection (Node's, through Playwright) failed its next request with "Parse Error: Expected HTTP/". With the length stated and no body in the answer, httpuv keeps the stated `Content-Length`, writes nothing after the headers, and seven requests in turn on one connection were each answered from their first byte |

## Tried and reverted

- **A second pass per chunk during the layout (R, before 2026-10-30).**
  Each asked chunk was made by a single-threaded pass over every cell beside
  the layout, 1.3–2.98 s per gene. It was replaced by progress sharing.
- **Waiting by one comparison (R, 2026-10-30).** An interim rule compared
  one pass with the layout's rest, so a burst paid one pass per gene
  (100 genes 4.9 s). It was replaced by the two-condition rule.
- **Making the rest in output order (R, an early form of the shared layout).** A
  pass over each segment's rest in output order touched random columns, with
  two cache misses per cell: 0.2–0.3 s per chunk at 10M on ten threads. The
  scan in stored order is about 10× cheaper and replaced it.
- **Python `entries_now` ignoring progress.** It laid the chunk's genes out
  over every row block, so a request took as long as the layout itself
  (0.42 s per gene at 2M; 2.0–2.2 s at 10M). It was replaced by copying what
  was placed plus `_scanned`.
- **Base64 bodies in the R widget.** These took 17.6 ms per MiB on R's
  thread; binary buffers take 0.3 ms. One message per request was replaced
  by the two-message window. Earlier versions of both widgets also put a
  two-batch gate in the front end, which was removed.
- **jsonlite's writer for the R widget's answers.** It walked each
  answer's list; one pass in `.widget_answers_json()` replaced it.
- **A block of genes per gene read (R, until 2026-11-01).** A served store
  made, for each gene read, a block of the genes around it and kept the
  blocks within `cache_bytes`. Genes read across a matrix larger than the
  cache made a block again for nearly every gene: at 1M cells × 100 values a
  cell, 80 ms a gene, against 1 ms once the matrix is laid out. It was
  replaced by laying the matrix out once, in the background
  (`.laid_out_arrays()`), as Python's served store does.
- **Joining backed blocks into a dgCMatrix (R).** `.in_memory_matrix()` was
  replaced by `.readable_matrix` and `cellucid-r/R/backed-matrix.R`.
  Python's dask sparse `X` is now decoded by row blocks into scratch instead
  of `.compute()`d whole.
- **To try progress sharing differently:** byte identity must hold. The
  randomized stress test (262 blocks at random moments, 6 thread counts,
  both kinds) compares each block with the transpose.

## Known limits and open items

- **A notebook widget, and a viewer in a notebook's frame, is not
  cross-origin isolated**, whatever its server sends: a frame is isolated
  only when the page around it is, and a notebook page is not (the RStudio
  and Positron viewer panes were not measured). It is bound by the embedder
  policy its server sends all the same
  ({doc}`39_decisions_cross_origin_isolation`). A viewer opened in a browser
  tab at a loopback address is isolated: the Python and R servers send the
  isolation headers with the app's own files, and none with the dataset's
  routes ({ref}`server-isolation-headers`).
- **A served R backed matrix is laid out on R's thread before the viewer
  opens.** Only R's thread may read BPCells or DelayedArray. For the real
  1.3M-neuron object above, that took 250 s. A served object above 2^31
  values has not been run (it needs about 17.6 GB of scratch).
- **R serves files as they are.** A file not in priority order is not
  re-laid out by R the way Python's `PriorityStore` does it, and R cannot
  read an `.h5ad`'s `uns['cellucid']` identity.
- **Object labels differ:** R uses the call's expression, Python
  `AnnData (<n> cells)`. Both print the id they made.
- **Dense dask arrays** are still computed whole in Python.
- **Notebook kernels run comms between cells.** While a cell runs, the
  viewer waits; a call that would wait on the viewer says so at once.
  Jupyter Server drops kernel messages beyond 1,000 a second over 3 s (comm
  messages count): a real platform limit, which is why answers are batched.
- **The R widget's opening is slower than Python's** (first picture 12.9
  against 4.9 s at 10M; round-trip median 708 against 176 ms). The Python
  widget's 100 genes are bound by the notebook page's relay (0.62–0.67 s
  against 0.18 s over HTTP). In the latest single run the Python widget's
  100 genes and DE read (1.90 s, 0.86 s) were slower than in the earlier run
  (0.65 s, 0.33 s). This is not yet explained and needs repeated runs.
- The 10M browser rows are single runs, and the 10M rows were taken before
  the request's scan in stored order replaced the pass in priority order
  (that change measured only at 2M and 4M: one chunk from a parked 4M × 10
  layout 0.20–0.30 s before, 33–38 ms at `-O0`, 9 ms at `-O2`). The 10M run
  of the final design (R direct, served and widget at `-O0` and `-O2`;
  Python direct and served) has not been taken yet: re-measure before citing
  the 10M rows as the final design's.
- The thread start and join code in `cellucid-r/src/chunks.c` (`run_tasks`)
  is a fourth copy beside two in `src/backed.c` and one in `src/deflate.c`;
  one helper in `src/gene_major.h` for all of them is open work.

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| Python server routes, identity, `cache_bytes` | `cellucid-python/src/cellucid/anndata_server.py` | `cellucid-python/tests/test_anndata_server_store_contract.py`, `cellucid-python/tests/test_serve_defaults_and_reporting_contract.py` |
| Python priority store, worker, `_Makings`, `NotReady` | `cellucid-python/src/cellucid/_served_store.py`, `cellucid-python/src/cellucid/_served_formats.py`, `cellucid-python/src/cellucid/_space_ranger.py`, `cellucid-python/src/cellucid/_png.py` | `cellucid-python/tests/test_served_priority_store.py`, `cellucid-python/tests/test_served_foreign_formats.py`, `cellucid-python/tests/test_png.py` |
| Gene-major layout, progress sharing, `sooner()` | `cellucid-python/src/cellucid/prepare_data/_gene_major.py` | `cellucid-python/tests/test_served_layout_progress.py`, `cellucid-python/tests/test_prepare_anndata_contract.py` |
| Source arrays, scratch, file versions | `cellucid-python/src/cellucid/_source_arrays.py`, `cellucid-python/src/cellucid/_scratch.py`, `cellucid-python/src/cellucid/_file_versions.py` | `cellucid-python/tests/test_served_priority_store.py` |
| The isolation headers of the app's own files, both servers | `cellucid-python/src/cellucid/_server_base.py` (`CORSMixin.isolation_headers`), `cellucid-r/R/viewer-server.R` (`.isolation_headers`) | `cellucid-python/tests/test_web_asset_delivery_contract.py`, `cellucid-r/tests/testthat/test-viewer-server.R` (the shared `isolation_headers_conformance.json`) |
| The web app a server serves, its folder | `cellucid-python/src/cellucid/web_cache.py`, `cellucid-r/R/web-cache.R` | `cellucid-python/tests/test_web_asset_delivery_contract.py`, `cellucid-r/tests/testthat/test-web-cache.R` (one address, `_web_site.py`, and one folder, `web_app_kept.json`, for both) |
| Python widget | `cellucid-python/src/cellucid/jupyter/_widget.py`, `cellucid-python/src/cellucid/jupyter/static/widget.js` | `cellucid-python/tests/test_notebook_widget_contract.py`, `cellucid-python/tests/test_round_trip_widget_contract.py` |
| R viewer, server, identity | `cellucid-r/R/viewer-api.R`, `cellucid-r/R/viewer-server.R` | `cellucid-r/tests/testthat/test-viewer-server.R`, `cellucid-r/tests/testthat/test-served-priority.R` |
| R served store, layout jobs | `cellucid-r/R/zarr-store.R`, `cellucid-r/R/expression-input.R`, `cellucid-r/R/native.R` | `cellucid-r/tests/testthat/test-served-store.R`, `cellucid-r/tests/testthat/test-served-layout-progress.R` |
| R layout threads, scan, wait rule | `cellucid-r/src/chunks.c`, `cellucid-r/src/gene_major.h`, `cellucid-r/src/init.c` | `cellucid-r/tests/testthat/test-served-layout-progress.R` |
| R backed matrices | `cellucid-r/R/backed-matrix.R`, `cellucid-r/src/backed.c` | `cellucid-r/tests/testthat/test-backed-matrix.R` |
| R widget | `cellucid-r/R/viewer-widget.R`, `cellucid-r/inst/widget/widget.js` | `cellucid-r/tests/testthat/test-viewer-widget.R`, `cellucid-r/tests/testthat/test-round-trip-widget.R` |
| Web served source, viewer host, channel | `cellucid/assets/js/data/served-anndata.js`, `cellucid/assets/js/data/viewer-host-source.js`, `cellucid/assets/js/data/viewer-channel.js` | `cellucid/tests/served-anndata-contract.test.mjs`, `cellucid/tests/viewer-host-source-contract.test.mjs` |
| Widget transport (web) | `cellucid/assets/js/formats/io/host-fetch.js`, `cellucid/assets/js/data/viewer-embed.js` | `cellucid/tests/notebook-widget-requests-contract.test.mjs`, `cellucid/tests/viewer-embed-contract.test.mjs`, `cellucid/tests/browser/notebook-widget-jupyterlab.spec.mjs` |
| No kept parts for served stores | `cellucid/assets/js/data/kept/kept-parts.js` (`sameMachine`, `keptPartsOf`) | `cellucid/tests/kept-parts-contract.test.mjs` |
| Real-GPU launch for timings | `cellucid/scripts/lib/browser-launch.mjs` | `cellucid/tests/browser-launch-contract.test.mjs` |

## Related pages

- {doc}`20_read_path_architecture` and {doc}`09_data_loading_pipeline_and_caching`
  (the `remote` and `jupyter` sources, caching layers)
- {doc}`19_subsampling_specification` (priority order, seed 0, prefixes)
- {doc}`23_decisions_partial_reading` (share costs, kept data and revisits)
- {doc}`27_decisions_memory_model` (how the page counts what it holds)
- {doc}`21_decisions_decoders_and_codecs` (what the browser decodes, and why
  a file with an undecodable codec goes through the priority store)
- {doc}`01_codebase_map_and_entry_points`
- {doc}`../../python_package/h_developer_docs/10_jupyter_embedding_architecture`,
  {doc}`../../python_package/h_developer_docs/16_performance_profiling_and_scaling`,
  {doc}`../../python_package/e_jupyter_hooks/05_architecture_viewer_channel`,
  {doc}`../../python_package/d_viewing_apis/14_performance_scaling_and_lazy_loading`
- {doc}`../../r_package/h_developer_docs/01_codebase_architecture`
