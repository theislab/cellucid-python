# Performance profiling and scaling

This page explains where Cellucid Python performance bottlenecks typically come from and how to profile them.

It covers:
- preparation-time performance (`prepare`)
- server performance
- notebook performance (embedding + hooks)

---

## Performance “north star”: what users experience

Users mostly care about:

- time to first view (TTFV): “how long until I can rotate and color-by?”
- interaction latency: “does selecting/filtering feel instant?”
- memory footprint: “does this crash my laptop/server?”

Developer work should aim to improve one without catastrophically harming the others.

---

## Preparation-time performance (`prepare`)

### Main cost drivers

1) **Converting the expression matrix** to CSC float32 (a full copy of its
   stored values).
2) **Compressing chunks**: both containers compress chunks on several cores.
   An `.h5ad`'s numeric chunks are deflated by a pool of a thread for each CPU
   the process may use (`usable_cpu_count` in `_scratch.py`: a Slurm job's or
   a container's cores, never the whole machine's) and stored with
   HDF5's direct chunk write (`_write_chunks_in_parallel` in `_store.py`),
   because HDF5's own filters compress one chunk after the other on the
   calling thread.
3) **Symmetry check of a large graph** (`connectivities` against its transpose).

### Practical tuning knobs

- `gene_identifiers=[...]` reduces size and time if you only need a gene panel.
- Subset cells before the call.
- There are no codec or precision knobs: the layout is the measured one
  ({doc}`../c_data_preparation_api/09_cellucid_ready_anndata_specification`).

### Memory footguns

- Dense gene expression matrices can explode memory.
- Sparse matrices are preferred; `prepare` converts them to CSC for per-gene access.

---

## Server performance

The Python server answers range requests on a threaded HTTP/1.1 server with
keep-alive connections: with the bytes on disk of a store in priority order, and
of any other with chunks made from it (`src/cellucid/_served_store.py`). The reading — and so the performance — is the web
app's readers (`cellucid/assets/js/data/anndata-file-source.js`,
`data/anndata/`, `base-anndata-adapter.js`). Formats read with range requests
(AnnData, MuData, Loom, 10x) transfer only what a view needs; an R object or a
MatrixMarket folder is read once from the start, so its whole size crosses the
link before the first view.

What decides the cost:
- matrix layout: a column-major (CSC) matrix reads one gene as one contiguous
  range; a row-major (CSR) matrix costs a gene index the browser builds once,
  on the first gene,
- storage and latency between the server and the data (network filesystems,
  tunnels),
- an in-memory object, or a file not in priority order, served as a store in
  priority order: its small elements written in memory at startup, every chunk
  made on request (a store with browser-undecodable codecs is decoded on the
  kernel so), an object's arrays copied once at startup into memory-mapped
  files (its snapshot; sparse expression matrices laid out gene-major, stored
  as `prepare()` stores them); an in-memory MuData served the same way, as a
  MuData Zarr store, with no file written.

Over localhost a local `.h5ad` opens in well under a second and its genes
follow once the gene index is built in the background, which takes seconds
(the browser measures a localhost link as fast as a disk); the same object in
memory is served as a store, its snapshot laid out in the background. The
timings of a 562k-cell × 8,192-gene file are in
{doc}`/user_guide/web_app/p_developer_docs/26_decisions_served_store_and_widgets`
(Measurements).

Practical guidance:
- If users complain “gene coloring is slow”, profile the browser's reads in the
  network tab first: count the range requests per gene and check the matrix
  layout.

---

## Notebook embedding performance

Notebook mode adds overhead:

- notebook layout around the widget's output
- every read crosses the notebook's connection (the widget relays it to the
  kernel and coalesces requests that arrive together; while a cell runs, reads
  wait until it ends)
- large hook payloads (huge selections)

Guidance:
- keep hook payloads lightweight when possible,
- avoid sending large “command” payloads frequently (e.g., repeated highlight updates every frame).

---

## Profiling playbook (developer steps)

### Step 1 — Measure first

Before optimizing, capture:
- dataset size (`n_cells`, `n_genes`)
- whether `prepare()` wrote the file, and its container (`.h5ad`, `.zarr`, `.zarr.zip`)
- rough timings (“prepare took 20 minutes”, “gene color-by takes 3 seconds”)

### Step 2 — Profile the Python side

Useful built-in tools:

```bash
python -m cProfile -o profile.out -m your_script_that_calls_prepare
python -c "import pstats; p=pstats.Stats('profile.out'); p.sort_stats('cumtime').print_stats(30)"
```

For memory:
- prefer tooling like `tracemalloc` in targeted code paths (avoid broad guesses).

### Step 3 — Profile HTTP behavior

In browser DevTools Network:
- filter `_cellucid/anndata/` and check which ranges or Zarr keys dominate
  (expression chunks, `obs` columns, `obsm` arrays, the graph),
- check whether requests are repeated (a store answer should revalidate with
  `304`, not download again).

### Step 4 — Decide optimization strategy

Common strategies:
- reduce data size (subset cells or genes)
- reduce recomputation (cache)
- reduce per-request overhead (batch requests, avoid repeated conversions)

---

## Edge cases

### Millions of cells

Expect:
- large point arrays
- heavy browser memory pressure
- a row-major (CSR) matrix: the gene index the browser builds on the first gene

Mitigation:
- recommend writing the file with `prepare()` (gene-major)
- consider downsampling workflows in documentation

### Extremely high category counts

Even when a file is written, categories with tens of thousands of levels can become unusable in the UI.

Mitigation:
- document recommended practice (collapse categories, use higher-level labels).

---

## Troubleshooting

### Symptom: “The prepared file is enormous”

Likely causes:
- every gene kept,
- a dense expression matrix,
- integer counts above 2^24 (stored as float64).

Fix:
- keep a gene panel with `gene_identifiers=[...]`,
- pass a sparse matrix.

### Symptom: “The server uses too much memory”

Likely causes:
- an in-memory object is held in the kernel beside its snapshot (memory-mapped files on disk, whose pages count while they are read),
- the store's cache of the chunks it makes (`cache_bytes`, a 64th of the memory by default).

Fix:
- serve a path rather than an in-memory object for large datasets,
- lower `cache_bytes` (`--cache-bytes`; 0 keeps nothing), or stop viewers you no longer use.
