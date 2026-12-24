# Cellucid-ready AnnData specification (R writer)

**Audience:** developers, people writing their own readers, and anyone checking a store by hand
**Time:** 20 minutes
**Goal:** the exact layout of the store `cellucid_prepare()` writes.

A store written by `cellucid_prepare()` is a **Cellucid-ready AnnData**: an
ordinary AnnData store in Zarr format 2 (the default) or Zarr format 3
(`zarr_format = 3`), following the AnnData on-disk specification that
`anndata` 0.8 and later write and read (format 3: `anndata` 0.11 and later).
Nothing in it is specific to Cellucid except the contents of
`uns['cellucid']`. Python reads it with `anndata.read_zarr("name.zarr")`
without a warning.

Python's `cellucid.prepare(format = "zarr")` writes the same store, element
for element and value for value, from the same input; the shared contract is
{doc}`../../python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`.
What only Python writes is what R has no type or library for: `obs` and
`var` columns of NumPy types R lacks (`int64`, `int8`, unsigned, `float32`)
keep those types there, and the `.h5ad` output needs Python (this package
writes no HDF5, so it depends on no HDF5 library).

## Layout

```text
name.zarr/
  .zgroup  .zattrs  .zmetadata          root group, encoding "anndata" 0.1.0
  X/                                    gene expression (only with gene_expression)
    data/  indices/  indptr/            sparse: csc_matrix
  obs/                                  dataframe: _index + one element per column,
                                        cells in priority order, + cellucid_original_position
  var/                                  dataframe: _index + one element per column
  obsm/                                 dict: embeddings and vector fields
  obsp/                                 dict
    connectivities/                     csr_matrix (only with connectivities)
  varm/                                 dict: cellucid_prefix_counts (sparse X, priority order)
  layers/<name>/                        the layers asked for, each stored as X
  varp/                                 an empty dict
  uns/                                  dict
    title                               string
    cellucid/                           dict: the dataset's description
    neighbors/                          dict: Scanpy's record of the graph (only with
                                        its record: neighbors, or the object's)
    spatial/                            dict: the images of tissue sections and their scale
                                        factors (from spatial, or the object's images)
    <column>_colors                     string-array: Scanpy's colors of a categorical
                                        obs column (from obs_colors, or the object's)
```

Every group has a `.zgroup` (`{"zarr_format": 2}`); every AnnData element
carries `encoding-type` and `encoding-version` in its `.zattrs`. In Zarr
format 3 every group and array has one `zarr.json` instead, its attributes in
the `attributes` member, and the root `zarr.json` holds the consolidated
metadata.

## Elements

| Element | `encoding-type` / version | Contents |
|---|---|---|
| root | `anndata` / `0.1.0` | |
| `X` (sparse input) | `csc_matrix` / `0.1.0`, `shape: [n_obs, n_vars]` | `data` `<f4` (`<f8` for integer counts above 2^24), `indices` `<i4`, `indptr` `<i4` (length `n_vars + 1`); no stored zeros |
| `X` (dense input) | `array` / `0.2.0` | `<f4` (`<f8` for integer counts above 2^24), shape `[n_obs, n_vars]` |
| `obs`, `var` | `dataframe` / `0.2.0`, `_index: "_index"`, `column-order: [...]` | `_index` (`string-array`) and one element per column; in `var`, `cellucid_original_name` where gene names were made unique |
| factor or repeating/missing character column | `categorical` / `0.2.0`, `ordered` | `codes` (`array`, the type pandas gives them: `\|i1` for fewer than 127 categories, `<i2` for fewer than 32,767, else `<i4`; -1 is missing), `categories` (`string-array`) |
| unique character column | `string-array` / `0.2.0` | `\|O` with the `vlen-utf8` filter |
| logical column | `array` / `0.2.0` | `\|b1` |
| logical column with `NA` | `nullable-boolean` / `0.1.0` | `values` and `mask` (`array`, `\|b1`) |
| integer column | `array` / `0.2.0` | `<i4` |
| integer column with `NA` | `nullable-integer` / `0.1.0` | `values` (`<i4`) and `mask` (`\|b1`) |
| double column | `array` / `0.2.0` | `<f8`, missing values as NaN |
| `obsm/<name>` | `array` / `0.2.0` | `<f4`, shape `[n_obs, n_columns]`, every column of the input |
| `obsm/<field>_<basis>` | `array` / `0.2.0` | `<f4`, shape `[n_obs, n_columns]`, as many columns as `obsm/X_<basis>` |
| `obsp/connectivities` | `csr_matrix` / `0.1.0`, `shape: [n_obs, n_obs]` | `data` `<f4`, `indices` `<i4`, `indptr` `<i4` |
| `obsm`, `obsp`, `varm`, `varp`, `layers`, `uns`, `uns/cellucid` and its sub-dicts | `dict` / `0.1.0` | |
| a text value in `uns` | `string` / `0.2.0` | 0-dimensional `\|O`, `vlen-utf8` |
| a number or flag in `uns` | `numeric-scalar` / `0.2.0` | 0-dimensional `<i8` or `\|b1` |
| a list in `uns` | `string-array` or `array` / `0.2.0` | `\|O` or `<i8` |
| `uns/spatial/<section>/images/<name>` | `array` / `0.2.0` | `\|u1`, shape `[rows, columns, 3]`, or `[rows, columns]` in gray, chunks of 256 pixels a side |
| `uns/cellucid/outlierQuantiles/fields/<column>` | `array` / `0.2.0` | `<f4`, shape `[n_obs]` |

The arrays inside a sparse matrix (`data`, `indices`, `indptr`) carry no
attributes (an empty `.zattrs`), as anndata writes them. `indptr` would be `<i8` for a matrix with
2^31 or more stored values (more than a `dgCMatrix` holds), and `indices` only
when the axis it indexes has 2^31 entries.

## `uns['cellucid']`

| Key | Type | Present |
|---|---|---|
| `schema` | integer, `1` | always |
| `id` | text (`dataset_id`) | always |
| `name` | text (`dataset_name`) | always |
| `description` | text (`dataset_description`) | when supplied |
| `citation` | dict: `text`, and `url` when supplied | when `citation_text` is supplied |
| `source` | dict: `name`, and `url` when supplied | when `source_name` is supplied |
| `defaults` | dict, below | when any default is set |
| `outlierQuantiles` | dict, below | when `latent_key` is supplied |
| `totalCounts` | dict `{field, over}` (several modalities: one per modality, by name): the obs field of each cell's total count, `over` `"all genes"` (named by `total_counts`), `"source panel"` (named by `total_counts`, with `total_counts_over = "source panel"`) or `"stored genes"` (`obs['total_counts']`, `<f8`, each row's sum over the stored genes) | when `X` holds counts ({ref}`total-counts-spec`) |
| `priority` | dict: `seed`, `specVersion` (`1`), `nObs` (the cell count it was written for), `levels` | unless `priority_seed = NULL` |

`uns['title']` repeats the name, so tools that read a file's title (CELLxGENE
files carry one) show it too.

`defaults` holds only the keys whose argument was set, in this order:

| Key | Type | Argument |
|---|---|---|
| `embedding1d`, `embedding2d`, `embedding3d` | text (an obsm key), or dict `{key: text, columns: int64 array, 0-based}` | `embedding_defaults` |
| `modality` | text (a modality of a Cellucid-ready MuData) | `modality` |
| `geneIdColumn` | text | `var_gene_id_column` |
| `latentKey` | text | `latent_key` |
| `vectorFieldDefault` | text (the field name, `"velocity"`) | `vector_field_default` |
| `obsKeys` | string array | `obs_keys` |
| `normalizeEmbeddings` | boolean | `normalize_embeddings` |
| `centroidMinPoints` | int64 | `centroid_min_points` |

In Python:

```pycon
>>> adata.uns["cellucid"]
{'schema': 1, 'id': 'pbmc-3k', 'name': 'PBMC 3k',
 'citation': {'text': 'Doe et al. 2026', 'url': 'https://example.org/paper'},
 'defaults': {'embedding2d': 'X_umap',
              'embedding3d': {'key': 'X_pca', 'columns': array([0, 1, 2])},
              'latentKey': 'X_pca'}}
```

`outlierQuantiles` holds the outlier quantiles of every categorical `obs`
column in the latent space `latent_key` names, which the viewer's outlier
filter reads instead of computing them from the whole latent space:

| Key | Type | Value |
|---|---|---|
| `latentKey` | text | `latent_key` |
| `minPoints` | int64 | `centroid_min_points`, or 10 |
| `fields` | dict of float32 arrays, one value per cell | one entry per `obs` column the viewer shows as categorical (a factor, a character column, a logical column with or without `NA`), in `obs` column order, for a column with a category of at least `minPoints` cells |

A cell's value is the share of its category at its distance from the
category's center or closer, as float32; `NaN` for `NA` and for a category of
fewer than `minPoints` cells. `?cellucid_prepare` (section *Outlier
quantiles*) states the rule, which Python's `cellucid.prepare()` and the web
app follow bit for bit.

## Arrays and chunks

Every array's `.zarray` (Zarr format 2) declares, for `X/indices` for example:

```json
{"chunks": [65536], "compressor": {"id": "zlib", "level": 6},
 "dimension_separator": ".", "dtype": "<i4", "fill_value": 0,
 "filters": [{"elementsize": 4, "id": "shuffle"}], "order": "C",
 "shape": [450000], "zarr_format": 2}
```

and its `zarr.json` (Zarr format 3):

```json
{"shape": [450000], "data_type": "int32",
 "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": [65536]}},
 "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}},
 "fill_value": 0,
 "codecs": [{"name": "bytes", "configuration": {"endian": "little"}},
            {"name": "blosc", "configuration": {"typesize": 4, "cname": "zlib", "clevel": 6,
                                                "shuffle": "shuffle", "blocksize": 0}}],
 "attributes": {"cellucid-every-chunk-stored": true}, "zarr_format": 3, "node_type": "array", "storage_transformers": []}
```

- **Shuffle:** every chunk of an array of values wider than one byte is
  byte-shuffled first -- the first byte of every value, then every second
  byte, and so on -- numcodecs' `Shuffle` filter in format 2, as HDF5's
  shuffle filter does in an `.h5ad`. Format 3 has no shuffle codec of its own
  (`numcodecs.shuffle` is outside its specification), so there the array is
  compressed with the specification's `blosc` codec: byte shuffle and zlib
  level 6 in a Blosc frame, the frame c-blosc writes.
  The similar high bytes of neighboring values then compress together: the
  gene indices of a sparse `X` shrink by about a third, embeddings and graph
  weights by 7-9%. The expression values themselves -- `X/data`, or a dense
  `X` -- are not shuffled: real expression values repeat whole, which deflate
  finds only unshuffled (shuffled, they grew 14-45% on three atlases, for raw
  counts, `normalize_total` + `log1p`, and proportions alike). Strings and
  one-byte values (`|b1`, `|i1`) are not shuffled either; the `.zarray` of
  such an array declares `"filters": null`.
- **Compressor:** every chunk is then DEFLATE level 6, made in C by the zlib
  the package links, a batch of chunks at a time on every core the process
  may use (each chunk
  alone, so its bytes never depend on the number of cores; what base R's
  `memCompress(type = "gzip")` writes): a zlib stream (RFC 1950) in format 2, what
  numcodecs' `Zlib` codec reads and writes; in format 3 the same deflate data
  in gzip framing (RFC 1952: the ten-byte header `1f 8b 08 00 00 00 00 00 00
  ff`, no name, modification time 0, operating system 255, that the Python
  writer and the web app write too), or, for a shuffled array, one zlib stream
  per byte plane of each Blosc block. Browsers inflate all of them natively.
- **Strings:** dtype `|O`, `filters: [{"id": "vlen-utf8"}]`, `fill_value: ""`
  (format 3: `data_type` `"string"` and the `vlen-utf8` codec).
- **Fill values:** `0` for numbers, `false` for `|b1`, `""` for strings. Every
  chunk is stored at the full chunk shape; the last chunk along an axis is
  padded with the fill value, as both Zarr formats require.
- **Every chunk is stored,** also one that holds the fill value alone, and every
  array says so in its attributes: `"cellucid-every-chunk-stored": true`
  (`.zattrs` in format 2). To Zarr a chunk that is not there is a run of the
  fill value, so a chunk lost by an upload or a copy would read as zeros; the
  web app refuses to read it, naming the file. The rule, and what a program
  that changes such an array has to do, is in
  {ref}`the shared specification <every-chunk-stored>`.
- **Chunk keys:** format 2: `0`, `1`, ... for one dimension, `<row>.<column>`
  for two (`0.0`, `1.0`, ...), and `0` for a 0-dimensional value; format 3:
  `c/0`, `c/1`, ..., `c/<row>/<column>`, and `c` for a 0-dimensional value.

A chunk is the unit of every read, so its size is chosen by how the viewer
reads each array:

| Array | Chunk |
|---|---|
| `X/data` and `X/indices` (read one gene's range, or its first values, at a time) | 65,536 values (2^16) |
| every array with one row per cell: `obs` columns and index, categorical codes, nullable values and masks, the stored outlier quantiles, MuData's masks and cell maps | 65,536 values (2^16) |
| `obsm` arrays (read a block of rows, every column) | `[rows, n_columns]`, rows = 65,536 / n_columns (rounded down) |
| `X/indptr`, every array of `obsp/connectivities`, `var` columns and index, categories, `uns` lists (read whole) | 262,144 values (2^18) |
| dense `X` (read one gene at a time) | `[rows, genes]`, rows = up to 262,144, genes = as many as keep the chunk at 262,144 values (at least 1) |

An array shorter than its chunk size is one chunk of exactly its length; an
empty array has chunks of 1. For
example, a 300,000-cell store holds `obsm/X_umap` in chunks of
`[32768, 2]`, `obsm/X_pca` (50 columns) in chunks of `[1310, 50]`, and a
`string-array` obs index of 300,000 names in five chunks of 65,536.

A store a server presents for data it holds (`serve_anndata`, `show_anndata`,
`cellucid_serve`, `cellucid_view`) is not a file: it holds the same arrays,
uncompressed, chunked alike except an expression matrix's `data` and `indices`,
which it serves in chunks of 262,144 values (2^18): over loopback a request
costs more than a smaller chunk moves, and a viewer reads an
uncompressed chunk in part (a `Range`), so a gene or a subsample's first
entries of one read no more than with smaller chunks.

## Consolidated metadata

`.zmetadata` holds every `.zgroup`, `.zattrs`, and `.zarray` of the store in
one document, as `zarr.consolidate_metadata()` writes it:

```text
{"metadata": {".zgroup": {"zarr_format": 2}, ".zattrs": {...}, "X/.zattrs": {...}, ...},
 "zarr_consolidated_format": 1}
```

In format 3 the root `zarr.json` carries every other node's document in its
`consolidated_metadata` member (`{"kind": "inline", "must_understand": false,
"metadata": {"X": {...}, "X/data": {...}, ...}}`), as
`zarr.consolidate_metadata()` writes it. A reader on a web host fetches this
one file instead of one request per element.

## `.zarr.zip`

With `format = "zarr.zip"` the same files, byte for byte, are entries of one ZIP archive,
with the store at the top level (`X/data/0`, ..., `.zgroup`, `.zmetadata`; no
enclosing folder):

- every chunk comes first, then the metadata documents, the consolidated
  metadata last: the web app reads the end of an archive when it opens it (the
  central directory), and with it the documents that describe the store, so
  the store opens with that one read;

- every entry is **stored** (method 0): the chunks are compressed already, and
  a stored entry can be read with one HTTP range request;
- entry names are UTF-8 (general-purpose flag bit 11);
- every timestamp is 1980-01-01 00:00 and every entry a 0644 regular file, so
  the same data gives the same bytes;
- ZIP64 records are written only where a size, an offset, or the entry count
  needs them.

Python opens it with
`anndata.read_zarr(zarr.storage.ZipStore(path, mode="r"))`; the web app opens it as a file or a link
({doc}`../d_viewing_loading/01_open_stores_in_cellucid_web_app`).

## Priority order

Unless `priority_seed = NULL`, the cells are stored in **priority order**:
by ascending `uniform` rank of `cellucid_subsample_cells()` under the seed
`priority_seed` (default `0`), so every subsample Cellucid opens with that seed
is the first rows of every array and reads nothing of the cells it leaves out.
`obs[['cellucid_original_position']]` (uint32) records each row's original
position, `uns['cellucid']['priority']` the seed, the subsampling
specification's version, the cell count it was written for (`nObs`) and the
prefix levels, and beside a sparse `X`
`varm[['cellucid_prefix_counts']]` each gene's values below each level. Every
rule — the level sequence (each `floor(previous * 3 / 4)` from the cell count),
both axes of the graph, the order of a MuData modality's rows — is the shared
specification's {ref}`priority order <priority-order>`, and the store equals
Python's element for element (`tests/testthat/test-cross-writer.R`).

To read a store back into R with anndataR, write it with `zarr_format = 3`:
anndataR (1.2.3) leaves out the byte-shuffled arrays of Zarr format 2, the
default. A reader of the store (anndataR, Python's anndata) sees the
cells in the stored order; `cellucid_restore_original_order()` puts a
`data.frame`, Seurat object (every assay, reduction, graph, neighbor index
and its identities) or SingleCellExperiment read from it back in the order
given. It reads the order from the priority record where those importers keep
`uns` (`metadata(x)$cellucid$priority`, a Seurat object's
`misc$cellucid$priority`, a data frame's `"cellucid"` attribute) and verifies
it as every reader does ({ref}`priority order <priority-order>`, "Verified
before use"): an object subset, combined or reordered since it was read is
returned as it is, with a warning. `cellucid_prepare(data = object)` puts an
object in a verified stored order back in its original order before it
writes.

## Writing

The store is written under a temporary hidden name beside `out_path`
(`.<name>.<computer>.<namespace>.<process id>.partial`) and renamed to `out_path` only when complete;
see {doc}`01_cellucid_prepare_overview`.

(r-cellucid-ready-mudata)=
## Cellucid-ready MuData

An object with several assays (Seurat) or alternative experiments
(SingleCellExperiment) is written as a **Cellucid-ready MuData**: MuData's own
Zarr layout, which `mudata.read_zarr()` reads, each modality a Cellucid-ready
AnnData. It is the contract of
{ref}`the shared specification's section 5 <cellucid-ready-mudata>`;
Python's `cellucid.prepare(data = mdata)` writes the same store from the same
data, which `tests/testthat/test-cross-writer.R` checks element by element. R
writes the Zarr forms only (`format = "zarr"` or `"zarr.zip"`; no `.h5mu`).

```text
name.zarr/
  .zgroup  .zattrs  .zmetadata          encoding-type "MuData", encoding-version "0.1.0", axis 0
  obs/                                  the cells: index and annotation columns
  var/                                  every modality's feature names, in mod-order (no columns)
  obsm/                                 shared embeddings and vector fields, and
    <modality>                          bool (n_cells, 1): the cells the modality measured
  obsp/connectivities/                  the shared neighbor graph
  varm/  varp/                          empty
  uns/                                  title, cellucid (as in an AnnData; defaults may name modality) and the graph's record
                                        (the cells, and each modality's rows, in priority order)
  obsmap/<modality>                     uint32 per cell: its 1-based row in the modality, 0 if not measured
  varmap/<modality>                     uint32 per var row: its 1-based row in the modality, else 0
  mod/                                  attribute mod-order: the modality names in order
    <modality>/                         an AnnData (encoding "anndata"): X, obs (the modality's
                                        cells; in priority order, cellucid_original_position:
                                        each row's original row), var, empty obsm, obsp,
                                        varm (cellucid_prefix_counts in global levels), varp,
                                        layers, uns
```

The modality order is `modalities`, else the Seurat active assay (or the main
experiment) first. Modality names follow the element-name rule; an obsm key
may not repeat a modality's name (MuData keeps the modality's mask under it).

## Next

- {doc}`10_performance_and_storage`
- {doc}`../b_concepts_mental_models/01_what_is_a_cellucid_ready_anndata`
