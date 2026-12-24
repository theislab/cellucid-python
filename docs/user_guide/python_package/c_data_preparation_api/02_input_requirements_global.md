# Input requirements (global)

**Audience:** computational users preparing their own arrays
**Time:** 10 minutes
**Goal:** know the rules every input obeys before `prepare()` writes anything

## One cell order

Every per-cell input — each embedding, `obs`, `gene_expression`,
`connectivities`, each vector field — has **one row per cell, in the same
order**. The first of the embeddings, `obs`, `gene_expression` and `data`
that is given sets the cell count (a dataset needs no embedding); any other
input with a different count is refused with both counts named:

```text
obs has 40 rows, but embedding 'X_umap' has 41.
```

Inputs that name their cells must name **the same cells in the same order**:
`obs` by its index, a data frame given as `gene_expression`, an embedding or a
vector field by its own, and `data` by its `obs_names`. A different order means
the rows are of different cells, and is refused:

```text
The row names of data and obs disagree at row 0 ('AAACATACAACCAC-1' and 'AAACATTGAGCTAC-1'). Every input must list the same cells in the same order: put the rows of one in the other's order by name (.loc[...]), or, where the order is the same already, give both the same names (or pass an array's values alone, .to_numpy()).
```

`var` is held to the genes of `data`, and to the column names of a data frame
given as `gene_expression`, the same way.

An array has no names, so `prepare()` cannot check what its rows *mean*, only
that they count the same. Pass every array from one AnnData (or subset them
together) so the order is the same by construction.

## Everything is checked first

Every input is validated before the first byte is written: a defect anywhere
fails the call and leaves nothing on disk, not even a partial file. The output
is then written beside its target under a temporary hidden name
(`.<name>.<computer>.<namespace>.<process id>.partial`) and moved into place only when complete.

## Values

- Numbers must fit in float32. An infinity, or a magnitude above float32's
  range, is refused with a count of what was found and the first positions
  affected; so is a NaN in a graph.
- An expression matrix may hold NaN, a missing value (a gene one of two joined
  datasets did not measure): it is stored, drawn neutral gray and left out of
  every analysis ({doc}`06_gene_expression_matrix`).
- An embedding or a vector field may hold rows of NaN (or an infinity): a cell
  the array has no value for, written as given and not drawn in that
  embedding (or drawn without an arrow). Every other value fits float32, and
  at least one cell has finite values.
- `obs` and `var` numbers may hold NaN (a missing value) but not infinities.
- Integer counts in `gene_expression` are stored exactly: as float32 up to
  2^24, and as float64 when any count is larger.

## Names

- **Cells** are named by `obs.index`. Without `obs`, or with pandas' default
  `0 … n-1` index, the first other input that names them does (`data`, then a
  data frame); with no names at all they are `"0"` … `"n - 1"`, as anndata
  names them.
- **Genes** are named by `var.index`; when `var` has the default index, by
  `data`'s genes or the columns of a `gene_expression` data frame, else by
  `var_gene_id_column`.
- Repeated cell or gene names are made unique with anndata's rule
  (`MATR3`, `MATR3-1`) and the change is printed:

  ```text
  Gene names: 1 duplicate name was made unique, e.g. 'MATR3' → 'MATR3-1'.
  ```

  The gene names as given are kept in `var['cellucid_original_name']`
  ({ref}`python_package-make-unique-gene-names`).

- Index values must be text; convert other types first
  (`obs.index = obs.index.astype(str)`).

## Keys that become paths

`obs` and `var` column names and `embeddings` keys become paths inside the
store (folders of a Zarr store), so on every platform they must:

- not contain `/ \ < > : " | ? *` or a control character,
- not be `.`, `..`, or a Zarr metadata name (`.zarray`, `.zattrs`, `.zgroup`,
  `.zmetadata`, `zarr.json`),
- not end with a space or a dot,
- not be a Windows device name (`CON`, `PRN`, `AUX`, `NUL`, `COM1`–`COM9`,
  `LPT1`–`LPT9`),
- differ from their neighbors by more than letter case (`Sex` and `sex` are
  one folder on macOS and Windows).

A column named `_index` is refused: AnnData stores the row names under it.

## Dataset identity and text

- `dataset_id`: 1–180 ASCII letters, digits, `.`, `_` or `-`, starting with a
  letter or digit and not ending with `.`.
- `dataset_name`, `dataset_description`, `citation_text`, `source_name`: text
  the viewer draws as stored, written with white space at either end removed
  (as the web app reads it) — no control or zero-width characters inside.
  `dataset_description` may be empty.
- `citation_url`, `source_url`: absolute `http(s)` addresses, each only with
  its text (`citation_text`, `source_name`).

## Subsetting

`prepare()` writes what it is given. Subset cells before the call
(`adata[mask]`), pass only the embeddings and `obs` columns you want, and use
`gene_identifiers=[...]` to keep chosen genes in a chosen order
({doc}`05_var_gene_metadata`). `obs_keys` does not drop columns: every column
is stored, and `obs_keys` sets which ones the viewer lists, in order.

## Next

- {doc}`03_embeddings_and_coordinates`
- {doc}`11_troubleshooting_prepare`
- The same topic for R, `cellucid_prepare()`: {doc}`../../r_package/c_data_preparation_api/02_input_requirements_global`
