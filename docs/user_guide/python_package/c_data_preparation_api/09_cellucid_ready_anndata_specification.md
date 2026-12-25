# Cellucid-ready AnnData specification

**Audience:** developers, people writing their own writers or readers, and anyone checking a file by hand
**Time:** 20–30 minutes
**Goal:** the exact contract a Cellucid-ready AnnData satisfies, and the layout the two writers choose

This page is **the written contract** shared by every Cellucid repository:
{func}`~cellucid.prepare` (Python) and `cellucid_prepare()` (R) write it, the
web app reads it, and the dataset repositories ship it. The R package documents
its own writer in {doc}`../../r_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`;
both writers produce what this page specifies.

A **Cellucid-ready AnnData** is an ordinary AnnData: an `.h5ad` file, a Zarr
store folder (`.zarr`, Zarr format 2 or 3), or that folder zipped
(`.zarr.zip`). It follows the AnnData on-disk specification that `anndata` 0.8
and later write and read, with no custom encodings, so

```python
import anndata as ad

adata = ad.read_h5ad("pbmc.h5ad")   # or ad.read_zarr("pbmc.zarr")
```

reads it without a warning. Nothing in it is specific to Cellucid except the
contents of `uns['cellucid']` and the way its arrays are laid out for the
browser. Any AnnData opens in Cellucid; a Cellucid-ready one reads faster (§3) and
names itself.

---

## 1. Elements

| Element | Contract |
|---|---|
| `X` | The gene expression, cells × genes, **gene-major**: a `csc_matrix` when sparse, a dense array otherwise. `float32`; `float64` only for integer counts above 2^24, which `float32` cannot hold exactly (below). No infinities; NaN is a missing value, an entry of a sparse `X`, which has no stored zeros. Absent when the dataset has no expression. |
| `obs` | One row per cell: in {ref}`priority order <priority-order>`, `obs['cellucid_original_position']` (`<u4`) holding each row's original position, or in the order given with `priority_seed=None`. The index (`_index`) holds unique cell names. Text columns whose values repeat or are missing are `categorical` (categories in code-point order, missing = code -1); other text columns are `string-array`; categoricals stay categoricals; numbers stay numbers in their own dtype (no infinities; NaN is missing); booleans stay booleans; integer and boolean columns with missing values are `nullable-integer` / `nullable-boolean`. When `X` holds counts, each cell's total count: `obs['total_counts']` (`<f8`) unless a column is named for it, recorded in `uns['cellucid']['totalCounts']` ({ref}`total-counts-spec`). |
| `var` | One row per column of `X`. The index holds unique gene names (usually gene ids); a gene-symbol column, when present, is named by `uns['cellucid']['defaults']['geneIdColumn']`. Where the index given repeated a name, `var['cellucid_original_name']` holds each gene's name as it was given (`MATR3` for `MATR3` and `MATR3-1`), and is absent otherwise. |
| `obsm/<key>` | Embeddings: dense `float32`, two-dimensional, one row per cell, every column of the input at its own coordinates (the viewer selects columns and normalizes). The latent space for outlier measurement is one of them. A row holding `NaN` (or an infinity) is a cell the embedding does not place (one computed on some of the cells, a MuData modality that did not measure the cell): it is written as given; the viewer draws it in no view of that embedding and says how many such cells there are, naming the first; other embeddings, filters and analyses keep it. Every other value is finite and within the `float32` range, and in each embedding the store has at least one cell is placed. A dataset may hold no embedding: `obsm` is then empty, or holds only arrays the viewer cannot plot (sparse arrays, tables; a dense latent of many columns is plottable by its first columns, so it is an embedding here). The viewer opens such a dataset with nothing drawn and computes an embedding on request; `prepare()` and `cellucid_prepare()` write one from a count matrix, its cells and genes, taking the cells from the first of the embeddings, `obs`, the expression matrix and the object given. |
| `obsm/<field>_<basis>` | A vector field, dense `float32`, one row per cell and exactly as many columns as the embedding `obsm['X_<basis>']` it is named for (scVelo's naming: `velocity_umap` over `X_umap`, `velocity_branches` over `X_branches`). The viewer reads it as the field `<field>` drawn over that embedding: the vector-field key rule below. A row holding `NaN` or an infinity is a cell without a vector: drawn without an arrow. |
| `obsm/<key>`, a table | A data frame of numbers that `uns['cellucid']['computed']` lists among a result's `tables`, or whose column names are a table's (Palantir's `palantir_fate_probabilities`, its columns the terminal states; not `PC1`…, `UMAP_1`…, `DC0`…, which name places), indexed by the cells, each column `float32`. `prepare()` and `cellucid_prepare()` write an embedding given as such a data frame, or one held in `obsm` with `data=`, this way. Its columns are fields of the cells by name (`palantir_fate_probabilities[Beta]`); the data mapping offers it as the array of its columns, and it is never a launch default, the latent space nor a vector field's embedding. A data frame with a column that is not a number is left out, and named. |
| `obsp/connectivities` | The neighbor graph, when present: `csr_matrix`, `float32`, cells × cells, exactly symmetric, finite non-negative weights, zero diagonal, no stored zeros. The writers leave a given graph's diagonal out (a self-loop is no edge: Seurat's `RNA_snn` has 1 there) and refuse a directed one (`RNA_nn`, `distances`); from an object without `connectivities` they write the graph the viewer's default rule opens with: Seurat's `<assay>_snn` of the default assay, else the first other `*_snn`. A reader ignores a diagonal the same way. |
| `varm` | Present; empty, except `varm['cellucid_prefix_counts']` beside a sparse `X` of a file in priority order ({ref}`priority order <priority-order>`). |
| `layers/<name>` | The matrices asked for beside `X` (`prepare(layers=)`, `cellucid_prepare(layers =)`), each on the cells and genes of `X`, in their order, and stored as `X` is: gene-major, with its own dtype by the same rule, its chunks and its codec (§3). No prefix counts are kept of a layer. `layers` is present, and empty, when none was asked for. (A viewer of an object is not such a file: it is given the object's layers -- in R the `counts` beside `data` or `logcounts` -- and no `totalCounts` the object does not declare.) |
| `varp` | Present and empty. |
| `uns['title']` | The dataset name, so tools that read a file's title (every CELLxGENE file carries one) show it too. |
| `uns['cellucid']` | The dataset's description and launch defaults (§2). |
| `uns['<key>_columns']`, `uns['protein_names']`, `uns['totalVI_proteins']`, `uns['totalVI_genes']` | The names of the columns of `obsm/<key>`, an array, when the source has them: a one-dimensional text array, one name a column, none empty and each once. `<key>_columns` is Palantir's; the others are totalVI's, of `protein_expression`, `denoised_proteins` and `denoised_genes`. The viewer names the array's columns by them (`denoised_proteins[CD3]`), and does not open a file on such an array. A modality's array is named in the modality's own `uns`. |
| `uns['neighbors']` | Scanpy's record of how `obsp['connectivities']` was made, as `sc.pp.neighbors` writes it, when the source has one: `connectivities_key` (`'connectivities'`) and `params` (`use_rep`, `n_neighbors`, `method`, `metric`, `random_state`, ...) as the source has them. Scanpy's `tl.umap`, `tl.diffmap`, `tl.paga`, `tl.draw_graph` and `Neighbors` read the graph through it, and find no graph without it; the viewer reads `params['use_rep']` (else scanpy's `X_pca`) as the latent space the graph was made from. The writers take the record of the graph they write (`prepare(neighbors=)`, `cellucid_prepare(neighbors =)`; from an object, the entry of its `uns` -- a Seurat object's `misc`, `metadata(x)` of a SingleCellExperiment -- whose `connectivities_key` names that graph, `uns['neighbors']` first, one with no key naming `connectivities` as scanpy reads it), point `connectivities_key` at the graph as written, keep `params` value for value (an older scanpy's one-element arrays stay arrays; R holds no single value apart from a vector of one, so `cellucid_prepare()` writes a vector of one as a single value) and add none, and leave out `distances_key`, as they leave out the distances (one graph is written). A record of a graph not written (a keyed `uns['<key>']` of `obsp['<key>_connectivities']`) is not written, and named. When the source has no record, **none is written**: a record states how the graph was made, which nothing then says; a record of the graph's key alone would let `tl.diffmap` and `Neighbors` read it while `tl.umap` fails on its missing `params`, and would tell the viewer nothing (it then takes the graph's latent space by its own rule, the mapped latent space). An entry no AnnData encoding holds is left out, saying so, or refused when given as `neighbors=`. A graph given in place of the source's goes without the source's record. |
| `uns['spatial']` | The images of tissue sections and their scale factors, as Scanpy and squidpy keep them, when the source has them ({ref}`below <tissue-images-spec>`). |
| `uns['<column>_colors']` | Scanpy's colors of a categorical obs column, when the source has them: a one-dimensional text array, one color a category in the column's category order (at least as many as its categories; Scanpy and the viewer use the first ones). The writers keep a source's colors for every categorical column they write (`prepare(obs_colors=)`, `cellucid_prepare(obs_colors =)`; from an object, the colors it holds: an AnnData's or a MuData's `uns`, a Seurat object's `misc`, `metadata(x)` of a SingleCellExperiment) and write none for a column not written; colors that cannot color the written column (not text, fewer than its categories, one of the first not a hex color, a column not written as a categorical) are left out, saying why. The viewer opens the column in them when each of the first ones is a hex color (`#rrggbb`, `#rgb`, `#rrggbbaa`), as Scanpy writes them; otherwise in Cellucid's colors, so the writers write no other. |

Element names that become paths in a store — obs and var column names, obsm
keys — are portable path components on every platform: no `/ \ < > : " | ? *`
or control character, not `.`/`..` or a Zarr metadata name (`.zarray`,
`.zattrs`, `.zgroup`, `.zmetadata`, `zarr.json`), no trailing space or dot, no
Windows device name (`CON`, `PRN`, `AUX`, `NUL`, `COM1`–`9`, `LPT1`–`9`), at
most 255 bytes in UTF-8 (the longest file name Linux, macOS and Windows all
take), and names in one group differ by more than letter case (and, in the
web app and Python, Unicode form: `é` as one code point or as `e` and an
accent). A column may not be named `_index`, and its name, which the viewer
lists as a field, holds no character without a glyph (a control character,
U+200B, U+2060, U+FEFF) and no white space at either end: the viewer leaves
out a column whose name does. `prepare()` and
`cellucid_prepare()` refuse a name that breaks the rule; the web app's
writers, which copy names they did not choose (a copy of the open dataset, a
converted R object or MatrixMarket folder, the highlighted cells' `.h5ad`),
write each such name in its portable form — each forbidden character, and a
trailing space or dot, as `_`; a reserved name after `_`; cut to 255 bytes; a
name taken already followed by `_2`, `_3`, … — and say which they renamed.

### Vector-field keys

Which `obsm` arrays are vector fields, and where they are drawn, is decided by
their keys alone, following scVelo's naming convention. This rule is
normative: the web app (`parseVectorFieldKey`), the Python package
(`cellucid.data_mapping.parse_vector_field_key`) and the R package apply
it identically.

0. **One namespace at a time.** A MuData modality's arrays are named
   `<modality>:<key>` (the viewer's MuData view, and §7), and each modality's
   names are its own: the rules below apply to the part after the first `:`,
   and the embedding a key names is in the same namespace. `rna:velocity_umap`
   is the field `rna:velocity` over `rna:X_umap`, never over the dataset's
   `X_umap`; `rna:X_umap` is an embedding. A key without `:` is the dataset's
   own.
1. **`X_` names an embedding.** An `obsm` key (its part after the namespace)
   that starts with `X_` is never a vector field.
2. **Split.** Any other key is split at one `_` into a non-empty `<field>` and
   a non-empty `<basis>`. A split qualifies when `X_<basis>` is a key of the
   same object's `obsm`. Matching is exact and case-sensitive.
3. **Longest basis.** When several splits qualify, the one with the longest
   basis wins. With both `X_umap_3d` and `X_3d` present, `velocity_umap_3d` is
   the field `velocity` on `X_umap_3d`; with `X_fwd_umap` present, `T_fwd_umap`
   is the field `T` on `X_fwd_umap`.
4. **No split.** A key with no qualifying split is an ordinary `obsm` array,
   which can be plotted as an embedding.

| `obsm` keys | Vector field | Drawn over |
|---|---|---|
| `velocity_umap`, `X_umap` | `velocity` | `X_umap` |
| `velocity_umap_3d`, `X_umap_3d` | `velocity` | `X_umap_3d` |
| `T_fwd_umap`, `X_umap` | `T_fwd` | `X_umap` |
| `velocity_branches`, `X_branches` | `velocity` | `X_branches` |
| `velocity_pca`, `X_pca` | `velocity` | `X_pca` |
| `velocity_umap_2d`, `X_umap` (no `X_umap_2d`) | none: an ordinary array | — |
| `rna:velocity_umap`, `rna:X_umap`, `X_umap` | `rna:velocity` | `rna:X_umap` |

**Column count.** A vector field is bound when the dataset opens only when it
and its embedding are usable dense arrays with the **same number of columns**,
any number of them. The viewer binds it to every enabled representation of
`X_<basis>` and reads the vector at that representation's columns:
`velocity_pca` (50 columns) over `X_pca` (50 columns) shown at columns
`[0, 1]` reads the vector's columns `[0, 1]`. A key named for an embedding of
another width is still a vector field (never offered as an embedding) but
stays unbound until it is bound by hand under **Session › Data mapping ›
Vector fields**. Several fields of one basis all bind (`velocity_umap` and
`T_fwd_umap` both on `X_umap`).

**Field id.** A key bound to the embedding it is named for is listed under its
`<field>` part, so the keys of one field on every basis are one field:
`velocity_umap`, `velocity_umap_3d` and `velocity_branches` are all the field
`velocity`. A key bound by hand to another embedding is listed under its own
full key. `vectorFieldDefault` (§2) names a field by this id.

`prepare(vector_fields={field: {embedding_key: array}})` writes each array as
`obsm['<field>_<basis>']` for the embedding `X_<basis>`, and refuses an
embedding key that does not start with `X_`, an array whose column count
differs from its embedding's, and any key that would not read back as its own
field and embedding under this rule
({doc}`08_vector_fields_velocity_displacement`).

Nothing else is stored in `obs`, `obsm` or `obsp`: no centroids, no quantized
or pre-normalized copies. The browser computes centroids itself. The one
derived result the writers store is the latent outlier quantiles of the
categorical fields, in `uns` ({ref}`§2 <outlier-quantiles-spec>`), because
computing them needs the whole latent space.

### AnnData encodings

| Element | `encoding-type` / `encoding-version` | Arrays |
|---|---|---|
| root | `anndata` / `0.1.0` | |
| `X` (sparse) | `csc_matrix` / `0.1.0`, `shape: [n_obs, n_vars]` | `data` (`<f4`, or `<f8` per §1), `indices` `<i4`, `indptr` `<i4` (length `n_vars + 1`) |
| `X` (dense) | `array` / `0.2.0` | `<f4` (or `<f8`), shape `[n_obs, n_vars]` |
| `obs`, `var` | `dataframe` / `0.2.0`, `_index: "_index"`, `column-order` | `_index` (`string-array`) and one element per column |
| categorical column | `categorical` / `0.2.0`, `ordered` | `codes` (`array`, the type pandas gives them: `\|i1` for fewer than 127 categories, `<i2` for fewer than 32,767, `<i4` for fewer than 2^31 − 1, else `<i8`), `categories` (`string-array`) |
| text column | `string-array` / `0.2.0` | variable-length UTF-8 |
| number or boolean column | `array` / `0.2.0` | its own dtype (`<f8`, `<i8`, `\|b1`, ...) |
| integer or boolean column with missing values | `nullable-integer` / `nullable-boolean`, `0.1.0` | `values` and `mask` |
| `obsm/<key>` | `array` / `0.2.0` | `<f4`, shape `[n_obs, n_columns]` |
| `obsm/<key>`, a table (fate probabilities) | `dataframe` / `0.2.0`, `_index: "_index"`, `column-order` | `_index` (`string-array`, the cells in the store's order) and one `<f4` `array` a column |
| `obsp/connectivities` | `csr_matrix` / `0.1.0`, `shape: [n_obs, n_obs]` | `data` `<f4`, `indices` `<i4`, `indptr` `<i4` |
| `obsm`, `obsp`, `varm`, `varp`, `layers`, `uns` and every mapping in it | `dict` / `0.1.0` | |
| a text value in `uns` | `string` / `0.2.0` | 0-dimensional |
| a number or flag in `uns` | `numeric-scalar` / `0.2.0` | 0-dimensional `<i8`, `<f8` or `\|b1` |
| a list in `uns` | `string-array` or `array` / `0.2.0` | one-dimensional |
| `uns['spatial'][<section>]['images'][<name>]` | `array` / `0.2.0` | `\|u1`, shape `[rows, columns, 3]`, or `[rows, columns]` in gray |

The arrays inside a sparse matrix carry no attributes (an empty `.zattrs`), as
anndata writes them. `indptr` is `<i8` for a matrix with 2^31 or more stored
values; `indices` stays `<i4` unless the axis it indexes (the cells of a CSC
`X`) has 2^31 entries or more, so a matrix of billions of values keeps 4-byte
positions. Readers take each array's own type.

**The type of `X`.** `X` is `float64` when every value it stores is a whole
number and one exceeds 2^24 in magnitude (an integer counts matrix `float32`
would round); otherwise `float32`. The values considered are the stored ones (a
sparse matrix's non-zeros, a dense matrix's every value) of the genes that are
stored, after `gene_identifiers` has chosen them, so a large count in a gene
left out does not widen the genes kept. Integer and boolean inputs are whole
numbers by type; a `float32` input (Python only) stays `float32`.

(cell-totals-spec)=
**What the first cells of an expression matrix add up to** is an attribute of
the matrix itself, `cellucid_cell_totals`: of `X`, a layer and `raw/X`, on its
sparse group or its dense array, and of each modality's in a Cellucid-ready
MuData (§5). It is optional. A reader takes a matrix without it as it is, and
none may refuse one.

- **What it is for.** Values that never were whole numbers (TPM, denoised
  values) show that they are logged by one sign alone: undone in the right base,
  every cell adds up to the same total. A matrix stored by gene has a cell's
  values all over it, so the sign would take a pass over the whole matrix. The
  writer records numbers and no judgment: whether they show a `log1p`, and in
  which base, is the viewer's rule, the same one it judges a matrix stored by cell
  with ({doc}`../../web_app/b_data_loading/13_data_mapping`).
- **Which cells.** The first 32 the writer was given, or every one of fewer,
  in the order it was given them: before the cells are put in priority order. So
  the rows are those of the source's first cells, not of the file's own.
- **What it holds.** A list with a row a cell, each of six numbers over the
  genes stored: how many values are above 0, the largest of them, and what they add
  up to as they stand, as `expm1(v)`, as `expm1(v · ln 2)` and as `expm1(v · ln 10)`:
  read as no log, and as the `log1p` in e, 2 and 10. The values are those stored
  (`float32` ones as `float32` holds them), added up in float64; a missing one (NaN)
  is left out, a cell with none above 0 is six zeros, and a sum past 10³⁰⁰ is
  recorded as 10³⁰⁰, as JSON has no infinity. Two writers' numbers agree but for the
  last digits, in which math libraries differ.
- **When it is written.** By both packages and the browser copy, and by the
  servers of a matrix they lay out by gene, for every expression matrix of a
  floating type, whether or not the file records a `log1p`; but not where those
  cells hold whole numbers alone (counts) or one value below 0 (a matrix scaled by
  gene), which show the viewer what they are without it. A file whose
  `csc_matrix` does not say it is served and copied without it.
- **When it no longer holds.** It is said of the values as written: a program
  that changes the matrix in place removes it. anndata keeps no attribute it does
  not know, so a file it reads and writes again has none.

The first cell of a logged TPM matrix, with 3 genes above 0: its values add up to a
million undone in base e, and to nothing that other cells share in another reading.

```pycon
>>> zarr.open_group("tpm.zarr", mode="r")["X"].attrs["cellucid_cell_totals"][0]
[3.0, 13.304686546325684, 37.65230369567871, 999999.9244708676, 19501.386397979768, 23684506851647.31]
```

**The type of an `obs` or `var` column** is the column's own: each writer stores
the dtype it was given. The two writers produce the same element for the same
column wherever the languages share the type — an R `integer` and a NumPy
`int32` column are both `<i4` (`nullable-integer` with `<i4` values when they
hold a missing value), an R `double` and a `float64` column `<f8` whether or
not their values are whole numbers, an R `logical` and a `bool` column `\|b1`,
an R `factor` and a pandas categorical with text categories the same
`categorical`. R has no other number types, so the R writer never writes the
types only Python has: a pandas `int64`, `int8`, unsigned or `float32` column
keeps that dtype in the Python writer (`<i8`, `\|i1`, `<u4`, `<f4`, ...), and a
pandas categorical may have number categories. Under a missing value (`mask`
set), the `values` of a nullable column are unspecified to a reader; both
writers store 0 or `false` there.

**Integers past 2^53 are identifiers.** No double holds a whole number beyond
±(2^53 − 1) exactly, and a column holding one (a 64-bit database id, a barcode
hashed to an integer) is a column of identifiers, never of measurements. The
viewer reads an `obs` column of 64-bit integers (`<i8`, `<u8`, plain or
`nullable-integer`) that holds such a value among all its cells (whatever
cells are open: with a subsample, the stored column is scanned once when the
field is first shown) as the exact decimal text of each value: a text column, coded as one, which says why
on its legend line ("IDs past 2^53, read as text."). Integer categories of a
categorical past 2^53 are their decimal texts likewise. A column whose 64-bit
integers are all within 2^53 stays numbers, exact (float64). The writers keep
such a column's dtype (`<i8` from Python; R has no 64-bit integer and refuses a
`bit64::integer64` column, saying to write it `as.character()`). Applying a
session (`apply_cellucid_session_to_anndata()`, `cellucid_apply_session()`)
and pushing a column (`push`) read the column the same way: its categories
are those texts, and a label renamed in the viewer is written back as text. A
text table beside a matrix (a MatrixMarket folder's metadata) holding such a
whole number is a text column too, and an R `integer64` column the web app
converts is kept as 64-bit integers.

(tissue-images-spec)=
**The images of tissue sections** are `uns['spatial'][<section>]`, the record
Scanpy, squidpy and Space Ranger's readers share:

| Element | Holds |
|---|---|
| `images[<name>]` | one image, rows from the top: `hires` and `lowres` (Space Ranger's two), `fullres`, or any other name |
| `scalefactors['tissue_<name>_scalef']` | the pixels of that image a unit of `obsm['spatial']` is long; 1 for `fullres` when it is not given |
| `scalefactors['tissue_<name>_placement']` | in its place, for an image that begins elsewhere than the coordinates or whose pixels are not square: four numbers, its pixels a unit along x and along y, and the x and y of its first pixel's corner |
| `scalefactors['spot_diameter_fullres']`, `['fiducial_diameter_fullres']`, `['microns_per_pixel']`, … | every other number the source keeps there: the viewer reads the width of a spot and the length of a unit from these three |

The viewer draws the images under the cells of `obsm['spatial']` or
`obsm['X_spatial']` ({doc}`../../web_app/c_core_interactions/10_tissue_sections`), so the
writers write them only beside one of the two. Both writers
(`prepare(spatial=)`, `cellucid_prepare(spatial =)`; from an object, what it
holds) store the same bytes:

- A pixel is what the viewer draws of it: fractions from 0 to 1 times 255,
  rounded half to even, whole numbers held to 0–255, a missing value 0; the
  colors last (an image with its colors first is turned), and no opacity. Where
  whole numbers wider than a byte pass 255, as a microscope's do, 0 and 255 are
  told from the *n* values of the section's coarsest such image: with *k* the
  whole part of *n* / 500, 0 is the (*k* + 1)-th smallest and 255 the
  (*k* + 1)-th largest (the 0.2nd and 99.8th percentile). Where the two are
  equal, 0 is the smallest and 255 the largest; an image of one value is all 0.
- `fullres` is written only when asked for (`fullres_images`), as it can be
  larger than everything else in the file. With it come halved copies of
  itself, `fullres_2`, `fullres_4` and so on, until the longest side is at most
  2,048 pixels: each pixel the mean of two by two, rounded half up, each copy
  with its own scale. The viewer reads the size a view needs, and
  `sc.pl.spatial(adata, img_key="fullres_4")` reads them too.
- Of `scalefactors` only finite numbers are kept, and the four of a placement, and of a section nothing
  beside these two: Space Ranger's `metadata` names files of the machine it ran
  on.

---

## 2. `uns['cellucid']`

What the file says about itself. Every key is optional to a reader, and a file
without `uns['cellucid']` opens as any AnnData does; a key that is present must
be exactly right, and a key not listed here makes the web app refuse the file,
so a misspelt default never passes unnoticed. The writers always write
`schema`, `id` and `name`. The keys from `history_applied` to `analyses` are
the records the Python and R packages keep on the object a person works with
(what a pull or an apply wrote), and that the web app's **Save AnnData with
this state…** writes into its copy, so that object or file opens again in the
viewer after a pull or an apply; `in_place` is the record the web app keeps in
a Zarr folder it saved into ({ref}`saving into the folder <in-place-saves>`).
An apply, in Python, R or the browser, reads `history_applied`, `computed` and
`analyses` whole: an entry that is not as the table says (another version wrote
it) stops it before anything is written, with code `object-record`, and the
message says how to delete the record. The file still opens, whatever they hold.

| Key | Type | Meaning |
|---|---|---|
| `schema` | integer `1` | The version of this mapping. The web app reads schema 1 and asks for a newer Cellucid for a higher one. |
| `id` | text | The dataset's stable id: 1–180 ASCII letters, digits, `.`, `_` or `-`, starting with a letter or digit and not ending with `.`. Community annotations and dataset catalogs are keyed by it; a session goes by the cells and genes. |
| `name` | text | The name shown for the dataset. |
| `description` | text (may be empty) | One paragraph about the dataset. |
| `citation` | mapping `{text, url}` | How to cite the dataset; `url` optional, an absolute `http(s)` address. |
| `source` | mapping `{name, url}` | Where the data comes from; `url` optional, an absolute `http(s)` address. |
| `defaults` | mapping, below | The launch defaults the dataset opens with. |
| `outlierQuantiles` | mapping, below | Every categorical obs field's latent outlier quantiles in one latent space. |
| `totalCounts` | mapping `{field, over}`, below | The obs field holding each cell's total count (its library size) and what it covers. |
| `priority` | mapping `{seed, specVersion, nObs, levels}` | The file stores its cells in priority order ({ref}`priority order <priority-order>`): `seed` (integer, 0 to 2^32 − 1) the seed of the ranks, `specVersion` (integer `1`) the version of the {doc}`subsampling specification <../../web_app/p_developer_docs/19_subsampling_specification>` the ranks follow, `nObs` (integer) the cell count the file was written with, `levels` (integer list, ascending, each at least 1: those of `nObs`) the prefix sizes `varm['cellucid_prefix_counts']` counts at. Unlike every other key, a `priority` that does not describe the file's cells is never refused: the file is read as one Cellucid did not write ({ref}`priority order <priority-order>`, "Verified before use"). |
| `history_applied` | text | The records {func}`~cellucid.apply_cellucid_session_to_anndata` (`cellucid-r`: `cellucid_apply_session()`; the web app's browser copy, `package` `web`) appends, one per apply that wrote something, and a pull from a viewer one when it renames something (its `session_sha256` null: it reads no file): a JSON list as text ({func}`~cellucid.history_applied` reads it), each record the history model's `Provenance` (`session_sha256`, `history`, `branch`, `step`, `applied_at`, `cellucid_version`, `package`, `columns`, `renamed`, `skipped`, `expression`, `session`). `expression` is the step's expression values, `{normalize, log1p, target}` (null when the session holds none; `target` is `{rule, sum, cells}`: `fixed` with 10,000, or `median` with the median of the cells' totals as it was taken and the cells it was taken over): what the genes were shown in, recorded and never applied, so `X` and the layers keep their values. The viewer reads it only where a launch names `obsKeys`, for the columns it records (listed beside them). |
| `gene_sets` | mapping by gene set name `{genes, description, origin, pulled_from, id}` | The gene sets a pull, an applied history or a browser copy wrote (an applied history's and a copy's with `origin` `session`; a copy's `pulled_from` `viewer`); an apply and a copy also mark each set it writes as a boolean column, `cellucid_gene_set__<name>`, of the gene axis the data mapping reads (`var`, or `raw.var` for the raw matrix; §4, {ref}`browser copy <browser-copy-profile>`). The viewer never reads it. |
| `pulled` | mapping by column name `{kind, id, pulled_from, ...}` | What each `obs` column a pull wrote came from: the result it holds (`kind`, `id`, and its label, key or page) and `pulled_from` (`"viewer"` or the file's name). The viewer reads it only where a launch names `obsKeys`, for the columns it records (listed beside them). |
| `computed` | text | The computed results an applied history or a browser copy wrote into the data (a clustering, an embedding, a neighbor graph, an `uns` record: {doc}`Compute <../../web_app/h_analysis/14_compute_methods>`): a JSON list as text ({func}`~cellucid.computed_applied` reads it), each the history model's `AppliedComputed`: `id` (the SHA-256 of the result's recipe), `code` (every method behind its values, those of the results it read among them, each with the version that ran: `<method>:<16 hexadecimal digits>`, sorted, a space between; empty for an array a notebook pushed), `method`, `recipe` (everything its values depend on: the method's parameters, its inputs, the cells it ran on, the seed and the keys), `keys` (the elements of it the data holds, each `slot/key`: `obs/leiden`, `obsm/X_umap`; an obs column renamed since by its new name), `tables` (of those, the data frames: their columns are read by name, `1` and `2` too, never as places) and `follows` (of `keys`, each element by the categories of a grouping -- a PAGA, its groups' sizes, a dendrogram -- with that grouping as computed, `{key, groups, categories}`, and `of`, the SHA-256 that tells which clusters they are where a computation numbered them: what every later apply and copy holds the element to, whether or not the step it applies still shows the result). The arrays themselves are ordinary elements under scanpy's own keys ({ref}`computed results in a file <computed-results-in-a-file>`). The viewer reads it when it opens the file, as which results the file holds, by which code and under which keys (a session state that names one by the same `code` finds it in the file), and again when it plans a copy; an entry it cannot read is not used, never refused. The R package keeps the same record in `misc` (Seurat) or `metadata()` (SingleCellExperiment). |
| `analyses` | text | The analysis results an applied history or a browser copy wrote in `uns`: a JSON list as text, each the history model's `AppliedAnalysis`, `{kind, key, code, provenance: {cells, scope, gene_sample, matrix, modality, values, fold_change}}` ({func}`~cellucid.analyses_applied` reads it) -- `kind` `markers` (a Marker genes result, {ref}`as scanpy keeps it <marker-genes-in-a-file>`) or `enrichment` (an {ref}`Enrichment result <enrichment-in-a-file>`), `key` where it is (`rank_genes_groups`, `rank_genes_groups_2`, `enrichment`, …), `code` every method behind its numbers with the version that ran, as in `computed` above (`markers:<16 hexadecimal digits>`, with those of the computed results it read), and what it was computed on (an enrichment: what the result it read was): `cells`, how many; `scope`, the digest of the open cells it was computed among, null when every cell was open; `gene_sample`, whether it was computed on the cells genes were read for; `matrix`, the matrix it read (`X`, `raw`, `layer:<name>`), and `modality`, the MuData modality whose matrix that was (null in an AnnData); `values`, what it made of that matrix before the test, null for the values as stored, else `{normalize, log1p, target, totals}`: each cell scaled to `target`'s `sum` (`{rule, sum, cells}`, as `history_applied`'s `expression` holds it; null when not normalized), then ln(1 + x), and `totals` the obs column each cell's own total was read from (null: the sum of the cell's values in the matrix, as scanpy's `normalize_total` takes it); `fold_change`, what the fold changes are made of, `{mode, base, by}`: `mode` `log1p` (undone before the ratio, in `base`, null for e) or `stored` (the log2 ratio of the means of the values as tested; `log2cpm` and `difference` are a model's), and `by` why (`run`: the test took the log1p itself; `values`, `record`, `assumed`, `negative`: how the matrix was read, by its values, by `uns['log1p']`, taken for `log1p` values as scanpy takes them, or not, since some are below 0; `set` in Data mapping; `chosen` in the form; null: not known). A result of clusters a computation numbered also has `clusters`, `{groups, of}`: the obs column, and the SHA-256 that tells which clusters they are. The apply or copy that writes other clusters there takes the result off. Read when a copy is planned, to find a result already written; never read at opening. The R package keeps the same record in `misc` (Seurat) or `metadata()` (SingleCellExperiment). |
| `in_place` | text | The elements saves into this Zarr folder from the web app wrote and the folder still holds ({ref}`saving into the folder <in-place-saves>`): a JSON list as text, each `{key, id}` -- `key` the element as `slot/key` (`obs/leiden`; a modality's `<modality>:slot/key`), `id` the computed result's or the column's id, which the element's own attribute `cellucid-in-place` names too. A later save into the folder replaces or removes an element only where both name it alike: any other writer of the element writes its attributes anew, and the element is then the folder's own. A record of one folder: the browser copy and the packages' applies never carry it into another object or file. Read when a save into the folder is planned; never at opening. |

Text is stored as one `string` scalar (the web app also reads a one-element
list of text as that text) and must be drawable exactly as stored: no control or zero-width
character. Identifiers and keys (`id`, every key and field name, `latentKey`,
`obsKeys`, the `totalCounts` field) carry no leading or trailing white space,
or the file is refused. Descriptive text -- `name`, `description`, the
citation's `text`, the source's `name` -- is read with white space at either
end removed (a paragraph typed by hand often ends in a space), and the writers
(`prepare()`, `cellucid_prepare()`, the web app's browser copy) write it so.
The white space removed: tab, line feed, vertical tab, form feed, carriage
return, the Unicode space separators (U+0020, U+00A0, U+1680, U+2000–U+200A,
U+202F, U+205F, U+3000), U+2028, U+2029 and U+FEFF.

### `defaults`

Only the keys that were set are written, in this order; an absent key keeps
the viewer's own choice. The names are the web app's
(`requireAnnDataLaunchDefaults`), which checks every value again. A value of
the wrong form refuses the file; one that names what the file no longer holds
(a column renamed since) gives way to the automatic choice, and the Dataset
box says so. The writers take an object's own `uns['cellucid']` by the same rule:
what it names and the file written does not hold is left out, and a note says so
({ref}`how a MuData's goes with its modalities <record-of-a-mudata>`).

| Key | Type | Meaning | `prepare()` argument |
|---|---|---|---|
| `embedding1d`, `embedding2d`, `embedding3d` | text (an `obsm` key, plotted by its first columns), or mapping `{key, columns}` (columns a 0-based integer list, one per axis) | The embedding the dimension opens on. Absent from a dataset with no embedding, where the writers refuse it. | `embedding_defaults` |
| `knn` | text (an `obsp` key) | The neighbor graph drawn. (Not written by `prepare()`; the viewer's own rule finds `obsp['connectivities']`.) | — |
| `modality` | text (a modality: a `mod/<name>` of a Cellucid-ready MuData, §5) | The modality the viewer opens on; `geneIdColumn` then names a column of its `var`. Only a MuData has one. Absent: the first gene-expression modality (`rna`, `gex`, `gene expression`, `gene_expression`, `sct`, any case), else the first in `mod-order`. | `modality` |
| `expression` | `'X'`, `'raw/X'` or `'layers/<name>'` | The matrix genes are read from. (Not written by `prepare()`: its files open on `X`.) | — |
| `geneIdColumn` | text (a `var` column) | The column whose values name the genes. A reader gives a gene with an empty value its index name, then makes repeated names unique (`MATR3`, `MATR3-1`); an index that repeats a name, as a raw file's may, is made unique before. Absent: the `var` index, and what each gene was called before the index was made unique is read from `var['cellucid_original_name']`, where a writer left it: a name of several genes is then known as one ({ref}`gene-names-shared`). The column is read only while each index name is the name in it, or that name and a number (`MATR3-1`): a program that named the genes anew left it behind, a reader leaves it aside and a writer drops it, with a warning. | `var_gene_id_column` |
| `latentKey` | text (an `obsm` key) | The latent space the outlier filter measures in (never a 2D/3D layout). Present only when an embedding exists: the writers refuse it with none. | `latent_key` |
| `vectorFieldDefault` | text (a field id, `<field>` of an `obsm['<field>_<basis>']` key: `velocity`) | The vector field the overlay opens on: one drawn on an embedding shown when the file opens, so it is refused with no embedding shown. | `vector_field_default` |
| `obsKeys` | list of text | The obs columns the viewer lists, in this order; beside them it lists every obs column `uns['cellucid']` records Cellucid wrote (`history_applied[].columns`, the `obs` keys of `computed` and `in_place`, the columns of `pulled`). | `obs_keys` |
| `normalizeEmbeddings` | boolean | `false` shows embeddings at their own coordinates. | `normalize_embeddings` |
| `centroidMinPoints` | positive integer | The fewest cells a category needs to get outlier quantiles. | `centroid_min_points` |

A server may pass the same keys for one session (`cellucid serve --embedding-2d`,
`serve_anndata(embedding_defaults=...)`); they override the file's own.

There is no `defaults` key for how an expression matrix is transformed or which
genes are highly variable. Whether a matrix is `log1p`, and in which base, the
viewer reads from its values, and where they do not show it from Scanpy's own
record: `uns['log1p']` (written by `sc.pp.log1p`; its `base`, none for e) makes
`X`, every layer and a non-integer `raw.X` open as `log1p`. With no record,
values that are not counts and none of which is below 0 are taken for `log1p`
ones in base e, as Scanpy's `rank_genes_groups` takes them, and the viewer says
that it is assumed. A true/false
`var['highly_variable']` (written by `sc.pp.highly_variable_genes`) is the
highly variable genes. A second record of the same facts here could disagree
with them. `prepare()` and `cellucid_prepare()` write neither: `prepare()` keeps
the `var` columns it is given (a `highly_variable` column among them) but writes
no `uns['log1p']`, so a prepared file opens as its values show: counts that were
scaled in each cell and logged, and logged TPM with every gene (by
[what its first cells add up to](#cell-totals-spec)), as `log1p`, counts that were
scaled and not logged as stored. Values that show nothing (TPM cut to some
genes, imputed values, logged or not) are taken for `log1p` ones, which the
Data mapping panel can change ({doc}`../../web_app/b_data_loading/13_data_mapping`).

(outlier-quantiles-spec)=
### `outlierQuantiles`

Written by both writers whenever `latent_key` is given, so the web app's
outlier filter reads a few MB instead of the whole latent space. For each
categorical obs field, each cell's quantile is the share of its category that
lies at its distance from the category's center in the latent space, or closer
(the rule, bit for bit: `cellucid.prepare_data._outliers`; the web app's
`assets/js/data/latent-outliers.js`; the numpy reference
`scripts/generate-latent-outlier-conformance.py` in the web repository):

1. over the latent values as stored (`float32`, widened exactly to `float64`),
   a category's center is its cells' column sums, accumulated cell by cell in
   cell order, divided by its cell count;
2. a cell's distance is the square root of its squared differences from the
   center, accumulated column by column in column order;
3. its quantile is the number of the category's cells at that distance or
   closer divided by the cell count, both as `float32`.

A cell whose latent row is not finite (`NaN` in any column: a cell the latent
space does not place) is left out as a cell with a missing value is: it adds
nothing to its category's center or count. Only categories with at least
`minPoints` such placed cells are measured; every other cell (a missing value,
an unplaced cell, a smaller category) is `NaN`.

| Key | Type | Meaning |
|---|---|---|
| `latentKey` | text (an `obsm` key) | The latent space they were computed in: `defaults.latentKey`. |
| `minPoints` | integer (`<i8`) | The fewest cells a category needed: `centroid_min_points`, else 10. |
| `fields` | mapping | `{<obs column>: <f4 array of n_obs>}`, one array per field, in obs column order. |

Each field is an ordinary `array` element (`<f4`, chunks of 2^16 values, as obs columns,
byte-shuffled and deflated like every array read whole, §3), so a reader
reads one field without the others. A field is every obs column the viewer
shows as categorical — a categorical, a text column, a boolean column or a
nullable boolean column, partitioned by its values — that has at least one
category of `minPoints` cells; any other column has no entry. On the
561,947-cell Suo atlas each field is 1.8 MB stored (14 fields, 25 MB, against
the 54 MB of its 24-column latent space read whole for every computation).

The web app uses them when the latent space in use is `latentKey`, its own
fewest-cells rule is `minPoints`, the array has one value per cell, and the
values fit the field's categories as the file holds them now: in every scored
category, whose `n` cells with a value are its placed cells (at least
`minPoints`), each value is `r / n` for a whole `r` from 1 to `n`, exactly `r`
cells have a rank of at most `r`, and every other cell is `NaN`.
Otherwise (another latent space, a file whose obs was changed after it was
written) the web app computes them from the latent space, with the same bytes.
Other AnnData tools ignore the mapping, as they ignore all of `uns['cellucid']`.

In Python:

```pycon
>>> adata.uns["cellucid"]
{'schema': 1, 'id': 'pbmc-3k', 'name': 'PBMC 3k',
 'citation': {'text': 'Doe et al. 2026', 'url': 'https://example.org/paper'},
 'defaults': {'embedding2d': 'X_umap',
              'embedding3d': {'key': 'X_pca', 'columns': array([0, 1, 2])},
              'latentKey': 'X_pca'},
 'outlierQuantiles': {'latentKey': 'X_pca', 'minPoints': 10,
                      'fields': {'leiden': array([0.62, 0.15, ..., 0.98], dtype=float32)}}}
```

(total-counts-spec)=
### `totalCounts`

Normalizing a cell's counts (the web app's **Data mapping › Expression
values**: `x · 10,000 / t`, scanpy's `normalize_total(target_sum=1e4)`) needs
each cell's total count `t`. A file whose `X` holds counts — every value it
stores a whole number of at least 0, a missing one (NaN) aside — records where
the totals are, so the viewer reads one column instead of every gene:

| Key | Type | Meaning |
|---|---|---|
| `field` | text | The obs field holding each cell's total: a finite number of at least 0, one per cell. |
| `over` | `"all genes"`, `"source panel"` or `"stored genes"` | `"all genes"`: the writer's caller named the column (`prepare(total_counts=...)`, `cellucid_prepare(total_counts = )`): each cell's total over every gene measured, before any gene was selected (scanpy's `calculate_qc_metrics` before subsetting, Seurat's `nCount_RNA`); the writers refuse one below the sum of the cell's stored genes. `"source panel"`: the caller named the column and said it covers every gene of the source's gene panel (`total_counts_over="source panel"`): a targeted or integration panel, more genes than are stored but not the whole transcriptome (the built-in atlas samples' 8,192 integration genes); checked as `"all genes"` is. `"stored genes"`: the sum of the cell's row of `X` as written. |

Both writers write it whenever `X` holds counts: the named column (`"all
genes"`, or `"source panel"` as the caller says), else `obs['total_counts']`, `<f8`, each row's sum over the stored
genes in float64 (exact for whole counts below 2^53, so both writers store the
same bytes), placed before `cellucid_original_position` (`"stored genes"`). A
column of the data's own already named `total_counts` (any letter case) is
kept as given and recorded only when it is exactly those sums. An `X` that
holds no counts (normalized, log-transformed, a value below 0) has no record.
One of {ref}`estimated counts <estimated-counts>`, which hold fractions, has a
record for a named column alone, whose totals may hold fractions too, since what
fractions add up to depends on the order; without one the web app sums each
cell's genes once. A record is made of a matrix of counts only, so where an
`X`'s first values do not tell, the web app takes it for counts by its record.
One with a missing value has a record only for a named column: the stored genes
of such a cell are not its library, and the web app refuses to normalize by
their sum.

In a Cellucid-ready MuData (§5) the record maps each modality to its own
`{field, over}`, the field named as the viewer shows it: a column of the cells'
`obs` (`nCount_RNA`) or of the modality's own `obs` (`rna:total_counts`, which
the writers compute into `mod/<name>/obs/total_counts`):

```pycon
>>> adata.uns["cellucid"]["totalCounts"]
{'field': 'total_counts', 'over': 'stored genes'}
>>> mdata.uns["cellucid"]["totalCounts"]
{'rna': {'field': 'nCount_RNA', 'over': 'all genes'}}
```

The web app takes the totals from the field the record names (else from an obs
field named like a cell's total, `total_counts`, `n_counts`, `nCount_RNA`, …;
else by summing every gene once) and says which, and what they cover, in every
normalized result. A prepared file read back and prepared again keeps a
named column named, with what it covers (`"all genes"`, `"source panel"`), and
sums the stored genes again. Where the matrix then written holds no counts
(normalized since), or the column no longer fits them, the writers leave the
record out and say so.

(priority-order)=
### Priority order

Every cell has a **priority**: its `uniform` rank in the
{doc}`subsampling specification <../../web_app/p_developer_docs/19_subsampling_specification>`,
`rank(seed, p)` of its original position `p` under the file's seed. For one
seed the rank is a bijection of the uint32 positions, so no two cells share
one. A file in priority order stores its cells by ascending rank: row `r`
holds the cell of the `r`-th lowest rank. The `uniform` subsample of `k` cells
under the file's seed is then exactly the first `k` rows of every array with
one row per cell, and the first values of every gene of `X`, so opening it
reads one range of each array and never a byte of a cell it left out, at any
chunk size and compression (at most one chunk is read in part).

Both writers store cells this way by default (`priority_seed=0`;
`priority_seed=None` stores them as given, with no `priority`, no position
column and no prefix counts). The contract, which the web app checks as it
opens the file (`assets/js/data/anndata/priority-layout.js`):

1. **The order.** `uns['cellucid']['priority']['seed']` is `s` and
   `uns['cellucid']['priority']['nObs']` is `n_obs`, the cell count the file
   was written with. `obs['cellucid_original_position']` (`<u4` as written;
   a reader also takes `<i8`) holds each row's original position: a
   permutation of `0 … n_obs − 1` whose ranks `rank(s, position)` strictly
   ascend down the rows. So the first `k` rows hold exactly the cells
   `subsample_cells(n_obs, k, seed=s)` keeps, and the column is a function of
   `s` and `n_obs` alone: the positions `0 … n_obs − 1` sorted by rank. The
   web app computes it from the seed (an `n_obs`-element sort, 26 ms for a
   million cells, instead of a 3 MB read), once per opened store however
   often its cells are opened again, and checks it against the stored
   column's first chunk of rows, which it reads with the record (in an
   `.h5ad`, with the file's first request: the writers place the column with
   what opening reads).
2. **Every per-cell element in that order.** `obs` (every column, categorical
   codes, nullable values and masks, the index), `obsm`, the stored outlier
   quantiles, the rows of a dense `X`, and **both axes** of `obsp` graphs
   (row `r`, column `c` is the edge between the cells of rows `r` and `c`; the
   induced subgraph of a prefix is rows `[0, k)` with columns below `k`).
   Derived values are computed on the cells as stored: the outlier quantiles'
   sums run in file row order.
3. **Gene-major `X`.** Within each gene the row indices ascend (as in every
   Cellucid-ready `X`), so a gene's values in the first `k` rows are the first
   ones of its range `X/indptr[g] … X/indptr[g+1]`.
4. **Prefix counts.** `uns['cellucid']['priority']['levels']` lists the prefix
   sizes, ascending: from `n_obs`, each level is `floor(previous × 3 / 4)`,
   down to 1; `n_obs` itself is not a level, and a level the rounding repeats
   is kept once (2,500,000 cells: 48 levels). Beside a sparse `X`,
   `varm['cellucid_prefix_counts']` is `n_vars × len(levels)` `<u4`, column
   `j` each gene's values in rows below `levels[j]`; every column is
   non-decreasing across levels per gene and at most the gene's value count.
   It is chunked one column at a time (`[min(n_vars, 2^18), 1]`), so a reader
   opening a prefix of `k` cells reads the one column of the smallest level
   `≥ k` once, and each gene's read is the first `counts[g]` values of its
   range (filtered to rows below `k`); with no level `≥ k` the gene is read
   whole. A reader checks each count against the gene's range and the rows it
   read: every counted row below the level, the next value (when there is one)
   at or past it.
5. **MuData.** The root `obs` is in priority order. Each modality's rows are
   ordered by the file rows of the cells they measured (`obsmap` renumbered),
   so a global prefix of `k` cells is a prefix of every modality: its rows
   whose `obsmap` entry lies in the first `k`. A modality's
   `obs['cellucid_original_position']` holds each row's original row in the
   modality; its `varm['cellucid_prefix_counts']` counts its values in its
   rows of cells below each global level.

**Verified before use.** The record is a claim about the rows, and anndata
keeps `uns` as it was when a file is subset, combined or reordered and saved
again. Every reader therefore verifies it before relying on it, by one rule
(web app: `readPriorityLayout`; Python: `stored_order`; R: `.stored_order`):

- `seed` is a whole number from 0 to 2^32 − 1 and `specVersion` the version
  the reader follows;
- `nObs` is the file's cell count (a cell removed or added changes it);
- `levels`, when present, are the levels of `nObs` (point 4);
- the position column, when present, is the seed's order: the web app checks
  its first chunk of rows (each a position of the file, ranks ascending — a
  reordered file fails at its first moved row), Python and R, which hold the
  whole column in memory, check all of it.

A record that verifies is relied on, column or not (a file whose position
column was dropped still opens in its priority order: the positions are
computed from the seed). A record that does not verify — or a position
column with no record beside it — is never refused and never misread: the
file is read as one Cellucid did not write, each row its own original
position, with a foreign file's default sampling (`blocks`); the position
column is then an ordinary field, and the opening says why (a note in
**Cells to open**). Python and R take such an object the same way, with a
warning: {func}`~cellucid.restore_original_order` returns it as it is, a
session applies to its rows as they are (as the web app read the file the
session was saved on), and `prepare()` writes its rows as given without the
stale column. The one case the web app's check cannot see is a file whose
first chunk of rows (65,536 cells) and cell count were kept while later rows
were reordered; restore the original order before reordering a file's cells.

**Identity.** Everything Cellucid hands back — viewer events and commands,
sessions, exports, pulls — names cells by original position (and obs name),
never by file row. The web app maps an open row to its file row (a prefix:
the same row) and that to its original position (point 1). A saved session
holds every per-cell chunk by ascending original position and its cell-order
digest over the cells in that order, so it does not depend on the order a file
stores its cells in ({doc}`../../web_app/p_developer_docs/10_sessions_persistence_and_serialization`). The viewer does
not list the position column as a field.

**Reading it elsewhere.** `anndata.read_h5ad` and `anndata.read_zarr` (and
mudata) give the cells in the stored order, which is as valid an AnnData as
any. {func}`~cellucid.restore_original_order` (R:
`cellucid_restore_original_order()`) returns them in the order given, without
the position column, `priority` and the prefix counts; a backed AnnData
(`read_h5ad(path, backed="r")`) is read into memory in that order. A cell
`uns` names by its row (scanpy's `iroot`, and each `uns` element of a computed
result `uns['cellucid']['computed']` names held as one whole number:
`uns.cell`) is a row of the stored order, so it moves with the cells and names
the same cell afterwards, in the root and in each modality; a server that puts
an object or a file in priority order to serve it moves it the same way:

```python
adata = cellucid.restore_original_order(anndata.read_zarr("pbmc.zarr"))
```

In R the record is where the importers that keep `uns` put it (anndataR,
zellkonverter): `metadata(sce)$cellucid$priority` of a SingleCellExperiment,
`misc$cellucid$priority` of a Seurat object, the `"cellucid"` attribute of a
data frame. A Seurat object is reordered in every part — each assay's layers
(or matrices), reductions, graphs (both axes), neighbor indices, cell
metadata and identities.

Preparing an object in a verified stored order again (`prepare(data=adata)`,
`cellucid_prepare(data = object)`) puts it back in its original order first,
so every cell keeps its original position whatever `priority_seed` is: with a
seed the file is in that seed's order, with `priority_seed=None` in the
original order. A position column with no record that describes the cells is
not written (with a warning): it names no order.

**Measured.** On the Suo atlas (561,947 cells × 5,103 genes) the priority
order costs 6.4% of the stored size (186.0 → 197.9 MB of the arrays that
change): the gene indices of `X` 44.4 → 50.6 MB, the graph's indices
26.0 → 27.8 MB, the embeddings 0–5%, and the obs columns that were sorted by
sample (about 1 KB each) about 0.3 MB each, 1.3 → 3.5 MB in all. The level
factor 3/4 was chosen against halving and 8/7 on Suo and a 1,000,000-cell
synthetic `X` (2^16-value chunks): a gene's prefix at 1, 5, 10 and 30% of the
cells read up to the next level fetched at most 1.01× the bytes of its exact
prefix (halving: up to 1.09×; 8/7: 1.00×), for a table of 0.09–0.27% of `X`
(halving 0.04–0.11%, 8/7 0.19–0.58%); the one column a subsample reads is
1.6–4.1 KB stored. Before this layout a subsample's genes were read whole and
filtered (each gene's whole range, at every subsample size), and a
cell-block offset table was measured and not chosen: compressed chunks of
2^16 values hold several genes of a typical atlas, so a block's range still
fetched its whole chunk (Suo at 1%: 79 of 103 KB a gene), and making it exact
needed either chunks 16 times smaller (21,334 chunk files for Suo's `X`) or no
compression (`X` 59 → 350 MB), and a round trip for each gene's table row.

Read with the web app's reader over a simulated link (`scripts/benchmark-anndata`
steps, HTTP/2; synthetic `.h5ad` files of 2,000 genes written by `prepare()`,
cells grouped by sample as atlases are): the writer before the priority order
(cells as given, chunks of 2^16 and 2^18; a subsample by `blocks`) against
the priority order with its chunks (a `uniform` subsample under the file's
seed). Every step's bytes summed, and the steps' times:

| Cells, link, share | Before: open / 99 genes / all steps | Priority order: open / 99 genes / all steps |
|---|---|---|
| 300,000; 80 ms, 50 MB/s; 1% | 138 ms / 0.36 s / 13.2 MB | 150 ms / 0.22 s / 3.7 MB |
| 300,000; 150 ms, 5 MB/s; 1% | 345 ms / 2.78 s / 15.0 MB | 338 ms / 0.72 s / 3.4 MB |
| 1,000,000; 80 ms, 50 MB/s; 1% | 141 ms / 0.45 s / 16.4 MB | 156 ms / 0.24 s / 3.4 MB |
| 1,000,000; 80 ms, 50 MB/s; 10% | 144 ms / 0.44 s / 20.3 MB | 170 ms / 0.25 s / 4.8 MB |
| 1,000,000; 150 ms, 5 MB/s; 1% | 299 ms / 3.02 s / 16.4 MB | 359 ms / 0.71 s / 3.4 MB |
| 1,000,000; 150 ms, 5 MB/s; 10% | 303 ms / 3.02 s / 20.0 MB | 348 ms / 0.78 s / 4.9 MB |
| 1,000,000; 80 ms, 50 MB/s; every cell | 139 ms / 0.46 s / 27.4 MB | 172 ms / 0.43 s / 26.8 MB |
| 1,000,000; 150 ms, 5 MB/s; every cell | 332 ms / 3.02 s / 23.6 MB | 370 ms / 1.99 s / 18.9 MB |

Opening reads the same 0.52 MB either way: the original positions are
computed from the seed, and only the stored column's first chunk is read, with
the file's first request. What opening costs more (15–60 ms) is the reader's
own work, ranking every cell. The obs columns that were sorted by sample
compress to nearly nothing as given and to 0.05–0.7 MB each in priority order.

---

## 3. Layout for the browser

The web app reads the file itself with HTTP range requests (from disk, from
`cellucid serve`, or from any web host): only the bytes a view needs cross the
wire, and every chunk is one request and one decode. These are the writers'
choices, measured with the web app's own reader; a file laid out differently is
still read, only more slowly. Both writers make the same choices for the Zarr
formats (2 and 3); the `.h5ad` rows are the Python writer's alone, since the R
package writes no HDF5.

### Chunks

| Array | Chunk |
|---|---|
| `X/data`, `X/indices` (read one gene's range, or its first values, at a time) | 65,536 values (2^16) |
| every array with one row per cell: obs columns and index, categorical codes, nullable values and masks, the stored outlier quantiles, MuData's masks and cell maps | 65,536 values (2^16) |
| `obsm` arrays (read by rows) | `[rows, n_columns]`, rows = 65,536 / n_columns (at least 1) |
| `X/indptr`, var columns and index, categories, every array of `obsp/connectivities`, `uns` lists (read whole) | 262,144 values (2^18) |
| an image of `uns['spatial']` (read by the part on the screen) | `[256, 256]` of every color |
| dense `X` (read one gene at a time) | `[rows, genes]`: rows up to 262,144, genes as many as keep the chunk at 262,144 values (at least 1) |

An array shorter than its chunk size is one chunk of exactly its length; an
empty array has chunks of 1.

(every-chunk-stored)=
### Every chunk, and the mark that says so

A Zarr store holds every chunk of every array, also one whose values are all
the fill value (a scalar `0` such as `uns['cellucid']['priority']['seed']`, a
run of zeros in a column), and every array says so in its attributes
(`.zattrs` in format 2, `attributes` of its `zarr.json` in format 3):

```json
{"encoding-type": "array", "encoding-version": "0.2.0",
 "cellucid-every-chunk-stored": true}
```

To Zarr, a chunk that is not there is a run of the fill value, and most
writers leave such a chunk out (zarr-python does by default). So by itself a
store cannot say whether a missing chunk is a run of zeros or a file that was
lost: an upload cut short, a file over a host's size limit, a folder copied in
part. With the mark, it is lost:

| | A chunk is not there | An array named in the consolidated metadata has no files |
|---|---|---|
| **array with the mark** | the read is refused, naming the file: `cells.zarr is not whole: 'obs/score/0' is not in it, …`. Once it is there, the next read finds it | the same |
| **array without it** (a store another program wrote) | the fill value, as Zarr's own rule says, but for the few arrays no writer leaves a chunk out of (a matrix's `indices`, names, categories). Of a sparse matrix's `data` it is zeros too, and the page {ref}`says that parts are missing <missing-parts-of-a-matrix>` | a folder or a ZIP is read as what it holds |

- **Who writes it.** `prepare()`, `cellucid_prepare()`, the web app's copies
  and its saves into a folder, and the stores a server presents, on every
  array and scalar with the value `true`. An `.h5ad` has none: HDF5 records
  which chunks it stored, and a file cut short does not open.
- **When.** An array has the mark from the moment it is declared, so a store
  whose writing stopped halfway is refused where it lacks a chunk, never read
  as zeros. The three writers also show a store under its name only once it is
  whole ([Writing](#4-writing)), and the web app writes an array's documents
  after its last chunk.
- **Who reads it.** The web app, for a web folder, a folder of this computer
  and a ZIP alike; the Python package, where its server lays a store out anew
  (zarr-python itself reads a lost chunk as zeros). Every other reader ignores
  an attribute it does not know: `anndata.read_zarr` does not carry it into
  the object.
- **Why each array has its own.** A program that adds an array to the store, or
  writes one again, writes that array's attributes itself. The new array has no
  mark unless its writer gives it one, and what the others say stays true. One
  mark for the whole store would then say more than is so.
- **Changing a marked array's values in place** (`zarr.open(path, "r+")`):
  zarr-python removes a chunk whose values all become the fill value. Open it
  with `config={"write_empty_chunks": True}`, or delete the attribute.
  Otherwise the array is refused as not whole, though it is only zeros.

A web host answers a chunk left out with 404, which the browser also reports as
an error in its console, and leaving it out saves no request, since a reader
asks for it either way.

A store a server presents for data it holds (`serve_anndata`, `show_anndata`,
`cellucid_serve`, `cellucid_view`) is not a file: it holds the same arrays,
uncompressed, chunked alike except an expression matrix's `data` and `indices`,
which it serves in chunks of 262,144 values (2^18): over loopback a request
costs more than a smaller chunk moves, and a viewer reads an
uncompressed chunk in part (a `Range`), so a gene or a subsample's first
entries of one read no more than with smaller chunks.

### Codecs

| Container | Codec |
|---|---|
| `.h5ad` | HDF5 deflate (gzip) level 6 on every chunked array, after HDF5's shuffle filter on every array of values wider than one byte except the expression values; scalars uncompressed, as HDF5 requires (Python writer). |
| Zarr format 2 | `{"id": "zlib", "level": 6}` on every array, `uns` scalars and empty arrays included, after the filter `{"id": "shuffle", "elementsize": <bytes>}` on every array of values wider than one byte except the expression values; fill value 0, `false` or `""` |
| Zarr format 3 | `{"name": "blosc", "configuration": {"typesize": <bytes>, "cname": "zlib", "clevel": 6, "shuffle": "shuffle", "blocksize": 0}}` on every array Zarr format 2 shuffles, `{"name": "gzip", "configuration": {"level": 6}}` on every other array; only codecs of the Zarr v3 specification (and `vlen-utf8` for strings); unsharded |

A gzip chunk (Zarr format 3) starts with the same ten bytes from every writer
on every platform, `1f 8b 08 00 00 00 00 00 00 ff` (RFC 1952: no name,
modification time 0, operating system 255, "unknown"), so a store's bytes do
not depend on the machine that wrote it; only the deflate data after it
follows the zlib that compressed it.

**Shuffle.** A byte shuffle stores the first byte of every value, then every
second byte, and so on, so the similar high bytes of neighboring values
compress together: on the Suo atlas the gene indices of `X` shrank by a third
and the embeddings and graph weights by 7–9%. The expression values (a sparse
`X`'s `data`, a dense `X`) are the exception: real expression values repeat
whole, which deflate finds only unshuffled — shuffled, the gene-major values
of three atlases grew 14–45% as raw counts, after `normalize_total` + `log1p`,
and as proportions alike. Strings and one-byte values (`|b1`, `|i1`) are not
shuffled either.

Zarr format 2 shuffles with numcodecs' `shuffle` filter (a format 2 filter is
any numcodecs codec). Python's zarr and the web app read it; R's anndataR
(1.2.3, through Rarr 2.0.1) does not, and leaves out each array stored so,
with the whole `obs` when one is a column of it. For anndataR, write an
`.h5ad` or Zarr format 3. Zarr format 3 has no shuffle codec of its own:
`numcodecs.shuffle` is outside its specification, so another Zarr
implementation need not read it. A format 3 array is shuffled by the
specification's `blosc` codec instead: Blosc byte-shuffles each block of a
chunk (the whole chunk, or blocks of 1 MiB in a larger one) and stores each
byte plane as a zlib stream at level 6. On the He atlas (71,650 cells) the
format 3 store is 29.00 MB so, against 29.11 MB with `numcodecs.shuffle` and
gzip and 37.62 MB with gzip unshuffled (the gene indices of `X` alone are
64% larger unshuffled).

Browsers inflate deflate, zlib and gzip natively (`DecompressionStream`), the
zlib streams of a Blosc frame included (the web app reads the frame and
un-shuffles in JavaScript); the web app also decodes Blosc's other
compressors, LZ4 and Zstandard in JavaScript, so a file written with those is
read too.

### Consolidated metadata

A Zarr store carries consolidated metadata — `.zmetadata` in format 2, the
`consolidated_metadata` member of the root `zarr.json` in format 3 — so a
reader on a web host learns every array and group with one request; a browser
cannot list a folder. (`cellucid serve` builds it in memory for a store without
it.)

### Where things sit in the file

A single file (`.h5ad`, `.zarr.zip`) is read in ranges, and ranges that lie
close together are fetched as one request. The writers place what is read
together side by side:

- **`.h5ad`: what opening reads first.** Every group and array is declared,
  with its attributes and a first chunk, which places its chunk index, before
  any value is written. So the file's metadata — object headers, attributes,
  chunk indexes — lies together at the start of the file (the rebuilt Suo's —
  5,103 genes, stored outlier quantiles — is 55 KB), and the strings of the
  attributes (every `encoding-type`), which HDF5 keeps in global heap
  collections placed among the values written so far, follow it. Then come the values opening reads —
  `uns` but its stored outlier quantiles, `var`'s index (the gene names),
  `X/indptr` and the labels (`categories`) of every categorical `obs` column —
  then every other value in element order, each array's chunks together, the
  bulk of `X` last. Suo's opening region lies within the first 431 KB: the web app's
  first request of a file is its first 512 KiB, sent with the probe of its
  size, so the file opens one round trip after the link is followed. File
  format 1.10 (`libver`), which HDF5 1.10 and later — h5py, anndata, rhdf5,
  hdf5r, h5wasm — read, keeps a one-chunk array's chunk address in its header
  and indexes a fixed-size array's chunks in one fixed array, so no chunk
  waits for an index read. The file reads the same as one anndata writes
  (anndata 0.8 through 0.12, scanpy, h5py: every element equal, attribute for
  attribute). An `.h5ad` written with HDF5's defaults scatters its metadata in
  2 KiB blocks between the arrays, and opening it waits one round trip per
  level of its tree; one written by anndata keeps the strings of most
  attributes among `obs`.
- **`.zarr.zip`: the chunks first, the metadata last.** Each array's chunks
  follow one another in grid order (`X/data/9` before `X/data/10`), then come
  the metadata documents, the consolidated metadata the very last entry. A
  reader opening an archive reads its end — the central directory — and with
  it the documents that describe the store, so the store opens with that one
  read.

### `.zarr.zip`

The store folder, with the store at the top level of the archive (`X/data/0`,
…, `.zgroup`, `.zmetadata`; no enclosing folder). Every entry is **stored**
(no ZIP compression): the chunks are compressed already, and a stored entry is
read with one range request at its offset.

### Measured choices

Measured on 23 October 2026 on the Suo atlas (561,947 cells × 8,192 genes,
raw counts) and the He atlas (71,650 cells), with
`scripts/benchmark-anndata.mjs` of the web repository — the web app's reader
opening the file, reading every `obs` field, the embeddings, a first and a next
gene, 99 genes at once, 1,000 cells, the neighbor graph and every gene in the
cells of the two largest cell types — from local files and over simulated
links (0, 20, 80 and 150 ms round trips; HTTP/1.1 with six requests at a time,
HTTP/2 with GitHub's 100), and with the reader in a Chromium worker and its
decode pool for local files. Each step was compared with its bound: one round
trip plus the fewest bytes any layout fetched for it over the link's
bandwidth. Choices were made on the worst step against its bound, not on
totals. Suo, before → after:

| | `.h5ad` | `.zarr` folder | `.zarr.zip` |
|---|---|---|---|
| Size | 230.3 → 227.7 MB | 243.4 → 198.1 MB | 243.6 → 198.3 MB |
| Open, 80 ms link | 542 → 246 ms (16 → 5 requests) | 192 → 194 ms | 206 → 127 ms (3 → 2 requests) |
| First / next gene, 80 ms link | 169 / 165 → 85 / 83 ms | 87 / 86 → 86 / 83 ms | 85 / 85 → 86 / 83 ms |
| Every step, HTTP/2, 80 ms, 50 MB/s | 8.9 → 8.3 s; worst step 6.7× → 3.0× its bound | 8.3 → 8.0 s; 2.4× → 2.4× | 9.2 → 8.2 s; 2.5× → 2.1× |
| Every step, HTTP/2, 150 ms, 5 MB/s | 48.5 → 46.9 s; 11.1× → 5.0× | 59.6 → 46.1 s; 2.2× → 2.1× | 59.9 → 46.7 s; 2.5× → 1.5× |
| Every step, HTTP/1.1, 80 ms, 50 MB/s | 9.9 → 9.0 s; 6.7× → 4.4× | 47.3 → 46.8 s; 15.2× → 15.1× | 12.1 → 9.0 s; 4.5× → 4.7× |
| Every step, local file in Chromium | 2.6 → 2.5 s | 2.6 → 2.6 s | 2.7 → 2.7 s |

What each change bought, and what was measured and not chosen:

- **Byte shuffle** (every array but the expression values): the Zarr store
  18.6% smaller; every read of those arrays fetches fewer bytes (the graph
  76.7 → 66.5 MB; on the 5 MB/s link the Zarr total fell 59.6 → 46.1 s).
  Shuffling the expression values too made them 14–45% larger on real data.
- **`.h5ad` metadata at the start** (file format 1.10, opening's values
  written first): opening 16 → 5 requests, 542 →
  246 ms; a gene one round trip instead of two. HDF5's paged file space
  (pages of 64 KiB to 4 MiB) gathered the metadata too but spread each array's
  chunks over pages shared with the others: a whole-matrix read over HTTP/1.1
  took 224 requests instead of 33 (3.3× its bound instead of 1.6×), and the
  file grew 1–21%. HDF5's metadata blocks (`meta_block_size`, 256 KiB)
  gathered it as well, and left their unused part in the file: the smallest
  datasets took 283 KB, and take 34 KB with each index placed as its array is
  declared (22 December 2026).
- **`.h5ad` attributes and opening's values in its first 512 KiB** (every
  element declared before any value is written; the `obs` labels with what
  opening reads), read with the probe of the file's size: the rebuilt Suo's
  (5,103 genes) probe and opening over 80 ms at 50 MB/s 327 → 98 ms (7 requests in three dependent
  waves → the probe and one read, in one round trip), 3.9× → 1.2× its bound
  (one round trip and the 208 KB opening needs); over 20 ms at 100 MB/s 4.4×
  → 1.5×, over 150 ms at 5 MB/s 5.5× → 1.5× (the rest of 512 KiB is read
  with what opening needs). In the app in Chromium the dataset's first
  embedding request comes 0.81 → 0.22 s after the link is followed, and the
  dataset is ready 1.9 → 1.3 s after it.
- **`.zarr.zip` metadata last, chunks in grid order**: opening 3 → 2 requests;
  a whole-matrix read over HTTP/1.1 4 requests instead of 56 (entries had been
  in name order, `0, 1, 10, 100, …`).
- **Alternating the chunks of `X/data` and `X/indices`** (a gene's two ranges
  side by side): 99 genes up to a fifth faster over HTTP/1.1, but reading one
  array alone then fetched the other too — 1,000 cells over HTTP/1.1 read
  113 MB instead of 74 and took 6.3 s instead of 4.9. Not chosen.
- **Chunks of `X`**: 2^16 values (2^14 from 27 October to 23 December 2026).
  A chunk is a file of a `.zarr` folder and a request of a pass over the
  matrix, and an entry of the index of a `.zarr.zip` or an `.h5ad`, which
  opening reads. Measured on Suo (560,646 cells × 1,800 genes, 306 million
  stored values), written with each size from the same data, with the web
  app's reader over loopback and over a simulated link:

  | Suo | 2^14 | 2^15 | 2^16 | 2^17 |
  |---|---|---|---|---|
  | **`.zarr` folder:** the first test of two cell types, in Chromium, loopback (requests) | 29.8 s (37,376) | 21.3 s (18,702) | 16.2 s (9,366) | 13.2 s (4,698) |
  | every gene in a third of the cells, loopback | 14.1 s | 9.5 s | 8.2 s | 7.5 s |
  | the same, 20 ms and 25 MB/s | 21.8 s | 20.5 s | 19.5 s | 17.9 s |
  | a gene of median size, 80 ms and 6.25 MB/s | 127 ms | 122 ms | 128 ms | 142 ms |
  | 99 genes at once, the same link | 4.4 s | 4.7 s | 5.4 s | 6.7 s |
  | the same genes, a 1% subsample | 0.50 s | 0.84 s | 1.51 s | 2.91 s |
  | **`.zarr.zip`:** opening, the same link (bytes) | 1.05 s (2.7 MB) | 0.80 s (1.6 MB) | 0.69 s (1.1 MB) | 0.64 s (0.8 MB) |
  | **`.h5ad`:** opening, the same link (bytes) | 0.43 s (0.7 MB) | 0.34 s (0.6 MB) | 0.24 s (0.5 MB) | 0.24 s (0.5 MB) |

  A host of small files makes the first rows matter more: GitHub Pages answered
  about 416 files a second that its edge had not kept
  ({ref}`measured <github-hosting-speed>`), so a pass over Suo waits at least
  90 s for its 37,000 chunks of 2^14, and 22 s for its 9,300 of 2^16.

  What it costs is a panel of genes read at once in a small or a very sparse
  dataset, or in a subsample, since each gene drags its neighbors' values:
  99 genes of Kanemaru (131,636 cells, about 1,300 values a gene) took 0.29 s
  with 2^14 and 0.68 s with 2^16 over 80 ms and 6.25 MB/s, and one gene 86 and
  98 ms; one gene of Pancreas (3,696 cells) 10 ms more. 2^17 doubles that cost
  again for a fifth off the pass, and 2^15 halves it with twice the files. In a
  `.zarr.zip` or an `.h5ad` a pass gains less (19% and 6% over loopback: neighboring
  chunks are read as one range), and opening, which everyone waits for, gains
  most, so the size is the same in every container. Layers and `raw/X` are written as `X`.
- **Chunks of the per-cell arrays**: 2^16 values (an embedding's rows: 2^16
  over its width), so a subsample — the first rows in priority order — reads
  little beyond its cells: on the file above a 1% subsample's 2-D embedding
  fetched 0.21 MB against 0.84 MB with 2^18, its obs fields 0.05 against
  0.18 MB, its opening 0.70 against 1.20 MB; reading every cell cost the same.
  2^14 halved those bytes again (0.10 MB) for four times the files. Measured
  again with the chunks of `X` on Suo: a 1% subsample opened with 0.21 MB in
  2^16 and 0.36 MB in 2^17, colored by a number in 108 and 131 ms, and read
  every other column in 276 and 295 ms, and its 2-D embedding in 123 and 162 ms
  (80 ms, 6.25 MB/s); reading every cell took the same within 1%. Kept.
- **Codecs**: on shuffled data deflate level 6 was the smallest of everything
  tried — Zstandard (level 3) 3% larger, Blosc-Zstandard 2%, Blosc-LZ4 30% —
  and the others are decoded in JavaScript rather than natively; no read was
  faster. Deflate level 9 made the expression values 6% (everything else
  under 1%) smaller and wrote them twenty times slower; level 4 made the
  expression values 6% larger.
- **Zarr v3**: read exactly as fast as v2 (8.0 against 7.8 s over HTTP/2);
  v2 stays the default because anndata 0.8–0.10 and zarr-python 2 read only
  v2. A sharded v3 store (64 chunks per shard) cut a folder's whole-matrix
  requests over HTTP/1.1 (7.8× instead of 15×) but every first gene of a
  shard waited for the shard's index: 351 ms instead of 87 over HTTP/2.
- **A cell-major copy of `X`** (CSR beside the CSC, for reads by cell): the
  web app reads every cell subset by gene columns, each byte once; a copy
  would add 36% to the file (71 MB on Suo) and spare at most about half of a
  read by cell (a median cell type's rows still touch 43% of the copy's
  chunks at 2^16 values, the largest cell type's 57%, 1,000 random cells
  68%). Not written.
- Kept as they were, measured: consolidated metadata (a folder opens in one
  request for its structure), `float32` embeddings, and the category code
  widths pandas gives (`|i1` for fewer than 127 categories).

What the writer's own passes cost, each measured when the pass was written:

- **Deflate on every core** (by 26 October 2026): deflating the values on the
  calling thread was 93% of `prepare()`'s time on 200,000 cells. An `.h5ad`'s
  chunks are compressed by a pool of threads and stored with HDF5's direct
  chunk write (`_write_chunks_in_parallel`).
- **Text columns to categoricals** (by 26 October 2026): one pass per value in
  Python cost half a second per million cells and text column. pandas now
  finds the candidates, and only the few it flags are checked in Python
  (`_string_column`).
- **The gene-major order of a block** (by 1 November 2026): one stable sort of
  the int64 key `line * extent + position` (`line_order`) gives the order of a
  two-key `lexsort` in a thirtieth of its time, 1.2 s against 44 s for 40M
  values.

---

## 4. Writing

Both writers take the output format as a required argument, with no default,
because each suits a different place and only the caller knows where the file
goes; the output path must end in that format's suffix, and a mismatch is
refused with the path to write instead.

| `format` | Writes | For | Writer |
|---|---|---|---|
| `"zarr"` | a `.zarr` folder of small files | GitHub, a repository or its Pages site (no file over 100 MB, no LFS; HTTP/2) | Python and R |
| `"h5ad"` | one `.h5ad` file | everything else: single-file hosts (Zenodo, Figshare, Hugging Face, S3, a lab server), local files, `cellucid serve`, Jupyter | Python only: the R package writes no HDF5, so it depends on no HDF5 library |
| `"zarr.zip"` | the same Zarr store as one `.zarr.zip` file | wherever an `.h5ad` goes; the R package's single file | Python and R |
| `"h5mu"` | one `.h5mu` file: a Cellucid-ready MuData (§5) | a MuData wherever an `.h5ad` goes | Python only (R writes a MuData as Zarr) |

Both writers take `zarr_format` (2 or 3; 2 by default) for the Zarr formats.
Why each format goes where, with the measurements:
{ref}`which-format`.

In Python, `format=` is a keyword argument (`prepare(path, format="zarr", ...)`);
in R it follows `out_path` (`cellucid_prepare(path, format = "zarr", ...)`) and
is matched as `match.arg()` matches.

The output is written beside its target under a temporary hidden name
(`.<name>.<computer>.<namespace>.<process id>.partial`) and moved into place only once complete, so an
interrupted or failed write never leaves a half-written file where a viewer
would open it. An existing output is replaced only with `force=True` (R:
`force = TRUE`); a folder that is not a Zarr store and a symbolic link are never
replaced.

(anndata-round-trip)=
**What every writer guarantees.** `prepare()`, `cellucid_prepare()`, the
browser copy, a save into the folder, the applies of `cellucid-python` and
`cellucid-r` and the highlighted cells' `.h5ad` are held to one table of cases,
the same file in the three repositories (`anndata_round_trip.json` in the two
packages). A case says what is opened (each format the web app reads), what is
written into it and who reads the result: the web app, anndata, mudata,
zarr-python, scanpy, SingleCellExperiment, Seurat and anndataR. Each element
written must come back equal in values, type and order, and scanpy and Seurat
must run the calls that use it, not only open the file. A computed element, an
input format or a method with no case fails the tests. Where another tool
cannot read what is written (anndataR and the shuffle filter, §3), the table
names the tool, its version and the limit.

(browser-copy-profile)=
### The browser copy

The web app has a third writer: a copy of the dataset it has open as one
`.zarr.zip` (`cellucid/assets/js/data/anndata/write/copy.js`,
`writeAnnDataCopy`), with the state shown written in. The History ⋯ menu's
**Save AnnData with this state…** and the action `history.anndata.save`
(agents, Python's `viewer.history_anndata_save()`, R's
`cellucid_history_anndata_save()`) reach it
({ref}`history-save-anndata`). It reads every format the app opens (each
presented as AnnData), copies every cell whichever cells are open, and
writes a Cellucid-ready AnnData (or a Cellucid-ready MuData, §5, for a
dataset of several modalities) in its layout, keeping the data as the source
stores it:

- **Guaranteed, as on this page:** Zarr format 2 in one stored ZIP (ZIP64
  where a size, an offset or the entry count needs it); the chunks of §3 by
  role; zlib level 6, after the byte shuffle on every array but text,
  one-byte values and the expression values; the consolidated metadata the
  last entry; every expression matrix (`X`, each layer, `raw/X`) gene-major
  (a `csr_matrix` is written as a `csc_matrix`, its rows ascending within
  each gene), with [what its first cells add up to](#cell-totals-spec); `obs`,
  `obsm`, `obsp`, `var`, `varm`, `varp` and `uns` present; `uns['cellucid']` with `schema`, and with `id` and `name` from
  the dataset as it was opened when the file names none; integer `uns`
  scalars `<i8`; a priority order the source verifies kept (its record, the
  position column and the prefix counts, computed from the rows for a
  transposed `X`); element names as stored, never normalized.
- **Kept as in the source, not made to this page:** the cells' order (a file
  not in priority order stays as it is); every value's type and bits (`X`
  stays `float64`, or an integer type, if it was; `float16` stays `float16`;
  the byte order becomes little-endian); every layer, `raw`, every `obsm`
  array and graph, every `uns` element (a record array's text as fixed-width
  Unicode, as anndata writes one to Zarr); the columns' encodings. A dense
  expression matrix too large for one band of 2^18 rows within the browser's
  memory is chunked in bands of fewer rows (still 2^18 values a chunk).
- **Left out, with a note in the copy's result:** an HDF5 attribute that is
  an object reference (an address in the source file), an element of `uns`
  the browser cannot decode, a compound or opaque array (no AnnData Zarr
  holds one); in a MuData, the `<modality>:<key>` columns and arrays the
  viewer shows at the root, which are the modalities' own and are kept under
  `mod/`.

**The state written in** is the apply plan `cellucid-python`'s
{func}`~cellucid.apply_cellucid_session_to_anndata` and `cellucid-r`'s
`cellucid_apply_session()` follow, row for row (pinned by the shared golden
history's `expected.apply.sequence`, rows and `var_columns`, in the three
test suites), applied to the step shown:

- `obs`: obs columns and categories the history renamed, renamed in place.
  A category is named by its label's text, as the viewer shows it and a
  session records it, whether the column holds it as text, a number or a
  flag: the session's `"2"` names an integer category `2`, `true` a boolean
  one (the history model's `x-categoryLabels` holds the rule and its
  examples; the three writers follow it). Two categories whose labels read
  alike are one name, and a relabeled column's categories are written as
  text;
  one column per user-defined field (by its key) and one boolean column per
  highlight group of every page (`cellucid_highlight__<page>__<group>`,
  nullable): the page's name and the group's label, each run of characters
  other than ASCII letters and digits one `_`, a second group of one name
  `_2`. Every writer names a group so -- the cell exports and the pulls of
  both packages too -- and the history model's `x-highlightColumns` holds
  the rule and its examples. A cell the viewer did not open (a subsample's other cells) is
  missing in a field's column and `<NA>` in a highlight's. A column a person
  made is never replaced.
- `var` or `raw/var`: one boolean column `cellucid_gene_set__<name>` per gene
  set written or replaced, on the frame of the gene axis the data mapping
  reads (`var` for `X` or a layer, `raw/var` for the raw matrix, where a
  computed gene column of that matrix goes; in a MuData, the mapping's
  modality's), true on the rows whose gene, as the mapping names genes, the
  set lists (the rule below).
- `uns['<column>_colors']`: each written, renamed or relabeled obs column's
  colors, as Scanpy keeps them -- a field made from highlight pages its
  `palette` (one `#rrggbb` a category, in its order), any other written
  column none, a renamed column's carried along, a merged category its first
  category's ({ref}`apply-column-colors`).
- The computed results the state shows, each element under scanpy's own
  key, on the file's rows ({ref}`by structure <computed-results-in-a-file>`); a result
  whose values are not in this browser is left out, and its row says how to
  get them (a copy computes nothing).
- `uns['cellucid']['computed']`: each computed result written, with its
  recipe, the version of every method behind its values (`code`), the elements of it the file holds and the grouping each element by
  a grouping follows (`follows`). An element by a grouping the file holds
  from an earlier apply or copy, whether or not the state shows its result,
  is taken off when the state changes its grouping column away from the
  categories it was computed on.
- The records of `uns['cellucid']` that name obs columns name a column the
  history renamed by its new name: the launch defaults' `obsKeys`,
  `totalCounts`' `field`, the columns of `outlierQuantiles['fields']` and
  `pulled`, and the keys of `computed`. `history_applied` keeps each apply's
  record as it was written; a later record's `renamed` names a column
  again.
- The records at the root of `uns` that name a column the history
  renamed name it by its new name, the file's own among them: a Marker genes
  record's and an enrichment's `params['groupby']`, a dendrogram's `groupby` and its key
  (`dendrogram_<column>`), PAGA's `groups` and `<column>_sizes`, an embedding
  density's `covariate`, the doublet scores' `batched_by`. A record is known
  by what it holds, not by its key; one of any other structure is left as it
  is, and the row's note says so. An enrichment of gene programs names the
  columns of a table of `obsm` in its `group`s: a program the history renamed
  is renamed there too.
- `uns['rank_genes_groups']` (then `rank_genes_groups_2`, …): each Marker
  genes result the state shows, as scanpy keeps it
  ({ref}`Marker genes results in a file <marker-genes-in-a-file>`); `uns['enrichment']` (then
  `enrichment_2`, …): each Enrichment result it shows
  ({ref}`Enrichment results in a file <enrichment-in-a-file>`); and `uns['cellucid']['analyses']`, a
  record of each.
- `uns['cellucid']['gene_sets']`: each gene set, by name (`origin`
  `session`, `pulled_from` `viewer`).
- `uns['cellucid']['history_applied']`: one record appended, `package`
  `web`, its `session_sha256` that of the "Current state" session file
  of the state saved; none when nothing new is written.
- Never written: `obs['cellucid_original_position']`. A change that would
  write, rename or replace it is refused (the rows' original positions in a
  file stored in priority order), as `uns['cellucid']['priority']` is.

(in-place-saves)=
### Saving into the folder

The same **Save AnnData with this state…** (`history.anndata.save` with
`in_place`) can add the state shown to the AnnData or MuData Zarr folder the
dataset was opened from, instead of writing a copy, where the browser can
write into a folder of this computer (Chrome and Edge; elsewhere the copy is
saved). It writes `cellucid/assets/js/data/anndata/write/in-place.js`'s way,
into the folder as it is:

- **What it writes** is what the copy's state written in is (above), each
  element as the copy writes it, but for a change to an element the folder
  holds of its own: a renamed column, a relabeled or merged category of one,
  colors over its own `uns['<column>_colors']`. Those are never written into
  it; its question lists them, and a copy makes them. Nothing the folder
  holds of its own is rewritten or removed.
- **Its format** is the folder's: Zarr format 2 or 3 (format 3 with the
  codecs of §3, unsharded beside the folder's own arrays, sharded or not),
  with consolidated metadata only where the folder has it, its keys in path
  order. Its elements are chunked as §3 says by role.
- **Its marks.** Each element it writes carries the attribute
  `cellucid-in-place` (`.zattrs` in format 2, the node's `attributes` in
  format 3; anndata ignores an attribute it does not know), and is listed in
  `uns['cellucid']['in_place']` (§2) with the same id. Its arrays have the mark
  of {ref}`every chunk stored <every-chunk-stored>` as a copy's have, and an array of the
  folder's own keeps what it says. A later save replaces
  an element, or removes one the state no longer holds, only where both name
  it alike.
- **Its order.** No element is staged and no folder is moved: each new
  element is written under its final name (its chunks, then its documents,
  innermost first), then each frame's `column-order`, then the consolidated
  metadata, written beside its name and moved over it: the commit. A save
  that only adds, stopped anywhere, leaves the folder as anndata read it
  before; one that replaces leaves each element whole or absent. The
  journal `.cellucid-in-place.json` at the store's root (a dot-file, which
  no Zarr reader takes for a node) lets the next save finish an interrupted
  one where the folder is as that save left it (a folder another program
  changed since is refused, and the failure offers to remove the journal, so
  the next save writes into the folder as it is);
  while it is there the Save dialog says so, and the folder is read as it
  is.
- **Records.** `uns['cellucid']`'s `computed`, `analyses`, `gene_sets` and
  `history_applied` are rewritten whole as the copy writes them; an element
  an earlier save wrote that the folder no longer holds (a save that replaced
  it, stopped once it had hidden it) leaves its `computed` entry.

The Python package and `cellucid-r` write a whole copy (apply, then
`write_zarr` or `cellucid_prepare()`): their apply drops `in_place` from the
object it writes.

(computed-results-in-a-file)=
**Computed results** are written by structure, never by method: the three
writers read one table (`computed_structures.json`, the web app's
`app/compute/structures.js`, schema 5) that says where each kind of computed
element is (its slot, the form it takes there, and its axis), how it is
encoded, what a cell outside the cells it was computed on holds, what a gene
the method did not use holds, whether its values follow the categories of
a grouping (`follows`), where it is kept in a Seurat, SingleCellExperiment or
SummarizedExperiment object (`r`) and the scanpy and Seurat calls that read it
(`consumers`). Its `groupings` say which records of `uns` name an obs
column, and so follow a rename.

| Structure | Where | Stored as | A cell outside the cells computed on, or a gene not used |
|---|---|---|---|
| `obs.labels` | `obs[key]` | a categorical column (codes at the narrowest signed width, text categories) | no category (code -1) |
| `obs.numbers` | `obs[key]` | a numeric column, in the dtype scanpy writes the key in (`float32` for a score, a layout's quality, a purity, a LISI) | NaN |
| `obs.counts` | `obs[key]` | an `int32` column (`n_genes_by_counts`) | a masked value: `nullable-integer` when some cells are outside |
| `obs.flags` | `obs[key]` | a boolean column (`outlier`, `predicted_doublet`, `<labels>_vs_<reference>_agreement`, `<condition>_enrichment_significant`) | a masked value: `nullable-boolean` when some cells are outside or have no value |
| `var.numbers` | `var[key]` | a numeric column, one value every gene of the axis | NaN for a statistic not defined for a gene |
| `var.ranking` | `var[key]` | a numeric column by which the genes rank, the highest first (`moranI`) | NaN for a gene not ranked |
| `var.selection` | `var[key]` | a boolean column (`highly_variable`) | every gene holds a value |
| `var.flags` | `var[key]` | a boolean column (`highly_variable_intersection`) | every gene holds a value |
| `obsm.embedding` | `obsm[key]` | a dense `float32` array, one row a cell | a row of NaN |
| `obsm.latent` | `obsm[key]` | a dense `float32` array, one row a cell (`X_pca`) | a row of NaN |
| `varm.loadings` | `varm[key]` | a dense `float32` array, one row a gene (`PCs`); written only with its `obsm.latent` | 0 for a gene the method did not use |
| `obsp.connectivities`, `obsp.distances` | `obsp[key]` | a `csr_matrix`, cells by cells, `float32` values | an empty row and an empty column |
| `obsp.adjacency` | `obsp[key]` | a `csr_matrix`, cells by cells, `float32` values: which cells of a tissue lie beside which (`spatial_connectivities`), never taken as the neighbor graph | an empty row and an empty column |
| `uns.record` | `uns[key]` | a mapping of text, numbers, booleans, arrays and mappings, as scanpy writes its own (`uns['neighbors']`, `uns['umap']`, `uns['leiden']`, `uns['hvg']`, `uns['outlier_thresholds']`; reference mapping's `uns['ingest']`, with its two density grids as arrays of two dimensions) | none: it holds no value a cell |
| `uns.decomposition` | `uns[key]` | a mapping as scanpy writes `uns['pca']` (`variance`, `variance_ratio`, `params`), and for PCA `mean` (when centred) and `std` (when scaled), which scanpy's record does not keep: each gene's mean the values were centred by and the divisor they were scaled by, `float32`, one a gene of the axis, NaN outside the selection; written only with its `obsm.latent` | none: it holds no value a cell |
| `obsm.components` | `obsm[key]` | a dense `float32` array of eigenvectors, one row a cell (`X_diffmap`, `DM_EigenVectors`) | a row of NaN |
| `obsm.space` | `obsm[key]` | a dense `float32` array, one row a cell (`DM_EigenVectors_multiscaled`) | a row of NaN |
| `obsm.table` | `obsm[key]` | a data frame of named `float32` columns, indexed by `obs_names` (`palantir_fate_probabilities`, a column a fate) | a row of NaN |
| `varm.table` | `varm[key]` | a data frame of named `float32` columns, indexed by `var_names` (`gene_trends_<lineage>`, a column a bin named by its centre on the pseudotime; `decontX_ratio`, a column a sample's cluster) | NaN for a gene the method did not follow |
| `layers.corrected` | `layers[key]` | the counts it is made of without their ambient RNA (`decontXcounts`), a `float32` matrix with the entries and the layout of that matrix (`X` or a layer); written only where the object holds those counts. Its cells' totals are `obs[<key>_total]`, an `obs.numbers` | the count as it is |
| `layers.normalized` | `layers[key]` of the protein modality | the counts it is made of normalized by dsb (`dsb`), a dense `float32` matrix: `(ln(count + 10) − mean) / sd − slope · noise`, of `var[dsb_mean]`, `var[dsb_sd]`, `var[dsb_slope]` (`var.numbers`) and `obs[dsb_noise]` (`obs.numbers`); written only where the object holds those counts | none (NaN) |
| `uns.eigenvalues` | `uns[key]` | an array of numbers (`diffmap_evals`, `DM_EigenValues`); written only with its `obsm.components` | none: it holds no value a cell |
| `uns.cell` | `uns[key]` | one cell as its row on the object, counted from 0, a whole number (`iroot`, scanpy's value) | none |
| `uns.cells` | `uns[key]` | cells as the object's names of them, an array of text (`palantir_waypoints`, `<condition>_enrichment_index`) | none |
| `uns.table` | `uns[key]` | a data frame of rows of its own, its index their count from 0: columns of text, of the categories of its grouping as text, and of numbers (`liana_res`); follows its grouping, whose categories its text names | none |
| `uns.abstraction` | `uns[key]` | a mapping as `sc.tl.paga` writes `uns['paga']` (`connectivities`, `connectivities_tree`, `groups`, `pos`); follows its grouping | none |
| `uns.sizes` | `uns[key]` | an array of each group's cells (`<groups>_sizes`); follows its grouping | none |
| `uns.hierarchy` | `uns[key]` | a mapping as `sc.tl.dendrogram` writes `uns['dendrogram_<groupby>']` (`linkage`, `groupby`, `use_rep`, `cor_method`, `linkage_method`, `categories_ordered`, `categories_idx_ordered`, `dendrogram_info`, `correlation_matrix`); follows its grouping | none |
| `uns.pairs` | `uns[key]` | a mapping of square arrays, one row and one column each category (`<groupby>_nhood_enrichment`: squidpy's `zscore` and `count`, and `mean`, `sd`, `log2`), and `cells`, one number each; follows its grouping | none |

An element of the cells holds a value for each cell of the file, the cells
it was computed on from the result and the others as the last column says;
an element of the genes holds a value for every gene of its axis. A result
computed on a modality of a MuData is that modality's own: written into
`mod/<name>` (its `obs`, `var`, `obsm`, `varm`, `uns`), on the modality's own
rows. One computed on the genes of `raw.X` is written in `raw/var` and
`raw/varm`. An element written only with another (`with`: PCA's loadings and
record with its `X_pca`, a diffusion map's eigenvalues with its eigenvectors)
is left out when that one is, and a key the file holds that differs from a
computed key only in letter case or Unicode form is never written over. An
element by the categories of a labeling (`follows`: `uns['paga']`,
`uns['<groups>_sizes']`, a table that names them) is written only where that column, as the apply
leaves the object, holds those categories in order (a category the session
renamed counting as itself, whichever apply of the session renamed it); otherwise it is not applied, with why. A table names each category
as the column does once the apply is made, one the object holds from an earlier
apply too: `uns['cellucid']['computed']` keeps with it, in its `follows`, the
`columns` that name them. A session's
computed element of that kind carries `labeling: {key, categories}` in its
`literals`. A session names a cell by its original position; the writers
place it as the object's row (`uns.cell`) or name (`uns.cells`).

The R package writes each element to its home in the R object (the table's `r`:
a record to `misc` or `metadata(x)`, PCA's loadings to the reduction's
`feature.loadings` or the reducedDim's `rotation`, a gene table to `misc` or a
matrix column of `rowData`;
{doc}`the whole list <../../r_package/d_viewing_loading/06_hooks_selection_and_sessions>`),
and the web app reads an `.rds` back from the same homes, so each element is
presented under the AnnData key it was written from.

The keys are scanpy's (`leiden`, `leiden_R`, `X_umap`, `connectivities`,
`distances`, `neighbors`, `total_counts`, `highly_variable`, `X_pca`, `PCs`,
`pca`, `X_diffmap`, `diffmap_evals`, `dpt_pseudotime`, `iroot`, `paga`,
`dendrogram_<groupby>`, `S_score`, `G2M_score`, `phase`, `doublet_score`,
`predicted_doublet`, `scrublet`) and Palantir's (`DM_EigenVectors`,
`DM_EigenVectors_multiscaled`, `DM_EigenValues`, `palantir_pseudotime`,
`palantir_entropy`, `palantir_fate_probabilities`, `palantir_waypoints`,
`gene_trends_<lineage>`), so scanpy, scVelo, CellRank and Palantir read the
result where they expect it; ambient RNA's column and clusters are decontX's
(`decontX_contamination`, `decontX_clusters`), and the hashtag samples Seurat's
(`hash.ID`, `HTO_classification`, `HTO_classification.global`, `HTO_margin`). Size factors, which `sc.pp.normalize_total` keeps
under any `key_added`, are `size_factor`. Where no package writes a key, the key names
what the result is of, as scanpy names what is of a basis: `<basis>_quality`
(`umap_quality` of `X_umap`), `phase_agreement`, `<labels>_purity`, `<labels>_propagated`,
`<labels>_vs_<reference>_agreement`, `<field>_lisi`,
`<condition>_enrichment_logfc` ({doc}`Compute <../../web_app/h_analysis/14_compute_methods>`). A key the
file already holds is never taken: a result computed on a file that stores
`leiden` is `leiden_2`, and every key of a result of scanpy's fixed columns
takes the number together (`total_counts_2`, `n_genes_by_counts_2`, …). A key that Cellucid did not write
is never replaced by an apply; one an earlier apply wrote from another
result, or from the same one by another version of a method, is replaced only
with `overwrite`; one the data holds from the same
result by the same version already is left as it is (`unchanged`). The browser's copy plans the
same way: a person's **Save AnnData with this state…** replaces what an
earlier apply or copy wrote (what is shown is what is saved), and
`history.anndata.save` takes `overwrite` as the packages do. Opened again,
a file holds what an apply or a copy wrote of a result as that result's (its
`uns['cellucid']['computed']` entry): a result the session makes again under
that key is shown in its place, never under a new number. What the file
holds of its own -- `prepare()`'s `obs['total_counts']` among it -- no
result is shown over, so a run that would write it takes the next number. A
computed column renamed, relabeled or recolored in the session is written
with those changes, as a stored column is.

(marker-genes-in-a-file)=
**Marker genes results** are written as scanpy keeps one, by the three
writers alike: `uns['rank_genes_groups']`, the next `rank_genes_groups_2`, …,
the first such key the file does not hold of its own (letter case folded).
It is the record `sc.tl.rank_genes_groups(..., pts=True)` writes, read by
`sc.get.rank_genes_groups_df` and `sc.pl.rank_genes_groups`: `params`
(`groupby`, `reference`, `method` and `corr_method` in scanpy's words,
`use_raw`, `layer` when the result read one; for Wilcoxon also
`cellucid_pvals`, the convention its p-values and scores follow (`normal`, the
default, `normal_tie` or `exact`), and `tie_correct`, whether ties count in the
scores: false for `normal` alone); `names`, `scores`,
`logfoldchanges`, `pvals` and `pvals_adj` as record arrays (`encoding-type`
`rec-array`; one field a tested group, one row a gene, a group's tested genes
by score, best first, then its untested genes with NaN; `names` fixed-width
text `<U<n>`, `scores` and `logfoldchanges` `float32`, the p-values
`float64`); and `pts` and `pts_rest` as data frames of the genes by the
groups. Both are left out, as scanpy leaves them out without `pts=True`, where a
group cannot be a column's name in a file (`NK/T`, or two groups that differ only
in letter case), and by `cellucid-r` where the result names a gene twice (an R data
frame's row names name each gene once); the row's note says which. The R package writes the same record into `misc` / `metadata()`, its
record arrays as data frames. A copy of a copy writes it again unchanged.

`params` stays what scanpy writes, and scanpy has no word there for the values
it was given. A test of counts reads them normalized, then log1p, so the
matrix in the file is not what was tested: each result written is recorded in
`uns['cellucid']['analyses']` with the matrix and the values it read
(`provenance`, above), and its row's note says them ("Tested on X normalized
to 10,000, then log1p."). Two lines make those values, and scanpy's test of
them gives the record again: its scores (to the rounding of 32-bit values), its
ranking and its p-values. The example repeats a Wilcoxon result of `X` whose
`cellucid_pvals` is `normal` or `normal_tie` (a t-test's `params` hold no
`tie_correct`: leave that argument out). It does not repeat an `exact` one:
scanpy has no exact test, and gives other scores, p-values and ranks on the same
values. There the p-values are the exact test's and the scores the z of them.

```python
tested = cellucid.analyses_applied(adata)[0]["provenance"]["values"]
params = adata.uns["rank_genes_groups"]["params"]

again = adata.copy()
sc.pp.normalize_total(again, target_sum=tested["target"]["sum"])  # layer=... for a layer
sc.pp.log1p(again)
sc.tl.rank_genes_groups(again, params["groupby"], reference=params["reference"],
                        method=params["method"], tie_correct=params["tie_correct"], use_raw=False)
```

Where `tested["totals"]` names an obs column, the cells were scaled by its
totals (a total over more genes than the matrix holds, for example), which
`normalize_total` cannot be told: this line takes its place.

```python
again.X = scipy.sparse.diags(tested["target"]["sum"] / adata.obs[tested["totals"]].to_numpy()) @ adata.X
```

(enrichment-in-a-file)=
**Enrichment results** are written by the three writers alike:
`uns['enrichment']`, the next `enrichment_2`, …, the first such key the file
does not hold of its own. scanpy has no record of one, so this is Cellucid's
own, in types every reader of an AnnData has:

| Part | Holds |
|---|---|
| `params` | `method` (`gsea`, `ora` or `ulm`), `source`, what it read (`markers`, `differential` or `programs`), with that result's obs column (`groupby`), its contrast (`contrast`, as text: `T cells vs B cells`) or the programs' key in `obsm` (`programs`: `X_cnmf`), and the options that decided the numbers: `rank_by`, `weight`, `first_draws`, `sample_size` and `seed` of a GSEA; `direction` and `background` of a gene list, with the filters its genes passed (`max_adj_p`, `min_log2fc`, `min_pct`, `max_pct_ref`; of a program, how many of its genes: `top_genes`); `min_size` and `max_size`, or `min_targets` of `ulm` |
| `gene_sets`, or `network` for `ulm` | the library file: `name`, `sha256`, and of a file of the reference library `entry`, `version`, `license`, `license_url`, `source` and `citation`; and how many of its `genes` the data have (`genes_found`, and of those by an Ensembl identifier, by another name, ignoring case), with those they do not (`missing_genes`) |
| `table` | a data frame, a row a group and set: `group` (of gene programs, the name of the program's column in `obsm`); `set`; the method's numbers; and `genes`, those that make it, `;` apart, by their `var` index names: a ranking's leading edge, the listed genes in the set, or the targets that pull a score its way |

The numbers are the columns of the viewer's CSV: `size`, `es`, `nes`, `pval`,
`padj` and `log2err` (`gsea`, with fgsea's meanings); `size`, `overlap`,
`fold_enrichment`, `pval` and `padj` (`ora`); `size`, `score`, `pval` and `padj`
(`ulm`). A group's sets stand strongest first, and a number there is none of (a
set too few draws reached has no `nes`) is NaN. The R package writes the same
record into `misc` / `metadata()`. The names are one table the three writers
read (`enrichment_record.json`).

The gene-set columns follow one rule in the three apply writers: the name is
`cellucid_gene_set__` and the set's name with each run of characters other
than ASCII letters and digits made one `_`, trimmed (`gene_set` when nothing
is left), `_2`, `_3` on clashes, given over every set of the step in order.
A gene the dataset does not have is left out (with a warning, or a left-out
line in the browser). The columns go to the gene axis of the matrix the
step's data mapping reads: `var` for `X` or a layer, `raw.var` for the raw
matrix (whose genes can be more than `var`'s). A mapping reading no
expression gets no columns (the sets stay in `uns`), and so does an object
without that frame: an R object has no raw matrix, so `cellucid-r` keeps the
sets of a step that reads `raw` in its record only and says so. A set an
earlier apply wrote and that is replaced (`overwrite`) has its column
replaced in place; a column of that name beside a set no apply wrote is the
dataset's own and is never replaced. A set the step no longer holds gets no row: its record and column
stay.

Every name a change makes a path follows the element-name rule of §1 (the
web app's `write/names.js` is the same rule as `require_element_key`), and
every change is checked before a byte is written. A gene set whose name holds
`/` is therefore refused by all three writers; a path-safe form for such
names is not decided yet. The copy is deterministic: the same source and
changes give the same bytes. Its memory, measurements and tests:
{doc}`../../web_app/p_developer_docs/25_decisions_exports`.

(cellucid-ready-mudata)=
## 5. Cellucid-ready MuData

Several feature spaces over the same cells -- RNA and surface proteins
(CITE-seq), RNA and chromatin (multiome) -- are one **Cellucid-ready
MuData**: a standard MuData (the [MuData on-disk
specification](https://github.com/scverse/mudata/blob/main/docs/io/spec.md)) that
`mudata.read_h5mu` / `mudata.read_zarr` read, whose modalities are each a
Cellucid-ready AnnData. {func}`~cellucid.prepare` writes one from a MuData
(`data=mdata`) as an `.h5mu` file (`format="h5mu"`), a MuData Zarr folder
(`"zarr"`) or that folder zipped (`"zarr.zip"`); `cellucid_prepare()` in R
writes the Zarr forms from a multi-assay object
({ref}`its layout <r-cellucid-ready-mudata>`). The web app reads all three.

| Element | Contract |
|---|---|
| root attributes | `encoding-type` `MuData`, `encoding-version` `0.1.0`, `axis` `0`: the modalities share the cells. A MuData whose modalities share features (`axis` 1 or -1) is not a Cellucid-ready MuData. |
| `.h5mu` user block | 512 bytes before the HDF5 signature, starting `MuData (format-version=0.1.0;creator=cellucid;...)` as mudata writes it. |
| `obs` | The cells, one row each, unique names: the global `obs`. A column mudata copies from a modality (`<name>:<column>`) is not stored again; the viewer shows each modality's own columns under that name, missing where the modality did not measure the cell. |
| `obsm` | The shared embeddings and vector fields, laid out as an AnnData's (§1); and mudata's per-modality masks: `obsm/<name>`, boolean `(n_cells, 1)`, which cells the modality measured (the viewer shows them as `<name>:measured`). So no embedding may have a modality's name. A MuData may hold no embedding, at the root or in any modality: the masks are then all its `obsm` holds, and the viewer opens it with nothing drawn (§1). |
| `obsp/connectivities` | The shared neighbor graph, with its record `uns['neighbors']`, as in an AnnData (§1). |
| `uns['title']`, `uns['cellucid']` | At the root only, as in an AnnData (§2); `defaults` may name the `modality` the viewer opens on. |
| `uns['<column>_colors']` | The global obs columns' colors at the root, a modality's own columns' in `mod/<name>/uns` (where Scanpy run on the modality keeps them; the viewer reads `<name>:<column>`'s there), as in an AnnData (§1). |
| `var` | Every modality's feature names, in `mod-order`: mudata's global `var` (index only). |
| `varm`, `varp` | Present and empty. |
| `obsmap/<name>`, `varmap/<name>` | For every modality: `uint32`, one entry per global cell (feature), the 1-based row of the modality that holds it, `0` where the modality has none. |
| `mod` | The attribute `mod-order` lists the modalities; each `mod/<name>` is a Cellucid-ready AnnData (§1, §3) without `uns['cellucid']` and `uns['title']`: gene-major `X` (required), its `var` and `obs` (with its columns' colors in its `uns`), its own embeddings in `obsm` (shown as `<name>:<key>`) and `obsp/connectivities` (with its record, `uns['neighbors']` in the modality's `uns`, §1). |

Modality names follow the element-name rule of §1. Cell names are unique
across the MuData and within every modality: MuData places a modality's cells
among the global ones by name. A modality has at least one cell and one
feature. The launch defaults are checked against what the viewer shows: the
cells' `obs` (with every modality's columns), `obsm` (with every modality's
arrays, `<name>:<key>`), and the `var` of the modality it opens on;
`latentKey` names a root embedding or that of a modality that measured every
cell.

One modality written alone (`modalities=["rna"]`) is no MuData but an AnnData
(§1), whose one `obs` holds the global columns and then the modality's own:
each under its own name, or, where a global column has that name (letter case
aside), as `<name>_<column>`, the viewer's `<name>:<column>` with the
character §1 allows in no name replaced ({ref}`the names <one-modality-obs-names>`).
An `obsm` array of a name the root has is `X_<name>_<basis>`. Its
`uns['cellucid']` is the MuData's, by the names of this file and with no
`modality`.

`prepare()` writes the modalities one after the other and converts each
modality's matrix only while it is written, so its memory beyond the MuData
itself is one modality's converted matrix.

A MuData is held to the same table of cases as an AnnData (§4), each
modality's elements read back in that modality.

## Next

- {doc}`12_prepare_from_anndata_or_mudata`
- {doc}`01_prepare_overview`
- {doc}`10_performance_and_storage`
