# Embeddings and coordinates

**Audience:** everyone
**Time:** 10 minutes
**Goal:** pass embeddings correctly and choose what the viewer shows first.

## What to pass

`embeddings` is a **named list**; each name is an `obsm` key and each value has
one row per cell:

```r
embeddings = list(
  X_umap = umap,        # cells x 2
  X_umap_3d = umap3,    # cells x 3
  X_pca = pca           # cells x 50
)
```

Each value may be a numeric matrix, a numeric `data.frame`, a `Matrix` matrix,
or a plain numeric vector (one column). All must have the same number of rows;
that number is the cell count of the whole store. None is required: without
`embeddings` (and with an object that holds no reduction) the store is written
with an empty `obsm`, the cells counted from `obs`, `gene_expression` or the
object, and the viewer opens it with nothing drawn and computes one on
request. `latent_key` and `embedding_defaults` are then refused
(`latent_key names an embedding, and there is none.`).

## How they are stored

Each embedding is stored **whole**, as `obsm[<name>]`:

- every column, not only the first two or three;
- as float32, at its own coordinates (nothing is centered or scaled);
- in chunks of whole rows, every column in each chunk
  ({doc}`09_cellucid_ready_anndata_specification`).

The viewer chooses which columns to plot and, unless told otherwise, scales
them to its view. A 50-column PCA is therefore one array, from which the viewer
can show columns 1-2 in 2D or 1-3 in 3D, and which can also serve as the latent
space for outlier quantiles.

Values must be within the float32 range ({doc}`02_input_requirements_global`).
A row holding `NA`/`NaN` (or an infinity) is a cell the embedding does not
place (one computed on some of the cells): it is written as given, the viewer
leaves it out of that embedding's views and says how many cells it leaves out,
and every other view and analysis keeps it; in the latent space it gets no
outlier quantile. At least one cell must have finite coordinates. A reduction or
reducedDim of an object that has rows for some of the cells is written the same way,
its rows matched by the cells' names. Names follow the path rules on the same page.

## What the viewer shows first

Without launch defaults the viewer shows a UMAP under its conventional name:
`X_umap_1d`/`X_umap_2d`/`X_umap_3d`, else the first 1- to 3-column one of
`X_umap` (an object's reduction or reducedDim `umap` or `UMAP`), `X_UMAP` (the
same name in capitals, given as `embeddings`), `X_wnn.umap` and `X_ref.umap`. An
object's reductions and reducedDims become `X_<name>` with the name's case kept,
but for scater's `PCA`, `UMAP`, `TSNE` and `DiffusionMap`, which become `X_pca`,
`X_umap`, `X_tsne` and `X_diffmap`, and a name
that is already `X_<name>` (zellkonverter's), which stays itself. Without one of those, it picks an
embedding for each view dimension itself, by name, and says so: a UMAP before a
t-SNE before other layouts, and PCA, scVI, Harmony or other latent-space names
last. To decide yourself, use `embedding_defaults`:

```r
# The 2D view shows X_umap (its first two columns).
embedding_defaults = c("2d" = "X_umap")

# The 3D view shows columns 1, 2 and 3 of X_pca.
embedding_defaults = list(
  "2d" = "X_umap",
  "3d" = list(key = "X_pca", columns = 1:3)
)
```

- The names are `"1d"`, `"2d"`, and `"3d"`, each at most once.
- A value is an `embeddings` name, plotted by its first columns; it needs at
  least as many columns as the dimension.
- Or `list(key = , columns = )`: exactly as many distinct, whole, 1-based
  column numbers as the dimension. They are stored 0-based, as AnnData indexes
  them (`columns = 1:3` is stored as `[0, 1, 2]`).

These are stored in `uns['cellucid']['defaults']` as `embedding1d`,
`embedding2d`, and `embedding3d`.

## Related launch defaults

- `latent_key = "X_pca"`: the latent space the viewer's outlier filter
  measures in (`defaults['latentKey']`), such as PCA or scVI, never a 2D/3D
  layout. It must be one of the `embeddings`. The outlier quantiles of every
  categorical obs column (each cell's distance to its category's center, as
  the share of its category at that distance or closer) are computed here and
  stored in `uns['cellucid']['outlierQuantiles']`
  ({doc}`09_cellucid_ready_anndata_specification`), so the viewer filters outliers at
  once instead of reading the whole latent space to compute them.
- `normalize_embeddings = FALSE`: show embeddings at their own coordinates
  instead of scaled to the view (`defaults['normalizeEmbeddings']`).
- `centroid_min_points`: the fewest cells a category needs to get outlier
  quantiles (10 when not set).

Every default is optional and stored only when set. In the viewer, all of them
can be changed under **Session › Data mapping**
({doc}`../../web_app/b_data_loading/13_data_mapping`).

## Common mistakes

- **A matrix with a different number of rows** than the others:
  `All embeddings must have one row per cell: 'X_umap' has 3 rows and 'X_b' has 2.`
- **No cell with finite coordinates**: `Embedding 'X_umap': every cell's values
  are missing (NaN or infinite).` A row of `NA` alone is a cell the embedding
  does not place, not a mistake.
- **A default the embedding cannot fill**:
  `embedding_defaults[["3d"]] names 'X_umap', which has 2 columns; a 3d view needs 3.`

## Next

- {doc}`04_obs_cell_metadata`
- {doc}`08_vector_fields_velocity_displacement`
- The same topic for Python, `cellucid.prepare()`: {doc}`../../python_package/c_data_preparation_api/03_embeddings_and_coordinates`
