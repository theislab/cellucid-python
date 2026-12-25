# Data preparation (`prepare`)

```{eval-rst}
.. currentmodule:: cellucid
```

This page documents {func}`~cellucid.prepare`, which writes a **Cellucid-ready
AnnData**, and {func}`~cellucid.restore_original_order`, which reads one back
in its cells' original order. A Cellucid-ready AnnData is one standard AnnData (`.h5ad`, `.zarr` folder, or `.zarr.zip`)
laid out for the web app's range reads and naming itself in `uns['cellucid']`.
Given a MuData it writes a **Cellucid-ready MuData** (`.h5mu`, or MuData Zarr
as a folder or `.zarr.zip`): each modality a Cellucid-ready AnnData.
The result can be:
- opened in the web app (**Open…**, or the **Link or server** bar once hosted),
- served with `cellucid serve <file>`,
- embedded in notebooks with {func}`~cellucid.show_anndata`,
- read by any AnnData tool (`anndata.read_h5ad`, `anndata.read_zarr`).

Long-form walkthroughs: {doc}`../../c_data_preparation_api/index`. The written
contract: {doc}`../../c_data_preparation_api/09_cellucid_ready_anndata_specification`.

---

## Fast path (copy/paste)

```python
from cellucid import prepare

# Everything the AnnData holds (obs with its colors, X with var, obsm, obsp['connectivities']):
path = prepare("my_study.h5ad", format="h5ad", data=adata, dataset_id="my-study-v1", dataset_name="My study")

# The same, component by component; an argument given with data= replaces that component.
path = prepare(
    "my_study.h5ad",
    format="h5ad",
    force=True,
    embeddings={"X_umap": adata.obsm["X_umap"], "X_pca": adata.obsm["X_pca"]},
    dataset_id="my-study-v1",
    dataset_name="My study",
    obs=adata.obs,
    obs_colors={column: adata.uns[f"{column}_colors"] for column in adata.obs if f"{column}_colors" in adata.uns},
    var=adata.var,
    gene_expression=adata.X,
    connectivities=adata.obsp["connectivities"],
    latent_key="X_pca",
)
```

`prepare()` returns the {class}`pathlib.Path` it wrote.

---

## Signature

```text
prepare(
    out_path,
    *,
    format,
    data=None,
    embeddings=None,
    dataset_id=None,
    dataset_name=None,
    obs=None,
    obs_colors=None,
    var=None,
    gene_expression=None,
    layers=None,
    connectivities=None,
    neighbors=None,
    spatial=None,
    fullres_images=False,
    vector_fields=None,
    modalities=None,
    gene_identifiers=None,
    total_counts=None,
    total_counts_over=None,
    dataset_description=None,
    citation_text=None,
    citation_url=None,
    source_name=None,
    source_url=None,
    embedding_defaults=None,
    latent_key=None,
    obs_keys=None,
    var_gene_id_column=None,
    vector_field_default=None,
    normalize_embeddings=None,
    centroid_min_points=None,
    modality=None,
    priority_seed=0,
    zarr_format=None,
    force=False,
) -> Path
```

Every argument after `out_path` is keyword-only. `format` is required and
has no default. `embeddings`, `dataset_id` and `dataset_name` are required
unless `data` holds them (`obsm`, `uns['cellucid']['id']`, `['name']`). The R package's `cellucid_prepare()` takes the same arguments
and writes the same Zarr layout (`format = "zarr"` or `"zarr.zip"`; R writes no
`.h5ad` or `.h5mu`, so a MuData from R is always MuData Zarr).

### Which `format`?

| `format` | Writes | Choose it for |
|---|---|---|
| `"zarr"` | a `.zarr` folder of small files | GitHub: no file over 100 MB, no LFS, many small files at once over HTTP/2 |
| `"h5ad"` | one `.h5ad` file | everything else: single-file hosts (Zenodo, Figshare, Hugging Face, S3, a lab server), local files, `cellucid serve` and Jupyter |
| `"zarr.zip"` | the Zarr store in one `.zarr.zip` file | wherever an `.h5ad` goes, as Zarr |
| `"h5mu"` | one `.h5mu` file (a MuData only) | a MuData wherever an `.h5ad` goes; `"zarr"` and `"zarr.zip"` write a MuData as MuData Zarr |

The measurements behind this are in {ref}`which-format`.

`out_path` must end in the suffix of `format`; a mismatch is refused with the
path to write instead.

| Argument | Stored as |
|---|---|
| `out_path` | the output; ends in `.h5ad`, `.zarr`, `.zarr.zip` or `.h5mu`, matching `format` |
| `format` | the container: `"h5ad"`, `"zarr"`, `"zarr.zip"` or `"h5mu"` (required) |
| `data` | an AnnData or a MuData whose components are the defaults of the arguments below ({doc}`../../c_data_preparation_api/12_prepare_from_anndata_or_mudata`) |
| `embeddings` | `obsm[key]`, float32, every column |
| `dataset_id`, `dataset_name` | `uns['cellucid']['id']`, `['name']`; `uns['title']` |
| `obs`, `var` | `obs`, `var` (repeated text as categorical) |
| `obs_colors` | `uns['<column>_colors']`, Scanpy's colors of each categorical `obs` column written (one a category, in its order; a MuData modality's own column `<modality>:<column>`, in that modality's `uns`); from `data`, the colors it holds for the columns written, those that cannot color them left out with a message; given, checked; `{}` writes none |
| `gene_expression` | `X`: CSC when sparse, float32 (float64 for counts above 2^24) |
| `layers` | `layers['<name>']`, each as `X` is stored: names of `data`'s layers (`["spliced", "unspliced"]`), `{name: matrix}`, or with a MuData of several modalities `{"rna": [names]}`; none by default ({ref}`layers-prepare`) |
| `connectivities` | `obsp['connectivities']`, symmetric CSR float32 |
| `vector_fields` | `obsm['<field>_<basis>']` for each embedding `X_<basis>` (`velocity_umap`) |
| `modalities` | with a MuData, the modalities written, in order: several as a MuData of those, one as an AnnData, its own `obs` columns beside the MuData's ({ref}`their names <one-modality-obs-names>`) |
| `gene_identifiers` | keeps those genes, in that order |
| `total_counts` | names the `obs` column of each cell's total count over all genes, recorded in `uns['cellucid']['totalCounts']` (`"over": "all genes"`); unnamed, a counts `X`'s row sums are written as `obs['total_counts']` (`"stored genes"`) ({ref}`total-counts-spec`) |
| `total_counts_over` | what that column covers: `"all genes"` (None) or `"source panel"`, every gene of the source's gene panel, more than are stored but not the whole transcriptome (with a MuData, one value or `{"rna": "source panel"}`); refused without `total_counts` |
| `dataset_description`, `citation_text`/`citation_url`, `source_name`/`source_url` | `uns['cellucid']['description']`, `['citation']`, `['source']` |
| `embedding_defaults` … `centroid_min_points`, `modality` | `uns['cellucid']['defaults']` (only the ones given); `modality` (a MuData's) is the modality the viewer opens on |
| `latent_key` | also `uns['cellucid']['outlierQuantiles']`: every categorical `obs` column's outlier quantiles in that latent space |
| `priority_seed` | the cells' order: by ascending priority, the subsampling `uniform` rank under this seed (default 0), recorded in `uns['cellucid']['priority']`, each row's original position in `obs['cellucid_original_position']`, each gene's values below each prefix level in `varm['cellucid_prefix_counts']`; `None` stores the cells as given ({ref}`priority-order`) |
| `zarr_format` | 2 (default) or 3, for `format="zarr"` or `"zarr.zip"`; refused with `"h5ad"` and `"h5mu"` |
| `force` | replace an existing output of the same kind |

---

## Interface reference

```{figure} ../../../../_static/screenshots/web_app/app-overview-cell-type.png
:alt: The whole Cellucid window with the Pancreas sample colored by cell_type: the sidebar shows Coloring and filtering with the categorical field selected and its eight-row legend, and the 2D embedding fills the canvas in the matching colors.
:width: 1440px

A loaded dataset in Cellucid: the sidebar controls the active view while the categorical legend maps directly to the colored points.
```

---

## API reference

```{eval-rst}
.. autofunction:: prepare

.. autofunction:: restore_original_order

.. autoexception:: ArgumentError
   :show-inheritance:

.. autoexception:: WriteError
   :show-inheritance:
```

(prepare-notes)=
## Reading the notes

Each note is one record of the logger `cellucid.prepare`, logged at `WARNING`.
With no logging set up, the logger writes its sentence alone to standard error
(a character the console cannot encode is escaped, never lost), so the notes
are seen in a script and a notebook without any setup; once any handler is set
up (`logging.basicConfig`, your own), that handler alone writes them. The record's
message is the sentence, and the record carries the note as four attributes,
the fields of `cellucid-r`'s `cellucid_note` condition:

| Attribute | What it holds |
|---|---|
| `component` | the `prepare()` argument the part belongs to (`"obs"`, `"gene_expression"`, `"connectivities"`); given, that argument replaces the part and the note is not said. Of an object shown, also `"uns"`, `"varm"` and `"varp"` |
| `reason` | why, as a code (`"names-made-unique"`, `"no-encoding"`, `"one-matrix"`, `"one-graph"`, `"no-embedding"`, …) |
| `elements` | where each part is in `data`, a tuple (`("layers['counts']",)`, `("mdata.mod['rna'].obsp['distances']",)`; the names themselves, for cell or gene names made unique) |
| `text` | the sentence, the record's message |

An AnnData or MuData object shown from memory ({func}`~cellucid.show_anndata`,
{func}`~cellucid.serve_anndata`, {class}`cellucid.jupyter.Widget`) says what it leaves out
through the same logger, a column in the words `prepare()` says it in
({ref}`what an object shown leaves out <what-an-object-shown-leaves-out>`).

Every code, its meaning and which package gives it are listed in
`prepare_note_reasons.json`, shipped with the package
(`importlib.resources.files("cellucid") / "prepare_note_reasons.json"`); a case
both packages meet has one code. A handler of your own reads the records (and
takes them in place of the sentences on standard error):

```python
import logging

import cellucid

class KeepNotes(logging.Handler):
    def __init__(self):
        super().__init__()
        self.notes = []

    def emit(self, record):
        self.notes.append(record)

kept = KeepNotes()
logger = logging.getLogger("cellucid.prepare")
logger.addHandler(kept)
try:
    cellucid.prepare("pbmc.zarr", format="zarr", data=adata, dataset_id="pbmc", dataset_name="PBMC")
finally:
    logger.removeHandler(kept)
left_out = [(note.reason, note.elements) for note in kept.notes]
```

Silence them, once checked, with
`logging.getLogger("cellucid.prepare").setLevel(logging.ERROR)`.

---

## Edge cases

- **Validation first.** Every input is checked before anything is written; a
  refusal leaves nothing on disk.
- **Atomic placement.** The output is written beside `out_path` under a
  temporary hidden name and moved into place only once complete.
- **Existing outputs.** Replaced only with `force=True`; a folder that is not a
  Zarr store is never replaced.
- **Names.** Repeated cell or gene names are made unique (`MATR3`, `MATR3-1`)
  and reported, the gene names as given kept in `var['cellucid_original_name']`;
  keys and columns must be portable path components
  ({doc}`../../c_data_preparation_api/02_input_requirements_global`).
- **Notes.** What `prepare()` changes of `data`, or does not read or write as
  `data` holds it, it says as a note of one line and goes on: names made
  unique, a column of no AnnData encoding, a layer not named in `layers=`, `raw`, graph or `obsm`
  entry not read (of an AnnData, a MuData's root or one of its modalities), a
  part of a record, colors that cannot color their column, a dataset with no
  embedding. A note about a part an argument replaces (`obs=`,
  `connectivities=`) is not said. Each note is a record of the logger
  `cellucid.prepare` with a reason code, the code `cellucid-r`'s
  `cellucid_prepare()` gives the same case ({ref}`prepare-notes`).
- **Values.** Numbers fit in float32 and hold no infinity. NaN is a missing
  value in the expression matrix, `obs` and `var`; a row of NaN in an embedding
  or a vector field is a cell the array does not place (written as given, not
  drawn in that embedding); the graph is finite.
- **Cell order.** The cells are stored in priority order (`priority_seed`), so
  `anndata.read_h5ad` / `anndata.read_zarr` give them in that order;
  {func}`~cellucid.restore_original_order` puts them back in the order given.
  `uns["cellucid"]["priority"]` records the seed and the cell count (`nObs`)
  it was written for, and is verified before it is used: an object subset,
  combined or reordered since is taken as cells Cellucid did not write, with a
  warning (the specification's "Verified before use"). An object in a
  verified stored order is put back in its original order before it is
  prepared again, whatever `priority_seed` is.
  Every result Cellucid hands back (sessions, selections, exports) names
  cells by their original positions and obs names.
- **Vector fields** bind to an embedding named `X_<basis>`, with exactly as
  many columns as it, under a key that reads back as that field and embedding
  ({doc}`../../c_data_preparation_api/08_vector_fields_velocity_displacement`).

## Troubleshooting

Every refusal, its cause and its fix:
{doc}`../../c_data_preparation_api/11_troubleshooting_prepare`.

## See also

- {doc}`server` (`serve_anndata`, `cellucid serve`)
- {doc}`jupyter` (`show_anndata`)
- {doc}`../../c_data_preparation_api/10_performance_and_storage`
