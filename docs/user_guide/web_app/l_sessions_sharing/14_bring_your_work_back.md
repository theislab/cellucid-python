# Bring your work back into your object

What you made in Cellucid (labels, highlight groups, clusters, scores, an
embedding, gene sets) can be written into the AnnData, MuData, Seurat or
SingleCellExperiment object you opened. The values are the ones you saw:
nothing is computed again. A column or a gene set of your own is never replaced
unless you ask for it.

## Which way is yours

| You have | Do this | You get |
|---|---|---|
| The dataset open in the browser, and no wish to write code | [Save AnnData](#save-anndata-no-code) | A new file of the whole dataset with your work in it |
| A viewer open from Python or R | [Pull](#pull-one-call-from-an-open-viewer), in one call | New columns, your new names and gene sets on your object |
| A session file; or you want an embedding, a graph, or an earlier step | [Apply the session](#apply-a-session-everything-at-any-step) | Everything you made, after a list of what will change |

What each of them writes:

| Made in the viewer | Save AnnData | Pull | Apply |
|---|---|---|---|
| Labels, merged categories and other fields you made, with their colors | yes | yes | yes |
| Highlight groups, a true/false column each | yes | yes | yes |
| Columns that Compute made: clusters, QC, scores | yes | from an open viewer | yes |
| Gene sets | yes | yes | yes |
| Embeddings, graphs, PCA and other results of Compute | yes | no | yes |
| Marker genes and Enrichment results | yes | no | yes |
| New names for your columns and categories | yes | from an open viewer | yes |
| Filters, views, the camera, other analyses | no | no | no |

The last row is how the data was shown, not the data. It stays in the session
file ({doc}`02_what_gets_saved_and_restored`).

## Save AnnData, no code

In **State › History**, choose **⋯ › Save AnnData with this state…**. It writes a
new `.zarr.zip`; the file you opened stays as it is. It works for every format
Cellucid opens: a Seurat object is saved as an AnnData too. Read it in Python:

```python
import anndata, cellucid, zarr

adata = anndata.read_zarr(zarr.storage.ZipStore("PBMC with this state.zarr.zip", mode="r"))
adata = cellucid.restore_original_order(adata)   # the cells in the order they had
```

{ref}`Save AnnData with this state <history-save-anndata>` says what goes where
in the file, and how to save into the Zarr folder you opened instead.

## Pull, one call from an open viewer

The viewer sends what you make as you make it. In a notebook, run this in a cell
after the one that shows the viewer:

::::{tab-set}
:::{tab-item} Python
:sync: python
```python
summary = viewer.pull(adata)
summary.columns            # every column written, and what it holds
summary.renamed_categories # clusters given cell types, in each column
```
:::
:::{tab-item} R
:sync: r
```r
seu <- cellucid_pull(seu, viewer)
```
:::
::::

Pull again whenever you have made more: the same result goes into the same
column, and a name you gave or took back since is given or taken back. To leave
your own columns' names as they are, add `renames=False` (R: `renames = FALSE`).
Without a viewer, give it what the web app exported (a session file, the
CSV of a field or of the highlights, a GMT of gene sets), one file or a folder of
them:

::::{tab-set}
:::{tab-item} Python
:sync: python
```python
cellucid.pull(adata, "exports/")
```
:::
:::{tab-item} R
:sync: r
```r
seu <- cellucid_pull(seu, "exports/")
```
:::
::::

(csv-formulas)=
In a CSV the web app writes, a text that a spreadsheet would run as a formula
when the file is opened (it begins with `=`, `+`, `-` or `@` and calls
something: `=HYPERLINK(…)`) has an apostrophe before it, so the spreadsheet
shows it. Such texts come from whoever named a category or a highlight. Reading
the file back takes the apostrophe away: your categories keep their names.

{doc}`Round trip <../../python_package/g_api_reference_coverage/api/round_trip>`
has the names, the types and what happens to a column of the same name.

## Apply a session: everything, at any step

Save a session with **State › Session › Save…**, or ask an open viewer for it.
Then make a plan, read it, and apply it:

::::{tab-set}
:::{tab-item} Python
:sync: python
```python
session = cellucid.read_session("my-work.cellucid-session")
plan = session.apply(adata)
plan.table                 # one row a change; nothing is written yet
plan.apply()
```
:::
:::{tab-item} R
:sync: r
```r
session <- cellucid_read_session("my-work.cellucid-session")
plan <- cellucid_apply_session(seu, session)
plan                       # one row a change; nothing is written yet
seu <- cellucid_apply_plan(plan)
```
:::
::::

This applies the step the file shows. `step`, `branch` and `history` choose
another: the labels as they were before a merge, for example. Clusters,
embeddings and graphs go where scanpy or Seurat keeps them, so their functions
read them as their own.

The details: {doc}`in Python <../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata>`,
{doc}`in R <../../r_package/d_viewing_loading/06_hooks_selection_and_sessions>`, and
{doc}`how to ask an open viewer for its session
<../../python_package/e_jupyter_hooks/10_session_bundles_request_session_bundle>`.

## The same cells, in the same order

Pull and Apply find a cell by its place in the object. Use the object you
opened, or one with the same cells in the same order. When Cellucid can tell
that the cells differ, it refuses and changes nothing.

- **You removed or sorted cells since.** Apply to the object as it was, then
  subset it.
- **You read a file that `prepare()` or Save AnnData wrote.** Its cells may be
  stored in another order. Put them back first:
  `cellucid.restore_original_order(adata)`, in R
  `cellucid_restore_original_order(seu)`.

## Something did not come back

- **A row of the plan says `not-applied`.** Its `note` says why. Most often your
  object has a column of that name already.
- **A result is missing, and the note says that the file holds its recipe only.**
  The file was saved with **Results** or **Intermediates** set to **Compute on
  open**. Open it in Cellucid, make the result in **Analysis › Computed**, and
  save it with **Include**.
- **A highlight group or a label is missing.** It was made after the step you
  applied, or on another branch: name it with `step` or `branch`.
- **The viewer shows another dataset.** Pull reads the dataset you opened from
  Python or R. Open it again in the viewer.
