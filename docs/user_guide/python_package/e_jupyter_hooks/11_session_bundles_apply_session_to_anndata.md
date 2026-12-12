# Sessions: apply to AnnData (`apply_session_to_anndata`)

This page documents how to take what was done in the viewer (a
`.cellucid-session` file: the history of every step) and apply the state at
one of its steps back onto an `AnnData`.

```{tip}
To bring results from a **live viewer** onto your AnnData, `viewer.pull(adata)`
is simpler: one call, no session, every highlight, label, score and gene set
({doc}`../g_api_reference_coverage/api/round_trip`). `cellucid.pull(adata,
"exports/")` reads a saved `.cellucid-session` (the state it shows) together
with the web app's CSV and GMT exports. This page is about applying a session
itself: any step of it, with its renames.
```

The main workflow is:

1. Get a session (no download): {doc}`10_session_bundles_request_session_bundle`,
   or save one from the web app (**State › Session › Share…**)
2. Plan the apply: what applying one step would change, one row each, written
   nowhere yet:
   - `session.apply(adata)` (a {class}`~cellucid.CellucidSession`), or
   - `cellucid.apply_cellucid_session_to_anndata(adata, session_or_path)`, or
   - `viewer.apply_session_to_anndata(adata, request)` (collect what a
     request brought and plan it; in a notebook, in a later cell than the
     request)
3. Apply the plan: `plan.apply()` writes it into `adata` and records the
   apply.

## At a glance

**Audience**
- Wet lab / beginner: this is optional unless you’re collaborating or exporting curated labels back into analysis.
- Computational users: this is the bridge from “interactive UI edits” → “analysis-ready AnnData”.
- Developers: read the identity checks, the plan's rows and the provenance record.

## Quickstart (copy/paste)

### In a notebook (two cells)

```python
request = viewer.request_session()
```

```python
import cellucid

plan = viewer.apply_session_to_anndata(adata, request)   # dry run: one row per change
plan.table
report = plan.apply()                                     # writes into adata, records the apply
cellucid.history_applied(adata)
```

`viewer.apply_session_to_anndata` collects the session (`request.result()`)
and plans it. Its keywords are the apply's (`tracker`, `branch`, `step`,
`dry_run`, `overwrite`, `keep_session`), and two of its own: `timeout` (the
wait for the session) and `cleanup_file` (delete the session's temporary file
once applied with `dry_run=False`; a plan leaves it in place, and
`request.result().save(...)` keeps a copy).

### From a session file

```python
session = cellucid.read_session("my-session.cellucid-session")
plan = session.apply(adata)
report = plan.apply()
```

`dry_run=False` applies at once and returns the report:
`session.apply(adata, dry_run=False)`.

### Another step, another branch, another tracker

```python
tracker = session.tracker()                       # the tracker the viewer showed
tracker.steps[["id", "branch", "label", "origin"]]

before_merge = session.apply(adata, step="s4")
without_score = session.apply(adata, branch="Without score")
exploration = session.apply(adata, tracker="Exploration")
```

By default the state applied is the one the viewer showed: the active
tracker's head, on its active branch. `branch` applies a branch's tip, or
`step` when that step is on the branch's path; `step` alone applies that step
on the branch it was made on. Trackers and branches are named by their name
or their id; an unknown one is refused, naming the ones there are.
`session.trackers` lists every tracker.

```{important}
Session application is **index-based**:

The session references cells by **original position** (0-based): the row of a
cell in the order the dataset's cells were given, whatever order a file stores
them in. Apply a session to an `AnnData` in that order: the object you prepared
or served, or a Cellucid-ready file read back through
{func}`~cellucid.restore_original_order` (an `AnnData` still in a
Cellucid-ready file's stored order is refused). When `adata` has the
embedding the session names, its cell order is checked (the `cellOrder`
section below).
```

```{note}
The target may also be a `mudata.MuData` (for a viewer opened on one). The
session is then checked against the MuData as the viewer showed it — the
modality its `dataMapping` names, with every modality's own `obs` columns as
`<modality>:<column>` — and the labels and columns it applies go to the
MuData's global `obs`; `mdata.uns` records the apply.
```

## The plan

A plan ({class}`~cellucid.ApplyPlan`) holds the ids it chose
(`session_sha256`, `tracker`, `branch`, `step`), `requires` (the obs columns
and genes the step's state uses) and `rows`. `plan.table` is the rows as a
DataFrame, one row per change, in domain order:

| Column | Meaning |
|---|---|
| `kind` | `column-renamed`, `categories-renamed`, `categories-merged`, `field-deleted`, `user-field`, `gene-set`, `highlight`, `column-colors` or `presentation` |
| `domain` | the state domain it comes from (`field-overlays`, `gene-sets`, `highlights`, `colors`, or a presentation domain) |
| `name` | the column, category or gene set it writes (a presentation row: the domain's name) |
| `column` | the column a category is in |
| `from` | the old name or category |
| `cells` | the cells it labels |
| `status` | `write`, `unchanged`, `replace`, `remove` or `not-applied` |
| `note` | why, in a sentence |

The statuses:

- `write`: the object lacks it; applying writes it.
- `unchanged`: the object holds exactly it already. Applying the same step
  again changes nothing and says so: every row `unchanged` or `not-applied`,
  `plan.writes_anything` false, and the report's `applied` false.
- `replace`: a column or gene set an earlier apply wrote, holding other
  values, with `overwrite=True`.
- `remove`: an element by a grouping (a PAGA, its groups' sizes, a
  dendrogram) an earlier apply wrote, whose grouping column this apply
  replaces or relabels away from the categories it was computed on: taken off
  the object, with why in `note` (see below).
- `not-applied`, with the reason in `note`: a column or gene set the person
  made is never replaced, whatever `overwrite` says; a column or category the
  object does not have; a deletion; a presentation domain; a column or gene
  set an earlier apply wrote with other values, without `overwrite`.

`plan.apply()` makes the plan again first and refuses an object that changed
since ("make the plan again"), then writes every row to write or replace,
and takes off every row to remove, at once. It returns an {class}`~cellucid.ApplyReport`: `plan`, `applied` (whether
anything was written), `provenance` (the record written, or `None`) and
`adata`. Every check runs before anything is written, so a failed apply
leaves the object as it was. The object is written in place.

## What the rows write

As implemented in `cellucid-python/src/cellucid/anndata_session/`:

### 0) Computed results → `obs`, `var`, `obsm`, `varm`, `obsp` and `uns`, under scanpy's keys

What Compute made in the viewer ({doc}`../../web_app/h_analysis/14_compute_methods`)
is written when the session file carries its values (saved with **Results**
set to **Include**; **Intermediates** for a neighbor graph). One row an
element, `kind` `computed`, named `slot/key`, before every other row:

| In the session | On the AnnData |
|---|---|
| QC metrics | `adata.obs['total_counts']`, `n_genes_by_counts`, `pct_counts_mt`, … and `adata.var['n_cells_by_counts']`, `mean_counts`, … |
| QC flags | `adata.obs['outlier']`, `adata.obs['mt_outlier']` (booleans; the nullable `boolean` dtype where a cell has none) and `adata.uns['outlier_thresholds']` |
| Size factors | `adata.obs['size_factor']` (`float32`), as `sc.pp.normalize_total(key_added=...)` keeps them |
| A gene selection | `adata.var['highly_variable']` with the flavor's statistics (`means`, `binomial_deviance`, …) and `adata.uns['hvg']` |
| PCA | `adata.obsm['X_pca']`, `adata.varm['PCs']` and `adata.uns['pca']` (with each gene's `mean` and, scaled, `std`, `float32`, NaN outside the selection) |
| Leiden clusters | `adata.obs['leiden']`, a categorical; each resolution of a ladder its own column (`leiden_r0.5`); a sub-clustering `adata.obs['leiden_R']` (a later refinement written over it with `overwrite=True`) |
| A dendrogram | `adata.uns['dendrogram_<groups>']` as `sc.tl.dendrogram` writes it, which `sc.pl.dotplot(..., dendrogram=True)` reads, only while the grouping column has the categories it was computed on (as PAGA; an apply that changes the column removes the one an earlier apply wrote) |
| A gene score | `adata.obs['<list name>']` (`float32`) and `adata.uns['<list name>']`, its record (an empty list of genes written as text) |
| The cell cycle | `adata.obs['S_score']`, `adata.obs['G2M_score']`, `adata.obs['phase']` (a categorical) and `adata.uns['cell_cycle']` |
| Doublets | `adata.obs['doublet_score']`, `adata.obs['predicted_doublet']` (the nullable `boolean` dtype where a cell has no call) and `adata.uns['scrublet']`, by sample |
| Layout quality | `adata.obs['<basis>_quality']` (`float32`; with Split `<basis>_torn`, `<basis>_crushed`; two layouts compared, the second's too and `<basis>_vs_<basis2>_quality`) |
| Label purity | `adata.obs['<labels>_purity']` (`float32`) |
| Label propagation | `adata.obs['<labels>_propagated']` (a categorical, in the colors it was shown in) and `adata.obs['<labels>_propagated_confidence']` (`float32`) |
| Labeling agreement | `adata.obs['<labels>_vs_<reference>_agreement']` (the nullable `boolean` dtype) and `adata.uns['<labels>_vs_<reference>_agreement']` (`ari`, `nmi`, the matching, the contingency table) |
| Batch mixing | `adata.obs['<batch>_lisi']` and, with cell types, `adata.obs['<labels>_lisi']` (`float32`) |
| Reference mapping | for each labeling carried, `adata.obs['<labels>']` (a categorical of the reference's categories) and `adata.obs['<labels>_confidence']` (`float32`), `adata.obsm['X_pca']` (the cells' projection on the reference's components), `adata.obsm['<embedding>']` (their place on the reference's embedding, `float32`) and `adata.uns['ingest']`, its record (two density grids as two-dimensional arrays) |
| Condition enrichment | `adata.obs['<condition>_enrichment_logfc']`, `adata.obs['<condition>_enrichment_significant']` (with samples; the nullable `boolean` dtype where a cell is in no tested neighborhood), `adata.uns['<condition>_enrichment']` (miloR's columns of each neighborhood) and `adata.uns['<condition>_enrichment_index']`, the index cells' `obs_names` |
| A UMAP | `adata.obsm['X_umap']`, `float32` |
| A t-SNE | `adata.obsm['X_tsne']` and `adata.uns['tsne']`, with its own neighbors `adata.obsp['tsne_neighbors_distances']`, `adata.obsp['tsne_neighbors_connectivities']` and `adata.uns['tsne_neighbors']` |
| ForceAtlas2 | `adata.obsm['X_draw_graph_fa']` and `adata.uns['draw_graph']` (in 3D `X_draw_graph_fa_3d` and `draw_graph_3d`), which `sc.pl.draw_graph(adata, layout='fa')` draws |
| The embedding density | `adata.obs['<basis>_density']` (by groups `<basis>_density_<groups>`) and `adata.uns['<name>_params']` (`covariate`, `None` over every cell; `components`), which `sc.pl.embedding_density` draws for a 2D embedding |
| The neighbor graph | `adata.obsp['connectivities']` and `adata.obsp['distances']`, CSR, and `adata.uns['neighbors']` as scanpy writes it |
| A diffusion map | `adata.obsm['X_diffmap']` and `adata.uns['diffmap_evals']` |
| DPT | `adata.obs['dpt_pseudotime']` and `adata.uns['iroot']`, the root's row counted from 0 |
| PAGA | `adata.uns['paga']` and `adata.uns['<groups>_sizes']`, only while the grouping column has the categories PAGA was computed on (a category the session renamed counts as itself, whichever apply renamed it) |
| Palantir's diffusion maps | `adata.obsm['DM_EigenVectors']`, `adata.obsm['DM_EigenVectors_multiscaled']` and `adata.uns['DM_EigenValues']` |
| Palantir | `adata.obs['palantir_pseudotime']`, `adata.obs['palantir_entropy']`, `adata.obsm['palantir_fate_probabilities']` (a data frame, one column a fate) and `adata.uns['palantir_waypoints']` (`obs_names`) |
| Gene trends | `adata.varm['gene_trends_<lineage>']` (a data frame, one column a bin, named by its centre on the pseudotime), `adata.var['gene_trend_strength_<lineage>']` and `adata.var['gene_trend_peak_<lineage>']` |
| Each method's record | `adata.uns['leiden']`, `adata.uns['umap']` |

```python
plan = session.apply(adata, dry_run=True)
plan.table[plan.table.kind == "computed"][["name", "cells", "status", "note"]]
session.apply(adata, dry_run=False)
sc.pl.embedding(adata, basis="X_umap", color="leiden")   # scanpy reads them as its own
cellucid.computed_applied(adata)   # each result written: its id, method, recipe, keys and follows
```

Every method's elements are held to the shared golden history, which has a
branch of each family; its "Quality" branch holds doublets by sample (one
sample left with no threshold), layout quality of two layouts and of one
carried as its recipe, label purity, propagation, agreement, batch mixing and
condition enrichment with its index cells, applied as the web app's copy
writes them. What an apply writes is then written to a file, read back, and
used by scanpy's own calls on each element
({ref}`what every writer guarantees <anndata-round-trip>`).

- **Written by structure, never by method.** The package reads one table it
  shares with the web app and cellucid-r (`computed_structures.json`): where
  each kind of element is, how it is encoded, what a cell outside the cells it
  was computed on holds (no category, a row of NaN, a masked value, no edge),
  what a gene the method did not use holds, and the form and axis it is
  written by. No method is computed in Python.

  | Form and axis | Written as | On the rows of |
  |---|---|---|
  | a column of the cells | a frame's column (its nullable dtype where whole numbers or booleans have cells outside) | the cells |
  | a column of the genes | a frame's column | every gene of the axis |
  | an array of the cells | a dense array, NaN rows outside | the cells |
  | an array of the genes | a dense array (PCA's loadings: 0 for a gene outside the selection) | every gene of the axis |
  | a data frame of the cells | a data frame of float32 columns named as the session names them, NaN rows outside, indexed by `obs_names` | the cells |
  | a data frame of the genes | the same, indexed by the axis's `var_names` | every gene of the axis |
  | a sparse matrix of the cells | a CSR matrix, no edge outside | the cells, both ways |
  | a value | a dict as scanpy keeps one, its arrays numpy arrays | none |
  | a cell | its row among the object's cells, from 0 (`int64`, scanpy's `iroot`) | none |
  | cells | the object's names of them (Palantir's waypoints) | none |

- **Where a modality's or raw's elements go.** A result computed on a modality
  of a MuData goes into `mdata.mod[<modality>]`, on that modality's own rows
  (through the MuData's `obsmap`). A graph of groups of a modality (PAGA by
  a modality's own grouping) is written only where that modality's column
  has the categories it was computed by, in order; an apply never relabels a
  modality's column. One computed on the raw matrix's genes
  (`raw.X`) into `adata.raw.var` / `adata.raw.varm`. An element of a modality
  the object does not have, or of raw's genes on an object without `raw`, is
  `not-applied`: "mod['adt'].var['highly_variable'] is an element of the
  modality 'adt', which this object does not have; apply the session to the
  MuData (or the object) it was made on." / "raw.var['means'] is on the genes
  of the raw matrix, which this object does not have."
- **Written together, or not at all.** An element written only with another
  of its result (PCA's loadings and record with its `X_pca`) is `not-applied`
  when that one is not: "Written with obsm['X_pca'], which is not applied."
- **A key in another letter case is never written over.** "The object has
  obsm['x_pca'], which differs only in letter case from obsm['X_pca']; it is
  never replaced." (a file system that folds case would hold the two in one
  folder).
- **A row's `cells`** are the cells its result was computed on, for an element
  of the cells and for one of the genes (a gene selection, PCA's loadings)
  alike; None for an `uns` record.
- **A recipe-only result is not applied.** A result the file holds as its
  recipe (saved with **Compute on open**, or not in the browser that saved
  it) gets a `not-applied` row whose note says how to get its values: Cellucid
  computes it again when they are first needed, and the session saved with
  them applies. `session.computed` says which results the file carries.
- **A pushed embedding or graph is written the same way.** What
  `viewer.push_embedding()` or `viewer.push_graph()` gave the viewer is in
  the session with its values, whatever the Share dialog's choices were, and
  is written by its structure (`obsm`, `obsp`). One the saving browser no
  longer held is `not-applied`: push it again.
- **Keys are never taken.** A key the object holds that Cellucid did not
  write is `not-applied`; one an earlier apply wrote from another result is
  replaced only with `overwrite=True`; one from the same result is
  `unchanged`. A result computed on a file that already stored `leiden` was
  named `leiden_2` by the viewer.
- **Everything after is planned on the object with these written**, so a
  computed column renamed, relabeled or recolored in the session is, on the
  AnnData.
- **The session's own keys are not asked of the dataset.** An embedding the
  session computed and showed, or a graph it mapped, is in its data mapping;
  the apply writes it rather than refusing an object that lacks it.
- **On the cells it was computed on.** To run scanpy on a result computed on
  some of the cells, take those cells: `adata[adata.obs['leiden'].notna()]`.

### 0b) Marker genes results → `adata.uns["rank_genes_groups"]`

Each Marker genes result the step shows is written as scanpy keeps one:
`adata.uns['rank_genes_groups']` (the next `rank_genes_groups_2`, …), the
record `sc.tl.rank_genes_groups(..., pts=True)` writes, so
`sc.get.rank_genes_groups_df(adata, group=...)` and
`sc.pl.rank_genes_groups(adata)` read it. One `analysis-result` row a result,
before the analyses' presentation row (whose note then says "The marker gene
results are written as uns['rank_genes_groups']; the other analyses' settings
and results are presentation.").

- **The record.** `params` (`groupby`, `reference`, `method` and `corr_method`
  in scanpy's words, `use_raw`, and `layer` when the result read one);
  `names`, `scores`, `logfoldchanges`, `pvals` and `pvals_adj` as record
  arrays, one field a tested group, one row a gene (a group's tested genes by
  score, best first, then the genes it has no test for, with NaN); `pts` and
  `pts_rest` as data frames of the genes by the groups.
- **The key** is the first of `rank_genes_groups`, `rank_genes_groups_2`, …
  that the object does not hold of its own (letter case folded).
- **Statuses**: `write`; `unchanged` (an earlier apply wrote it with the same
  values); `replace` (other values, with `overwrite=True`); `not-applied`
  (other values without `overwrite`, a result the session left out).
- **Cells.** A row's `cells` are the cells the result was computed on; its
  note says so when they are not every cell of the object.
- **What was written** is recorded in `adata.uns['cellucid']['analyses']`
  (JSON text: a list of `{kind, key, provenance}`).

### 1) Labels → renamed `adata.obs` columns and categories

- `column-renamed`: an obs column the session renamed is renamed, keeping its
  place, and so is every record of `uns['cellucid']` that names it (the
  launch defaults' `obsKeys`, `totalCounts`, `outlierQuantiles['fields']`,
  `pulled` and the keys of `computed`); `history_applied` keeps each record
  as written. scanpy's records that name it name it by its new name too, the
  object's own among them: a Marker genes record's `params['groupby']`, a
  dendrogram's `groupby` and its key (`uns['dendrogram_<column>']` moves to
  the new name), PAGA's `groups` and its groups' sizes
  (`uns['<column>_sizes']` moves), an embedding density's `covariate`, the
  doublet scores' `batched_by`; so scanpy's plots read them on the renamed
  column. A record of any other structure is left as it is, and the row's
  note says so. A computed element by the column's groups (PAGA, a
  dendrogram) follows it. A Marker genes result the session grouped by a
  column an earlier apply renamed names the column as the object holds it. A
  computed column of the session renamed earlier is `unchanged` under its new
  name. A gene's display name is reported, never applied.
- `categories-renamed`: a category of a categorical obs column is renamed in
  place (a text column has its values renamed). A category is named by its
  label as the viewer shows it, whatever type the column holds it as: the
  session's `"2"` is an integer category `2`, its `"true"` a boolean one. A
  relabeled column's categories are written as text, so an `.h5ad` holds them.
- `categories-merged`: a category renamed to a label the column already has,
  or to the label another rename gives: the two become one category.
- `field-deleted`: a field deleted in the session is reported, never applied
  (the column stays).

A rename naming a column or category `adata` does not have, or a new name the
object already uses for a column it did not get from Cellucid, is
`not-applied` with the reason.

### 2) User-defined fields → `adata.obs` columns

One column per field the session made, named by the field's key:

- a categorical field: a `category` column with the field's categories in
  order; a cell with no category is missing;
- a continuous field a notebook pushed: `float32`, `NaN` for no value;
- a continuous copy of another field copies that field: an obs column, a
  column of an `obsm` element (`X_pca[3]`), or a gene found by name among the
  gene names the session's `dataMapping` shows (made unique with the shared
  rule), read from the mapping's expression matrix — `X`, `raw.X`, or a
  layer. A field the step computed is copied as the apply writes it (a copy of
  `dpt_pseudotime_2` or `X_diffmap_2[1]` reads the computed values). The copy
  is written in the type the viewer holds the field it copies: `float64` for
  an integer type wider than 16 bits (exact), `float32` for every other number
  and for a gene.

A field deleted in the session, and a purged one (which holds no values), is
`not-applied`.

A categorical field is written with the colors it is shown in, where Scanpy
keeps a column's colors, so `sc.pl.umap(adata, color=key)` and the viewer show
the same colors:

```text
adata.uns["<key>_colors"]  # ['#808080', '#0077c8', ...], one a category, in the column's order
```

Each category's color is the one it has in the view in focus at the applied
step: the color the person or an agent gave it there (Colors, `color.category`),
else the color the field opens with — its `palette` (a field made from
highlight pages, in Create categorical, opens in its pages' colors), else
Cellucid's own category colors by position. Every category has one, used or
not. A column that came with the dataset and was recolored in the view in
focus (`clusters`, `cell_type`) is written the same way, one `column-colors`
row each: the categories recolored, the rest in the colors it opens with (its
own `uns` colors, else Cellucid's). The plan's Colors row stays `not-applied`
(every other color — a color map, a gene's, another view's — is how the data
was shown) and says so when colors went with a column. A column the apply writes
without categories (a highlight group, a continuous field) has no colors:
colors left under its name described another column and are removed. Renamed
columns carry their colors; merged categories keep their first category's
({ref}`the full rule <apply-column-colors>`).

### 3) Highlight groups → boolean `adata.obs` columns

One `bool` column per group of every page, named
`cellucid_highlight__<page>__<group>` from the page's name and the group's
label: ASCII letters and digits kept, every other run one underscore, none at
either end; `_2`, `_3`, … when two read alike.

```text
adata.obs["cellucid_highlight__Highlights__T_cells"]  # True/False per cell
```

(apply-gene-set-var-columns)=
### 4) Gene sets → `adata.uns["cellucid"]["gene_sets"]` and boolean `var` columns

Each gene set of the step, written as `cellucid.pull` writes them (`genes`,
`description`, `origin` `"session"`, `pulled_from`: the session file's name,
`id`). A set of the same name that no session wrote is never replaced.

Each set written or replaced is also one `bool` column of `var`, so the
genes it lists can be selected with the rest of the gene table:

```text
adata.var["cellucid_gene_set__T_cell_markers"]  # True on the set's genes
```

- **The name** is `cellucid_gene_set__` and the set's name by the highlight
  columns' rule: ASCII letters and digits kept, every other run one
  underscore, none at either end (`gene_set` when nothing is left); `_2`,
  `_3`, … on a clash. The names are given over every set of the step, in
  its order, so a set's column is the same whichever of them an apply
  writes.
- **The `var`** is that of the gene axis the step's data mapping reads, where
  a computed gene column of that matrix goes: `adata.var` when it reads `X`
  or a layer, `adata.raw.var` when it reads `raw` (written in place; the raw
  matrix's genes can be more than `var`'s, and a gene only `raw` has is
  marked too); for a MuData, the mapping's modality (`mdata.mod[modality]`;
  the global `mdata.var` is not written). A mapping that reads no expression
  has no genes to mark, and an object without that frame (no `raw`, no such
  modality) has no place for them: the sets stay in `uns` only, with a
  warning that says why.
- **The values**: `True` on each row whose gene, as the mapping names genes
  (`geneNames`), the set lists. A gene the dataset does not have is left out,
  with a warning.
- **Replacing.** A new column goes after the frame's columns. A set an
  earlier apply wrote and that is replaced (`overwrite=True`) has its column
  replaced in place. A column of that name beside a set no apply wrote is the
  dataset's own: it is never replaced (a warning says so).
- **A set the step no longer holds** gets no row: its record and its column
  stay, as for a user-defined field.

The `var` columns are not rows of the plan and are not in the provenance's
`columns` (which lists obs columns); the plan's rows are the same as without
them. The web app's **Save AnnData with this state…** writes the same columns
({ref}`history-save-anndata`), and the three are pinned by the shared
fixture `history_golden.expected.json` (`apply.sequence[].var_columns`).

### 5) Presentation → reported, not applied

The data mapping, the expression values, views, the active field, filters,
colors, hidden cells, the camera and its path, settings, analyses and the
layout are how the data was shown, not the data. Each such domain whose
value at the step differs from the tracker's opening is one `presentation`
row, `not-applied`. The session file keeps them; `step.state()` reads them.

The **expression values** (Session › Data mapping › Expression values:
normalized to 10,000 counts or to the median of the cells' totals, log1p,
both, or as stored) are a way of looking at the stored values, so an apply
never changes `X` or a layer. What the person looked at is recorded instead:
each apply's record (below) holds the step's `expression`,
`{"normalize": bool, "log1p": bool, "target": {"rule", "sum", "cells"}}`, as
the person asked it (`target`: `rule` `"fixed"` or `"median"`, `sum` the total
each cell is scaled to, the median frozen as the number it was taken as, and
`cells` the cells it was taken over, None for the fixed rule; a matrix that
does not hold counts was shown as stored; None for a session that holds no
expression values), so a notebook can follow the same transform, for example
with `sc.pp.normalize_total(adata, target_sum=expression["target"]["sum"])`
and `sc.pp.log1p(adata)` on a copy. A session whose expression value has no
`target` is refused.

### 6) Provenance → `adata.uns["cellucid"]["history_applied"]`

Each apply that writes something appends one record to
`adata.uns["cellucid"]["history_applied"]`, a JSON text (a `str`, which
`.h5ad` and Zarr files hold as it is) of a list of records, oldest first.
`cellucid.history_applied(adata)` reads it:

```python
cellucid.history_applied(adata)[-1]
# {"session_sha256": ..., "tracker": "t1", "branch": "b1", "step": "s7",
#  "applied_at": "2026-11-04T09:12:44.512Z", "cellucid_version": ..., "package": "python",
#  "columns": [...], "renamed": [...], "skipped": [...],
#  "expression": {"normalize": True, "log1p": True,
#                 "target": {"rule": "fixed", "sum": 10000, "cells": None}}, "session": None}
```

`columns` are the columns it wrote (an earlier apply's columns are the ones
a later apply replaces only with `overwrite=True`), `renamed` each rename it
applied (`kind`, `column`, `from`, `to`), `skipped` each row not applied
(`kind`, `name`, `note`), `expression` the expression values the genes were
shown in at the step (recorded, never applied; None when the session holds
none), and `session` the session file itself (base64) with
`keep_session=True`, so the history can be rebuilt from the object alone.
cellucid-r's `cellucid_history_applied()` reads the same records.

An element by a grouping (a PAGA, its groups' sizes, a dendrogram) whose
grouping column, as the apply leaves the object, no longer holds the
categories it was computed on is left out with a note that names no method
("Computed by the 12 groups obs['leiden'] had; it now has 11. Compute it again
on the column as it is now."): `not-applied` when the apply would write it,
and `remove` when an earlier apply wrote it and this one replaces or relabels
its column (a cut's `leiden_R` applied with `overwrite=True` over the
sub-clustering's takes the sub-clustering's `uns['dendrogram_leiden_R']` off
the object), so `sc.pl.dotplot(..., dendrogram=True)` never reads a tree of
other groups. One whose column the apply leaves as it was stays. The
object's record of computed results (`uns['cellucid']['computed']`) keeps,
with each such element, the grouping it was computed on (`follows`), so an
element an earlier apply wrote is held to it even when the step applied no
longer shows its result.
`uns['cellucid']['in_place']`, the web app's record of what saves into a Zarr
folder in place wrote ({ref}`in-place-saves`), is the record of that one
folder: the apply drops it from the object it writes, so a copy written with
`write_zarr` or `write_h5ad` never carries it. Saving into a folder in place
is the web app's (Chrome, Edge); the package writes a whole copy.

## What is checked

Only what the chosen step needs, before anything is written:

| Check | Rule |
|---|---|
| The share | a session shared as its steps only (without the values they leave behind) cannot be applied |
| The step | the tracker, branch and step must be in the session; a step named with a branch must be on its path |
| Cell order on file | an `AnnData` in a Cellucid-ready file's stored order is refused |
| `datasetId` | must equal the id the object was shown under, `dataset_id=` (a viewer given another id than the one the data declares saves its session under that id; `viewer.apply_session_to_anndata` names it itself for an object declaring the id the viewer's data declared), else `uns['cellucid']['id']` when the object names one; checked when the session names one |
| `cellCount` | must equal `adata.n_obs`; for a session saved on a subsample, `adata.n_obs` must be the cells it was drawn from |
| `dataMapping` | every key it names must exist on `adata` (for a MuData, its modality too) |
| `varCount` | must equal the gene count of the mapped axis: `adata.raw.n_vars` for `expression: "raw"`, `0` when the mapping reads no expression, else `adata.n_vars` |
| `cellOrder` | when `adata` has the embedding it names, the cell-order digest of its stored values over the session's cells must be the session's |
| The step's fields | the obs columns and genes the step's views color by or filter on, and its highlight groups are bound to, must exist; all missing ones are named in one error |
| The priority-order column | no row may write, rename or replace `obs['cellucid_original_position']`, nor rename another column onto it (it holds each row's original position in a file stored in priority order); a plan that would is refused, dry runs included |

The fingerprint's `name` is not checked: it is the dataset's display name (or
null), for messages. The manifest's `requires` (`session.requires`) is the
shown state's fields; an apply checks the chosen step's own (`plan.requires`).
A value of the state this version does not read is refused, never applied in
part. A mismatch raises `ValueError` before the target is changed.

A file written by a newer Cellucid than the package is refused with: "This
session was written by a newer Cellucid (X) than this package reads (Y);
update the cellucid package to read it."

In practice, if you subset/shuffle your AnnData after the session was created, you will almost always have a mismatch.

### `dataMapping`: which arrays the session showed

`dataMapping` records which stored arrays the session was showing: `kind`
(`"anndata"`), `embeddings` (the enabled embeddings and the `1d`/`2d`/`3d`
defaults), `knn`, `geneNames` (`"index"` or `"column:<name>"`), `expression`
(`"X"`, `"raw"`, `"layer:<name>"`, or null), `log1p` (the expression matrices
holding `log1p` values, each with its `base`, null for e), `highlyVariable`
(the true/false var column marking the highly variable genes, or null),
`latent`, and `vectorFields`. Python requires each named `obsm` embedding to
exist and be wide enough for its columns, the named `obsp` graph, latent
space, layer or `raw`, gene-name column and every matrix `log1p` names to
exist, and the highly variable column to be a true/false column of the
mapped gene axis.

### `cellOrder`: the cells, in their order

`cellOrder` is exactly `embedding`, `dimension` and a 16-character lowercase
hexadecimal `digest`. Over **an embedding the file stores** (the data mapping
enabled one when the session was saved), `embedding` is `{"key", "columns"}`
(an `obsm` key with the 0-based columns that were read, one per dimension),
`dimension` is 1, 2, or 3, and the digest is of that embedding's stored
coordinates, each cell named by its original position. Over **the obs names**
(a dataset shown with no embedding the file stores: a raw count matrix, or one
whose embeddings were all computed), `embedding` and `dimension` are both
None and the digest is of the cells' obs names as stored, each cell named by
its position. It is what stops a dataset republished under the same name
with the same cell and gene counts but a different row order from silently
re-pointing every saved selection at different cells.

- **It is required.** A session without it is refused when the file is read,
  as is anything other than the three keys above, `embedding` and
  `dimension` not both set or both None, a `dimension` outside 1–3, a
  malformed `digest`, or an `embedding` whose columns do not fit its kind.
- **Its digest is checked when `adata` has that embedding**, over the cells
  the session was saved on: a mismatch means the rows are other cells, or in
  another order, and the apply is refused. A digest is a sum over the cells,
  so a mismatch says that the cells differ, not which.
- **Over the obs names it is always checked**, against `adata.obs_names` as
  they are: an object whose cells were reordered, or renamed (for example by
  `obs_names_make_unique()` after the session was saved), is refused, and the
  refusal says the cell names differ.
- **An object without that embedding** (or with fewer columns) is not checked
  on cell order.

## Edge cases

- A backed `AnnData` is changed in memory (`obs`, `var`, `uns`); the file it is
  backed by is not written.
- A highlight group or field naming a cell beyond `adata`'s cells raises.
- A session saved on a subsample, or a step taken while a subsample was open,
  applies to the cells that were open: a cell that was not is `<NA>` in a
  highlight column (the nullable `boolean` dtype) and missing in a field's --
  unknown, not "not selected".
- Every value applied is a closed shape documented in
  {doc}`../g_api_reference_coverage/api/sessions`; a key this version does not
  know is refused before anything is written.

## Troubleshooting

### Symptom: “This session was saved on …, and this object has …”

This is almost always because:
- you filtered/subset/reordered `adata` after opening the viewer, or
- you’re applying the session to a different dataset.

Fix:
- apply to the exact same AnnData, in its original cell order (`cellucid.restore_original_order` for a Cellucid-ready file read with anndata).

### Symptom: “This session was saved on the dataset 'x', and this object is 'y'”

The viewer was given another id than the one the object declares
(`show_anndata(adata, dataset_id="x")`, `cellucid serve --dataset-id x`), and
saved its session under it. Applied through that viewer
(`viewer.apply_session_to_anndata(adata, request)`), the session goes back to
an object declaring the id its data declared; applied from a file, name the
id it was shown under: `apply_cellucid_session_to_anndata(adata, path,
dataset_id="x")`. The cell count, data mapping and cell order are checked as
always.

### Symptom: a row is `not-applied`

Read its `note`. A column the object already has that Cellucid did not write
is never replaced: rename or drop that column, or leave the row. A column an
earlier apply wrote with other values is replaced with `overwrite=True`.

### Symptom: expected columns weren’t added

Confirm the state at that step holds them:

```python
state = session.tracker().step("s4").state()
state["highlights"]["pages"], state["field-overlays"]["userFields"]
```

## Next steps

- Getting a session from a viewer: {doc}`10_session_bundles_request_session_bundle`
- Session ↔ AnnData conceptual bridge: {doc}`../b_concepts_mental_models/05_sessions_to_anndata_bridge`
