# Sessions: apply to AnnData (`apply_session_to_anndata`)

This page documents how to take what was done in the viewer (a
`.cellucid-session` file: the history of every step) and apply the state at
one of its steps back onto an `AnnData`.

```{tip}
Applying a session is one of three ways to bring your work back.
{doc}`../../web_app/l_sessions_sharing/14_bring_your_work_back` says which is
yours: for labels and highlights from an open viewer, `viewer.pull(adata)` is
one call. This page is about applying a session: any step of it, with its
renames.
```

The main workflow is:

1. Get a session (no download): {doc}`10_session_bundles_request_session_bundle`,
   or save one from the web app (**State › Session › Save…**)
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
print(plan)                                               # what it writes, what it leaves out and why
report = plan.apply()                                     # writes into adata, records the apply
cellucid.history_applied(adata)
```

`viewer.apply_session_to_anndata` collects the session (`request.result()`)
and plans it. Its keywords are the apply's (`history`, `branch`, `step`,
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

### Another step, another branch, another history

```python
history = session.history()                       # the history the viewer showed
history.steps[["id", "branch", "label", "origin"]]

before_merge = session.apply(adata, step="s4")
without_score = session.apply(adata, branch="Without score")
exploration = session.apply(adata, history="Exploration")
```

By default the state applied is the one the viewer showed: the active
history's head, on its active branch. `branch` applies a branch's tip, or
`step` when that step is on the branch's path; `step` alone applies that step
on the branch it was made on. Histories and branches are named by their name
or their id; an unknown one is refused, naming the ones there are.
`session.histories` lists every history.

```{important}
Session application is **index-based**:

The session references cells by **original position** (0-based): the row of a
cell in the order the dataset's cells were given, whatever order a file stores
them in. Apply a session to an `AnnData` in that order: the object you prepared
or served, or a Cellucid-ready file read back through
{func}`~cellucid.restore_original_order` (an `AnnData` still in a
Cellucid-ready file's stored order is refused). Its cell order is checked by
the embedding the session names (the `cellOrder` section below).
```

```{note}
The target may also be a `mudata.MuData` (for a viewer opened on one). The
session is then checked against the MuData as the viewer showed it — the
modality its `dataMapping` names, with every modality's own `obs` columns as
`<modality>:<column>`. A column it renames, relabels or recolors is changed
where it lies: `rna:leiden` named "Cell type" in the viewer is
`mdata.mod["rna"].obs["Cell type"]`, shown and recorded as `rna:Cell type`,
with its colors and scanpy's records of it in `mdata.mod["rna"].uns`. The
fields and highlight groups it adds go to the MuData's global `obs`, and
`mdata.uns` records the apply. A copy of the column in the global `obs`
(`mdata.pull_obs()`, mudata before 0.4) is changed with it.
```

## The plan

A plan ({class}`~cellucid.ApplyPlan`) holds the ids it chose
(`session_sha256`, `history`, `branch`, `step`), `requires` (the obs columns
and genes the step's state uses) and `rows`. Printed, it lists the changes by
status, each with its note. `plan.table` is the rows as a DataFrame, one row
per change, in domain order:

| Column | Meaning |
|---|---|
| `kind` | `column-renamed`, `categories-renamed`, `categories-merged`, `categories-ordered`, `field-deleted`, `user-field`, `gene-set`, `highlight`, `column-colors` or `presentation` |
| `domain` | the state domain it comes from (`field-overlays`, `gene-sets`, `highlights`, `colors`, or a presentation domain) |
| `name` | the column, category or gene set it writes (a presentation row: the domain's name) |
| `column` | the column a category is in |
| `from` | the old name or category, or the categories in the order listed |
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
  replaces or relabels away from the categories it was computed on, or a
  Marker genes or Enrichment result of numbered clusters it writes others over:
  taken off the object, with why in `note` (see below).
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
| DSB | of the protein modality (`mdata.mod['prot']`, or the table of proteins an AnnData keeps): `layers['dsb']`, the proteins normalized (dense, `float32`), `obs['dsb_noise']`, `var['dsb_mean']`, `var['dsb_sd']`, `var['dsb_slope']` and `uns['dsb']`, its record |
| A gene selection | `adata.var['highly_variable']` with the flavor's statistics (`means`, `binomial_deviance`, …) and `adata.uns['hvg']` |
| PCA | `adata.obsm['X_pca']`, `adata.varm['PCs']` and `adata.uns['pca']` (with each gene's `mean` and, scaled, `std`, `float32`, NaN outside the selection) |
| Harmony | `adata.obsm['X_pca_harmony']` (`float32`) and `adata.uns['harmony']` |
| BBKNN | `adata.obsp['bbknn_connectivities']`, `adata.obsp['bbknn_distances']`, CSR, and `adata.uns['bbknn']`, which `sc.tl.umap(adata, neighbors_key='bbknn')` reads |
| ComBat | `adata.obsm['X_pca_combat']`, `adata.varm['PCs_combat']`, `adata.uns['pca_combat']`, and each gene's correction, `adata.varm['combat_scale']` and `adata.varm['combat_shift']` (data frames) |
| Leiden clusters | `adata.obs['leiden']`, a categorical; each resolution of a ladder its own column (`leiden_r0.5`); a sub-clustering `adata.obs['leiden_R']` (a later refinement written over it with `overwrite=True`) |
| A dendrogram | `adata.uns['dendrogram_<groups>']` as `sc.tl.dendrogram` writes it, which `sc.pl.dotplot(..., dendrogram=True)` reads, only while the grouping column has the categories it was computed on (as PAGA; an apply that changes the column removes the one an earlier apply wrote) |
| A gene score | `adata.obs['<list name>']` (`float32`) and `adata.uns['<list name>']`, its record (an empty list of genes written as text) |
| Activity | `adata.obsm['<network>_ulm']` (a data frame, one column a pathway or factor; with adjusted p-values `<network>_ulm_padj`) and `adata.uns['<network>_ulm']` |
| The cell cycle | `adata.obs['S_score']`, `adata.obs['G2M_score']`, `adata.obs['phase']` (a categorical), `adata.obs['phase_agreement']` and `adata.uns['cell_cycle']` |
| Doublets | `adata.obs['doublet_score']`, `adata.obs['predicted_doublet']` (the nullable `boolean` dtype where a cell has no call) and `adata.uns['scrublet']`, by sample |
| Hashtag samples | of the modality of hashtags (`mdata.mod['hto']`, or the table of hashtags an AnnData keeps, whose cell columns are then named after it: `adata.obs['hash.ID_hto']`): `obs['hash.ID']`, `obs['HTO_classification']`, `obs['HTO_classification.global']` (categoricals), `obs['HTO_margin']` (`float32`) and `uns['hashtags']`, its record |
| Ambient RNA | `adata.obs['decontX_contamination']` (`float32`), `adata.obs['decontX_clusters']` (a categorical), `adata.varm['decontX_ratio']` and `adata.varm['decontX_ambient']` (data frames, a column a sample's cluster and a sample), `adata.uns['decontX']`, its record, and `adata.layers['decontXcounts']`, the counts without it, with each cell's total of them, `adata.obs['decontXcounts_total']` (`float32`) |
| Layout quality | `adata.obs['<basis>_quality']` (`float32`; with Split `<basis>_torn`, `<basis>_crushed`; two layouts compared, the second's too and `<basis>_vs_<basis2>_quality`) |
| Label purity | `adata.obs['<labels>_purity']` (`float32`) |
| Label propagation | `adata.obs['<labels>_propagated']` (a categorical, in the colors it was shown in) and `adata.obs['<labels>_propagated_confidence']` (`float32`) |
| Labeling agreement | `adata.obs['<labels>_vs_<reference>_agreement']` (the nullable `boolean` dtype) and `adata.uns['<labels>_vs_<reference>_agreement']` (`ari`, `nmi`, the matching, the contingency table) |
| Batch mixing | `adata.obs['<batch>_lisi']` and, with cell types, `adata.obs['<labels>_lisi']` (`float32`) |
| Cell type prediction | `adata.obs['majority_voting']`, `predicted_labels` and `second_label` (categoricals), `conf_score` and `second_score` (`float32`), `adata.uns['celltypist']`, its record, and the data frames `adata.uns['celltypist_clusters']` and `adata.uns['celltypist_cluster_genes']`; asked for, `adata.obsm['celltypist_probabilities']` |
| Ligand-receptor | `adata.uns['liana_res']`, a data frame with LIANA's columns, which `li.pl.dotplot(adata, ...)` draws, and `adata.uns['liana_res_params']`, only while the grouping column has the categories it was computed on |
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
| RNA velocity | `adata.obsm['velocity_<basis>']`, `adata.obs['velocity_confidence']`, `adata.obs['velocity_length']`, `adata.obs['velocity_spliced_counts']`, `adata.obs['velocity_unspliced_counts']`, `adata.var['velocity_genes']`, `adata.var['velocity_gamma']`, `adata.var['velocity_r2']` and `adata.uns['velocity_params']`; `scv.pl.velocity_embedding_stream(adata, basis='umap', V=adata.obsm['velocity_umap'])` draws the arrows |
| Velocity fates | `adata.obsm['velocity_fate_probabilities']` (a data frame, one column a terminal state) |
| Each method's record | `adata.uns['leiden']`, `adata.uns['umap']` |

```python
plan = session.apply(adata, dry_run=True)
plan.table[plan.table.kind == "computed"][["name", "cells", "status", "note"]]
session.apply(adata, dry_run=False)
sc.pl.embedding(adata, basis="X_umap", color="leiden")   # scanpy reads them as its own
cellucid.computed_applied(adata)   # each result written: its id, code, method, recipe, keys, tables and follows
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
  shares with the web app and `cellucid-r` (`computed_structures.json`): where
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
  | a table | a data frame of rows of its own, counted from 0 (`liana_res`) | none |
  | a cell | its row among the object's cells, from 0 (`int64`, scanpy's `iroot`) | none |
  | cells | the object's names of them (Palantir's waypoints) | none |
  | counts without ambient RNA (`layers['decontXcounts']`) | a `float32` matrix as the counts are stored (CSR, CSC or dense), worked out here from the object's own counts; `not-applied`, with why, on an object without them ("It is made from X, which this object does not have.") or whose matrix there holds other values (`X` normalized since: "It is made from the counts in X, which holds other values in this object.") | the count as it is |
  | proteins normalized by dsb (`layers['dsb']`) | a dense `float32` matrix, worked out here from the object's own protein counts; `not-applied`, with why, as above | none: NaN rows |

- **Where a modality's or raw's elements go.** A result computed on a modality
  of a MuData goes into `mdata.mod[<modality>]`, on that modality's own rows
  (through the MuData's `obsmap`). A graph of groups of a modality (PAGA by
  a modality's own grouping) is written only where that modality's column
  has the categories it was computed by, in order. One computed on the raw matrix's genes
  (`raw.X`) into `adata.raw.var` / `adata.raw.varm`. An element of a modality
  the object does not have, or of raw's genes on an object without `raw`, is
  `not-applied`: "mod['adt'].var['highly_variable'] is an element of the
  modality 'adt', which this object does not have; apply the session to the
  MuData (or the object) it was made on." / "raw.var['means'] is on the genes
  of the raw matrix, which this object does not have."
- **An AnnData that keeps its proteins in `obsm`** is shown as the modalities
  `rna` and `prot` ({ref}`anndata-protein-tables`), and the session names what
  it holds by them. The object has one place a name, so an element of a
  modality is written as `<key>_<modality>`: `obs['total_counts_rna']`,
  `obsm['X_pca_prot']`, `uns['pca_prot']`. What has one value a gene goes where
  the genes are (`adata.var`, `adata.varm`, `adata.raw`); what has one a protein,
  which an AnnData has no axis for, into `uns`: `uns['prot_var']` and
  `uns['prot_varm']`, a row a protein, and `uns['prot_layers']`, their values by
  DSB, a column a protein. The viewer shows them again when the object is
  opened. A hashtag table is the modality `hto` in the same way.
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
  them applies. `session.computed` says which results the file carries, by
  `(id, code)`.
- **Values stored by gene go to their own genes.** A session keeps which genes a gene
  selection, loadings or trends are of. On an object that lists other genes, or
  the same ones in another order, they are `not-applied` ("Computed for other
  genes than this object has here, or for them in another order. Compute it
  again on this object."); what is on the cells is written all the same.
- **A result by another version of a method is other values.** A result's
  `code` names every method behind its values with the version that ran (its
  own, and those of the results it read). An object that holds a result by one
  `code` and is given it by another keeps what it has (`not-applied`: "An
  earlier apply wrote obsm['X_umap'] from another computation; overwrite
  replaces it."), and `overwrite=True` writes the session's.
- **A pushed embedding or graph is written the same way.** What
  `viewer.push_embedding()` or `viewer.push_graph()` gave the viewer is in
  the session with its values, whatever the Save dialog's choices were, and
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
before the analyses' presentation row (whose note then says "The Marker genes
and Enrichment results are written in uns; the other analyses' settings and
results are presentation.").

- **The record.** `params` (`groupby`, `reference`, `method` and `corr_method`
  in scanpy's words, `use_raw`, and `layer` when the result read one; for
  Wilcoxon also `cellucid_pvals`, the convention its p-values and scores
  follow, and `tie_correct`, whether ties count in the scores);
  `names`, `scores`, `logfoldchanges`, `pvals` and `pvals_adj` as record
  arrays, one field a tested group, one row a gene (a group's tested genes by
  score, best first, then the genes it has no test for, with NaN); `pts` and
  `pts_rest` as data frames of the genes by the groups.
- **What scanpy repeats.** On the values the test read, `cellucid_pvals`
  `normal` (the default) and `normal_tie` are scanpy's own test: run with the
  record's `tie_correct`, it gives the same scores, ranking and p-values
  ({ref}`how <marker-genes-in-a-file>`). `exact` is not: scanpy has no exact
  test, so it gives others, and the scores here are the z of the exact p-values.
- **The key** is the first of `rank_genes_groups`, `rank_genes_groups_2`, …
  that the object does not hold of its own (letter case folded).
- **Statuses**: `write`; `unchanged` (an earlier apply wrote it with the same
  values); `replace` (other values, with `overwrite=True`); `not-applied`
  (other values without `overwrite`, a result the session left out).
- **Cells and values.** A row's `cells` are the cells the result was computed
  on. Its note says them when they are not every cell of the object, and the
  values it was tested on when they are not those the matrix stores: "Tested on
  X normalized to 10,000, then log1p." for counts.
- **What was written** is recorded in `adata.uns['cellucid']['analyses']`
  (JSON text: a list of `{kind, key, code, provenance}`), which
  `cellucid.analyses_applied(adata)` reads: `code` says which version of each
  method made it, `provenance` holds the cells, the
  matrix (`matrix`, `modality`) and the values (`values`) each was computed on,
  and what its fold changes are made of (`fold_change`: `mode`, `log1p` undone or
  `stored`; its `base`; and `by`, what said so, `assumed` where nothing did;
  None for an enrichment of gene programs, which has none).
  A test of counts reads them normalized and log1p, which scanpy's `params`
  cannot say, so to run it again in scanpy make those values first:

  ```python
  tested = cellucid.analyses_applied(adata)[0]["provenance"]["values"]
  again = adata.copy()
  sc.pp.normalize_total(again, target_sum=tested["target"]["sum"])
  sc.pp.log1p(again)
  ```

  {ref}`Marker genes results in a file <marker-genes-in-a-file>` has the whole
  example, and the line for a dataset whose cells' totals are an obs column.

### 0c) Enrichment results → `adata.uns["enrichment"]`

Each Enrichment result the step shows is written as `adata.uns['enrichment']`
(the next `enrichment_2`, …): `params`, the settings that decided the numbers;
`gene_sets` (`network` for the method Activity), the library file with its
version, license and citation; and `table`, a data frame with a row a group and
set, each group's sets strongest first
({ref}`the whole record <enrichment-in-a-file>`). The strongest set of each
group, with the genes that make it:

```python
table = adata.uns["enrichment"]["table"]
table.groupby("group", sort=False).head(1)[["group", "set", "nes", "padj", "genes"]]
```

Its rows, keys, statuses and notes are those of a Marker genes result, and
`cellucid.analyses_applied(adata)` lists it beside them: its cells, matrix and
values are those of the result it read. The columns are the CSV's, so a table
exported in the viewer and this one are read by the same code. For a heatmap of
your own, pivot it: `table.pivot(index="group", columns="set", values="nes")`
(`fold_enrichment` for a gene list, `score` for an activity).

### 1) Labels → renamed `adata.obs` columns and categories

- `column-renamed`: an obs column the session renamed is renamed, keeping its
  place, and so is every record of `uns['cellucid']` that names it (the
  launch defaults' `obsKeys`, `totalCounts`, `outlierQuantiles['fields']`,
  `pulled` and the keys of `computed`); `history_applied` keeps each record
  as written. The records that name it name it by its new name too, the
  object's own among them: a Marker genes record's and an enrichment's
  `params['groupby']`, a dendrogram's `groupby` and its key
  (`uns['dendrogram_<column>']` moves to the new name), PAGA's `groups` and its groups' sizes
  (`uns['<column>_sizes']` moves), an embedding density's `covariate`, the
  doublet scores' `batched_by`; so scanpy's plots read them on the renamed
  column. A record of any other structure is left as it is, and the row's
  note says so. A computed element by the column's groups (PAGA, a
  dendrogram) follows it. A Marker genes or Enrichment result by a column an
  earlier apply renamed names the column as the object holds it. A computed column of the session renamed earlier is `unchanged` under its new
  name. A name you gave a gene is reported, never applied: the gene keeps its name in
  the object, and a Marker genes or Enrichment result of the step names it so.
  A gene program the
  session named (`X_cnmf[Program 1]` called `X_cnmf[Interferon]`) is a column of
  `obsm['X_cnmf']` and of `varm['cnmf_scores']`: both are named, and the row's
  note names them. So is the program in the `group` column of an enrichment of
  those programs. A column you named in `adata` yourself keeps its name.
- `categories-renamed`: a category of a categorical obs column is renamed in
  place (a text column has its values renamed), and so it is in the records
  that name it, the object's own among them: the fields of a Marker genes
  record (`names`, `scores`, `logfoldchanges`, `pvals`, `pvals_adj`), the
  columns of its `pts` and `pts_rest` and its `params['reference']`, the
  `group` column of an enrichment's `table`, a dendrogram's
  `categories_ordered` and `dendrogram_info['ivl']`, the samples of the doublet
  scores (`batches`, by the name a file can hold: below). PAGA and the colors
  keep each category by its place, which a rename keeps. What the session
  computed is written by the names of now, also after an earlier apply renamed
  them. A record that could not hold the new names (two groups of one name, a
  `pts` column no file can name) keeps the ones it has. A category is named by its
  label as the viewer shows it, whatever type the column holds it as: the
  session's `"2"` is an integer category `2`, its `"true"` a boolean one. A
  relabeled column's categories are written as text, so an `.h5ad` holds them.
- `categories-merged`: a category renamed to a label the column already has,
  or to the label another rename gives: the two become one category. The
  object's own records, by the groups there were before, keep the names they
  had.
- `categories-ordered`: the order a field's categories are listed in, in
  `from`, is reported, never applied: the column's colors and records are read
  by its own order.
- `field-deleted`: a field deleted in the session is reported, never applied
  (the column stays).

A rename naming a column or category `adata` does not have, or a new name the
object already uses for a column it did not get from Cellucid, is
`not-applied` with the reason.

(names-an-object-holds)=
#### Applying again after a later rename

A session names every column and category as the dataset did when its history
began, and says beside it what you call it at the step. An object you applied
an earlier step to holds the names of that step (`B` is now `b`), and a later
step may say another (`B` is `B cells`). The apply finds it: it reads
`adata.uns['cellucid']['history_applied']`, which lists what each apply
renamed, and works back to what everything was called before.

- **A category or column renamed again** gets the name it has at the step you
  apply, whatever earlier applies called it: `b` becomes `B cells`. So do names
  that changed places (`A` → `B` and `B` → `A`), and renames only some of which
  an earlier apply made.
- **A rename you took back** in the history is taken back in the object too: a
  name the same line of the history gave it, and the step no longer gives,
  becomes the name from before. A name another history or another branch gave
  stays, where the step says nothing of it.
- **Categories an earlier apply made one stay one.** They are renamed together.
  A step that calls them two names is `not-applied` for them, and says so:
  their cells cannot be told apart in the object any more. Apply it to the
  dataset the session was made on.
- **A name that can be read two ways is `not-applied`**, never guessed: its note
  names the two columns or categories it could be, and what to do. This happens
  when sessions of different histories were applied to one object, and one of
  them gave a column the name another history calls a different column. Apply
  the session to the dataset it was made on; or, if it was made on the object
  as it is now, delete the record of the earlier applies first
  (`del adata.uns['cellucid']['history_applied']`).

**Save AnnData with this state…** in the web app, **Replay here** and
`cellucid-r` read names by the same rule.

(names-no-file-holds)=
#### Names no file can hold as a key

A file keeps a data frame's columns and a mapping's keys as paths, so none of
them can hold `/ \ : * ? " < > |` or differ from another only in letter case. An
obs column's *categories* are values and may be called anything (`NK/T`), but two
of scanpy's records use them as keys:

- **Doublet scores by sample** (`uns['scrublet']['batches']`): each sample is
  under its category's name with those characters as `_` (`NK/T` is `NK_T`; a
  name met again ends `_2`), and follows the category through every rename.
  `sc.pl.scrublet_score_distribution` looks for the category's own name and does
  not find it.
- **Marker genes**: scanpy's record arrays (`names`, `scores`, …) hold any
  group's name, but the shares of cells (`pts`, `pts_rest`) are data frames with
  a column a group. A result with such a group is written without them, as
  `sc.tl.rank_genes_groups` writes one without `pts=True`, and
  `sc.get.rank_genes_groups_df` reads it. A record the object holds already
  with its `pts` keeps the names it had.

scanpy and anndata have no other form for either, so the row says it, once:
a Marker genes row its missing shares, and a category's row what the records in
the object call it. Rename the category (`NK-T`) to avoid both.

### 2) User-defined fields → `adata.obs` columns

One column per field the session made, named by the field's key:

- a categorical field: a `category` column with the field's categories in
  order; a cell with no category is missing;
- a continuous field that holds its own numbers (a notebook pushed it, or it is
  a copy of a pushed or a computed field): `float32` or `float64`, as the viewer
  holds them, `NaN` for no value;
- a copy of a numeric column of the dataset, or of a gene: the session names
  the column, and it is read from the object: an obs column, a
  column of an `obsm` element (`X_pca[3]`), or a gene found by name among the
  gene names the session's `dataMapping` shows (made unique with the shared
  rule), read from the mapping's expression matrix — `X`, `raw.X`, or a
  layer; a protein shown beside them (`prot:CD3`) is read from its own
  modality. A field you pushed or computed under the same name is never read
  for it. Where the object has no such column or gene
  the copy alone is `not-applied`, and its note says why.
  The copy is written in the type the viewer holds the column it copies: `float64` for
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
value at the step differs from the history's opening is one `presentation`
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

Each apply that writes something, and each pull from a viewer that renames
something, appends one record to
`adata.uns["cellucid"]["history_applied"]`, a JSON text (a `str`, which
`.h5ad` and Zarr files hold as it is) of a list of records, oldest first.
`cellucid.history_applied(adata)` reads it:

```python
cellucid.history_applied(adata)[-1]
# {"session_sha256": ..., "history": "t1", "branch": "b1", "step": "s7",
#  "applied_at": "2026-11-04T09:12:44.512Z", "cellucid_version": ..., "package": "python",
#  "columns": [...], "renamed": [...], "skipped": [...],
#  "expression": {"normalize": True, "log1p": True,
#                 "target": {"rule": "fixed", "sum": 10000, "cells": None}}, "session": None}
```

`session_sha256` names the session file (None for a pull, which reads none),
`columns` are the columns it wrote (an earlier apply's columns are the ones
a later apply replaces only with `overwrite=True`), `renamed` each rename it
applied (`kind`, `column`, `from`, `to`), `skipped` each row not applied
(`kind`, `name`, `note`), `expression` the expression values the genes were
shown in at the step (recorded, never applied; None when the session holds
none), and `session` the session file itself (base64) with
`keep_session=True`, so the history can be rebuilt from the object alone.
The R package's `cellucid_history_applied()` reads the same records. For R, write
the object as `.h5ad`: a Zarr store loses values on the way
({doc}`which, and why <../../r_package/d_viewing_loading/06_hooks_selection_and_sessions>`).

An element by a grouping (a PAGA, its groups' sizes, a dendrogram) whose
grouping column, as the apply leaves the object, no longer holds the
categories it was computed on is left out with a note that names no method
("Computed by the 12 groups obs['leiden'] had; it now has 11. Compute it again
on the column as it is now."): `not-applied` when the apply would write it,
and `remove` when an earlier apply wrote it and this one replaces or relabels
its column (a cut's `leiden_R` applied with `overwrite=True` over the
sub-clustering's takes the sub-clustering's `uns['dendrogram_leiden_R']` off
the object), so `sc.pl.dotplot(..., dendrogram=True)` never reads a tree of
other groups. One whose column the apply leaves as it was stays. Clusters that
are numbers are told apart by their cells: as many clusters of another run under
the same name are other groups, for these elements and for a Marker genes or
Enrichment result alike ({ref}`why <numbered-clusters-in-an-object>`). When the
grouping is a {ref}`field of the person's own <compute-own-fields>` (made from
highlight pages, merged, duplicated or pushed), which the same apply writes as a
column, the element is held to its cells: it is written, under the name the
field has now, while every cell it was computed on is in the group it was in,
whatever its categories are called now. When a category was merged or deleted since, or cells changed
group, it is left out and the note says so. The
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
| The step | the history, branch and step must be in the session; a step named with a branch must be on its path |
| Cell order on file | an `AnnData` in a Cellucid-ready file's stored order is refused |
| `datasetId` | not checked: it says how the dataset was opened (a file's name, its address, `dataset_id=`), not what it holds |
| `cellCount` | must equal `adata.n_obs`; for a session saved on a subsample, `adata.n_obs` must be the cells it was drawn from |
| `dataMapping` | every key it names must exist on `adata` (for a MuData, its modality too) |
| `varCount` | must equal the gene count of the mapped axis: `adata.raw.n_vars` for `expression: "raw"`, `0` when the mapping reads no expression, else `adata.n_vars` |
| `cellOrder` | `adata` must have the embedding it names, and the cell-order digest of its stored values over the session's cells must be the session's; when it names none, the digest is of `adata.obs_names` |
| The step's fields | the obs columns and genes the step's views color by or filter on, and its highlight groups are bound to, must exist; all missing ones are named in one error |
| The fields' values | not refused, warned (`UserWarning`): the obs columns in which the object's cells carry other labels or numbers than the session's did when it was saved (`session.field_values`), named in one sentence; highlights, fields and results made from them are applied as they were saved. The order of the categories, a category without cells, and names an earlier apply wrote make no difference |
| The priority-order column | no row may write, rename or replace `obs['cellucid_original_position']`, nor rename another column onto it (it holds each row's original position in a file stored in priority order); a plan that would is refused, dry runs included |

The fingerprint's `name` is not checked: it is the dataset's display name (or
null), for messages. The manifest's `requires` (`session.requires`) is the
shown state's fields; an apply checks the chosen step's own (`plan.requires`).
A value of the state this version does not read is refused, never applied in
part. A mismatch raises {class}`~cellucid.RoundTripError` before the target is
changed.

A file written by a newer Cellucid than the package is refused with: "This
session was written by a newer Cellucid (X) than this package reads (Y);
update the Cellucid package to read it."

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
- **Its digest is checked**, over the cells the session was saved on: a
  mismatch means the rows are other cells, or in another order, and the apply
  is refused. A digest is a sum over the cells, so a mismatch says that the
  cells differ, not which.
- **Over the obs names it is checked** against `adata.obs_names` as they are:
  an object whose cells were reordered, or renamed (for example by
  `obs_names_make_unique()` after the session was saved), is refused, and the
  refusal says the cell names differ.
- **An object without that embedding** (or with fewer columns of it) is
  refused: its cells cannot be confirmed to be the session's.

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

### Symptom: a row is `not-applied`

Read its `note`. A column the object already has that Cellucid did not write
is never replaced: rename or drop that column, or leave the row. A column an
earlier apply wrote with other values is replaced with `overwrite=True`.

### Symptom: expected columns weren’t added

They may have been made after the step you applied, or on another branch or
history. Confirm the state at that step holds them:

```python
state = session.history().step("s4").state()
state["highlights"]["pages"], state["field-overlays"]["userFields"]
```

## Next steps

- Getting a session from a viewer: {doc}`10_session_bundles_request_session_bundle`
- Which way to bring your work back: {doc}`../../web_app/l_sessions_sharing/14_bring_your_work_back`
- Why it is made this way: {doc}`../b_concepts_mental_models/05_sessions_to_anndata_design`
