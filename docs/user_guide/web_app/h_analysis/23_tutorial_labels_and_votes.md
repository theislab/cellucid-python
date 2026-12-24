# Tutorial: cell types a model predicts and a colleague votes on

**Audience:** anyone with a dataset that has no cell type labels yet
**Time:** about 15 minutes, and a few more for your colleague
**What you’ll do:** open a dataset without labels, let a trained model name its
cells, find the names not to trust, see which cell types may signal to each other,
then put the names to a vote in a GitHub repository and build the labels the group
agrees on

**Prerequisites:**
- A browser. The data is the **10k PBMCs, healthy donor (10x Genomics)** sample; a
  dataset of your own works the same way, with a model of its tissue
- For the vote (steps 6 to 8): a GitHub account each, and an annotation repository
  ({doc}`../j_community_annotation/02_author_guide`). Steps 1 to 5 need neither

A model says what the cells look like. It cannot say that they are that: a type it
never saw gets the nearest name it knows. So its names are a proposal here, and
people decide.

:::{admonition} The data and the model
:class: note

*10k PBMCs from a Healthy Donor (v3 chemistry)*, 10x Genomics, 2018, under CC BY 4.0
({doc}`16_tutorial_counts_to_clusters` says more). It holds counts and nothing else.
The model is CellTypist’s `Immune_All_Low`, trained on immune cells of many tissues,
for non-commercial use; cite
[Domínguez Conde et al. (2022)](https://doi.org/10.1126/science.abl5197).
:::

---

## 1. Open the file, and make clusters

Choose **10k PBMCs, healthy donor (10x Genomics)** among the samples of the window
Cellucid begins with (with another dataset open: **Session › Open data › Sample
dataset**). The view is empty, because the file has no embedding.

1. Press **Make a UMAP**, then **Run**: a gene selection, PCA, neighbors and a UMAP,
   with their defaults.
2. Open **Compute › Clustering** and press **Run**. The cells are colored by the
   Leiden clusters, `leiden`: numbers without names.

{doc}`16_tutorial_counts_to_clusters` does the same step by step, and leaves the poor
cells out first. Do that with data of your own.

## 2. Let a model name the cells

1. Open **Compute › Cell types**, at the **Method** *Cell type prediction*.
2. Beside **Model**, press **Choose…** and pick **Immune_All_Low** under Human. Each
   model says how many types it knows; type a tissue to find the models of it. The line
   under the one you pick has its license, and its (i) the rest.
3. Leave **Vote within** on *Automatic* and press **Run**. The model is downloaded
   once; your data go nowhere.

Each cell now has a label of its own (`predicted_labels`), its confidence
(`conf_score`), and the label most cells around it were given (`majority_voting`).
The view is colored by the last, and the legend says where the names come from:
`Predicted · Immune_All_Low`.

## 3. Find the names not to trust

Open **Computed** and the result `majority_voting`.

- **Vote of each cluster** has a bar for each small group of cells, the least sure
  first: the share of its cells that agree with its label. A short bar is a group the
  model splits between two types.
- **Why a cluster has its label** shows the genes that speak for the label over the
  one that came second. Do you know them as markers of that type?
- **Use › Highlight the unsure cells** marks the cells under 0.5 confidence. Are they
  spread out, or are they one population? A population of its own that the model is
  unsure of may be a type it does not know.

In blood, monocytes and B cells are easy and the kinds of T cells are hard, for a
model as for a person: read the T cell clusters first.
{ref}`The method’s page <compute-celltypist>` says what the confidence means and what
a dataset with few genes does to it.

## 4. Check with marker genes

In **Genes › Dot plot**, group by `majority_voting` and add genes you trust: `CD3D`
(T cells), `CD8A`, `MS4A1` (B cells), `NKG7` (NK cells), `LYZ`, `FCGR3A` (monocytes),
`PPBP` (platelets). A label whose cells lack its marker is wrong, whatever its
confidence ({doc}`13_analysis_mode_dot_plot`).

## 5. Which types may signal to each other

1. Open **Compute › Ligand-receptor**, set **Cell types** to `majority_voting` and
   press **Run**.
2. Open **Communication**. The stronger a square’s color, the more ligands of the
   row’s type meet a receptor of the column’s type.
3. Press a square to read which ones: each interaction of the two types is a bar.
   Press a bar, then, under the plot, one of its genes at **Color by**, to see on the
   cells who expresses it.

This says that both genes are expressed, not that a signal passes
({doc}`22_analysis_mode_communication`).

## 6. Put the names to a vote

You vote on clusters, not on single cells: open `leiden`, and give each cluster the
label most of its cells were given.

1. Open **Community annotation**, press **Connect repo** and connect your annotation
   repository. For a dataset it does not list yet, Cellucid asks *Set up this dataset
   for annotation?*: press **Connect**. You are its author, and your first **Publish**
   adds the dataset.
2. Under **Annotated columns**, choose `leiden` and press **Add**.
3. Color by `leiden` and press a cluster in the legend. In **Community voting**, press
   **From Immune_All_Low…** and read the list: each cluster, its label, how many of its
   cells have it. Press **Suggest … labels**.
4. Look at the clusters step 3 made you doubt. Delete a suggestion you do not believe
   and write your own, with the genes that made you think so.
5. Press **Publish**.

Nobody has voted yet, the model included: every cluster stays **Pending** until a
person votes for a label ({ref}`annotation-from-a-prediction`).

Then save your session (**State › Save… › Save file**) and send it to your colleague
with the name of the repository. Your clusters are in your browser, not in the data
file, so your colleague needs them ({ref}`annotation-computed-column`).

## 7. What your colleague does

1. Open the same dataset, then your session file (**State › Open…**): your UMAP,
   clusters and predictions are there, and nothing is computed again.
2. Open **Community annotation › Connect repo** and choose the repository.
3. Color by `leiden`, press a cluster, read the suggestion and its evidence, and vote:
   for it, against it, or for a label of their own.
4. Press **Publish**.

{doc}`../j_community_annotation/01_annotator_guide` has all of it.

## 8. The labels you agree on

Press **Pull latest** in **GitHub sync…**. The legend shows the label each cluster has
now, and its votes. When the group is done, open **Consensus column** and press
**Build derived column**: `community_leiden` holds the agreed label of each cluster,
`Pending` where too few people voted and `Disputed` where they disagree.

It is a column like any other. Color by it, compare it with the prediction (**Compute ›
Clustering**, method *Agreement*), or run **Ligand-receptor** on it, now with names
people stand behind.

## 9. Keep it, in Python too

**⋯ › Save AnnData with this state…** in the **History** writes a file with every
column. Or put the session onto your own object, computing nothing:

```python
import scanpy as sc, cellucid

adata = sc.read_10x_h5("pbmc_10k_v3_filtered_feature_bc_matrix.h5")
cellucid.apply_cellucid_session_to_anndata(adata, "pbmc.cellucid-session", dry_run=False)
adata.obs[["leiden", "majority_voting", "conf_score", "community_leiden"]]
adata.uns["liana_res"]                                   # the interactions, as LIANA names its columns
```

The steps are functions of a notebook’s viewer as well
({doc}`../../python_package/e_jupyter_hooks/06_python_to_frontend_commands`; in R,
{doc}`../../r_package/d_viewing_loading/06_hooks_selection_and_sessions`).

## Or ask an agent

The chat’s agent does steps 2 to 5 when asked, and you read along
({doc}`../g_agents/01_chat_bar`):

> Name the cell types with a CellTypist model that fits this tissue, and tell me which
> labels you would not trust, and why.

> Which ligand-receptor pairs between monocytes and NK cells stand out?

It can send suggestions to the repository too: you are asked first, and each of them
then carries your vote.

---

## Related pages

- The method, its options and its limits: {ref}`compute-celltypist`
- The two plots of ligands and receptors: {doc}`22_analysis_mode_communication`
- The whole round of an annotation, in pictures: {doc}`../j_community_annotation/04_lifecycle_walkthrough`
- Models, gene sets and files of your own: {doc}`20_gene_set_library`
- From a raw 10x file to clusters, step by step: {doc}`16_tutorial_counts_to_clusters`
