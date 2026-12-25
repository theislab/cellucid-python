# Compute: the methods

**Audience:** wet lab + computational users (anyone who would otherwise run scanpy first)
**What you’ll learn:**
- What each Compute method calculates, and what it adds to the dataset
- Which options matter, and what the numbers and plots a result answers mean
- Which expression matrix a method reads, and what reading it costs
- Where a result differs from what it stands for (scanpy’s, or another package’s), and why

**Prerequisites:**
- A dataset loaded. It needs no embedding and no latent space: a count matrix
  with its cells and genes is enough (a 10x `.h5`, a MatrixMarket folder, an
  AnnData with nothing in `obsm`), and Prepare computes the rest
- For a trajectory, a starting point you can name: a category of a field (a
  progenitor type) or a cell you can click

---

## What Compute is

The analyses of this panel answer a question with a table or a plot. **Compute
is different: it calculates new data and adds it to the dataset**, as scanpy
does: quality numbers of each cell, each cell's size factor, a gene selection, principal components, the
batches' differences evened out, a neighbor graph, an embedding (UMAP, t-SNE, ForceAtlas2), the density of cells
in an embedding, a column of clusters (or of sub-clusters, or one a
resolution), a tree of the clusters, a pseudotime with the fates
of each cell, a graph of the clusters, the genes that change along a process,
where each cell's expression is heading,
a score of each cell for a gene list or the cell cycle, how active each pathway
and transcription factor is in each cell, which cells carry a tumor's gains and
losses of chromosome arms, which ligands and receptors the cell
types express together, each cell's doublet score, how much of each cell is
ambient RNA, how much of
each cell's neighborhood a layout keeps, how cleanly a labeling's categories
keep together, a labeling carried to the cells with no
label, two labelings compared, how well the batches mix, where the cells
of one condition are more than another's, how far each knockout or drug of a
screen moved its cells, the cells mapped onto a
reference dataset, with its labels and a place on its embedding, and the cell
types a trained model gives the cells.
What it adds is data like
any the file stores. You color and filter by a computed column, show a
computed embedding in a view, draw a computed graph’s edges, run Marker genes
on computed clusters, save it in a session and write it into a saved AnnData.

Each method stands for one scanpy function (or, where scanpy has none,
another package's, such as Palantir's, scVelo's, CellRank's, bbknn's, decoupler's, infercnvpy's, LIANA's, CellTypist's, scikit-learn's,
scib's, squidpy's, miloR's or pertpy's, or one published rule) and takes that function’s parameters under
their scanpy or Palantir names, so a result can be said in a line or two of
code. The exact list of options,
defaults, keys and numbers of every method is
{doc}`15_compute_method_reference`, which is generated from the app’s own
method list. Where this page says a result is a package's bit for bit, it
means that package run on Linux on x86-64, where Cellucid's reference numbers
are made (an AMD EPYC server); the same package on another processor, such as
an Apple silicon Mac, can round some sums differently and differ in the last
bit. {doc}`16_tutorial_counts_to_clusters` walks the methods in order
on a raw 10x file, from counts to named clusters, and
{doc}`17_tutorial_trajectory_pancreas` walks the trajectory methods on the
Pancreas sample, from a root to the genes that switch on along each lineage,
and {doc}`18_tutorial_refine_atlas` refines the Suo atlas at full size: a cell
type sub-clustered by drawing on the plot, doublets checked by sample, and the
result saved into the folder it was opened from.
{doc}`27_tutorial_surface_proteins` clusters cells by their RNA and surface
proteins together and gates them on two proteins.

| Family | Method | Stands for | Adds |
|---|---|---|---|
| Prepare | {ref}`QC metrics <compute-qc-metrics>` | `sc.pp.calculate_qc_metrics` | Each cell’s and each gene’s quality numbers: `obs['total_counts']`, `obs['n_genes_by_counts']`, `obs['pct_counts_mt']`, …, `var['n_cells_by_counts']`, … |
| Prepare | {ref}`QC flags <compute-qc-flags>` | Single-cell Best Practices’ `is_outlier` | Outlier flags: `obs['outlier']`, `obs['mt_outlier']`, `uns['outlier_thresholds']` |
| Prepare | {ref}`Doublets <compute-scrublet>` | `sc.pp.scrublet` (by sample) | Each cell's doublet score and call: `obs['doublet_score']`, `obs['predicted_doublet']`, `uns['scrublet']` |
| Prepare | {ref}`Size factors <compute-normalize-total>` | `sc.pp.normalize_total`'s `norm_factor` (`key_added`) | Each cell's size factor: `obs['size_factor']` |
| Prepare | {ref}`DSB <compute-dsb>` | dsb's `DSBNormalizeProtein` | The surface proteins normalized by the empty droplets: `layers['dsb']`, `obs['dsb_noise']`, `var['dsb_mean']`, `var['dsb_sd']`, `var['dsb_slope']`, `uns['dsb']` of the protein modality |
| Prepare | {ref}`Gene selection <compute-highly-variable-genes>` | `sc.pp.highly_variable_genes` (and scry’s deviance) | `var['highly_variable']` with the flavor’s statistics, `uns['hvg']` |
| Prepare | {ref}`PCA <compute-pca>` | `sc.pp.pca` | A latent space: `obsm['X_pca']`, `varm['PCs']`, `uns['pca']` |
| Integration | {ref}`Harmony <compute-harmony>` | harmonypy’s `run_harmony` | A latent space with the batches moved onto each other: `obsm['X_pca_harmony']`, `uns['harmony']` |
| Integration | {ref}`BBKNN <compute-bbknn>` | bbknn’s `bbknn.bbknn` | A neighbor graph that joins the batches: `obsp['bbknn_distances']`, `obsp['bbknn_connectivities']`, `uns['bbknn']` |
| Integration | {ref}`ComBat <compute-combat>` | `sc.pp.combat`, then `sc.pp.pca` | A latent space of the values with the batches evened out: `obsm['X_pca_combat']`, `varm['PCs_combat']`, `uns['pca_combat']`, and the correction of each gene, `varm['combat_scale']` and `varm['combat_shift']` |
| Neighbors and embeddings | {ref}`Neighbors <compute-neighbors>` | `sc.pp.neighbors` | The neighbor graph: `obsp['distances']`, `obsp['connectivities']`, `uns['neighbors']` |
| Neighbors and embeddings | {ref}`Weighted neighbors <compute-weighted-neighbors>` | Seurat's `FindMultiModalNeighbors` | One neighbor graph of RNA and surface proteins together: `obsp['wnn_distances']`, `obsp['wnn_connectivities']`, `uns['wnn']`, and each cell's weight of the RNA, `obs['RNA.weight']` |
| Neighbors and embeddings | {ref}`UMAP <compute-umap>` | `sc.tl.umap` | An embedding: `obsm['X_umap']` (`X_umap_3d` in three dimensions) |
| Neighbors and embeddings | {ref}`t-SNE <compute-tsne>` | `sc.tl.tsne` | An embedding in two dimensions: `obsm['X_tsne']`, `uns['tsne']`, from neighbors of its own (`tsne_neighbors`) |
| Neighbors and embeddings | {ref}`ForceAtlas2 <compute-draw-graph>` | `sc.tl.draw_graph` (`layout='fa'`) | An embedding: `obsm['X_draw_graph_fa']` (`X_draw_graph_fa_3d` in three dimensions), `uns['draw_graph']` |
| Neighbors and embeddings | {ref}`Two values as axes <compute-value-axes>` | NumPy's `column_stack` of the two values | A map of the cells by two genes, proteins or numeric fields, to gate cells on: `obsm['X_<x>_<y>']`, `uns['<x>_<y>']` |
| Neighbors and embeddings | {ref}`Density <compute-embedding-density>` | `sc.tl.embedding_density` | Each cell's density in an embedding: `obs['<basis>_density']` (by groups `<basis>_density_<groups>`), `uns['<basis>_density_params']` |
| Neighbors and embeddings | {ref}`Diffusion map <compute-diffmap>` | `sc.tl.diffmap` | Diffusion components: `obsm['X_diffmap']`, `uns['diffmap_evals']` |
| Neighbors and embeddings | {ref}`Palantir map <compute-palantir-diffmap>` | Palantir’s `utils.run_diffusion_maps` and `utils.determine_multiscale_space` | Palantir’s diffusion maps: `obsm['DM_EigenVectors']`, `obsm['DM_EigenVectors_multiscaled']`, `uns['DM_EigenValues']` |
| Tissue | {ref}`Tissue neighbors <compute-tissue-neighbors>` | squidpy’s `gr.spatial_neighbors_knn` (`_radius`, `_grid`) | Which cells lie beside which in each section: `obsp['spatial_connectivities']`, `obsp['spatial_distances']`, `uns['spatial_neighbors']` |
| Tissue | {ref}`Neighborhood enrichment <compute-neighborhood-enrichment>` | squidpy’s `gr.nhood_enrichment` | Which cell types lie beside which more, or less, than chance: `uns['<cell types>_nhood_enrichment']` |
| Tissue | {ref}`Co-occurrence <compute-co-occurrence>` | squidpy’s `gr.co_occurrence`, in each section | How near each other cells of every two types lie, more or less than chance, at growing distances: `uns['<cell types>_co_occurrence']` |
| Tissue | {ref}`Neighborhood change <compute-neighborhood-change>` | limma’s `eBayes`, of each sample’s log2 ratios | Which cell types lie side by side more, or less, in one condition than in another, across samples: `uns['<cell types>_nhood_change']` |
| Tissue | {ref}`Spatially variable genes <compute-spatial-genes>` | squidpy’s `gr.spatial_autocorr` | Which genes follow the tissue, by Moran’s I: `var['moranI']`, `var['moranI_pval_norm']`, `var['moranI_pval_norm_fdr_bh']` |
| Tissue | {ref}`Niches <compute-niches>` | scikit-learn’s `KMeans`, of the cell types around each cell in squidpy’s graph | The cells in groups by what lives around them: `obs['niche']`, `obsm['X_niche_shares']`, `uns['niche']` |
| Tissue | {ref}`Sections in a grid <compute-arrange-sections>` | NumPy's and pandas' shift of each section into a grid | The sections of a tissue beside each other: `obsm['<basis>_sections']`, `uns['<basis>_sections']` |
| Clustering | {ref}`Leiden <compute-leiden>` | `sc.tl.leiden` | A column of clusters: `obs['leiden']` (`leiden_r<resolution>`, one a resolution of a ladder; `leiden_R` for a sub-clustering) |
| Clustering | {ref}`Dendrogram <compute-dendrogram>` | `sc.tl.dendrogram` | A tree of a labeling's groups: `uns['dendrogram_<groups>']` |
| Clustering | {ref}`Label propagation <compute-label-propagation>` | scikit-learn's `LabelSpreading` | A labeling carried to the cells with no label, with each cell's confidence: `obs['<labels>_propagated']`, `obs['<labels>_propagated_confidence']` |
| Clustering | {ref}`Labeling agreement <compute-label-agreement>` | scikit-learn's `adjusted_rand_score` and `normalized_mutual_info_score` | Two labelings compared, each category matched and each cell flagged: `obs['<labels>_vs_<reference>_agreement']`, `uns['<labels>_vs_<reference>_agreement']` |
| Trajectory | {ref}`DPT <compute-dpt>` | `sc.tl.dpt` | A diffusion pseudotime from a root: `obs['dpt_pseudotime']`, `uns['iroot']` |
| Trajectory | {ref}`PAGA <compute-paga>` | `sc.tl.paga` | A graph of the groups of a labeling: `uns['paga']`, `uns['<groups>_sizes']` |
| Trajectory | {ref}`Palantir <compute-palantir>` | Palantir’s `core.run_palantir` | A pseudotime with each cell’s fates: `obs['palantir_pseudotime']`, `obs['palantir_entropy']`, `obsm['palantir_fate_probabilities']`, `uns['palantir_waypoints']` |
| Trajectory | {ref}`Gene trends <compute-gene-trends>` | Palantir’s `presults.compute_gene_trends` | Each gene’s trend along a pseudotime or any numeric field: `varm['gene_trends_<lineage>']`, `var['gene_trend_strength_<lineage>']`, `var['gene_trend_peak_<lineage>']` |
| Trajectory | {ref}`RNA velocity <compute-velocity>` | scVelo’s `tl.velocity`, `tl.velocity_graph` and `tl.velocity_embedding` | Where each cell is heading, as arrows on a layout: `obsm['velocity_<basis>']`, `obs['velocity_confidence']`, `obs['velocity_length']`, each cell's `obs['velocity_spliced_counts']` and `obs['velocity_unspliced_counts']`, `var['velocity_genes']`, `var['velocity_gamma']`, `var['velocity_r2']`, `uns['velocity_params']` |
| Trajectory | {ref}`Velocity fates <compute-velocity-fates>` | CellRank’s `kernels.VelocityKernel`, `kernels.ConnectivityKernel` and `estimators.GPCCA` | The chance that each cell’s velocity leads to each terminal state you name: `obsm['velocity_fate_probabilities']` |
| Scores | {ref}`Gene score <compute-score-genes>` | `sc.tl.score_genes` (and the mean, median, mean z-score or UCell) | Each cell's score for a gene list: `obs['<list>']`, `uns['<list>']` |
| Scores | {ref}`Cell cycle <compute-score-genes-cell-cycle>` | `sc.tl.score_genes_cell_cycle` | Each cell's S and G2/M scores, its phase and how sure it is: `obs['S_score']`, `obs['G2M_score']`, `obs['phase']`, `obs['phase_agreement']`, `uns['cell_cycle']` |
| Scores | {ref}`Activity <compute-ulm>` | decoupler's `mt.ulm` (PROGENy, CollecTRI or your own network) | Each cell's score for every pathway or transcription factor: `obsm['<network>_ulm']`, `uns['<network>_ulm']` (on request `obsm['<network>_ulm_padj']`) |
| Scores | {ref}`Copy number <compute-copy-number>` | infercnvpy's `tl.infercnv` (inferCNV's approach), then `tl.pca` | How far each cell is from normal cells along the genome: `obs['cnv_score']`, `obsm['cnv_arms']` (a column a chromosome arm), `obsm['X_cnv_pca']`, `uns['cnv']` (each group's mean of every window), `uns['cnv_params']` |
| Scores | {ref}`Gene programs <compute-gene-programs>` | cNMF's `prepare` to `consensus` | Sets of genes that move together, and the share of each cell's expression that is of each: `obsm['X_cnmf']`, `varm['cnmf_scores']`, `uns['cnmf']` (`cnmf_k<number>`, one a number of programs) |
| Ligand-receptor | {ref}`Ligand-receptor <compute-liana>` | LIANA's `mt.rank_aggregate` (LIANA's consensus list, CellPhoneDB's or your own) | The ligands and receptors the cell types express together, ranked: `uns['liana_res']` (a row for each source, target, ligand and receptor), `uns['liana_res_params']` |
| Quality | {ref}`Hashtag samples <compute-hashtags>` | Seurat's `HTODemux` | The sample of each cell by the hashtag antibody it was stained with, and the cells of two samples: `obs['hash.ID']`, `obs['HTO_classification']`, `obs['HTO_classification.global']`, `obs['HTO_margin']`, `uns['hashtags']` of the hashtags' modality |
| Quality | {ref}`Ambient RNA <compute-decontx>` | decontX’s `decontX` (by sample) | How much of each cell is ambient RNA, and which genes it is made of: `obs['decontX_contamination']`, `obs['decontX_clusters']`, `varm['decontX_ratio']`, `varm['decontX_ambient']`, `uns['decontX']` |
| Quality | {ref}`Layout quality <compute-layout-quality>` | Kobak & Berens' neighbor preservation (scikit-learn's nearest neighbors) | Each cell's share of its nearest cells a layout keeps: `obs['<basis>_quality']` (with Split `<basis>_torn`, `<basis>_crushed`; two layouts compared, `<basis>_vs_<basis2>_quality`), from neighbors of its own (`layout_quality_neighbors`) |
| Quality | {ref}`Label purity <compute-label-purity>` | NumPy's sums of the graph by category | Each cell's share of its neighbors' weight of its own category: `obs['<labels>_purity']` |
| Quality | {ref}`Batch mixing <compute-batch-mixing>` | scib's `ilisi_graph` and `clisi_graph` | Each cell's local inverse Simpson index of a batch field and of cell types: `obs['<batch>_lisi']`, `obs['<labels>_lisi']`, from neighbors of its own (`batch_mixing_neighbors`); both again in the latent space before an integration, `<batch>_lisi_before` and `<labels>_lisi_before` |
| Conditions | {ref}`Condition enrichment <compute-condition-enrichment>` | miloR's `testNhoods` (Milo) | Each cell's change and call across samples of two conditions: `obs['<condition>_enrichment_logfc']`, `obs['<condition>_enrichment_significant']`, `uns['<condition>_enrichment']`, `uns['<condition>_enrichment_index']`, from neighbors of its own (`condition_enrichment_neighbors`) |
| Perturbation | {ref}`Perturbation strength <compute-edistance>` | pertpy's `tl.DistanceTest('edistance')` | How far the cells of each perturbation of a screen lie from the control's, with a test: `uns['edistance']` (a row a perturbation: its cells, distance, p and adjusted p), `uns['edistance_params']` |
| Perturbation | {ref}`Perturbed cells <compute-mixscape>` | pertpy's `tl.Mixscape` | Which cells of each perturbation are perturbed, and which escaped it: `obs['mixscape_class']`, `obs['mixscape_class_global']`, `obs['mixscape_class_p_ko']`, `uns['mixscape']` (a row a perturbation: its cells, the genes it changes, its perturbed cells and their share), `uns['mixscape_params']` |
| Cell types | {ref}`Cell type prediction <compute-celltypist>` | CellTypist's `annotate` (its models from the library, or your own) | Each cell's type by a model trained on annotated cells, and one label for each cluster by the vote of its cells: `obs['majority_voting']`, `obs['predicted_labels']`, `obs['conf_score']`, `obs['second_label']`, `obs['second_score']`, `uns['celltypist']`, `uns['celltypist_clusters']`, `uns['celltypist_cluster_genes']` (on request `obsm['celltypist_probabilities']`) |
| Cell types | {ref}`Reference mapping <compute-ingest>` | `sc.tl.ingest` | The cells mapped onto a reference dataset: its labels carried over with each cell's confidence, the cells' projection on its components and their place on its embedding: `obs['<labels>']`, `obs['<labels>_confidence']`, `obsm['X_pca']`, `obsm['<embedding>']`, `uns['ingest']` |

**A method computes what it needs first.** UMAP, ForceAtlas2, Leiden
clusters and a diffusion map are computed from a neighbor graph, and t-SNE
from neighbors of its own; neighbors, Harmony and BBKNN from a latent
space, weighted neighbors from two, of the genes and of the proteins; PCA
and ComBat from a gene selection. When the dataset has none of what a method
reads, it is computed first with its defaults, on the same cells, each as a
step of its own in the history: on a raw count matrix, UMAP alone computes a
gene selection, PCA and neighbors before it. QC flags compute QC metrics
first in the same way; t-SNE its own neighbors (`tsne_neighbors`, three
times its perplexity), kept and read again while only its layout's options
change; neighborhood enrichment, neighborhood change and spatially variable
genes the tissue neighbors of their cells and sections; DPT a diffusion map, Palantir its diffusion maps, PAGA
Leiden clusters when the dataset has no categorical field, the dendrogram
Leiden clusters and PCA where the dataset has none, gene trends a gene
selection, RNA velocity and its fates a gene selection and a neighbor graph, label purity and label propagation a neighbor graph; layout
quality, batch mixing and condition enrichment neighbors of their own
(`layout_quality_neighbors` at its Neighbors, `batch_mixing_neighbors` three
times its perplexity, `condition_enrichment_neighbors` at Milo's 30), kept and
read again as t-SNE's are; reference mapping a gene selection and PCA on the
reference, when it stores no components, kept with the reference and never a
step of the dataset open's history ({ref}`compute-ingest`). Run a step yourself only to choose its options (the flavor of the
gene selection, the number of components, the latent space neighbors compare
cells in). Some things are never computed first, because only you can say
them: a pseudotime's **root** ({ref}`compute-root`); for gene trends, a
pseudotime where the dataset has none; for RNA velocity and its fates, the unspliced counts, and for the fates the terminal states; a gene score's list; the field that
says which sample each cell was captured in, for doublets and condition
enrichment; the cells copy number takes as normal; the labeling label propagation carries and the two labeling
agreement compares; the labeling label purity judges, where the dataset has
no categorical field; the batch field of a correction and of batch mixing; condition enrichment's
condition; the dataset reference mapping maps onto; and the model cell type
prediction reads (the row says `Needs a root`, `Needs a pseudotime`, `Needs unspliced counts`, `Needs a gene
list`, `Needs a sample field`, `Needs a labeling`, `Needs a reference`,
`Needs a batch field`, `Needs a condition`, `Needs normal cells` or `Needs a model`).

**The same result everywhere.** A result depends on the data, the options and
the seed, and on nothing else: not on the browser, not on the number of cores,
not on whether the page shares memory with its workers, not on whether the
file stores its matrix by cells or by genes. That is what lets a result be
found again instead of computed again, be replayed on another machine, and be
named in a methods section. Every NaN of a result is the same NaN in
every browser: a NaN the file stores comes back as that NaN, whatever sign or
payload it had, so R's NA comes back as NaN, which `is.na()` finds (and
`is.nan()` too).

**Each result answers numbers** about itself (how many cells, how many
outliers, how many genes were candidates, how much variance the components
explain, how well the neighbor search did), **draws the plots** its options
are chosen by ({ref}`compute-diagnostics`), and says in a sentence when
something about it should be known before building on it.

(compute-running)=
## Running a method

Compute is the last section of the Analysis panel. It has **one row a family
of methods** (Prepare, Integration, Neighbors and embeddings, Tissue, Clustering,
Trajectory, Scores, Quality, Conditions, Perturbation, Cell types,
Ligand-receptor) and a last row, **Computed**, that lists what was computed. One row of the panel is open at a
time, as for the analyses.

```{figure} ../../../_static/screenshots/analysis/compute-prepare-row-pca.png
:alt: The Prepare row open on PCA on the 10k PBMC sample: the Method select, Normalized to with 10,000 and Median, the Components and Only the selected genes options, the status line with its time, and Run.
:width: 488px

The **Prepare** row open on PCA: its method, **Normalized to** (shown because
PCA normalizes the counts at its options), the options that matter most, and
the status line with its (i) above **Run**.
```

An open family row shows, top to bottom:

1. **Method**, when its family has more than one (Prepare offers QC metrics,
   QC flags, Doublets, Size factors, Gene selection and PCA; Integration offers
   Harmony, BBKNN and ComBat; Neighbors and embeddings offers Neighbors, Weighted
   neighbors, UMAP, t-SNE, ForceAtlas2, Two values as axes, Density, Diffusion map
   and Palantir map; Tissue offers Tissue neighbors, Neighborhood enrichment,
   Co-occurrence, Neighborhood change, Spatially variable genes, Niches and Sections
   in a grid; Clustering offers Leiden, Dendrogram, Propagation and Agreement;
   Trajectory offers DPT, PAGA, Palantir, Gene trends, RNA velocity and Velocity
   fates; Scores offers Gene score, Cell cycle, Activity, Copy number and Gene
   programs; Quality offers Ambient RNA, Layout quality, Label purity and Batch
   mixing; Perturbation offers Perturbation strength and Perturbed cells; Cell types
   offers Cell type prediction and Reference mapping; Conditions and
   Ligand-receptor have one each). Its (i) says what the method chosen
   does and when to take it; a family with one method says it behind the (i) of
   the row itself.
2. **Normalized to** (*10,000* or *Median*), when the method at its options
   scales each cell’s counts to a common total: size factors, gene selection
   by seurat or cell_ranger, PCA on log-normalised values. It is the session’s
   **Expression values** target ({ref}`compute-reading-the-matrix`), not an
   option of the method, so it is shown once, above the options.
3. **The options that matter most**, then **More options** for the rest.
   Every option has an (i) that says what it does. Nothing is recorded while
   you change options: the form is a draft. An option chosen from the data
   (a matrix, a sample field, a gene selection, an earlier result) is one
   list with **Automatic** first, and Automatic says what it reads now:
   `Automatic: layers['counts']`, `Automatic: sample`. The fields you made or
   pushed stand under **Your fields** ({ref}`compute-own-fields`). A field you
   renamed is listed, and named by the row, under the name you gave it; what a
   result read keeps the file's name for it, as its code needs. A choice the data
   rules out stays in the list, off, with the reason beside it: on a matrix
   that holds no counts, the gene-selection flavors that model counts say
   `needs counts`. The gene-family chips of QC metrics say how many genes of
   the matrix each family names (`Mitochondrial (13)`). A pseudotime's
   **Root** is a control of its own ({ref}`compute-root`), and so are
   the **Terminal states** of Palantir and of Velocity fates
   ({ref}`compute-terminal-states`).
4. **The cells line**, only while the view hides cells or the run takes fewer
   than all: `10,084 of 11,769 cells`, how many of the open cells it would be
   computed on. It stays there whatever the line under it says, and that line
   then leaves the cells out. **Cells** starts on **Automatic**: the visible
   cells while the view hides any, else every open cell
   ({ref}`which cells a run takes <which-cells-a-run-takes>`). Of a highlight page
   or some categories the line says how many of theirs:
   `1,204 of 1,530 shown in Monocytes` ({ref}`a page or a category while cells are
   hidden <a-page-while-cells-are-hidden>`).
5. **The status line**: one short line that says what a run would need and
   what it would cost on this computer, before you start it. The time is
   rounded to its largest unit (`~12 min`); the (i) has it exactly.
   - `11,769 cells · ~4 s`: it runs on these cells, in about this time.
   - `1,204/2,000 genes · ~4 s`: the data hold 1,204 of the 2,000 genes
     the result rests on: those of the model, the network or the list of
     pairs ({ref}`how genes are matched <how-genes-are-matched>`), or in
     reference mapping those the reference's components are made of
     ({ref}`the genes <compute-ingest-genes>`). With under half of a file's
     genes held the line warns, whatever is computed first; of a reference's no
     share tells right labels from wrong ones, so the number is said alone.
   - `Up to 2,000 genes · ~4 s`: the file that names them is not in
     this browser yet; how many the data hold is known once it is.
     - `First neighbors · ~12 s`: the dataset has no neighbor graph, or
       has one of other cells than the run takes
       ({ref}`compute-reads-of-other-cells`), so **Run** computes neighbors
       first; the time is for both, and the (i) says which of the two it is. A
       line that starts with `First` leaves you nothing to do; one that starts
       with `Needs` names what you have to choose, and Run is off until you have.
     - `First PCA · ~9 s`: one step is computed first, named.
     - `First 3 steps · ~25 s`: two steps or more are computed
     first (a UMAP of a raw count matrix: gene selection, PCA, neighbors);
     their names are behind the (i).
   - `First PCA, or a latent space`: neighbors would compute PCA first
     (with the gene selection it reads), but the dataset stores an `obsm`
     array that could be the latent space under a name Cellucid does not
     recognize (`X_custom`); the (i) names it and says how long PCA would
     take, and choosing it in **Latent space** computes nothing first.
   - `Updates 1 step first · ~15 s`: what it reads (the graph, or the
     diffusion map of a pseudotime) was computed from something that has
     changed since, so it is computed again first, with the options you gave
     it then (Palantir's diffusion maps of 20 components stay maps of 20);
     the (i) names it. One you chose by name is read as it is.
   - `Result out of date · about 2 s`, a warning: something the run reads
     as it is was computed from what has changed since: one you chose by name,
     or the PAGA a layout starts from, which a layout never computes. The (i)
     names it, and so does the notification when the run ends. `Graph out of
     date` and `Input out of date` say it of what else a run reads.
   - `Graph of other cells · ~2 s`, a warning: the graph you chose, or
     one of your file that cannot be made again, was made on other cells than
     the run takes, and is read as it is; the (i) says how many it was made on
     and what is left of it
     ({ref}`compute-reads-of-other-cells`). `Genes of other cells`, `Result of
     other cells` and `Input of other cells` say it of what else a run reads.
   - `Reads 1.4 GB · ~40 s`: its passes over the expression matrix
     download this much of a file opened from a link (what this browser
     keeps of it already is not counted).
   - `11,769 cells · computed already`: the result is kept in this browser;
     Run shows it.
   - `11,769 cells · up to 9 s`: the data decide how much of the work
     a run does (label propagation stops once its labels settle, Palantir
     once its refinements do, doublets choose each sample's genes as they
     go, reference mapping searches further the farther the cells lie from
     the reference), so the price is of the most it can do. Where Cellucid knows
     what most runs take, the line says that instead, `about 1 h` (gene programs,
     reference mapping), and the (i) says the most this one can take and why
     nobody knows before it runs. The
     run's numbers say what it did, and while the page stays open the same
     result made again is priced at the work that run did.
   - `11,769 cells · from 2 s`: the run finds how large its answer is as it
     goes (Ligand-receptor: which pairs are expressed in which types), and the
     most it could be says little about it. The time and the memory are the
     least it takes; with a hundred cell types a run took a second longer.
     Once its first part has found the size, the line says the time that is
     left.
   - `Needs a root`: the method starts from a root and none is chosen yet
     (DPT, Palantir). No price is asked until one is, and Run is off with
     the same words ({ref}`compute-root`).
   - `Needs a category`: **Categories of…** stands at a field with none of its
     categories checked (Leiden's **Restrict to**, **Cells**, and every other
     option of this kind). Run is off until one is, or until you go back to
     the option's first choice.
   - `Needs two categories`: a comparison's field is chosen and its
     **Reference** or its **Test** is not (condition enrichment).
   - `Needs a gene list`, `Needs a sample field`: a gene score needs its
     list, and doublets the field that says which sample each cell was
     captured in (or **One sample**), which nothing is guessed for. Run is off
     until they are given. So do the other fields only you can name: label
     propagation's and labeling agreement's labelings (`Needs a labeling`,
     `Needs a reference`), the dataset reference mapping maps onto (`Needs a
     reference`) and an embedding of it to place the cells on, where it stores
     none (`Needs an embedding`: choose None), label purity's where the dataset has no
     categorical field to find (`Needs a labeling`), batch mixing's batch field (`Needs a batch
     field`), and condition enrichment's condition and its two categories
     (`Needs a condition`) and its sample field (or **No samples**), and the model
     cell type prediction reads (`Needs a model`).
   - `Needs a second layout`: layout quality's Second layout is left to
     Automatic (the first layout in its other dimension) and the dataset holds
     the first layout in one dimension only: name one, or choose None.
   - `Needs a pseudotime`: gene trends follow a pseudotime and the dataset
     has none, computed or stored. One is never computed first, since it
     needs a root: compute DPT or Palantir first, or name a numeric field in
     **Pseudotime**.
   - `No cell to compute on`: the view shows none (or the page chosen is
     empty). Run is off; show some cells, or set **Cells** to *All open cells*.
   - `A value needs correcting`: a box holds a number its option does not
     take, and the (i) says why (`Min cells must be at least 1`). Run does not
     start with the number before it; pressed, it takes you to the box
     ({ref}`how a typed number is read <analysis-typed-number>`).
   - `Cannot run as set`: Run would be refused (no latent space to read and
     none can be computed, a name the file stores). Run is off until the form
     changes.
     What only the values can tell (no cell has a neighbor, every count is 0,
     every cell is at one place of the latent space) ends the run instead: its card
     says why and what to choose, and nothing is added.
   - `May not fit in this browser`: the most memory the run holds, its
     computation and the data read for it together, is more than this page
     may use; the (i) says how much, and the most cells that would fit where
     they take less time than the whole run. A
     price is never a refusal; Run stays yours to press.
   - `Could not price this run`: something the price reads could not be read
     (a matrix whose first values did not come back); the sentence is behind
     the (i), Run stays, and the next change of the form prices it again.

   The **(i)** at the end of the line opens the detail: a table of the run
   as it stands (each step, what is made first, what is found computed
   already, the time of each, the cells, the most memory it holds, how many
   workers it runs on) and, for a run that reads the expression matrix,
   which matrix it **Reads** and whether that holds counts, the **Values**
   computed from, the total they are **Normalized to**, the **Genes**, the
   **Passes over the matrix**, what is **Held while it runs**, what is **Read
   from the file** and what this browser keeps of it; when Run is off or a
   run may not fit, the whole sentence that says why and what would fit.
6. **Run**. Run records one step in the history when the result arrives (and
   one for each thing computed first). Undo takes it back.

**While it runs** the status line says so instead: `Leiden · 42% · ~5 s`,
and **Cancel** stands on the right end of Run. The line says the time left in its
largest unit; the line's (i) lists the run's steps, which one is running
and what it is doing, and the time left in full. A method that goes round
says how far it is: `iteration 4 of up to 10` for Harmony, which stops
sooner once it has settled, `epoch 120 of 500` for UMAP. For UMAP, ForceAtlas2,
gene programs and Ligand-receptor the time left follows from how long
the rounds so far took. A second run waits
its turn and says where it stands: `Queued, 2nd · UMAP`. One computation runs at a time, on every
core. A run that fails says so on the line (`Neighbors failed`), with the
reason behind the (i).

**You keep working while it runs.** Open another row, color by a field, run
an analysis, undo: nothing waits for a computation. The result arrives as a
step at the point the history is at then. With **Show when done** on (it is
on in the form) the result is shown in the view in focus when it arrives
(the new embedding, the view colored by the new clusters), if you are still
where you were when you pressed Run. If you did something else in the view
meanwhile (colored by another field, filtered, selected cells, moved the
camera, changed what a view shows, moved to another view, undid a step), or
are drawing a lasso or dragging a selection when it arrives, the result is
added, nothing you are looking at changes and your gesture goes on: a
notification says
*UMAP*, `Done in 45 s`, with a **Show** button, and the result's row in the Computed
list shows it the same way (its first button: **Show**, **Color by**, or the
**Use** menu). Opening another row of the panel or changing a setting is
not doing something else. Turn Show when done off before Run to
have the result added with nothing shown changing in any case; you show it
later from the Computed list. Cancel stops a
computation at once and adds nothing; what it had already computed first
(the neighbors) stays.

**The time on the status line is an estimate.** It adds up each part of the
run: the computation on its workers, reading the matrix and the run's inputs,
the run's own steps (planning it, claiming its result, recording its step),
storing the result and showing it in the dataset. The first time a method runs
on a computer, each part is worked out from rates Cellucid ships with: what it
took on one reference machine, on a full set of workers, in the middle of the
largest and a mid-sized sample dataset. Cellucid measures this computer's speed
once in a browser, after the first form has said its time: it takes about half a
second, and the time then changes in place. From the first run on it follows
what this browser measured on this computer, on the number of workers the run
will take, and a method that has not run here yet is priced at how much longer
than those rates that measurement and the methods that ran here took, each by
the work it did (kept in this browser with them, for its number of cores; what
reads the expression matrix and what does not are each judged by their own
kind). On a file stored cell by cell, gene selection's estimate counts every gene
until the file's gene index, built in the background after the file opens, has
counted the genes that hold a value; the line's details say the time is an
estimate until then. The
first run that reads the expression matrix from a web host this browser has not
read a whole pass from is priced at the host's round trips, and its details say
the time is an estimate; after that run, and on later visits to the same host,
its time follows what the host took.

(compute-full-size)=
### How long a method takes at full size

On the largest sample dataset (Suo, as published before December 2026: 561,947
cells, 25 samples, 5,103 genes, 69 cell types), in Chrome on the reference machine (an Apple M1 Pro laptop, 10 cores,
16 GB) with nothing else running, from Run to the result shown (seconds, the
median of three runs). Each is held to a budget of about 1.6 times its time by
the app's own tests; on another computer they scale with its speed and cores.

| Method | Time |
|---|---|
| QC metrics; QC flags per sample | 2.9; 0.2 |
| Gene selection (deviance, 4,000 genes); PCA (50 components) | 5.1; 29 |
| Neighbors (on 50 components) | 11 |
| Leiden, a ladder of 8 resolutions | 14 |
| A Cut's search (a cell type of 55,000 cells), then its step | 3.5, then 2.4 |
| Dendrogram of 69 cell types | 0.2 |
| Label propagation (11 steps; 30 at most) | 6 (13) |
| Labeling agreement | 0.1 |
| Diffusion map; DPT; PAGA | 13; 1.1; 0.6 |
| Palantir (its diffusion maps made first) | 40 |
| Gene trends (5 lineages, every gene) | 3.3 |
| t-SNE (its neighbors made first) | 70 |
| ForceAtlas2 in 2D; in 3D | 68; 142 |
| Density (every cell; by 69 cell types in 3D) | 0.2; 3.3 |
| Gene score of 100 genes: module score; UCell; mean, median or mean z-score | 2.3; 2.9; 0.15 |
| Doublets of 25 samples | 194 |
| Layout quality: its neighbors, then one layout (two compared) | 4.8, then 0.8 (2.7) |
| Label purity | 1.5 |
| Batch mixing: its neighbors, then the indices | 19, then 5.4 |
| Condition enrichment: its neighbors, then the test | 7.2, then 6.4 |
| Reference mapping (280,848 cells onto 281,099 of other donors, the reference's gene selection and PCA made first) | 34 |
| Saving a graph, a layout and a column into the folder | 4.3 |

The cell cycle has no row: that store held too few of its lists' genes. Pathway
and TF activity was timed on more genes and another computer
({ref}`its table <compute-ulm>`). Firefox and
Safari take about as long for most methods and longer for some (doublets
about twice as long); a page whose workers do not share memory with it
takes longer for the methods that search neighbors.

**From the keyboard**: a row's header opens it with Enter, Tab reaches the
options, the line's (i), Run and Cancel in that order, and Enter presses the
one in focus. A screen reader hears the line when a run starts, at each
step and each quarter of its way, and when it ends, not at every percent.
The notification's **Show** is reached with Tab and pressed with Enter; a
screen reader hears what it shows (`Show, UMAP computed`).

(compute-drawing)=
### Drawing on the plot

While the Clustering row is open on Leiden, **Draw on the plot** turns the
plot into a place to draw: four tools fill in a run by a stroke, and one
status line says what to draw next. A tool only sets options and runs an
ordinary step, as Run does: Undo takes it back, a replay repeats it with no
drawing, and the form does the same by hand. The labeling a stroke acts on is
the one its view is colored by (each pane of a grid its own), a field of your
own too. A column of an `obsm` table is not one: duplicate it, and color by the
copy.

- **Cut**: a line across a cluster sub-clusters it at the lowest resolution
  that splits the line's two sides apart cleanly. The cells drawn within 24
  pixels of the line, on each side, are its two sides; the cluster is the
  category most of them hold. That cluster alone is clustered at a ladder of
  rising resolutions (0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5), then at 8
  more between the first that splits and the one below it. A resolution
  splits the sides cleanly where their largest clusters differ and each holds
  at least 60% of its side. The step is Leiden with **Restrict to** the
  cluster at the resolution found, written as `leiden_R` (a cut of `leiden_R`
  refines it again) and shown. Where no resolution splits them, the line
  says so and nothing is recorded. Whether two sides split does not rise
  steadily with the resolution, so the ladders are tried whole rather than
  halved.
- **Join**: a line from one cluster into another merges the first into the
  second: the categories most cells within 16 pixels of its two ends hold, as
  dragging one onto the other in the legend does.
- **Separate**: two regions drawn one after the other (the first stays drawn,
  dimmed). With a ladder computed, the view is colored by its lowest
  resolution that gives the two regions clusters of their own, judged as the
  Cut judges; without one, every cell is clustered at the Ladder's
  resolutions (0.1 to 2) and the lowest that separates them is the step,
  under its usual name.
- **Scrub**: a slider over the ladder the view is colored by (else the newest
  computed) recolors the view resolution by resolution; letting go records one
  step, coloring by the resolution chosen. Without a ladder, one button
  computes it, priced on the line. The arrow keys move it too; with reduced
  motion the view is recolored when the slider is let go.

A search runs on the queue like any computation, with its progress and
**Cancel** on the row; it records, keeps and shows nothing, and the step it
leads to computes the clusters again from its recipe. One stroke is taken at
a time (`One at a time: wait or Cancel`). Category and field names, the
resolutions tried and a refusal's sentence are behind the line's (i). The
mode ends with the toggle, with Escape when no stroke is under way (Escape
during a stroke cancels the stroke), with a selection tool, a cell pick or
select mode, with another dataset or method, and when the row closes. The
drawn line is never in a figure or a picture.

(compute-reading-the-matrix)=
## Reading the expression matrix

QC metrics, size factors, gene selection and PCA read the expression matrix
itself, every gene of every cell they are computed on. The analyses read it gene by gene;
these methods read it whole, in **passes**, and never write a copy of it:
what they add are columns, arrays and records, as scanpy’s functions do when
they are told not to change `X`.

**Which matrix.** Each of them has a **Matrix** option (under More options).
Left to Automatic it reads **the counts**: a layer named as counts
(`layers['counts']`, `raw_counts`, `raw`, a layer of UMIs), else `raw.X`, else `X`,
whichever first holds counts: whole numbers of 0 or more, or
{ref}`estimated counts <estimated-counts>`. A layer of whole numbers
under another name (scVelo's `spliced` and `unspliced`) is not taken for the
counts. When none of these holds counts, Automatic reads the matrix the data
mapping shows, **as stored** (`Automatic: X as stored`), and the method says
so: QC metrics computes its totals and shares of the stored values, gene
selection offers seurat and cell_ranger only (the flavors that model counts
say `needs counts`), and PCA computes from the values as stored. The form
rules a choice out by the very matrix a run would read, so what it offers is
what Run takes. A run asked while the dataset is still opening waits until the
data mapping has read the matrices' first values, so it reads the same matrix
as one asked a moment later; if those values cannot be read, it reads the
matrix the data mapping shows and its notes say why. While a large dataset opens
in steps, a run waits for the step under way, then makes everything it needs on
the cells open at that moment; cells opened later are not in its result.
A matrix read as counts
whose values turn out not to be counts is refused with how many values are not, and nothing is added. Read as
stored, a value that is not a number (NaN, infinity) is left out of its
gene's or its cell's numbers by QC metrics and gene selection, which say how
many (*Values left out*); PCA refuses such a matrix. A method that normalizes
by totals it sums refuses it too, whichever gene misses a value: the other genes
of that cell are not its total count. On a MuData the matrix
is one of the modality the data mapping names, and the run is on the cells
that modality measured.

**Normalized to.** Gene selection by seurat or cell_ranger and PCA on
log-normalised values scale each cell’s counts to a common total before
taking log1p, as `sc.pp.normalize_total` then `sc.pp.log1p` do. The total is
the session’s Expression values target
([Expression values](../b_data_loading/13_data_mapping.md#expression-values)): **10,000**
(scanpy’s usual `target_sum`), or **the median** of the cells’ totals
(Single-cell Best Practices’ choice, `target_sum=None`), taken once when
chosen and kept as that number. **Normalized to** above the method sets the
same target as Session › Data mapping › Expression values; the step records
the number it used, so a result computed to another target says it is out of
date. Each cell’s total is its counts over every gene of the matrix: the
file’s own totals where they are of that matrix (the column the file names, or
one named like a total that no cell looked at has more counts than), else summed
in a pass of their own first. The result’s (i) says which under **Cell totals**,
with a column passed over and why. A QC metrics column computed here is never
taken as the cells’ totals. QC metrics and the flavors that model counts (the deviance,
Pearson residuals, seurat_v3) read the counts themselves and are not
normalized. With surface proteins or hashtags mapped, every method that would
normalize reads their centered log ratio within each cell instead (CLR,
{ref}`values-of-proteins`), and **Normalized to** is not shown. Gene programs
alone reads them as stored: programs add up, and a logarithm does not.

**Passes, and what they cost.** A pass reads the whole matrix once, in
blocks, in whichever order the file stores it (by cells or by genes), with
the same result either way. QC metrics takes one pass; gene selection one or
two; PCA, on the selected genes, about thirteen by cells or twenty-three by
genes; doublets about twenty-seven. A computation that passes over the matrix
more than once reads it once and holds what it read for the run, in about
three bytes a stored count (the (i) says **Held while it runs**). Where this
browser’s memory room holds only a part, it reads the rest again on each pass,
with the same result. What it held is given back when the run ends,
however it ends, and is never stored; so is everything else a computation
holds, the moment its workers are done. Of a file opened from a link, a pass
downloads the parts of the matrix the cells need; a file whose host gives it
a version keeps what was downloaded in this browser, so a second pass, and
the next run, read it from there (**Read from the file**: `310 MB (120 MB
kept already)`; **Kept by this browser**: what the run adds).

(compute-diagnostics)=
## Diagnostics

A result of most methods draws the plot its
options are chosen by or its result is read on, in its details in the
Computed list: drawn from the result (a phase portrait reads its gene's counts
too), so no method runs to draw
it. **Plot** chooses among a result’s plots when it has several, and a
pick above the plot (**Metric**, **Group**, **Gene**) chooses what is drawn; nothing is
recorded. A new pick stops the reading of the one before it, and closing the
details stops what they still read. The plot is as wide as the panel at
every sidebar width, its axes whole; a plot of every cell (half a million
of them) draws without holding the page, and a result that lands or goes
out of date beside open details leaves their plot as it is. Expanded, a plot
has its table beside it; click a gene there to color the view by it.

An agent sees the same plot: `analysis_picture` with the result's name (and the
plot's id, and a pick above it) answers a picture of it drawn as the details
draw it, open or not; `analysis_export` writes its table as CSV or its plot as
PNG, SVG or PDF, the files the details' buttons write. `compute_result` lists each
result's plots by id. Under "Agents see names and summaries only" a plot of
single cells is refused before it is drawn, and a plot of groups is sent
({doc}`../g_agents/03_permissions_and_what_agents_see`).

| Method | Plot | What it shows |
|---|---|---|
| QC metrics | Counts and genes per cell | A histogram of `log1p_total_counts` or `log1p_n_genes_by_counts` (**Metric**): a second peak low down is the empty and broken droplets. |
| QC metrics | Total counts against genes | Each cell, its total counts against its genes, colored by its mitochondrial share when that family was asked: cells with few counts, few genes and a high share are dying. |
| QC flags | Thresholds per sample | A histogram of one metric (**Metric**) in one sample (**Group**, with how many cells it flags), its lower and upper bounds dashed. |
| Size factors | Size factor of each cell | A histogram of the factors: how unevenly the cells were sequenced. |
| Gene selection | The flavor’s statistic against the mean | Each gene, selected apart from the rest: seurat’s and cell_ranger’s normalised dispersion (their cut-offs dashed when they select by them), seurat_v3’s variance, Pearson residuals’ residual variance, or the deviance against its rank (the last gene selected dashed). |
| PCA, ComBat | Variance by component | Each component’s share of the variance, with the cumulative share on its own axis, the **elbow** where it flattens and, for each result computed from the components (a neighbor graph, a UMAP that starts from them), the components it read, named by its method (**neighbors**). |
| Harmony | Improvement by iteration | How much each iteration improved the fit, in percent: the run ends once one improves it by less than 1%, so bars still high at the end mean it was stopped before it settled. |
| Harmony | How far each batch moved | A bar a batch: the mean distance its cells moved, as a share of the spread of the latent space. A batch far beyond the others was the one that lay apart, or holds cells the others do not. |
| t-SNE | KL divergence by iteration | The divergence every 50 iterations, the exaggerated ones first: whether the last iterations still lowered it. |
| ForceAtlas2 | Movement by iteration | The mean step of every tenth iteration and the last, relative to the layout's size, on a log scale where the values span more than two powers of ten (as a layout's movement does): a layout still moving in its last iterations takes more. |
| Density | Density by group | Grouped only: each group's density, on its own 0-to-1 scale, as a box, the groups by their median: which groups gather tightly and which spread. Cells with no density are counted in the table. |
| Diffusion map | Eigenvalues by component | One bar a component (`DC0`, `DC1`, …), the **largest gap** marked on the last component before it: the components worth keeping for DPT. Where the graph falls into several connected parts, a note names their stationary components. |
| DPT | Pseudotime by group | The pseudotime of each category of the root’s field as a box, the root’s category first and outlined, the others by their median: a process read in order. Cells the root does not reach have no value. |
| PAGA | Connectivity of the groups | The connectivities as a groups × groups heat map, the spanning tree’s edges marked with a dot, the groups in the order a walk of the tree from the largest group meets them; its table lists every pair joined, strongest first. |
| Palantir | Pseudotime by group | As DPT’s; **Values** draws the pseudotime or the entropy, and the table gives the mean of the other. |
| Palantir | Fates by group | For each category of the root’s field, the mean probability of each fate over its cells, the categories in the order of their mean pseudotime: each terminal type should be led by its own fate. |
| Neighborhood enrichment | Who lies beside whom | The types by the types of their neighbors: red where two lie side by side more often than chance, blue where less, each step of the scale a doubling. A dot marks a pair chance gives fewer than five edges. The strongest and the least pair are said under it, with the sections they hold in; its table is every pair, with its edges, chance's, and the z. |
| Co-occurrence | How near each other | A curve a cell type in its color, the pairs of cells seen within each distance over those chance gives, the dashed line at 1. It opens with each type against itself; **Cell type** draws one type against every type instead. The axis is logarithmic: twice and half lie as far from the line. The nearest and the farthest types are said under it; its table is every point of every curve. |
| Neighborhood change | Who lies together more, or less | The types by the types of their neighbors: red where two lie together more in the test condition, blue where less, a dot where the change is significant, blank where it was not tested. **Cell type** draws one type instead: a box a condition for each type of its neighbors, each point a sample. Its table is every pair, once, with its p, or the value of every sample. |
| Spatially variable genes | Genes that follow the tissue | Moran’s I of the first 20 genes, the highest first. Its table is every gene scored, with its p and that p adjusted over the genes. |
| Niches | What each niche is made of | The share of each cell type among the cells around, a row a niche. **Colors** draws the share, or that share against the type’s share of all the cells, where a rare type that gathers stands out. Its table holds both, each niche’s largest type first. |
| Leiden | Clusters by resolution | The clusters, the modularity, the largest and the smallest cluster of each resolution of its ladder, its own bar marked. |
| Dendrogram | Dendrogram | The tree over the groups' correlation matrix: which groups are alike. |
| Label propagation | Confidence by category | Each category's confidence as a box, the filled cells apart: where the labels given are firm, and how sure the filled cells are. |
| Gene trends | Gene trends | For the lineage chosen in **Lineage**, every gene’s trend over the pseudotime, each scaled to its own range, the strongest first (**Order**: by where each peaks, the order genes switch on in). The heat map opens on the first genes, each named; scroll it (the wheel, the arrow and page keys) and zoom it (Ctrl with the wheel, plus and minus, a drag over genes): zoomed out, a row of it is the mean of a run of genes. The line above it says which genes it shows. Its table is every gene followed, by strength. |
| RNA velocity | A gene's phase portrait | For the gene chosen in **Gene** (the best fitted first; type to find one), each cell's spliced against its unspliced counts, averaged with its neighbors', in the view's colors, and the gene's line of no change: cells above it are switching the gene on, cells below it off. Its table is every fitted gene by its r². |
| Velocity fates | Fates by group | For each category of the terminal states’ field, the mean fate of its cells for each terminal state, in the field’s order: each terminal type should be led by its own fate, and a type on the way shows where it leads. |
| Gene score | Score of each cell | A histogram of the scores: a list some cells express apart from the rest has a second peak. |
| Cell cycle | S and G2/M scores of each cell | Histograms of the S and the G2/M scores: the cycling cells are the high tail. |
| Doublets | Doublet scores by sample | A sample's observed and simulated doublets' scores overlaid, on log counts, its threshold drawn (the sample with the most cells called first); its table a sample: cells, scored, simulated, neighbours, threshold, called and Scrublet's rates. |
| Ambient RNA | Ambient RNA by group | The contamination of each cell of a sample as a box, or of a cluster (**By**), the least ambient first; its table counts each group's cells and those with no estimate. |
| Ambient RNA | Genes of the ambient RNA | The 30 genes with the largest shares of the ambient RNA of the sample chosen above the plot; its table every gene with a share. A marker of one cell type high in it is a marker to distrust in the others. |
| Label purity | Purity by category | Each category's purity as a box: which categories are clean, which mixed with others. |
| Batch mixing | Batch mixing by cell type | With cell types: each type's iLISI and cLISI as boxes: where a type is mixed across batches, and where it keeps apart from the others. |
| Batch mixing | Before and after, by cell type | With cell types and a latent space compared with: of each type two boxes of one index (**Values**), the left one before the integration and the right one after: which types it mixed, and which it blurred. Its table holds both medians of each type. |
| Condition enrichment | Neighborhoods by change, the significant apart | With samples: a histogram of the neighborhoods' log fold changes, the significant ones apart; its table the neighborhoods by spatial FDR, each with its log fold change and the fold itself. |
| Reference mapping | Confidence by label | Each label's confidence as a box, the least confident label first: which labels the reference gives firmly. Cells no labelled neighbor reached are counted in the table. |
| Reference mapping | Where the cells land | The mapped cells' density on the embedding's first two axes, each bin's share of them, or the reference's (**Cells**) on the same scale: where the dataset open has more, or none, of a reference type. Its table is every bin holding a cell of either, both shares beside it. |

**Expand** opens the plot large, with its numbers beside it, and saves it as
PNG, SVG or PDF, or its numbers as CSV (each cell as every CSV of the app writes
it). It shows the plot's picks as its options and its notes beside its
numbers, and no pane where a plot has none. A result whose values are not in
this browser says **Not made yet** with **Make** instead. An agent reads the
same numbers through `compute_result` (each plot’s table).

```{figure} ../../../_static/screenshots/analysis/compute-qc-metrics-counts-against-genes.png
:alt: A QC metrics result opened in Computed on the 10k PBMC sample: its plot Total counts against genes, each cell colored by its mitochondrial share, with Expand below it.
:width: 448px

QC metrics’ **Total counts against genes**, each cell colored by its
mitochondrial share: the cells low on both axes and bright in color are the
dying ones QC flags will mark.
```

The trajectory's diagnostics, each expanded, on the Pancreas sample:

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-diagnostics-eigenvalues.png
:alt: A diagnostic of the Pancreas sample's trajectory expanded: the diffusion map's Eigenvalues by component, the largest gap marked.
:width: 1440px

A diffusion map's **Eigenvalues by component**: the components up to the
largest gap are the ones worth keeping for DPT.
```

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-diagnostics-pseudotime.png
:alt: A diagnostic of the Pancreas sample's trajectory expanded: DPT's Pseudotime by group, a box of each cluster's pseudotimes from the Ductal root.
:width: 1440px

DPT's **Pseudotime by group**: the order of the clusters from the root.
```

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-diagnostics-fates.png
:alt: A diagnostic of the Pancreas sample's trajectory expanded: Palantir's Fates by group, each cluster's mean probability of reaching Alpha, Beta, Delta and Epsilon.
:width: 1440px

Palantir's **Fates by group**: how committed each cluster is to each terminal
state.
```

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-diagnostics-paga.png
:alt: A diagnostic of the Pancreas sample's trajectory expanded: PAGA's Connectivity of the groups, the clusters against each other.
:width: 1440px

PAGA's **Connectivity of the groups**: which clusters are joined, and how
strongly.
```

```{figure} ../../../_static/screenshots/analysis/tutorial-pancreas-gene-trends.png
:alt: The gene trends result's diagnostic expanded on the Beta lineage of the Pancreas sample: every gene's trend along Palantir's pseudotime as a heat map, the genes ordered by their peak.
:width: 1440px

**Gene trends** on the Beta lineage: which genes rise, and when.
```

(compute-computed-list)=
## The Computed list

The **Computed** row's header counts the results: **Computed (3)**. Open, it
lists them, the computations under way first.

Each result is two short lines: its name, then its method with its state
beside it (the cells it was computed on are the first of its numbers, in its
details). The name is where the result is found in the dataset,
as scanpy would write it: `obs/leiden`, `obsm/X_umap`, `var/highly_variable`,
and for neighbors the graph itself, `obsp/connectivities` (its distances and
its `uns` record are listed in its details and go with it). A result of
several columns is named by its first (`obs/total_counts` for QC metrics);
its details list every element it wrote. The same name is what an agent,
Python and R give to read or remove a result.

| State | Means |
|---|---|
| ready | Its values are here. |
| not made yet | The dataset names it (a session, a history move) but its values are not in this browser. They are computed when first needed, or with **Make**. |
| of other cells | It is of other cells than the view shows now ({ref}`a-result-keeps-its-cells`). Its details say how many each is; **Run again** takes the ones shown. |
| out of date | Something it was computed from has changed since: the data mapping, the Expression values target, which cells a {ref}`field of your own <compute-own-fields>` puts in each category, the clusters under the name it read. A result of clusters that others took the place of keeps the names they had last, and is never drawn or named by the new ones. Or its values were made by another version of a method than this Cellucid's, its own or that of a result it was computed from: they are shown as they were saved, and **Run again** makes them with this one. Its details say what, and at which step. |
| input changed | A result it was computed from is out of date or was computed again. |
| values changed | It was computed again and came out with other values than the ones saved: the new ones are shown. A filter, colors or names saved for its numbered clusters are left out, and a line says so ({ref}`what a session restores <session-clusters-came-out-different>`). |

Click a result (or press Enter on it) for its buttons, on one line, and its
details:

- **Show** or **Color by**, by what the result is: an embedding is shown in
  the view in focus, a column colors it. A diffusion map's **Show** turns its
  components on as an embedding (from `X_diffmap[1]` on, since column 0 is
  the stationary one: two of them, three in a 3D view) and shows it in the
  view in focus; a PAGA's **Show** draws the graph on the plot
  ({doc}`../c_core_interactions/09_paga_graph_overlay`); a Ligand-receptor's
  **Show** opens {doc}`22_analysis_mode_communication` on it, and a Copy
  number's colors the cells by the score and opens
  {doc}`24_analysis_mode_genome_heatmap`. A Show that takes
  more than one step (the components enabled, then shown; the graph set to
  this result, then turned on) is one group in the History panel, named by
  the show (*Show X_diffmap*), and one Undo takes it back. A result with more
  than one use, or one the data mapping takes, has a **Use** menu instead: *Color by* each of
  its columns, *Use as graph* (a neighbor graph becomes the data mapping’s
  graph), *Use as latent space* (a PCA), *Use as highly variable genes* (a
  gene selection of the genes the data mapping reads), *Highlight the unsure
  cells of* a confidence, and *Hide the flagged cells of* QC flags or Doublets:
  every flag of the result at once, as filters of the view in focus. Each is
  the ordinary action, and one Undo takes it back, all flags together; to have
  one flag's cells back, tick `true` in its field's legend.
- **Color by**, a list under the buttons, of a result that writes a table of
  the cells (the pathways or factors of an activity run, Palantir's fates):
  every column of it, found by typing. The view in focus is colored by the one
  chosen, the list says which one that is, and *None* clears it.
- **Run again**: the same method with the same options, on the data as it is
  now. It replaces the result under its name, whose details stay open. Where
  the result is there as it would be made, nothing runs and a notification says
  *Computed already*; **Run** in the method's form says the same. A result
  **not made yet** has
  **Make** here instead: it computes the values from the result's own recipe
  and records no step. An agent asks for the same with `compute_make`: priced
  and asked as heavy work as a run is, refused when the values are already
  here.
- **Remove**: takes the result out of the dataset. When other results were
  computed from it, a dialog lists them and removes them with it. Undo brings
  a removal back; what the file stores is never removed. An analysis set to a
  result you remove keeps the setting and says the field is not in this
  dataset; what it already shows stays.
- **Diagnostics**: the result’s plot ({ref}`compute-diagnostics`).
- **Before relying on it**: what is out of date and why, and anything the
  method itself reports (a neighbor search under its recall, cells left out,
  a metric whose deviation is 0, fewer candidate genes than asked).
- **Numbers**: what the method answers about the whole result (cells,
  outliers, genes selected, variance explained, clusters, recall, the root
  cell and the cells it reached). A list of numbers (PCA’s variance ratio by
  component) opens as a table of its own with a click.
- **Written as**: every element the result wrote, as the dataset holds it
  (`obs['total_counts']`, `var['mean_counts']`, …; a modality’s with its
  modality first, `rna:obs['total_counts']`).
- **Computed from**: every value the result depends on, as a table: its
  options as they were resolved, the matrix and arrays it read, the total it
  normalized to, its cells, its seed.
- **In scanpy**, or in the package the method stands for at its options
  (*In Palantir* for Palantir's methods, *In scry* for the deviance), or the
  paper whose code it follows: the lines that ask that package for the same of
  what the run read. They run
  as they stand on the dataset's AnnData (`adata`) with its earlier results in
  it, after `import numpy as np, pandas as pd, scanpy as sc` (and `palantir`);
  a comment says what is run first, and names a field of yours, which your
  AnnData holds once you apply the session to it
  (`# obs["mine"] is a field made in Cellucid: apply the session to your object
  first`). A group you chose is compared by what the column holds in the file:
  `isin(["B cell"])` for text, `isin([1,10])` for whole numbers,
  `isin([True])` for yes and no. Of a MuData (`mdata`) they start with the lines that make `adata`:
  the modality the run read (`adata = mdata.mod["rna"]`), or the whole object,
  with each column and array they read under the name you see here
  (`adata.obs["sample"] = mdata.obs["sample"]`). What an earlier step computed
  is looked for in both places it can be: the modality, where that step's own
  lines write it, and the whole object, where a copy you save here holds it. And
  **where it differs** from that package.

(compute-carry-over)=
**Carry over: what came before a correction, on the corrected cells.** A
correction for batches ({ref}`compute-integration`) changes what the next steps
read and nothing that is there: the neighbors, the UMAP and the clusters
computed before it stay, and are out of date. One line above the results then
says so (*3 from before ComBat*), with **Carry over** beside it; the
correction's notification offers the same, and so does its **Use** menu
(*Carry over earlier results*). It computes each of them again, with the
options it had, on the corrected components or graph, and writes it beside the
old one:

- It asks first: every old name with its new one (`leiden → leiden_combat`),
  one time for all, and that the old ones stay. The new name is the old one
  with the correction's; where a file or another result has that name already,
  it is numbered.
- **What is computed again** is all that read the latent space the correction
  started from, directly or through another result (clusters, then their
  purity), and all that was left to **Automatic**, which reads the correction
  now. The graph a file stores is no result to run again: in its place come
  neighbors on the corrected cells, as many as its record says.
- **What is not**: what reads nothing the correction changes (QC metrics, a
  gene selection), PCA, another correction, an array a notebook pushed, and
  what you computed on the corrected cells yourself, which the rest then
  reads.
- An old result never gives way. Only what an earlier run of the same
  correction made is replaced, and the dialog says which.
- A category an option names (a root's, a sub-clustering's) stays one of the
  old labeling: cluster 3 of the new clusters is another group.
- The results are one group in the History panel. One that is refused or
  canceled stops the rest; what is done stays, and the rest is offered again.
  Once all of it is there, a press says *Nothing left to carry over*.

A single result can be made again without this: **Run again** computes it on
what Automatic reads now and puts it in the old one's place.

**The root on the plot.** While the details of a result that records its
root as one cell (DPT's `uns['iroot']`) are open, that cell is ringed on the
plot, in every view that places it, as the form rings the root it holds
({ref}`compute-root`).

An embedding or a graph a notebook pushed is listed here too, with **Show**
or **Use as graph** and **Remove**; it was computed by no method, so it has
nothing to run again. Its details say what it is (an embedding or a neighbor
graph), its dimensions, who pushed it and where it is written.

(compute-names)=
## Where results are written

**The keys are scanpy’s**, so scanpy, scVelo and CellRank read a saved result
where they expect it. A method writes its keys in one of two forms:

- **One name** (size factors, neighbors, UMAP, t-SNE, ForceAtlas2, two
  values as axes, the density, Leiden, PCA, Harmony, BBKNN, ComBat, label purity, label
  propagation): the result is written
  under its name, scanpy’s `key_added`. Left blank it is the usual one
  (`leiden`, `X_umap`; PCA’s `X_pca` with `varm['PCs']` and `uns['pca']`;
  Harmony's `X_pca_harmony` with `uns['harmony']`;
  ComBat's `X_pca_combat` with `varm['PCs_combat']`, `uns['pca_combat']` and
  its two tables, `varm['K_scale']` and `varm['K_shift']` under a name `K`;
  two values as axes are named by their values, `X_CD4_CD8a` with
  `uns['CD4_CD8a']`; the density's is made of its embedding and groups, `umap_density_clusters`,
  label purity's and propagation's of their labeling, `cell_type_purity`,
  `cell_type_propagated` with `cell_type_propagated_confidence`); a
  name `K` you give is the key, as scanpy writes it (`K_connectivities`,
  `obsm['K']`).
- **A set of fixed keys** (QC metrics, QC flags, gene selection, and every
  trajectory method): scanpy and Palantir write these under fixed names
  (`total_counts`, `n_genes_by_counts`, …, `highly_variable`, `means`, …;
  `X_diffmap` and `diffmap_evals`, `dpt_pseudotime` and `iroot`, `paga`,
  `palantir_pseudotime`, …). A name you give is a suffix every key of the
  set takes: `raw` writes `total_counts_raw`, `n_genes_by_counts_raw`, ….
  Two keys are made of the data: PAGA writes its groups' sizes under
  `<groups>_sizes` (`clusters_sizes`), as scanpy does, and gene trends write
  one set of keys a lineage (`gene_trends_Beta`, `gene_trend_strength_Beta`,
  `gene_trend_peak_Beta`), as Palantir names a lineage's trends. The quality
  checks and the comparisons name their set by what they read, as scanpy
  names what is of a basis: layout quality by its layout's key without `X_`
  (`umap_quality`, `umap_torn`, `umap_vs_umap_3d_quality`), labeling
  agreement by its two labelings (`leiden_vs_cell_type_agreement`), batch
  mixing by each field (`sample_lisi`, `cell_type_lisi`, and
  `sample_lisi_before` in a latent space compared with) and condition
  enrichment by its condition field (`sex_enrichment_logfc`,
  `sex_enrichment_significant`, `sex_enrichment`, `sex_enrichment_index`).
  Reference mapping writes under the reference's own keys, as scanpy's
  ingest does: the label under the reference's (`cell_type`, with
  `cell_type_confidence`), the placement under the reference embedding's
  (`X_umap`), with `X_pca` and `ingest`.
  A name the data gives that a store cannot hold (a column `louvain:0.5`, a
  category `NK/T`) is written under its portable form (`louvain_0.5_sizes`,
  `gene_trends_NK_T`), and the step's notes say which.

**A key the dataset holds is never replaced.** When any key of a result is
taken, the whole result takes the next number, every key together: on a file
that stores `total_counts`, QC metrics writes `total_counts_2`,
`n_genes_by_counts_2`, `pct_counts_mt_2`, …, so the set stays one. The number
is taken over every key the method can write, not only those asked: a file
that stores `pct_counts_mt` moves QC metrics to `_2` even when the
mitochondrial family is not asked. A name you type that the file stores is
refused with one that is free.

**A computed result gives its name only to its own method.** Run Leiden again
under a name an earlier Leiden result has, and **When the key exists** decides
({ref}`compute-shared-options`); a result replaced under its key leaves whole:
no column of an earlier gene selection of another flavor stays beside the new
one. What another method made stays, and the new result takes the next number,
under a name you typed too: neighbors and clusters both named `patients` would
each write `uns['patients']`, so the clusters are written as `patients_2`, the
step’s notes say so, and the graph is still there to draw and to read.

**Names are compared as a file system compares them.** A computed key never
differs from one the dataset holds only in letter case or Unicode form
(`x_pca` beside `X_pca`), since a Zarr store on a disk that folds case would
hold the two in one folder. A few names are Cellucid’s or anndata’s own and
never taken: `obs['cellucid_original_position']`,
`varm['cellucid_prefix_counts']`, columns starting `cellucid_highlight__` or
`cellucid_gene_set__`, `uns['cellucid']`, and `_index`. A name that is one of
these is refused with the reason.

**A MuData modality’s results are its own.** A method run on a modality (the
one the data mapping names) writes into that modality: its columns are shown
on the cells as `rna:total_counts`, as a column the MuData stores in the
modality is, missing on the cells the modality did not measure, and a saved
MuData holds them in `mod['rna']`. A modality’s keys are numbered against
what that modality holds. A gene-axis result of a run on `raw.X` (a gene
selection of every gene of `raw`) is written on raw’s genes, `raw.var`.
PAGA by a modality’s own grouping (`rna:cell_type`) is that modality’s too:
its record and sizes are in `mod['rna'].uns`, by the modality’s column
`cell_type`, as `sc.tl.paga(mdata['rna'], groups='cell_type')` writes them. A
graph a modality stores is read with the record and distances scanpy keeps
beside it in the modality, and a diffusion map or a PAGA a modality stores is
read as the file’s own result; what reads it is the modality’s.

**In a saved session**, a result is either a **result** (QC metrics, QC
flags, a gene selection, an embedding, clusters, a pseudotime, a PAGA, gene
trends: what you asked for) or an **intermediate** (a neighbor graph, a PCA,
a diffusion map, Palantir's diffusion maps: computed on the way to one). The
Save dialog decides for each kind whether it travels with its values or as
its recipe ({ref}`compute-kept`).

(compute-kept)=
## Where results are kept, and where they go

**In this browser.** What a method computes is written to this browser's
storage, not kept in the page's memory, and read from there like data the
file stores. Come back to the same dataset and its results are still there.
**Session › Stored › Manage…** lists a dataset's computed data as one row,
with each result behind *Results*, and removes what you tick. When the
browser needs room, results nothing refers to go first, and among those
the cheaper to make again (a result is weighed by what making it again would
cost, the download of its file's matrix counted); one a step of your history
still names is **not made yet** from then on and is computed again, with the
same values, the first time something reads it. When there is no room even
so, the result is made, shown and usable like any other, and its card says
**Held for this visit only** (its row, **this visit only**): a session file still saves it, and
**Session › Stored › Manage…** is where to free room for the next one. A
browser whose storage is slow to answer holds up no run: the row of a result
it has not written yet reads **this visit only** until it has, and Cellucid asks
before you leave the page meanwhile. A dataset
whose file gives no version (for example a web address whose host says
neither a date nor a strong `ETag` for it, so a later visit could not tell
the same bytes from others) keeps its results for as long as it is open.
**Continue** on such a file brings back your steps and computes their results
again, on the same cells, as something reads them. A result that read one you
have since replaced under the same name, as clusters refined twice do, has the
replaced one computed first, as it was, so it takes the time of both.
When a method is improved in a later Cellucid, a run of it, or of anything
computed from it, is never answered by what the earlier one kept: it is
computed again. What the earlier one made stays where it is shown, marked
**out of date** with the method's name, and nothing is computed until you ask.

**In the history.** Every computation is a step: undo, redo and branch
across it; a step whose input changed is flagged, with the step that changed
it. A step says what its run did, not only what was asked: a choice left to
Automatic is named as the one the run took (gene selection *by binomial
deviance*, PCA *of values normalized to 10,000 · log1p*), and the total the
values were normalized to is the number every value was scaled to
(*normalized to the median (2,471.5, of 40,000 cells)* when Expression values
is set to the median). Where each cell's total was read from a column, not summed,
the step names it (*normalized to 10,000 by obs['total_counts']*). The methods text,
the pseudocode and the report say each computation with what to cite for that run: the papers of the flavour
or the values it used, apart by semicolons ({doc}`../m_state_history/index`).
The Computed details' line (*In scanpy*, or the package the method stands for) is the same run's.

**In a session file.** A saved or shared session carries each result either
with its values or as its recipe (what it was computed from); the Save
dialog's **Results** and **Intermediates** choices decide which
({doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`), and
**What’s inside** names the intermediates by their methods (`2 (neighbors,
PCA), computed again when first needed`). A result shared as its recipe is
computed again where the file is opened, with the same values; a PCA computed
again reads the expression matrix again, so it is priced and asked first.
Values say which version of each method made them, so a session of an earlier
Cellucid shows what was saved, and says so.

**In a saved AnnData.** *Save AnnData with this state* writes every computed
result under the keys above, into a new file or into the Zarr folder the
dataset was opened from ({ref}`history-save-anndata`), so scanpy reads the
file as its own
(`sc.tl.leiden(adata)`'s `obs['leiden']`, `obsm['X_umap']`,
`obsp['connectivities']`, `uns['neighbors']`; `sc.pp.pca`’s `obsm['X_pca']`,
`varm['PCs']`, `uns['pca']`; `var['highly_variable']`), and records what
Cellucid computed in `uns['cellucid']['computed']`
({ref}`history-save-anndata`). A trajectory is written as scanpy and Palantir
keep it: `uns['iroot']` is the root's row in the saved file, counted from 0,
so `sc.tl.dpt(adata)` reads it (scanpy also asks for `uns['neighbors']`, the
record of the graph, which a neighbors run writes and `prepare()` keeps from
its source; the *In scanpy* lines add it where a file has none); `uns['palantir_waypoints']` holds the
waypoints' cell names; Palantir's fates and the scores of an activity run are
data frames in `obsm` and each lineage's gene trends a data frame in `varm`,
their columns named, as the fates of a velocity are;
`uns['<condition>_enrichment_index']` holds condition enrichment's index
cells by name. PCA’s
loadings and record are written only with its `X_pca`, and a diffusion map's
eigenvalues only with its components. A PAGA, its groups' sizes and a
dendrogram are written only where their groups' column, as the copy leaves
it, still holds the categories they were computed on, in order (a category
you renamed counts as itself): after a merge of two clusters, another
column under that key, or clusters computed again, however many, the copy leaves them out and says why
(`sc.pl.dotplot(..., dendrogram=True)` reads a dendrogram written). A column
you renamed takes them along: the records are written by its new name. By a
{ref}`field of your own <compute-own-fields>`, they are written with that field's
column, under the names it and its categories have now, as long as each cell is
in the group it was computed in. Every record scanpy keeps of a grouping names
the column and its categories as the copy has them: a dendrogram, marker genes
(the groups and the group compared with) and doublet scores by sample, your
file's own among them, so scanpy's plots find each group after you renamed it.
A gene-axis element (a gene selection, PCA’s loadings) holds a
value for every gene of its axis; a column of the cells holds no value for a
cell it was not computed on. A result that is **not made yet** is left out of
the copy, which says so: **Make** it first.

**In Python and R.** `viewer.compute_<method>()` (R:
`cellucid_compute_<method>()`), with the method's id written with underscores
(`viewer.compute_qc_metrics()`, `cellucid_compute_dpt()`), runs a method in
the open viewer, each named in {doc}`15_compute_method_reference`; a root
is `{"field": "clusters", "category": "Ductal"}`, with `"cell"` beside them
for one cell (in Python its row counted from 0 or its obs name, in R its
position counted from 1 or its name); `apply_cellucid_session_to_anndata()` and
`cellucid_apply_session()` write a session's computed results onto your
object (in R, a gene selection also becomes the assay’s `VariableFeatures()`
and PCA the reduction `pca` of a Seurat object or the `reducedDim` `PCA` of a
SingleCellExperiment). `viewer.pull(adata)` (R: `cellucid_pull()`) writes
every column of the cells computed in the viewer (clusters, scores, QC
metrics, a pseudotime) under its key, a categorical with the colors it is
shown in, when it is made in that browser. Nothing is computed in Python or
R.

**For agents.** An agent has a tool for each method (`compute_<method>`:
`compute_qc_metrics`, `compute_umap`, …, each named in
{doc}`15_compute_method_reference`) and for what surrounds
them (`compute_price` before a run, `compute_list`, `compute_result`,
`compute_options`, `compute_remove`, `compute_cancel`). `compute_result`
with `by`, a categorical field (the file's, a computed one or the person's own),
also tables each column of the cells a result
wrote by that field's categories: a score's mean and quartiles by cell type,
the phase or the clusters crossed with the samples. An agent sub-clusters with
Leiden's `restrict_to`, computes a ladder with `resolutions`, and merges with
`category_merge`: the plot's drawing tools are shortcuts for these. It is told
how the quality checks are asked for: doublets a sample at a time
(`batch_key: false` for one sample), two layouts compared (`basis2`), the
labels carried over or compared, batch mixing of a batch field, and
condition enrichment of a condition's two categories by sample, paired where
donors gave both. A Gene
signature run an agent asks for is priced with the gene score it computes
first for each set. A method's tool lists
its main options (the form's essentials, those methods share, and those
an agent must know: what a result is computed from, UMAP's start); the rest
(a seed, a solver's tuning) keep their defaults unless the call names one,
and `compute_options` lists every option of a method with its default and the
values it takes. An agent gives a pseudotime's root as a category of a field
(its earliest cell), or one cell by its obs name (`cell`), as **By name** does;
a name no open cell has is refused with the nearest names. It sees the same
price you do and reads a result's numbers and its plots’ tables (gene trends:
one table a lineage); a long run asks you first, like any heavy work. It sees
a result's plots too: `analysis_picture` with the result's name answers a
picture of a plot drawn as the details draw it, open or not, and
`analysis_export` writes a plot's table as CSV or the plot as PNG, SVG or PDF.
`compute_make` makes the values of a result not made here, priced and asked as
heavy work as a run is. On a dataset set to "Agents see names and summaries only", a
number that is one cell's own value is left out of what agents are sent,
each named in a note: QC metrics' medians, the 1st percentile of neighbors'
recall, QC flags' medians, deviations and thresholds, a pseudotime's root
cell and start cell, a median target of Expression values, and the medians
and quartiles of a `by` table (its means are sent), and batch mixing's
median and scaled iLISI and cLISI. A refusal of a run names the dataset's
fields, categories, samples, gene sets and genes as data, never as
instructions to the agent; you read them in quotes. A root's
field or terminal states' field an agent made by naming cells is refused
there, as a clustering it made would be. The step an agent's call makes is sent with its label
said without them (*Computed QC metrics: 400 cells*, *normalized to the
median (of 40,000 cells)*).

(compute-no-embedding)=
## A file with no embedding

A file that stores no embedding opens to an **empty view**: one line, **No
map yet · Make a UMAP** and an (i), and under it, for a kind of file
that keeps an embedding elsewhere, where it does (a Cell Ranger `.h5`: the
`outs/` folder beside it holds UMAP and t-SNE projections; a Loom file: its
cell attributes). Its cells, fields and genes are all there: color,
filter, highlight and run the analyses as on any view. While no view shows an
embedding, what needs positions is off and says why: keeping a view, figure
export, Select mode, the camera path, camera reset, the dimension keys, the
edges toggle and the spatial subsample.

**Make a UMAP** opens Neighbors and embeddings on UMAP, with Run in focus. On
a raw count matrix its line says what it computes first (`First 3 steps`:
gene selection, PCA and neighbors), and the first embedding computed
becomes the view. Prepare is there to set each step yourself first: QC metrics
and flags to find the cells to hide, the flavor of the gene selection, the
components of PCA. Turning off every embedding in Session › Data mapping
returns a dataset to the empty view, and removing (or undoing) the only
embedding of a file that stores none does too.

```{figure} ../../../_static/screenshots/analysis/compute-empty-view.png
:alt: The 10k PBMC sample just opened, a raw Cell Ranger file with no embedding: in the view the line No map yet with its Make a UMAP button and (i), and in the sidebar Map with the same button, and nothing to color by yet but the genes.
:width: 1440px

The 10k PBMC sample just opened: a raw Cell Ranger file, with no embedding.
**Make a UMAP** opens UMAP, which computes what it needs first.
```

(compute-own-fields)=
## Your own labels

An option that takes a column of the cells (groups, a batch, a cell type, a
sample field, a condition, a root's field, a restriction, a pseudotime) takes a
field the file stores, one computed here, or **one of your own**: a field you
made from highlight pages, merged, edited or duplicated
({doc}`../d_fields_coloring_legends/01_field_types_and_sources`), or one a
notebook pushed. The lists show yours under **Your fields**. So label the cells
first and compute by your labels next: merge clusters into cell types and
compute PAGA of the types; split a cluster with two highlight pages and ask
label purity how clean the split is; push an annotation made in Python and join
its types in a dendrogram.

- **Automatic considers your fields too**, by the same rule as the file's, which
  goes by the name (`leiden`, `clusters`, …). For a pseudotime it takes the
  newest computed one before any other.
- **A result follows your field.** Rename the field or one of its categories and
  every result by it stays up to date; **Run again** uses the new name. Merge or
  delete a category, and the results by it are *out of date*, with the step that
  changed it named; undo that step and they are up to date again. (Merging
  categories of a field of the file, or of a computed one, makes a new field of
  your own and moves the first to **Deleted fields**: a result by the first is
  out of date until it is restored.)
- **What is drawn follows it too**: the PAGA graph on the plot, a result's
  diagnostics and a plot ordered by a dendrogram of your field, each under the
  names the field and its categories have now. Once cells changed group, the
  PAGA graph is not drawn, a diagnostic shows every cell together and a plot is
  ordered as without the dendrogram, each with a line that says so.
- **The same labels are computed once.** A field of the same name with the same
  categories on the same cells, one you deleted and pushed again for example, is
  *computed already*. Under another name (a duplicate, or the field renamed since) the
  method runs again and gives the same numbers.
- **Cells in no page.** A field made from pages gives them the label
  `Unassigned`, and a method takes that for a group like any other. Clear the
  label's box when you make the field and these cells have no category: every
  method then leaves them out.
- **A deleted field** is read by nothing until you restore it from **Deleted
  fields**.

A result whose values are not in this browser is made again from the labels as
they were, which the History keeps. When nothing holds them any more, the app
says so, and you run the method on the field as it is now.

**Run again** also uses the new name of a category that was the run's root, a
terminal state or its restriction, or that says which cells it took (**Cells**,
some categories of a field), in a field of yours and in one of the dataset.
Where you also merged or deleted a category of that field of yours since, the
run is asked by the names it had: one you had renamed is refused, and you choose
again in the form. Of two categories that traded names, it takes the one with
the name. It is off, with the reason, where the root or the cells were
clusters that another run has put its own in place of: choose among those in the
form.

A column of an `obsm` table that holds categories is not read as groups:
**Duplicate** it, and the copy is.

(compute-shared-options)=
## Options methods share

Every method has the first three; the last is of the methods that write something a view can show.

- **Cells**: what the method is computed on. *Automatic* (the default) is the
  cells the view in focus shows while it hides any, else every open cell, and
  the step and the result name the one it took. The other choices are *All open
  cells*, *Visible cells* (the cells the view in focus shows, after its filters), a
  highlight page, or some categories of a categorical field, the file's or
  {ref}`your own <compute-own-fields>`. The cells it is
  not computed on get no value: a missing label, a row of NaN in an
  embedding (its notice counts them as *not among the cells it was computed
  on*), no edge in a graph, no QC number or flag. Computing Leiden
  clusters on the categories `T cells` of `cell_type` is how one cluster is
  split further; computing a gene selection and PCA on the visible cells, once
  the QC outliers are hidden, leaves them out. A result keeps the cells it was
  computed on when you hide others later ({ref}`a-result-keeps-its-cells`).
- **Name** (scanpy’s `key_added`): the name the result is written under. Left
  blank, it is the method’s usual name: `neighbors`, `X_umap`, `leiden`,
  `pca`. For a method that writes scanpy’s fixed columns (QC metrics, QC
  flags, gene selection) a name is a suffix every column takes
  (`total_counts_raw`). **A key the file stores is never replaced**: on a
  file that already has `obs['leiden']`, the usual name becomes `leiden_2`
  (every key of a set together: `total_counts_2`, `n_genes_by_counts_2`), and
  a name you type that the file stores is refused with one that is free
  ({ref}`compute-names`).
- **When the key exists**: what happens when an earlier result *of the same
  method* has the name. *Replace it* (the default): the earlier one leaves
  with this step, and Undo brings it back; one computed on other cells is
  named in the result's notes. *Keep both*: the new one gets the
  next free number, as it always does beside another method’s result.
- **Show when done**: color by the new clusters or pseudotime, show the new
  embedding (a diffusion map's components), draw the new graph, the PAGA
  graph or the arrows of a velocity in the view in focus once it is computed.
  A result that writes
  several columns colors by its first (Palantir: the pseudotime); its other
  columns are one click away in the Computed list. A column with no value in
  any cell (Palantir's entropy when no terminal state stands out) leaves the
  view as it was, and the run's notes say why. Without it the
  result is added and nothing shown changes. If you do something else in the
  view meanwhile, or are drawing a lasso or dragging a selection when it
  arrives, the result is added without being shown; its notification offers
  **Show**, and so does its row in the Computed list. A method whose results
  are read elsewhere does not have it: PCA, whose latent space the data mapping
  takes when it names none; the methods of Integration, whose result takes its
  place there each time; a dendrogram, gene trends and Ligand-receptor, which
  the analyses and plots read. A run asked while a
  large dataset is still opening is shown when it lands: what the opening
  shows is no one's doing. Where part of a result is not shown (its values
  are not in this browser, an embedding the views cannot show, another view
  came into focus meanwhile), the run's notes say why, and its notification
  offers **Show** where Show can still show it.

(compute-reads-of-other-cells)=
### What a run reads that was made on other cells

You computed neighbors on every cell, then hid the doublets and press **Run** on
Clusters. Which graph should it read? One rule answers this for every input of
every method:

- **What says something of each cell stays that cell’s own.** A label, a
  pseudotime, a component of a PCA, a place in an embedding: a run on any of the
  cells it was made on reads it as it is.
- **What was made of the cells together is of exactly those cells.** A neighbor
  graph cut to a part of its cells loses the edges to all the others, and what is
  left falls into pieces: a clustering of it finds hundreds of clusters of a few
  cells. Highly variable genes chosen on every cell are not the ones that vary
  among the T cells.

So an option left to **Automatic** reads a result made on these very cells where
there is one, and else makes it first, on the cells the run takes and with the
options the one it found was made with. The status line says so (`Needs
neighbors`), and its (i) that there is one *of other cells*. It is written beside
the first, under a name of its own (`neighbors_2`): the graph of every cell stays
the one the data mapping names, and nothing made from it goes out of date. The
next run on the same cells reads what was made for them.

**What your file stores was made on every cell of the file**, so the same holds
for it when you compute on a part of them, or have opened a share of them:

| The file stores | On a part of its cells |
| --- | --- |
| A PCA, `X_scVI` or another latent space; a UMAP or another embedding; labels, a pseudotime, a diffusion map | Read as it is: each is a cell’s own |
| A neighbor graph | Neighbors of these cells are made first, in the latent space, of the columns, with the number of neighbors and the seed that its record names (`uns['neighbors']['params']`) |
| Highly variable genes | As many genes are selected first on these cells, in the flavor that `uns['hvg']` names |
| A PAGA to start a layout from | Read as it is, and said so: which groups it is by is your choice |

Some of these cannot be made again from what the file says, and are read as they
are, with the same warning as one you choose by hand: a graph corrected for
batches (BBKNN), one of several modalities (weighted nearest neighbors), of a
distance other than Euclidean or of weights other than UMAP’s, of a latent space
the file does not hold, or with no record; and genes chosen batch by batch,
with no record of the flavor, or in one that needs counts where the dataset holds
none. To have a graph of these cells then, compute
{ref}`neighbors <compute-neighbors>` in the latent space you mean and choose them
in the next steps (**Neighbor graph**). On every cell
of the file, its graph and its genes are read as they are.

**When you compute a graph or a latent space beside the one the data mapping
names**, its result says which of the two the next steps read on which cells:
*The next UMAP and clusters read part_connectivities on its 1,820 cells,
connectivities on its 3,696.* Where they do not read the new one, asked with
another number of neighbors for example, it says so, and by which name to choose
it. It points to **Use as graph** or **Use as latent space** only where the new
one holds every cell of the mapped one: the data mapping is for every cell.

What you choose by hand is read as you chose it. If it was made on other cells,
the line warns before the run (`Graph of other cells`), and the step and the
result say with how many cells it was made. They say the same of a graph made in
a latent space of every cell and read for a modality that measured only some of
them.

(compute-qc-metrics)=
## QC metrics

**What it computes.** The numbers poor cells stand out by, as scanpy’s
`calculate_qc_metrics`, in one pass over the counts. For each cell: its total
counts and its number of genes (with their log1p), the share of its counts
its 20 largest genes hold, and the counts and share of its mitochondrial,
ribosomal and hemoglobin genes. For each gene: the cells it is in, its mean
and total counts, and the share of cells without it. Color and filter by
them, or flag the outliers with {ref}`QC flags <compute-qc-flags>`.

**Options that matter.**

- **Gene families** (`qc_vars`; all three by default): whose share of each
  cell’s counts it writes. A family is found by the gene names the data
  mapping shows (in `raw` too, where `raw.var` has that column), human or
  mouse: mitochondrial genes start `MT-`, ribosomal
  `RPS` or `RPL` (as scanpy and Seurat count them), hemoglobin genes are the `HB` genes of the
  hemoglobin chains. Each chip says how many genes it names; a family with
  none says so in the result (the gene names may be ids: choose the symbols
  in Data mapping › Genes).
- **Top genes** (`percent_top`, 20): for each number N chosen, the share of
  each cell’s counts its N largest genes hold. Best Practices flags outliers
  by the top 20.
- Under More options: the **Matrix** ({ref}`compute-reading-the-matrix`).

**What it writes.** `obs['total_counts']`, `obs['log1p_total_counts']`,
`obs['n_genes_by_counts']`, `obs['log1p_n_genes_by_counts']`,
`obs['pct_counts_in_top_20_genes']`, and for each family `total_counts_mt`,
`log1p_total_counts_mt`, `pct_counts_mt` (`ribo`, `hb`); `var['n_cells_by_counts']`,
`var['mean_counts']`, `var['log1p_mean_counts']`, `var['pct_dropout_by_counts']`,
`var['total_counts']`, `var['log1p_total_counts']`. A file that already
stores any of these keys gets the whole set numbered (`total_counts_2`). The
computed `total_counts` is a column like any other: it is never taken as the
cells’ totals the expression values or a later method divide by, which keep
their own rule.

**Reading its numbers.** *Cells*, *Genes*, the *median total counts* and
*median genes*, *cells with no counts* (whose shares are no number), the genes
each family names, whether it *read counts*, and *values left out* (values of
the matrix that are not numbers, left out of every sum). Its plots are
{ref}`compute-diagnostics`.

**How it differs from scanpy, and why.**

- *The gene families are found by name.* scanpy reads `var` columns you write
  first (`adata.var['mt'] = …`); here the families are Cellucid’s patterns of
  the gene names, so a file of counts needs nothing written first.
- *A number of top genes above the genes is computed* (100%), where scanpy
  raises.
- *Its types do not follow the matrix’s:* `n_genes_by_counts` and
  `n_cells_by_counts` are int32 and `total_counts` float32 on every matrix.
- *A value that is not a number* is left out of every sum and counted, where
  scanpy’s sums become not a number.

**Cite.** McCarthy et al. (2017) for the metrics (scater), and Heumos et al.
(2023) for their use; the full references are in the
{ref}`method reference <compute-reference-qc-metrics>`.

(compute-qc-flags)=
## QC flags

**What it computes.** Which cells are outliers, by the rule of Single-cell
Best Practices’ quality-control chapter: a cell whose `log1p_total_counts`,
`log1p_n_genes_by_counts` or `pct_counts_in_top_20_genes` lies more than 5
median absolute deviations (MADs) from the median, on either side, is an
`outlier`; a cell whose mitochondrial fraction lies more than 3 MADs above
the median (on the logit scale) **and** whose mitochondrial share is above 8%
is an `mt_outlier`. The deviations are unscaled, as the chapter takes them,
so 5 is a wide margin that flags only clear outliers. **A flag removes
nothing**: compare the flagged cells with the rest, then leave them out of the
view with **Use › Hide the flagged cells** in Computed, and compute what follows
on the visible cells.

**Options that matter.**

- **Deviations** (5) and **Mitochondrial deviations** (3; left blank, no
  `mt_outlier` is written), and **Mitochondrial share above** (8%): the
  cut-off a cell must also pass, since the share differs between cell types.
- **Per sample** (on): the medians and deviations are taken within each
  sample, so a sample sequenced deeper is not flagged as a whole. **Samples**
  is the field: left to Automatic, the one the data names as its sample by
  its name (`sample`, `donor`, `batch`, `library_id`, …), else every cell
  together: with no sample field, the switch is drawn off and disabled,
  **Per sample · no sample field**, Samples says **Automatic: every cell
  together**, and the thresholds are taken over every cell: the result of Per
  sample off, whose recipe and scanpy line say so. Naming a field in Samples
  takes it per sample again. Off, every cell is held to one set of
  thresholds.
- Under More options: the **QC metrics** read. Left to Automatic, the newest
  QC metrics computed, else the columns the file stores under scanpy’s
  names, else QC metrics are computed first. A new threshold never reads the
  matrix again.

**What it writes.** `obs['outlier']` and `obs['mt_outlier']` (true or false;
no value for a cell with no total, or outside the cells computed on), and
`uns['outlier_thresholds']`: for each metric and sample, the median, the
deviation, the lower and upper bounds and the cells.

**Reading its numbers.** *Outliers* and *mitochondrial outliers*, how many
were flagged by each metric (*total counts*, *genes*, *top 20 share*), the
*groups*, and *metrics with no deviation*: a metric whose MAD is 0 in a
group (most cells alike) flags nothing there, and the result says so. *With either flag* counts the cells flagged in one field or both: `outlier`
does not hold the cells flagged by their mitochondrial share alone. **Hide the
flagged cells** hides those of both.

**How it differs, and why.** scanpy has no outlier flags; this is Best
Practices’ rule as its chapter stood when it was read (its notebook of
2026-09-29).

- *Per sample by default*, where Best Practices takes one set of thresholds
  over every cell: a deeper sample would otherwise be flagged whole.
- *The medians and deviations are over the values that are numbers*, where
  Best Practices’ code gives no number and flags nothing; and they are
  float64, where its columns are float32, so a cell within float32 rounding of
  a cut can differ.
- *A MAD of 0 flags nothing.*

**Cite.** Germain, Sonrel & Robinson (2020) for the rule, and Heumos et al.
(2023); the full references are in the
{ref}`method reference <compute-reference-qc-flags>`.

```{figure} ../../../_static/screenshots/analysis/compute-qc-flags-thresholds.png
:alt: A QC flags result opened in Computed on the 10k PBMC sample: the plot Thresholds per sample, the histogram of log1p_total_counts with its lower and upper bounds dashed, and the Metric and Group picks above it.
:width: 448px

QC flags’ **Thresholds per sample**: one metric’s histogram in one sample,
with the bounds a cell is flagged outside dashed.
```

(compute-scrublet)=
## Doublets

**What it computes.** How likely each cell is two cells read as one (a
doublet), by Scrublet (Wolock et al. 2019, scanpy's `pp.scrublet` with
`batch_key`). **Each sample is scored on its own, never pooled**: doublets
form within a capture, and a cell of one sample is never a doublet of cells
of another. Each sample's genes are selected and its principal components
found on its own (every sample in the same passes over the matrix); doublets
are simulated from random pairs of its cells, every cell's and simulated
doublet's nearest neighbours are found exactly, and a cell scores high where
its neighbours are mostly simulated doublets. A cell above its sample's
threshold is called a doublet, and **Use › Hide the flagged cells** in Computed
leaves those called out of the view.

**Options that matter.**

- **Sample field**: the field that says which sample each cell was captured
  in. It is never guessed: until a field is chosen, or **One sample** (every
  cell of one capture), the row says `Needs a sample field` and Run is off.
  The fields named like samples are listed first.
- **Expected doublet rate** (0.05, scanpy's): the share of the cells expected
  to be doublets, about 0.008 for each 1,000 cells captured in a 10x channel.
- **Threshold**: left blank, each sample finds its own between the two modes
  of its simulated doublets' scores (scikit-image's `threshold_minimum`); a
  number calls every sample at it.
- Under More options: **Simulated doublets a cell** (2), **Neighbors** (half
  the square root of each sample's cells), **Components** (30), **Center
  each gene** and **Scale each gene** (on), the **Matrix** (Automatic: the
  counts) and the **Seed**.

**What it writes.** `obs['doublet_score']`, `obs['predicted_doublet']` and
`uns['scrublet']` as scanpy writes them: by sample under `batches` with
`batched_by` (one sample's record alone for One sample), each with its
simulated doublets' scores, its parameters and its threshold where one was
found; `sc.pl.scrublet_score_distribution` draws it. A sample whose category no
file can hold as a key is under another name: `NK/T` is `NK_T` (each of
`/ \ : * ? " < > |` becomes `_`), which scanpy's plot, looking for the category,
does not find. The result says how many are; rename the category and the record
follows. A cell with no score, or
of a sample that found no threshold, has no call: `predicted_doublet` is
missing there.

**Reading its numbers.** *Cells scored* and *cells with no score*, *samples
scored*, *samples left out* and *samples with no threshold*, *doublets
simulated*, *cells predicted doublets* and their share. Its plot, **Doublet
scores by sample**, overlays a sample's observed and simulated scores with its
threshold (the sample with the most cells called first); its table has a row
a sample: its cells, those scored, the doublets simulated, the neighbours, the
threshold, the cells called, and Scrublet's three rates (detected, the share
of the cells scored called; detectable, the share of the simulated doublets
above the threshold; and the overall rate, their ratio). A **sample is left
out**, and named in the table's notes, where it has fewer than 2 cells with
values in at least 3 genes, too few cells for the doublets asked, or a
selection of fewer than 2 genes.

**How it differs from scanpy, and why.** On the PBMC 10k sample, over ten
seeds, its scores, calls and thresholds lie within scanpy's own spread
between seeds (scores' Spearman correlation with scanpy's 0.977 to 0.984,
calls agreeing on 99.7% to 99.9% of cells). It differs where it must:

- *The doublets are simulated in each sample's principal components*, each
  the mean of its two parents' components weighted by their totals: the same
  point as scanpy's simulation in the counts carried through the same
  normalization and projection. So `log_transform` and UMI subsampling, which
  would break that, are not offered.
- *Its pairs of parents are drawn by Cellucid's own seeded stream*, as many,
  none twice, so its scores lie within scanpy's spread across seeds rather
  than equal to one of its seeds.
- *Every sample's neighbours are found exactly*, each point's list the point
  itself and its nearest others, as scanpy means it; scanpy takes
  approximate neighbours from 8,192 points of a sample on, and below that its
  exact search usually lists the nearest others alone, which lowers its
  scores and thresholds.
- *The components are found by randomized block Krylov iteration*, as
  Compute's PCA finds them; scanpy takes ARPACK.
- *A cell's total and genes are counted over every gene*, where scanpy first
  leaves out the genes in fewer than 3 of a sample's cells.
- *A sample it cannot score is left out and named*, and a cell of no sample
  or with values in fewer than 3 genes has no score, where scanpy fails. *A
  sample with no threshold calls no cell* (missing), where scanpy writes
  False.
- `uns['scrublet']` holds no `doublet_parents`; `stdev_doublet_rate` (it
  sets only errors scanpy writes nowhere) and `knn_dist_metric` (the
  distance is Euclidean, scanpy's default) are not offered.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, doublets of its 25 samples take about 3 minutes (194 s), counting at most 1.05 GiB, and longer on a page whose workers do not share memory with it ({ref}`compute-full-size`). Before a run has chosen each sample's genes, its price is the most it can read and hold, and the time of the most work it can do at the speed the page expects of this computer (`up to about …`); that work is little more than a run does, and before a first run here has told how fast this computer is, the time allows for a slow one. Run again with the same options, it is priced at the genes that run chose.

**Cite.** Wolock, Lopez & Klein (2019); the full reference is in the
{ref}`method reference <compute-reference-scrublet>`.

(compute-normalize-total)=
## Size factors

**What it computes.** Each cell's size factor, as scanpy's
`pp.normalize_total` keeps it under `key_added`: the cell's total count
divided by the total every cell is normalized to, the **Expression
values** target ({ref}`compute-reading-the-matrix`: 10,000, or the median of
the cells' totals it froze). A cell's counts divided by its factor are its
normalized values. Color by it to see which cells were sequenced deeper, or
hand it to a model that takes size factors. **The matrix is never
rewritten**: the factors are a field of their own.

**Options that matter.**

- **Leave out highly expressed genes** (off): a gene that holds more than a
  share of some cell's total is left out of every cell's total, so a few very
  highly expressed genes do not set the factors (Weinreb et al., 2018). Under
  More options, **Share of a cell** (0.05) is that share.
- Under More options: the **Matrix** read; left to Automatic, the counts.

**What it writes.** `obs['size_factor']` (float32; no value for a cell
outside the cells computed on). A new Expression values target puts the
result out of date, since the target is part of its recipe.

**Reading its numbers.** *Cells*, *cells with no counts* (their factor is
0), *highly expressed genes left out*, and whether the matrix *read counts*.
The diagnostic **Size factor of each cell**
is their histogram, with their median and MAD in its table.

**How it differs, and why.**

- *The target is the Expression values target*, the total every method that
  normalizes and the values shown share; scanpy's `target_sum=None` takes a
  median of its own (over the totals after the genes left out, and over the
  cells with a count on a dense matrix only).
- *A matrix with a missing value (not a number) is refused*, where scanpy gives
  such a cell no factor.
- *The totals are float64*; scanpy compares a gene's count against a float32
  total on a sparse matrix, so a gene within float32 rounding of the share can
  differ.
- *Only the factors are written*, where scanpy also normalizes the matrix in
  place.

**Cite.** Wolf, Angerer & Theis (2018), and Weinreb, Wolock & Klein (2018)
when highly expressed genes are left out; the full references are in the
{ref}`method reference <compute-reference-normalize-total>`.

(compute-dsb)=
## DSB

**What it computes.** The surface proteins of CITE-seq, normalized by what each
antibody reads where there is no cell (Mulè, Martins & Tsang 2022, the R package
dsb). Antibodies that float free are caught by every droplet, so a cell without
a protein still counts some of it, more for one antibody than for another. The
droplets that caught no cell show how much. Then, for every protein and cell:

1. The count's logarithm (`log(count + 10)`), less the mean of the **empty
   droplets** and divided by their standard deviation. So a value says how many
   standard deviations above the background a cell lies, and **0 is background
   for every protein**.
2. Less the cell's own **technical noise**: what makes one cell read high for
   every antibody. It is told from the proteins the cell does not have and from
   the panel's **isotype controls**, antibodies that bind nothing.

DSB or CLR? CLR needs only the cells and compares proteins within a cell; its
values have no zero that means "absent". DSB needs the raw droplets, and its
values can be cut at the same number for every protein: about 3 to 4 is a
protein the cell has.

**To see your proteins as DSB:**

1. Open the run's Cell Ranger `outs/` folder (**Open… › Folder…**). From an
   `.h5mu`, an `.rds` or any other file, have its `raw_feature_bc_matrix.h5` at hand.
2. In **Compute › Prepare**, open **DSB**. From the folder, the raw file is read
   by itself; else press **Open raw droplets…** and choose it. The line says what was
   found in it. Press **Run**.
3. In a protein's legend, press **DSB** beside *Values*, or choose DSB for
   *Proteins* under **Session › Data mapping › Expression values**. Every protein is now
   colored and filtered in those values. **Raw counts** or **CLR** there, or
   Undo, brings the others back.

**Options that matter.**

- **Raw droplets** (`droplets`): Cell Ranger's `raw_feature_bc_matrix.h5`, the matrix of every
  droplet, not the filtered one. An `.h5ad` or an `.h5mu` that holds every droplet is read too.
  Choose several files at once where cells of **one staining** were run on several
  lanes. The file is read once, on your computer, and sent nowhere: its sums
  are kept (a few megabytes). The same file serves
  {ref}`Ambient RNA <compute-decontx-droplets>`.
- **Isotype controls** (`isotype_controls`): left blank, they are found by name (`IgG1_control`,
  `Mouse IgG2a isotype`). Name them yourself, apart by commas, where the panel
  calls them otherwise.
- Under More options: **Remove cell-to-cell noise** (`denoise_counts`, on), the second step;
  **RNA of an empty droplet**, least and most (`droplet_min` 32, `droplet_max` 316, as in dsb's
  own guide): the molecules of RNA of a droplet read as empty; and the **Matrix**
  (Automatic: the proteins' counts, whichever modality is mapped).

**Every droplet is one background.** The files chosen are read together, and the
cells are normalized together, as dsb's authors do for cells stained in one pool.
Cells stained on different days or with different lots of antibody have
backgrounds of their own: run DSB on a dataset of each.

**Reading its numbers.** *Proteins*, *empty droplets* and *isotype controls* say
what was read; some ten thousand empty droplets are usual, and a few hundred are
enough to tell a mean. *Proteins that hardly vary* read almost
the same in every empty droplet, so dividing by their spread **blows their
values up**: do not compare their height with another protein's. *Proteins with
no background* are not in the raw file, or read the same in every empty droplet,
and have no value. *Cells with no protein count* have none either. *Droplets not checked*: the cells'
names hold no barcode, so nothing can say whether the raw file is of these cells.
The plot **Technical noise of each cell** is the histogram of what is taken off:
cells far on its right caught every antibody, as clumps and dying cells do.

**What it writes**, all in the protein modality. `layers['dsb']`, the values;
`var['dsb_mean']` and `var['dsb_sd']`, each protein's background;
`obs['dsb_noise']`, each cell's technical noise, and `var['dsb_slope']`, how far
each protein follows it; `uns['dsb']`, how it was run, with the isotype controls
used and the proteins that hardly vary or have no background. A value is
`(log(count + 10) − mean) / sd − slope · noise`. The layer is worked out of those
as it is read, so it takes no room and is there at once at any size.
**Save a copy** and both packages write it in full, as dsb gives it.
A DSB value may be below 0, and it is not a count: the methods that read counts
go on reading the counts. To compute on DSB (a PCA of the proteins, say), choose
`dsb` under that method's **Matrix**. To test it, map the proteins and choose
`dsb` as the expression matrix of **Differential expression** or **Marker genes**.

**Refusals, and what to do.** *Needs raw droplets*: choose the raw file, or use CLR,
which needs none. *Droplets of other cells*: fewer than nine in ten of the cells'
barcodes are in the raw file, so it is of another run, or a capture is missing.
*No proteins in the raw file*: it is the raw file of a run without antibodies.
*No empty droplets*: the filtered file was chosen, or the range of RNA leaves none.

**How it differs from dsb, and why.** On the 5,247 PBMC of 10x's sample with 32
proteins and three isotype controls (72,093 empty droplets), the background is dsb's to 14
digits; every protein correlates with dsb's at 0.99999999 or more, and no value lies
farther than 0.008 from dsb's, or 0.03 without isotype controls.

- *The two groups of a cell's proteins, low and high, are told apart from another
  start* (the lower and the upper half of its values), where dsb's mclust starts
  from a hierarchical clustering. That is the whole of the difference above.
- *The empty droplets are chosen here*, by their RNA; dsb is given a matrix of
  them. The cells of your dataset are never among them.
- *A cell without a protein count and a protein without a background have no value*,
  where dsb stops or divides by 0.
- The result is the same in every browser and on any number of cores.

**How long it takes.** 100,000 cells with 192 proteins take 5 seconds in Chromium
with 16 processors and 1,000,000 take 34 seconds, and you can go on working meanwhile;
dsb takes 5 min 44 s and 54 min on the same cells, on one thread. Reading
the raw file comes first, once: 3 seconds for that of the 5k PBMCs (153 MB, 6.8
million barcodes). Afterwards a protein shows as fast as its counts do.

From Python or R, `viewer.compute_dsb(droplets=...)` and
`cellucid_compute_dsb()` run the same.

**Cite.** Mulè, Martins & Tsang (2022); the full reference is in the
{ref}`method reference <compute-reference-dsb>`.

(compute-highly-variable-genes)=
## Gene selection

**What it computes.** The genes that vary most across the cells: the genes
PCA, and everything after it, is computed from. Most genes add only noise to
the distances between cells; a selection of a few thousand keeps the
structure and makes PCA fast.

**Options that matter.**

- **Flavor**: how a gene’s variation is measured. Automatic is the
  **binomial deviance** of the counts when the matrix it reads holds counts
  (Townes et al., the method Single-cell Best Practices advises; scry’s
  `devianceFeatureSelection`), and **seurat** when that matrix holds no
  counts or when no number of genes is given. Once priced, the list says
  which (`Automatic: Binomial deviance`), the options shown are that
  flavor’s, and the step’s line is that flavor’s. **Pearson residuals** (Lause et
  al.) and **seurat_v3** also model the counts; **seurat** and **cell_ranger**
  read the counts normalised to the Expression values target and log1p, as
  scanpy’s do. Of a matrix that holds no counts, **seurat** takes the values
  for `log1p` values and reads them back through `expm1`, as scanpy’s always
  does, whether or not the file records a `log1p`. It reads them as stored where
  they are known not to be logged: the matrix’s own first values show it, or
  you set them to **As stored** in Data mapping. The genes are
  then those of the same values logged. **cell_ranger** reads any such matrix
  as stored. A note of the result says which. A matrix with a value too large
  to be a `log1p` (read back, past what a float32 holds) is refused for
  seurat: choose cell_ranger, or a matrix of counts or of `log1p` values.
- **Another choice for some tissues.** Pearson residuals with 2,000 genes, then
  **Scale each gene** in PCA, separated cell types a little better than the
  defaults on eight datasets of blood, marrow, heart, pancreas and fetal organs,
  and worse on both datasets of the brain ({ref}`the numbers <compute-record-defaults>`).
- **Genes** (`n_top_genes`, 4,000): exactly this many genes are selected, the
  most variable first. Left blank, seurat and cell_ranger select by their
  cut-offs of mean and dispersion (**Least mean**, **Most mean**, **Least
  dispersion**, **Most dispersion**) instead, as scanpy does.
- Under More options: **Least cells of a gene** (20): a gene in fewer cells
  is left out before the selection, as Best Practices orders them. Every
  flavor selects among the other genes exactly as scanpy does after
  `sc.pp.filter_genes(min_cells=20)`: the loess, the bins, the ranks and,
  for Pearson residuals and the deviance, each cell’s total are of those
  genes. A gene left out has no statistics. The step’s lines run
  `filter_genes`, the call on a copy of the genes kept, and put the columns
  back. A cell counts for a gene when its value is not 0, where scanpy
  asks for a value above 0, here and for the genes seurat and cell_ranger read
  in each batch: the same on counts and on `log1p` values, other genes on a
  matrix with values below 0 (scaled or centered); **Batches** (`batch_key`): a field whose
  batches are each measured apart and then combined, so genes that differ
  between batches are not taken for variable ones; and each flavor’s own
  (**Bins of the mean** for seurat, whose bins are of equal width;
  **Loess span** for seurat_v3; **Overdispersion** and **Clip residuals at**
  for Pearson residuals; cell_ranger bins by percentiles and reads none),
  and the **Matrix**.

**What it writes.** `var['highly_variable']` (true for the genes selected) and
the flavor’s statistics under scanpy’s names: `means`, `dispersions` and
`dispersions_norm` (seurat, cell_ranger); `variances`, `variances_norm` and
`highly_variable_rank` (seurat_v3); `variances`, `residual_variances` and
`highly_variable_rank` (Pearson residuals); `binomial_deviance` (the
deviance). With no batches, the rank marks exactly the genes selected, 0 the
most variable; with batches it is a gene’s median place in the batches that
rank it among the genes asked, so more genes have one than are selected, as in
scanpy. With batches there are also
`highly_variable_nbatches` and `highly_variable_intersection`; and
`uns['hvg']` with the flavor. It becomes the data mapping’s highly variable
genes when the mapping names none of the genes it reads (or with **Use as
highly variable genes**), so Marker genes and the analyses kept to the
highly variable genes read it. A new selection under the same key replaces
the earlier one whole, whatever its flavor.

**Reading its numbers.** *Genes*, *Candidates* (genes in enough cells, with
the flavor’s statistic), *Selected*, *Asked*, and *tied at the cut and left
out*: when genes tie with the last one selected, the genes first in the file
are taken, so the selection holds exactly the number asked. *Batches* and
*Batches left out*: a variance needs two cells, so a batch of a single cell
is left out (with no batch field, every cell is one batch). When no batch
holds two cells, or no gene passes the cut-offs or stands out from the others,
the run ends and says so, and nothing is added. *Values left out*: values of a matrix of no counts that
are not a number. *Values below 0*: of a matrix seurat read back, the values no
`log1p` of a count is; with any, the matrix is not one for seurat. Its plot is the flavor’s statistic
against each gene’s mean ({ref}`compute-diagnostics`).

**How it differs from scry and scanpy, and why.**

- *The deviance by default*, which scanpy does not have: Best Practices finds
  it selects genes better on counts, and it needs no normalisation.
- *Exactly the number asked*, in every batch too, where scanpy takes every
  gene tied with the last.
- *Genes in fewer than 20 cells are left out first*, as Best Practices does
  with `filter_genes`; scanpy’s function and scry’s take every gene they are
  given.
- *seurat reads the normalised counts directly*, not `expm1` of float32 log
  values (a matrix that holds no counts it reads back as scanpy does, unless its
  values are known not to be logged, which scanpy reads back all the same);
  *cell_ranger merges percentile bins* that share an edge, where
  scanpy fails; *seurat_v3’s loess is fitted at every gene*, not interpolated
  on a k-d tree, which can move genes at the cut; *Pearson residuals clip each
  batch at the square root of its own cells*, where scanpy clips every batch
  at the first one’s.
- *A batch of a single cell is left out*, where scanpy’s variance of it is no
  number; with no batch of two cells the run is refused.
- *A value that is not a number is left out and counted*, where scanpy’s
  statistics of its gene become no number.

**Cite.** A run cites the paper of the flavour it ran: Townes et al. (2019)
for the deviance, Lause, Berens & Kobak (2021) for Pearson residuals, Stuart
et al. (2019) with Cleveland (1979)'s loess for seurat_v3, Satija et al.
(2015) for seurat and Zheng et al. (2017) for cell_ranger; the full
references are in the {ref}`method reference <compute-reference-highly-variable-genes>`.

```{figure} ../../../_static/screenshots/analysis/compute-gene-selection-deviance.png
:alt: A gene selection result opened in Computed on the 10k PBMC sample: the plot Deviance of each gene, the binomial deviance of every gene in at least 20 cells against its rank, the 4,000 selected apart from the rest and the cut dashed.
:width: 448px

The deviance of each gene against its rank, the selected genes apart and the
last one selected dashed.
```

(compute-pca)=
## PCA

**What it computes.** The principal components of the selected genes: the
latent space neighbors, UMAP and clustering are computed from when the
dataset has none. Each cell gets its coordinates on 50 components, and each
gene its loading on each.

**Options that matter.**

- **Components** (`n_comps`, 50): how many. They are capped at one fewer than
  the cells and than the genes, where scanpy would refuse; the result says how
  many it holds.
- **Only the selected genes** (on) and **Gene selection** (`mask_var`): the
  genes the components are computed from. Left to Automatic, the gene
  selection computed last on this matrix’s genes, else the highly variable
  genes the data mapping names; with neither, a gene selection is computed
  first with its defaults. Off, every gene is used, which is slower and lets
  genes that only add noise in. With surface proteins mapped, Automatic is
  every protein but the isotype controls and the hashtags, found by their names
  (`IgG1_control_TotalSeqB`, `Isotype_RTK2758`; `Hashtag_1`): a panel is short and
  was chosen, a control measures what binds a cell without its antibody’s target,
  and a hashtag says which sample a cell is of. Off, they are read too.
- Under More options: **Values**: Automatic is the counts normalised to the
  Expression values target and log1p (*Log-normalized*), as the values shown
  are, or the values as stored on a matrix that holds no counts; *Pearson
  residuals* model the counts instead. **Center each gene** (on), **Scale each
  gene** (off, as Best Practices advises: scaling lifts genes that only vary by
  noise), the **Matrix** and the **Seed**.

**What it writes.** `obsm['X_pca']` (the cells’ coordinates), `varm['PCs']`
(the genes’ loadings, 0 for a gene outside the selection) and `uns['pca']`
(the variance and variance ratio of each component, its parameters, and
each selected gene's mean when centred and standard deviation when scaled,
NaN for every other gene: what another dataset's cells are projected on the
components with, {ref}`compute-ingest`),
scanpy’s keys; with a name `K`, all three are `K`. It becomes the data
mapping’s latent space when the mapping names none (or with **Use as latent
space**), and it is a matrix of components the views can show at any two or
three of its columns (Session › Data mapping › Embeddings).

**Reading its numbers.** *Components*, *components that vary* (fewer when the
cells hold less structure than asked for), *variance explained* by all of
them and by *the first*, the **elbow** (the component after which the
variance flattens; not how many to use, since smaller cell types often need
the later ones, {ref}`as measured <compute-record-defaults>`) and the *variance ratio by component*, a list that opens
as a table. Its plot is the variance by component, with the elbow and the
components neighbors read ({ref}`compute-diagnostics`): neighbors read all
of them unless told how many (**Columns used**).

**What a run reads.** PCA passes over the selected genes thirteen times when
the file stores its matrix by cells, twenty-three times by genes. Where this
browser’s memory room holds one pass of the selected genes, PCA reads the
matrix once and holds it for the run (its price says how much); otherwise it
reads it again on each pass, with the same result
({ref}`compute-reading-the-matrix`). Holding it is what makes the run short,
and it takes memory: with 2,000 selected genes of 842,000 cells the whole
browser held about 3.5 GB at its highest.

**How it differs from scanpy, and why.**

- *Randomized block Krylov iteration, not ARPACK.* ARPACK is compiled Fortran
  that does not run in a browser. The block Krylov method reaches the same
  components in a fixed number of passes over the matrix, which matters when
  each pass reads a file: against scanpy’s ARPACK the subspace overlaps above
  0.9999 and each cell keeps over 99.5% of its 15 nearest neighbours.
- *Not scaled by default*, where scanpy’s tutorials scale first: Best
  Practices advises against it. Scaling, when asked, never clips (scanpy’s
  `max_value` is not offered).
- *Each component’s sign makes its largest loading positive*, as
  scikit-learn does since 1.5.
- *Centred without a copy of the matrix*: the mean is taken out inside the
  products, so the matrix stays sparse.
- *Pearson residuals* are of each cell’s total over every gene, not over the
  selected genes, and are never stored as a dense matrix.

**Cite.** Halko, Martinsson & Tropp (2011) and Musco & Musco (2015) for the
method; Lause, Berens & Kobak (2021) too for a run of Pearson residuals. The
full references are in the {ref}`method reference <compute-reference-pca>`.

```{figure} ../../../_static/screenshots/analysis/compute-pca-variance.png
:alt: A PCA result opened in Computed on the 10k PBMC sample: the plot Variance by component, a bar for each of the 50 components with the cumulative share as a line, the elbow marked.
:width: 448px

PCA’s **Variance by component**: the elbow where the variance flattens, and
the components a neighbor graph computed from it reads.
```

(compute-integration)=
## Integration: correcting for batches

Cells of one type from two donors, two runs or two protocols often lie apart
because of how they were made, not of what they are. A **correction for
batches** takes that part out, so neighbors, a UMAP and clusters join the same
kinds of cells across batches. Run PCA and a UMAP first and color the UMAP by
the batch: where the batches already overlap, there is nothing to correct.

**Which one.**

| | {ref}`Harmony <compute-harmony>` | {ref}`BBKNN <compute-bbknn>` | {ref}`ComBat <compute-combat>` |
|---|---|---|---|
| Changes | The components: cells of a kind moved onto each other across batches | The neighbor graph: each cell gets neighbors in every batch | The components: each gene's mean and spread evened out between batches |
| Read by | What reads a latent space: neighbors, and all after them | What reads a graph: UMAP, ForceAtlas2, Leiden, PAGA | What reads a latent space: neighbors, and all after them |
| Takes | One batch field or several | One batch field | One batch field, and fields whose differences stay |
| Costs | Seconds, from the components there are | A neighbor search in every batch | A PCA: many passes over the matrix |
| Goes wrong when | Kinds of cells that lie close are shared by few batches: they blur | A cell type is in one batch only: it is tied to its nearest cells in the others | The batches hold different shares of the cell types: that difference is evened out too, unless you name it |

Start with Harmony: it is quick, corrects each kind of cell by itself, and what
it makes can be measured.

**What a correction changes.** It becomes what the next steps read: left to
Automatic, neighbors, UMAP and clusters computed after it start from the
corrected components or graph, and the notification says which, for as long as
they do: another correction, Undo or another choice takes it back. The data
mapping names it, so the Data mapping panel shows it, and Undo brings back
what was there. **Expression stays as it is**: colors by gene, Marker genes
and Differential expression read the values of the file, never corrected ones,
which is how tests should be done. A correction left to Automatic itself starts
from the uncorrected components, also when another correction is mapped, so two
of them correct the same thing and can be compared.

**What no method can do.** Where a batch is also the only one of a condition
(every healthy donor in one run, every sick one in the other), the two
differences are one, and the correction takes out both. When another field
splits the cells exactly as the batch field does, the form's line says
**Batches match another field** before you press Run; the (i) names the field,
and the result's details repeat it. A field that holds the batches' own names
again (`D12` and `D12_atlas`) raises nothing. The run is not refused: only you
know whether what that field says may go. Donors nested in conditions are the usual
design and raise no note, but a difference between the conditions can still
shrink. A run on cells of one batch is refused (`One batch only`), and so are
cells with no batch: leave them out under **Cells**.

**A walk through one**, on counts of several donors with PCA, a UMAP and
clusters computed:

1. Compute › Integration › Harmony, **Batch fields** the donor, Run. (A dataset
   that comes with a corrected latent space has that one mapped: to correct by
   yourself, compute PCA and choose it under Data mapping first.)
2. Press **Carry over** in its notification. It lists `neighbors`, `X_umap`
   and `leiden`, each with its new name, and computes them beside the old ones
   ({ref}`how it works <compute-carry-over>`).
3. **Keep view**, then show `X_umap` in one view and `X_umap_harmony` in the
   other, both colored by donor, then by cell type.
4. Compute › Quality › {ref}`Batch mixing <compute-batch-mixing>`, **Batch
   field** the donor, **Cell types** your labeling. **Latent space** is
   already the corrected one and **Compare with** the space before. The notification answers with two pairs of
   numbers, before → after: that of the batches should rise, that of the cell
   types should hardly move.
5. Not better? Undo, and try another method, or a different batch field.

**Look at step 4 before you build on a correction.** A correction that ran is
not a correction that worked: it can leave the batches as far apart as they
were, or mix them so thoroughly that cell types blur, which only the numbers
with **Cell types** show. The sample dataset *Developing human lung (He)*
(71,650 cells, 12 samples, 128 cell types) is a case to try. The median cell's
neighbors hold as many samples as this many even ones (more is better mixed),
and as many cell types (1 is a cell among its own):

| Latent space | Samples | Cell types |
|---|---|---|
| Uncorrected components | 2.54 | 1.18 |
| Harmony | 4.02 | 1.90 |
| ComBat | 2.12 | 1.29 |
| ComBat, the cell types kept | 2.35 | 1.10 |
| The one the dataset came with, by scVI | 4.33 | 2.07 |

Harmony joined these samples, and its types lie less apart for it, as with
scVI: many of the 128 are fine kinds of one cell. ComBat did not join them,
nor does scanpy's own, which gives the same components.

(compute-harmony)=
## Harmony

**What it computes.** A corrected copy of a latent space, PCA's components as a
rule: cells of the same kind from different batches are moved onto each other
(Korsunsky et al. 2019). The cells are shared out among clusters that are each
drawn to hold every batch in its share of the cells; in every cluster, what
sets a batch apart is taken out of its cells; and both are done again until the
clusters no longer improve. So each kind of cell has a correction of its own.

**Options that matter.**

- **Batch fields** (`batch_key`, harmonypy's `vars_use`): the fields that say
  which batch a cell is of, one or several. They are never guessed: until one
  is chosen the row says `Needs a batch field`. With several (the donor and the
  chemistry), each one's differences are taken out beside the others', and the
  result counts as a batch the cells alike in all of them. A field with a single
  batch among the cells corrects nothing, which the result's notes say.
- **Mixing strength** (`theta`, 2): how strongly each cluster is pulled to hold
  every batch. More mixes the batches more and blurs kinds of cells that only
  some of them hold; 0 does not pull at all.
- Under More options: the **Latent space** (Automatic: one no integration made,
  the mapped one first; PCA is computed first where there is none), corrected in
  every column; **Clusters** (`nclust`, one for every 30 cells of the run, at
  most 100); **Cluster softness** (`sigma`, 0.1); **Correction penalty**
  (`lamb`): what holds a correction back, left blank set for each batch in each
  cluster from the cells expected of it there; **Iterations, at most** (10) and
  **Settled below this improvement** (0.01); and the **Seed**.

**When not to use it.** Whatever differs between the batches is reduced, and
Harmony cannot know what of it matters to you: where each batch holds one
condition, the condition's difference shrinks with the batches'. It moves cells
in the latent space alone, so nothing that reads genes changes. A batch of a
single cell, or of cells that no other batch has the like of, says little about
its own correction.

**What it writes.** `obsm['X_pca_harmony']`, as wide as what it corrected, and
`uns['harmony']`: what was asked, each batch with its cells and how far they
moved, and the fit by iteration; with a name `K`, `obsm['K']` and `uns['K']`. A
cell whose latent row is not finite has no corrected one. It becomes the data
mapping's latent space, and the neighbor graph of the uncorrected components is
no longer the mapped one. In scanpy, name it:
`sc.pp.neighbors(adata, use_rep='X_pca_harmony')`.

**Reading its numbers.** *Batches corrected*, *clusters*, the *iterations* and
whether the run *settled*, and the *mean distance moved*, as a share of the
spread of the latent space. The form's time is of as many iterations as you
allow (*up to*); most runs settle earlier. None of them says whether the
batches mix: {ref}`Batch mixing <compute-batch-mixing>` does.

**How it differs from harmonypy, and why.** On planted cells, one
correction from harmonypy 2.1.0's own shares of the cells is its correction to
less than one part in a million, and five iterations from its starting clusters
to two parts in a million. Harmony draws at random, so two runs of harmonypy with other
seeds differ, and a run here is one more such seed: on cells of the heart, the
lung and Pancreas it takes as many iterations, keeps as many of each cell's
nearest cells and mixes batches and cell types as harmonypy's five do. The
draws go by a cell's place in the file, in harmonypy as here: the same cells
stored in another order give the result of another seed, even with the same one.

- *Its random numbers are its own*: the same in every browser and on any
  number of cores, which harmonypy's are not.
- *Fewer than 15 cells* are corrected in one cluster, where harmonypy refuses
  them.
- *A row that is not finite* is left out and counted, where harmonypy refuses
  the space.
- *One strength, softness and penalty for every field*; harmonypy also takes one
  for each field or batch, and a protection of small batches (`tau`), off unless
  it is asked for.

**Cite.** Korsunsky et al. (2019) and Patikas et al. (2026); the full
references are in the {ref}`method reference <compute-reference-harmony>`.

(compute-bbknn)=
## BBKNN

**What it computes.** A neighbor graph that joins the batches (batch balanced
k nearest neighbors): each cell's nearest cells are looked for in every batch
apart, a few in each, and the lists together are weighed as neighbors are.
The components are not changed, so only what reads the graph follows: a UMAP,
ForceAtlas2, clusters, PAGA. t-SNE, layout quality and batch mixing find
neighbors of their own in the components, and stay as they were.

**Options that matter.**

- **Batch field** (`batch_key`): the field whose categories are the batches.
  It is never guessed: until one is chosen the row says `Needs a batch field`.
- **Neighbors in each batch** (`neighbors_within_batch`, 3): how many each
  cell gets in every batch, itself counted in its own. With 10 batches, 3
  gives each cell 30. More joins the batches more firmly and blurs small
  groups. Every batch needs at least as many cells; a smaller one is refused
  by name.
- Under More options: the **Latent space** (Automatic: one no integration
  made, the mapped one first; PCA is computed first where there is none),
  **Columns used** (all, where bbknn takes the first 50) and **Edges kept for
  a cell, at most** (`trim`): an edge stays only where it is among this many
  heaviest of both its cells. Left blank it is ten times a cell's neighbors;
  fewer keeps kinds of cells apart that no batch shares, 0 keeps every edge.

**When not to use it.** Every cell is given neighbors in every batch, whether
or not that batch holds its kind. The weights of such edges are low, but a cell
type of one batch only is still drawn toward its nearest neighbor of the
others. With many batches the graph also grows: its edges, its time and its
memory follow the number of batches.

**What it writes.** `obsp['bbknn_distances']`, `obsp['bbknn_connectivities']`
and `uns['bbknn']`, beside the uncorrected `neighbors`; with a name `K`,
`K_distances`, `K_connectivities` and `uns['K']`. It becomes the data mapping's
neighbor graph. In scanpy, name it: `sc.tl.umap(adata, neighbors_key='bbknn')`.

**Reading its numbers.** *Batches*, *neighbors of a cell* over all of them,
*edges* and *edges trimmed*, and the *recall* of the search as
{ref}`neighbors <compute-neighbors>` report it (*exact search* where every
pair was compared). How well the batches mix is not among them, and Batch
mixing does not measure this graph: a graph that takes neighbors from every
batch mixes by construction, so it is refused there. Judge it by the UMAP and
the clusters made from it, colored by batch and by cell type.

**How it differs from bbknn, and why.** On planted batches and on Pancreas,
every neighbor and every edge kept, trimmed or not, is that of bbknn 1.6.0
with its exact search (`computation="cKDTree"`), the weights within single
precision.

- *Its own search*, since bbknn's default (annoy) is compiled and approximate,
  and misses many of the nearest cells. A batch under 4,096 cells is compared
  whole; what a larger one's search reached is the result's recall. The lines
  in the details ask bbknn for its exact search.
- *A cell with no batch is refused*, where bbknn counts the missing values as
  a batch or fails.
- *A copy of a cell stays among its neighbors*, at a distance of 0, where
  bbknn's sparse matrix drops it.
- *Euclidean distance only.*

**Cite.** Polański et al. (2020), and McInnes, Healy & Melville (2018) for the
weights; the full references are in the
{ref}`method reference <compute-reference-bbknn>`.

(compute-combat)=
## ComBat

**What it computes.** Principal components of the selected genes with each
gene's mean and spread evened out between batches (Johnson et al. 2007): for
every gene, each batch's shift and scale are learned, drawn toward what the
other genes of that batch show, and taken out. What scanpy does in two calls,
`sc.pp.combat` then `sc.pp.pca`, is one method here, because the corrected
matrix between them is never made: it would hold a value for every cell and
gene, zeros included.

**Options that matter.**

- **Batch field** (`batch_key`, scanpy's `key`): the field whose categories are
  the batches. It is never guessed. A batch of one cell is refused.
- **Keep differences between** (`covariates`, none): fields whose differences
  stay in the values, such as the condition or the cell types. Without them, a
  difference between conditions goes with the batches' wherever the batches
  hold the conditions in different shares. A field that follows the batches,
  each batch of one condition, cannot be told apart from them: Run is refused
  before it starts, by name, and says what to do. Cells with no value in a
  field kept are refused too.
- **Components**, **Only the selected genes**, **Gene selection**, and under
  More options **Values**, the **Matrix** and the **Seed**: as
  {ref}`PCA <compute-pca>` has them. ComBat takes log-normalised values, never
  counts.

**When not to use it.** ComBat takes for granted that the batches hold the same
kinds of cells in like shares. Where they do not, part of that difference is
taken for the batch's: name the cell types under **Keep differences between**,
or use another method. It moves each gene as a whole, the same for every cell
of a batch, so a difference that is there in one cell type and not in another
stays. Whether it mixed your batches is a question for
{ref}`Batch mixing <compute-batch-mixing>`.

**What it writes.** `obsm['X_pca_combat']`, `varm['PCs_combat']` and
`uns['pca_combat']`, in the form of PCA's (the record says the batches, their
cells and the fields kept besides), and two tables of the genes,
`varm['combat_scale']` (a column a batch) and `varm['combat_shift']` (a column a
batch, or a batch with its values of the fields kept, as `d1 & B cell`), NaN on
the genes that were not used; with a name `K` they are all `K`, `K_scale` and
`K_shift`. It becomes the data mapping's latent space, and the neighbor graph
of the uncorrected components is no longer the mapped one.

**The corrected values, when you need them.** They are not stored, and nothing
in Cellucid reads them. A gene's corrected value is its log-normalised value
times its batch's scale, plus its shift, so the two tables rebuild them in
Python for the genes used:

```python
import scanpy as sc

sc.pp.normalize_total(adata, target_sum=1e4)  # of counts, over every gene, to the total the result's details say
sc.pp.log1p(adata)
scale = adata.varm["combat_scale"].dropna()
shift = adata.varm["combat_shift"].loc[scale.index]
batch = adata.obs["donor"].astype(str)
values = adata[:, scale.index].X.toarray()
corrected = values * scale[batch].to_numpy().T + shift[batch].to_numpy().T
```

and in R, from a Seurat object the session was applied to, whose `data` layer
is normalised to the same total:

```r
scale <- SeuratObject::Misc(object, "combat_scale")
shift <- SeuratObject::Misc(object, "combat_shift")
genes <- rownames(scale)[!is.na(scale[, 1])]
batch <- as.character(object$donor)
values <- as.matrix(SeuratObject::LayerData(object, "data")[genes, ])
corrected <- values * scale[genes, batch] + shift[genes, batch]
```

A SingleCellExperiment holds the two tables in `rowData(sce)$combat_scale` and
`rowData(sce)$combat_shift`. With fields kept, the shift's column is the batch
and the values of those fields, joined by ` & `. The cells must be those the
correction was computed on.

**Reading its numbers.** *Batches corrected*, then PCA's (*components*, the
*variance explained*, the elbow), the *genes that never vary* within the
batches, which take no part in what is learned, and the *most fitting rounds* a
batch took. Its plot is the variance by component. None of them says whether
the batches mix: {ref}`Batch mixing <compute-batch-mixing>` does.

**How it differs from scanpy, and why.** On planted counts and on Pancreas,
with and without fields kept, each gene's scale and shift is scanpy 1.12.6's
to 1 part in 10¹², after as many rounds, and the components hold PCA's own
agreement (the subspaces overlap above 0.9999). On the lung sample's 71,650
cells each of the 50 components is scanpy's, cell by cell.

- *A gene that never varies within the batches is set aside.* In scanpy one
  such gene ends the fitting of every batch after its first round.
- *A field kept that repeats part of another* (cell types beside their
  lineage) is fitted once, where scanpy inverts a matrix that has no inverse;
  one that follows the batches is refused.
- *Fields kept are categorical*: scanpy's numeric covariates are not offered.
- *The components* are found as {ref}`PCA <compute-pca>`'s are, not by ARPACK.

**Cite.** Johnson, Li & Rabinovic (2007), and Halko, Martinsson & Tropp (2011)
and Musco & Musco (2015) for the components; the full references are in the
{ref}`method reference <compute-reference-combat>`.

(compute-neighbors)=
## Neighbors

**What it computes.** For every cell, its nearest cells in a latent space, and
from them the weighted neighbor graph (UMAP’s fuzzy simplicial set, the graph
scanpy computes) that UMAP, clustering and the later methods read.

**Options that matter.**

- **Latent space** (`use_rep`): the `obsm` array cells are compared in. Left
  to Automatic it is the latent space the data mapping names, else the best
  one by its name: a batch-integrated latent (`X_scVI`, `X_scANVI`,
  `X_pca_harmony`, `X_scanorama`, …) before `X_pca`, `X_pca` before `X_lsi`.
  An array named as an embedding (`X_umap`, `X_tsne`), or of three columns or
  fewer, is never taken. With none, PCA is computed first; an array of no
  name Cellucid recognizes (`X_custom`) is never guessed, but the status line
  says there is one (`First PCA, or a latent space`) and its (i) names it, so
  you can choose it here instead. `compute_price` answers the same as
  `passed_over`.
- **Neighbors** (`n_neighbors`, 15): how many neighbors a cell has, the cell
  itself counted, as in scanpy. Fewer keep small groups apart; more give a
  smoother graph and broader clusters.
- Under More options: **Columns used** (`n_pcs`, the first columns of the
  latent space only; PCA’s elbow is not the number to put here: with its
  components alone, cell types are often lost) and the **Seed**.

**What it writes.** `obsp['distances']` (each cell’s neighbors with their
distances), `obsp['connectivities']` (the weighted, symmetric graph) and
`uns['neighbors']` (scanpy’s record of how the graph was made), under
scanpy’s own keys and in scanpy’s own form, so scanpy’s functions read them
as they read their own (`sc.tl.umap` and `sc.tl.diffmap` were run on the
record with scanpy 1.11.5). With a name `K` the
keys are `K_distances`, `K_connectivities` and `uns['K']`, as scanpy writes
them. It becomes the data mapping’s neighbor graph, which UMAP, clustering and
the later methods read when left to Automatic, when the mapping names none (or
with **Show when done** or **Use as graph**). A file that stores a graph has one
mapped already: yours is then written beside it, its result says which graph
the next steps read, and each of them reads yours by its name (**Neighbor
graph**).

**Reading its numbers.** *Recall* says how many of each cell’s true nearest
neighbors the search found, measured on 2,000 cells searched exactly: the
mean, and the value for the hardest hundredth of the cells. The search aims
for a mean of 95% and 80% for the hardest hundredth; a result under that says
so. *Cells left out* counts cells whose latent row holds a value that is not
a number: they have no neighbors.

**How it differs from scanpy, and why.**

- *Its own search.* scanpy searches with pynndescent, compiled code that does
  not run in a browser and whose result depends on the threads it runs on.
  Cellucid’s search follows the same method (a forest of random-projection
  trees, then rounds of neighbor exchange), written so that the result is one
  result on any number of cores and in every browser. Under 5,600 cells it
  compares every pair, which is exact and cheaper there.
- *Wider lists.* The search keeps more candidates a cell than it returns,
  because recall follows the width of the lists, more so in latent spaces of
  many dimensions.
- *Exactly symmetric weights*, and a cell with fewer neighbors than asked for
  is weighed by the ones it has.
- *Euclidean distance and UMAP weights only*: the one combination every later
  method here reads.

**Cite.** McInnes, Healy & Melville (2018) for the graph’s weights, and Dong,
Charikar & Li (2011) for the search where it is not exact (more cells than
the exact search is run on); the full references are in the
{ref}`method reference <compute-reference-neighbors>`.

(compute-weighted-neighbors)=
## Weighted neighbors

**What it computes.** One neighbor graph of the cells from their RNA **and**
their surface proteins (CITE-seq): weighted nearest neighbors, WNN, as Seurat's
`FindMultiModalNeighbors`. Some cells are told apart by their proteins (CD4
and CD8 T cells, whose RNA is much alike), others by their RNA (a cell type no
antibody of the panel marks). So each cell weighs the two for itself, by how
well its neighbors in the one, and in the other, foretell what it is. Its
neighbors are then the cells nearest in both together.

The joined graph takes the mapped neighbor graph's place, so the **next UMAP
and the next clusters** are of RNA and proteins together. Nothing else
changes: the two latent spaces stay as they are, and clusters made before can
be computed again on the joined graph from the note the result shows.

**To join RNA and proteins:**

1. Open a dataset that holds both: a MuData, a Seurat object with an `ADT`
   assay, a 10x `.h5` with antibody capture, or an AnnData with the proteins in
   `obsm` ({doc}`../b_data_loading/19_multimodal_mudata`).
2. In **Compute › Neighbors and embeddings**, open **Weighted neighbors** and
   press **Run**. What is missing is computed first: a gene selection and PCA
   of the RNA, PCA of the proteins' CLR (without the isotype controls and hashtags).
3. Run **UMAP**, then **Leiden clusters**. Color by `RNA.weight` to see which
   cells lean on the RNA (near 1) and which on the proteins (near 0).

**Options that matter.**

- **RNA space** (`rna_rep`): the latent space of the genes. Left to Automatic
  it is the mapped one where that is of the genes, else the best by its name.
- **Protein space** (`protein_rep`): the latent space of the proteins, as
  `prot:X_pca`, the modality before the colon. A space already joined from both
  (`X_wnn.umap`, `X_totalVI`) is never taken for either. You can name any
  other latent space of the same cells here, such as the LSI of ATAC peaks; the
  results then still call it *protein*.
- **Neighbors** (`n_neighbors`, 20): the other cells each cell is joined to,
  Seurat's `k.nn`.
- Under More options: **Cells considered** (`n_multineighbors`, 200), the
  nearest cells of each space the neighbors are chosen among, Seurat's
  `knn.range`; **Columns used** of each space (`rna_pcs`, `protein_pcs`), all
  unless said (Seurat's guide takes 30 of the RNA and 18 of the proteins); and
  the **Seed**.

**Reading its numbers.** *RNA leads in* and *protein leads in* count the cells
whose weight is over one half for each. *RNA weight, mean* near 1 or near 0
says that one of the two says almost everything: look whether the other was
measured well. *Recall* is the search's in each space, as for
{ref}`Neighbors <compute-neighbors>`. *Cells left out* counts the cells one
of the two did not measure: they have no neighbors and no weight.

**What it writes.** `obsp['wnn_distances']` and `obsp['wnn_connectivities']`,
`uns['wnn']` (how the graph was made, in the form of scanpy's neighbors record;
`use_rep` and `n_pcs` name the RNA space, `protein_rep` and `protein_pcs` the
other) and `obs['RNA.weight']`, each cell's weight of the RNA; the proteins' is
one less it. With a name `K` they are `K_distances`, `K_connectivities`,
`uns['K']` and `obs['K_RNA.weight']`. In scanpy, name the graph:
`sc.tl.umap(adata, neighbors_key='wnn')`.

**Refusals, and what to do.** *Weighted neighbors reads genes and surface
proteins, and this dataset holds no surface proteins*: open a dataset that
holds both, or name another latent space of the same cells under Protein
space. *The RNA space and the protein space are both `X_pca`*: choose the
other modality's in one of them.

**How it differs from Seurat, and why.** Given Seurat's own nearest cells in
each space, every weight and every neighbor is Seurat's.

- *Its own search.* Seurat's (annoy) is approximate and misses 2 to 3% of the
  nearest cells; Cellucid's is exact under 5,600 cells and measured over them.
  On 5,247 PBMC, 95.6% of the joined neighbors are the same, and a cell's
  weight differs by 0.009 at the median.
- *One kind of graph.* The joined neighbors are weighed as every neighbor graph
  here (UMAP's weights), which UMAP and clustering both read. Seurat draws UMAP
  on its `wknn` graph and clusters on `wsnn`, a graph of shared neighbors, so
  its clusters are cut a little otherwise.
- *A cell without a value in one space is left out*, where Seurat stops.
- *Two modalities*, where Seurat takes any number.

From Python or R, `viewer.compute_weighted_neighbors()` and
`cellucid_compute_weighted_neighbors()` run the same.

**Cite.** Hao et al. (2021), and McInnes, Healy & Melville (2018) for the
graph's weights; Dong, Charikar & Li (2011) for the search where it is not
exact. The full references are in the
{ref}`method reference <compute-reference-weighted-neighbors>`.

(compute-umap)=
## UMAP

**What it computes.** A layout of the cells in two or three dimensions in
which cells joined in the neighbor graph lie near each other. Read which
cells are together; distances between far groups, and the sizes of groups,
mean little.

**Options that matter.**

- **Dimensions** (`n_components`, 2 or 3). Each is a result of its own:
  `X_umap` and `X_umap_3d`. A view shows either.
- **Minimum distance** (`min_dist`, 0.5): how tightly neighbors are packed.
  Smaller values draw dense, separate clumps; larger values keep the broad
  shape. At most 1.8 times the **Spread**.
- Under More options: the **Neighbor graph** it is computed from, **Spread**,
  **Epochs** (`maxiter`, 300), **Learning rate** (`alpha`, 1),
  **Repulsion** (`gamma`), **Negative samples**, the **Start** (below) and the
  **Seed**.

**Where it starts** (**Start**, `init_pos`, under More options):

- **PCA** (the default): the principal components of the latent space the
  graph was made from, one a dimension. A layout of more dimensions than that
  latent has columns (3D from a graph made from 2 columns) is refused before
  anything runs, as umap-learn and scanpy refuse it: start from Spectral or
  PAGA, or make the graph from more columns. So is one of more dimensions than
  the cells spread along in that latent (spatial coordinates stored as x, y
  and 0 spread along 2 of their 3 columns), once the run has read it, since the
  layout would stay flat; the refusal says how many directions there are. The latent space a graph was made
  from is the one its neighbors computation read: of a graph computed here,
  its recipe's; of a graph the file stores, the one its neighbors record names
  (`uns['neighbors']['params']`: `use_rep` and `n_pcs`; `X_pca` where it names
  none, as scanpy writes it). A graph stored with no record is taken as made
  from the latent space the data mapping names, else the best one by its name,
  of the graph's own modality.
- **Spectral**: the graph's own leading eigenvectors, as umap-learn's spectral
  layout and scanpy's default. Each connected part of the graph is laid out
  on its own and placed where its cells' principal components put it, at
  their size; a part too small for a spectral layout, and a cell with no
  edge, keep their principal components. A layout of more dimensions than the
  latent has columns, or than its cells spread along, takes the graph's
  eigenvectors along every axis: along an axis the latent has none for, each
  part lies about the latent's centre, as deep as it is wide along its widest
  axis. On the largest sample dataset (Suo,
  561,947 cells) it added about 5 s to a UMAP of about 28 s, and its layout
  kept each cell's neighbors as well, but the cell types ended up arranged
  less faithfully to the latent space. That is why PCA stays the default.
- **PAGA**: each cell near its group's place in a PAGA result (**PAGA**,
  `init_paga`, shown with this choice; Automatic: the newest PAGA computed,
  else the one the file stores). The groups keep the arrangement PAGA gives
  them, which helps a trajectory read as one. A PAGA is never computed for
  it: compute PAGA by the groups you mean first ({ref}`compute-paga`). A UMAP
  started from a computed PAGA is made again from its recipe even after that
  PAGA was replaced; it is refused, with why, only when the groups the PAGA
  was computed by were replaced too. A PAGA
  that was never laid out (scanpy's `tl.paga` alone writes no places), and
  any PAGA start in 3 dimensions, has its groups laid out first, by the same
  layout PAGA uses for its own places.

The same three starts are ForceAtlas2's ({ref}`compute-draw-graph`).

The result's numbers say how the start went: for Spectral, the parts laid
out spectrally, the cells left at their principal components and the
largest residual of its eigenvectors; for PAGA, the groups, the cells of no
group (which start at the middle of the groups) and whether the groups were
laid out by the start.

**What it writes.** `obsm['X_umap']` (or `obsm['X_umap_3d']`) and
`uns['umap']` with the curve parameters scanpy records. The embedding is
enabled in the data mapping at once, so every view can show it; *Show when
done* shows it in the view in focus. A dataset that had no embedding to show
shows this one ({ref}`compute-no-embedding`).

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a spectral layout, unless asked.* The
  default start is the principal components of the latent space the graph
  was made from. A spectral start needs an eigendecomposition of the whole
  graph, which is the slowest part of a UMAP at millions of cells and differs
  between libraries; the principal components are read once and give the
  same start everywhere. On Suo the spectral start arranged the cell types
  less faithfully than the PCA start (the measurements are in the developer
  docs’ Compute decision record), so it is an option.
- *A spectral start places each connected part of the graph where its
  principal components put it.* umap-learn places the parts by a spectral
  layout of their centres. Its eigenvectors come from Cellucid's own block
  solver with a fixed amount of work, not from ARPACK, and no noise is added
  to them; they span umap-learn's to within 10⁻³ on the reference datasets.
- *A PAGA start in 3 dimensions lays the groups out in 3 dimensions.*
  scanpy's PAGA start is 2-dimensional and needs `sc.pl.paga` to have laid
  the groups out; here a PAGA never laid out is laid out first. The draws
  that spread a group's cells are Cellucid's, and a cell in no group starts
  at the middle of the groups.
- *Every epoch moves all cells from the positions the epoch before left.*
  umap-learn moves cells in place in whatever order its threads reach them,
  so its result changes with the thread count. Here an epoch is a function of
  the epoch before, on any number of cores.
- *300 epochs at every size.* umap-learn runs 500 for small datasets and 200
  for large ones. On the reference datasets the layout keeps each cell's
  neighbors as well as umap-learn’s does, within 0.005 of its
  trustworthiness (the measurements are in the developer docs’ Compute
  decision record).
- *Three dimensions are `X_umap_3d`.* scanpy writes any UMAP as `X_umap`, so
  a 3D run replaces the 2D one. Here both stand side by side, under the names
  the data mapping already reads.
- A cell whose latent row holds a value that is not a number gets no
  position.

**Cite.** McInnes, Healy & Melville (2018); with a spectral start Belkin &
Niyogi (2003), with a PAGA start Wolf et al. (2019); the full references are
in the {ref}`method reference <compute-reference-umap>`.

(compute-tsne)=
## t-SNE

**What it computes.** A layout of the cells in two dimensions in which each
cell's nearest cells in the latent space stay near it: local groups come out
sharp and apart. Read which cells are together; the sizes of groups and the
distances between them mean little.

**Options that matter.**

- **Perplexity** (`perplexity`, 30): about how many neighbors each cell is
  held near. Larger values keep more of the broad structure and draw groups
  less apart. t-SNE reads neighbors of its own, `⌊3 × perplexity⌋ + 1` of them
  (91 at 30), computed first as a neighbors step named `tsne_neighbors` and
  kept: run it again with other layout options and they are read again;
  change the perplexity, the latent space or the seed and they are made again
  in their place; on other cells they are made beside
  them ({ref}`compute-reads-of-other-cells`). They are never the dataset's neighbor graph:
  other methods go on reading the mapped one, or compute neighbors at their
  defaults where none is mapped (the neighbors' row in the Computed list
  offers **Use as graph**). A file saved with them (`tsne_neighbors` and its
  record) has them read again where the record says they were made as asked
  (the neighbors, the latent space and its columns, the seed), on every cell of
  the file, and others made beside them on a part of it;
  otherwise the run is refused, since a name the file holds is never
  replaced: name them under **Neighbors** to read them as they are, or
  compute neighbors under a name of your own and name those. Where the
  perplexity is more than the other cells, it is lowered to a third of them
  (as openTSNE lowers it: 25 cells take 8, 40 cells keep 30), and the result
  says so and the value used. Cells whose perplexity is out of reach are
  counted and noted by why: fewer neighbors than it asks, or more neighbors
  tied at their nearest distance than it (copies of one cell, or a perplexity
  under 1).
- Under More options: **Early exaggeration** (12) and **Early iterations**
  (250), **Iterations** after them (500), **Exaggeration** after them (1;
  values over 1 draw broader structure, nearer a UMAP), **Learning rate**
  (Automatic: the cells over the exaggeration in force, openTSNE's `auto`),
  **Neighbors** (Automatic: its own; a graph named is read as it is and must
  have distances beside it), the **Latent space** and **Columns used** of the
  neighbors computed first, and the **Seed** of the neighbor searches (the
  layout itself draws nothing).

**Where it starts.** From the latent's first two principal components,
scaled to a spread of 0.0001 (openTSNE's start, and Kobak and Berens'). A
latent space of one column has no two principal components and is refused, as
openTSNE and scanpy refuse it; so is one whose cells spread along a single
direction, whatever its columns.

**Its numbers and details.** The result says the cells placed, the
iterations, the perplexity used, the final KL divergence (estimated as
openTSNE estimates it), and the share of each cell's 15 nearest cells in the
latent space that stay among its 15 nearest in the layout. Its details plot
the **KL divergence by iteration**: whether the last iterations still moved
it. On Pancreas (3,696 cells) the exact KL divergence is 1.332 and the layout
keeps 42.1% of the 15 nearest; openTSNE at the same settings over five seeds:
1.335 ± 0.008 and 42.1% ± 0.1%. On the largest sample dataset (Suo, 561,947
cells) a t-SNE took about 69 s with its neighbors computed first and about
56 s reading them again, on the reference machine (8 workers), the page
responsive throughout.

**What it writes.** `obsm['X_tsne']` and scanpy's record `uns['tsne']`
(`params`); with a name, both under it. Its neighbors are
`obsp['tsne_neighbors_distances']`, `obsp['tsne_neighbors_connectivities']` and
`uns['tsne_neighbors']`. The embedding is enabled in the data mapping at once,
so every view can show it.

**How it differs from scanpy, and why.**

- *FIt-SNE with openTSNE's optimiser*, not scikit-learn's Barnes-Hut t-SNE: the
  repulsion is interpolated on a grid and convolved by FFT, so a large dataset
  costs about what its layout's span asks, not the square of its cells.
- *openTSNE's and Kobak and Berens' defaults*: a start from the principal
  components, 250 iterations exaggerated by 12 then 500, momentum 0.8, a
  learning rate of the cells over the exaggeration in each phase. scanpy runs
  1,000 iterations at a learning rate of 1,000, which leaves a large dataset
  unconverged.
- *Its neighbors are a step of their own, kept.* scanpy's t-SNE searches its
  neighbors inside the call and keeps none.
- *Two dimensions only.*
- *The same result in every browser and on any number of cores.*
- A cell whose latent row holds a value that is not finite gets no position.

**Cite.** Linderman et al. (2019), Kobak & Berens (2019), Poličar et al.
(2024); with the learning rate left to Automatic, Belkina et al. (2019). The
full references are in the {ref}`method reference <compute-reference-tsne>`.

(compute-draw-graph)=
## ForceAtlas2

**What it computes.** A force-directed drawing of the neighbor graph in two
or three dimensions: cells joined in the graph pull together and every cell
pushes the others away (ForceAtlas2, Jacomy et al. 2014). It keeps continuous
paths between groups readable, which is why trajectories are often drawn with
it; started from PAGA, the groups keep the arrangement PAGA gives them. As
with UMAP, read which cells are together, not how far apart groups are.

**Options that matter.**

- **Dimensions** (`n_components`, 2 or 3). Each is a result of its own:
  `X_draw_graph_fa` and `X_draw_graph_fa_3d`.
- **Start** (`init_pos`): **PCA** (the default: the principal components of
  the latent space the graph was made from), **Spectral** (the graph's own
  leading eigenvectors, each connected part at its principal components' place
  and size) or **PAGA** (each cell near its group's place in a PAGA result;
  **PAGA**, `init_paga`, shown with this choice). They are UMAP's starts
  ({ref}`compute-umap`); a PAGA is never computed for it.
- Under More options: the **Neighbor graph**, **Iterations** (`maxiter`, 500),
  **Scaling** (2: how strongly cells push apart against the graph's pull),
  **Gravity** (1: the pull towards the centre that keeps parts of the graph
  near each other), **Barnes-Hut θ** (0.7) and the **Seed** (for the spectral
  and PAGA starts).

**Its numbers and details.** The result says the cells placed, the
iterations, the dimensions and the movement of the last iteration, with the
start's numbers (as UMAP's). Its details plot the **movement by iteration**:
the mean step of every tenth iteration and the last, relative to the layout's size, on a log scale
where the values span more than two powers of ten, as a layout's movement does. A
layout that still moves in its last iterations takes more; a note says so
when the last moved more than 1% of the layout's size. Settled layouts of
Pancreas end near 0.001.

**What it writes.** `obsm['X_draw_graph_fa']` (or
`obsm['X_draw_graph_fa_3d']`) and scanpy's record `uns['draw_graph']`
(`uns['draw_graph_3d']` in 3D), which `sc.pl.draw_graph` reads; with a name,
both under it. The embedding is enabled in the data mapping at once, so every
view can show it.

**How it differs from scanpy, and why.**

- *It starts from PCA, not from a random start.* A random start gives another
  picture for every seed and settles slowest; the principal components give
  the same start everywhere. Spectral, which scanpy does not offer, and PAGA,
  which it does, are options.
- *Barnes-Hut θ is 0.7, not 1.2.* The repulsion between far cells is summed
  region by region. The bar is fa2-modified with the exact repulsion: over five
  starts it keeps 0.2595 of each cell's 15 nearest latent neighbours on
  Pancreas, and the bar is that less two standard deviations, 0.2590.
  fa2-modified's own θ of 1.2 keeps 0.2612, more than its exact sum, by its own
  approximation. 0.7 is the largest θ that meets the bar (0.2593); 1.2 is one
  option away and faster (at Suo about 37 s against 60 s in 2D). The scaling
  and the gravity, which scanpy fixes, are options.
- *Three dimensions are offered.* scanpy lays ForceAtlas2 out in two only;
  `X_draw_graph_fa_3d` and its record `draw_graph_3d` stand beside the 2D
  layout.
- *A PAGA start in 3 dimensions lays the groups out in 3 dimensions*, and one
  from a PAGA never laid out lays its groups out first, as UMAP's does.
- *Every iteration moves all cells from the positions the iteration before
  left*, its sums in one order: the result is the same in every browser and on
  any number of cores. The speed rule is the paper's; the constants the paper
  leaves open are chosen so the first steps match fa2-modified's.
- A few cells the graph barely joins can end far out (on Pancreas, two about
  five times the layout's usual radius from its centre), so a view that fits
  every cell shows the layout small. fa2-modified places them as far, and
  scanpy's `sc.pl.draw_graph` shows the same: it is ForceAtlas2's balance for
  such cells. Zoom in on the layout, or hide those cells.
- About one start in ten of Pancreas ends in another arrangement of the
  endocrine tips (alpha and beta swapped); fa2-modified's exact sum reaches it
  from the same starts. It is a second layout of the method, not an error.
- A cell whose start holds a value that is not a number gets no position, and
  pushes and pulls no other.

On the largest sample dataset (Suo, 561,947 cells) a layout takes about 68 s
in 2D and 142 s in 3D on the reference machine (8 workers), the page responsive
throughout.

**Cite.** Jacomy et al. (2014), Barnes & Hut (1986); with a spectral start Belkin & Niyogi (2003),
with a PAGA start Wolf et al. (2019). The full references are in the
{ref}`method reference <compute-reference-draw-graph>`.

(compute-value-axes)=
## Two values as axes

**What it computes.** A map of the cells by two of their values, one on each
axis: two surface proteins (CD4 against CD8a), a protein against its own gene,
a gene against a number of the cells. This is the plot cells are *gated* on in
flow cytometry. Nothing is modelled: each cell stands at its two values.

It is a map like any other. A view shows it, the lasso on it selects cells,
and what you select is lit on every other view: draw a gate around the CD4
T cells on their proteins, and see them on the UMAP beside it. A selection made
on such a map keeps its **cells**, not the line drawn, and the history says
which map it was drawn on.

**To gate on two proteins:**

1. In **Data mapping › Expression values** ({doc}`../b_data_loading/13_data_mapping`),
   choose **CLR** for proteins (raw counts crowd most cells into one corner).
2. In **Compute › Neighbors and embeddings**, open **Two values as axes**,
   choose **Gene or protein** and `CD4` on X, then `CD8a` on Y, and press
   **Run**. The view shows the map.
3. Select a population with the lasso ({doc}`../f_highlighting_selection/index`).

**Options that matter.**

- **X axis** and **Y axis** (`x`, `y`): a gene or a protein, or any numeric
  field of the cells. A dataset of several modalities lists the genes and the
  proteins together, each with its modality beside it. A gene or a protein is
  read **as it is shown when you press Run** (raw, normalized, CLR or DSB), and the
  result keeps saying which: changing the expression values later changes no
  map already made. Run it again for a map of the other values.
- Under More options, **Scale** (`scale`): a view draws both axes at one scale.
  Two proteins range alike, so **As the values are** keeps their own numbers.
  Where one value ranges far further than the other (a gene against the total
  counts), the cells would lie on a line, which a note then says: **Each axis
  0 to 1** takes each axis from its smallest to its largest value.

**Its numbers and details.** The result says how many cells were placed, how
many have no place, and the range of each axis. A cell with no value on one of
the axes, such as a cell the protein panel did not measure, has no place on the
map (both its coordinates are NaN), and is counted. In a large dataset whose
genes are read for a sample of the cells ({doc}`../b_data_loading/21_subsampled_loading`),
the other cells have no place either, which the result says: read genes for
more cells (**Genes read for**), then run it again.

**What it writes.** `obsm['X_CD4_CD8a']`, named by its two values, a row
`(x, y)` a cell, and `uns['CD4_CD8a']`, which says what the columns are, the
scale, and what the values of a gene or protein were in. A figure of the map
titles its axes by the two values.

**How it differs from its reference.** The coordinates are the values
themselves as 32-bit numbers. There are no biaxial or arcsinh axes: CLR and
DSB do what they are for.

From Python or R, `viewer.compute_value_axes(x={"type": "gene_expression",
"key": "prot:CD4"}, y={"type": "gene_expression", "key": "prot:CD8a"})` and
`cellucid_compute_value_axes()` make the same map.

(compute-embedding-density)=
## Density

**What it computes.** How crowded each cell's neighbourhood is in an
embedding: a Gaussian kernel density over the cells' positions, scaled to 0
(the sparsest cell) to 1 (the densest). With **Groups**, each category gets a
density of its own, scaled within it, so two conditions are compared by where
their cells gather, not by how many there are. It is a numeric field to color
and filter by.

**Options that matter.**

- **Embedding** (`basis`): any obsm array of 2 or 3 columns, stored or
  computed (a UMAP, a t-SNE, a ForceAtlas2 layout, spatial coordinates).
  Automatic: the embedding the view in focus shows, else the first the data
  mapping enables. It is never computed first.
- **Groups** (`groupby`): a categorical field, the file's, a computed one or
  {ref}`your own <compute-own-fields>`; None (the default) takes every cell
  together.

**Its numbers and details.** The result says the cells with a density and without one,
the groups with a density, those too few or too flat for one, and the grid's
nodes. With **Groups**, its details plot **Density by group**: each group's
density, on its own 0-to-1 scale, as a box, the groups by their median, so
which groups gather tightly and which spread; its table gives each group's
cells, mean, median, quartiles and cells with no density. Over every cell it
has no plot: color by it.

**What it writes.** `obs['<basis>_density']` (or `…_<groups>`), the `X_`
prefix left off as scanpy does (`umap_density`, `umap_3d_density_clusters`),
and scanpy's record `uns['<name>_params'] = {covariate, components}`, which
`sc.pl.embedding_density` reads for a density of a 2D embedding (`covariate` is
`None` over every cell, as scanpy writes it). scanpy cannot draw a density of a
3D embedding (its density plot takes 2 components);
`sc.pl.embedding(adata, basis=..., projection='3d', color=...)` draws the
column.

**How it differs from scanpy and SciPy, and why.**

- *It is a binned kernel estimate*: the cells are spread onto a grid of 5
  points to a kernel width, the grid is convolved with the Gaussian out to 4
  widths, and each cell reads its density back. On the [0, 1] scale it is
  within 0.01 of scipy's exact `gaussian_kde` over every cell and within 0.015
  within a group, its cells in the same order within 0.9995 of rank
  correlation, in a time that grows with the cells, where the exact sum grows
  with their square. On the largest sample dataset (Suo, 561,947 cells) it
  takes about half a second over every cell, and about 3.5 s by 69 cell types
  in 3D.
- *3D as well as 2D*: scanpy takes exactly 2 components.
- *Any obsm key*: scanpy reads `obsm['X_<basis>']` only.
- *A cell of no group has no density* (NaN), where scanpy gives it 0. A group
  of fewer cells than the dimensions plus one, or whose cells lie on a line or
  a plane, has none, where scanpy's `gaussian_kde` fails; a cell with a
  position that is not finite has none and is left out of its group's kernel,
  where scanpy's gives every cell NaN.
- *float32*, where scanpy writes float64.
- *The same result in every browser and on any number of cores.*

**Cite.** Scott (1992), Wand (1994). The full references are in the
{ref}`method reference <compute-reference-embedding-density>`.

(compute-diffmap)=
## Diffusion map

**What it computes.** The leading eigenvectors of the neighbor graph's
diffusion operator (scanpy's density-normalised transition matrix, made
symmetric): coordinates in which cells a few random steps apart along the
graph lie near each other. The first component of each connected part of the
graph is its stationary one; the next ones are the diffusion components, the
second varying most slowly along the graph. Diffusion pseudotime is computed
from them ({ref}`compute-dpt`).

**Options that matter.**

- **Components** (`n_comps`, 15, at least 3 as in scanpy): how many
  eigenvectors are computed.
- Under More options: the **Neighbor graph** it is computed from, and the
  **Seed** of the iteration's start.

**What it writes.** `obsm['X_diffmap']` (cells × components) and
`uns['diffmap_evals']` (the eigenvalues, falling), under scanpy's keys, so
`sc.tl.dpt` reads them as scanpy's own. Both are intermediates: kept while
something reads them, and made again from their recipe when needed. Each
component is a numeric field to color and filter by (`X_diffmap[1]`,
{ref}`obsm columns as fields <obsm-columns-as-fields>`). With **Show when
done** (or **Show** in the Computed list) the components from `X_diffmap[1]`
on are turned on as an embedding, two of them (three in a 3D view), and shown
in the view in focus; column 0, the stationary one, is left out as scanpy's
`basis='diffmap'` leaves it out. Without it no embedding picker fills with
diffusion maps.

**Reading its numbers.** *Cells* with coordinates, the *components* made and
those *the graph does not hold* (a graph too small for them), the *connected
parts* of the graph and the *cells with no edge*, the *first diffusion
eigenvalue* (the first below 1), the *components before the largest gap*
between eigenvalues (how many are worth keeping), and the *largest residual*
and the *products* of the iteration. Its plot, **Eigenvalues by component**,
marks the largest gap ({ref}`compute-diagnostics`).

**How it differs from scanpy, and why.**

- *Cellucid's own eigen solver, a fixed amount of work.* scanpy calls
  ARPACK, which iterates until a tolerance is met and runs on one core.
  Cellucid runs a Chebyshev-filtered subspace iteration with a fixed number
  of products (at most 161), on every core, and reports the largest residual
  of the pairs it answers. On the reference datasets every eigenvalue is
  within 10⁻⁶ of scanpy's and every leading subspace within 10⁻⁴ (the sine of
  the largest angle); the measurements are in the developer docs' Compute
  decision record. A residual above 10⁻⁴ is said in the result's notes.
- *The largest eigenvalues, not the largest in magnitude.* A graph that is
  nearly bipartite has eigenvalues near −1; scanpy's ARPACK can return those,
  which mean nothing as diffusion components.
- *Each connected part its own stationary component.* A graph of several
  parts has the eigenvalue 1 once a part. Here each such component is its
  part's vector, 0 off it, the largest part first; ARPACK returns some
  mixture of them. A note says when the parts outnumber half the components.
- *A cell with no edge has no coordinates* (a row of NaN), and the result
  counts it; scanpy divides by zero there.
- *More components than the graph holds* (a tiny graph) are NaN, with a
  note; scanpy asks for fewer.
- The eigenvalues are float64, where scanpy writes float32. The result is the
  same in every browser and on any number of cores.

**Cite.** Coifman & Lafon (2006); Haghverdi, Buettner & Theis (2015); the full
references are in the {ref}`method reference <compute-reference-diffmap>`.

(compute-palantir-diffmap)=
## Palantir map

**What it computes.** Palantir's diffusion maps of a latent space, as
Palantir's `utils.run_diffusion_maps` and `utils.determine_multiscale_space`:
each cell's nearest neighbors in the latent space, weighed by Palantir's
adaptive kernel (a cell's scale is its distance to its neighbor a third of the
way down its list, so dense and sparse regions are weighed alike; copies of a
cell, at distance 0, are no neighbors of each other, as in Palantir), and the
leading eigenvectors of the random walk on that kernel. From them, the
multiscale space: the diffusion components before the largest gap between
their eigenvalues, each weighed by how slowly it diffuses (`λ / (1 − λ)`), so
that a distance in it is the diffusion distance summed over every number of
steps. Palantir's pseudotime and fate probabilities are computed in this
space ({ref}`compute-palantir`), which computes these maps first when the
dataset has none.

**Options that matter.**

- **Latent space** (`pca_key`): the `obsm` array the neighbors are found in,
  every column of it. Left to Automatic, the mapped latent space, else the
  best by name (a batch-integrated latent before PCA); PCA is computed first
  when there is none.
- **Components** (`n_components`, 10): the eigenvectors computed, the
  stationary one included.
- **Neighbors** (`knn`, 30, the cell itself counted as Palantir and scanpy
  count it).
- Under More options: **Multiscale components** (`n_eigs`, left blank: by the
  largest eigengap, as Palantir takes it; Palantir's count, the stationary
  component included, so the space has one column fewer, of each connected
  part), and the **Seed**.

**What it writes.** `obsm['DM_EigenVectors']` (cells × components),
`obsm['DM_EigenVectors_multiscaled']` (cells × the multiscale components) and
`uns['DM_EigenValues']` (falling), under Palantir's keys, so
`palantir.core.run_palantir` reads them as Palantir's own. All three are
intermediates: kept while something reads them, and made again from their
recipe when needed. Each component is a numeric field to color and filter by
(`DM_EigenVectors[1]`).

**Reading its numbers.** *Cells* with coordinates, the *components* made, the
*multiscale components*, the *first diffusion eigenvalue*, the *connected
parts* of the kernel graph and the *cells with no edge*, the *largest
residual* and the *products* of the eigen iteration, the neighbor search's
*recall* (as {ref}`neighbors <compute-neighbors>` reports it), and the *cells
left out* for a latent value that is not finite.

**How it differs from Palantir, and why.**

- *Cellucid's own implementation.* Palantir is not run. The kernel, the
  normalisation of the eigenvectors and the eigengap rule follow Palantir
  1.4.6 (read as a reference, cited in the decision record). On Pancreas, the
  eigenvalues and the multiscale space are within Palantir's own spread over
  its seeds, with the same number of multiscale components.
- *Cellucid's own neighbor search and eigen solver.* The neighbors are found
  as {ref}`neighbors <compute-neighbors>` finds them (exact under 5,600
  cells, approximate from there, with its recall reported). The eigenvectors
  come from a Chebyshev-filtered subspace iteration with a fixed amount of
  work, not ARPACK: the largest eigenvalues, not the largest in magnitude,
  and each component's sign set by a rule.
- *A kernel graph of several connected parts.* Each part has its own
  stationary component (eigenvalue 1), which the multiscale space leaves out:
  its scale `λ / (1 − λ)` would be infinite. Palantir's ARPACK returns a
  mixture of them with eigenvalues next to 1 and scales them by numbers that
  are nearly infinite. Each part keeps the multiscale components its own
  eigenvalues choose by the eigengap, as Palantir would on that part alone;
  Palantir's rule runs over every part's eigenvalues at once and can keep only
  other parts' components. A note says when the graph falls apart; a
  pseudotime then reaches only the cells of its root's part.
- *A cell with a latent value that is not finite* has no neighbors and no
  coordinates (a row of NaN), and is counted.
- The result is the same in every browser and on any number of cores.

**Cite.** Setty et al. (2019); Coifman & Lafon (2006); the full references are
in the {ref}`method reference <compute-reference-palantir-diffmap>`.

(compute-tissue-neighbors)=
## Tissue neighbors

**What it computes.** Which cells lie beside which in a tissue: each cell is
joined to the cells near it in its own section, and never to a cell of another
section, wherever the coordinates put them. It is a graph of places. The
{ref}`neighbors <compute-neighbors>` UMAP and Leiden read are another one, of
which cells are alike in a latent space; neither stands in for the other.

**Options that matter.**

- **Section** (`section_key`): the categorical field that names each cell's
  section. Automatic: the field the newest result of this row was made in, else
  a field named like one (`section`, `slice`, `slide_id`, `puck`, `core`, …),
  else the samples, else one section. **One section** (`False`) says there is
  one. Look at it before you run: a file of several sections read as one joins
  cells that only lie on top of each other.
- **Neighbors are** (`rule`): *The nearest cells* gives every cell as many
  neighbors, however dense the tissue is there. *Within a distance* gives each
  as many as lie that near, so a sparse part has few and a cell alone has none.
  *Spots of a grid* is for spots in rows (Visium): the ring of spots around
  each. Automatic: the grid where the file says how wide a spot is, else the
  nearest cells.
- **How many** (`n_neighs`, 6): the nearest cells, the cell itself not counted.
  On a grid, how many spots stand around one: 6 where the rows are offset
  (Visium), 4 on a square grid.
- **Distance** (`radius`, 30): in micrometers where the tissue's scale is known,
  from the file or as typed in {doc}`Data mapping <../b_data_loading/13_data_mapping>`,
  else in the units of the coordinates.
- Under More options: **Counted within** (`within_key`), the field the names of
  the sections are counted within where they repeat (slice 1 of every donor;
  Automatic finds the donors when the sections are numbered); **Rings**
  (`n_rings`, 1) of a grid; and the **Coordinates** (`basis`).

**It needs a tissue.** An embedding is one by its name (`spatial`) or because
{doc}`you marked it so <../c_core_interactions/10_tissue_sections>`. A UMAP is
refused: a distance in it is no distance in a tissue.

**Its numbers and details.** The cells placed and those with no place, the
sections, the edges, the median cell's neighbors, the cells with none, and the
median distance to a neighbor, in micrometers where the scale is known:
for single cells expect 5 to 20 µm. A median of hundreds says that the unit is
not what it was taken for, or that these are spots and not cells.

**Spots.** A spot of Visium holds several cells. The graph then says which spots
lie together, not which cells, and so does all that is counted over it.

**What it writes.** squidpy's keys: `obsp['spatial_connectivities']` (1 for each
neighbor, a row a cell), `obsp['spatial_distances']` (the distances; on a grid
the steps, 1 for the first ring) and `uns['spatial_neighbors']`, their record.
squidpy's own statistics (`sq.gr.nhood_enrichment`, `sq.gr.co_occurrence`, …)
read them as they are. A cell's row lists its neighbors; that B is among the
nearest of A does not make A one of B's, so the graph is not symmetric, and
Data mapping does not take it as the neighbor graph.

**Where it differs from squidpy.** The same cells at the same distances
(float32), with these exceptions:

- *Two cells equally far*: the one earlier in the file is the neighbor, where
  squidpy's choice depends on its search.
- *A cell of no section, or with a coordinate that is not finite*, has no
  neighbors and is counted, where squidpy refuses the coordinates.
- *A section with fewer cells than asked for*: each is joined to all the others,
  where squidpy stops with an error.
- *Delaunay triangulation* is not offered.

**Cite.** Palla et al. (2022). The full reference is in the
{ref}`method reference <compute-reference-tissue-neighbors>`.

(compute-neighborhood-enrichment)=
## Neighborhood enrichment

**What it computes.** Who lives beside whom. Over the
{ref}`tissue neighbors <compute-tissue-neighbors>` it counts how many edges
run from the cells of one type to the cells of another, and compares the count
with chance: the same places with the same cells of each type, the types dealt
out at random within each section. Two types of a niche come out above chance,
two of different layers below it, a type that clusters above it with itself.

**Options that matter.**

- **Section** (`section_key`): as for tissue neighbors. The types are dealt out
  within each section, so a type that fills one section and is absent from
  another is not said to gather with itself for that.
- **Cell types** (`groupby`): the categorical field. Automatic: the field named
  as cell types are, else a clustering. A cell with no category is left out,
  with its edges.
- Under More options: **Tissue neighbors** (`graph`), which cells count as
  beside a cell. Automatic: the newest tissue neighbors of these cells and
  sections, else the graph squidpy left in the file; with neither, they are made
  first. For contact, a few nearest cells; for a wider neighborhood, make them
  within a distance (say 100 µm) and run this again.

**Reading it.** Open its details for the plot **Who lies beside whom**. Its color
is the log2 of the edges seen over those of chance: +1 is twice as many, −1 half.
Read that first. The z in the table (`zscore`) says how far the count lies from
chance in standard deviations; it grows with the number of cells, so with a large
section nearly every pair is far beyond 2 and says little by itself. And it
speaks of these cells: a thousand cells of one section are one piece of one
tissue, not a thousand replicates. A pair chance gives fewer than five edges
carries a dot, and its color says little.

**Does it hold in every section?** With more than one section, the pairs named
under the plot say it, `(in 28 of 31 sections)`: of the sections where chance
gives five edges or more, those where the strongest lie together more than chance,
or the least one less. The table has both numbers for every pair: `sections`, and
`sections_above`, where the two lie together more than chance. Whether two conditions
differ is another question: {ref}`neighborhood change <compute-neighborhood-change>`.
How far a pair reaches past the nearest cells is
{ref}`co-occurrence <compute-co-occurrence>`.

Two things besides biology raise a pair: a cell whose transcripts spill into the
cell beside it is typed like it, and a field made from the places themselves (a
region, a niche) is enriched with itself by construction.

**The two directions.** A row is a type and a column the type of its neighbors.
With the nearest cells the two directions differ a little: a cell alone at the
rim has neighbors in the crowd, and is a neighbor of none of them. With a
distance they are equal.

**What it writes.** squidpy's record, `uns['<cell types>_nhood_enrichment']`,
types by types in the order of the field's categories: `zscore` and `count`,
which `sq.pl.nhood_enrichment` draws, and besides them `mean` and `sd` (chance's
count and its spread), `log2`, `sections` and `sections_above`, and `cells` (of
each type). Rename the field and the record follows it.

**Where it differs from squidpy.**

- *Chance is computed, not drawn.* squidpy shuffles the types (`n_perms`, 1,000)
  and takes the mean and the spread of the counts it finds; both have a formula
  (Moran 1948; for types, Dixon 1994), which this uses. It has no seed, the same
  answer every time, and is the number squidpy's nears as `n_perms` grows. The
  counts are equal to squidpy's to the edge.
- *A cell with no type or no section* is left out with its edges, where squidpy
  refuses the first. *An edge between two sections* (a graph made without the
  section field) is not counted, and the run says how many there were.

**It is refused** where the cells here are of one type (there is no other to lie
beside), and where no two cells with a type are neighbors.

**Cite.** Palla et al. (2022), Moran (1948). The full references are in the
{ref}`method reference <compute-reference-neighborhood-enrichment>`.

(compute-co-occurrence)=
## Co-occurrence

**What it computes.** How far who-lives-beside-whom reaches. It counts the pairs
of cells of two types that lie within a distance of each other, in the same
section, and compares them with chance, at 20 distances up to the greatest. The
value at 50 µm for T cells near B cells: of the cells within 50 µm of a B cell, the
share that are T cells, over the same share around any cell. It needs no neighbors
and makes none.

So each type draws a curve. One that starts high and falls to 1 within a few cells
is a contact, or a small cluster. One that stays high for hundreds of micrometers
is a layer or a region both are in. One under 1 keeps away.

**Options that matter.**

- **Section** (`section_key`): as for tissue neighbors. Pairs are counted within
  each section, and so is chance.
- **Cell types** (`groupby`): the categorical field, as for neighborhood
  enrichment.
- **Up to** (`radius`): the greatest distance, in micrometers where the scale of
  the tissue is known, else in the units of the coordinates. Left empty, 20 times
  the distance from a cell to its nearest (the median cell’s), about 200 µm where
  cells lie side by side; the details say which it took. The time grows with its
  square: four times as many pairs at twice the distance.
- Under More options: **Steps** (`n_steps`, 20), how many distances up to there.

**Reading it.** Open its details for the plot **How near each other**. It opens with
each type against itself, which says how large the groups of each are. Then choose
the **Cell type** you ask about, and every type draws its curve around it. Expand it
to have all of them named.

- *Every curve ends near 1* when the distance holds much of a section: then all
  cells are near all others. Where half of all pairs lie within it, a line says so.
- *A distance holds all the nearer ones.* The value at 100 µm counts the cells at 10 µm
  too, so a curve falls more slowly than what causes it.
- *No curve* stands where chance gives fewer than five pairs: its ratio would be
  the noise of a few cells.
- It has no p-value, as squidpy’s has none. The cells of one section are not
  replicates of each other; to compare conditions, use
  {ref}`neighborhood change <compute-neighborhood-change>`.

**What it writes.** squidpy’s record, `uns['<cell types>_co_occurrence']`: `occ`,
types by types by distances, in the order of the field’s categories, and
`interval`, the distances with the 0 they start at, in the units of the
coordinates, which `sq.pl.co_occurrence` draws. Besides them `count` and `mean`,
the pairs seen and those of chance (a pair counts from both of its cells), and
`cells` (of each type).

**Where it differs from squidpy.**

- *Sections.* squidpy has no field for them: of a file of several slides it takes
  the cells of two slides at the same place as near. Here pairs are counted in each
  section and the ratio is of their sums. With one section it is squidpy’s
  number.
- *Where chance gives no pair*, there is no value; squidpy writes 0.
- *A cell with no type, no section or no place* is left out, and counted in the
  details.

**It is refused** where the cells here are of one type, where every cell is alone
in its section, and where no two cells lie within the distance asked.

**Cite.** Palla et al. (2022). The full reference is in the
{ref}`method reference <compute-reference-co-occurrence>`.

(compute-neighborhood-change)=
## Neighborhood change

**What it computes.** Whether two cell types lie side by side more in one
condition than in another: a tumor against healthy tissue, old against young.
Over the {ref}`tissue neighbors <compute-tissue-neighbors>`, every sample gives
one value for every two types, the log2 of the edges seen between them over those
chance gives in its sections. limma's moderated t-test then compares the samples
of the two conditions, the test {doc}`Composition <12_analysis_mode_composition>`
makes of the shares of cell types: with few samples, how much a pair varies between
them is a poor guess from its own numbers, so each pair is judged with what the
others say of it. The p-values are adjusted over the pairs (Benjamini and Hochberg).

So a sample is one value, however many cells or sections it has; and chance is
that of its own cells, so a type that only grows more common changes no pair.

**Options that matter.**

- **Section** (`section_key`) and **Cell types** (`groupby`): as for neighborhood
  enrichment.
- **Condition** (`condition`): the field of the conditions, and the two compared as
  **Reference** and **Test**: above 0 is more in the test. The cells of every other
  category are left out.
- **Sample field** (`sample_key`): the donors or samples, the replicates of the
  test. Several sections of one donor are one sample, so choose the donors where a
  donor gave more than one: with the sections as samples the test would count one
  donor several times. It is never guessed. Where another field says that several of
  the samples are of one donor, the line above Run says `Samples of one donor`, its
  **(i)** names them and the field to use, and the result's notes repeat it.
- **Pair samples** (`paired`): compare the conditions within each sample that has
  cells of both, such as the tumor and the healthy tissue of one donor. At least 3
  are needed, and samples of one condition only are left out. The sample is then a
  term of the model (`~ sample + condition`).
- Under More options: **Tissue neighbors** (`graph`), as for neighborhood
  enrichment.

**Reading it.** Open its details for the plot **Who lies together more, or less**.
Its color is the change of the log2 ratio from the reference to the test: +1 where
the two lie together twice as often, measured against chance, as in the reference.
A dot marks a significant change (adjusted p under 0.05). Then choose the
**Cell type** you ask about: each type of its neighbors has a box a condition (the
line under the plot says which is which), and each point is a sample, so a change
that rests on one donor shows.

- *Blank squares were not tested.* A sample is asked about a pair where chance
  gives it five edges or more. A pair is tested where at least 2 samples of each
  condition are (3 of both, paired).
- *Each pair is asked once.* The square of A beside B and that of B beside A are one
  pair, one test and one of the pairs counted.
- *Few samples see large changes only.* With two or three samples a condition, no
  significant pair does not mean that nothing changed; read the colors as a list
  of what to look at.
- *The types are a result too.* Cell types named by a vote in computed clusters
  move a little with the clustering. Before relying on a small difference, cluster with
  another seed or resolution, vote again and run this again.
- *Compare the same region.* A section cut elsewhere holds other layers, and its
  pairs change for that. A cell whose transcripts spill into the cell beside it is
  typed like it in every condition, more so where cells are dense.

**What it writes.** `uns['<cell types>_nhood_change']`: the `samples` with the
`sample_condition` of each; samples by types by types, `log2`, `count` and `mean`
(the edges seen, and those of chance); types by types, the mean log2 of each
condition (`reference`, `test`), their `difference`, the `statistic`, `pvalue` and
`pvalue_adj`, and the samples each test had (`reference_samples`,
`test_samples`); and the `cells` of each type in each sample.

**What it stands for.** squidpy has no such test. The method’s lines, in R, compute
each sample’s ratios and test them with limma’s `lmFit` and
`eBayes(robust = TRUE)`; the numbers here are equal to theirs. Half an edge is added
to both counts, so a pair never seen has a ratio.

**It is refused** where a condition has fewer than 2 samples with cells in a
section (paired: fewer than 3 samples have cells of both), and where chance gives
no pair of types enough edges.

**Cite.** Palla et al. (2022), and for the test Ritchie et al. (2015) and Phipson et
al. (2016). The full references are in the
{ref}`method reference <compute-reference-neighborhood-change>`.

(compute-spatial-genes)=
## Spatially variable genes

**What it computes.** Which genes follow the tissue. For every gene it asks how
alike neighboring cells are in it, over the
{ref}`tissue neighbors <compute-tissue-neighbors>`: Moran’s I. Near 1, cells
beside each other hold the same amount of the gene and it lies in layers, patches
or a gradient; near 0 it is scattered; below 0 neighbors differ, as on a
checkerboard. Asked to show its result, it colors the view by the first gene.

**Options that matter.**

- **Section** (`section_key`): as for tissue neighbors. Each section is compared
  with its own mean. A gene that is high in one section and low in another, and
  even within both, would otherwise come out near the top: it says how the
  sections differ, not where the gene lies.
- **Only the selected genes** (`use_mask`): off, every gene of the matrix is
  scored. A gene of few cells that lie together is often not among the highly
  variable ones, and scoring them all takes seconds.
- **Values** (`values`) and **Expression** (`matrix`): log-normalized counts, as
  for the scores of genes.
- Under More options: **Least cells of a gene** (`min_cells`, 10), under which a
  gene has no score, since two cells that happen to be neighbors would put it
  first; and **Tissue neighbors** (`graph`), as for neighborhood enrichment.

**Reading it.** Open its details for the plot **Genes that follow the tissue**;
expand it for the table of every gene, and click a gene there to color the view
by it. Read the order and look at the genes on the tissue: with
thousands of cells nearly every gene differs from chance, so its p is close to 0
and says little by itself.

A high score says where a gene is, not why. A cell type that lies together puts
its markers at the top; to ask what a place does to the cells of one type,
choose that type in **Cells** and run it on them alone. Transcripts that spill
from a cell into its neighbors raise every score a little.

**What it writes.** Three columns of the genes: `var['moranI']`, the score;
`var['moranI_pval_norm']`, the p-value of a score as far from chance on its side;
and `var['moranI_pval_norm_fdr_bh']`, that p adjusted over the genes scored
(Benjamini and Hochberg). A gene with no score holds NaN in all three.

**Where it differs from squidpy.**

- *Each section is compared with its own mean*, and chance is of values drawn
  about each section’s own mean. squidpy takes one mean over all of them. With one
  section the numbers are the same, to the sixth decimal.
- *Every gene is scored* unless a selection is asked for; squidpy scores the
  highly variable genes where the file has them.
- *Columns of `var`, not a table in `uns`*, so that a gene’s score is beside its
  other numbers. The table squidpy writes holds the same columns.
- *A gene in too few cells*, or with a value that is not finite, has no score.

**It is refused** where no two cells of a section are neighbors, and where no gene
is left to score.

**Cite.** Palla et al. (2022), Moran (1950). The full references are in the
{ref}`method reference <compute-reference-spatial-genes>`.

(compute-niches)=
## Niches

**What it computes.** The parts of a tissue with one mixture of cell types: a
layer, a follicle, the rim of a tumor. It takes the nearest cells of each cell in
its own section, notes which share of them each cell type is, and groups the cells
whose surroundings are alike (Schürch et al. 2020, who call them cellular
neighborhoods). A cell’s niche says where it is, not what it is: a T cell and a
fibroblast side by side are in the same one.

**Options that matter.**

- **Section** (`section_key`): as for tissue neighbors. No cell counts a cell of
  another section, and the niches are the same ones in every section, so they can
  be compared between samples.
- **Cell types** (`groupby`): finer types find finer niches. The types of a
  whole atlas, such as *neuron*, tell few places apart; try the finest labels you
  trust.
- **Nearest cells** (`n_neighs`, 30, the cell itself counted): how far around a
  cell is looked. The result says how far the last of them lies in the median cell.
  Near the edge of the tissue, and where cells are sparse, 30 cells reach further.
- **Niches** (`n_niches`, 10): no rule finds the right number. Start with 10, look
  at what each is made of, and ask for more where one holds two things, for fewer
  where two say the same.
- Under More options: **Starts** (`n_init`, 10) and **Seed**. The grouping starts
  from drawn cells and the best of the starts is kept. With a single start another
  seed can draw quite other niches; of ten, most seeds end at the same ones.

**Reading it.** The view is colored by the niches, the largest 0. Look at them on
the tissue: a niche that lies in one place, and again at the same place of other
sections, is a part of the tissue. Then open its details for **What each niche is
made of** and give each a name in the legend; the plot follows the names. From
there a niche is a field like any other:

- **Composition** with the niches as its cell types says how much of each sample a
  niche takes, and tests that between conditions with donors as replicates.
- **Differential expression** of one cell type between two niches, with donors as
  replicates, asks what a place does to the cells. Its first genes are often those
  of the neighbors: transcripts spill from a cell into the ones beside it (Mitchel
  et al. 2026), so look for each gene in the types around before believing it.
- To group the surroundings another way, compute neighbors of `X_niche_shares` and
  Leiden clusters of those.

**What it writes.** `obs['niche']`, each cell’s niche; `obsm['X_niche_shares']`,
the shares of the types around each cell, a column a type in the order of the
field’s categories; and `uns['niche']`, the types by name, the mean shares of each niche
(`composition`, niches by types) with its cells, and the options.

**Where it differs from scikit-learn and squidpy.**

- *The draws are Cellucid’s own*, so one start ends elsewhere than one of
  scikit-learn’s; the best of ten reaches the same sum of squared distances. The
  niches are numbered by their size, where scikit-learn’s numbers follow its draws.
- *Of two cells equally far*, the one earlier in the file is the neighbor.
- *A cell with no type, no section or no place* is in no niche and is not counted
  around others; squidpy’s graph has no types to leave it out by.
- *Fewer different surroundings than niches asked for* make as many niches as
  there are surroundings, and the result says so.

**It is refused** where no cell has both a type and a place, and where all of them
are of one type.

**Cite.** Schürch et al. (2020). The full reference is in the
{ref}`method reference <compute-reference-niches>`.

(compute-arrange-sections)=
## Sections in a grid

**What it computes.** A file of several tissue sections often gives each its
own origin, so they lie on top of each other. This moves each section as a
whole into a grid, on one scale: distances within a section, its size against
the others and the way up stay as they are. The result is an embedding like
any other, shown as the {doc}`tissue <../c_core_interactions/10_tissue_sections>`
its coordinates are; the coordinates of the file are not changed.

**Options that matter.**

- **Section** (`section_key`): the categorical field that names each cell's
  section (a slice, a slide, a sample with one section each). The sections
  stand, row by row, in the order the field's legend lists them: to change it,
  set the order there (**Order**) and press **Run** in this form. It has to be
  chosen: which field it is, the file does not say.
- **Within** (`within_key`): where the names repeat (slice 1 of every donor),
  the field they are counted within; the sections then stand donor by donor, the
  donors in the order their legend lists them. None (the default): each name is
  one section.
- **Coordinates** (`basis`): what is moved. Automatic: the embedding the view
  in focus shows, or, where its sections are side by side already, the one they
  are of, so another field lays the same places out anew.

The order is read when it runs, and the step keeps it (`section_order`,
`within_order`): a legend set anew afterwards does not move a grid that is laid,
and **Run again**, a step repeated, a session opened again and the method's
lines in Python give the grid you saw. An agent and a notebook may name an order
of their own, the categories that come first; the others follow as the file
stores them.

**Its numbers and details.** The cells placed and those with no place, the
sections, and the grid's columns and rows.

**What it writes.** `obsm['<basis>_sections']` (`spatial_sections`), and
`uns['<basis>_sections']`: the coordinates and fields it is of, and for each
section its name and its `shift`, what is added to a coordinate of the file to
find it in the grid.

**How it is laid out.** Each section stands in the middle of a field as wide
as the widest and as tall as the tallest section, the fields 5 % of the longer
side apart, in a grid as near a square as it goes. A third coordinate stays as
it is. A cell of no section, or with a coordinate that is not finite, has no
place (NaN). A graph of the cells' places (squidpy's `spatial_neighbors`) made
of the sections side by side joins no two sections as long as its radius is
under the gap; made of the file's own coordinates it joins cells of sections
that only lie on top of each other.

(compute-leiden)=
## Leiden

**What it computes.** Clusters of cells that are densely joined in the
neighbor graph: the usual step before naming cell types. It writes one
categorical column, with the clusters numbered `0`, `1`, … from the largest.

**Options that matter.**

- **Resolution** (1): how fine the clusters are. Higher values give more,
  smaller clusters. **Each resolution is a column of its own**: 1 writes
  `leiden`, 0.5 writes `leiden_r0.5`, so several can be compared side by
  side, colored by, and tested for markers.
- **Resolutions**: a ladder, several resolutions in one step (below). Its
  **Ladder** button fills in 0.1, 0.2, 0.4, 0.6, 0.8, 1, 1.5 and 2; the box
  takes any list of distinct numbers above 0, apart by commas.
- **Restrict to**: sub-clustering. Choose a labeling and some of its
  categories: only their cells are clustered, among themselves (below).
- **Cells**: computing on some categories of a field clusters those cells
  alone, on the part of the graph that joins them.
- Under More options: the **Neighbor graph**, **Iterations** (2) and the
  **Seed**.

**A ladder of resolutions.** With **Resolutions**, the clusters of every
resolution of the list are computed in one run, one resolution a core, and
land together as one step that one Undo takes back. Each is written as a
column of its own (`leiden_r0.1` … `leiden`, … `leiden_r2`), and each is the
very column a run at that resolution alone writes: the same name, the same
clusters, found again rather than computed again by either. A resolution
already computed is not computed again. With **Show when done**, the view is
colored by the resolution nearest 1. A ladder is of every cell: it is refused
with Restrict to (a refinement is of one resolution) and with a name given
(each resolution is written under its own name). The details of any of its
columns draw **Clusters by resolution**: the clusters, the modularity, the
largest and the smallest cluster of each resolution of its ladder (the same
graph, cells and seed), its own bar marked, with a table of every rung. The
plot's **Scrub** moves over a ladder ({ref}`compute-drawing`).

**Sub-clustering.** With **Restrict to**, the cells of the categories chosen
are clustered among themselves, on the part of the graph that joins them, and
every other cell keeps its category, as scanpy's
`tl.leiden(restrict_to=...)` does. The column is written under scanpy's key,
`leiden_R`, whatever the labeling: a category refined is replaced by its
clusters, named as scanpy names them (`3,0`, `3,1` for category `3`; `3-5,0`
when `3` and `5` are refined together), placed where the first category
refined was, the largest first. The categories kept keep the colors they were
shown in; the new clusters take colors of their own that can be told apart
from those kept, of the palette chosen for the labeling in its legend, if
any ({ref}`choose-a-palette`). Refining `leiden_R` again writes `leiden_R` again: the
earlier one leaves with the step, and Undo brings it back (**Keep both**
writes `leiden_R_2` instead). A run is refused when the labeling already has
a category named as a new cluster would be (`3,0` when `3` is refined),
naming it. The plot's **Cut** fills this in by drawing ({ref}`compute-drawing`).

**What it writes.** `obs['leiden']` (or `leiden_r<resolution>`, or
`leiden_R` when it refines), a categorical column, and `uns['leiden']` (or
the column's own key) with scanpy’s record of the parameters.

**Reading its numbers.** *Clusters*, the *largest* and the *smallest* cluster
in cells, and the *modularity*: how much denser the clusters are inside than
chance would make them, the quantity the algorithm maximizes. Modularities
compare runs at one resolution, not across resolutions. *Cells in no cluster*
counts cells that have no edge to another of the cells clustered; a
refinement says instead how many *cells kept their category*. A ladder
answers these numbers for each of its resolutions.

**How it differs from scanpy, and why.**

- *Its own implementation.* scanpy calls leidenalg or igraph, which are
  compiled libraries under the GPL. Cellucid implements the published
  algorithm (Traag, Waltman & van Eck) so that it runs in the browser and
  gives one result on every machine. Cells are not grouped label for label
  as either library groups them. The modularity reached was higher than
  igraph's and leidenalg's at the same two iterations at resolutions 0.5
  and 1 on a dataset of half a million cells, and at resolution 2 within
  the spread between its own seeds of igraph's (the numbers are in the
  developer docs’ Compute decision record).
- *Two iterations by default*, as scanpy recommends with its igraph flavor;
  scanpy’s older default runs until an iteration changes nothing.
- *A cell with no edge is in no cluster.* scanpy makes such a cell a cluster
  of one. Here its label is missing, so a thousand cells without neighbors
  do not become a thousand clusters. Refining, such a cell keeps its
  category.
- *A resolution other than 1 has its own column name*, where scanpy writes
  every run as `leiden`; scanpy has no ladder.
- *A refinement keeps the labeling's categories in their order*, those no
  cell holds too, the new clusters by falling size in the place of the first
  category refined; scanpy keeps the categories its cells hold, sorted by
  their text. Where a new cluster's name is taken, the run is refused; scanpy
  puts the cells of both in one category.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, a ladder of eight resolutions takes about 14 s; a Cut's search on a cell type of 55,000 cells about 3.5 s, and the step it leads to about 2.4 s ({ref}`compute-full-size`).

**Cite.** Traag, Waltman & van Eck (2019); the full reference is in the
{ref}`method reference <compute-reference-leiden>`.

(compute-dendrogram)=
## Dendrogram

**What it computes.** A tree of the groups of a labeling (clusters, cell
types): each group's mean cell in a latent space, the correlation of every
two means, and the groups joined by hierarchical clustering on one minus
that correlation, as scanpy's `tl.dendrogram` computes it. Its leaves are the
groups in the order the tree draws them, which `sc.pl.dotplot(...,
dendrogram=True)` and the other scanpy plots order their groups by.

**Options that matter.**

- **Groups**: the categorical field whose categories are joined, the file's, a
  computed one or {ref}`your own <compute-own-fields>`. Left to
  Automatic it takes a clustering by its name (`leiden`, `clusters`, …),
  else the first categorical field; when the dataset has no categorical
  field, **Leiden clusters are computed first**. Every category needs a cell
  among the cells it is computed on: a run that leaves one empty is refused,
  naming the first.
- **Latent space**: where each group's mean is taken. Left to Automatic, the
  latent space the data mapping names, else the best by name; PCA is
  computed first where the dataset has none.
- Under More options: **Columns used** (every column, or the first few
  principal components), the **Correlation** (Pearson, Spearman, Kendall)
  and the **Linkage** (complete, average, single).

**What it writes.** `uns['dendrogram_<groups>']`, scanpy's record: the
linkage matrix, `groupby`, `use_rep`, `cor_method`, `linkage_method`, the
categories in the tree's order (`categories_ordered`,
`categories_idx_ordered`), scipy's drawing of it (`dendrogram_info`) and the
groups' `correlation_matrix`. Like a PAGA it follows its groups: it is saved
into an AnnData and written by Python and R only while its groups' column
still holds the categories it was computed on, in order; after the clusters
are computed again or two of them merged, it says why it is left out, and a
copy or an apply that replaces its column takes away the one an earlier save
or apply wrote (a dot plot never reads a tree of other groups): compute it
again on the column as it is now.

**Reading its numbers.** *Groups*, the *columns used*, the *height of the
root* (one minus the correlation at which the last two branches join: near 0
the groups are all alike, near 2 the two halves are opposite) and *cells left
out* for a latent value that is not finite. Its plot, **Dendrogram**, draws
the tree over the groups' correlation matrix.

**How it differs from scanpy, and why.** Its record equals scanpy's bit for
bit (on x86-64) on the Pancreas and Suo samples for each of the three
correlations and three linkages. It differs where it must:

- *Three linkages*, complete, average and single; scanpy takes any of
  scipy's. *Means in a latent space only*; scanpy can take them of genes.
  *scipy's leaf order*; scanpy can reorder the leaves
  (`optimal_ordering`).
- *A group whose mean is the same in every column* correlates 0 with every
  other, where pandas' correlation is not a number and scipy's linkage
  refuses it. *A cell whose latent row is not finite* is left out of its
  group and counted.
- *Single precision.* A latent space stored in double precision is read in
  single precision, so its means are those of a float32 latent; the means
  are summed over the cells in their original order, the order of the
  dataset a Cellucid-ready file was prepared from, where scanpy sums them
  in the order the file stores them (the last bit of a mean can differ).
- *pandas' and scipy's arithmetic as their x86-64 builds do it*, each update
  of a sum rounded twice; their builds for arm64 (an Apple silicon Mac) round
  each update once, so scanpy there can differ in the last bit.
- The result is the same in every browser and on any number of cores.

The dot plot's group order and the Genes panel's heatmap are clustered by the
same code ({doc}`13_analysis_mode_dot_plot`, {doc}`08_analysis_mode_genes_panel`).

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, the dendrogram of its 69 cell types takes about a quarter of a second ({ref}`compute-full-size`).

**Cite.** Wolf et al. (2018), and Müllner (2011) for the linkage; the full
references are in the {ref}`method reference <compute-reference-dendrogram>`.

(compute-label-propagation)=
## Propagation

**What it computes.** A labeling carried over the neighbor graph to the cells
that have no label: cell types annotated on some cells, labels taken from a
reference, an annotation with an `Unknown` category. The labels spread from
the labelled cells step by step, each step taking `alpha` of a cell's
labels from its neighbors and the rest from the labels given, until they
settle, as scikit-learn's `LabelSpreading` spreads them (Zhou et al. 2004);
each cell then takes the category of largest weight, and its **confidence**
is that category's share of what reached it, low where categories meet. The
neighbor graph is its kernel as it is: nothing is computed from the cells'
positions.

**Options that matter.**

- **Labeling**: the categorical field carried over. It is never guessed:
  until one is chosen the row says `Needs a labeling` and Run is off.
- **Categories with no label**: categories of that field that mean no label
  (`Unknown`, `unassigned`, `doublet`), checked in the field's categories:
  their cells are filled as cells with no category are, and no cell is given
  them.
- **Alpha** (0.2, scikit-learn's): how much of each step comes from the
  neighbors, between 0 and 1. Higher values let a cell's neighborhood
  outweigh its own label and spread the labels further.
- **Keep the labels given** (on): a cell that has a label keeps it, and its
  confidence is that label's share. Off, every cell takes the category of
  largest weight, as scikit-learn's transduction does, so a label its
  neighborhood outweighs is changed.
- Under More options: the **Neighbor graph** (Automatic: the mapped one;
  neighbors are computed first where the dataset has none).

**It stops as scikit-learn stops**: at the first step whose summed change
over every cell and category is under 0.001, at most 30 steps. Since the
data decide how many steps a run takes, its price is of the most and says
`up to about`; the run's numbers say the steps it took (at Suo, a tenth of
the cells labelled, 9).

**What it writes.** `obs['<labels>_propagated']`, a categorical column of
the labeling's categories (those read as no label left out), each in the
color it was shown in, and `obs['<labels>_propagated_confidence']` (single
precision). A cell no labelled cell reaches (no path in the graph to one)
has neither.

**Reading its numbers.** *Cells*, *cells with a label*, *cells filled*,
*cells no label reached*, *labelled cells whose neighbors outweigh their
label* (counted with Keep the labels given on or off: where an annotation
may be wrong), the *steps* and whether it *settled before the most steps*.
Its plot, **Confidence by category**, is each category's confidence as a
box, the filled cells' apart: where the labels given are firm, and how sure
the filled cells are.

**How it differs from scikit-learn, and why.** On Pancreas, its `clusters`
with four cells in five unlabelled and one category read as no label, the
steps taken equal scikit-learn's (7 at alpha 0.2, 30 at 0.99), every reached
cell's label is scikit-learn's, and every confidence is scikit-learn's share
within float32's rounding. It differs where it must:

- *The neighbor graph is the kernel*, handed to `LabelSpreading` as its
  kernel; scikit-learn's own kernels are of the cells' positions.
- *A labelled cell keeps its label* (Keep the labels given), where
  scikit-learn's transduction gives it the category of largest weight.
- *A cell no labelled cell reaches* has no category and no confidence;
  scikit-learn gives it its first class.
- *Categories that mean no label* are read as scikit-learn's −1 and left out
  of the column written.
- *The confidence is single precision.* The steps' stopping sum is taken in
  one order, so the step a run stops at is the data's.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, carrying `cell_type` to the cells of one type left unlabeled takes about 6 s (11 steps), and about 13 s at its most steps ({ref}`compute-full-size`).

**Cite.** Zhou et al. (2004), Pedregosa et al. (2011) for scikit-learn; the
full references are in the
{ref}`method reference <compute-reference-label-propagation>`.

(compute-label-agreement)=
## Agreement

**What it computes.** How well two labelings of the same cells agree: a
clustering against cell types, two annotations, a sub-clustering against the
clusters it refined. Two scores say how alike the groupings are: the
**adjusted Rand index** (ARI) and the **normalized mutual information**
(NMI), each 1 for the same grouping and about 0 for one no better than
chance. Each category of the labeling is matched to a category of the
reference, and each cell is flagged where its reference category is its
category's match: color by the flag to see where two annotations part.

**Options that matter.**

- **Labeling** and **Reference**: the two categorical fields compared. The
  scores are the same either way round; the matching gives each category of
  Labeling one of the reference's. Neither is guessed: until both are chosen
  the row says `Needs a labeling` (or `Needs a reference`) and Run is off.
- **Matching**: **One to one** (each category of the reference matched to
  at most one category of Labeling, the pairs that together hold the most
  cells, by Kuhn and Munkres' assignment: splitting a cell type into clusters
  costs) or **Majority** (each category of Labeling takes the reference's
  category most of its cells hold: a clustering finer than the reference is
  not counted against).

**What it writes.** `obs['<labels>_vs_<reference>_agreement']`, a flag of
each cell (missing where it lacks either label), and
`uns['<labels>_vs_<reference>_agreement']`, its record: `ari`, `nmi`, the
`matching`, the labeling's `categories` and the reference category each
`matched` (empty for none), the `reference_categories`, the cells that
agree (`matched_cells`) of the `cells` with both labels, and the
`contingency` table of the two. `compute_result` answers the matching as a
table.

**Reading its numbers.** *Cells with both labels*, the *ARI* and *NMI*,
*cells that agree* and their *share*, the *categories matched*, and the
cells with *a label but no reference* or *a reference but no label*, which
are in neither score.

**How it differs from scikit-learn, and why.** Its ARI and NMI are
scikit-learn's `adjusted_rand_score` and `normalized_mutual_info_score`, the
same bits, on Pancreas's labelings and on tables of 3 to 3,000,000 cells (the
NMI's logarithms are correctly rounded, as those of the platform that made
scikit-learn's numbers are), and its one-to-one matches hold the cells
SciPy's `linear_sum_assignment` matches. It differs where it must:

- *Of the cells with both labels*: a cell with one of them is in neither
  score and its flag is missing.
- *Among assignments of the same total of cells*, one to one takes the one
  its fixed order finds, a tie to the smaller category; SciPy's may pair
  another of equal total.
- *A category matched to one it shares no cell with* has no match.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, comparing two labelings of every cell takes well under a second ({ref}`compute-full-size`).

**Cite.** Hubert & Arabie (1985) for the ARI, Vinh, Epps & Bailey (2010) for
the NMI, Kuhn (1955) for the matching; the full references are in the
{ref}`method reference <compute-reference-label-agreement>`.

(compute-root)=
## Choosing a root

DPT and Palantir order the cells from a **root**: the cell where the process
starts. Their status line says `Needs a root` until one is chosen, and no
price is asked until then. The **Root** control has three lines: its label
with a word that says how the root is held, a field and a category, and two
buttons.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-root-ductal.png
:alt: The Trajectory row open on DPT on the Pancreas sample at the narrowest sidebar: Root with the word Earliest cell, its field clusters and its category Ductal, Pick on the plot and By name under them, and the status line First diffusion map above Run.
:width: 488px

The **Trajectory** row on DPT, its **Root** set to the Ductal cells of
`clusters`: the earliest of them starts the order.
```

- **A category** (the usual way): choose a categorical field and one of its
  categories, the start of the process (a progenitor type: Ductal in a
  pancreas). The word says **Earliest cell**: the run finds the category's
  earliest cell on the first diffusion component, the end of the category
  facing away from the other cells of its connected part of the graph. It is
  the cell a scanpy tutorial picks by hand with `np.argmin` or `np.argmax`,
  found by a rule that reads no sign, since an eigenvector's sign is its
  solver's convention. Where every cell of the part is in the category, it is
  the end farther from the category's median. The cell a run found is the
  result's: **Root cell** in its numbers, and `uns['iroot']`.
- **Pick on the plot**: the next click on a cell, in any view, takes it, with
  its category in the field. While the pick is armed the word says
  **Click a cell · Esc** and the pointer is a crosshair over the plot. A drag
  still turns the view and picks nothing, select mode and the selection tools
  keep their state, `Escape` cancels, and **Pick on the plot** pressed again
  cancels too. On a touch screen a tap picks. The word then says **Picked
  cell**.
- **By name**: type a cell's obs name and press **Find** (or `Enter`;
  `Escape` closes the line). A name several cells share takes the first of
  them, and the (i) says so. The word says **Named cell**.
- **The file's root**: where the file stores one (scanpy's `uns['iroot']`),
  the category list offers it last, under *This file*, as **The file's
  root**. The word says **File's root**.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-pick-armed.png
:alt: The pick armed: the pointer a crosshair over the Pancreas UMAP, and the Root control of the Trajectory row saying Click a cell · Esc.
:width: 1440px

A pick armed: a click on a cell takes it as the root, `Escape` cancels.
```

**The marker.** While the row is open, the root its form holds is ringed on
the plot in every view that places it: the cell picked or named, or the
earliest cell once a price has found it. The ring is drawn in black or white
by the background, over a cell a filter hides too; figure export never draws
it. A DPT result's root is ringed the same way while its details are open in
the Computed list.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-root-marker.png
:alt: The root marker: a ring around the root cell, the earliest Ductal cell, among the Ductal cells of the Pancreas UMAP colored by clusters.
:width: 280px

The root marker, around the picked cell.
```

**Changing it.** The **×** beside the word goes back to the earliest cell of
the category. Another category drops a picked cell; another field keeps the
cell and takes its category there (a cell with no category there refuses the
change). A root's cell is checked when the run is planned: a cell that is not
open, is of another category, or is outside the run's **Cells** is refused
with the reason, as is a category none of whose cells the run is computed on.

**Replayed elsewhere.** The step records the field, the category and, for a
picked or named cell, the cell. Replayed on the dataset it was recorded on,
it starts from the same cell. Replayed on another dataset, a cell's position
there is another cell, so the step starts from the **earliest cell of the
same category** instead; a cell named by its obs name is kept where a cell
there has that name, and is left out the same way where none has it. The
replay report says what was left out beside **Applied**
(the category is mapped like any category, with **Use instead** where its
name differs). A session saved with **Steps only** leaves a root's cell out
and keeps its category for the same reason.

**From Python and R** a root is `{"field": "clusters", "category":
"Ductal"}`, with `"cell"` beside them for one cell: in Python its row counted
from 0 or its obs name (`viewer.compute_dpt(root={"field": "clusters",
"category": "Ductal", "cell": "AGCTTGAAGGTGATAT"})`), in R its position
counted from 1 or its name (`cellucid_compute_dpt(viewer, root =
list(field = "clusters", category = "Ductal", cell = "AGCTTGAAGGTGATAT"))`);
each is sent as the cell's original position.

(compute-terminal-states)=
## Terminal states

Palantir's fates are the probabilities of reaching each **terminal state**,
where the process ends. **Terminal states** has two ways:

- **Automatic** (the default): the terminal states are the waypoints a walk
  along the pseudotime ends in most (their stationary probability stands out
  of the others by Palantir's rule), each taken to the nearest edge of the
  multiscale space. Each fate is named by its cell's category in the root's
  field (two of one category are `Beta` and `Beta_2`).
- **Named by categories**: choose a field, then the categories the process
  ends in (on Pancreas: Alpha, Beta, Delta and Epsilon of `clusters`). Each
  category is one terminal state, and its fate takes its name. Its cell is
  the one Palantir's `find_terminal_states` takes: the category's cell at an
  end of a diffusion component, the components in order, each one's largest
  before its smallest. A category no component ends in takes its cell latest
  in the pseudotime, and the notes say so. The root's own category cannot be
  one.

When Automatic finds fewer than two, the run still lands and says so in its
notes: with none, the fates have no column and the entropy is not a number;
with one, every cell's fate is that one and its entropy is 0. Name the
terminal categories then. On Pancreas the rule found none from four of five
seeds' maps and one from the fifth (Palantir itself finds none to two), which
is why the tutorial names them.

**Velocity fates** ({ref}`compute-velocity-fates`) has the second way alone, and
needs two or more: a velocity says which way each cell goes, and you say where
the process ends. Its terminal state is not one cell but the cells nearest the
middle of the category.

```{figure} ../../../_static/screenshots/analysis/compute-trajectory-palantir-terminal-states.png
:alt: Palantir's form in the Trajectory row on the Pancreas sample at the narrowest sidebar: Root the earliest Ductal cell of clusters, and Terminal states by categories of clusters with Alpha, Beta, Delta and Epsilon ticked in its open list.
:width: 564px

Palantir's form with **Terminal states** named: four endocrine types of
`clusters`.
```

(compute-dpt)=
## DPT

**What it computes.** Each cell's diffusion distance from a root: how many
random steps along the neighbor graph lie between the cell and the start of
the process, over the first components of a diffusion map, each scaled by
how slowly it decays. The pseudotime is that distance over the largest one,
from 0 at the root to 1 at the farthest cell reached. It is scanpy's
`tl.dpt` with no branchings.

**Options that matter.**

- **Root** (required): a category of a field, or one cell of it
  ({ref}`compute-root`).
- **Diffusion components** (`n_dcs`, 10, as scanpy): the first components
  of the diffusion map the distances are taken over.
- Under More options: the **Diffusion map** read (the newest computed, else
  the file's own `X_diffmap` with `diffmap_evals`, else one computed first
  with its defaults on the same cells and graph), and the **Neighbor graph**
  whose connected parts decide what the root reaches.

**What it writes.** `obs['dpt_pseudotime']` (a numeric field to color and
filter by) and `uns['iroot']`, the root, under scanpy's keys: on a saved
AnnData `iroot` is the root's row there, so `sc.tl.dpt` reads it as its own.

**Reading its numbers.** *Cells*, the *root cell* (its original position),
the *cells reached* and those *not reached*. Its plot, **Pseudotime by
group**, draws the pseudotime of each category of the root's field, the
root's category first: a process reads as categories in order.

**How it differs from scanpy, and why.**

- *A cell the root cannot reach has no pseudotime* (a missing value), and
  the result counts it; scanpy writes infinity. A graph of several connected
  parts reaches only the root's part. A root whose part none of the
  diffusion components read varies on is refused, where scanpy writes NaN:
  read more components, or make a diffusion map of more.
- *A root given as a category is its earliest cell by a rule that reads no
  sign* ({ref}`compute-root`). On Pancreas it finds the cell the reference
  finds on scanpy's map and on Cellucid's own.
- *Branchings are not offered* (`n_branchings` above 0): a branching process
  is ordered by a pseudotime with fates ({ref}`compute-palantir`).
- *The distances are summed in float64*; scanpy sums float32. Against scanpy
  on the same eigenpairs each cell's pseudotime is the same formula to the
  last bit; on Cellucid's own diffusion map it correlates with scanpy's at
  Pearson 1.000 on Pancreas and the PBMC.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas from the earliest Ductal cell, the share of
cells whose RNA velocity points up the pseudotime's gradient is 0.637, as
scanpy's from the same root, and the clusters' medians follow Ductal, Ngn3
low EP, Ngn3 high EP, Pre-endocrine, then the endocrine types.

**Cite.** Haghverdi et al. (2016); the full reference is in the
{ref}`method reference <compute-reference-dpt>`.

(compute-paga)=
## PAGA

**What it computes.** A graph of the groups of a labeling (clusters, cell
types): two groups are joined as strongly as their cells are neighbors more
often than chance would make them, given how many cells each group has and
how many neighbors its cells list. A connectivity of 1 means at least as
joined as chance; near 0, hardly at all. Its strongest edges, and the
spanning tree through the strongest of them, show which groups lead into
which: the map a trajectory is read on (Wolf et al. 2019, scanpy's
`tl.paga`, model v1.2).

**Options that matter.**

- **Groups**: the categorical field whose categories are the groups, the file's,
  a computed one or {ref}`your own <compute-own-fields>`. Left to
  Automatic it takes a clustering by its name (`leiden`, `clusters`, …),
  else the first categorical field; when the dataset has no categorical
  field at all, **Leiden clusters are computed first** (Automatic says
  `Automatic: computes one`). Every category is a group, one with no cell
  too, so the rows of the result are the field's categories in order.
- **Cells**: computing on some cells counts their edges among themselves; a
  category with none of those cells is a group of none.
- Under More options: the **Neighbor graph** and the **Seed** of the layout.

**What it reads.** The **distances** of the neighbor graph, an edge from each
cell to each of its nearest cells, as scanpy does: those a neighbors run made
the graph with, or those the file's neighbors record names beside it
(`uns['neighbors']['distances_key']`). A graph stored with no distances
beside it (many published files, the Pancreas sample among them) has each of
its entries counted as an edge both ways; the result says so in its numbers
and its notes.

**What it writes.** `uns['paga']`, scanpy's record: `connectivities` (a
symmetric sparse matrix of the groups), `connectivities_tree` (the spanning
tree, each edge once), `groups` (the field's key) and `pos` (a place for each
group, which `sc.pl.paga` draws), and `uns['<groups>_sizes']`, the cells of
each group. **Show when done** (or **Show** in the Computed list) draws the
graph over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`.

**Reading its numbers.** *Groups*, *pairs of groups joined* (any
connectivity above 0), *edges at 0.01 or more* (what the overlay and
`sc.pl.paga` draw by default), *tree edges* (one fewer than the groups when
every group is joined), *cells in no group* (cells with no category, left
out with their edges) and *counted the distances*. Its plot, **Connectivity
of the groups**, is the groups × groups matrix with the tree's edges marked.

**How it differs from scanpy, and why.**

- *The groups' places* (`pos`) are made with the result by Cellucid's own
  Fruchterman–Reingold layout, where scanpy makes them in `sc.pl.paga` with
  igraph's: the groups are placed elsewhere and joined alike.
- *Ties in the tree.* Connectivities are capped at 1, so equal ones are
  common; of two pairs of the same connectivity the tree takes the pair of
  the smaller groups first, where scipy takes the one its sort puts first.
  The connectivities themselves are scanpy's to the last bit (checked on
  Pancreas on two graphs).
- *Without distances* each entry of the graph is counted both ways; scanpy
  needs the distances.
- *Cells in no category* are left out with their edges, and a *category with
  no cell* is a group of none; scanpy counts a group for each category up to
  the last that has cells.
- The result is the same in every browser and on any number of cores.

**A PAGA follows its groups.** It is drawn, saved into an AnnData and written
by Python and R only while its groups' column still holds the categories it
was computed on, in order (a category renamed in the session counts as
itself). After the clusters are computed again or two categories merged, it
says why it is not drawn or written: compute PAGA again on the groups as
they are.

**Cite.** Wolf et al. (2019), and Fruchterman & Reingold (1991) for the
groups' places; the full references are in the
{ref}`method reference <compute-reference-paga>`.

(compute-palantir)=
## Palantir

**What it computes.** A pseudotime from a root that follows branching
processes, with the probability that each cell reaches each terminal state
(its fates) and the entropy of those probabilities, as Palantir's
`core.run_palantir` (Setty et al. 2019). Cells are ordered by their
shortest-path distance from a start along a neighbor graph of Palantir's
multiscale diffusion space, refined by the view of waypoints sampled across
the data; the waypoints form a Markov chain directed along the pseudotime,
whose absorbing states are the terminal states. It reads Palantir's
diffusion maps (`DM_EigenVectors`, `DM_EigenVectors_multiscaled`,
`DM_EigenValues`): the newest computed, else the file's own, else they are
computed first ({ref}`compute-palantir-diffmap`).

**The root** is chosen as for DPT ({ref}`compute-root`), its earliest cell
found on the first diffusion component of Palantir's map. The start of the
pseudotime is the cell at an edge of the multiscale space nearest the root,
as Palantir takes it, unless **Start at the root** is on. **Terminal
states** are found automatically or named by their categories
({ref}`compute-terminal-states`).

**Options that matter.**

- **Root** (required) and **Terminal states** (Automatic, or categories of a
  field).
- Under More options: **Waypoints** (1,200), **Neighbors** (30, the cell
  itself counted; also the neighbors of diffusion maps made first),
  **Refinements at most** (25), **Start at the root**, the **Diffusion maps**
  read, and for maps made first the **Latent space** and **Components** (10),
  and the **Seed**.

**What it writes.** `obs['palantir_pseudotime']` and
`obs['palantir_entropy']` (numeric fields), `obsm['palantir_fate_probabilities']`
(a data frame, one column a fate: each is a field of its own,
`palantir_fate_probabilities[Beta]`, to color and filter by) and
`uns['palantir_waypoints']` (the waypoints' cell names on a saved AnnData),
under Palantir's keys.

**Reading its numbers.** *Cells*, the *root cell* and the *start cell*, the
*waypoints*, the *cells reached* and those *not reached* (and of them, those
*in another connected part* of the diffusion map), the *refinements* and
whether they *settled*, the *terminal states* and the *terminal categories
not reached*, the *cells with no fate*, the *bandwidth* and the neighbor
search's *recall*. Its plots: **Pseudotime by group** (the pseudotime or the
entropy of each category of the root's field) and **Fates by group** (each
category's mean probability of each fate).

**What a run costs.** The shortest paths from every waypoint are the longest
part. Their distances (waypoints × cells) are held in memory where this
browser has room, and otherwise kept aside in this browser's storage while
the run goes on and read back as needed, with the same result; the price,
planned at the most waypoints a run can make, says when they may be kept
aside, and how much at most, and the storage is given back when the run ends,
is cancelled or fails. On the largest sample dataset (561,947 cells) a run with its diffusion
maps already made took about 18 s in Chromium (about 40 s with them made
first), holding at most 2.9 GiB.

**How it differs from Palantir, and why.**

- *Palantir is not run*: this is Cellucid's own implementation from the
  paper, with Palantir 1.4.6's weights, refinement, chain and terminal-state
  rule read as a reference.
- *The parts of the graph are never joined.* A cell in another connected
  part of the neighbor graph than the start, or of the diffusion map than
  the root, has no pseudotime, fate or entropy, and the result counts it;
  Palantir joins the parts with made-up edges. A root whose part the
  diffusion maps hold no component of is refused: make them with more
  components. A cell whose diffusion map row is not finite is no cell of the
  run, and is counted as not reached (Palantir stops on such a row).
- *No terminal state is chosen when none stands out*; Palantir's own rule
  then also finds fewer than two, and its fates are of what it found.
- *A named category no diffusion component ends in* has its cell latest in
  the pseudotime as its terminal state; Palantir's `find_terminal_states`
  skips it. A terminal state found is named by its category, not by its
  cell's name. Fates are named by their categories as a store can name a
  column: `/ \ : * ? " < > |` become `_` (`NK/T` is `NK_T`), and a name met
  again ends `_2`; the notes say how many were renamed.
- *Diffusion maps with no diffusion component* (as many connected parts as
  components) are refused: make them with more components. A scope of fewer
  cells than the components runs; a scope of one cell, or of copies of one
  cell, has no diffusion component and is refused.
- *The stationary distribution of the chain is a fixed number of steps*
  (10,000 lazy steps from the uniform distribution), not an iterative
  eigensolver's vector; on Palantir's own chains it finds the same terminal
  states.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas, from the earliest Ductal cell (Palantir's
early cell in its tutorials), with Palantir's own diffusion maps or
Cellucid's: the pseudotime's rank order is Palantir's to a Spearman
correlation of 0.9999, within Palantir's own spread between seeds; the share
of cells whose RNA velocity points up its gradient is 0.749 (Palantir's own
0.750–0.755 from the same root); the clusters follow Ductal, Ngn3 low EP,
Ngn3 high EP, Pre-endocrine, then the endocrine types. With Alpha, Beta,
Delta and Epsilon named, the terminal cells are Palantir's own four, and at
each of Palantir's five seeds the leading fate agrees with Palantir's on
0.83–0.98 of the cells and the entropy's Spearman correlation is 0.82–0.94,
within Palantir's own spread between seeds (0.81 and 0.68 at the least); each
type's cells are led by their own fate.

**Cite.** Setty et al. (2019), and Dijkstra (1959) for the shortest paths;
the full references are in the {ref}`method reference <compute-reference-palantir>`.

(compute-gene-trends)=
## Gene trends

**What it computes.** Each gene's trend along a pseudotime, or along any other
numeric field of the cells (a depth in the tissue, a dose, an age): its expression
averaged in bins of equal width along the pseudotime, and those means
smoothed by a local linear regression over the bins, each bin weighed by its
cells. With it come two numbers a gene: its **trend strength**, the share of
the gene's variation among the cells that the trend explains (1 for a gene
the pseudotime orders completely, near 0 or below for one it does not order), and its
**peak**, where along the pseudotime its trend is highest. Ranked by
strength, the genes are those that switch on or off along a process; ordered
by peak, the order they do it in.

**Lineages.** A pseudotime with fates (a Palantir pseudotime) has a trend for
each lineage: every cell is weighed by its fate probability in that lineage,
and the lineage's trend ends where its own cells end (those with a fate above
0.7), so the Beta lineage of a pancreas ends on Beta cells and the Alpha
lineage on Alpha cells. Any other pseudotime is one lineage, `all`, of every
cell.

**Options that matter.**

- **Pseudotime**: the order the trends follow. Left to Automatic, the
  pseudotime computed last (DPT, Palantir), else the field of the file or of
  your own named best like one (`palantir_pseudotime`, `dpt_pseudotime`, scVelo's
  `latent_time`, …). Any numeric field may be named, a column of `obsm`
  (`X_diffmap[1]`) among them; the recipe records the element and its column.
  Computed columns are listed under a *Computed* heading and your own under
  *Your fields*, by name. A pseudotime is never computed first: it needs a root,
  so with none the row says `Needs a pseudotime`.
- **Only the selected genes** (on) and **Gene selection**: the genes followed.
  Left to Automatic, the newest gene selection, else the highly variable genes
  the data mapping names; with neither, one is computed first. Off, every gene
  is followed.
- Under More options: **Bins** (100) and **Smoothing** (0.1, the share of the
  bins each point of a trend is smoothed over). Larger smoothing blurs a short
  peak; on planted trends 0.1 follows a peak a tenth of the pseudotime wide
  within 2 % to 4 % of its height from 800 to 20,000 cells, where 0.3 misses
  it by 10 % to 14 %. And the **Matrix** read.

**What it writes**, for each lineage: `varm['gene_trends_<lineage>']`, a data
frame of a row a gene and a column a bin, named by the bin's centre on the
pseudotime as Python writes the number (Palantir's key and form);
`var['gene_trend_strength_<lineage>']` and `var['gene_trend_peak_<lineage>']`.
A gene that was not followed holds a missing value. The values followed are
the ones the analyses test, whatever the views show: counts normalised to the
Expression values target and log1p taken, or, on a matrix of no counts, the values as stored.

**Reading its numbers.** *Cells*, *genes* followed, *lineages*, *bins*, the
*cells with a pseudotime* and those *weighed* in some lineage, and the
*values left out* (not finite). Its plot, **Gene trends**, draws one lineage
at a time (**Lineage**): every gene followed, each scaled to its own range,
the strongest first or (**Order**) by its peak, in a heat map that scrolls.

**How it differs from Palantir, and why.**

- *Binned means smoothed by local regression, not a Gaussian process (mellon)
  or a GAM fitted to every cell*: one pass over the matrix and a fit of a
  hundred points a gene, so every gene of a large dataset can be followed.
- *On the values the analyses test, not MAGIC-imputed values*: no imputed
  matrix is made.
- *A lineage weighs every cell by its fate*, as Palantir's earlier gene trends
  do (`compute_gene_trends_legacy`), where its current ones keep the cells of
  a lineage's mask.
- *Any numeric field may be the pseudotime*; one with no fates is one lineage
  of every cell.
- *Each gene's trend strength and peak* are written beside the trends; Palantir
  writes the trends alone.
- *The same result in every browser and on any number of cores.*

**Checked against.** On Pancreas along Palantir's own pseudotime and fates, each
endocrine hormone peaks where Palantir's trends put it (Gcg in Alpha 0.938
against 0.942, Ins2 in Beta 0.995 against 1.0, Sst in Delta 0.897 against
0.901, Ghrl in Epsilon 0.704 against 0.726), Neurog3 peaks before each of
them, and each lineage ends on its own hormone; 11 to 13 of Palantir's 20
widest trends of each lineage are among its 20 strongest. Along scanpy's DPT,
Neurog3 peaks at 0.455 and Ins2 at 0.945.

**Cite.** Setty et al. (2019), and Cleveland (1979) for the local regression;
the full references are in the {ref}`method reference <compute-reference-gene-trends>`.

(compute-velocity)=
## RNA velocity

**What it computes.** Where each cell's expression is heading. A gene's newest
transcripts are still unspliced, so a cell that holds more of them than its
spliced ones keep up with is switching the gene on, and one that holds fewer
is switching it off. For each gene a line through the cells says how many
unspliced counts go with its spliced ones when nothing changes (its slope is
the gene's degradation ratio, γ); how far a cell lies above or below the line
is the gene's velocity in that cell. Over the genes that follow such a line,
each cell's velocity points towards some of the cells about it in the neighbor
graph and away from others, and those directions, drawn on the layout, are its
arrow. It is scVelo's stochastic model (Bergen et al. 2020), or the
steady-state one (La Manno et al. 2018).

**What it needs.** Two matrices of counts, spliced and unspliced, as velocyto,
STARsolo (`--soloFeatures Velocyto`) and kb-python (`--workflow nac`) write
them. Left to Automatic they are the layers `spliced` and `unspliced`, or
`mature` and `nascent`; other names are chosen under More options. Without
them the row says `Needs unspliced counts`: they come from the reads and
cannot be computed from a count matrix. A gene selection and a neighbor graph
are computed first where the dataset has none.

**The arrows.** With **Show when done**, the view shows the layout they were
drawn on and the vector field overlay draws them
({doc}`../i_vector_field_velocity/index`), over the colors the cells have. They
are a vector field like one the file stores: listed under **Vector field**, bound
to their layout under **Session › Data mapping**, kept in a session, written to a
saved AnnData.

```{important}
Read the arrows by region, not by cell. They are hundreds of genes' changes
pressed onto two dimensions, each shared among the cells about it; a single
arrow means little, and where the few genes that follow the model say nothing
clear, neighboring arrows disagree (a low **confidence**).
```

**Options that matter.**

- **Draw on**: the layout. Left to Automatic, the one the view in focus shows.
  It must be a layout of the expression (a UMAP, a t-SNE, a diffusion map), never a
  tissue's coordinates: a cell there does not move as its expression changes,
  and the run is refused.
- **Also draw on** (None): a second layout for the same velocities, in the same
  run; its Automatic is the first one's other dimension (`X_umap_3d` beside
  `X_umap`).
- **Model**: **Stochastic** (the default) fits how unspliced and spliced
  counts vary together besides their means, which steadies the line where few
  cells are at rest. **Steady state** fits the line through the cells that hold
  most of the gene, alone.
- Under More options: **Gene selection** (Automatic: the newest one, else the
  highly variable genes the data mapping names); **Smallest fit r²** (0.01),
  the share of a gene's unspliced variation its line must explain for the gene to
  count; the **Neighbor graph** (Automatic: the mapped one), over whose cells
  the counts are averaged first; and **Spliced counts** and **Unspliced
  counts**.

**The neighbors matter more than the model.** Each cell's counts are averaged
with its neighbors' before any line is fitted, so the graph decides how smooth
the arrows are. On a dataset of batches, a graph of the corrected latent space
averages over them; the counts themselves are not corrected.

**A gene's phase portrait.** The result's details, in the Computed row, draw one
gene at a time: a dot a cell, its spliced counts across and its unspliced counts
up, in the colors the view has now, with the gene's line of no change. A
gene the model describes well shows a loop or an arc: cells climb above the line as they
switch it on and come back below it as they switch it off, so the arrows can be
held against the genes behind them. The genes are listed by their r², the best
fitted first; type in the list to find one by name, or color the view by another field to
see which cells make the arc. A gene that does not follow the model can be drawn too, and
the plot says that no arrow reads it. A dot averages its cell with neighbors anywhere in
the data, so a page that reads its genes for a sample of the cells asks in the plot's place
for the rest (**Session › Subsampling: Genes read for**), and draws it once they are read.

**What it writes**, under scVelo's names: `obsm['velocity_<basis>']`, the
arrows (`velocity_umap` on `X_umap`); `obs['velocity_confidence']`, how alike a
cell's velocity is to its neighbors' (0 to 1), and `obs['velocity_length']`, its
size; `obs['velocity_spliced_counts']` and `obs['velocity_unspliced_counts']`,
the totals its counts are scaled by; `var['velocity_genes']`, the genes that follow the model,
`var['velocity_gamma']` and `var['velocity_r2']`, each fitted gene's line and how
well it fits; `uns['velocity_params']`. Where the file holds a velocity already,
the names are `velocity_2_umap`, `velocity_2_confidence` and so on; a name you
give (**Name**) takes `velocity`'s place in every one. scVelo draws a saved
copy's arrows when they are handed to it
(`scv.pl.velocity_embedding_stream(adata, basis="umap", V=adata.obsm["velocity_umap"])`);
without `V` it asks for every gene's velocity in every cell, which is not
written.

**Reading its numbers.** *Genes fitted* and the *genes that follow the
model*; the *unspliced share* of the molecules; the *median confidence*; and
the *cells with no direction*, whose arrows are the
shortest. The notes say when the arrows are weak evidence: fewer than 50 genes
follow the model, or under 5 % of the molecules are unspliced. Color by
`velocity_confidence` to see where the directions hold together. To ask where the
cells end up, compute their fates ({ref}`compute-velocity-fates`).

**How it differs from scVelo, and why.**

- *The dynamical model and its latent time are not offered*: they fit every
  gene by expectation-maximization, for minutes to hours.
- *Every neighbor the graph stores counts*, where scVelo keeps as many a cell
  as the cell with the fewest has. A graph stored with no distances is walked
  itself.
- *The genes and the graph are the ones the rest of Compute reads*, 4,000 genes
  by deviance and 15 neighbors when computed first, where scVelo's vignette
  takes 2,000 and 30. On Pancreas the two sets of arrows agree to a median
  cosine of 0.99.
- *Its large tables are not written*: the velocity of every gene in every cell
  (`layers['velocity']`), the averaged counts (`Ms`, `Mu`) and `velocity_graph`.
  A phase portrait averages the one gene it draws again.
- *`velocity_length` is not rounded* to two decimals.
- *The same result in every browser and on any number of cores.*

**Checked against.** scVelo 0.3.4 on Pancreas (3,696 cells, its 2,000 genes
and 30 neighbors): both models find the same velocity genes (1,036); γ agrees
to 1 part in a million, r² to 1 in 10,000, every arrow to 0.00005 of the
layout's units and the confidence to 0.00001. The counts a phase portrait draws
are scVelo's `Ms` and `Mu` to 1 in 10,000.

**Cite.** Bergen et al. (2020) for the stochastic model and the arrows'
confidence, and La Manno et al. (2018) for RNA velocity and the steady-state
model; the full references are in the
{ref}`method reference <compute-reference-velocity>`.

(compute-velocity-fates)=
## Velocity fates

**What it computes.** Where each cell ends up if it follows its RNA velocity:
for every **terminal state** you name, the chance that a walk from the cell
arrives there before it arrives in any other. A step of the walk goes to one of
the cell's neighbors, the likelier the better the cell's velocity points at it,
and for a small share to a neighbor by how alike the two are. The chances of a
cell sum to 1. It is CellRank's velocity kernel, connectivity kernel and fate
probabilities (Lange et al. 2022).

**What it needs.** Spliced and unspliced counts, as {ref}`RNA velocity
<compute-velocity>` does, and the **Terminal states**: the field that holds
your cell types and two or more of its categories
({ref}`compute-terminal-states`). It computes the velocities itself, so RNA
velocity need not be run first; run it too, to see the arrows and their
confidence.

**Options that matter.**

- **Terminal states**: the finished types of the process. A type cells pass
  through ends every walk that meets it, so leave it out; a finished type left
  out sends its cells to the others.
- Under More options: **Cells a terminal state** (30), how many cells, nearest
  the middle of the category in the latent space of the graph, stand for it;
  **Share of similarity** (0.2), the share of each step that follows likeness
  and not the velocity; and RNA velocity's own **Model**, **Gene selection**,
  **Smallest fit r²**, **Neighbor graph** and counts.

**What it writes.** `obsm['velocity_fate_probabilities']`, one column a terminal
state named by its category: a field each
(`velocity_fate_probabilities[Beta]`), from 0 to 1, to color and filter by. A
cell from which no terminal state can be reached along the graph has no value.

**Reading its numbers.** Color by one fate, then by another: a cell with 0.5 in
two is undecided between them. The details' **Fates by group** sums them up by
type. The notes say when a fate is weak evidence: few genes follow the model,
few molecules are unspliced, or a terminal state stands on fewer than 10 cells.

```{important}
A fate is what the velocities say, not a lineage that was traced. A few genes
that change late, or a type whose unspliced counts are few, can send cells the
wrong way. Hold it against what is known of the process, and against
Palantir's fates ({ref}`compute-palantir`), which come from the order of the
cells and not from their velocity.
```

**How it differs from CellRank, and why.**

- *The terminal states are named, not found.* CellRank can search for them
  (its macrostates); the search asks for choices of its own, and the types a
  process ends in are mostly known.
- *The velocities are Cellucid's own*, which differ from scVelo's where
  {ref}`RNA velocity <compute-velocity>` says.
- *A cell that reaches no terminal state has no fate*, where CellRank refuses
  the whole run.
- *The same result in every browser and on any number of cores.*

**Checked against.** CellRank 2.3.3 on every fifth cell of Pancreas, with
Alpha, Beta, Delta and Epsilon named: every fate agrees to 0.00001.

**Cite.** Lange et al. (2022) for the fates of a velocity, and what
{ref}`RNA velocity <compute-velocity>` cites for the velocities; the full
references are in the {ref}`method reference
<compute-reference-velocity-fates>`.

(compute-score-genes)=
## Gene score

**What it computes.** Each cell's score for one gene list, as a numeric
field to color and filter by: scanpy's **module score** (`tl.score_genes`:
the mean of the list's genes less the mean of control genes drawn from the
same expression bins, so a cell is not scored high only for expressing
everything highly), or the list's **mean**, **median**, **mean z-score** (each
gene z-scored over the cells first, so one highly expressed gene does not
outweigh the rest) or **UCell** score (where the list's genes rank among every
gene of the cell, between 0 and 1). The Gene signature analysis scores its sets
with this method ({doc}`07_analysis_mode_gene_signature`).

**Options that matter.**

- **Gene list**: the genes scored, as one named set, typed, pasted, imported
  from a file, taken from the library of published sets
  ([Gene sets](07_analysis_mode_gene_signature.md#gene-sets)), a Marker genes
  result or a notebook, or a built-in list. Its genes are matched to the gene names of the matrix read, ignoring
  case where exactly one name matches, and an Ensembl accession of another
  version finds its gene; the genes the matrix lacks are left out and listed.
  A list is of the modality whose matrix is read: a list of proteins alone is
  refused, with the matrix to choose ({ref}`features-in-analyses`).
  Until a list holds a gene the row says `Needs a gene list`.
- **Score**: the flavor (Module score first).
- Under More options: the module score's **Control genes** (50 a bin) and
  **Expression bins** (25); UCell's **Max rank** (1,500: past it a gene counts
  as unexpressed); the **Values** scored (Automatic: counts
  normalized to the Expression values target and log1p taken, whatever is
  shown, and any other matrix as stored; or stored, normalized, log1p,
  normalized · log1p; UCell always reads them as stored, since neither step
  changes a rank); the **Matrix** (Automatic: the mapped one) and
  the **Seed** of the controls.

**What it writes.** `obs['<name>']`, the score of each cell in single
precision, under the list's name made portable (scanpy's `score` for a list
with no name), and `uns['<name>']`, its record: the parameters (of a published
set its collection and version), the list's name, the genes scored, the control genes, the genes the matrix lacks and
the genes left out of a mean z-score for being the same in every cell, each
by name. A module score and a mean z-score open in a diverging color map with
0 in its middle: below its control genes (or below the average cell) blue,
above red. A mean, a median and a UCell score have no such 0 and open in
Viridis.

**Reading its numbers.** *Genes scored*, *genes not in the matrix*, the
module score's *control genes*, the mean z-score's *constant genes left out*,
and *cells with no score* (a cell with no finite value of a gene scored). Its
plot is the **Score of each cell**. A module score that finds no control gene
in the bins of its genes is the list's mean, and its note says so.

**How it differs from scanpy, NumPy and UCell, and why.**

- *The controls are drawn by Cellucid's own seeded stream*, not numpy's:
  they are scanpy's where every bin a gene of the list falls in holds at most
  the control size, and within scanpy's spread across seeds where a bin holds
  more. On Pancreas, with every gene of a list's bins a control, the score is
  scanpy's within 3.4·10⁻⁷; at 50 controls it lies within scanpy's own spread
  between seeds.
- *A module score with no control* keeps the list's mean, where scanpy
  refuses.
- *Single precision*: the score is written as float32; scanpy writes
  float64.
- *Names matched ignoring case*, and a symbol renamed since a list Cellucid
  ships was written (MLF1IP) finds its current name (CENPU); scanpy matches
  names exactly. *Automatic values* of a matrix of counts are
  normalized and log1p taken; scanpy reads the matrix as stored, whatever it
  holds.
- *The mean, median, mean z-score and UCell* are the Gene signature
  analysis's flavors, which scanpy has not; they are NumPy's `nanmean` and
  `nanmedian` and UCell's score.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, a module score of 100 genes takes about 2.3 s, UCell about 2.9 s, and the mean, median and mean z-score about 0.15 s ({ref}`compute-full-size`).

**Cite.** Satija et al. (2015) for the module score, Andreatta & Carmona
(2021) for UCell; the full references are in the
{ref}`method reference <compute-reference-score-genes>`.

(compute-score-genes-cell-cycle)=
## Cell cycle

**What it computes.** Each cell's S phase and G2/M phase scores, two module
scores of the genes of each phase, and its phase: `G1` where both scores are
below 0, else the phase of the larger score, as scanpy's
`tl.score_genes_cell_cycle` calls it. By default the lists are Tirosh et al.'s
(2016) 43 S phase and 54 G2/M phase genes, in human symbols: a dataset of
mouse genes finds them by case, and the three symbols renamed since (MLF1IP,
FAM64A, HN1) find their current names. The gene set editor offers the two
lists as built-in sets.

**Options that matter.**

- Under More options: **S phase genes** and **G2/M phase genes** (Automatic:
  Tirosh et al.'s lists, drawn in the form; editing one makes a list of your
  own), **Expression bins** (25), the **Values**, the **Matrix** and the
  **Seed**, as for a gene score. Each score draws as many controls a bin as
  the shorter list has genes, as scanpy does.

**What it writes.** `obs['S_score']`, `obs['G2M_score']` (single precision)
and `obs['phase']` (categories `G1`, `G2M`, `S`), as scanpy does;
`obs['phase_agreement']`, which scanpy has no column for, the share of ten
draws of the control genes that give the cell this phase, from 0.1 to 1; and
`uns['cell_cycle']`, its record: the parameters and, of each list, the genes
scored, the control genes and the genes the matrix lacks. The five keys move
together: a second run kept beside the first writes `S_score_2`,
`G2M_score_2`, `phase_2`, `phase_agreement_2` and `cell_cycle_2`. The two scores open in a diverging color map with 0 in its
middle: below the control genes blue, above red.

**Reading its numbers.** The genes of each phase scored, the genes not in the
matrix, the controls a bin and of each score, and the cells in *G1*, *S* and
*G2M*, with the fewest and the most cells a draw puts in *S* and in *G2M*, and
the cells that get another phase from another draw; *cells with no phase* have
no score. Its plot is the **S and G2/M
scores of each cell**.

**How far to trust a phase.** The control genes the seed draws move every
cell's score together, so a cell with scores near 0 can change phase with the
seed: of 11,769 blood cells, few of them dividing (10x's pbmc10k), 13 seeds
called 469 to 1,330 G2M; scanpy's, over 20 seeds, call 472 to 1,204. There a
cell whose larger score was above 0.05 kept one phase through twelve seeds in
97% of cases, one within 0.01 of a border in 1%. On Pancreas, where a third of
the cells are in S or G2M, scanpy's 20 seeds call 303 to 332 of 3,696 G2M.
So the controls are drawn ten times in the one run, by its seed and the nine
after it: the scores and the phase are the seed's own, and `phase_agreement`
says how many of the ten give the cell that phase. Before you count or compare
cycling cells, look at the range of cells in S and in G2M over the draws, and
color or filter by `phase_agreement` to keep the cells whose phase is sure.

**A dataset that holds too few of the genes.** A run where either list has no
gene in the matrix is refused, naming the genes found of each: an atlas
stored with a few thousand selected genes often holds almost none of them
(the Suo sample holds none of the 43 S phase genes and two of the G2/M
genes). Give lists of genes the matrix holds, or score a matrix of every gene.

**How it differs from scanpy, and why.**

- *The controls are drawn by Cellucid's own seeded stream*, as for a gene
  score, so a phase may differ from scanpy's in a cell whose scores are near
  0 or near each other. On Pancreas the phases agree with scanpy's on 97.1% of
  cells on average over 20 of its seeds, where scanpy's seeds agree with each
  other on at least 96.7%.
- *A list with no gene in the matrix is refused*, naming the genes found;
  scanpy fails on an empty list. *A score with no control* keeps the list's
  mean.
- *Single precision*: the scores are written and compared as float32;
  scanpy writes and compares float64. *A cell with no score has no phase*;
  scanpy calls it S.
- *Names matched ignoring case, renamed symbols found*; *Automatic values* of
  a matrix of counts are normalized and log1p taken, as for a gene score.
- The result is the same in every browser and on any number of cores.

**Cite.** Tirosh et al. (2016) for the lists, Satija et al. (2015) for the
scores; the full references are in the
{ref}`method reference <compute-reference-score-genes-cell-cycle>`.

(compute-ulm)=
## Activity

**What it computes.** How active each pathway or transcription factor is in
each cell, read from the genes it acts on rather than from its own gene. A
**network** names, for each source (a pathway or a factor), its target genes
and how strongly each goes up or down with it. For each cell a line is fitted
to its genes, their expression against the source's weights, and the score is
the line's t statistic: decoupler's `mt.ulm`, the univariate linear model.
Every source becomes a field to color and filter by. To ask instead which
pathways or factors differ between groups, run {doc}`21_analysis_mode_enrichment`
with the method **Activity** on a Marker genes or Differential expression result.

**Options that matter.**

- **Network**: from the library, **PROGENy** (14 signalling pathways) or
  **CollecTRI** (over a thousand transcription factors), each for human and for
  mouse, or a table of your own with the columns `source`, `target` and
  `weight` ({doc}`20_gene_set_library`). Automatic is PROGENy of the data's
  organism. The line under it says how many sources it has, its license and
  its size; a network not read before is downloaded once, and the line before
  Run says so.
- Under More options: **Min targets** (5: a source with fewer of its genes
  among those the cells express is left out); **Genes per pathway** (PROGENy
  only: All, every gene with an adjusted p-value under 0.05, or the first so
  many of each pathway); the **Values** scored (Automatic: a matrix of counts
  normalized and log1p taken, any other as stored); the **Matrix**; and
  **Adjusted p-values** (off), which writes a second table of the same size.

**What it writes.** `obsm['<network>_ulm']` (`progeny_ulm`,
`collectri_ulm`), one single-precision column a source, named by it;
`uns['<network>_ulm']`, its record: the network with its version, license and
citation, each source's targets found, and the network's genes the data
lacks, by name; and with Adjusted p-values `obsm['<network>_ulm_padj']`.

**Coloring by a pathway or a factor.** With *Show when done* the view is
colored by the first source. Open the result under **Computed**: **Color by**
lists every one, and typing finds one as it finds a gene. Choosing *None*
clears it, and Undo takes a choice back. The fields are also in the field
selector, as `progeny_ulm[TNFa]`.

**Reading its numbers.** A score **above 0** means the cell expresses the
source's targets as an active source would have them (those with a positive
weight high, those with a negative weight low); **below 0** the opposite;
**near 0** neither. The view says the same: a score opens in a diverging color
map with 0 in its middle, below it blue, above it red. Compare one source
across cells and groups. Do not rank
sources by their scores within a cell: one with many targets reaches larger
values.

*Pathways or factors* counts the sources scored, *Genes expressed* the
genes a cell read has a value of (the *n* of the model), *Of them in the data*
the network's genes found, and *Cells with no score* the cells with the same
value at every gene.

The model takes the genes as independent, and the targets of a factor move
together, so its **p-values are far too small** to be read as evidence. Cells of
one sample are no replicates either: to say that a factor differs between
conditions, compare samples, not cells.

**A dataset that holds too few of the genes.** A network's genes are found by
name, by Ensembl id, by an earlier name, or ignoring case. When less than
half are in the data the line before the run and the result say so, and its record lists the others: an
atlas stored with a few thousand selected genes leaves few targets to score
by. When no source has Min targets of them, the run is refused.

**How long it takes.** Almost all of it is reading: every gene the cells
express counts in the model. On immune cells of the Suo atlas, 31,867 genes of
raw counts stored by genes, in Chromium on 8 CPUs of a server (AMD EPYC 9745):

| Cells | PROGENy (14 pathways) | CollecTRI (about 800 factors) |
|---|---|---|
| 10,000 | 3 s, 0.3 GB | 4 s, 0.3 GB |
| 100,000 | 23 s, 0.3 GB | 27 s, 1.3 GB |
| 1,000,000 | 5 min, 0.5 GB | 15 min, 5.5 GB |

Stored by cells, 10,000 cells take 1 to 1.5 s.

**How it differs from decoupler, and why.**

- *Named by the network*, so PROGENy's and CollecTRI's scores stay side by
  side; decoupler always writes `score_ulm`. *The adjusted p-values are
  written on request*; decoupler always writes them.
- *Automatic values* of a matrix of counts are normalized and log1p taken;
  decoupler reads the matrix as stored, whatever it holds.
- *A gene counts when a cell read has a value of it other than 0*; decoupler
  counts a gene with any stored value, a stored 0 too.
- *Genes found by more than their exact name*, and none by a name two genes of the
  data have ({ref}`gene-names-shared`), where decoupler takes the first. Two genes of the network that
  are one gene of the data (its name now and an earlier one) count once, with
  the weight of the one named as the data names it, else of the first in the
  file.
- *The network is a version of Cellucid's library*, which the result names;
  decoupler's loaders download the newest.
- *A cell with the same value at every gene has no score.*
- *A source is named as a store can name a column* (`A/B` as `A_B`).
- On the same values, network and genes the scores are decoupler's, rounded to
  single precision. The result is the same in every browser and on any number
  of cores.

**Cite.** Badia-i-Mompel et al. (2022) for the model, and the network's own
paper, which the result's citations name with its license; the full
references are in the {ref}`method reference <compute-reference-ulm>`.

(compute-copy-number)=
## Copy number

**What it computes.** Which cells are a tumor's, and which changes of its
chromosomes they carry, read from expression. Where a cell has a third copy of
a chromosome arm, the genes on it are expressed a little more, all of them;
where it has lost one, a little less. No single gene shows that. The mean of a
hundred neighboring genes does, once each is compared with normal cells of the
same sample. This is inferCNV's approach, computed as infercnvpy's
`tl.infercnv` does. You name the cells that are surely normal, and every cell
gets

- a **score**, how far it is from the normal cells along the whole genome;
- its mean on each **chromosome arm**: above 0 gained, below 0 lost;
- a **latent space** of its copy number, to find a tumor's clones in.

**It is an inference, not a measurement of DNA, and not a diagnosis.** Hold what
it says against the histology, a DNA assay or the known changes of the tumor.

**Options that matter.**

- **Normal cells** (nothing chosen, and the row says `Needs normal cells`): the
  field of the cell types, and those of its types that are surely normal: T
  cells, macrophages, fibroblasts, endothelial cells. Take two types or more.
  What only one normal type expresses then counts as within the normal range,
  not as a loss in every other cell. Take types with cells of every batch. Tumor
  cells among them hide the tumor's own changes, so leave out a type you doubt.
- **Rows**: the categorical field whose categories' means are kept for every
  window (Automatic: the cell types, else a clustering). A tumor's changes are
  its patient's own: with several patients, take a field that holds the type and
  the donor together, else the patients' changes average out.
- Under More options: **Gene positions** (Automatic: Ensembl's, human GRCh38 or
  mouse GRCm39 by the data's genes, {doc}`20_gene_set_library`; or a table of
  your own with the columns `gene`, `chromosome`, `start` and `end`, or
  inferCNV's gene order file, for any other organism); **Chromosomes X and Y**
  (off, for they differ between people of different sex); **Window** (100 genes)
  and **Step** (10); **Least mean expression** (0: every gene with a position);
  **Strongest change** (3: one gene counts no more than this); **Quiet band**
  (1.5 standard deviations of the normal cells, within which a window is taken as
  noise and becomes 0); **Components** (30); the **Values** (Automatic: a matrix
  of counts normalized and log1p taken, any other as stored) and the **Matrix**.

**What it writes.**

| Element | What it holds |
|---|---|
| `obs['cnv_score']` | each cell's mean distance from normal over the windows, 0 for a cell within the quiet band everywhere |
| `obsm['cnv_arms']` | a column a chromosome arm (`1p`, `1q`, …), the mean of the cell's windows there; a field each, `cnv_arms[7p]` |
| `obsm['X_cnv_pca']` | the components of the windows, a latent space Neighbors can read; never one Automatic takes |
| `uns['cnv']` | a row for each category of Rows and each window: `group`, `chromosome`, `arm`, `start`, `end`, `genes`, `mean` |
| `uns['cnv_params']` | the options, the normal types' field, the positions with their version, license and the genes with none, and the quiet band |

The windows of every single cell are not kept: they would take many times the
matrix's own size.

**Finding the clones.** Press **Cluster by copy number**, under the plot of the
{doc}`Genome heatmap <24_analysis_mode_genome_heatmap>` or in **Use** of the result
under **Compute → Computed**. It says what it will compute and how long that takes,
then runs three steps on `X_cnv_pca`: Neighbors (`neighbors_cnv`), Leiden
(`leiden_cnv`) and UMAP (`X_umap_cnv`), each at its defaults and undone together.
The clusters and layouts you had stay. **Show** then colors the new layout by the
clusters and draws the genome by them. A tumor's cluster departs from normal on
several arms; one that departs on a single arm and holds cells of every type is
noise. Name the clusters in the legend as you name any others
({doc}`../d_fields_coloring_legends/index`). For finer or coarser clusters run
Leiden again on `neighbors_cnv_connectivities`.

**Look at it** in Analysis → **Genome heatmap** ({doc}`24_analysis_mode_genome_heatmap`):
the groups' gains and losses along the genome. Press a square to color the cells
by its arm.

**Reading its numbers.**

- **Look at the arms before the score.** A whole arm, gained or lost alike in
  most cells of one patient's tumor, is copy number. Scattered narrow changes,
  different in every cell, are noise or a program of the cell type.
- **A high score alone is no tumor.** A normal type whose own genes lie close
  together can score high: ciliated cells (cilia genes), plasma cells
  (immunoglobulins on 2p, 14q and 22q), cells that present antigen (HLA on 6p).
  In the lung tumors below, ciliated cells score nearly as high as the tumor.
- **The score follows the depth of the data.** With few counts a cell, the
  noise of a normal cell is as large as a tumor's changes, and the groups' means
  tell what the cells' scores cannot. Compare scores within one dataset only.
- **A tumor with a normal genome does not show**, nor does one whose normal
  cells were not captured.

*Windows* counts them, *Genes read along the genome* those with a position on
the chromosomes read, *Genes with a position* all that were found, and *Normal
cells* the cells of the types you named. A chromosome of fewer genes than
Window is one window; where every chromosome is (a targeted panel), the result
says so.

**How well it does.** In a section of a breast tumor whose two clones were
sequenced (43,700 cells of a 10x Atera section, DNA by Wu et al. 2026), the arms
of each clone's epithelial cells follow the DNA's log2 ratios with a correlation
of 0.76 and 0.69 at the defaults and of 0.80 and 0.75 with Quiet band left
blank, over 38 arms. Clustered by copy number, one cluster was one clone's alone
(494 of its 502 cells in sequenced regions); the tumor's others held cells of
both. In the lung tumors of Maynard et al. (2020), epithelial cells score 0.082
on average, T cells 0.014 to 0.018, macrophages 0.025, and ciliated cells 0.065.

**How long it takes.** In Chromium on 8 CPUs of a server (AMD EPYC 9745), 18,028
genes stored by genes (the first row: 55,556 genes, stored by cells):

| Cells | At the defaults | With Quiet band left blank |
|---|---|---|
| 3,000 | 6 s, 2.6 GB | 8 s, 1.6 GB |
| 43,700 | 10 s, 1.1 GB | 14 s, 1.1 GB |
| 100,000 | 16 s, 2 GB | 29 s, 1.4 GB |
| 1,000,000 | 6 min, 6.9 GB | 7 min, 6.9 GB |

The memory is the most a run may take. With less of it a run reads the matrix
more often and takes longer; its numbers are the same.

**How it differs from infercnvpy, and why.**

- *The same numbers.* On the lung tumors every score is infercnvpy's within
  1 part in 10 million, and every arm and group mean; on the breast section too, but for a
  window here and there that lies on the edge of the quiet band.
- *The score is each cell's own*; infercnvpy's `tl.cnv_score` is the mean of it
  over a cluster.
- *The windows of every cell are not written.*
- *Genes find their positions* by name, by Ensembl id or by an earlier name in
  the library's file; infercnvpy reads them of `var`, where you put them first.
- *Genes that start at one base stay in the matrix's order*, which infercnvpy
  leaves open.
- *Automatic values* of a matrix of counts are normalized and log1p taken;
  infercnvpy reads the matrix as stored. *Values below 0 are refused*: the 0 of
  scaled data is a gene's average, not its absence.
- *No hidden Markov model and no call* of a gain, a loss or a malignant cell, as
  inferCNV's R package and others make.
- The result is the same in every browser and on any number of cores.

**Cite.** Patel et al. (2014) and Tirosh et al. (2016) for the approach,
infercnvpy by its address, and Ensembl for the positions, which the result
names; the full references are in the
{ref}`method reference <compute-reference-copy-number>`.
(compute-gene-programs)=
## Gene programs

**What it computes.** Which genes move together, and in which cells. A
**program** is a set of genes with an amount each; every cell is taken as a sum
of a few of them, and gets the share of its expression that comes from each. A
cell can use several at once. So beside the programs that tell the cell types
apart you see what clusters cannot show: the cell cycle, a response to
interferon or to stress, running through several types. The programs are found
from the data alone, with no gene list. This is cNMF (consensus non-negative
matrix factorization): the same factorization is run from many random starts,
and only what most of them agree on is kept.

**Options that matter.**

- **Number of programs** (10). There is no true number, as there is no true
  resolution of a clustering. Too few join programs that differ; too many
  split one, or find some that do not come back. **Numbers of programs**
  takes several in one run (Ladder fills in 6, 8, 10, 12 and 15), each a
  result of its own, with the stability and the error of each side by side.
- **Learn from** (all cells): how many cells the programs are found in, drawn
  evenly from the samples. Every cell gets its usages either way. On hundreds of
  thousands of cells, 50,000 take a fraction of the time, need less memory and
  find the same programs as often as another random seed does. A program of very
  few cells can go missing. The line before Run prices what you chose.
- **Only the selected genes** (on): the genes the programs are found in, a gene
  selection as for {ref}`PCA <compute-pca>`. Every gene gets a score in the end.
- Under More options: **Restarts** (20); **Outlier cut** (0.5: how unlike
  its nearest neighbors a program of one start may be before it is left out);
  the **Values**; the **Matrix**; **Samples**; and the **Random seed**.

**Which matrix.** Counts, which Automatic takes when the file has them. Programs
add up, so they need values from 0: a scaled matrix is refused. With no counts,
log-normalized values are read as they are; cNMF is meant for counts. The counts
of surface proteins are read as stored: their one normalization, the CLR, takes a
logarithm.

**What it writes.** `obsm['X_cnmf']`, one column a program (`Program 1`, …),
each cell's shares adding to 1; `varm['cnmf_scores']`, each gene's **score** in
each program; and `uns['cnmf']`, the record. A number other than 10 is written
under its own name (`X_cnmf_k8`, `cnmf_k8_scores`), so results at several numbers
stay side by side. The programs are numbered by how much of all expression they
carry, the largest first.

**Reading its numbers.** A gene's **score** says how far above its mean the gene
is where the program is used. The genes with the highest scores name a program
better than those with the largest amounts, which are often the genes every cell
expresses strongly.

**Programs by group**, in the result's details, draws the mean usage of each
program in each category of a field, the cell types first; **By** chooses
another. The line under it names the program that stands out most, with its
genes. Expand it for the table: a row a program, with the category it is
strongest in, its share of all usage, its ten best genes and in how many
restarts it came back.

**What a program is.** Open {doc}`Enrichment <21_analysis_mode_enrichment>`, set
**Of** to **Gene programs** and press **Run**: each program is a column, and the
gene sets its genes gather in tell the cell cycle, a response to interferon or a
pathway from one another.

**A map drawn from the programs.** `X_cnmf` is a latent space like any other:
choose it as **Latent space** in {ref}`Neighbors <compute-neighbors>`, and the UMAP and
the clusters after it place cells by the programs they use.

**Naming a program.** Once you know what a program is, name it: the pencil beside
its number in the result, or Rename in the Numeric fields menu while a view is
colored by it. The name is used everywhere the program is: the menu
(`X_cnmf[Interferon]`), the plots, the table, Enrichment, a saved session and a
saved AnnData, where the column has it in `obsm` and in `varm` both. The name
belongs to those very values: when you compute the programs again and they come
out otherwise, the number is back and a line says so.

**Stability** says how alike the programs of the random starts are: near 1 they
all found the same ones, and it falls when you ask for more than the data holds
firmly. **Error** is the share of the variation the programs leave. It always falls
with more programs, so it does not say when to stop. **Stability by number**,
beside the plot above, draws both for every number of a ladder and says where
the stability falls most: take a number before that.

The result says of each program in how many of the restarts it came back, and
warns of three kinds:

- one that **came back in few restarts**: another seed may not find it;
- one that **follows the molecules a cell holds**: how deeply a cell was
  measured, more than what it does;
- one that **lies in one sample alone**: a batch, or a biology only that sample
  has. Programs are not corrected for batches.

A program is a description, not a mechanism: genes that move together need not
act on each other. To say that a program differs between conditions, compare
samples, not cells.

**When it is refused.** When fewer programs of the restarts agree than you asked
for, no result is written, and the message says how many did: ask for fewer
programs, for more restarts, or raise Outlier cut. More programs than there are
genes or cells with values are refused before anything is read.

**How long it takes.** Nearly all of it is the factorization, which grows with
the cells, the restarts and the number of programs. On a computer with 8 cores,
10 programs take a few seconds on 10,000 cells, about 3 minutes on 100,000, 5
minutes on the 560,000 of the largest sample dataset and 40 minutes on a million
cells of 32,000 genes. Learned from 50,000 cells, the last two take about a
minute and a half and 9 minutes. The million is with 2,000 genes, selected
first: the 4,000 a run selects by itself need more memory than a page may use
there, and the line before Run says so. The page stays free all the while, and Cancel
stops a run at once. The line before Run says what most runs take, and its (i)
the most one can: how many rounds the random starts need shows only as they run.
Once it runs, the time left follows the rounds done.

**How it differs from cNMF, and why.**

- *The programs are numbered by the usage that is written*; cNMF numbers them by
  the usage before its last step, so two of nearly the same size can change places.
- *The random starts are other ones for the same seed.* The result differs from
  one of cNMF as two of cNMF's with other seeds differ from each other. On 11,769
  blood cells those find all the same programs every time at 8 programs, in 60 of
  100 pairs at 10 and in 45 at 12, and a run here agrees with one of cNMF as
  often: at 10 and 12 programs those cells hold more than one answer, which is
  what the stability says.
- *The usages are solved exactly*, where cNMF stops an iteration at a tolerance.
- *The genes are the dataset's gene selection*; cNMF picks 2,000 of its own
  unless it is told.
- *It can learn from a sample of the cells*; cNMF reads every cell.
- *A gene with one value in every cell has no score*, where cNMF gives 0, and *a
  cell with no value in the genes read has no usage*.
- *The error is a share*, of the squares of the values the programs were found in;
  cNMF gives the sum.
- The result is the same in every browser and on any number of cores.

**Cite.** Kotliar et al. (2019); the full reference is in the
{ref}`method reference <compute-reference-gene-programs>`.

(compute-liana)=
## Ligand-receptor

**What it computes.** Which ligands and receptors the cell types express
together. For every two cell types (a **source** and a **target**, which may be
the same) and every known pair of a ligand and its receptor, it asks whether the
source expresses the ligand and the target the receptor, how strongly, and how
particular that is to these two types. The answer is a table with a row for each
source, target, ligand and receptor, the strongest first: LIANA's
`mt.rank_aggregate`, which runs the scores of CellPhoneDB, Connectome, NATMI,
SingleCellSignalR and iTALK (LIANA's log fold change) and joins them into two
ranks.

**It is not evidence that the cells signal to each other.** It reads the RNA of
two partners, not their proteins, their distance or what happened after they met.
Use it to choose what to look at next.

**Options that matter.**

- **Cell types**: the field whose categories send and receive. Left to Automatic,
  a field named as cell types are, else a clustering. Fine clusters of one type
  split its cells, so the pairs between types get weaker: choose the level you
  want to talk about.
- **Interactions**: the list of pairs, from the library
  ({doc}`20_gene_set_library`). **LIANA consensus** joins five curated lists, one
  for human and one for mouse; **CellPhoneDB** is its own list, with more
  complexes. Or a table of your own with the columns `ligand` and `receptor`, a
  complex written as its genes with `_` between them (`ITGA4_ITGB1`). Automatic
  is LIANA consensus of the data's organism. A list of human genes on mouse data,
  or the reverse, is read by one-to-one orthologs, and the result says how many
  genes were found that way.
- Under More options: **Least share** (0.05: every gene of a pair must be seen in
  that share of its type's cells, or the pair has no row); **Min cells** (5: a
  smaller type is left out, since its means would rest on a few cells);
  **Shuffles** (1,000) and **Seed**; the **Values** (Automatic: a matrix of counts
  normalized and log1p taken, any other as stored) and the **Matrix**.

**What it writes.** `uns['liana_res']`, a data frame with LIANA's own columns, so
LIANA's plots draw it from a saved AnnData (`li.pl.dotplot(adata, …)`), and
`uns['liana_res_params']`, the parameters and the list with its version, license,
citation and the genes the data lacks, by name.

| Column | What it says | Strongest |
|---|---|---|
| `source`, `target` | the type that expresses the ligand, and the one that expresses the receptor | |
| `ligand_complex`, `receptor_complex` | the pair, a complex as its genes with `_` between them | |
| `ligand`, `receptor` | of each, the gene with the lowest mean in its type: the part that limits the complex | |
| `ligand_means`, `receptor_means` | the mean of that gene over the type's cells | |
| `ligand_props`, `receptor_props` | the share of the type's cells that express it | |
| `lr_means` | the mean of the two means (CellPhoneDB) | highest |
| `expr_prod` | their product (Connectome, NATMI) | highest |
| `lrscore` | the root of the product, held against the mean of the whole matrix (SingleCellSignalR) | highest |
| `cellphone_pvals` | the share of the shuffles whose mean is as high (CellPhoneDB) | lowest |
| `scaled_weight` | the mean of the two z-scores (Connectome) | highest |
| `lr_logfc` | the mean of the two log2 fold changes against the other cells | highest |
| `spec_weight` | each mean as a share of its sum over the types, the two multiplied (NATMI) | highest |
| `magnitude_rank` | the first three scores joined: **how strongly** the pair is expressed | lowest |
| `specificity_rank` | the other four joined: **how particular** it is to the two types | lowest |

**Reading its numbers.** Read the two ranks together. A pair with a low
`magnitude_rank` alone is expressed strongly, perhaps by every type; one with a
low `specificity_rank` alone is particular to the two types, perhaps at a low
level. Both low is what stands out. The ranks are of this table: a rank says where
a pair stands among its rows, so do not compare its value between two runs with
other types, another list or other cells.

`cellphone_pvals` deals the cell types out over the cells 1,000 times: a small
value says that the pair's mean belongs to these two types and not to any cells.
It is **no test across donors**: more cells make it smaller, and cells of one
donor are no replicates. Shuffling 1,000 times tells 0.001 from 0; more shuffles
take longer in proportion.

**Look at it** in Analysis → **Communication** ({doc}`22_analysis_mode_communication`):
how many interactions each two cell types have, the strongest of them, and two
results side by side. **Show** on the result, under Computed, opens it there.

*Interactions* counts the rows, *Cell types* and *Cell types left out* the types
with and without Min cells, *Of them in the data* the pairs of the list whose
genes are all in the matrix. *Cells* counts those of the types taken.

**When few pairs come out.** A pair needs all its genes. A matrix cut to a few
thousand selected genes holds few of a list's: the line before the run and the
result say when less than half were found. Choose a matrix with every gene (`raw`, a layer) where the file
has one. When no pair has both its partners in the data, or no pair is seen in
enough of the cells, the run is refused and says which.

**Values below 0 are refused.** In scaled data a gene's zero is its average and
not its absence, so neither a share of cells nor a mean says what this method
asks: choose the counts or the logged values.

**How it differs from LIANA, and why.**

- *The same numbers.* On 10,000 PBMCs with LIANA's own list, the 12,993 rows are
  LIANA's, the means and scores within 4 parts in a million, the ranks within 0.2 %,
  and the p equal in 99.98 % of the rows, the others one shuffle apart. LIANA sums in
  single precision and Cellucid in double, which is the whole of the difference.
- *Rows of one magnitude rank have an order*: source, target, pair. LIANA leaves
  them in any.
- *Genes are found by more than their exact name*, those of the other
  organism by their orthologs in the same run, and none by a name two genes of the
  data have ({ref}`gene-names-shared`), where LIANA takes the first. Two pairs of the list that are the
  same genes of the data count once.
- *Automatic values* of a matrix of counts are normalized and log1p taken; LIANA
  reads the matrix as stored, whatever it holds.
- *A cell of no cell type is left out*; LIANA refuses the data.
- *The list is a version of Cellucid's library*, which the result names.
- *The parameters and the list are kept beside the table* (`liana_res_params`).
- The result is the same in every browser and on any number of cores.

**Cite.** Dimitrov et al. (2024, 2022) for LIANA, Efremova et al. (2020) for the
shuffles, Kolde et al. (2012) for the joined ranks, and the list's own paper, which
the result names with its license; the full references are in the
{ref}`method reference <compute-reference-liana>`.

(compute-hashtags)=
## Hashtag samples

**What it computes.** Which sample each cell is of, where every sample was
stained with a hashtag antibody of its own and all were run together (cell
hashing), as Seurat's `HTODemux` (Stoeckius et al. 2018). Each hashtag has a
cutoff, found from the cells that do not carry it. A cell above one cutoff is
of that sample (a **singlet**), above two or more a **doublet**, above none
**negative**.

**To tell the samples apart:**

1. Open a dataset that holds the counts of the hashtags: a 10x `.h5` with
   antibody capture or multiplexing capture, a MuData, a Seurat object with an
   `HTO` assay, or an AnnData with a table `hto` in `obsm`
   ({doc}`../b_data_loading/19_multimodal_mudata`).
2. In **Compute › Quality**, choose **Hashtag samples** and press **Run**.
   The cells are colored by their sample.
3. In the legend, hide **Doublet** and **Negative**. The filter keeps them out
   of what you do next.
4. Run {ref}`Doublets <compute-scrublet>` too. Two cells of one sample carry one
   hashtag, so hashtags never show them.

**Options that matter.**

- **Hashtags** (`tags`): left blank, every feature of a modality of hashtags,
  but for a counting tool's own rows (`unmapped`); in a panel that holds other
  antibodies too, those named as one (`Hashtag_1`, `HTO_A0251`, `CMO301`). Name
  them yourself, apart by commas, where they are called otherwise. **Name only
  the hashtags that were used**: one no cell carries gets a cutoff of a few
  counts, and makes doublets.
- Under More options: **Cutoff quantile** (0.99, Seurat's `positive.quantile`):
  higher calls fewer doublets and more cells negative. **Matrix**: Automatic is
  the hashtags' counts, whichever modality the data mapping shows.

**Reading its numbers.** The result says how many cells are singlets, doublets
and negative, and draws the singlets of each hashtag; the plot's table (its
CSV) has each hashtag's cutoff too. With eight samples in equal parts, seven
doublets in eight are of two samples; the eighth is of one and counts as a
singlet. The result warns where a hashtag marks hardly any cell, and where
fewer than half of the cells carry one hashtag. Then look at two hashtags
against each other with {ref}`Two values as axes <compute-value-axes>`:
well-stained cells lie along the two axes, doublets between them, negative
cells at the corner.

**What it writes**, all in the modality that holds the hashtags and under
Seurat's names. `obs['hash.ID']`, each cell's hashtag, `Doublet` or `Negative`;
`obs['HTO_classification']`, the same with a doublet's two hashtags
(`Hashtag_1_Hashtag_3`); `obs['HTO_classification.global']`, `Singlet`,
`Doublet` or `Negative`; `obs['HTO_margin']`, how far the highest hashtag of a
cell is above its second, as centered log ratios; and `uns['hashtags']`, each
hashtag's cutoff, its background and its singlets. In a file with one table of
cells for every modality (an AnnData, a Seurat object) the columns end in the
modality's name: `hash.ID_hto`.

**Refusals, and what to do.** *No hashtags by name*: the panel has none that is
named as one, so name them in **Hashtags**. *One hashtag only*: samples are told
apart by two or more. *Needs counts*: choose the counts in **Matrix**.

**How it differs from Seurat, and why.** On the eight donors of Stoeckius et al.
(20,728 cells), every cutoff and every cell's call is `HTODemux`'s with
`kfunc = "kmeans"`. On their mix of four cell lines (8,533 cells, 12 hashtags with
few counts), 99.8% of the calls are.

- *The cells are grouped by k-means that starts from each cell's highest
  hashtag*, so the result is the same at every run. Seurat's `kmeans` starts a hundred
  times at random. Its default, `clara`, groups a sample of the cells: its calls
  agree with ours on 99.5% and 95.9% of those cells, about as they do with
  Seurat's own `kmeans`.
- *A cell with no count of any hashtag is negative*, and a hashtag with no count
  is carried by no cell. Seurat stops on both.
- `HTO_maxID` and `HTO_secondID` are not written.
- The result is the same in every browser and on any number of cores.

**How long it takes.** 100,000 cells with 8 hashtags take under a second in
Chromium on a server with 16 processors, 1,000,000 about 1.5. `HTODemux` with
the normalization it needs takes 8 and 84 seconds on the same cells, on one
thread; with `kfunc = "kmeans"`, whose calls on the 100,000 are ours to the
cell, 20 seconds and 3 and a half minutes. Before a run the time is said as the
most it can be ("up to 1 s"): how many rounds the grouping takes is known only
at its end.

From Python or R, `viewer.compute_hashtags()` and `cellucid_compute_hashtags()`
run the same.

**Cite.** Stoeckius et al. (2018); the full reference is in the
{ref}`method reference <compute-reference-hashtags>`.

(compute-decontx)=
## Ambient RNA

**What it computes.** How much of each cell is RNA that is not its own. When
cells are lysed or leak, their RNA floats in the suspension and every droplet
takes some of it in: the *ambient RNA*, or soup. DecontX (Yang et al. 2020, the
R package decontX) takes the counts of a cell as a mixture of two profiles, its
own cluster's and the ambient one of its sample, and finds the share of each
that explains the cell best. The ambient profile is read from the sample's
**raw droplets** where they are there: the droplets that caught no cell hold
nothing but soup. Without them, the ambient profile of a cluster is what the
sample's other clusters express. **Each sample is judged on its own, never
pooled**: each capture has a soup of its own.

Run it on counts, once the cells have clusters. Then color by
`decontX_contamination`: cells that are mostly soup are candidates to leave
out, and the genes the soup is made of are the markers to distrust where they
show a little in every cell.

**Options that matter.**

- **Sample field**: the field that says which sample each cell was captured
  in. It is never guessed: until a field is chosen, or **One sample** (every
  cell of one capture), the row says `Needs a sample field` and Run is off.
- **Clusters**: the cells' clusters or types; Automatic takes a clustering by
  its name. A coarse clustering is safer than a fine one: two clusters of one
  cell type look like each other's soup, so what they share is taken for
  ambient RNA. With none in the dataset, run Leiden first.
- **Raw droplets**: the matrix of every droplet of the run, before Cell Ranger
  chose the cells. **From the raw file**, the choice where the folder you opened
  holds it or you opened some of the raw droplets themselves, reads it by
  itself; **Open raw droplets…** takes yours ({ref}`below <compute-decontx-droplets>`); **None** tells
  the soup from the clusters alone.
- Under More options: **Most rounds** (500), **Stop at** (0.001: a sample is
  done once no cell's share moves by this much), and the **Matrix** (Automatic:
  the counts).

**What it writes.** `obs['decontX_contamination']`, the share of each cell's
molecules that are ambient, from 0 to 1, and `obs['decontX_clusters']`, the
clusters it was told by (`sample-cluster` where two samples have a cluster of
one name), both as decontX names them; `varm['decontX_ambient']`, the share of
each sample's ambient RNA that is each gene's; `varm['decontX_ratio']`, what a
gene's counts are corrected by in each cluster; `layers['decontXcounts']`, the
counts without the soup ({ref}`below <compute-decontx-corrected>`), and
`obs['decontXcounts_total']`, each cell's total of them; and `uns['decontX']`, how it was
run and each sample's numbers: its cells and molecules, those that are ambient,
the median, the prior and the rounds, what its soup was told from and the empty
droplets read.

(compute-decontx-droplets)=
**The raw droplets.** Cell Ranger writes two matrices: the cells
(`filtered_feature_bc_matrix`, the one to open) and every droplet
(`raw_feature_bc_matrix`, hundreds of megabytes, most of it droplets with no
cell), each as one `.h5` file and as a folder of three. The second is what tells
the soup best: use it when you have it.

- Open the folder that holds both (**Open… › Folder…**): `outs/`, or one with the
  two folders of three files, or a GEO sample's `raw` files beside its `filtered`
  ones. The row reads the raw droplets by itself; so it does where you opened
  them alone and chose which hold a cell ({ref}`load-tenx-raw`). From another
  file, a link or a sample dataset, choose them yourself: the `.h5`, the three
  files together, or an `.h5ad` or `.loom` that holds every droplet.
- **Several samples: choose all their raw files at once**, or their common folder
  with **Open a folder of samples…**, which finds every raw matrix in it, one a
  sample.
  Each sample finds its own file by the barcodes of its cells, whatever was put
  before or after them (`S1_AAAC…-1`), so the files need no names. A sample no
  file is of is judged from the clusters, and the result says so. One whose cells
  came from several captures (a donor on two lanes) has several soups: the run
  asks for the field that tells the captures apart.
- The file is read once, on your computer, and sent nowhere: the droplets of 1 to
  100 molecules are added up by gene, and only the sums are kept (a megabyte or
  two, more with surface proteins), with the barcodes of the other droplets. It is a file of your own like
  any other ({ref}`library-own-file-kept`): it goes with a session, and you
  remove it under **Session › Stored**.
- **Not a slide's raw matrix** (Space Ranger's): its rows are spots, and one
  beside the tissue holds RNA that spread from it, not what floats around the
  cells of a droplet run. It is refused, with this reason. Nor a matrix of cells
  alone: of raw droplets, a good part hold 10 molecules or fewer.

(compute-decontx-corrected)=
**The counts without the soup** are a layer, `layers['decontXcounts']`: each
count less the part of it that is ambient, so no longer a whole number.
Everything goes on reading the matrix it read until you choose this one, so you
can look at a marker in both:

1. In the result's menu choose **Use as expression matrix**, or set **Session ›
   Data mapping › Genes › Expression** to `decontXcounts · corrected`.
   Genes are now colored, filtered and highlighted without the soup, and Undo
   brings the counts back.
2. For one analysis alone, leave the mapping and choose it in that analysis's own
   **Expression matrix** (Marker genes, Dot plot, Differential expression, …) or in
   a Compute method's **Matrix**. Its result names the matrix, `· corrected`.

They are counts to everything that takes counts: **Expression values** normalizes
them by their own totals (`obs['decontXcounts_total']`), and Differential expression by donor adds them up in each
sample. **Compare a marker before and after.** Removing soup can remove low
expression that is real, and what is left of a gene is no surer than the clusters
it was told by. No corrected count is 0, only small, so the share of cells that
express a gene (a dot's size, a column of Marker genes) stays as it was: compare the
means, or raise **Expressed above** in Dot plot (try 0.5). Do not correct them again: the run refuses a corrected matrix, and
its row says so when your file holds one already (decontX's, SoupX's or
CellBender's layer, told by its name).

- The count of a gene is `count / (1 + ratio · c / (1 − c))`, with `c` the cell's
  contamination and `ratio` the gene's in the cell's cluster. A cell with no
  estimate keeps its counts as they are.
- The layer is worked out as it is read, so it takes no room of its own and is there
  at once at any size. **Save a copy** and both packages write it in full
  ({doc}`../../python_package/e_jupyter_hooks/11_session_bundles_apply_session_to_anndata`).
- It is made for counts in `X` or a layer. `raw.X` has genes of its own, which a
  layer cannot hold: run Ambient RNA on counts of `X` or a layer to have it.

**Reading its numbers.** *Median contamination*, *cells over 10% ambient* and
their share, with *cells judged* and *cells with no estimate*, *samples judged*
and *left out*, *samples by droplets* (judged with them) and the *empty droplets read*,
*most rounds of a sample* and *samples not settled* (still changing after the most
rounds). A few percent is usual for cells and more for nuclei; what counts is
how the samples and clusters compare. Its plots are **Ambient RNA by group**, a box
a sample or a cluster, and **Genes of the ambient RNA**, the genes with
the largest shares.

A **sample is left out**, and named, where its cells are of one cluster and none
of the raw droplets are its own: there is nothing to tell soup from cells by. A
run in which no sample can be judged is refused with why. A cell with no count, or in no sample or no cluster, has no
estimate, and its counts stay as they are.

**How sure it is.** With the raw droplets the soup is measured, not guessed. Judged from the clusters alone, RNA that a cluster really
shares with the others can be taken for soup, and soup a cluster shares with
its own profile cannot be seen. Compare a marker before and after, and do not
read a small difference between two cells: the estimate is firm for a cluster
or a sample, less so for one cell.

**How it differs from decontX, and why.** decontX's own answer depends a little
on its seed. On a quarter of the PBMC 10k sample (2,642 cells in 20 clusters)
each cell's contamination correlates with the mean of ten seeds at 0.9998 (a
seed's own answer at 0.9997 to 0.9999), the cell farthest off by 0.016 (0.018
to 0.034), and the medians are 2.6% and 2.4% (2.3% to 2.5%). With the raw droplets
it is 0.9999 (0.9997 to 1.0000), 0.018 (0.007 to 0.023), 2.9% and 3.0% (2.8% to
3.1%). It differs where it must:

- *Every cell starts at half its molecules its own*, where decontX draws each
  cell's start by its seed. Its answers for two seeds differ by as much as this
  one does from them, and here there is no seed to set.
- *The prior is brought to its most likely values in every round*, where
  decontX stops its own fit of it a little before.
- *A count is corrected by the cell's contamination*, where decontX takes the
  cell's share after the prior: what is taken out differs by a thousandth of
  itself.
- *A sample of one cluster is left out and named*, and a cell it cannot judge
  has no estimate, where decontX stops.
- *The empty droplets are those of 1 to 100 molecules.* decontX takes every
  droplet of the raw matrix that is no cell of yours, so also those Cell Ranger
  passed over that may hold a broken cell.
- The result is the same in every browser and on any number of cores.

**How long it takes.** The 10,565 cells of the PBMC 10k that pass QC take 2
seconds on eight cores of a server (AMD EPYC 9745) and 8 on one, where decontX
takes 64 and more; Suo's 560,646 cells take 40 seconds in Chrome on 14 of its
cores, and a million cells of the same genes 77. Reading the raw file of the PBMC
10k (6.8 million droplets, 176 MB) takes some 10 seconds more, once. The line says `up to`: how many
rounds a sample needs is known only once they are made, and most need far fewer
than the most.

**Cite.** Yang et al. (2020); the full reference is in the
{ref}`method reference <compute-reference-decontx>`.

(compute-layout-quality)=
## Layout quality

**What it computes.** How faithful a layout of 2 or 3 dimensions (a UMAP, a
t-SNE, a ForceAtlas2) is around each cell: the share of the cell's nearest
cells in the latent space that are also among its as many nearest in the
layout (Kobak & Berens' k-nearest-neighbor preservation, a value a cell). 1 is
a neighborhood kept whole; a low value is a cell whose neighbors the layout
put elsewhere, so what it seems near on the plot is not what it is near. A
2D layout of many cells keeps little of a cell's 14 nearest (at Suo, a 2D
UMAP keeps 2% of them on average, its 3D UMAP 6%): read the value cell
against cell, region against region, and layout against layout.

**Options that matter.**

- **Layout**: the embedding judged, any `obsm` array of 2 or 3 columns, stored
  or computed. Automatic: the one the view in focus shows.
- **Second layout**: **None** (the default) judges the first alone. Name
  another layout to compare the two against the same neighbors; Automatic
  takes the first layout in its other dimension (`X_umap_3d` for `X_umap`,
  found by the key's `_2d` or `_3d`). Where the dataset holds the first layout
  in one dimension only, the row says `Needs a second layout` and Run is off
  until you name one or choose None. A layout compared with itself is
  refused.
- **Neighbors** (15): the nearest cells compared, the cell counted as
  neighbors count it, so 15 compares each cell's 14 nearest others.
- **Split**: also write what the loss is. **Torn** is the share of a cell's
  latent neighbors not even among its three times as many nearest in the
  layout (a neighborhood pulled apart); **crushed** the share of its nearest
  in the layout more than two steps away in the neighbor graph (cells brought
  in from elsewhere).
- Under More options: the **Neighbor graph** and the **Seed**. Its
  nearest cells in the latent space are read from neighbors of its own,
  **computed first** at **Neighbors** (`layout_quality_neighbors`, of the
  mapped latent space) and read again while that stays; a graph named
  instead is read by its distances (one with no distances is refused). The
  seed seeds that search only: the layout's nearest cells are found exactly.

**What it writes.** `obs['<basis>_quality']`, the share of each cell (single
precision), `<basis>` the layout's key without `X_` (`umap_quality` of
`X_umap`, `umap_2d_quality` of `X_umap_2d`); with Split `<basis>_torn` and
`<basis>_crushed`. With a second layout, the same of it
(`<basis2>_quality`, with Split its torn and crushed) and each cell's
difference `<basis>_vs_<basis2>_quality`: the first share less the second,
positive where the first layout keeps more of the cell's neighborhood,
missing where either share is. A cell whose position is not finite has no
share. The share by any field (which cell types a layout keeps, which it
tears) is `compute_result`'s table `by` that field.

**Reading its numbers.** *Cells counted*, *cells with no position*, the
*share of the nearest cells kept* over every cell, with Split the *share torn
away* and the *share crushed in*, and with a second layout the same of it.

**How it differs from scikit-learn, and why.** It is no function of scanpy:
its lines compute the same shares with scikit-learn's nearest neighbors in
the layout and the graph's distances in the latent space, and on Pancreas
every cell's share, torn, crushed and difference equals NumPy's of those
lines, its 2D UMAP against its 3D one. It differs where it must:

- *A layout's nearest cells are found exactly*, a tie of distance to the
  smaller cell; scikit-learn's brute force can order two cells at one
  distance either way, and its distances can differ in the last bit.
- *A cell whose position is not finite* has no share and is in no other
  cell's list; scikit-learn refuses such a layout.
- *Its nearest in the latent space are its graph row's shortest distances*,
  ties to the smaller cell; a row that holds fewer than `n_neighbors − 1`
  compares what it holds. Its own neighbors of a large dataset are found by
  Cellucid's approximate search, as scanpy's are by its own.
- *Two layouts are judged against the same nearest cells*, read once; each
  layout's columns are, byte for byte, what a run of it alone writes.
- *Single precision.*
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, its own neighbors take about 5 s, then the quality of one layout about 0.8 s and two layouts compared (2D against 3D) about 2.7 s ({ref}`compute-full-size`).

**Cite.** Kobak & Berens (2019); the full reference is in the
{ref}`method reference <compute-reference-layout-quality>`.

(compute-label-purity)=
## Label purity

**What it computes.** How cleanly a labeling's categories keep to themselves
in the neighbor graph: for each cell, the weight of its neighbors of its own
category over the weight of its neighbors of any category. 1 is a cell among
its own kind; a low value is a cell on a boundary, or among cells another
category holds, where a label may be wrong or a category not one
population. A neighbor of no category counts in neither weight: an unknown
label is not a different one.

**Options that matter.**

- **Labeling**: the categorical field judged, the file's, a computed one or
  {ref}`your own <compute-own-fields>`. Automatic: a clustering by its
  name (`leiden`, `clusters`, …), else the first categorical field; on a
  dataset with none the select says `Automatic: none found`, the line says
  *Needs a labeling* and Run is off until one is named (or Leiden clusters
  are computed first).
- Under More options: **Boundary under** (0.5), the purity under which a
  cell is counted as on a boundary in the numbers and the table by category
  (the values written do not depend on it), and the **Neighbor graph**
  (Automatic: the mapped one; neighbors are computed first where the
  dataset has none).

**What it writes.** `obs['<labels>_purity']` (`cell_type_purity`), single
precision; a cell of no category, or whose neighbors have none, has no
purity.

**Reading its numbers.** *Cells with a purity*, *cells of a category*,
*cells of a category with no neighbor of one*, the *mean purity* and the
*cells on a boundary*. Its plot, **Purity by category**, is each category's
purity as a box: which categories are clean, which mixed with others.

**How it differs from what it stands for, and why.** No package computes it
as one function; its lines sum the graph's weights by category with NumPy's
`bincount`, and on Pancreas every cell's purity of `clusters` and of
`clusters_coarse` is those lines' bits. The two sums are float64 in the
graph's stored order, the purity float32. The result is the same in every
browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, the purity of `cell_type` takes about 1.5 s ({ref}`compute-full-size`).

**Cite.** Luecken et al. (2022); the full reference is in the
{ref}`method reference <compute-reference-label-purity>`.

(compute-batch-mixing)=
## Batch mixing

**What it computes.** How well the batches mix among each cell's neighbors,
by the local inverse Simpson index (LISI; Korsunsky et al. 2019) as scib
computes it: how many batches a cell's nearest cells hold, each weighed by
how near it is, from 1 where its neighbors are of one batch up to the
batches' count where every batch is there evenly (iLISI). Over a labeling of
cell types the same index says how cleanly the types stay apart, 1 where a
cell's neighbors are of its type (cLISI). Read it after an integration
({ref}`compute-integration`): a high iLISI with a cLISI near 1 is batches mixed
without types blurred. One run measures the space before the integration as
well, so it answers what the integration did.

**Options that matter.**

- **Batch field**: the field whose categories should mix (the sample, the
  donor, the technology). It is never guessed: until one is chosen the row
  says `Needs a batch field` and Run is off. A field of fewer than two
  categories among the cells is refused.
- **Cell types**: a labeling whose cLISI is computed beside. Left to
  Automatic (the select says `Automatic: no cell types`) none is read, and
  the batches' index is computed alone. It cannot be the batch field.
- **Latent space** (`use_rep`): the space whose mixing is measured. Left to
  Automatic it is the one the data mapping names, else the best by name, and
  the select says which: after an integration, see that it names the space you
  mean. The picture shown may be of another. A graph corrected for batches
  ({ref}`BBKNN's <compute-bbknn>`) is no latent space, so the mixing in it is
  not measured here.
- **Compare with** (`compare_to`): a second latent space, measured the same
  way. Left to Automatic it is the space the one measured was corrected from
  (the select says `Automatic: X_pca` of an `X_pca_combat`, an `X_scVI` or an
  `X_pca_harmony` the file stores), and none where that one is not corrected.
  **None** measures the one space. The comparison is of latent spaces: with a
  graph named under **Neighbors** the select is gone and nothing is compared.
- **Perplexity** (30): about how many neighbors each cell's index weighs.
  Each neighbor is weighed by its distance so that the weights hold as much
  as this many even ones, and each cell reads three times as many neighbors
  (scib reads 90 at 30).
- Under More options: **Neighbors**, **Columns used** and the **Seed**. Its
  neighbors are its own, **computed first** (`batch_mixing_neighbors`, three
  times the perplexity and the cell itself: 91 at 30) in the latent space
  named, and read again while they fit. A graph named instead is read as it
  is, but a graph corrected for batches (BBKNN's, made here or stored) is
  refused: it takes neighbors from every batch, so it mixes them by
  construction.

**What it writes.** `obs['<batch>_lisi']` (`sample_lisi`) and, with cell
types, `obs['<labels>_lisi']` (`cell_type_lisi`), each cell's index; of a
space compared with, `<batch>_lisi_before` and `<labels>_lisi_before`. A cell
whose weight is all on one neighbor has −1, scib's mark; a cell with no
neighbor, or none of a category, has none.

**Reading its numbers.** *Cells*, *cells with an index*, *batches among the
cells*, the **median iLISI** and scib's **scaled iLISI** (0 to 1: `(median −
1)/(batches − 1)`), and with cell types the *cell types among the cells*,
the **median cLISI** and scib's **scaled cLISI** (`(types − median)/(types −
1)`, 1 where the types stay apart); then the cells with *fewer neighbors than
the perplexity*, those *held off the perplexity by ties at their nearest*,
and those *of one weighed neighbor* (−1, which the medians count as scib
does). Its plot, with cell types, is **Batch mixing by cell type**: both
indices of each type as boxes, where a type is mixed and where it is kept
apart. The medians by any field are `compute_result`'s table `by` that field.

With a space compared with, the medians before stand beside those after, and
the notification answers with them at once: the batches' number should rise,
that of the cell types should hardly move. The plot is then **Before and after, by cell type**: a pair of
boxes a type, which shows the types an integration mixed and those it blurred.
Without cell types the numbers cannot see types erased.

**How it differs from scib, and why.** On Pancreas's PCA, its own neighbors,
a planted batch field and two cluster fields, every cell's index is
harmonypy's `compute_lisi` (the LISI scib computes is harmony's) within
the spread harmony's own search allows at float64 distances and their float32
roundings: the largest difference 5·10⁻⁶ of the value. It differs where it
must:

- *Each cell's index is of its nearest cells in the latent space*, as
  harmony's `compute_lisi` reads them; scib's `ilisi_graph` and
  `clisi_graph` take each cell's 90 nearest by shortest paths over a graph
  of 15 neighbors, so the two differ cell by cell by construction. A cell's
  arithmetic is scib's: harmony's search of the weights' precision on the
  plain distances, to 10⁻⁵ of the entropy.
- *A neighbor of no category weighs in none*, and the categories' weights are
  renormalized over the neighbors that have one, so the index stays between 1
  and the categories' count; harmony refuses a labeling with missing values.
  Where every neighbor has a category it is scib's arithmetic bit for bit.
- *Each cell's index is written*, where scib answers only the median scaled
  to 0–1; the numbers give both.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, its own neighbors (91 a cell) take about 19 s and the indices of `sample_ID` with `cell_type` about 5 s ({ref}`compute-full-size`). A space compared with is a second search and a second index, so a run takes about twice as long.

**Cite.** Korsunsky et al. (2019), Luecken et al. (2022) for scib; the full
references are in the {ref}`method reference <compute-reference-batch-mixing>`.

(compute-condition-enrichment)=
## Enrichment

**What it computes.** Where in the neighbor graph the cells of one condition
are more, or fewer, than its share, across samples: condition enrichment by
Milo (Dann et al. 2022), as miloR runs it. Overlapping **neighborhoods** of
the graph are made, each of a cell and its neighbors; each neighborhood's
cells are counted by sample, and each neighborhood is tested across the
samples of the two conditions by **edgeR's quasi-likelihood F-test**, as
miloR's `testNhoods` calls it (`estimateDisp`, `glmQLFit(robust = TRUE)` in
its edgeR 3 form, `glmQLFTest`); the tests are then corrected for testing
many that overlap by Milo's **spatial FDR**. Each cell gets the mean log
fold change of its neighborhoods, and is **significant** where more than half
of them are. The test is of samples, so a difference in one sample's cells
is not mistaken for one of the condition. A donor who gave cells to both
conditions, such as two organs of one fetus or a biopsy before and after
treatment, can be compared with itself (**Pair samples**).

**Options that matter.**

- **Condition**: the field of the conditions and the two of its categories
  compared, **Reference** (healthy, before) and **Test** (the disease, after).
  A log fold change above 0 is more of the Test's cells there, under 0 more of
  the Reference's. A field you choose starts with the category named like a
  control as the Reference, else its first
  ({ref}`how it is chosen <which-group-is-the-reference>`), and, where it has two, the other as the
  Test; choosing for one what the other holds exchanges them. An agent, Python and R name the two the same
  way (`reference`, `test`). The notice of the finished run and the legend say
  by the conditions' own names which side is which. Every other category's
  samples are left out. Until a field is chosen the row says `Needs a
  condition`, until both are `Needs two categories`, and Run is off.
- **Sample field**: the field that says which sample each cell is of. A sample
  with cells of both conditions counts as two, one of each. It is never
  guessed (`Needs a sample field`); **No samples** gives each neighborhood's
  smoothed log-ratio of the two conditions' shares, with no test and no
  significance.
- **Pair samples** (off; shown once a sample field is chosen; `paired` for an
  agent, Python and R): compare the conditions **within** each sample that has
  cells of both. What makes one donor differ from another is then taken out
  before the conditions are compared (the design `~ sample + condition`, a block
  for each donor, as edgeR and limma pair). The **Sample field** must name what
  the conditions share, the donor and not a sample id that differs between the
  two organs, and at least 2 samples must have cells of both. Samples of one
  condition only are left out, so pair when most donors gave both; where most
  gave one, leave it off and every sample counts.
- **Significance** (0.1): the spatial FDR under which a neighborhood is
  significant.
- Under More options: **Adjust for** (`covariates`), the fields of the samples the test accounts
  for beside the condition, by the rule of [Differential
  expression](06_analysis_mode_differential_expression_de.md#adjust-for-other-fields):
  categories (the batch, the donor's sex) or numbers (the age), each sample
  holding one value of a field, or one in each condition; left to Automatic, `Automatic: no
  field`, none. A sample with no value of a field is left out. So is a field that
  says nothing the rest of the model does not: paired, one that is the same in
  each sample's two conditions, such as the donor's sex, which the pairs account
  for already; the batch each condition was sequenced in stays. The result says
  what was left out; **Share sampled** (0.1, Milo's advice; 0.05 to 0.2 for many
  cells), the share of the cells drawn as the neighborhoods' first cells;
  **Neighbors**, **Latent space**, **Columns used** and the **Seed**. Its
  neighbors are its own, **computed first** (`condition_enrichment_neighbors`,
  each cell and its 30 nearest others, as miloR's `buildGraph(k = 30)`), in
  the latent space named (Automatic: the mapped one, else the best by name),
  and read again.

**The neighborhoods are refined as miloR refines them.** A share of the
placed cells (⌊share · cells⌋, as miloR draws) is drawn by the seed; each
drawn cell moves to the cell nearest the median of its 30 nearest others in
the latent space, and the cells it moves to, each once, are the
neighborhoods' index cells. A neighborhood is its index cell and that cell's
row of the graph (the union of each cell's 30 nearest, both ways). With every
cell drawn, its index cells are miloR's, cell for cell.

**What it writes.** `obs['<condition>_enrichment_logfc']`, each cell's mean
log fold change (missing where it is in no neighborhood with one), which opens
in a diverging color map with 0 in its middle: more of the reference's cells
blue, more of the test's red, and the legend names both under its two ends;
`obs['<condition>_enrichment_significant']` (with samples; missing where a
cell is in no tested neighborhood); `uns['<condition>_enrichment']`, its
record: the parameters (the condition, the reference and test, the samples'
field, whether they are paired, the fields asked to adjust for, the share, the significance, the
design's columns, each named by what it stands for (`donor:d1`,
`batch:b`, a number by its field: `age`), and `test_kind`: `edgeR-QL`, or `log-ratio` with no samples), the
samples tested with their conditions (a sample of both listed once for each),
and for each neighborhood miloR's columns `logFC`,
`logCPM`, `F`, `PValue` and `SpatialFDR` with its `size` and `kth_distance`;
and `uns['<condition>_enrichment_index']`, the index cells (by name in a
saved AnnData).

**Reading its numbers.** *Cells*, *neighborhoods* and their *cells on
average*, the *cells in a neighborhood with a change*; with samples, the
*neighborhoods tested*, the *samples tested, one in both twice* (of the test and
of the reference condition), the *samples in both conditions*, those *left out of
the pairs* when paired, those *with no value of a field adjusted for* (left out) and
those *with no cell in a neighborhood* (not in the test); what it was *adjusted
for* and the *fields that say nothing more*, left out;
the *columns of the design*, the *neighborhoods significantly more* and *fewer of
the test*, and the *cells significant*, *more* and *fewer*; with no samples, the
cells of each condition. Unpaired, a result with samples in both conditions says
how many and that **Pair samples** compares within them. Its plot,
**Neighborhoods by change, the significant apart**, is the neighborhoods'
log fold changes as a histogram, the significant ones apart.

**A design that cannot be tested is refused** before anything is computed, in a
sentence that says what to change: a sample with two values of a field adjusted for in
one condition; fields that decide the condition across the
samples (it names which to take out); a
condition with no cell among the cells run on; fewer than 2 samples on a side,
or, paired, fewer than 2 with cells of both (where some were left out for having
no value of a field, it says how many); as many columns in the design as
samples, which leaves nothing to tell how much samples differ by chance. A run
that makes fewer than 3 neighborhoods is refused too.

**Samples of one donor.** Three biopsies of a patient are not three patients. Where another
field of the dataset says that several of the samples are of one donor, the line above Run says
`Samples of one donor` before you run, its **(i)** names them and the field to use, and the
result's notes repeat it, as
[Differential expression](06_analysis_mode_differential_expression_de.md#samples-of-one-donor-and-samples-of-unequal-depth) does.

**How it differs from miloR, and why.** On miloR's own neighborhoods its
test is miloR's (a tenth of the Suo sample, 25 samples by gestational age:
the log fold changes, p-values, significant neighborhoods and cells' calls
all agree, correlation and overlap 1.0; on a one-way design its numbers are
edgeR's to 2·10⁻⁸ of themselves). Run whole, it draws its own
neighborhoods, so it agrees with miloR as two of miloR's own runs agree with
each other: on that tenth of Suo its cells' log fold changes correlate with
miloR's at a median of 0.985 and the cells it calls overlap miloR's at 0.825
(Jaccard), where miloR's runs agree with each other at 0.983 to 0.987 and
0.806 to 0.844; a planted enrichment is recovered at least as well as by
miloR's weakest of five runs. On planted donors, 7 a condition and 6 of them in
both, it calls the neighborhoods miloR calls, unpaired, paired, and paired with
a batch. It differs where it must:

- *With other fields or pairs in the design* each fit stops near its maximum, as
  edgeR's do: there a log fold change is within 0.001 of edgeR's and a p within
  0.0001.
- *Where neighborhoods tie at the edge of what the normalization trims*, the last
  bit of a logarithm decides in edgeR which are left out, and a sample's factor
  can differ.
- *Paired*, each donor is a block of the design, a fixed effect as in edgeR's and
  limma's paired designs, not miloR's mixed model; and samples of one condition
  are left out, where miloR would keep them in the fit.
- *The neighborhoods' first cells are drawn by Cellucid's own seeded stream*,
  as many as miloR draws but other cells, so a sampling is another of the
  same kind as miloR's.
- *The cell nearest a drawn cell's median is sought among the drawn cell, its
  neighbors and theirs*, where miloR searches every cell; on the draws
  measured the two differed about once in 100,000.
- *Each cell's change and call* are made from its neighborhoods; miloR
  leaves its results by neighborhood.
- *No samples* gives each neighborhood's log-ratio with no test; miloR needs
  samples. The samples of every other condition are left out of the design,
  as pertpy's are, and so is a sample with no cell in any neighborhood.
- The result is the same in every browser and on any number of cores.

On the largest sample dataset (Suo, 561,947 cells), in Chrome on the reference machine, its own neighbors take about 7 s and the test of `sex` by `sample_ID` about 6.5 s ({ref}`compute-full-size`).

**Cite.** Dann et al. (2022) for Milo, Lun, Chen & Smyth (2016) for the
quasi-likelihood test; the full references are in the
{ref}`method reference <compute-reference-condition-enrichment>`.

(compute-perturbation)=
## Perturbation: reading a screen

A perturbation screen (Perturb-seq, CROP-seq, a drug screen) gives each cell
one change, a guide that knocks out a gene or a compound, and asks which
changes did something. **Perturbation** needs one categorical field that says
what was done to each cell and one or more of its categories that are the
**control**: the non-targeting guides, or the cells given only the carrier
(DMSO).

- **The field is of genes or of guides, as you choose.** With
  `gene_target` the cells of every guide of a gene are one perturbation; with
  `guide_ID` each guide is one, which shows whether the guides of a gene agree.
- **Several controls can be one.** Check each non-targeting guide (`NTg1`,
  `NTg2`, …) under **Control**: together they are what is compared with.
- **A pair of guides is a perturbation of its own.** Where a cell carries two
  and the field says so (`AHR+KLF1`), the pair is one category beside `AHR`
  and `KLF1`. Where most cells carry several guides at once (a high
  multiplicity of infection), a cell has no one perturbation and these methods
  do not fit: they read one category a cell.
- **Which guide a cell carries is not worked out here.** A matrix of guide
  counts (`gdo`) must already be a column of the cells, as Cell Ranger's
  feature calls or the authors' own column.

**The cells are what is compared**, not the donors or the replicates: a
difference between the cells of one replicate and another's can pass for one of
the perturbation. Where a screen has replicates, look at the result in each
(**Cells**, the replicate's), and take the perturbations found in all.

**Two questions, in order.** {ref}`Perturbation strength <compute-edistance>`
says which perturbations changed the cells at all, and by how much;
{ref}`Perturbed cells <compute-mixscape>` says in which of their cells. Then
compare the perturbed cells alone with the control in Differential expression.

(compute-edistance)=
## Perturbation strength

**What it computes.** How far the cells of each perturbation lie from the
control's, as the **energy distance** (Peidli et al. 2024): in a latent space,
twice the mean distance between a cell of the perturbation and one of the
control, less the mean distance between two cells of the perturbation and
between two of the control. It is near 0 where the two lie alike, and grows as
the perturbed cells move away, spread or gather. The **E-test** says whether a
distance is more than chance: the control's own cells are drawn again and
again, as many as the perturbation has, and p is the share of the draws that
lie as far from the control's other cells.

**Options that matter.**

- **Control**: the field and its control's categories. Left to Automatic, the
  field named like what was done to the cells (`gene_target`, `perturbation`,
  `guide_id`, `drug`, …) and its categories named like a control (`NT`,
  `non-targeting`, `DMSO`, `untreated`, …); the row says which it took
  (`Automatic: NT of gene_target`), and `Needs a control` where none is found.
  Every other category of the field is a perturbation.
- Under More options: **Latent space** (Automatic: the mapped one, else the
  best by name, else a PCA made first) and **Columns used**, the first
  components only; **Permutations** (1,000); **Seed**. No p is under 1 in the
  permutations and one: with 1,000, 0.001. The more perturbations are tested,
  the smaller a p must be to stay under 0.05 once adjusted, so take 10,000 for
  a few hundred of them or more; the notes say when there are too few.

**What it writes.** `uns['edistance']`, a data frame with a row a
perturbation, the farthest first: `perturbation`, `cells`, `distance`,
`pvalue` and `pvalue_adj` (Benjamini and Hochberg over the perturbations), and
`uns['edistance_params']`, how it was made: the field, the control's
categories, the latent space and its columns, the permutations and the seed. A
dataset that holds the names already gets the next number (`edistance_2`).

**Reading it.** The finished run says how many perturbations differ from the
control (adjusted p under 0.05). *Distance from the control* in its details
draws a bar a perturbation, the farthest first, those the test does not tell
from the control in gray, and its table holds the numbers.

- **Read the test before the height.** The distance of a perturbation of few
  cells is larger by chance alone: its expected value under no effect falls as
  its cells grow. The test counts that in; the bar does not.
- **A distance has the units of the latent space**, so it compares
  perturbations of one run, not runs in two latent spaces or datasets.
- **A small change in every cell and a large one in a few give the same
  distance.** A knockout that worked in half its cells lies nearer than one
  that worked in all of them.

**What to do next.** Color the cells by the field on the UMAP, and run
Differential expression between a perturbation found here and the control.

**Differences from pertpy.**

- *One null for every perturbation.* pertpy deals the cells of each
  perturbation and the control out anew, permutation by permutation; Cellucid
  draws the control's own cells once a permutation and compares every
  perturbation with the draw of its size. The two ask the same question under
  the same hypothesis, and the cost no longer grows with the perturbations. On
  Papalexi et al. (2021), 25 targets, no p is further from pertpy's than 0.011
  at 10,000 permutations each, and the same 16 targets have an adjusted p
  under 0.05.
- *Large perturbations share a draw.* One of more than half the control's
  cells is compared with draws of half of them, and one of more than 4,096
  with draws of 4,096, each distance taken in units of what two samples of
  their sizes lie apart by chance.
- *A p counts the observed cells as one more permutation*, (1 + as far) / (1 +
  permutations); pertpy's is the share that lie farther, one of them at the
  least.
- *Benjamini and Hochberg*, over the perturbations; pertpy's default is Holm
  and Šidák, with the control counted as one more test, of the least p.
- *Several categories can be the control*, and cells of no category, or with a
  latent value that is not a number, are left out and counted.

It follows Peidli et al. (2024), after Székely and Rizzo (2013), and pertpy
(Heumos et al. 2026). The full references are in the
{ref}`method reference <compute-reference-edistance>`.

(compute-mixscape)=
## Perturbed cells

**What it computes.** A cell that carries a guide is not always changed by it:
the cut may leave the gene working, or the cell may have lost the guide's
effect. **Mixscape** (Papalexi et al. 2021) tells the cells apart, for each
perturbation:

1. each cell is compared with the control's cells most like it in the latent
   space, within its own replicate: the mean of those is what the cell would
   express had nothing been done to it, and the difference is what was done. It
   takes out what the cell shares with them, the cell cycle, its state, the
   replicate;
2. the genes the perturbation changes against the control are found by the
   Wilcoxon test (adjusted p under 0.05, and a mean a fifth higher or lower);
3. over those genes, a cell's difference is measured along the line from the
   control's cells to the perturbation's perturbed ones, and a mixture of two
   normal distributions, the control's fixed, says how likely the cell is
   perturbed. The line is drawn again with the cells found, until they no
   longer change.

A cell over a half is **perturbed** (`KO`); one under is **not perturbed**
(`NP`).

**Options that matter.**

- **Control**: as for {ref}`Perturbation strength <compute-edistance>`.
- **Replicates**: the field a cell is compared within. Left to Automatic, the
  field the data names as its sample or replicate, else none; *No replicates*
  compares with every cell of the control. A replicate with fewer than two
  cells of the control has nothing to compare with: its cells get no class,
  and the result says how many.
- Under More options: **Classes in each replicate** finds the genes and the
  perturbed cells in each replicate on its own, for replicates that respond
  differently and hold enough cells of every perturbation; **Latent space** and
  **Columns used** (the first 15); **Neighbors** (20), the control's cells each
  is compared with; **Min genes** (5), **Min |log2FC|** (0.25) and **Max
  adjusted p** (0.05), which say when a perturbation changes enough to be told;
  and **Label of a perturbed cell**: `KO` for a knockout, `KD` for CRISPRi,
  `OE` for CRISPRa.
- **Values** and **Matrix**: counts are normalized to the session's target and
  log1p is taken; a matrix of logged values is read as stored. Read every gene,
  or a wide selection: a matrix cut to a few hundred genes hides what a
  perturbation changes.

**What it writes.**

- `obs['mixscape_class']`: each cell's class with its perturbation
  (`STAT1 KO`, `STAT1 NP`), or the control's own name (`control` where several
  categories are the control);
- `obs['mixscape_class_global']`: the same without the perturbation (`KO`,
  `NP`, `NT`), which the view opens colored by;
- `obs['mixscape_class_p_ko']`: how likely each cell is perturbed, 0 to 1 (0 for
  the control's cells, and no value where a cell has no class);
- `uns['mixscape']`, a data frame with a row a perturbation, the most cells
  perturbed first: `perturbation`, (`replicate`,) `cells`, `genes` it changes,
  `perturbed` cells and their `share`;
- `uns['mixscape_params']`, how it was made.

A dataset that holds the names already gets the next number
(`mixscape_class_2`, `mixscape_2`).

**Reading it.** The finished run says how many perturbations have perturbed
cells. *Perturbed cells of each* in its details draws the share of each, and
says beside it which have none, and why: too few genes change, or too few cells
stand apart from the control.

- **A share of 0 is an answer.** The knockout did not work, did nothing these
  genes show, or has too few cells to tell. More cells of a perturbation find
  more genes: 60 cells with none are weaker evidence than 600.
- **The share is of the cells sampled**, not of the cut: a guide that kills the
  cells it works in leaves those it failed in.
- **The perturbed cells were chosen by the genes they change**, so a test of
  them against the control finds those genes too readily. Read its p-values as
  a ranking, and take the replicates as the samples (**Replicates** in
  Differential expression).

**What to do next.** Color by `mixscape_class_global`; then Differential
expression between `STAT1 KO` and `NT` of `mixscape_class`, with the replicates:
without the cells that escaped, the change is larger and clearer than over
every cell that carries the guide.

**Differences from pertpy.**

- *Exact neighbors.* pertpy searches the control's cells approximately; here
  every cell is compared with every one of them.
- *No random start.* pertpy begins its mixture at two cells drawn at random, so
  a few of its classes move with the seed; here it begins at the means of the
  two groups, and there is no seed. On Papalexi et al. (2021), 18,343 cells of
  25 targets, both find the very same genes of every target, and 99.9 % and
  99.6 % of the cells have the class pertpy gives them with two seeds, which
  agree with each other on 99.6 %. Given exact neighbors and the same start,
  pertpy gives every one of those cells the class found here.
- *The names.* A cell that is not perturbed is always named by its perturbation
  (`STAT1 NP`); pertpy writes plain `NP` where fewer than Min genes cells stay
  perturbed. The chance is `mixscape_class_p_ko` whatever the label is.
- *The table.* `uns['mixscape']` holds the perturbations; pertpy keeps each
  cell's place on the line there.
- *Cells left out* have no class, and take part in no test: those of no
  category, of no replicate, of one with fewer than two cells of the control,
  or with a latent value that is not a number.

It follows Papalexi et al. (2021) and pertpy (Heumos et al. 2026). The full
references are in the {ref}`method reference <compute-reference-mixscape>`.

(compute-ingest)=
## Reference mapping

**What it computes.** The cells of the dataset open mapped onto another
dataset, the **reference**, as scanpy's `tl.ingest` maps them: an annotated
atlas, an earlier experiment, the healthy half of a study. Each cell is
projected on the reference's principal components; its **label** is the one
most of its nearest reference cells carry, with the share of those
carrying a label that carry it as its **confidence**; and it is **placed** on the reference's
embedding among those cells, by umap-learn's transform, the reference's own
cells held where they are. The reference is read beside the dataset open, in
this tab, and never shown: the views, the history's dataset and the address
stay those of the dataset open.

**Naming the reference.** **Reference** takes a name as Open data does: a
sample (`Garcia`, or a word of its name), a dataset of My datasets by its
name ({ref}`my-datasets`), a link to a dataset (a file or folder a host
serves, an accession, a CELLxGENE address), or the address of a Cellucid
server (`cellucid serve`, `serve_anndata()`, R's `cellucid_serve()`), which
must be running. A name is looked up among the samples, then My datasets,
then as a link; **Look the reference up in** (under More options) keeps it to
one of them, where a name matches a sample and a dataset of yours alike. A
name that matches several datasets, or none, is refused with the names there
are. The line under the box says what the name opens:

- *A sample* or *a dataset of My datasets* opens as soon as it is named
  (`A sample: opening…`, then `Open · 1,848 cells`, its name behind the
  line's (i), where a line that does not open says why), and the
  form's options of the reference (**Labels carried**, **Placed on**,
  **Reference components**) list what it holds; of its latent spaces, those with
  loadings, which cells can be projected on.
- *A link* is opened when the method runs (`A link: opened when it runs`):
  its options say `Automatic: when open`, the status line says `Priced once
  open` and **Run** stays on: the run prices it once the reference is open. When an agent names a link you have not typed, pasted or opened in this
  tab, you are asked first, before anything is requested.
- *A file or folder of this computer* in My datasets: Chrome and Edge read
  it again through what the browser kept of it. Where the browser wants your
  leave first, and always in Firefox and Safari, which keep nothing of a
  file, the line says `Pick it to read it here` and **Pick…** asks you for
  it. The file picked is held for the tab, checked to be the one My datasets
  lists (its name, and a file's size). An agent's run cannot ask the browser
  for that leave: it is refused, and asks you to pick the file.
- A served dataset is read in place, with the launch defaults its server
  states.

**What a run reads.** Of the reference: its expression matrix (each of its
cells is projected again in the run, below), the loadings of its principal
components and their record, the labeling it carries, the embedding it
places on, and its gene names. **Reference cells** (More options) reads a
share (1 or less) or a count of its cells, chosen uniformly: fewer cells read
and compute less, never more. A cell's few neighbors are then other cells, so
a label of low confidence can change with the cells chosen: two T cell types
that share most of their genes, for one. **Reference modality** reads one modality of a
MuData reference (its launch default when empty). Of the dataset open: its
matrix (**Matrix**). Once the reference is open the status line prices
both, the reference's reads and what is computed on it first included; an
agent's run then asks before it downloads the reference's part, with its
size (a file of this computer downloads nothing). Its reads are counted apart
from the dataset open's (the console's `[cellucid:transfer]` lines name them
`Reference: <name>`), and the memory its reader holds is counted with the
page's.

**The basis.** The cells are projected on the reference's own principal
components: **Reference components** (More options), Automatic, takes the
first latent space the reference holds whose loadings are found (scanpy's
`X_pca` with `varm['PCs']`, or components computed on it before). A reference
whose latent spaces hold no loadings, as every sample's (scVI's, scANVI's)
do not, has them computed first, whatever latent spaces it stores: a
gene selection and PCA with their defaults, on the reference, priced with the
run, then **kept in this browser under the reference's identity**, so a
second mapping onto the same reference (the same cells and modality) reuses
them. **Components used** projects on the first components only. The
reference's own coordinates are those of its matrix projected in the run by
the same arithmetic as the cells' (so a dataset mapped onto itself projects
onto its own cells exactly), not its stored `X_pca`; where those were made of the same
values, they are the same.

(compute-ingest-genes)=
**The genes.** The two datasets' genes are matched by id (`var_names`, an
Ensembl id's version suffix `.12` left out) or by name, upper-cased,
whichever shares more of the components' genes. Names that differ only in case,
or ids only in their version, drop every gene under them, and so does a name that
a file gives to two genes ({ref}`gene-names-shared`): which of the two the other
file means is not known. The result says how many of the components' genes that
is. A component gene that the cells, or the reference's
matrix, lack is left out of both sides: the cells and the reference are
compared on the genes both hold. None shared is refused.

How many they share is said before the run, once the reference is open (on the
status line where some are missing, `1,204/2,000 genes`, and behind its (i);
only after the run where the run computes the components first, or the
reference does not say which genes they are of), and after it: in the result's
numbers and notes, and in the file
(`uns['ingest']['basis']`: `genes`, `shared`, `left_out`). Read it before you
trust the labels. A file cut down to its own selected genes shares few with a
reference's components, so map one that holds every gene measured. Over 29
mappings of one pancreas study on another, with components of the reference's
2,000 most variable genes and cells holding only their own 2,000, they shared
305 to 1,702: with 900 or more, at least 87% of the labels were right, about as
with every gene; with fewer, 14% to 94%.

(compute-ingest-centring)=
**Centring.** The mean of each gene is taken off the cells' values before they
are compared with the reference. **Centered by** (More options) says whose
mean, and the default is not scanpy's:

- *The reference's means* (the default) compare each cell as it was measured:
  where a cell lies does not depend on which cells are mapped with it. Choose
  them when your cells hold only some of the reference's cell types, or hold
  them in other proportions: one organ on another, sorted cells, islets on
  whole pancreas.
- *The cells' own means* (scanpy's) also take out what sets the two datasets
  apart as a whole. Choose them when both datasets hold the same cell types in
  about the same proportions and were processed differently (another genome
  build, another version of the counting software, another chemistry).

Where the proportions differ, the cells' own means take out biology too. Cells
of a fetal thymus, most of them T cells, mapped onto a fetal liver are moved
into the middle of the liver's cell types: 27% are given the right label, and
81% by the reference's means. Over 63 mappings of one study, organ, protocol
or group of donors onto another (pancreas, heart, lung, fetal organs), more
cells were given the right label by the reference's means in 39, by the cells'
own in 11, and 13 were alike. The two clearest cases for the cells' own means
are one study of pancreas nuclei on two others, with the same cell types in
the same proportions: 99% right by its own means, 51% and 82% by the
reference's. That study was aligned to another genome build with an older
version of the counting software; which of its differences moves its cells was
not tested. If you cannot tell which case yours is, run both (**When the key
exists**: *Keep both*) and check the cells whose label changes.

A basis made without centring centres neither side.

**Values.** Each side is projected from values as PCA
reads them: counts log-normalised to the Expression values target
({ref}`compute-reading-the-matrix`), anything else as stored. The reference's
values are those its PCA's record names; where it names none they are
inferred from its matrix (log-normalised counts where it holds counts), and
a note says so. Components of Pearson residuals are refused: their projection
needs the reference's own gene totals and theta.

**Options that matter.**

- **Reference** (required; until it is named the row says `Needs a
  reference` and Run is off).
- **Labels carried** (Automatic: the reference's cell types, else its
  clusters, by name), or *None* to place the cells only. *Several…* carries
  more than one labeling (cell types at two levels, say), each picked with
  its button: one search finds the neighbors, and each labeling is voted on
  its own by those neighbors and weights, as a run that carried it alone
  would vote it.
- **Placed on** (Automatic: the reference's UMAP, else its first embedding of
  2 or 3 columns), or *None* for the labels and the projection only. With
  neither, nothing would be carried, and the run is refused.
- **Neighbors** (`Reference's, else 15`): how many nearest reference cells
  vote for a cell's label and place it. Left to Automatic, the number the
  reference's own neighbor graph was made with, where its record
  (`uns['neighbors']`) names one, else 15, as scanpy's ingest takes it.
- Under More options: **Vote**: *One vote a neighbor* (scanpy's), or
  *Weighed by nearness*, each vote weighed as the placement weighs that
  neighbor; **Epochs** (100 at every size); **Centered by**; **Reference
  components**, **Components used**, **Reference cells**, **Reference
  modality**, **Look the reference up in**, the **Matrix** and the **Seed**.

**What it writes.** As scanpy writes them: each labeling carried under the
reference's own key (`obs['cell_type']`, a categorical of the reference's
categories), its confidence beside it (`obs['cell_type_confidence']`, single
precision),
the cells' projection as `obsm['X_pca']` (their coordinates on the
reference's components), the placement under the reference embedding's own
key (`obsm['X_umap']`), and `uns['ingest']`: the parameters, the reference's
identity (its id and version), the basis and the
genes shared, the search, and two 64 × 64 grids of the reference's and the
cells' density on the embedding. They are one set: a dataset that holds any
of these keys (as most do, `X_pca` and `X_umap`) gets every one with the next
number (`cell_type_2`, `cell_type_2_confidence`, `X_umap_2`, `ingest_2`), and
a name gives every key a suffix (`garcia`: `cell_type_garcia`,
`cell_type_garcia_confidence`, `X_umap_garcia`): the confidence always
follows its label's key. The placement is an
embedding like any: shown in a view, colored by the label, the reference's
categories in their order. A step records the reference as named, with its
identity, so two references are two results; a replay opens it again by its
name.

**Reading its numbers.** *Cells mapped*, *reference cells*, the
*components*, the *genes of the components*, *of them in both datasets*
and *left out*, whether the search was *exact* (a reference under 4,096 cells,
or few cells mapped: under about 10,000 onto 280,000) and, where it was not,
its *recall* (the share of the true nearest reference cells it found, mean and
1st percentile, with a note under 0.95 or 0.8), and, a value for each labeling
carried in its order, *cells labeled*, *cells no labeled neighbor reached*,
*votes tied*, the *mean confidence* and the *share of cells under 0.5
confidence*; the *share of cells outside the reference* (below); and the cells
*placed*.

**When the result says to check the labels.** *Before relying on it* holds one line
for two signs, the stronger first:

- **The nearest reference cells disagree**: the mean confidence of a labeling is
  under 0.8 (of several carried, the least sure's).
- **Most cells lie outside the reference**: from half of them on. A cell lies
  outside when it is farther from its nearest reference cells than 99 in 100 of the
  reference's own cells are from theirs, measured on 300 cells of each. The
  reference was measured otherwise, or holds no cells like these.

The line is a reason to look, not a verdict. Of 39 mappings between studies of the
pancreas, 14 had at most half of the labels right. The confidence was under 0.8 in
13 of them and in three others, which had 61 to 65% right. Most cells lay outside in
nine of the 14 and in four others, which had 85 to 98% right. Where both signs spoke,
at most 42% were right.

**A reference with many close subtypes has the line too**, and there its types can be
right. Four atlases were each split into two halves of donors, one mapped onto the
other with their finest labels: in 18 of 30 such mappings the confidence was under
0.8, and 49 to 87% of the cells got their own subtype. In 15 of the 18, 92% and more
got a subtype of the right cell type. To tell which it is, carry the coarser labeling
of the reference beside the fine one (**Labels carried** › Several…) and compare
their mean confidence: high for the types and low for the subtypes says that only the
subtypes are unsure.

**Reading the confidence.** A cell's confidence is the share of its nearest
labelled reference cells that carry its label (of 15: 1 is all of them, 0.8
twelve), or under *Weighed by nearness* that share of their weight. It is low
where reference types meet, and for cells of a type the reference lacks,
which take the nearest type it has. It says nothing of how far a cell lies
from the reference: a cell far from every reference cell can win its vote
unanimously (the result says when most cells lie outside the reference). Filter by it, or color by it on the placement, before trusting
a label. A tie goes to the category listed first, as scanpy's.

**Checking a mapping.** No number of a run proves that its labels are right.
The recall says only how well the nearest cells were found, and the share of
cells outside the reference only how unlike it they were measured. The *mean
confidence* is a sign, when the cells are centred by the reference's means:
over the 63 mappings {ref}`of the centring <compute-ingest-centring>`, at most 70% of the labels were right wherever it
was under 0.8, and often far fewer; from 0.8 on at least 77% were, but for one
mapping with half of them right. It is no sign when the cells are centred by
their own means: ten mappings with nearly every label wrong had a mean
confidence of 0.97 and more. It is a weaker one when your cells lack many of the
genes of the components ({ref}`the genes <compute-ingest-genes>`): of the 29 mappings of
files cut to their own selected genes, four had under half of the labels right
at a mean confidence of 0.82 to 0.88. So look at the genes: compute Marker genes
({doc}`08_analysis_mode_genes_panel`) by the label carried, and see that each
cell type's known genes lead its list.

**Its plots** ({ref}`compute-diagnostics`). **Confidence by label** is each
label's confidence as a box, the least confident label first, of the
labeling its **Labels** pick shows where the run carried several; cells with no
label are counted in its table. **Where the cells land** is the density of the
mapped cells on the embedding's first two axes, each bin as its share of
them, and with **Cells** the reference's, on the same scale: a region of the
reference with no mapped cells is a type the dataset open lacks, and a region
whose share is larger among the mapped cells than among the reference's is a
type the dataset open holds more of.

**How it differs from scanpy, and why.** On Pancreas split in two halves, one
mapped onto the other with scanpy's own components of the reference and
centred by the cells' own means as scanpy centres them, its
labels are scanpy's vote over the exact nearest neighbors cell for cell
(accuracy 0.9199; scanpy's approximate search, the same on each of five seeds,
labels one more cell right, 0.9205), and its placement keeps as much of each
cell's neighborhood as scanpy's (0.3292; scanpy's five seeds 0.3261 to 0.3294)
and labels more of the placed cells by their neighbors on the embedding
(0.911; scanpy's 0.904 to 0.910). On Suo split by donor
(280,160 reference cells, 280,486 mapped), its search and vote label 0.785
of the cells right so centred, and 0.780 by the reference's means, where
scanpy's lowest of five seeds is 0.764. A dataset mapped onto itself
finds each cell first, at distance 0, and on Pancreas its median cell moves
0.38 from its own place, under the median distance (0.69) to its 15th
neighbor on the embedding: among its own neighbors. It differs where it
must:

- *The genes are matched* by id or by name, and those only one side holds are
  left out of both; scanpy needs the two datasets to hold the same genes in the
  same order, so its users keep the shared ones first and compute the
  components on them, where Cellucid keeps the reference's.
- *The components are computed first and kept* where the reference stores
  none; scanpy needs the reference to hold them and a neighbor graph.
- *The cells are centred by the reference's means*; scanpy centres them by
  their own, which **Centered by** offers ({ref}`when to choose which
  <compute-ingest-centring>`). The "In scanpy" lines centre as the run did.
- *The reference's coordinates are its matrix projected in the run*, where
  scanpy reads its stored `X_pca`.
- *Each cell has a confidence*; scanpy gives none.
- *The vote can be weighed by nearness*; scanpy's is one vote a neighbor.
- *The nearest reference cells are found by Cellucid's own search.* Each cell
  is compared with every reference cell; where the cells are many, the
  reference is first cut into partitions, and a cell is compared with those
  that can hold a near one. How far that must go is measured on 2,000 of the
  cells, and the recall is reported. A cell far from all its reference, as a
  cell of another donor or protocol is, is searched for in more partitions,
  so it is mapped by its true nearest cells too. scanpy searches with
  pynndescent's index of the reference.
- *The placement runs 100 epochs at every size* on the embedding the
  reference stores; umap-learn runs 100 up to 10,000 cells and 30 above (at
  Suo, 100 placed the cells better than 30).
- The result is the same in every browser and on any number of cores.

**Cite.** Wolf, Angerer & Theis (2018) for scanpy's ingest, McInnes, Healy &
Melville (2018) for the placement, Jégou, Douze & Schmid (2011) for the
partitions of the search; the full references are in the
{ref}`method reference <compute-reference-ingest>`.

---

(compute-celltypist)=
## Cell type prediction

**What it computes.** The cell type of each cell, by a **model** trained on
annotated cells, as CellTypist's `annotate` does: no reference dataset is
opened. A model holds a weight for every gene in every cell type it knows. Each
type is scored on its own from the cell's expression, and the type with the
highest score is the cell's label. The cells of each small cluster then **vote**,
and every cell also takes the label most cells of its cluster were given, so a few
odd cells do not break a population up.

Use it for a first annotation of a tissue some model was trained on. Where you
have an annotated dataset of your own, {ref}`map the cells onto it
<compute-ingest>` instead.

**Options that matter.**

- **Model** (required; until one is chosen the row says `Needs a model` and Run is
  off): one of CellTypist's own, from the library, or a model file of your own, the
  `.pkl` CellTypist writes ({doc}`20_gene_set_library`). A file of yours is read
  as numbers and names; nothing in it is run. Choose a model of the data's tissue and
  organism: `Immune_All_Low` holds 98 fine immune types of many tissues,
  `Immune_All_High` 32 coarse ones. CellTypist's models are for non-commercial
  use, and the line under the control says so.
- **Vote within**: the clusters whose cells vote on one label. Automatic makes many
  small Leiden clusters first, as CellTypist does: resolution 5 under 5,000 cells,
  then 10, 15, 20 and 25, and 30 from 200,000 cells on. They stay as
  `over_clustering`, to color by or to vote within again. Clusters of that name in the
  file are voted within, unless its record says they were made at another resolution or
  seed: the run is then refused, and naming them here reads them as they are. Name your
  own clusters to get one label for each.
- Under More options: **Majority voting** (on; off gives each cell its own label
  alone); **Least winning share** (0: the share of a cluster's cells the winning
  label needs, else the cluster is named `Heterogeneous`); **Labels**, *Best match* or
  *Every likely type*, which gives all types whose confidence is above the **Threshold**
  (0.5), joined by `|`, or `Unassigned` where there is none; **Confidence of** the
  cell's own label or the voted one, which shows the cells a vote overruled; **All
  probabilities** (off), one column a type of the model; and the **Matrix**.

**What it writes.** `obs['majority_voting']`, the label the cell's cluster voted for;
`obs['predicted_labels']`, the cell's own; `obs['conf_score']`, how sure the model is;
`obs['second_label']` and `obs['second_score']`, the type that came next and its
confidence; `uns['celltypist']`, the record: the model with its version, license and
citation, the genes found and, by name, those the data lacks;
`uns['celltypist_clusters']`, a row for each cluster with its label, its share of the
cells, the label that came second, the median confidence and the genes behind it, those the
cluster has much of (`high_genes`) and those it has little of (`low_genes`); and
`uns['celltypist_cluster_genes']`, those ten genes a row each, with what a gene adds and its
mean scaled value in the cluster (`mean_z`, below 0 for a low one). With All
probabilities also `obsm['celltypist_probabilities']`. The first three names are
CellTypist's. They are one set: a dataset that holds any of them gets every one with the next
number (`majority_voting_2`, `conf_score_2`), and a name you give stands before each
(`pbmc_majority_voting`), as CellTypist's `prefix` does.

**Where the page says it is a prediction.** Under the title of the legend stands
`Predicted · Immune_All_Low`, and so does the legend's title in an exported figure. Where
under half of the model's genes are in the data, a second line says how many:
`Only 13% of its genes are here`.
The card of a cell gives its own label and what came next: `Predicted: Tcm/Naive helper
T cells · 0.93, then Treg · 0.21`. Once you rename or merge a label, the labels are
yours and these lines go; Undo brings them back.

**Asking others.** In a {doc}`community annotation <../j_community_annotation/index>` the labels
can be proposed for the clusters of any field, as suggestions people vote on
({ref}`annotation-from-a-prediction`).

**Reading the confidence.** It says how much a cell looks like its type rather than like
the other cells the model was trained on. It is not a chance of being right: of cells at 0.9,
not nine in ten need be. Each type is scored on its own, so the scores of a cell do
not add up to 1. **A type the model never saw gets the nearest label**, and no number says
so for certain. Three things point at it, and are worth reading before the names are trusted:

- a **low confidence**. The result counts the *Unsure cells*, those under 0.5, and **Use ›
  Highlight the unsure cells** marks them on the plot;
- a **split vote**: a cluster whose winning label has a small share of its cells;
- **genes that do not fit** the label, below.

**Its plots** ({ref}`compute-diagnostics`). **Vote of each cluster** has a bar for each
cluster, the share of its cells its label has, the least sure cluster first; its table
adds the label that came second and the median confidence. **Why a cluster has its label** gives the
ten genes that speak most for the first label over the second, in the cluster picked
under **Cluster**: a score is a sum over the genes, so the difference between two
labels' mean scores splits exactly into one number a gene. Marker genes of the label
should be among them. A gene can also speak **by its absence**: little *CD8B* is what tells
a helper T cell from a cytotoxic one. Such a gene is lower in the cluster than in the cells
the model was trained on, and its bar says `low`. Ribosomal genes marked low in a cluster
of low confidence often point at damaged cells, not at a type. **Confidence by label** is each label's confidence as a box.

**Which values it reads.** The models expect counts normalized to 10,000 a cell over
all genes, then log1p. Counts are made that, whatever the display shows, with the totals the
file stores where genes were left out of it. Logged values of cells that share one other
total are rescaled to 10,000, and a note says so. Logged values of cells whose totals differ,
as when genes were cut after normalizing, are read as they are, with a note: counts would give
better labels. Values below 0, or above 9.22 (the logarithm of 10,001) that are not counts, are
refused: choose `raw` or a layer under **Matrix**.

**A dataset that holds few of the genes.** The model's genes are found by name, by
Ensembl id, by an earlier name, or ignoring case; those of a model of the other
organism by their one-to-one orthologs ({ref}`how-genes-are-matched`). A gene the data lacks
counts as if every cell had the model's mean of it. The result gives *Genes of the model* and
*Of them in the data*, with a note and a line in the legend under half, and the line before
the run says as much; when none is found the run is refused. What missing genes do, on 10k PBMCs with `Immune_All_Low`, which finds
86 % of its genes there:

| The file holds | Of the model's genes | Cells with the same label | Median confidence | Cells sure (0.5 or more) of another label |
| --- | --- | --- | --- | --- |
| every gene | 86 % | | 0.98 | |
| 20 % of those left out at random | 69 % | 94 % | 0.88 | under 1 % |
| 50 % | 43 % | 84 to 88 % | 0.09 to 0.19 | under 0.1 % |
| 80 % | 17 % | 54 to 75 % | 0.01 | none |
| 2,000 selected genes, normalized before the others were cut | 13 % | 86 % | 0.10 | 0.2 % |
| counts of 2,000 selected genes, and no totals | 13 % | 74 % | 0.40 | 5 % |

So a low confidence everywhere may only say that genes are missing. **The last row is the one to
beware of:** the counts of a few selected genes are scaled up to 10,000 a cell, the confidence stays up,
and one in ten of the sure labels is another than all genes give (mostly a near one: a type of
another lineage in 1 cell of 100). Use a file with every gene, or one that stores
each cell's total over all of them; the votes suffer least.

**How it differs from CellTypist, and why.** On 11,769 PBMCs with
`Immune_All_Low`, from counts and from logged values, every label, second choice and vote is
that of CellTypist 1.7.1 given the same genes and clusters, and the confidence is equal to six
digits. It differs where it must or helps:

- *The vote is taken by default*, at any number of cells; CellTypist takes it when asked,
  and never of 50 cells or fewer.
- *The fine clusters are Cellucid's own Leiden clusters.* Leiden draws at random, so two
  programs cut slightly different ones. Given the same clusters, the votes are CellTypist's.
- *The type that came next, the table of clusters and their genes* are added.
- *Counts are normalized for you*; CellTypist refuses them. Logged values of another total are
  rescaled; CellTypist warns and reads them as they are.
- *Genes are found by more than their exact name*, and none by a name two genes of
  the data have ({ref}`gene-names-shared`), where CellTypist takes the first. Of two genes of the model that are one gene of the
  data, the one named as the data names it counts, which is the one CellTypist reads, else the first.
- *The model is a version of Cellucid's library*, which the result names; CellTypist
  downloads today's.
- *A cell of no cluster has no voted label*, and a note says how many there are.
- The result is the same in every browser and on any number of cores.

The models are CellTypist's, by its authors at the Wellcome Sanger Institute, and hosted
unchanged; Cellucid is a project of its own.

**Cite.** Domínguez Conde et al. (2022) and Xu et al. (2023) for the method, and the paper of the
model, which the result's citations name with its license; the full references are in
the {ref}`method reference <compute-reference-celltypist>`.

---

## Related pages

- From a raw 10x file to named clusters, step by step: {doc}`16_tutorial_counts_to_clusters`
- Cell types a model predicts, put to a vote with colleagues: {doc}`23_tutorial_labels_and_votes`
- A trajectory on the Pancreas sample, from a root to the genes along each lineage: {doc}`17_tutorial_trajectory_pancreas`
- Refining an atlas at full size, from a cut drawn on the plot to the folder read in scanpy: {doc}`18_tutorial_refine_atlas`
- Surface proteins beside the RNA, from CITE-seq counts to gated cells: {doc}`27_tutorial_surface_proteins`
- Correcting for batches and comparing before with after: {ref}`compute-integration`
- The PAGA graph drawn over the cells: {doc}`../c_core_interactions/09_paga_graph_overlay`
- Columns of `obsm` (diffusion components, fates) as fields: {ref}`obsm-columns-as-fields`
- Every option, default, key and number: {doc}`15_compute_method_reference`
- Marker genes of computed clusters: {doc}`08_analysis_mode_genes_panel`
- The Expression values target and which stored arrays are the embeddings,
  the neighbor graph and the latent space: {doc}`../b_data_loading/13_data_mapping`
- Sessions and what they keep of a computed result: {doc}`../l_sessions_sharing/index`
- Gene sets scored across groups, on the gene score: {doc}`07_analysis_mode_gene_signature`
- The dot plot ordered by a dendrogram: {doc}`13_analysis_mode_dot_plot`
- Saving computed results into the Zarr folder a dataset was opened from: {ref}`history-save-anndata`
