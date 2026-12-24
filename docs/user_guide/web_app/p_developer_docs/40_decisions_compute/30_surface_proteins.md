# Decision record: Compute, surface proteins (CITE-seq)

## At a glance

- **What it is.** The counts of a panel of antibodies beside a cell's genes: what their values are (the centered log
  ratio, CLR, or standard deviations above the empty droplets, DSB), two of them as the axes cells are gated on, one neighbor graph of a cell's RNA and its proteins (WNN), and which
  sample a cell of a pooled run is of by its hashtag (HTODemux). How a table of
  proteins is told and opened as a modality is {doc}`../20_read_path_architecture`'s.
- **Where it lives.** `data/modality-roles.js` (which modality is of proteins, which features are isotype controls or hashtags);
  `numerics/expression-values.js`, `numerics/programs/matrix-totals.js`, `app/state/managers/expression-values.js` and
  `app/compute/kernels/cell-totals.js` (CLR); `app/compute/methods/value-axes.js`, `kernels/value-axes.js`, `numerics/programs/value-pairs.js` (two values as axes); `app/compute/methods/weighted-neighbors.js`, `kernels/weighted-neighbors.js`, `numerics/programs/unit-rows.js`, `modality-weights.js`, `neighbor-weights.js` (WNN);
  `app/compute/methods/dsb.js`, `kernels/dsb.js`, `numerics/programs/dsb.js`, `numerics/dsb-values.js`, `data/anndata/reader/normalized.js` (DSB), on the droplets
  `data/anndata/droplets.js` reads; `app/compute/methods/hashtags.js`, `kernels/hashtags.js`, `numerics/programs/hashtags.js`, `numerics/negative-binomial.js` (hashtags).
  Tests: `expression-transform`, `feature-tables-contract`, `analysis-dotplot-proteins`, `compute-validation-value-axes`, `compute-validation-weighted-neighbors`, `compute-validation-dsb`, `compute-validation-hashtags`; browser `proteins.spec`, `compute-first-class-proteins.spec`. The references:
  `scripts/generate-protein-reference.R` (Seurat), `scripts/generate-dsb-reference.R` (dsb), `scripts/generate-hashtags-reference.R` (Seurat's HTODemux).
- **Numbers now.** CLR is Seurat's to float32; switched on in 0.4 s at 100,000 cells and 192 proteins, 4.6 s at 1,000,000. DSB is dsb's within 0.008 of a value on 5,247 real cells. The hashtag samples are HTODemux's for each of 20,728 real cells.
- **What binds it.** A panel is chosen by a person, so a cell's total of it says which proteins it has, not how deep it was
  read: proteins are never scaled to a library's size.
- **Related.** The values of the genes and their target: {doc}`15_prepare_methods`. A cell's total made before a pass:
  {doc}`07_matrix_pass`. A gate is a selection, and keeps its cells: {doc}`../29_action_layer_domains_and_history`. The search: {doc}`04_neighbor_search`. What takes the mapped graph's place: {doc}`23_integration`. The raw droplets, and a matrix made as it is read: {doc}`27_ambient_rna`.

(compute-record-proteins)=
## Surface proteins: their values, the axes of a gate, the graph joined with the RNA, hashtags

### What it does now

#### CLR

`ln(1 + x / g)`, where `ln g` is the mean of `ln(1 + x)` over the cell's proteins. It is `normalize` and `log1p` with a total of
the cell's own, `g`, and the target 1. So nothing that reads normalized values has a path for proteins: the page's reader
(`expression-values.js`), the programs of Compute (PCA, marker genes, scores) and the lines written for scanpy take
`g` where they took a total. `g` is made by the program that sums the genes (`matrix-totals`, its option `clr`), in one pass over the
matrix, and is 8 bytes a cell; a protein is then one read of its counts and a division a cell.

The setting has a part for the genes (normalize, log1p, target) and one for the proteins (raw or CLR), and each modality is
read by its own. What a person sees is raw until they choose; what a test or a computation reads of counts is CLR
either way. Its recipe says `totals: {source: 'clr'}` and no target, for none was chosen.

#### DSB

`(ln(x + 10) − mean) / sd − slope · noise`: a protein's `mean` and `sd` over the droplets with no cell, a cell's `noise`, and how
far a protein follows it, its `slope`. What the result stores is those, three numbers a protein and one a cell, and the matrix
`layers['dsb']` as the element form `matrix`: what it is made of and by. It is made where it is read
(`numerics/dsb-values.js`), in the reader for a color, a page of a test or a block of a computation, and in Python and R when a
session is applied, the same bits in each.

The background is read from the raw file once, with the soup of {doc}`27_ambient_rna`: of each droplet of up to 1,000 molecules
of RNA, how many of each protein it holds. Those of up to 100 molecules are kept as counts of counts (how many droplets of `m` molecules
have a protein `c` times), and those of more one by one with their barcode, so a cell of the dataset that Cell Ranger found among them is left
out by name. Any range within can then be asked for without the file.

One program (`programs/dsb.js`) makes the noise and the slopes. For each cell, a mixture of two normal distributions over its proteins, once with
one spread and once with two, the better by the BIC: the lower mean is the cell's own background. Then the first principal
component over the cells of that mean and the isotype controls' values, each scaled, its sign that of the mean; and a least-squares line of each protein on it.

What a person sees is DSB once they ask: in the setting it is the proteins' third value beside raw and CLR, and stands for the matrix of
the modality named `dsb` that holds no counts, a computed one or the file's own (muon writes the same name). With the proteins mapped, choosing it
maps that matrix. A test or a computation reads the counts, as CLR, until `dsb` is chosen as its matrix.

#### Two values as axes

A computed embedding of two columns, `obsm['X_<x>_<y>']`: a gene, a protein or a number of the cells on each. It is made from the
values the page shows at the run, and its recipe names their digest and what they are in. It is a map like any other from
then on: the lasso, the views linked by it, the figure and the session have no code of its own.

#### Weighted neighbors

Five programs (`kernels/weighted-neighbors.js`): each space's rows at length 1 (`unit-rows`); the nearest cells of each in its
own space, exact or by descent as {doc}`04_neighbor_search` has it; each cell's weight, and its neighbors of both together among the
two lists (`modality-weights`); and UMAP's weights of those neighbors (`neighbor-weights`, shared with `neighbors`).

A cell's weight asks which space foretells the cell better: the cell is rebuilt in each space from the mean of its neighbors
there, and again from the mean of its neighbors in the other. The nearer the first lies to the cell against the second, the more that space
weighs. How far counts as near is each cell's own scale: the mean distance to as many cells as it has neighbors, those that share the fewest
of its neighbors and still share one.

#### Hashtag samples

One program (`programs/hashtags.js`), HTODemux's steps. A hashtag's counts as their centered log ratio over the cells; the cells in one group a hashtag and
one more, by k-means; of each hashtag, the group with the least of it, whose counts a negative binomial is fitted to by maximum
likelihood; its 0.99 quantile, the hashtag's cutoff; and each cell by the cutoffs it is above. The counts are held as rows, 4 bytes a cell and
hashtag and as many again for the values, so the matrix is read once.

The features read are those named, else those of a modality of hashtags, else those a panel names as one (`modality-roles.js`). The
kernel is handed the names for it (`readsNames`), and the record says which they were.

### Decisions and why

- **Within each cell** (Seurat's `margin = 2`, muon's `axis=1`), not within each protein (`margin = 1`, Seurat's default).
  Seurat's own guides to CITE-seq take the first, and it alone gives a cell the same values whichever cells are beside
  it, so a selection, a sample of an atlas and the whole read alike. *Weighed against:* offering both, one of which
  changes with the cells opened.
- **A modality's role is told by its name and its features' type** (`modality-roles.js`), as Cell Ranger, muon, Seurat and scvi-tools name
  them. A dataset whose one matrix holds only proteins and no name for them is read as genes, and its page says so.
- **The page opens at the raw counts**, as it does for genes: what is stored is shown until a person asks for more.
- **The isotype controls and the hashtags stay out of a PCA of proteins**, and are found by name. A hashtag tells samples apart, and
  clusters of it would be samples. The controls measure what sticks to a cell, which
  is most of what varies in raw panels. They are a choice of the gene selection, so a person can put them back.
- **A panel is not selected from.** Under the number of genes a selection keeps, every feature is read: 32 or 200 antibodies
  are each there because somebody chose them.
- **DSB's values are made as they are read, never stored.** A dense matrix of a million cells and 192 proteins is 768 MB; what it is made by is 4 MB.
  *Weighed against:* the matrix in the browser's store, and a rule of display without a matrix, which no test, plot, copy or package could name.
- **All the droplets chosen are one background**, those of several files too, and the cells one set: dsb's authors normalize the lanes of one
  staining so, and the isotype controls' part of the noise asks for many cells. *Weighed against:* a background a sample, which a panel stained on several days needs: the page says to
  run each on its own.
- **What is kept of the droplets is a line of JSON and then bytes.** The droplets that may be cells keep a count of every protein each: hundreds of
  megabytes of a hundred captures of a wide panel, which as text are near the longest string Chromium makes, and more than a plain array holds.
- **An empty droplet is one of 32 to 316 molecules of RNA** (the range of dsb's own guide), open to change. Fewer are barcodes that were hardly a droplet.
- **The raw file must be of these cells:** nine in ten of their barcodes are in it, or the run is refused. The background of another run gives
  numbers that look as good. Where the cells' names hold no barcode, the result says that nothing was checked.
- **A cell without a protein count, and a protein without a background, have no value.** dsb stops on the first and divides by 0 for the second.
- **A protein that hardly varies in the droplets is kept and named.** dsb's own bound (a deviation under 0.05) says so; its values are true and large.
- **Mixtures start at the lower and the upper half of a cell's values**, not at mclust's hierarchical clustering, whose code is GPL and was not
  read. It is all that is between the two tools' values.
- **The noise and the slopes are float32.** They are sums over the cells, whose order differs between openings; rounded, they are the same in every one.
- **DSB is offered and not switched to**: the legend, the result's menu and Data mapping have it, and the run says where. A run that
  changed what every protein on the page shows would change figures nobody asked about.
- **An axis is what is shown.** A gate is drawn on what a person looks at, and a method with its own choice of values
  beside the page's would show one CD4 in the legend and another on the axis. The recipe names the values, so a result is made
  again only while the page shows the same ones. *Weighed against:* an option for the values.
- **No biaxial or arcsinh axes.** They spread low counts of a cytometer's signed values. CLR does that for counts.
- **Two axes at one scale**, for a view has one. A pair whose ranges are far apart is said, with the option that brings each to 0 to 1.
- **Beside the genes a protein is drawn on its own scale**, and a dot of it counts the cells above their own mean protein: the
  dot plot's blocks and cutoffs are in {doc}`../37_decisions_analysis`.
- **A gene list is of the matrix read.** A gene score of proteins alone is refused with the matrix to choose, and
  one that names a few beside its genes leaves them out and says so, by the sentence the analyses have
  (`app/utils/other-modality.js`; {doc}`../37_decisions_analysis`).
- **A cell without both values has no place**, as an unplaced cell of any map, and is counted. So is a cell whose genes are not read, in a dataset
  opened at a sample of its cells.
- **The joined graph takes the mapped one's place**, as a correction for batches does: every later step left to
  Automatic would else pass the proteins over in silence.
- **One kind of graph.** The neighbors are weighed as every graph here, by UMAP's rule. Seurat draws its UMAP on one graph (`wknn`)
  and clusters on another (`wsnn`, of shared neighbors). *Weighed against:* writing Seurat's two, of which no later step
  here would read the second.
- **The spaces are told by what they are made of** (`measures: 'genes'`, `'proteins'`): a modality's role, never the place of an
  array in a file. A space joined of both already (WNN's own UMAP, totalVI's) is taken for neither. Where the dataset holds no
  proteins the run is refused before anything is made; a second PCA of the genes would else be weighed against the first.
- **Float64 for the weights.** They come from differences of distances of nearly equal size; a cell's rows are held at length 1 in
  float64, and the searches read float32 copies.
- **A cell without a value in one of the spaces is left out and counted.** Seurat stops on it.
- **The record names the genes' space as `use_rep`**, the one array scanpy's layouts read of a neighbors record; a list of two stops
  `sc.tl.umap`. The proteins' space is beside it as `protein_rep`.

- **Hashtags: k-means from each cell's highest hashtag**, those with the least between their first and second in the group of no hashtag. The groups are
  one a hashtag by design, so the start is near the end: five to seven rounds, and the same at every run. HTODemux starts a hundred times at random
  (`kfunc = "kmeans"`) or groups a sample of the cells (`"clara"`, its default). *Weighed against:* `clara`, whose groups follow which cells were sampled;
  its calls and those of Seurat's own k-means differ for 0.5 % of the cells of one real run and 4 % of another.
- **One hashtag's cutoff is never taken from another's**, and nothing tells a used hashtag from an unused one but its singlets: the run counts them and says
  so. Left to Automatic, all that a file holds are read, for only the person knows which were pooled.
- **The calls keep Seurat's names** (`hash.ID`, `HTO_classification`), in the modality of the hashtags, so its guides read on. `HTO_maxID` is not
  written: of a negative cell it names a hashtag the cell does not carry.
- **A doublet of one hashtag cannot be seen**, which the tip and the guide say, with Doublets beside it.

### Measurements that justify it

- **CLR against Seurat 6.0.1**, on the 10x sample of 5,247 cells and 32 antibodies: every value is Seurat's to the last bits a
  float32 holds (largest difference 2.9e-7, 1.1e-7 of the value). On its small reference, in float64: within 1e-12.
- **What a person waits for** (Chromium, 16 processors, 192 proteins; the page stood still for 0.2 s at most):

  | Cells | The first protein | CLR switched on | The next protein | Seurat's `NormalizeData`, one thread |
  | --- | --- | --- | --- | --- |
  | 100,000 | 0.82 s | 0.43 s | 0.03 s | 1.8 s, 1.5 GB |
  | 1,000,000 | 2.5 s | 4.6 s | 0.6 s | 17.2 s, 10.5 GB |

  What is kept is a cell's 8 bytes. Seurat's gigabytes are the normalized matrix.
- **DSB against dsb 2.0.1**, on all 5,247 cells of the 10x sample, its 32 proteins and 72,093 empty droplets: every mean to 5e-15 and every deviation to 2e-14. With the three isotype
  controls no value is farther than 0.0082 from dsb's and each protein correlates at 0.999999997 or more; without them 0.032. With the noise left in,
  every float32 is dsb's. The test holds 438 of those cells: 0.0012 at most with the controls, 0.0038 without.
- **What a person waits for** (Chromium, 16 processors, 192 proteins; the page stood still for 0.2 s at most, and once for 0.35 s while the file of a million droplets was
  put away), and dsb on one thread:

  | Cells | The raw file read | DSB | Without shared memory | The proteins switched to it | The next protein | dsb |
  | --- | --- | --- | --- | --- | --- | --- |
  | 100,000 (as many empty droplets) | 1.7 s | 4.7 s | 5.5 s | 0.1 s | 0.1 s | 344 s, 1.8 GB |
  | 1,000,000 (as many) | 7.9 s | 33 s | 39 s | 2.5 s | 0.2 s | 54 min, 17.7 GB |

  Nearly all of it is the mixtures, a cell's own work, so it is spread over the workers. A raw file of a real run, 153 MB and 6.8 million barcodes, 870,000 of them with a count, is read in 2.7 s there and in 11 s by one thread of Node.
- **Two values as axes** land in under 1 s at 100,000 and at 1,000,000 cells, the two proteins having been shown.
- **A dot plot of 6 genes and a first protein** (Chromium, 8 processors, 192 proteins, 44 and 46 groups) takes 1.7 s at 100,000 cells and
  14.7 s at 1,000,000: most of it is the pass over the proteins for each cell's mean, which is kept. With 5 proteins more
  it then takes 0.6 s. The page stood still for 0.14 s at most.
- **Weighted neighbors against Seurat 6.0.1.** Handed the neighbors Seurat's approximate search found (Annoy, 5,247 cells), every neighbor of
  every cell is Seurat's and the weights agree to 4e-15; the test's reference, 210 cells whose neighbors that search all finds, holds
  weights and distances to 2e-7, the precision of the 32-bit distances Seurat reads. With this app's own neighbors 95.6 % of the
  joined neighbors are Seurat's and a weight is 0.009 apart in the median: Annoy misses 2 to 3 % of the true ones.
- **What a person waits for** (Chromium, 16 processors, 192 proteins and 30 components of the RNA; the page stood still for 0.03 s
  at most), and Seurat's `FindMultiModalNeighbors` on one thread:

  | Cells | The proteins' PCA | Weighted neighbors | Without shared memory | UMAP | Leiden | Seurat |
  | --- | --- | --- | --- | --- | --- | --- |
  | 100,000 | 4.8 s | 10.6 s | 19 s | 7.7 s | 2.1 s | 327 s, 3.8 GB |
  | 1,000,000 | 40 s | 3 min 43 s | 12 min 34 s | 81 s | 42 s | 54 min, 31 GB |

  Most of it is the two searches for 200 neighbors a cell. At 1,000,000 cells the run is priced at 5.8 GB. Without shared memory each worker holds the
  lists whole, so two fit; the result is the same to the bit.

- **Hashtags against HTODemux** (Seurat 5.5.1). The donors of GSE108313, 20,728 cells of 200 genes or more and 8 hashtags: with
  `kfunc = "kmeans"` every cutoff is equal and every call the same, the margins within 3e-7; with `"clara"`, 99.5 % of the calls. The cell
  lines of GSM3501446 (8,533 cells, 12 hashtags of few counts): 99.8 % of the calls of `"kmeans"`, 95.9 % of `"clara"`, which agrees with
  Seurat's own `"kmeans"` on 95.9 % too. The test's reference is every 5th cell of the donors: every cutoff and every call.
- **Hashtags at size**, on the donors' cells drawn again (16 processors; HTODemux on one thread, with its normalization):

  | Cells | Cellucid | Without shared memory | HTODemux, `clara` | HTODemux, `kmeans` |
  | --- | --- | --- | --- | --- |
  | 100,000 | 0.6 s | 0.7 s | 8 s, 0.6 GB | 20 s, 0.7 GB |
  | 1,000,000 | 1.2 to 1.6 s | 1.4 to 1.7 s | 84 s, 2.0 GB | 207 s, 2.1 GB |

  All 100,000 calls are those of `"kmeans"`; of the 1,000,000 the cutoffs and the counts of singlets, doublets and negative cells are, and the
  cells were not compared one by one. The page never waited longer than 40 ms while it ran, 0.12 s when the result was shown. All of the browser held 2.7 GB.

### Known limits and open items

- CLR within each protein is not offered.
- DSB with a background a sample is not offered. Without droplets there is no DSB: dsb's own way out, a background told from the cells, is not built.
- DSB of counts kept in `raw` alone is refused: a layer is on X's features.
- A dataset with one matrix of proteins alone, whose file names no modality, is offered no CLR.
- A copy of a dataset opened again calls a map of two values by its two columns (*CD4_CD8a 1/2*): the names of the axes are in its
  record, which the page reads for its own results only.
- Two spaces, where Seurat takes any number.
- Hashtag counts kept as numeric columns of the cells (scanpy's `hashsolo` reads them so) are not read as hashtags: a table in `obsm` is.
- The results say *protein* also where the second space is another modality's.
