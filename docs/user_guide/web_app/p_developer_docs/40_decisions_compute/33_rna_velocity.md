# Decision record: Compute, RNA velocity and its fates (scVelo's `tl.velocity`, CellRank)

## At a glance

- **What it is.** scVelo's stochastic and steady-state models in the browser: each gene's degradation ratio from spliced
  and unspliced counts, the direction of each cell among the cells about it, arrows of it on a layout, and any gene's phase
  portrait; and CellRank's fates: the chance that each cell's velocity leads to each terminal state named.
- **Where it lives.** `app/compute/methods/velocity.js`, `velocity-fates.js`, `velocity-layers.js`, and the kernels of the
  same names;
  `numerics/programs/embedding-order.js`, `layer-rows.js`, `velocity-ratios.js`, `velocity-moments.js`,
  `velocity-arrows.js`, `velocity-walk.js`, `middle-cells.js`, `absorption.js`;
  `scripts/wasm-numerics/velocity.c`; the portrait: `app/compute/diagnostics.js` (`phase-portrait`), `diagnostic-reads.js`,
  `app/analysis/operations/neighbor-means.js`. Tests: `compute-validation-velocity`, `compute-run-contract` (the landing); browser
  `compute-first-class-trajectory.spec`.
- **What binds it.** The keys are scVelo's; its plots draw a saved file's arrows handed to them (`V=`), and without that
  ask for every gene's velocity, which is not written. A matrix read *beside* another is a
  mechanism of the registry, not of this method. What is drawn is drawn by the one vector field overlay.
- **Numbers now.** On Pancreas the same 1,036 velocity genes as scVelo 0.3.4, γ to 1e-6, r² and arrows to 1e-4.
  100,000 cells take 16 s on eight workers (2.4 GB), a million under 4 minutes on the five its memory leaves room for
  (6.5 GB). CellRank 2.3.3's fates to 5e-7; 7 to 9 s for 100,000 cells, 2.6 to 3.5 minutes for a million (6.9 GB).
- **Related.** The graph read with its distances: {doc}`16_trajectory_methods`. The overlay's place among the layers:
  {doc}`../28_decisions_rendering_layers`. A stream read twice: {doc}`07_matrix_pass`.

(compute-record-velocity)=
## RNA velocity: the ratios, the cosines, the arrows

### What it does now

A run is one chain (`kernels/velocity.js`).

1. **Totals.** `matrix-totals` over both layers, every gene: each cell is scaled to the median total of its layer, the
   spliced and the unspliced apart, with no logarithm.
2. **An order of the cells.** `embedding-order` puts them along a curve through the layout drawn on; `ordered-graph` lays
   the graph, and its distances where it has them, out in that order.
3. **The layers kept.** `layer-rows` holds each layer's selected genes as rows of the cells, scaled.
4. **The ratios.** `velocity-ratios`, a few genes a unit: the means over each cell and its neighbors, the fit, r², which
   genes follow the model.
5. **The arrows.** `velocity-arrows`, a run of cells a unit, in WebAssembly: each cell's means over the velocity genes
   (made when first needed and kept while there is room), the cosines with the cells within two steps, the arrows on one
   layout or two, the confidence and the length.

**A matrix read beside another.** An input may say `beside: 'matrix'` (`define-method.js`): it is resolved after that one,
on the same gene axis and never the same matrix (`resolve.js` `requireBeside`), at the genes chosen on it, and each is a
stream of its own in the chain and in the price. A matrix option's Automatic may be `spliced` or `unspliced`
(`app/utils/field-roles.js` `splicingLayers`: the pair `spliced` and `unspliced`, else `mature` and `nascent`, never one
of each). Nothing computes those counts, so the form says `Needs unspliced counts` before a price is asked, with the
sentence the run is refused with (`candidates.js` `splicingNeeded`).

**A new kind of result, `obsm.vectors`.** Arrows say which layout they are drawn on: the output's `drawnOn` names the input
that read it. Landing binds them to it in the data mapping, as Data mapping's own list does, and enables it; asked to be
shown, the view in focus shows the layout and the overlay draws the field (`landing.js`, `vectorField.show`). The view
keeps its colors: arrows are read over them.

**Names.** `velocity` is scVelo's `vkey` and stands before every key: `velocity_umap`, `velocity_confidence`,
`velocity_genes`. A second run is `velocity_2_umap` and so on, never `velocity_umap_2`, which every reader's rule would take
for a field of a layout `X_umap_2` (scVelo's `<vkey>_<basis>`).

**A gene's phase portrait.** It is a diagnostic: made when the details open, nothing stored. Its two columns of counts are
read from the matrices of the recipe (a gene is one read of the store), scaled by the totals the run wrote, averaged over the
graph the recipe names (`COMPUTE_NEIGHBOR_MEANS`, on an analysis worker) and drawn with the line of `velocity_gamma`. A
diagnostic may therefore read an input at one gene, a graph, and the view's colors (`reads.colors`), each named in its
declaration. The details draw it again when the view's colors change (`diagnostic-reads.js` `viewColorParts`) or genes are
read for more cells, and only then. A gene is read as the page reads genes: where that is for a sample of the open cells
(`geneAtCells`), the means of most cells would be of cells not read, so nothing is drawn and the plot's place says what to
read.

**The fates** (`velocity-fates`) are a method of their own, one chain (`kernels/velocity-fates.js`) whose first steps are
those above up to the ratios (`kernels/velocity-layers.js` builds them for both), over the graph in its own locality order
(`graph-order`): there is no layout to follow.

1. **The walk** (`velocity-walk`). For each cell, the correlation of its velocity with the way to each neighbor of the
   graph; a softmax of them, its scale one over the median of their sizes over the whole graph; a neighbor at the same place
   takes no part, and a cell with no velocity goes to any alike. A share of it (`connectivity_weight`) is the graph's own
   weights, density normalised.
2. **The terminal states** (`middle-cells`). Of each category named, the `n_cells` cells nearest its mean in the latent
   space the graph was made from; of equal distances, the first.
3. **Where the walk ends** (`absorption`). `(I − Q) x = b`, a system a terminal state over the cells that stand for none, by
   BiCGSTAB in float64, four systems at once. Cells that no end can be reached from are found first and left out. Each step
   also moves whole *lumps* of cells (at most 512, places next to each other in the locality order): what is left of the
   equations, summed a lump, times the inverse of the walk between the lumps, is added to each cell of it.

### Decisions and why

- **Arrows by the rule, not by one version's accident.** scVelo drops a cell's own share of its arrow with SciPy's
  `setdiag(0)`; SciPy 1.14.1 leaves the diagonal in place and zeroes other entries where some rows have none. The reference
  is made with a SciPy that does what the rule says.
- **Every neighbor counts.** scVelo trims each cell's distances to as many as the cell with the fewest has. With scanpy's
  neighbors every cell has as many, and the two agree.
- **A graph with no distances is walked itself.** scVelo refuses a cell with no distance. A prepared file keeps a graph
  without its distances, and a person who has one should not have to compute another to see an arrow.
- **The genes and the graph are Compute's**: a selection of 4,000 genes by deviance and 15 neighbors, where scVelo's
  vignette takes 2,000 and 30. A selection of its own would be a second one to keep up to date, and the arrows barely move
  (the table below).
- **A layout of a tissue is refused.** The unit steps of an arrow are steps between cells that are alike, not cells that
  touch.
- **Two layouts of one run**, not two runs: the cosines are nearly all of the cost, and an arrow on a second layout is a
  few additions from the same ones.
- **A kept value's gene takes two bytes** where the genes are few enough for them (`layer-rows.js` `geneTypeOf`). The two
  layers are nearly all a run holds, so the bytes saved are room for more workers.
- **Fewer than two genes that follow the model**: the best fitted fifth are taken, as scVelo lowers its threshold, and the
  notes say the arrows are guesses.
- **The totals are written** (`velocity_spliced_counts`, `velocity_unspliced_counts`). A portrait scales its gene by the
  total of every gene of each layer, and making those again reads both matrices whole for one plot. scVelo leaves its own
  beside its layers (`initial_size_spliced`), under names its `filter_and_normalize` would take as its own.
- **The portrait averages again** rather than storing `Ms` and `Mu`, which are as large as the layers and dense.
- **Every fitted gene can be drawn**, not the velocity genes alone: a person asks after the gene they know, and the note
  says when the arrows do not read it.
- **The portrait shows every cell of the run**, filtered or not: the line was fitted through all of them.
- **The record says `mode_neighbors`** as scVelo's does: `distances`, or `connectivities` where the graph had none.
- **The lines give scVelo distances of its own** where the graph has none, or where the run is of some of the cells:
  scVelo refuses a cell with none.

- **The fates are of terminal states a person names.** CellRank finds macrostates by a Schur decomposition and takes some
  as terminal; it needs their number, and what it finds needs reading. The types a process ends in are mostly known, and
  Palantir's option (`terminal_states`) already names them, so a person meets one word and one control.
- **CellRank's own velocity kernel, not scVelo's transition matrix.** scVelo's walks to neighbors of neighbors with an
  exponential of a fixed scale; CellRank's walks the graph itself and takes its scale from the data. The fates a person
  compares with are CellRank's.
- **BiCGSTAB, not GMRES.** GMRES restarted every 30 steps stagnates on Pancreas' largest system; BiCGSTAB settles in 42 to
  52 steps. Every sum is made in a fixed order over fixed runs of rows, so any number of workers gives the same bytes.
- **The lumps.** Among a million cells the walk stays in the same part of the graph for thousands of steps, and a solve
  that moves from neighbor to neighbor brings the level of such a part to where it belongs one step at a time: BiCGSTAB
  alone took 4,492 steps, with the lumps about 1,300. Fewer cells have finer lumps, of 16 places at least: a line of 3,000
  cells, each beside two others, did not settle in 5,000 steps with three lumps and does in 177 with 47. With 188 it does
  in 81, but the walk between so many lumps then takes most of a step, and 7,000 cells took longer than 15,000: so the walk
  between the lumps holds at most two values a cell. Lumps of the locality order cost nothing to find; those of a multigrid
  built from the walk's own weights took fewer steps (204) and more time. IDR(s) in place of BiCGSTAB halved the walks of
  the graph and saved no time.
- **Float64 for what the walk multiplies.** In float32, which halves what crosses between workers, a million cells never
  settle: the steps lose their direction before the level of the slow parts is found.
- **What settled means.** The residual a system began with, brought down by 1e-9. At a million cells the fates are then off
  by 3e-7 at most; an error is some hundred times the residual, so over 1e-7 a run says that they had not settled.
- **A cell that reaches no end has no fate.** Its row of the system is singular; CellRank refuses the run for it. A graph
  in parts is common, and the other cells' fates are sound.
- **The velocities are made again**, not read from a velocity run: no result holds the velocity of every gene, and the
  ratios are the cheaper part.
- **At least two terminal states**: with one, every walk that ends arrives there.

### Measurements that justify it

- **Against scVelo 0.3.4** (SciPy 1.16.3) on all of Pancreas, 3,696 cells, its 2,000 genes and 30 neighbors, the largest
  difference:

  | Model | Velocity genes | γ, relative | r² | Arrows | Confidence | Length, relative |
  | --- | --- | --- | --- | --- | --- | --- |
  | Stochastic | none of 1,036 | 2.3e-7 | 8.6e-5 | 4.4e-5 | 9.7e-6 | 1.4e-5 |
  | Steady state | none | 9.1e-7 | 8.6e-5 | 2.4e-5 | 5.2e-6 | 1.5e-5 |

  The median length of an arrow there is 0.48. r² differs by scVelo's float32 sums. The fixture is every fifth cell and
  400 genes of it (`tests/fixtures/compute/velocity-reference/`).
- **Against CellRank 2.3.3** (its fates solved directly), the fixture's cells with Alpha, Beta, Delta and Epsilon named:
  every fate to 5e-7. *Solved directly* takes `use_petsc=False`: without PETSc installed, CellRank answers with GMRES at its
  own tolerance whichever solver is named, and where a walk leaves a region slowly that is further from the chances than
  this method is. The lines a result gives name it for the same reason.
- **Other genes and other neighbors**, each against scVelo's arrows on its own 2,000 genes and 30 neighbors:

  | Genes selected | Neighbors | Genes that follow | Median confidence | Median cosine of the arrows |
  | --- | --- | --- | --- | --- |
  | 4,000 by deviance | 15 (what is computed first) | 465 | 0.77 | 0.989 |
  | 4,000 by deviance | 30 | 615 | 0.82 | 0.994 |
  | 2,000, seurat's flavor | 15 | 772 | 0.79 | 0.990 |
  | 2,000, seurat's flavor | 30 | 915 | 0.81 | 0.995 |

- **The order.** 4,096 cells in a row need the means of 6 cells each along the curve through the layout, and of 18 in the
  breadth-first order of the graph (Suo, 561,947 cells): the means are the larger part of the arrows' work once they are
  made anew.
- **Time and memory**, Chromium on an EPYC 9745, on Pancreas' cells drawn again with noise (1,800 genes, 505 spliced and
  232 unspliced values a cell; 1,584 genes follow the model at 100,000 cells, 1,730 at a million). Memory is what the page
  counts for the run; the workers are as many as it leaves room for, eight at most.

  | Cells | Buffers | Workers | Stochastic | Steady state | Memory |
  | --- | --- | --- | --- | --- | --- |
  | 100,000 | shared | 8 | 15.6 s | 13.4 s | 2.4 GB |
  | 100,000 | handed over | 8 | 19.3 s | 19.8 s | 5.5 GB |
  | 1,000,000 | shared | 5 | 225 s | 196 s | 6.5 GB |
  | 1,000,000 | handed over | 1 | 810 s | 666 s | 5.3 GB |

  The two transports give the same bytes at both sizes.

  scVelo on the 3,696 cells, one process, one thread: 11.9 s for the stochastic model (the graph of cosines 9.8 s of it)
  and 7.8 s for the steady state, 1.42 GB. This method's own programs on the same input, one thread: 2.8 s.
- **Time and memory of the fates**, on the same machine and cells, to four terminal states of 30 cells each:

  | Cells | Buffers | Workers | Stochastic | Steady state | Memory |
  | --- | --- | --- | --- | --- | --- |
  | Pancreas, 3,696 | shared | 8 | 0.8 s | 0.7 s | 0.8 GB |
  | Pancreas, 3,696 | handed over | 8 | 1.1 s | 0.9 s | 1.0 GB |
  | 100,000 | shared | 8 | 6.9 to 8.6 s | 6.6 to 8.1 s | 2.4 GB |
  | 100,000 | handed over | 8 | 9.2 to 11.1 s | 8.8 to 10.9 s | 5.6 GB |
  | 1,000,000 | shared | 6 | 154 to 207 s | 120 to 137 s | 6.9 GB |
  | 1,000,000 | handed over | 1 | 620 s | 478 s | 5.4 GB |

  Where two times stand, the second is of a node busy with other work. The two transports give the same bytes at every
  size. At 100,000 cells the solve takes 85 steps and half a second; at a million 1,275 steps and a minute. The page's
  longest frame was 33 ms on shared memory, and 0.23 s, once, on handed-over buffers.

  CellRank 2.3.3, one process, one thread, on the same 100,000 cells: 86 s, of which the velocities 28 s, then on the 95,312
  joined to an end the kernels 51 s and the fates 8 s; and 15.3 GB, its process's peak with the data in it, where the
  table's memory is what a run itself holds. On Pancreas its kernels take 6.8 s and its direct solver 0.5 s; its default,
  GMRES, refuses after 120 s, the fates of 3,306 cells not summing to 1.
- **A portrait on the page**, of files that keep their counts by cell: 0.1 to 0.2 s on Pancreas; at 100,000 cells 2.5 to 4 s
  for the first gene, which reads both layers whole, and 0.4 to 1.6 s for another; at a million 12 to 51 s each, as the page
  does not keep the gene indexes of both layers at once. A Cellucid-ready file written with `layers=["spliced", "unspliced"]`
  stores them by gene, and a portrait reads its gene alone.
- **The page while it runs**: frames of 17 ms at both sizes, and no script of 50 ms or more. Once, as the overlay first
  draws a million cells' arrows, two frames stand 0.3 to 0.5 s apart (0.1 s at 100,000 cells): the software renderer of
  a machine with no graphics card, not the page's thread.

### Known limits and open items

- **On handed-over buffers every worker holds both layers**, so a page that is not isolated runs a large dataset on fewer
  workers, or says the memory it needs.
- The dynamical model, its latent time and a pseudotime of the velocity are not offered.
- A file with one of the two layers under a name of its own is not found by Automatic; the two are chosen by hand.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The method | `app/compute/methods/velocity.js`, `kernels/velocity.js` | `compute-validation-velocity`, `compute-methods-contract`, `compute-registry-contract` |
| The fates | `app/compute/methods/velocity-fates.js`, `kernels/velocity-fates.js`; `diagnostics.js` (`fates`) | `compute-validation-velocity-fates`, `compute-diagnostics-contract` |
| The numbers | the programs above, `scripts/wasm-numerics/velocity.c` | `numerics-programs`, `compute-validation-velocity`; the C against `tests/helpers/velocity-twin.mjs` |
| A matrix beside another, the two layers | `define-method.js`, `resolve.js`, `candidates.js`, `app/utils/field-roles.js` | `compute-methods-contract`, `compute-registry-contract` |
| The arrows on the page | `landing.js`, `app/ui/modules/velocity-overlay-controls.js` | `compute-run-contract`, `compute-validation-velocity`; browser `compute-first-class-trajectory.spec` |
| The references | `scripts/generate-velocity-reference.py`, `scripts/velocity-reference.lock` | |
