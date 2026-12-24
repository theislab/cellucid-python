# Decision record: clones of T and B cells

This page answers: **"What does Cellucid call a clone, which cells have none, how is
a file of receptors given to its sample, which numbers does the analysis Clones give and test,
and what says that these rules are right?"**
It records the decisions with their dates, what was measured, what was tried and
dropped, and what is still open. How to use it is on
{ref}`add-t-and-b-cell-receptors` and {doc}`../h_analysis/26_analysis_mode_clones`. Update this page in the same change as the code it
describes.

## At a glance

**Audience**
- Developers changing `assets/js/data/receptors.js`, `assets/js/data/receptor-samples.js`
  or `assets/js/app/ui/modules/from-table-receptors.js`; or, of the analysis,
  `assets/js/app/analysis/stats/clones-run.js`, `clones-words.js`,
  `plots/types/clones-plot.js` or `ui/analysis-types/clones-ui.js`.

**Time**
- 10 minutes.

**Prerequisites**
- {ref}`add-t-and-b-cell-receptors`.

:::{note}
Paths are under `cellucid/` (the web repository). "The study" is
Wu et al. 2020 (*Nature* 579:274; T cells of tumor, normal tissue and blood), as
scirpy distributes it: 14 patients, 32 samples, 96,157 cells with a receptor and
expression.
:::

---

## What it does now

1. **One rule for T and B cells.** Within a sample a clone is what the table itself puts
   together; where it names none, the cells whose every productive chain has the same
   locus, V gene and CDR3 nucleotides.
2. **Clones of two samples of one donor are one when they share such a receptor**, and
   it holds a beta, delta or heavy chain. Donors are never joined. With no field for the
   donor nothing is joined between samples, and the window says so.
3. **A receptor of two cells is no clone**: more than one beta, delta or heavy chain, more
   than two of the others (alpha, gamma, light), or the chains of a T and of a B cell. The
   exception is one another cell of the sample has exactly.
4. **A clone needs a beta, delta or heavy chain** in at least one of its cells.
5. **`clone_size` is counted in the cell's own sample**, over the open cells.
6. **A file is given to the sample of whose open cells it names the largest share**,
   three times the next at least; else a person chooses.
7. A chain of parts of two loci (Cell Ranger's `Multi`) is of none.
8. **How many cells have no clone, and why, stays with `clone`**: the window says it before
   the columns are added, the legend's line of `clone` after (`note` of `field.push`), and
   so do the methods text and the facts of the analysis.

**The analysis**

9. **No number of it moves with how many cells were read.** For a group in a sample these are
   the chance that two cells are of one clone (Simpson's without bias), which stands first, and
   the share of cells in expanded clones as expected at one number of cells for every sample. For two groups it is
   Morisita's index of 1959, within a sample, averaged over the samples.
10. **Its test counts samples, or donors**: a linear model over them for each group by itself,
    of the chance on its logarithm and of the share on its logit. A sample counts from 100 cells of the group.
11. **"Expanded" is one thing**: a clone of so many cells or more in one sample (2, changeable).
    The analysis takes it from the sizes it counts, and a column comes from `clone_size` by **Cut into
    ranges…**, so the two cannot differ.
12. **Composition warns** when its categories are clone sizes, and names Clones.

## Decisions

| Date | Decision | Why |
|---|---|---|
| 2026-12-23 | The table's own clone goes first within a sample. | Cell Ranger groups B cells with more than equality: of the six clones of two cells in its public B cells, one has heavy chains that differ by a mutation and one a cell whose heavy chain was not read. For T cells the two agree in every cell. |
| 2026-12-23 | Only a beta, delta or heavy chain joins samples. | An equal receptor in two *patients* cannot be one clone, so it measures false equality: below. |
| 2026-12-23 | More than one beta or heavy chain, more than two alpha or light chains, and T with B, are treated by one rule, with the exception of a receptor that recurs. | Cells with such a receptor hold more genes than cells of the same type, as two cells in a droplet do; those whose receptor recurs do not. |
| 2026-12-23 | A second alpha or light chain is kept. | It recurs as often as a single pair, in cells of ordinary size. |
| 2026-12-23 | An alpha or light chain alone gets no clone, for every cell and not only MAIT cells, also where the file gives it one. | One rule that needs no list of genes. Many B cells share a light chain: in a tumor's file they made the three largest "clones" (below). |
| 2026-12-23 | A file's sample is found by the *share* of its cells, not their number. | A large sample holds more of any file's barcodes by chance than a small one does its own when few cells are open. |

| 2026-12-23 | Simpson's chance without bias stands first. | Of the numbers measured below it alone neither grows nor falls with the cells read. "The chance that two cells are of one clone" says what it is. |
| 2026-12-23 | The share of expanded cells is kept, at one number of cells for every sample, worked out and not drawn. | Most papers show it, and it finds clones that are larger all over more often than Simpson's number does (below). Drawing cells would give another answer in every run. |
| 2026-12-23 | Both numbers are tested, each corrected by itself. | They answer two questions: which one finds a difference depends on what differs (below). |
| 2026-12-23 | The chance is tested on its logarithm, the share on its logit. | It spans four orders of magnitude over the samples. Ranks can find nothing with 3 samples a side. |
| 2026-12-23 | Each group is tested with its own variance. | Groups are few and their spread differs, so none lends another its variance. |
| 2026-12-23 | A sample counts from 100 cells of a group. | From there more cells add little to what a test finds: below. Fewer than 100 say more of which cell was caught than of the sample. |
| 2026-12-23 | Sharing is Morisita's index of 1959, not Horn's of 1966, Jaccard's or the overlap coefficient. | All the others rise with the cells read: below. |
| 2026-12-23 | A sample says how alike two groups are from 10 clones with two cells or more in one of them. | Two groups of naive cells with three such clones came first in a list of the most alike, at 1.6. Chance gives that: below. |

## Measured

**Equal receptors in two patients** (of those that differ):

| Receptor | In two or more patients |
|---|---|
| alpha and beta | 1 of 28,804 |
| beta alone | 5 of 16,675 |
| alpha alone | 12 of 3,648, in up to five patients, with MAIT cells' TRAV1-2 |

Two cells of a sample with an equal alpha chain have the same beta chain in 94.6% of
pairs, and in 65.3% where the alpha is TRAV1-2.

**Receptors of more than two chains.** Genes: the median, against cells of the same
sample and cluster with one alpha and one beta.

| Chains | Cells | Receptor found again in its sample | Genes |
|---|---|---|---|
| 1 alpha, 1 beta | 53,347 | 51% | 1.00 |
| 2 alpha, 1 beta | 3,327 | 49% | 1.06 |
| 3 alpha or more, 1 beta | 59 | 0% | 1.49 |
| 1 alpha, 2 beta | 2,403 | 14% | 1.26 |
| 2 alpha, 2 beta | 719 | 2.4% | 1.49 |
| 1 alpha, 3 beta | 117 | 0% | 1.96 |

Of the 59 cells with three alpha chains or more, 49% hold more than 1.5 times the genes (of
single pairs 3.6%), and in 40 the beta with one or two of the alphas is another clone of the
sample. Of the cells with two or more beta chains the 3,462 whose receptor is alone in the
sample hold 1.34 times the genes, and the 450 whose receptor recurs 0.99 times. The rule
of scirpy's `chain_qc` calls only more than two of a kind *multichain* and leaves the
others to the person.

**B cells of a lung tumor** (10x's public `vdj_v1_hs_nsclc_b`, Cell Ranger 2.2.0; 2,775
cells with a chain). Its three largest clonotypes, of 98, 92 and 56 cells, are a light
chain alone, and two of those chains are also the light chain of a plasma cell clone.
1,027 cells have no heavy chain. By the rule there are 100 clones of two cells or more,
the largest of 36, 33 and 11 cells; 99 of them are one equal receptor, so equality alone
gives the same 100. 13 cells have two heavy chains, and none of those receptors recurs.

**Against scirpy** 0.26.1 (`define_clonotypes`, nucleotide identity, all arms, both
receptors, same V gene, within a patient), on the 86,417 cells both give a clone: the
same 47,649 clones, and `clone_size` is equal in every cell. scirpy gives a clone to more
cells: it reads the two chains of each kind with the most molecules and leaves the rest
out. So a cell with three alpha chains or more is put with the clone two of them belong to.
As long as such cells were kept here with all their chains, three of them were clones of
their own where scirpy had them in clones of 14 and 6 cells: three clones more, and sizes
that differed in those 20 cells.

**Against scRepertoire** 2.2.0 (`combineTCR`), on the 86,415 cells both give a clone, within
each sample. Cellucid counts 50,352 clones there.

| Its clone | Clones | Sizes equal | What differs, by its rule |
|---|---|---|---|
| `nt`: the CDR3's nucleotides | 50,319 | 85,919 cells | It asks for no V gene: 32 of its clones hold two |
| `strict`: also V, J and constant gene | 51,444 | 74,095 cells | It splits 1,090 clones, all but 2 of them by the constant gene alone. In 1,059 that is TRBC1 against TRBC2, which are nearly the same sequence |
| `aa`: the CDR3's amino acids | 50,193 | 84,448 cells | It joins cells whose nucleotides differ: 149 of its clones |
| `gene`: V, J and constant gene | 40,354 | 50,593 cells | It asks for no CDR3 |

It gives a clone to 9,690 cells more: those with an alpha chain alone or with the receptors of two cells. It joins
nothing by donor and keeps none apart: of its `strict` clones 18 are in two patients (94 cells), of
`aa` 151, of `gene` 2,686.

**A file's sample**, each of the 32 given bare barcodes: found for all 32 with every
cell open, one in five, and one in twenty; for 31 with one in a hundred. By the number of
cells found instead of their share it was two of 32 at one in twenty.

**10x's public files.** The contig table and the AIRR table of one run give the same
receptors in every cell both hold. Its AIRR table leaves `clone_id` empty, so its clones
are those of equal receptors.

### The numbers of the analysis

**With more cells read**, one sample's cells drawn 200 times (LN3, 7,741 cells):

| Number | 100 cells | 200 | 800 | all |
|---|---|---|---|---|
| Share of cells in clones of two or more | 0.077 | 0.131 | 0.264 | 0.515 |
| Gini | 0.040 | | | 0.381 |
| Shannon | 4.54 | | | 7.87 |
| Simpson, without bias | 0.00103 | 0.00106 | 0.00101 | 0.00101 |

The expected share, worked out, is the mean of the drawn ones within their noise.

**Sharing with more cells read** (one patient's tumor and normal tissue, 200 cells of each, then 3,433
and 5,610):

| Index | 200 cells | all |
|---|---|---|
| Jaccard | 0.013 | 0.032 |
| Overlap coefficient | 0.026 | 0.073 |
| Morisita-Horn (1966) | 0.050 | 0.196 |
| Morisita (1959) | 0.250 | 0.231 |

**Sharing by chance**: one sample's cells dealt into two groups of 100 to 3,000 cells, so the truth is 1, over
all samples, 10,380 draws:

| Clones with two cells or more in one of the groups | 5% to 95% of the draws |
|---|---|
| 1 | 0 to 3.99 |
| 3 or 4 | 0.33 to 2.99 |
| 5 to 7 | 0.47 to 1.68 |
| 10 to 14 | 0.63 to 1.35 |
| 20 to 29 | 0.79 to 1.19 |
| 50 or more | 0.93 to 1.06 |

**False finds** at the 5% level, 3, 5 and 10 donors a side drawn from the study's 13 tumor samples with no
difference between the sides:

| Test | Rate |
|---|---|
| Logarithm of Simpson's chance, linear model, whatever the depth | 0.037 to 0.052 |
| Simpson's chance as it is | 0.013 to 0.029 |
| Plain share expanded, one side read to 100 cells and the other to 1,000 | 0.29, 0.44, 0.73 |

**Differences found**, 10 donors a side:

| What differs | Simpson's chance | Expected share |
|---|---|---|
| Every clone is larger | 0.45 | 0.76 |
| The three largest clones are three times as large | 0.74 | 0.37 |
| More small clones | 0.07 | 0.12 |

**Cells a sample needs**, by the differences found with 5 donors a side (tumor):

| Cells | 30 | 50 | 100 | 200 | 500 | 2,000 |
|---|---|---|---|---|---|---|
| Simpson's chance | 0.26 | 0.32 | 0.38 | 0.39 | 0.42 | 0.40 |
| Expected share | 0.18 | 0.24 | 0.34 | 0.44 | 0.43 | 0.43 |

**Against other programs**, each as a black box:

- Simpson: scRepertoire's `inv.simpson` is 1/Σp², which pairs each cell with itself too. From the chance here it is
  Σp² = (chance · (n − 1) + 1) / n, and the two agree to 3e-15 in all 32 samples. Σp² itself is up
  to 36 times the chance without bias.
- The expected share: one minus the rise of the expected number of clones from 499 to 500 cells, by iNEXT:
  equal to 2e-10 in 26 samples.
- Sharing: scRepertoire's `morisita` is Horn's index (equal to 5e-16 over 496 pairs of samples). The index here is
  vegan's `vegdist(method = "morisita")` (equal to 3e-16 over 28 pairs). For the blood and tumor of one patient that is 0.61 and 0.82.

## Known limits and open items

- The test takes the samples it is given: where a donor has several in one condition, the result says so and offers the
  donor in one press. It does not model samples within donors.
- Whether the numbers hold in B cells was not simulated: the study is of T cells.

- B cell clones whose heavy chains mutated apart are told only by the file (Cell
  Ranger, or `clone_id` of a program such as Change-O or Dandelion). Without it they
  are separate clones. In the two public files measured that is one clone in each; a
  sample some weeks after a vaccination, where more have mutated, was not measured.
