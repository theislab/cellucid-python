# Analysis mode: Clones

**Audience:** wet lab + computational users (T and B cell receptors)
**What you’ll learn:**
- How far the T or B cells of each group are expanded, and which groups share clones
- How conditions are compared, and why cells read more deeply do not look more expanded
- How the numbers relate to those of scirpy and scRepertoire

**Prerequisites:**
- A dataset loaded
- A categorical field that says which clone each cell is of: the dataset's own, or the one
  you get by dropping Cell Ranger's `filtered_contig_annotations.csv` or an AIRR table on
  the page ({ref}`add-t-and-b-cell-receptors`)

---

## What Clones answers

- *Which cell types are expanded?* **Groups**: the cell types.
- *Do my patients' tumor T cells also circulate in their blood?* **Groups**: the tissue,
  **Samples**: the patient.
- *Are the CD8 T cells of treated patients more expanded?* **Condition**: the treatment.

It opens with every field filled in where the names say enough, so the first press of
**Run** already answers the first question. It reads no gene.

To see single clones, use the map instead: color by `clone_size`, or search a clone in the
legend of `clone`.

---

## Clones, groups and samples

- **Clones**: the field that names each cell's clone. A cell without a value has no clone
  and is not counted. Found by its name: `clone`, `clone_id`, `raw_clonotype_id`,
  `IR_clonotype`, scRepertoire's `CTstrict`. While none is chosen, **Add receptors from a file…**
  stands beside it.
- **Groups**: the groups of cells told apart. The default is the field the cells are colored
  by, else the best field named like a cell type or cluster.
- **Samples**: the field a clone's size is counted within, and the replicate of the test. The default is
  the field named most like a capture: the sample, before the donor. Choose the **donor** to follow
  clones over a donor's samples: a clone in both blood and tumor is one clone only when both are
  counted together.
- **Condition**, **Reference** and **Adjust for**: [the test](#the-test-of-clones).

Under **More options**:

- **Cells** takes all cells, those the view shows, or those of a page. A clone's size
  counts its whole sample either way.
- **Expanded from**: from how many cells in one sample a clone is expanded. The default is 2.
- **Min cells per sample**: a sample with fewer cells of a group (with a clone) is
  left out of that group, and named in the result's **(i)**. The default is 100.

---

## The numbers of clones

**Show** switches the plot between three numbers. None of them moves with how many cells were
read, which most numbers in use for clones do.

| Show | What it is | What it is good for |
|---|---|---|
| **Same clone** | The chance that two of a group's cells in a sample are of one clone: Σn(n−1) / (N(N−1)), for clones of n cells of N (Simpson 1949, the form without bias) | The main number. The largest clones rule it. The axis is logarithmic |
| **Expanded** | The share of a group's cells in expanded clones, as it is expected were as many cells read in every sample as in the smallest one (exact, no cell is drawn; Hurlbert 1971) | Clones that are larger all over, not only the few largest. Neither number finds a change in many small clones well |
| **Shared** | How alike the clones of two groups are: 0 with none in common, about 1 for two parts of one population (Morisita 1959), averaged over the samples. A sample says it from 10 clones with 2 cells or more in one of the two groups; two groups without such a sample stay empty | Which cell types or tissues hold the same clones |

Why the plain share of expanded cells is not compared: with twice the cells read, more clones show a
second cell. In one tumor sample the share rose from 8% at 100 cells to 52% at 7,741 cells, and nothing but
the number of cells had changed. The **Samples CSV** has the plain share too (`expanded_as_read`).

{doc}`Composition <12_analysis_mode_composition>` run on a field of clone sizes has that fault. Its
result says so and points here.

---

## The test of clones

With a **Condition**, each group is compared between the conditions by itself, with the
samples as replicates. Cells and clones are never counted as replicates.

- Two numbers are tested, each by a linear model over the samples: **Same clone** on its
  logarithm, **Expanded** on its logit. Two conditions give a t-test, more an F-test. With a **Reference**
  each other condition is compared with it too.
- **Adjust for** takes fields of the samples out of the comparison (site, sex, age).
- **Pair samples** compares each sample, or donor, with itself where it has cells in several conditions. It needs 3.
- p-values are corrected over the groups, for each number by itself.
- A group with too few samples is not tested, and the table says why.
- Where several samples are of one donor, the result says so in amber and offers the donor as **Samples** by
  one press.

The change is told as *times the chance* (**Same clone**) and as the ratio of the odds (**Expanded**), the
second condition over the first, or over the reference.

---

## Results and export

- **Sidebar**: the plot, a point for each sample, and one line: how many groups differ,
  or how many expanded clones there are. Its **(i)** says what was counted, compared and left out, and how many
  cells have no clone and why.
- **Expanded view** (**Expand**): the plot, the table of the groups and the table of the largest clones, with their
  cells, their samples, the group most of their cells are of, and their CDR3 where the
  dataset has it.
- **CSV**: the table of the groups. **Samples CSV**: both numbers of every group in every
  sample. **Clones CSV**: every expanded clone. **Shared CSV**: every two groups.
  Columns: {doc}`09_exporting_analysis_results`.

Sessions save the options and the shown result.

---

## Options and defaults

<!-- options:clones -->
| Label | Default |
|---|---|
| Clones | The field named clone, clone_id, clonotype_id, clonotype or as scRepertoire names it (CTstrict), in that order |
| Groups | The coloring field when it is not named like a sample or a clone, else the best field named like a cell type, annotation, lineage or cluster |
| Samples | The field named most like a sample, library, donor or batch, in that order; else None |
| Condition | None |
| Reference | None |
| Adjust for | None |
| Cells | Automatic: the visible cells while the view hides any, else every open cell |
| Expanded from | 2 |
| Min cells per sample | 100 |
| Pair samples | Off |
| Multiple testing | BH |
<!-- /options:clones -->

---

## Beside scirpy and scRepertoire

Checked on 96,157 T cells of 14 patients (Wu et al. 2020), with the clones Cellucid makes of a file of receptors.

| | scirpy 0.26.1 | scRepertoire 2.2.0 |
|---|---|---|
| What a clone is | With identical nucleotides, the same V gene, all chains, and clones within a patient: the same clones, every size equal | `strict` also asks for the same J and constant gene. TRBC1 and TRBC2 are hard to tell apart in short reads, so it splits 1 clone in 46. `nt` asks for no gene, and agrees but for 33 clones. `aa` joins clones that differ in nucleotides, `gene` all with the same genes |
| Cells without a clone here | An alpha chain alone, and two cells in one droplet, get a clone | the same |
| Between donors | Never joined, when asked for | One name is one clone in every donor. In Cellucid's analysis nothing is counted between donors either way |
| Same clone | – | `inv.simpson` is 1/Σp², which counts each cell with itself. The two agree exactly once that is taken out |
| Shared | – | `morisita` is Horn's form (1966), which falls when fewer cells are read. Cellucid's is Morisita's own, as in R's `vegan` |

---

## Limits and edge cases

- A clone's size counts the **open** cells. On a subsample clones look smaller, and the
  result says how many cells are open.
- Below about 100 cells which clone was caught is mostly luck. A lower **Min cells per sample** shows more
  groups and says less of each.
- With 3 samples a side only large differences are found.
- `clonotype1`, `clonotype2` of Cell Ranger are numbered anew in every run. When such a field is used over several
  samples the result says so: nothing may be followed from one sample to the next.
- Similar but unequal receptors (networks, motifs) and the mutations of B cells are not looked at.

---

## References

- Simpson EH. Measurement of diversity. *Nature* 1949;163:688.
- Morisita M. Measuring of interspecific association and similarity between communities. *Mem Fac Sci Kyushu Univ Ser E* 1959;3:65–80.
- Hurlbert SH. The nonconcept of species diversity: a critique and alternative parameters. *Ecology* 1971;52:577–586.
- Horn HS. Measurement of “overlap” in comparative ecological studies. *Am Nat* 1966;100:419–424.
- Sturm G, et al. Scirpy: a Scanpy extension for analyzing single-cell T-cell receptor-sequencing data. *Bioinformatics* 2020;36:4817–4818.
- Borcherding N, et al. scRepertoire: an R-based toolkit for single-cell immune receptor analysis. *F1000Research* 2020;9:47.
- Wu TD, et al. Peripheral T cell expansion predicts tumour infiltration and clinical response. *Nature* 2020;579:274–278.

## Next steps

- {ref}`add-t-and-b-cell-receptors` (from a file of receptors to `clone` and `clone_size`)
- {doc}`12_analysis_mode_composition` (do the shares of the cell types differ?)
- {doc}`06_analysis_mode_differential_expression_de` (which genes set expanded cells apart: **Cut into ranges…** on
  `clone_size` makes the groups)
