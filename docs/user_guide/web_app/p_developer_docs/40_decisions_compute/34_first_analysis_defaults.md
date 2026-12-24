# Decision record: Compute, the first analysis's defaults

## At a glance

- **What it is.** Why the first analysis, run without changing a setting, uses the genes, the components and the
  neighbors it does: what was tried against them, on which data, and how to try another setting before changing one.
- **Where it lives.** `numerics/programs/hvg-flavors.js` (`USUAL_GENES`, `flavorOf`: Automatic) and, in
  `app/compute/methods/`, `highly-variable-genes.js`, `components.js` (`USUAL_COMPONENTS`, and what a result says of the
  elbow), `pca.js` and `neighbors.js`.
- **What binds it.** A default changes only by rules written down before the data that decide are opened, on data
  whose cell types do not come from clustering RNA, and not on blood alone ({ref}`compute-record-defaults-again`).
- **Numbers now.** No other choice of genes finds cell types better on every tissue: Pearson residuals with 2,000
  scaled genes gain up to 0.07 of neighbor purity on blood and most organs and lose 0.12 on the human cortex. The
  elbow of PCA lies at 3 to 8 components on fourteen datasets; its components alone lose up to 0.47.
- **Related.** What the methods compute and how they are held to scanpy: {doc}`15_prepare_methods`. The choices a
  person has: {ref}`Gene selection <compute-highly-variable-genes>` and {ref}`PCA <compute-pca>` in the guide.

(compute-record-defaults)=
## The first analysis's defaults, measured

### What it does now

| Step | Default |
| --- | --- |
| Gene selection, on counts | binomial deviance, 4,000 genes among those in at least 20 cells, every cell one batch |
| Gene selection, on logged values with no counts | seurat's dispersion, 4,000 genes, the same otherwise |
| PCA | 50 components of the log-normalized values, each gene centered and not scaled |
| Neighbors | 15, the cell itself counted, on all 50 components |
| Clusters | Leiden at resolution 1 |

The details of a PCA or ComBat result (*Before relying on it*), and its notes to an agent, say that the elbow is not how many
components to use. The (i) of Gene selection's **Flavor** and the guide say on which tissues another choice was better.

### Decisions and why

| Date | Decision | Why | Rules out |
| --- | --- | --- | --- |
| 2026-12-23 | On counts, deviance with 4,000 genes stays | None of three candidates passed the rules: their mean gain on the six deciding datasets was −0.04 (seurat, 2,000), −0.01 (Pearson residuals, 2,000, scaled) and −0.02 (Pearson residuals, 2,000, components of the residuals), where +0.02 was asked, and each was worse on both datasets of the brain | A default by what is best on blood |
| 2026-12-23 | On logged values, seurat with 4,000 genes stays | seurat with 2,000 genes, the same scaled, and cell_ranger with 2,000, scaled or not, were each worse on both datasets of the brain and gained nothing on average (−0.005 to −0.010) | 2,000 genes, as scanpy's tutorials take |
| 2026-12-23 | Gene selection by sample stays a choice | On four datasets of 2 to 24 samples it changed the purity by −0.002 to +0.009 on average, for eight settings | By sample wherever the data name one |
| 2026-12-23 | 50 components stay | 20 and 30 lose cell types where there are many, 100 loses purity where cells hold few counts (the table below) | A number read off the scree |
| 2026-12-23 | A result says what the elbow is not, and still marks it on the plot | It names the largest differences between the cells, and small cell types differ on the later components. "The variance flattens after component 6" was read as advice | The sentence that named the elbow alone; a number of components proposed in its place: two other rules, tried on the four datasets that chose the candidates, were no better: the largest gap says 2 to 5, and the edge of pure noise 100 or more |
| 2026-12-23 | The tissues where Pearson residuals did better are said in the (i) of Flavor and the guide | It is a choice a person can make knowing the tissue, which the app does not | Choosing the flavour by a guess at the tissue |

(compute-record-defaults-measured)=
### Measurements that justify it

**The gain over the defaults on counts**, as neighbor purity / share in own clusters: the mean over ten random halves of
the cells, both settings on the same halves. The first six datasets decide. The types of the heart and the fetal organs
come from clustering RNA, and the last four chose the candidates.

| Dataset | The defaults | seurat 2,000 | Pearson 2,000, scaled | Pearson 2,000, residual PCA |
| --- | --- | --- | --- | --- |
| Marrow, by protein | 0.77 / 0.53 | +0.01 / +0.02 | +0.06 / +0.08 | 0.00 / −0.01 |
| Blood, 162k, by protein | 0.84 / 0.60 | **−0.004 / +0.05** | +0.02 / +0.13 | **−0.03 / +0.01** |
| 5 cell lines, by genotype | 1.00 / 1.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 |
| 97 cell lines, by genotype | 0.97 / 0.77 | +0.03 / +0.11 | +0.01 / +0.01 | **−0.02 / −0.05** |
| Mouse cortex, by Cre line | 0.88 / 0.77 | **−0.02 / −0.01** | **−0.02 / 0.00** | **−0.03 / −0.01** |
| Human cortex, spots by layer | 0.60 / 0.36 | **−0.24 / −0.21** | **−0.12 / −0.08** | **−0.05 / −0.08** |
| Heart, cells and nuclei | 0.65 / 0.30 | **−0.02 / +0.04** | +0.07 / +0.16 | +0.02 / +0.09 |
| Fetal organs | 0.64 / 0.19 | **−0.01 / +0.04** | +0.04 / +0.06 | **−0.08 / −0.01** |
| PBMC 10k | 0.73 / 0.60 | +0.03 / +0.09 | +0.04 / +0.12 | +0.05 / +0.07 |
| PBMC 5k | 0.68 / 0.54 | +0.05 / +0.03 | +0.05 / +0.01 | +0.06 / +0.03 |
| Blood, sorted | 0.88 / 0.90 | **−0.07 / −0.06** | +0.02 / +0.05 | +0.04 / +0.05 |
| Pancreas | 0.95 / 0.79 | +0.02 / +0.02 | +0.02 / +0.11 | 0.00 / +0.01 |

Bold: a purity below the defaults' by more than the standard deviation of the ten differences. *Neighbor purity*: of a
cell's 14 neighbors with a known type, the share of its own. *Share in own clusters*: of a type's cells, those in clusters
where it is more than half. Both are means over the types of 20 cells or more, each type counting the same.

**On logged values**, against seurat with 4,000 genes, the same two numbers:

| Logged values | Marrow | Blood | 97 cell lines | Mouse cortex | Human cortex | Heart | Fetal organs |
| --- | --- | --- | --- | --- | --- | --- | --- |
| seurat 4,000 (the default) | 0.78 / 0.53 | 0.84 / 0.65 | 0.98 / 0.84 | 0.86 / 0.74 | 0.40 / 0.17 | 0.64 / 0.33 | 0.65 / 0.22 |
| seurat 2,000 | **−0.004 / −0.01** | **−0.02 / −0.03** | +0.01 / +0.06 | **−0.01 / 0.00** | **−0.05 / −0.01** | **−0.02 / −0.01** | **−0.03 / +0.01** |
| seurat 2,000, scaled | +0.04 / +0.11 | 0.00 / +0.07 | 0.00 / +0.04 | **−0.04 / 0.00** | **−0.04 / +0.05** | +0.04 / +0.11 | **−0.01 / +0.03** |
| cell_ranger 2,000 | 0.00 / −0.02 | +0.01 / +0.05 | +0.01 / +0.06 | **−0.01 / 0.00** | **−0.07 / 0.00** | +0.01 / 0.00 | **−0.02 / +0.01** |
| cell_ranger 2,000, scaled | +0.04 / +0.11 | +0.01 / +0.08 | 0.00 / −0.03 | **−0.03 / 0.00** | **−0.05 / +0.02** | +0.05 / +0.12 | 0.00 / +0.03 |

**Other numbers of components**, with the default genes, against 50; the same two numbers:

| Dataset | the elbow's | 20 | 30 | 100 |
| --- | --- | --- | --- | --- |
| Marrow, by protein | **−0.11 / −0.03** | **−0.03 / −0.01** | **−0.01 / 0.00** | **−0.004 / −0.02** |
| Blood, 162k, by protein | **−0.28 / −0.23** | **−0.04 / −0.04** | **−0.02 / 0.00** | **−0.005 / −0.04** |
| 5 cell lines, by genotype | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 |
| 97 cell lines, by genotype | **−0.47 / −0.68** | **−0.11 / −0.33** | **−0.05 / −0.18** | +0.04 / +0.19 |
| Mouse cortex, by Cre line | **−0.07 / −0.16** | **−0.02 / −0.03** | **−0.01 / 0.00** | +0.01 / 0.00 |
| Human cortex, spots by layer | **−0.19 / −0.07** | +0.04 / 0.00 | +0.02 / 0.00 | **−0.04 / −0.01** |
| Heart, cells and nuclei | **−0.31 / −0.16** | **−0.06 / −0.07** | **−0.04 / −0.06** | +0.01 / +0.03 |
| Fetal organs | **−0.12 / −0.06** | **−0.04 / −0.02** | **−0.02 / −0.01** | +0.01 / 0.00 |
| PBMC 10k | **−0.10 / −0.09** | +0.01 / +0.03 | +0.01 / +0.03 | **−0.04 / −0.01** |
| PBMC 5k | **−0.08 / −0.07** | +0.01 / 0.00 | +0.01 / −0.01 | **−0.02 / −0.01** |
| Blood, sorted | +0.06 / +0.06 | +0.04 / +0.06 | +0.02 / +0.02 | **−0.05 / −0.04** |
| Pancreas | **−0.17 / −0.30** | **−0.02 / −0.05** | **−0.01 / −0.04** | 0.00 / +0.01 |

On the 97 cell lines 75 have clusters of their own with 50 components, 10 with the elbow's and 93 with 100.

**Why the brain differs** (looked at after the rules had answered). On the spots of the human cortex the genes Pearson
residuals and seurat take are in fewer than 1 % of the spots (the median gene), those of the deviance in 23 %: the layers
differ by genes that are common. How many genes are taken matters less there: deviance with 2,000 loses 0.01, Pearson
residuals with 4,000 still 0.08.

**Time**, on 2026-12-23. PCA of 841,922 fetal cells took 95 s with the defaults, 18 s with seurat's 2,000 genes, 51 s with Pearson
residuals' scaled and 57 s with components of the residuals (median of three, eight CPUs), so no default was kept for its
speed. Selecting genes takes 3 to 7 s with any.

**The app and the sweep agree.** The sweep ran scanpy, scry's formula, exact neighbors and igraph's Leiden. The
app, on four of the datasets and four settings each, gave the same purity to 0.0003, and shares within 0.013 of the
range of the sweep's seeds.

**What was published.** Zhao et al. 2025 ([10.1186/s13059-025-03887-x](https://doi.org/10.1186/s13059-025-03887-x)) compared 47
selections on 19 datasets with a truth from sorting or a second modality and found none best on all, as here; it tested
neither the deviance nor scaling. Townes et al. 2019 ([10.1186/s13059-019-1861-6](https://doi.org/10.1186/s13059-019-1861-6)) and
Germain et al. 2020 ([10.1186/s13059-020-02136-7](https://doi.org/10.1186/s13059-020-02136-7)) found the deviance best on mixtures of
sorted blood cells; Germain et al. also tested this elbow and advise against it. Lause et al. 2021
([10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7)) found Pearson residuals best on such a mixture.

(compute-record-defaults-again)=
### Before changing a default: how to measure again

1. **Write the rules first**, with the time: the candidates, one main measure, the gain that is worth a change, what decides
   when two measures disagree. The rules used here: on the deciding datasets a mean gain in purity of at least 0.02; above 0
   over those that are neither blood nor marrow; on no dataset worse by more than the standard deviation of its ten
   differences; no type loses the clusters it has today; and the share in own clusters does not fall.
2. **Take data the candidates were not chosen on**, and keep every dataset whatever it says. Those below have been used for this
   decision: a new candidate needs others beside them.
3. **Vary one setting at a time** around the defaults, then try the few best together. Compare on the same ten halves of the cells
   (drawn without replacement), and on all cells with ten seeds of Leiden, never on one run.
4. **Run the finalists in the app**, and time them on a dataset of a million cells or so.
5. Change this page, the (i) of Flavor, the guide and the tutorial's numbers with the default.

| Dataset | Cells | Types | Truth | Source |
| --- | --- | --- | --- | --- |
| Marrow | 89,099 | 18 | surface protein, gated by hand | GSE194122 |
| Blood | 161,764 | 17 | surface protein, gated by hand | GSE164378 |
| 5 cell lines | 3,918 | 5 | genotype | `LuyiTian/sc_mixology` on GitHub |
| 97 cell lines | 14,473 | 97 | genotype | MIX-seq, [10.1038/s41467-020-17440-w](https://doi.org/10.1038/s41467-020-17440-w) |
| Mouse cortex | 23,175 | 10 | the Cre line and the layer cut out | GSE115746 |
| Human cortex | 47,632 spots | 7 | the layer, drawn on the tissue | [10.1038/s41593-020-00787-0](https://doi.org/10.1038/s41593-020-00787-0) |
| Heart, cells and nuclei | 60,000 drawn at random | 27 | the authors' types, from RNA | [10.1038/s41586-020-2797-4](https://doi.org/10.1038/s41586-020-2797-4) |
| Fetal organs | 60,000 drawn at random | 79 | the authors' types, from RNA | [10.1126/science.abo0510](https://doi.org/10.1126/science.abo0510) |
| PBMC 10k and 5k | 7,798 and 4,193 | 13 and 12 | surface protein, gated by hand | 10x Genomics, CC BY 4.0 |
| Blood, sorted | 8,494 | 7 | sorted by antibody, each type a run of its own | [10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049) |
| Pancreas | 8,569 | 11 | the authors' types, from RNA | GSE84133 |

Cells of fewer than 200 genes, or of 20 % or more mitochondrial counts, were left out first (spots by genes only). In every
dataset a cell's total is the sum of its counts over the matrix: no file declared a total or had a column named like one. The
rules as they were written, the scores of every clustering and the scripts are in the maintainers' measurement record
`defaults` of 2026-12-23; one command there fetches the data and makes every table again.

### Known limits and open items

- The brain is known by plate-sequenced cells and by spots of tissue, not by droplets of nuclei, the commonest data of the
  brain today. The two may differ from it, or the few counts of a spot may matter more than the tissue: PBMC 10k thinned to the
  counts of the sorted cells took seurat's gain from +0.03 to 0.00, which decides neither way.
- 15 neighbors were compared with 30 on the four datasets that chose the candidates only.
- No dataset has real stages of a continuous process.
- The five cell lines are told apart by every setting and decide nothing.
- With the default genes, scaling them, or taking each gene by the better of its ranks by the deviance and by Pearson
  residuals, changed the purity by −0.02 to +0.03 and by −0.01 to +0.01: neither is worth a method.
