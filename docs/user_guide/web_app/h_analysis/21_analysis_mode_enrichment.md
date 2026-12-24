# Analysis mode: Enrichment

**Audience:** wet lab + computational users (what a list of genes means)
**What you’ll learn:**
- How to go from markers or a differential expression result to pathways and processes
- Which of the three methods to choose
- What NES, adjusted p, log2err and the leading edge say, and what they do not
- How the numbers compare to fgsea’s and decoupler’s

**Prerequisites:**
- A dataset loaded with gene expression, its genes named by symbol or Ensembl identifier
- Groups to compare: a field for {doc}`08_analysis_mode_genes_panel`, or two groups for {doc}`06_analysis_mode_differential_expression_de`; or gene programs ({ref}`compute-gene-programs`), which need no groups

---

## What enrichment shows

Marker genes and Differential expression answer with genes, and so do gene
programs. Enrichment asks what those genes have in common: which **gene sets**
(the genes of a pathway, a process, a response) are higher or lower in a group,
or how active a **pathway** or a **transcription factor** looks from the genes it
acts on.

1. Run **Marker genes** (every group against the rest), **Differential
   expression** (one comparison), or **Compute › Scores › Gene programs** (genes
   that move together, whatever the groups).
2. Open **Enrichment**, or press **Pathways in Enrichment** behind the **(i)** of a
   Differential expression result. **Of** names the result it reads: the one that ran
   last, until you choose.
3. Choose the **Gene sets**; MSigDB’s Hallmark sets of your data’s organism are
   already chosen.
4. Press **Run**. The plot shows the strongest sets of each group; **Expand**
   opens the table of all of them.

If the result it reads is missing or out of date, Run makes it first, as a step
of its own. If you have not opened that analysis yet, **Open Marker genes** above
Run takes you to it, so you see which groups it will compare; come back and press
**Run**. Gene programs take minutes, so Run never starts them: **Open Gene
programs** takes you to them, with their time before their own Run.

---

## The result it reads

Enrichment reads what the other analysis found for **every gene it tested**, not
only the genes it lists, and never reads the cells again.

- **Of Marker genes**: each tested group is a column, compared as Marker genes
  compared it (with the rest, or with its reference group). **Groups to test**
  takes some of them.
- **Of Differential expression**: one column, the comparison; a positive effect
  is higher in its first group.
- **Of Gene programs**: each program is a column, its genes by their **score** in
  it: how far above its mean a gene is where the program is used. **Programs**
  chooses among several results; left alone it is the one computed last. **Groups
  to test** takes some of the programs.

Of an analysis it reads the result in the Analysis panel, not one in a floating
window. When that result is run again with other numbers, its filters change the
gene list in use, or the groups it was made of are others now, the enrichment
says it is out of date and why. If you clear that result,
the enrichment stays as it is. Where {ref}`another version of Cellucid
<analysis-other-version>` made that result, **Run** computes it again first.
Program names follow: give a program a name
({ref}`Naming a program <compute-gene-programs>`) and the enrichment of it says
the name at once, with nothing run again.

What that result said of its cells holds here too: if it was computed on a
sample of the cells, or left groups out, the result line’s **(i)** says so.

---

## Method

| Method | Question | Use it when |
|---|---|---|
| **Ranked** (preranked GSEA) | Do a set’s genes gather at the top or the bottom of all genes? | You are in doubt. It uses every gene and needs no cutoff, so it finds sets whose genes all move a little |
| **Gene list** (over-representation) | Does the list of genes passing the cutoffs hold more of a set than chance would? | You have a list with a clear cutoff, and want to know what is in it |
| **Activity** (univariate linear model) | Do the targets of a pathway or a transcription factor move as its network says? | You want regulators, or pathways whose genes go both up and down |

Activity here is of a **group**, read from its gene result. For the activity of
**each cell**, to color or filter by, run **Compute › Scores › Activity**: the
same model on the same networks ({ref}`compute-ulm`).

Ranked and Gene list read gene sets; Activity reads a **network**, where each
target has a weight: positive when the pathway raises it, negative when it
lowers it.

---

## Gene sets and networks

Choose an entry of {doc}`20_gene_set_library`, or open your own GMT file or
network table. The first choice is Hallmark, or PROGENy for Activity, of the
organism your gene names look like.

- **Hallmark** (50 sets): broad, few overlaps, quick. A good first look.
- **Reactome**, **WikiPathways**: pathways, up to more than a thousand sets.
- **Gene Ontology**: the finest and largest; its sets overlap a lot, so
  neighbors in the table often say the same thing.
- **PROGENy** (14 pathways) and **CollecTRI** (transcription factors) are the
  networks.

Genes are found by name, by Ensembl identifier, by a former name, then ignoring
case ({ref}`how genes are matched <how-genes-are-matched>`). The line above Run says how
many your data hold where some are missing (`3,980/4,384 genes`), and the result line
how many were found; a low share means that the set list and the data are of other
organisms, or that the data hold only some genes.

:::{warning}
A matrix that holds **only the highly variable genes** has lost most genes of
most sets. Test a matrix with all genes: choose it under **Expression matrix** in
Marker genes or Differential expression.
:::

---

## Genes

Under **More options → Genes**:

- **Rank by** (Ranked): the test’s **score** (z or t), which weighs a difference
  by how sure it is, or the **log2 fold change** alone, which puts noisy, rarely
  expressed genes at the ends.
- **Genes that are** (Gene list, of Marker genes or Gene programs): higher or
  lower in the group or program. Of a Differential expression result each side has
  its own column.
- **Genes of a program** (Gene list, of Gene programs): how many of its genes the
  list takes, those of the highest scores. A program has no p-value a gene, so it
  has no cutoff but this one.
- **Max adjusted p**, **Min |log2FC|** (Gene list): empty, the list is every
  gene that passes the result’s own filters, not only the top ones it lists; a
  number here takes the place of that filter.
- **Background** (Gene list): what the list is compared with. **Tested genes** is
  every gene the result tested; **Tested genes in a set** only those that some
  set of the file has, as some web tools do.
- **Min cells expressing**: a gene expressed in fewer of the cells compared (of a
  comparison across samples, the cells of the samples it was tested on) is
  left out of the ranking and the background. The result line’s **(i)** counts
  them. Of gene programs, **Rank by**, the two cutoffs and this one are not asked.

---

## Test

Under **More options → Test**:

- **Min / Max genes in a set**: counted after matching, so of the genes your data
  have. Sets outside are left out and counted.
- **Min target genes** (Activity): the same for a network’s sources.
- **Score weight**, **First draws**, **Draws a level**, **Random seed** (Ranked):
  fgsea’s `gseaParam`, `nPermSimple`, `sampleSize` and the seed.

### How the p-values of a ranking settle

A ranking is tested in two steps. The **first draws** give every set its score
and a p-value from random sets of its size: the table and the plot appear. The
sets that no random set matched are then followed further, down to 1e-50. Until
then their p-values are gray in the table and say *refining* under the pointer.
No row moves while they settle. The result can be exported and saved once every
p-value has.

---

## Reading the numbers

| Column | What it says |
|---|---|
| **NES** | Normalized enrichment score: the score over the mean score of random sets of the same size, so sets of different sizes compare. Above 0: higher in the group |
| **Fold enrichment** | How many times more of the set’s genes the list has than chance would give |
| **Activity score** | The t-value of the source’s weights over the genes’ scores. Above 0: active in the group |
| **Adj. p** | The p-value corrected for the number of sets tested in that group (Benjamini-Hochberg) |
| **log2err** | How far the p-value of a ranking may be off, in powers of two: 0.1 is about 7 % |
| **Genes**, **In list**, **Targets** | The genes of the set your data have; how many of them are in the list |

Press a set to see the genes behind it, strongest first: the **leading edge** of
a ranking (the genes that make its score), the genes of the list, or the targets
that pull the score its way. Press a gene to color the cells by it, **Copy
genes** to take them, **Score as signature** to score the cells of the result by
them and compare the groups ({doc}`07_analysis_mode_gene_signature`).

:::{important}
**A tiny p-value is not a replicated finding.** A result that tested *cells* has
thousands of them, so its p-values are small for small differences, and the
enrichment inherits that. It says these genes move together in these cells, not
that another donor would show it. To claim a difference between conditions, run
Differential expression with **Replicates** and read its enrichment. Run it in
[each cell type by itself](06_analysis_mode_differential_expression_de.md#each-category-of-a-field) and the enrichment has a
column a cell type; of [several groups with a reference](06_analysis_mode_differential_expression_de.md#several-groups) it has a column a
comparison: what each infection does to the pathways, beside the others.
:::

Other things worth knowing:

- Many genes can share a score (genes seen in no cell of either group, for one).
  Their order among each other is the dataset’s. The **(i)** says how many are
  tied when it is more than 1 %.
- **No p-value**: too few random sets had a score on that side. A higher **First
  draws** may give one; where nearly every random set scores on the other side,
  none does, as in fgsea (`NA`), and the running score still shows the direction.
- **No gene ranks below 0**: a ranking with one side only (a list of markers
  already filtered to the higher ones) can only show sets that score higher.

---

## The plot

- **Several groups**: a dot for each set and group. Color is the effect (red
  higher, blue lower), area how small the adjusted p is. No dot: the set has no
  p-value in that group ([Reading the numbers](#reading-the-numbers)).
- **One group**: a bar for each set, pale where the adjusted p is over 0.05.

It shows the three strongest sets of every group (ten of one group);
**Display → Sets per group** changes it, and **Sets shown** keeps the higher or
the lower ones alone. Neither runs anything.

In a narrow panel a set's name stands over its marks, so a long name is read
whole. A saved figure is as high as its sets need.

Press a dot or a bar to open that set in the expanded view. Of a ranking, the
plot is then the **running score**: it walks down the ranked genes, rising at
each gene of the set and falling between them. A peak at the left says the set
gathers among the genes higher in the group. **All sets** goes back.

---

## Export and what to cite

- **CSV**: every set of every group with its numbers and all the genes behind it
  (`;` apart, by identifier). The first lines, each starting with `#`, say how
  it was tested, which library file it used, its version and license, and the
  paper to cite. Read it with `pd.read_csv(path, comment="#")` or
  `read.csv(path, comment.char = "#")`.
- **PNG, SVG, PDF**: the plot, with the gene sets, their version and license at its
  foot.
- **From code**: `viewer.analysis_result(analysis="enrichment", sets=["HALLMARK_HYPOXIA"]).result()`
  in Python and `cellucid_analysis_result(viewer, "enrichment", sets = "HALLMARK_HYPOXIA")` in R give
  the sets named in every group, or why one was not tested. An agent asked about a pathway reads the same.
- **Save AnnData with this state…** writes the result into the copy as
  `uns['enrichment']`: the settings, the library file with its version and
  license, and the CSV’s rows as a table ({ref}`the whole record <enrichment-in-a-file>`). Applying
  the session in Python or R writes the same.
- **History**: the step cites the method’s papers and the library file, and so do
  the methods text and the report made of it. The gene sets are a recorded
  option, by version, so a replay reads the same file.

---

## Compared with fgsea and decoupler

- **Ranked** is fgsea 1.40’s `fgseaMultilevel`: scores, set sizes and leading
  edges are the same, and p-values agree with `set.seed(1); fgsea(…)` within the
  error both state (`log2err`), because the random sets are other ones.
- **Gene list** is `fora`: the same overlaps and p-values.
- **Activity** is decoupler’s `ulm`: the same scores and p-values.

---

## Options and defaults

<!-- options:enrichment -->
| Label | Default |
|---|---|
| Of | The analysis that ran last; gene programs where neither has a result |
| Programs | The gene programs computed last |
| Method | Ranked |
| Gene sets | By the data's organism |
| Network | By the data's organism |
| Groups to test | All |
| Rank by | Score (z or t) |
| Genes that are | Higher |
| Genes of a program | 100 |
| Max adjusted p | The result's |
| Min \|log2FC\| | The result's |
| Background | Tested genes |
| Min cells expressing | 3 |
| Min genes in a set | 15 |
| Max genes in a set | 500 |
| Min target genes | 5 |
| Score weight | 1 |
| First draws | 1000 |
| Draws a level | 101 |
| Random seed | 0 |
| Sets shown | Both |
| Sets per group | 3, or 10 of one group |
<!-- /options:enrichment -->

---

## Next steps

- {doc}`20_gene_set_library` (the sets and networks, and a file of your own)
- {doc}`07_analysis_mode_gene_signature` (score a set’s genes in every cell)
- {ref}`Activity <compute-ulm>` (each pathway or factor in every cell)
- {doc}`09_exporting_analysis_results` (what each mode exports)
