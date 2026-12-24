# Analysis mode: Samples

**Audience:** wet lab + computational users, before comparing groups of donors
**What you’ll learn:**
- How alike the samples of a study are, by the expression of each cell type and by their shares of the types
- Which of the samples' fields (condition, sex, site, kit) explain what separates them
- What to take out of a comparison, and how

**Prerequisites:**
- A dataset loaded
- A categorical field that says which sample or donor each cell is of, with at least 3 of them
- Gene expression, for the maps by expression; without it, a field of cell types

---

## What Samples answers

*What sets my donors apart, and is it what I want to compare?*

Two groups of donors may differ by more than the condition: by sex, by the
site they were collected at, by the kit, or only by how deeply they were
sequenced. A comparison that does not know this finds the genes of the kit.
Samples shows it before the comparison: each sample is a dot, near those it is
like, and a table says how much of the picture each field explains.

One **Run** answers for every cell type at once, and once more for the
samples' shares of the types.

---

## Samples, cell types and fields

The three fields above **Run**:

- **Samples**: the field that names each cell’s sample or donor. The default is
  the field named most like a sample, library, donor, patient or batch, in that
  order. The sample comes before the donor: the control and the stimulated sample
  of one donor are two dots, or neither the condition nor a stray sample shows.
- **Cell types**: a map is made within each of its categories, for donors with
  other shares of the types would otherwise seem to differ in expression.
  *None (all cells as one)* makes one map of all cells.
- **Fields**: what may explain where the samples lie. *Automatic* takes every
  field that says something of the samples: one value in all cells of a sample,
  more than one value over the samples and, of categories, at most half as many
  as there are samples. A field of more categories tells nearly every sample
  from every other, so it would seem to explain anything: it stays in the list
  and cannot be chosen, with that reason (`8 categories for 12 samples`). **Several…** names
  them by hand; one that is not of the samples is then refused by its name.
  *Add facts from a table…* puts what you know of the samples and the file does
  not (age, sex, outcome) on the cells ({ref}`add-facts-from-a-table`).

Fields that part the samples alike (a tissue and its ontology term) are one
row, under the name that is least like an identifier; the others are in the
row's tooltip.

**Molecules** and **Cells**, how many of each a sample has, are always among
the rows. They are no field of the file, and often explain more than one.

### Cells

Under **More options → Cells**:

- **Cells**: all cells, the cells the view shows, or the cells of one highlight
  page ({ref}`its visible cells <a-page-while-cells-are-hidden>`). **Automatic**,
  the default, is the cells the view shows while it hides any, else all
  ({ref}`which cells a run takes <which-cells-a-run-takes>`).
- **Min cells per sample**: a sample with fewer cells of a type, or with
  fewer than 1,000 molecules in them, is not on that type's map: its values are
  mostly noise. The result says how many were left out. Where genes are read
  for some of the open cells, a sample with enough cells and too few of them read
  is told apart: `15 of 25 samples` ({ref}`samples and groups that are not read <samples-and-groups-not-read>`). The map
  of the shares is of every open cell.

Under **More options → Map**: the expression matrix (Automatic: the file's counts,
as in [Differential
expression](06_analysis_mode_differential_expression_de.md#de-expression-matrix)),
how many of the most variable genes a map is made of (500), and how many
components are computed (5).

---

## Reading the result

The line under **Run** says how many samples are on the map shown and how much a
field explains of one of its first two components. **Show** changes the map (a
cell type, or *Cell type shares*) and **Color** the field that colors the dots;
neither reads anything again. The map of the cell type with most cells is shown
first, colored by the field that explains most.

- **The map.** Two samples near each other have alike expression. The axis
  titles say how much of the samples' differences each component holds. Point at
  a dot for the sample's name, its fields, its cells and molecules.
- **What explains it.** A row a field, a column a component: how much of the
  component the field tells, in percent. The field that tells most is first.
- **Which fields go together** (in the expanded view): the same for every two
  fields. Two that say nearly the same (condition and site, when each site
  collected one condition) cannot be told apart by any model.

A picture lower than its rows (a panel of a figure page) shows the fields that
tell most, and says `13 of 49`; a cell too small for its number is its color
alone. The **Explained CSV** holds every one.

A field *explains* a component when it tells more than half of it, and when a
field that says nothing would seldom tell as much: among six samples and five
fields some field tells most of anything, and the line then says *too few to
say why*. The numbers of the table are shown whatever they are.

The **(i)** beside the line says it in sentences: what explains the first two
components, which samples lie far from the rest, which fields go together, which
samples and fields were left out and why.

A **far sample** (more than 5 standard deviations from the middle of the
samples, by the median distance, on one of the first two components, from 10
samples on) is named and never left out: look at its cells and its quality, and
decide. More than a tenth of the samples out there together are a group, and the
table says which field it is. One far on another map than the one shown is named
too, with that map: a sample short of one cell type lies far by its shares, and
among the dots of the largest type like any other.

### Adjust for it

When a field explains one of the first two components, the result offers **Adjust for** it. It opens [Differential
expression](06_analysis_mode_differential_expression_de.md) with these samples
as its **Replicates** and the field in **Adjust for**, so that the comparison
takes it out; whatever else you set there stays. Do not adjust for the field you compare.

If **Molecules** or **Cells** explains the samples, no field can be adjusted
for: prefer the quasi-likelihood test (**Test** in Differential expression),
which weighs each sample by its depth, and read the genes of low expression with
care.

---

## The files

- **CSV** of the result: a row for every sample of every map, with its cells,
  its molecules, its fields and its place on each component. A sample genes were
  read for too few cells of has its fields, and nothing else.
- **Explained CSV** (expanded view): how much of every component each field
  explains, for every map.
- **Weights CSV** (expanded view): how much of each component every gene, or
  cell type, is: which genes separate the samples.

A session keeps the result with the maps as they were made.

---

## How it is computed

**By expression.** The raw counts of a sample's cells of the type are summed.
Genes are kept as edgeR's `filterByExpr` keeps them for a smallest group of a
third of the samples (at least 3): what sets samples apart is often expressed in
a part of them only, and a filter that asks for a gene in every sample would
leave it out. The samples are normalized by TMM and turned into log2 counts per
million with a prior count of 2, and the 500 genes of largest variance over the
samples (the rule of DESeq2's `plotPCA`) are centered. The map is their
principal components. Where the file has no counts, each sample's mean
of the values is taken as it is, over the same number of genes.

**By shares.** The centered log-ratio of `cells + c` over the types, `c` being
0.5 in a sample of the average size and in proportion to its size in the others,
as {doc}`Composition <12_analysis_mode_composition>` takes it, and the same
components. A component can be one cell type's: a sample's shares sum to 100%, so where
one type is much more common in some samples, every other share is lower there. The
result's **(i)** says so (`Shares sum to 100%`), and Composition can test
{ref}`the others without it <composition-without-a-type>`.

**How much a field explains** is the adjusted R² of a linear model of the
component by the field alone, as R's `summary(lm(component ~ field))` gives it;
less than 0 is shown as 0. Between two fields of categories it is the square of
Cramér's V with Bergsma's correction. A field is said to explain a component
when it tells more than half of it and a field that says nothing would tell as
much, of one of the first two components and among all the rows tried, in fewer
than 1 study of 20 (the model's F test, Bonferroni). No p-value is shown: the
map is to look at, and the comparison is the test.

The map agrees with R's `prcomp` on edgeR's log-CPM, and the shares explained
with `lm`, to 9 digits; the web app's test suite holds both.

**Cite:** edgeR for the normalization (Robinson et al., *Bioinformatics* 2010;
Chen et al., *Nucleic Acids Research* 2025).

---

## Edge cases

- **Fewer than 3 samples** with enough cells of a type: that type has no map, and
  the expanded view's table says why.
- **Too few counts**: where no gene has enough of them in a third of the samples,
  the type has no map either. Choose a field of broader cell types.
- **Samples all alike**: no component can be made; said in the same place.
- **A number that is a category in the file** (an age written as text) is taken
  as categories. Make it a number in the file to see its line.
- **A dataset opened as a subset** is mapped by the open cells, and says so.

---

## Next steps

- {doc}`06_analysis_mode_differential_expression_de` (compare groups of samples, with a field taken out)
- {doc}`12_analysis_mode_composition` (compare the samples' shares of the types)
- {doc}`09_exporting_analysis_results`
