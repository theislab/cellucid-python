# Analysis mode: Genome heatmap

**Audience:** wet lab + computational users (which cells are the tumor’s, and which gains and losses they carry)
**What you’ll learn:**
- How to go from cell types to a picture of gains and losses along the genome
- What a real change of a chromosome looks like, and what only looks like one
- How to find on the map the cells that carry a change

**Prerequisites:**
- A dataset of a tumor with gene expression, its genes named by symbol or Ensembl identifier
- A field of cell types or clusters in which some cells are surely normal

---

## What the Genome heatmap shows

Where a cell has an extra copy of a chromosome arm, the genes on it are expressed
a little more, all of them; where it has lost one, a little less. **Copy number**, a
method of Compute, averages neighboring genes along the genome and compares them
with normal cells you name. The Genome heatmap draws what it found: a row a group
of cells, a column a **window** of neighboring genes.

1. Open **Compute → Copy number**. Under **Normal cells** choose the cell types
   that are surely normal, such as T cells, macrophages and fibroblasts, and under
   **Rows** the field whose groups you want to compare. Press **Run**
   ({ref}`the method <compute-copy-number>`).
2. Press **Show** on its notification: the map is colored by the score, and this
   page opens on the result.
3. Press a square to color the cells by their mean on its chromosome arm.

The Genome heatmap has no Run of its own: it draws the result as it is, and
follows it. **Of** names the result; left alone, it is the newest. **Show** on any
result, under **Compute → Computed**, opens it here. With no result yet, a button
takes you to Copy number. When a result is out of date, the line above the plot
says so and its **(i)** says why: run Copy number again. One that only
{ref}`another version of Cellucid made <analysis-other-version>` still exports.

---

## Reading the picture

**Red is more than the normal cells, blue is less**, white the same. Solid lines
part the chromosomes, dotted ones their arms where there is room. The normal cells
stand below the others, under their own caption, where the rows are of the field
they were chosen from: they show how much color means nothing.

- **A whole chromosome or arm of one color** in a group of tumor cells is what a
  gain or a loss of DNA looks like.
- **A thin stripe** is more often a few neighboring genes switched on together: HLA
  genes on 6p in cells that present antigen, immunoglobulin genes on 2p, 14q and
  22q in plasma cells, a type’s own genes anywhere.
- **The same pattern in every group**, tumor or not, says the normal cells differ
  from the rest: choose more types of them, or types from every batch.
- **Two groups of one tumor with different arms** may be two clones. Look for them
  as below.

Where there are more windows than pixels, a column of the picture is the mean of
the neighboring windows that share it, never across two arms. Point at a square
for its place, its size and its change.

:::{important}
**It is an inference from expression: not a measurement of DNA, nor a diagnosis.**
No test is made. Hold what it says against the histology, a DNA assay or the known
changes of the tumor.
:::

---

## Finding a tumor’s clones

1. Press **Cluster by copy number** under the plot. A window says what will be
   computed, under which names, and about how long it takes: the cells’ neighbors
   by their copy number, their clusters (`leiden_cnv`) and a layout (`X_umap_cnv`).
2. Press **Compute**, and **Show** when it is done. The new layout is colored by the
   clusters, and the rows of this page are the clusters, arm by arm.
3. Read the rows. A tumor’s cluster departs on several arms, and the cells of the type
   the tumor grew from gather in it (compare the clusters with your cell types in
   **Composition**). A cluster that departs on one arm only and holds cells of every
   type is noise: a few genes of one place. Two of the tumor’s clusters that differ
   in an arm are two clones. Name them in the legend.

Not every clone comes apart: cells whose copy number differs little share a cluster.
In a section of a breast tumor with two sequenced clones, one cluster was one
clone’s alone (494 of its 502 cells in sequenced regions), and the others of the
tumor held cells of both.

The clusters and layouts you had stay. The button goes once all three are there;
remove one, and it is offered again. A result whose **Components** were left blank
has nothing to cluster by.

---

## Choosing what is drawn

- **Rows by**: the field whose groups are the rows. The field of the run is drawn
  window by window. Any other field, such as your clusters or the samples, is drawn
  by chromosome arm, from each cell’s own means, without a new run.
- **Groups** and **Chromosomes**: those drawn. The result keeps every one.
- **More options → Display → Order rows by**: as the field lists its groups, or
  those that differ most from the normal cells first.
- **More options → Display → Color limit**: the change that has the darkest color,
  a gain and a loss alike. Left blank, 99% of what is drawn lies within it, and
  the rest has the darkest color. Give two results one limit to compare their
  colors.

The change is a natural log fold change: 0.1 is about 10% more expression. A third
copy of an arm would be 0.41 if every gene followed its DNA and every cell of the
group had it; in real data it shows as less.

To see another field’s groups window by window, run Copy number again with that
field under **Rows**.

---

## The table, and exports

**Expand** opens the plot with a table: each group’s mean on every chromosome arm,
the one furthest from the normal cells first. Press a heading to sort by it, and an
arm to color the cells by it.

- **CSV**: every window of the groups and chromosomes shown, with the columns
  `group`, `chromosome`, `arm`, `start`, `end`, `genes` and `mean` (by another
  field, every arm, with how many `windows` it has in place of `genes`). The first
  lines, each starting with `#`, name the result and its gene positions, with their
  license and what to cite. Read it with `pd.read_csv(path, comment="#")` or
  `read.csv(path, comment.char = "#")`.
- **PNG, SVG**: the plot.
- **The whole result** is `uns['cnv']` of an AnnData you save, and each cell’s mean
  on every arm `obsm['cnv_arms']`.

An agent reads the page with `analysis_result`: the arms of each group, the ones
furthest from normal first.

---

## Options and defaults

<!-- options:genomeHeatmap -->
| Label | Default |
|---|---|
| Of | The newest Copy number result |
| Rows by | The field of the run |
| Groups | All |
| Chromosomes | All |
| Order rows by | Field |
| Color limit | 99% within |
<!-- /options:genomeHeatmap -->
