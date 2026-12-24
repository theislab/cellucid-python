# Analysis mode: Communication

**Audience:** wet lab + computational users (which cell types may talk to each other, and by what)
**What you’ll learn:**
- How to go from cell types to the ligands and receptors they express together
- How to read the two plots, and the two ranks behind them
- What two conditions side by side say, and what they do not

**Prerequisites:**
- A dataset loaded with gene expression, its genes named by symbol or Ensembl identifier
- A field of cell types or clusters

---

## What Communication shows

A cell type **sends** when it expresses a ligand, and another **receives** when it
expresses the receptor of that ligand. **Ligand-receptor**, a method of Compute,
ranks every such pair for every two cell types. Communication draws what it
found.

1. Open **Compute → Ligand-receptor**, check its cell types and its list of pairs,
   and press **Run** ({ref}`the method <compute-liana>`).
2. Press **Show** on its notification, or open **Communication**. The plot counts
   the interactions of every two cell types.
3. Press a square to see which ligands and receptors they are.

Communication has no Run of its own: it draws the result as it is, and follows
it. **Of** names the result; left alone, it is the newest. **Show** on any result,
under **Compute → Computed**, opens it here. With no result yet, a button takes you
to Ligand-receptor. When a result is out of date, the line above the plot says so
and its **(i)** says why: run Ligand-receptor again. One that only
{ref}`another version of Cellucid made <analysis-other-version>` still exports.

An **interaction** here is one ligand and one receptor, from one cell type to
another. A partner made of several proteins is a **complex**, written as its genes
with `_` between them (`ITGA4_ITGB1`).

---

## Pairs of types

**Show → Pairs of types** draws a square for every two cell types: a sender a row,
a receiver a column. The stronger the color, the more interactions pass. Types
can send to themselves, on the diagonal.

Only interactions with a **specificity rank** up to 0.05 are counted, so a type
that expresses many genes everybody expresses does not stand out for it. The line
above the plot says how many that is: *702 of 3,119 interactions*. Change the
limit under [Interactions shown](#interactions-shown).

Press a square: From, To and Show change to that pair’s interactions.

---

## Interactions

**Show → Interactions** draws the strongest ones, each a row.

- **From** and **To** choose the types that send and that receive.
- **Rank by**: **Magnitude** for the strongest, **Specificity** for those most
  particular to their two types, or CellPhoneDB’s mean expression.
- **Top** is how many are drawn. Across them stand the pairs of types they are
  strongest in, at most as many.

With several pairs of types each is a dot: the stronger its color, the higher the
magnitude; the larger, the smaller the specificity rank. An interaction that
passes in one pair is drawn in every pair shown, so a small faint dot says that
it is there too, and weak. No dot: too few of the cells of one of the types express it. With one
pair of types the plot is bars.

Press a dot or a bar, then **Color by** one of its genes to see on the cells who
expresses it.

---

## Interactions shown

Under **More options → Interactions shown**, for both plots:

- **Max specificity rank**: 0.05; empty for every interaction.
- **Ligand or receptor**: only the interactions of the genes you name, or of a
  complex that holds one of them. Give several apart by commas, spaces or lines.

Neither changes the result: it keeps every interaction.

---

## Reading the ranks

| Column | What it says |
|---|---|
| **Magnitude rank** | How strongly the ligand and the receptor are expressed. Small is strong |
| **Specificity rank** | How particular that is to these two types. Small is particular |
| **Mean** | The mean of the two genes’ mean expression, the ligand’s in the sender and the receptor’s in the receiver |
| **CellPhoneDB p** | The share of shuffles of the cell types whose mean is as high |

Both ranks join several published scores
({ref}`LIANA’s consensus <compute-liana>`). A strong magnitude alone may be a pair
every type expresses; a strong specificity alone, a pair at a low level. What is
strong in both is worth a look.

:::{important}
**It says which pairs stand out in these cells. It is not evidence that the cells
signal**: it reads RNA, not proteins, distance or response. The ranks are not
p-values, and CellPhoneDB’s p is no test across donors: more cells make it
smaller.
:::

---

## Two conditions side by side

To look at two conditions, compute a result for each, then draw them together:

1. In **Ligand-receptor**, under **More options → Cells**, choose one condition: its
   category of the field that holds the conditions, or a highlight page of its
   cells. Run, then do the same for the other condition.
2. In **Communication**, choose one under **Of**, and the other under **More
   options → Compare → Second result**.

The pairs of types stand as two blocks of columns with one color scale, blank
where a condition has no such cell type; of the interactions, each pair of types
has a column for each result. A result of one condition is called by it, one of
several by its own name.

:::{warning}
These are **two rankings, not a test**. Each result ranks its own interactions
against each other, so a larger count or a smaller rank in one condition does not
show a change: a condition with more cells, or with another mix of types, can look
stronger for that alone. To test a gene between conditions, use Differential
expression with **replicates**.
:::

---

## The table, and exports

**Expand** opens the plot with a table: the pairs of types with their counts, or
every interaction that passes, the strongest first. Press a heading to sort by it,
and a gene to color the cells by it; a complex is colored by its gene of the lowest
mean, the one that limits it.

- **CSV**: what the table lists. Of interactions, every column of LIANA’s table.
  The first lines, each starting with `#`, name the result and its list of pairs,
  with the list's license and what to cite. Read it with `pd.read_csv(path, comment="#")` or
  `read.csv(path, comment.char = "#")`.
- **PNG, SVG, PDF**: the plot.
- **The whole result** is `uns['liana_res']` of an AnnData you save, and LIANA’s
  own plots read it there.

An agent reads the page with `analysis_result`, and any rows of a result with
`compute_interactions`, whether the page is open or not.

---

## Options and defaults

<!-- options:communication -->
| Label | Default |
|---|---|
| Of | The newest Ligand-receptor result |
| Show | Pairs of types |
| From | Every type |
| To | Every type |
| Rank by | Magnitude |
| Top | 20 |
| Max specificity rank | 0.05 |
| Ligand or receptor | None |
| Second result | None |
<!-- /options:communication -->
