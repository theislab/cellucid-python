# Field selector UX

**Audience:** everyone (users selecting fields; computational users debugging “where did my column go?”)  
**Time:** 15–25 minutes  
**What you’ll learn:**
- Where field selection lives in the UI (and how it behaves in multiview)
- How obs field dropdowns differ from gene expression search
- What **Duplicate / Group / Cut / Rename / Delete / Clear** actually do
- How **Deleted fields** restore + **Delete for good…** work (soft delete vs purge)
- What the mark **renamed** means and why renames don’t break loading

---

## Where the field selector lives

All field selection for coloring happens in the left sidebar:

- **Coloring & filtering** → the three selectors:
  - **Categorical fields**
  - **Numeric fields**
  - **Gene expression**

The legend and related controls appear underneath in the **Legend** section.

:::{important}
In multiview (live + snapshots), the sidebar controls apply to the **currently active view**.

If you’re in Grid compare, click a panel first to make it the active view, then pick a field.
:::

```{figure} ../../../_static/screenshots/web_app/field-selectors-three-routes.png
:alt: The Color by heading with its (i), above the three field selectors stacked in order — Categorical fields holding clusters, Numeric fields holding None, and an empty Gene expression search box — the Categorical fields row followed by five small icon buttons, the Numeric fields row by five and the gene row by four, with the pointer pressing the first selector.
:width: 504px

The three selectors, in the order they appear. The small buttons to the
right of each are **Clear**, **New field from this one** (a menu, below),
**Rename** and **Delete**, and on the two obs rows also **Export** (the field as a
CSV of obs names and values, {doc}`../f_highlighting_selection/03_highlight_ui`);
they are grayed out until that selector holds a field, which is why they look
inert on the two empty rows here.
```

:::{tip}
The buttons are icon-only, and their meaning lives in the tooltip rather than a
label. Hovering the plus on the categorical row shows
`New field from this categorical field`.
:::

---

## The “one active field” rule (obs vs gene expression)

At any moment, **only one source drives coloring**:

- an **obs** field (categorical *or* continuous), or
- a **gene expression** (var) field.

When you select something:
- picking a gene clears the obs dropdown selections,
- picking an obs field clears gene selection,
- choosing **None** clears the active field (legend hides).

### What a dataset opens colored by

A built-in sample opens as its starting view colors it. Any other dataset
(your own file or folder, a link, a served object) opens colored by its best
categorical field, shown in **Categorical fields** like any choice, and its
history starts from it (it is not a step). The field is chosen by its name,
compared in one spelling (lower case, any punctuation as `_`, so `Cell Type`,
`cell.type` and `CellType` are alike), in this order:

1. a cell type: `cell_type`, `celltype`, then any name holding *cell type*
   (`author_cell_type`, `predicted.celltype.l2`) and `cell_ontology_class`;
2. another annotation: `*annotation*`, `ann_level_*`, `majority_voting`,
   `predicted_labels`, `labels`, `cell_state`, `*subtype*`;
3. a lineage or compartment: `*lineage*`, `*compartment*`, `cell_class`,
   `broad_cell_type`, …;
4. clusters: `ident`, `leiden`, `louvain`, Cell Ranger's `*graphclust`,
   `seurat_clusters`, `clusters`, then those with a resolution or another word
   after the name (`leiden_0.5`, `louvain_Alpha`), `*_snn_res.*`, …;
5. the tissue or organ, then a condition (`condition`, `disease`, `treatment`,
   `development_stage`, …), then the cell-cycle phase.

Within one rank, the second level of a hierarchy comes first, then the first,
then deeper (`predicted.celltype.l2` before `.l1` and `.l3`), then the file's
order. A field with one category is skipped, and so is one that leaves most
cells without a group (a clustering of one cell type) while there is another.
Never chosen: a field named like
a sample or where it came from (`donor`, `patient`, `sample`, `orig.ident`,
`library`, `batch`, `plate`, `assay`, …), an id or barcode, or a quality flag
(`doublet`, `is_*`, `pass_qc`, …).

With none of those names, the first other categorical field with 2 to 66
categories is used (66 is how many colors the category palette designs;
beyond them the colors are generated and harder to tell apart). With none
at all, the dataset opens with **None**. The composition and dot plot analyses
take their **Cell types** / **Group by** and **Samples** defaults from the same
ranks.

---

## Obs dropdowns (Categorical fields and Numeric fields)

### What you’ll see

Each obs dropdown always includes:
- **None** (clears that selector)
- a list of available fields of that kind

A name longer than the select shows whole when you point at the select or go to
it with the keyboard, and in the open list ({ref}`names-shown-whole`).

If there are no fields of a kind, the dropdown shows an empty-state label:
- **None to choose** in **Categorical fields**
- **None to choose** in **Numeric fields**

### The mark **renamed**

While a field you renamed is chosen, **renamed** stands beside the select's
label. Point at the mark to read the field's original name, which a screen
reader says with the select. A renamed gene has the mark too, beside **Gene
expression**.

This is not cosmetic: the app keeps the original key internally so it can still load data correctly after a rename.

A field you made (a copy, a group, a column from highlight pages) has no
original name: its name is whatever you call it now, so a rename shows no mark,
before and after the session is saved and opened again.

:::{note}
**The open list shows the names as they are now.** To see what a renamed field
used to be called, choose it and point at **renamed**, or look at the
`Original: <old name>` tooltip of the **gene search results** and of the rows in
the **Deleted fields** panel.
:::

---

## Gene expression selector (searchable dropdown)

Gene expression is usually a long list (thousands of genes), so the UI is a search box:

- Click in **Gene expression** → results dropdown opens
- Type (or paste) to filter genes by substring match, ignoring letter case
- Click a result to load and activate it

A gene name is matched as it is written: a dot is a character like any other
(`AC058791.1`, `RP11-34P13.7`). An Ensembl accession typed with a version
(`ENSG00000141510.17`) also finds the same accession listed without one or
with another version, since the version numbers a release of the annotation,
not another gene; gene sets pasted into Gene signature or Dot plot are matched
the same way.

(common-gene-names)=
#### Common names: PD-1, CD20, HER2

A gene can be typed by the name people use for it. `PD-1` lists **PDCD1** with
`PD-1` beside it, `CD20` lists **MS4A1**, `HER2` **ERBB2**, `p53` **TP53**; the
full name of the gene is the row's tooltip. The names are those the gene name
committees keep (HGNC for human, MGI for mouse), and the table is the one of
your data's organism.

- **A gene named exactly so comes first**, then the genes the name is of, then
  the genes whose names hold the letters.
- **A name of several genes is never guessed.** `CD25` is a name of IL2RA and of
  ISG20: both are listed, a line says so, and `Enter` waits for you to choose.
- **A name whose gene is not in your data** says which gene it is (**“CD20” is
  MS4A1, which is not in this dataset**), and `Enter` takes no other in its place.
- Dashes, spaces and capitals do not matter (`pd1`, `TNF-α`, `IFN-gamma`), though a name
  written exactly as you typed it goes before one that differs in them, and so does
  one that goes on from it, dash and all: `CD8a_` lists **CD8a_TotalSeqB** before CD8A.
- What is shown, recorded and exported is your data's own gene name.

The first time you type a name no gene has, Cellucid reads the table from its
library (about half a megabyte; the list says so while it does) and keeps it in
your browser. Until then, and with no connection, the list shows what the names
in your data find alone. See {doc}`../h_analysis/20_gene_set_library`.

`Enter` pressed before the table is read waits for it (**Reading the gene
names…**), also after you leave the box, and then chooses the gene the name is
of or says why there is none. Typing another name, `Esc` or any other choice
gives it up. A gene your data name exactly so never waits. Where the table
cannot be read, `Enter` goes by the names in your data alone, and a notification
says which gene it took.

The same names work wherever a gene is typed or pasted (the gene lists of Dot
plot and Gene signature, the gene list of Marker genes, **Always name**, an analysis's
gene menu, **Ligand or receptor**), and for an agent, Python and R. `Enter` waits for
the table there too, and so does an analysis's **Run**.

Keyboard shortcuts:
- `↓` / `↑` move the highlighted result through the dropdown (opening it if
  it is closed); they wrap from the last result to the first and back, and
  `↑` with nothing highlighted starts at the last result
- `Enter` selects the highlighted result, or the **top** result for what the
  box says when none is highlighted (the gene named exactly first, then names
  whose first word it is, `CD3_TotalSeqB` for `cd3`, then names that start with
  it, the shorter ones first). When the name matches no gene, the dropdown says **No
  gene matches** and screen readers hear "*name* is not a gene in this
  dataset."
- `Esc` closes the dropdown (and removes focus)

A gene you are about to choose starts loading early. When a result stays
under the pointer, or highlighted with the arrow keys, for 150 ms, its values
are fetched and decoded in the background, so choosing it usually colors the
view without a wait. Moving on to another result cancels that load, and
choosing the result uses it instead of starting a second one. A background
load that fails stays silent; choosing the gene loads it again and reports the
error then.

**Several modalities.** In a dataset of several feature spaces (RNA and surface
proteins) one search looks through all of them, and each result says beside its
name which it is of: `CD3E` *rna*, `CD3_TotalSeqB` *prot*. Two views can so show
a gene and its protein side by side. A feature of a modality that Data mapping
does not map is named with its modality wherever it is shown
(`prot:CD3_TotalSeqB`); it is colored, filtered and highlighted by as a gene is,
in its own modality's values, and is read, never renamed or deleted
(**Duplicate** makes a field of your own). Detailed and Correlation take it by
that name too; an analysis over a list of genes reads the modality mapped
({ref}`features-in-analyses`).

The search covers the gene list in use. A dataset's gene names are read
right after its first view is drawn: until then the search shows **Reading
gene names…** and cannot be typed in (and, if they could not be read, says
so, with the reason as its tooltip). A gene chosen from elsewhere meanwhile (an
analysis result's gene) is not shown, and a notification says that the gene
names are still being read.

Where the file gives one name to several genes, the search marks each
(`1 of 2`), and the line under a chosen one says which it is, with the values
each holds as its tooltip ({ref}`gene-names-shared`).

A gene chosen is always shown or a notification says why not:

- chosen while more cells are being opened (a progressive opening's step, or
  **Apply** under **Cells to open**), it is read on the cells opened after
  that step and shown then;
- chosen while the gene list is replaced (**Session › Data mapping**, whether
  you applied it or the app did because the values contradict the file's
  `log1p` record), it is read from the new list and shown, under the name the
  new list gives it; if the new list does not have it, a notification says so;
- chosen while a session or a sample's saved view is being restored or saved,
  it is not shown, and a notification says which and asks you to choose it
  again when that has ended.

Choosing another gene, pressing **Cancel** on its loading notification, or
opening another dataset replaces a choice without a message. Changing the gene names or the
expression matrix under **Session › Data mapping** replaces that list; a gene
a view is colored by stays selected when the new list has it, and through a
change of **Modality** it stays the gene it is (see
{doc}`../b_data_loading/13_data_mapping`).

Results:
- every match is listed; the dropdown opens with the first **100** and builds
  the next 100 each time you scroll or arrow to its end
- **Home** and **End** jump to the first and the last match

```{figure} ../../../_static/screenshots/web_app/gene-search-dropdown-open.png
:alt: The Gene expression search box holding the letters Rp with its list open below, naming the genes that contain them.
:width: 496px

Typing into the box opens the list immediately and filters it on every
keystroke. Matching is a case-insensitive substring test, so `Rp` matches
anywhere in the name, not only at the start.
```

If nothing matches, the dropdown says so rather than going blank:

```{figure} ../../../_static/screenshots/web_app/gene-search-no-match.png
:alt: The Gene expression list after typing a symbol this sample does not publish: No gene matches "CD19", a sentence saying it searched the 3,753 genes of this dataset named by its var index and that another var column (symbols) can name them instead, a Choose gene names… button, and a link Why a gene may be missing.
:width: 496px

The empty state names the number of genes **this** dataset publishes, which is
the number you need in order to tell “I mistyped it” apart from “this dataset
does not contain it”. See {doc}`07_genes_in_the_built_in_samples`.
```

When another text column of `var` holds the name, as `feature_name` holds the
symbols of a CELLxGENE file named by Ensembl ids, it says **Found in
feature_name** instead, and **Name genes by it** names the genes by that
column and lists yours (one step of the history: Undo names them as before).

:::{note}
Loading a field or a gene can take time (especially on remote datasets). While one is loading, the menus show the field or gene you chose and are disabled until it is shown, so the active field state can’t race; a refresh of the menus meanwhile (the gene list arriving, an annotation connection changing) keeps showing your choice.
:::

### What the list contains

The dropdown holds exactly the gene names the loaded dataset published, plus any
gene fields you created inside Cellucid. A common name ({ref}`common-gene-names`)
leads to one of these and adds none, so a gene the file does not hold is not
found even when it exists in the underlying study.

That is worth knowing before you conclude a gene is missing from your data: the
built-in human atlases hold fewer genes than their studies measured, for a
documented reason. See {doc}`07_genes_in_the_built_in_samples`.



---

## Field action buttons (Clear / New field / Rename / Delete)

(new-field-from-this-one)=
### New field from this one

The plus of each row opens a menu of the fields you can make
from the one the row holds, each with what it makes:

| Row | The menu |
| --- | --- |
| **Categorical fields** | *Duplicate*, *Group categories…*, *Combine with another field…*, *Add facts from a table…* |
| **Numeric fields** | *Duplicate*, *Cut into ranges…* |
| **Gene expression** | *Duplicate*, *Cut into ranges…* |

The field it is made from stays as it is, and one **Undo** removes the new one.
What cannot be made now is listed with the reason: *Combine with another field…*
needs a second categorical field.

### Duplicate

Creates a new field like:
- `clusters (copy)`
- `n_counts (copy)`
- `MS4A1 (copy)` (genes)

Why you would duplicate:
- you want to experiment with **category merges / deletions** without losing the original column,
- you want a “working copy” to rename for clarity (paper figures, screenshots),
- you want to preserve a specific set of hidden categories and colors for one workflow.

A copy keeps what it shows: it holds its own numbers or categories, except
that a copy of a numeric column of your file, or of a gene, is read from that
column or gene, which nothing in the app changes.

So you can duplicate a pushed or a computed field to keep it: pushing again
under its name, computing again, renaming or deleting it leaves the copy as it
was, in this page and in a session. The copy of a copy is a copy of the same
column.

(group-categories-into-a-new-field)=
### Group categories into a new field

*Group categories…*, in the categorical row's {ref}`menu <new-field-from-this-one>`,
opens one row per category with a box for the group it joins, to make a coarser annotation in one go: on Pancreas, a
lineage from `clusters` with *Ductal* and *Ngn3 low EP* typed as
*Progenitor* and *Alpha*, *Beta*, *Delta* and *Epsilon* as *Endocrine*.

- Categories given the same group become one category of the new field, in
  the order the groups are first typed; the group labels typed so far are
  offered in every box.
- A category left empty keeps its name and comes after the groups. With
  **Others into** ticked, every category left empty joins that one instead
  (*Other* by default, or a group's label).
- **New field** names the field made (by default `clusters (grouped)`,
  numbered when taken). The field it is made from stays as it is: a grouping
  is another annotation beside it, which is what you compare it with.
- A group takes the color of the first category it holds when that color can
  be told apart from the kept categories' and the groups' before it, else the
  next color that can of the field's palette (the one chosen in the legend's
  **Palette**, else Cellucid's): two groups never read as one (grouping
  Kanemaru's atrial cardiomyocytes against the rest gave amber and bright
  orange). It is shown while any of its categories was; a kept category keeps
  its own color, and the new field the palette's name. Every color the app gives a new category or page follows the
  same rule (the [legend](04_legend_behavior.md) and
  [highlight pages](../f_highlighting_selection/03_highlight_ui.md) say where).
- Every other view opens the new field in the same colors, so a group has one
  color in maps side by side. A view where you gave the categories other colors
  keeps those.
- The new field is shown at once. It is one step of the history, so one
  **Undo** removes it.
- One line under the rows says what **Group** makes ("2 groups from 6
  categories; 2 others keep their names"); a label two groups share, or a
  kept category's name a group also takes, is refused there in a sentence
  and the dialog stays open.

Like a merge, the grouping is a function of the file's column: cells opened
later (a larger subsample) are labeled by the same rule. An agent, a
notebook or a replay makes the same field with the action `field.group`
({doc}`../p_developer_docs/30_action_reference`), as one step.

(add-facts-from-a-table)=
### Add facts from a table

You have a list of your patients in Excel, with their age, sex and outcome, and
the dataset knows them only by name. **Add facts from a table** puts the list on
the cells: each of its columns becomes a field, and every cell gets the value of
its donor. The facts can be of any categorical field: a dose for each
condition, a genotype for each mouse. A table with a row for each cell goes in
the same way ({ref}`below <add-a-table-of-cells>`), and so do T and B cell
receptors ({ref}`add-t-and-b-cell-receptors`).

It opens from four places:

- **Analysis › Samples**, *Add facts from a table…* under **Fields**;
- **Analysis › Differential expression**, under **Number** when **Compare** is
  *A number*. Where the labels of a field already hold one, the line is
  *Take it from development_stage…* and reads it out of them;
- *Add facts from a table…* in the categorical row's {ref}`menu <new-field-from-this-one>`,
  for the field selected there;
- a `.csv`, `.tsv` or `.txt` file (or one as `.gz`) dropped on the page while a dataset is open, when a
  column of it names donors or other categories of that dataset, or its cells. Where none does, the
  page says which column came nearest; open the file in the window to choose the
  column yourself.

**Give the table** in one of these ways:

- **Choose a CSV…**. Commas, semicolons and tabs are read, and decimal commas
  (`63,5`), as Excel writes them in Europe.
- **Paste** rows copied from Excel or Google Sheets, with their header, anywhere in
  the window. An `.xlsx` file itself is not read: copy its rows, or save the
  sheet as CSV.
- **Numbers in the labels** reads 82 from *82-year-old stage*. Only labels worded
  alike are read together: *8-month-old stage* stays empty among weeks, and
  *Carnegie stage 13* among weeks after fertilization, for neither number would
  be the same thing.
- Or **type** in the table; **+ Column** adds one. Enter goes to the row below.

**Check the match.** The line above the rows says which column of your table
names which field, and how many were found: *Patient is donor_id, 16 of 18
found*. Change either side if it is wrong. Nothing is added before you press
**Add**, and what does not fit is said:

| In your table | What happens |
|---|---|
| A donor of the dataset is not in it | Its cells have no value. It is never a category "unknown". |
| A row is of no donor here | Not used, and listed under the rows. |
| A name is spelled otherwise (`C1 A` for `c1_A`, `001` for `1`) | Taken only where no other name could be meant, and shown beside the donor's own. Press it if it is wrong. |
| A donor has two rows that differ (two visits) | A column in which they differ is not added; the others are. Type the right value to add it. |
| A few words among numbers (`>89`) | The column is a number, and those donors have none. Type one, or choose **Categories**. |
| A number that can be read two ways: `1,234` is 1234 in English and 1.234 in German | The other numbers of the column settle it: beside `1,5` it is 1.234, beside `2.5` it is 1234. Else a table parted by semicolons does. How it was read stands under the column's name. Where nothing settles it, the column is not added until you choose **Number, decimal point** or **Number, decimal comma**. |

Under each new column stands whether **Samples** will list it by itself, or why
not: the same in every sample, or nearly as many categories as samples.

The fields made are ordinary fields: they color, filter, adjust and compare, and
**Session › Save…** and `apply_session_to_anndata` keep them. One **Undo** takes
back the whole table. A second table with a column of the same name replaces the
first one's; a field of the file is never replaced. Cells opened later get
their donor's value too.

**Who sees it.** What you add is treated as every field you make: it is in the
sessions you save and in the links you share with **History** or **Current
state**, so leave out what should not travel. **Steps only** names the columns
and leaves the values out, and with **Agents see names and summaries only** on
no agent reads a donor's value ({doc}`../g_agents/03_permissions_and_what_agents_see`).

An agent, a notebook or a replay adds the same with the action `field.from-table`
({doc}`../p_developer_docs/30_action_reference`), as one step. A replay on another
dataset gives values to the donors it finds by name and says which have none.

(add-a-table-of-cells)=
#### A table with a row for each cell

Doublet scores, the calls of a demultiplexing tool, clusters you made elsewhere: drop
the table on the page, or choose it in the window. The line above the rows then reads
*barcode is cell (barcode)* with how many of the open cells were found, and each column of the table is listed with
what it holds. Tick the ones to add, rename them, and choose **Number** or
**Categories** where the other fits better. The first one added is shown.

| In your table | What happens |
|---|---|
| Barcodes without the number they end in (`AAACCTGA` for `AAACCTGA-1`), or with it where the dataset has none | Matched without it, which is said. Any other difference is not guessed at: the window shows the first name of the table and of the dataset. |
| Several rows of one cell | A column holds what all rows of the cell agree on. A cell whose rows differ has no value in that column, and their number is said. |
| The rows of several samples, which can have barcodes in common | Where a column of the table names the samples of a field of the dataset, each cell gets the row of its own sample. Where the dataset does not say which sample it is, **Rows of** asks you. |
| A barcode that several cells of the dataset have, and no column names the sample | Its rows are used only if the table is in the order of the cells; else these cells have no value, and are counted. |
| A label for nearly every cell, or one value for all | Listed and not ticked. |

Only the cells that are open can be matched, and cells opened later have no value until
you add the table again; the same columns are then replaced. Each column is a step of
its own, `field.push`, and one **Undo** takes back one of them. A replay applies such a
step where {ref}`the cells are the same <history-replay-same-cells>`, and names it where
they are not.

(add-t-and-b-cell-receptors)=
#### T and B cell receptors

Drop `filtered_contig_annotations.csv` of Cell Ranger, or an AIRR table
(`airr_rearrangement.tsv`), on the open dataset: every cell gets its **clone**, the
**clone_size**, and its chains as columns to color and filter by. A study has a file for
each sample. Drop them all at once, T and B cells together if you have both, as they
are or as `.gz`.

**Whose is each file.** The barcodes of a file are bare (`AAACCTGAGG…-1`) and the
dataset's have the sample before or behind them (`RT2_AAACCTGAGG…-1`), so each file is
given to the sample whose cells it names; the list shows which, with how many of the
file's cells were found, and you can choose another. Where the barcodes fit several
samples alike, you choose. One table of all samples is told apart by its own names, or
by its column of samples.

**What a clone is.** Two pickers above the list say it, each filled in from the names of
the dataset's fields:

- **Clones within** (the donor): the cells of one clone come from one cell of one person.
  Within a sample these are the cells the file itself puts in one clone (Cell Ranger's
  `raw_clonotype_id`, AIRR's `clone_id`), or, where it names none, those with the same V
  gene and the same CDR3 nucleotides in every productive chain. Clones of two samples of
  a donor are one when they share such a receptor. Without a field for the donor, no
  clone is joined between samples; between donors, never.
- **Sizes within** (the sample): `clone_size` counts the cells of the clone in the cell's
  own sample, never over samples of different depth. It counts the open cells.

**Which cells have no clone**, said under the list with their number, and later in the
legend of `clone`:

- a cell with two beta, two delta or two heavy chains, with three alpha or light chains, or
  with the receptors of a T and of a B cell: two cells in one droplet, unless another cell
  of its sample has the very same receptor. A second alpha or light chain is no such sign;
- a cell with an alpha, gamma or light chain alone. Many T cells share an alpha chain and
  are of different clones, those of MAIT cells most of all.

| Column | What it holds |
|---|---|
| `clone` | The clone's name: the file's own for a single sample, else *P1 clone 1*, a donor's largest first. Search it in the legend, or filter by it. |
| `clone_size` | How many cells of the sample are of the clone. The cells are colored by it once it is added; **Log color scale** helps where a few clones are large. |
| `chains` | What was read of the receptor, as *2 TRA + TRB*. |
| `TRA_cdr3`, `TRA_v`, `TRB_cdr3`, `TRB_v`, … | The amino acids of the CDR3 and the V gene of the chain read most, of each locus the file has; for B cells the class too (`IGH_c`: IGHM, IGHG1). |

To compare *expanded* clones with single cells, make groups of the size: **Cut into
ranges…** at `1` makes *≤ 1* and *> 1* ({ref}`cut-a-numeric-field-into-ranges`).

(combine-two-categorical-fields)=
### Combine two categorical fields

*Combine with another field…*, in the categorical row's {ref}`menu <new-field-from-this-one>`,
makes one field of two: a cell of *CD14+ Monocytes* that is *stimulated* is of *CD14+ Monocytes ·
stimulated*. Use it where a method or a plot takes a single field: the marker
genes of a cell type in each condition, a heatmap, a pathway activity. Where a
plot has **Split by**, that is the better way.

- **Combine with** takes the other field. A field you made counts too, such as an
  outcome {ref}`from a table <add-facts-from-a-table>`.
- Below stand the combinations the open cells have, each with its cells, in the
  order of the first field, then of the other. One that no cell has is not made.
- A cell without a category in one of the two has none. The line under the list
  says how many there are.
- **New field** names the field made (by default *cell_type · condition*,
  numbered when taken). Both fields stay as they are. The new one is shown at
  once and is one step of the history, so one **Undo** removes it. To add a
  third, combine the new field again.

Cells opened later (a larger subsample) are labeled by what they have in both
fields; a combination that no open cell had becomes one more category. An agent,
a notebook or a replay does the same with the action `field.combine`, which takes
two fields or more.

(cut-a-numeric-field-into-ranges)=
### Cut a numeric field into ranges

**Cut into ranges…**, in the {ref}`menu <new-field-from-this-one>` of the continuous
and of the gene row, makes a new categorical field from numbers: each cell
takes the range its value lies in. A category is what an
analysis compares and what groups a dot plot, so this is how to compare cells
that express a gene with those that do not, or the earliest quarter of a
pseudotime with the latest.

- **Cut** *at the values* takes the values you type, a space between them:
  `5 10` makes *≤ 5*, *> 5 to 10* and *> 10*. For a gene the box starts at `0`,
  which parts the cells that do not express it from those that do. A value at a
  cut lies in the lower range, as in pandas' `cut`. Decimals take a point. A
  single `0,75` is refused, because it can be one value or two: type `0.75`, or
  `0 75`.
- **Cut** *into quantiles* takes a number of parts of as many cells each: 4 makes
  quartiles, as pandas' `qcut`. Cells with equal values stay together, so there
  can be fewer parts than you asked for: a gene that three quarters of the cells
  do not express has no quartiles.
- Below, each range stands with the number of cells in it and a box for its
  label (*low*, *high*); a box left empty keeps the range as the name.
- A cell without a value has no category. The line under the ranges says how
  many there are.
- **New field** names the field made (by default `n_counts (cut)`, numbered when
  taken). The field it is made from stays as it is. The new one is shown at once,
  the keyboard on it, and is one step of the history, so one **Undo** removes it.

A gene is cut in the values you see: the raw counts, or normalized and log1p
where **Expression values** says so. The new field keeps the categories it was
made with when that setting changes. Cells opened later (a larger subsample), and
cells the gene is read for later (**Genes read for**), are labeled by the same cuts; if the gene is shown in other values by then, they
have no category. An agent or a notebook makes the same field with the action
`field.cut` ({doc}`../p_developer_docs/30_action_reference`).

### Rename

Renames the field key shown in the UI. The name box takes the selector's
place: press {kbd}`Enter` or click elsewhere to rename, {kbd}`Escape` to leave
it as it was. A name refused (one a field shown has: *A field with this name
already exists*) is said on the box, which stays open until you change it.

Naming rules (enforced):
- name must be non-empty
- no leading/trailing whitespace
- no control or zero-width character (`U+200B`, `U+2060`, `U+FEFF`)
- must be unique among visible fields

They are for a name you give. A column's own name in the file is shown as it is,
also with a space at an end.

A rename is dataset-wide: it applies to the live view and to every kept view at
once, including their panel labels and filter summaries, and a saved session
records it that way. The analyses set to the field stay set to it
({ref}`a field you rename <analysis-names-followed>`).

A rename is one step of the history, so **Undo** (`Ctrl+Z` / `⌘Z`) takes it
back; renaming the field back to its original key does too (the mark
**renamed** goes).

(field-rename-gene)=
**A gene you rename** is found by every name it has: the one you gave it, the one
in the file, and its identifier. The gene box finds it by both names, and a gene
list, a gene set from the library or a notebook, **Only highly variable genes** and an
agent find it as before. In the editor of a gene list, its chip then says which gene
it is (*Matched to T marker*). A library's file names genes as your file does, so it
goes by the name in the file, never by yours. Tables, GMT files and saved AnnData
name the gene by its identifier.

If you give a gene the name another one had (call `EPCAM` `CD3E`, after `CD3E` became
`T marker`), a list that says `CD3E` may mean either. It takes neither, and the chip
says so: *CD3E may be T marker or CD3E*.

:::{note}
If Community Annotation voting is enabled for a categorical field, rename may be disabled for that field (to keep votes stable). You’ll see an error message if you try.
:::

### Delete (soft delete)

Removes the field from dropdowns *without destroying it*:
- the field moves to **Deleted fields**
- you can restore it later

This is a “soft delete” and is designed to be safe.

Like a rename, a delete is dataset-wide and reaches every view at once: a kept
view colored by the field is drawn uncolored, and a filter on the field, or on
a gene you delete, hides no cell in any view. **Restore** brings each view's
filter on it back as it was. A restore and a Confirm are dataset-wide too.

A deleted field is gone for the analyses as well, until it is restored: the
**Analysis** forms and **Compute** no longer offer it, an analysis option that
names it (an agent's, a step's) is refused as no choice of that option, and a
computation that names it is refused with `"<field>" was deleted; restore it
from Deleted fields to compute from it.`: none reads a column you took away.
The same holds for a result made again from its recipe, and for a computation
that reads another result, one of whose columns you deleted (QC flags of QC
metrics without `total_counts`): named, that result is refused; left to
Automatic, it is passed over for another one that has its columns.
The one column still read is the one each cell's total comes from (`n_counts`,
say): the totals are part of how the matrix is read, not an input you name, so
deleting it changes no gene's values, and **Session › Data mapping › Expression
values** goes on naming it (`Totals: obs['n_counts']`).
After a merge (`clusters` → `clusters (merged)`, the original moved to Deleted
fields), a computation by `clusters` is refused rather than run on the groups
before the merge. Name `clusters (merged)` instead: a computation takes a field
you made as it takes a column of the file ({ref}`compute-own-fields`).

### Clear (clear selection)

Clears the active selection for that selector.

If all selectors are cleared, there is no active field:
- the legend hides,
- coloring returns to the default viewer state for “no field selected”.

---

## Deleted fields panel (Restore vs Delete for good)

When you delete fields (or when Cellucid creates derived fields and hides the originals), a **Deleted fields** section appears at the bottom of **Coloring & filtering**.

It contains:
- an **Obs** group (deleted obs fields)
- a **Genes** group (deleted genes / var fields)

Each deleted item has two actions:

### Restore (undo delete)

Brings the field back into the dropdowns, and reports `Restored "<name>"`.

:::{important}
**A restore that would collide with a visible name is refused, not renamed.**
Cellucid stops with
`A field named "<name>" is shown already; rename it before restoring the
deleted one.` and the field stays in Deleted fields. There is no automatic `(restored)` suffix.

To get the field back, rename the field that is currently holding the name,
then restore again.
:::

### Delete for good…

This is intentionally destructive, so it asks first (**Delete for good**, or
Cancel):
- the field leaves **Deleted fields** and can no longer be restored there,
  nor from a session saved afterwards;
- it is one step of the history, so **Undo** (`Ctrl+Z` / `⌘Z`) still brings it
  back to **Deleted fields** (the step reads `Deleted <name> for good`).

Use **Delete for good…** when you are sure you won’t want the column back and want to reduce clutter.

### Two deleted fields of one name

A name is unique among the fields shown, not among the deleted ones: delete
`score`, rename another field to `score` and delete it too, and **Deleted
fields** lists both, as `score (1 of 2)` and `score (2 of 2)`. Each row's
**Restore** and **Delete for good…** act on that row's field. An agent or a
notebook names one by its place with `which`
(`viewer.field_restore(field={"source": "obs", "key": "score"}, which=2)` in
Python, `cellucid_field_restore(viewer, list(source = "obs", key = "score"),
which = 2)` in R); named by its name alone, the action is refused with a
sentence saying so.

---

## Advanced: Community Annotation “voting mode” indicators (optional)

If you are connected to a Community Annotation repo, categorical fields can be marked as “annotatable”:
- **voting** stands beside the label of **Categorical fields** while such a field is chosen (**voting closed** once its author closes it), and the open list has these fields first, under the heading **Voting** (**Voting closed**)
- category label clicks can open a voting modal (labels are locked while voting is enabled)

Power-user gesture:
- **Right-click** the *Categorical fields* dropdown to enable/disable annotation voting for the selected field (authors only).

If you’re not using Community Annotation, you can ignore these indicators.

---

## Next steps

- For exact color semantics (missing values, log scale, “None” gray), read {doc}`03_color_by_behavior`.
- For every legend interaction (colormaps, sliders, category merges), read {doc}`04_legend_behavior`.
