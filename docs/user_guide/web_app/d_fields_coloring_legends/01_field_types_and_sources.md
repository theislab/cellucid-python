# Field types and sources

**Audience:** everyone (non-technical users + computational users)  
**Time:** 10–15 minutes  
**What you’ll learn:**
- What a “field” is in Cellucid
- The difference between **obs** (cell metadata) and **var** (genes / features)
- The difference between **categorical** and **continuous** fields
- What extra “field features” exist (centroids, latent outlier quantiles) and how they show up in the UI

---

## Mental model: a “field” is a per-cell array

In Cellucid, a **field** is simply “one value per cell”:

- A **categorical field** assigns each cell a label (e.g., `B cell`, `T cell`, `cluster_7`).
- A **numeric field** (a continuous one) assigns each cell a number (e.g., `n_counts`, `pct_mito`, `pseudotime`).

The viewer then uses the active field to drive:
- how points are **colored** (color-by),
- what controls appear in the **legend** (checkboxes vs sliders),
- and often which points are **visible** (filters you create through the legend).

:::{tip}
If you’re not sure what something is: try selecting it and looking at the legend.

- If you see **checkboxes + colored swatches**, it’s categorical.
- If you see a **colorbar + min/max sliders**, it’s continuous.
:::

---

## “Obs” vs “Var” (what the words mean)

These names come from AnnData conventions, but you don’t need AnnData to use Cellucid.

### Obs (observations) = per-cell metadata

Obs fields are cell-level columns such as:
- cell type / cluster labels
- sample / batch / donor
- QC metrics (`n_counts`, `n_genes`, `pct_mito`)
- scores (`S_score`, `G2M_score`, marker module scores)
- pseudotime / diffusion pseudotime / latent dimensions (if exported as obs)

In the UI, obs fields appear in two dropdowns:
- **Coloring & filtering → Categorical fields**
- **Coloring & filtering → Numeric fields**

### Var (variables) = per-gene (feature) values per cell

Var fields are feature-level “things you can color by”, most commonly **genes**.

In the UI, var fields appear as:
- **Coloring & filtering → Gene expression** (search box + dropdown results)

:::{important}
Cellucid treats gene expression as **continuous**: selecting a gene always creates a continuous-style legend (colorbar + sliders).
:::

The var axis is whatever the file holds — the genes and their names, decided
when the file was written. It is not necessarily every gene the study
measured, and Cellucid neither knows nor can recover what was left out. For the
built-in samples this is documented: see
{doc}`07_genes_in_the_built_in_samples`.

However the AnnData file is opened (in the browser, served, or shown from a
notebook), the var axis is that of the chosen expression matrix — `X`, a layer, or
`raw.X`, which has its own gene list — named by the var index or a var column.
Both are chosen under **Session › Data mapping › Genes**; see
{doc}`../b_data_loading/13_data_mapping`.

---

## Categorical vs continuous (what changes in the app)

### Categorical fields

Categorical fields have:
- a finite set of **category labels** (strings), and
- a per-cell **category code** (an integer index into the category list).

In the legend you can typically:
- show/hide categories (checkboxes),
- change category colors (swatches),
- rename categories,
- merge or delete categories (creating derived fields).

Categorical fields also have **centroids** (category centers), which the browser computes for every category that holds cells.

```{figure} ../../../_static/screenshots/web_app/legend-categorical-clusters.png
:alt: The categorical legend for clusters: Show all, Hide all and Palette above eight rows, each holding a checkbox, a color swatch and a label; the Ductal row, under the pointer, also shows its 916 cells, a rename pencil and a delete bin.
:width: 488px

A categorical legend. **Checkboxes and swatches** are the tell — if you see
these, the active field is categorical.
```

An obs column of whole numbers past 2^53 (64-bit database ids, barcodes
hashed to integers) is categorical too: no number holds such a value exactly,
and such values are identifiers, so the column is read as the exact text of
each value. It is listed with the numbers until its first load finds them, and
then with the categorical fields; its legend says so in one line ("IDs past
2^53, read as text."), the reason in full on the line's tooltip. Whole numbers
all within 2^53 stay numbers, exactly.

### Numeric fields

Numeric fields have:
- a per-cell numeric value (float-like),
- a color mapping (a **colormap**), and
- a visible numeric range filter (min/max).

In the legend you can typically:
- change the colormap (palette),
- optionally enable **log scale** for coloring,
- adjust the **visible range** with sliders (filtering),
- optionally rescale the colorbar to match your slider range.

```{figure} ../../../_static/screenshots/web_app/legend-continuous-sscore.png
:alt: The continuous legend for S_score: the Color scale (Viridis) bar with its two end values, Log color scale off and Rescale to range on, each with its (i), and below a rule the Visible range block with Live filtering on, Minimum and Maximum sliders, and Reset (Filter appears only with Live filtering off).
:width: 488px

A continuous legend for the same dataset. **A color bar with Min/Max sliders**
is the tell. The same legend appears for a gene — a gene *is* a continuous
field, just from the var axis instead of the obs axis.
```

:::{tip}
The (i) beside each color-mapping toggle answers two questions this page
would otherwise need paragraphs for:

- **Gray for zero** (a gene with no negative value): Off, a 0 takes the color
  scale's lowest color; On (the default), the
  cells where the gene is 0 are gray beneath the expressing ones
  ({ref}`gray-for-zero`).
- **Log color scale** (on by default for a gene shown as raw counts): zero,
  negative and missing values have no logarithm and take the None color.
- **Rescale to range**: On, the color map stretches across the visible range;
  Off, colors span the field's full data range.
:::

---

## “Field sources” (where fields come from)

From a user perspective, a field can come from:

1) **Your dataset** (the “source-of-truth” columns and genes you provided).
2) **A derived field created inside Cellucid** (user-defined fields), for example:
   - duplicating a field (“(copy)”),
   - deleting/merging categories (“(edited)” / “(merged)”),
   - building a categorical field from highlight pages (`Create categorical`).
3) **A renamed or restored field**, where the UI name differs from the original key used for loading.
4) **A column of an `obsm` element** (`X_pca[3]`, `palantir_fate_probabilities[Beta]`), stored or computed: {ref}`obsm-columns-as-fields`.

This matters because derived fields are still “real fields”:
- they appear in selectors,
- can be filtered and saved in session bundles,
- can be computed on: PAGA, a dendrogram, label purity, condition enrichment and every other method that takes a column of the cells takes yours ({ref}`compute-own-fields`),
- and can be deleted/restored like anything else.

---

(obsm-columns-as-fields)=
## Columns of obsm as fields

Every column of an `obsm` element is a field of the cells too: the principal
components, the components of a diffusion map, a latent space, the columns of
a velocity embedding, Palantir's fate probabilities. You color by one, filter
by its range, read its legend and highlight a range of it exactly as you do a
column of `obs`. It is the same whether the file stores the element or
Compute made it.

**How they are named.** A column of an array is `<key>[<i>]`, counted from 0,
as NumPy indexes it and as the app names the columns of a layout:
`X_pca[3]` is `adata.obsm['X_pca'][:, 3]` (scanpy's PC4). A column of a data
frame is `<key>[<name>]`, by its name, as pandas indexes it:
`palantir_fate_probabilities[Beta]`. A one-dimensional array is one column,
`<key>[0]`. An array whose columns the file names in `uns` is named by them:
`denoised_proteins[CD3]`, not `denoised_proteins[0]`. The names are read from
`uns['<key>_columns']` (Palantir's, for a table it stores as an array) and from
where scvi-tools' totalVI keeps them: `uns['protein_names']` for
`protein_expression` and `denoised_proteins`, `uns['totalVI_proteins']` for
`denoised_proteins`, `uns['totalVI_genes']` for `denoised_genes`. A list names
the columns when it holds one name a column, each once; otherwise they keep
their numbers. The measured proteins themselves (`protein_expression`) are no
columns of `obsm` in the menus: they are a modality of their own, found by the
gene search ({ref}`anndata-protein-tables`). To name the columns of any array of your own, write that list:
`adata.uns['my_scores_columns'] = ['tumor', 'stroma']`. A modality's element of a MuData file is `rna:X_pca[3]`.

A column of an `obsm` element keeps the name it has, but for one case: the
columns Compute could only number, such as the programs of
{ref}`gene programs <compute-gene-programs>`. Name one as you name any field, and
it is `X_cnmf[Interferon]` everywhere.

**Where they are.** In the Numeric fields menu (and, for a data frame's
categorical column, the Categorical fields menu), after the columns of `obs` and
your own fields, under one heading an element: `obsm['X_pca']` holds its 50
columns. A column of `obs` whose name starts with `_`, which a tool keeps for
itself (scvi-tools' `_scvi_batch` and `_scvi_labels`), comes after the other
columns of `obs`, before the headings. A diffusion map you compute adds its components under
`obsm['X_diffmap']`; computed again with fewer components under the same key,
the columns past the new width leave the menu (a view colored by one is
colored by nothing), and Undo brings them back.

```{figure} ../../../_static/screenshots/analysis/fields-obsm-columns.png
:alt: The Numeric fields menu open on the Pancreas sample after Palantir, scrolled to its end: the headings obsm['DM_EigenVectors'], obsm['DM_EigenVectors_multiscaled'] and obsm['palantir_fate_probabilities'], each over its columns.
:width: 502px

Columns of `obsm` in the field menu, one heading an element.
```

**What is offered.** Every column of every `obsm` element of one row a cell:
a dense array of numbers, every column of a data frame, and the columns of a
sparse matrix, each read into a dense column when you use it. Nothing is read
when the file opens: a column's values are read when you first color or
filter by it. There is no limit on how many: an `obsm` of 2,000 columns
offers 2,000 fields. A column of `obsm` is never chosen for you: the coloring a
dataset opens with, the fields Quick shows before you choose and an analysis's
default field take columns of `obs`, as a dataset's launch defaults name them,
and a computation's Automatic pseudotime one of `obs` or a field of your own.

**When a name is taken.** A column of `obs` of the same name wins: if `obs`
holds a column named `X_pca[0]`, that column is the field `X_pca[0]`, and
column 0 of `obsm['X_pca']` is not listed. So does a field of your own: a
field you made or renamed to `X_diffmap[2]` keeps the name, and the diffusion
map's column 2 is not listed while it does. A name two elements would both
make (an `obsm` key that ends in `[…]`) is listed for neither. The (i)
beside **Color by** names first each column of `obsm` the list does not
offer, and each element that offers none (one that holds no numbers, or
another number of rows than the dataset has cells), with why.

**What you cannot do to one.** A column of `obsm` is read, never edited:
Rename, Delete and the category edits (rename, merge or delete a category of a
data frame's categorical column) are off for it, and an agent asked to do one
is told why. Python and R apply those edits to `obs`, and an array's column
has no name to change. **Duplicate** it to make a field of your own, which
you rename and edit as any.

**Sessions, Python and R.** A session that colors or filters by a column of a
stored element asks the dataset for it by name, as for any column; a column of
an element the session computed travels with the session's results. When
Python or R apply such a session, they find the column in the object's `obsm`
(or reduced dimensions) by the same rule, and write nothing to `obs` for it:
the element itself is the data. A copy of one (**Duplicate**) is written as an
`obs` column under its own name.

**Computations.** A pseudotime input ({ref}`gene trends <compute-gene-trends>`)
may be given a column of `obsm`, `X_diffmap[1]`: the recipe records the
element and the column, so the result goes out of date when the element is
replaced. A computation groups the cells by a column of `obs` or a field of your
own: a data frame's categorical column is not offered as a grouping.
**Duplicate** it, and group by the copy.

**Agents.** `fields_list` names each element's columns once (`X_pca`, 50
columns, `0-49`), never a key a column; `dataset_summary` counts them apart
from the columns of `obs`.

---

## Edge cases you should expect (and how Cellucid behaves)

### Missing values

- Continuous: `NaN`/missing values are shown as a neutral “None” gray, and they are **excluded** when you apply a numeric range filter.
- Categorical: invalid/missing category codes show as a neutral “None” gray; they typically do not appear as a named category in the legend.

### All-constant or all-missing fields

- A numeric field with no finite value in any cell has no color scale, and
  Cellucid says so rather than inventing a range: `Field "<key>" has no value
  in any of <n> cells, so it has no color scale.`
- If every cell holds the same value there is no range at all, and none is
  invented. Both ends of the color bar print that one number, every cell is
  drawn in the single color from the middle of the colormap, and the Min/Max
  sliders have nothing to divide — see
  {doc}`../e_filtering/06_edge_cases_filtering`.
- Constant fields and constant genes are kept, not dropped: the viewer reads
  the exact constant from the file. A gene detected in no cell of
  a published subset is therefore still in the gene menu, at its exact value.

### Negative values + log scale

Log scale coloring requires positive values.
If you enable log scale on a field with zeros/negatives:
- those cells remain visible, but they use the neutral “None” gray color in the viewer.

---

## Next steps

- To learn how selection, rename, delete, and restore behave in detail, go to {doc}`02_field_selector_ux`.
- To understand exactly what the legend controls do (including filters), go to {doc}`04_legend_behavior`.
- If something looks wrong, jump to {doc}`05_troubleshooting_fields_legends`.
