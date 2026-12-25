# Fields, Coloring, and Legends (Obs/Var)

These pages explain how Cellucid turns **per-cell metadata (obs)** and **gene expression (var)** into:
- **Colors** in the viewer (“Color by”)
- **Filters** (hide categories; numeric range filters; latent outlier filtering when available)
- **Legends** (the control surface for interpreting and editing what you see)

They are written for mixed audiences:
- **Wet lab / non-technical**: click-by-click, what to look for, and safe defaults.
- **Computational users**: exact semantics, edge cases (NaN/Inf, log scale), and performance notes.
- **Power users**: how editing categories creates derived fields, how restore/purge works, and how to debug “why did points disappear?”

:::{important}
Cellucid treats “coloring” and “filtering” as coupled:

- Choosing a field determines the **legend UI** you see.
- Legend interactions often create **real filters** (not just visual tweaks).
:::

---

## Fast path (what most users want)

| You want to… | Do this in the UI | Why |
|---|---|---|
| Color by clusters / sample / batch | **Coloring & filtering → Categorical fields** | Best for discrete labels; legend lets you hide categories and edit labels/colors |
| Color by a score (QC, pseudotime, marker score) | **Coloring & filtering → Numeric fields** | Gives a continuous colorbar; you can filter by min/max and rescale the palette |
| Color by a gene | **Coloring & filtering → Gene expression** | Search genes, load on demand, and use the same continuous legend controls |

---

## The three routes, on screen

All three rows of the table above live in the same place, one under the other:

```{figure} ../../../_static/screenshots/web_app/field-selectors-three-routes.png
:alt: The Color by heading with its (i), above the three field selectors stacked in order — Categorical fields holding clusters, Numeric fields holding None, and an empty Gene expression search box — the Categorical fields row followed by five small icon buttons, the Numeric fields row by five and the gene row by four, with the pointer pressing the first selector.
:width: 504px

Only one of the three can be active at a time. Choosing a field in one selector
clears the other two.
```

Which one you choose decides which legend you get, and the legend is where most
of the work happens:

```{figure} ../../../_static/screenshots/web_app/legend-categorical-clusters.png
:alt: The categorical legend for clusters: Show all, Hide all and Palette above eight rows, each holding a checkbox, a color swatch and a label; the Ductal row, under the pointer, also shows its 916 cells, a rename pencil and a delete bin.
:width: 488px

**Categorical** → a list of rows you can tick, recolor, rename and merge.
```

```{figure} ../../../_static/screenshots/web_app/legend-continuous-sscore.png
:alt: The continuous legend for S_score: the Color scale (Viridis) bar with its two end values, Log color scale off and Rescale to range on, each with its (i), and below a rule the Visible range block with Live filtering on, Minimum and Maximum sliders, and Reset (Filter appears only with Live filtering off).
:width: 488px

**Continuous or gene** → a color bar, two color-mapping toggles, and a
filtering block.
```

---

## Recommended reading order

1) {doc}`01_field_types_and_sources` (what “obs” and “var” mean)
2) {doc}`02_field_selector_ux` (how selection/rename/delete/restore actually works)
3) {doc}`03_color_by_behavior` (how colors and filters are computed)
4) {doc}`04_legend_behavior` (what you can do inside the legend)
5) {doc}`05_troubleshooting_fields_legends` (when colors/legends feel “wrong”)
6) {doc}`06_screenshots` (verified interface captures)
7) {doc}`07_genes_in_the_built_in_samples` (why a real gene can be missing from a sample)

---

## Pages in this section

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {octicon}`book;1.5em;sd-mr-1` Field Types & Sources
:link: 01_field_types_and_sources
:link-type: doc

Obs vs var, categorical vs continuous, and what “gene expression” means in Cellucid.
:::

:::{grid-item-card} {octicon}`list-unordered;1.5em;sd-mr-1` Field Selector UX
:link: 02_field_selector_ux
:link-type: doc

How to pick a field, search genes, duplicate/rename/delete fields, and restore from Deleted fields.
:::

:::{grid-item-card} {octicon}`sliders;1.5em;sd-mr-1` Color-by Behavior
:link: 03_color_by_behavior
:link-type: doc

How categorical vs continuous coloring works, how missing values look, and what changes are “real filters”.
:::

:::{grid-item-card} {octicon}`eye;1.5em;sd-mr-1` Legend Behavior
:link: 04_legend_behavior
:link-type: doc

All legend interactions: colormaps, log scale, range sliders, category colors and palettes, rename/merge/delete categories.
:::

:::{grid-item-card} {octicon}`bug;1.5em;sd-mr-1` Troubleshooting
:link: 05_troubleshooting_fields_legends
:link-type: doc

Symptom → diagnosis → fix for missing fields, slow genes, “everything is gray”, and more.
:::

:::{grid-item-card} {octicon}`image;1.5em;sd-mr-1` Verified captures
:link: 06_screenshots
:link-type: doc

Current coloring and categorical-legend states captured from the running app.
:::

:::{grid-item-card} {octicon}`beaker;1.5em;sd-mr-1` Genes in the built-in samples
:link: 07_genes_in_the_built_in_samples
:link-type: doc

Which genes each sample publishes, why the rest are not there, and what to do
when you need one that is missing.
:::

::::

```{toctree}
:maxdepth: 1
:hidden:
:glob:

[0-9]*
```
