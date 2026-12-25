# Verified filtering captures

Every image below was captured from the running application on the
**Pancreatic endocrinogenesis (scVelo)** sample (3,696 cells), at a 1440×1000
viewport and twice the device pixel ratio, and is regenerated from a named
scenario in `docs/_tooling/screenshots/scenarios.mjs`. The scenario id is given
with each figure so you can reproduce the state yourself in about a minute.

---

## The panel, with nothing filtered

```{figure} ../../../_static/screenshots/filtering/panel-clusters-unfiltered.png
:alt: The Coloring & filtering panel with the clusters field selected: the line Map, Color by with its three field selectors, the Legend heading with Show all and Hide all, Show centroids, Show labels, Palette, Order and Small groups on top above the eight-category legend, the Outlier filter at 100 percent below it, Show cell info, and Filters reading Showing all 3,696 cells above No filters active.
:width: 532px

The whole control surface filtering is built from, in its resting state.
**Map** chooses the embedding; the selectors from there to the **Legend**
heading choose *what colors the points*;
the **Legend** group, the category rows and **Filters** below it control
*which points are drawn*.
Scenario `filtering-panel-unfiltered`.
```

---

## The four filter surfaces

```{figure} ../../../_static/screenshots/filtering/type-category-visibility.png
:alt: The categorical legend for clusters: Show all, Hide all, Palette and Order above eight rows of a checkbox, a color swatch and a label, three of them (Ductal, Ngn3 low EP, Ngn3 high EP) unchecked; the Ductal row, under the pointer, reads 0 / 916 cells beside its rename pencil and delete bin.
:width: 488px

**Category visibility.** Unchecking a row hides its cells; its count then reads
`0 / total`.
Scenario `filtering-type-category-visibility`.
```

```{figure} ../../../_static/screenshots/filtering/type-numeric-range.png
:alt: The Visible range block of the continuous S_score legend with Live filtering switched off: Minimum and Maximum sliders with their values, and the Filter button beside Reset enabled, with the pointer on Filter.
:width: 488px

**Numeric range.** With `Live filtering` off, `Filter` appears beside `Reset`
and applies the range once; with it on, only `Reset` is there. Scenario
`filtering-type-numeric-range`.
```


```{figure} ../../../_static/screenshots/filtering/outlier-slider-95.png
:alt: The Outlier filter with its (i), its slider moved left of the end stop and its readout showing 95 percent, with the pointer on the slider.
:width: 496px

**Latent-space outliers.** Scenario `filtering-outlier-slider-95`.
```

---

## What the filter list looks like as you build a stack

```{figure} ../../../_static/screenshots/filtering/active-filters-empty.png
:alt: The Filters block with its (i), reading Showing all 3,696 cells above the words No filters active.
:width: 496px

Nothing filtered. Scenario `filtering-active-filters-empty`.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-one-row.png
:alt: The Filters block reading Showing 1,876 of 3,696 cells above one row: a ticked checkbox, the text clusters: hiding… cut off with an ellipsis, the cell count 1,876, and a remove cross at its right.
:width: 496px

One category filter. Scenario `filtering-active-filters-one-row`.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-three-rows.png
:alt: The Filters block reading Showing 768 of 3,696 cells above three rows of different kinds: S_score: from -0.146 and … hiding Ductal, Ep…, cut off with an ellipsis, each followed by the cell count 768, and clusters: outlier ≤ 95% with no count.
:width: 496px

Three filters of three different kinds, stacked. Only the first two carry a
cell count. Scenario
`filtering-active-filters-three-rows`.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-row-disabled.png
:alt: The same three-row Filters list with the clusters hiding row unchecked under the pointer: that row is grayed and struck through while the other two stay black, and the count line above has risen.
:width: 496px

The middle filter disabled rather than removed. Scenario
`filtering-active-filters-row-disabled`.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-remove-button.png
:alt: A one-row Filters list with the pointer resting on the remove cross at the right edge of the row.
:width: 496px

The remove control. Scenario `filtering-active-filters-remove`.
```

```{figure} ../../../_static/screenshots/filtering/active-filters-scope-tooltip.png
:alt: The (i) of the Filters block pressed, and the information box it opens: every filter hiding cells in the selected view, from the legend, the range sliders and the outlier filter, that unticking one pauses it and removing it drops it, that filters belong to the view they were set in, and Learn more links.
:width: 712px

The (i) of **Filters**: what the list holds, and that filters belong to the
view they were set in. Scenario `filtering-scope-tooltip`.
```

---

## What the filters do to the picture

```{figure} ../../../_static/screenshots/filtering/window-clusters-all-visible.png
:alt: The whole application window with the Pancreas embedding colored by clusters, every legend row checked, and the Filters block reading Showing all 3,696 cells above No filters active.
:width: 1440px

Before. Scenario `filtering-window-all-visible`.
```

```{figure} ../../../_static/screenshots/filtering/window-clusters-three-hidden.png
:alt: The same window after unchecking Ductal, Ngn3 high EP and Ngn3 low EP: those points are absent from the canvas, their legend rows are unchecked, the row under the pointer reads 0 / 916 cells, and the Filters block reads Showing 1,876 of 3,696 cells above one clusters row.
:width: 1440px

After. The hidden cells are **not drawn faintly** — they are not drawn at all.
Scenario `filtering-window-categories-hidden`.
```

```{figure} ../../../_static/screenshots/filtering/window-outlier-100-off.png
:alt: The whole window colored by clusters with the Outlier filter at its default 100 percent: scattered cells sit between and around the clusters, and the Filters block reads Showing all 3,696 cells.
:width: 1440px

Outlier filter off. Scenario `filtering-window-outlier-100`.
```

```{figure} ../../../_static/screenshots/filtering/window-outlier-95-applied.png
:alt: The same window with the Outlier filter at 95 percent: fewer scattered cells between the clusters, and the Filters block reading Showing 3,506 of 3,696 cells above one clusters: outlier ≤ 95% row.
:width: 1440px

Outlier filter at 95%. Scenario `filtering-window-outlier-95`.
```

```{figure} ../../../_static/screenshots/filtering/window-continuous-range-applied.png
:alt: The whole window colored by S_score with the Minimum slider raised: only the higher-scoring cells are drawn, and the Filters block reads a reduced count above one S_score range row.
:width: 1440px

A numeric range on a numeric field. Scenario
`filtering-window-continuous-range`.
```

```{figure} ../../../_static/screenshots/filtering/window-zero-visible-cells.png
:alt: The whole window with a completely empty canvas after pressing Hide all in the clusters legend: every row unchecked, and the Filters block reading Showing 0 of 3,696 cells above one clusters hiding row.
:width: 1440px

Everything filtered out. This is a filter state, not a crash. Scenario
`filtering-window-zero-visible`.
```

---

## States that surprise people

```{figure} ../../../_static/screenshots/filtering/legend-category-unavailable.png
:alt: The clusters legend under a narrow S_score range filter: Alpha, Ductal, Ngn3 high EP and Ngn3 low EP stay ticked, while Beta, Delta, Epsilon and Pre-endocrine are grayed out with disabled checkboxes; the Beta row, under the pointer, reads 0 cells.
:width: 488px

Rows with nothing left to show are disabled, not merely empty. Scenario
`filtering-legend-category-unavailable`.
```

```{figure} ../../../_static/screenshots/filtering/window-gene-range-active.png
:alt: The whole window colored by the gene Ins1 with the Minimum raised to 1.23, so only the cells at or above it are drawn, and the Filters block reading Showing 329 of 3,696 cells above the row Ins1: from 1.23.
:width: 1440px

A gene range filter, listed under Filters; it keeps applying when the view is
colored by another field. Scenario `filtering-window-gene-range-active`.
```
