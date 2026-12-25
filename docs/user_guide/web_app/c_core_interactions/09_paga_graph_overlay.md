# The PAGA graph over the cells

**Audience:** anyone reading a trajectory on an embedding
**What you’ll learn:**
- When the **PAGA graph** block appears, and what each of its controls does
- What the nodes, edges, hollow nodes and arrows mean
- What the line under the block says, and why a PAGA is sometimes not drawn
- How the graph is drawn in a grid of views, in 3D and in a figure

**Prerequisites:**
- A dataset with a PAGA result: computed in **Analysis › Compute ›
  Trajectory › PAGA** ({ref}`compute-paga`), or stored in the file

---

A PAGA result is a graph of groups: two groups (clusters, cell types) are
joined as strongly as their cells are neighbors more often than chance would
make them. **Visualization › PAGA graph** draws it over the cells of every
view: a node a group, at the group's centroid in the embedding the view
shows, and an edge between two joined groups. Read on the cells, it shows
which groups lead into which.

```{figure} ../../../_static/screenshots/web_app/paga-overlay-block-light.png
:alt: The PAGA graph block of the Visualization panel in the light theme: Show PAGA graph on, Edges Above threshold, Edge threshold 0.10, Node size, Edge width and Opacity, and the status line under them.
:width: 488px

The **PAGA graph** block, with the edges of a connectivity of 0.10 and more
drawn.
```

```{figure} ../../../_static/screenshots/web_app/paga-overlay-block-dark.png
:alt: The PAGA graph block of the Visualization panel in the dark theme: Show PAGA graph on, Edges Above threshold, Edge threshold 0.10, Node size, Edge width and Opacity, and the status line under them.
:width: 488px

The same block in the dark theme.
```

## When it is offered

The block appears, after **Vector field**, when the dataset has a PAGA result:

- one computed in **Analysis › Compute › Trajectory › PAGA**, or
- one the file stores (`uns['paga']` from scanpy's `tl.paga`, or any `uns`
  record of the same shape, such as scVelo's with its transitions).

It is hidden again when the last one leaves (Undo of the computation, or
**Remove** in the Computed list). Computing PAGA with **Show when done** turns
the graph on at once, and so does **Show** on a PAGA result in the Computed
list.

## The controls

| Control | What it does | Range | At first |
|---|---|---|---|
| **Show PAGA graph** | Draws the graph in every view that shows an embedding | on, off | off |
| **PAGA result** | Which result is drawn, by its key and its groups (`paga · clusters`); shown only with two or more, Automatic the first listed | the results | Automatic |
| **Edges** | **Above threshold**: every connectivity at least the threshold. **Tree**: the strongest spanning tree. **Transitions**: a stored velocity PAGA's arrows, from group to group. A kind the result does not record is offered disabled | | Above threshold |
| **Edge threshold** | The weakest edge drawn; scanpy's `pl.paga` draws from 0.01 | 0 to 1, by 0.01 | 0.01 |
| **Node size** | Scales every node; a node's area grows with its group's cells | ×0.25 to ×4 | ×1.00 |
| **Edge width** | Scales every edge; an edge is wider the stronger | ×0.25 to ×4 | ×1.00 |
| **Opacity** | Of the edges; nodes are opaque | 10% to 100% | 85% |

Every control is a setting: each change is one step of the history (Undo puts
it back), an agent sets it with `setting.set`, and a session saves and
restores it. The settings hold for every view of a grid: each view draws its
own graph with them. The **(i)** beside the block's title says the same in
short.

## What is drawn

- **Nodes** are the groups' colors in the legend of the groups field, whatever
  the view is colored by, outlined in the background's ink. A node's area
  follows its group's cells. A group the view hides every cell of (by a
  filter, or by its legend) is drawn **hollow**, a ring of its color, and its
  edges fainter: the graph stays whole, and you see which groups the view
  hides.
- **Edges** are drawn in the background's ink: dark on a light background,
  light on a dark one. The stronger an edge, the wider and the darker it is.
  **Transitions** are arrows that end at the rim of their target.
- **Names.** The nodes carry no labels of their own. Turn on the centroid
  labels of the groups field: they sit at the same points.
- **Over and under.** The graph lies over the cells, the rings of the
  highlighted cells, the neighbor-graph edges (**Show connectivity edges**)
  and the vector field, and under the centroids' points and labels: on screen
  and in every figure.
- **In 3D** the nearer node covers the farther one. A view switched to another
  embedding draws the graph at that embedding's centroids. A group none of
  whose cells has a place in the embedding has no node.

```{figure} ../../../_static/screenshots/web_app/paga-overlay-tree-hollow.png
:alt: The Pancreas UMAP with the PAGA graph's Edges set to Tree, and the Alpha and Beta clusters hidden by their legend, their nodes drawn hollow.
:width: 1440px

**Tree** alone; and two clusters hidden by the legend, their nodes hollow.
```

## The line under the controls

It says what is drawn in the view in focus, for example
`12 groups · 14 of 41 edges`: 12 nodes, and 14 of the 41 edges of the kind
chosen at or above the threshold (`9 of 12 groups · …` when some groups have
no cell placed in the embedding). Its (i) says which result, its groups field
and its cells, the edges' kind and threshold, what is hidden, and how to name
the nodes. Other things it says:

- `Computing centroids…` while the groups' centroids in an embedding are
  computed, and `Waiting for the embedding` while the embedding is read;
- `Not drawn: clusters changed` (the groups field named) when the field's
  categories are no longer the ones PAGA was computed on: it was clustered
  again, or two categories were merged. A category you only renamed counts as
  itself. Compute PAGA again on the field as it is now. A PAGA by a field of your
  own follows that field, renamed or not, and is drawn again when you undo the
  change or restore the field;
- `Not drawn: it has no tree` (or `transitions`) when the result does not
  record the edges chosen: choose other **Edges**;
- `Not drawn: see (i)` when the result could not be read, with the reason
  behind the (i);
- `No view shows an embedding` when no view has positions to place the nodes.

If the graph could not be read or drawn, nothing is drawn, the line says
`Not drawn: see (i)` with the reason behind the (i), and a notice says it
once. The switch stays on, as you set it; change any control of the graph to
try again.

```{figure} ../../../_static/screenshots/web_app/paga-overlay-3d-grid.png
:alt: Two views side by side, each drawing the PAGA graph of the clusters with one set of settings: the Pancreas UMAP in 3D, and the diffusion map in 3D (its components 2, 3 and 4 as the view names them), in focus.
:width: 1440px

The graph in 3D, and in a grid of two views with one set of settings.
```

## In a figure

Figure export, its preview and an agent's `view.picture` draw the graph as you
see it, as vector shapes in SVG and in PNG, in the ink of the figure's paper:
the same nodes at the same centroids, the same edges at the same widths and
opacities, a hidden group as a ring, transitions as arrows. The legend gains a
row naming it (`PAGA graph: paga of clusters, edges ≥ 0.01`), in the plot's
bottom-left corner when the legend is off, and the figure's description and
record name the graph each panel draws. In an SVG each node and edge is a
group named by its categories, so an editor can tell them apart
({doc}`../k_figure_export/06_edge_cases`).

```{figure} ../../../_static/screenshots/figure_export/figure-paga-graph.png
:alt: The Figure export panel's preview of the Pancreas UMAP colored by clusters with the PAGA graph at threshold 0.1, and its row in the legend.
:width: 972px

A figure with the PAGA graph, and its key in the legend.
```

## Where it comes from

- What PAGA computes, its options, and how it differs from scanpy:
  {ref}`compute-paga`
- A walk from the root to the PAGA graph on the Pancreas sample:
  {doc}`../h_analysis/17_tutorial_trajectory_pancreas`
- The centroid labels that name the nodes:
  {doc}`../d_fields_coloring_legends/04_legend_behavior`
