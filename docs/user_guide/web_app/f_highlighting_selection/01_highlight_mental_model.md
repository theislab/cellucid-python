# Highlight mental model

Highlights are **annotations on top of visibility**:

- **Filtering** decides which cells are currently visible (per view).
- **Highlighting** marks cells of interest (and can remain meaningful even if those cells are currently filtered out).

If you remember one sentence, make it this:

> Filters control *visibility*. Highlights control *membership*.

## At A Glance

**Audience**
- Wet lab / beginner: learn “selection vs highlight” and how to make a selection persist.
- Computational users: learn the exact set logic (union/intersect/subtract), scope rules, and performance pitfalls.
- Developers: learn what is stored (cell indices), how sessions persist highlights, and why some things are view-scoped.

**Time**
- ~15–25 minutes

**Prerequisites**
- Any dataset loaded (demo is fine)
- Familiarity with basic navigation + fields:
  - {doc}`../c_core_interactions/index`
  - {doc}`../d_fields_coloring_legends/index`
  - {doc}`../e_filtering/index` (recommended)

**What you’ll learn**
- What a highlight page is vs a highlight group
- What “preview highlight” is (and why it disappears)
- Why you cannot select filtered-out cells (by design)
- What persists in sessions vs what is temporary

---

## The mental picture (one diagram)

Think of highlighting as a bookkeeping layer on top of what the view is currently drawing:

```text
Dataset (N cells; fixed order)
│
├─ View A filters → visibility mask A (which cells are interactable in View A)
├─ View B filters → visibility mask B (can differ in snapshots)
│
└─ Highlight pages (global, dataset-scoped)
   ├─ Page 1 (active) → list of highlight groups (each group = a set of cell indices)
   ├─ Page 2
   └─ ...

Renderer (per view):
  draw only visible cells in that view,
  and draw the cells “highlighted” on the active page as a cyan dot in a black ring.
```

Two key consequences:
- You can have highlighted cells that are *not currently visible*.
- You cannot select cells that a filter has hidden. Level of detail is a
  different thing: when a large dataset is drawn at reduced detail, the cells it
  leaves undrawn are still selectable.

Here is what that looks like once one selection has been confirmed:

```{figure} ../../../_static/screenshots/highlighting_selection/04-view-highlighted-cells.png
:alt: The whole window after confirming the lasso group: the 826 enclosed cells in the upper part of the left lobe are drawn in the highlight color, and the Highlighting panel reports 826 cells highlighted with one Lasso group.
:width: 1440px

One confirmed group. The panel counts membership (`826 cells highlighted`); the
canvas draws the members it is currently allowed to draw. Those are two
different numbers whenever a filter is active or the embedding leaves cells
out, and the panel says so by
switching to *“N of M highlighted cells visible”*.
```

---

## Definitions (the words people mix up)

### Cell index (what Cellucid stores)
Internally, Cellucid identifies a cell by its **index**: `0..(n_cells-1)` in the loaded dataset’s order.

This makes highlights **dataset-dependent**:
if you reorder your dataset or write it again, “cell #123” may no longer refer to the same biological cell.

:::{important}
Session restore rejects and rolls back the complete operation if the saved
dataset fingerprint does not match the current dataset. It never applies
layout while skipping highlights. This prevents “wrong highlights on the wrong
dataset.”
:::

### Selection candidate set (temporary)
When you use a selection tool, you build up a *candidate set* (“the current selection”).

Key properties:
- It is temporary.
- It can be multi-step (you can refine with multiple gestures).
- It can be confirmed into a highlight group, or canceled.

### Preview highlight (temporary rendering)
While you are mid-selection (especially while dragging), Cellucid shows a **preview highlight**:
it temporarily highlights your current candidate set so you can see “what would be selected if I confirmed now”.

Preview highlight is not saved. It will disappear when you:
- confirm a selection,
- cancel a selection,
- switch highlight pages (which recomputes permanent highlights), or
- reload the page.

### Highlight group (persistent set of cells)
A highlight group is a named entry in the “Highlighted groups” list.

In the current UI, groups are:
- created by confirming a selection,
- named automatically by what they hold: a **Same category** selection by its
  categories (`NK + ILCP`, `B, T, NK +2 more`) or its range (`n_genes 120 – 340`;
  on a gene shown in other values than stored, with their units,
  `Ins1 · log1p(norm.) 0.5 – 2.1`: Data mapping › Expression values),
  the other tools by the tool (`Lasso`, `Box`, `Within radius`, `Neighbors`); a
  second of one name on a page is `Lasso (2)`. The list shows each group's cell count beside
  its name, and **Create categorical** turns the names into its categories,
- enabled/disabled and removable,
- stored as an explicit list of cell indices.

:::{note}
Groups are not “colored labels” yet; Cellucid renders every highlighted cell in one style: a cyan dot inside a black ring.
The pair reads against any coloring and background (whatever color the cells around it have, it is far from
the cyan or from the black), so a highlight stays visible on a map colored by the very field it was made from.
Only cells a pixel or two wide have no ring: there it would cover the cyan.
Highlight pages have colors in the UI, but highlight groups do not.
:::

While the active page highlights a cell a view shows, the view's other cells keep their own colors
mixed three quarters of the way toward the background, so the highlighted cells stand out and the
coloring still reads. **Tint the other cells**, under the group list, turns it off (it is on by
default; a session keeps it, and an agent sets it as it sets any control). A view whose filters
hide every highlighted cell is drawn untinted, and every view is once the page is cleared. An
exported figure draws the same tint toward its own paper, unless it emphasizes the selection
({doc}`../k_figure_export/02_export_ui_walkthrough`).

### Highlight page (persistent collection of groups)
A highlight page is a container that holds a list of highlight groups.

Why pages exist:
- Wet lab workflow: “my selection for condition A” vs “my selection for condition B”.
- Computational workflow: “hypothesis 1” vs “hypothesis 2”.
- Review workflow: keep multiple alternative selections without destroying prior work.

Only one page is **active** for rendering/highlighting at a time.

---

## The pipeline: visibility first, then highlights

### Step 1: filters decide what is selectable
Selection tools only consider cells that are not filtered out in the view you are selecting in.

That includes:
- standard filters ({doc}`../e_filtering/index`),
- view-specific filters in multi-view snapshots (if snapshots have independent filters).

It does **not** include LOD/downsampling. With **Visualization → Performance →
Level of detail (LOD)** enabled ({doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke`),
a zoomed-out camera makes Cellucid draw only a subset of the points, but a gesture
still evaluates every unfiltered cell. So it can
select cells the view is not currently drawing, and the group you confirm can be larger
than the dots you drew around. That is deliberate: a selection that changed with the
camera would not be reproducible.

To see how much of a result is actually on screen, read the
“*N* of *M* highlighted cells visible” counter above the group list
({doc}`03_highlight_ui`). That counter *does* account for LOD, so “visible” there can be
a smaller number than “selected”.

One exception: the press that *starts* Same category, Neighbors or Within radius picks
the cell under the pointer, and that pick can only land on a cell the view is drawing.
So with LOD on and the camera far out a press can report “no cell” even where cells
exist: zoom in first. Lasso and Box start on no cell and are never affected.

This is why “I can’t lasso those points” means “they are filtered out in this view”,
not “they are too small to be drawn right now”.

### Step 2: highlights decide what is emphasized
Permanent highlights come from:
- all enabled groups on the **active** highlight page.

Preview highlight temporarily adds:
- the current candidate set (while you are mid-selection).

### Step 3: what you see is per view
Each view renders highlights only for cells that are visible in that view.

So in multi-view:
- the *same* highlighted cell may be visible (and highlighted) in View A,
- but invisible (and therefore not highlighted) in View B if View B has stricter filters.

---

## Selection tools are “set operations”

Each gesture combines with the selection in progress in one of three ways:
- **Intersect** (keep only cells in both sets) — “refine / whittle down”
- **Add** (union) — “grow”
- **Subtract** — “carve away”

The keys you hold choose which one, or, without a keyboard, the buttons of
**Select mode**. Both are in
[The keys](02_selection_tools_document_each_tool.md#the-keys).

:::{tip}
In 3D, intersecting from several angles is the most reliable way to isolate a
region with **Lasso** or **Box**: draw, turn the camera, draw again with `Alt`.
:::

---

## What persists (and where)

### What persists in a session
When you save a session ({doc}`../l_sessions_sharing/index`), Cellucid can persist:
- highlight pages (names, colors, active page),
- highlight groups (labels/types, enabled flags),
- highlight memberships (cell indices).

Large highlights can make sessions much larger; see {doc}`05_edge_cases_highlighting` for guidance.

### What this browser keeps by itself
Every confirmed group, page and change to one is a step of the history, and this
browser keeps the history as you work. After a reload, open the dataset again and
press **Continue** ({doc}`../m_state_history/03_saved_states_and_autosave`).

### What is not kept
- The temporary candidate set (mid-selection)
- The preview highlight

### Dataset binding (important)
Highlights are dataset-dependent. If the session’s dataset fingerprint doesn’t match your currently loaded dataset, Cellucid rejects the whole restore: nothing, highlights included, is applied.

---

## Fast Path (Wet Lab Friendly)

Goal: select a cluster and make it persist.

1) Load any dataset (demo is fine).
2) Open **Highlighting** in the left sidebar.
3) Pick **Lasso**.
4) Hold `Alt` and draw around a cluster.
5) Release mouse → you should see a “Step 1” count and the points preview-highlighted.
6) Click **Confirm** (in the step controls).
7) You now have a highlight group in the list, and the highlight remains even if you change fields.

```{figure} ../../../_static/screenshots/highlighting_selection/choose-highlight-mode.png
:alt: The Highlighting panel before anything is selected: the Selection (i) and the five Tool buttons — Same category (active), Neighbors, Within radius, Lasso and Box — ringed, with the pointer on Lasso, and the line that says the active one's gesture under them; the Select mode switch, off; Highlights with one page tab reading Page 1 (0), the empty list reading No cells highlighted, and Tint the other cells, on; and the collapsed Create categorical.
:width: 532px

Step 3 in the panel. The pressed **Tool** button is the tool in use, and the
**Selection** (i) describes every tool and its modifier keys.
```

The four steps as they actually look, gesture by gesture, are in
{doc}`07_screenshots`.

Try this once to learn the key idea:
- Apply a filter that hides that cluster → the group still exists, but becomes invisible.
- Remove the filter → the group becomes visible again.

---

## Practical Path (Computational)

### Workflow A: tight 3D selection using intersection
1) Lasso roughly around the region (`Alt`).
2) Rotate to a very different angle.
3) Lasso again with `Alt` (intersect) to reduce false positives from projection.
4) Repeat once more if needed.
5) Confirm.

### Workflow B: graph-aware selection (Neighbors)
1) Choose **Neighbors**, which reads the neighbor graph if the dataset has one.
2) Press a cell and drag up to grow a selection along the graph.
3) Add or subtract as needed.
4) Confirm.

### Workflow C: per-condition pages
1) Create/rename pages like `Control`, `Treated`.
2) Do selections and confirm groups inside each page.
3) Use analysis later to compare pages.

### Performance notes (read before selecting 1M cells)
Operations that scale with the number of cells:
- the first moment of a gesture (it reads every visible cell of the panel once; each move after that costs only the cells near the change),
- recomputing highlight buffers when you add/remove/enable/disable groups,
- saving sessions (membership arrays are stored in the bundle).

If selection feels laggy, the most effective “first aid” is:
- filter down to fewer visible cells,
- temporarily reduce view count (fewer snapshots).

---

## Deep Path (Expert / Developer)

### What is stored
- Highlight membership is stored as arrays of **cell indices**.
- Rendering uses a per-cell `Uint8Array` highlight intensity buffer (binary in practice: `0` or `255`).

### Why the highlight count can say “X of Y visible”
The highlight UI distinguishes:
- **total highlighted** cells (membership), and
- **visible highlighted** cells (after filters and LOD/downsampling in the current view).

If you zoom/pan and see “visible highlighted” change, you may be seeing LOD behavior rather than filters.

### Session storage (high level)
For session bundles, each highlight group's membership is one dataset-dependent chunk, stored in whichever encoding is smallest for it (sorted gaps, a bitset over all cells, or runs of consecutive cells) and gzip-compressed.
A group made from a whole category is stored the same way, as its own cells (a category's cells usually form few runs, so it stays small); on restore every group's cells are checked against the saved digest.

### Python/Jupyter synchronization (implemented)

Cellucid has a viewer channel to `cellucid-python` (over the notebook widget's
connection, or one WebSocket, `/_cellucid/ws`, for a browser tab) that supports:
- **Python → UI actions**: every action of the viewer is a Python method
  (e.g. `viewer.highlight_cells(cells=...)`, `viewer.color_by(field=...)`),
  applied as a step of the history labeled as the notebook's
- **UI → Python hooks** (e.g. `@viewer.on_selection`, `@viewer.on_click`, `@viewer.on_hover`)
- **Results back in one call**: `viewer.pull(adata)` writes every highlight
  group (a `cellucid_highlight__<page>__<group>` column), label field and score onto `adata.obs`
- **No-download session capture**: pull the current `.cellucid-session` into Python as an object, read its history and apply one of its steps onto an `AnnData`

Recommended patterns:
- If you want to react immediately, use hooks.
- If you want your highlight groups as columns, run `viewer.pull(adata)` in a later cell.
- If you want a durable, reproducible artifact, use a session -- the whole
  history -- (in a notebook, ask in one cell and collect in the next):

  ```python
  request = viewer.request_session()
  ```

  ```python
  session = request.result()
  plan = session.apply(adata)          # dry run: what would change, one row each
  plan.table
  report = plan.apply()                # writes the rows into adata, records the apply
  ```

  Each highlight group of the step becomes one `bool` column,
  `cellucid_highlight__<page>__<group>` (from the page's name and the group's
  label). Applying the same step again changes nothing, and a column you made
  yourself is never replaced.

Important constraint: selections/highlights in sessions name cells by **original position** (each cell's row in the order the dataset's cells were given, whatever order a file stores them in), so only apply sessions to the `AnnData` that produced them, in that original order (a Cellucid-ready file read with anndata: `cellucid.restore_original_order(adata)` first).

Developer reference: {doc}`../../python_package/e_jupyter_hooks/16_reference`

---

## Edge cases and troubleshooting
- Edge cases checklist: {doc}`05_edge_cases_highlighting`
- Troubleshooting: {doc}`06_troubleshooting_highlighting`

## Next steps / Related pages
- {doc}`02_selection_tools_document_each_tool`
- {doc}`03_highlight_ui`
- {doc}`04_selection_synchronization`
- {doc}`../e_filtering/index`
- {doc}`../l_sessions_sharing/index`
