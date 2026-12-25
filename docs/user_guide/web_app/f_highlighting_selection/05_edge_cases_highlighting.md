# Edge cases (highlighting and selection)

This page is a “weird but expected” checklist for highlighting/selection. It is not a bug tracker; it’s the set of behaviors that commonly surprise users.

If you’re actively stuck, use {doc}`06_troubleshooting_highlighting` (it’s organized by symptoms and fixes).

## Edge case index (scan first)

- [Zero visible cells](#highlighting-with-zero-visible-cells)
- [Changing the active field](#highlighting-after-field-changes-active-field-changed)
- [No active field at all](#same-category-with-no-field-at-all)
- [Cells in multiple groups](#cells-in-multiple-highlight-groups)
- [Switching pages mid-selection](#switching-highlight-pages-while-a-selection-is-active)
- [Huge highlight groups (1M+)](#huge-highlight-groups-performance-memory-and-session-size)
- [Visual ambiguity (it “doesn’t look highlighted”)](#visual-ambiguity-highlight-style-vs-color-by)
- [3D lasso pitfalls](#3d-selection-projection-pitfalls-lasso)
- [Multi-view pitfalls](#multi-view-live--snapshots)
- [No neighbor graph](#neighbors-when-the-neighbor-graph-is-missing)
- [Reload/dataset changes](#dataset-changes-and-persistence)

---

## Highlighting with zero visible cells

**What you see**
- You have highlight groups, but the canvas looks empty or unhighlighted.
- The highlight count can read something like “0 of N highlighted cells visible”.

**Why this happens**
- Filters can hide *all* cells in the current view ({doc}`../e_filtering/index`).
- The embedding shown may have been computed on other cells: a UMAP of the cells that passed quality control has no place for the ones that failed.
- In very large datasets, LOD/downsampling can reduce the number of drawn points when zoomed out (so “visible” can drop even if you did not change filters).

**What to do**
- First, disable filters (or reset filter stack) to confirm whether highlights exist but are hidden.
- To see cells the embedding leaves out, show one computed on all cells.
- If you’re in multi-view, confirm which panel you’re looking at: different snapshot views can have different visibility.

**What is expected**
- Highlight group membership still exists even when no cells are visible; it is a membership layer, not a visibility layer.

---

## Highlighting after field changes (active field changed)

**What changes**
- The *look* of the plot changes (because color-by changed).
- **Same category** selection behavior can change (because it depends on the kind of the field of the view you click in: categorical vs continuous).

**What does not change**
- Highlight pages and highlight groups (membership) do not change when you switch fields.

**Common gotcha**
- You are in **Same category** mode, and you switch to a field that is not selectable (or has missing values). `Alt+click` may appear to “stop working” because the tool has no meaningful selection rule for that field.

**Best practice**
- If you are mid-selection, confirm/cancel before switching the active field to avoid mixing steps driven by different semantics.

## Same category with no field at all

Set both **Categorical fields** and **Numeric fields** to `None` in every panel
on screen and the tool has nothing to work from. It says so rather than failing
silently:

```{figure} ../../../_static/screenshots/highlighting_selection/read-no-active-field-notice.png
:alt: The Highlighting panel with the Same category tool chosen and no field colored, and the Selection (i) tip open, its first line ringed: "Color by a field first (Coloring & filtering), then Alt+click a cell."
:width: 760px

With no colored field the **Selection** (i) leads with an instruction
instead of the usual `Alt+click` invitation. In this state no press can select anything, so there is nothing to
debug beyond choosing a field.
```

In a grid of views the instruction appears only when no panel has a field. One
field-less panel beside a colored one keeps the invitation: a press in the
colored panel selects, even when the field-less one has focus, and a press in
the field-less one answers *“That panel is not colored by a field, so there is
nothing to select.”*

The other four tools never read the colored field, so they work as before.

---

## Cells in multiple highlight groups

**Current behavior**
- Cellucid’s highlight rendering is effectively boolean: if a cell is in *any enabled group* on the active page, it is highlighted.
- There is no “priority” or “which group wins” visual rule because groups do not have distinct colors/styles yet.

**What this implies**
- Groups are combined as a union for rendering.
- Disabling a group only removes its contribution; if a cell is also in another enabled group, it stays highlighted.

**How to reason about it**
- If you care about mutually exclusive labels, use pages (separate workspaces),
  then turn them into a real categorical column with `Create categorical`, which
  makes you decide explicitly what happens to a cell that is in two of them —
  see {doc}`03_highlight_ui`.

---

## Switching highlight pages while a selection is active

This is a common source of “my selection vanished”.

**What can happen**
- The selection candidate set may still exist (step controls may still show a step count).
- The preview highlight can disappear or change because switching pages recomputes permanent highlighting.
- If you click **Confirm** after switching pages, the new group is created in the *currently active page* (which may be different from where you started).

**Best practice**
- Confirm or cancel before switching pages.

**If you already did it**
- Switch back to the original page and look for a new group (if you confirmed).
- If you didn’t confirm, try switching tools (or re-enter the same tool) to see whether the candidate set UI reappears.

---

## Huge highlight groups (performance, memory, and session size)

Huge highlights are possible, but you should expect performance constraints.

**What gets slower**
- The first moment of a gesture, which reads every visible cell of the panel once.
- Recomputing highlight buffers when you add/remove/enable/disable groups.
- Saving/loading sessions (highlight memberships are stored in the session bundle).

**What you’ll notice**
- “Confirm” feels delayed (UI pauses before the group appears).
- Toggling group checkboxes becomes sluggish.
- Session files become large and take longer to load/restore.

**Recommended workflows for 1M+ cells**
- Prefer filters to reduce the visible set before selecting.
- Use fewer groups; keep groups coarse and page-level organization clean.
- Save sessions intentionally (expect large files).

**Developer note (why)**
Highlight groups store explicit arrays of indices, and highlight recomputation scales with the total number of stored indices across enabled groups.

---

## Visual ambiguity: highlight style vs color-by

**Symptoms**
- “Nothing is highlighted” (but the count says there are highlighted cells).
- “I can’t tell what’s highlighted” (low contrast).

**Why**
- A highlighted cell is a cyan dot in a black ring, whatever the coloring. Cells drawn a pixel or two wide have no room for a ring: each is a cyan speck.

**What to try**
- Zoom in: highlights are easiest to see when points are not subpixel-sized.
- Raise **Point size** under **Visualization** to make the drawn points —
  and therefore their halos — larger.
- Leave **Tint the other cells** on, under the group list: it pales the cells that are not highlighted.

:::{note}
What you can click is what is drawn. A click picks the dot under the pointer at
the size it is drawn (plus a few pixels of slack), and where dots overlap the
one you see wins: the front-most in 3D, the one drawn on top in 2D and 1D
({ref}`which-cell-lies-on-top`). Cells that are filtered out, or that the current level of
detail does not draw, are never picked. If an `Alt+click` keeps missing, zoom in
or raise **Point size**. See {doc}`06_troubleshooting_highlighting`.
:::

---

## 3D selection projection pitfalls (lasso)

**The core issue**
Lasso is a 2D polygon drawn on the screen. In 3D, “inside the polygon” is ambiguous because many points at different depths can project into the same 2D region.

**What you’ll see**
- You lasso a region that looks like one cluster, but additional points are included.
- You lasso “the same region” after rotating and get a different result.

**The intended fix**
- Use multi-step intersection:
  1) lasso from angle A (`Alt`)
  2) rotate substantially
  3) lasso again with `Alt` to intersect

This approximates a 3D volume by combining multiple 2D “cuts”.

---

## Multi-view (live + snapshots)

**What is global**
- Highlight pages and groups are global (dataset-scoped).
- Confirmed highlights apply to all views.

**What is per-view**
- Visibility (filters/transparency) can differ per view.
- Some snapshots may “share” the live view’s visibility, while others may have their own.

**Common surprises**
- “It highlights in the live view but not in a snapshot”: snapshot is filtering out those cells.
- “The count says visible < total”: you’re seeing visibility differences (filters or LOD).

---

## Neighbors when the neighbor graph is missing

**What you see**
- Choosing **Neighbors** raises the notification “This dataset has no neighbor graph, so Neighbors cannot select; use Within radius or Lasso.”, and the tool selects nothing.
- Or, with a graph that has not finished loading: the first `Alt+click` only starts the load (“Read the neighbor graph”) and selects nothing.

**Why**
- **Neighbors** needs a neighbor graph. The dataset may hold none, or it may
  still be reading.

**What to do**
- Compute one in **Analysis** ({doc}`../h_analysis/14_compute_methods`).
- Or write your dataset again including connectivities (`obsp['connectivities']`).
- Or use another tool: none of the others needs the graph.

---

## Dataset changes and persistence

### Reloading the page
Highlights are steps of the history, which this browser keeps. After a reload,
press **Continue** when Cellucid asks **Continue where you left off?**, and they
are back. **Start fresh** leaves them in **State › Session › Open…**.

### Loading a different dataset
Highlights do not transfer between datasets because they are stored as cell indices for a specific dataset ordering.

### Restoring a session on the “wrong” dataset
When dataset fingerprints do not match, the current reader rejects and rolls
back the complete session. It never salvages layout or silently omits
highlights. Load the exact dataset identity, then restore the unchanged session.

---

## Related pages
- {doc}`01_highlight_mental_model`
- {doc}`04_selection_synchronization`
- {doc}`06_troubleshooting_highlighting`
