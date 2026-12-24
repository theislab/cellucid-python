# Vector field edge cases

**Audience:** computational users and power users  
**Time:** 5–15 minutes  
**Goal:** prevent surprises by explicitly listing known edge cases and what Cellucid does.

---

## Data edge cases

Each entry below follows: **what you see → why → how to confirm → what to do**.

### 1) No vector fields at all

- **What you see:** the **Vector field** block is missing from the sidebar.
- **Why:** your dataset contains no vector field metadata / no detectable vector arrays.
- **Confirm:** no “Vector field” section appears under **Visualization**.
- **What to do:** add/export vector fields (usually in Python) and reload the dataset.

### 2) Vector fields exist, but not for the embedding this view shows

- **What you see:** the overlay block exists, but `Show overlay` is disabled and you see a hint like “Vector fields are bound to UMAP · 2D, UMAP · 3D. Show one of them in this view to enable.”
- **Why:** a vector field is bound to the embedding it was computed on. The view shows another one: another dimension (only 2D vectors, viewing 3D), or another embedding of the same dimension (a t-SNE chosen in **Map**, at the top of **Coloring & filtering**, or with keys `1`, `2` and `3`).
- **Confirm:** the hint names the embeddings that have a field; show one of them and watch the toggle enable.
- **What to do:** show a named embedding, or export the vector field for the embedding you want.

### 3) You have a vector field, but its key does not name the embedding it belongs to

- **What you see:** an AnnData file opens with no field bound, even though you computed velocity/drift.
- **Why:** only the *default* binding reads the key, and it follows scVelo's convention: `<field>_<basis>` is bound to the embedding `X_<basis>`, for any basis (`velocity_umap` to `X_umap`, `velocity_tsne` to `X_tsne`, `velocity_branches` to `X_branches`), and only when both arrays have the same number of columns. A key with no matching `X_<basis>` in the file (`velocity_umap_2d` beside a bare `X_umap` and no `X_umap_2d`, or `velocity_tsne` with the t-SNE stored as `tsne`), or a vector of another width, is not bound by default.
- **Confirm:** open **Session › Data mapping › Vector fields** and check whether your `obsm` array is listed but unchecked. `adata.obsm.keys()` in Python lists every array the file holds.
- **What to do:** rename the array after its embedding (`velocity_umap` for `X_umap`, scVelo's own name), or bind it yourself under **Session › Data mapping › Vector fields**. `prepare(..., vector_fields=...)` stores each field under that name for you.

### 4) All-zero vectors (nothing draws at all)

- **What you see:** the field loads and the overlay turns on without an error,
  the canvas is unchanged — not a faint flow, no flow — and a notice says why:
  `No particle moves in velocity on UMAP · 2D: every vector is zero.` (or
  `every vector is too short to draw (the longest is 3.2e-6)` when every
  length is under the floor below).
- **Why:** a particle whose spawn cell has a magnitude below a floor of `0.00001`
  is discarded in the vertex shader: its point size is forced to zero and its
  position is pushed off-clip. With every magnitude at exactly zero, every
  particle is discarded on every frame.
- **Confirm:** in Python, `np.linalg.norm(vectors, axis=1).max()` is 0 (or below `1e-5`).
- **What to do:** fix the data. Raising `Flow speed`, `Particle size` or
  `Opacity` cannot bring back a particle whose point size was set to zero, so
  none of the visual controls will help. This is the extreme case of the
  under-representation of slow cells described in
  {doc}`01_what_vector_fields_are_user_facing`.

### 5) Extremely small but non-zero vectors

- **What you see:** the flow is visible but sluggish, and low-magnitude regions look sparse as well as dim.
- **Why:** magnitudes are tiny (either biologically, or because of a
  preprocessing mistake such as scaling down too aggressively). The per-frame
  step is proportional to the raw magnitude, and the slowest cells fall under
  the discard floor.
- **Confirm:** inspect the distribution of `np.linalg.norm(vectors, axis=1)`; raising `Flow speed` should visibly change the motion.
- **What to do:** raise `Flow speed` — it is a display gain and this is exactly
  what it is for. If you also need the sparse regions populated, the vectors
  themselves have to be rescaled upstream.

### 6) NaN/Inf in vectors

- **What you see:** cells whose vector row holds NaN (or an infinity) have no
  arrow; every other cell's arrow is drawn. A short notice counts those cells
  and names the first when the field loads.
- **Why:** a non-finite row is a cell the field has no vector for (scVelo
  leaves NaN for cells it could not fit). Nothing is substituted: a silently
  zeroed vector would be an invisible wrong answer in a figure. A field with
  no finite row at all, or a value past float32, is refused, naming the first
  offending cell (`Vector field 'velocity_umap' cannot be drawn: not
  representable as float32 at cell 17.`).
- **Confirm:** `np.isfinite(vectors).all(axis=1).sum()` in Python counts the
  cells with a vector.
- **What to do:** nothing, if those cells truly have no vector; otherwise
  recompute the field upstream and write the file again. The exact error
  strings are listed in {doc}`07_troubleshooting_velocity_overlay`.

### 7) Magnitudes are huge (units/normalization mismatch)

- **What you see:** particles shoot off rapidly; trails look like streaks unrelated to local structure.
- **Why:** the vector field was computed in a coordinate system that doesn’t match the embedding scale (or magnitudes were not normalized).
- **Confirm:** reduce `Flow speed` to ~0.5×. If it still looks explosive, the raw vectors are likely too large.
- **What to do:** verify that vectors are computed in the same embedding coordinate system as the points (and that row order matches).

### 8) Row order mismatch (the “hardest” failure mode)

- **What you see:** overlay renders, but directionality looks nonsensical or contradicts known biology.
- **Why:** the vector field rows do not correspond to the same cells as the embedding rows.
- **Confirm:** compare a few cells by index between your embedding and vector field source; ensure no reindexing/shuffling happened between them.
- **What to do:** regenerate/export the vector field with consistent ordering. There is no UI-side fix.

---

## Scale edge cases

### 1) Huge datasets (hundreds of thousands to millions of cells)

- **What you see:** enabling the overlay is slow, or it becomes the main bottleneck.
- **Why:** even though vectors load lazily, the overlay still needs to simulate and render many particles every frame, and build spawn tables from visible cells.
- **Confirm:** performance improves immediately when you disable `Show overlay`.
- **What to do:** use the laptop-safe preset (`Particle density` 5K–10K, short trails, bloom=0), and consider enabling LOD + `Sync with LOD`.

### 2) Many views/snapshots visible

- **What you see:** overlay performance is fine in single view but collapses when comparing many views.
- **Why:** each view needs its own trail buffers (and potentially bloom buffers). GPU memory and full-screen passes multiply with view count.
- **Confirm:** switch to a single view; if performance returns, multiview is the multiplier.
- **What to do:** reduce number of views or disable bloom, then increase density only if you have headroom.

### 3) Large window + high-DPI (retina) screens

- **What you see:** the overlay is expensive even at moderate particle counts.
- **Why:** trail buffers scale with the number of pixels rendered.
- **Confirm:** shrink the browser window; if FPS improves, resolution is the bottleneck.
- **What to do:** use a smaller window for exploration; save “big window cinematic” for final screenshots with conservative settings.

---

## UI/state edge cases

### 1) Switching datasets while the overlay is enabled

- **What you see:** after loading a new dataset, the overlay turns off.
- **Why:** Cellucid resets the overlay on dataset changes to avoid carrying state across datasets.
- **Confirm:** the `Show overlay` checkbox is unchecked after a dataset swap.
- **What to do:** re-enable the overlay for the new dataset.

### 2) Switching dimension or embedding while the overlay is enabled

- **What you see:** the overlay may briefly show “Loading vector field…”, or draw nothing and say `Not drawn here: …`.
- **Why:** the overlay must load the vector field bound to the newly shown embedding; a field bound to another embedding is not drawn there.
- **Confirm:** the checkbox and the field stay as you set them; the line names the embeddings the field is bound to.
- **What to do:** wait for the reload; if nothing is drawn, show an embedding the field is bound to, or choose a field bound to this one.

### 3) Render mode = `Volumetric smoke cloud (beta)`

- **What you see:** you can’t find the overlay controls.
- **Why:** the overlay controls currently live in the Points rendering controls area.
- **Confirm:** **Visualization → Render mode:** is not `Points`.
- **What to do:** switch to `Points` render mode.

### 4) “All cells filtered out”

- **What you see:** the overlay is enabled but nothing draws, and the notification reads `Velocity overlay ready (no visible cells)`.
- **Why:** particles spawn from visible cells only; if no cells are visible, there is nothing to spawn from.
- **Confirm:** your filtered/visible cell count is 0 (or the plot is empty).
- **What to do:** relax filters (or disable the overlay until cells are visible again).

:::{note}
That notification says **ready**, not failed, on purpose: the overlay built its
spawn table correctly and the table came back empty. The different message
`Velocity overlay unavailable` means the spawn-table build itself threw, which
is a real failure — see {doc}`07_troubleshooting_velocity_overlay`.
:::

---

## Environment edge cases

### 1) WebGL/GPU issues (context loss)

- **What you see:** the canvas turns blank, or the overlay never renders again after a heavy operation.
- **Why:** GPU memory pressure can cause “WebGL context lost” events.
- **Confirm:** browser console shows WebGL context loss messages.
- **What to do:** reload the page; reduce overlay load (density, trails, bloom, fewer views).

### 2) Corporate/locked-down browsers

- **What you see:** some loading operations fail, or the app behaves inconsistently across machines.
- **Why:** browser policies, extensions, or GPU driver constraints can interfere.
- **Confirm:** load the same dataset in a clean profile with extensions disabled
  and inspect the first console or network error.
- **What to do:** allow the required origin and hardware acceleration in the
  managed-browser policy, and keep the browser, operating system, and GPU
  driver current.
