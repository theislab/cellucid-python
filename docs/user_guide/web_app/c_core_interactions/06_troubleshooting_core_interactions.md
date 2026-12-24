# Troubleshooting (core interactions)

This page is a **symptom → diagnosis → fix** catalog for navigation, camera, render modes, multiview, and switching embeddings.

If you are brand-new to the UI, it may be faster to skim {doc}`01_navigation_modes_orbit_planar_free_fly` first, then come back here.

---

## “Unstick me” (fast reset sequence)

When things feel broken, these are the safest global actions:

1) Press `Esc` (exits pointer lock and often clears confusing focus state)
2) Switch navigation mode to **Orbit** (`O`)
3) Click the canvas once (restore focus)
4) Click **Reset camera**
5) If multiview is confusing, select the view you mean in **Compare views** and/or clear kept views

If the canvas is blank or you see WebGL errors, jump to {doc}`../a_orientation/02_system_requirements`.

---

## Symptom: “I can’t rotate / pan / zoom anymore”

### Likely causes (ordered)

1) You’re in **Planar** mode (rotation is disabled by design).
2) You’re in **Free-fly** mode and not actively looking (no drag / pointer lock confusion).
3) Pointer lock is active and you expected orbit/planar behavior.
4) The canvas does not have focus (scroll wheel/keys go to the page).
5) A highlight tool is actively capturing interactions.

### How to confirm

- Look at **Navigation → Mode** (Orbit/Planar/Free-fly).
- If the cursor is hidden and moving the mouse rotates the view, pointer lock is active.
- Click once on the canvas and try again (tests focus).

### Fix

1) Press `Esc`.
2) Switch to **Orbit** mode (`O`).
3) Click and drag on the canvas.
4) If you still feel “lost”, click **Reset camera**.

### Prevention

- Use Planar for 2D, Orbit for 3D; don’t fight the mode.

---

## Symptom: “WASD / shortcuts don’t work”

### Likely causes

1) Focus is in a text field or a dropdown: it keeps the keys typed in it (a
   dropdown's letters choose its options). A slider, a checkbox or a button
   never holds them.
2) A dialog, a menu or a list is open and focused: it keeps its keys.

### How to confirm

- Click the canvas and try `O` / `P` / `G`.
- Press `?` to open the in-app shortcut panel (if it opens, global shortcuts are working).

### Fix

1) Click the plot.
2) Press `Esc` to close a dialog or a menu, or to release a captured pointer.
3) After choosing a mode from the Mode dropdown with the keyboard, focus stays
   on it: use {kbd}`O` / {kbd}`P` / {kbd}`G` instead. Every key is listed in
   {doc}`../o_accessibility_privacy_security/03_keyboard_shortcuts`.

---

## Symptom: “My cursor disappeared / I’m stuck in capture pointer”

### Likely causes

- Pointer lock is active (free-fly mode, Capture pointer enabled).

### How to confirm

- Mouse movement rotates the camera without dragging.

### Fix

1) Press `Esc` (exits pointer lock).
2) If you want to prevent re-entry, uncheck **Capture pointer** in free-fly controls.

### Prevention

- Only enable Capture pointer when you intentionally want FPS-style looking.

---

## Symptom: “The wrong panel moves in grid compare”

### Likely causes

1) You are interacting with the **focused view** (last clicked), not the view you’re looking at.
2) **Link cameras** is on and the panel that moved shows the same embedding as the focused one: linked views move together.

### How to confirm

- Click inside the panel you want to control, then drag/scroll again.
- In **Compare views**, rows marked `linked` share one camera.

### Fix

- Click inside a panel before navigating it.
- Turn **Link cameras** off to give views of the same embedding their own cameras. Views of different embeddings never share a camera.

---

## Symptom: “A 3D view will not rotate next to a 2D view”

### Likely causes

- The 3D view is not the focused view, or you chose **Planar** for it.

### How to confirm

- Select its row in **Compare views**: its navigation mode (`Orbit`, `Pan`, `Fly`) is shown on the row and in **Navigation → Mode**.

### Fix

- Press its mode on the row, or focus it and press `O`. Every view keeps its own mode; the 2D view keeps panning.

---

## Symptom: “Link cameras is grayed out”

### Likely causes

- No two open views show the same embedding. Cameras link only between views of one embedding.

### Fix

- Show the same embedding in two views (`View N map`), or keep a view of the one you want to compare.

---

## Symptom: “The embedding I want is not in the picker”

### Likely causes

- It is not turned on under **Session › Data mapping › Embeddings**, or the dataset does not have it.

### How to confirm

- Open the checklist: every embedding the dataset has is listed, with the reason when it cannot be drawn.

### Fix

- Turn it on and press **Apply**; it then appears in every view's picker. See {doc}`../b_data_loading/13_data_mapping`.

---

## Symptom: “Keep view does nothing”

### Likely causes (ordered)

1) You are in **smoke render mode** (kept views are points-only).
2) No dataset is open (the button's tooltip names the reason).
3) The device ran out of GPU memory for the views shown at once: the new view
   reports `Keep view failed`. Show fewer views at once or remove one.

### How to confirm

- Check **Visualization → Render mode**.
- If it’s `Volumetric smoke cloud (beta)`, kept views are blocked.

### Fix

1) Switch render mode to **Points**.
2) Click **Keep view** again.

---

## Symptom: “I can’t switch to smoke mode”

### Likely cause

- You have snapshots (kept views). Smoke mode is intentionally blocked when snapshots exist.

### Fix

- Clear snapshots (Compare views → Clear), then switch to smoke.

---

## Symptom: “Smoke mode is blank”

### Likely causes (ordered)

1) Cloud density is too low for your current dataset/visibility.
2) Almost all points are filtered out (nothing to render).
3) GPU/driver instability (rare; usually also affects points mode).

### How to confirm

1) Switch back to **Points** mode. If points are visible, data is present.
2) Clear filters/outlier thresholds and try smoke again.

### Fix

- Increase **Cloud density**.
- Reduce filters so something is visible.

---

## Symptom: “Smoke mode is extremely slow”

### Likely causes

- Render resolution too high for your GPU (it runs from 0.25× to 1.00×).
- Ray quality too high.
- Grid density high, which lengthens every density build and adds samples to
  every ray.

### How to confirm

- Lower render resolution, then ray quality. If frame rate improves, the
  steady-state ray-marching cost was dominant. If entering smoke, changing a
  filter, or recoloring is the slow part, lower grid density instead.

### Fix (fastest wins)

1) Lower **Render resolution**.
2) Lower **Ray quality**.
3) Lower **Noise detail**.
4) Lower **Grid density**.
5) Set **Animation speed** to 0 (`Still`) if nothing needs to move: a settled
   still view is not redrawn.

---

## Symptom: “Graphics reset by the browser”

This is almost always GPU memory pressure (or a driver reset).

### Fix

- Usually nothing: the viewer restores the graphics as soon as the browser
  gives the context back, with your filters, selections, kept views and
  analyses.
- If the graphics do not come back, press **Reload** in the dialog: it says
  whether this browser keeps the history; if not, press **Save session** first.
- If the dialog says *The graphics could not be restored*, the session
  captured at the loss has already been downloaded: press **Reload**, then
  open that session.
- If it repeats, reduce GPU load (fewer views, points mode, lower quality settings).

Full details and prevention: {doc}`../a_orientation/02_system_requirements` → “Graphics reset by the browser”.

---

## Symptom: “After switching embedding, everything looks empty”

### Likely causes

- Camera framing is poor for the new embedding.
- Filters removed almost all visible points.

### Fix

1) Click **Reset camera**.
2) Clear filters/outlier thresholds.
3) Check the view's navigation mode: Planar for 1D and 2D, Orbit for 3D. A mode you chose for that view in that dimension before is kept.

---

## Symptom: “Pointer lock / fullscreen doesn’t work in notebooks”

### Likely cause

- The viewer is embedded in an iframe that does not allow pointer lock/fullscreen.

### Fix

- Use the standalone web app context for those features, or adjust iframe permissions.

---

## Reporting a bug (what to include)

If you’re filing an issue or asking for help, include:

- your browser + version,
- your OS + GPU (from `chrome://gpu` or equivalent),
- whether you were in points or smoke mode,
- how many views were open, what each showed (its row in **Compare views**), and whether **Link cameras** was on,
- a screenshot of the relevant sidebar section (navigation/render/multiview),
- any console error text (copy/paste).
