# Camera controls (advanced)

**Audience:** power users, demo builders, and anyone who wants controls to “feel right”  
**Time:** 10–15 minutes  
**What you’ll learn:**
- Every camera/navigation knob in the UI (and when it applies)
- Keyboard shortcuts that affect camera/navigation
- What “Reset camera” does (and what it doesn’t)
- Persistence: what is saved in sessions vs browser preferences

---

## Where camera/navigation controls live

All navigation/camera controls are in:

- **Navigation** accordion
- **Camera path** accordion → saved positions, timing, and interpolation
  ({doc}`08_camera_path`)

The controls shown depend on the current navigation **Mode**:

- Orbit controls (keyboard speed, Google Earth-style drag, orbit anchor)
- Planar controls (keyboard speed, zoom-to-cursor, invert axes)
- Free-fly controls (look sensitivity, move speed, pointer lock, invert look)

---

## Camera path

Saved camera positions played as a film are the **Camera path** section, a
page of its own: {doc}`08_camera_path`.

---

## Orbit controls (what each knob does)

In Orbit mode you rotate around an anchor.

- **Keyboard speed**: scales orbit rotation + zoom speed for keyboard navigation.
- **Google Earth-style drag** (default on): flips horizontal drag direction (A/D and mouse drag feel “grabby”).
- **Show orbit anchor** (default on): shows a compass-like overlay (helps orientation in 3D).

---

## Planar controls

Planar mode is a 2D map-like camera.

- **Keyboard speed**: scales planar pan + zoom speed for keyboard navigation.
- **Zoom to cursor** (default on): zoom centers on cursor location (not the view center).
- **Invert axes**: flips pan direction (useful on some trackpad/remote setups).

---

## Free-fly controls

Free-fly is first-person movement.

- **Look sensitivity**: how fast mouse motion rotates the view.
- **Move speed**: movement speed through the scene.
- **Invert look axes**: flips the mouse look direction (both X and Y).
- **Capture pointer**: a checkbox that enables pointer lock (FPS-style mouse
  look without dragging).
  - Ticking it requests pointer lock immediately. If the browser wants a
    gesture on the canvas first, click the canvas once and it is requested
    again.
  - Exit pointer lock with `Esc`.
  - It can only be enabled in Free-fly; the other two modes do not offer it.
  - Pointer lock can be blocked in iframes and some managed browser setups.
- **Projectile shooting** (optional): enables a “click/hold-to-charge” demo interaction.

```{figure} ../../../_static/screenshots/web_app/navigation-controls-freefly.png
:alt: The Navigation block with Mode set to Free-fly: Look sensitivity and Move speed sliders with their readouts, Invert look axes and Projectile shooting, and Capture pointer with its (i).
:width: 488px

The complete Free-fly control set, with the printed readouts beside each
slider. Those readouts are the value that matters — the slider position is a
0–100 control position, and the number beside it is what the camera actually
uses.
```

---

## Keyboard shortcuts that affect camera/navigation

{doc}`../o_accessibility_privacy_security/03_keyboard_shortcuts` lists every
key, from the same table as the in-app **Keyboard shortcuts** panel
({kbd}`?`). The camera's: {kbd}`R` resets the camera (framing only, below),
{kbd}`O` / {kbd}`P` / {kbd}`G` choose Orbit / Planar / Free-fly, {kbd}`W`
{kbd}`A` {kbd}`S` {kbd}`D` orbit, pan or move (by mode), {kbd}`=` {kbd}`]`
and {kbd}`-` {kbd}`[` zoom in Orbit and Planar, {kbd}`E` {kbd}`Q` move up and
down in Free-fly, and {kbd}`Shift` speeds any of them up.

They act on the focused view (linked views follow it). A text field or a
dropdown keeps the keys typed in it; a slider, a checkbox or a button does
not, so after moving **Keyboard speed** {kbd}`W` moves the camera at once.
A mode chosen from the Mode dropdown with the pointer hands the keys back to
the plot at once; chosen from the keyboard, focus stays on the dropdown, whose
letters choose its options (press {kbd}`G`, {kbd}`O` or {kbd}`P` instead).

A key moves the camera for the time it is held, measured from the key's own
press and release: a tap shorter than a frame still moves it, and on a slow
frame (a large dataset on a modest GPU) equal presses move it equally.

---

## Reset behavior

**Reset camera** (the button under Navigation) and the {kbd}`R` key do the same
thing to the view in focus:

- The camera goes back to the camera the dataset opened with: the one its saved
  session or published preset put, captured once that starting view is applied.
  Where it had none, or in a dimension the dataset did not open in (you
  switched UMAP 3D to 2D, say), it goes to the default framing. In 3D that is
  near enough to fill the picture and far enough to hold every open cell, from
  whichever side you look and in a window of any shape; in 1D and 2D it shows
  the whole map. Hidden cells count: a filter moves no camera.
- The navigation mode stays. In **Free-fly** the camera is placed where the
  opened Orbit camera sits, looking at the data, so the framing is the same in
  every mode.
- Nothing else changes: the point size, background, lighting and the other
  controls under Visualization keep what you chose. Each has its own control.

An agent's **Reset the camera and display** (`display.reset`) does more: the
camera as above, the mode the view's current dimension implies (**Orbit** in 3D,
**Planar** in 1D and 2D, handing navigation back to the dimension rule of
{doc}`05_dimension_switching_1d_2d_3d`), and the visualization and navigation
controls back to what the dataset opened with.

---

## Persistence (what gets remembered)

Cellucid uses multiple persistence layers:

- **Session files (`.cellucid-session`)**: **Save…** and **Open…** keep camera
  state, Camera Path keyframes, timing, interpolation, navigation interaction
  controls, Loop playback, Autoplay, and the other current UI control values.
- **Browser preferences (`localStorage`)**: small UI preferences like background/theme can persist across reloads.

Camera Path keyframes are dataset-dependent session state. They restore only
for the matching dataset and are cleared when the active dataset changes.
They remain stopped unless the saved path explicitly enabled Autoplay.

Pointer lock state is not saved in sessions or browser preferences:

- the browser requires a user gesture before it enters pointer lock;
- active pointer lock ends when you exit free-fly or press `Esc`.

---

## Deep path (exact slider mappings)

This section is for readers who want repeatable “feel” across machines and sessions.

### Look sensitivity (Free-fly)

- UI slider range: 1–30 (default 5)
- Internal mapping: `radians_per_pixel = slider_value * 0.0005`

### Move speed (Free-fly)

- UI slider range: 1–500 (default 100)
- Internal mapping: `units_per_second = slider_value / 100`

### Orbit keyboard speed

- UI slider range: 1–100 (default 40)
- Internal mapping: `multiplier = slider_value / 100`

### Planar keyboard speed

- UI slider range: 1–100 (default 100)
- Internal mapping: maps to a small pan-speed factor in approximately `[0.001, 0.0075]` (higher = faster).

---

## Troubleshooting (camera controls)

### Symptom: “WASD moves the page, not the camera”

**Likely causes:**

- the canvas does not have focus (the page is scrolling),
- a dropdown/slider is focused,
- you are typing in an input.

**Fix:**

1) Click the canvas once.
2) Press `Esc` to clear pointer lock/focus if needed.

### Symptom: “Capture pointer doesn’t work”

**Likely causes:**

- you are not in free-fly mode,
- the browser blocked pointer lock (iframe policy or managed settings),
- you didn’t trigger it with a user gesture.

**Fix:**

1) Switch to **Free-fly**.
2) Enable **Capture pointer**.
3) Click the canvas to request pointer lock.

For more symptoms, see {doc}`06_troubleshooting_core_interactions`.
