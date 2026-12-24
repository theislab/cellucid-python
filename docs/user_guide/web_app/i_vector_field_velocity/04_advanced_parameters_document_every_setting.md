# Advanced parameters

**Audience:** power users and figure-makers  
**Time:** 15–30 minutes  
**What you’ll learn:**
- What each advanced setting does (and which ones are purely cosmetic)
- How to produce readable overlays for talks/papers (without washing out the data)
- How to avoid “looks cool but misleading” parameter combinations

---

## Where these controls live

All advanced settings are under:

- **Visualization → Vector field → Advanced visual settings** (expand the dropdown triangle)

They only show up after you enable `Show overlay`.
The **Advanced visual settings** disclosure starts collapsed.

:::{important}
Advanced settings are powerful, but they can also make the overlay scientifically misleading (e.g., adding turbulence or heavy post-processing can suggest structure that isn’t in the data). Use them intentionally.
:::

---

## Particle rendering (exact UI labels)

These controls change how individual particles look.

| Setting (UI label) | Range (UI) | Default | What it does | Performance impact | Guidance |
|---|---:|---:|---|---|---|
| `Intensity` | 0.05–1.5 | 0.25 | Overall brightness/visibility of particles and trails. | Low–Medium | Increase if the overlay is too faint; decrease if it washes out the point cloud. |
| `Glow amount` | 0–1 | 0.30 | Adds a halo around particles (“neon” look). | Medium | Keep subtle for papers; glow can hide fine structure. |
| `Comet stretch` | 0–2 | 0.60 | Elongates particles in the direction of motion (makes direction easier to read). | Low | Good for presentations; moderate values are usually safe. |
| `Core sharpness` | 0–1 | 0.70 | Controls how crisp the particle core is (sharp vs soft). | Low | Lower sharpness can feel “smokier”; higher can look noisy at high density. |

---

## Trail settings (exact UI labels)

These controls change how motion accumulates over time.

| Setting (UI label) | Range (UI) | Default | What it does | Performance impact | Guidance |
|---|---:|---:|---|---|---|
| `Trail persistence` | 0.900–0.995 | 0.925 | How strongly the previous frame remains visible (higher = longer afterimage). | Medium | This is the “looks like fog” knob. Increase carefully. |
| `Chromatic fade` | 0–1 | 0.00 | Makes trails fade with different rates per color channel (rainbow trails). | Low | Leave at 0 for scientific figures; use only for artistic demos. |
| `Turbulence` | 0–1 | 0.30 | Adds organic noise to particle motion. | Low–Medium | For faithful representation, set low (0–0.2). High turbulence can obscure true directionality. |

### “Trail length” vs “Trail persistence” (don’t confuse these)

- `Trail length` (core control) changes **how long a particle lives** before respawning.
- `Trail persistence` (advanced) changes **how long pixels remain visible** as an afterimage.

If you want “short, readable” trails:

- reduce `Trail length` and/or reduce `Trail persistence`

If you want “long, cinematic” trails:

- increase `Trail length` and increase `Trail persistence` (but expect higher GPU cost).

---

## HDR and bloom (exact UI labels)

These controls add film-like glow and tone mapping. They can dramatically change the look.

The overlay's light is summed in high dynamic range and mapped to the screen
by its luminance, keeping each color's hue: a brighter flow is a brighter
version of its colors, and only where the display cannot show it any brighter
does it turn toward white, along its own hue. With every glow control at its
maximum the flow is mostly white, ringed by its own colors at full brightness
(viridis's slow end is a deep purple, so the ring of a slow flow is a vivid
purple); lower `Exposure`, `Intensity` or `Bloom strength` to see the colors
again.

| Setting (UI label) | Range (UI) | Default | What it does | Performance impact | Guidance |
|---|---:|---:|---|---|---|
| `Exposure` | 0.10–2.00 | 0.50 | Global brightness of the overlay’s HDR composite. | Medium | If everything is too dark, raise exposure slightly before raising opacity. |
| `Bloom strength` | 0.00–0.50 | 0.08 | How strong the glow spill is around bright particles/trails. | High | For scientific use, keep low (0–0.10). |
| `Bloom threshold` | 0.10–1.00 | 0.75 | How bright something must be before bloom applies. | Medium | Increase threshold to keep bloom only on the brightest pixels. |
| `Anamorphic ratio` | 1.0–3.0 | 1.2 | Makes bloom stretched horizontally (“cinematic streaks”). | Medium | Keep at exactly `1.0` for scientific figures — that also skips one of the glow's four passes. Free when bloom is off. |

:::{note}
**`Bloom strength` of `0.00` is a real performance lever, not only a visual one.**
At zero the overlay reallocates its render targets without any bloom textures and
skips the threshold and blur passes entirely, so the glow stage costs nothing at
all — this is why {doc}`05_performance_and_quality` puts it third in the triage
list. Everything else in this group (`Bloom threshold`, `Anamorphic ratio`)
becomes inert at the same time, because there is no bloom pass left for them to
configure.
:::

---

## Color grading (exact UI labels)

These controls change the final color/contrast of the overlay layer. They
apply after the tone mapping, to the colors the screen shows.

| Setting (UI label) | Range (UI) | Default | What it does | Performance impact | Guidance |
|---|---:|---:|---|---|---|
| `Saturation` | 0.50–2.00 | 1.15 | Makes colors more/less vivid. | Low | Avoid extreme saturation in scientific figures (can imply stronger magnitude differences than real). |
| `Contrast` | 0.50–2.00 | 1.05 | Expands or compresses intensity range. | Low | Too much contrast makes trails “clip” and hide subtle structure. |
| `Highlights` | 0.50–1.50 | 0.85 | Scales the bright end of the tone mapping. | Low | Lower highlights if bloom/opacity cause washout. |
| `Shadows` | 0.50–1.50 | 1.05 | Scales the dark end of the tone mapping. | Low | Increase slightly if trails disappear into a dark background. |

---

## Cinematic effects (exact UI labels)

These are almost entirely aesthetic.

| Setting (UI label) | Range (UI) | Default | What it does | Performance impact | Guidance |
|---|---:|---:|---|---|---|
| `Vignette` | 0–1 | 0.00 | Darkens image edges. | Low | Usually disable for scientific figures (can hide peripheral structure). |
| `Film grain` | 0.000–0.100 | 0.000 | Adds noise texture over the overlay. | Low | Disable for scientific figures; it can look like measurement noise. |
| `Chromatic aberration` | 0–1 | 0.00 | Separates color channels near edges (lens effect). | Low | Disable for scientific figures; can reduce readability and create false color edges. |

---

## Suggested workflows

### If you want a “clean scientific overlay”

1) Set `Turbulence` to 0 when you need the closest visual reading of the
   supplied vectors; add it only when procedural motion is intentional.
2) Keep `Bloom strength` low (0–0.08) and `Anamorphic ratio` close to 1.0.
3) Avoid chromatic effects (`Chromatic fade`, `Chromatic aberration`, `Film grain`).
4) Use shorter trails and moderate density (see {doc}`03_core_parameters_document_exact_ui_labels`).

### If you want a “presentation / cinematic overlay”

1) Increase `Comet stretch` (direction readability).
2) Increase `Trail persistence` a bit (but monitor washout).
3) Use modest bloom (avoid extreme).
4) Keep a separate “scientific export” preset so your visuals stay honest when you switch contexts.

## Scope and reproducibility

These controls change one global render layer; they are not stored separately
inside kept snapshots. A matching-dataset `.cellucid-session` does save their
current values through the sidebar control inventory. Record the field,
dimension, core controls, and advanced controls together when a rendered
appearance is evidence.

The real Pancreas field with every group expanded is shown in
{doc}`08_screenshots`. For session boundaries, see
{doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`; for figure
provenance, see {doc}`../k_figure_export/05_metadata_and_provenance`.
