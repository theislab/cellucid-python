# Troubleshooting (Web App): Start Here

This page is a **triage map**: what you see → what it means → where the real fix lives.

There are two ways in.

- **If Cellucid told you something**, go to {ref}`find-the-message`. It lists the
  things the app actually says, grouped by what they mean, and points each one
  at the page that explains it. This is the fastest route.
- **If nothing is on screen and it just feels wrong**, use the
  {ref}`symptom picker <symptom-picker>` below.

If you can load a demo dataset but not yours, it’s usually **data loading / dataset format**.

---

## 2-minute triage (do this first)

1) Confirm WebGL2 works on this machine: {doc}`../a_orientation/02_system_requirements`  
2) Check you’re not in a “looks broken but isn’t” state:
   - **Visible cells**: do you have `0 visible` due to filters? → {doc}`../e_filtering/07_troubleshooting_filtering`
   - **Active view**: are you editing the intended panel (live vs snapshot)? → {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples`
   - **Still starting**: if controls look grayed out, read the line under the
     **Open data** heading — see {ref}`starting-up`.
3) Reload in a clean state (private window; extensions off)  
4) If only one dataset fails, try a known-good demo dataset  
5) Open DevTools → Console and copy the **first** error, to {ref}`report it <report-a-problem>`

---

(find-the-message)=
## Find the message you saw

Cellucid’s failure messages are specific: different causes say different
things. Matching the wording is worth the effort: it usually identifies the
cause on its own.

### The app refused to start at all

**Data the link names did not open.** When the dataset, file, catalog or
server the address names (`?data=`, `?remote=`, `?dataset=`, a sample
catalog's default) cannot be read, Cellucid still starts, without it. The
panel over the empty viewer says **The data could not be opened** and the
reason, as its notification says it (a file Cellucid does not read, a folder
without `datasets.json`, a file that is not
shared, a host that did not answer); **Details** holds the raw error, which
the notification log and the browser console keep too. **Try again** reloads
the same address; **Open without this link** closes the panel and removes
those settings from the address, leaving Cellucid open to choose other data.

**A link Cellucid cannot read** (a parameter given twice or empty, spaces
around a value, `anndata=` other than `true`, a `source` other than
`local-demo` or `remote`, a server and data at once, a `remote` that is no web
address, a viewer address Python or R did not write, a `dataset` its source
does not hold) is said the same way, naming the parameter and what is wrong
("This link names "dataset" 2 times; a link names it once."), with **Open
without this link** first: opening it again meets the same refusal. A
`remote` server address is read as the address bar reads one, so a trailing
slash or an upper-case scheme is the same server.
When asking again cannot change the answer, **Open without this link** comes
first. See {doc}`../b_data_loading/08_troubleshooting_data_loading`.

**The app itself could not start.** A full-screen card means Cellucid cannot
run at all. Its heading says why, **Details** holds the exact message, and it
offers **Try again**, **Open Cellucid without this link** when the address
carried launch settings, and the guide for that problem.

| The heading says | What it means | Go to |
|---|---|---|
| **This browser cannot run Cellucid** | The browser has no WebGL2 (Details: `The viewer got no WebGL2 context from the browser.`) or is older than Cellucid needs: old browser, disabled hardware acceleration, a managed-device policy, or a remote-desktop session | {doc}`../a_orientation/02_system_requirements` |
| **The browser's graphics stopped working** | The browser has WebGL2 but its graphics process was reset, lost the page's context, or would not make another (too many pages drawing at once) | close other tabs that draw 3D graphics, reload; restart the browser if it happens again |
| **Cellucid could not load** | One of the app’s own files failed to download, or does not fit the others, so nothing could run | reload; see *The line turns red* below |
| **Cellucid has been updated** | The page was loading while a new version was published, so its files are of two versions | **Reload** |
| **The data could not be opened** | The Cellucid server the page itself is served from (`cellucid serve`, Jupyter) could not be read | {doc}`../b_data_loading/08_troubleshooting_data_loading` |
| **A server did not answer** | A server startup was waiting on (the page's own server, the sample catalog, a published default view) sent nothing for 60 s | {doc}`../b_data_loading/08_troubleshooting_data_loading` |
| **Cellucid could not start** | Anything else: a fault of Cellucid itself (a link Cellucid cannot read is not this card, see above) | Details, then {doc}`../p_developer_docs/02_local_development_setup` or report it |

A blank page instead of a card, or “module script failed to load” in the
console, means the app’s own files were not served correctly (wrong MIME type,
opened via `file://`): see {doc}`../p_developer_docs/02_local_development_setup`.

If JavaScript is disabled the card reads **Cellucid needs JavaScript**.

A browser that keeps nothing for the site (site data or cookies blocked, some
private windows) runs Cellucid all the same: it says once, after the start window,
**Nothing is kept**, and settings, histories and stored datasets last until
the page closes.

---

### A dataset would not load

These four messages look similar and mean four different things. This
distinction is the single most useful thing on this page.

| The message contains | Cause | What to do |
|---|---|---|
| **“was canceled”** | The request was aborted — you switched datasets, disconnected, or navigated away mid-load. **Nothing is wrong.** | Retry the load. If it cancels on its own, something else is switching the source underneath you. |
| **“is longer than the longest text this browser can hold”** | A metadata file is bigger than any browser can parse, not a corrupt file | See {ref}`size-limits` below |
| **“response body transfer failed”** | The connection dropped partway through | Network, VPN, proxy or a server that closed early. Retry, then check the server. |
| **“must contain valid JSON”** | The content is malformed | The file is not what it claims to be. {doc}`../b_data_loading/08_troubleshooting_data_loading` |

When a connection or catalog fails, the interface writes a full sentence of
the form *“&lt;what&gt; &lt;failed how&gt;: &lt;cause&gt; &lt;what to do&gt;”*.
The cause phrase tells you which class of failure it was:

| The sentence says | Meaning | Go to |
|---|---|---|
| “… was not found at `<host>` (HTTP 404 …)” or “nothing is published at that address” | 404 — the path is wrong | {doc}`../b_data_loading/08_troubleshooting_data_loading` |
| “`<host>` refused … (HTTP 403 …) … the link's permissions” or “the server refused access” | 401 or 403 — it exists but you cannot read it | Check that the data is shared publicly, or that you are signed in |
| “the server rejected the request” | Some other 4xx | Check the address |
| “`<host>` is not answering (HTTP 5xx …): a problem on `<host>`'s side” or “the host is not answering” | 5xx — not your fault | Wait and retry |
| “… could not be laid out for the viewer …”, “… could not be read …” or “Cellucid's server in Python (or R) failed on this request …” | The Cellucid server you opened says itself what went wrong | Do what the sentence says; the terminal, notebook or R session the server runs in shows more |
| “`<host>` is limiting requests from this network (HTTP 429)” | The host's rate limit | Wait the time it names, then retry |
| “larger than Cellucid opens in a browser” | The browser could not allocate the memory the data needs | Serve it with `cellucid serve`, or publish a smaller file; {doc}`../b_data_loading/04_server_tutorial` |
| “not in a format Cellucid can read” | The bytes arrived but are not in a format Cellucid reads | Check the format list, then write it again (for example with anndata or `cellucid.prepare()`); {doc}`../b_data_loading/07_file_format_expectations` |
| “nothing readable came back” | Offline, DNS failure, **CORS**, or an address that does not hold Cellucid data | {doc}`../b_data_loading/08_troubleshooting_data_loading` |

:::{tip}
**CORS is never named on the dataset path**, because the browser does not tell
the page whether a request was blocked by CORS or simply answered with something
unreadable. That is what “nothing readable came back” covers. If you host your
own datasets and the address is definitely right, check the CORS headers first —
open DevTools → Network and look for a request with no response body.
:::

(size-limits)=
### It says something exceeded a limit

Cellucid has no fixed size ceilings: an `.h5ad`, a Zarr store and their
metadata load at any size. What remains are the limits of
the browser itself, and each is reported by name rather than as a crash:

- **An array the browser cannot allocate** is refused as too large, naming the
  bytes it needed; Cellucid then keeps less in its caches until memory allows
  more ({ref}`memory-budgets`). Close other tabs, or use
  {doc}`../b_data_loading/04_server_tutorial`, where Python holds the data and
  the browser receives only what it asks for.
- **A metadata document longer than the browser's longest text** (about half a
  billion characters) cannot be parsed by any reader; the message names the
  file.
- **A session file frame** holds at most 4 GiB − 1 bytes, the session format's
  own limit.

---

### Something on the plot did not respond

| The message says | What it means | Go to |
|---|---|---|
| “That click did not land on a cell, so there is nothing to select. Zoom in or raise Point size to make cells easier to hit: only the cells the viewer is currently drawing can be clicked.” | A click hits the dot drawn under the pointer, at its drawn size, plus a few pixels of slack. Zooming in, raising **Point size**, or turning off level of detail all make cells easier to hit | {doc}`../f_highlighting_selection/06_troubleshooting_highlighting` |
| “That cell has no value on that panel's field, so there is nothing to select.” | The cell is real but missing on the field the panel you pressed is colored by | {doc}`../d_fields_coloring_legends/03_color_by_behavior` |
| “That panel is not colored by a field, so there is nothing to select.” | The panel you pressed has no color-by field; an annotation gesture reads the pressed panel's field, not the focused view's | {doc}`../f_highlighting_selection/02_selection_tools_document_each_tool` |
| “That gesture ended outside the view, so nothing was selected.” | The drag was released off the panel | {doc}`../f_highlighting_selection/02_selection_tools_document_each_tool` |
| “That gesture did not change the selection.” | The gesture worked; it just selected what was already selected | — |
| “Color by a field first (Coloring & filtering), then Alt+click a cell.” (Selection (i)) | No panel on screen is colored by a field; choose a categorical or numeric field first | {doc}`../d_fields_coloring_legends/02_field_selector_ux` |

:::{note}
A click hits the dot drawn under the pointer, at its drawn size, plus a few
pixels of slack, and only cells the viewer is currently drawing can be hit.
Zooming in and raising **Point size** both make dots larger and so easier to
hit; turning off level of detail makes every cell hittable.
:::

---

### WebGL stopped

| The message | Meaning | Go to |
|---|---|---|
| **“Graphics reset by the browser”** dialog, restoring, with **Save session** (and **Reload** only if restoring failed) | The GPU dropped the context, usually from memory pressure or a driver reset. The viewer rebuilds every GPU object from the page when the browser gives it back, keeping filters, selections, kept views and analyses; the session was saved in the page first | {doc}`../n_benchmarking_performance/07_troubleshooting_performance` |
| “The graphics could not be restored. Save the session, then reload the page to continue.” (the same dialog, now with **Reload**) | The graphics did not come back; the session captured at the loss was already downloaded (**Save session** writes it again) | **Reload**, then open that session ({doc}`../a_orientation/02_system_requirements`) |
| “Volumetric smoke isn't available on this device: …” (titled **Volumetric smoke unavailable**) | This browser's graphics driver lacks something the smoke cloud needs, most often float blending (iPhone/iPad Safari, many Android browsers); the view stays in Points | {doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke` |
| “Volumetric smoke could not be built. Points rendering works as usual.” / “Volumetric smoke stopped rendering, so the view is back in Points.” | A smoke build or frame failed; the view is in Points and the technical detail is in the browser console | {doc}`../c_core_interactions/03_render_modes_points_vs_volumetric_smoke` |
| “volumetric smoke draws one view; remove the kept views first (Clear, beside Layout)” (the dimmed smoke choice) | Smoke mode is single-view only | {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples` |
| “Velocity overlay unavailable” | The overlay could not be built for this dataset or dimension | {doc}`../i_vector_field_velocity/07_troubleshooting_velocity_overlay` |

---

### Fields, genes and legends

| The message | Meaning | Go to |
|---|---|---|
| **“No gene matches”**, followed by your query and a count of how many gene names the dataset publishes | The gene is not in *this dataset*. The count is the point: a dataset often carries a chosen subset of the source data, so a real gene can be legitimately absent | {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends` |
| “This dataset publishes no gene expression fields, so no gene panel can be built.” | There is no expression data at all here, so no marker or gene analysis is possible | {doc}`../h_analysis/08_analysis_mode_genes_panel` |
| `<gene> is not a gene in this dataset.` (after Enter in **Gene expression**, or choosing a gene in an analysis result) | No gene of the gene list in use has that name. For an analysis result, it was computed from another gene list than the one **Session › Data mapping › Genes** shows | {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends` |
| `Gene names are still being read: <gene> can be chosen once they are listed.` | The dataset's gene names are read right after its first view; choose the gene again once **Gene expression** can be typed in | {doc}`../d_fields_coloring_legends/02_field_selector_ux` |
| `<field> is not shown: a saved view is being restored.` (or `the gene list changed while it was read … and no longer has it`) | A field or gene was chosen while a session or a sample's saved view was being restored, or while the gene list was replaced by one without that gene. Choose it again when that has ended | {doc}`../d_fields_coloring_legends/02_field_selector_ux` |
| **“Gene cannot be shown”**, a multi-line notification naming the gene, counting its `+Infinity` / `-Infinity` / `NaN` values and listing the first affected cells | The values arrived and cannot be placed on a color scale. The active field never changed. This is a values problem, not a transport one — repair the data at the source | {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends` |
| `Field "X" has no value in any of N cells, so it has no color scale.` | Every value in that column is `NaN`, so there is nothing to scale — usually a column that was never computed | {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends` |
| “Could not load the field: …” | A field could not be loaded. Read the rest of the line: if it counts non-finite values it is the case above, otherwise the data could not be fetched | {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends`, then {doc}`../b_data_loading/08_troubleshooting_data_loading` |
| “Cellucid could not read gene X.” / “Cellucid could not read field X.” with **Try again** | The read never finished — a dropped connection, a stopped server, a refused payload. The `Loading …` card closes and this one takes its place; the reason is under its **Details** | {doc}`../b_data_loading/08_troubleshooting_data_loading` |
| “This dataset has no neighbor graph, so Neighbors cannot select; use Within radius or Lasso.” | kNN selection needs a neighbor graph (`obsp`), which this dataset does not hold | {doc}`../f_highlighting_selection/02_selection_tools_document_each_tool` |

:::{note}
If you ever see a message containing a literal `{symbol}`, `{name}` or similar
in curly braces, that is a bug — please report it with
{doc}`../n_benchmarking_performance/09_reporting_performance_bugs`.
:::

---

### Sessions, exports and analysis

| The message | Meaning | Go to |
|---|---|---|
| A red **Load the session file** card: “the file is damaged. It was not opened; the history shown is unchanged.” (or “it does not hold together as a history”) | The session file or saved state did not validate; what is wrong is behind the card’s **(i)**. The useful question is whether it was saved on this dataset | {doc}`../l_sessions_sharing/10_troubleshooting_sessions` |
| “The dataset is open, but its published sample view could not be applied” | The dataset opened; only its saved default view did not | {doc}`../l_sessions_sharing/07_versioning_compatibility_and_dataset_identity` |
| A red **Export the figure** card | Figure export could not complete; why is on its line or behind its **(i)** | {doc}`../k_figure_export/07_troubleshooting_figure_export` |
| “Exact point export requires WebGL2…” / “…requires camera matrices…” | A capability the exact-point renderer needs is missing right now | {doc}`../k_figure_export/03_export_formats_and_renderers` |
| A red card with an analysis's name, in its panel and as a notification, or a notification titled **Analysis error** | An analysis could not run; the reason is on its line or behind its **(i)** | {doc}`../h_analysis/10_troubleshooting_analysis` |
| “Memory was running short, so Cellucid let go of …. They are read again when needed.” | The browser refused an allocation: Cellucid lowered what it lets itself keep, and the caches named gave memory back (cached copies, field data and layouts no view shows, decoded chunks, page values of analyses). Nothing open was stopped or closed; what went is read again when needed, and the limit comes back as memory allows | {ref}`memory-budgets` |

---

### Community annotation and GitHub

| The message | Meaning | Go to |
|---|---|---|
| “Cellucid could not reach the community-annotation service at …” | The service is down, your connection failed, or, for a deployment of your own, its origin is not allowed by the service (`ALLOWED_ORIGINS`). This one **does** name CORS | {doc}`../j_community_annotation/02_author_guide` |
| “What answered at … is a web page, not the community-annotation service…” | This network asks you to sign in first, or blocks the address | {doc}`../j_community_annotation/01_annotator_guide` |
| “The community-annotation service (…) is not answering (HTTP …)…” | The service, or GitHub behind it, is failing; it usually passes. Nothing you did is lost | {doc}`../j_community_annotation/01_annotator_guide` |
| “Your GitHub sign-in expired or was revoked. Sign in again to Pull or Publish; your unpublished changes stay in this browser.” | GitHub refused the sign-in; it is forgotten here | {doc}`../j_community_annotation/01_annotator_guide` |
| “Lost access to &lt;repo&gt;. GitHub returned 403” | Permissions changed on the repository | {doc}`../j_community_annotation/02_author_guide` |
| “Annotation repo not accessible (deleted/renamed or access removed)” | The repository moved or you lost access | {doc}`../j_community_annotation/02_author_guide` |
| “Repo &lt;repo&gt; is missing …” | The repository does not have the expected annotation layout | {doc}`../j_community_annotation/02_author_guide` |
| “Sign in required.”, “No annotation repo connected.”, “No dataset is open.” | A precondition is not met yet | {doc}`../j_community_annotation/03_ui_reference` |
| “… has no settings for “…” yet” | You are an author, and this dataset is not set up in the repository: add its columns, then Publish. Set up before, it had another dataset id then | {doc}`../j_community_annotation/02_author_guide`, {doc}`../b_data_loading/06_dataset_identity_why_it_matters` |

---

### Notebook / Jupyter

These messages name what opened the viewer, as its server says
(`/_cellucid/info`, `runtime`): “the notebook” (a Python notebook kernel),
“the Python session” (a script or session), “the cellucid serve command”,
“the AI app's Cellucid” (`cellucid mcp`), “the R session” (`cellucid_view()`,
`cellucid_serve()`) or “the AI app's cellucid_mcp() server” (R's
`cellucid_mcp(open = …)`). Below, *the notebook* stands for whichever it is.

| The message | Meaning | Go to |
|---|---|---|
| **“Jupyter command failed”** (“Python command failed”, “R command failed”, …) — “The notebook's “&lt;type&gt;” command did not run: … The viewer is unchanged; correct the call in the notebook and run it again.” | A command sent from Python or R was rejected by the viewer. Nothing changed, so re-running a corrected cell is safe | {doc}`../b_data_loading/05_jupyter_tutorial` |
| **“Answer not sent”** — “The notebook's “&lt;type&gt;” action was done, but the notebook went away before the answer.” | The command ran, so what it changed is in the viewer and its history; the kernel stopped, or the viewer was opened in another page, before the notebook could be told. Do not run the cell again for its effect: look at the history first | {doc}`../b_data_loading/05_jupyter_tutorial` |
| **“Answer not sent”** — “… was done, but its answer could not be sent: …” | The command ran and its result could not be put into an answer. The notebook is told the same (`viewer-answer-not-sent`). This is a fault of the viewer: please report it with the sentence | {doc}`../b_data_loading/05_jupyter_tutorial` |
| **“Viewer stopped”** — “The notebook, which opened this viewer, stopped (its server no longer answers). The last complete view stays as it is. Run the notebook cell that opened it again.” | The kernel, script, `cellucid serve`, the AI app's MCP server or the R session went away; the last sentence says how to open the viewer again. What you see is the last good state, not live | {doc}`../b_data_loading/05_jupyter_tutorial` |
| **“Viewer disconnected”** — “The notebook is running, but this viewer cannot open its channel (…). Something between this page and the host does not pass WebSockets…” | A browser-tab viewer's channel (one WebSocket, `/_cellucid/ws`) is blocked by a proxy (a notebook widget has no WebSocket) | {doc}`../b_data_loading/05_jupyter_tutorial` |
| **“Viewer opened elsewhere”** | The same viewer was opened in another page; this one stops following the notebook | {doc}`../b_data_loading/05_jupyter_tutorial` |
| “The selection is kept here, but the notebook was not told of it…” | The selection is real in the browser; Python or R was not told | {doc}`../b_data_loading/05_jupyter_tutorial` |

---

(starting-up)=
### “The buttons are grayed out” / “I clicked and nothing happened”

The data-source, renderer and benchmark controls start **disabled** and are
enabled only once the code that responds to them is wired up. While the app is
starting, a line under the **Open data** heading, above the dataset picker,
reads:

> Starting Cellucid. The controls below open as soon as it is ready.

When it changes to *“Data sources are ready…”* the controls are live. Screen
readers announce this, and each control is described by that line.

So:

- **Grayed out for a moment on a slow start** — expected. Wait. They open as
  soon as the interface is built (only a data server or a link the address
  names is read first); they do not wait for a dataset to load. Anything you
  choose while your last dataset opens replaces it
  (see {ref}`changing-dataset-while-loading`).
- **A click that did nothing at all** — a bug worth reporting.
- **Never becomes ready** — that is a startup failure. Look for the full-screen
  startup failure card, or check the console.
- **The line turns red and reads “Cellucid could not load its code…”**, under a
  card headed **Cellucid could not load** — one of
  the app's own files failed to download (a dropped connection, a proxy or
  firewall, a browser extension that blocks requests to this site, or a site
  update that landed while the page was loading), so nothing could start. Check
  the connection and reload the page; if it persists, try with extensions
  disabled. Ad and tracking blockers refusing the usage-analytics files do
  *not* cause this: analytics is optional and the app starts without it.
  “Cellucid could not run its code: one of its files does not fit the others”
  is the same card for a file that arrived but could not run; reload. When the
  server already has a newer version, the card is headed **Cellucid has been
  updated** and **Reload** opens it.
- **A notification “Cellucid has been updated”** while you work — the page was
  opened before a new version was published, and a part it loads on demand
  (the benchmark panel, figure export, analysis plots) is not of its version.
  Share a session file (State › Session › Save…) if you want to keep what is open,
  then choose **Reload**.

---

(symptom-picker)=
## Choose your problem (symptom picker)

| What you’re seeing | Start here |
|---|---|
| App won’t open / blank page / WebGL2 message | {ref}`Installation & environment <install-env>` |
| Dataset won’t load / spinner forever / missing embeddings | {ref}`Data loading failures <data-loading>` |
| Blank canvas after load / “context lost” / choppy FPS | {ref}`Rendering & GPU issues <rendering>` |
| Selection tools feel wrong / highlights disappear / counts don’t match | {ref}`Selection & highlight issues <selection-highlighting>` |
| Analysis is empty / DE or markers look wrong / windows don’t restore | {ref}`Analysis issues <analysis>` |
| Export fails / downloads blocked / SVG/PDF/PNG looks wrong | {ref}`Export issues <export>` |
| Community annotation Pull/Publish/consensus issues | {ref}`Community annotation issues <community-annotation>` |
| Keyboard shortcuts do nothing | {doc}`../o_accessibility_privacy_security/01_accessibility` |
| “Is my data being sent anywhere?” | {doc}`../o_accessibility_privacy_security/02_privacy_model` |

---

## Deep-dive troubleshooting (where most fixes live)

- Data loading: {doc}`../b_data_loading/08_troubleshooting_data_loading`
- Core interactions (camera, views, dimensions): {doc}`../c_core_interactions/06_troubleshooting_core_interactions`
- Rendering/performance: {doc}`../n_benchmarking_performance/07_troubleshooting_performance`
- Fields & legends: {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends`
- Filtering: {doc}`../e_filtering/07_troubleshooting_filtering`
- Highlighting & selection: {doc}`../f_highlighting_selection/06_troubleshooting_highlighting`
- Analysis: {doc}`../h_analysis/10_troubleshooting_analysis`
- Vector field / velocity overlay: {doc}`../i_vector_field_velocity/07_troubleshooting_velocity_overlay`
- Sessions (save/load): {doc}`../l_sessions_sharing/10_troubleshooting_sessions`
- Figure export: {doc}`../k_figure_export/07_troubleshooting_figure_export`
- Accessibility: {doc}`../o_accessibility_privacy_security/01_accessibility`
- Bug-report / developer playbook: {doc}`../p_developer_docs/13_debugging_playbook`

---

(always-check)=
## Before you assume it’s a bug

Most “it’s broken” reports reduce to one of these mismatches:

1) **Filters vs visibility**: you hid the cells you expected to interact with.  
   - {doc}`../e_filtering/07_troubleshooting_filtering`
2) **Active view**: you’re editing a different panel than the one you’re looking at (live vs snapshot).  
   - {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples`
3) **Membership vs visibility**: highlight pages store membership; filters only change visibility.  
   - {doc}`../f_highlighting_selection/01_highlight_mental_model`
4) **Dataset identity mismatch**: sessions/annotation won’t apply cleanly to a different dataset or version of it.  
   - {doc}`../b_data_loading/06_dataset_identity_why_it_matters`
5) **What the dataset contains**: a gene or field in your source data need not
   exist in the Cellucid-ready AnnData written from it.  
   - {doc}`../d_fields_coloring_legends/07_genes_in_the_built_in_samples`

---

(install-env)=
## Installation & environment

Use this section when Cellucid doesn’t start, your environment blocks required capabilities (WebGL2, file picking, downloads), or you’re running locally and the app won’t boot.

**Fast checks**

1) Use a current stable Chrome, Edge, Firefox, or Safari release.
2) Confirm WebGL2 works: {doc}`../a_orientation/02_system_requirements`  
3) Try a private window (rules out extensions and stale cached state).  
4) If embedded in an iframe or a notebook output, open Cellucid in a standalone tab (iframes can block file access, pointer lock, fullscreen).  

**Capabilities Cellucid requires, and what happens without them**

| Capability | If missing |
|---|---|
| JavaScript | A plain sentence replaces the app |
| **WebGL2** | Hard stop: the card **This browser cannot run Cellucid**. There is no software renderer |
| **Gzip decompression** (`DecompressionStream`) | Compressed payloads are refused before the request is made, with a message naming the missing support |
| Web Workers | Required: every dataset is read in the AnnData reader worker; figure export and the spatial index also run in workers |
| `localStorage` | Community Annotation refuses to run; preferences stop persisting |
| IndexedDB | Community Annotation **Pull** fails with a message; the annotation view on screen is kept |
| Clipboard write | “Copy” actions report that you must select the text manually |

Cellucid does **not** use the File System Access API's file pickers or
`SharedArrayBuffer`, so a browser or policy that blocks those is not the cause
of your problem. Where the browser offers the origin-private file system
(OPFS), Cellucid keeps a large gene index, the converted copy of an R object
or MatrixMarket folder (across visits, until removed under Session › Stored ›
Manage…) and a file downloaded whole there; without it they stay in memory for
the tab. Figure export (PNG and Hybrid SVG) draws
its points on an `OffscreenCanvas`.

**If you’re running locally (developer / power user)**

- Local setup/build: {doc}`../p_developer_docs/02_local_development_setup`, {doc}`../p_developer_docs/03_build_run_and_deployment`
- Minimal repro + logs: {doc}`../p_developer_docs/13_debugging_playbook`

---

(data-loading)=
## Data loading failures

This is for “my dataset won’t load”, “spinner forever”, “missing embeddings”, or “loaded but missing fields/genes”.

**First: identify your loading path**

- A local file or folder (`.h5ad`, `.zarr` folder or `.zarr.zip`, `.h5mu`, `.loom`, 10x `.h5` or `outs/` folder, `.rds`/`.rda`, MatrixMarket folder) → {doc}`../b_data_loading/03_browser_file_picker_tutorial`; formats: {doc}`../b_data_loading/07_file_format_expectations`
- Server mode (`cellucid serve ...`) → {doc}`../b_data_loading/04_server_tutorial`
- Jupyter notebook integration → {doc}`../b_data_loading/05_jupyter_tutorial`
- A link or a published dataset catalog → {doc}`../b_data_loading/14_open_from_link`, {doc}`../b_data_loading/02_local_demo_tutorial`

If you’re not sure which applies: {doc}`../b_data_loading/01_loading_options_overview`.

**Fast checks**

1) Read the message and match it in {ref}`find-the-message` — the four
   “would not load” causes look alike and are not.  
2) If demos fail too, this is likely an environment/browser issue → {doc}`../a_orientation/02_system_requirements`  
3) If you loaded a large cell-major (CSR) `.h5ad`, the first genes take longer: the reader indexes the matrix by gene in the background, once per dataset; `cellucid serve` hands a file to the same reader → {doc}`../b_data_loading/04_server_tutorial`  
4) DevTools → Network: look for 404/CORS/timeout errors (don’t guess)  
5) “Loaded but empty” can be filters/visibility → {doc}`../e_filtering/07_troubleshooting_filtering`

**A load that half-succeeded**

Messages of the form *“The dataset is loaded, but …”* mean exactly that: the
data is usable and one dependent step did not complete. Do not reload
reflexively — read which step failed.

**Go to the deep dive (primary)**

- {doc}`../b_data_loading/08_troubleshooting_data_loading`

Related:
- Missing fields/legends → {doc}`../d_fields_coloring_legends/05_troubleshooting_fields_legends`
- Missing velocity/vector overlay → {doc}`../i_vector_field_velocity/07_troubleshooting_velocity_overlay`

---

(rendering)=
## Rendering & GPU issues

Use this section when Cellucid is slow, the canvas is blank, or you see WebGL-related errors (including “context lost”).

**Fast checks (safe first)**

1) Confirm WebGL2 is hardware-accelerated: {doc}`../a_orientation/02_system_requirements`  
2) Make the window smaller. This is the highest-yield single test.
3) Switch to **Points** render mode while debugging (smoke + heavy overlays can hide root causes).  
4) Clear snapshots. Then, if you need a comparison of a large dataset, turn on
   Level of detail first: every view draws every point again —
   {doc}`../n_benchmarking_performance/06_edge_cases_performance` explains it.
5) If you see **Graphics reset by the browser**: wait, the graphics restore
   themselves; only if the dialog says they could not, reload and open the
   session it saved. Then re-try with reduced load.

:::{note}
**Filtering cells away makes drawing faster, not slower.** Hidden cells are
rejected before anything is drawn for them. If hiding most of your data changes
nothing, the points were not the bottleneck — look at window size, overlays and
smoke settings instead.
:::

**Go to the deep dives**

- Performance symptoms (FPS, stutter, context lost): {doc}`../n_benchmarking_performance/07_troubleshooting_performance`
- Velocity/vector overlay rendering/perf: {doc}`../i_vector_field_velocity/07_troubleshooting_velocity_overlay`

If the issue reproduces on a demo dataset (or across multiple datasets), report it ({ref}`report-a-problem`);
what to capture is in {doc}`../p_developer_docs/13_debugging_playbook`.

---

(selection-highlighting)=
## Selection & highlight issues

Selection/highlighting problems are often mismatches between:
- *membership* (what a highlight page/group contains),
- *visibility* (what filters make visible),
- and *view context* (live vs snapshot).

**Fast checks**

1) Check **Filters** (most “missing highlights” are just hidden): {doc}`../e_filtering/07_troubleshooting_filtering`  
2) Confirm the active highlight page and that the group checkbox is enabled.  
3) Confirm you are interacting with the intended panel: {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples`  
4) Confirm the tool’s modifier keys (`Alt`, `Shift+Alt`, `Ctrl/Cmd+Alt`), or on a
   touch screen that **Select mode** is on.  
5) If clicks miss cells, zoom in or raise **Point size**: a click hits the dot
   as drawn, and only drawn cells are hittable.

**Go to the deep dives**

- Highlighting/selection (primary): {doc}`../f_highlighting_selection/06_troubleshooting_highlighting`

---

(analysis)=
## Analysis issues

Analysis issues usually come from one of four root causes:
1) no (or empty) highlight pages/groups to analyze,
2) confusing visibility (filters) with membership (highlight pages),
3) missing required data (gene expression, fields),
4) dataset/session mismatch.

**Fast checks**

1) Do you have a non-empty highlight page to analyze? → {doc}`../f_highlighting_selection/index`  
2) Are you on the view you think you are (live vs snapshot)? → {doc}`../c_core_interactions/04_view_layout_live_snapshots_small_multiples`  
3) Does this dataset contain expression at all? If the panel says it publishes no
   gene expression fields, no amount of configuration will help → {doc}`../h_analysis/08_analysis_mode_genes_panel`

**Go to the deep dives**

- Analysis symptom map (primary): {doc}`../h_analysis/10_troubleshooting_analysis`
- If restore/sharing is involved: {doc}`../l_sessions_sharing/10_troubleshooting_sessions`

---

(export)=
## Export issues

Use this section when exports fail, downloads are blocked, or your PNG/SVG/PDF output doesn’t match what you expected.

**Fast checks**

1) Export a tiny PNG (e.g., ~600×450 at 150 DPI) to confirm downloads work.  
2) Confirm you are exporting the intended panel (live vs snapshot vs grid view).  
3) Confirm visibility: exporting “0 visible points” produces an empty figure.  
4) If large exports fail, cut size/DPI in half and try again.  
5) Check DevTools → Console for `[FigureExport]` messages.

**Before you share the file**

Exported figures embed provenance metadata that can include the dataset name and
sometimes a local path or source URL. See
{doc}`../k_figure_export/05_metadata_and_provenance` and
{doc}`../o_accessibility_privacy_security/02_privacy_model`.

**Go to the deep dives**

- Figure export troubleshooting (primary): {doc}`../k_figure_export/07_troubleshooting_figure_export`
- Quality knobs and sizing strategy: {doc}`../k_figure_export/04_quality_knobs_and_best_practices`

---

(community-annotation)=
## Community annotation issues

This section is for problems in **Community annotation** (GitHub sync, Pull/Publish, consensus, “why don’t I see other people’s votes?”).

**Fast checks (fixes many reports)**

1) Confirm you are online (annotation is offline-first, but Pull/Publish require network).  
2) Confirm you are connected to the intended repo + branch (teams must agree on this).  
3) Click **Pull latest** before debugging anything else.  
4) If others can’t see your work: you must **Publish** (or your PR must be merged).  
5) If you are in a private window, annotation will refuse to run — it needs
   browser storage.  
6) If you see dataset mismatch behavior, stop and fix dataset identity first:
   - {doc}`../b_data_loading/06_dataset_identity_why_it_matters`
   - {doc}`../l_sessions_sharing/07_versioning_compatibility_and_dataset_identity`

**Deep dives (where the real fixes live)**

- Overview + “fast fix” map: {doc}`../j_community_annotation/index`
- Annotator workflow (vote/suggest/publish): {doc}`../j_community_annotation/01_annotator_guide`
- Author workflow (repo setup + config): {doc}`../j_community_annotation/02_author_guide`
- UI reference + error states: {doc}`../j_community_annotation/03_ui_reference`
- End-to-end walkthrough: {doc}`../j_community_annotation/04_lifecycle_walkthrough`

Related:
- Session/identity troubleshooting (often confused with annotation state): {doc}`../l_sessions_sharing/10_troubleshooting_sessions`
- Bug report checklist / DevTools capture: {doc}`../p_developer_docs/13_debugging_playbook`

---

(bug-report)=
## Reporting a bug (what to include)

If you’re asking for help (or filing an issue), include:

1) **Where you ran Cellucid** (hosted URL vs local app vs embedded in Jupyter)  
2) **Browser + OS** (include versions)  
3) **Dataset source and loading path** (local file / link / server mode / Jupyter)  
4) **Dataset identity** (id/fingerprint, if available)  
5) **Exact steps to reproduce** (numbered; include whether snapshots/filters/highlights were involved)  
6) **The exact wording of the message**, not a paraphrase — the wording is what
   distinguishes the causes above  
7) **First Console error** + any failing Network request (status code + URL)

For performance specifically, use the template in
{doc}`../n_benchmarking_performance/09_reporting_performance_bugs`.

Developer-focused diagnostic checklist:
- {doc}`../p_developer_docs/13_debugging_playbook`
