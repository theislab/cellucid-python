# Local development setup

This page gives a **repeatable, low-friction** way to run the Cellucid web app locally for debugging and development.

Because the app is shipped as **native ES modules** (no bundler required), the setup is usually just “run a static server and reload”.

## At a glance

**Audience**
- Wet lab / non-technical: you can use this to reproduce bugs and capture screenshots, without writing code.
- Computational users: use this to run on the same machine as `cellucid-python` server mode.
- Developers: use this for rapid iteration; then read {doc}`13_debugging_playbook`.

**Time**
- 2–5 minutes for “hello world” local run
- 10–20 minutes if you also want to test remote server + Jupyter workflows

**Prerequisites**
- A current stable Chrome, Edge, Firefox, or Safari release with WebGL2
- Node.js 26 or newer (`npm run serve` is the local server)

---

## Step 0: Know the two “local” modes

There are two distinct local workflows:

1) **Local web app**: you run the frontend from this workspace (`cellucid/`), and you load demo or local files.
2) **Local data server**: you run `cellucid-python` to serve a dataset, and the frontend connects to it (either from your local web app or from `https://app.cellucid.com`).

They are often used together, but debugging is faster when you can clearly say which one you’re using.

---

## Step 1: Run the Cellucid web app locally

From the workspace root:

```bash
cd cellucid
npm run serve
```

Then open:
- `http://localhost:4173` (`CELLUCID_BROWSER_TEST_PORT=8000 npm run serve` moves it)

The server answers every file with `Cache-Control: no-store`, so a reload runs
the module you just edited. A server without cache headers
(`python -m http.server`) lets the browser keep a module it guessed fresh: a
reload then runs the code from before the edit. It also answers byte ranges,
and serves the same tree with CORS on the next port (`http://localhost:4174/…`)
for a dataset you open by link.

:::{important}
Do **not** open `cellucid/index.html` via `file://`.
Browsers will block ES module imports and cross-origin fetches in ways that look like “random failures”.
Always use an HTTP server.
:::

---

## Step 2: Turn on debug logging (recommended)

In DevTools → Console:

```js
localStorage.setItem('CELLUCID_DEBUG', 'true');
location.reload();
```

To disable:

```js
localStorage.removeItem('CELLUCID_DEBUG');
location.reload();
```

What this does:
- Enables the lightweight logger in `cellucid/assets/js/utils/debug.js`.
- You’ll see prefixed logs like `[Cellucid] ...` across data/state/UI flows.

---

## Step 3: Load a dataset (choose one)

### Option A: Use built-in demo datasets (fastest)

If the app can fetch `datasets.json` from the configured sample catalog, the dataset dropdown will populate from the **local-demo** source.

Configure the sample catalog via:
- `<meta name="cellucid-sample-catalog" ...>` in `cellucid/index.html`, or
- `?sampleCatalog=...` as a runtime override (useful in development): one
  absolute folder URL ending in `/` that holds a `datasets.json`.

This is best for:
- UI work
- rendering/LOD work
- session/export work

### Option B: Use the browser file picker (local-user)

Use **Open…** under **Open data → File or folder** to select:
- a file (**File…**): `.h5ad`, `.h5mu`, `.loom`, a 10x Cell Ranger `.h5`, an
  R object (`.rds`, `.rda`/`.RData`, gzipped or not), or a `.zarr.zip`
  archive holding one AnnData, MuData or SpatialData Zarr store, or
- a folder (**Folder…**): a `.zarr` store (AnnData or MuData), a Cell Ranger
  `outs/` folder, a Xenium output folder, a SpatialData store, or a MatrixMarket folder

or drop one of them anywhere on the page. The formats are the entries of
`data/input-formats.js`.

This is best for:
- “real user” workflows with no Python server running
- testing permission/UX issues around file pickers

### Option C: Connect to a local Python server (`cellucid serve`)

Run (in another terminal) from your `cellucid-python` environment:

```bash
cellucid serve /path/to/dataset.h5ad --dataset-name "My dataset" --dataset-id my-dataset
# or
cellucid serve /path/to/dataset.zarr --dataset-name "My dataset" --dataset-id my-dataset
```

Then in the Cellucid UI, type the server's address into the **Link or server**
bar under **Open data** and click **Open**:
- `127.0.0.1:<port>`, `http://127.0.0.1:<port>`, or just `<port>`

This is best for:
- debugging the served-AnnData path (`data/remote-source.js`,
  `data/served-anndata.js`): the browser reads the store in place with range
  requests, and the server only serves its bytes
- Zarr store folders, which the server serves key by key
- any other format of the registry (`.h5mu`, `.loom`, 10x, MatrixMarket, R
  objects): the server serves the bytes and the browser reads them
- reproducible debugging (server logs + client logs)

:::{note}
If you are using the hosted app (`https://app.cellucid.com`) and a local server, you are doing an **https → http** connection.
Most modern browsers allow `https://…` pages to talk to `http://localhost` / `http://127.0.0.1`, but if your environment blocks it, run the web app locally (`npm run serve`, `http://localhost:4173`) and connect to the server from there.
:::

### Option D: Notebook viewer (hooks + events)

If you are developing the Python↔frontend hooks system:
- Read the Python docs section: {doc}`../../python_package/e_jupyter_hooks/index`

---

## Step 4: Make local iteration fast (recommended defaults)

### Edited modules load on the next reload

`npm run serve` answers every file with `Cache-Control: no-store`, so the
browser asks for each module again at every reload and runs the one you just
edited; nothing needs "Disable cache". With another server, check that it sends
`no-store` or `no-cache`: one without cache headers lets the browser keep a
module it guessed fresh, the cause of "I fixed it but it still reproduces".

Every script URL carries its content version (`?v=`, written by
`node scripts/generate-web-asset-inventory.mjs`; see
{doc}`03_build_run_and_deployment`, checklist item 5). The server ignores it, so
an edited module loads without running anything; once the generator has run,
each changed module has a new URL.

`npm run serve` marks the page it serves under this machine's own names
(`localhost`, `127.0.0.1`, `[::1]`) as the working tree's
(`scripts/lib/working-tree-page.mjs`), and such a page runs its sources and
starts its workers from theirs, so an edited worker module is live on the next
reload. Any other page runs the page bundle and starts its workers from the
bundles the generator builds into `assets/page/` and `assets/workers/`: a
deployed site, a Python or R package's viewer, and a page another static
server serves. To try them locally, run the generator and open the same server
as `http://deployed.localhost:4173` (every browser resolves a `.localhost`
name to this machine), where it serves the page as deployed.

### Keep reproducible datasets handy

For bugs that involve state/persistence, keep a small “debug dataset” around:
- ~5k–50k cells (fast reloads)
- at least one categorical field with many categories
- at least one continuous field with outliers and NaNs
- optionally one vector field overlay

This helps you reproduce edge cases quickly without waiting for large loads.

---

## Troubleshooting

### Symptom: “Blank page / canvas is black”

First, check whether you got a full-screen startup failure card. If you did,
the bootstrap failed deliberately: the heading names the kind of problem and
**Details** holds the exact reason — read it before anything else. A truly
blank page means the module graph never ran at all, which is a serving problem,
not an application one.

Likely causes (ordered):
1) WebGL2 not available (browser/GPU issue) — you will get the card headed
   “This browser cannot run Cellucid”, with “The viewer got no WebGL2
   context from the browser.” under Details.
2) A JS exception during startup prevented viewer initialization.
3) The app cannot fetch required files due to server/CORS/missing paths.

How to confirm:
- DevTools → Console: look for the first error after “Starting…”.
- DevTools → Network: reload and look for `404` or blocked requests.

### Symptom: “The data-source buttons are disabled”

That is the intended initial state. Controls whose listeners are wired after an
`await` in the bootstrap are authored `disabled` and enabled only once they are
live; the line under the **Open data** heading (`#data-source-status`) says
which phase you are in. If they
never enable, the bootstrap threw — look for the startup card or the console.

Locally this window is short enough to miss; throttle the network in DevTools if
you need to observe it.

Fix:
- Confirm the current browser exposes WebGL2 with
  `document.createElement("canvas").getContext("webgl2") !== null`.
- Ensure you are serving from the `cellucid/` directory.
- Enable debug logs and reload (Step 2).

### Symptom: “Module script failed to load”

Likely causes:
- You opened via `file://`, or the server is sending incorrect MIME types for `.js`.

Fix:
- Use `npm run serve` from `cellucid/` (Step 1).

### Symptom: “Remote server connect fails / CORS error”

Likely causes:
- The server is not running.
- The server does not send CORS headers for the Cellucid origin you’re using.
- Corporate proxy/ad blocker interferes with localhost requests.

How to confirm:
- Open the remote server URL in a new tab and see if it responds.
- Check DevTools → Network for failed `fetch` requests and CORS messages.

Fix:
- Use the locally hosted app (`npm run serve`, `http://localhost:4173`) and connect from there.
- Or configure the server origin/CORS (Python side).

---

Next: {doc}`03_build_run_and_deployment`.
