# Build, run, and deployment

This page explains what “build” means for Cellucid, how to run it reliably, and what to watch for when deploying the web app (or hosting datasets).

## Key idea: Cellucid is a static ES-module web app

Cellucid is shipped as **static files** (HTML/CSS/JS + data assets).
There is no required bundler step to run it locally:

- `cellucid/index.html` starts the app from its boot script
  (`<script id="cellucid-page-boot">`, CELLUCID_PAGE_BOOT), which imports the
  entry once the document is parsed, which is once its stylesheet is in
  (`<script id="cellucid-style-gate">`, CELLUCID_STYLE_GATE).
- On a page a server of the working tree serves (`npm run serve`, the
  browser tests' server, the measuring scripts) the entry is
  `assets/js/app/main.js`, and the browser loads the ES modules directly from
  the server. Such a server marks the page as its own: a
  `<meta name="cellucid-sources" content="<origin>">` before the import map,
  naming the origin it serves the page at (`scripts/lib/working-tree-page.mjs`;
  `SOURCES_MARK` in `assets/js/workers/worker-script.js`), and the boot runs
  the sources only where the mark names the page's own origin. Every script
  URL names its bytes (`main.js?v=<first 12 hex digits of its SHA-256>`); an
  import map in `index.html` does the same for every import. The server
  ignores the query, so a module you edit loads before you have run the
  generator.
- Everywhere else the entry is the **page bundle**: a deployed site, a
  notebook served through a proxy, and the Python and R packages' viewers
  (`cellucid serve`, `serve_anndata`, `cellucid_serve()`, `cellucid_view()`
  in a tab), whose servers serve a published build as it is. No shipped page
  carries the mark, and a package's copy of a working tree's page (its web
  cache filled with `--web-source-url` from `npm run serve`) names that
  server's origin, not its own. The page bundle is the same module graph
  built by esbuild (pinned in `package.json`) into `assets/page/`, minified
  with function and class names kept, the parts loaded on demand
  (`import()`: the analysis panel, what runs and prices Compute's methods, the
  benchmark, the figure renderers) in chunks of their own, every file named by
  its content (`<name>.<content hash>.js`). The boot script asks for the entry
  and every file it imports at startup at once, from the head
  (`modulepreload`). The build divides the start into a few files of like size
  ({ref}`the decision <testing-start-divided-into-few-files>`): however many
  parts loaded on demand share its modules, it stays about a dozen files, and
  `npm test` refuses a start of more than 24 or with a file over a third of it
  (`tests/page-bundle-contract.test.mjs`). It also refuses a start that holds a
  part the app asks for on demand, or over 71 % of the app's code
  (`tests/startup-code-graph-contract.test.mjs`): what a first view does not
  show is imported on demand through `loadAppCode` (`app/app-code.js`). A module that reads its own address (`import.meta`) is not
  bundled but imported at its versioned URL (`PAGE_EXTERNALS` in
  `scripts/build-page-bundle.mjs`, which names each with its reason): the
  worker scripts, the worker-start registry, the `utils/` modules these use
  and `app/asset-url.js`. Such a module imports nothing but another of them (the
  build refuses one that does): any other module it imported would be asked
  for from the sources on a deployed page, beside its copy in the bundle.
- Workers follow the page: their sources where the page runs its sources, a
  bundle per worker in `assets/workers/` anywhere else; a worker starts the
  workers it names the way it was started itself.
- Stylesheets name what they import the same way: every `@import` and
  `url()` in `assets/css/` carries the version of its file (`?v=`), and each
  page preloads every stylesheet its stylesheet imports (one round trip, not
  one per `@import` level).
- The start asks for its files in the order a person needs them
  ({ref}`the decision <interface-start-asks-in-order>`): the head's fonts,
  classic scripts and stylesheets, which hold the first paint (`index.html`
  names the fonts, the generator writes the other preloads before the boot
  script); then the app's code; then the reader worker's, as `main.js` starts;
  and once the first view stands the analysis panel, Compute's engine and the
  files kept to open with no network. With no dataset to open
  the analysis panel's code waits for the reader's, and all of it waits
  for an opening that begins meanwhile (`data/opening-rest.js`).
- The generator writes all of it (checklist item 5); the bundles are
  committed with the sources, so a host needs no build of its own.

That makes development simpler, but it also means **your server configuration matters**.

---

## Run locally (static server)

Recommended minimal server:

```bash
cd cellucid
npm run serve
```

Then open `http://localhost:4173`. Every answer is `Cache-Control: no-store`,
so a reload runs a module you just edited (a server without cache headers,
such as `python -m http.server`, lets the browser keep the old one). Any
other server serves the page unmarked, and it runs the page bundle as a
deployed site does: the bundle of the last generator run, not your edits.

Why this is required:
- Browsers restrict ES module imports and `fetch()` behavior under `file://`.
- A real HTTP server makes your behavior match real deployments.

---

(web-app-goes-live)=
## How app.cellucid.com goes live

A push puts nothing live. GitHub Pages takes the site from the workflow
`.github/workflows/deploy.yml` ("Deploy app.cellucid.com"), which asks one
question each time it runs, `scripts/deploy-decision.mjs`: which commit may go
live now? The answer is the newest commit of `main`

- that is newer than what the site serves, so the site never goes back by
  itself: made from it or, where `main` was amended and pushed again, made in
  its place;
- whose tests passed (`test.yml`, "Web app tests"): the parts a push runs, all
  of them ({ref}`ci-tiers`). A run that a newer push ended did not pass, and the
  newer commit is the one that may go live;
- whose viewer protocol ({ref}`viewer-protocol-number`) is the live page's
  already, or that of the newest `cellucid` on PyPI. A page that raised the
  number opens no viewer of a package without it, so it waits for the release.

Three things start the workflow. The usual one is the end of a test run of
`main`. The second is the clock, once an hour: a commit that waited for a
release goes live without anyone, and so does one whose deployment failed
(GitHub stops the clock of a repository that had no commit for 60 days; the
other two go on). The third is a person, below. A run that finds nothing to deploy ends green and
says in one line why, and one that deploys ends once the site says that it
serves the new commit. A run that is red could not read the site, GitHub or
PyPI, could not deploy, or was asked for a commit that may not go live.

**What is served** is every file of the commit but `.github/`, dot-files such as
`.well-known/security.txt` included, and one file the deployment adds,
`deployed.json`:

| Key | What it says |
|---|---|
| `commit` | The commit served |
| `newest` | The newest commit of `main` the site has gone up to: another than `commit` while an older commit or a branch's is live |
| `viewer_protocol` | The number of the viewer protocol the served page speaks |

**By hand**: **Actions** → **Deploy app.cellucid.com** → **Run workflow**, on
`main`.

| Fields | What it does |
|---|---|
| Both empty | The same question, asked at once: after a release, no need to wait for the hour |
| `commit` | Puts that commit live, **whether or not its tests passed**; the run's title says so. Its hash, or the first seven digits or more: a commit on any branch, or one whose tests passed as `main` before `main` was amended |
| `commit` and `any_protocol` | The same, also when no released package speaks its viewer protocol |

- **A fix that cannot wait for its tests**: name its commit. While `main`
  holds work that waits for a release, make the fix on a branch from the live
  commit (`deployed.json`) and name that branch's commit.
- **Go back**: name the commit that was live before. The site stays there until
  a commit of `main` newer than the one it went back from has passed its tests,
  so the fix that follows goes live by itself. When the number of the viewer
  protocol moved in between, tick `any_protocol`.
- **The first deployment**, or the first after Pages served a branch: name the
  commit. The page says nothing yet of the commit it is, so nothing can tell
  which commits are newer.

---

## Deploy the web app (static hosting)

Any static host works (GitHub Pages, Netlify, S3+CloudFront, Cloudflare Pages, nginx, Apache), as long as it satisfies the constraints below.

### Deployment checklist (web app files)

1) **Correct MIME types for JS modules**
   - `.js` must be served as JavaScript (e.g. `text/javascript`).
   - If your host serves `.js` as `text/plain`, module imports will fail.

2) **Don’t break module paths**
   - The app uses relative module imports under `assets/js/…`.
   - If you deploy under a subpath, verify that relative URLs still resolve.

3) **CSP expectations**
   - `cellucid/index.html` defines CSP in a `<meta http-equiv="Content-Security-Policy">`.
   - The policy is `default-src 'self'`. Every JavaScript dependency is vendored
     under `assets/external/` and served from the app's own origin; the only
     external script origin allowed is Google's tag manager. Google's sign-in
     and picker (`accounts.google.com`, `apis.google.com`; the picker's frame
     comes from `docs.google.com`) are allowed in one page only, the sign-in
     window `assets/auth/google.html`, by its own policy. Adding a CDN
     dependency requires editing this policy, which is the intended friction.
   - `script-src` grants `'wasm-unsafe-eval'` and nothing else that evaluates
     code: the readers compile the WebAssembly decoders
     (`assets/wasm/codecs.wasm`: zstd 1.5.6, lz4 1.10.0 and c-blosc 1.21.6,
     built from their pinned release tarballs by
     `scripts/build-wasm-codecs.mjs`), and JavaScript evaluation
     (`'unsafe-eval'`) stays refused. Only `index.html` runs the readers, so
     only it grants it; `tests/data-loading-contract.test.mjs` and
     `tests/browser/content-security-policy.spec.mjs` fail if `'unsafe-eval'`
     is granted or `'wasm-unsafe-eval'` is missing.
   - If you move CSP into an HTTP header (recommended for production), keep it consistent with required endpoints (datasets, link providers, Google/Microsoft sign-in, GitHub worker, analytics).
   - If you edit the inline JSON-LD `<script type="application/ld+json">`, the CSP hash in `script-src` must be updated or the browser will block it.

4) **Know what your hostname turns on**
   - Analytics initializes **only** on `app.cellucid.com`, and not in a frame
     there. A deployment on any other hostname — including a staging copy of the
     production site — reports nothing, by design.
   - If you deploy an internal instance for sensitive data, that is the property
     you are relying on. Document it for your reviewers:
     {doc}`../o_accessibility_privacy_security/02_privacy_model`.

5) **A deploy never pairs files of two builds from a cache**
   - GitHub Pages answers every file with `Cache-Control: max-age=600`, which
     cannot be changed there; a static server without cache headers
     (`python -m http.server`) lets the browser guess a freshness of its own.
     A page could then run a module its browser had cached from the build
     before a deploy beside one fetched from the build after it, and stop on
     "does not provide an export named …".
   - So every script is requested at a URL that names its bytes:
     `<path>?v=<first 12 hex digits of its SHA-256>`. `index.html` carries an
     import map listing every `assets/**/*.js` at its versioned URL (a
     module's imports, relative or not, are resolved to a URL and then looked
     up there), and each `<script src>` of the shipped pages carries the same
     `?v=`. A file whose bytes did not change keeps its URL, so it stays
     cached across deploys; a changed one has a URL no cache has seen.
     `scripts/generate-web-asset-inventory.mjs` writes the map, the versions
     and the `script-src` hashes of each page's inline scripts (the map and the
     JSON-LD block) with the inventory; `npm test` refuses a tree where any is
     stale (`tests/web-asset-inventory-contract.test.mjs`), and
     `tests/browser/deploy-skew.spec.mjs` simulates deploys in all three
     engines.
   - **Workers.** No browser gives a worker an import map
     ({ref}`testing-decisions-build`, and the measurements of {doc}`38_decisions_testing_and_hosted_runners/measurements`), so a worker started from its
     source would ask for each of its imports by plain path, and could meet a
     cached file of the previous build. So the generator also builds every
     worker (the AnnData reader, decode, gunzip, spatial-tree, point-raster,
     figure-export, analysis and benchmark workers, and the two modules the
     decode workers import by URL) with esbuild (pinned in `package.json`)
     into one file, `assets/workers/<name>.<first 12 hex digits of its
     SHA-256>.js` (the code without its comments and whitespace, in ASCII;
     why, and why the page bundle is built otherwise:
     {ref}`testing-decisions-build`), with a source map to the sources beside it, and writes
     `assets/workers/scripts.js`, which names each. A page that runs the
     page bundle starts every worker from its bundle: one request at an
     address no other build uses, so a worker never mixes builds. A page a
     server of the working tree serves, marked as its own, runs its sources,
     and its workers start from theirs: nothing is built while developing,
     and `assets/js/workers/worker-script.js` is the only place the two
     differ (the URL a worker starts from). The
     bundles are committed beside the sources (GitHub Pages builds nothing),
     listed in the inventory with their source maps (so the Python and R web
     caches download and verify them like every other file) and allowed by
     the policy's `worker-src 'self'`; `npm test` refuses a bundle that is not
     exactly what the sources build (`tests/worker-bundles-contract.test.mjs`).
     A page that outlived its build asks for a bundle the host no longer has:
     the worker fails to start and the page says **Cellucid has been updated**
     with **Reload**, as for a part loaded on demand.
   - **The page bundle.** The same reasoning applies to the page's own
     graph on a deployed site: `assets/page/<name>.<esbuild content hash>.js`
     (built by `scripts/build-page-bundle.mjs`, written by the generator
     after the worker bundles, listed in the inventory with its source maps;
     `npm test` refuses a bundle that is not exactly what the sources build:
     `tests/page-bundle-contract.test.mjs`). The import map lists only the
     files whose name does not already name their bytes.
   - **The code fingerprints of kept data.** With every run, before the
     bundles (which hold that module), the generator writes
     `assets/js/data/anndata/transcode/kept-code-fingerprints.js`: for each
     kind of data kept in the browser, a digest of the code that decides what
     a kept directory of that kind holds (`scripts/kept-code-fingerprints.mjs`
     names each kind's modules; {doc}`09_data_loading_pipeline_and_caching`).
     Its `--check` and `npm test` refuse a tree where the module is not what
     the code gives (`tests/kept-code-fingerprints-contract.test.mjs`).
   - **The code cache.** GitHub Pages' `max-age=600` makes a visit ten
     minutes after the last revalidate every file. A deployed page registers
     `service-worker.js` (a root file, since a service worker controls only
     pages below its folder) once it has loaded, with its build id
     (`?build=`) and the content version of `service-worker.js` itself
     (`&v=`, written into the boot script by the generator). Once the startup
     files' preloads have settled it names the files it loads, each as it
     finishes loading (`renderPageBoot`: a buffered `PerformanceObserver` of
     resource entries, so a file loaded later, such as a worker script, is
     named too; a file still arriving is
     in neither the resource timing nor the HTTP cache, so the worker would
     fetch it twice). The worker keeps every
     same-origin file under `assets/` whose address names its bytes (a `?v=`
     file only when its bytes hash to its version, since the CDN may answer a
     new version's address with old bytes in the minutes after a deploy; a
     bundle file by its name) and answers later requests for them from the
     cache. It keeps all the named files at once: a browser ends a worker some time
     after its event (Firefox about a minute, two 30 s settings; Chromium five
     minutes), and files fetched one after another were left half kept.
     A file is kept only by being named to its own build's worker: what a
     worker answers from the network it passes on.
     Besides those files only the opening of the page itself goes through it
     (**Opening with no network**, below); where the browser supports it,
     `addRoutes` sends everything else straight to the network; Firefox 153
     has no `addRoutes`, so there those requests reach the worker, which
     leaves them to the network. A deploy
     cannot make it serve stale code: a kept file's address names its bytes,
     so a new build's changed file is a new address; the new page registers
     the worker under its own `?build=`. The new worker waits (no
     `skipWaiting`): the worker a page started under answers it until it
     closes, and the new one answers from the first visit no page of an
     earlier build is open, the browser's own order. A worker taken over
     while it answered a starting page lost what was in flight: in Chromium
     the reader's script asked for between the new worker's install and its
     takeover never arrived, and the first visit after every deploy did not
     open its dataset. Meanwhile the page names its files to its own build's
     waiting worker, which keeps them from the earlier build's cache where
     they are. Caches are per build, and a worker removes the ones nothing
     uses any more (`forgetBuilds`) as it activates and each time a page has
     told it something, since a tab that only reloads keeps the first
     build's worker for as long as it is open. It keeps its own, the build's
     whose worker answers now, and the build's that holds the kept start page;
     when it answers itself and no other build holds the page, the one made
     last before it stays in that place (cache names are listed in the
     order they were made; a build id's date does not order two builds of one
     day), whose files it copies as they are named. What it keeps is a file's bytes: the headers a host
     answered with are its configuration of that day, and a host may start
     sending the isolation headers ({ref}`isolation-headers`) after a browser
     kept the code without them. So a worker's script leaves the code cache,
     and enters it, declaring an embedder policy (`require-corp` where its
     host declared none) and without an address of its own, whenever it was
     kept; and the page accepts only a code cache of the code its build
     ships: before its code starts, the boot script unregisters a service
     worker registered at any other `v`
     ({doc}`39_decisions_cross_origin_isolation`). In Chromium a registration
     unregistered while another tab still holds it is taken back by the next
     `register()`, its old worker active; the boot script then unregisters it
     again, and the first visit after that tab is closed registers the code
     cache. A page that runs its
     sources never registers it; a package's viewer, which runs the bundle,
     does, at its own origin. Specs run without service workers
     (`playwright.config.mjs`); `tests/browser/code-cache.spec.mjs` and
     `tests/code-cache-contract.test.mjs` cover it. In the first
     walk Playwright's Firefox runs only the first visit, and in the deploy walk
     it leaves out one check: Firefox reports `workerStart` 0 for a file its
     worker answered, so the spec's witness for "answered by the worker" holds in
     Chromium and WebKit only; in Firefox the walk with no connection is the
     witness. Under its automation protocol (Juggler) a page counts as controlled
     only when the worker answers its navigation, so the other worker of the
     old-tab walk answers navigations too, as the code cache does. WebKit's test
     contexts are private windows: they keep the page while the window is open
     and no saved state, and the walk asks the page which it is.
     The walks about a worker's script (kept without the headers and
     started under them; a service worker of other code) run in Firefox too:
     a worker's script reaches the registered service worker whether or not
     that worker controls the page.
   - **Opening with no network.** Once the page has started and is idle,
     `app/opens-offline.js` (`keepForOffline`) asks its build's worker to keep
     the page (`keepPage` in `service-worker.js`). The worker reads the page,
     checks that it is its own build's, and keeps every file
     `assets/offline-files.json` lists: the chunks, worker bundles, Plotly,
     styles, fonts and pictures a page may load later, written by the
     generator (`renderOfflineFiles`). The files are asked for at low
     priority and one after another, so a dataset's reads come first and a
     worker's script, which a browser asks for at a lower priority still,
     waits for one file at most. When an opening begins while they come, the
     page tells the worker to stop after the file it is at, and asks again
     once the opening is at rest: the files kept already are not asked for
     again. The page is put in the
     cache last, so a kept page is always whole; only then is it removed from
     other builds' caches. A file that does not arrive, or arrives cut short,
     leaves the others kept, and the next visit asks for it again. The page is
     kept without its address, which can name what the visit opened.
     The worker answers the start page's address (`/`, `/index.html`) from the
     network, and from the kept page only when the network does not answer at
     all: a host's error page stays the host's answer, and any other page,
     such as the Google sign-in window, is always its host's own. Navigation
     Preload sends the page's request while the worker starts.
     An older build's kept page is no skew: every file it names is in its
     build's cache, at an address that names its bytes. Its worker answers
     until every tab closes, and the build deployed meanwhile is met by the
     first visit with a connection.
     Started with no connection, the page says **Opened without a connection**
     and opens no sample by itself; files of this computer and their saved
     states work, and a linked dataset or a sample opened before opens from
     what this browser keeps of it ({ref}`link-model-link-copies`).
     With `?source=remote` or `?anndata=true` the server that is not running is
     said instead. The Stored dialog's **Opens offline** row says `yes` only on
     the worker's answer that the page is kept (`yes, until the tab closes` in a
     window whose storage does not last), with the room the app's own
     files take (`data/kept/code-cache.js`). Those files are the first to go
     when room is short, before anything a person keeps: `makeRoom`
     (`data/kept/room.js`) and a refused write of a saved state
     (`app/history/autosave-store.js`) remove them, and a later visit keeps
     them again.
   - What a content address cannot reach, and what the app does about it:
     - **A page that outlived its build.** GitHub Pages' CDN ignores the query
       string (a never seen `?v=` on an existing file is answered
       `x-cache: HIT`), and the origin keeps only the
       current files. A tab open across a deploy, or an `index.html` still in
       the browser's cache for up to ten minutes, asks for its own build's
       URLs and receives the next build's bytes. At startup, a module that
       fails to download, parse, link or run shows the **Cellucid could not
       load** card (`ui/core/code-load-watch.js`), which asks the server for
       its build id and says **Cellucid has been updated** when that is not
       the page's; **Reload** loads one build. A part loaded on demand later
       (`app/app-code.js` `loadAppCode`: the benchmark panel, the figure
       export renderers, Plotly) that fails says the same in a notification
       with **Reload**. A load that fails after the page's `beforeunload` (a
       reload, a link, the address bar) is held, not said: WebKit fails each
       load as a navigation starts, so a page being left would report a
       failure. If the page hides, it ends silently; if the page stays (a key
       or pointer press on it, its return from the back/forward cache, or a
       navigation the browser reports failed), the failure is said. A page
       gone Back to before its code is in, which WebKit leaves standing with
       its loads stopped, loads itself anew.
   - A page loaded just after a deploy may receive a file's previous bytes at
     its new URL (whether GitHub Pages purges its CDN is not measured, see
     {doc}`38_decisions_testing_and_hosted_runners/measurements`); a mismatch that fails to
     link is shown as above.
   - Dataset stores are not affected in the browser: every request into a
     Zarr store bypasses the HTTP cache (see
     {doc}`09_data_loading_pipeline_and_caching`, "HTTP cache").

6) **Catch-all route rewrites**
   - Cellucid is a single page, but it is not using a framework router that needs wildcard rewrites.
   - Do not serve `index.html` for missing data files; that turns a missing-file
     response into a misleading JSON parse error.

(isolation-headers)=
### The isolation headers: all of them on every answer, or none

- The app runs on a host that sends no isolation headers, as GitHub Pages
  does, and on one that sends them; nothing in it depends on which. With
  them a tab is cross-origin isolated (`crossOriginIsolated`), so memory
  can be shared with workers and Chromium measures the page's memory for
  the memory model. Why, what was measured and what it costs:
  {doc}`39_decisions_cross_origin_isolation`.
- A host that sends them sends these three, on **every** answer of the
  site's origin: the page, every script, a worker's script above all, every
  other file, a `HEAD`, a part of a file, an error:

  ```text
  Cross-Origin-Opener-Policy: same-origin
  Cross-Origin-Embedder-Policy: require-corp
  Cross-Origin-Resource-Policy: cross-origin
  ```

  The first two isolate the tab. A page under the embedder policy starts
  a worker only from a script whose own answer declares the policy, in
  every engine. The page asks for its own policy with a `HEAD` of its
  address when it must know it (`assets/js/utils/embedder-policy.js`).
  The third lets a page of another site that is itself isolated frame the
  app: without it every engine refuses the frame.
- **Except the pages the inventory names.** `cellucid-web-assets.json`
  lists, as `pages_without_isolation_headers`, the pages that are served
  with none of the three (the declaration is
  `PAGES_WITHOUT_ISOLATION_HEADERS` in
  `scripts/generate-web-asset-inventory.mjs`). They must stay outside the
  policies to do their work: Google's sign-in window, from which Google's
  script opens a window that must keep it as its opener, and which frames
  Google's picker. A proxy's rule leaves those
  paths out; the Python and R packages' servers and the browser tests'
  server read the list from the inventory.
- The inventory's `viewer_protocol` is the number of the viewer protocol
  ({ref}`viewer-protocol-number`) its page speaks. A package that speaks a
  higher one does not serve that build ({ref}`server-web-app`).
- Nothing is half of it: the opener policy without the embedder policy
  isolates nothing and still cuts a sign-in window from its opener; the
  embedder policy on the page but not on a worker's script stops every
  worker.
- Turn them on only once the site serves a build that expects them, and
  its page has left every cache (GitHub Pages keeps a page ten minutes):
  the order, and why, is in the record.
- A dataset host needs none of them. It needs CORS, as before (below).

---

## Host datasets safely

Many Cellucid workflows involve hosting datasets separately from the app (e.g. a dataset catalog on GitHub Pages, an institutional HTTP server, or a CDN).
This section highlights server behaviors that commonly break loading.

### 1) CORS: allow the app origin to fetch your dataset files

If you load a dataset hosted at `https://example.org/my_datasets/` from `https://app.cellucid.com`, your dataset host must send CORS headers like:
- `Access-Control-Allow-Origin: https://app.cellucid.com`

For a development or internal server, you may choose to allow `*` (public datasets only).

This requirement has no alternate browser-side transport: if the dataset host
does not authorize the app origin, host the files on an endpoint whose CORS
policy you control.

### 2) Serve dataset bytes as they are, and honor `Range`

Cellucid reads an HDF5 file (`.h5ad`, `.h5mu`, `.loom`, 10x `.h5`), a Zarr ZIP
or a Zarr store's chunks in place with HTTP range requests
(`Range: bytes=a-b`), and decompresses chunks itself (using
`DecompressionStream`). R objects and MatrixMarket files are read once from
the start (`access: 'stream'` in `data/input-formats.js`).

That means:
- The host must answer a range request with `206 Partial Content` and exactly
  those bytes; a host that ignores `Range` makes every read download the whole
  file.
- The host should **not** apply `Content-Encoding: gzip` to these files: byte
  ranges then address the transformed stream, not the file.
- The file's size must be known (`HEAD` with `Content-Length`, or the
  provider's own listing).

### 3) Avoid returning HTML for missing JSON/binary files

Some static hosts return a friendly HTML page for 404s.
From the app’s perspective, that looks like:
- “JSON parse failed” (`datasets.json`, Zarr metadata)
- “Unexpected token `<`”

A Zarr store folder on a web host is read key by key, and an absent key must be
a real `404`: Zarr reads a missing chunk as fill values, unless the array says
that {ref}`every chunk is stored <every-chunk-stored>`, as Cellucid's do.

Always verify that a missing asset is a real `404` (not `200` with HTML).

### 4) `.cellucid-session` files and proxies

Session files are binary `.cellucid-session` files (session format 5: the
history of a dataset). Some proxies compress or transform unknown binary types.
A starting view a dataset catalog names is pinned by its exact byte length and
SHA-256, so a host that transforms it gets it refused.

If you host sessions:
- Prefer serving them as raw bytes (no transformations).
- If your host compresses them, be aware `Content-Length` may not reflect decompressed size (Cellucid treats it as a hint, but extreme misconfiguration can still break loads).

See {doc}`10_sessions_persistence_and_serialization`.

---

## Troubleshooting (deployment failures)

### Symptom: “Module script failed to load”

Likely causes (ordered):
1) Wrong MIME type for `.js`.
2) You deployed under a subpath and module import URLs are wrong.
3) A caching layer is serving a module of another build (checklist item 5).

How to confirm:
- DevTools → Network → click the failing `.js` request → check Response Headers and preview.

Fix:
- Adjust static host configuration to serve `.js` as JavaScript.
- A card or notification saying **Cellucid has been updated**: choose
  **Reload** (checklist item 5). If a module still does not fit after a
  reload in your own checkout, run `node scripts/generate-web-asset-inventory.mjs`:
  an `index.html` whose import map names old versions keeps asking for them,
  and the browser may answer them from its cache.

### Symptom: “Dataset loads on my machine but not for others”

Likely causes:
- CORS headers missing on your dataset host.
- You accidentally relied on local filesystem access or a local server.

Fix:
- Host the dataset on a real HTTP server with explicit CORS.
- Test from a clean browser profile/incognito.

---

Next: {doc}`04_configuration_env_vars_and_feature_flags`.
