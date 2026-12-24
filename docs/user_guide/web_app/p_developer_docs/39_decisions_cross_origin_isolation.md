# Decision record: cross-origin isolation

This page answers: **"Why may Cellucid's host serve it cross-origin isolated,
what does that take in every browser engine, what did it break and how is
each thing kept working, who pays for it, what can never be isolated, and in
what order is it switched on?"** It records the decisions with their dates,
what was measured in each engine, what was tried and dropped, and what is
still open. What a host has to send is on
{doc}`03_build_run_and_deployment` ({ref}`isolation-headers`); how the test
suites are served either way is on {doc}`14_testing_ci_and_release_process`
({ref}`browser-suite-served-either-way`). Update this page in the same change
as the code it describes.

## At a glance

**Audience**
- Developers changing the code cache (`service-worker.js`), the page's boot
  script, anything that starts a worker, a request made without CORS, a
  sign-in window, or the headers a server of the app sends; and anyone who
  hosts a copy of the app.

**Time**
- 20 minutes; each table can be read alone.

**Prerequisites**
- {doc}`03_build_run_and_deployment` (the build, the bundles, the code
  cache).

:::{note}
Paths are under `cellucid/` (the web repository) unless they name another
repository. The measurements were taken with Playwright 1.65.0 (Chromium
158.0.8127.18, Firefox 159.0, WebKit 27.2) on macOS, on an M1 Pro; "three
engines" means those three.
:::

---

## What it does now

1. **The app runs on a host that sends the isolation headers and on one that
   sends none.** Nothing in it depends on which, and no code path is taken
   in one engine only. With the headers a tab is cross-origin isolated
   (`crossOriginIsolated`): memory can be shared with workers
   (`SharedArrayBuffer`, `Atomics.wait`), and Chromium measures the page's
   memory for the memory model. What shares memory is Compute: its kernel
   programs run on one arena shared with the pool's workers where the page
   is isolated, and on buffers handed between the workers where it is not,
   with the same bytes out ({doc}`40_decisions_compute/05_engine_and_worker_gang`). The page was made
   safe for the headers first, so that this code could rely on them where
   they are sent.
2. **The headers are a host's to send**, three of them on every answer of
   the site's origin: `Cross-Origin-Opener-Policy: same-origin`,
   `Cross-Origin-Embedder-Policy: require-corp`,
   `Cross-Origin-Resource-Policy: cross-origin`. For the hosted site that is
   a rule of the proxy in front of GitHub Pages, which sends none itself; the
   Python and R packages' servers add them to every answer of the app's own
   paths, and to none of their dataset routes
   ({ref}`server-isolation-headers`). The service
   worker does not make the page isolated: it passes on the host's own
   answer to a page, and answers the start page itself only when the network
   gives none, with the headers that page was kept with.
3. **One list says which pages are served without them**:
   `pages_without_isolation_headers` in `cellucid-web-assets.json`, written
   by the generator from its one declaration
   (`PAGES_WITHOUT_ISOLATION_HEADERS` in
   `scripts/generate-web-asset-inventory.mjs`). Every server reads it there,
   and the proxy's rule is written from it. Those pages must stay outside
   the policies to do their work: Google's sign-in window (item 10), from
   which Google's script opens a window that must keep it as its opener,
   and which frames Google's picker. The code cache keeps no page but the
   start page, so such a page is always its host's own answer:
   served without the headers, it is without them in the browser, on a first
   visit and on every later one.
4. **The embedder policy binds a page whether or not the page is isolated.**
   A framed page (a notebook widget, a viewer pane, an embed) is not isolated
   when the page around it is not, yet a worker's script without the policy
   and an unread answer of another site are refused to it exactly as to a
   tab. (Inside a page that is itself isolated, a frame of the app loads
   because the app's own answer carries the embedder and resource policies,
   and it is isolated too in Firefox, and in Chromium and Safari where the
   frame element allows `cross-origin-isolated`.) A page isolated under `credentialless` is isolated and is refused
   neither. So nothing in the app asks `crossOriginIsolated` what the policy
   allows: where the answer matters, the page reads its own policy from the
   headers its host answers its address with
   (`assets/js/utils/embedder-policy.js`: one `HEAD`, kept for the life of
   the page, asked only on a failure path). A page that is not a secure
   context (plain `http` at a name other than this machine's) is under no
   policy whatever its host sends, so there the answer is "none" and the
   host is not asked.
5. **A worker's script leaves the code cache, and enters it, declaring an
   embedder policy and with no address of its own**
   (`service-worker.js`, `underEmbedderPolicy`): `require-corp` where its
   host declared none, the host's own value where it declared one. The code
   cache keeps a file's bytes, which its address names; the headers a host
   answered with are its configuration of that day. A copy kept before a
   host sent the headers would otherwise stop every worker of every later
   visit.
6. **A page accepts only a code cache of the code its build ships.** It
   registers `service-worker.js` at an address naming that file's bytes
   (`v`, written into the boot script by the generator). Before its code
   starts, the boot script unregisters every registration of the site, or
   over it, that holds a service worker of any other `v`. The page is not
   reloaded: a worker's script goes to the network as soon as the service
   worker is unregistered, also from a page that worker still controls. A
   page that unregistered one, or that one still controls, registers no
   code cache; the next visit does. Where registering takes a removed one
   back, because another tab still holds it (Chromium), the page unregisters
   it again and leaves the code cache to a visit after that tab is closed.
7. **The reachability probe has three answers**
   (`assets/js/data/sources/remote-file.js`, `hostAnswers`): the host
   answers and refuses other websites; the host cannot be reached; or, on a
   page under `require-corp`, this page cannot tell the two apart, and the
   message says both with both ways on.
8. **The browser's own memory measurement is advice**
   (`assets/js/data/memory-budget.js`, `sampleMeasuredMemory`): whatever the
   call does, the opening that asked for it goes on.
9. **The browser suite runs served either way**, the same spec files
   ({ref}`browser-suite-served-either-way`).
10. **Google's sign-in and file picker run in a window of their own.** The page
    `assets/auth/google.html` (`data/sources/auth/google-window-page.js`) is
    the one page of the site that runs Google's scripts, and the one sign-in
    page on `pages_without_isolation_headers`. The app's page opens it inside
    the click on the sign-in step and asks it, over a link, to sign in and
    then, in the same window, to show Google's picker when the file is not
    granted to Cellucid yet (`data/sources/auth/google.js` `inWindow`). It is
    the only way the app signs in to Google, on an isolated page and on one
    that is not: the app's page loads nothing of Google's sign-in, and its
    Content-Security-Policy allows none of it.
11. **A link carries a sign-in window's answer back, on the route its caller
    names** (`data/sources/auth/window-link.js`): a `BroadcastChannel` named by
    the link's nonce, or `postMessage` between the window and its opener. The
    window says hello; the page sends requests, each answered once, and ends
    with `close`. The nonce is 128 random bits made for one window; every
    message is checked against it and, between a window and its opener,
    against this origin and the one window that spoke first. Google's link
    follows where the page stands: a page in its own tab listens on the
    channel only, an embedded page on its window's messages only. Microsoft's
    link is the channel, always.
12. **Google's window has a button of its own, Continue to Google.** A window
    that only shows the picker (signed in already, the file not granted yet)
    needs no second click.
13. **Nothing is said about a sign-in window the person closed**, Google's or
    Microsoft's. A step under way keeps its button, on the line and in its
    notification; taking it again opens a window again (for Google a new one,
    the earlier one told to close). A step nobody waits for any more goes at
    once, under way or not, and what its attempt listens on closes with it.

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-11-12 | Memory is shared between workers where the page is isolated, and the page is isolated the way every engine supports: the opener and embedder policies | At the size of the largest sample dataset (561,947 cells) eight workers hold a 54 MB latent space and a 103 MB neighbor graph once instead of eight times (432 MB and 824 MB), and write results in place. Chromium's `Document-Isolation-Policy` isolates with one header and breaks nothing, but Firefox and Safari do not have it, and a feature is built once for all browsers | `Document-Isolation-Policy` alone; a path only Chromium takes |
| 2026-11-12 | The embedder policy is `require-corp`, not `credentialless` | Safari does not implement `credentialless`: a page sent it there is not isolated | `credentialless` |
| 2026-11-12 | The host sends the headers; the service worker does not add them to the page | A service worker that rewrites the page's answer isolates a tab only from its second load, not at all after a hard reload, and would put the code cache in the path of every navigation, which it is built to stay out of | Header injection by a service worker |
| 2026-11-12 | The headers go on before any code shares memory | What they break is found and fixed on a site that does not yet depend on them, and switching them off again loses nothing | Building on isolation first |
| 2026-11-15 | A worker's script is re-written by the code cache (the policy declared), not dropped | A service worker cannot ask what policy the page it answers is under: it never sees the page's own answer. Dropping without knowing means never keeping a worker's script that declares no policy, which takes the 2.2 MB reader out of the cache on every host that sends no headers. Declaring the policy needs no knowledge: a page under no policy starts a worker from a script that declares one, in every engine | A cache keyed by policy; asking the network on every visit |
| 2026-11-15 | The answer written for a worker's script carries no address | Chromium and WebKit give a worker the address of the answer it was started from, not the one it was asked for at (below). What a thread hands its workers travels in the fragment of the worker's address (`handToWorkers`), so a kept answer gave a later worker no fragment, or an earlier worker's: the code cache had this defect before this page's change | Answering a worker's script with the kept `Response` itself |
| 2026-11-15 | The page tells a code cache of other code by the worker's own content version in its registered address, and removes it | A service worker written before a host sent the headers answers as its code says for as long as it is registered, and the page cannot change it. The version is made by the build, so there is no number to maintain; a worker of the same code registered by another build's page stays, so a deploy that does not touch `service-worker.js` unregisters nothing | A date or a build number kept by hand; taking the code cache from every returning visitor at every deploy |
| 2026-11-15 | The registered worker is found through the registration, not through the page's controller, and it is unregistered without reloading the page | A worker's script reaches the registered service worker from a page that worker does not control, and goes to the network as soon as the worker is unregistered, also from a page it still controls: measured in three engines (below). What the unregistered worker still answers for a page it controls is the page's own scripts and styles, which no policy asks anything of | Reading `navigator.serviceWorker.controller` alone; a reload, and with it a memory of having reloaded |
| 2026-11-15 | The page reads its embedder policy from its own answer's headers | No interface says it, and `crossOriginIsolated` is wrong in both directions (item 4 above) | Keying the probe, or anything else, on `crossOriginIsolated` |
| 2026-11-15 | Under `require-corp` the probe says both causes | The policy refuses an unread answer of a host that does not mark it for other sites, which is how a host that is there and one that is not come to look the same. Claiming either would be false half the time | Skipping the probe on an isolated page and saying "could not be reached" |
| 2026-11-15 | The pages served without the headers are named in the web asset inventory | The browser tests' server, the Python server, the R server and the proxy's rule must leave out the same paths. Each already reads the inventory or is written beside it | A list in each server |
| 2026-11-15 | The Python and R packages' servers send the headers on every answer to a path of the app they serve, and on none of their own routes (`/_cellucid/…`: the dataset's documents, the store's bytes, the viewer channel, the agents' endpoint) | The app's paths are what a tab, its workers and its own `HEAD` are answered from. The dataset's routes are read with `fetch` (from the same origin, or by the hosted app under CORS) and over a WebSocket, which no embedder policy checks; the resource policy `cross-origin` on them would declare a private dataset's bytes loadable, unread, into any isolated page's process, which the CORS allow-list is there to refuse | The headers on every answer of the server, as a proxy's rule adds them to a site that holds no private data |
| 2026-11-15 | Both packages read the pages served without the headers from the inventory of the build they serve, and refuse an inventory that lists anything but one of its own HTML pages | One list for every server; a listed script would stop every worker a page under the policy starts from it | A list in each package; a listed path taken on trust |
| 2026-11-15 | The notebook widget's frame allows `cross-origin-isolated` | Chromium and Safari isolate a framed page of another site, inside a page that is itself isolated, only where the frame element allows it (Frames, below). In a notebook page that is not isolated it changes nothing | Leaving the widget not isolated inside the one kind of notebook page that could isolate it |
| 2026-11-15 | One switch says how a browser run is served (`CELLUCID_BROWSER_TEST_ISOLATED`), one constant how a run that says nothing is, and a cookie serves one browser the other way | Both ways must stay green with one set of spec files; a spec about the headers must not depend on the run, and must be able to turn them on for a browser that has already visited | A second copy of the specs; a server that remembers a mode between requests |
| 2026-11-12 | Private Google Drive is kept on an isolated site, through a window of the site's own that the host serves outside the isolation | On an isolated page Google's sign-in window is read as closed half a second after it opens, and Google's picker, a frame that declares no embedder policy, is refused: in three engines, private Drive files would have stopped opening | Giving up private Google Drive; serving the whole site without the headers |
| 2026-11-15 | The window is the one path, isolated or not | The in-page sign-in cannot work on an isolated page, nor its picker in a frame bound by the embedder policy, and a second path for pages without the headers would be code only some hosts run | An in-page sign-in where the page is not isolated |
| 2026-11-15 | The link takes its route from its caller, never from which message arrived first | No single route reaches every page (the table below). A route chosen by the first hello would differ between a browser as shipped and the browsers the suite starts, which do not partition a frame's storage | Listening on both routes; "the first hello wins" |
| 2026-11-15 | Google's link: the channel for a page in its own tab, the window's messages for an embedded page | A tab shares its storage with its window whether or not either is isolated, and an isolated tab's window has no opener. An embedded page's channel is partitioned away from the window, and the window keeps it as its opener unless the page around it is isolated | One route for every page |
| 2026-11-15 | Microsoft's link stays on the channel, wherever the page stands | Its window comes back from Microsoft's pages, or an organization's own sign-in before them, any of which may cut it off from its opener: a window that passed a site setting the opener policy reached an embedded page of the same site over the channel (Chromium, Firefox) and never over its opener. By where the page stands it would also begin to reach embedded pages whose site cannot be told, which is OneDrive in notebook widgets: not decided | Routing Microsoft's link as Google's |
| 2026-11-15 | One window serves two requests, sign in and then pick, and the app decides between them | Whether the picker is needed is Drive's answer to the new sign-in, which the Drive provider reads. A window per request costs a third click and a second window on the first open of a private file | One answer per window; the window asking Drive itself |
| 2026-11-15 | The window offers Continue to Google and waits for that click | Google's script opens Google's window from the page that runs it, and a browser lets a page open a window only inside a click on that page: the click that opened the helper does not count | Asking Google as soon as the window loads, which a pop-up blocker refuses and the test browsers allow |
| 2026-11-15 | A new window for each attempt, the earlier one told to close over its link | An isolated page cannot find a window it opened by its name: the browser moved it to another group of windows | Reusing a named window |
| 2026-11-15 | Taking Google's step again opens the new window first, and only then tells the earlier one to close | A channel message posted in a turn that goes on to open a window never arrived in Chromium when the page and the window share a process (a page that is not isolated): the earlier window stayed open on every second click. Posted after the window is opened, it always arrived | Ending the earlier link before opening the next window |
| 2026-11-15 | Nothing is claimed about a closed sign-in window, and the report Microsoft's step made is removed on every page | What a page reads of a window it opened (`closed`) turns true when any opener policy cuts the window off: the page's own once it is isolated, Microsoft's, an organization's sign-in on the way. It was never evidence that a person closed the window, and no page of ours is in Microsoft's window to say so | A "closed" report read from a window's handle, isolated or not |
| 2026-11-15 | A step nobody waits for goes at once, under way or not | With no report of a closed window, a step that waited for its attempt to end could stay on screen for nobody | Keeping a step until its attempt ends |
| 2026-11-15 | The window's policy: Google's two scripts by exact path, the three frame hosts the app's page allowed before, inline styles, no connection | Against Google's real scripts under `default-src 'none'` the only refusals were two inline style elements (Google's sign-in script and its picker loader), the one frame was `docs.google.com`, and the page connected to nothing. The three frame hosts are the ones in place when real accounts were last checked | A policy as wide as the app's page; `frame-src` of the one measured host before a real account has confirmed it |
| 2026-11-15 | The link's nonce rides in the window's address fragment and leaves it at once; no token is ever in an address | A fragment is sent to no server. The nonce names a link and grants nothing: only a page of this origin can answer on the link | Request fields or a token in the address |
| 2026-12-15 | The reader worker says it has started (`{event: 'started'}`, `data/anndata-reader-worker.js`). Until it does, the opening's step is "Starting Cellucid's file reader" and a startup step that stalls names the reader's code (`readersStarting`, `data/anndata-reader-client.js`); an `error` before it is a reader that could not start, one after it a live reader's stray error. A reader closed before it spoke is ended at once rather than asked to leave, since it holds nothing and could not hear the request. Nothing is failed for the time a start takes | A worker refused for its embedder policy, a missing script and a script that throws each fire `error`, which the reader already turned into a failed opening (Measurements, below), so a refused script was never a silent hang. A script that never arrives fires no event in any engine and cannot be told from a slow one: such an opening said "Connecting to" its host for its whole minute, and startup's deadline would have blamed that host. The step and the stall now say what is waited on; Cancel stays the way on | A deadline on a worker's start; taking the reader's silence for the host's |
| 2026-12-16 | A page that unregisters a service worker of other code, or that one still controls, registers no code cache; the next visit registers it. Every registration of the site, or over it, holding other code is unregistered, not only the one over the page's own address | A registration unregistered while it controls a page is kept until that page is gone, and Chromium takes it back when anything registers at its scope meanwhile (`ServiceWorkerRegisterJob`, `AbortPendingClear`): the worker of other code is active again until the code cache is activated. Registering on load did that in the very page that had unregistered it, so a worker started in between either reached that worker and was refused, or waited for the code cache's activation, which Chromium holds until that worker has finished answering the page and then delays by a second (Measurements). On every local run the reader's start waited about 0.6 s for it; on a Windows Chromium CI run of `code-cache.spec.mjs` the activation did not come within the minute and the opening stood at "Starting Cellucid's file reader". A worker's script is matched to the registration by its own address, so a registration scoped to a folder of the site answers it as well | Registering the code cache in the visit that removed other code; holding the page's workers until the code cache is active, which slows that visit |

## What it costs, and who pays

| Cost | Who pays | What they meet |
|---|---|---|
| Three headers on every answer, and none on the pages the inventory lists | Whoever serves the app: the hosted site's proxy rule, the Python and R servers, anyone hosting a copy | A copy served without them works, not isolated. A copy that sends only some of them is worse off than one that sends none ({ref}`isolation-headers`) |
| A page under `require-corp` cannot tell a host that refuses other websites from one that cannot be reached | A person opening a link to such a host from an isolated tab, or from a notebook widget of an isolating host | One message that says both, with both ways on, where a page under no policy says which |
| A frame is bound by the policy and gets no isolation | Notebook widgets, viewers in a notebook's frame or a viewer pane, embeds | Nothing changes that a person sees in what this page covers; code that shares memory works there on buffers handed over |
| A script, image or frame of another site loads only if its host marks it for other sites | Any future dependency on another site's resource loaded without CORS | Today the app's page loads one: the analytics tag, whose host sends the header. Google's sign-in scripts and its picker load in the sign-in window, which is served outside the policy. A new one must be checked before it is added |
| A browser holding the code cache of the build before this one | A returning visitor, once | Its service worker is unregistered as the next visit starts, and that visit takes its code from the network and registers no code cache; the page is not reloaded. The visit after registers it, and the one after that takes its code from this browser |
| A service worker of other code than a page's build ships is unregistered by that page | Two tabs open on builds whose `service-worker.js` differ, on a host that sends no headers | A worker the earlier tab started from the code cache declares the policy. From the moment the later tab unregisters that cache until its own is registered (as it finishes loading), a worker started by such a worker is asked of the network, which declares none there, and is refused: the decode pool decodes in its own thread meanwhile. Not measured in the app; it follows from the measurements below |
| A second click, Continue to Google, in a window of the site's own | Anyone signing in to Google, on every page, and again at each hourly renewal | Sign in to Google, then Continue to Google in the window that opens; Google's own window after that, as before |
| A file not granted yet, signed in already, needs a click | The same person, once per file | "Choose this file in Google's picker. [Open Google's picker]" where the picker used to appear by itself |
| No "was closed before it finished" line for Microsoft | Anyone who closes Microsoft's window without signing in | The line says "Finish in the window that opened." and keeps its button, there and in the notifications |
| One more page a host must leave out of the headers | Whoever serves the app | `pages_without_isolation_headers` names it; a host that sends the headers on it loses Google sign-in there |

## Measurements that justify it

**What isolates a page, and what it gives.**

| What | Where and when | Measured |
|---|---|---|
| `Cross-Origin-Opener-Policy: same-origin` with `Cross-Origin-Embedder-Policy: require-corp` on a tab | Three engines, 2026-11-12 | `crossOriginIsolated` in all three; a `SharedArrayBuffer` reaches a module worker and `Atomics.wait` works there |
| The same with `credentialless` | Three engines, 2026-11-12 | Isolated in Chromium and Firefox; not in WebKit, which does not implement it |
| The embedder policy alone, or with the opener policy `same-origin-allow-popups` or `noopener-allow-popups` | Three engines, 2026-11-12 | Not isolated in any |
| `Document-Isolation-Policy: isolate-and-credentialless` | Chromium, 2026-11-12 | Isolated, a frame at depth 1 and 2 too; both sign-in windows, the unread probe, the kept code and the app's specs behaved as without headers. Firefox and Safari do not implement the header (browser compatibility data of 2026-11-11; Chrome has it from 137 on desktop and 146 on Android) |
| A framed page served with the three headers inside a page that is not isolated | Three engines, 2026-11-12 | Not isolated, at any depth; the embedder policy is enforced in it all the same |
| What the browser gives an isolated page besides shared memory | Three engines, 2026-11-12 | Timers of 5 µs in Chromium and 20 µs in Firefox and WebKit (100 µs and 1 ms without); `performance.measureUserAgentSpecificMemory` in Chromium only |
| A service worker that adds the headers to the page's own answer | Three engines, 2026-11-12 | The tab is isolated from its second load under `require-corp` |

**What the embedder policy refuses.**

| What | Where and when | Measured |
|---|---|---|
| A worker whose script's answer declares no embedder policy, started by a page under the policy | Three engines, 2026-11-12 | Refused in all three (the worker fires `error`) |
| A request made without CORS to a host that does not mark its answer for other sites (the reachability probe) | Three engines, 2026-11-12 | Under `require-corp` it rejects exactly as for a host that cannot be reached; under `credentialless` it is answered |
| Dataset reads from real hosts (the sample catalog on GitHub Pages, raw GitHub, the CELLxGENE bucket, Zenodo, GEO) | Three engines, 2026-11-12 | Unaffected: they are CORS requests, which the policy does not check |
| The one script of another site the app's page loads, the analytics tag, and its `/g/collect`; and Google's sign-in client and API loader, which the sign-in window loads | The real hosts' headers, 2026-11-12 | Each sends `Cross-Origin-Resource-Policy: cross-origin`, so each loads under the policy. Google's picker, a frame, declares no embedder policy and sends `same-site`: a page under the policy cannot frame it |
| An answer a spec fulfils for another site's script, without that header | Three engines, 2026-11-12 | Firefox applies the policy to it and refuses it; Chromium and WebKit do not. A fixture therefore answers as the real host does (`tests/browser/helpers/google-hosts.mjs`) |

**The code cache and worker scripts.**

| What | Where and when | Measured |
|---|---|---|
| The app after a host starts sending the headers, in a browser that kept its code without them, before the change on this page | Three engines, 2026-11-12 | Chromium and Firefox: "The AnnData reader could not start" on every visit (`net::ERR_BLOCKED_BY_RESPONSE`, `NS_ERROR_BLOCKED_BY_POLICY`): the kept reader script declares no policy. WebKit started it |
| A worker's script asked for by a page that the registered service worker does not control | Three engines, 2026-11-15 | It reaches the service worker in all three, a classic and a module worker alike; a `fetch` of the same page goes to the network. A worker's script is matched to the registration by its own address, not through the page's controller |
| The same after `unregister()` | Three engines, 2026-11-15 | It goes to the network at once in all three, also from a page the unregistered worker still controls; the page loaded again has no controller |
| The address a worker has when its script is answered with a kept `Response` | Three engines, 2026-11-15 | Chromium and WebKit: the address the kept answer was fetched at, so a worker asked for at `#second` reads no fragment, or `#first` when the copy was kept from a request at `#first`. Firefox: the address it was asked for at. With an answer written anew: the address it was asked for at, in all three |
| The address a worker has when several are started together from one script | WebKit on a loaded node, 2026-12-23, 60 page starts each way, turn about | With the registered service worker answering: now and then that of another worker started with it, fragment included, though the answer is written anew; 15 of the 60 starts failed for it. With service workers blocked: its own, in all 60 starts (960 workers). So what travels in the fragment is the starter's, the same for every worker it starts then (`workers/worker-script.js` `handToWorkers`), and never one worker's own |
| A page under no embedder policy starting a worker whose script a service worker answers declaring `require-corp` | Three engines, 2026-11-15 | It starts in all three (classic and module) |
| That worker starting a worker of its own | Three engines, 2026-11-15 | From the network, on a host that declares no policy: refused in all three. From the service worker, which declares it: it starts in all three. So the code cache declares the policy on every worker script it answers, kept or not, and never on some |
| The app on a host that sends no headers, on a visit under the code cache: the reader started from a kept script that declares the policy, and a worker started by the reader as its decode pool starts them | Three engines, 2026-11-15 (`tests/browser/code-cache.spec.mjs`) | The dataset opens and the reader's own worker answers, in all three |
| The same browser once the host sends the headers | Three engines, 2026-11-15 (the same spec) | The page is isolated, the dataset opens and the reader's own worker answers, in all three: the copies were kept under the policy when no host declared it |
| An isolated page of a site for which a service worker of other code is registered, one that answers a worker's script without the policy | Three engines, 2026-11-15 (the same spec); since 2026-12-16 | The page is loaded once and starts isolated with its workers; it registers nothing, and the next visit registers its own code cache and starts its workers |
| A page that unregistered a service worker of other code still controlling it, then registers another script at the same scope (the boot script's order before 2026-12-16) | Chromium, development machine, 2026-12-16 (a scratch spec) | `register()` resolves with that worker as the registration's `active` again and the new one installing. A worker started 30 ms after the call started only about 1.07 s later, once the new worker was activated; one started without the second registration started in about 55 ms; one started while the worker of other code was still registered was refused with `error` in 3 to 4 ms. In the app (eight runs) the reader was started while the code cache was activating, about 0.3 s after its registration, and spoke about 0.6 s later than it does from the network |
| What the boot script's look at the registration costs (`navigator.serviceWorker.getRegistration()` at the head of a deployed page, five visits) | Three engines, development machine, 2026-11-15 | 0.6 to 1.9 ms in Chromium, 5 to 15 ms in WebKit, 35 to 52 ms in Firefox. In every visit it had ended before the document was parsed (52 to 326 ms), which the page's code waits for anyway, so the code started no later |
| The address of a response the code cache kept for a worker's script | Three engines, 2026-11-15 (the same spec) | Empty in all three: an answer written by the service worker and kept in the Cache API has no address of its own |
| The sample opening on an isolated deployed page whose reader script is answered without the policy, answered 404, or throws at its top; and one whose script is never answered | Chromium, 2026-12-15 (a scratch spec routing the reader's bundle) | The first three fire `error` before the reader speaks, and the opening ends on "The AnnData reader could not start (…)" with Try again, Open without this link and Cancel. The last fires nothing: the opening read "Connecting to deployed.localhost:4173…" with 0 requests for as long as it ran, as on a Windows Chromium CI run of `code-cache.spec.mjs` that once stopped there for its whole minute |

**The memory measurement.**

| What | Where and when | Measured |
|---|---|---|
| `measureUserAgentSpecificMemory` on an isolated page whose `performance` a spec's clock replaced | Chromium, 2026-11-12 | The call returned `undefined` and the start-up died on "Cannot read properties of undefined (reading 'then')": the one code path only an isolated page reaches had never run in a test |

**Frames.**

| What | Where and when | Measured |
|---|---|---|
| The app's page, served with the three headers, framed by a page that is not isolated (another site, or another origin of the same site) | Three engines, 2026-11-15 | It loads and is not isolated, in all three |
| The same framed by a page of another site that is itself isolated | Three engines, 2026-11-15 | It loads in all three. Firefox isolates the framed page as well, with nothing more. Chromium and WebKit isolate it only when the frame element says `allow="cross-origin-isolated"`, and leave it not isolated otherwise |
| What the framed page's own answer must carry for that | Three engines, 2026-11-15 | The embedder policy and `Cross-Origin-Resource-Policy: cross-origin`, both: without the second every engine refuses the frame (Firefox: "blocked due to its Cross-Origin-Resource-Policy header (or lack thereof)"), without the first too. The opener policy changes nothing in a frame |
| A frame of another site inside an isolated page, as a test driver sees it | Playwright's Firefox, 2026-11-15 | The driver cannot enter the frame (it reports that the frame did not load), with cross-process frames off, as Playwright ships Firefox, and on. The frame does load: it says so to the page around it. A probe of framing therefore reads the outcome in the embedding page |

**Sign-in windows.**

**Which route reaches the page that opened a same-origin window served
without the headers** (Chromium 158 and Firefox 159 started with a frame's
storage partitioned as shipped, WebKit 27.2; 2026-11-15; measured with
probe pages of the same origins' shapes, outside the repositories).

| Where the page stands | `open()` gives | The window has an opener | Channel | Window messages | The handle reads closed |
|---|---|---|---|---|---|
| A tab, isolated | a window | no | arrives | none | falsely, about 54 / 125 / 211 ms after the click (Chromium / Firefox / WebKit) |
| A tab, not isolated | a window | yes | arrives | arrive | when the window closes |
| A frame in a plain page of another site (the app served with or without the headers) | a window | yes | never | arrive, both ways | when the window closes |
| A frame in a plain page of the same site, another origin | a window | yes | arrives in Chromium and Firefox, never in WebKit | arrive | when the window closes |
| A frame in an isolated page of another site | nothing, though Chromium opens a window all the same (Chromium, WebKit). Not measured in Firefox: the frame loads there (Frames, above), but Playwright's Firefox cannot enter it, which that probe read as a frame that did not load | no | never | none | — |

| What | Where and when | Measured |
|---|---|---|
| A window sent to another site that sets the opener policy, then back | a plain page, three engines, 2026-11-15 | The handle read closed 54 to 212 ms after the click, the window open the whole time; its answer still arrived on the channel |
| The same window, opened by a frame in a plain page of the same site | three engines, 2026-11-15 | Channel: arrives in Chromium and Firefox. Opener: never |
| A window sent to a site that sets no opener policy, then back | a tab and a frame, three engines, 2026-11-15 | It kept its opener through the hop |
| The browsers the suite starts | Playwright 1.65.0 | Chromium with `ThirdPartyStoragePartitioning` off and Firefox with `network.cookie.cookieBehavior` 4: a frame's channel is not partitioned there, as it is in the shipped browsers; WebKit partitions by origin |
| A window opened inside a click, opening a window of its own | full Chromium 158, headless, its pop-up blocker on, 2026-11-15 | No activation at load; `window.open` refused at load, allowed inside a click on the window's own button. The headless shell the suite runs has no pop-up blocker |
| Google's sign-in script and picker loader under `default-src 'none'` and the three script sources | Chromium, the real hosts, placeholder identifiers, the policy sent report-only, 2026-11-15 | Refused: two inline `<style>` elements, nothing else. Frames: `docs.google.com/picker`. Connections from the page: none. A completed sign-in was not measured: it needs an account |
| A channel message posted in a turn that then opens a window | three engines, a plain and an isolated page, 5 runs each, 2026-11-15 | Chromium, plain page: never arrived (0 of 5), whether the sender's channel was closed in that turn, a second later or never; with the window opened first and the message posted after, 5 of 5. Chromium isolated, Firefox and WebKit: 5 of 5 every way. A message whose channel is closed in the same turn, with no window opened, arrived 5 of 5 everywhere |
| A `pagehide` message from a window closing itself | an isolated tab, 2026-11-15 | Lost in Chromium (3 of 3); arrived when the window was closed from outside, and always in Firefox and WebKit |
| A Web Lock the window holds for its lifetime | tabs, three engines, 2026-11-15 | Released at the close in every run; granted at once to a frame, which cannot see the window's lock |

**The suites, served under the headers.**

| What | Where and when | Measured |
|---|---|---|
| The app's own specs behind a proxy that added the headers, before any change on this page (start, a sample, a local file, a gene, an analysis, a figure, cell exports; link sources; agents; the code cache) | Three engines, 2026-11-12 | Chromium and WebKit as without headers, but for the Drive spec that runs under a fake clock (the memory measurement, above); Firefox failed four Drive specs for their fixtures' missing resource-policy header |
| Every browser spec but the control walk, the application served under the headers (`CELLUCID_BROWSER_TEST_ISOLATED=1`) | Chromium, development machine, 2026-11-15, in seven runs | Of 711 tests in 269 spec files, 696 ran and 15 skipped (in eleven files: the viewers against the Python and R packages, which need their interpreters, and specs of another engine or of a mode of their own). Every test that ran passed but one, once: `cell-info.spec.mjs` (the hover card was hidden when its box was read). Run again three times served each way it passed every time (21 of 21 and 21 of 21): intermittent, and not the headers' |
| The control walk (every control of the page makes one step, and undo puts the state back), served under the headers | Chromium, 2026-11-15, its four files a run each | 15 of 15 passed |
| The specs added or changed with this page (`code-cache`, `cross-origin-isolation`, `analytics-production`, `content-security-policy`) | Three engines, served each way, 2026-11-15 | All passed in Chromium, Firefox and WebKit, both ways |
| The smoke specs, served each way | Chromium, 2026-11-15 | 82 passed and 1 skipped under the headers; 82 passed and 1 skipped without them |

**The Python and R packages' servers.** The app is the build of this
change, published to each package by the browser tests' server as the hosted
site publishes it (its inventory and files); each server downloads it and
serves it beside a dataset of 60 cells. The probes are outside the
repositories.

| What | Where and when | Measured |
|---|---|---|
| The app served by `AnnDataServer` (Python) and by `cellucid_serve()` (R), opened in a tab at `127.0.0.1` and at `localhost` (the two names the app tells apart: at the first it starts its workers from their sources) | Three engines, 2026-11-15 | Isolated in all three, at both names, from both servers: `crossOriginIsolated`, a `SharedArrayBuffer` written by a worker, the dataset open (its reader is a worker), an unread answer of another host refused, and `require-corp` read by the page from the `HEAD` of its own address. The three headers on `GET /`, `HEAD /`, the reader's bundle and a `404` for a file the build does not have; none on `assets/auth/google.html` (opened in a window: not isolated) and none on `/_cellucid/datasets` |
| A page of another origin, isolated and not, reading each server's dataset list and ten bytes of a key of its store (`Range`) | Three engines, 2026-11-15 | Read in all twelve cases: they are CORS requests, and the servers answer them without the isolation headers |
| The app served by `AnnDataServer` bound to every interface, opened over plain `http` at a name that is not the loopback (the name given to the browser by a forward proxy to the loopback: this machine does not reach its own network address) | Three engines, 2026-11-15 | The page is answered with the three headers and is not isolated in any engine: not a secure context, no `SharedArrayBuffer`, an unread answer of another host is answered (the embedder policy is not in force). The dataset opens. Chromium's console says the opener policy "has been ignored, because the URL's origin was untrustworthy". The `HEAD` of the page's own address still carries `require-corp`, which does not bind it there, so `embedderPolicy()` answers no policy in a context that is not secure |
| A frame element that allows `clipboard-write; cross-origin-isolated; fullscreen`, as the notebook widget's does | Three engines, 2026-11-15 | Chromium and WebKit take it without a word. Firefox's console says "Permissions Policy: Skipping unsupported feature name" for `cross-origin-isolated`, as it says for `clipboard-write`: a line in the notebook page's console, and nothing else |
| The viewer specs, which start the two packages' servers (`viewer-channel`, `viewer-history`, `viewer-round-trip`, `mcp-local`, where Python serves the app itself; `r-viewer-channel`, `r-viewer-history`; `notebook-widget-jupyterlab`, both kernels): 9 tests | Three engines, the application served each way, 2026-11-15 | 9 of 9 passed in Chromium, Firefox and WebKit, served under the headers and without them |

## Tried and reverted

| What | When | Why it went |
|---|---|---|
| `Document-Isolation-Policy: isolate-and-credentialless` as the only header | 2026-11-12 | Measured safe in Chromium, frames included, and it changed nothing else; no Firefox or Safari has it |
| A service worker that adds the headers to the page's own answer | 2026-11-12 | Isolated a tab in three engines from the second load, but not after a hard reload, and it must answer every navigation |
| Never keeping, and never answering with, a worker's script that declares no policy | 2026-11-15, not built | Right in every state without writing a header, at the price of the reader's script being asked of the network on every visit to a host that sends none |
| Removing kept worker scripts from the page before it starts | 2026-11-15, not built | The page of a frame cannot know that it needs to, without asking its host first |
| Reloading a page that a service worker of other code controls, once, with the reload remembered in `sessionStorage` | 2026-11-15, built and taken out before it shipped | Measured unnecessary in three engines: once the worker is unregistered, a worker's script from the page it still controls is asked of the network |
| The redirect flow in the helper window: the window goes to Google's authorization address and comes back with the token (one click, no Google sign-in script) | 2026-11-15, considered, not built | It needs redirect addresses registered in Google's console, it puts the token in the helper's address for a moment, and a hop through Google's own opener policy would cost the framed route: a window that passes a site setting the policy comes back without its opener (measured) |
| A helper that asks Google as soon as it loads | 2026-11-15, measured, not built | A pop-up blocker refuses a window opened outside a click on the page that opens it; the suite's browsers have no blocker and would not have shown it |
| Listening on both routes and taking the first hello | 2026-11-15, designed, not built | Which route a sign-in took would depend on the order two messages arrived in, and on whether the browser partitions a frame's storage |
| Routing Microsoft's link by where the page stands | 2026-11-15, considered, not built | It loses a sign-in the channel reaches (a same-site frame, a policy on the way) and gains embedded pages nobody decided to serve |
| A report that Google's window was closed, from the window's own `pagehide` message | 2026-11-15, measured, not built | Lost on an isolated Chromium tab when the window closes itself |
| The same report from a Web Lock the window holds | 2026-11-15, measured, not built | Reliable in tabs, invisible to an embedded page, and Microsoft's window has no page of ours to hold one: Google's step would claim what Microsoft's cannot |
| The helper asking Drive itself whether the file is granted | 2026-11-15, considered, not built | Drive's rules in two places, and a connection in the window's policy |
| `Cross-Origin-Resource-Policy: same-origin` on the packages' dataset routes | 2026-11-15, considered, not built | It refuses pages of other sites an answer they could not read anyway, and it is checked on every request made without CORS, under any policy: the reachability probe of a page whose site a local server does not let read it would then say the server cannot be reached |
| The report of a closed Microsoft window kept on pages that are not isolated | 2026-11-15, considered, not built | False there too whenever a page on the way sets the opener policy (measured on a plain page), and a second behavior by how the page is served |

## Known limits and open items

- **A frame is isolated only when the page around it is isolated**, and in
  Chromium and Safari only when its frame element also allows it
  (`allow="cross-origin-isolated"`). A notebook page and most sites that
  embed the app are not isolated, so a notebook widget, a viewer in a
  notebook's frame and an embed are not either; they are bound by the
  embedder policy all the same. The RStudio and Positron viewer panes are
  frames of those applications' own pages, which were not measured: the
  app treats them as any frame. Code that shares memory must keep working there on buffers handed
  over. The notebook widgets' frame element allows it (with
  `clipboard-write` and `fullscreen`); a widget inside a notebook page that
  is itself isolated was not measured, only the frame rule it relies on
  (Frames, above).
- **A copy of the site served without the headers is not isolated.** It
  works as before.
- **Between a package's server and the browser, nothing was measured but the
  loopback.** A proxy (JupyterHub's, RStudio Server's) or an IDE's viewer
  pane that kept the embedder policy on the page and dropped it from the
  scripts would stop the app's workers; one that passes every header, or
  drops them all, is safe.
- **For up to ten minutes after a deploy that changes `service-worker.js`,
  a CDN may answer the new address with the previous bytes** (GitHub Pages
  ignores the query string and keeps a file ten minutes). A browser that
  registers in that window runs the previous code under the new address
  until its next visit updates it. This is why the headers are switched on
  no sooner than a quarter of an hour after a build that changes the code
  cache is live.
- **The page's policy is what its host answers now**, which is what the
  page was created under unless the host's configuration changed while the
  page was open.
- **A worker's script that never arrives is said, not ended.** No engine
  fires an event for it, so the opening says it waits for Cellucid's file
  reader and the person cancels, which ends that worker. On the CI runs
  that stopped there, the page had registered its code cache at the scope
  of the service worker of other code it had just unregistered (the
  decision of 2026-12-16).
- **Another page still held by a removed service worker.** A later visit
  that registers the code cache while a tab of the earlier visit, or a page
  in the back/forward cache, is still controlled by the service worker of
  other code takes that registration back in Chromium, as above. The new
  page cannot see it before: it is in no list a page reads. What `register()`
  resolves to shows it, its active worker of other code, and the page
  unregisters it again at once. A worker started between the two reaches that
  worker and is refused with an error, which the opening reports.
- **A hard reload was not measured.** A page loaded that way has no
  controller; whether its workers' scripts still reach the registered
  service worker then, as they do from any other page it does not control,
  is not known. Either way they are answered under the policy.

- **An embedded page whose top page is cross-origin isolated is not reached
  by Google's window.** The browser gives the embedded page no window
  (measured in Chromium and WebKit for a page of another site), and the step
  ends on "No sign-in window opened for Cellucid inside this page (…). Allow
  pop-ups, or open Cellucid in its own tab, such as www.cellucid.com."
- **An embedded page whose top page is isolated and of its own origin is not
  reached either** (reasoned, not measured, and no known page frames the app
  from its own site): it shares its storage with the window, but listens for
  its window's messages, and the window has no opener. The step ends on
  "Google's sign-in window did not reach Cellucid inside this page (…). Open
  Cellucid in its own tab, such as www.cellucid.com."
- **No real Google account has signed in through the window yet.** The specs
  play Google's sign-in, picker and Drive. Signing in once with a real
  account, on the hosted site and in a notebook widget, comes before the
  headers are switched on; it also confirms the window's policy (a completed
  sign-in may ask for a connection or a frame the measurement did not see).
- **The framed spec proves the opener route, not the partition.** The suite's
  Chromium and Firefox do not partition a frame's storage, so a channel that
  wrongly reached a frame would show in WebKit only; the route rule is the
  caller's and is held by the contract tests.
- **On an isolated page a second click on Microsoft's step opens a second
  window.** The first cannot be found by its name. Either window's answer
  signs in.
- **The pop-up blocker's rule for Continue to Google was measured in
  Chromium only.**

## The order it is switched on

1. A build with everything on this page is live
   ({ref}`web-app-goes-live`). The app works as before: no host sends the headers yet.
2. A quarter of an hour passes: a browser or a CDN may hold the previous
   build's page for ten minutes, and that page has no guard.
3. The proxy in front of the site adds the three headers to every answer
   except the paths `pages_without_isolation_headers` names (for the hosted
   site, a response header rule on the host name with those paths excluded).
4. Check: the three headers on `/` and on one file of `assets/workers/`,
   none on a page of the list; `crossOriginIsolated` in Chrome, Firefox and
   Safari; a dataset opens in a tab that had the site open before.
5. To go back, the rule is switched off. Nothing the app keeps depends on
   the headers: a worker's script kept under the policy starts on a page
   under none.

A returning visitor meets the new build and the headers in either order. A
browser that visited between steps 1 and 3 has the new code cache, whose
answers declare the policy whenever they were kept. A browser that did not
still has the previous worker registered when the headers arrive: the page's
boot script removes it before any worker starts.

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| The code cache's embedder policy rule | `cellucid/service-worker.js` (`underEmbedderPolicy`) | `cellucid/tests/code-cache-contract.test.mjs`, `cellucid/tests/browser/code-cache.spec.mjs` |
| The page accepts only its build's code cache | `cellucid/scripts/generate-web-asset-inventory.mjs` (`renderPageBoot`), `cellucid/index.html` (`CELLUCID_PAGE_BOOT`) | `cellucid/tests/web-asset-inventory-contract.test.mjs`, `cellucid/tests/page-bundle-contract.test.mjs`, `cellucid/tests/browser/code-cache.spec.mjs` |
| The page's own policy | `cellucid/assets/js/utils/embedder-policy.js` | `cellucid/tests/host-refusal-contract.test.mjs` |
| A reader worker that has not started, or could not | `cellucid/assets/js/data/anndata-reader-worker.js` (`{event: 'started'}`), `cellucid/assets/js/data/anndata-reader-client.js` (`_awaitStart`, `readersStarting`), `cellucid/assets/js/app/dataset/publication.js` (`openDatasetReads`) | `cellucid/tests/cancellation-and-errors-contract.test.mjs` |
| The reachability probe | `cellucid/assets/js/data/sources/remote-file.js` (`hostAnswers`, `hostRefusal`) | `cellucid/tests/host-refusal-contract.test.mjs` |
| The memory measurement | `cellucid/assets/js/data/memory-budget.js` (`sampleMeasuredMemory`) | `cellucid/tests/memory-budget-contract.test.mjs` |
| The pages served without the headers | `cellucid/scripts/generate-web-asset-inventory.mjs` (`PAGES_WITHOUT_ISOLATION_HEADERS`), `cellucid/cellucid-web-assets.json` | `cellucid/tests/web-asset-inventory-contract.test.mjs`, `cellucid/tests/browser-test-server-survival-contract.test.mjs` |
| The headers the Python and R packages' servers send | `cellucid-python/src/cellucid/_server_base.py` (`CORSMixin.isolation_headers`), `cellucid-r/R/viewer-server.R` (`.isolation_headers`); the inventory's list in `cellucid-python/src/cellucid/web_cache.py` and `cellucid-r/R/web-cache.R` | `cellucid-python/tests/test_web_asset_delivery_contract.py`, `cellucid-r/tests/testthat/test-viewer-server.R` (one table of requests, `isolation_headers_conformance.json`, the same bytes in both), `cellucid-python/tests/test_web_asset_delivery_contract.py` and `cellucid-r/tests/testthat/test-web-cache.R` (the list itself); the viewer specs (`tests/browser/viewer-*.spec.mjs`, `r-viewer-*.spec.mjs`, `mcp-local.spec.mjs`, `notebook-widget-jupyterlab.spec.mjs`) |
| The notebook widget's frame | `cellucid-python/src/cellucid/jupyter/static/widget.js` (`cellucid-r/inst/widget/widget.js`, the same bytes) | `cellucid/tests/browser/notebook-widget-jupyterlab.spec.mjs` |
| An isolated page, end to end | | `cellucid/tests/browser/cross-origin-isolation.spec.mjs` |
| The suite served either way | `cellucid/scripts/browser-test-ports.mjs`, `cellucid/scripts/serve-browser-tests.mjs`, `cellucid/scripts/run-browser-smoke.mjs`, `cellucid/tests/browser/helpers/isolation.mjs`, `cellucid/tests/browser/helpers/google-hosts.mjs` | `cellucid/tests/browser-test-port-contract.test.mjs`, `cellucid/tests/browser-test-server-survival-contract.test.mjs` |
| The link between a sign-in window and its page | `cellucid/assets/js/data/sources/auth/window-link.js` | `cellucid/tests/sign-in-window-link-contract.test.mjs` (against `cellucid/tests/helpers/sign-in-windows.mjs`) |
| Google's window | `cellucid/assets/auth/google.html`, `cellucid/assets/js/data/sources/auth/google-window-page.js`, `google-window.js` | `cellucid/tests/source-sign-in-contract.test.mjs`, `cellucid/tests/browser/data-link-drive-onedrive-figshare.spec.mjs` (a tab, isolated and not; an app embedded through `fixtures/embedding-page.html`), `cellucid/tests/browser/site-pages.spec.mjs` |
| The app's side of a Google sign-in, and the Drive provider's use of it | `cellucid/assets/js/data/sources/auth/google.js` (`inWindow`), `cellucid/assets/js/data/sources/providers/gdrive.js` (`openSignedIn`) | `cellucid/tests/source-sign-in-contract.test.mjs`, `cellucid/tests/source-providers-drive-onedrive-figshare-contract.test.mjs` |
| Microsoft's window and its return page | `cellucid/assets/js/data/sources/auth/microsoft.js`, `callback-page.js`, `cellucid/assets/auth/callback.html` | the same two files |
| A step under way, and one nobody waits for | `cellucid/assets/js/data/sources/auth/sign-in.js`, `cellucid/assets/js/app/source-sign-in-view.js` | `cellucid/tests/cancellation-and-errors-contract.test.mjs`, `cellucid/tests/source-sign-in-contract.test.mjs` |
| The two policies | `cellucid/index.html`, `cellucid/assets/auth/google.html` | `cellucid/tests/seo-head-contract.test.mjs`, `cellucid/tests/source-sign-in-contract.test.mjs`, `cellucid/tests/browser/content-security-policy.spec.mjs` |

## Related pages

- {doc}`03_build_run_and_deployment`: what a host sends, and the code cache.
- {doc}`14_testing_ci_and_release_process`: the suite served either way.
- {doc}`38_decisions_testing_and_hosted_runners/04_build_code_cache_and_tools`: the build, the bundles and
  the code cache.
- {doc}`27_decisions_memory_model`: the measured memory of an isolated page.
- {doc}`26_decisions_served_store_and_widgets`: the Python and R servers and
  the notebook widgets, which are frames.
- {doc}`22_decisions_link_model_and_request_planning`: how a host's refusal
  is told.
