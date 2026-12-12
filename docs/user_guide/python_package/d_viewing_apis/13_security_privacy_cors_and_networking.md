# Security, privacy, CORS, and networking

This page documents the security/privacy model of Cellucid viewing workflows, especially:
- what is (and is not) sent over the network,
- why `--host 0.0.0.0` is risky,
- what a wildcard bind publishes on a shared machine, and how to bound it,
- and how CORS behaves.

## At a glance

**Audience**
- Anyone working with sensitive data (patient, unpublished, internal)
- Anyone serving on shared networks
- Anyone serving from a multi-user HPC compute node

## What network traffic happens in the recommended workflow?

### Your dataset

In server mode (`cellucid serve`, `serve_anndata`, `AnnDataViewer`):
- your **dataset bytes are served by your local Python server**,
- and your **browser downloads the dataset from that local server**.

In a notebook (`show_anndata`), there is no server: the app in the widget's
output reads the dataset's bytes from your kernel through the notebook's own
connection.

Cellucid does not “upload your dataset to cellucid.com” in either workflow.

### The viewer UI

A notebook widget's page is the app at `https://www.cellucid.com` (or your
`web_source_url`), loaded by your browser. A server instead downloads the **viewer UI assets** from:

```text
https://www.cellucid.com
```

and publishes them as one verified local generation. This lets the UI and
dataset API use the same origin.

Implications:
- every viewer-serving startup reads the configured source's inventory,
- the complete declared generation is verified before the server starts,
- when the source cannot be reached, only a cached build whose every file
  matches its checksums is served (and the start says so); otherwise the start
  stops and says what is missing,
- the local files are UI assets, not your dataset.

Configure the local generation directory with `--web-cache-dir PATH` or the
`web_cache_dir=` Python argument.

## The biggest risk: exposing the dataset server

### Default behavior (safe)

By default, the server binds to:

```text
127.0.0.1
```

Meaning: only your machine can access it.

A loopback bind is still not the whole boundary. Any page you have open can
re-point its own DNS name at `127.0.0.1` (DNS rebinding), after which the
browser treats this server as same-origin and applies no CORS check. Cellucid
closes that by validating `Host` on every request before routing: only one
well-formed authority naming `localhost` or a loopback IP literal on the bound
port is served, and everything else gets `421 Misdirected Request`.

Behind a reverse proxy (a JupyterHub or RStudio Server proxy route), the
forwarded `Host` is the proxy's, so it must be declared:
`--allowed-host hub.example.org` or `allowed_hosts=["hub.example.org"]`. One
bare host name per entry, no port, no scheme, no wildcard. Details:
{doc}`../b_concepts_mental_models/06_privacy_security_and_offline_vs_online`.

### Risky behavior: `--host 0.0.0.0`

Binding to `0.0.0.0` makes the server reachable from other machines on the network (subject to firewall rules).

This can expose:
- embeddings and cell metadata (obs fields),
- gene expression values,
- and everything else in the file — the whole served file or folder, byte
  for byte, including `uns` and every layer.

```{warning}
CORS does not “secure” a server. CORS is a browser policy; any machine that can reach your server can still download data using non-browser clients (curl, Python, etc.).
Treat the server as a dataset-serving HTTP endpoint.
```

Cellucid has **no authentication of any kind** — no password, no token, no
login, and nothing to configure that would add one. Unlike a notebook server,
there is no token in the URL: the address Cellucid prints is the whole thing a
client needs, and it is not a secret. Reads are unauthenticated whatever the
bind address; on `127.0.0.1` only your own machine can perform them, and on
`0.0.0.0` every machine that can route to the port can.

Recommended alternative for remote access: {doc}`12_remote_servers_ssh_tunneling_and_cloud` (SSH tunnel).

### On a shared machine, “the network” is every other user

On a multi-user HPC compute node, `--host 0.0.0.0` publishes the dataset to
every user who can route to that port — not only to you, and not only to the
tunnel you opened. Anyone with a shell on that node, and usually anyone with a
shell on any node of the cluster, can fetch:

- every byte of the file or store you served: the embeddings, every obs
  column, every expression value, `uns`, and every layer.

They need the port number and nothing else. A single `curl` against
`http://compute-node:8765/` is enough — no browser, no Cellucid installation, no
account on your project, and no interaction with you. Batch schedulers routinely
place other users’ jobs on the same node, so a shared node is the ordinary case
rather than the unlucky one.

If the data is patient data, unpublished, or otherwise governed, that is the
decision to weigh before typing the flag — not the tunnel command afterwards.

### When the exposure is nonetheless the right trade

Bind the wildcard when the tunnel cannot terminate on the machine that holds the
data. On most clusters only the login node accepts your SSH connection, so the
forward is `ssh -N -L 8765:compute-node:8765 you@login-node`. The login node
resolves `compute-node` itself and opens an ordinary TCP connection to it; that
connection arrives from another machine, and a socket bound to `127.0.0.1` will
not accept it. No loopback-only arrangement works in that shape, so the
alternative to the wildcard bind is not a safer bind — it is no viewer at all.

This is a property of the site, not of Cellucid. The Helmholtz Munich / ICB
cluster and many others accept SSH on login nodes only, sometimes admitting a
compute-node connection just while a job of yours is running there. Whether you
ever need the wildcard is therefore decided by your cluster's policy: where the
client can reach the server directly, keep the loopback bind and expose nothing.

Note also that the wildcard changes the bind, not the address you browse to. The
viewer is still opened at `http://127.0.0.1:<port>/…` through the tunnel, so
seeing a loopback URL in the banner is not evidence that the port is private.

The full recipe (finding the node, Slurm job scripts, port collisions) is in
{doc}`17_hpc_slurm_and_compute_node_serving`; the decision itself is in
{doc}`12_remote_servers_ssh_tunneling_and_cloud`.

### How to bound a wildcard bind

- **Serve only while you are looking.** The exposure lasts exactly as long as
  the process. Start it when you sit down, `Ctrl+C` when you stand up, and do
  not leave it running inside a multi-day job.
- **Pick an unusual port.** `8765` is the documented default and the first
  number anyone would try; `--port 47231` is not secrecy, but it takes the
  server out of the path of casual scans and of a colleague who happens to open
  the default port on the node you share.
- **Prefer a loopback bind plus a direct tunnel whenever the client can reach
  the machine directly.** A lab server, a cloud VM, a container host, or a
  cluster that admits `ssh -J you@login-node … you@compute-node` all support
  `ssh -N -L 8765:127.0.0.1:8765 you@remote-host` against the default bind,
  which publishes nothing to anyone.
- **Serve less by serving a smaller file.** `--obs-key` only chooses the obs
  columns the viewer lists; the server still hands out the whole store byte for
  byte. To keep columns, layers or genes off the port, write a copy without
  them (`prepare()` with only the columns you need, or a subset `.h5ad`) and
  serve that.
- **Add firewall rules** where the site allows them, and treat a site policy
  against non-loopback binds as authoritative over this page.

Together, on a compute node:

```bash
cellucid serve /path/to/data_shareable.h5ad --dataset-name "My dataset" --dataset-id my-dataset \
    --host 0.0.0.0 --no-browser --port 47231
```

### A wildcard bind turns the `Host` check off

The loopback rule above is enforced whenever the bound address is loopback. A
deliberate non-loopback bind — `--host 0.0.0.0`, `--host ::` — is an explicit
request for network exposure, and the legitimate names of an exposed deployment
(the node’s own name, a site alias, an IP literal) cannot be known from inside
the process, so the check is not applied there by default. Requests naming any
authority are routed.

Declaring names turns it back on, because a declaration is exactly that missing
knowledge:

```bash
cellucid serve /path/to/data.h5ad --dataset-name "My dataset" --dataset-id my-dataset \
    --host 0.0.0.0 --allowed-host compute-node
```

The server then answers `compute-node` on any port, plus loopback authorities on
the bound port, and refuses everything else with `421 Misdirected Request`. The
tunnelled loopback URL keeps working either way, so the declaration never breaks
the URL Cellucid printed.

### What the banner prints when a wildcard is bound

`0.0.0.0` states which interfaces accept connections; it is not an address
anything can connect *to*, so Cellucid never renders it inside a URL. The banner
reports the loopback origin — correct for a browser on the serving machine and
for the far end of any tunnel — and then names the machine itself for clients
elsewhere on the network:

A wildcard bind prints the loopback origin plus the machine's own name; see {doc}`12_remote_servers_ssh_tunneling_and_cloud`.

Read that second block as the audit line it is: those are the addresses your
neighbors on the cluster can open. When the machine has no name that resolves
outside itself, the block is absent — there is no traveling address to print,
and a name that resolves to loopback would be a URL that cannot leave the host.
An IPv6 bind is bracketed as a URL requires, so `--host ::` reports
`http://[::1]:8765` and not a bare `::1`.

## CORS behavior (what it is and why it exists)

Cellucid’s viewer UI may run on a different origin than your dataset server in some workflows.
To make browser requests work, the server sends CORS headers.

High-level behavior:
- The server allows exactly the hosted app's origins (`https://www.cellucid.com`
  and its bare apex) and pages on this machine (`localhost`, `127.0.0.1`, any
  port); no other site, including other `cellucid.com` names such as the
  documentation, can read your dataset from a browser tab.
- CORS only governs browsers. Any program on the same machine reads the data
  routes without a secret: on a machine several people use at once, that is
  every user of it ({ref}`shared-machines`).

(served-app-isolation-headers)=
## Cross-origin isolation: the headers sent with the app

A browser lets a page share memory with its worker threads only when the page
is *cross-origin isolated*, which the page's host asks for with three response
headers. The app runs on a host that sends them and on one that does not
({ref}`isolation-headers`). A server that serves the app to a browser tab
(`cellucid serve`, `serve_anndata`, `AnnDataViewer`) is that tab's host, so it
sends them:

```text
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
Cross-Origin-Resource-Policy: cross-origin
```

| Answer | The three headers |
|---|---|
| A path of the app: the page, every script, every other file, a `HEAD`, an error (a file the build does not have, a refused method, a refused `Host`) | all three |
| A page the app's build lists as served without them (`pages_without_isolation_headers` in its `cellucid-web-assets.json`; today `assets/auth/google.html`, the window Google's sign-in runs in) | none |
| The server's own routes, `/_cellucid/…`: the dataset's documents, the store's bytes, the viewer channel | none |
| Anything, from a server started with `serve_web_ui=False` | none |

- **All three or none.** A page under the embedder policy starts a worker
  only from a script that was itself answered with the policy, in every
  browser, so every script carries it; the page asks for its own policy with
  a `HEAD` of its address, so a `HEAD` answers as a `GET` does.
- **Why the dataset's routes carry none.** The page reads them with `fetch`
  (from the server's own origin, or, for the hosted app, across origins under
  the CORS rule above) and over a WebSocket, and a browser's embedder policy
  checks neither. `Cross-Origin-Resource-Policy: cross-origin` there would
  say that any isolated page may load your dataset's bytes into its process;
  the CORS rule stays the one statement of which pages read them.
- **A viewer in a browser tab is isolated** when it is opened at this
  machine's loopback address (`http://127.0.0.1:<port>`,
  `http://localhost:<port>`), where the tab's `crossOriginIsolated` is true.
  A browser honors these headers only in a secure context: at a plain
  `http://` address that names the machine on a network (a `--host 0.0.0.0`
  server opened from elsewhere) the tab is not isolated, and the app runs as
  it does on any host without the headers (Chrome's console notes that it
  ignored the opener policy there).
- **A notebook widget is not isolated**, whatever its host sends
  ({doc}`10_notebook_widget_mode_advanced`).
- **The hosted app reads a local server as before.** www.cellucid.com,
  isolated or not, reads `/_cellucid/…` under CORS; nothing a dataset server
  sends changes for it.

What shares memory on an isolated page is Compute
({doc}`../../web_app/h_analysis/14_compute_methods`): its workers read and
write one copy of the arrays of a computation. On a page that is not
isolated the same computations run on buffers handed between the workers,
with the same results, more slowly and with more memory
({doc}`../../web_app/p_developer_docs/39_decisions_cross_origin_isolation`,
{doc}`../../web_app/p_developer_docs/40_decisions_compute/05_engine_and_worker_gang`).

## Notebook-specific security notes

A notebook widget (`show_anndata`) starts no server and opens no WebSocket:
the page talks to the kernel through the widget's own comm (a `MessagePort`
the widget hands the page, with the `viewerId` and `viewerToken` posted to the
app's exact origin), so nothing is reachable from outside the notebook. The
widget's page is a viewer page and sends no usage analytics.

A browser-tab viewer (`AnnDataViewer`, `serve_anndata`) uses one channel: the
viewer opens a WebSocket to the server (`/_cellucid/ws`), says hello with its
`viewerId` and `viewerToken`, and the server checks the token before anything
passes. The upgrade also passes the `Host` check and an `Origin` check (the
server's own host, a loopback name or a host in `allowed_hosts`). Python's
commands and the viewer's events (selections as binary cell indices) both
travel on it. Its address carries the token, and `display()` writes that
address into the notebook output, which is saved with the notebook. The token
works only while that viewer runs, against that machine's server: a saved
notebook's link is dead once the viewer stops, but while it runs, anyone who
can read the notebook file and reach that machine (another user of a shared
node) could use it. Stop viewers you no longer use (`viewer.stop()`), or use
the notebook widget, whose token is never in an address.

The address with its token is said only where you are told to open it: the
`cellucid serve` banner, `display()`, `cellucid mcp --open` on stderr (and in
R, `cellucid_serve()`'s message, `cellucid_view(pane = "none")` or a viewer
opened outside an interactive session, and `cellucid_mcp(open = )`). Everything that may be logged or pasted
says the address without it: an error (a browser that could not be opened, a
viewer that did not answer), the debug report, the server's request log, and
R's printed viewer; `viewer.viewer_url` (R: `viewer$viewer_url`) is the
address that opens the viewer.

Practical guidance:
- keep the server bound to localhost unless you have a strong reason,
- don’t embed the viewer inside untrusted web pages,
- and treat session files as potentially sensitive (they can encode selections, highlights, and analysis state).

## Troubleshooting security/networking issues

- Remote access (SSH tunnels): {doc}`12_remote_servers_ssh_tunneling_and_cloud`
- Viewer source/generation issues: {doc}`15_troubleshooting_viewing`
