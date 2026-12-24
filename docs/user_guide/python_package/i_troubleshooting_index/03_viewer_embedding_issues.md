# Viewer embedding issues

## The notebook cell is empty

`show_anndata()` shows a notebook widget. An empty output means the notebook
front end does not show it: install `anywidget` in the environment that runs
the *notebook server* (installing `cellucid` installs it in the kernel's
environment, which some setups keep separate) and reload the page, or use a
front end that shows widgets — JupyterLab, Notebook 7, VS Code, Colab, marimo
or Databricks ({doc}`../e_jupyter_hooks/03_supported_environments_matrix`).
Outside a notebook `show_anndata()` raises and names the browser-tab
alternatives.

## The output says the app did not load

The widget frames the Cellucid app, which the **browser** loads from
`https://www.cellucid.com`. If the browser cannot reach it (offline laptop,
blocked address), allow it, or host a copy of the app and pass its address as
`web_source_url=`. The kernel needs no network access and no port.

## "The viewer did not open: its page is newer than the cellucid package"

The page comes from `https://www.cellucid.com`, which always serves the
current app, and the package from your environment. After a change of the
messages between them, a page and a package of different releases do not open a
viewer. The page says which one is older, and a call that waits for the viewer
raises `ViewerError` with the code `host-other-release`.

- **The package is older:** update it ({doc}`../installation`) and restart the
  kernel, Python or the command. In an AI app, quit the app and open it again.
- **The page is older:** it is an earlier copy, because
  `https://www.cellucid.com` was not reached (by the browser for a notebook
  widget, by the kernel's machine for a browser tab), or because a copy of the
  app at `web_source_url=` was not updated. Reach the site, or update that copy,
  and open the viewer again.

## The viewer shows the data, but Python hears nothing

The kernel handles the widget's messages between cells: hooks fire and
`viewer.state` updates once the running cell ends. A call that waits for the
viewer in the same cell raises at once and says what to do instead. Run
`viewer.debug_connection()` in a new cell and check `channel_connected`.

## A browser-tab viewer cannot reach its server

`AnnDataViewer`, `serve_anndata` and `cellucid serve` run a server on the
kernel's machine. From a remote kernel, forward the port over SSH, or pass a
reverse proxy's exact base as `client_server_url=` and its host as
`allowed_hosts=`; the proxy must pass WebSockets for commands and hooks
({doc}`../d_viewing_apis/12_remote_servers_ssh_tunneling_and_cloud`).

## The UI loads but the dataset does not

Inspect the first failing dataset request and its response body. A viewer-asset
problem and a dataset problem are separate paths and should be diagnosed
separately.

See {doc}`../d_viewing_apis/06_jupyter_show_anndata_quickstart`,
{doc}`../d_viewing_apis/10_notebook_widget_mode_advanced`, and
{doc}`../d_viewing_apis/15_troubleshooting_viewing`.
