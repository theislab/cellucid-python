# Serve from a Cluster or over SSH

**Audience:** analysts whose objects live on a computing cluster or a remote
server
**What you'll do:** serve an object for a browser on your own computer.

```{tip}
Working in a Jupyter notebook on the cluster (JupyterHub, Open OnDemand, VS
Code Remote)? Then `cellucid_view(seu)` shows the viewer in the cell's output
through the notebook's own connection, with no server, port or tunnel
({doc}`08_view_in_jupyter_notebooks`). In an IRkernel session
`cellucid_serve()` refuses to start: the R kernel cannot run a server between
cells. This page is for R in a terminal or RStudio.
```

```r
library(cellucid)
viewer <- cellucid_serve(seu)
#> Serving seu at http://127.0.0.1:8765
#> Open http://127.0.0.1:8765/?viewer=true&viewerId=…&viewerToken=…&anndata=true in a browser (from another machine: ssh -L 8765:127.0.0.1:8765 <this host>, then open the address there).
#> Stop it with cellucid_stop().
```

`cellucid_serve()` is `cellucid_view()` without a pane. On your computer, open
the tunnel the message names and then the address:

```sh
ssh -L 8765:127.0.0.1:8765 me@cluster.example.org
```

The server listens on the cluster node's loopback address only
(`host = "127.0.0.1"`), so no other machine on the network reaches it; the
tunnel is how you do. Every other user of that node can, though: the served
data needs no secret, so anyone with a shell on the node can read it while the
viewer runs ({ref}`shared-machines`);
when that matters, use the notebook widget in Jupyter instead (no port is
opened). When 8765 is taken on the node, the next free port is used and named in
the message; tunnel that one. When it is taken on your computer, give the tunnel
another local port (`ssh -L 9000:127.0.0.1:8765 …`) and open the address with
`:9000`. The same port on both ends saves the edit, and opening Google Drive files
needs it: Google accepts only `localhost:8765`.

## From a script or a batch job

R answers the page while it runs. In a console that is until you quit; a script
ends after its last line, and the address with it. Keep it answering until the
job is stopped:

```r
library(cellucid)
cellucid_serve("pbmc.zarr", wait = TRUE)
```

`Ctrl+C` stops the viewer and the script goes on. A script that first colors or
labels through the viewer serves it without `wait` and ends with
`while (TRUE) httpuv::service()`.

Run it with `Rscript serve.R` in the job, then open the tunnel to the job's node.

## Behind RStudio Server or Posit Workbench

These proxies forward requests under their own host name, which the server
refuses unless it is declared (the check that stops other web pages from
reading your data):

```r
viewer <- cellucid_view(seu, allowed_hosts = "rstudio.example.org")
```

## Several viewers, stopping, restarting

Each viewer has its own port; `cellucid_viewers()` lists the running ones,
`cellucid_stop(viewer)` stops one (the page shows it was stopped) and frees its
port, `cellucid_stop_all()` stops every one. A port you name with `port =` is
used or refused with what to do.

## Offline

The web app is kept on the computer after the first start, and served from there
when app.cellucid.com cannot be reached (the console says *Could not get the
web app from … (…); serving the one kept here (build …).*). The Python package
keeps the same folder layout, so either package can use the other's copy. For a machine with no internet,
copy the folder `file.path(tools::R_user_dir("cellucid", "cache"), "web")` and pass
`web_cache_dir =` and `web_source_url = NULL`.
