# Open from a link

**Audience:** everyone who wants to look at data that already lives somewhere
public
**Time:** 3 minutes
**What you'll learn:**
- How the **Link or server** address bar decides what it opens.
- What you can paste into it, and what each one opens.
- How data is read where it lives, without downloading it first.
- What the `?data=` parameter of a share link means.
- Why a link can be refused, and what to do then.

---

## At a glance

The **Link or server** address bar opens data where it already lives: a dataset on CELLxGENE,
a GEO series, a Zenodo record, a Figshare item, a Hugging Face dataset, a
Dropbox, Google Drive or OneDrive file, a GitHub repository, or any web address
of an `.h5ad` file, a Zarr store folder, a Zarr store zipped into a `.zip`, a
Loom (`.loom`) or MuData (`.h5mu`) file, a Seurat or SingleCellExperiment
object (`.rds`, `.rda`, `.RData`), or a dataset catalog folder (one holding
`datasets.json`). Every file is read in place, except an R object or a GEO
MatrixMarket sample, which cannot be read in parts: it is read once, as it
downloads, and kept in this browser (a MatrixMarket sample's cells are drawn
from its lists and tables first, and its matrix is read after them, keeping
only the cells genes are read for: {doc}`17_open_r_objects`); when its source names a version
(the provider's revision, commit or checksum, else the file's size with the
`Last-Modified` date or strong ETag its host lets other sites read, asked of
the source at every opening), opening the same link again on a later visit
downloads nothing while that version stands
({ref}`which-formats-are-read-in-parts`). A host that serves no parts of
files gets the same treatment for any format: the file is downloaded whole
into this browser's storage, said up front with its size, and kept. A
dataset catalog on such a host is not listed: listing it would download
every file whole; open each file by its own link instead. A file read in
place keeps what was downloaded of it in this browser under the same
version: opening the link again downloads only what no earlier opening read
(its version is still asked of the source every time). Nothing needs a server
of your own, and only a private Google Drive file or a OneDrive file needs a
sign-in ({doc}`16_private_drive_onedrive`).

It is in the **Session** panel under **Open data**. Paste a link or an id,
then click **Open** (or press Enter). The page address gains a `?data=`
parameter naming what you opened in its provider's form (the `?data=` column
of [What you can paste](#what-you-can-paste): a pasted Google Drive link
becomes `gdrive:<id>`), also for a link the page was opened with, and never a
sign-in token or a download address. A key the link itself carries to grant
access (a pre-signed URL's signature, a Dropbox `rlkey`, a Drive resource key,
a token) stays in the address, so a reload opens the same file, and goes
nowhere else: **Share…**, sessions, figures, notifications and the console get
the link without it ({ref}`link-access-keys`). With a share of the cells you
chose open, the address also names how they were chosen
(`&cells=228245&sample=blocks&seed=0`; never the cells themselves), and a link
may name one itself (`&cells=10%`), so whoever follows it opens the same cells
({ref}`in-a-link`). So **Share…** gives others the same view, of a file they
can read without your key. The same bar connects to a Cellucid server
({doc}`04_server_tutorial`): see [The address bar](#the-address-bar).

Cellucid reads the data **in place**: only the bytes a view needs are
requested from the host, with HTTP range requests. A 1.6 GB CELLxGENE file
(Tabula Sapiens thymus) shows its embedding after reading 2.6 MB, and the
21.9 GB Human Lung Cell Atlas all 2,282,447 of its cells after 19 MB, in 17 s.

The fastest way to see it is to click one of the datasets in
[Try it](#open-from-link-try-it) below: each opens in Cellucid straight from
where it is published.

## The address bar

One bar opens both linked data and a `cellucid serve` server. What you type
decides which, by the same rules every time:

| You type | It opens |
|---|---|
| A port number: `8765` | The server on this computer, `http://localhost:8765` |
| `localhost:8765`, `127.0.0.1:8765`, or `host:port` without `http://` | The server at that address, over `http://`; with a path naming a file, store or catalog (`127.0.0.1:8000/atlas.h5ad`), that data, over `http://` |
| A provider's form: `hf:user/repo`, `GSE123456`, a DOI, `zenodo:<record>`, `owner/repo/path`, a CELLxGENE, Zenodo, Figshare, Google Drive, OneDrive, Dropbox, Hugging Face or GitHub link | That provider's data ([What you can paste](#what-you-can-paste)) |
| A web address ending in a file or store name Cellucid reads (`.h5ad`, `.h5mu`, `.loom`, `.h5`, `.rds`, `.rda`, `.zip`, `.zarr`) or `datasets.json`, or one with a `?query` or `#fragment` | That file, store or catalog |
| `http://localhost:8765` (this computer, no path) | The server |
| The address of a session file, in any of these forms (`…/figure2.cellucid-session`) | That session, with the dataset it was saved on ({ref}`a-link-that-opens-a-session`) |
| The link of a Cellucid page (`https://app.cellucid.com/?data=…`) | Nothing: the bar names the address that page opens, and you paste that one |
| Any other web address | A server if one answers there (Cellucid asks its `/_cellucid/health` endpoint), otherwise the folder of datasets or the file at that address |

While something is connected, a line under the bar names it (**Server** or
**Link**, then its host and the end of its address; point at it to read
the whole address) with **Disconnect**, or **Forget** for a link to one file. The line
goes with its dataset: choose a sample or a file of this computer and it is
hidden while the connection stays open; open the address again and its
dataset and the line come back. The bar stays free for the next address. The
dataset on screen stays while another opens, with its progress (and Cancel)
in a notification; the new one replaces it only once it is ready, and on a
failure or Cancel the dataset on screen stays. An address opened while another
is still opening replaces that opening, as a file or a sample chosen meanwhile
does. A web address that is first
checked for a server shows that check as the opening's first step. A catalog
that holds several datasets lists them in the dataset list above, whose label
then names its host ("Dataset from theislab.github.io"); when the dataset on
screen came from another link, the catalog's default dataset replaces it, or
the other link's dataset closes when the catalog names no default. A
dataset of the catalog whose file cannot be read is not in the list: the notice
under it names that dataset and the reason, with **Try again** for it alone.
When that is the catalog's default, nothing opens in its place: the other link's
dataset closes, a notification says why, and you choose from the list.
Otherwise the dataset list offers the samples. **Disconnect** brings them back.

```{figure} ../../../_static/screenshots/data_loading/open-from-link-control.png
:alt: The Link or server bar with "zenodo:23288289" typed into it, the pointer on its Open button.
:width: 496px

A Zenodo record typed into the **Link or server** bar. **Open** (or Enter)
opens it, and the page's address then carries `?data=zenodo:23288289`.
```

```{figure} ../../../_static/screenshots/data_loading/connect-data-link.png
:alt: The Open data group connected to a dataset catalog folder: the dropdown labeled "Dataset from" the catalog's host and naming the open dataset, My datasets, Open…, and the Link or server bar holding the address, with one line under it reading Link, the host and a compact Disconnect button.
:width: 496px

A dataset catalog folder opened from a link: the dataset list is labeled with
the catalog's host and lists its datasets, and the line under the bar reads
**Link**, the host and **Disconnect**, which brings the samples back.
```

## What you can paste

| You paste | It opens | `?data=` form |
|---|---|---|
| A CELLxGENE dataset id, or its **Explore** link (`cellxgene.cziscience.com/e/<dataset id>.cxg/`) | That dataset's `.h5ad` | `cellxgene:<dataset id>` |
| A Census copy's own address (`s3://cellxgene-census-public-us-west-2/cell-census/<build>/h5ads/<dataset id>.h5ad`, as the Census documentation gives it, or any HTTPS address of it) | That copy, at the build it names; the same dataset as `cellxgene:<dataset id>`, so sessions, annotations and what this browser keeps of it carry over | `cellxgene:census/<build>/<dataset id>` |
| A GEO series (`GSE123456`) or sample (`GSM1234567`), its accession page, or a supplementary file link | The one dataset among its supplementary files: an `.h5ad`, a gzipped `.h5ad` (`.h5ad.gz`, read whole once: see *What to expect* below), a gzipped R object (`.rds.gz`, `.rda.gz`, `.RData.gz`) or another file Cellucid opens, or a MatrixMarket sample (`GSM…_matrix.mtx.gz` with its `_features`/`_genes` and `_barcodes` files), named by its matrix | `geo:GSE123456`, `geo:GSE123456/<file>` or `geo:GSE123456/<GSM…_matrix.mtx.gz>` |
| A Zenodo record link, file link or file preview page, DOI (`10.5281/zenodo.<id>`) or `zenodo:<record>` | The record's one file Cellucid opens (`.h5ad`, `.zip`, `.rds`, `.h5mu`, …) or the file the link names; a concept DOI opens the latest version | `zenodo:<record>[/<file>]` |
| A Figshare item page (`figshare.com/articles/<type>/<name>/<id>[/<version>]`, also on an institution's `*.figshare.com` portal), a Figshare DOI (`10.6084/m9.figshare.<id>[.v<n>]`), any DOI that resolves to a Figshare item, or `figshare:<id>` | The item's one file Cellucid opens (or the file the link names, by name or by `?file=<file id>`); a link without a version opens the latest | `figshare:<id>[v<version>][/<file>]` |
| A Google Drive file link (`drive.google.com/file/d/<id>/…`, `…/open?id=<id>`, `…/uc?id=<id>`) | That file, read through Google's Drive API; a private file after **Sign in to Google** ({doc}`16_private_drive_onedrive`); folder links are refused | `gdrive:<id>` |
| A OneDrive or SharePoint file share link (`1drv.ms/…`, `onedrive.live.com/…`, `<tenant>-my.sharepoint.com/:u:/…`) | That file, after **Sign in with Microsoft** ({doc}`16_private_drive_onedrive`); folder links are refused | `onedrive:<drive>/<item>` once opened |
| A Hugging Face dataset link (`huggingface.co/datasets/<user>/<repo>/…`, or `hf.co/…`) or `hf:<user>/<repo>[@<revision>][/<path>]` | A dataset catalog folder, or one file Cellucid opens; pinned to the commit that last wrote it on the branch | `hf:<user>/<repo>[@<revision>][/<path>]` |
| A Dropbox file link | That file, read from Dropbox's content host (folder links need a Dropbox sign-in and are refused) | `dropbox:<share link>` (`https://www.dropbox.com/…`, without `dl=`) |
| A GitHub repository path (`owner/repo/folder`, read from the default branch, or `owner/repo@branch/folder`), the repository's own page or clone address (`github.com/owner/repo`, `….git`, `git@github.com:owner/repo.git`: its top folder), a `github.com/.../tree/...`, `.../blob/...` (`?raw=true` included) or `.../raw/...` link, or a `raw.githubusercontent.com` link (the **Raw** button's `refs/heads/<branch>` form included) | The dataset catalog in that folder ({doc}`11_custom_dataset_repository`), the Zarr store folder (`….zarr`) or the one file the path names ({doc}`15_host_on_github`); a file stored with Git LFS is read from GitHub's media host | `gh:owner/repo/folder`, `gh:owner/repo/path/atlas.zarr`, `gh:owner/repo/path/file.h5ad` |
| A web address ending in `/`, or its `datasets.json` | The dataset catalog in that folder ({doc}`07_file_format_expectations`) | the address itself |
| A web address of a Zarr store folder (`…/name.zarr/`, Zarr v2 or v3, with consolidated metadata as anndata writes it): a bucket, a lab server, GitHub raw or a Hugging Face `resolve` folder | That store, its chunks read as views need them | the address itself |
| An object storage address, `s3://<bucket>/<key>` or `gs://<bucket>/<key>` | The same object at its HTTPS address (Amazon S3's `https://<bucket>.s3.amazonaws.com/<key>`, Google Cloud Storage's `https://storage.googleapis.com/<bucket>/<key>`); the bucket must allow other sites to read it (CORS) | the HTTPS address |
| A web address of a file Cellucid opens (an `.h5ad`, a Zarr `.zip`, an `.rds`, …): a bucket, a lab server, a Hugging Face file link (`huggingface.co/datasets/<user>/<repo>/resolve/main/<file>`), or a Zenodo API file link (`zenodo.org/api/records/<id>/files/<file>/content`; Zenodo's ordinary download link cannot be read by other sites) | That file | the address itself |

A link is read as it is usually pasted: one without `https://`
(`zenodo.org/records/123`, `example.org/data/atlas.h5ad`; this computer's
`127.0.0.1:8765/…` at `http://`), between quotes, angle brackets or backticks,
and one to something inside a Zarr store folder (its `.zmetadata`, a group, as
a host's file listing gives it) opens the store.

A link that holds several datasets (a catalog) lists all of them in the
dataset list (labeled "Dataset from <host>" while the catalog is connected),
and opens the dataset its `datasets.json` names as default when the dataset
on screen came from a link too, or when the catalog is the page's start link
(`?data=`); a sample or a file of yours on screen stays until you choose one. A
share link
adds `&dataset=<id>` to pick one, and a catalog that names no default waits for
your choice. The list says each dataset's name, cells and dimensions as its
catalog entry states them, and reads a file's metadata only where the entry
does not; a dataset's file is opened when you choose it. A catalog that names a default session for a
dataset applies it, exactly as the built-in samples do.

(open-from-link-try-it)=
## Try it

Every dataset below is published by someone else, on the host its section
names, and opens in Cellucid read in place. Click **Open**. The page address
carries the link (`?data=…`), so it is also what you would share.

"Opening reads" is how much of the file Cellucid fetched to show its first
view: what the **Dataset** box said when the first cells were drawn, in
Chromium on app.cellucid.com (reads the opening still had on their way are
not counted); the rest is read only when a view needs it (showing a gene,
switching an embedding). An R object is read whole, once, and kept in this
browser; a MatrixMarket sample's cells are drawn from its lists and tables,
then its matrix is read once for the cells genes are read for: opened again,
either reads nothing. The tag names the ecosystem whose tools write the file: **Python** for
AnnData `.h5ad`, **R** for a Seurat object; a Zarr store, written by either,
has none. Hosts change: if a link stops
working, the [link checker](#open-from-link-checking) says which.

### CELLxGENE

Census copies of the 2025-11-10 release. An **Explore** link works too:
[this one](https://app.cellucid.com/?data=https%3A%2F%2Fcellxgene.cziscience.com%2Fe%2Fa49d9109-1d0c-4b36-8139-19aa9a83428c.cxg%2F)
opens the first row.

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Healthy human liver: lymphocytes | Python | 2,346 | 15 MB | 1.3 MB | [Open](https://app.cellucid.com/?data=cellxgene:a49d9109-1d0c-4b36-8139-19aa9a83428c) |
| Tabula Sapiens: neural | Python | 2,685 | 122 MB | 2.1 MB | [Open](https://app.cellucid.com/?data=cellxgene:6e4acdae-59ef-452b-a6d4-260cba368586) |
| Human Brain Cell Atlas: hippocampus, rostral CA3 | Python | 8,077 | 106 MB | 1.5 MB | [Open](https://app.cellucid.com/?data=cellxgene:d5452b83-7c3d-4d7c-ab7a-c7fece7196c5) |
| Human Immune Health Atlas: other cells | Python | 10,937 | 56 MB | 2.0 MB | [Open](https://app.cellucid.com/?data=cellxgene:81ffdcd6-3f04-40bc-8bb0-9748f4ffe576) |
| Tabula Sapiens: mammary | Python | 30,936 | 1.2 GB | 2.4 MB | [Open](https://app.cellucid.com/?data=cellxgene:2ba40233-8576-4dec-a5f1-2adfa115e2dc) |
| Foveal and parafoveal retina | Python | 34,323 | 252 MB | 1.8 MB | [Open](https://app.cellucid.com/?data=cellxgene:f5be9ed2-5d41-4a52-91e4-4ff24ff84900) |
| Tabula Sapiens: thymus | Python | 42,729 | 1.6 GB | 2.6 MB | [Open](https://app.cellucid.com/?data=cellxgene:0ced5e76-6040-47ff-8a72-93847965afc0) |
| Krasnow Lab Human Lung Cell Atlas, 10x | Python | 65,662 | 569 MB | 1.8 MB | [Open](https://app.cellucid.com/?data=cellxgene:8c42cfd0-0b0a-46d5-910c-fc833d83c45e) |
| Pancreas, harmonized across studies | Python | 121,916 | 915 MB | 2.1 MB | [Open](https://app.cellucid.com/?data=cellxgene:31f657dc-1875-4c4b-a5ca-ce63b3ef3a82) |

A CELLxGENE file lists its genes by Ensembl id, with the symbols in
`var['feature_name']`: the genes open named by their ids, and choosing
`feature_name` under **Data mapping › Gene names** names them by their
symbols (see [Gene names](13_data_mapping.md)). Its matrix is stored cell by cell (CSR),
so the first gene reads every cell's entries; its notification says how much
before it starts, and can be canceled. For an atlas such as the Human Lung
Cell Atlas
([`cellxgene:9f222629-9e39-47d0-b83f-e08d610c7479`](https://app.cellucid.com/?data=cellxgene:9f222629-9e39-47d0-b83f-e08d610c7479):
2,282,447 cells, 4.0 billion stored values, 21.9 GB) that is several
gigabytes of indices; a subsample of the cells reads a share of them (see
{doc}`../n_benchmarking_performance/06_edge_cases_performance`). What is
downloaded is kept in this browser under the Census build, so opening the
same link again downloads none of it, and opens more cells within the same
first-gene time ({doc}`21_subsampled_loading`).

### Zenodo

A record with one openable file opens it, under the record's title; a record
with several names them, the link names one with `zenodo:<record>/<file>`, and
the dataset carries that file's name (a Figshare item does the same).

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Day 3 Session 4: processed Scanpy AnnData (record 13255338) | Python | 624 | 8 MB | 1.2 MB | [Open](https://app.cellucid.com/?data=zenodo:13255338/processedScanpyAnndata.h5ad) |
| Uninfected fibroblasts, RNA velocity (record 7608772) | Python | 1,545 | 193 MB | 1.6 MB | [Open](https://app.cellucid.com/?data=zenodo:7608772/uninfected_fibroblast.h5ad) |
| AML atlas (record 15713160) | Python | 1,732 | 1.2 GB | 2.2 MB | [Open](https://app.cellucid.com/?data=zenodo:15713160/AML_Atlas.h5ad) |
| Unwounded skin fibroblasts, integrated (record 10198892) | Python | 7,559 | 105 MB | 6.6 MB | [Open](https://app.cellucid.com/?data=zenodo:10198892/unwounded_fibroblast_merged.h5ad) |
| Bradyzoite heterogeneity, with a 3D embedding (record 23288289) | Python | 8,057 | 15 MB | 1.1 MB | [Open](https://app.cellucid.com/?data=zenodo:23288289) |
| Ankylosing spondylitis T cells, TCR-DeepInsight (record 12741480) | Python | 15,065 | 22 MB | 3.7 MB | [Open](https://app.cellucid.com/?data=zenodo:12741480/Yi_2023_Ankylosing_Spondylitis.h5ad) |
| Kang et al. 2018 PBMC, IFN-β (record 10850398) | Python | 24,562 | 264 MB | 9.9 MB | [Open](https://app.cellucid.com/?data=zenodo:10850398/kang18_counts_25k.h5ad) |
| Liao et al. 2020 COVID-19 BALF (record 10850398) | Python | 65,792 | 828 MB | 37 MB | [Open](https://app.cellucid.com/?data=zenodo:10850398/liao20_sub.h5ad) |
| Human embryo at Carnegie stage 9, annotated; written by anndata 0.7 (record 14730926) | Python | 2,150 | 17 MB | 1.3 MB | [Open](https://app.cellucid.com/?data=zenodo:14730926/cs9_scRNA_annotation.h5ad) |
| Mast cells across mouse organs, a Seurat object with three assays (record 8071138) | R | 371 | 20 MB | 19 MB, once | [Open](https://app.cellucid.com/?data=zenodo:8071138/Mice_Mast_cells.Rds) |

### Figshare

Items published on figshare.com, each holding one `.h5ad`. The file is read
from Amazon S3 through the signed link Figshare's file host gives the page,
which works for ten seconds; within those seconds every read goes straight to
S3.

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| scverse tutorial data: PBMC 3k, processed (item 22577536) | Python | 2,638 | 100 MB | 0.9 MB | [Open](https://app.cellucid.com/?data=figshare:22577536) |
| Scanpy tutorial: PBMC 3k (item 16447278) | Python | 2,638 | 32 MB | 1.4 MB | [Open](https://app.cellucid.com/?data=figshare:16447278) |
| Scanpy tutorial: trajectory, version 2, by its DOI (item 16540047) | Python | 2,730 | 12 MB | 1.0 MB | [Open](https://app.cellucid.com/?data=10.6084%2Fm9.figshare.16540047.v2) |
| Squidpy tutorial: Visium mouse brain (item 16566057) | Python | 704 | 28 MB | 6.2 MB | [Open](https://app.cellucid.com/?data=figshare:16566057) |

### Google Drive

Files shared on Google Drive with "Anyone with the link" open with no
sign-in: each is read through Google's Drive API with Cellucid's public key,
in place, one range at a time. Drive answers each read in
about 0.65 s (0.56–0.98 s; a few kilobytes and a few megabytes alike), at about
4 MB/s a request, and Cellucid opened each file with the same requests and
bytes as from a host answering ranges after the same 0.65 s. Read with a
Google sign-in, a file takes the same requests and the same time
({doc}`16_private_drive_onedrive`): the 1.7 GB thymus below opened signed in
on 9.3 MB in 84 requests.

Google may refuse downloads without a sign-in from a network for a while
after heavy use (a few hundred megabytes within minutes; after a first such
hold, some 30 MB), and on a shared lab or university network other people's
downloads count too. Cellucid then asks you to sign in to Google, which
always works. So Drive and OneDrive suit sharing with collaborators, above all
privately; to publish a dataset for everyone, Zenodo, Figshare, Hugging Face
or GitHub serve it with no sign-in and no such hold.

The kit of test files Cellucid keeps on Google Drive, Python's and R's
formats side by side:

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Healthy human liver: lymphocytes (CELLxGENE) | Python | 2,346 | 15 MB | 1.3 MB | [Open](https://app.cellucid.com/?data=gdrive:1lylTBkM-sOjKMsA2gve3gKzcrI3XIyVQ) |
| Tabula Sapiens: thymus (CELLxGENE) | Python | 42,729 | 1.7 GB | 9 MB | [Open](https://app.cellucid.com/?data=gdrive:1tWxN8Ls8Ars8yQ7YYlQ1t-C6FmHXCivF) |
| Pancreas endocrinogenesis, Cellucid-ready Zarr ZIP |  | 3,696 | 3.8 MB | 0.8 MB | [Open](https://app.cellucid.com/?data=gdrive:1YHfT0PYXbcOqmBnT8xcdSLOYgrl-aqnR) |
| Pancreas endocrinogenesis, Loom | Python | 3,696 | 5.9 MB | 0.8 MB | [Open](https://app.cellucid.com/?data=gdrive:1yVD9HcN6dFIlhWhMmDiv2U8P_e1PF4El) |
| Synthetic CITE-seq, MuData (`rna`, `prot`) | Python | 60 | 0.1 MB | 0.1 MB | [Open](https://app.cellucid.com/?data=gdrive:1LvugT8VSn2ZAeqHFy2fEyWEySp6gOVLT) |
| Pancreas endocrinogenesis, Seurat v5 `.rds` | R | 3,696 | 9.8 MB | 9.4 MB, once | [Open](https://app.cellucid.com/?data=gdrive:1Mat7COHtWTvoiIlI6xeR3NxSq53UqvnP) |
| Pancreas endocrinogenesis, Seurat v5 `.RData` | R | 3,696 | 9.8 MB | 9.4 MB, once | [Open](https://app.cellucid.com/?data=gdrive:1yxS0L0LfqJXyzzhMI13ewdQWfIzzIgWp) |
| Pancreas endocrinogenesis, SingleCellExperiment `.rds` | R | 3,696 | 5.4 MB | 5.4 MB, once | [Open](https://app.cellucid.com/?data=gdrive:1Nw1PYY4WE4dUnfdhxpV9nEy2nboQMT3X) |
| Mast cells across mouse organs, Seurat with three assays (Zenodo 8071138) | R | 371 | 20 MB | 20 MB, once | [Open](https://app.cellucid.com/?data=gdrive:1A3UVhxjBjUJfD5hWRp5K1yAQo4Vk0RVc) |

A 10x Cell Ranger `.h5` on Drive ([this one](https://app.cellucid.com/?data=gdrive:1SLdms6shM74UV1leT2dsD--Qqf6X_rW5)) opens, as it does from any host,
to an empty view: it holds counts and no embedding. The view says that the
`outs/` folder beside it holds Cell Ranger's projections, and **Make a UMAP**
computes an embedding in the browser
({doc}`../h_analysis/16_tutorial_counts_to_clusters`).

Files their authors share on Google Drive, from the tutorials and
repositories that link them:

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| RegVelo tutorial: zebrafish neural crest, preprocessed (theislab/regvelo) | Python | 697 | 42 MB | 0.9 MB | [Open](https://app.cellucid.com/?data=gdrive:1Nzq1F6dGw-nR9lhRLfZdHOG7dcYq7P0i) |
| ClusterMap: STARmap mouse placenta (wanglab-broad/ClusterMap) | Python | 7,224 | 104 MB | 1.0 MB | [Open](https://app.cellucid.com/?data=gdrive:1DDCowUuZ7PPFUSZsjvSqntWkYJMjf1Na) |
| RegVelo: Perturb-seq, with PHATE and t-SNE (theislab/regvelo) | Python | 12,393 | 379 MB | 3 MB | [Open](https://app.cellucid.com/?data=gdrive:1CKADDykadX0CLjYGPgc3YXA-AGRSaA1k) |
| COSG tutorial: SEA-AD middle temporal gyrus, 20,000-cell subsample (genecell/COSG) | Python | 20,000 | 1.7 GB | 8 MB | [Open](https://app.cellucid.com/?data=gdrive:1nH-CRaTQFxJ5pAVpy8_hUQn1nrIcakq2) |
| CyteType example: Human Lung Cell Atlas core, downsampled (NygenAnalytics/CyteTypeR) | Python | 27,887 | 245 MB | 5 MB | [Open](https://app.cellucid.com/?data=gdrive:13O0dyUnwJKLPm8fncRt597S5hs2COsxx) |
| Developing human lung (He et al.), its scVI/scANVI integration (theislab/sctram) | Python | 71,650 | 285 MB | 7 MB | [Open](https://app.cellucid.com/?data=gdrive:1Yhd-Nt5kGphZz1bYItJSRSAm-JVxm34J) |
| scHolography: human skin Visium at low resolution, a Seurat object (YiLab-SC/scHolography) | R | 659 | 12 MB | 12 MB, once | [Open](https://app.cellucid.com/?data=gdrive:1aF0zv5uEHu-42BJQWXtkLy7qrf9ELfq9) |

Any of the link forms Drive gives works the same way: the **Share** link
(`drive.google.com/file/d/<id>/view?usp=sharing`), `open?id=`, the
`uc?id=…&export=download` links that `gdown` uses (also under `/u/0/`),
`docs.google.com/uc?id=` and `drive.usercontent.google.com/download?id=`.

### OneDrive

OneDrive and SharePoint send no file without a Microsoft sign-in, not even one
shared with "Anyone with the link": Microsoft Graph and the OneDrive API
answer such a request for a share link with HTTP 401. A
OneDrive link therefore opens after **Sign in with Microsoft**
({doc}`16_private_drive_onedrive`), with any personal Microsoft account, and
is then read in place from Microsoft's download address, with plain range
requests that need no sign-in of their own. The same kit, shared from a
personal OneDrive with "Anyone with the link" (read with a personal account):

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Healthy human liver: lymphocytes (CELLxGENE) | Python | 2,346 | 15 MB | 3 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQABK1r8aMTnTa67w5AFZOXNAfiIHx3QvSPmnViA_x9vfhk) (Microsoft sign-in needed) |
| Foveal and parafoveal retina (CELLxGENE) | Python | 34,323 | 264 MB | 5 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQBJiL1OCpqBRpC9Ug346BYlAT_1bXWFDRKXWMnwsqaoOU0) (Microsoft sign-in needed) |
| Pancreas endocrinogenesis, Cellucid-ready Zarr ZIP |  | 3,696 | 3.8 MB | 0.3 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQCvOqEz5Nm8SJ5aMbRRicVuATbYzopTeG1Q8WRuZBC0Sxw) (Microsoft sign-in needed) |
| Pancreas endocrinogenesis, Loom | Python | 3,696 | 5.9 MB | 1.5 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQB83DYmO8VfR53u9on1M6KrAeNbQF9uHDun_0IJZJB8sys) (Microsoft sign-in needed) |
| Synthetic CITE-seq, MuData (`rna`, `prot`) | Python | 60 | 0.1 MB | 0.1 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQCuSSGLF9jVRKAXzNh7YO0wAbgx7nWyYrdVI585JwBmrAs) (Microsoft sign-in needed) |
| Pancreas endocrinogenesis, Seurat v5 `.rds` | R | 3,696 | 9.8 MB | 9.8 MB, once | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQBifyr0Gm5eTZjx_Zyfh34CAUSaMW68VGPj-o_YTzmsMhg) (Microsoft sign-in needed) |
| Pancreas endocrinogenesis, Seurat v5 `.RData` | R | 3,696 | 9.8 MB | 9.8 MB, once | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQAizMaHYAdxRojZpIlItUejAf5N3Qcv9rY6GTqPbK1ZWJ0) (Microsoft sign-in needed) |
| Pancreas endocrinogenesis, SingleCellExperiment `.rds` | R | 3,696 | 5.4 MB | 5.4 MB, once | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQDYps4oi-SqQp3FXeAodLdjAcdFfTlmEuHRFwbHdtbb4kw) (Microsoft sign-in needed) |
| Mast cells across mouse organs, Seurat with three assays (Zenodo 8071138) | R | 371 | 20 MB | 20 MB, once | [Open](https://app.cellucid.com/?data=https%3A%2F%2F1drv.ms%2Fu%2Fc%2F479799233e1614b2%2FIQDSAf3ha2nmT7bM51LKKpXDAeRit-YJFLvG8_36ytt_x9I) (Microsoft sign-in needed) |

### Hugging Face

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Kang et al. IFN-β PBMC counts | Python | 8,000 | 38 MB | 0.9 MB | [Open](https://app.cellucid.com/?data=hf:Nikita1113/tb-science-scrna-kang-ifnb) |
| PBMC, preprocessed | Python | 17,041 | 431 MB | 1.3 MB | [Open](https://app.cellucid.com/?data=hf:datavil/pbmc3k) |

### GEO

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| GSE350831: Flex pilot, annotated | Python | 21,751 | 868 MB | 1.9 MB | [Open](https://app.cellucid.com/?data=geo:GSE350831/GSE350831_Flex_pilot_paper_annotated_bbknn.h5ad) |
| GSE327505: Saber et al. 2026, processed | Python | 25,651 | 2.1 GB | 1.6 MB | [Open](https://app.cellucid.com/?data=geo:GSE327505) |
| GSE328433: annotated scRNA-seq, 15 h APF; converted from Seurat by SeuratDisk | Python | 12,187 | 537 MB | 1.2 MB | [Open](https://app.cellucid.com/?data=geo:GSE328433) |
| GSE336826: zebrafish embryo at 12 hpf, a MatrixMarket sample with its UMAP and cluster tables |  | 4,278 | 161 MB | 154 MB, once | [Open](https://app.cellucid.com/?data=geo:GSE336826/GSM9843410_12hpf_scRNA_matrix.mtx.gz) |

### Dropbox

Share links to files published with the [Spateo](https://spateo-release.readthedocs.io/)
package's sample data, and an older tutorial file.

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Spateo sample: mouse embryo seqFISH | Python | 17,694 | 29 MB | 1.0 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2Fwww.dropbox.com%2Fs%2Fcm3uw8czhz5hu30%2FseqFISH.h5ad%3Fdl%3D1) |
| Spateo sample: mouse brain, bin 60 | Python | 7,765 | 70 MB | 1.0 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2Fwww.dropbox.com%2Fs%2Fc5tu4drxda01m0u%2Fmousebrain_bin60.h5ad%3Fdl%3D1) |
| Human pancreas, a tutorial file written by anndata 0.6 (compound `obs` and `obsm`) | Python | 14,693 | 176 MB | 3.6 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2Fwww.dropbox.com%2Fs%2Fqj1jlm9w10wmt0u%2Fpancreas.h5ad%3Fdl%3D1) |

### GitHub

From [theislab/cellucid-demo-custom-datasets](https://github.com/theislab/cellucid-demo-custom-datasets),
one small dataset in every form a link opens, a multimodal one as a MuData and
as a Seurat object, a dataset catalog of five, and Cellucid's own sample
catalog.

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Synthetic cell-type islands, 2D, as a Zarr folder (read through its consolidated metadata) |  | 72 | folder | 17 KB | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/catalog/synthetic-cell-types-2d.zarr) |
| The same dataset as an `.h5ad` | Python | 72 | 274 KB | 267 KB | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/files/synthetic-cell-types-2d.h5ad) |
| The same dataset as a Zarr ZIP |  | 72 | 38 KB | 51 KB | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/files/synthetic-cell-types-2d.zarr.zip) |
| Synthetic CITE-seq, a MuData Zarr folder of two modalities (`rna`, `prot`) |  | 60 | folder | 27 KB | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/catalog/synthetic-citeseq.zarr) |
| The same cells as a Seurat object (assays `RNA`, `ADT`) | R | 60 | 8 KB | 7.8 KB, once | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/catalog/synthetic-citeseq-seurat.rds) |
| A catalog of the five (1D, 2D, 3D, the MuData and the Seurat object; the 1D and 3D ones with velocity on their own embedding), opens on the 2D one |  | 72 | folder | — | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-demo-custom-datasets/catalog) |
| Cellucid's own sample catalog, twelve datasets |  | 560,646 | folder | — | [Open](https://app.cellucid.com/?data=gh:theislab/cellucid-datasets/anndata) |

### Any web address

| Dataset | Tag | Cells | File | Opening reads |  |
|---|---|---|---|---|---|
| Cellucid's sample catalog, from its GitHub Pages folder |  | 560,646 | folder | — | [Open](https://app.cellucid.com/?data=https%3A%2F%2Ftheislab.github.io%2Fcellucid-datasets%2Fanndata%2F) |
| A CELLxGENE Census file, by its bucket address | Python | 2,346 | 15 MB | 1.3 MB | [Open](https://app.cellucid.com/?data=https%3A%2F%2Fcellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com%2Fcell-census%2F2025-11-10%2Fh5ads%2Fa49d9109-1d0c-4b36-8139-19aa9a83428c.h5ad) |

## Where the bytes come from

- **CELLxGENE.** CELLxGENE's own site and download links can only be read by
  CELLxGENE itself, so Cellucid reads the copy of each dataset that
  [CZ CELLxGENE Census](https://chanzuckerberg.github.io/cellxgene-census/)
  publishes in its public bucket, from the latest Census release. A dataset
  shows at the version in that release. The browser remembers the release it
  read last and looks for the file there while it reads the current release
  list, so a link usually opens one round trip sooner; when a newer release
  is out, the file is looked up again in it. The version of what is kept of
  it is the Census build it is read from, a folder that never changes, and
  the release list is read at every opening. A dataset published or updated after
  the release cannot be opened from a link: download its `.h5ad` from
  CELLxGENE and open the file with **Open… › File…** instead. CELLxGENE data
  is CC BY 4.0; the Dataset box names the source and links to it.
- **GEO.** The supplementary files of a series or a sample, read from NCBI's
  file host. A series' files are read from two listings fetched together: its
  supplementary folder and its `filelist.txt`, which names every file of the
  series' `_RAW.tar`. Each of those files is read from its sample's own
  folder, so a sample opens without the archive. Neither listing names a
  file's content, so the files a dataset opens are probed together, in one
  round trip, for their sizes and the dates that version them. While NCBI's
  file service fails, its folder listings may still answer, with no files
  or only some: before a listing is taken to mean a file is missing,
  NCBI is asked (the series' `filelist.txt`, else one byte of
  `geo/README.txt`), and a failing answer is said as NCBI failing on its
  side. A dataset is one file Cellucid opens (an
  `.h5ad`, a `.loom`, an R object, which GEO stores gzipped as `.rds.gz` and
  read once as it downloads) or a **MatrixMarket sample**: a matrix and the
  feature and barcode lists that share its prefix, such as
  `GSM5008737_RNA_3P-matrix.mtx.gz`, `GSM5008737_RNA_3P-features.tsv.gz` and
  `GSM5008737_RNA_3P-barcodes.tsv.gz` (`_genes.tsv.gz` in Cell Ranger 2's
  naming; `_gene`/`_cell` lists, and a matrix named by any last word, such
  as `GSE158055_covid19_counts.mtx.gz`; a sci-RNA-seq3 upload's
  `_gene_count.mtx.gz` or `.txt.gz` with its `_cell_annotate.csv.gz` and
  `_gene_annotate.csv.gz` tables, as GSE119945's 2.06 million cells). Lists under a shorter shared prefix serve every matrix below it
  (`GSE1_barcodes.tsv.gz` for `GSE1_RNA_matrix.mtx.gz` and
  `GSE1_ADT_matrix.mtx.gz`), and tables of the sample's cells with the same
  prefix are read with it for the embedding. Several matrices of the same cells
  and genes are one sample ({ref}`how they open <several-matrices-of-the-same-cells>`); a link
  that names another than the one it opens on opens that one alone. A series with several datasets
  names each one's link, so you can open one: a sample by its matrix,
  `geo:GSE164378/GSM5008742_HTO_5P-matrix.mtx.gz`. Most GEO count matrices
  have no embedding: such a sample opens with every cell, field and gene and
  the words **No map yet · Make a UMAP**
  ({doc}`../h_analysis/14_compute_methods`).
  An `.rds.gz` that holds a single-cell object or a matrix opens
  ({ref}`a-matrix-alone`); one that holds a data frame of counts is refused
  from its first bytes too. Two kinds of file are refused by name, before any byte is read,
  each with the steps that make it open:
  - **A matrix stored as text**, every gene of every cell written out
    (GSE131907's `…_raw_UMI_matrix.txt.gz`). No part of it can be read
    without reading all of it. Download it and read it in Python with
    `adata = sc.read_text(path)` (`sc.read_csv` for a `.csv`; take
    `adata.T` when its rows are genes), or in R with
    `counts <- as.matrix(data.table::fread(path), rownames = 1)` and
    `Seurat::CreateSeuratObject(counts)`. Compute an embedding, save it with
    `cellucid.prepare(path, format="h5ad", data=adata, dataset_id="my-data", dataset_name="My data")` or
    `cellucid::cellucid_prepare(path, data = obj, dataset_id = "my-data", dataset_name = "My data")`, and open the file it
    writes.
  - **An archive** (`.tar`, `.tar.gz`, `.zip`) other than a series'
    `_RAW.tar`, whose files GEO keeps in each sample's own folder. Download
    and unpack it, then open the folder it holds with **Open… › Folder…**.
- **Zenodo.** The record's file API, which allows other sites to read files;
  the website's own download links do not. Zenodo limits anonymous requests
  per minute, so the record listing supplies each file's size and checksum
  and no request is spent probing.
- **Figshare.** The item from Figshare's API, which names each file's size,
  checksum and license; each file from Amazon S3, through the signed link
  Figshare's file host (`ndownloader.figshare.com`) redirects to, which works
  for ten seconds. The page asks the file host for that link, because the file
  host's bot check refuses requests from a browser's background reader in some
  browsers, and the reader reads S3 with it; when its ten seconds are over, one
  one-byte request gets the next. A published version never changes.
- **Google Drive.** Google's Drive API: the only Google address that lets
  another site read a file's bytes (its download pages refuse cross-site
  reads). A public file is read with Cellucid's public API key, a private one,
  or any file you granted to Cellucid in Google's picker, with your sign-in.
  Its first bytes are asked for together with its details, so it opens one
  round trip after the paste. When Google holds back downloads without a
  sign-in from your network address, Cellucid tells it in about eight seconds
  (the time Google takes to answer) and asks you to sign in; a read held back
  after the file opened is told in about nine.
- **OneDrive and SharePoint.** Microsoft Graph names the file and a short-lived
  download address, which is read with plain range requests; when it expires,
  Graph is asked for a new one, once for all the reads waiting on it.
- **Hugging Face.** The Hub's file addresses, which redirect to a CDN that
  allows range reads. Only the path the link names is asked of the Hub (with
  the commit that last wrote it), never the repository's whole listing,
  which for a large repository is megabytes (6.9 MB and 4.6 s for one,
  measured; a few hundred bytes and one round trip now). The link is pinned
  to that commit when it opens, so the files cannot change under an open
  dataset.
- **GitHub.** A single file is read at the commit that last wrote it on
  its branch, which GitHub's API names at every opening (one request, before
  the file's own; GitHub allows a browser without a sign-in 60 an hour, and
  does not count one it answers unchanged). Its bytes at that commit never
  change, and the commit, or a Git LFS object's hash, is its version. When
  the API does not answer (the hourly limit is reached), the file is read at
  its branch with no version, and nothing kept of it is used. A link that
  names a commit (`owner/repo@<commit>/path`) asks the API nothing. A folder
  link whose folder holds no `datasets.json` asks the API once more, for the
  branch's list of files, and the refusal names the folders below it that
  hold a `datasets.json` and the Zarr stores outside them, each as a link
  that opens.
- **Dropbox.** The share link's content host (`dl.dropboxusercontent.com`),
  which serves range reads but states no version a page can read (no
  `Last-Modified`, and its `ETag` is not exposed to other sites): nothing of
  a Dropbox file is kept for a later visit, which reads what it needs again
  (measured: a 185 MB file's revisit read its 1 MB opening and its genes
  again). Within a tab, what was read stays in memory.
- **GitHub and any web address.** The host itself. It must allow other sites
  to read its files (CORS). A single file is read in place when the host
  answers range requests; a host that only sends whole files has its file
  downloaded once into memory, with its progress shown, and then opened.
- **Hosts that limit requests.** Zenodo answers 133 requests a minute from
  one address, every range read counted; GitHub's API 60 an hour without a
  sign-in; Hugging Face 500 API requests and 3,000 file resolutions per five
  minutes. Where a host says how many requests it has left and when they
  refill, Cellucid paces its requests by it, and waits for the refill
  instead of failing: a long read of a large file from Zenodo goes on after
  the minute resets. The opening says **Waiting for the host** and a
  card **Waiting**, with when the next requests go (on a card behind its
  **(i)**); nothing is wrong, and **Cancel** stops it. While this computer has
  no network both say **Waiting: offline**, and go on when it is back. A host may block a network well within what its headers allow
  (Zenodo showed this machine an "unusual traffic" page after about 550
  range reads in a few minutes; CELLxGENE's S3 after about a gigabyte in a
  quarter of an hour): after such a block, Cellucid sends
  that host at most half the requests of the minute that met it, and halves
  that spacing again each time the host answers six requests in a row, down
  to none. While requests are spaced, the opening's progress and the Dataset
  box say so (*Requests spaced 1.2 s apart*), with **Forget** beside it. A
  host that fails for a moment looks the same as one that blocks, so one
  block spaces the requests of that visit only; the spacing is remembered
  for later visits only when the block comes back or the host states a
  limit, and each later visit starts at it and relaxes it the same way
  (**Session › Stored › Manage…** lists each remembered spacing with its own
  **Forget**). A read the block meets part way (a graph's edges, genes
  for all cells) waits it out instead of failing: it says that the host
  stopped answering, asks again after a second, doubling up to a minute,
  keeps what it read, and goes on at the slower pace once the host answers;
  **Cancel** stops it.

## What to expect

- **While it opens** you see what is happening from the first moment: over
  the empty viewer when nothing is shown yet, or as a notification while
  another dataset stays on screen. It names the link, the step under way
  (*Finding the file on NCBI GEO…*, *Reading the file's structure…*,
  *Reading embedding X_umap…*), how much has arrived, how fast, and how long
  is left when that can be told. A request that failed for a moment and is
  made again shows as *Retrying…* with why. **Cancel** stops it where it is;
  the dataset on screen stays. How it ended (opened, and how long it took; or
  what failed) is kept in the notification center.
- **Opening it again** (after **Disconnect**, or when a session reopens its
  dataset) asks the provider and the host again, as the first opening did:
  a link opens the version its source holds now, and only what this
  browser kept of that version is used. When no answer comes, it opens from
  what this browser keeps, and says so ([below](#open-link-with-no-network)).
- **Opening** reads the file's structure, its cell metadata, its gene names
  and the default embedding, nothing else. On a typical connection this takes
  a few seconds for a small file and up to about half a minute for a large
  atlas whose metadata is spread out. Reads are 16 KiB pages that grow into
  longer requests when a pass goes forward.
- **A host that compresses a file for transfer** (`Content-Encoding`: NCBI
  does so for GEO's `.rds` files) leaves no part of it readable on its own.
  Cellucid notices, downloads the whole file once, and says so in the
  notification.
- **A compressed copy** (`.h5ad.gz`, `.loom.gz`, `.h5.gz`, `.h5mu.gz`, as GEO
  ships many `.h5ad` files) has no index a part could be found by, so it is
  read whole once, from its start: decompressed as it arrives (on a worker of
  its own, at the speed of the download; a dropped connection goes on from
  where it stopped, never from the start), into this browser's storage, and
  then read in parts from there like the file it copies. Its first view comes
  once it has arrived (an `.h5ad` keeps its embedding after its matrix, so no
  earlier picture is possible); opening it again later asks only its version
  and reads nothing more. When the host also has the uncompressed file, that
  one opens instead, read in parts. A copy picked from this computer
  (**Open… › File…**) is decompressed into this browser's storage the same
  way, once. `cellucid serve` and `cellucid_serve()` refuse a compressed copy
  with how to decompress it: a served file is read in parts.
- **The first gene** of an `.h5ad` whose matrix is stored by cell (CSR, the
  usual layout) needs the matrix's index read once, because one gene's values
  are spread over all of it. Over a typical internet connection that happens
  when you first show a gene, never when the file opens; from a host that
  delivers bytes as fast as a disk (the browser measures the link while
  opening), it starts in the background as soon as the file opens. Later
  genes are immediate. A file stored by gene (CSC) reads one gene at a time.
- **A file with no embedding** (`obsm` empty, as many GEO files are) opens
  to an empty view, with what `obsm` holds; **Make a UMAP** computes an
  embedding in the browser ({doc}`../h_analysis/14_compute_methods`). A file
  without a UMAP but with another embedding opens on a best guess
  ({doc}`13_data_mapping`).
- **A session** saved while linked data is open records the link in its public
  form, so loading the session opens the same data again. A key the link
  carries to grant access (a Dropbox `rlkey`, a signature, a token) is never in
  the session file ({ref}`link-access-keys`): with a session of such a link,
  open the link itself first (it is still in the address bar of the tab it was
  opened in), then load the session, which then applies to the dataset that is
  open.

```{figure} ../../../_static/screenshots/data_loading/opening-failed.png
:alt: The panel over the empty viewer after a linked file could not be opened: "The data could not be opened", one sentence saying why (the file was not found at its host, HTTP 404) and what to do, a folded Details, and the buttons Open without this link, focused, and Try again.
:width: 856px

A link given in the page's address (`?data=`) that cannot be opened, here a
file the host does not have: with nothing else to show, the reason stays over
the empty viewer, the error under **Details**, with **Open without this link**
(the app without that address) and **Try again**.
```

## How much has been read

While linked data is open, the **Dataset** box says where it is read from
(its format and host) and how much has been read so far, against the file's
size when the host states it, for example "12 MB of 828 MB read in 90
requests": only the parts the views need are read; the line reads
"Reading…" while bytes are arriving. **Details** in the same box lists the file, its size when the host
states it, and the rest of what the dataset holds. Each read is also written to
the browser console as `[cellucid:transfer]`. A request that fails for a moment
and is made again is said once, in a notification that closes when bytes
arrive again.

Linked data is read in place: what was read stays in memory and is released
when the dataset closes. What is saved to this browser's storage is the gene
index of a matrix stored cell by cell (most atlases), built from the open
cells and kept so the same cells show genes at once next time
({doc}`21_subsampled_loading`). A file that cannot be read in parts (an R object, a MatrixMarket sample) and any file on a host that
sends whole files are the exceptions: read once into this browser's
storage (a MatrixMarket sample's matrix only for the cells genes are read
for) and kept there for next time, until you remove it under **Session ›
Stored › Manage…** ({ref}`stored-in-this-browser`). Nothing is saved to your
Downloads folder unless you export a file.

```{figure} ../../../_static/screenshots/data_loading/dataset-box-details.png
:alt: The Dataset box after an .h5ad file was opened from a web address: its name, the cells and genes line, "h5ad file" and the host, how much has been read in how many requests, and Details open, listing File, Format, Size, Read, Cells, Genes, Obs fields, Embeddings and the rest.
:width: 488px

An `.h5ad` read in place from a web address: the Dataset box says how much has
been read in how many requests, and **Details** says how it is read and what
the dataset holds.
```

(open-link-with-no-network)=
## With no network, or a host that does not answer

A dataset you opened from a link before opens again when nothing can be asked
of its host: with no network, when the host gives no answer for 3 seconds, or
when a network's sign-in page answers in its place. That holds however the link
is opened: the bar, the page's address, **My datasets**, a session, or a sample
of the list. It opens as this browser keeps it, and the Dataset box says so in
one line, *Not checked against zenodo.org* (*Kept copy, not checked* where the
sidebar is too narrow for the host's name); its **(i)** says why, and when the
host was last asked.

- **What is there** is what earlier visits read: the embedding, the metadata,
  the genes you looked at, and what was computed. A small file is usually held
  whole. A gene that was never read says, when you choose it, *This browser
  holds only part of atlas.h5ad, and this computer is offline.*, and what is on
  screen stays. Where too little is held even to open it, the opening says the
  same, or that this browser *holds no copy of* it where nothing is. On a slow
  disk the opening takes as long as the browser's storage does, since nothing
  else has the file, or until the network is back; **Cancel** ends it.
- **When the network is back** the host is asked by itself, and **Check** asks it
  at once. A host that stays silent for 3 seconds is said not to answer, and
  **Check** can be pressed again; Cellucid goes on asking meanwhile, and takes the
  answer when it comes. The same version: the line goes, and everything reads as always.
- **Another version by then** is said once: *Changed at zenodo.org*, with **Open
  new version**. Nothing changes under you: the view, its results and what you
  save stay of the version you opened, and no part of the new one is mixed into
  it. The new version opens when you choose it; what this browser kept of the
  earlier one is removed then, as with any changed file.
- **An answer is an answer.** A host that says the file is private, gone or that
  it fails (HTTP 401, 403, 404, 5xx) opens nothing from the copy; the message is
  the one below.
- **A private Google Drive or OneDrive file** opens this way only under the
  sign-in it was read with: never after a sign-out, once that sign-in has
  expired, or under another one.
- **Not kept for this:** a file whose host names no version (Dropbox), a Zarr
  folder on a plain web host, a file this browser removed to make room, and
  anything in a private window once it is closed. `cellucid serve` on this
  computer needs no network.

What is kept, and how to remove it: {ref}`stored-in-this-browser`.

(open-from-link-refused)=
## Why a link can be refused

```{figure} ../../../_static/screenshots/data_loading/fail-data-link-unrecognised.png
:alt: A Cellucid notification reading "Cellucid does not recognize "not a link"", followed by the kinds of link it opens.
:width: 760px

Text Cellucid does not recognize is refused before anything is requested,
with the kinds of link it opens.
```

| Message | Cause | What to do |
|---|---|---|
| Cellucid does not recognize … | The text is not a link or id it knows | Paste one of the forms in the table above |
| … is a file on a computer, not a web address … | A path (`/Users/…`, `C:\…`, `~/…`) or a `file:` address | Open it with **Open… › File…**, or drop it on the page |
| A web page cannot read ftp:// addresses … | An `ftp://` (or other non-web) address; GEO's FTP address is read at its HTTPS one | Paste the file's `https://` address, or download it and open it with **Open… › File…** |
| `<host>` does not let other websites read its files, so this site cannot read … | The host answers, but without the headers (CORS) that let another website read what it sends | Download the file and open it with **Open… › File…**, or use a host that allows it. A 10x `.h5` is answered the same way: downloaded, it opens from this computer like any file |
| `<host>` does not let other websites read `<file>`, though it lets them read other files of its … | The host sends CORS headers for some of its files (a folder, an API) and not for this one | As above: download it, or ask its owner to allow it for this file too |
| `<host>` does not let other websites read its files, so this site cannot read `<name>.zarr` … (Open… › Folder…) / … `datasets.json` … | The same for a Zarr store folder (download the folder and open it with **Open… › Folder…**) or a dataset catalog (ask its owner to allow it, or download a dataset it lists) | As the message says |
| `<host>` started sending `<file>` and stopped (no more bytes for …), also when asked again … / gave no answer for `<file>` … | The host (or the connection to it) stalls: it answered and stopped sending, or never answered, within the read's patience, each time it was asked again (about 100 s in all) | **Try again** later |
| `<host>` could not be reached … | The address is mistyped, this computer is offline, or a network in between blocks the host | Check the address and the connection |
| `<host>` could not be reached or does not let other websites read it. Check the address. … | One of the two above, and this page cannot tell which: a Cellucid page that its host serves cross-origin isolated (a tab of such a host, or a notebook widget framing it) is refused the unread answer that tells a host that is there from one that is not | Check the address first; if it is right, the host refuses other websites: download the file and open it with **Open… › File…** (the message names the way on for that file) |
| `<host>` refused … (HTTP 403, forbidden): it is private or deleted, or the link has expired. This is the link's permissions … | The host asked for a sign-in (HTTP 401), or refused (403) before it ever answered this site | Ask the owner for a public link |
| `<provider>` (`<host>`) is refusing requests from this network for now (HTTP 403, forbidden) for …, which it gives everyone: a problem on `<provider>`'s side … | A host that answered this site refuses it now (often after many requests from one network), or a provider whose files are all public (NCBI GEO, the CELLxGENE Census) refuses one: an outage or a block, not the link's permissions | **Try again** later |
| `<provider>` (`<host>`) is not answering (HTTP 500, a server error) for …: a problem on `<provider>`'s side, not with the link or with Cellucid … / … is limiting requests from this network (HTTP 429, too many requests) …: `<provider>`'s own limit … Try again in 30 s, as `<provider>` asks | The host failed on its own side (any HTTP 5xx, or 408), or limits your network (429; the wait it names is said), after Cellucid asked again (NCBI's GEO file service failed so on 2026-10-31) | **Try again** later. To tell an outage, open the host's address in a tab: for GEO, `ftp.ncbi.nlm.nih.gov/geo/README.txt` ({ref}`troubleshooting-host-failing`) |
| … was not found at `<provider>` (`<host>`) (HTTP 404, not found): the link or record does not exist, or it moved … | Nothing is published at that address (HTTP 404 or 410) | Check the link, or ask its owner whether it moved |
| This computer is offline, so … cannot be read from `<host>`: the connection on this side … | The browser reports no connection, and keeps no copy to open ({ref}`open-link-with-no-network`) | Connect, then **Try again** |
| This browser holds only part of … (or no copy of …), and this computer is offline / and `<host>` does not answer … | What you opened, or the gene you chose, was never read in this browser | Connect, then open or choose it again |
| This browser's storage gives no answer yet to what it holds of …, and this computer is offline / and `<host>` does not answer … | What you chose is not among what the open dataset has read, and the browser's storage does not say within five seconds what else it keeps | Choose it again in a moment, or connect; if it lasts, restart the browser |
| … This browser's storage gives no answer yet: a copy kept here can be looked for once it does … | The host gives no answer, or serves the file only whole, and the browser's storage has not said within five seconds whether it keeps a copy: the disk is busy, or the storage hangs | Open it again in a moment; if that lasts, restart the browser |
| Zenodo (zenodo.org) is not answering this site: no answer arrived … / `<host>` stopped answering this site, which it answered before … | No answer a web page may read came: this computer's connection dropped, the host is failing, or it refuses requests from your network for a while. Zenodo, and Google for Drive downloads, answer a network that sent them many requests with an "unusual traffic" page that a web page cannot read. Cellucid asks each request once more, then leaves the file (or the store folder: every object of a Zarr folder counts as one) alone for a second, doubling up to a minute, instead of asking for every part of it. A read of a file or folder that already answered this read's requests waits it out instead (what was read is kept) | Try again later, or let a long read wait; from another network it may open at once |
| … is not in the Census release … | The CELLxGENE dataset is newer than the Census copy | Download it from CELLxGENE and open the file |
| A CELLxGENE collection holds several datasets … | You pasted a collection link | Open the collection, choose a dataset, paste its **Explore** link |
| GEO … has `GSM…_matrix.mtx.gz`, but no `GSM…_barcodes.tsv.gz` for it … | The sample's feature or barcode list is missing from GEO, or under another name | Download the files from the GEO page, put the three side by side, and open the folder with **Open… › Folder…** |
| GEO … has `GSM…_features.tsv.gz` and `GSM…_genes.tsv.gz` for … | Two feature lists share the matrix's prefix; which names its rows cannot be told from the names | Download the matrix, its barcodes and the list you mean into a folder of their own and open it with **Open… › Folder…** |
| … is not a dataset Cellucid opens on its own | The link names a sample's feature or barcode list | Open the sample by its matrix (the message names the link) |
| This is a private Figshare link (figshare.com/s/…) … | Figshare offers no way for a browser to read a private link | Publish the item, or download the file and open it with **Open… › File…** |
| Figshare's file host refused this browser with a bot check … | Figshare's file host answered with an AWS WAF challenge instead of the file; a page cannot answer it for another site (seen with automated, headless browsers) | Try again in a minute or in another browser, or download the file from Figshare and open it with **Open… › File…** |
| This is a Figshare file download link … | A bare `ndownloader` link does not name the file's size and name | Paste the item's page or DOI |
| The DOI … names a record on …, which is not a Figshare item | A DOI of another repository | Paste a Zenodo or Figshare DOI, or a link to the file |
| This link is a Google Drive folder / a OneDrive folder … | Cellucid opens single files from Drive and OneDrive | Share the file itself (an `.h5ad`, a `.zarr.zip`, or another file Cellucid reads; {doc}`16_private_drive_onedrive`) |
| This is the address of a OneDrive page, not a link to a file … | You pasted the address of OneDrive's file list, or of a file open in OneDrive | In OneDrive, select the file, **Share**, **Copy link**, and paste that link |
| Google Drive sends this file only with a Google sign-in for now / Google Drive is not sending this file to this browser without a Google sign-in for now … | Google holds back downloads without a sign-in from a network that made many of them, for a while | **Sign in to Google** and **Select** the file in the picker, or open it again later ({doc}`16_private_drive_onedrive`) |
| This file is private on Google Drive, or the link is wrong … not configured on this site yet | A private Drive file on a site where Google sign-in is not set up (a copy of the app hosted elsewhere) | Open the link on app.cellucid.com, or download the file and open it with **Open… › File…** |
| Google Drive is not configured on this site yet / Signing in to Google (Microsoft) is not configured on this site yet | The site has no Google or Microsoft registration: a copy of the app hosted elsewhere | Open the link on app.cellucid.com, or download the file and open it with **Open… › File…** |
| Google Drive works on a local Cellucid server only on its default port, 8765 … / in a notebook viewer only on port 8765 … / on app.cellucid.com, not on … | Google answers only registered addresses, port included, for public and private files | Start `cellucid serve` without `--port`; for a browser-tab viewer from Python (`AnnDataViewer`, which the message calls a notebook viewer), stop the server holding 8765 (an earlier viewer, a `cellucid serve`) and open it again; or use app.cellucid.com |
| Microsoft sign-in needs https:// … / cannot reach Cellucid inside another site's page … | A plain `http://` page on another computer, or a viewer embedded in another site | Open Cellucid in its own tab, such as app.cellucid.com |
| Your Google account cannot open this file / Your Microsoft account cannot open this file … | The file is not shared with the account you signed in with | Ask its owner to share it with that account |
| Your organization must approve Cellucid … | A work or school account opening a colleague's file, in an organization that lets only administrators grant `Files.Read.All` | Ask your administrator ({doc}`16_private_drive_onedrive`) |
| Google has limited downloads of this file for now … | Google's per-file download quota | Try later, or ask the owner to share a copy |
| … has 2 files Cellucid opens. Open one of them: … | A record, series or repository holds several openable files | Paste one of the links the message lists |
| … holds no datasets.json, so it is not a dataset catalog | A folder link that points at a web page or the wrong folder (a GitHub repository whose catalog is one folder down) | Link to the folder that holds `datasets.json`, to a Zarr store folder, or to one file. On GitHub the message names those below the link, the first three and the number of the others: "Below it, these open: owner/repo/catalog (a catalog), …" |
| … answers, but it is not a Cellucid server … | A server address (a port, or `localhost:8000/…` without `http://`) where a web host serves a folder, not `cellucid serve` | Type the address of the folder's `datasets.json`, or start the server with `cellucid serve` |
| Invalid datasets.json: the catalog must contain datasets, schema and may also contain default (missing: schema) | A `datasets.json` without `"schema"` | Its publisher writes `"schema": 2` beside `"datasets"` |
| This .h5ad file uses something the browser cannot read: … filter … | A compression filter the browser has no decoder for (bzip2, SZIP, N-bit, scale-offset, Blosc2) | Save it again with gzip: `adata.write_h5ad(new_path, compression="gzip")` |

Each refusal can be seen on real published data; paste one of these into the
**Link or server** bar:

- several openable files: `zenodo:15713160`
- newer than the Census release: `cellxgene:8f3cb9c4-38d5-4b9c-b309-bcccd76d0075`

(open-from-link-checking)=
## Checking the links on this page

`docs/_tooling/data-links/check.mjs` in the Python repository opens every
`https://app.cellucid.com/?data=…` link the documentation publishes, one at a
time in a real browser, and prints the dataset each one opened (name, cells,
what was read) or the message that refused it:

```sh
node docs/_tooling/data-links/check.mjs                              # against app.cellucid.com
node docs/_tooling/data-links/check.mjs --app http://127.0.0.1:4173  # against a local build
node docs/_tooling/data-links/check.mjs --link geo:GSE328433          # a candidate, before publishing it
```

## Related pages

- {doc}`16_private_drive_onedrive`: Google Drive, OneDrive, and sharing private data with a collaborator.
- {doc}`11_custom_dataset_repository`: publish your own datasets on GitHub.
- {doc}`03_browser_file_picker_tutorial`: open a file from your computer.
- {doc}`13_data_mapping`: choose which embeddings, genes and graph a file shows.
