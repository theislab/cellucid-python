# Share links, badges and embeds

**Audience:** anyone publishing a dataset for others to open  
**Time:** 3 minutes  
**What you'll learn:**
- Which datasets can be shared with a link
- How a link opens a session: your colors, filters, highlights and steps with the data
- How to put an "Open in Cellucid" badge in a README
- How to embed the viewer in a web page

---

## Which datasets can be shared

A shared link reopens the dataset for someone else, so it only exists when the
dataset lives somewhere they can reach:

| Where the dataset comes from | Shareable |
| --- | --- |
| A built-in sample dataset | Yes |
| A dataset opened from a link (GitHub, Zenodo, CELLxGENE, GEO, Figshare, Dropbox, a web address, …) | Yes; a Google Drive or OneDrive file opens for others only as far as its sharing allows (a private file after they sign in) |
| A link to a web address on this computer (`localhost`) | No |
| A Cellucid server on another machine (`cellucid serve` on a reachable host) | Yes |
| A Cellucid server on this computer (`localhost`) | No: only this computer can reach it |
| A file or folder opened from disk | No: it never leaves your browser |
| A Jupyter notebook session | No |

For a shareable dataset, a **Share…** button appears beside the **Dataset**
heading in the **Session** panel. It opens **Share this dataset** with three
snippets, each with a **Copy** button.

The snippets reopen the *dataset*. To share your camera, coloring, filters,
highlights, results and the steps that led to them as well, put a session file
where others can read it and give its address under **With a session**: the
snippets then open the dataset with your session on it
({ref}`a-link-that-opens-a-session`). Or send the file itself
({doc}`05_share_workflows_links_sessions_data_files`).

## Link

A plain link to the public site, for example
`https://www.cellucid.com/?data=gh:owner/repo/exports&dataset=atlas`. It points
at www.cellucid.com even when you are running your own copy of the app, and it
carries only the parameters that pick the dataset.

(a-link-that-opens-a-session)=
## A link that opens a session

`https://www.cellucid.com/?session=<address of a session file>` opens the
session with the dataset it was saved on. The address says only where the file
is; what you did is in the file, never in the link.

1. **Save the session**: **State › Session › Save…**. Read **What's inside**:
   whoever has the link can read all of it.
2. **Put the file where others can read it**: a GitHub repository, Zenodo,
   Hugging Face, your web space; any place the **Link or server** bar opens a
   file from ({doc}`../b_data_loading/14_open_from_link`).
3. **Share… › With a session**: paste its address. Cellucid reads the start of
   the file once, to see that it is there and was saved on the cells and genes
   shown, and writes the link, the badge and the embed with it.

You can also write such a link by hand:

| The link | What opens |
| --- | --- |
| `?session=gh:owner/repo/figure2.cellucid-session` | The session, on the dataset it says it was saved on |
| `?session=<address>&data=<address>` (or `source=` and `dataset=`, or `remote=`) | The same, on the data the link names: for a session saved on a file of your computer whose data are published since, or data that moved |
| `?session=<address>&annotations=owner/repo` | The session, with the community annotation of that repository |

A link names a session or the cells to open (`cells=`, `sample=`), not both:
the session says which cells it is of.

**What whoever follows the link sees**

- The page says which session it opens, on which dataset, and from where,
  before any of its data are read. The dataset then opens with the session on
  it, and a box under **Dataset** names the session and the host it came from.
- A session of **a file on somebody's computer** (or of a notebook) waits: the
  page asks for the reader's own copy of the data, chosen, dropped on the page
  or opened by its address, and shows the session on it. On other cells it
  says so, leaves the dataset open and offers **Replay its steps**.
- Results the file left out are computed when the reader presses **Compute**,
  with the time it takes said beside it. So are the first views a file without
  values needs, where they take long.
- **Your own work stays.** If you already worked on that dataset, the box says
  *Your work of 12 Dec is kept*, and **Continue** brings it back. The session
  is kept in your browser, as a history of yours, once you add to it; the page
  address then no longer names it, for it shows more than the file. The file
  itself never changes.

**What a session's link needs**

- **A host that lets other websites read the file.** GitHub, Zenodo and
  Hugging Face do. A host that does not is named, and the page offers to
  download the file, which then opens from your computer
  ({ref}`open-from-link-refused`).
- **A file this version reads.** Cellucid is not published with its paper yet,
  and until then the format of a session file may change: a link made before
  that may stop working at a later version. From that version on, every later
  one reads the sessions of all versions since.
- **Trust.** A link opens somebody else's file, with no more rights than one
  you open by hand ({ref}`a-session-behind-a-link`).

What the address carries to grant access (a key, a signature, a token) stays in
the address bar of whoever opened it: Share leaves it out and says so, as for
the data ({ref}`link-access-keys`).

An agent opens a session's address with `session_open`, and asks you first
about one you have not seen in this tab. In Python and R,
`viewer.load_session()` and `cellucid_load_session()` take an address as well
as a path.

## Open in Cellucid badge

Markdown for a README, a wiki page or an issue:

```markdown
[![Open in Cellucid](https://www.cellucid.com/assets/img/open-in-cellucid.svg)](https://www.cellucid.com/?data=gh:owner/repo/exports&dataset=atlas)
```

It renders as a small badge that opens the dataset in one click — the same
idea as an "Open in Colab" badge. Use it in the repository that hosts your
exports (see {doc}`../b_data_loading/11_custom_dataset_repository`).

## Embed in a web page

HTML for a lab website, a project page or a paper's supplementary site:

```html
<iframe src="https://www.cellucid.com/?data=gh:owner/repo/exports&dataset=atlas"
        title="Cellucid: atlas" width="100%" height="640"
        style="border: 0;" allow="fullscreen" loading="lazy"></iframe>
```

- **Size.** Full width and 640 px tall suits most pages. In a frame narrower
  than 720 px the viewer uses its phone layout: the menu covers the whole frame
  while it is open, and the plot has the frame to itself when it is closed.
- **Your visitors.** An embedded viewer sends no usage statistics about them and
  sets no cookie: Google Analytics runs only on www.cellucid.com in a tab of
  its own ({ref}`analytics`).
- **Requirements.** The visitor's browser needs WebGL2, as for the app itself.
  `loading="lazy"` keeps the viewer from loading until the frame scrolls into
  view, so a long page stays fast.
- **No start window.** An embedded viewer opens straight into the dataset and
  leaves the keyboard to your page until the reader clicks into the frame.
- **With a session.** An embed of a session's link opens the session as you
  saved it: a figure of your page the reader can turn, filter and ask. Nothing
  a reader does in the frame is kept in their browser, and the next visit
  starts from your file again.
