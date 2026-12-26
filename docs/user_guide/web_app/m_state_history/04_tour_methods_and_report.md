# Tour, pseudocode, script, methods and report

**Audience:** everyone; especially anyone presenting, teaching or writing up
**Time:** 10 minutes
**What you'll learn:**
- How to play your history back as a guided tour
- How to copy it as pseudocode or as a methods paragraph
- How to get it as a Python script that repeats it with scanpy
- How to print a report with every step, its parameters and pictures

All of them live in the **⋯** menu of the **State › History** header. Each uses
the steps of the branch shown, from the opening of the dataset to the step
shown. To use another branch, show it first, or use **Copy pseudocode**,
**Copy script** or **Save script (.py)** in that branch's own menu ({doc}`02_branches_histories_and_comparing`).

```{figure} ../../../_static/screenshots/state_history/history-menu.png
:alt: The History block with its ⋯ menu open: Play as a tour, Compare two steps…, Branch map…, Recently deleted…, Copy pseudocode, Copy script, Save script (.py), Copy methods, Print report…, Save AnnData with this state…, Replay a saved history…, Start another history…, Show the state at… and Clear history, keep the state….
:width: 496px

The **⋯** menu of **History**.
```

---

## Play as a tour

**⋯ › Play as a tour** plays the steps back one at a time, from the start, for
a talk or a class:

- a bar over the top of the view shows each step's sentence as a caption,
  the step's first note as a second line, the name of a group as a chapter
  title on the group's first step, who took the step when it was not you, and
  where you are (`3 / 12`);
- a camera step is flown to smoothly, from the camera before it; every other
  step is shown at once and held for a moment, longer when it has a note to
  read. While camera moves are not
  recorded ({ref}`history-settings`), the tour still flies to the camera each
  step kept;
- **Pause** holds the step on screen (press it again to play on),
  **Previous** and **Next** (or the arrow keys, or `PgUp` and `PgDn`, which a
  presenter's clicker sends) step by hand, and **Stop** (or `Escape`) ends the
  tour.

After the last step the bar says *End of the tour*, and Cellucid returns to the
step you were on. If you (or an agent) act during the tour, by a change, an
undo or a jump, the tour ends there and stays where you acted, so the new step
is yours to keep; a note or a bookmark added meanwhile lets it play on. While recording is paused with changes, the tour
first asks whether to keep them ({ref}`history-recording-paused`). A history
loaded from a file or made by a replay also offers **▶ Tour** in the line
above the graph.

With **reduce motion** turned on in your system settings, nothing flies: each
step is shown at once and held. Undo and redo are off while the tour plays.

An agent can play and stop the tour too (`history.tour.start`,
`history.tour.stop`; {doc}`../g_agents/index`).

For a scripted camera flight of your own, use the camera path
({doc}`../c_core_interactions/08_camera_path`).

---

## Copy pseudocode

**⋯ › Copy pseudocode** copies the steps as short lines, one per step, to
paste into a message, a notebook or a lab book. For example:

```text
# Cellucid 0.9.10 · Pancreatic endocrinogenesis
# History "History 1", branch "Main": 6 steps
color_by("cell_type")
# --- QC ---
hide_categories("cell_type", ["Ductal", "Ngn3 low EP"])
keep_cells("cell_type", "Beta", 500, seed=0)
# Bookmark: Beta cells only
# --- end of QC ---
reset_camera("View 1")
# Changes made with recording paused: Filters, Colors (values only)
color_by(gene="Ins1")  # Claude
```

- The first lines name the Cellucid version, the dataset, the history, the
  branch and the number of steps.
- It covers the branch shown, up to the step shown: steps you undid are left
  out, and the first lines then end `branch "Main" up to step 4: 4 steps`.
- Each step is the line it was recorded with. Steps name fields, categories
  and genes by name, never by position.
- A step taken by an agent or a notebook says so at the end (`# Claude`,
  `# Python`).
- The steps of a group sit between `# --- QC ---` and `# --- end of QC ---`.
  A bookmarked step is followed by `# Bookmark: <name>`. When steps were
  merged into one, the merged step keeps their bookmarks, each followed by
  `(on a step merged into this one)`.
- A step that no longer applies, a change made outside the history, and a
  step that holds only values are kept as `#` comments, so nothing is left out
  silently. A step that holds only values has no line of its own: the changes
  made while recording was paused, several steps merged into one, a fresh
  start after the history was cleared, or a state shared without its history.

The lines describe what was done; they are not a script to run. For one, use
**Copy script** (below). To repeat the work on another dataset, replay the history there ({doc}`06_sharing_and_replay`),
keep the session file (it reopens every step), or drive the viewer from
Python or R ({doc}`../../python_package/e_jupyter_hooks/06_python_to_frontend_commands`).

---

(history-script)=
## Copy script

**⋯ › Copy script** copies the steps as a Python script that repeats them on
your file with [scanpy](https://scanpy.readthedocs.io) and the packages made
for it; **Save script (.py)** downloads the same text as a file. It is meant
for a paper's supplement, for a reviewer, and for going on with the work in a
notebook.

What it opens with:

- the dataset, the history, the branch and the number of steps;
- the packages to install, in one `pip install` line: only those its steps use;
- **what it does not do**, by step number, and why. Nothing is left out
  silently;
- `FILE`, the path of your data; `SESSION`, the path of a session file, when a
  step needs one; and `REFERENCES`, the file of each reference you mapped cells
  onto. Set them before you run it. It reads `.h5ad`, `.zarr`, `.h5mu`, 10x's
  `.h5` and `.loom`. Data you opened from an R object or a matrix folder it
  names as the `.h5ad` to make of them first.

What the steps become:

| In the app | In the script |
|---|---|
| Cells hidden by a category, a range or an outlier flag | A condition on `obs`. One object, `whole`, holds all cells from the first step to the last; `adata` is the part of it shown, and what is computed on that part is written back to `whole` |
| A computation (QC metrics, doublets, PCA, neighbors, clusters, a layout, cell types, scores, …) | The call of the package that does it, with the options its run used, those left to Automatic as well, and the names Cellucid gave the results (`leiden_2`) |
| A field or a category renamed, merged or deleted | The same edit of the column in `obs` |
| A group you chose, hid or compared | By the name you see. A column your file holds as whole numbers or as yes and no (`batch` 1, 2, 10) is turned into text as the file is opened, and is text in `with_results.h5ad` too |
| **Marker genes** | `sc.tl.rank_genes_groups` |
| **Differential expression** across samples | The counts summed per sample, then limma's model by [pylimma](https://pypi.org/project/pylimma/) |
| **Enrichment** | [GSEApy](https://gseapy.readthedocs.io), on the same gene sets, and [decoupler](https://decoupler.readthedocs.io) for the activity of a network; of gene programs, on each gene's score in a program |
| **Composition** | propeller's model of the proportions, by pylimma |
| A gene of a library's set, network or model | Found by its name, its Ensembl id or an earlier name, as Cellucid finds it ({doc}`../h_analysis/14_compute_methods`) |
| A table of your own (gene sets, a network, ligand-receptor pairs, gene positions) | Read from the session file, which carries it unless you saved it with **Your files: Leave out** |

It ends with the cells shown at the last step in `adata`, and writes every cell
with every result as `with_results.h5ad`, and the tables of the analyses as CSV
files. The steps that only change what is shown (the camera, colors, a panel)
are counted at the top and have no lines.

**How close the numbers are.** A calculation with one answer gives Cellucid's
numbers to rounding: QC metrics, highly variable genes, PCA, marker genes, a
comparison across samples, composition. A method that searches at random or
approximately (doublets, the neighbors of 4,096 cells or more, Leiden, Harmony,
UMAP, the shuffles of an enrichment) gives what the package's own search finds: close, as with another
seed, and not the same cell by cell. The script says so in a comment at the
first use of each such method.

**What it cannot do** is named where the script opens and at the step
(`# Not here: …`):

- cells hidden one by one, a random sample of a category's cells, and cells
  hidden for their place in the plot. The later steps then run on more cells
  than they did in the app;
- the clusters and niches that a later step names by their numbers: you renamed
  cluster 3, hid it, or clustered it again. Another run gives that number to
  other cells, so the script goes on with Cellucid's, read from the session
  file;
- cells you highlighted, an array handed over by a notebook, and the results of
  a method whose reference is an R package: they are read from the session file
  too;
- a number of each cell that a package does not give, such as the batch mixing of
  each cell (scib gives its median): it is read from the session file where a
  later step reads it, and is not in `with_results.h5ad` otherwise;
- in a MuData, what was computed or tested on a second modality. The script
  holds the modality its genes were first read from, on the cells it measured,
  with the fields of all by the names the page shows (`rna:leiden`); what a
  method gave the cells from another one is read from the session file;
- a few options no package has, such as pooling small groups.

The session file is the one **Save…** writes with **Keep** on **History**
({doc}`../l_sessions_sharing/index`). Reading it needs the `cellucid` package,
which the script then lists among those to install.

While a dataset is set to **Agents see names and summaries only**, an agent that
asks for the script is not told the bounds of a range, which can be one cell's
value; your own copy holds them.

From elsewhere: `viewer.history_script()` in Python and
`cellucid_history_script()` in R ask the open viewer for it, and an agent reads
it (`history.script`) or saves it (`history_report`, as `script`). For a session
file and no open viewer, `session.script(data)` in Python opens the file in a
browser window that is not shown ({doc}`../../python_package/g_api_reference_coverage/api/sessions`).

---

## Copy methods paragraph

**⋯ › Copy methods** copies a paragraph written the way a methods section
is: past tense, in order, with the software, its version and the dataset. It
covers the branch shown, up to the step shown, so a step you undid is not told
as done. (An agent can write it as a `.txt` file: `history_report`, as
`methods`.) For example:

> Single-cell data were explored interactively in Cellucid (version 0.9.10) [Inecik, K. Cellucid, …]. The dataset “Pancreatic endocrinogenesis” (… cells and … genes; its citation) was opened in full. The following 4 steps were applied, in this order: (1) hid Ductal and Ngn3 low EP of cell_type; (2) kept 500 cells of Beta in cell_type; (3) computed neighbors of X_pca (15 neighbors) on the visible cells: … cells, recall 0.999 [citation]; (4) computed Leiden clusters at resolution 1 from the neighbors of X_pca on the visible cells: leiden, 9 clusters of … cells [citation]. Steps 3–4 were taken by an AI assistant (Claude, claude-sonnet-5-6) at the user's request. The random draws of steps 2–4 used the seed 0. 3 further steps only changed what is shown (the camera, colors, panels, display settings) and are not listed. 2 further steps were undone or set again by a later one and are not listed. The complete history, with every parameter, can be reopened from the accompanying Cellucid session file.

What it holds:

- the history's first note, its abstract, as the opening paragraph, when the
  history has one;
- how to cite Cellucid, and the dataset's name, size and citation when the
  dataset gives one;
- the cells opened: in full, or how many of how many, chosen how and with
  which seed ({doc}`../b_data_loading/21_subsampled_loading`);
- every step that changed the data, its labels, which cells are used or what
  was computed (fields and labels, filters, hidden cells, highlights, the data
  mapping, gene sets, analyses), numbered in order, a long run where it read its
  inputs ({ref}`history-long-runs`);
- for a computation, what its run did: what it read, by name (the neighbors
  of `X_pca_harmony`, a layer, the field its genes were selected by, the
  graph the clusters rest on), also when you left it to Automatic; every
  option you changed; and the settings a methods section
  states whether you changed them or not (the resolution of Leiden, the
  minimum distance of UMAP, the deviations of the QC flags, the expected
  doublet rate, a choice left to Automatic as the one it took, the total its
  values were normalized to) and what to cite for that
  run in brackets after it, the references apart by semicolons; for a step of
  Expression values, the total every value is scaled to (a median with its
  number and the cells it was taken over);
- for a run of an analysis, in brackets after its name, what it ran on and by
  what, as its result says: its groups with their cells or samples, the test,
  the correction for multiple testing and over how many genes, and the values
  it read; then what to cite for it: the papers of a test across samples (limma
  or edgeR, its expression filter, TMM; propeller and limma for Composition's
  linear model of the samples' shares) and of Enrichment's method and library
  file. A t test or a rank test cites nothing. A form left as it opened is said
  too, since what it ran with is in no other step; the step's details, and its
  line of pseudocode, name what the form had opened with (`opened`: the field it
  was grouped by);
- which steps an agent (with its model, when known) or a notebook took;
- a step that holds only values, said as what it is, with the parts of the
  state it changed: "changes made with recording paused (filters, colors)",
  "3 steps merged into one (highlights)", "a fresh start from the state
  reached before the history was cleared (…)" or "a shared state, received
  without its history (…)". A sentence says that only the state it reached
  was kept, not the operations;
- how many steps only changed what is shown (the camera, colors, an analysis
  opened, panels, display settings): counted, not listed;
- how many steps came to nothing, counted, not listed: a category hidden and
  shown again with nothing computed or kept in between, and of a filter set
  several times in a row all but the last;
- the seeds of the steps that drew random numbers (a sample of cells, a PCA, a
  clustering), each seed with its steps;
- how many steps no longer applied after a step was deleted: counted, left
  out.

When a step it lists is in a group, the text is split into sections. The first
paragraph says how many steps were applied and holds the counts; then each
group's steps follow under the group's name on a line of its own, and steps in
no group under **Before *group*** or **After *group***:

```text
Single-cell data were explored interactively in Cellucid (version 0.9.10). The dataset … was opened in full. The 4 steps applied are listed below, in order. The random draws of steps 3–4 used the seed 0. 3 further steps only changed what is shown … The complete history, with every parameter, can be reopened from the accompanying Cellucid session file.

Before QC
The following 1 step was applied: (1) renamed cell_type to cell type.

QC
The following 2 steps were applied, in this order: (2) hid Ductal and Ngn3 low EP of cell type; (3) kept 500 cells of Beta in cell type.

After QC
The following 1 step was applied: (4) computed neighbors of X_pca (15 neighbors) on the visible cells: … cells, recall 0.999. Step 4 was taken by an AI assistant (Claude, claude-sonnet-5-6) at the user's request.
```

Notes on single steps are not part of it; they are in the report. Read it
before you paste it: it says what was done, not why.

---

## Print report

**⋯ › Print report…** opens a dialog:

- **Pictures of the steps chosen** (on by default): a picture of the selected
  view after each step you tick. The bookmarked steps, the last step of each
  group and the step shown are ticked; tick others to show how the view
  changed. This browser remembers the switch for the next report.
- **Open report** makes the report in a new window, to read, print or save as
  PDF. Allow pop-ups for the site if the browser blocks it.

```{figure} ../../../_static/screenshots/state_history/print-report-dialog.png
:alt: The Print report dialog: the ticked checkbox Pictures of the steps chosen, the steps of the history with the newest ticked, and Open report.
:width: 960px

**Print report** with **Pictures of the steps chosen** on and the step shown ticked.
```

The report holds:

| Section | What is in it |
|---|---|
| Header | *History report*, the dataset, the Cellucid version and when the report was made |
| **Abstract** | The history's first note, when it has one |
| **Notes** | The history's other notes and the branch's notes, each with who wrote it and when |
| **Dataset** | Its name, identity, cells and genes, the cells open (when a subsample), its citation, the history, the branch, the number of steps, the Cellucid version |
| **Methods** | The methods text above, with its group headings |
| **Steps** | Every step, under its group's name (with the group's notes) when the branch has groups: its sentence, its bookmarks (those it kept from steps merged into it marked *merged*), who took it (everyone who acted, for changes made while recording was paused), when, its parameters, the parts of the state it changed, a flag when it no longer applies, was made outside the history or holds only values, its notes (those kept from steps merged into it say so), and its picture when one was chosen |
| **Pseudocode** | The pseudocode above |

Pictures are never stored in the history: each one is drawn when the report is
made, and only for the steps picked.

Each picture is made by showing that step, drawing the selected view the way
the figure export draws it ({doc}`../k_figure_export/index`), then returning
to the step you were on. Pictures take a moment per step; turn the switch off
for a report of the steps alone. Where the page cannot draw pictures, the
report opens without the dialog and says so.

**An agent asks for the report** with `history.report`. A browser opens a
new window only from a click, so an agent gets the same document as an
`.html` file downloaded to your computer (asked first: it writes a file), or
as its text, without pictures, to read itself
({doc}`../g_agents/03_permissions_and_what_agents_see`).

---

## What to keep with a paper

For a figure or an analysis you report:

1. A session file (**State › Session › Save…**, **History**): the branches
   you report, which reopen every step on the same dataset
   ({doc}`06_sharing_and_replay`).
2. The methods paragraph, edited into your methods section.
3. The printed report (as PDF) in your supplementary material or lab book.

---

## Next

- {doc}`01_the_history`: what a step is, undo and redo.
- {doc}`../l_sessions_sharing/05_share_workflows_links_sessions_data_files`: sharing with collaborators.
