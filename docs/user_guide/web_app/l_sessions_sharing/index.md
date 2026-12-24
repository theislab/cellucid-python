# Session Saving, Restoring, and Sharing

A Cellucid session file (`.cellucid-session`) holds the **history of the
dataset you are looking at**: every history, every step of each, the branches,
and the step that is shown. Loading it puts that history back, at the step it
showed, with every step still there to undo to. **Save…** chooses what it
holds: the histories and branches you tick, the current state
only, or the steps only (a plan to replay on another dataset). It is how you
keep your work outside this browser and how you send it to someone else.

This section is written for **mixed audiences**:

- **Wet lab / non-technical collaborators:** click-by-click "save my work and send it to someone".
- **Computational users:** exact semantics (what is saved, what is left out, and why a load is all or nothing).
- **Power users / demo builders:** the file format, starting views for a catalog, and strict dataset identity.

:::{important}
A session file **does not contain your dataset**.

**Save…** and **Open…** sit in the sidebar's **State** section, under
**Session**. {doc}`03_save_restore_ux` is the page to start with: every kind of
save, what it is for, where it lives, and how it opens again.
:::

:::{tip}
If you're here because "I loaded a session but it looks different", start with:
- {doc}`07_versioning_compatibility_and_dataset_identity` (exact identity and refusal rules)
- {doc}`10_troubleshooting_sessions` (symptom → diagnosis → fix)

The history itself (steps, undo, branches, histories, the copy kept in this
browser) has its own chapter: {doc}`../m_state_history/index`.
:::

---

## Fast path (choose your goal)

| You want to… | Do this | Why it's the right choice | Start here |
|---|---|---|---|
| Save your work, or open it again | **Save…** and **Open…** under **State › Session**; on the same computer, nothing: every step is kept | Each kind of save, side by side | {doc}`03_save_restore_ux` |
| Get your labels, highlights and results into your AnnData or Seurat object | **⋯ › Save AnnData with this state…** in **State › History**, or one call in Python or R | The three ways side by side, and what each writes | {doc}`14_bring_your_work_back` |
| Run the same steps on another dataset | Open the other dataset, then **Open… › Replay a session file here…** | Steps are applied again by name; what does not match is flagged, never dropped | {doc}`../m_state_history/06_sharing_and_replay` |
| Start a sample in its reviewed view | Choose the dataset from its catalog; the starting view the catalog names is put back by itself | The data is published first, then the view is integrity-verified | {doc}`04_official_sample_states` |
| Send someone your work | Send the `.cellucid-session` file, and the dataset file when it was opened from your computer | Sessions don't include data; a sample, link or server opens by itself | {doc}`05_share_workflows_links_sessions_data_files` |
| Let anyone open your work by a link | Put the session file online, then **Share… › With a session** | Whoever has the link can read all of the file; the data must be where they can reach it | {ref}`a-link-that-opens-a-session` |
| Collaborate on labels with many people | Use **Community annotation** (GitHub-backed) | Sessions are single-user files; annotation is multi-user | {doc}`../j_community_annotation/index` |

---

## What to read (recommended order)

1) {doc}`03_save_restore_ux` (every kind of save, and saving and opening step by step)
2) {doc}`01_session_mental_model` (what a session file is and how to reason about it)
3) {doc}`02_what_gets_saved_and_restored` (exact list of what is and is not saved)
4) {doc}`04_official_sample_states` (starting views a catalog names, put back by themselves)
5) {doc}`05_share_workflows_links_sessions_data_files` (how to share with humans)
6) {doc}`10_troubleshooting_sessions` (the big "why did this fail?" map)

7) {doc}`14_bring_your_work_back` (your labels and results in your AnnData or Seurat object)

From Python and R you can also read a session file's history, ask an open viewer
for its session, and load a file into it
({doc}`in Python <../../python_package/g_api_reference_coverage/api/sessions>`,
{doc}`in R <../../r_package/d_viewing_loading/06_hooks_selection_and_sessions>`).

---

## Interface reference

- **State › Session**: **Save…** (chooses what the file holds, then downloads
  the `.cellucid-session` file, or keeps the history in this browser under a
  name; {doc}`../m_state_history/06_sharing_and_replay`)
  and **Open…** (every history this browser keeps, **Open a session file…**
  and **Replay a session file here…**; see
  {doc}`../m_state_history/03_saved_states_and_autosave`).
- **State › History**: the steps a session file holds, as a graph with its
  branches and histories, shown and changed in place
  ({doc}`../m_state_history/01_the_history`,
  {doc}`../m_state_history/02_branches_histories_and_comparing`).
- **Session** (the panel above **State**): **Open data**, **Subsampling**
  (**Cells to open**, **Genes read for**) and **Data mapping**. A change of the
  cells to open or of the data mapping is a step of the history, so a session
  file keeps it; opening a dataset is not a step.

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-01-session-controls.png
:alt: The State section with the Pancreatic endocrinogenesis sample open: Session with Share… and Load…, and the History with the recording switch, the branch shown and the graph of the steps taken so far, the step shown marked.
:width: 540px

The **State** section holds the session's **Save…** and **Open…** above the
history they write and read.
```

```{figure} ../../../_static/screenshots/data_loading/data-loading-session-panel.png
:alt: The Session panel with the Pancreatic endocrinogenesis sample loaded: the Dataset box with its name, cells and genes, format and host, description and a collapsed Details; Open data with the Sample dataset dropdown, My datasets naming the open sample, the Open… button and the Link or server bar; the Stored line; and the collapsed Subsampling and Data mapping sections.
:width: 532px

The **Session** panel gathers every way a dataset comes in under **Open data**,
with **Subsampling** and **Data mapping** below it. A session is loaded onto
the dataset opened here.
```

```{toctree}
:maxdepth: 1
:hidden:
:glob:

[0-9]*
```
