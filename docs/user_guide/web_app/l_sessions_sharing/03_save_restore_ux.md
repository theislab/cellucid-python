# Save your work and open it again

**Audience:** everyone (wet lab + computational)  
**Time:** 10 minutes  
**What you'll learn:**
- Which kind of save you need, and where each one keeps your work
- How to save your work to a file, and how to open it again
- How to pick up where you left off without a file
- How to check that everything came back

**Prerequisites:**
- A dataset open in the web app

---

(which-save)=
## Which save do I need?

Every step you take is kept in this browser as you make it, so you can close
the tab and come back tomorrow without saving anything. You save yourself to
keep a version under a name, to take your work to another computer, or to give
it to someone.

| You want to… | Use | Where it lives | How it opens again |
|---|---|---|---|
| Come back to your work in this browser | Nothing: every step is kept (**Autosave in this browser**, on by default) | This browser, until you delete it or clear the site's data | Open the dataset again and press **Continue**, or **State › Session › Open…** |
| Keep a version under a name | **State › Session › Save…**, then **This browser** | This browser, as above | **Open…** lists it under its name |
| Send your work to someone, take it to another computer, or file it with a paper | **Save…**, then **A file** | A `.cellucid-session` file in your downloads | **Open… › Open a session file…**, on the same dataset |
| Show what you see, without how you got there | **Save…**, with **Keep** on **Current state** | A file or this browser, as you choose | The same way; it opens as one step |
| Run the same steps on another sample | **Save…**, with **Keep** on **Steps only** | A file or this browser, as you choose | Open the other sample, then **Open…** and replay it ({ref}`history-replay-another-dataset`) |
| Set what a dataset of your own catalog opens on | **Save…**, with **Keep** on **Starting view** | A file, beside your `datasets.json` | By itself, for whoever opens the dataset from the catalog ({ref}`own-catalog-starting-view`) |
| Go on in Python, R or scanpy with your labels, highlights and clusters in the data | **⋯ › Save AnnData with this state…**, in the **History** header | A new `.zarr.zip` file, or the Zarr folder the dataset was opened from | Any AnnData tool reads it; Cellucid opens it like any dataset ({ref}`history-save-anndata`) |
| Move your list of datasets and all your saved work to another browser of yours | **Session › Open data › My datasets › All… › Export…** | A `.cellucid-library` file in your downloads | **Import…**, in the same place there ({ref}`my-datasets-library-file`) |
| Have a picture or a table | **Figure export**, or the export buttons of an analysis | A PNG, SVG, PDF or CSV file in your downloads | In other programs: it is a result, not your work ({doc}`../k_figure_export/index`, {doc}`../h_analysis/09_exporting_analysis_results`) |

Two things to remember:

- **A session file does not hold the dataset.** It holds what you did with it.
  Keep the dataset, or a link to it, beside the session file. Only the AnnData
  copy holds both.
- **Nothing is uploaded.** Every save stays in this browser or goes to your
  own disk.

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-01-session-controls.png
:alt: The State section with the Pancreatic endocrinogenesis sample open: Session with Share… and Load…, and the History with the recording switch, the branch shown and the graph of the steps taken so far, the step shown marked.
:width: 540px

The **State** section holds the session's **Save…** and **Open…** above the
history: **Save…** writes those steps to a file, **Open…** puts a file's
steps back beside yours.
```

---

## Save to a file

1) Open the **State** section of the sidebar (below **Coloring & filtering**).
   Under **Session**, click **Save…**.
2) Leave **Save to** on **A file** and **Keep** on **History**.
   **What's inside** lists exactly what the file will hold. Every choice of
   this dialog is explained in {doc}`../m_state_history/06_sharing_and_replay`.
3) Click **Save file**, and wait for the notification *Saved <name>.cellucid-session.*
4) Find the file in your browser's downloads. It is named after the dataset
   (`Pancreatic endocrinogenesis (scVelo).cellucid-session`); your browser adds a number
   when a file of that name is already there.

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-02-save-state-action.png
:alt: The Session group of the State section with its (i), Share… and Load… side by side, and the pointer on Share….
:width: 504px

**Save…** and **Open…** sit side by side. **Save…** chooses what the file
holds and downloads it; nothing is uploaded anywhere.
```

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-03-save-confirmation.png
:alt: A notification reading "Saved Pancreatic endocrinogenesis (scVelo).cellucid-session." after Share… › Save file wrote the session file.
:width: 760px

The confirmation to look for. If you do not see it, the file was not written:
check the browser's download permissions for the site.
```

**Save…** stays grayed out until a dataset is open.

To keep the version in this browser instead, choose **This browser** under
**Save to**, type a name and press **Save** ({ref}`save-in-this-browser`).

---

## Open a session file

1) Under **State › Session**, click **Open…**.
2) Under **From a file**, click **Open a session file…** and choose the
   `.cellucid-session` file.
3) Wait for the notice that reads **Session fully restored.**

Dropping the file on the page does the same, and so does choosing it with
**Session › Open data › Open… › File…**.

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-04-restore-confirmation.png
:alt: The one notification a completed load leaves, titled "Loaded "History 1 (shared)" beside yours" and reading "Session fully restored.", with an Undo button.
:width: 676px

A successful load ends in one notice that reads **Session fully restored**:
every step and every value read and checked, and the step shown put back. Its
(i) says what it added (**Loaded "…" beside yours**), and **Undo** takes the
loaded histories out again. Where the file's cells carry other labels or
numbers than when the session was saved, the notice says in which fields
instead ({doc}`09_edge_cases`). A load that fails ends the same notice with the
reason instead.
```

```{figure} ../../../_static/screenshots/sessions_sharing/save-restore-07-restored-view.png
:alt: The whole application window immediately after a session file was loaded, with the dataset drawn in the viewer and the State section showing the loaded history, the step shown marked.
:width: 1440px

The application immediately after a load. The dataset was already open; the
session put its history back, and with it the camera, the fields, the filters
and the sidebar controls of the step that was shown when it was saved.
```

(loading-adds-beside)=
### Your own work stays

The file's histories are added beside yours, and the one that was in use when
the file was saved is shown, at the step it showed. **Undo** walks back through
its steps. Nothing of yours is replaced: a history whose name you already use
is named apart (`"History 1 (shared)"`). **Undo** in the notice takes the loaded
histories out again; so does **⋯ › Recently deleted…** later.

A file of the steps only opens as a replay: a new history, its steps applied
again on this dataset. **Open** on a saved state of this browser is different:
it replaces the history shown, which stays in its own saved state, listed in
**Open…**.

### Its dataset opens first

A session applies only to the dataset it was saved on. When that dataset is not
the one shown, Cellucid opens it first, if it can:

| The session was saved on… | What happens |
|---|---|
| a sample, a link or a Cellucid server | Its dataset opens by itself, with the cells the session was saved on. |
| a file or folder of your computer | In Chrome and Edge, the browser that opened it may still have it: it opens, or you press **Reopen <name>** ({ref}`reopen-local-file`). Anywhere else, open the file yourself, then the session. |
| a dataset shown from a notebook | Show that dataset yourself, then open the session. |

A link that needed a key or a signature is kept without it: someone who has no
access opens the link you sent them first, then the session
({ref}`link-access-keys`). If a dataset is still loading when you choose the
file, the session waits for it ({ref}`changing-dataset-while-loading`). A
session of another dataset is refused, with a message that names the dataset it
needs, and nothing you see changes.

:::{note}
The view a sample opens in is not one of your saves. Its catalog names it, and
it is put back by itself when you open the sample
({doc}`04_official_sample_states`). To share your work on a sample, start from
that view and use **Save…**.
:::

---

## Continue without a file

When you open a dataset whose history this browser kept, a notification asks
**Continue where you left off?**

- **Continue** puts your history back, at the step it showed.
- **Start fresh** keeps what is on screen. The earlier history stays in
  **Open…**, and you are not asked about it again.

**State › Session › Open…** lists every history this browser keeps, for every
dataset: open one, replay its steps here, rename it or delete it. A dataset you
brought yourself also has a **Continue** button under **Session › Open data › My
datasets › All…**.

How this works, and how to turn it off:
{doc}`../m_state_history/03_saved_states_and_autosave`.

---

## Check that everything came back

1) The notice reads **Session fully restored.** If it does not, read what it
   says; {doc}`10_troubleshooting_sessions` lists every message.
2) Look at:
   - **State › History**: the steps, with the step shown marked, and the line
     above the graph saying where the history comes from
   - the field or gene the cells are colored by
   - the legend and **Filters**
   - the kept views and their layout
   - the highlight groups and the analysis windows

If the view already looked like the file, little changes on screen. A camera
path saved with **Autoplay** on starts playing. **Cancel**, or a failure at any
point, puts back what was shown before ({doc}`01_session_mental_model`).

---

## Good habits

**Keep the dataset and the session file together.** Store the session file next
to the dataset file, or put the dataset at a link
({doc}`../b_data_loading/14_open_from_link`) and save the session there: it then
opens its dataset by itself.

**Say what it is in the name.** A session file can only be read in Cellucid, so
its name is what you will find it by:

`<dataset>__<goal>__<who>__<YYYY-MM-DD>__v<N>.cellucid-session`, for example
`suo__figure1_candidate__team__2025-12-30__v3.cellucid-session`

Inside Cellucid, rename your histories and branches the same way
({doc}`../m_state_history/02_branches_histories_and_comparing`).

**Save a file when the work leaves this browser**: to send it, to keep it with a
paper or a lab notebook entry, before you clear the browser's data or change
computers. One file holds every step, so you do not need one per step. It grows
with highlight groups of very many cells, fields you made, and analysis results.

---

## Next steps

- {doc}`05_share_workflows_links_sessions_data_files`: how to send a session so
  that it opens for the other person
- {doc}`02_what_gets_saved_and_restored`: exactly what a session file holds
- {doc}`../m_state_history/06_sharing_and_replay`: every choice of the **Save**
  dialog, the AnnData copy, and replaying on another dataset
