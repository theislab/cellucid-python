# Saved states and autosave

**Audience:** everyone
**Time:** 10 minutes
**What you'll learn:**
- How every step is kept in this browser as you work
- How to continue where you left off
- How to keep a version under a name, and find it again in **Open…**
- How to turn autosave off, and what this browser then keeps

---

## Every step is kept in this browser

While **Autosave in this browser** is on (it is on by default; the switch is in
**History settings**, {ref}`history-settings`), each change of the history is
written to this browser's storage a moment after you make it: a new step, an
undo or a jump, a renamed branch, a new history, a deleted step, a note, a
conversation with an agent, a session file you loaded. A crash, a reload or a
closed tab loses nothing that was written. What it can lose is the change of
its last moment: one still on its way into storage, a fraction of a second
after you made it (tens of milliseconds on a laptop). What is written is
always whole: a write a closing tab cuts short is not kept at all, so a saved
state never holds half a step or half a conversation. Changes made while
recording is paused are kept too, and come back as one step.

A browser can remove what it keeps, as Safari does once you have used it on
seven days without a click in Cellucid ({ref}`what-a-browser-removes`). Save
what matters to a file with **Save…**.

- Only what changed is written, and a state that several steps share is
  written once.
- A history is kept once it holds something of yours (a step, a note, a
  conversation, changes made while paused, or a history you loaded): opening a
  dataset and looking at it writes nothing.
- Each opening of a dataset keeps its own history. Continuing an earlier one
  (below) keeps writing into that one.
- One tab writes a history at a time. A second tab that continues the same one
  opens a copy of it.
- Nothing is uploaded. The history is kept in this site's storage in this
  browser profile only (the IndexedDB database `cellucid-history`; see
  {doc}`../o_accessibility_privacy_security/02_privacy_model`).

---

## Continue where you left off

When you open a dataset whose earlier history this browser kept, a
notification asks:

> Continue where you left off? Kept in this browser from 3 Nov 2026, 14:05 on this dataset: 12 steps and 1 conversation.

- **Continue** puts that history back, at the step it showed, with every step
  to undo to, and keeps writing into it. Changes made while recording was
  paused come back as one step, and the notification says so.
- **Start fresh** keeps the history you have now; you are not asked about that
  earlier history again. It stays in **Open…**.

Nothing is put back unless you choose **Continue**. The offer names the most
recent kept history of this dataset that holds something of yours. When that
history is open in another tab, the offer is **Open a copy here** instead.

A kept history is found by the data it was kept on, however they were opened:
work done on a file from your computer is offered on the same file opened by a
link or from a server. A dataset with no kept work of its own is offered that of
another file with the same cells, as "on <name>, which has the same cells". A
kept history is offered only on the cells it was kept on. When a
dataset you worked on opens with other cells (the file grew or was written
again, or another file has its name), its history cannot continue there, and the
page says what differs and what is still of use:

> Your work kept here from 3 Nov 2026, 14:05 (12 steps) was on other cells than Pancreas has now: there are 3,696 cells there and 4,102 here. Its steps can be replayed on it, without those that name single cells.

**Replay its steps** runs them as **Replay here** in **Open…** does
({ref}`what replays <history-replay-same-cells>`); the earlier history stays as it was.

The same cells can carry other data (an
object re-clustered since). The offer compares the fields the kept
history's state uses with the dataset shown. It appears at once, and "on this
dataset", or what differs, is added as soon as those fields are read. It says
neither when the two were kept on other maps or on other shares of the cells,
where only opening the file would tell:

> Continue where you left off? Kept in this browser from 3 Nov 2026, 14:05: 2 steps. It was kept on other data: the field "clusters" has other categories here.

**After an update of Cellucid.** The saved states of this browser stay. A step
whose action the update changed is shown as it was, marked *Recorded with
another version*, and not replayed. A saved state in a layout the updated
Cellucid does not read is listed as *kept by another version* and does not
open; it stays listed, with the room it takes, until you delete it.

**A part that cannot be put back.** A saved state (and a session file) is put
back part by part: the views, the fields, the highlights, the filters, the
Expression values and each other part of the state, the history's steps,
and its conversations. A part that cannot be put back is left as it was
shown, and the rest is restored. The notification says *Session restored but
for 1 part* and names each such part in a sentence of its own, with the
failure's own words under **Details**. When another version of Cellucid saved
a part this one cannot read, the sentence says so and names that version.
The history then holds one more step, *Not restored from the saved state:
… (kept as shown)*, so what you see and the history agree; undoing it tries
the saved part again. A history whose steps this version cannot read is left
out and named; when it is the one that was shown, what it showed is
restored as the start of a new history of that name, with its
conversations. A conversation this version cannot show is named the same
way and stays with the history. The saved state you continued is then not
written into: it keeps every part as it was, and your work goes on as a new
saved state beside it. An agent opening a saved state (`history_saved_open`)
is told the same sentences (`not_restored`).

```{figure} ../../../_static/screenshots/state_history/continue-offer.png
:alt: The notification Cellucid shows when a dataset whose history this browser kept is opened again: "Continue where you left off? Kept in this browser from … on this dataset: 3 steps.", with Continue and Start fresh.
:width: 760px

The offer to continue, shown when the Pancreas sample was opened again after three steps.
```

**Nothing is asked at the start.** Your last dataset opens by itself with its
latest saved state, and one chosen in the empty viewer's list opens with that
state too. The offer comes there only when the fields the saved state uses
have changed since.

You can also continue from **Session › Open data › My datasets › All…**, which
shows each dataset's saved states; its **Continue** opens the dataset with its
latest one ({doc}`../b_data_loading/01_loading_options_overview`).

---

## The Open dialog

**State › Session › Open…** lists, under **Saved in this browser**, every
history this browser keeps, for every dataset, newest first. Each row shows:

- its name: the name you gave it, or, for a history kept as you worked, what
  its latest step did ("Color: gene CD33"), so autosaves read apart; with
  a badge (**Auto** or **Named**) and its size;
- its dataset, how many steps, and when it last changed (hover for when it was
  first saved);
- **Only in this browser**, with **Save to a file** beside it, while no file
  holds all of it. It goes once a file does (this button's, **Save…**'s, a
  library file of **My datasets**, or the file the history was opened from), and
  comes back when the history changes.

| To… | Do this |
|---|---|
| Open one | **Open**. If it is of another dataset, that dataset opens first, as for a session file (a file from your computer is opened through the handle this browser kept, or you are asked to choose it). The history shown now is marked **Shown**. |
| Run its steps on the dataset shown | **Replay here**: its steps are applied again, by name, in a new history ({doc}`06_sharing_and_replay`) |
| Save one to a file | **Save to a file**: downloads it as a `.cellucid-session` file without opening it, with every history, note and conversation it holds. Its analysis results go as their recipes and are computed again where the file is opened. For the history shown it opens **Save…**, which can hold the results too. Closing the window does not stop the file: a message says when it came. |
| Rename one | The edit button |
| Delete one | The bin button, then **Delete** in its row (**Keep** changes your mind). The line above says how many steps of which dataset would go. It cannot be undone. One an open tab keeps writing says *in use by this tab* or *in use by another tab* in place of when it changed, and its bin button is off until that tab lets it go; **Remove all** in Stored takes it too ({ref}`below <removed-while-open>`). |
| Keep the history shown under a name | **Save…** › **This browser**: choose what to keep (**History**, **Current state** or **Steps only**), type a name (or leave it to the dataset's name and the time), then **Save** (or `Enter`); it is listed here ({ref}`save-in-this-browser`) |

Agents, Python and R reach the same list: `history.saved.list` lists the
saved states with their ids and whether a file holds each (`in_file`), and
`history.saved.delete` deletes one by its id
(`viewer.history_saved_delete(saved=...)` in Python,
`cellucid_history_saved_delete()` in R). The history shown stays open. One
an open tab keeps writing, this tab's included, is refused until that tab
closes, as in Stored. A deleted saved state cannot be brought back, so an
agent asks you first
(**Deleting what was saved**,
{doc}`../g_agents/03_permissions_and_what_agents_see`).

(removed-while-open)=
**Removing the history a tab is writing.** **Session › Stored › Manage…**,
**Forget** with a dataset's saved states and the question at a sign-out take
saved states an open tab still writes. Such a one is offered nowhere from then
on, and goes for good once that tab closes or shows another dataset. If no tab
is left to do it, or the browser crashes, it goes at Cellucid's next start,
before anything is offered to continue. The tab itself goes on in a new history that
begins at what is on screen, and says so: what you do there from then on is
kept, and offered to continue, on its own. The removed one stays under that
tab's **Recently deleted** until the tab closes; **Restore** there keeps it
again, and so does a **Save…** of your own that includes Recently deleted.

An agent asked to continue your saved work opens it as **Open** does
(`history.saved.open`, by its id): its dataset first when another is shown,
then its history, which goes on where it left off. A whole-file download of
that dataset is asked about first (**Large downloads**). When it cannot open
it, it says why: a file of your computer the browser lets only you read
again (the page offers **Reopen** *file*, after which it opens), a saved
state this version cannot open, or what failed. Applying its steps to the
dataset shown instead is **Replay here** (`history.replay`). A notebook's
viewer shows the dataset its notebook serves, so it refuses
`history_saved_open()` from Python (`cellucid_history_saved_open()` in R), as
it refuses opening another dataset.

Below the list, **From a file**: **Open a session file…** adds a session file's
histories beside yours, and **Replay a session file here…** applies its steps
on the dataset shown ({doc}`06_sharing_and_replay`).

A **named** save is the history as it was when you saved it; it does not
change afterwards. Opening it later continues from it as a new history, so the
named save stays as it was, and the history you had before stays in its own
autosave, listed beside it. Opening an **Autosave** keeps writing into it.

A saved state of the **current state only** or of **the steps only** keeps what
the choice holds: the current state only is the state shown as one step,
without how you got there; the steps only keeps no cells or values at all and
opens as a replay. Each row's size is what that saved state holds, each value,
part and array counted once, and it goes down when steps are deleted.

Saved states **imported** from another browser (**My datasets › All… ›
Import…**, a `.cellucid-library` file) are added as named saves, each called
"<name> (imported)", beside the ones kept here; nothing kept here is
replaced, and importing the same file twice keeps two copies. Open one as
any named save: a result of **Compute** this browser does not have is
computed again, on the same cells.

```{figure} ../../../_static/screenshots/state_history/saved-states-dialog.png
:alt: The Load dialog: under Saved in this browser, a state saved under the name "Without Ductal" and the autosave of the Pancreas history, named by its latest step "Colored by clusters_coarse", each with its kind (Named, Auto), size, dataset, steps and when; Open and Replay here on the named state, Shown on the autosave, and rename and delete on both; the name field, the History / Current state only / Steps only choice and Save; and under From a file, Open a session file… and Replay a session file here….
:width: 960px

**Open…** with the autosave of the history shown and a state saved under a name.
```

Where the browser gives the site no storage for this (some private
windows), nothing is kept: the list says *Nothing is kept in this browser.*,
and a session file can still be opened.

---

## Turn autosave off

The switch **Autosave in this browser**, in **History settings** (the sliders
button in the **History** header), is on by default.

- **Off:** nothing more is written. Saving under a name (**Save…** › **This
  browser**) still works, and what was kept before stays until you delete it.
- **Work not kept is never dropped without a question.** While the history
  shown holds steps made since it was last saved (by the autosave, by a named
  save in this browser, or by **Save file** with every branch: a file that
  leaves a branch out does not count, and the question then names the branch)
  and this browser is not keeping them
  (Autosave off, a browser that keeps nothing for the site, no room left, a
  write that failed, or none possible yet),
  opening another dataset (the sample list, My datasets, a file, a link, a
  server, a saved state or session file of another dataset, **None**, the
  benchmark) first asks *Your work is not kept*: **Save…** opens **Save
  file** (open the dataset again once it is saved), **Open anyway** drops the
  steps, **Cancel** keeps the dataset shown. It says how many steps would be
  lost, and goes away, the dataset opening, once they are kept after all.
  Steps that only arranged the
  page (a section opened, a panel moved or docked) are not counted: losing
  them is no loss to ask about. An agent opening a dataset is
  asked about through its permission card instead (**Replacing work that is
  not kept**, {doc}`../g_agents/03_permissions_and_what_agents_see`). Reloading
  or closing the tab gets the browser's own leave-page question, in the same
  case and while the browser's storage gives no answer yet (below). A computed
  result the storage has not taken yet is asked about in both cases; in the
  moment after a result is made, before its history is written, only leaving
  asks, and another dataset waits for the write. Reading the
  same dataset on other cells (**Cells to open**) keeps
  the history and asks nothing.
- **On again:** the whole history shown is written at once, then every step as
  before.

The switch is a setting of this browser, not of your work: it is not saved in
session files and does not travel with them. Like every history setting it
holds in every open tab at once: switched off in one, no other tab writes on,
and its switch says so.

---

(browser-out-of-room)=
## When the browser runs out of room

What you made comes before everything Cellucid can work out again. If the
browser refuses to keep more, this goes, one thing after another until the
history fits ({ref}`stored-in-this-browser`):

1. Cellucid's own files, and the gene indexes and downloaded parts of files that
   no tab has open;
2. those of the datasets you have open, the last written first (with no network, not
   the downloaded parts);
3. converted and downloaded files that no tab has open;
4. a gene index too large for memory, which an open dataset reads from the disk.

Nothing you see changes. The gene index of an open dataset stays in memory where it
fits, and its genes are as quick as before. Where it does not fit, the next gene builds
it from the file once more and takes as long as the first gene did; the genes after it
are quick again. It is not kept in the browser again until you next open the dataset. The results you keep,
your own files and your saved states never go.

Only when all of that is not enough does Cellucid stop keeping the history. It says
so once, with what takes the most room:

> This browser has no room left to keep the history, so the steps from now on are not kept. What is kept of atlas.rds takes the most room (2.9 GB): remove it, or saved states you no longer need (Session › Stored), or free space on the disk: the next change tries again. A session file keeps the history meanwhile.

The history's status line shows **⚠ Not kept** for as long as that holds; a
click says why again. Delete saved states you no longer need in **Open…**:
keeping starts again, in every tab, and writes everything it missed. So does
the next change once there is room for another reason, such as files deleted
from the disk. **Session › Stored › Manage…** lists the saved states with their sizes beside everything else this
browser keeps for Cellucid, which helps you see what takes the room; its
**Keep it when space is low** asks the browser not to clear the site's data
when the disk runs low.

A write can fail for another reason, such as a tab still open from before an
update of Cellucid. Cellucid then says so once, with the reason, and the next
change writes everything again:

> The history is not kept in this browser for now: another tab holds an older version of the cellucid-history storage; close it and try again. The next change tries again; save a session file to keep it meanwhile.

**Open…** says so too when the browser gives no answer about its saved states:
they are listed once it does. The history is kept then too, without another
change, and **Continue where you left off?** is offered as soon as the browser
answers. You can open another dataset meanwhile and are asked nothing: the
steps of the one you leave are written once the browser answers, as long as the
page stays open. **Save…** fails meanwhile with the same reason, and nothing is saved:
try again, or save a session file.

---

## Saved states or a session file?

A saved state never leaves this browser. A session file goes where you send it.
{ref}`which-save` says what each kind of save is for, where it lives and how it
opens again.

---

## Next

- {doc}`04_tour_methods_and_report`: tour, pseudocode, methods paragraph, report.
- {doc}`06_sharing_and_replay`: sharing, loading and replaying a history.
