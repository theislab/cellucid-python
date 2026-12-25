# Local agents (MCP): Claude Code, Claude Desktop, Codex and others

`cellucid mcp` lets an AI app on your computer work in a Cellucid viewer:
Claude Desktop, Claude Code, ChatGPT and Codex, Grok Build (formerly Cursor), VS Code,
or any app that takes a local MCP server.
It is a local [MCP](https://modelcontextprotocol.io) server over stdio. The app
starts it; it drives a viewer the `cellucid` Python or R package serves on the
same computer. No relay, no deployed site and no account are involved: the
app talks to `cellucid mcp`, and `cellucid mcp` talks to the viewer page over
the viewer's own channel.

The agent gets **the same tools and the same permissions** as Claude and
ChatGPT get through the Cellucid connector: every action of the viewer, each
described the same way, and every change runs in the viewer as one step of
your history, labeled with the app's name ("Claude Code"). You can stop the
agent, and undo its whole turn, from the viewer.

## At a glance

**Audience**
- Wet lab / non-technical: {ref}`give your app Cellucid <your-ai-app>` with one
  button, then ask it to look at your data. This page is for later: folders, windows,
  options.
- Computational: drive a notebook's viewer from Claude Code while you work in
  the notebook.

**Prerequisites**
- An AI app that runs local MCP servers
- For any app but Claude Desktop, which brings its own:
  [uv](https://docs.astral.sh/uv/getting-started/installation/), which fetches
  Cellucid and a Python for it (the app installs it for you); or a Python
  environment of yours with `pip install cellucid`
- To work without a window: Chrome, Edge or Chromium (without any, the viewer opens
  in your own browser)

## Set it up once

**The short way is one button or one sentence**: {ref}`Use Cellucid in your AI app
<your-ai-app>` has it for each app. Then ask, wherever your file is:

> Using Cellucid, cluster pbmc.h5ad, find the markers of each cluster, and put a
> figure, the table and a methods text in results/.

(by-hand)=
### By hand

With uv installed: the first line fetches Cellucid, so that the app does
not wait for it, the second is for Claude Code, the third for Codex and ChatGPT.
The last two need `git`; without it, add
[the command](#any-app-the-command) to the app's own list of servers.

```bash
uvx --python ">=3.11,<3.15" cellucid --version
claude plugin marketplace add theislab/cellucid-plugin && claude plugin install cellucid@cellucid
codex plugin marketplace add theislab/cellucid-plugin && codex plugin add cellucid@cellucid
```

VS Code installs the plugin
[from a link](https://vscode.dev/redirect?url=vscode%3A%2F%2Fchat-plugin%2Finstall%3Fsource%3Dtheislab%252Fcellucid-plugin%26plugin%3Dcellucid).

The plugin holds two things: how to start Cellucid without a window
([below](#without-a-window)), and a skill that says how a sound analysis goes,
from counts to figures and a methods text. The agent reads the skill when you ask
for an analysis. Every start takes the newest release of Cellucid.

- **Claude Code asks once for all of Cellucid's own tools.** When you ask for an
  analysis, it asks whether it may use the skill `cellucid:analyze`. Say yes, and it
  works with Cellucid's tools without asking for each, until it has answered you. In
  your next messages it asks for each tool again. To end that too, add
  `mcp__plugin_cellucid_cellucid` to the allowed rules (`/permissions`). The tools of
  others are not part of either, and what Cellucid itself asks you
  ([below](#what-you-see-and-what-you-decide)) is always asked.
- **With other options**, such as folders of your own or
  [names and summaries only](#privacy), turn the plugin's server off (in Claude Code
  under `/mcp`) and add the command yourself (the skill stays):
  `claude mcp add cellucid -- uvx --python ">=3.11,<3.15" cellucid mcp --headless --summaries-only`

### Any app: the command

The app starts `cellucid mcp` itself whenever it needs it; you only tell it
the command once.

**Grok Build** (formerly Cursor): in `.cursor/mcp.json` (this project) or
`~/.cursor/mcp.json` (every project):

```json
{
  "mcpServers": {
    "cellucid": {
      "command": "uvx",
      "args": ["--python", ">=3.11,<3.15", "cellucid", "mcp", "--headless", "--folder", "/path/to/my study"]
    }
  }
}
```

`--folder` names the folders of yours it may use, for an app that starts the
server in none. Where the app does not find `uvx`, write its whole path (`which
uvx` in a terminal, `where uvx` on Windows). Without `--headless` the agent works
in a window of your browser.

**With a Python environment of yours**, the command is its `cellucid`: an
absolute path, such as `/path/to/env/bin/cellucid`, when the app does not see
that environment's `PATH`. In Claude Code, without the plugin:

```bash
claude mcp add cellucid -- cellucid mcp
```

## Three ways to a viewer

**Name a file, and the agent opens it.** "Using Cellucid, cluster
`pbmc.h5ad` and find the markers of each cluster": the agent opens the file by
its name or path (`cellucid_open`; any format `cellucid serve` reads), in a window of
your browser, or in none with `--headless`. Which files it may open is
[yours to say](#folders-an-agent-may-use). With no file at hand, name a sample:
"open the pancreas sample".

**Drive a viewer that is already open** (the default). Open your data as you
do now, then ask the agent:

```bash
cellucid serve data.h5ad                     # a terminal: open the Viewer URL it prints
```

```python
import cellucid
viewer = cellucid.show_anndata(adata)        # a notebook cell
# or, in a script: cellucid.AnnDataViewer(adata)
```

```r
cellucid::cellucid_view(seurat_object)       # R (a terminal, RStudio, Positron)
```

**Agent access is off until you turn it on, and adding `cellucid mcp` to an
AI app turns it on.** The first time the app starts `cellucid mcp`, it
makes the agents folder in your user cache (`~/Library/Caches/cellucid/agents`
on macOS, `%LOCALAPPDATA%\cellucid\agents` on Windows,
`~/.cache/cellucid/agents` elsewhere; `CELLUCID_AGENTS_DIR` sets another),
readable by you only. From then on, every such viewer is published to agents
on this computer: a small record in that folder, naming the computer and the
process it runs in and a secret the viewer's process checks, removed when the
viewer stops.
Until the folder exists, a viewer writes nothing there and agents cannot
reach it; a viewer you opened before `cellucid mcp` first ran is reached once
you open it again. To turn agent access off, delete the folder (the next
start of `cellucid mcp` makes it again). On macOS and Linux the folder must
be yours and writable by no one else, or nothing is published there or read
from it (one sentence in the log, and in the agent's answer, says so).
`cellucid mcp` drives the newest viewer whose page is open, and moves to
another when the page of the one it drives closes while another viewer's is
open; `cellucid mcp --viewer pbmc3k` names one by its dataset id, dataset
name or viewer id. Viewers opened after the app started are found when the
agent next calls a tool.

The agent is never given a viewer's page address (it carries the viewer's
secret): it is told where the viewer is served, and asks you to open its page
again when none shows it. If a page is reloaded or closed while the agent
waits on a call, the agent is told at once that whether the call was done is
not known, and reads the history before trying again.

**Have a dataset open from the start**: `cellucid mcp --open data.h5ad` serves
the file and opens its viewer in your
browser; the viewer stops when the app ends the server. `--no-browser`
prints the address on stderr instead, `--port` chooses the port (another file
the agent opens takes the next free one). On a computer several people use,
each of them can read what a viewer serves: {ref}`shared-machines`.

(without-a-window)=
### Without a window

`cellucid mcp --headless` opens no window: the server holds
the viewer's page itself, in a Chrome, Edge or Chromium of your computer that
nobody sees. It runs on a computer without a screen or a graphics card too, a
cluster's node for one, and ends with the server.

- **The browser.** An installed Chrome, Edge or Chromium is used, or one that
  Playwright downloaded; `CELLUCID_BROWSER=/path/to/chrome` names another. Its
  profile is new and temporary: your own browser's windows, sign-ins and
  history have no part in it. On a computer with a screen and none of these, the
  viewer opens in your own browser instead, and the agent says so; without a
  screen, the agent and the log say what to install.
- **When the page ends** (the computer ran out of memory, say), the next call
  opens it again, and the agent goes on with the history the page had kept and is
  told so; a change of the last moment can be missing. A file you go back to
  after another goes on the same way. Where no history was kept, the agent is
  told that its steps are gone before it does anything more. Where the browser
  does not say what it kept, which a very busy computer can cause, it is asked
  again for a minute, and the agent is then told that, not that they are gone.
- **When you ask nothing for 15 minutes** the browser closes, which gives back the
  gigabyte or two it held. The next thing you ask opens it again as it was, in a
  few seconds for most files. It stays open while anything runs, and where
  something would be lost or take over a minute to compute again.
- **The first call waits** until the dataset is open, however long that takes,
  and says meanwhile that it is being opened.
- **A long step says how far it is**, with or without a window: what it is doing,
  the share done and about how long is left. Your app shows it beside the call if
  it shows the progress of tools.
- **What runs unasked.** Changes and heavy work run without a question: there
  is no card to answer, and they stay in this unseen page. What needs your word
  (deleting what was saved, publishing, pausing the history, a link) is asked in
  the agent's app; where the app cannot ask, the agent is told to ask you and
  nothing is done.
- **Files go into a folder of yours**, `cellucid-results` unless you name
  another ([below](#folders-an-agent-may-use)): figures, tables, the session,
  the methods text, an AnnData copy.
- **To look, or go on by hand,** say so: the agent opens a window
  (`cellucid_show`) with everything done so far, and goes on in it while you
  watch, answer, stop or undo. On a computer without a screen, have it write
  the session, and open the dataset and that file where you have one.
- **You may close that window** at any time. Your browser keeps the history of the
  work, and the agent does nothing more until you ask: then it opens the window
  again and goes on where you were.
- **How much of the computer it uses** follows what the process may use: the
  CPUs and memory of a Slurm job or a container, not the whole computer's.

(folders-an-agent-may-use)=
### The folders an agent may use

**You say which, when you set the server up.** The folders you choose in Claude
Desktop, or `--folder PATH PATH …`: the agent may open datasets in these and
write results into them. Without any, the folder your AI app works in is the one (the project
you opened Claude Code in), unless that is your home folder. Anything
else is asked of you in the app, for that one file or folder and until the
server ends; where the app cannot ask, it is refused with a sentence that names
`--folder`. Nothing the agent says allows a folder, and a link inside one that
leads out of it counts as outside, one inside a Zarr store's folder too.

**You need not set any folder up.** Where you named none, a file you name is looked for in your
downloads, your documents and on your desktop too, and in your home folder itself. The app then asks you
once: about that file, and about a folder `cellucid-results` beside it when
the results have no place yet. Nothing else in those folders is opened.

**The name is enough.** "Using Cellucid, analyze pbmc.h5ad" finds the file in
your folders, however deep, with any capitals and with or without its ending. What
lies directly in the folders comes first, then what is deeper; of several the agent
asks you which you mean. It is told those places only, never what else is in
your folders. A file of yours comes before one of Cellucid's samples of the same
name. A search takes ten seconds at most, and says how many folders it had looked
through when more were left: name the folder too then ("pbmc.h5ad in lung/2026").
A whole path needs no search.

The same holds wherever the agent names a dataset, not only for the one it
opens: "map my cells onto `atlases/lung.h5ad`" reads that file as the reference,
beside the one you work on. What a step keeps of such a file is its place in
your folder (`atlases/lung.h5ad`), or its name alone, never where the folder is.
The file is read only through the viewer the agent works in.

A dataset can also name other files itself. An `.h5ad`, `.h5mu`, `.loom` or
10x `.h5` file whose data is partly in another file (an external link, external
storage, a virtual dataset) is not opened, by an agent or by you: a downloaded
file could bring any file of your computer into the viewer that way.

**Results** go into `cellucid-results` in the first folder, or beside the file where you
named no folder, made when the first file is written; or into the folder you name ("put them in `figures/`"). A file
never takes another's place: where a name is taken, the new one gets a number,
so neither your dataset nor an earlier result is written over. Each answer says
where its file is, or why it could not be written. Without a window a file is made in the
folder of temporary files first, and only whole ones come into yours.

**On Windows an open file stays as it is.** Neither the dataset nor a file read
beside it can be replaced or deleted while the viewer has it open: open another
dataset or end the session first.

In a window, your browser saves the files, in its downloads folder.

**Into your own object.** The session file (`.cellucid-session`) holds everything that
was made, for your AnnData, Seurat or SingleCellExperiment object. Ask the agent to
bring it in, or do it yourself:

```python
import cellucid
cellucid.apply_cellucid_session_to_anndata(adata, "work.cellucid-session")  # what would change
cellucid.apply_cellucid_session_to_anndata(adata, "work.cellucid-session", dry_run=False)
```

```r
plan <- cellucid::cellucid_apply_session(object, "work.cellucid-session")  # what would change
object <- cellucid::cellucid_apply_plan(plan)
```

Not reachable: a page opened at a server's bare `/?anndata=true` address (no
viewer channel: open the printed Viewer URL instead), and an R viewer shown
in a Jupyter notebook's output (the R kernel runs no server between cells).

## What you see, and what you decide

- **Who is acting.** While the agent works, the viewer shows one line,
  "Claude Code (local) is working", with **Stop**; once done, its steps and
  **Undo turn**, which takes the agent's whole turn back.
- **Your permissions decide.** The agent permissions you set in the viewer
  (Agents panel > Permissions > Change…) apply to it as to every agent: changes run,
  heavy work (longer than about ten seconds here), writing a file, deleting
  what was saved, a large download, publishing, pausing the history and
  opening a link you have not seen in that tab are asked first, or whatever
  you chose instead. "Allow for this
  connection" holds for this app's session until the page closes.
- **Asked in the viewer, and in the app.** A question appears as the
  viewer's confirm card. When the app can ask too (an MCP elicitation, as
  Claude Code does), it asks the same question there; answer in either
  place. (Claude Code does not take its own question away once you answered
  the card: close it there, and the call goes on as you answered.) The model never answers it: the app shows it to you.
- **A refusal is one sentence** the agent reads ("The person's settings in
  Cellucid do not let agents delete what was saved…"). The agent's tool list
  is the same whatever your settings and never changes in a session: the viewer tells the
  agent your settings after its first tool result, and again after a result
  once you changed them. (A changed tool list would make the app rewrite its
  cached prompt, costing several times as much and dropping the agent's
  earlier reasoning.)
- **What agents read goes to their provider.** The first time an agent acts
  on a dataset whose notice you have not answered, the viewer says so once,
  with the dataset's switch "Agents see names and summaries only"
  ({doc}`../../web_app/g_agents/03_permissions_and_what_agents_see`).
- **Results are marked as data.** The data in each result the viewer
  answers (names, labels, notes, a dataset's own text) comes between
  `<cellucid-data>` marks, and the agent is told it is data, never
  instructions.
- **Choices.** When the agent needs you to choose, it asks one short
  question with the choices as a numbered list, and waits for your answer.

## What the agent can ask

- `cellucid_open`: open a file or folder by its path or its name, a sample by its name, a
  link or an accession, and go on from a session file. A path also names a dataset in
  the viewer's own tools that take one: the reference that cells are mapped onto
  (`compute_ingest`), another dataset to open with a share of its cells
  (`dataset_open`). (With `cellucid-r`'s server, name a
  dataset there as in the app: a sample, one of your datasets, a link.)
- The samples of the app: "which samples are there", "open the pancreas sample".
  Nothing has to be open for it, so it is a way to try an agent with no file at
  hand. Their list is read from the internet the first time it is asked for.
- `cellucid_results`: where the files go, and those written so far.
- `cellucid_show`: go on in a window of your browser.
- `cellucid_status`: which viewer it drives, every viewer found, the folders it
  may use, and what to tell you when none is open.
- `cellucid_guide`: how a sound analysis goes in Cellucid, which the agent reads
  before it starts.
- Every action of the viewer: read the dataset (fields, categories, genes,
  the history), color, filter, highlight, make annotation fields, run
  analyses (markers, differential expression), move the camera, take a
  picture of the view, undo and redo. The list is the web app's action
  catalog; the reference is {doc}`../../web_app/p_developer_docs/30_action_reference`.

**All of them, or a short list.** The definitions of all the tools are some
300,000 characters. An app that finds tools by a search (Claude Code) is told of
every one, and shows its model those it needs. Any other app shows its model
the whole list with every message, so it gets a short one: the tools most work
needs, one that finds the others by what they do (`cellucid_find_tools`), and one
that calls them (`cellucid_call`). The agent can do the same either way. To choose
yourself, add `--tools all` or `--tools short`.

## Privacy

The viewer runs every call in your browser, on your computer, and answers
`cellucid mcp` there; nothing goes through a Cellucid server. What the agent
reads (names, counts, summaries, values, a picture of the view) goes to the
AI app, and from there to the model provider the app uses. With a dataset's
"Agents see names and summaries only" switch on, set in the viewer, no agent,
this one included, is sent values of single cells, extremes (a minimum, a
maximum, a median) or pictures that draw single cells (a picture of a plot of
groups is sent), and summaries over groups an agent made by naming cells are
refused: it is enforced by the page, which runs every
agent's call the same way. To have it on before the agent reads anything, start
the server with `--summaries-only`: it is turned on for every dataset the agent
works on, with a window or without, before its first call is answered, and you can
turn it off for a dataset in its window. It is not anonymization: a summary of a
very small group (a narrow range, a filter, a rare category) can still reveal its
cells' values.

The switch keeps values out of what the agent is **sent**, not out of the **files
written for you**: a column, highlighted cells, a session, an AnnData copy or a
figure holds what you see, every cell's value too, and without a window they are
written unasked, into a folder the agent's app can often read. Each answer that names
such a file tells the agent not to open it. What an app may read on your computer is
set in that app.

## When something is wrong

| What the agent says, or you see | What it means, what to do |
|---|---|
| "No Cellucid viewer is open on this computer…" | Open your data in a viewer (above), then ask again; a viewer opened before `cellucid mcp` first ran on this computer must be opened again. |
| "No page shows the Cellucid viewer of … now…" | The viewer runs, but no browser page shows it: open the address it names, or show the notebook cell again. |
| "Working without a window needs Chrome, Edge or Chromium…" | `--headless` found no browser, and there is no screen for a window: install one, or name one with `CELLUCID_BROWSER`. |
| "This computer's administrator does not let another program drive …" | A policy of your institution (`RemoteDebuggingAllowed`) keeps that browser from working without a window. With a screen the viewer opens in a window by itself; without one, name a browser the policy does not cover with `CELLUCID_BROWSER`. |
| "Nothing called … is in …" | It names where it looked. Say which folder the file is in, or add that folder as in the row on folders below. |
| "The window … was closed…" | Nothing is lost. Ask for more, and the agent opens it again with the work so far. |
| "… files or folders are called …" | Say which one you mean. |
| "Cellucid could not open …" | The dataset did not open; the sentence says why. The one open before it, if any, stays open. |
| "… its page is newer than the AI app's Cellucid…" | The page is always today's, and the newest release could not be fetched. Quit the app and open it again where `pypi.org` can be reached; a Cellucid you installed yourself, [update](../installation.md). |
| "… is outside the folders the person lets Cellucid use…" | Add a folder that holds the file: in Claude Desktop under Settings > Extensions > Cellucid, elsewhere with `--folder` ([above](#folders-an-agent-may-use)). |
| "No folder for the results is chosen yet…" | Tell the agent where to put them, or start the server with `--folder`. |
| "The unseen page ended … the steps made in it are gone…" | No history of the page was kept: have the steps done again, or go on from a session file. |
| "… could not go on with the history it had kept…" | The steps are not said to be lost: the sentence says what the page could not read or open. Ask the agent to go on with the kept history (`history_saved_list`, then `history_saved_open`), once the dataset is open. |
| "… is not read: … external link …" (or external files, a virtual dataset) | The file keeps data in another file ([above](#folders-an-agent-may-use)): write it again with its data inside it, for example with `anndata.read_h5ad(…).write_h5ad(…)`. |
| "No window can be opened from here…" | The computer has no screen: have the session written, and open it on one that has. |
| "Cellucid does this only on the person's word…" | The agent wanted something you must allow, no window shows a card, and the app did not ask you or you closed its question. |
| "The Cellucid viewer page did not take the call…" | The page is older than the package: reload it. |
| "The Cellucid viewer's page went…" | The page was reloaded or closed during the call; the agent reads the history before trying again. |
| "The agents folder … is not this user's alone…" | Another user owns the folder or others may write in it: `chmod 700` it, or set `CELLUCID_AGENTS_DIR`. |
| The app lists no Cellucid tools | Quit it and open it again (in a terminal: in a new window), so that it finds a `uvx` installed meanwhile. Claude Code keeps a start that failed as failed for some minutes: `/mcp` > **Reconnect** tries again at once. In Codex and ChatGPT, give `[mcp_servers.cellucid]` in `~/.codex/config.toml` the whole path of `uvx`, as [the setup page](https://app.cellucid.com/setup.md) does. Then check the app's MCP log (stderr carries everything `cellucid mcp` says; stdout is the protocol). |

## Related

- {doc}`../g_api_reference_coverage/api/cli` (`cellucid mcp` and its options)
  and {doc}`../g_api_reference_coverage/api/mcp` (`cellucid.mcp.run_mcp`)
- The R side: {doc}`../../r_package/d_viewing_loading/09_local_agents_mcp`
- The web app's agents (the chat bar, Claude and ChatGPT through the
  connector, permissions): {doc}`../../web_app/g_agents/index`
- How it works: {doc}`../../web_app/p_developer_docs/31_local_agent_connection`
