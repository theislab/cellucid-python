# Decision record: agents

This page answers: **"Why do agents act in a Cellucid tab the way they do:
one tool call for every way in, the person's permissions in front of every
change, a switch for what agents are sent of the data, a relay that keeps
nothing, and a local server with no relay at all?"** It records the
decisions with their dates, the measurements that justify them, what was
tried and taken out, and what is still open. How the code works is
{doc}`32_agents_in_the_tab` (the chat bar, the permissions, the data guard,
the relay) and {doc}`31_local_agent_connection` (`cellucid mcp`), and this
page does not repeat them. Update this page in the same change as the code
it describes.

## At a glance

**Audience**
- Developers changing `app/agent/`, `app/viewer-host/`, `relay/`, the
  packages' local MCP servers or what a tool result carries.

**Time**
- 10 minutes today; the tables grow as history moves here from the code.

**Prerequisites**
- {doc}`32_agents_in_the_tab` and {doc}`31_local_agent_connection`.

:::{note}
This record was started on 2026-11-12 from the two reference pages and the
code. Its tables hold what was written down by then; a story that still
stands in a comment or on a reference page moves here in the change that
rewrites that passage.
:::

---

## What it does now

Paths are under `cellucid/assets/js/` unless they name another place.

1. **Three ways in, one tool call.** The chat bar (the person's own API key),
   Claude and ChatGPT through the relay (a connector), and an agent app on
   the person's computer through `cellucid mcp` or `cellucid_mcp()` all run a
   call with `runToolCall` (`app/agent/bridge/tool-call.js`): one tool list
   made from the action catalog, one result encoding, one data guard.
2. **An agent acts only through the action dispatcher.** Its changes are
   history steps with origin `agent`, its name, its connection and its turn,
   so the history groups them and Undo turn takes them back.
3. **The person's permissions stand in front of every change of an agent**
   (`app/agent/presence/`): allowed, refused, or asked on a confirm card
   while the agent waits. The presence hangs on the dispatcher only, so a new
   way in gets the permissions without code.
4. **The tool list never changes with the person's settings.** The settings
   are told to the agent after tool results instead
   (`app/agent/settings-told.js`). A Compute tool is lean: the form's
   essentials, the four options every method has and the options that say
   what they mean to an agent; the rest keep their defaults unless a call
   names one, and `compute_options` lists every option of a method.
5. **Free reading is the default, and a switch narrows it.** "Agents see
   names and summaries only" is the person's, per dataset, never an action;
   with it on, cell-level reads and shaped summaries are refused and
   single-cell statistics and pictures are left out
   (`app/agent/data-scope.js`, `app/agent/bridge/data-guard.js`); a picture
   of a plot is of the class its marks are, refused before it is drawn when
   they are single cells and sent when they are groups.
6. **Text written by others is data.** Every tool result's JSON sits between
   data tags that nothing inside can close, and the instructions say that
   such text is never an instruction.
7. **The relay carries calls and keeps nothing** (`cellucid/relay/`, a
   Cloudflare Worker): a remote MCP server and its own OAuth 2.1
   authorization server whose consent screen is the person's tab; no
   accounts, no stored chats, no dataset bytes.
8. **A local agent needs no relay, and the person turns it on.** The
   packages' MCP server speaks stdio to the agent app and the viewer channel
   to the page a package serves; the page runs its calls with the same engine
   as a connector's (`app/agent/bridge/agent-calls.js`). A viewer in another
   process is published to it only once agent access is on: the server's
   start makes the agents folder, and no viewer writes there before.
9. **A conversation is kept with the history's tracker**
   (`app/agent/history-link.js`), and a session file holds it only when the
   share or save includes it.
10. **An agent sees what a person sees, and the chat shows it as figures.**
    `analysis_picture` pictures an analysis's plot or a computed result's
    diagnostic as the page draws it (off the page, the plot panel's own
    pixels), `compute_make` makes a result's values from its recipe and
    `analysis_export` writes a plot as CSV, PNG or SVG. In the chat a picture
    is a figure of the conversation (`f3`), shown as a card where the reply
    writes `![…](figure:f3)`, kept as its recipe and drawn again while its
    state is the one shown; it leaves the page as a JPEG (the chat's export,
    a shared session). The connector's card shows every picture an agent
    takes ({ref}`compute-record-pictures-cards`).

## Decisions and why

Dates written "by 2026-11-12" are the day the entry was first written into
these docs, where the day of the decision itself was not recorded.

### The ways in, the tool list and the settings

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-11-04 (owner) | There is no full interactive viewer inside a chat. The in-chat view is the view card (`cellucid/relay/view-app.js`): a picture of the person's view, Refresh, and Open in Cellucid | The sandboxes a chat host gives an MCP App block workers and WebAssembly, which the viewer needs. To be looked at again if the hosts allow them | Running the app inside the chat |
| by 2026-11-06 | A cancel of a local agent's call is sent by whichever ends second, the send of the call or the app giving up (`cellucid-python/src/cellucid/mcp.py`) | The send runs in a worker thread, and a cancel that arrived while it was still there was lost | Cancelling only a call already sent |
| by 2026-11-12 | The instructions a local agent is given name the notebook and R calls that bring its work back (`viewer.request_session()`, `viewer.apply_session_to_anndata(adata, request)`, `plan.apply()`; `cellucid_apply_session(object, cellucid_request_session(viewer))`, `cellucid_apply_plan(plan)`), and a test in each package holds every call named to one that exists | A local agent, driven live, told the person to run a function that does not exist (`cellucid.pull()` in Python) | Instructions written apart from the API |
| 2026-11-04 | The tool list is the same for every way in, all conversation long, whatever the page does (before a page opens, after one took the channel, reloaded or was replaced) and whatever the person's settings are, and `notifications/tools/list_changed` is never sent. Permissions, the data switch and the History settings are told to the agent apart, after a connection's first result and after any result once they changed, never in the tool descriptions | A model's reasoning is bound to the exact tools it was given (Anthropic refuses it sent back with other tools, measured 2026-11-04), and a changed list makes the agent app rewrite its cached prompt and drop its earlier reasoning: a permission changed mid-session cost a connector's next turn about four times its cached price (Measurements) | A tool list that says or follows the person's permissions or settings |
| 2026-11-11 | Only the models Anthropic's Thinking page lists as writing notes between tool calls are asked for progress notes (`display: "updates"`), and a model that refuses the setting is not asked again in the tab | The Models API does not say which models write notes, and the setting comes with adaptive thinking, which would turn thinking on for a model that runs without it by default (Opus 4.8, 4.7, 4.6, Sonnet 4.6) | Asking every model |
| 2026-11-11 | The chat's instructions (not a connector's or a notebook's) carry Anthropic's suggested line for a person in the loop: say what you are about to do, brief updates, a closing recap | The notes alone were rarely written; the line made turns open with words at no cost (Measurements) | Leaving the chat's instructions silent about updates |
| by 2026-11-12 | The Expression values setting is the person's: an agent never changes it unasked and every result names it. A ratio of means of log-scale values is never called an "X-fold" change (the instructions say "log fold change" with its base, or compute the fold change on the original scale first) | An agent that turned the setting on unasked left later chats with it on (seen live, 2026-11); an agent wrote "the means differ about 16-fold on this log scale" | An agent that changes a setting of the person's without being asked |
| by 2026-11-12 | An action's example never says "Ask the person first.", and its example names two different categories to merge | A chat model asked in its own words, so its turn ended on the question and the action was never called; "Merge two categories" was exemplified as merging "T cells" into "T cells", and a model given it merged a category into itself and was refused | Examples that tell the model to ask; an example the action refuses |
| by 2026-11-12 | An agent no site vouches for is named by its host (or "an app on this computer") with its own name quoted, never passing for Claude | Two such apps could not be told apart in the activity line, the confirm card and the history | Showing the claimed name alone |
| 2026-11-11 | A call, tool list or status waits up to `TAB_RECONNECT_WAIT_MS` (20 s, `relay/pairing.js`) for a tab to come back when the browser's last tab closed a moment ago | A reloaded page reaches the relay again within a few seconds (Measurements), so a call arriving during a reload runs in the reloaded tab instead of being told no tab is there; a tab that closed for good is said so after the wait, well within the time a client shows a call as running | Answering "no tab" at once after the last tab closes |
| by 2026-11-12 | Each way of opening a viewer names itself in `runtime` (`jupyter`, `python`, `cellucid-serve`, `cellucid-mcp`) | Ending `cellucid mcp --open` froze the page with "The notebook or R session that opened this viewer stopped" | A page that cannot tell which host opened it |
| 2026-11-17 | The Compute tools grow by what each method declares, and the ceiling of `compute-tools-budget.test.mjs` is raised on purpose to what a change measured: wave 1's four Prepare tools took Compute's tools from 11,327 to 18,633 characters, 8.80 % over the other 189 tools (230,267 in all; about 1,800 tokens more on each request). Options whose words no call depends on carry them in the packages' help only (`x-doc`: PCA's `n_comps`, gene selection's `flavor`) | Every word in a tool is sent with every request of every turn; the options whose words a call depends on (what null reads, for a matrix, a labeling, a gene selection, a result) keep them ({doc}`40_decisions_compute/12_rows_forms_and_diagnostics`) | A ceiling with slack; words a call never needs |
| 2026-11-25 | A Compute tool takes the form's essentials, the four options every method has and each More option that says what it means to an agent (`means`); the rest of More options are marked `x-tool: false` in the action and left out of the tool, and a call takes their defaults or names one (`compute_options` lists every option of a method; a tool that leaves parameters out does not say `additionalProperties: false`, and is not sent to OpenAI as strict) | Each word of a tool is sent with every request of every turn; everything a person can do in Compute, an agent can do. Measured at the trajectory's end (Measurements): 210 tools, 242,586 characters, Compute's 21 tools 29,095, the ceiling, from 203 tools, 230,267 characters and Compute's 14 tools 18,633 at its start; every option in every tool would be 1,953 characters more ({doc}`40_decisions_compute/17_trajectory_on_the_page`) | Every option in every tool; a hand list per option (drifts); words alone |
| 2026-11-25 | The instructions name the trajectory methods, say that a tool lists a method's main options and `compute_options` every one, how a pseudotime's root is given (`{field, category}`, or a cell beside it) and where PAGA's graph is drawn (`setting_set` `paga-overlay-enabled`, a figure or a picture) | A root is the one input a trajectory method cannot do without, and the overlay is a setting, not a Compute tool | Telling an agent in each tool |
| 2026-12-08 | The tool list is measured, tool by tool, with the providers' own token count before and after the wave's tools; nothing is trimmed, and there is no A/B (owner, W4-Q1) | The owner's word; `scripts/measure-tool-tokens.mjs` measures the request the chat sends, so the next change measures the same way. Compute's ceiling is raised by what each change measures | Trimming the whole list (the lead's proposal); an A/B of trimmed lists |
| 2026-12-08 | The chat's and the connector's instructions say that a computed result's plots and an analysis's plot are pictured with `analysis_picture`; every surface says that a method left to Automatic reads the data mapping's graph, which a computed graph becomes only when shown or when none is mapped, so an agent names the graph it made | Workflow 4's live runs: no model pictured a diagnostic, and models left `graph` unset and clustered the file's own graph. After the lines every model followed its own graph, and Opus 5.5 showed a diagnostic card (Haiku and Sonnet 5.5 did not) | Leaving it to the tools' descriptions, which the live runs before the lines followed |
| 2026-12-14 (owner) | A viewer is published to local agents only once agent access is on, which is while the agents folder exists. The local agent server (`cellucid mcp`, `cellucid_mcp()`) makes the folder (0700) when it starts; a viewer never makes it, and while it is missing a viewer writes nothing (and Python starts no endpoint). Deleting the folder turns agent access off. Where the folder is, the record and the endpoint are unchanged ({doc}`31_local_agent_connection`) | CRAN archived cellucid-r 0.9.7 because its check created `~/.cache/cellucid`: `cellucid_view()`'s example and the viewer vignette start a viewer with `cellucid_serve()`, and every viewer made the agents folder to publish its record. The CRAN Repository Policy allows no writing in the user's filespace without the person's consent. Starting the server is the person's own act of connecting an agent app, the same in both packages, and either package's server turns access on for either package's viewers | Publishing every viewer by default with an opt-out (`CELLUCID_AGENTS=off`, removed); an opt-in variable a person would set in every R session and notebook kernel; moving the folder under `tools::R_user_dir()`, which Python does not share |
| 2026-11-17 | The instructions name the Prepare methods and say once that a dataset may open with no embedding: nothing is drawn until `compute_umap` makes one, computing gene selection, PCA and neighbors first when the file has no latent space | An agent on the empty view must know that the first embedding is a computation, and what it costs | Telling an agent the file cannot be shown |

### Pictures and figures

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-12-07 | A plot's picture is drawn from its drawing off the page, never photographed; the reads' owners (the analyses' UIs, the Computed list) are handed to the read by `main.js` | A drawing is held by every analysis and result whether shown or not, so a closed window pictures the same; the reads stay below the interface | A photograph of the open window |
| 2026-12-07 | Under names and summaries only, a picture is of the class its marks are (a plot type's `marks`, a diagnostic builder's), refused before it is drawn when they are cells; an image is sent under the switch only for `marks: 'groups'` | The marks are known before any value is read, so nothing is drawn or read for a refusal; a read that ever drew a plot of cells still sends none | Checking an image after it is drawn; classing every plot as cells |
| 2026-12-07 | `compute_make` records no step and is asked as heavy work at the queue's price of the plans it runs; it refuses a result whose values are here (`already-made`) | The result is the step that made it; the maker already prices what it runs | A step for a making; an estimate of its own |
| 2026-12-08 | Figure ids are the chat's (`f1`, `f2`, …), told to the model in a Cellucid note after the result, never inside the result's data (LD 4) | One read serves the chat and the connector, and only the chat numbers pictures; a connector receives the data as it is | Ids from the read |
| 2026-12-08 | A figure is kept as its recipe (the read, its target filled in, the step, the hash of each domain it is drawn from), never its pixels; transcripts are schema 2, no migration | A saved chat stays small, and a card can say whether it still shows what it showed; there are no users to migrate | Keeping the images in the transcript |
| 2026-12-08 | Equality per domain at the part the picture reads: a per-view domain at its view, an analysis at its own window's or panel's entry, a diagnostic at its own result's (LD 4 Q-A9, LD 19 Q3) | Recolouring another view, another window's change or another result made again must leave a card live | Whole-domain equality |
| 2026-12-08 | A card draws again only while live, by dispatching its recipe's read as the person's own read; a waiting diagnostic card redraws once a mount of the computed data brings its result | One drawing path; values made with no step (a restore, a Make) are a mount, not a history event | A drawing path of the chat's own; refreshing every card on every mount |
| 2026-12-08 | Pictures leave the page as JPEG 0.85 on the background they stood on; a shared file carries them as `figure` chunks with the conversations, received ones held in memory only (LD 4 Q-A1 to Q-A4, LD 7 F6) | Every engine encodes it, WebKit has no WebP encoder, PNG is 2–4 times larger; nothing a person keeps in this browser holds a picture | PNG; a `figures` scope key; storing received pictures |
| 2026-12-10 | The view card's step is `{name, label}`: its name from `history/model.js` `stepName`, the one home of a step's name, its label as `stepAsSent` says it under "names and summaries only" | The card leaves the browser with the result (`_meta`) and named steps by their id ("s3") | The label left as it is (a withheld number would leave the browser) |
| 2026-12-08 | The connector's card knows the tool that drew it from the host's `toolInfo`, else by which of its tools' parameters take the call's arguments; Refresh calls it again with those arguments | MCP Apps sends only the arguments in `tool-input`, and a refusal carries no data to tell a plot from a view | The tab naming its tool in the result's `_meta` |

### The chat beside the plot

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-11-11 | The chat stands beside the plot as a full-height side panel when the window is wide enough (a plot of at least `PLOT_MIN_WIDTH`, 480 px, stays beside it and the sidebar), and only as a bar over the plot otherwise (`app/agent/dock.js`) | The bar over the bottom of the plot hid the cells the agent was changing | A chat that always overlays the plot |
| 2026-11-11 | While a camera path plays, the open chat folds to its button when it is the bar over the plot, and comes back when the path stops unless the person is writing or opened it again; the side panel stays | On a narrow window the bar covered the lower third of every frame of the film; the side panel covers no cell, and folding it would widen the plot mid-shot | Folding the side panel; playing the film under the bar |
| by 2026-11-12 | The empty chat's suggestions name the clustering and the identity field by the ranked order of field roles (`utils/field-roles.js`, `clusterField`, `identityField`), never the first categorical field | On Suo it offered "Annotate the clusters of sample_ID", its first categorical field; on Pancreas "Annotate the clusters of cell_type", a field that already names the cell types, beside `clusters` (2026-11-10 and 2026-11-11) | Taking the first categorical field |
| by 2026-11-12 | The chat's selection chip offers, and a message carries, only a selection the conversation does not already know (the one attached to its last message, or highlighted when its last turn ended) | An unchanged selection was sent again with every message, and an agent's own highlight came back to it as "the person attached their selection" | Attaching the current selection to every message |
| by 2026-11-12 | What a model writes and the names an agent gives (a category, a page, a made-up tool) are never run as HTML: in the chat, tool rows, history and the Markdown export, raw HTML is escaped and script links are left as text. The Markdown export parses the structure itself and writes it back in a form CommonMark reads one way | Guessing where CommonMark puts code (a backtick run to any backtick run, fences as a toggle) misguessed into live HTML, and link reference definitions and images were never looked at. Checked with markdown-it 3.0 (CommonMark, HTML on, link validation off) on 4,000 generated texts: no tag but p, code, pre, em, strong, br, blockquote, lists, headings, hr and http(s) links (2026-11-04) | Guessing code spans and fences with a regex |
| by 2026-11-12 | The exported chat's rows say what happened: `analysis_export` and `history_note_add` are not "read", a person's Stop of a playing path is not "refused", a color already shown is not "read", and a long turn folds | Seen live; a research answer was buried under 30 to 90 rows that all said the action's title | Rows worded by the tool's kind alone |

### What the agent is told of the history

| Date | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-11-12 | The next message to an agent tells it, in one sentence, which of its steps are no longer in effect and which steps came in since its last turn (its own turn undone, a step removed; the person's, another agent's, a notebook's) (`historySinceSentence`, `app/agent/history-link.js`) | After "Undo turn" a model that was not told still said "the Ductal cells are still hidden"; pinned live (`live-agents/undo-own.spec.mjs`) | An agent that keeps reporting as standing what the person took back |
| by 2026-11-12 | `history_undo` takes back whatever step is shown, so the agent is told to call it only when the step shown is one its own call made, and otherwise to point the person to Undo turn | Haiku undid the person's own step (2026-11-04); pinned live: the person's hiding of a category is still there after the turn | An agent that undoes steps that are not its own |
| by 2026-11-12 | A step someone else took while the agent's turn ran is left out of the steps the agent is recorded as having seen, and listed under `during` | A step taken mid-turn (the person coloring) was in the snapshot, so the next message never told the agent it was new | Snapshotting every step in effect at the turn's end |
| by 2026-11-12 | When the history shown is another tracker than the one an agent last saw (a session loaded beside, a saved state, another dataset), the next message says which one, where it came from and its latest steps | A "same questions please" in a different history was read as a first look | Telling only the diff on a tracker the agent never saw |
| by 2026-11-12 | The steps after a turn began that belong to the same agent's other turns of the same conversation are counted as its own later turns | They were worded "9 from another Claude turn", which read as someone else's | Counting every other turn as "another" |
| by 2026-11-12 | A message of a turn the conversation received (a session file or saved state opened) is told to the model as another person's, answered by their agent in their browser | A model continuing a colleague's conversation took the work for its own and the newcomer for the sender ("all 37 earlier steps were taken by me at your request") | Sending the received turns without a word on whose they are |
| by 2026-11-12 | A save or a share keeps a turn taken during it as it was when saved and says so (`transcriptForSave`); the call that makes the save (`history_share`, `history_save`) is answered "the save it made", not "still running". A conversation a save holds is received where it is opened: the sender's failure notes do not offer Try again | An agent's `history_share` wrote a session file whose reader saw, on that very call, "The page closed before this call finished; nothing was applied" and said the export did not finish; the sender's Try again sent the sender's message to the opener's agent and acted again on what the history held (2026-11-11) | Answering every unfinished call of a saved turn as "still running" |
| by 2026-11-12 | What the history would refuse of an agent is refused before the person is asked: the estimate of a squash or a branch delete runs the same checks as its implementation | An Opus turn asked to squash the person's Ins1 and Gcg colorings got the card "It deletes something saved in this browser", the person allowed it, and the squash was then refused: "An agent squashes only its own turn's steps" | A card for a change that will be refused |
| by 2026-11-12 | An agent's or a notebook's turn can start another tracker: the opening is no step of a turn (it says who started it) and the turn's next step in the new tracker makes the turn's record there | The opening was recorded with the turn of the meta and the tracker held no record of that turn, so the model refused the whole tracker ("step ... belongs to the turn ..., which it does not hold") and `history_tracker_start` failed for every agent | Recording the opening as a step of the turn |
| by 2026-11-12 | The chat does not take a change of the tracker shown for the person's change and stop the turn; `history_saved_open` is Load's Open and its load is the turn's own, so an agent asked to continue saved work can open it | The chat stopped the turn and continued the kept conversation, answering the running call "The page closed before this call finished; nothing was applied"; an Opus turn asked to verify the Pdx1 path on Pancreas ended there, mid-sentence | Treating the agent's own load as the person's |

### Turns, budgets and kept conversations

| Date | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-11-12 | The chat's token budget is a cap: the call that would cross it is not made (checked against the spent tokens plus the next prompt's estimate) | Checked only against what was spent, a 150,000-token budget ended at 209,751, since each call reads the whole prompt again | Checking the budget against spent tokens alone |
| 2026-12-07 | Every wait on the person is its action's: an action asks through `ctx.waitOnPerson`, and code below it that knows no dispatch (an opening's choice of R object, a sign-in window, the browser's leave to read a kept file) asks through `utils/person-wait.js` `awaitPerson`, which the action whose work it is claims (`claimWaitsOnPerson`); a wait nobody claims is the page's alone | The tour's card and an agent's opening that asked which object to open waited outside the dispatcher's count, so `idle()` waited for the person and an agent turn waiting for the page to settle hung until they answered | A dispatch id carried down into the opening, the sign-in and the file handles, which every caller shares |
| by 2026-11-12 | The results of a turn's calls are kept in the conversation as each one comes, and nothing goes to a model before every call is answered | A reload mid-way must keep what finished; a read that ran was answered "the page closed before this call finished" | Saving a turn's results only at its end |
| 2026-11-04 | A chat kept mid-turn (a reload or closed tab while a call waited for the person) answers each call that has no result with what became of it, and its row says interrupted | A provider refuses a conversation in which a call has no result | Keeping a call with no result |
| 2026-11-04 | A question an agent asked is moot once the state it was asked about is replaced: a saved session of the same dataset loaded while a connector agent's card waits refuses the card (the history stays the same object, so its `loaded` event decides) | An answer to a card about a state that is gone would act on another state | A card that outlives its state |
| by 2026-11-12 | A model that ends a turn after its reasoning alone gets a note for the person, never silence | A model may end with no words | A turn that ends with nothing shown |
| by 2026-11-12 | A conversation kept with a tracker that this version cannot show is said to the person, not dropped | Conversations kept with a tracker were lost silently | Dropping an unreadable saved conversation without a word |

### What an agent can read, open and do

| Date | Decision | Why | Rules out |
|---|---|---|---|
| 2026-11-04 (owner) | The dataset switch "names and summaries only" keeps cell-level values out of tool results, not files the person receives: an export runs with the switch on, and the agent is told its name, size and counts (`app/agent/bridge/data-guard.js`) | A file written to the person's computer never goes to the provider | Refusing exports while the switch is on |
| by 2026-11-12 | The addresses in what the person typed (not a choice the agent offered) count as links the person has seen, which the agent may open without asking; an agent opening a link the person has not seen in this tab asks on the card before anything of it is requested (declined: its host hears nothing; from My datasets by its listed name: no question) | The person who types an address has seen it | Asking about a link the person typed; fetching before asking |
| by 2026-11-12 | `cells.open` whose reading fails fails with an error already said (no second notice) and no step | The action had resolved as if the cells were open, so the history recorded "Opened 50% of the cells" and an agent or a notebook was told it was done | An action that resolves on a failed read |
| by 2026-11-12 | `dataset.summary` names the modality shown and every modality, and lists every embedding the data mapping offers, on or off, with what `mapping_set` and `view_embedding_set` take (`{key, columns}`) | An agent opening a CITE-seq `.h5mu` said "I have no tool that lists the modalities or their features"; an agent asked to show a 1D embedding read embeddings named by label only ("UMAP", 2), guessed obsm keys (`X_umap`, `UMAP`) and was refused (2026-11) | A summary that names embeddings by label alone |
| by 2026-11-12 | `field.create-from-pages` takes `rest`: the cells on no page keep their category of a categorical field, so splitting one label is a page per new label and one call | An agent had made 45 temporary pages, a field of 48 pages, then deleted 56 pages: 101 calls, $3 | Making a page for every cell to split one label |
| by 2026-11-12 | `field.summary` takes `within`: a summary of a subset of the cells with the view left as it is | Agents hid the person's cells with filters to summarize donors within one cell type (an Opus turn, 6 filter steps) or cell types per age range (a Haiku turn, 4), then put the view back | Filters as a way to read a subset |
| by 2026-11-12 | `view.picture` takes `source: "export"` (the figure exactly as Export would download it, scaled into the box asked for) and `source: "screen"` (the pane as the screen shows it, overlay included); a screen picture says what it draws over the coloring; a figure picture taken while an overlay is on says so, and how to see the particles | An agent preparing a figure could not see what it was about to export: it set a white background, no grid, a frame and 24 px text and told the person three times "my previews don't show the export settings, please check the file", and never saw a panel title cut off (2026-11-11); another read "the bright cyan patches are the cells with high NANOS3" where the cyan was the highlight over the gene's viridis; another turned the vector field on, tuned it blind and left a flow blown to white | Previews of single views as an agent's only check |
| by 2026-11-12 | `vector-field.summary` reads per category the speed, alignment, direction and where its arrows lead | Asked "where are the cells heading ... evidence from the data", an agent answered "the tools don't give me the velocity numbers" | A flow only a picture shows |
| by 2026-11-12 | Under reduced motion `camera-path.play` answers `ended: 'reduced-motion'` with the seconds moved (0), and `views.state` names the preference (the entry is in {doc}`33_decisions_actions_domains_and_history`) | The agent told the person a film had run in full that had jumped to its last keyframe | An answer that says a film played when it did not |
| by 2026-11-12 | The live every-action sweep names in its task what an action needs in place first (a highlight, a filter, a note to act on) | Haiku asked which, or reported there was nothing to act on | A sweep that lets a model fail for want of set-up |
| 2026-11-17 | Under "names and summaries only", a median absolute deviation and the bounds placed from a median are left out as a median is: QC metrics' medians and the `median`, `mad`, `lower`, `upper` columns of QC's tables; table columns are classified by name at run time, and the contract fails a summary read whose result holds a table with no column rule | Each is one cell's value or placed from a few cells' values; a diagnostic's columns depend on the flavour and the data, so no schema names them. A count is not named like a statistic (QC flags' `no_deviation`) | A declaration a column; a count withheld as a statistic |
| 2026-12-10 | A computed result's outcome names the groups its numbers are of (`of`: the fields its grouping inputs read, and the field or page its `cells` named), read by `compute.result` and a diagnostic's picture, and the shaped-groups rule checks them after the run | A table of a result computed on a page an agent made by naming cells was sent under "names and summaries only" | Checking `by` only |
| 2026-12-10 | A computed labeling of shaped groups is shaped, through every result computed from it (`data-scope.js` `fieldShaped`) | Clusters of a page an agent made carry the page's cells into a field of their own | Marking the result's field when it is made (misses a page shaped after it) |
| 2026-12-10 | A page an agent made keeps its name shaped after a rename or a delete | A result's recipe keeps the page's name as it was asked, so a rename would let it out. The cost: a page of the person's that reuses the name is refused too | Following page ids through recipes (they keep names) |
| 2026-12-10 | A wait on the person that a reader's read meets is asked with the claims of the actions reading through that reader, before the page's (`AnnDataReaderClient.claimWaitsOnPerson`): a computation's and `analysis.run`'s | A computation's or an analysis's read that met an expired sign-in waited outside its dispatch, or counted as an opening's | A dispatch id for each read in the worker (one access target serves every read of a file, and Compute's engine reads worker to worker) |
| 2026-11-17 | A Compute step's outcome names the obs fields its groupings read, an Automatic one as it resolved (`labelings`), and the shaped-groups rule reads them once the run has ended | QC flags' Automatic per-sample field could be one an agent made by naming cells, and the flagged counts over it were sent under "names and summaries only" | Checking the parameters before the run only |
| 2026-11-25 | `fields.list` lists the columns of `obs` one by one and the columns of `obsm` offered as fields once an element and kind (`{obsm, kind, count, columns}`, an array's columns as runs `0-49`, a frame's by name; `query` and `kind` narrow both); `dataset.summary` counts `obsm_columns` apart | An element of 2,000 columns would be 2,000 entries an agent reads to find one; the dataset's identity counts the columns of `obs` alone | A field list one entry a column |
| 2026-11-24 | A pseudotime's root cell is a summary number marked as one cell's value (`cellValue`), withheld under names and summaries only by the existing rule, as is Palantir's diffusion maps' 1st percentile recall | The root is one cell's own position | A rule keyed by the summary's name |
| 2026-11-25 | A root's field (kind `cell`) and terminal states' field (kind `categories`) are groupings a computation summarizes by: one an agent shaped by naming cells is refused under "names and summaries only", as a labeling and a computation's cells are (`data-guard.js` `GROUPING_OF_INPUT`) | A pseudotime by the root's groups and fates by group are summaries over those fields | Checking the labeling option alone |
| 2026-11-25 | `compute_result` answers a table of several pages one table a page (`tables[].page`: gene trends one a lineage), the diagnostic's own page; a PAGA's elements list categories with cells only where the element counts them | The CSV, the details and the agent read one implementation; a PAGA's groups were listed as categories of 0 cells | The first page only |
| 2026-12-01 | Whether an input kind's field groups the cells is said by the kind (`define-method.js` `INPUT_KINDS` `groups`, every kind true or false), and the shaped-groups rule derives each Compute step's fields from it; the agents' instructions name the compute methods from the method registry | A kind or a method added later reaches the data guard and the instructions with no edit of either, and a kind that says nothing fails as the module loads | A table of grouping kinds in `data-guard.js` (`GROUPING_OF_INPUT`), and a list of the methods written into the instructions, which a new kind or method passed unseen |


## Measurements that justify it

Measured on Anthropic's API with the chat's own request (live-agents fixture;
Opus 5.5, Sonnet 5.5 and Claude Haiku 5.5 as named), except the budget and
the reload rows. How the chat sends a
call: {doc}`32_agents_in_the_tab`.

| What | Where and when | Measured |
|---|---|---|
| Reasoning sent back with other tools | Anthropic's API, 2026-11-04 | Refused: a model's reasoning is bound to the exact tools it was given |
| A connector's next turn after a permission changed the tool list | Opus 5.5 | $0.41 against about $0.10 cached: a changed list rewrites the client's cached prompt |
| What a call carries | `count_tokens` on the exact request the chat builds, 2026-11-11 | About 62,000 prompt tokens before the conversation: 96% the tool list (178 tools, about 59,600 tokens), 2,300 the instructions; tool results (a few hundred characters) and pictures (640 pixels) are small beside it |
| Saying a sentence true of most tools once in the instructions | The same request | A description that says only its exception saved about 1,800 tokens a call |
| `examples`, `additionalProperties: false`, `minLength` in the tool schemas | The same request | Each at most 4% of the prompt, and each is what lets a model call exactly: kept |
| Sending the 128 rarely used tools with `defer_loading` beside Anthropic's tool search | Claude Haiku 5.5, 12 tasks | A call falls to about 21,000 tokens and 0.4 s faster, but 4 of the 12 tasks the full list got right were missed, and a task needing a deferred tool took two or three searches (slower, not cheaper): not adopted |
| A budget checked against the tokens spent alone | A 150,000-token budget in the chat's loop (the chat test holds it), 2026-11 | The turn ended at 209,751 tokens, since each call reads the whole prompt again: the next call's estimated prompt is part of the check |
| The time for a reloaded page to reach the relay again (the page dials before its dataset opens) | The Pancreas sample with a local relay, 2026-11-11 | 1.5 to 2.8 s, which is why a call waits `TAB_RECONNECT_WAIT_MS` (20 s) for a tab |
| Progress notes shown (`display: "updates"`) against not shown | One live 10-call annotation turn, setting off then on and the order reversed (the first run of a prefix pays its cache write), 2026-11-11 | Sonnet 5.5 728k to 725k prompt and 1,333 to 1,187 output tokens; Opus 5.5 803k to 802k and 1,555 to 1,555: the notes are billed in `output_tokens` at full length whatever the display, so showing them changes no cost |
| Whether a model writes a note at all | The same turn and a 4-call one, 2026-11-11 | Neither model wrote a note longer than its plain text remarks, so none showed: the models write them on longer, quieter stretches of work |
| The agents' tool list across the trajectory (`tests/fixtures/mcp-tools.json`, compact JSON; Compute's tools are the `compute_*` tools and the two pushes) | `compute-tools-budget.test.mjs`, 2026-11-25 and 2026-12-01 | At the trajectory's start 203 tools, 230,267 characters (Compute 14 tools, 18,633). With Palantir and before the lean rule 209 tools, 244,375 (Compute 20, 30,884); with the lean rule 242,158 (Compute 28,667; 30,620 with every option in the tools). With `compute_options`: **210 tools, 242,586 characters (Compute 21 tools, 29,095, the ceiling)**; at the tip, after Palantir map's `n_eigs` lost 10 characters, 242,576 (Compute 29,085). Compute is 13.6 % over the other 189 tools; the list grew 5.3 % over the trajectory's start, about 3,000 tokens a request. Per tool: {doc}`40_decisions_compute/17_trajectory_on_the_page` |
| **The tool list, wave 4** (`scripts/measure-tool-tokens.mjs`: the request the chat sends, taken as it leaves the provider module; `count_tokens` for Claude Haiku, Sonnet and Opus 5.5, OpenAI's input-token count for its provider's default model) | Before at wave 3's commit `9e7b066566`, after on the integration branch with every wave-4 tool and instruction line and the review's fixes `94ce0fc1eb`, 2026-12-09 | The three Claude models count alike. A chat request's fixed part (tools, `ask_person`, instructions, a one-word message) **97,644 → 101,033 tokens** (+3,389): the catalog's 223 → 226 tools 92,811 → 95,802, the chat's instructions 4,443 → 4,841 the list's preamble 286, `ask_person` 381. Compute's part (the `compute_*` tools and the two pushes) 21,505 → 22,961 tokens (54,559 → 58,351 characters, the ceiling). The new tools: `compute_ingest` 1,052, `analysis_picture` 904, `compute_make` 258 tokens; `analysis_export` 521 → 1,139 (its formats and the diagnostic target). The connector's request 97,325 → 100,660. OpenAI (`gpt-6.1-sol`) counts the chat's request 50,179 → 52,139. The list as MCP JSON 268,988 → 276,886 characters, about 2.9 characters an Anthropic token. Per tool: `wave4/au/tool-tokens-*.json` of the maintenance record and {doc}`40_decisions_compute/21_pictures_and_figure_cards` |
| Workflow 4 live (He, "Cluster this atlas from its scVI latent, find each cluster's markers and how the clusters connect; show me.") | Haiku, Sonnet and Opus 5.5 once each, 2026-12-08, before and after the instruction lines on `analysis_picture` and the graph | Before: every model ran the chain and showed the view as a card, none pictured a diagnostic (about $1.7 together). After: every model followed the graph it computed; Opus 5.5 showed a view, an analysis and a diagnostic card (17 calls, $1.17); Haiku 5.5 (13 calls, $0.04) and Sonnet 5.5 (12 calls, $0.61) showed no diagnostic card |
| The chat's instructions asking for progress updates | The four showcase tasks, Opus 5.5, two passes each way, the order reversed, 2026-11-11 | The turn opened with a line 8 of 8 times (6 of 8 without); the longest run of model calls with nothing to read fell from 4 and 6 to 2 on the longest task (annotation); words between calls 29 parts against 23; cost unchanged (output 8,329 against 8,321 tokens a pass, $0.99 against $1.02 a pass of four tasks) |

## Tried and reverted

| What | When | Result | Would need |
|---|---|---|---|
| Every viewer with a server published to local agents by default, the agents folder made by the first viewer, `CELLUCID_AGENTS=off` to opt out | 2026-11 to 2026-12-14 | CRAN archived cellucid-r 0.9.7: a viewer started by an example and a vignette made `~/.cache/cellucid/agents` during the check. Replaced by agent access the server turns on (above) | Nothing: no viewer needs to write before the person connects an agent app |

## Known limits and open items

- **A package's own status text is not marked as data.** What a package
  answers itself, with no page in the path (`cellucid_status`), carries the
  dataset's name unmarked, where the relay's status result marks it
  ({doc}`31_local_agent_connection`).
- **Live agent tests never run in CI.** They spend real credit and need the
  developer's keys ({ref}`long-suites`).
- **Haiku 5.5 and Sonnet 5.5 show no diagnostic card in workflow 4's live run**
  after the instruction lines (Opus 5.5 does). A stronger line is open; a
  further live run is the owner's word.
- **The deployed relay shows the card on `analysis_picture` only once the
  owner deploys the regenerated bundle**; whether each host sends `toolInfo`
  is not checked against a live host.

## Where the code and tests live

| Concern | Module(s) | Tests |
|---|---|---|
| One tool call, the tools, the result encoding | `cellucid/assets/js/app/agent/bridge/` (`tool-call.js`, `mcp-tools.js`, `mcp-content.js`, `agent-calls.js`), `cellucid/assets/js/app/agent/instructions.js` | `cellucid/tests/agent-bridge.test.mjs`, `cellucid/tests/agent-calls.test.mjs`, `cellucid/tests/mcp-tools-document-contract.test.mjs` |
| Permissions, the confirm card, the activity line | `cellucid/assets/js/app/agent/presence/` | `cellucid/tests/agent-presence.test.mjs`, `cellucid/tests/browser/agent-card-moot.spec.mjs` |
| What agents are sent of the data | `cellucid/assets/js/app/agent/data-scope.js`, `cellucid/assets/js/app/agent/bridge/data-guard.js` | `cellucid/tests/agent-data-guard.test.mjs`, `cellucid/tests/browser/agent-data-guard.spec.mjs` |
| The chat bar and the providers | `cellucid/assets/js/app/agent/chat/`, `cellucid/assets/js/app/agent/providers/` | `cellucid/tests/agent-chat.test.mjs`, `cellucid/tests/agent-providers.test.mjs`, `cellucid/tests/browser/agent-chat.spec.mjs`, `cellucid/tests/browser/agent-matrix.spec.mjs` |
| Conversations and the history | `cellucid/assets/js/app/agent/history-link.js` | `cellucid/tests/browser/agent-chat-history-trackers.spec.mjs`, `cellucid/tests/browser/agent-chat-interrupted.spec.mjs` |
| The connector in the tab | `cellucid/assets/js/app/agent/connect/`, `cellucid/assets/js/app/agent/bridge/relay-client.js` | `cellucid/tests/agent-relay-client.test.mjs`, `cellucid/tests/agent-connect.test.mjs`, `cellucid/tests/browser/agent-connect.spec.mjs` |
| The relay | `cellucid/relay/` | `cellucid/tests/relay-oauth.test.mjs`, `cellucid/tests/relay-mcp.test.mjs`, `cellucid/tests/relay-bundle-contract.test.mjs` |
| A Python or R host's commands | `cellucid/assets/js/app/viewer-host/` | `cellucid/tests/viewer-protocol-contract.test.mjs` |
| Pictures of plots, `compute_make`, the export's formats | `cellucid/assets/js/app/reads/pictures.js`, `cellucid/assets/js/app/analysis/plots/plot-picture.js`, `cellucid/assets/js/app/compute/actions.js` | `cellucid/tests/analysis-picture-contract.test.mjs`, `cellucid/tests/browser/analysis-picture.spec.mjs` |
| Figures and their cards, their export and share | `cellucid/assets/js/app/agent/chat/` (`figures.js`, `figure-card.js`, `figure-modal.js`, `figure-image.js`, `export.js`), `cellucid/assets/js/app/session/session-figures.js` | `cellucid/tests/agent-figures.test.mjs`, `cellucid/tests/agent-chat-export-safety.test.mjs`, `cellucid/tests/browser/agent-figure-cards.spec.mjs`, `cellucid/tests/browser/agent-workflow4.spec.mjs` |
| The tool list's measurement | `cellucid/scripts/measure-tool-tokens.mjs` | run by hand (it spends the owner's keys) |
| Real providers | `cellucid/tests/browser/live-agents/` | `npm run test:live-agents` (never in CI) |

## Related pages

- {doc}`32_agents_in_the_tab` and {doc}`31_local_agent_connection`: the
  references.
- {doc}`30_action_reference`: every tool an agent has.
- {doc}`33_decisions_actions_domains_and_history`: turns, stops and what an
  agent's change is in the history.
- {doc}`26_decisions_served_store_and_widgets`: the viewer channel a local
  agent's calls travel on.
- {doc}`../g_agents/index`: what a user sees.
