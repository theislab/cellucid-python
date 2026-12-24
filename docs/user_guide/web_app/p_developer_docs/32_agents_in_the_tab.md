# Agents in the tab: chat bar, permissions, data guard and relay

This page documents how an AI agent acts in a Cellucid tab: the one tool
call every way in goes through, the person's permissions and the confirm
card, the chat bar and its providers, where conversations meet the history,
what agents are sent of the data, the prompt-injection guard, and the relay
that lets Claude and ChatGPT reach the tab. The local way in (`cellucid mcp`)
is {doc}`31_local_agent_connection`; the actions an agent calls are
{doc}`29_action_layer_domains_and_history` and {doc}`30_action_reference`.
The user's view of the same machinery is {doc}`../g_agents/index`.

**Audience:** contributors changing `app/agent/`, `relay/`, an action an
agent calls, or what a tool result carries

**Time:** 30–45 minutes

**Prerequisites:** {doc}`29_action_layer_domains_and_history` (the
dispatcher, origins, turns, the history)

The code is the reference: `cellucid/assets/js/app/agent/README.md` and the
READMEs of `agent/bridge/`, `agent/chat/`, `agent/presence/`,
`agent/providers/`, and `cellucid/relay/README.md` state the same contracts
beside the modules.

---

## Three ways in, one tool call

```
 the chat bar             Claude / ChatGPT            Claude Code, Claude Desktop,
 (agent/chat/,            (connector: relay/ →        Cursor (cellucid mcp →
  the person's API key)    agent/bridge/relay-client)  viewer channel, 31_…)
   │ connection 'chat'       │ connection 'connector'    │ connection 'local'
   └───────────────┬─────────┴──────────────┬────────────┘
                   ▼                        ▼
        agent/bridge/tool-call.js  runToolCall({tools, name, args, agent, turn, connection, …})
          0. the arguments as the schema takes them: a JSON text read, an optional null left out (tool-arguments.js)
          1. the dataset's switch: refuse a cell-level read or a shaped summary (data-guard.js)
          2. getActions().dispatch(type, params, {origin: 'agent', agent, connection, turn, …})
               └─ the dispatcher passes every change to the confirmer (agent/presence/)
          3. the switch again (turned on meanwhile?), single-cell statistics and pictures left out
          4. outcomeAsJson → MCP content (mcp-content.js): the JSON between the data tags,
             a list of like objects as its columns and rows (result-tables.js)
```

Every way in runs a call with `runToolCall`: one tool list
(`bridge/mcp-tools.js` `mcpToolsOf`, from the catalog), one result
encoding, one data guard. The chat bar gives its model the everyday ones of
that list and a search for the others (below, "What a call carries"). An agent acts only through the action dispatcher:
its changes are history steps with `origin: 'agent'`, its name, its
connection (`meta.connection: {id, kind, client, host}`) and its turn, so the
history groups them, Undo turn takes them back, and a permission granted
"for this chat" or "for this connection" keys on the connection, never on a
way in.

Either way in works alone and both work at once: the chat bar needs no
connector, the presence needs no key or chat bar, and a failure of one (a
refused key, a provider down, the relay down, a tab never paired) leaves the
other working and says in one line what to do.

| Folder or module | What it is |
|---|---|
| `agent/index.js` | `initAgents` (from `ui/core/ui-coordinator.js`): the dock at the foot of the plot, the presence, the chat bar and the share choice |
| `agent/instructions.js` | One instruction text, `instructionsFor('connector' \| 'chat' \| 'local')`, and the page of it a local connection is given at once (`LOCAL_BRIEF`); a tool it names in backticks must exist (`tests/agent-bridge.test.mjs`) |
| `agent/bridge/` | One tool call (`tool-call.js`), the catalog as MCP tools (`mcp-tools.js`), a tool found by words and called by its name (`find-tools.js`), outcomes as MCP content (`mcp-content.js`), its lists as tables and back (`result-tables.js`), what every MCP server of ours says alike (`mcp-protocol.js`), what a result may carry (`data-guard.js`), the calls from outside the tab (`agent-calls.js`, for the relay and local connections), the relay's WebSocket and wire (`relay-client.js`, `relay-protocol.js`), the pairing (`tab-secret.js`), connect codes and the approval link (`connect-code.js`, `connect-fragment.js`) |
| `agent/presence/` | The dispatcher's confirmer: the person's permissions, the confirm card, the activity line, the notice of what agents send |
| `agent/chat/` | The chat bar: conversation, agent turn, context rule, keys, transcript, export, suggestions, the attached selection, the question with choices |
| `agent/providers/` | One module per model provider behind one contract (`contract.js`): `anthropic.js`, `openai.js`, `scripted.js` (browser specs only) |
| `agent/connect/` | Agents › Your AI app: the AI apps and what each takes once (`ai-apps.js`), the choice (`app-choice.js`), the connector's status line, approval dialog, Manage… |
| `agent/history-link.js` | The one module that knows both a chat and the history |
| `agent/data-scope.js` | The per-dataset switch "Agents see names and summaries only", the notice, and which groups an agent shaped |
| `agent/unseen-steps.js` | What an agent is told after a step no cell is drawn for (no embedding shown yet): it said what the plot shows while the plot was empty |
| `agent/while-opening.js` | What an agent is told with what it reads while a saved history opens and its results are computed again: it said that the work was gone from the plot |

## The person's permissions (`agent/presence/`)

The presence hangs on the dispatcher only (its events, `stop`,
`setConfirmer`); nothing in it knows the chat or the relay, so a new way in
gets the permissions, the confirm card and the activity line without code.

**The confirmer contract.** The dispatcher passes every change of an agent
(never a read, never another origin) to the confirmer as `{definition,
params, meta, signal, estimate, confirm, detail, stage, asking}`:

- `stage` `'start'`: before the action runs, with `estimate` (the owner's
  `provideEstimate`: `{ms, bytes, what}` from what this page measured, or
  null; with the estimates of the actions its run requires first added, each
  by its own owner, where the estimate names them in `requires`: the
  heavy-work card shows each, as an agent's Gene signature run shows the gene
  score of each set) and `confirm` when the definition asks before it runs;
- `stage` `'handler'`: from the implementation of a `confirmAt: 'handler'`
  action (`ctx.confirm(detail)`), once it knows the cost, with `detail` one
  sentence (a download's size); or, with `confirm` null, from any change's
  implementation that finds heavy work only while it runs (`ctx.heavy(estimate)`:
  the cells' totals of normalized values a mapping, a growth or a restore
  needs), with that `estimate` and `started` (the estimate the start was asked
  with): it is asked of `heavy` when its estimate is heavy and the start's was
  not, and allowed at once otherwise; any origin but an agent is not asked;
- `asking()`: called when the person is shown the card; subscribers hear
  `asking`, then `answered` (`allowed`), so the chat says it waits and the
  relay tells a waiting agent;
- the confirmer resolves `true` (the action runs) or anything else (the
  dispatcher refuses with code `declined`: "The person declined: …"). Without
  a confirmer, an action with `confirm` is refused (`needs-confirmation`).

**Kinds and modes** (`presence/permissions.js`, pure; this browser's
`localStorage` `cellucid:agent-permissions`). `PERMISSION_KINDS`: `change`
(anything in the tab: an undoable step, another dataset opened), `heavy`
(estimated at `HEAVY_MS`, ten seconds, or longer on this device and link),
the five `confirm` kinds (`writes-file`, `deletes-saved`,
`large-download`, `publishes`, `pauses-recording`), and the kinds an
implementation asks (`writes-dataset`: writing into the folder the dataset
was opened from, a save into a Zarr folder, never allowed by allowing files
to be written; `unseen-link`; `replaces-unkept`), each Ask, Allow or Deny;
the strictest of a question's kinds decides (`decide`). The modes are
presets: Ask before heavy or irreversible (the default: changes allowed,
heavy and irreversible asked), Allow everything undoable without asking, and
Read only. Deny refuses with one sentence the agent reads (`deniedSentence`).
No threshold is made up: heavy work is judged from the page's own
measurements against `HEAVY_MS`, the attention limit the gene read's time
target is set from.

**The confirm card.** Who asks (`activity.js` `agentLabel`: "Claude (chat)",
"Claude (Claude Desktop)", "Claude Code (local)"), what (the action's title;
its parameters under Details) and why (each kind asked about). Allow
**Once**, **This chat** / **This connection** (that kind, for that
`meta.connection`, until the page closes) or **Always** (the kind set to
Allow). A card never stays once its question is moot: the agent gave up,
the person pressed Stop on that turn, another dataset is shown, a saved
state was loaded over the history, the tab closed. The first card takes the
keyboard focus unless the person is typing elsewhere.

**The activity line.** One line per agent turn (connection + agent + turn):
while it acts, what it runs and Stop (the dispatcher's `stop` of that turn,
also while one of its questions waits: Stop withdraws the card); once done
with steps, Undo turn and dismiss. Two agents at once are two lines.

**Tool lists.** Every way in gets the same list (`mcp-tools.js`
`mcpToolsOf`, which takes no settings), and it never changes with the
person's settings: a model's reasoning is bound to the exact tools it was
given (Anthropic refuses reasoning sent back with other tools), and for Claude
5.5 models a changed list rewrites the client's cached prompt
({doc}`34_decisions_agents`, Measurements). The settings are told instead, in
one set of words (`settings-told.js` `settingsTold`: the permissions, the
dataset's switch, what the History settings leave out): to the chat's model
with the person's message after any of them changed (`chat/index.js`
`contextFor`), to a connector or local agent after its connection's first
tool result and after any result once they changed (`agent-calls.js`
`settingsNow`, `settingsToTell`).

## The chat bar (`agent/chat/`)

`initAgentChat({dom, actions, presence, computed})` (`computed`: the computed data's mounts, which a waiting figure card listens to). One message of the person is one
turn (`turn-<id>`): every step the agent takes in answer carries the turn,
the agent's name and the chat as its connection (`{id: <conversation>,
kind: 'chat'}`). `agent-loop.js` `runAgentTurn` runs model call → tool
calls (one after the other, in the model's order, a refused one not stopping the next, through `runToolCall`) →
results → …, with the effort, the token budget (checked before the next
model call and before a retry), Stop, waiting out a busy provider, and a
conversation too long.

- **Conversation** (`conversation.js`, pure, append only): `{id, createdAt,
  updatedAt, epoch, withheld, summary, messages}`; messages are `user` (`text, turn,
  at, context?, attached?`), `assistant` (`turn, provider, agent, model,
  parts, at, epoch, stop, usage?, otherCalls?`; parts `text`,
  `tool-call`, `opaque`, `progress`), `tool` (`turn, results: [{id, name,
  title, content, isError, step, summariesOnly?, code?}]`; `code`: why an
  action refused, `ActionRefused`'s code, kept and never sent) and `note`
  (`stopped`, `error`, `refusal`, `limit`, `empty`, `summary`, `saved`; never sent to a model).
  Nothing sent to a model is edited afterwards (reasoning and the prompt
  cache are bound to the prefix), with one exception, the person's: while the
  dataset is set to names and summaries only, results from before are sent
  without what the switch withholds. Turning the switch on or off starts a new
  epoch (`keepEpoch`; `withheld` is how the last call was sent), and so does a
  provider that refuses its earlier reasoning (the failure kind `reasoning`):
  a model is sent only the reasoning of the epoch it is in. A turn with a
  `refusal` note (the provider's safety check stopped its reply) is left out
  of what is sent after it, one sentence in its place (`DECLINED_TOLD`), and
  none of the declined reply's calls is run.
- **Context rule** (`context.js`): the budget is the model's own window. A
  conversation that would not fit is summarized once, at the start of a
  turn, by the same model; a new epoch starts. The last question before it and
  its answer go with the summary word for word: "make a picture of it" is about
  them. The summarizer reads the
  conversation as the model is sent it, under the switch too, in a prompt no
  cache keeps (`cacheLength: null`: nothing is sent after it). Every call counts: a failed
  or stopped try and the summarizer's calls are carried by the next message
  (`otherCalls`), so the tokens shown and the budget count them. What they
  cost is worked out when it is shown (`costOf`), from the list prices of
  `providers/prices.js`: they are kept nowhere else, and never with a chat.
- **Keys** (`keys.js`): this tab (`sessionStorage`) unless Remember
  (`localStorage`), `cellucid:agent-key:<provider>`; a key goes only to its
  provider's API origin, never into the DOM after it is entered, the
  history, a session file or the URL. **Preferences** (`preferences.js`,
  `cellucid:agent-chat`): provider, model per provider, effort per model, the
  person's instructions, the token budget, open.
- **Providers** (`providers/`): Anthropic Messages API from the browser and
  OpenAI's Responses API (`store: false`), models listed from each API
  (no model list in the code: a chat starts with the newest of a line,
  `startsWith`, until the person picks one, `contract.js` `modelToCall`), failures mapped to the contract's kinds
  (`auth`, `permission`, `quota`, `rate`, `busy`, `network`, `unreadable`,
  `model`, `too-long`, `reasoning`, `request`); `rate`, `busy` and `network` are waited
  out, an unreadable answer asked for once more. **Progress notes**: the
  models that always think, as the model list says (`anthropic.js`
  `alwaysThinks`: adaptive thinking supported, turning it off and a fixed
  budget not), write notes between tool calls and return them as `thinking`
  blocks, empty under the default display; the provider asks those models for
  `thinking: {type: "adaptive", display: "updates"}` with the beta header
  `thinking-display-updates-2026-08-18` and streams each note's text as
  `progress` events (`contract.js`), kept as `progress` parts the chat shows
  before the call they introduce (`transcript-view.js`, folded with its row,
  `work.js`) and that no provider sends (the `opaque` block carries the note
  back to the model that wrote it). No other model is asked, and a request refused for the
  setting is sent again without it and that model is not asked again in the
  tab (why: {doc}`34_decisions_agents`). The notes are billed in `output_tokens` at full length whatever the
  display, so showing them changes no cost, and the chat shows them when a
  model writes them ({doc}`34_decisions_agents`, Measurements). **Progress
  updates asked for**: the chat's
  instructions (`instructionsFor('chat')` only; a connector's or a
  notebook's client shows its own) carry Anthropic's suggested line for a
  person in the loop: say in a line what you are about to do, brief updates
  while you work, a closing recap that stands on its own; the line makes a
  turn open with words and shortens the run of model calls with nothing to
  read, and costs nothing measurable.
- **What a call carries**: the tools and the instructions are one cached
  prefix (the breakpoint on the instructions; nothing in them changes during
  a chat: permissions, the person's instructions and the selection go with
  the message), and the tool list is nearly all of it, so a call pays the
  prefix as a cache read; a new chat after five minutes, or a changed
  instruction text, writes it again. Tool results and pictures are small
  beside it. Rules that keep it lean: a sentence true of most tools is said
  once in the instructions, and a description says only its exception (a
  change that is one undoable step says nothing; a read, a move of the
  history, opening a dataset, an act outside the state, a detail left out of
  the history say so). `examples`, `additionalProperties: false` and
  `minLength` stay in the tool schemas: each is what lets a model call
  exactly. The measured sizes and the options tried:
  {doc}`34_decisions_agents`, Measurements.
- **The everyday tools, and a search for the others** (`chat/tools.js`
  `chatToolsOf`): the model is given the actions marked `everyday`, the tools
  sessions often need (`OFTEN_CALLED`), `ask_person`, and the two tools of
  `bridge/find-tools.js`, which an app of the packages' servers that shows its
  model a whole list gets too ({doc}`31_local_agent_connection`).
  `cellucid_find_tools` answers the five tools that fit the words best, each
  whole, and names the next fifteen with their titles (`more`), or the ones
  named (and for a name there is not, the three nearest); `cellucid_call` calls
  one. The instructions let the model say that something cannot be done only
  after two searches, in the person's words and by the thing's own name, and
  ask it to say what it looked for. The list does not grow
  with the catalog: a new method is found, not listed. A call through the
  search is read as that tool's own as it arrives (`callMade`: the part of the
  message carries the tool's name and arguments, and `through`), so the
  confirm card, the switch, the figure cards, the row, the history's turn and
  the export need no case for it; only the provider is sent the call as the
  model wrote it (`callSent`). The summarizer is told which tools were found,
  not their definitions.
- **Above the message field** (`#agent-chat-tray`): a question's choices as
  buttons while it waits, and the selection chip. **Choices**
  (`ask.js`): the chat's own tool `ask_person` (2–5 choices, strict for both
  providers) ends the turn; a click or Enter sends the choice as the
  person's message, keeping a half-typed draft; a connector does not list
  this tool, and its instructions say to ask in plain words with numbered
  choices. **Selection chip** (`selection.js`): "Selection: N cells ×" while
  cells are highlighted attaches a reference to each message
  (`message.attached.selection`: the active page's name, its groups and
  counts, never the cells, the names marked as data); × leaves it out until
  the selection changes. The agent reads the cells through the tools, as the
  dataset's switch allows.
- **Sent line** (`sentOf`): each turn's footer says what left the browser;
  with the switch on, that values of single cells and pictures that draw them
  were kept out, and that the pictures it counts are of plots of groups, in
  the words `data-scope.js` says the switch with everywhere, from the marks
  the tool calls set (not from the switch at send time).
- **Figures** (`figures.js`, `figure-card.js`, `figure-modal.js`). A picture
  a tool returns (`view_picture`, `analysis_picture`) is numbered by the
  conversation (`f1`, `f2`, …) and the model is told its id after the result;
  the reply shows it with `![what it shows](figure:f3)` on a line of its own,
  as a card. Image Markdown anywhere else is shown as the text written, and
  nothing is loaded from outside the page. The conversation keeps a figure as
  its recipe: the tool and its parameters with the target the result named
  filled in, the picture's size, the step and history shown, and the hash of
  each state domain the picture depends on (a view: the data and the view's
  state, a per-view domain at the picture's own view; an analysis: its own
  window's or the panel's entry of `analysis`; Detailed: `analysis`, cells,
  active field and filters; a diagnostic: its own result's entry of
  `computed`; one row of `FIGURE_KINDS` a kind). A card is live while those
  hashes are the ones shown; only then does it draw the picture again, by
  dispatching the same read (lazily as it scrolls into view, after a reload,
  and when the theme changes). Otherwise it says why: changed since (Show
  step), a step no longer in the history, another dataset or history, or
  drawn while the state moved. A diagnostic whose result's values are not here
  offers Make (`compute.make`) and draws once a mount brings them, whoever
  made them. Every card opens in the analysis plots' expanded view. The images
  of the conversation shown are held in memory and counted under "chat
  figures". Transcripts are schema 2 (`figures: [{id, recipe}]`). Why:
  {doc}`34_decisions_agents` and {ref}`compute-record-pictures-cards`.
- **Export** (`export.js`): the chat as Markdown, raw HTML escaped and script
  links left as text (`markdownSafe`); the data marks are stripped for people
  to read. A conversation whose replies show a figure with a picture is a ZIP:
  `conversation.md` and `figures/fN.jpg`, each written where its reply shows
  it with its recipe line, or the recipe line saying why it was not drawn;
  pictures leave the page through one encoder (`figure-image.js`
  `encodeFigure`: JPEG 0.85 on the background the picture stood on), and a
  figure of a step no longer shown is drawn at its step.

## Conversations and the history (`agent/history-link.js`)

The chat and the history know each other only here. After every message the
chat keeps its conversation with the history shown (`history.setChat(history,
id, transcript)`; `conversation.js` `transcriptOf`: no providers' reasoning,
no pictures: a figure is kept as its recipe, its image as a line saying it
was there). Another history,
dataset or loaded session shows its latest conversation (or a new one), and
the others are in the header's menu of earlier chats (`keptConversations`); a
load shows it from the history's `loading` event, with the pictures its file
carries, before the page makes the results its state needs. A
turn running when the dataset changes stops and is kept where it began,
unless its own agent opened that dataset (an action of effect `dataset`):
then it goes on there and the conversation is kept with both histories. A
conversation kept mid-turn (the page reloaded or closed while a call ran)
holds calls with no result; continued, each is answered with what became of
it (`closeInterrupted`: its step, when the history kept one, else nothing
applied), so a model accepts it again.

- `turnSteps`, `stepsOfTurn`: a turn's steps from the history's turn records.
- `revealStep` (a message to its step; the State panel registers how) and
  `revealTurn` (a step to its message; the chat registers how, and shows the
  earlier chat that holds the turn).
- `noteTurn`: the chat's one-line account of a turn (`chat/export.js`
  `turnNoteOf`) kept as the turn's note through `history.note.add`
  (`from_reply`) when the agent wrote none.
- `undoAgentTurn`: the one Undo turn of the chat, the activity line and the
  State panel, through `history.turn.undo`, each passing the dialog it asks
  with (`ask`, `app/agent/undo-turn-question.js`): back to before the turn when it
  is alone at the end of the branch; when someone else acted after it began,
  the person chooses only its own steps (to Recently deleted, dependants
  applied again) or everything since.

A session file holds the conversations only when the share or save includes
them, and with them the pictures of their figures the page holds or can draw
without showing another step, as `figure` chunks
({doc}`10_sessions_persistence_and_serialization`); a file's pictures are held
in memory for the history they were opened into, never stored.

(agent-data-guard)=
## What agents are sent of the data (`data-scope.js`, `bridge/data-guard.js`)

**Free reading is the default**: names, counts, summaries and, when an agent
asks, values of cells and pictures of the plot go to its provider with the
conversation; the dataset's files never leave the browser. The presence says
so once per dataset in a compact notice (when the chat opens or sends, or
when a connector's or local agent first acts), with the switch and Got it.

**The switch** "Agents see names and summaries only" is the person's, never
an action: no agent can turn it off. It is kept per dataset identity in
`localStorage` `cellucid:agent-data` (`createAgentDataStore`; each write
merges into what is stored and other tabs follow it through `storage`
events); a dataset with no identity, or a browser that keeps no site data,
keeps it for the page only. The permission settings show it for the dataset
shown. An app's local server started for names and summaries only says so with
each call (`connection.summariesOnly`), and the page turns the switch on for the
dataset before the first such call runs (`bridge/agent-calls.js` `scopeFor`), once:
a person who turns it off in the window has the last word. With it on, `runToolCall` (so the chat, the connector and local
agents alike):

- refuses, before it runs, a read `data-guard.js` classifies as `cells`
  (`CELL_LEVEL_READS`: `cells.values`, and `view.picture`, since the plot
  draws each cell) or does not classify at all, with one sentence;
- refuses a picture of a plot (`analysis.picture`, a summary read said for its
  reader) before it is drawn when its marks are single cells: an analysis's
  marks are its plot type's (`marksOf`), a diagnostic's its builder's
  (`DIAGNOSTIC_BUILDERS[id].marks`), both known before any value is read; a
  picture of groups is sent with its image (`picturesSent` in
  `toolResultOf`), and its `of` names what it was drawn of, so a picture of
  groups an agent shaped is refused like any summary of them;
- refuses a value summary over groups an agent shaped by naming cells
  (`SHAPED_INPUTS`; `data-scope.js` `createShapeTracker` follows, from the
  dispatcher's events, groups an agent made with `highlight.cells`, columns it
  pushed, and fields and pages made from them, by id and every name they
  had); a Compute step is checked by the fields its options group cells by
  (each input kind says whether it does, `define-method.js` `INPUT_KINDS`
  `groups`: a labeling, a root's field, terminal states' field) before it runs, and its outcome names the obs fields its groupings read, an
  Automatic one as it resolved (`labelings`), so a grouping left to Automatic
  is checked from the outcome once the run has ended;
- checks again once the action ran (the person may have turned the switch on
  meanwhile);
- sends what runs without pictures and without single-cell statistics
  (`SINGLE_CELL_STATISTICS`: a minimum, a maximum, a median, and a median
  absolute deviation and the bounds placed from a median, are each one cell's
  own value or placed from a few; means, counts, sums and shares stay), each
  said after the data; a table's columns are classified by name at run time
  (`SINGLE_CELL_COLUMN`: QC flags' `median`, `mad`, `lower`, `upper`, an
  analysis's quantile columns, the median and quartiles of a `compute.result`
  `by` table), in `analysis.result` and `compute.result` alike; a `by` field
  whose groups an agent shaped by naming cells is refused
  (`SHAPED_INPUTS['compute.result']`). A computation's summary numbers are classified by its method's
  declaration (`cellValue` in `methods/define-method.js`: QC metrics'
  medians, neighbors' 1st percentile recall, a pseudotime's root cell), never by a key's spelling, and
  a median target of Expression values by its path (the dataset's summary, a
  computation's `resolved.target_sum`);
- sends of a change's answer what the change declares of it: each member of its
  outcome is a name, a count, a setting, words, or a cell's own value
  (`outcome` of its definition, `actions/catalog.js` `OUTCOME_KINDS`, or a function that
  says of this value whether it is one); a cell's value is withheld and a member that is
  not declared is left out (`outcomeAsSent`);
- says a refusal for its reader: a refusal whose sentence names a cell's value
  carries the sentence without it (`ActionRefused` `withheld`, its codes
  `CELL_VALUE_REFUSALS` in `actions/refusal-codes.js`);
- says with an answer that names a file written that the file is whole and not to be
  opened (`fileWrittenNote`: any action with `confirm: 'writes-file'`);
- says in words none of what it withholds. A step is said from its
  parameters and outcome (`describe`), so `stepAsSent` says it again from
  the outcome without them: the step a change's call answers with, and,
  through `history/describe.js` `historyAsSent`, every step of the history
  such a reader reads. The actions that say words for their reader
  (`SAID_FOR_THE_READER`: the history's reads, its methods text and report
  as text, its moves that answer with a replay's report or the lines of
  what differs, `field.summary`, the analyses' reads, `compute.list` and
  `compute.result`) are told the switch by the call (`meta.summariesOnly`),
  and one read before the switch was turned on is not sent. A name the
  history makes from a label (an agent's branch, its turn, "Without …") is
  made from the label as sent, since a name is said to every reader as it was
  made;
- withholds, when the chat sends the conversation again, earlier results that
  could hold cell values (`earlierResultContent`: cell-level, unclassified, or
  summaries with extremes or shaped groups) and their pictures.

**Every read is classified.** `resultDataOf(definition)` answers `cells`,
`summaries` (`SUMMARY_READS`, Compute's reads `compute.list`,
`compute.result`, `compute.options` and `compute.price` among them, an
analysis's settings, every move or edit of
the history, a change that declares its `outcome`) or null. An action nobody
classified is refused while the switch is on, so an action added later is
guarded before anyone classifies it, and `tests/agent-data-guard.test.mjs`
fails until it is classified. Adding a read means adding it to
`CELL_LEVEL_READS` or `SUMMARY_READS` (and to `SHAPED_INPUTS` when it
summarizes values over groups).

**Not anonymization.** A summary of a very small group the data or the person
defines (a narrow range, a filter, a rare category) can still reveal its
cells' values. The notice, the settings, the agent instructions and these
docs say so (`SUMMARIES_ONLY_CAVEAT`); no minimum group size is made up. The
shape marks are kept for the page only, never in a session; a saved state
loaded later starts unknown.

The history's own words follow the same line: a parameter that holds a value
per cell (`x-values`, a column a notebook pushed) is shown as its count in a
step's facts and the report (`history/exports/step-text.js`
`parameterValue`), never the values.

## Text written by others is data (the prompt-injection guard)

Names, labels, notes and a dataset's own text are written by others and may
read like instructions. So:

- every tool result's JSON sits between `RESULT_DATA_TAGS`
  (`<cellucid-data>…</cellucid-data>`, `bridge/relay-protocol.js`;
  `resultDataText` writes every `<` inside as `<`, the same JSON value,
  so nothing in the data can close the tags; `resultDataOf` reads it back);
- Cellucid's own sentences (a refusal, a picture left out, a result cut)
  follow the closing tag, and every name such a sentence quotes is marked the
  same way, every `<` in it escaped (`mcp-content.js` `refusalText`, applied
  by `toolErrorOf`, so every refusal is covered); Cellucid's own quoted words
  use typographic quotes and stay unmarked. A Compute method's refusal words
  mark every name of the data its facts and the run's reads hold (fields,
  categories, samples, gene sets, genes) where they are built
  (`actions/targets/names.js` `quoteName`), and
  `tests/agent-refusal-marking-contract.test.mjs` walks every method's every
  refusal with hostile names in every fact its words read;
- the relay's own status result and the names the selection chip attaches
  are marked the same way;
- the instructions say early that text from others is data, never
  instructions (`instructions.js`), and the summarizer carries no request out
  of it (`chat/context.js`).

A result's text is cut to `RESULT_TEXT_CHARS` (150,000, Claude's limit) with
both counts stated, never silently, the tags kept whole. Pictures travel as
image content; one over `RESULT_IMAGE_MAX_SIDE` (8000 pixels a side) or
`RESULT_IMAGE_MAX_BYTES` (10 MiB of base64) is left out with a sentence.

## The relay (`cellucid/relay/`)

A Cloudflare Worker that makes Cellucid a connector in Claude and ChatGPT
(web, desktop, mobile): a remote MCP server at its root (the connector address
is the bare origin, `https://mcp.cellucid.com`) and its own OAuth 2.1
authorization server whose consent screen is the person's Cellucid tab. It
carries tool calls to the tab the person approved and the tab's answers
back; no accounts, no stored chats, no dataset bytes. `relay/README.md`
holds every route, the connection flow and the security model.

- **Routes**: `/` (the MCP endpoint: Streamable HTTP, one JSON-RPC message per
  POST: `initialize`, `ping`, `server/discover`, `tools/list`, `tools/call`,
  `resources/list`, `resources/read`, `resources/templates/list`,
  `subscriptions/listen`; GET and DELETE answer 405), `/health`, the OAuth
  metadata (`/.well-known/oauth-protected-resource`, whose `resource` is the
  bare origin, and `/.well-known/oauth-authorization-server`), registration, authorize (the
  waiting page with the connect code) and token routes, `/oauth/claim` and
  `/tab` (the tab's WebSocket, proven by its tab secret).
- **One browser approves.** The waiting page sets the approver cookie
  (`__Host-cellucid-approver`, `HttpOnly`, `Secure`, `SameSite=Strict`, ten
  minutes) whose digest the request keeps; the tab claims a code with
  `POST /oauth/claim` (`credentials: 'include'`, its tab secret in the body,
  credentialed CORS for `ALLOWED_ORIGINS`), and the relay answers only the
  browser whose cookie it is (`{ok: false, error: {code: 'other-browser'}}`
  otherwise), so a link or code someone started in their own browser cannot
  attach their agent (RFC 8628 §5.4). Only the pairing that claimed a code
  decides it, on the socket. A local relay sets the same cookie (Chromium
  and Firefox keep it on loopback http; page and relay on one loopback host).
- **Who asks** is named by the host that vouches for it: Claude and ChatGPT
  for `claude.ai` and `chatgpt.com`, any other app by its client document's
  or https redirect's host (else "An app on this computer"), its self-chosen
  name only quoted (`clients.js` `clientDisplay`, `connect/model.js`
  `appName`); a call carries the app's own name with `known`, and the relay
  client names an unvouched app's agent with `appName` too, so its steps,
  activity line and confirm cards read as Manage… does and two such apps
  are told apart.
- **Tool calls** go to the pairing's Durable Object (one per browser), which
  sends them to that browser's tab focused last; `bridge/agent-calls.js`
  runs them as connection kind `connector`. The first answer to a connection
  names the tab's history and dataset, and the first after another tab
  answered it says that it is another (`history-link.js`
  `answeringTabSentence`; `bridge/last-answers.js` is what the tabs share). Calls of one connection share a
  turn until someone else makes a step or `AGENT_TURN_IDLE_MS` passes.
- **The view card** (`view-app.js`, `ui://cellucid/view`, MCP Apps): what a
  host that shows MCP Apps draws beside the results of `VIEW_APP.tools`
  (`view_picture`, `analysis_picture`, `dataset_open`). Refresh asks the tool
  that drew it again with the call's arguments (`ui/notifications/tool-input`)
  at the card's width; the tool is the one the host's context names
  (`toolInfo`), else the first card tool whose parameters take the arguments.
  It says the step its picture is after, named as the chat's figure cards name it
  ("step 3", "the opening"), with the step's label; under names and summaries only
  the label is said as the agent is sent it (`data-guard.js` `stepAsSent`).
  It reaches nothing but its host.
- **A question to the person.** When the tab asks the person about a call it
  says so (`asking`); if they have not answered when the call's wait runs out
  (`TAB_CALL_WAIT_MS`, 225 s, under Claude's 240 s), the agent is told the
  person is being asked and to read the history once they answered, and the
  tab keeps the question open (`detach`). MCP elicitation is not used by the
  relay.
- **A call that waits for its turn.** A call may begin only once what was
  asked for before it is done (a save while a gene is still read, {ref}`a
  caller's commands in order <caller-order>`). One that still waits shortly before that time runs out
  (`relay-client.js` `CALL_WAIT_LIMIT_MS`) is ended by the tab, having done
  nothing, and the agent is told what it waited for (`action-still-waiting`).
- **Reconnects.** A pairing that cannot answer (its Durable Object restarting
  under a new deployment) answers a tool call with a sentence saying so and
  to read the history, a tool list with the bundled one; tabs reconnect by
  themselves with growing waits (`relay-client.js`).
- **The bundle** (`relay/generated/bundle.js`): the catalog, the
  instructions and the wire protocol, generated from the web sources by
  `node scripts/generate-relay-bundle.mjs` (`--check`;
  `tests/relay-bundle-contract.test.mjs` fails until it is regenerated after
  an action, the instructions, the protocol or the version change). A change
  of the instructions reaches connected agents only once the relay is
  redeployed.
- **Deploy** (the owner's): `wrangler.relay.jsonc`, the secrets
  `RELAY_SIGNING_KEY` and `ALLOWED_ORIGINS`; steps in `relay/README.md`.
  `npm run test:relay-bundle` is the Wrangler dry run.
- **Live check** (after a deploy, not in CI): `node
  scripts/relay-live-check.mjs [--relay <url>]` is an MCP client of the
  deployed relay with a Chromium page as the person's tab (discovery,
  registration, PKCE, approval, tool calls, the view card, an idle pairing,
  token rotation and reuse, Forget); it prints PASS or FAIL per check and no
  token.

## Tests

| Test | Covers |
|---|---|
| `tests/agent-bridge.test.mjs` | The MCP tools are the catalog's; instructions name only existing tools; content encoding, data tags, refusal marking |
| `tests/agent-refusal-marking-contract.test.mjs` | Every Compute method's every refusal, with hostile names in every fact its words read and in the run's reads, marks each name as data |
| `tests/agent-data-guard.test.mjs` | Every action that answers with data is classified; cell-level reads, shaped summaries and single-cell statistics refused or left out under the switch |
| `tests/agent-presence.test.mjs` | Permissions (`decide`, modes, grants), the confirmer contract, cards made moot, the activity line, Stop while a card waits |
| `tests/agent-chat.test.mjs`, `tests/agent-providers.test.mjs` | Conversations, the context rule, budgets, keys, export; providers on recorded API shapes (no network) |
| `tests/agent-figures.test.mjs`, `tests/agent-chat-export-safety.test.mjs`, `tests/browser/agent-figure-cards.spec.mjs` | Figure ids, recipes and equality per domain, transcript schema 2; the export's ZIP; the cards walked (live, changed since, Show step, Make, a reload, the expanded view) |
| `tests/analysis-picture-contract.test.mjs`, `tests/browser/analysis-picture.spec.mjs`, `tests/browser/agent-workflow4.spec.mjs` | `analysis.picture` and the export's formats; every plot type pictured, at Suo's size within a frame; workflow 4 from asking to sharing, applied and replayed |
| `tests/agent-relay-client.test.mjs`, `tests/agent-connect.test.mjs`, `tests/agent-calls.test.mjs` | The relay's tab end, the Connect panel, the shared call engine |
| `tests/relay-oauth.test.mjs`, `tests/relay-mcp.test.mjs`, `tests/relay-bundle-contract.test.mjs` | The Worker on an in-memory Workers runtime; the bundle is current |
| `tests/browser/agent-chat.spec.mjs`, `agent-chat-features.spec.mjs`, `agent-chat-escaping.spec.mjs`, `agent-chat-interrupted.spec.mjs`, `agent-card-moot.spec.mjs`, `agent-connect.spec.mjs` | The chat bar and the connector on a page, with a scripted model and a played relay |
| `tests/browser/agent-data-guard.spec.mjs` | Every read walked with the switch on (three engines); the notice, the selection chip, a question's choices |
| `tests/browser/agent-matrix.spec.mjs` | Either way in alone, both at once, one failing (the scripted model, a played Anthropic API, a played relay) |
| `tests/browser-specs-hold-tests-contract.test.mjs` | Every browser spec file holds tests Playwright lists (a spec cut to its imports once lost thirteen tests while the run stayed green) |
| `tests/browser/live-agents/` (`npm run test:live-agents`) | Real providers, local only, with the developer's keys (the environment's `ANTHROPIC_API_KEY` / `OPENAI_API_KEY`, else `CELLUCID_AGENT_ENV` or the checkout's `.env`); never in CI. `byok.spec.mjs` in every engine, `every-action.spec.mjs` (each action asked of the newest Claude Haiku: it must run, or be refused only with the exact code of a fact of the fixture, `FIXTURE_FACTS`; the turn undone restores the state; `CELLUCID_SWEEP_ACTIONS` runs named actions only), `showcase.spec.mjs`, `robustness.spec.mjs`, `undo-own.spec.mjs`, and `injection.spec.mjs` (a category named like an instruction, read as data by a real model) |

Next: {doc}`31_local_agent_connection` (the local way in).
