# Local agent connection (`cellucid mcp`)

An agent app on the person's computer (Claude Code, Claude Desktop, Cursor)
drives a Cellucid viewer through `cellucid mcp` (cellucid-python) or
`cellucid_mcp()` (cellucid-r): a local MCP server over stdio. There is no
relay and no deployed site in the path; the page that runs the calls is the
viewer page a package serves. User documentation:
{doc}`../../python_package/d_viewing_apis/18_local_agents_mcp`,
{doc}`../../r_package/d_viewing_loading/09_local_agents_mcp`.

## One engine for agents from outside the tab

The page runs a local agent's call exactly as it runs a connector agent's:
`app/agent/bridge/agent-calls.js` (`createAgentCalls`) is the one engine
behind both the relay client (`relay-client.js`, connection kind
`connector`) and the viewer channel (connection kind `local`). It

- dispatches the call's action through `runToolCall` as the agent
  (`origin: 'agent'`, the app's name, a turn, the connection
  `{id, kind: 'local', client}`), so the person's permissions, the confirm
  card, the activity line ("Claude Code (local)", `presence/activity.js`
  `agentLabel`), Stop and Undo turn are the connector's;
- groups a connection's calls into one turn until someone else makes a step
  or `AGENT_TURN_IDLE_MS` passes;
- answers the tool list (`mcp-tools.js` `mcpToolsOf`: the same for every
  connection, whatever the person's settings) and tells the agent those
  settings after its connection's first tool result and after any result
  once they changed, as a note appended to the result's text
  (`agent-calls.js` calls `settingsTold` of `settings-told.js`, which holds the words);
- tells the caller when the person is asked about a call, with the card's
  own sentence (`presence.questionFor`), and when they answered.

A local call is therefore guarded like any other
({ref}`agent-data-guard`): the dataset's switch "Agents see names and
summaries only" applies to it, a refusal is one sentence, and the page's
result carries its data between the data tags (`RESULT_DATA_TAGS`). What a
package answers itself, with no page in the path (`cellucid_status`, and the
sentences of `local_agents.json`), is the package's own text; the status
result is marked as data too.

The presence adds what a local app needs: `answer(signal, allowed)` (the
person answered the same question in the agent's app, an MCP elicitation: the
card goes as if clicked, Allow once or Deny). The tool list never changes with
the settings, so nothing tells the app to list its tools again.

## The tools: one source

The tools, the instructions (`LOCAL_BRIEF`), the guide (`instructionsFor('local')`), the status tool
(`bridge/local-agents.js` `LOCAL_STATUS_TOOL`), the tools a package answers
itself (`LOCAL_TOOLS`) and the app names
(`LOCAL_AGENT_NAMES`: `claude-code` is "Claude Code", `claude-ai` "Claude
Desktop", `cursor-vscode` "Cursor"; else the app's `clientInfo.title` or
`name`) are generated into `mcp-tools.json` (`mcpToolsDocument`) by
`scripts/generate-action-catalog.mjs`, in the same run as the action
catalog: `tests/fixtures/mcp-tools.json` here, `src/cellucid/mcp_tools.json`
and `inst/mcp_tools.json` in the packages, each made from that repository's
own `action_catalog.json` (its `catalogDigest`). Its `tools` are
`mcpToolsOf(catalogue)` with the default permissions: exactly the relay's
bundled list (`tests/mcp-tools-document-contract.test.mjs` checks them equal,
field for field). The packages use it only while no page is open; an open
page's own list (the same function, with the person's settings for this
connection) is used otherwise. Nothing is hand-copied: the packages read the
document, and each package's test compares its copy with the web repository's
`tests/fixtures/mcp-tools.json`, byte for byte ({ref}`shared-files`).

## The viewer channel's agent messages

`viewer-protocol.json` holds, host to page: `agent_list
{requestId, connection}`, `agent_call {requestId, tool, args, agent,
connection}`, `agent_cancel {requestId}`, `agent_answer {requestId,
allowed}`; page to host: `agent_tools` and `agent_result` (binary: the MCP
tools, or the MCP tool result, as UTF-8 JSON; every call gets exactly one
result, an error included), `agent_progress {requestId, message}` (what a call
that takes long is doing, below), `agent_asking {requestId, message, detail}`,
`agent_answered {requestId, allowed}`. No event says the tool list
changed: it never does.
`connection` is `{id, client, summariesOnly}` (`local-` and 12 hex characters per MCP
session; the app's `clientInfo.name`; whether the person started the server for names
and summaries only, which turns the dataset's own switch on before the call runs,
{doc}`32_agents_in_the_tab`). The page reads them in
`viewer-host-source.js` (`onAgent`, `sendAgentResult`, …) and
`app/viewer-host/host-channel.js` wires them to the engine. A host lists them in `/_cellucid/protocol` like
every message, so a page sends agent events only to a host that takes them,
and an older page answers an agent command with a `command_error` that
reaches the agent ("reload the page"). A package delivers agent events to the
viewer's agent port, never to the notebook's hooks.

## Reaching a viewer in another process

A notebook's viewer runs in the kernel; `cellucid mcp` is another process.
Once the person has turned agent access on, every package viewer with a
channel is **published** (`cellucid serve` and `serve_anndata()` included:
their page holds a viewer channel of its own, whose events reach no
notebook).

**Agent access is on while the agents folder exists** (`$CELLUCID_AGENTS_DIR`,
else `<user cache>/cellucid/agents`: `%LOCALAPPDATA%` on Windows,
`~/Library/Caches` on macOS, `$XDG_CACHE_HOME` or `~/.cache` elsewhere; both
packages compute the same folder). The local agent server makes it, 0700,
when it starts (Python `turn_on_agent_access()` in `run_mcp`, R
`.agents_private_folder()` in `cellucid_mcp()`): registering the server with
an agent app is the person's consent. A viewer never makes it: while it is
missing, a viewer writes nothing to the person's files (Python starts no
endpoint either), so a check, a test or a notebook that never connects an
agent leaves no trace; a viewer opened before the server first ran is
published when opened again (the no-viewer sentence says so). Deleting the
folder turns access off for viewers opened after. The decision is in
{doc}`34_decisions_agents` (2026-12-14). Published, a viewer has:

- **a record** per viewer in the agents folder, written atomically, readable by
  its user only (schema 3): `schema, viewer, runtime, owner, started,
  dataset {id, name}, url, endpoint, token`. `owner` is
  `<host>.<namespace>.<pid>`, named and judged as the owner of an unfinished
  store is (`owner_gone()` in `_owners.py`, `.owner_gone()` in `R/output.R`).
  `url` is where the viewer is served, never the page address (that carries
  the viewer token, which no agent is given). A reader checks every field's
  type and reads only records whose owner is of its own computer and
  process-id namespace and whose endpoint is on loopback; a record whose
  process ended is removed, another computer's or container's (a home folder
  shared between machines) left alone, and a record of another schema or
  other fields is not read, with nothing said. On POSIX the folder must be
  the user's and writable by no one else, or it is refused with one sentence.
- **an endpoint** on loopback, `<origin>/_cellucid/agent/<viewer id>`:
  Python runs one small HTTP server per process (a notebook widget has no
  server of its own); R mounts the route on the viewer's httpuv server.
  `GET` describes the viewer, `POST …/command` takes one agent command
  (`202`; `409` when no page holds the channel, with the sentence the agent
  reads), `GET …/events?consumer=<connection id>&wait=<s>` returns that
  consumer's events (`agent_tools`, `agent_result`, `agent_progress`, `agent_asking`,
  `agent_answered`, `agent_failed`, `viewer_stopped`).
  Every request carries `Authorization: Bearer <token>`; one with an
  `Origin` header (a browser), from another host, or naming another `Host`
  is refused. A consumer silent for `CONSUMER_IDLE_SECONDS` (its `cellucid
  mcp` was killed) is swept on a clock: its calls are stopped in the page,
  their cards withdrawn, and its queued events let go. Anyone on the
  computer can connect without the token, so Python's endpoint closes a
  connection idle for `CONNECTION_IDLE_SECONDS` (120 s; each holds a thread
  of the viewer's process) and answers a command nested deeper than Python
  follows `400`; R's httpuv server holds no thread per connection.

`cellucid mcp` drives the viewer it opened itself (`--open`, in-process:
the viewer's port directly), else the newest published viewer whose page is
open (`--viewer` names one), found again when the one it drives stops, or,
when none was named, when its page is not open and another viewer's is. The
endpoint is plain HTTP, not a WebSocket, so that each package's client is
its standard library (Python's `urllib`, R's `curl`) and either package's
`cellucid mcp` drives either package's viewer; both endpoints hold an
`events` request up to `EVENT_WAIT_LIMIT_SECONDS` for an event (R through a
promise httpuv answers later), and the client asks again at once. The shared fixture
`local_agents.json` (cellucid-python `tests/fixtures/`, its home; cellucid-r
`tests/testthat/fixtures/`, byte for byte) holds the folder rule, the record,
the endpoint, the app-name cases, who makes the folder and every sentence an
agent reads.

**The page going.** When the page holding a viewer's channel closes, is
reloaded or is replaced by a newer one, every agent call and list it was
running fails at once with the page-gone sentence (whether it was done is
not known; read the history first), never a wait. A page taking the
channel again changes nothing in the tool list.

Not published: a page opened at a server's bare `/?anndata=true` (no
channel) and an IRkernel notebook's viewer (no server between cells).

**A call before the dataset is open.** The page takes its channel first and
opens the dataset then, so it holds an `agent_call` as it holds the host's own
commands (`ViewerHostDataSource.acceptDatasetCommands`) until its start has
ended. The call then runs on what is shown, or says that no dataset is open;
one canceled meanwhile never begins.

## The MCP server

Both packages speak MCP over stdio themselves (`cellucid._mcp_wire`, `R/mcp.R`),
as the relay does over HTTP: the `initialize` handshake of 2024-11-05 to
2025-11-25 and the per-request protocol of 2026-07-28. What the three must say
alike (the versions, the names of the methods and of what is in `_meta`, the
error codes, each refusal's sentence, the question a person is asked) stands
once, in the web app's `bridge/mcp-protocol.js`; the packages read it as
`protocol` of `mcp_tools.json`, the relay in its bundle. A new revision of MCP
changes that file and what is new in how a message is answered. One recorded
conversation holds the packages alike (`exchanges` in `local_agents.json`: a
message and its whole answer, odd ones and a version nobody knows among them),
and the official library is the client of Python's tests, in both protocols.
How they behave:

- **A version we do not know** is answered with our newest in the handshake,
  and refused by name with the ones we know in the per-request protocol, as MCP
  asks; an unknown method is "Method not found", an unknown member of a message
  is passed over.
- **The app is heard while a call runs**: a cancel, a ping, the person's answer,
  another call. Python answers each call in a thread of its own; R reads stdin
  between the turns of its event loop.
- **Calls sent together begin in the order sent**: in Python each waits until
  the one before is on its way to the page, which keeps the order of all that
  touch the same things. The guide, the status and a search wait for nothing.
- **Nothing else reaches the app's pipe.** Python takes the pipes for itself
  before anything runs; what a library or a program it starts then prints goes
  to stderr, and stdin is empty for them. Lines are bytes, UTF-8 and `\n`, on
  Windows too, of any length.
- **The list of tools is there at once.** An app waits for it before the person's
  first message is answered (Codex one second). Python reads neither numpy nor
  anndata, nor an HTTP server or client, until a dataset is opened or a viewer
  asked: `test_mcp_wire.py` names what a start may import.

Both are thin over one core (`cellucid._mcp_core`, R's equivalent):
`initialize` gives the local instructions and
`tools.listChanged: false`; `tools/list` the tools and the server's own;
`tools/call` sends `agent_call` and returns the page's result as it is.
The local instructions tell the agent to ask the person in plain words with
numbered choices (the chat bar's `ask_person` tool is not listed).
To an app that gave a progress token the server says what a call that takes
long is doing. The page sends it (`agent_progress`,
`app/agent/bridge/call-progress.js`): the words of the cards the person would
see, of the jobs begun since the call began ("Marker genes: Reading genes, 34 %
· 12 MB/s · ~2 min left"; a host's own words where it limits its readers), or
what the call waits for. They are looked at every two seconds and sent as they
change, and a call without news is said to go on every half minute.
Claude and ChatGPT hear the same through the relay, whose answer to such a call
is an event stream from the first word on (`relay/mcp.js` `answerCall`), and one
JSON object, as before, where the call ends sooner.
While the person is asked, the server sends progress too and, when the app declared `elicitation`, asks the card's
question as a form elicitation with no fields (an app that declared URL
elicitation only is not asked): Accept sends `agent_answer true`, Decline
`false`, dismissing it leaves the card to answer; once the card is answered
the app's question is withdrawn (`notifications/cancelled` for the
elicitation request), and an answer the app sends later changes nothing.
In protocol 2026-07-28 a server cannot ask during a call: the call is answered
`input_required` with the same elicitation (`inputRequests.permission`) and a
`requestState`, the call itself goes on waiting in the viewer, and the app
sends `tools/call` again with the answer and the state. Each such request
names the app and its capabilities. Both servers' tests run in both protocols.
Progress counts 1, 2, … within a call. `notifications/cancelled` sends `agent_cancel`
(the page stops the call: a change rolled back, but a playing camera path
stopped where it is; a question withdrawn).

**What an app is told of** (`tools/list`). Claude Code keeps the definitions of
an MCP server's tools out of its model's sight and finds them by a search; it
says so in the request (`_meta["com.anthropic/tool-search"]`) and gets every
tool. An app that does not say so is taken to show its model all it is told of
with every message, and gets the actions marked `everyday` in their definitions
(the tool list marks them `anthropic/alwaysLoad`, so Claude Code shows them
from the start too), `cellucid_find_tools` and `cellucid_call`. The first ranks
the tools by the words of a request (`_agent_find.py`, R's `.mcp_find_tools`,
the chat's `bridge/find-tools.js`; one shared fixture, `find-tools.json`, holds
all three), answers the best five whole and names the next fifteen; the second unwraps to an ordinary call and refuses what is written
beside its `arguments`. The choice is the request's, never the app's name. The
chat bar gives its model a list made the same way, of more tools
({doc}`32_agents_in_the_tab`).

**The instructions fit what an app shows of them.** Claude Code cuts a
server's instructions at 4,096 characters without telling either side, so they
are a page of what must be known before the first call (`LOCAL_BRIEF`, held to
that size by `mcp-tools-document-contract.test.mjs`), and the whole text is the
answer of `cellucid_guide`.

**The tool list never changes.** In a session it is the same whatever the person's
settings, and neither server sends `notifications/tools/list_changed`: for
Claude 5.5 models a changed list rewrites the app's cached prompt (about
55k tokens) and drops the conversation's earlier reasoning. Measured on
Opus 5.5, the connector's next turn after a permission change cost $0.41
against about $0.10 cached, about 4×. The person's settings reach the agent
after its tool results instead ("[Cellucid: the person's settings for you
now. …]"), and the local instructions say so.

stdout carries only MCP messages: the `--open` viewer starts once the
transport holds stdout (Python keeps the process's own stdout to itself and
points file descriptor 1, which libraries and child processes print to, at
stderr; R starts the viewer after the handshake, its prints sunk to stderr).

## The server's own tools

`cellucid_open`, `cellucid_results` and `cellucid_show` do what a page cannot:
open a file by its path, choose a folder, open a window. They are defined with
the other tools (`LOCAL_TOOLS`) and answered by the server (`_mcp_core.py`,
`mcp.py` `_answer_here`); the page never sees a call of them. cellucid-python
answers them; cellucid-r does not list them yet.

- **What an agent may open and write** is `_agent_files.py`'s to say, from the
  person's `--folder` or the folder the app works in. A path is resolved, links
  followed, before it is compared. One outside is a question to the person, the
  same elicitation as a permission's (in protocol 2026-07-28 as the call's
  answer), and what they allow is that path. Where no folder takes the results yet,
  the question about a dataset names `cellucid-results` beside it too, so that they are asked
  once (`AgentFiles.results_beside`). MCP's `roots` are not read: the
  protocol of 2026-07-28 deprecates them.
- **A name is enough** (`AgentFiles.meant`): what lies in none of the folders
  themselves is looked for deeper in them, the nearest first
  (`_agent_search.py`), for ten seconds at most. One found is the one. Of several
  the call is refused with their paths, and the agent asks the person. The answer
  says what is called so and nothing else that is there. Inside a Zarr store, in
  hidden folders and behind links to folders nothing is looked for. Where the person
  named no folder, the search goes on in their downloads, documents and desktop
  (`usual_folders`; on a Linux desktop as `user-dirs.dirs` names them) and in what lies directly
  in the home folder. Found there is not allowed by that: it is asked about as any path outside.
- **A path names a dataset in the page's tools too**: in every argument whose
  schema carries `x-dataset` (`compute_ingest`'s `reference`, `dataset_open`'s
  `name`). The server finds those arguments in the action catalog it ships, asks
  the person of a path outside, and sends the page the file's place in its folder,
  so no step holds an absolute path. `dataset_open` of a path opens as
  `cellucid_open` does, then with the cells asked for.
- **The page asks its server for the file** (`GET /_cellucid/dataset?name=`, with
  the viewer's token; `data/viewer-host-source.js` `datasetAt`): the answer is the
  address of a server of that file alone (`_datasets_beside.py`), read as any
  Cellucid server is, or a sentence that says why there is none. Its results are
  kept by the file's place and version, not by that address, whose port changes in
  every session. Only a host whose runtime is `cellucid-mcp` or `cellucid-replay` is
  asked (`viewer_beside`); a replay reads the dataset's own folder and those its call
  names.
- **Which names are paths** is one rule (`app/actions/targets/datasets.js`
  `resolveDatasetName`): a text written as a path means the file there before a
  sample or a dataset of My datasets of that name; any other text means a file
  only where nothing else has the name. `atlases/lung.h5ad` where no such file is
  is refused as a path, though the link box reads it as a file of a GitHub
  repository: a link is written with its `https://` there.
- **A sample or a link asked for first** has no file to serve. The server then
  serves the page with no dataset (`anndata_server.py` `NO_DATASET`: an empty
  catalog, `format` null), the page starts with nothing open, and `dataset_open`
  runs in it as in the app. `cellucid_open` given a link, or an accession or a
  bare name that nothing in the person's folders is called (`_agent_files.py`
  `file_or_name`), is that call, so one tool, which every app's short list has,
  opens whatever the person names: a file of theirs before a sample of that name.
  Where the page knows no such name either, the agent reads both answers. Only the calls that
  need no dataset start the page (`_mcp_core.py` `OPENS_PAGE`), and no other agent is
  told of it. Unseen, they go to the agent's own page also while the person has a
  viewer open elsewhere. What the page opened itself is opened in it again, before
  its history, where the page is shown again or in a window (`_agent_viewer.py`
  `page_opened`).
- **Another dataset** is served and shown before the one open is stopped, so one
  that cannot be opened leaves the work where it was. The call answers with the
  page's own `dataset_summary`, asked with `when_open`: a large dataset is on
  screen before its cells are all read, and the answer waits for them.
- **Files.** The unseen page hands a file to its browser as a download, as it
  does in a window (`utils/download.js`). Chromium writes it into the browser's own
  folder, in the folder of temporary files, under a name of its own
  (`Browser.setDownloadBehavior`, `allowAndName`) and says when it is whole. The server
  then writes it into the results folder (`_agent_files.py` `place`), hidden until all of
  it is there, under the page's name, or that name with the first free number, taking the
  name with an empty file first so that two servers cannot take one. Chromium is never
  told the results folder: it moves a file from one name to the next, and on Windows the
  earlier name can stay beside the later. What stays goes with the browser's folder. The
  page leaves a mark for each file it hands over (`FILE_MARK`), and after each call the
  server waits for as many, so the answer names files that are there.
- **A window** (`cellucid_show`) takes the session from the unseen page, ends that
  page, opens the viewer in the person's browser and loads the session there.
  Where no window comes, the unseen page is shown again with the session. The first
  answer after a window opened says so, for the agent to tell the person.
- **A window the person closed** is not opened again by itself: closing it was their
  word. The next call is not run and says how the work goes on, and `cellucid_show`, or the
  same file opened again, shows it with the history its browser had kept. That browser keeps
  it by the page's address, so the viewer of the closed window is stopped before the next
  one of the file is served, and its port is free for it. A page being loaded again
  looks the same from here for a moment, which the answer says.

## The unseen page (`cellucid mcp --headless`)

Python only so far. `_agent_viewer.py` serves the dataset and shows its page,
`_hidden_page.py` holds what the page needs, `_hidden_browser.py` the browser.

- **Driven over a pipe.** Chromium takes DevTools messages on two file
  descriptors (`--remote-debugging-pipe`; two inherited handles on Windows).
  A DevTools port would listen on loopback, where every user of a shared
  computer reaches it. Chromium closes when the pipe does, so a server that is
  killed leaves no browser, and the next start removes its profile.
- **When it is ready.** The page publishes how far its start is as
  `data-startup-phase` on its root element (`app/startup-phase.js`) and, when it
  could not show what it was opened for, why as `data-startup-failure`. The
  server reads both; no time limit of its own ends the wait.
- **The person's settings.** The profile is new, so the server writes the
  agent permissions where the page keeps them
  (`_hidden_page.UNSEEN_PERMISSIONS`) before the page's own code runs. The page
  decides each call by them and tells them to the agent, as anywhere else.
- **A question nobody sees.** When the app cannot ask it, or the person leaves
  it unanswered, the call is canceled in the page and answered `NOT_ASKED`,
  which is not the sentence for a person who declined.
- **What the process may use.** Chromium counts the cores of its affinity
  mask, so it is started on as many as the process may use, a CPU quota
  included. Its reported memory is the computer's; where a job or a container
  allows less, `navigator.deviceMemory` and the heap limit say that, which is
  what the page sizes its caches and workers by.
- **A page or a browser that ended** is started again by the next call, on the
  same profile and the same address, so it finds the history the page kept there as
  any page does. Nobody can press **Continue** in it: the server opens the last kept
  history itself with the page's own tools (`_agent_viewer.py` `_go_on`:
  `history_saved_list`, `history_saved_open`) and the next answer says so. Where none
  was kept and the agent had changed something, one call is refused
  (`agent-steps-gone`), so no step is made on a dataset the agent believes it has worked
  on. That is said only of a list the page gave: while the browser's storage gives no
  answer the page refuses the list, which is asked again for a minute (`KEPT_SECONDS`), and
  a list, a history or a dataset still refused then is refused as that
  (`agent-steps-unread`), with the page's own sentence. A file opened again after
  another goes on the same way; each file keeps the port it was served on, since the
  browser keeps a site's storage by its address.
- **A page nobody asks anything of** for 15 minutes is ended, which gives its memory
  back (`_agent_viewer.py` `REST_SECONDS`, `_rest`). The page is asked first, with an
  event it answers at once (`app/page-rest.js`): it stays while an action or a job is
  under way, until this browser has confirmed the write of all its work, and where
  the results that go with it took over a minute. The next call
  shows it again as a page that ended is shown, and nothing is said of it unless
  something could not be restored. The viewer counts as open meanwhile
  (`_agent_link.py` `ViewerAgentPort.rest`), so another program's call wakes it too.
  What was computed is found again on the disk where the dataset has a version: a
  file, and a store the server makes of a file (`version` in `_cellucid/datasets`).
  On a Zarr folder of this computer it is computed again.
- **`cellucid replay` is the unseen page's other user** (`_replay.py`): it serves the file,
  shows the page, sends the session to replay (`load_session` with `replay`) and has each
  file the page exports written into the folder (`save_to`). R has neither: base R
  gives a process it starts its three standard streams and no further pipe.

## Tests

- web: `tests/agent-calls.test.mjs` (the engine as a local connection),
  `tests/viewer-host-source-contract.test.mjs` (the agent commands and
  events), `tests/mcp-tools-document-contract.test.mjs` (the generated
  document is the connector's list), `tests/viewer-protocol-contract.test.mjs`,
  and `tests/browser/mcp-local.spec.mjs`: a real Python viewer, `cellucid
  mcp` in another process and this checkout's app in Chromium: a step of
  "Claude Code", the "(local)" line, Undo turn, the list changing with the
  settings, a card asked in the app and declined there, a call the app
  cancels withdrawing its card, "This connection"; and `cellucid mcp --open`
  serving a file and stopping its viewer with it.
- cellucid-python: `tests/test_mcp_wire.py` (the protocol: the messages both
  packages answer alike, calls side by side, an app that goes, what a start may
  load), `tests/test_mcp.py` (the shared files, the port, the
  endpoint's refusals, a remote link, the session, a viewer that writes
  nothing until the server turns agent access on, the server over stdio
  with a fake page, in both protocols: lists, calls, errors, cancellation,
  the person asked, progress, a viewer stopping), `tests/test_agent_viewer.py`
  and `tests/test_hidden_page.py` (the unseen page).
- cellucid-r: `tests/testthat/test-mcp.R`, the same, and Python's
  `cellucid mcp` driving an R viewer; `tests/testthat/test-user-filespace.R`
  runs the examples, the vignettes' code and a viewer with an empty home
  folder and fails on anything written there.
