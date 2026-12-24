# Local agents (`cellucid mcp`)

```{eval-rst}
.. currentmodule:: cellucid.mcp
```

`cellucid mcp` is a local MCP server over stdio for an AI app on this
computer (Claude Code, Claude Desktop, Codex and others): the app works in a Cellucid
viewer with the web app's tools, under the permissions set in the viewer.
The app starts it; set-up, what you see and decide, and privacy are in
{doc}`../../d_viewing_apis/18_local_agents_mcp`. The package needs nothing
more for it: it speaks the protocol itself, in every version from 2024-11-05
to 2026-07-28.

The command (`cellucid mcp`, {doc}`cli`) and {func}`run_mcp` are the same
server; `run_mcp` is what the command calls, for an app that starts Python
itself:

```json
{"mcpServers": {"cellucid": {"command": "python", "args": ["-c", "from cellucid.mcp import run_mcp; run_mcp()"]}}}
```

- **Tools**: every action of the viewer, generated from the web app's action
  catalog exactly as the Cellucid connector lists them (names, input
  schemas, descriptions, annotations), plus the server's own: `cellucid_open`,
  `cellucid_results`, `cellucid_show`, `cellucid_guide` and `cellucid_status`. While a
  viewer page is open, its own list is used (the same tools). An app that does not
  say it searches its tools (`com.anthropic/tool-search` in the request's `_meta`)
  is given the everyday ones, marked `anthropic/alwaysLoad`, with
  `cellucid_find_tools` and `cellucid_call` for the rest; `tools="all"` or
  `"short"` decides it. The list is
  the same whatever your settings and never changes while the server runs
  (`tools.listChanged` is false): the viewer tells the agent your settings
  after its tool results.
- **Calls** run in the viewer page as the app's agent ("Claude Code"),
  through a connection of kind `local` ("Claude Code (local)" in the viewer).
  A question the person is asked is the viewer's confirm card and, when the
  app declares the `elicitation` capability, an elicitation in the app. An
  app of protocol 2026-07-28 receives it as the call's answer (`resultType`
  `input_required`) and sends the call again with the person's.
  A call the app cancels (`notifications/cancelled`) is stopped in the
  viewer.
- **Files**: the server opens and writes only in the folders given
  ({ref}`folders-an-agent-may-use`); a path elsewhere is an elicitation, or a refusal.
  With `headless`, a result says where the files written during the call are.
- **Waiting**: a call made while the server opens its dataset waits for it,
  with progress notifications for an app that asked for them.
- **Results** of the viewer's tools are the connector's: the data between
  `<cellucid-data>` and `</cellucid-data>` (every `<` inside escaped),
  Cellucid's own sentences after it, a refusal in one sentence, and a
  dataset's "Agents see names and summaries only" switch applied by the page
  ({doc}`../../../web_app/g_agents/03_permissions_and_what_agents_see`), and
  turned on for every dataset with `summaries_only`.
- **Agent access**: the server's start makes the agents folder, which turns
  agent access on; viewers opened from then on publish themselves there, and
  none writes anything for agents before.
- **Output**: stdout carries only MCP messages; everything else (the
  `--open` viewer's address, why no viewer is reachable) is said on stderr.

```{eval-rst}
.. autofunction:: run_mcp
```
