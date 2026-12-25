# Action layer, state domains and history

This page documents the one way the open dataset's state changes in the web
app: the **action catalog** (every change and read, defined once), the
**dispatcher** (checks, orders, records and rolls back), the **state domains**
(the units state is captured, compared, undone and saved in), and the
**history** (histories of step trees over a pool of values kept by content
hash), with the autosave, the exports, and how one catalog reaches Python,
R and agents. It says what each part does and the rule it keeps. Why it is
built this way (the decisions with their dates, what was measured, what was
tried and taken out) is {doc}`33_decisions_actions_domains_and_history`.

**Audience:** contributors adding a control, an action or a piece of state;
maintainers of the Python and R viewer APIs and of the session format

**Time:** 45–75 minutes

**Prerequisites:** {doc}`05_app_architecture_overview` and
{doc}`06_state_datastate_and_events`. The session file that holds a history is
{doc}`10_sessions_persistence_and_serialization`; the user's view of the same
machinery is {doc}`../m_state_history/index`.

The code is the reference: `cellucid/assets/js/app/actions/README.md`,
`app/history/README.md`, `app/history/exports/README.md`,
`app/state/domains/README.md` and `app/state-serializer/README.md` state the
same contracts beside the modules.

---

## The picture

```
 a control           an agent            a Python or R host      the history
 (ui/modules/*)      (agent/bridge)      (viewer-host/)          (delete a step)
   │ origin user       │ origin agent       │ origin host            │ origin replay
   └──────────┬────────┴─────────┬──────────┴────────────┬──────────┘
              ▼                  ▼                       ▼
      app/actions/dispatcher.js   dispatch(type, params, meta)
        1. catalog.check: the parameter schema    → TypeError naming the parameter
        2. a handler provided for the type?        → ActionRefused 'action-not-provided'
        3. a notebook's or an agent's: its own earlier commands end first
        4. effect read / control / history / dataset / outside: run now, no step, no gate
        5. confirm (agents only), the history's gate, supersede, the data it
           loads first (no domain held), wait for running actions on
           overlapping domains
        6. recorder.before: capture the touched domains
        7. the handler (the module that owns the state)
              failure → recorder.failed: put the before-values back
        8. recorder.after: capture again; one step if anything changed
              ▼
      app/history/history.js    histories (tree.js) + value pool (value-pool.js)
              ▼                     undo / redo / jump: put values back
      app/state/domains/*.js    capture() · restore(value) · describe(a, b)
              ▼
      DataState, the viewer, the sidebar controls, the panels
```

A control never calls a mutating state method itself: it dispatches the action
it stands for, and the action's implementation calls the state. Settings
controls and camera gestures (and a few layout and analysis gestures, listed
below) change their owner first and are recorded after, by observation.

---

## The action catalog

### One definition per action

Every action is one call of `defineAction` (`app/actions/catalog.js`) in one
pure module per area under `app/actions/definitions/`, listed in
`definitions/index.js`: `history.js`, `fields.js`, `coloring.js`,
`filters.js`, `mapping.js`, `highlights.js`, `views.js`, `camera.js`,
`settings.js`, `layout.js`, `reads.js`, `analysis.js`, `datasets.js`,
`stored.js`, `exports.js`, `annotation.js`. The
definitions import nothing from the page, so the catalog loads in Node and
every generated surface is made by the code the page runs. The generated
{doc}`30_action_reference` lists every action and counts them by effect
(`state`, `view`, `layout`, `read`, `control`, `history`, `dataset`,
`outside`); no page counts them by hand, so no count goes stale when an
action is added or replaced.

`defineAction` checks a definition and freezes it; an unknown field, a schema
outside the subset, an unknown domain or effect, or a missing `describe` or
`code` throws when the module is imported, so every test that loads the
catalog fails on it.

| Field | Required | What it is |
|---|---|---|
| `type` | yes | Dotted lowercase words, `<group>.<verb>` or deeper (`filter.category.visibility`), matching `ACTION_TYPE_PATTERN`. It is the agent's tool name (`toolNameOf`: dots and hyphens become underscores), the Python method name and the R function name (`cellucid_<tool>`), so it is stable: renaming one is a breaking change for every generated surface and changes the catalog's digest. |
| `title`, `summary`, `group` | yes | One trimmed line each, for a person and an agent. `group` is the heading the action is listed under. |
| `params` | yes | The parameter schema, an `object` schema in the subset below. Targets are named, never positional. |
| `touches` | for every effect but `read`, `control`, `history`, `dataset` and `outside` | The state domains the handler can change, distinct ids of `app/actions/domains.js`. A stepless action touches none; every other action touches at least one. |
| `reads` | yes (empty for none, and for an action that records no step) | Its **result inputs**: what its result is computed from beyond its parameters and the domains it touches (`ACTION_READ_INPUTS`: state domains, and `history` for another branch's tip). A step records each one's value hash (`Step.reads`), so a step whose input changes later is stale ({ref}`declared-inputs`). |
| `captures` | no (default none) | The inputs of `reads` its result holds the value of itself (`camera-path.keyframe.add` captures `camera`: a keyframe is the camera it was saved at). Still recorded, so replay and re-apply know the step read them; a later change of one never makes the step stale (`provenance.js`). In the shared catalog document beside `reads`. |
| `context` | no (default none) | Its **name context**: the state its parameters' names resolve in and its result does not follow (a field's name in `field-overlays`, the view in focus in `views`, a gene's name in `mapping`, a step's id in `history`). Never recorded, so a rename or a focus change stales nothing. |
| `effect` | yes | One of `ACTION_EFFECTS` (below). |
| `confirm` | no (default `null`) | Why the person is asked first when an agent acts: `writes-file`, `deletes-saved`, `large-download`, `publishes` or `pauses-recording` (`app/actions/catalog.js` `ACTION_CONFIRMS`, each a permission kind of `app/agent/presence/permissions.js`; `history.recording.pause` is the one that pauses recording). Anything the history can undo needs none. |
| `everyday` | no (default `false`) | Most work of an agent needs the action: an agent app shows it to its model from the start, and an app that cannot search its tools is given these alone, with a tool that finds the rest ({doc}`31_local_agent_connection`). |
| `opensLinks` | no (default `false`) | The action may fetch an address its parameters name (`dataset.open`: a link, an accession, a server; `session.open`: a session file). Its implementation asks, before anything is requested, about an address the person has not seen in this tab (`ctx.confirmLink(address)`, the permission kind `unseen-link`; seen: typed or pasted in the address bar or the chat, open now, in My datasets, `ui/modules/seen-addresses.js`), so an agent misled by text it read cannot make the tab send it to any host. In the catalog document; the MCP tool says what the person's setting makes of it and is `openWorldHint` in `app/agent/bridge/mcp-tools.js`. An action of effect `dataset` likewise asks, through `ctx.confirmReplacing(detail)` in `app/actions/dispatcher.js` (kind `replaces-unkept`), when the dataset shown holds steps this browser is not keeping (`app/unkept-work-guard.js`, the one guard every replacement passes in `app/main.js`; the person's own opening is asked by a dialog there) |
| `confirmAt` | no (default `start`) | When the person is asked: `start` (before the action runs), or `handler` (its implementation asks through `ctx.confirm(detail)` once it knows the cost, as `dataset.open` does for a whole-file download once the link says its size; never when nothing costs) |
| `coalesce(params)` | no | A key: consecutive steps with the same key merge into one (a slider drag, a camera gesture). |
| `supersede` | no (default `false`) | A choice: a newer dispatch of the same type, by the person or by the same caller ({ref}`a caller's commands in order <caller-order>`), cancels an unfinished one, when both are asked for the same thing ({ref}`the same view <asked-for>`): in flight, or still reading the data it loads first ({ref}`data loaded first <loaded-first>`) (`color.by`, `cells.open`, `view.embedding.set`, `view.embedding.default`). |
| `keepsWhenStopped` | no (default `false`) | Stopped while it runs (the person's Stop of an agent turn), it keeps what it did and its step instead of being rolled back; its implementation hears the signal and ends where it is (`camera-path.play`: the camera stays where the film stopped). Only for an action that records a step. Not in the shared catalog document: it is the page's own. |
| `prepares` | no (default `false`) | Its result takes long work that changes no state (minutes of computing), so that work runs outside every order. Its implementation gives `plan` and `prepare` beside its handler (`provide(type, handler, {plan, prepare})`): `plan` reads what the work needs from one state, in order with the other actions; `prepare` does the work while the person goes on (other actions, undo, redo, another branch); the handler then puts the finished result into the state, and the step lands at the head as it is then, holding its inputs as `plan` read them ({ref}`prepared-actions`). Only for an action that records a step and reads an input, never with `supersede`, `coalesce` or `keepsWhenStopped`. In the shared catalog document. |
| `awaitsLoads` | no (default `false`) | It takes the state whole, so it begins once the changes asked for before it have landed or ended, one still reading its data included ({ref}`what takes the state whole <awaits-loads>`): `history.share`, `history.save`, `history.anndata.save`, `view.keep`. Never with `prepares`, nor on an action another is recorded as. Not in the shared catalog document: it is the page's own. |
| `setsViews` | no (default `false`) | It says which views are open and which is in focus: `view.keep`, `view.split`, `view.remove`, `view.clear`, `view.focus`. What is asked of the view in focus after it begins once it is done ({ref}`the view about to be seen <views-first>`). Only for an action that touches `views` and records its own step at once. Not in the shared catalog document: it is the page's own. |
| `awaitsOpening` | no (default: whether it `prepares`) | What it makes is meant of every cell the dataset was asked to open with, so a notebook's or an agent's begins once an opening under way has come to rest ({ref}`what needs every cell <awaits-opening>`): every computation, `analysis.run`, the exports, the session file, the report, a replay. `true`, or a function of the parameters (`dataset.summary` with `when_open`). Not in the shared catalog document: it is the page's own. |
| `rerun` | no (default `false`) | Whether the same parameters dispatched again bring a stale step's own result up to date with its inputs: `analysis.run`, and `highlight.category` and `highlight.range`, which give a group already on the page the cells the view shows now, in place ("Updated the cells of …"). Only a stale step of such an action gets **Run again** in the State panel (`ui/modules/state/step-details.js`); an action that adds another of what it made (`view.keep`, `field.duplicate`) or only sets options does not. Needs `reads` (only a step with inputs is stale). Not in the shared catalog document: it is the page's own. |
| `describe(params, outcome)` | yes | A step's label: one line of the history's narrowest row, past tense ("Leiden at 0.5", "Min %: 10"); the confirm card, a decline and an agent's activity line say it too. |
| `sentence(params, outcome)` | for an action that touches a domain the methods text reports (`METHOD_DOMAINS`, `domains.js`); `tests/action-catalog-contract.test.mjs` holds the catalog to it | A step's sentence: what was done, on which cells and fields, with which inputs and results ("Computed PCA of values normalized to 82 · log1p on T cell and NK of cell_type: 5 components of 10 genes, 76.1% of the variance"). The methods text, the report and the step's details say it. Left out, a step's sentence is its label (`sentenceOf`). |
| `code(params, outcome)` | yes | One line of pseudocode (`color_by("cell_type")`). `outcome` is null before the action ran; a computation's line names from it what each input left to Automatic read. |
| `result` | for every effect that records no step (`read`, `control`, `history`, `dataset`, `outside`) | The schema of what the action answers. |
| `outcome` | for a change (`state`, `view`, `layout`) whose answer an agent may read; default none | What each member of the answer holds: `name`, `count`, `setting`, `words`, `cell` (one cell's own value), or a function of the value and the answer that says whether it is one (`app/actions/catalog.js` `OUTCOME_KINDS`). Under "names and summaries only" an agent is sent the answer without its `cell` members and without any that is not declared, and a change that declares nothing is refused ({doc}`32_agents_in_the_tab`). |
| `answersWith` | no (default `null`); only for an action that records a step | The read an agent makes next, answered with the change itself: `{read, as, params}`, the read's type, the name its answer has beside the step, and its parameters from the change's. `analysis.run` answers with `analysis.result` as `head`. The read is answered as its own call is: its numbers rounded, its single-cell values withheld under "names and summaries only" (`app/agent/bridge/tool-call.js`). A script's own dispatch is not given it. |
| `version` | only for an action whose steps are recorded (effect `state`, `view` or `layout`; default `1`), and refused for any other, whose `version` is `null` | The version of its parameters. A step records it (`Step.v`); a step recorded with another version is shown and never applied again (`app/actions/catalog.js` `stepOfAnotherVersion` gives the sentence its row shows). A change to `params` (beyond its descriptions) bumps it and keeps the shape of the new version (`tests/fixtures/action-versions/<type>@<version>.json`, written by `scripts/generate-action-versions.mjs`); `tests/action-versions-contract.test.mjs` fails on a params shape that changed without a bump. |
| `recordedAs` | no (default `null`) | For an action that names what it acts on in terms only the page resolves (a box on a picture it took, `highlight.box`), the action it is recorded as: its handler answers that action's parameters, and the dispatcher dispatches that action in its place ({ref}`an action recorded as another <recorded-as>`). It touches what that action touches and has no `reads`, `context`, `confirm`, `sentence` or stage of its own (`ContractError` `action-recorded-as-own`); the action it names records its own step and touches the same domains (`action-recorded-as-target`). Its `version` versions its own parameters, as a host calls it. Not in the shared catalog document: its summary says it. |

| Effect | Meaning | Records a step |
|---|---|---|
| `state` | The data's meaning: fields, labels, filters, highlights, open cells, results | yes |
| `view` | How it is shown: coloring, camera, render settings, views | yes |
| `layout` | Panels, sections, sidebar, theme | yes |
| `read` | Changes nothing; answers its `result` | no |
| `control` | Stops work under way (`camera-path.stop`, `analysis.cancel`) at once, beside the action still waiting for that work; that action's own step records what it changed (a stopped `camera-path.play` answers ended `stopped`, its step holding the camera where the path stopped). Touching the domain of the work it stops, a stop would wait in order behind it and run only once nothing was left to stop | no |
| `history` | Moves or edits the history itself (`history.undo`, `history.redo`, `history.jump`, branches, groups, notes, the journal, a replay, the guided tour): records no step of its own | no |
| `dataset` | Replaces the open dataset (`dataset.open`), or the history shown with a saved state continued (`history.saved.open`) or a linked session (`session.open`), each with its dataset first when another is shown: records no step; the next dataset's history starts, or the one opened goes on | no |
| `outside` | Acts outside the open dataset's state and its history: writes a file the person receives (`history.share`, `history.report`, `history.anndata.save`, `figure.export`, `cells.export`, `field.export`), publishes (`annotation.publish`), keeps or removes what this browser keeps for later visits (`history.save`, `history.saved.delete`, `my-datasets.forget`, `stored.remove`), makes a link for the person to give (`dataset.share-link`), or draws again what no setting says (`analysis.redraw`: which cells Quick and Detailed drew). Undo cannot take it back, so it names its `confirm` unless nothing leaves this browser and nothing is lost (`history.save`, `dataset.share-link`, `analysis.redraw`) | no |

An action whose browser part needs the person's own gesture (a window a
browser opens only from a click, a sign-in, a save dialog) never waits for
one when an agent or a host runs it: it falls back to what needs no gesture
(the report as a downloaded `.html` file or as text, the AnnData copy
downloaded once whole), or is refused with one sentence saying what the
person has to do (`annotation.publish` until the person has connected the
repository and signed in to GitHub).

The actions that set `confirm` are `dataset.open`, `session.open` and `history.saved.open` (`large-download`), the
files (`writes-file`: `history.share`, `history.anndata.save`,
`history.report`, asked by its implementation once it writes a file,
`figure.export`, `cells.export`, `field.export`), the publications
(`publishes`: `annotation.publish`; `dataset.share-link` is not asked, since making a link sends nothing),
`history.recording.pause` (`pauses-recording`) and the deletions
(`deletes-saved`: `history.branch.delete`, `history.clear`,
`history.journal.empty`, `history.saved.delete`, `history.squash`,
`history.step.delete`, `history.remove`, `my-datasets.forget`,
`stored.remove`). The agent
presence installs the confirmer (`app/agent/presence/index.js`,
`setConfirmer`); with none installed, an agent's dispatch of a `confirm`
action is refused with code `needs-confirmation`. One kind is asked by an
implementation only: `writes-dataset`, writing into the folder the dataset
was opened from (`ctx.confirmDatasetWrite(detail)`, as `confirmLink` and
`confirmReplacing` are). `history.anndata.save` keeps `confirm:
'writes-file'` with `confirmAt: 'handler'` and asks, once it knows where it
writes, `writes-file` for a copy or `writes-dataset` for a save into the
folder: an action has one `confirm`, and allowing files to be written never
allows the person's data to be written into. A person's dispatch
(`origin` other than `agent`) is never asked. Every other change of an agent
passes the confirmer too, with its owner's estimate of the work
({doc}`32_agents_in_the_tab`).

Every other answer an implementation awaits of the person, of any origin (a
dialog of the page's own, the browser's file picker or its permission prompt),
it awaits through `ctx.waitOnPerson(answer)`: its dispatch waits for the person
until `answer` settles, as one the confirmer asks does (`idle()` passes it), and
the page counts it as a wait on the person (`utils/person-wait.js`).
Subscribers hear no `asking` for it: that event is the confirmer's question to
an agent's person. `history.anndata.save` awaits its four this way: the Save
dialog's where and what a save into the folder does, the browser's save dialog
and its leave to write.

A sign-in a read of the dataset meets (a Drive file whose sign-in expired) is
asked far below any action, by the reader, so it is claimed rather than
awaited. While a dispatch's own code runs -- its handler, its plan, what it
requires -- the dispatcher claims the reads of the page's open dataset for it
(`asOwnCode`, `utils/person-wait.js` `claimDatasetReads`), and the page's
reader asks those claims once its dataset is open: a save's copy and an
analysis run each wait on the person as their own dispatch, with nothing
written in their implementation. Two kinds of read are not a
dispatch's own code and keep claims of their own: a computation's long work
(`prepare`), which waits its turn behind other runs and claims the readers it
reads (the open dataset's and a reference's) from its turn; and an opening,
whose reads go through a reader no action reads through yet and ask the page's
claims (`claimWaitsOnPerson`: the opening's, a subsample's reopening, a history
restore). Which read met a sign-in cannot be told when two actions read at
once (one target serves every read of a file): the newest claim takes it.

### The parameter schema subset

`app/actions/schema.js` accepts a closed subset of JSON Schema (draft
2020-12), because one schema is read five ways: the dispatch check, the agent
tool's input schema, the Python and R generators, a reference listing, and the
sample parameters of the round-trip tests (`exampleOf`). Supported keywords:
`type` (one or a list), `properties`, `required`, `additionalProperties`
(`false` on every object, so a misspelt parameter is refused by name),
`items` (required on every array), `minItems`, `maxItems`, `uniqueItems`,
`enum`, `const`, `minimum`, `maximum`, `exclusiveMinimum`, `minLength`,
`maxLength`, `pattern`, `oneOf`, `description`, `title`, `default`,
`examples`, and the annotations of Cellucid:

- `x-cells: true` on an array of original cell positions: a `Uint32Array` is
  accepted for it, so a binary viewer-protocol frame and a JSON tool call
  land on the same check (the agent tools drop the keyword and say it in
  words);
- `x-values: true` on an array of per-cell numbers (a column a notebook
  pushes): any numeric typed array is accepted;
- `x-cell: true` on one integer from 0, or null: one cell by its original
  position, beside the category it is in (an option of kind `cell`, a root).
  Unlike `x-cells` it does not keep its step to the dataset it was recorded
  on: a replay on another dataset sets it to null (`replay.js`
  `withoutCellsElsewhere`; the step then starts from the earliest cell of the
  category, which the replay maps as any category) and the report's entry
  says so in its `note`. The obs name a `oneOf` holds beside it is kept
  where an open cell of the other dataset has that name, and set to null
  where none has it, said as a name. On its own dataset the cell is kept. The agent tools
  say it in words; Python takes a 0-based row or an obs name, R a 1-based
  position or a cell name. It is refused on anything else and beside
  `x-cells` or `x-values`;
- `x-step: true` on a parameter that only a recorded step holds: no caller is
  offered it (`schema.js` `forCallers`: the agents' tools, the packages'
  catalog, the reference and the shape of a version leave it out) and a call
  that gives it is refused. The history fills it in (`completes`, below), and
  a step applied again gives it back to the handler.

`schemaProblem(schema, value)` returns one sentence naming the parameter
(`color.by.field.key is required`, `color.by has no parameter "feld" (known:
field)`); `withDefaults` fills `default` values before the handler runs.

The schemas several areas name things with are defined once in
`definitions/params.js`: `FIELD` (`{source: "obs" | "var", key}`, the name as
the app shows it, after a rename the new name), `CATEGORY_FIELD`,
`CATEGORY_LABEL`, `COLOR` (`#rrggbb`), `CELLS` (original positions,
`x-cells`), `PAGE` (a highlight page by name), `VIEW` (`"live"` or
`"View N"`), `EMBEDDING` (`{key, columns}`), with the helpers that word them
in labels and pseudocode (`fieldWords`, `fieldArgument`, `categoriesWords`,
`fieldCoalesceKey`).

### The catalog document

`createActionCatalog(definitions)` refuses a type defined twice and answers
`get`, `has`, `list` (sorted by type) and `check(type, params)`.
`catalogDocument(catalog)` is the language-neutral document every other
surface is generated from: `{schema: 1, actions: [{type, tool, title,
summary, group, everyday, version, effect, confirm, opensLinks, prepares, touches,
reads, captures, context, params, result, example}]}` (`version` null for an
action that records no step), with no functions, byte-stable for a given
catalog.

---

## The dispatcher

`createActionDispatcher({catalog})` (`app/actions/dispatcher.js`); the page
has one, `getActions()` in `app/actions/index.js`, beside `getActionCatalog()`
and `getStateDomains()`.

| Member | What it does |
|---|---|
| `dispatch(type, params, meta)` | Apply (or read) one action; resolves `{outcome, step, unrecorded}`, with `said` where a gene was named otherwise than the data do (`step` null for a read, a control, a history move or edit, a dataset opened, a change that changed nothing, or an action applied before the first history starts). `unrecorded` says why a change made no step: `unchanged` (it was so already), `retracted` (a merged change put back where its step began), `off` (only domains the History settings leave out changed), `paused`, `elsewhere` (another history shown meanwhile), `no-history` (no history started yet); null for a step made and for the effects that record none. An agent is told it after the result (`agent/bridge/mcp-content.js` `UNRECORDED_NOTES`); a notebook hears it in its `action_result` (`unrecorded`: the closed set `data/viewer-protocol.js` `VIEWER_ACTION_UNRECORDED`, with the sentence Python and R say), where `ActionRequest.unrecorded` / `request$unrecorded` keep it and collecting the outcome warns it. |
| `provide(type, handler, {requires, load, plan, prepare})` | Install the implementation; returns its remover. An unknown type, a second implementation of one type, or a handler that is not a function throws. A handler is `(params, {signal, meta, saveFile, confirm, confirmLink, heavy}) => outcome` (`confirm(detail)`: for a `confirmAt: 'handler'` action, ask the person now; `confirmLink(address)`: for an `opensLinks` action, ask about an address the person has not seen in this tab, an agent's only; `heavy(estimate)`: heavy work found while it runs, asked of an agent as heavy work unless its start was already judged heavy, declined → `ActionRefused` `action-declined`; `saveFile(blob, name)`: the one way an action hands a file over, to the host that asked for it or as the browser's download; it throws the cancellation once the action was stopped, so no file comes after a Stop). The stages are optional and checked against the definition: `requires(params, {signal, meta})` answers the actions to apply first, `[{type, params}]` (only for an action that records a step); `load(params, {signal, meta, waitOnPerson})` reads the data the handler works on before the action takes its turn, holding no domain, and its answer reaches the handler as `ctx.loaded` (only for an action that records a step and does not prepare, else a `ContractError` `action-handler-load`; {ref}`data loaded first <loaded-first>`); `plan(params, ctx)` and `prepare(planned, {signal, meta, heavy})` are given exactly for a definition with `prepares`, whose handler then also receives `ctx.planned` and `ctx.prepared` ({ref}`prepared-actions`). |
| `provideLater(of, arrives)` | Name actions (`of(type)`) whose implementations come with code the page loads later than it takes its first command (the analyses', `main.js`): one dispatched before waits for `arrives()`, before what its caller asks for next, and Stop ends it; it is refused (`action-not-provided`) where the code could not load. Returns its remover. |
| `provideEstimate(type, estimator)` | What an action of `type` would cost, from what this page measured: `{ms, bytes, what}` (each null when not known), and `requires` (`[{type, params}]`, the actions its run applies first, as its `requires` stage will name them): the dispatcher estimates each by its own owner's estimate and adds them, time and bytes summed, their words after the run's own (`analysis.run` of Gene signature names a `compute.score-genes` step a set); the presence judges heavy work by the sum. Provided for `analysis.run`, `cells.read-genes` and `cells.open`, and by the history (`history/actions.js`) for `history.squash`, `history.branch.delete` and `history.step.delete` (what they would refuse, refused before the person is asked) and for what applies steps again, priced by the time those steps took when recorded: `history.step.delete`, `history.branch.without`, `history.branch.apply`, `history.verify` and `history.replay` (the saved state's steps, read from its first chunks; a replay of a step that summed the cells' totals is heavy before it starts). |
| `provideViewNames(refuse)` | What refuses a call whose `view` is no "View N": `refuse(name)` throws the refusal of `resolveViewName`, which says the views open. The schema alone knows the form, not the views |
| `recordObserved(type, params, meta, outcome, {after, person})` | Record a change its owner already made (below). |
| `addSettler(settle)`, `settle()` | A gesture recorded only once it settles (a camera drag) registers how to end it now; the history calls `settle()` before it moves, so a move never starts before the gesture is a step. |
| `stop(match)` | Stop the dispatches whose meta matches (the person's Stop of an agent turn), from the moment they are dispatched: one waiting for its estimate, the person's answer, the gate or its turn behind another action on its domains never runs (the one before it goes on); one waiting for an action it requires ends with that action; one loading, planning or preparing ends having changed nothing (a preparing one at once, whatever its implementation waits for); one running ends as a cancellation and a change is rolled back (one that `keepsWhenStopped` answers and keeps its step). |
| `running()` | The changes running now, oldest first (what a move waits for: "Waiting for …"). An action that prepares is among them while it reads what it requires, while it plans and while it lands, never while it prepares; one that loads first, never while it loads. |
| `preparing()` | The actions whose long work runs now (`prepare`), holding no state: `[{type, title}]`, oldest first. |
| `whenPrepared()` | Resolves once no dispatch of an action that prepares, and none that waits for an action it requires, is under way: every such result has landed or its action has ended. What a test or a host waits for where `idle()` passes long work. |
| `closePlanned(words)` | End the work planned in the history that is being replaced: every action that requires, loads first or prepares now is cancelled (kind `closed`, as when the dataset closes). `history.load` calls it once the saved history is read and before the histories are replaced, so a computation planned on a state that is gone never lands in the loaded one; a load that is refused ends nothing, and an undo, a redo, a jump and a history switched end nothing. |
| `provided(type)`, `unprovided()` | Whether a type has an implementation now; every type that has none. |
| `setRecorder`, `setGate`, `setConfirmer` | Installed by the history (recorder and gate) and by the agent presence (`app/agent/presence/index.js`: the person's permissions). |
| `setNamer` | Installed with the reads (`app/actions/genes-named.js`): the genes a notebook's or an agent's action names by a common name (`PD-1`) put as the data's own (`PDCD1`) before it is asked about, run and recorded, and what was understood in `said`, which a refusal says after its own words; one gene wanted and several meant is refused (`ambiguous-gene`). Where the common names cannot be read, `said` holds that, and `genes.search` answers it as `note` (`commonNamesForCaller`). A gene is known by the schema: a field of `var`, or a string marked `x-gene` ('name' in a list, 'list' for a typed text of them) |
| `subscribe(listener)` | Every dispatch, reads included, as it starts and ends: `{kind: 'start' | 'done' | 'failed', type, params, meta, step?, outcome?, error?}`; `asking`, then `answered` (`allowed`), when the person is asked about an agent's change; and `waiting` (`labels`, `stop`, `quiet`), again when its labels change, then `waited`, while an action waits for others before it begins: one that takes the state whole ({ref}`what takes the state whole <awaits-loads>`), one that changes the open cells while a field is read for them ({ref}`data loaded first <loaded-first>`), or, `quiet`, a caller's command behind its own earlier ones ({ref}`a caller's commands in order <caller-order>`) or, with `opening` too, behind an opening under way ({ref}`what needs every cell <awaits-opening>`). |
| `idle()` | Resolves once every dispatch has ended, those made meanwhile included, but for those waiting for the person's go-ahead. A dispatch counts from the moment it is made, so one waiting at the history's gate or for its estimate counts; one waiting for the person's answer does not, from the moment the confirmer asks the person (its `asking()`; a change the settings allow at once is never waiting) until the answer: asked at its start, by its implementation (`ctx.confirm`, `ctx.confirmLink`, `ctx.confirmReplacing`, `ctx.confirmDatasetWrite`, `ctx.heavy`), or about heavy work an internal dispatch it runs finds; nor does one whose implementation awaits an answer no confirmer asks (`ctx.waitOnPerson(answer)`: a dialog of the page's own, the browser's file picker or permission prompt), from the moment it awaits it until it settles. Nor does one whose long work runs (`prepare`), or that waits for a required action in either state: that work holds no state, and the page awaits `idle()` (the history's `idle()`, which the State panel's step revealer awaits), so counting it would hold a revealed step for minutes. One that loads first counts while it loads, though it holds no domain either: it lands as soon as its data is in, so what waits for the page to settle waits for the coloring or the filter asked. It is judged again whenever a dispatch ends, the person is asked or answers, or long work begins or ends. For a control's caller (tests, a host); never awaited inside a dispatch. |
| `whenApplied()` | Resolves once no change is applying (the changes past the gate). What the history's own moves and the save path wait for from inside their turn, where a change waiting at the gate waits for them. One that reads its data first is not applying while it reads: a save waited for it before its turn (`awaitsLoads`). |
| `whenLanded()` | Resolves once no change asked for is still to land: at the gate, applying, or reading the data it loads first; not one waiting for the person's answer or running long work. An action that takes the state whole waits the same way ({ref}`what takes the state whole <awaits-loads>`); outside any dispatch, what takes it whole waits for this (the viewer host's session request, bounded by the host's own timeout: `viewer-host/host-channel.js`). |
| `viewsChanging()` | Whether an action that sets the views is under way ({ref}`the view about to be seen <views-first>`). A press on a pane, **Show centroids** and **Show labels** are then dispatched, in their order, instead of observed, and a menu shows a choice made now in whichever view comes to be in focus. |
| `whenViewsSet(signal)` | Resolves once the views are set as asked for by now, and what was asked of them since is applied or reads its data. What an act on the view in focus waits for that is no dispatch: the figure's Download. |
| `retire()` | The application's teardown (`main.js`), before the state domains' owners are withdrawn: every dispatch under way ends with one cancellation (kind `closed`) wherever it is, its recording included, so none records a step or puts state back into a withdrawn owner; every later dispatch is refused with it. Synchronous, and final for the page. |

### Who dispatches, and with which origin

`meta` is `{origin, agent?, connection?, host?, turn?, signal?}`, plus, for a
turn, what the history's turn record keeps: `model` (an agent's),
`conversation`, `message` and `turnLabel` (what the turn was asked).
`origin` is one of `ACTION_ORIGINS` and defaults to `user`. An `agent` origin
must name its agent (Claude, ChatGPT, Claude Code); `connection` is `{id,
kind: 'chat' | 'connector' | 'local', client, host}` (`AGENT_CONNECTION_KINDS`),
what a permission "for this chat" or "for this connection" keys on. The
history alone passes `rewrite` (a deleted step's dependant applied again into
its own record), `replayOf` (the step a replay applies) and `internal` (a
pass through its own gate). The dispatcher alone sets `chain` (`{id, of}`:
the run of required actions a dispatch is part of, `of` the type of the
action that required them): whatever `chain` a caller passes is never read.

| Origin | Dispatched by |
|---|---|
| `user` | Every control (`dispatchFromControl`), and `recordObserved` from a control or gesture |
| `agent` | One tool call (`app/agent/bridge/tool-call.js` `runToolCall`): the chat bar (connection kind `chat`), the relay client for Claude or ChatGPT (`connector`) and a local `cellucid mcp` through the viewer channel (`local`), each `{origin: 'agent', agent, connection, turn, signal}` |
| `host` | A Python or R viewer's `action` command (`app/viewer-host/command-handler.js`), with the host's language, and its `turn` inside a notebook turn |
| `replay` | The history re-applying the steps after a deleted one (`internal: true, rewrite: <step>`), a restore as new, and `history.replay` (`replayOf: <step>`) |
| `startup` | Not dispatched: the origin of a history's root step and of a change kept as "Changed outside the history" |
| `session` | `session/recompute-results.js`: once a session file or saved state shared without its results is shown, each analysis whose result was left out is run again through `analysis.run`, an ordinary step. A loaded session otherwise puts values back and does not dispatch. Also the origin of a paused draft that a save, a share or a load settles |

### What one dispatch does

1. **Check.** `catalog.check` refuses parameters outside the schema with a
   `TypeError` whose message names the parameter. Nothing is recorded.
2. **Implementation.** A type nobody provides is refused
   (`ActionRefused`, code `action-not-provided`: "… is not available on this page
   yet"), so an action whose owner is not on the page (a panel never opened)
   says so instead of doing nothing. An analysis action on a panel that is
   hidden is refused by its implementation with a sentence saying the panel
   is not shown.
3. **A caller's order, and the views.** A command of a notebook or of an agent
   waits here for that caller's own earlier ones
   ({ref}`a caller's commands in order <caller-order>`). An action on the view in
   focus waits for the views asked for before it, and its parameters are read
   again then ({ref}`the view about to be seen <views-first>`).
4. **Stepless effects.** A `read`, a `control` (a stop of work under way), a
   `history` move, a `dataset` opened and an `outside` act run at once, with no recorder and no gate (the history runs its move exclusively itself; waiting
   at its gate would wait for that move), and is stopped with its caller's
   signal. One that takes the state whole first waits for the changes still
   to land ({ref}`what takes the state whole <awaits-loads>`). A read stopped ends at once, wherever its implementation is; the
   others end when their implementation does, with what they did.
5. **Ordering.** For every other action: an agent's change passes the
   confirmer (the person's permissions: allowed, refused, or asked while the
   agent waits); a kept view waits for the changes asked for before it to
   land ({ref}`what takes the state whole <awaits-loads>`); the dispatch waits at the history's gate (unless `internal`);
   a `supersede` action aborts the unfinished dispatch of its type
   (`ActionRefused`, kind `superseded`), when it is a newer choice of the
   person or of the same caller; an action that loads first reads
   its data then, holding no domain ({ref}`data loaded first <loaded-first>`); then it waits for
   every action in flight whose `touches` overlap its own. Two actions on
   overlapping domains run one after the other in the order they reach this
   point: in dispatch order, but for one that loads first, which takes its
   place once its data is in. Actions on disjoint domains run side by side.
6. **Before.** The recorder captures the touched domains (the history's
   `recorder.before`), healing first any change made outside an action
   (below). That recorder is the one told how the action ended (steps 7 and
   8), whichever is installed by then: another dataset opened meanwhile has
   a history of its own, which never puts back or records the replaced
   dataset's change; the replaced history, retired, does neither.
7. **Handler.** The implementation runs with an abort signal. If it throws
   after changing something, `recorder.failed` captures the touched domains
   and puts the before-values back, so a failed action leaves no half-state;
   a domain the person changed meanwhile by an act of their own (an observed
   change with `person`) keeps the person's change, its own step.
   An action stopped while it runs (the person's Stop, the page closing)
   ends as a cancellation and is put back the same way even when its
   implementation did not watch the signal and ran to its end: the
   dispatcher checks the signal once the handler settles. One superseded by
   a newer dispatch of its type that still ran to its end keeps its step
   (the newer runs right after it; putting back what it replaces at once
   would read again for nothing), and so does one whose definition says it
   keeps what it did when stopped (`keepsWhenStopped`: `camera-path.play`,
   whose camera stays where the film stopped, as a pause leaves it; its
   implementation hears the signal, ends where it is and answers `ended:
   "stopped"`) (`tests/action-dispatch-stop-contract.test.mjs`).
   The dispatcher therefore waits for a stopped change's handler to end:
   a handler that never ends keeps its dispatch in flight, and
   `dispatcher.whenApplied()` (every history move, a save) waits with it, and `idle()` too. Every
   wait of a handler must end, or hear its signal, and hearing it
   means stopping the work it waits for, not only ceasing to wait: work
   that ran on after the rollback would land on the state put back. The
   shared waits take the signal down to the work
   (`tests/analysis-action-stop-contract.test.mjs`,
   `tests/cells-reading-stop-contract.test.mjs`,
   `tests/action-stop-reaches-work-contract.test.mjs`): an analysis's
   `whenSettled({signal})` and the window manager's
   `whenWindowSettled(id, {signal})` stop the analysis's request (its job
   canceled, an update in its delay dropped) and throw once it has ended;
   `takeRun({signal})` never takes a run stopped while it waits for the
   open cells or the gene sample; the open dataset read again
   (`reopenOpenDataset(cellSubset, {signal})`, `reopenKeeping`) is canceled
   as its Cancel cancels it; genes read for more cells
   (`readGenesForMoreCellsSaid(..., {signal})`) stop as Stop on their card
   does; a view's embedding (`setViewRepresentation(id, key, {followsDefault,
   signal})` and its callers) stops waiting for its turn or its coordinates
   and publishes nothing; a field copied (`duplicateField(..., {signal})`)
   stops its read; a report's picture steps (`history.report`) jump with the
   signal and come back to the step shown.
8. **After.** The recorder captures the touched domains again and adds one
   step when any hash changed (`recorder.after`). The handler's outcome is
   kept only as scalars on the step (`summarizeOutcome`: counts and names,
   never arrays of cells), and `arrays` when it has one: the stored arrays
   the step made, `[{slot, key}]` in an order its parameters fix, which a
   replay compares with the keys it makes
   ({ref}`the arrays a replay made <replay-arrays>`).

Before the dataset's first history starts (while its starting view is put
back), the recorder answers nothing: an action is applied and not recorded,
and what it did is part of the state the history starts from.

(prepared-actions)=
### Required actions, data loaded first, and results prepared by long work

Three things an implementation may add to the order above, each after the
go-ahead (step 5's confirmer), and one action that is dispatched as another. The reasons are in
{doc}`33_decisions_actions_domains_and_history`.

**Required actions** (`provide(type, handler, {requires})`).
`requires(params, {signal, meta})` answers the actions that must be applied
first, `[{type, params}]`, or none when the state has what the action needs.
It is read in order, as a plan is (below). Each is dispatched as an action
of its own, one after the other: its own check, its own stages, its own
step, for the same origin, agent and turn, under the outer dispatch's
signal.

- The run is one chain: the required dispatches' meta, and the outer
  action's from then on, carry `chain: {id, of}`. A required dispatch is not
  asked about again (the outer action's go-ahead was asked with the whole
  run's estimate, which its `provideEstimate` prices), and heavy work it
  finds (`ctx.heavy`) is asked as the outer action's.
- A requirement is a change the history can undo: one that records no step
  or names a `confirm` is a `TypeError`, since the outer go-ahead would cover
  what no undo takes back.
- One that fails or is refused ends the outer action with `ActionRefused`,
  code `requirement-failed` ("Sum needs Mark first, which was not done:
  …"), keeping the refusal's `missing` and the failure as `cause`. The
  required steps already recorded stay: each is a valid step, and a retry
  finds them done. A cancellation passes as itself.
- In a replay the required dispatch is internal too and replays no step
  (`replayOf` null): a step that needs here what its source's file stored
  makes a step the source did not have. A step applied again in place
  (`rewrite`, a deleted step's dependant) cannot add a step before itself,
  so a requirement there is a refusal (`requirement-missing`) and the step
  is kept, flagged.

(recorded-as)=
**An action recorded as another** (`recordedAs` in its definition). An
agent draws a box on a picture of a view (`highlight.box`, as fractions of
the picture); the step it makes is the cells the box holds, as a person's
Box records them (`highlight.cells`, tool `box`), so it replays on any page
and on another dataset without the picture. Its handler, read in order with
the actions on the domains it touches as a plan is, answers the parameters
of the action it is recorded as; the dispatcher then dispatches that action
in its place with the same meta, asked about, ordered and recorded as
itself, and answers what that dispatch answers. It is never asked about
itself, records no step of its own, and has no other stage
(`ContractError` `action-handler-recorded-as`). Its implementation for
`highlight.box` is `app/reads/picture-boxes.js`: each picture of one view's
plot keeps its frame (where the plot stands in the picture, what of the
pane's viewport fills it, the projection, and which positions and visible
cells it drew), and the box is read by the Box tool's own hit test under that
projection. Once the view shows other positions or other cells the box is
refused (`picture-stale`). Pictures are numbered through every load of the
page in one tab (`sessionStorage`), so a number an agent was given before a
reload never names a later picture.

**An action that prepares** (`prepares` in its definition; `plan` and
`prepare` in its implementation) is applied in three stages.

1. **Plan**, short and in order. The dispatch waits at the gate (unless
   `internal`) and for the actions in flight on the domains it reads or
   touches, and is itself in flight over those domains: a move of the
   history waits for it. Its `start` is told here. The recorder takes a
   reading (`recorder.reading`: the hash of each declared input as shown
   now, the time, and an agent's binding refusal, {ref}`declared-inputs`),
   then `plan(params, ctx)` reads what the work needs and changes nothing. A
   refusal here has cost nothing. What it answers is opaque to the
   dispatcher but for `reads`: when given, the declared inputs it read, to
   which the reading is narrowed.
2. **Prepare**, long and outside every order.
   `prepare(planned, {signal, meta, heavy})` holds no domain: it is not in
   flight, so the person's actions, every move of the history and
   `whenApplied()` pass it, and `idle()` does too. `preparing()` lists it
   and `whenPrepared()` waits for it. Stopped, the dispatch ends at once;
   the implementation hears the signal and gives back what it took.
3. **Land.** The gate again, then steps 5 to 8 above as for any change, with
   the reading handed to `recorder.before` and `ctx.planned` and
   `ctx.prepared` to the handler, which only puts the result into the state.
   The step is added at the head as it is then, on the branch a new step
   takes there, with the reading as its inputs and the time since the plan
   as its duration.

Whatever ends it before the landing (a refusal, a failure, a Stop, the page
closing) releases the reading; nothing was changed, so nothing is put back.
The recorder that took the reading is the one the landing is recorded by:
when another dataset's history takes its place meanwhile (`setRecorder`),
the action is stopped there and then with a cancellation (kind `closed`),
its work hears the signal, and its handler never runs. An
agent's turn the person left is refused at the plan, before any work, and
again at the landing (`turn-moved`); the finished result is then named by no
state, and its implementation lets it go.
`tests/action-prepare-contract.test.mjs` holds all of this with toy
actions.

(loaded-first)=
**Data loaded first** (`provide(type, handler, {load})`). An action whose
handler works on a field's data (a coloring, a copy of a field, a filter or
an edit of a categorical field's categories) reads that data before it takes
its place in the order, so a gene read on a slow link, or offline until the
connection is back, holds nothing else.

1. **Load**, after the go-ahead, what it requires and the gate.
   `load(params, {signal, meta, waitOnPerson, onEnd})` reads what the handler
   needs. It holds no domain: it is not in flight (`running()`), so the
   person's other actions, every move of the history and `whenApplied()`
   pass it. `idle()` waits for it, as the action lands when its data is in.
   Its `start` is told as it begins, and from then on a newer choice of the
   person or of the same caller ends it (kind `superseded`); a coloring the
   history applies again (a replay, a delete) never does. It records nothing: no
   reading is taken, so the step takes its inputs as they are when it
   lands, and an input changed while it loaded makes no step stale. Until it
   is applied it is planned work of the recorder installed when it began:
   another dataset shown or a history loaded ends it (`setRecorder`,
   `closePlanned`). A refusal (a name that resolves to nothing), a failure
   of the read or a Stop ends it at once, having changed nothing, whatever
   the read itself does after.
2. **Land.** Steps 5 to 8 above as for any change, the
   handler given what the load answered as `ctx.loaded`. It finds its data
   read and resolves at once, reading it again in order only when it was let
   go meanwhile (the residency budget).

Nothing comes between the two (`applyLoaded`):

- **The history.** When it took a turn while the load ran, or holds one as
  the load ends (a move, a replay, a delete's re-apply), what the load
  answered is dropped, its refusal included, and the load runs again after
  that turn: at once, for what was read already. A turn may read the cells
  again, and may show another field through the owner the load reads
  through, which ends it there. The action is applied in the same turn of the
  page as its load is seen to end with the history holding none.
- **The open cells** are held from the load until the landing has ended,
  however it ends (`data/open-cells-work.js` `leaseOpenCells`), and let go
  while the history holds its turn. A progressive opening's step waits for
  both. An action that changes them (`touches` has `cells`, and a domain the
  loading one touches: `cells.open`, `history.step.revert`) takes its turn
  only when no load is under way, and no load begins while one is in its
  turn: each would wait for the other.

A load may therefore run more than once for one dispatch. What it gives to
`onEnd(run)` is called once: when the dispatch has ended, or when that load is
dropped to run again.

(asked-for)=
**What it is asked for.** The person may select another view while a gene is
read. A coloring belongs to the view it was asked for: the one its optional
`view` names ("View N"), else the one in focus as it was asked. The
implementation answers it once, before anything waits (`aim(params)`:
`{id, name}`; for a notebook's or an agent's command, once its earlier ones
have ended), and the load and the landing are given it (`ctx.aim`):

- the load goes on when the focus moves: a field is read for every view, and
  its read is judged by the column it reads, not by the view in focus
  (`state/managers/field/loading.js` `isCurrentLoadOwner`). The menus name the
  choice under way, and are held, only while its view is in focus; a gene's
  colors on the cells read so far are drawn in its view alone;
- the landing colors that view. One not in focus is visited for it
  (`state/domains/view-list.js` `inView`), and the focus stays the person's;
- closed by then, the action is refused (`coloring-view-closed`), naming the
  field and the view;
- the step holds `view` only when another view is in focus as it lands
  (`ctx.stepWith(params)`, checked against the action's schema), so a replay,
  whose focus is the recorded one, colors the same view.

`field.duplicate`, whose copy a view is colored by, takes the same path: the
copy is of the field as that view shows it. `view.embedding.set` and
`.default` give their view as an `aim` too, so the embeddings one script
chooses for two views both land.

`color.by` and `field.duplicate` load their field as the field selector's
choice under way (`ui/modules/field-selector.js`, its interaction owner,
`field-interaction-owner.js`): Cancel on its "Load gene" card ends it,
and the load answers the choice's token. The landing shows the field only
while that token is still the latest choice, so an older coloring never
lands over a newer choice of either action, a session restored or a dataset
replaced; one that a session or a dataset retired says so. A
gene of a subsample's cell-major matrix is drawn on the cells read so far
while it loads, as before. The actions whose handler reads a field's codes
or values (`resolveLoadedField`: the four `filter.category.*`,
`category.rename`, `category.merge`, `category.delete`, `field.group`,
`field.from-table`, `field.combine`,
`field.consensus`, `color.category`, `color.category.palette`,
`color.category.small-on-top`,
`field.create-from-pages` with `rest`, and `field.cut`,
`filter.continuous.range` and `.reset`, whose field or gene need not be the
one the view is colored by)
load it with `loadField` (`app/actions/targets/fields.js`,
`state/actions/field-actions.js` `FIELDS_READ_FIRST`). The legend's
checkboxes show a click at once and the state once its action ends,
however it ends (`ui/modules/legend/categorical-legend.js`). The reasons
are in {doc}`33_decisions_actions_domains_and_history`;
`tests/action-prepare-contract.test.mjs` holds the stage with a toy pick
whose value a link the test answers, and
`tests/browser/gene-loading-waits.spec.mjs` a legend click while a gene is
read offline.

(caller-order)=
**A notebook's or an agent's commands, in order.** A script does what its
lines say, so the commands of one caller (a notebook, by its language; an
agent, by its connection) act as if each had ended before the next began. A
command waits, before its estimate and before the person is asked about it,
for each earlier one of its caller still under way that changes what it
changes, reads or takes as its context, one still reading its data included
(`earlierOfCaller`): a color range set after `color.by` is that coloring's,
though its gene is still read. An action that declares nothing of the state (a
read, a move of the history, a file written) waits for every change its
caller asked for before it; commands that share nothing still run side by
side. A `control` (a stop, a cancel) waits for nothing, and nothing waits for
an earlier command that waits for the person or runs long work (`prepare`).

A caller's newer choice (`supersede`: another `color.by`) replaces its older
one when it follows it directly and is for the same view ({ref}`what it is
asked for <asked-for>`); for another view, both land. When another of its commands stands between
the two (`color_by(A)`, `view_keep()`, `color_by(B)`), that command was asked
for on the older choice, so the older one lands first. A choice of a notebook
or an agent never ends one of the person or of another caller: it waits until
that one has landed or ended (`begunBefore`). The person's newest choice ends
any, whoever asked for it, and the person's clicks wait for no load: the
person sees what is still read. The wait is told (`waiting`, with `quiet`: no
card for a caller's own order).

(awaits-opening)=
**What needs every cell waits for the opening** (a definition's `awaitsOpening`).
A large dataset is shown with a first view, and the rest of the cells asked for are
read in the background (`app/open-cells-resize.js`). A notebook or an agent sees no
opening move: a computation begun in that time would be of a part of the cells and
out of date when they are there. So its computations, analyses and files begin once no
opening is under way, before they are estimated or asked about (`openedInFull`), by
the event of `data/opening-rest.js`, which is told by the growth's owner. The person's
own begin at once. The wait is told (`waiting`, with `opening` and `quiet`), holds
nothing, and neither `idle()` nor a save waits for it. Reads and cheap changes do not
wait: `dataset.summary` and `dataset.open` answer how many cells are to come
(`opening`), and an agent's other reads say so (`agent/while-opening.js`).

(awaits-loads)=
**What takes the state whole waits for what is loading** (a definition's
`awaitsLoads`: `history.share`, `history.save`, `history.anndata.save`,
`view.keep`). A session file, a saved state, a copy of the dataset and a
kept view hold what the person last chose, so such an action begins, after
its go-ahead, once the changes asked for before it have landed or ended, a
coloring still reading its gene included (`landedBefore`). The person's save
waits for every change under way; a kept view, itself a change, only for those
asked for before it, so two never wait for each other, and a notebook's or an
agent's save likewise, so what it asks for after the save is not in it. A step the history
applies again (`internal`) and an action another requires wait for
nothing: they run inside a turn where that change could not land. It holds
nothing while it waits: a legend click applies at once, the history moves,
and a newer choice that takes the place of the one it waited for is the one
it holds. A change that fails or is stopped meanwhile leaves what is shown,
and the action goes on with that. A change waiting for the person's answer
or running long work (`prepare`) is not waited for: it holds no state yet.
The wait may last as long as a gene takes to read, offline until the
connection is back, so subscribers hear it (`waiting`, with the labels of
what it waits for, again when they change, and `stop`; then `waited`). Its
card (`actions/wait-cards.js`) says "Waiting for 1 change", names it behind
its (i), and its Cancel ends the action having done nothing, a cancellation
of the person (`user`), said quietly; the Save dialog's Cancel ends its save
the same way. Cancel on the gene's own card ends the gene instead, and the
save goes on with what is shown. A save holds no field choice while it
writes: one made meanwhile lands after it, and the file holds the history
and what is shown read in one turn (`history.js` `readWhole`).
`whenLanded()` is the same wait outside any dispatch.

(views-first)=
**What is asked of the view in focus after Keep view is of the kept view** (a
definition's `setsViews`). The kept view takes the focus once it is made: after a
capture that lasts longer the more cells there are, and after a gene still being
read. A color, a filter, an embedding, a camera or a figure chosen in that time is
meant for the view the person asked to see, so an action on the view in focus begins
once every action that sets the views asked for before it has ended
(`viewsSetBefore`). It is of the view in focus when its control names that view
(its parameters are a function then, `targets/views.js` `ofViewInFocus`: read at the
press, which refuses what is wrong at once, and again after the wait), or when it
names none and meets what a view holds (`PER_VIEW_DOMAINS`, by `meets`). One that
names its view, or is of no view, waits for nothing, and nothing is switched off.
Selecting, removing and clearing views come in the order asked too.

The person's changes wait in line (`standInLine`), each behind the one before it, so
their steps are in the order asked and an undo asked for meanwhile takes back the last
of them, not the view. One that loads first keeps its place when its data is there
already (`readAtOnce`); a longer read holds nothing, as every load. While Keep view
itself waits for a load ({ref}`what takes the state whole <awaits-loads>`), none of them
has a place: a move of the history passes them all, and their wait is told as any wait
(`waiting`, a card with Cancel). With the kept view canceled or refused, they are of
the view shown.

A view a notebook or an agent asks for counts for others once it is in line
(`settingViews`): while it waits for that caller's own gene or for the person's
go-ahead, the person sees, and means, the view shown. A command of a notebook or an
agent waits for the person's views as the person's changes do, without a place in line.
`tests/view-in-focus-order-contract.test.mjs` holds the rule with toy views and the
app's own definitions, `tests/browser/actions-views-camera.spec.mjs` with the page's
controls.

What does not wait, and takes what is on screen: the autosave, which writes
each step as it is recorded (a change still loading is no step yet); the
graphics reset's capture (offline the gene may never come, and the file
must be written); a figure (but for a view being kept, above), a picture
(`view.picture`), the report, a read and leaving the page. A notebook's or an agent's still waits for what that
caller itself asked for before ({ref}`a caller's commands in order <caller-order>`). The reasons are in
{doc}`33_decisions_actions_domains_and_history`;
`tests/action-prepare-contract.test.mjs` holds the wait with a toy save and
a toy kept view, `tests/browser/gene-loading-waits.spec.mjs` with Save and
Keep view while a gene is read offline, and
`tests/browser/h5ad-ui-smoke.spec.mjs` with a Save while a field loads.

### Refusals

`ActionRefused(message, {code, type, missing, cause})` is an action that was not applied, with
one sentence a person, an agent or a replay can act on: it says what there is
instead. `code` names the rule it was refused by, one of
`app/actions/refusal-codes.js` (`ACTION_REFUSAL_CODES`; any other code is a
mistake in the code and throws), and `kind` is that rule's category, which a reader acts on:
`unavailable`, `busy`, `no-target`, `ambiguous`, `bad-params`, `refused`,
`not-permitted`, `needs-person`, `declined`, `canceled`, `superseded` or
`failed`. A rule that holds in several places has one code (`no-dataset-open`,
`field-name-taken`), with the place in its sentence; tests tell refusals apart
by `code`, never by their words. The name of a code says the rule, not the
category: `kind` says that. A refusal that passes on another's (a control's
value check, a kernel's rule) keeps it as its `cause`, whose own `code` is the
finer rule.
A refusal whose name resolves to nothing carries `missing` (`{kind: 'field' |
'category' | 'gene', name, field}`), which a replay's report keeps so "Use
instead" can offer another name.
A schema problem is a `TypeError`, not an `ActionRefused`; both reach an agent
as its tool's error and a host as its `command_error`.

`app/actions/control-dispatch.js` is how a control dispatches:
`dispatchFromControl(type, params, {failure, category, signal})` dispatches
with origin `user` and says a failure once in a notification
(`reportActionFailure`: a refusal as its own sentence, any other failure after
what was being done, `"<failure>: <message>"`); a cancellation and a
superseded choice are quiet (`isQuietFailure`) and resolve `null`.
`createLatestDispatch(type)` is for a drag: while one dispatch runs, newer
values replace each other and the last is dispatched next, so a fast drag
never queues one step per frame, and the action's `coalesce` makes the drag one
step. A control that chooses among what is shown (a page, a step, a coloring)
uses `dispatchChoice(type, params, shown, dispatch)`: a choice is shown only once
the actions before it are done, so until then a press goes by what was asked for
last (`askedLast` of the dispatcher), not by what is still shown. A control that
turns to the next value goes on from `askedValues(type, of)`.

### Observed changes

`recordObserved(type, params, meta, outcome, {after, person})` records a change its owner has
already made. It must be called synchronously from the owner's change event,
so a change the history itself makes while showing another step is never a
step. Its callers on main:

| Caller | Records |
|---|---|
| `ui/modules/settings-actions.js` | `setting.set` for every `input` or `change` on a settings control |
| `ui/modules/camera-controls.js` | `camera.set` when the camera settles after a gesture (a drag, a wheel, keys, a camera path played from the transport bar); consecutive ones on one view coalesce. A path played by `camera-path.play` (an agent, a notebook) is that action's step: the settles on the way are inside it |
| `ui/modules/view-controls.js` | `view.focus` on a click on a pane |
| `ui/modules/layout-actions.js`, `ui/modules/sidebar-controls.js`, `app/dockable-accordions.js` | sections opened, the sidebar's width, panels docked, floated and moved |
| `app/analysis/actions.js` | a person's changes in an analysis panel or window (view, plot, size and window), recorded once the work they started settles |
| `ui/modules/cinematic-camera/index.js` | `camera-path.playback.set`: the Camera Path's playback settings |
| `ui/modules/figure-export/figure-export-ui.js` | `figure-export.set`: the Figure export panel's settings (`figureExport` in `app/state/domains/settings.js`, the `settings` domain's record) |
| `app/compute/ui/gestures/scrub.js` | `color.by` when a scrub of a Leiden ladder is let go, with the recolor of the rung let go as `after`; a key's move observed at its key, with its let-go as `after` |

**A change that sets off more work** (an analysis's redraw, its run after a
delay) passes that work as `after`: it is under way from the change
(`history.idle` waits for it), registered the moment the person makes the
change and recorded once the work settles, one step holding all of it. Work
that resolves `false` says the change never came to be (a scrub let go on a
rung its recolor never showed: a newer move took over, the mode closed), and
nothing is recorded. A change whose step is known only once its work ends
(the scrub's let-go, recorded once the view shows the rung) is observed at its
event with that work as `after`, never recorded after awaiting the work: in
between, nothing would count toward `history.idle`, and a move or an action on
its domains could go first. A change its owner ends on an event of its own, not
the control's, first runs the control's input that has not run yet: a slider
drag let go on the window's `pointerup` runs the slider's move no frame has run
yet (`createSliderField`'s `flush`) before it is observed, so a release that
comes before any frame ends on the last position. A change let go only once the
keys rest (the scrub's keys) is observed at each key with the let-go as
`after`; the next key's change takes over and the earlier one resolves `false`,
so the keys resting are one step, and `history.idle` covers it from the first
key, not from the settle. A change made while the history restores is
ignored at that moment. A camera
gesture is recorded when the viewer says it settled, which is never while
it is held (a drag paused with the button down is one step); an action on the
cameras that starts while it still moves, or a move of the history, ends it
first (`addSettler`), so no camera motion is met as a change made outside an
action. Page chrome is no action and no state: the phone sheet, scroll,
focus, which panel is in front, and input modes (the selection tool, Select
mode); the selection tool's pressed button is carried in a session file's
`chrome` ({doc}`10_sessions_persistence_and_serialization`), never a step.

While such a change waits for its work, an action whose step takes from its
domains waits for it, so the change is its own step and the action's step
holds only what the action did: an action touching those domains, one
reading them now (its declared inputs, and the domains whose value may hold
an array its parameters name), an action's plan reading them, and every move
of the history (`history.js` `observedRecorded`). An action on other domains
is not held back. A change observed while an action captures its domains
makes it capture again once that change is recorded, so a gesture that ends
as an action starts is never kept as "Changed outside the history". The wait
ends at once when the action is stopped (the recorder's `before` and
`reading` take the dispatch's `signal`); it has changed nothing. Two observed
changes on one domain, the first still settling, cannot be separated by
order (both have changed the state when they are heard); each stays its own
step ({doc}`33_decisions_actions_domains_and_history`).

The history records observed changes one after the other, each against what
it shows when recorded, and never while it is putting values back
(`restoringDepth`). A change observed while a dispatched action on the same
domains is applying belongs to that action's step and is not recorded on its
own — unless its caller says it is the person's own act (`{person: true}`:
the analyses' changes, settings controls, a panel's drag or press, the
sidebar's width): that is its own step, and a rollback of the running action
(`recorder.failed`) leaves the domains it changed as the person made them
(the token's `meanwhile`), so a window closed with × while its run runs
stays closed when the stopped run is rolled back. The events a restore or
`setting.set` itself dispatches on a control are never steps
(`isApplyingControls()` in `state-serializer/ui-controls.js`).

### Outcomes as JSON

`outcomeAsJson` (`app/actions/outcome.js`) is what an agent's tool result and
a host's `action_result` carry: typed arrays become arrays, Maps objects (or
pairs), Sets arrays, BigInts their text, Dates ISO text, a non-finite number
`null`; a picture (an image `Blob`) moves to `images` and the JSON says where
it was. Converting never fails on a value the action made, so an action that
changed the viewer is never answered as if it had not; only an outcome that
refers to itself is refused.

---

## Names, never positions (`app/actions/targets/`)

Every parameter names its target the way the app shows it, so a step replays
on another dataset that has the same names, and a refusal can say what there
is. Every action and read resolves names through these modules, never a copy
of its own:

| Module | Resolves | Refuses with |
|---|---|---|
| `targets/fields.js` | A field or gene by `{source, key}` (`resolveField`), a category by its label, a deleted field by the name it had, a new field name | The fields like it, else the fields there are; for a gene, the gene list's own words (`app/utils/gene-lookup.js`) and a name that differs only in case |
| `targets/pages.js` | A highlight page by its name (`resolvePage`), a group by its label (`resolveGroup`) | `no-such-page`, `ambiguous-page`, `no-such-group`, `ambiguous-group`, listing the names there are |
| `targets/views.js` | A view as the Compare views list names it: `"View N"`, the N-th row (the live view unless hidden, then the kept views in the order they were kept) (`resolveViewName`, `viewNameOf`, `openViewIds`); the name a view was given (`view.rename`) is a label beside that number, never its address (`viewLabelOf`, `viewWords`: `View 2 "Early"`, the name quoted as data; `checkViewLabel`) | `no-such-view`, saying which views are open; text of another form (`live`) is refused the same way by the dispatcher; `view-name-form` for a name that is not one trimmed line, `view-name-numbered` for one of the form "View N". Kept-view ids (`snap_N`) are the viewer's counters and never leave the page |
| `targets/names.js` | How a refusal lists names: `"a", "b" and "c"`, the first eight and how many more (`listNames`); a category's label (`categoryLabel`) | |

Cells are named by original position (their 0-based `obs` row), the
`x-cells` parameters; `data/cell-identity.js` converts them to the open cells.

---

## The state domains

### The eighteen domains

`app/actions/domains.js` lists every domain, in the order a full restore
applies them (each after what it depends on). Every piece of state a person
can change belongs to exactly one. `domainName(id)` is what a person reads
where a step or a comparison lists the parts it changed.

| Order | Domain | Name | Owner module (`app/state/domains/`) | Value (plain data, typed arrays immutable) |
|---:|---|---|---|---|
| 1 | `cells` | Open cells | `cells.js` | `{open: null or the subsample's specification, genes: null or the count of open cells genes were asked to be read for}` |
| 2 | `computed` | Computed data | `computed.js` | `{results: [{id, method, asked, recipe, elements: [{slot, key, modality, role, structure, digest, about}], summary}], inputs: {id: {method, recipe}}}`: the results of computations the dataset is shown with, each by the hash of its recipe, in the order their keys joined, and the recipes of the results those were computed from that are mounted no more. Plain JSON: no array of values, and nothing a machine decides (where the bytes are, whether they are in this browser) |
| 3 | `mapping` | Data mapping | `mapping.js` | The canonical DataMapping, or null with no dataset; its `log1p` what somebody said of how the matrices are read, by matrix: `{base}`, or `false` for as stored (a matrix nobody spoke of is absent, the file's to say) |
| 4 | `expression` | Expression values | `expression.js` | `{normalize, log1p, target}`: the expression transform asked (Data mapping › Expression values); `normalize` and `log1p` false by default, `target` `{rule: 'fixed', sum: 10000, cells: null}` or `{rule: 'median', sum, cells}` (the median of the cells' totals, frozen as a number when chosen, with the cells it was taken over). A step of `compute.*` reads its `target` part only (`partRead`, `part`) |
| 5 | `field-overlays` | Fields and labels | `field-overlays.js` | `{renamedFields, renamedCategories, deletedFields, userFields}`; user fields' codes and values as columns by original position, which cells each category of one holds (`groups`: a digest a category, by its code, and one of the cells of none), and what made each (`operation`; a gene's cut with `known`, as a highlight group's); a category's rename `{source, field, category, name, of?}` |
| 6 | `gene-sets` | Gene sets | `gene-sets.js` | `{sets: [{name, description, genes}]}` |
| 7 | `views` | Views | `views.js` | `{layout, focus, liveHidden, camerasLinked, views: [{embedding, followsDefault, centroids, name?}], tissue: {arrays, scaleBar, image}}` (`tissue`: what was said of how the tissues are shown, `data/tissue.js` `TissueSettings`; `name` only on a view given one, `view.rename`; the live view's `embedding` is null while it shows no layout, and the mapping's moves, `mapping-manager.js` `planRepresentationMoves`, move it) |
| 8 | `active-field` | Active field | `active-field.js` | `{views: [field ref or null]}` |
| 9 | `filters` | Filters | `filters.js` | `{views: [[{field, off?, hidden?, limits?, missingHidden?, outlier?, outlierOff?, range?}]]}` |
| 10 | `colors` | Colors | `colors.js` | `{views: [[{field, colors?, colormap?, range?, log?, rescale?, zeroGray?, smallOnTop?}]]}` |
| 11 | `visibility` | Hidden cells | `visibility.js` | `{views: [Uint32Array of original positions hidden by hand]}` |
| 12 | `highlights` | Highlights | `highlights.js` | `{active, pages: [{id, name, color, groups: [{id, type, label, enabled, cells, field?, category?, range?, known?}]}]}`; `known`: of a group that follows a gene, for how many open cells the gene was read when it was last brought up to date |
| 13 | `camera` | Camera | `camera.js` | `{views: [camera state]}`, navigation mode included |
| 14 | `camera-path` | Camera path | `camera-path.js` | The Camera Path's keyframes and playback settings, or null |
| 15 | `settings` | Settings | `settings.js` | `{controls: {id: record}, figureExport}`: the generic control inventory's settings, and the Figure export panel's record |
| 16 | `analysis` | Analysis | `analysis.js` | `{windows: [{modeId, headerTitle, settings, result}], docked: {modes} or null}`: each window's analysis, and each analysis of the panel something was chosen or computed in, its settings and its result. `settings.selectedPages`: the pages chosen in one that offers pages, null while none are (it then compares its default); so is `settings.options.pageA` or `pageB` of Differential expression |
| 17 | `figure` | Figure page | `figure.js` | `{width, letters, rows: [{height, panels: [{id, share, of, title, text, picture, drawn, reads, data}]}]}`, sizes in millimetres: the figure page. A panel's `picture` is the SVG it was drawn as (its bytes as a typed array), `of` what it was drawn of as it was named then, `reads` and `data` the names and hashes of the data under it, which say when it is out of date. Two values are compared without the pictures' bytes (`canonical`): one drawn twice of the same thing is the same |
| 18 | `layout` | Layout | `layout.js` | `{theme, sections, panels: [{id, rect}], analysis: {row, folds: {mode: {more, groups}}, windows: [{rect, open, folds}], sizes}, sidebar: {open, width}}`: every accordion section open or not (every sidebar section), every panel's and analysis window's place, the row of Analysis that is open, what of the analyses' options forms is (**More options** and the groups in it; a form folded whole is left out), the sizes remembered per analysis (not which is in front) |

An analysis window is split between the two last domains, as every panel's
content and place are: what it shows is `analysis`'s, where it stands, its
size and whether it is folded are `layout`'s, one place per window in window
order. So History settings › "Panels and theme" covers every
window's geometry and never an analysis: moving,
resizing or folding a window (`analysis.window.place`,
`analysis.window.collapse`) and an expanded view's size (`analysis.size.set`)
touch `layout` only; opening, copying or closing one touches both.
`analysis` is restored first (a window it must open again keeps the place the
window at its position had), then `layout` puts every window at its place.

Which row of the panel is open is `layout`'s too (`layout.analysis.row`):
opening or closing one (`analysis.open`, `analysis.close`) changes `layout`
alone, so by default it is no step, and an analysis that is as it opened
(`BaseAnalysisUI.isAsOpened`: no result, and settings nobody chose) is not in
the `analysis` value. What the data moves in it (a page made, a field gone:
`followData`) is no choice. A value that leaves an analysis out puts it back as
it had opened (`AnalysisUIManager.resetMode`), so an undone Run leaves the
form it was pressed in.

An analysis keeps what it took from the page as it opened (the field the
cells were colored by, whether two pages held cells) when the page moves on,
and the state does not say it. So the first step that chooses or computes
anything in one says it: `opened`, the options whose default is worked out
from what is there (`analysis/options/opened-settings.js`, read from the
schemas), a page by its name. A definition's `completes(params, found, left)`
gives it from the state the step found and the one it left, in the one place
where a step is written down (`history.js` `completed`), whoever took it: a
person's change that was observed, an agent's call, a rewritten step and one
merged with the step before it. A replay sets it first (`analysis/actions.js`
`openedAs`), by name as every name of a step: a field the dataset lacks
refuses the step, and another named for it in the mapping is used.

An action may arrange more than it touches (`domainsArranged`): one of the
analyses opens the row it draws in. Where the layout is recorded, that is part
of the action's step, and goes back when the action fails; the layout is not
among what the action touches, so moving a panel while an analysis runs waits
for nothing and is a step of its own.

Each owner module's header gives its value in full. `PER_VIEW_DOMAINS`
(`active-field`, `filters`, `colors`, `visibility`, `camera`) hold one entry
per view, live first, then the kept views by position (`view-list.js`).
`REREADING_DOMAINS` is `cells`: its restore reads the dataset again, so every
other value may come out of it changed, and a restore captures every domain
again after it.

### The owner contract

An owner is `{capture, restore, describe}` (and, optionally, `canonical`,
`idNames` and `namesPages`, `absent`, `settle`, `followed`, `remake`, `partRead`, `partMade` with `part` and `canonicalPart`, and `holds`), provided once
per domain to the
page's registry (`createDomainRegistry`: `provide`, `owner`, `has`,
`settle`, `missing`) by `installStateDomains` (`app/state/domains/index.js`, from
`main.js` once the state, viewer and interface exist; its `OWNERS` map names
one factory per domain).

- `capture()` returns the value now, and never waits for code still loading:
  before the analysis code has arrived, `analysis` and `layout.analysis` are
  the analyses with nothing opened, the same value the code gives on arrival,
  so the history starts and records while it loads (only a restore that shows
  analyses asks for it before the first view stands, and waits for it). The history awaits each capture; a capture inside
  one synchronous step, as the open cells' in-place growth takes the kept
  views', uses only synchronous ones. A value
  is never changed after capture: arrays the app replaces rather than writes
  (highlight groups, user codes and values) are taken by reference and their
  conversions cached by the array and the open cells; the visibility mask,
  written in place, is copied and cached by its write count. Capturing an
  unchanged domain again returns the same arrays, whose content hashes the
  value pool caches by identity.
- `restore(value, {signal, heavy, target})` puts the value back through the
  state methods the app's own controls use, never by dispatching actions;
  changes only what differs; is idempotent (`restore(v)` then `capture()`
  gives `v`). `target(id)` is the value the same restore puts back for
  another domain (undefined when it puts none back): the data mapping applies
  its matrix in the Expression values it ends on, so no matrix is summed for
  values the restore does not keep. `heavy` asks for heavy work the restore
  finds (the cells' totals of normalized values): the running action's
  `ctx.heavy` (an agent's undo, redo, jump or `history.saved.open`), null for
  the person, a replay, a session, and for a rollback. Per-view
  state of a view that is not focused is changed while that view is focused,
  and the focus is put back (`view-list.js` `inEachView`). An async restore
  loads what it needs first (a field's values, a gene once the gene list is
  read, the analysis code), as choosing it does. A per-view value whose view
  count does not fit the views shown is refused, naming both counts.
  `signal` (a move's: the person's Stop of an agent's undo or jump) reaches
  what the restore waits for: the open cells read again (`cells`), a view's
  coordinates (`views`), a field's or a gene's values (the per-view domains,
  `highlights`); stopped, the restore throws why and the history puts back
  what was shown. A rollback passes none: it must finish.
- `settle()` (optional): for an owner whose restore must keep something the
  value it leaves named until the other domains are back. Its
  `restore(value)` then only adds what `value` names to what it holds, and
  `settle()` drops what the value now put back does not name. Whoever
  restores several domains settles them once all are back
  (`domains.settle(ids)`: the owners of `ids` that have one, in domain
  order, each asked even when one before it failed): the history after
  every pass of `putBack`, a failed pass included. So a domain restored
  later (the data mapping, the views, the coloring) never names something
  the owner has already let go. Between the two, `capture()` answers the
  value put back. `computed` has one: its restore mounts what the value
  names beside what the reader presents (one mount), and its settle mounts
  the value's results alone (a second). Neither computes: a result this
  browser does not hold is presented all the same, and made when its values
  are first read. A result the open file itself holds (a saved AnnData
  records the results written into it and the code behind their values,
  `uns['cellucid']['computed']`), by the code the state names, is
  not mounted over the file's arrays: it counts as made, every reference by
  key reads the stored array, and the array stays when the state names the
  result no more ({doc}`40_decisions_compute/09_mounted_view_and_reads`). After a settle the history captures again the domains that
  follow a settled one (`DERIVED_DOMAINS`), as after its restore: what the
  owner dropped may have been named by a domain the pass did not put back
  (one switched off, one whose restore failed). `field-overlays` and
  `highlights` have the other use of it: a value put back may be of an
  earlier time than the genes read, so their settle takes in the cells whose
  value of a gene is known since (`DataState.followCellsKnown`,
  [below](#cells-a-gene-is-known-for)). A settle that moved nothing answers
  false, and nothing is captured again for it.
- `followed(a, b)` (optional): whether `b` differs from `a` only by what the
  page brings up to date by itself. Such a difference is no person's change,
  so the history takes it for the value of the step shown and makes no step
  of it ("A capture that disagrees", below).
- `partRead(of)`, `partMade(of)` and `part(value, which)` (optional, `part`
  exactly when one of the other two is given): for an owner whose value
  holds more than one thing a step can make or read on its own (an entry
  for each view; every result of a kind under its key). `partRead` answers
  which part of the value a step read and `partMade` which part it made,
  each as a small plain value (JSON), or undefined (the whole value, and
  for `partMade`: no part that stands on its own); `part(value, which)` is
  that part of any value, plain data compared by content, undefined when
  the value has none. An action that prepares may be answered more:
  `partTaken(of)`, what the step took of a domain it changes itself from its
  press on (a run's own settings), and `partOver(of)`, the place of what it
  made, whatever holds it (the keys a computed result is mounted under). An
  owner whose value names fields and categories by the labels they are shown
  under says `named: true`; its `part` is then given the `field-overlays`
  value of the same state and tells them by what no rename changes. `of` is
  the step's own facts: `{type, params,
  outcome, views, before, after, arrays, found, genes}`, its action,
  parameters and outcome as recorded, the `views` value it ran with
  (undefined when not known), this domain's own value before and after the
  step (undefined when the step did not change it), the arrays the step
  names, any domain as the step found it (`found(domain)`: as the step read
  it, else as it was before it changed it) and the genes its parameters name
  (from the parameter schema by `namesMapped`). Staleness, the steps a delete applies again and
  the results a branch delete counts compare these parts
  ({ref}`declared-inputs`; `history/parts.js`). Which part is said first and
  taken second so that a comparison depends only on two values and a small
  key: it is kept by that key and shared by every step that names the same
  part. The per-view owners (`filters`, `visibility`, `active-field`,
  `colors`, `camera`, `views`) give `partRead` (`view-list.js`
  `viewPartRead`: the view in focus in the `views` value the step ran with)
  and no `partMade`; their `part` is that view's entry (`viewPart`), except
  for `views`, whose part is that the view is there (`views.js`
  `viewShownRead`): what a view shows (its embedding, centroids, name)
  decides none of the cells a step takes, which the per-view filters and
  hidden cells decide. The `filters` owner says `named: true`: its part names
  each category a filter hides or keeps by what no rename changes, in the
  names of the value's own state (`filters.js` `filtersPart`: a file field's
  category by its own label, a user field's by its place, its code), so
  `part(value, which, names)` is handed the `field-overlays` value beside each
  value, and provenance compares such a part in the names of each value's
  state and looks for its cause among the steps that changed either domain.
  `field-overlays` gives `partRead` and `part`: of each field a step's
  parameters or settings name, and for a step that follows the visible cells (a
  highlight of them; a computation and an analysis capture which they were) each
  field and gene a filter of the view hides cells by, whether it is deleted
  (and for good) and, for a user field, its kind and values, never a name, a
  label or a palette. Of a user field a step reads some categories of and no
  other (`among`, in what its action says it names: a comparison of one group
  with the rest, or within one), its values are those categories' `groups`
  and those of the cells of none. The digest an analysis keeps of the labels it
  read (`compute/own-fields.js` `groupsAmong`) and the figure page's
  (`figure-page/data-record.js`) are of the same `groups`
  (`cell-positions.js` `groupsNamed`), so the panel, the history and the
  figure page say the same of a merge among the others. `highlights` reads the cells of the pages a step names
  (by id; a computation and a field made from pages name them, an analysis's
  are those its result says it was computed on, `analysis.js` `pagesTaken`),
  never another page, a name, a color, a label or the page shown; `expression` the target, and the whole value where a gene's
  range filter decides the visible cells a step follows; `cells` the open cells
  alone for a computation.
  `computed` gives all three (`app/compute/computed-value.js`): the part a
  step made is the result its outcome names (`result`, the id), with the
  digest of each element it presents; the part it read is the results its
  recipe names as inputs and what is under the keys it was mounted under.
  A result or an element is found through an index kept with the value
  object, never by a scan. `mapping` gives `partRead` and `part`
  (`mapping.js` `mappingPartRead`, `mappingPart`): a step that followed the
  data mapping for some of what it read says the mapping's keys it followed
  in its outcome's `followed` (one word a key, separated by spaces: "knn
  latent") and is compared by those alone; a step that says none is
  compared by the whole mapping. `analysis` gives `partMade` and `part`
  (`state/domains/analysis.js` `analysisPartMade`, `analysisPart`): a step
  of `analysis.run` made the result of the analysis it ran, where it ran it
  (the panel, or a window by its number), and that part of a value is the
  keys of the result's payload its analysis declares as computed
  (`ANALYSIS_MODES` `computed`), without the run's records and with every
  shared value written out (`writeOutResultRefs`) and its texts left blank,
  so a display option changed or a group renamed since leaves the part the
  same and a run on other groups, cells or values does not. What a run took
  (`analysisPartTaken`) is its own settings, the fields and categories in
  them by what no rename changes. Every other step of the analyses is
  compared whole.
- `holds(value, {slot, key})` (optional): for an owner whose value holds
  stored arrays a step can name by slot and key. It answers whether `value`
  presents that array. A step of any action whose parameters name an array
  the value shown holds reads that domain, whatever inputs its action
  declares; the arrays it named reach the part functions as `of.arrays`
  (`[{slot, key}]`), and the owner compares the step by what is under those
  keys. `computed` gives it (`computed-value.js` `computedHolds`): a
  coloring by a computed column, a filter on one, a view's computed
  embedding, a mapping set to a computed graph and an analysis set to
  computed clusters are each out of date once another result is under the
  key, or none, naming the step that did it. Which parameters name an array
  is read from the parameter schema ({ref}`declared-inputs`).
- `describe(a, b)` returns the lines that say what differs between two values
  ("cell_type: 3 categories hidden"): the State panel's Compare two steps and
  the step details read them.
- `absent()` (optional): the value a saved state that does not hold the
  domain stands for (a file written before the domain, or by hand). Loading
  it onto the dataset open puts that value back with the rest
  (`history.js` `readSaved`), so one file restores one state whatever was
  shown before: the Expression values say "as stored" (`{normalize: false,
  log1p: false}`). Without `absent`, a saved state that does not hold the
  domain keeps the value shown.

### Invariants

- Values name things: a field by `{source, key}` with the key the dataset gave
  it (or `{source, user}` for a user field's id), so a rename changes
  `field-overlays` only; a category by its label; a view by its position;
  cells by original position (`cell-positions.js`: a cell list is an
  ascending `Uint32Array`; a column is `{cells, values}`), so a value applies
  to whatever cells are open: cells not open are left out of what is shown,
  and a newly open cell gets a column's missing marker. A capture taken then
  holds the closed cells still, so a highlight and a label set by hand have
  them again once they are open.
- [What is made of a gene's values by a rule]{#cells-a-gene-is-known-for} (a cut,
  what a later merge, deletion or grouping of its categories makes of it, a
  highlight of a range of the gene, a highlight of such a cut's category)
  says for how many open cells the gene was read when the rule last followed
  it: `known`, the first ones in the order the cells are open in. A value put
  back (Undo, Redo, a jump, a session) is then brought up to date for the
  cells after those and for no other, so a cell taken out by hand, or hidden
  as the group was made, stays out. The number is always there, all of the
  cells being a number too; a cut or a range of a numeric column has none.
- A category of numbered groups (cluster 3 of a Leiden) is one of a run's, so
  a value that names one says of which run's values it is (`of`: on the field
  of a filter's, a colors' or a category highlight's reference, and on a
  category's rename). Where the values here are others it is left out, in one
  sentence, and a highlight keeps its cells and names no category
  (`app/state/domains/fields.js` `showsGroupsOf`, `left-out.js`;
  {ref}`why <compute-clusters-came-out-different>`).
- A value records only what differs from the dataset's opening state where
  opening fills defaults in lazily (filters, colors): opening a field changes
  no value. A color range is measured against the data, never the filter, so
  each change belongs to one domain.
- The sidebar's generic control inventory is split between domains by one map,
  `controlDomainOf(key, type)` (`app/state-serializer/ui-controls.js`): the
  theme and the accordion sections are `layout`'s, the centroid toggles
  `views'` (they show the focused view's own flags), every other control
  `settings'`. A control added to the markup is a setting with no code.
- The state fingerprint (`fingerprint.js`: `stateFingerprint`,
  `captureEveryDomain`, `fingerprintOf`, `differingDomains`) is the hash of
  every domain's content hash; a mismatch names the domain. It is what the
  round-trip specs compare.

---

## The history

The history's records are `app/history/model.js`'s
(`History`, `Branch`, `Group`, `Step`, `Squash`, `By`, `Turn`, `Note`,
`JournalEntry`, `Start`, `Scope`), each with exact fields, rules,
constructors and a validator; `historyModelDocument()` is what
`history_model.schema.json`, the Python and R reading model, is generated
from (`scripts/generate-history-model.mjs`). `app/history/README.md` is the
full map of the core. The document also holds the rules every reader of a
session follows alike: names (`x-names`) and how a category is named
(`x-categoryLabels`: by its label's text, `categoryLabelText`, whether the
column holds it as text, a number or a flag, with examples each package's
tests read back through its own rule), and when values an apply would write
are held already (`x-sameNumbers`, `sameNumbers`: numbers of one kind at any
width, floats or integers, with examples read back the same way), and what a
highlight group's obs column is named (`x-highlightColumns`, `highlightColumn`:
`cellucid_highlight__<page>__<group>` from the page's name and the group's
label, the one name a copy, an apply, the cell exports and each package's pull
give it, with examples read back the same way).

### Histories, branches and steps (`model.js`, `tree.js`)

A **history** belongs to one dataset and holds a tree of steps: its root
(`s0`, kind `root`) holds every domain's value hash when the history
started; each step below records one change. A dataset can have several
histories; one is in use. A history is `t-<uuid>`; its first branch is `b0`
"Main". A step's id is always greater than its parent's, so id order is
parents-first order, and every list (steps, branches, journal) is stored in
id order. `tree.js` holds a history live (its records by id in maps) with
each step's depth, so a common ancestor, a jump's path and redo cost the
steps between, never the depth; walks are loops, never recursion.

| Step field | Holds |
|---|---|
| `id`, `parent`, `children`, `branch` | `s<n>`; the branch it was made on |
| `kind` | `root`, `action`, `outside` (a change made outside an action, "Changed outside the history") or `squashed` |
| `type`, `params`, `v`, `code` | The action (`history.outside-change` for an outside change), its parameters by name (cells by original position), the version of its parameters (`Step.v`) and its pseudocode line; null for the root and a squashed step |
| `by`, `at`, `until`, `merged`, `ms` | Who acted (`By`: origin, agent and model, host, turn, the person's name when set), when, and how long (a coalesced gesture's span and count) |
| `label` | `describe(params, outcome)`: its history row |
| `sentence` | An action's `sentence(params, outcome)` (`sentenceOf`), then the views it changed with their labels (`in View 2 "Early"`) and the action that required it (`, for Compute Leiden`: `model.js` `stepSentence`); null for the root, an outside change and a squashed step |
| `views` | The views it changed as the Compare views list numbers them (`View 2`), when several were open and it changed some, not all; its row shows them beside its label |
| `touches`, `before`, `after` | The domains whose hash changed, and their value hashes before and after |
| `reads` | The value hash of each result input the action declares (`reads`): what decides staleness |
| `status`, `reason` | `applied`, or `unapplicable` with the reason; a step is never dropped |
| `outcome`, `coalesceKey`, `replayOf` | The outcome's scalars; the coalescing key; the step a replay applied |
| `squashed` | For a squashed step, what it stands for: `{cause: 'paused' \| 'steps' \| 'clear' \| 'share', count, by, carried}` |
| `notes`, `bookmark`, `group` | Notes on the step, its bookmark name, the group it belongs to |

The value of domain D at step S is the after-value of the nearest step on the
path root → S that touched D, or the root's (`valuesAt`; `valuesFrom` moves
values from one step to another through their common ancestor), so showing
any step needs no recomputation.

- **Branches** (`branches.js`) are records (`Branch`: `id`, a `name` unique
  by key, `base` (the fork step), `tip`, `lane` (its color), `locked`,
  `archived`, `notes`); the history names its `activeBranch` (what redo
  follows and the panel shows) and `mainBranch` (what sharing, replay and
  load default to). A new step goes on a new
  branch when the head is not its branch's tip, the branch is locked, or
  "Branch here" is pending; an agent's new branch is named after it.
  Deleting a branch removes its own steps after the last fork; shared ones
  join the oldest branch forking there. A turn that went on from the last
  shared step on that branch is one run again after the join, so its steps
  below the join take the group of those above it (or those above take the
  group of those below, when only they have one).
- **Groups** (`Group`, `g<n>`): a named run of consecutive steps of one
  branch, metadata only. The step names its group and the group lists no
  step, so a group costs the same whatever it spans; it holds whole turns
  and no group. The history makes one itself for a chain of required
  actions: a chain's step recorded right after the chain's previous step, on
  the same branch, by the person, joins that step's group, and the chain's
  second step makes the group, named by the title of the action that
  required them ("Sum", then "Sum (again)"). A step the person's own act
  came before, a step on another branch and a step of an agent's turn or of
  a replay stand alone. Every required action's step says what it was for in
  its sentence ("b from a, for Sum"), never in its label: in the State panel
  the group says it, its row one line.
- **Squash** (`history.squash`): consecutive steps become one squashed step
  (cause `steps`) that takes the id of the range's last step, the one
  exception to ids never being reused, so a step or a branch after the range
  keeps its parent; it carries the notes and bookmarks of the steps it
  replaces. `history.clear` keeps the state as one squashed step on a fresh
  branch (cause `clear`), resuming after a pause adds one (cause `paused`),
  and a state shared without its history is one (cause `share`). A squashed
  step restores exactly on its own dataset and replays elsewhere as values
  only, flagged.
- **Names** (branches, histories, bookmarks): stored NFC with white space
  trimmed and inner runs one space; compared lower-cased; a name of the form
  of an id (`b7`, `t-<uuid>`) is refused, so every parameter takes a name or
  an id without ambiguity.

### The value pool (`value-pool.js`)

Values are kept once, by the SHA-256 of their canonical form, so a value that
comes back (a recolor undone, a filter toggled twice) is stored once, and two
steps show the same state exactly when their hashes agree.

- The canonical text is JSON with object keys sorted, `undefined` properties
  left out, and what JSON cannot hold written as the stored skeleton writes it
  (`value-parts.js`): a typed array as `{"$array": "<digest>"}`, its digest
  `<TypeName>:<length>:<sha256 of its bytes>` (`typedArrayDigest`, computed
  once per array); a number JSON cannot hold as `{"$number": "NaN" |
  "Infinity" | "-Infinity" | "-0"}`. So NaN never hashes like the text
  "NaN", and -0 never like 0.
- A value is plain data: an object of another prototype, a function or a
  symbol is refused where it is captured, and an object of the value's own
  may not use the key `$array`, `$number` or `$part` (it would read as one of
  them; `$part` names a sub-value a session file stores once).
- The pool keeps only what something refers to: a capture nothing took is
  released once nothing shows it and no work under way holds it (work holds
  each value it captures from the moment it is taken until what is shown or its
  step names it: `workCaptures`, read by `heldByWork`, and a capture shown at
  once is written into what is shown as it is taken, `captureShown`; a value a
  record names is never a capture's), a gesture merged into one step keeps one
  value (`release`, `hold`), and its byte count is a counter kept as values
  come and go. The inputs work under way read and has not recorded yet (an
  open reading of an action that prepares, an action being recorded) are
  held one by one, as what is shown is: a sweep, a prune and a gesture's
  merge pass over them, and they go with the reading when no step took
  them.
- SHA-256 is `utils/sha256.js`, so the history works outside a secure
  context (the Python package's plain-HTTP LAN address).
- The pool keeps every typed array once, by digest, apart from the values
  and the step parameters that name it. What shown state uses (what is
  shown, the head's values, a paused draft, work under way, whatever is
  loaded for a move or a writer) is part of the memory working set
  (`data/memory-budget.js`, part `'history'`); the rest is a holder of the
  share `history`, in memory to its budget and beyond it in the saved
  states' store of arrays in this browser's storage, read back by
  `pool.load(hashes)` when a move needs it
  ({doc}`27_decisions_memory_model`). A value with an array out is kept as
  its shape (each array named `{"$array": digest}`), which every comparison
  reads (`history.shapeAt`, `history.shownShape`); `pool.get` refuses it,
  naming `pool.load`. A step's parameters are a shape too:
  `history.paramsOf(step)` fills them, and a writer takes
  `history.readWhole()`.

cellucid-python (`src/cellucid/session.py`) and cellucid-r (`R/json.R`,
`src/number_text.c`) compute the same hashes when they read a session file.

### Recording

`createHistoryController({dispatcher, domains, dataset, newHistoryId})` installs itself
as the dispatcher's recorder and gate. A step is added when an action changes
at least one hash; a no-op is no step. It goes on the branch the head is on,
with who acted, how long, the version of its parameters, its pseudocode and
the hashes of its result inputs. A step whose `coalesceKey` equals the step
just recorded merges into it (after-values and parameters become the newer
ones, before-values stay) when that step has no children and has the same
origin and turn. A domain that follows another (`DERIVED_DOMAINS`) is
captured with it: the analyses follow the highlight pages and the names given
to fields, genes and categories, and what names a computed array follows `computed` (`mapping`, `views`, `active-field`,
`filters`, `colors`, `highlights`: an array that leaves, or that another
result replaces under its key, takes with it what was held of it). After a
restore of the views the camera is captured again as well
(`movedByRestoreOf`), since a view put back at another dimension navigates as
it last did there, whatever camera the step holds.

An action that prepares is recorded in two parts. At its plan,
`recorder.reading({definition, params, meta})` reads the hash of each input
it declares as shown then (and the branch tip a `history` input names), the
time, and refuses an agent's turn the person left; `reading.narrow(inputs)`
keeps the inputs its plan read. At its landing, `recorder.before` is given
the reading: the step's `reads` are the reading's, and its `ms` runs from
the plan. `recorder.release(reading)` closes it (the dispatcher always
does, landed or not). A reading taken before the dataset's first history
starts holds no hashes; its step records the narrowed inputs as they are
when it lands.

A capture that disagrees with what the history shows is a change made outside
an action: it is kept as its own step (kind `outside`, "Changed outside the
history"), so undo still lands where it was, and warned about in the
console; tests treat it as a failure. It is healed before a dispatched
action's before-capture (for the domains it touches) and by `reconcile()`
(every domain), which a save runs first. One difference is not such a change:
what follows a gene takes in the cells read since, by itself, and what then
stands is what the step shown means (the owner's `followed`). It is kept
beside the step's own value for as long as the page is open
(`history.js` `settledAs`), a comparison with the head takes either for the
head, and a step made from it holds it.

**The recording switch** (`History.paused`: null while recording, else
`{at, by, draft}`; `history.recording.pause`, `history.recording.resume`).
While paused, changes apply and make no step; the draft of what differs from
the head is kept on the history (and by the autosave, so a crash keeps it).
Resuming, a move (the person's choice: keep, the default, or discard), a
save, a share or a load (`settlePaused`) make it one squashed step. A file
keeps `draft: null`.

**History settings** (`history-settings.js`, this browser's `localStorage`
`cellucid:history-settings`, never part of a session or a step):
`recordCamera` and `recordLayout` (the two detail switches: off, that domain
makes no step and the history never moves it, while steps still hold its
value, `offDomainsOf`; `recordLayout` is off by default), `recordNewDatasets` (off: a new dataset's first
history starts paused), `askWhilePaused`, `personName` (`By.person` in what
the person shares; unset by default), `autosave` and `reportPictures`.
Nothing else can be switched off: everything else is the analysis. An
action that changes a domain switched off and one recorded records a step
for the one recorded, holding both (`analysis.open` in a window: the analysis
and the window's place). The theme (`layout.theme.set`) touches `layout` alone: a
viewer background never chosen follows it, and the `settings` value holds
the Background's preference, `theme` until one is chosen
(`data-session-preference`, `app/state-serializer/README.md`), which a theme
change leaves as it is. So does a switch of dimension the 3D lighting's and
the fog's, `dimension` until one is set: the view is drawn with its new
dimension's, and the step is the views' alone. The layout's own `theme` is the
choice too, `light`, `dark` or `system`, never the theme `system` means where it is
saved, so a computer that turns dark makes no step. `ThemeManager`
(`utils/theme-manager.js`) keeps the two apart: `getChoice()`, and `getTheme()` for
the theme in force, the one `data-theme` and `cellucid:theme-change` carry.

### Moves put values back

`undo()`, `redo()`, `jump(stepId)` and a branch or history switch show
another step by restoring only the domains whose value differs from what is
shown, in domain order, then capturing what is shown again, so a value its
owner normalizes (a camera's last digits) does not read as a change later;
after `cells`, every domain is captured again. An analysis result, a merged
field or a camera comes back as it was, without being computed again. Once
every domain of the pass is back, the owners restored that have `settle` are
settled, in domain order. If a restore fails, what the pass restored is
settled, what was shown before is put back (and settled in turn), and a
rollback failure is attached to the error. A failure leaves the state of no
one step: a domain put back may have moved others (the fields take a coloring
by them along), whose own turn never came. So what is put back is not told
from what the pass is known to have restored: each domain is captured as its
turn comes and compared by that (`putBack`'s `afterFailure`), also after an
action that failed, and in a load past a domain it could not restore.

What an owner sets off as it restores is whole or gone whenever it is
captured, and its restore ends after it. A change of the genes makes the
analyses anew: each is off the panel from the moment the reset begins
(`AnalysisUIManager` `takeUI`), and the data mapping's restore ends once
all are unmade, so the `analysis` domain, which comes later, opens them in a
panel that is whole. An analysis being unmade waits for its own work, never
for an action it sent (`_trackInteractiveTask` `sent`): that action may be
waiting for this very move.

**Every move and every journaled edit runs alone** (`exclusive`): gestures
still settling are ended (`dispatcher.settle()`), actions wait at the gate,
the actions and observed changes under way finish first, and a change
observed meanwhile is recorded after it against what is shown then. The
inner operations refuse to run outside one. A history retired (its dataset
replaced) puts nothing more back. Each is given the signal of the action
that asked for it (the person's Stop of an agent turn reaches it): stopped
while it waits for its turn it never runs and its caller hears so at once;
a move stopped while it puts a state back puts back what was shown and keeps
the head (`tests/history-move-stop-contract.test.mjs`). The waits before the
work changes anything hear the Stop the same way: a replay's read of the saved
state (`readReplayPlan`, the one read Replay… and `history.replay` share), and
a saved file's wait for the changes still loading ({ref}`what takes the state whole <awaits-loads>`), for its
turn among the session's operations and for the actions running
(`session-serializer.js` `_exclusive`, `writeShare`;
`tests/history-replay-stop.test.mjs`).

### The journal and Recently deleted (`journal.js`, `delete-restore.js`)

Every structural edit of the history (a branch or step deleted, a squash, a
clear, a group or note edit, a rename, a history removed, a file loaded
beside) is a `JournalEntry` in its history's own journal (`j<n>`), holding
the exact records it replaced and made (a group edit only which steps each
group held, `memberships`). The State panel's Recently deleted lists them,
and `history.summary` names the newest of the same list (`journalEntries`),
each as `history.journal.undo` takes it, with how many there are.

- **Restore** (`history.journal.undo`) puts them back exactly, as an entry
  of its own (undoable; tried on the records and checked whole, rolled back
  when the result would not be a valid history; a step added below one since,
  or a move since, keeps it exact). A branch made main again by a restore
  is shown again when it was archived since, as any branch made main is. A
  note taken off a squashed step (removed, or its adding undone) is carried
  by it no more (`tree.js` `setStepNotes`).
  When later edits changed what the entry
  made, the history **restores as new**: the steps (a squash's run in full)
  are applied again by name as branches, each line on its restored parent,
  and the restore is journaled itself. Its answer is `{entry, restored:
  'exact' | 'as-new', journal, branch, report}`: `branch` the first branch a
  restore as new made (or null), `report` each step applied again and what
  became of it (the replay entries below).
- Undoing a rename whose old name was taken since is refused, naming the
  name to use instead.
- **Delete a step** applies again only the steps below it whose action writes
  or reads a domain whose value changed there (by touched domains and result
  inputs, ignoring generated ids), each on its new parent's values (origin
  `replay`, `rewrite: <step>`); a step that no longer applies is kept,
  `unapplicable`, with the refusal as its reason (one that would now need
  another action first among them: a step applied again in place adds no
  step), and so is the run of an analysis whose settings step no longer
  applies (`replay.js` `unsetFor`, as in a replay). A step counts as reading the inputs it recorded (what its action's
  `reading` or, for an action that prepares, its plan took) and its name
  context, not every input its definition declares, so a change of an input
  it never read applies nothing again and runs no long work again. An input
  counts as changed for a step only where the step read it: the part its
  owner names (`partRead`, `parts.js` `partIn`), compared in the canonical
  form between the step's old and new parent, with the part's user-field ids
  put into each state's canonical form (`canonicalIds`; what the domain's own
  value holds by a generated id, a highlight page, by its owner's
  `canonicalPart`) and a `named` owner's
  part in each state's names, so the delete of a step that changed another view's filters,
  or made an unrelated result, applies nothing again for it; the dialog's
  dry run (`deletePlan`) reads the same from the deleted step's own change.
  A domain the step's action may write is still a reason whole: its value
  after the step has to be made again. Cancel puts everything
  back exactly. Values are compared in their owners' canonical form
  (`canonical`: generated ids renamed, times and the code behind a result
  null, a camera as the pose it holds, the pages chosen in an analysis that
  compares none now null, so it is still a value of its domain, no key left
  out), and every user
  field's generated id a value names (its colors, a filter of it) is
  renamed as the `field-overlays` value of the same state names it
  (`user_1`, …): a field made again under a new id is the same field.
  A step applied again gives the fields, pages and groups it makes the ids it
  gave them before (its owner's `remake`), so what the steps below recorded of
  them still names them.
- **Removing a history** is soft (`History.removed = {at, by}` and an entry
  in its own journal); restore is `history.journal.undo`; emptying the
  journal (`history.journal.empty`) drops the patches and so purges.

### Turns (`turns.js`)

An agent's dispatches carry its `turn`, and so do a Python or R host's
inside a notebook turn (`viewer.turn()`, `cellucid_turn()`). A `Turn` record
keeps the agent, its model, the conversation, the message, the label and the
branch. Edits inside a turn are exclusive to it: the turn's binding to its
branch refuses only when the person moved meanwhile (`turn-moved`).
`turnUndoPlan` says what undoing it would do: back to before it when it is
alone at the end of its branch, or only its own steps when others
interleaved (the person chooses: "Undo turn" with two choices).
`history.turn.undo` and the presence's Undo turn (`app/agent/history-link.js`
`undoAgentTurn`) take this path.

(declared-inputs)=
### Declared inputs: reads and context

A step records the value hash of each result input its action declares
(`Step.reads`). `provenance.js` finds which steps are stale at the head: a
step of any action whose result input differs later, with each changed
input's own cause (`causes`; `staleReasons` words them, one sentence per
input, for `history.stale`, `history.step` and the State panel). An input
that only followed a gene to more cells has no step for its cause: the entry
names it in `followed`, and the sentence says that a gene was read for more. An input
held per view is compared at the view the step acted in (the part its owner
names: the entry at the `views` value's `focus` when the step ran), so
keeping a view or changing another view's filters marks nothing stale
(parts, below). With several views, a
step that changed some per-view domain, or what the `views` value holds of
a view (Show labels), in some views, not all, names them
(`history.js` `changedViews`, `viewNameInValue`): beside its label in its
history row (`Step.views`, "View 2"; its label stays its action's, one line)
and in its sentence (`in View 2 "Early"`), which the methods text and the
report say. The state an action's parameters' names resolve in is its
`context`, never recorded, so a rename or a focus change never marks a step
stale. Result inputs and name context together decide which dependants a
deleted step applies again. `tests/action-reads-contract.test.mjs` checks the
declarations (distinct, known, never a touched domain but for an action
that prepares its result, never both, empty for
a stepless action, every name a parameter gives resolved in one of them);
`tests/browser/action-reads.spec.mjs` checks the property on the real page:
an action applied in two states that differ only in domains it neither
touches, reads nor resolves names in gives the same after-values.
A stale step offers **Run again** only when its action is marked `rerun` in
the catalog: the same parameters dispatched again as a new step, by
`ops.runAgain`.

A step of an action that prepares records its inputs as they were at its
plan, narrowed to those the plan read, and lands after its long work. An
input changed in between differed from what the step read already when it
landed, so `staleOnPath` looks for its cause before the step first: the step
that first moved the input away from what was read, or, when the path no
longer shows the value read (the person moved to another branch meanwhile),
the last step before it that changed the input. Such inputs are listed in
the entry's `during`, and `staleReasons` says "Filters changed at step 23
(…) while this was computed." An input set back to what was read before the
landing stales nothing. For any other action a cause is only ever after the
step.

A step also reads what its parameters name. Beside the inputs its action
declares, the history adds each domain whose owner `holds` an array the
step's parameters name (`param-names.js` `arraysNamed`: a field of the
cells, an embedding, an analysis variable, a string annotated `'x-array'`),
so no action is listed anywhere and an action added later is found the same
way. A definition may say what its step names beyond its parameters
(`names(params, before) => [{slot, key}]`, a catalog key): `analysis.run`
names the arrays its analysis's options name in the settings the run finds,
or in those it had opened with (`opened`), since a run names no array in its
own parameters; `analysis.open` in a window,
`analysis.pages.set` and `analysis.window.copy` name what an analysis that
follows its settings alone reads then (Quick and Detailed compute on being
opened; an analysis with a Run button computes nothing on open, so it names
nothing there). An analysis without options says what it follows in its
entry of `ANALYSIS_MODES` (`follows`: the `set` parameter, its kind, and
where the settings record holds it), from which the parameters of
`analysis.quick.set` and `analysis.detailed.set` are built (a column of
the cells annotated `'x-array'`, a variable in the form `param-names.js`
finds). An analysis's option
says what its value names in its entry (`names: 'obs' | 'obsm' | 'obsp'`,
`analysis/options/option-schema.js`); `analysis-options-schema-contract`
fails an option that lists the dataset's fields and does not say so.
The option kinds include `cell` (`{field, category, cell}`, a root: a
category's earliest cell, or one cell of it by original position, `x-cell`)
`categories` (`{field, categories}`, terminal states; null for what the
method finds) and `comparison` (`{field, reference, test}`, two conditions), whose field is an `obs` array a replay maps and whose
categories are labels beside it (`CATEGORY_LABEL`); and an entry may be
`required` on a kind whose null means "nothing chosen yet": `validate`,
`normalize` and `refuse` take `{draft}`, a draft may hold the null, a record
that runs may not.

What a step names is resolved in the state the step found, by one rule for the
recording and for every comparison after it (`app/history/parts.js`
`arraysOfStep`, the owner contract's `found`): each domain as the step read it,
else as it was before the step changed it. A run kept to the highly variable
genes names the column the data mapping it read marks them with; an action that
follows the visible cells names what those are read through beyond their filters'
fields (`definitions/params.js` `arraysOfVisibleCells`: the mapped latent space
while an outlier filter of the view in focus is on). A domain a step neither
read nor changed is at hand to neither, so an action whose names resolve in a
domain declares it among its inputs.

A computation and an analysis hold the cells they ran on: their actions
**capture** which cells the view showed (`captures: VIEW_SHOWN`, the view's
filters, its cells hidden by hand, the view), so their steps record it and never
follow it, and that a result is of other cells than are shown is said beside its
state (`app/analysis/shared/cells-taken.js` `cellsApart`). A highlight of the
visible cells follows them. What those are read through is one rule for every
action that does (`definitions/params.js` `visibleCellsFollow`):
the data mapping's roles they follow (the latent space while an outlier filter
is on; the gene's roles while a gene's range filter is), the latent array, the
fields the view's filters hide cells by, and the domains read (always the open
cells, the filters, the cells hidden by hand and the views; the mapping while a
role is followed, the expression values while a gene's range hides cells, the
fields and labels while a filter names a field). A computation's step records
the reads its plan names and every role of the mapping it read in `followed`. An action whose steps take
only some of the inputs it declares says which (`reading(params, before)`, a key
of the catalog, from its parameters and the state the step found), and the
history records those alone, as a prepared action's plan narrows its reads; it
is checked to be among the declared inputs. The analyses take what the view
shows only on "Visible cells". A rename makes no result less current: that holds
for the fields and labels a step reads through its cells too (`field-overlays`
compared by part, below).

An input a step itself changed has two values of its own: the one the step
landed on (its before-value) and the one it left (its after-value). It is a
reason when it changed between the plan and the landing (what the step read
against what it landed on), or since the step (what it left against the
head). Compared whole, the head shows the step's own change and the second
never holds; by part it does, as below.

(where-a-step-stands)=
**Where a step stands.** A step of long work lands minutes after it read its
inputs, and other steps may have come between. It stays in the history where it
landed: undo, the timeline and the turns are what happened. What describes or
repeats the work takes it where it read them. The step records that place
(`Step.readAt`: `provenance.js` `stepRead`, the last step before it whose state
held everything it read; null where none did, and for an action that does not
prepare), and one function gives the order of the work, `asComputed(path)`
(`history/model.js`): a step stands right after the step it read at, several
there in the order they landed, and never before a step that says everything of a
domain it changes (a squashed one, a change made outside the history). The
methods text, the script, the report, a replay, Verify and a branch without a step
ask it. The model's schema holds the rule with its examples (`x-stepOrder`),
which the Python and the R package are tested with (`_history_rules.as_computed`,
`.history_as_computed`). Two runs that each read before the other landed, and each
changed what the other read, have no order that gives both; the later one is
said to be out of date. So is a run whose own place was taken by another while it
went: it stands where it landed.

**Parts.** A domain's value often holds more than one step is about: an
entry for each view, every result of a kind under its key. Where its owner
says which part a step made and which it read (`partMade`, `partRead`,
`part`: the owner contract above), `staleOnPath` compares those parts
(`history/parts.js`, which keeps each comparison by the two hashes and the
part's key):

- **What the step made is still shown** while the part it made is the same
  in the head's value, whatever else joined the domain since. The domains
  whose owner names a part the step made decide alone: what it changed
  beside that (the view its result was shown in, the coloring) follows a
  result, and changing it again leaves the result where it is. With no such
  part, every domain the step changed must hold the value it left, as
  before.
- **An input differs** when the part the step read does. One more result in
  a domain the step read another result of makes nothing stale; the result
  it was made from, replaced, does.
- **The cause** is the step since which that part has not been what the step
  read: the first change of the part after the last value on the path that
  still held it. A step that changed the domain elsewhere is never named,
  and a part that left and came back made nothing stale in between. This is
  the rule for every input, whole values included.

An owner that names no part is compared whole. A step applied again in
place that changed nothing (its record holds no value of the domain) is
compared whole too. The toy keyed domain of the tests
(`tests/helpers/prepared-actions.mjs` `keyedOwner`) is the pattern: a step
that made a result says its id in its outcome; the part it made is that
result, the part it read the results it was made from and what its key
held. `tests/history-v2-stale.test.mjs` holds the rules, and the history's
property test compares the stale steps of that domain with an independent
reading of the values after every random operation.

### Replay on another dataset (`replay.js`)

`history.replay` ("run my workflow on my next sample") reads a saved history
(a session file, a saved state, of this dataset or another) whole, checks it
as a file, and takes a branch (main by default). It starts a new history on
the state shown whose start names where its steps come from (`start.kind
'replay'`, a `Link`), and dispatches each step again by name (origin
`replay`, `replayOf: <step>`; a step recorded with another version of its action
is kept, flagged with the reason, and not applied: `stepOfAnotherVersion`) while the person's actions wait at the gate.
Names map by the parameter schema (`mapParams`: fields, genes, categories),
and the person can map a missing name to another. A category is mapped as one
of its field: the field beside it, or the option its schema says names it
(`'x-category-of': 'groupBy'` on an analysis's groups, `param-names.js`
`labelField`), in the same step, or in the step's `of` where an earlier step
chose it (`definitions/analysis.js` `fieldsOf`: worked out as the step is
recorded, `completes`). A gene of a list (`x-gene`) is not mapped: the run
finds those the data have and says the others. The source's domain values
are never put back, but for a squashed step or a change made outside the steps
where the dataset is the one it was recorded on: the same cells and as many genes
({ref}`the rule <same-cells>`), whatever its id.

A step that names cells by position (`namesCells`: a parameter annotated
`x-cells` or `x-values`) is applied only where the cells are those it was
recorded on; elsewhere it is kept, flagged with what differs
(`otherCellsReason`). A step that names one cell by position beside its
category (`x-cell`, a root) is applied there without it. Whether they are the
same is one question ({ref}`the rule <same-cells>`), asked of the header the
plan carries (`readReplayPlan`'s `savedOn`) by the first step that needs it, so
a replay by names alone reads nothing for it. Its answer holds for the replay; a
read that fails is that step's reason, and the next step asks again. A branch
applied here and a Verify are of these cells (`own`).

(replay-arrays)=
A step that makes stored arrays says so in its outcome (`arrays: [{slot,
key}]`, kept on the step). Here it may make them under other keys than
where it was recorded: a key the file here already stores is never
replaced. From that step on, the replay's later steps name what this replay
made, never the file's array of the recorded name. `replaySteps` compares
the source step's `arrays` with the outcome here, output by output
(`mappingWithArrays`), and the mapping it applies gains `arrays: [{slot,
from, to}]`. `mapParams` puts a pair's key wherever a parameter names an
array of that slot: a field of the cells (`{source: 'obs', key}`, slot
`obs`, before the person's `fields`; a column of an `obsm` element offered as
a field is recorded so too, `{source: 'obs', key: 'X_pca[3]'}`, in every
domain), an embedding (`{key, columns}`, slot
`obsm`), or a string its schema annotates with its slot (`'x-array':
'obsp'`, read where it stands as `x-cells` is; a result named by slot and
key in one string, as `compute.remove` takes it, carries `'x-array':
'slot/key'`). `mapping.set`'s `knn` and `latent`, the Compute methods'
inputs and the analyses' field options carry the annotation; it changes no
value a parameter accepts, so it is no part of a version's shape, and the
agents' tools leave it out. One walk of a schema finds these names for the
replay and for the history alike (`app/actions/param-names.js`:
`namesMapped`, `arraysNamed`). The pairs hold for the steps after the
one that made them and are worked out again by every replay, so the mapping
a history keeps (`start.mapping`) and the one a person gives (`mappingWith`)
hold none. Outputs that do not line up (another count, another slot) pair
nothing.

(replay-groups-of)=
A step holds only what it changes. `analysis.markers.set` with two of its
groups to test therefore names no field: they are categories of the
`groupBy` the analysis had, which the step's `of` says. Applied where the
analysis shows another field (a dataset where another one is its default, a
history whose step that set the field was deleted), the same names would be
looked for in that one. So `mapParams` puts the field in beside the groups,
as the option it is (`withFieldOfGroups`), and maps both as any others; a
field that is not here is refused by its name, and "Use instead" offers one.
Groups of what an analysis reads (Enrichment's, Communication's, the group a
view shows) are of a field no option names: `of` gives it as `groups_field`,
and only their names are mapped.

(replay-names-held)=
The dataset may hold the names of an earlier apply: a copy saved from the same
history, with `leiden` called `cell type` and its `3` called `T cells`. The
steps name both as the first dataset did. Before the first step the replay
reads the dataset's record of the applies (`uns['cellucid']['history_applied']`)
by the one rule an apply reads names by (`history/names-held.js`;
{ref}`the rule <names-an-object-holds>`), and puts a pair, marked `held`, for
each recorded name that is called otherwise here beside the person's own pairs,
which win (`mappingOverRenames`). A name that reads as two columns or two
categories gets no pair: the step that gives it is unmatched and says what it
does not find. After each step the mapping moves on (`mappingAfter`): what a
rename or a merge calls something else is that name for the steps after it,
whether the rename landed, changed nothing, or was refused because the name is
taken here.

An analysis computes on settings that steps before its run chose. Where one of
them did not apply here, the run would compute on what the page happens to
hold and stand in the history under the recorded step's name. So the replay
keeps which options, pages and results of which analysis are not in place
(`unsetAfter`; an option a later step sets is in place again), and a run that
reads one, or a figure panel of its result, is kept flagged with the step that
did not apply (`unsetFor`).

Each step's report entry (`ReplayEntry`) is `{source, label, outcome,
step, reason, missing, note}`: `outcome` `applied`, `unchanged`, `unmatched`,
`skipped` or `stopped`; `missing` the name that resolved to nothing here
(`{kind: 'field' | 'category' | 'gene', name, field}`, from the refusal's
`missing`, which every refusal of a name gives, an analysis option's too) or null; `note` what the step was applied with that it was not
recorded with (a cell of the recorded dataset, left out on another), or what to
check of it (a category named by a number alone on another dataset, which a
clustering numbers anew: `numberedCategoriesNote`; one the person's mapping names
has none), or null; the replay report shows it beside "Applied". A step that does not apply here changes nothing and is
kept, flagged with the reason; a step flagged where it was recorded is kept
flagged; a step of an unknown action, or recorded with a newer version, is
kept flagged ("Recorded with a newer Cellucid"); a step the file recorded with
an action this catalogue cannot replay as recorded (by the file's stamps,
`session/app-stamp.js` `foreignActions`: its version with another parameters
shape among them) is kept flagged with its sentence ("Recorded with another
version (…): shown, not replayable.") and never dispatched, the plan carrying
the file's stamps (`readReplayPlan`'s `stamps`), and so is such a step of a
history the page imported, in a replay and in a delete's re-apply; a squashed step is values
only, flagged; a change made outside the steps is skipped; a stop keeps the
steps applied before it. A file of steps only (a share of `content:
'steps'`) opens as a replay plan.

### Loading, conversations and the rest

- **Load beside** (`importHistories`): a session file chosen with **Open…** is added
  beside the person's histories; a history whose id is taken here gets another
  (its conversations, Recently deleted and late parameters follow it), a
  name taken is suffixed "(shared)", and each history added is journaled
  (`load`): the notice's **Undo** removes them to Recently deleted.
- **Load** (`load(saved, {values, rest, signal})`): a saved state of this
  browser replaces the history, all or nothing
  ({doc}`10_sessions_persistence_and_serialization`).
- **Conversations** kept with a history: `setChat(history, conversation,
  transcript)` and `chatsOf(history)`, plain JSON. The chat bar keeps its
  conversation after every message (`app/agent/chat/conversation.js`
  `transcriptOf`: no providers' reasoning, each picture replaced by a line
  saying it was there). A session file holds them only when the share or
  save includes them (`chat/<n>/<m>` chunks).
- **Before the first history**: `showValues(values)` puts a starting view back
  without a step; the first history then starts from it.
- **Diff** (`diff(a, b)`): for each domain whose value differs between two
  steps, the owner's `describe` lines, and their common ancestor.
- **Search** (`search.js`, `history.search`): steps by words and filters.
- **Verify** (`history.verify`): whether the steps still give the values
  they recorded, comparing values in their owners' canonical form; the lines
  that say what differs are of those forms too, so none names a page or a field
  that only has another id.

### The history's own actions

`app/history/actions.js` provides every `history.*` action but the methods,
the pseudocode, share, save and the saved states' list and delete, which the
persistence provides (`persistence-actions.js`), and `history.anndata.save`,
which `anndata-copy-save.js` provides ({ref}`history-anndata-save-action`). Reads (effect `read`): `history.get` (the
history in use, the histories, the head, the branches and the steps on the
path to the step shown, or every branch with `all_branches`, each with who
took it and its pseudocode line, a page at a time: `limit` steps from
`cursor`, answered with `total` and the `next` cursor; `describe.js`),
`history.summary`, `history.step`, `history.diff`, `history.search`,
`history.stale`, `history.methods`, `history.pseudocode`,
`history.script`, `history.saved.list`. Deleting a saved state of this browser
(`history.saved.delete`, effect `outside`, `deletes-saved`): by its id from
`history.saved.list`, through `autosave.js` `removeSavedStates` (the one way
saved states are removed, which has an autosave out of room write again); the
history shown stays open. Opening one to continue it (`history.saved.open`,
effect `dataset`, asked as `large-download` from its handler): Open…'s Open
(`SavedHistories.open`, the session controls' `openSavedState`: its dataset
first, with its cells, then its history), run as an agent's opening by
`ui/modules/dataset-open-action.js`, so a whole-file download of its
dataset is asked about as `dataset.open`'s is; refused before anything opens
for an unknown id or a state this version cannot open, and, when it did not
open, with why (`needs-person` when the page offers the person to reopen a
file of this computer, `canceled` when the person stopped the loading, the
load's failure, or the opening's); the history
shown already answers `already_shown`. A chat turn that opens one goes on
with the history it loaded (`agent/chat/index.js` `followHistory`: a load
during the turn's own dataset action). Moves (effect `history`): `history.undo` and
`history.redo` answer `{moved, head}` (`moved` false when there was nothing
to undo or redo), `history.jump` answers `{head}`; none records a step. Edits
(effect `history`): branches (create, rename, switch, delete, archive, lock,
set main, cancel, apply, without), groups, notes, bookmarks, histories
(start, use, rename, remove), the journal (`history.journal.undo`,
`history.journal.empty`), a step deleted, a turn undone, `history.replay`,
`history.squash`, `history.clear`, `history.verify` and the recording
switch. Writing it out is effect `outside`: `history.share`, `history.save`,
`history.anndata.save` and `history.report`; the State panel provides
`history.report` and the guided tour (`history.tour.start`,
`history.tour.stop`, effect `history`) from `ui/modules/state/index.js`.
`history.step.revert` is a `state` step. A jump to a step the history does not hold is refused (`no-such-step`)
naming the history. Before the dataset's first history starts each is
refused with "The history starts once a dataset is open." The State panel,
agents and Python or R hosts all act through these actions.

### A dataset's history from opening to replacement (`dataset-history.js`)

`createDatasetHistories` (made in `main.js`; `window._cellucidHistories` for tests):

- **open**, when a dataset is published: a history controller is made for it,
  holding no history yet; a starting view the catalog names is shown without a step
  (`restorePublishedDefaultState` → `showValues`);
- **begin**, once the starting view is applied (or there is none): the first
  history starts from what is shown (paused when History settings say not to
  record new datasets), the autosave starts, and the dataset's latest
  autosave of an earlier visit is offered;
- **retire**, before another dataset (or none) is published: the history
  stops recording at once and the autosave writes what changed.

The same dataset read again on other cells is not another dataset: its history
is kept (`app/dataset/publication.js` `keepHistory`). **Cells to open** is the action `cells.open`
(provided by `ui/modules/subsample-control.js`), a step that touches `cells`
and every domain a cell can be named in; undoing it puts the `cells` value
back, which reads the cells shown before again (`state/domains/cells.js`), and
redo reads the share again, on the same history
(`tests/browser/history-open-cells.spec.mjs`). The reading keeps what was made
by original cell position (`session/view-carry.js`): every domain but the
cells, each put back by its owner, so a highlight page keeps its id, which the
analyses and the figure page name it by, and its color. The computed results
and the fields go first, then the highlights, which name categories, then the
rest; the cells newly open then join what is derived from the file
(`app/cell-subset-carry.js`). The cells can be read again while the rest is
still coming back (a gene read for a coloring). What is not back yet is the
domain's value all the same: its owner's `capture` answers it
(`actions/domains.js` `owe`), so the newer reading takes it and gives it back
on its own cells, and the step it makes starts from it.

(history-autosave)=
### Autosave and saved states (`autosave.js`, `autosave-store.js`)

- **Every change as it is made.** The write of each change of the history
  starts within a task of it, to IndexedDB `cellucid-history`: only what
  changed (the steps, turns, journal entries and messages an event names, the
  history's own record), each value once by its hash, each sub-value once by
  name (parts) and each array once by its digest (cell sets in the cell-set
  encoding), in one transaction, so a crash leaves all of a write or none. A
  history is kept once it holds anything of the person's (a step, a
  conversation, a note, a paused draft).
- **All of a write or none, whatever becomes of the page.** A transaction of
  `utils/indexed-db-database.js` reads first and then makes every write at
  once, none awaited, and a read after a write throws: the writes are all in
  the transaction before any has run, so the browser runs them all or keeps
  none. It is then told to commit (`IDBTransaction.commit`), so a write handed
  to the browser is finished whether or not the page is still there.
  `autosave-store.js` plans each write from its reads (`planWrite`,
  `planCollect`) and makes it in one go; `tests/indexed-db-database.test.mjs`
  holds the rule, `tests/browser/saved-state-close.spec.mjs` closes a tab
  during a write in each engine (what the engines did before, and the counts,
  are in {doc}`33_decisions_actions_domains_and_history`).
- **What a closed tab can lose.** The change of its last moment: a write is
  handed to the browser some tens of milliseconds after the change (a task,
  the session header, the digests of new values), and a page that goes
  inside that time has not handed it over. A page that is left retires its
  autosave, which writes what is left if the browser gives it the time;
  nothing can make it.
- **One writer.** One page writes a saved state (a Web Lock, and the store's
  writer check): a second tab continuing it opens a copy.
- **Continue.** When a dataset opens whose autosave holds steps, a
  notification offers Continue or Start fresh; it is never loaded by itself.
  My datasets' Continue opens the dataset, then its latest saved state. Work
  kept under the dataset's id on other cells (a file changed in place) is told
  with what differs, and its steps are offered to be replayed (`offerReplay`).
- **What the dataset holds** is read from the header taken as the history
  begins (`headerTaken`): the counts and the digest over the stored embedding,
  which the page worked out while it read that embedding for the first picture.
  Nothing waits for it: a dataset with no stored embedding is digested by its
  cell names, read after the opening, and until then the lists of saved states
  go by the id (`headerReadsNames`).
- **Named saves** (`history.save`: the history, the state only or the steps
  only) are kept beside the autosave and do not change afterwards. The Load
  dialog lists, opens, replays here, renames and deletes them.
- **Room.** A write the browser refuses for room is said once, and by the
  State panel's status line until a write is kept (`current.js` `setNotKept`);
  the next change tries again, whole, as after any failed write, and any
  removal of saved states, in any tab, has it write at once. A saved state
  removed while it is written is written whole again. So is the state after
  any write that fails once it has taken its changes (reading the records,
  counting, the transaction): no change it took is lost.
- A record of another layout (`SAVED_STATE_SCHEMA`) is listed, never
  opened. A browser with no IndexedDB keeps no saved state.

### The publication (`current.js`)

The page's history and this browser's saved histories are published once for
everything that shows or reads them: `setCurrentHistory`,
`getCurrentHistory`, `setSavedHistories`, `getSavedHistories`,
`subscribeCurrentHistory`. The dataset lifecycle publishes the history it
creates (and `null` when the dataset goes); the autosave publishes the store.
The State panel (`ui/modules/state/`), the keyboard's undo keys and the agent's
history reads subscribe; none of them keeps a history of its own.

### The history in words (`app/history/exports/`)

Pure modules (no DOM, importable in Node) that take the history's records as
they are (`app/history/model.js`): a history, optionally one of its branches (by id or
name) and the last step to cover (`to`), the dataset's facts and the version.
With no branch named they cover what the history shows: the branch shown up to
the step shown, so no undone step; a branch named is covered to its tip
(`branchPath` in `step-text.js`, the one place that says so, for the panel, the
report, agents and notebooks). Any branch can
be exported without showing it. They read each step's `kind`, `by`, `squashed`,
`group`, `bookmark` and `notes`, and the history's `groups` and `notes`; never
its recording switch. The State panel (`ui/modules/state/share.js`) calls them;
Python (`cellucid.history`) and R (`R/history.R`) write the same methods text
and pseudocode by the same rule, pinned by the golden history's
`expected.methods`, `expected.pseudocode` and `expected.undone`.

| Module | Entry points | Writes |
|---|---|---|
| `step-text.js` | `originOf(by)`, `originPhrase(by)`, `actorsOf`, `squashPhrase`, `bookmarksOf`, `parameterFacts`, `branchPath`, `groupRuns`, `runHeadings`, `pathOf` | How a step is said: who acted (a `By`), what a squashed step stands for, its parameters as facts; the path an export covers and its runs of grouped steps with their headings |
| `pseudocode.js` | `historyPseudocode({history, branch, to, dataset, version})` | Each step's stored `code` line; agents and notebooks as trailing comments; `# --- QC ---` … `# --- end of QC ---` around a group; `# Bookmark: <name>` (a squashed step's carried bookmarks marked `(on a step merged into this one)`); a flagged step, an outside change and a squashed step (values only) as comments |
| `methods.js` | `methodsParagraph(…)`, `methodsParts(…)` (same options plus `cellucidCitation`) | The history's first note (its abstract) as the opening paragraph; software and version, the dataset with its size, citation and cells opened; the steps that changed the data in order, under group headings when a listed step is in a group; a squashed step said as what it stands for, with "only the state it reached was kept"; counted and not listed: the steps that only show (`onlyShows`: the action's own `effect`, `view` or `layout`, read of `catalog`), and those undone or set again by a later one (`whatCameOf`) |
| `script/` | `historyScript({history, branch, to, stateAt, catalog, dataset, source, library, version, withheld})` | The steps as a Python script for scanpy: `{text, left, packages}`. `stateAt(stepId, domainId)` gives a part of the state a step left (its shape, `history.shapeAt`: no array is loaded) |
| `report.js` | `reportDocument({history, branch, to, catalog, generatedAt, …, pictures})`, `reportEntries`, `reportPictureDefaults`, `formatWhen` | One self-contained, escaped HTML document: the abstract and the other history and branch notes, the dataset, the methods text, every step by group (its bookmarks and notes, those a squashed step carried from the steps it replaced marked, who acted, its parameters, a flag for a flagged, outside or squashed step, its notes, and a picture when the caller passes one), the pseudocode. No picture is stored in a history; the caller draws the picked steps from the live view (`reportPictureDefaults`: the bookmarks and the last step of each group) |

(history-script-export)=
### The script (`exports/script/`)

The script is made of the states the steps left, not of the steps' stored
lines: what a computation ran on follows from every filter before it, and a
line of its own cannot say that. For each step told, `index.js` compares the
state before it with the state after it, so an undone step, a squashed one and
one kept while recording was paused are told by what they changed:

1. the edits of `obs` (`fields.js`): renamed, merged, deleted and made columns;
2. the results the state holds that it did not hold before (`computed.js`), in
   the order they were read by one another. Each runs on the cells its run
   read (`names.js` `shownCells` turns the filters into conditions), with the
   lines of its method (`METHODS`: the same ones a session's result carries);
3. the analyses whose record changed (`analyses.js`).

One object, `whole`, is kept from step to step. `adata` is the part shown, taken
again only when the cells or something its conditions read changed, and
`give_back()` writes to `whole` what was computed on it. A script that never
takes a part has `adata` alone. A method whose package writes fixed names, while
Cellucid gave the result a numbered one, runs between `set_aside()` and
`name_apart()`, so no column of the file is written over. `python.js` holds these
functions; a script defines only the ones it calls.

- A group is named by its text, as Cellucid shows it and as the states hold it. What
  a column holds is known only once the file is open, so the script asks it there:
  `as_shown()` calls the groups of a column of yes and no, or of numbers as
  categories, by that text, and leaves text and numbers that are no groups as they
  are. It is called for the columns whose groups a step names or groups the cells by
  (`nameGroups`): the file's right after it is opened, one a step wrote as flags
  (`obs.flags`) before the first line that names it.
- The values the methods read are made once, as layers, at the top (`layerOf`).
  Where a run divided by a total the file records (a file that holds some of its
  genes: `params.totals` of a recipe, `field` of an analysis's values), so does the
  layer (`normalizeCode`); where the script made that column itself, by QC metrics,
  scanpy sums the genes and the number is the same. Proteins have a layer of their
  centered log ratio, by muon (`loggedValuesCode`). A layer that a step writes
  (decontX's counts) is not there at the top: the values made of it stand before the
  first step that reads them, and are made anew once a step writes that layer again.
- A table a method or an analysis reads is a library value (`library-value.js`): one
  of the library is read at its address, and one of the person's own from the session
  file, which carries it in the library's columns (`own_file()`), so the script needs
  neither the file nor its column names.
- A package that a method stands for (`REFERENCE_PACKAGES`) has a row in `PACKAGES`
  (`python.js`): what installs it and what imports it.
- What the script cannot do goes to `left` and to a `# Not here:` comment at its
  step, always both, through one function.
- `OTHER_NUMBERS` (`computed.js`) names the methods whose package gives other
  numbers by its nature, and why. The comment is written once a method.
- A result that no Python package makes, and an array handed over, are read from
  the session file at their step (`of_session("s4")`), so a later result of the
  same name does not stand in for it. So are the groups of Leiden and of niches
  (`NUMBERS_ITS_GROUPS`) when a later state names one of them (`namesCategories`): another run numbers them otherwise, and a
  name given to cluster 3 would go to other cells. The call then stands as a comment,
  under one line that says why.
- What a method writes of the cells and its lines do not make (`WITHOUT_LINES`: scib
  answers the median of batch mixing, not each cell's) is read from the session file
  only where a later state names it (`readLater`).
- The oldest Python the package takes reads the script: no field of an f-string holds
  the quote around it (`tests/test_minimum_python_grammar.py` in `cellucid-python`
  reads the scripts and the methods' lines of the fixtures).
- The file is opened by `READERS`, by the end of its name. Where the session file
  is read, the cells are put in the order they were given
  (`cellucid.restore_original_order`), which is how a session names them.
- **Only the web app makes the script.** Python and R write the methods text
  and the pseudocode from what each step stores, with no logic of their own; the
  script needs the rules above, and a second maker would come to disagree with
  the first. Its text is in no session file for the same reason. Python's
  `CellucidSession.script()` opens the session in a hidden page and asks it.

(history-anndata-save-action)=
### Save AnnData with this state (`anndata-copy-save.js`, `exports/anndata-copy.js`)

`history.anndata.save` (effect `outside`, `confirm: 'writes-file'`, provided
by `provideAnnDataCopyAction` in `main.js`) is one path for the History ⋯
menu's **Save AnnData with this state…** and for agents, Python and R
(`save_anndata(...)` in its pseudocode line). It writes a **new**
Cellucid-ready AnnData `.zarr.zip` of the open dataset with the state shown
applied, never over the dataset's own file, or (`in_place`) adds that state
to the AnnData or MuData Zarr folder the dataset was opened from:

1. **The destination first**, while the person's click still lets the page
   open a dialog: `showSaveFilePicker` (origin `user`, user activation, a
   browser that has it), whose chosen file is refused when `isSameEntry` with
   the dataset's own file handle; otherwise a spool in the origin-private
   file system (`exports/cell-exports.js` `createSpool`), downloaded once
   whole. Agents and hosts always get the spool. The name is
   `copyFileName` ("<dataset> with this state.zarr.zip") or `file`
   (`copyFileNamed`: `.zarr.zip` added unless the input-format registry reads
   the name as a zipped AnnData or MuData Zarr).
2. **The plan.** The paused changes become a step as Share writes them
   (`writeShare` with `STATE_DEFAULTS`, whose blob's SHA-256 is the
   provenance's `session_sha256`). `planAnnDataCopy` (pure) plans the step
   shown against the dataset as stored (`BaseAnnDataAdapter.readCopyTarget`:
   obs columns, the columns a row reads whole, `uns['cellucid']`, the keys of
   every element slot by modality, a frame's columns among them), with the
   open cells as the cells the state is known on. Its rows, statuses and
   gene-set columns are the packages' (`expected.apply.*.rows`, `.var_axis`
   and `.var_columns` of the shared golden history,
   `tests/history-anndata-copy.test.mjs`); its provenance has `package:
   'web'`. Gene sets get `cellucid_gene_set__<name>` booleans
   (`geneSetColumns`) on the frame of the gene axis the step's mapping reads
   (`geneSetFrame`: `var`, or `raw.var` for `raw.X`, where a computed gene
   column of that matrix goes; `CopyChanges.varAxis`); a mapping reading no
   expression matrix has none (the sets stay in `uns`, said in the left-out
   lines).
   Each written, renamed or relabeled column's colors go with it as
   `CopyChanges.uns` (`colorChanges`: `uns['<column>_colors']`, a
   categorical field's colors as the view in focus shows them,
   `shownCategoryColors` -- its recolored categories (`focusedRecolors`, the
   `colors` value), else its `palette`, else `getCategoryColor` -- or none,
   carried by a rename, a merged category taking its
   first category's color; the target reads the root `uns` keys and the
   colors it carries, `readCopyTarget(..., {colors})`), the packages' rule
   ({ref}`apply-column-colors`). A dataset column the view in focus
   recolored (`focusedColumnRecolors`, by the key the dataset gives it) is
   one `column-colors` row (domain `colors`, before the colors presentation
   row) from `planColumnColors`: its categories, by label once the apply's
   renames are applied, in the colors given, the rest in the colors it opens
   with (`openingPalette`: the file's colors as drawn when there is one a
   category and each is hex, a merged category taking its first source's,
   else `getCategoryColor` by position); `write`, `unchanged` (the colors it
   would hold after the apply's other changes), or `not-applied` (absent, a
   modality's column, not categorical, none of its labels there). The
   presentation row's note is `COLORS_NOTE` when a field's recolors were
   written or a `column-colors` row is not `not-applied`.
3. **The checks**, before a byte: `unwritableName` (a gene set or field
   name `requireElementKey` refuses), then `requireCopyChanges`
   (`data/anndata/write/changes.js`: every name, column and `uns` value;
   `PRIORITY_COLUMN_REFUSAL` for a change that writes, renames or replaces
   `obs['cellucid_original_position']`). A dataset whose matrix still
   streams in (`AnnDataReader.storedRoot`) and a cell count other than the
   open dataset's are refused too.
4. **The copy**: `BaseAnnDataAdapter.writeAnnDataCopy` into the
   destination, as one `CancellableJob` (kind `cells` reads, Cancel on its
   card); the outcome is told once with the left-out lines (the plan's rows
   not applied, the copy's notes) in its details. On a failure or a cancel
   the chosen file's writable is aborted (never closed, so no partial file
   is left under its name) and the spool's files are removed; nothing is
   downloaded.

**Into the folder** (`in_place: true`, offered where `folderOffer` finds a
browser that writes into a folder of this computer with a file's `move()`, a
Zarr store opened as a folder, and its kept handle; refused with the same
line elsewhere). A person's save asks where first (the State panel's Save
dialog, `ui/modules/state/save-anndata-dialog.js`). The plan is
`planAnnDataCopy({inPlace: true, mountedOnPath})`: the copy's plan with the
owner's rule where it would write over something. An element the folder holds
is replaced only where an earlier save into the folder wrote it (both marks,
`uns['cellucid']['in_place']` and the element's `cellucid-in-place`
attribute, name one id: `copy-target.js` reads them); every other element is
the folder's own and is not applied. A rename of a column, a relabel or merge
of one of the folder's own columns' categories, and colors over its own
`uns['<column>_colors']` are `not-applied` rows that only a copy writes. An
element an earlier save wrote of a computed result is removed (row status
`remove`, the history model's) where no result of the step holds its key and a
step on the path from the history's opening mounted that result, or where it
follows a labeling whose column the save changes (the copy's `follows` rule,
which in a copy leaves such an element out); one of the folder's own is left
to a copy. The plan
answers the `InPlaceSave` (`{write, replace, remove, changes}`) the reader
worker writes (`data/anndata/write/in-place.js`); the folder's question lists
its groups before a byte is written, and the browser's read-write permission
is asked in the click that said yes (`local-file-handles.js`
`writePermission`). After the save the reader adopts the folder and the page's
computed data follows it (`computed-data.js` `fileChanged`); the kept handle
is made again from the folder as it now is (`keepWrittenFolder`). A copy
drops `uns['cellucid']['in_place']`: the record is the folder's.

The result (`file`, `to: 'file' | 'download' | 'folder'`, `bytes`, null for a
folder, `layout`, `cells`, the history, branch and step, `applied`, `rows`, a
row's status `remove` too, `left_out`) is the action's.
Tests: `tests/history-anndata-copy.test.mjs` (the plan against the golden
history), `tests/history-anndata-copy-save.test.mjs` (destinations, refusals,
cancel), `tests/anndata-copy-contract.test.mjs` (the writer's checks) and
`tests/browser/history-anndata-copy.spec.mjs` (saved from the menu and read
back by the app and by anndata and cellucid-python, a cancel mid-write, a
MuData), with `tests/browser/anndata-in-place.spec.mjs` for a save into the
folder. The file's profile:
{ref}`browser copy <browser-copy-profile>`; a save into the folder:
{ref}`in-place-saves`.

---

## One catalog, every surface

| Surface | How it gets the catalog | Regenerated by | Fails when stale |
|---|---|---|---|
| The page | `ACTION_DEFINITIONS` → `createActionCatalog` (`getActionCatalog()`) | — | `app/actions/catalog.js` `defineAction` at import; `tests/action-catalog-contract.test.mjs` |
| The shared document | `tests/fixtures/action-catalog.json` (`cellucid`), `src/cellucid/action_catalog.json` (cellucid-python), `inst/action_catalog.json` (cellucid-r): `catalogDocument` as canonical JSON (keys sorted, two-space indent, one trailing newline), byte for byte the same: the web repository's file is its home, and each package's is a copy of it ({ref}`shared-files`) | `node scripts/sync-shared-files.mjs` (it runs `scripts/generate-action-catalog.mjs` and writes every copy; finds the siblings beside the checkout or at `CELLUCID_PYTHON_ROOT` / `CELLUCID_R_ROOT`; `--check` writes nothing) | `tests/action-catalog-document-contract.test.mjs` and `tests/shared-files-contract.test.mjs`, cellucid-python `tests/test_action_catalog.py`, cellucid-r `tests/testthat/test-actions.R` |
| Python | One method of `cellucid.jupyter.AnnDataViewer` (and the notebook widget) per action, `src/cellucid/jupyter/_actions_generated.py`, each calling `act(type, …)`, which converts parameters by the catalog (`_actions.py`) | `python scripts/generate_actions.py` (`--check`) | `tests/test_action_catalog.py` |
| R | One exported `cellucid_<tool>(viewer, …)` per action (`R/actions-generated.R`), its `man/cellucid_<tool>.Rd` page, the NAMESPACE export block and `_pkgdown.yml`'s actions group; each calls `.act()` (`R/actions.R`) | `Rscript tools/generate-actions.R` | `tests/testthat/test-actions.R` |
| The viewer channel | A host sends one `action` command (`action`: the dotted type, `params`; `turn` and `turnLabel`: the host's turn, both text or both null), answered by `action_result` (its outcome, the step it made, or why a change made none: `unrecorded`) or `command_error`; `take_files` just before it asks for the files the action writes (`action_file`, before the answer); it pushes a session file with `load_session` (answered by `session_loaded`) and hears every change of the history as `history_changed`; viewer protocol schema 6 (`data/viewer-protocol.js`, mirrored as `viewer_protocol.json`; the local agent messages: {doc}`31_local_agent_connection`) | — | `tests/viewer-protocol-contract.test.mjs` (the protocol's copy of `ACTION_TYPE_PATTERN` is the catalog's) |
| Agents | Every action is one MCP tool (`app/agent/bridge/mcp-tools.js` `mcpToolsOf`: its tool name, input schema, title, and hints from `effect` and `confirm`; the same list whatever the person's settings, which are told after tool results instead, `settings-told.js`); the relay's copy for when no tab is connected is generated, and so is `mcp-tools.json` (the tools, the local instructions and status tool) for the packages' `cellucid mcp` | `node scripts/generate-relay-bundle.mjs` (`--check`); `node scripts/generate-action-catalog.mjs` writes `mcp-tools.json` into the three repositories | `tests/relay-bundle-contract.test.mjs`; `tests/mcp-tools-document-contract.test.mjs`; `tests/agent-bridge.test.mjs` (the agent instructions name only tools that exist) |
| The history model | `history_model.schema.json` (`historyModelDocument()`), in the three repositories: the web repository's `tests/fixtures/history-model.schema.json` is its home, each package's a copy ({ref}`shared-files`) | `node scripts/sync-shared-files.mjs` (it runs `scripts/generate-history-model.mjs`), then `python scripts/generate_history_model.py` and `Rscript tools/generate-history-model.R` | `tests/history-model-schema.test.mjs` and `tests/shared-files-contract.test.mjs`, cellucid-python `tests/test_history_model.py`, cellucid-r `tests/testthat/test-history-model.R` |
| The docs | {doc}`30_action_reference`: every action with its parameters, effect, label and pseudocode, every read with what it returns | `node scripts/generate-action-reference.mjs` (`--check`; writes into `CELLUCID_PYTHON_DOCS`, else the sibling checkout) | `tests/action-reference-contract.test.mjs` |

---

## How to add an action

1. **Define it** in `app/actions/definitions/<area>.js` with `defineAction`
   (a new area is one module plus one import and spread in
   `definitions/index.js`). Name targets with the shared schemas of
   `definitions/params.js`; every object schema closes its properties; give
   `examples` where the derived example would not be meaningful.
2. **`touches`: exactly the domains the handler can change.** Not fewer (the
   history would not capture what changed, so undo would not put it back and
   the next capture would record it as a change made outside an action), and
   not more than it can change. A rename that reaches every reference of a
   field touches every domain that names fields (`field.rename`).
3. **`effect`**, and `coalesce` for a value dragged or typed, `supersede` for a
   choice a newer one replaces while it is still read, `confirm` only for
   what the history cannot take back. Declare `reads` (its result inputs)
   and, where its names resolve in other state, `context`
   ({ref}`declared-inputs`). A change declares what each member of its answer
   holds (`outcome`: `name`, `count`, `setting`, `words`, `cell`, or a function of
   the value), and an action that answers with data is classified
   for the agent data guard (`app/agent/bridge/data-guard.js`,
   {doc}`32_agents_in_the_tab`); one that declares nothing or is not classified is refused to agents
   while a dataset's switch "names and summaries only" is on. A later change
   to its `params` bumps `version`. An action whose
   result takes long work that changes no state says `prepares: true` and
   declares in `reads` every input any of its parameters can make it read;
   its implementation gives `plan` and `prepare`, and `requires` when it
   needs another action's result first ({ref}`prepared-actions`).
4. **`describe(params, outcome)`, `sentence(params, outcome)` and
   `code(params, outcome)`**: from the parameters (names, never positions), so a shared
   history reads the same on any machine. `describe` is one line of the
   history's narrowest row (`tests/browser/history-graph.spec.mjs` renders
   every action's labels from `tests/helpers/step-label-cases.mjs`); an
   action that touches a domain the methods text reports also says its step
   in full (`sentence`): the cells, fields and inputs it acted on, every
   choice that changes its result and is not at its default, and its
   results. An action that only shows says so by its `effect` (`view` or
   `layout`): the methods text counts its steps and lists none.
5. **Provide the implementation from the module that owns the state**:
   `getActions().provide(type, handler)` when the owner starts, and call the
   returned remover when it ends (`provided` and `unprovided` say what is
   installed). The state's own actions are in `app/state/actions/field-actions.js`;
   a control's orchestration stays with the control (`ui/modules/*.js`). The
   handler resolves every name through `app/actions/targets/`, refuses what
   does not resolve with `ActionRefused` and one sentence saying what there
   is (a new refusal's `code` is listed first in `app/actions/refusal-codes.js`,
   and the class refuses one that is not), calls the `DataState` (or viewer) method the control used to call, and
   returns a small outcome (names, counts, ids) or `null` when nothing
   changed, never a per-cell array.
6. **The control dispatches**: `dispatchFromControl(type, params, {failure,
   category})`, or `createLatestDispatch(type)` for a drag; it calls no
   mutating state method. A change the owner must make first (a gesture, a
   settings control) is recorded with `recordObserved`, synchronously from its
   event.
7. **Regenerate every surface**: `node scripts/sync-shared-files.mjs` (it
   writes the catalog and `mcp-tools.json` and copies them into both
   packages; {ref}`shared-files`), `python scripts/generate_actions.py` in
   cellucid-python, `Rscript tools/generate-actions.R` in cellucid-r, and run
   `node scripts/generate-relay-bundle.mjs`, `node
   scripts/generate-action-versions.mjs` (a new action's or version's
   examples) and `node scripts/generate-action-reference.mjs` (the docs'
   reference page). Nothing else is updated by hand: each suite compares its
   copy with the web repository's file.
8. **Tests.** `npm test` runs `tests/action-catalog-contract.test.mjs` (the
   example, label and pseudocode, the domains, a result schema for a read)
   and the document and relay checks; add the action to its area's tests
   (`action-fields-contract`, `action-highlights`, `action-camera-path`,
   `action-views-camera`, `actions-settings-layout-analysis`) and to its
   area's browser spec, which dispatches it on the page's own history and
   proves `touches` with `applyUndoRedo`
   (`tests/browser/helpers/state-history.mjs`): the domains it changed must be
   among those it names, undo must put every domain back (the state
   fingerprint) and redo must give them again. Run `python -m pytest
   tests/test_action_catalog.py` in cellucid-python and
   `Rscript -e 'testthat::test_local(filter = "actions")'` in cellucid-r.

## How to add a piece of state

**A part of an existing domain** (a new option of a filter, a new setting of a
panel):

1. Extend the owner module in `app/state/domains/`: `capture` names it by name
   (cells by original position, typed arrays never written after capture),
   records only what differs from the dataset's opening state when opening
   fills it lazily, and `restore` puts it back through the state methods the
   control uses, changing only what differs, idempotently; `describe` says
   it. Update the module's header, which gives the value in full.
2. Every action that can change it lists the domain in `touches`, and the
   control dispatches one of those actions. A new sidebar `input`, `select` or
   pressed-button group with a stable id outside a skipped subtree is already
   a setting (`settings` domain, `setting.set`, recorded by observation) with
   no code.
3. The session file stores it as it is: there is no encoder per feature. If
   the domain is one the packages read (`cells`, `field-overlays`,
   `highlights`, `gene-sets`: cellucid-python `anndata_session/`, cellucid-r
   `R/session-apply.R`), the shape is a contract between three repositories:
   change their readers in the same wave and regenerate the shared format-5
   fixture ({doc}`10_sessions_persistence_and_serialization`).
4. Cover it in `tests/state-domains-contract.test.mjs` (value shape, exact and
   idempotent restore, describe lines) and in
   `tests/browser/state-domains-roundtrip.spec.mjs` (changed through the
   interface, captured, changed again, restored: value, visible state and
   fingerprint back).

**A new domain**: add `[id, name, description]` to `DOMAINS` in
`app/actions/domains.js` at its place in restore order (after what it depends
on; a per-view domain after `views`, and in `PER_VIEW_DOMAINS`), one owner
module in `app/state/domains/` and one line in `OWNERS`
(`app/state/domains/index.js`); then everything above. A session or saved
state written before it does not hold the new domain: loading it keeps the
value shown now for that domain. A history holding a domain this version does
not know is refused, naming it. A domain removed or renamed is a format
change: update every producer, consumer and fixture together.

---

## Drift guards

The guards that fail when the layers drift apart (the catalog and its
generated surfaces, the domains and their owners, the history's semantics,
the control walk) are listed with the other test rules, each with what makes
it fail: {ref}`drift-guards`; no control calls a mutating state method
itself, which the static mutation scan holds at the source.

Next: {doc}`10_sessions_persistence_and_serialization` (the file a history is
saved in).
