# Error messages and exceptions

This page defines **how we document errors** across `cellucid-python`.

Goal: when an error happens, the user should be able to answer:
- What failed?
- Why did it fail?
- What should I do next?

This matters for mixed audiences:
- Wet lab / non-technical users need plain-language fixes.
- Computational users need exact shapes/keys/types to debug quickly.
- Developers need consistent exception types and message structure.

---

## Exception taxonomy (what to raise, and how to describe it)

Use these consistently and document them the same way:

| Exception | When it should happen | What the message must include |
|---|---|---|
| {class}`~cellucid.ArgumentError` (a `ValueError`) | an argument breaks a rule: wrong type, value, shape or range, a key the data does not have, inputs that do not fit together | expected + received (type, shape, value; the keys there are), and what to do; its `code` names the rule, the same one `cellucid-r`'s `cellucid_argument_error` has (`"argument-embedding-rows"`) |
| {class}`~cellucid.jupyter.ProtocolError` (a `ValueError`) | a command or an event breaks a rule of the viewer protocol | the rule broken; its `code` names it as the web app does (`"protocol-action-type"`), or, for a rule only the packages check, as they do (`"protocol-hello"`) |
| {class}`~cellucid.SessionFileError` (a `ValueError`) | a session file of another format, one that breaks the format, or a history, branch, step or group it does not hold | the sentence the person reads; its `code` names the rule as the web app's reader does (`"session-chunk-twice"`), or, for a rule only the packages check, as they do (`"session-newer"`) |
| {class}`~cellucid.RoundTripError` (a `ValueError`) | an apply of a session, a pull, a push or a subset of the viewer's cells breaks a rule | what does not fit, and what to do; its `code` names the rule as the web app does (`"push-cell-twice"`), or, for a rule only the packages check, as they do (`"apply-other-cell-order"`) |
| {class}`~cellucid.SubsampleError` (a `ValueError`) | a subsample request breaks a rule of the subsampling specification | the argument and what it takes; its `code` names the rule as the web app's subsample does (`"subsample-share"`), or, for a rule only the packages check, as they do (`"subsample-size-twice"`) |
| {class}`~cellucid.jupyter.ActionArgumentError` (a `ValueError`) | an action or a parameter of it cannot be sent as given | the parameter and what it takes; its `code` names the rule (`"action-parameter-missing"`, `"cells-not-in-dataset"`) |
| {class}`~cellucid.WebCacheError` (a `ValueError`) | what a web app source sent, or what is kept of it here, is not one build of the app, or neither can be read | what is wrong with which file, and where the app was looked for; its `code` names the rule (`"web-asset-digest"`, `"web-app-unavailable"`) |
| {class}`~cellucid.ViewerError` (a `RuntimeError`) | a viewer, its server or a request made to it is in no state to do what was asked: it has stopped, it answers between the cells of a notebook, it did not take the session | which viewer or request, and what to do now; its `code` names the reason, the same one `cellucid-r`'s `cellucid_viewer_error` has (`"viewer-stopped"`, `"viewer-between-cells"`); for a session the viewer did not send or load, the `code` and `kind` the viewer named (`"session-other-dataset"`) |
| {class}`~cellucid.jupyter.ActionError` (a `RuntimeError`) | the viewer refused an action | the viewer's own words; its `code` is the viewer's (`"no-such-field"`) |
| {class}`~cellucid.ServerBindError` (an `OSError`) | the server cannot take its address: a port in use or refused, a host this machine does not have | the address, and the setting that resolves it; its `code` names the reason (`"viewer-port-taken"`, `"viewer-host"`) |
| {class}`~cellucid.DataMappingError` (a `ValueError`) | an object a session is applied to cannot be read as the session's data mapping says: a gene name that is no text, a modality it does not have | what cannot be read; its `code` names the rule (`"mapping-name-not-string"`) |
| {class}`~cellucid.WriteError` (an `OSError`) | a file or a store cannot be written: the disk is full, this process may not write there, or what is written cannot take its place | the path, and what to do; its `code` names the reason, the same one `cellucid-r`'s `cellucid_write_error` has (`"write-cut"`, `"write-not-allowed"`, `"write-link-loop"`, `"write-not-moved"`) |
| `FileNotFoundError` | missing file/dir path | the resolved path |
| `TimeoutError` | waiting for UI/event too long | which event + how long waited |
| `RuntimeError` | a failure of the package itself that no rule names | short reason + next action |

### The code of a refusal

A refusal of one of the package's rules carries a `code`, and code that handles
it, or a test, tells it apart by the code alone: the message is for people and
may change. When you add a rule:

- a rule the web app checks too has the web app's code;
- a rule only the packages check gets a code in
  `tests/fixtures/refusal_codes.json`: the code, which packages check it, and
  the rule in one clause. The R package holds the same file, byte for byte.

`tests/test_refusal_codes_contract.py` (`cellucid-r`:
`tests/testthat/test-refusal-codes.R`) reads every code the sources name and
fails for one in neither place, and for a test that tells a refusal apart by
its words. A file that cannot be read, one that is there already, and a failure of
the installation have no code: each keeps Python's own class (`FileNotFoundError`, `FileExistsError`, `ImportError`).

For CLI:
- return non-zero exit codes (typically `1` for failure, `130` for Ctrl+C)
- print a one-line actionable message to stderr, beginning `Error:`, as the last
  line the command writes
- print **no traceback** for the condition types (`ValueError`, `TypeError`,
  `RuntimeError`, `ImportError`, and every `OSError`, which
  includes `FileNotFoundError`, `TimeoutError`, a taken port and an unbindable
  host): they are the conditions a user can correct, and a traceback tells a wet-lab reader nothing
  they can act on
- print the **full traceback** for every other exception type — `AttributeError`,
  `KeyError`, `IndexError`, `AssertionError` and the rest — because those mean Cellucid
  failed, and the traceback is the bug report; the `Error:` line then names the
  issue tracker

`--verbose` adds the traceback to the first case as well, so a condition that
turns out to have been misclassified is still reportable. See
{doc}`../h_developer_docs/05_cli_architecture_and_commands` for the exact
classification.

---

## Message structure template (recommended)

Use messages that fit this shape:

1) **What**: the object/parameter that is invalid
2) **Expected**: shape/type/range
3) **Got**: actual shape/type/value
4) **Fix hint** (optional but recommended): what to change

Example (shape mismatch):
- “Vector field 'velocity' on embedding 'X_umap' must have exactly 2 columns, got 3.”

Example (missing input):
- “prepare() needs the cells: data=, obs=, gene_expression= or embeddings=.”

---

## Common error categories to document (by feature)

### Data preparation (`prepare`)

Document these explicitly:
- missing embeddings (an empty or absent `embeddings=` mapping)
- mismatched `n_cells` across inputs (`obs`, embeddings, `gene_expression`,
  `connectivities`, vector fields)
- an infinity in expression, NaN/Inf in the graph, counted with the first
  affected positions; an embedding or vector field with no finite row (a NaN row alone
  is a cell it does not place), or a value past float32
- keys and column names that cannot be a path in a store on every platform
- text the viewer prints verbatim -- `dataset_name`, `dataset_description`,
  `citation_text`, `source_name` -- carrying a character with no glyph
- an existing output (`force=True`), a symbolic link, and a folder that is not
  a Zarr store

Display text is a family of its own because the defect is invisible. A name
holding a zero-width space renders exactly like the clean name beside it, so
the message makes the character visible and says why the writer will not
remove it (white space at the ends of descriptive text is the one thing
removed: the web app reads it trimmed), opening with the argument name: `dataset_name is displayed verbatim, so it
must not carry characters that have no glyph: 'Suo\u200b' contains U+200B ZERO
WIDTH SPACE. ...`

Where documented:
- {doc}`api/prepare`
- {doc}`../c_data_preparation_api/11_troubleshooting_prepare`

### Jupyter viewers and hooks

Document:
- “viewer does not appear” (not a notebook; no widget support; the browser
  cannot load the app)
- “a call raised: the widget hears the viewer only between cells” (a waiting
  call in the cell that asks)
- “browser cannot reach localhost” (browser-tab viewers: explicit proxy or
  tunnel required)
- “events not arriving” (viewer not ready, a cell still running, or — in a
  browser tab — a channel that cannot open: a proxy that does not pass
  WebSockets, or a page origin the server refuses)
- session capture: asked and collected in the same cell, or timeouts

Where documented:
- {doc}`api/jupyter`, {doc}`api/viewers`, {doc}`api/sessions`

### Servers (CLI + Python)

Document:
- port collisions
- remote server access confusion (localhost vs remote)
- a web app that can neither be downloaded nor served from this computer

Where documented:
- {doc}`api/server`, {doc}`api/cli`

### Session files

Document:
- invalid magic header (wrong file)
- invalid/oversized bundle manifest
- decompression limits (zip-bomb protection)
- exact dataset fingerprint mismatch rejection

Where documented:
- {doc}`api/sessions`

---

## Troubleshooting entry template (copy/paste)

Use this exact structure for each entry:

### Symptom
What the user sees (including exact error text when possible).

### Likely causes (ordered)
3–7 causes; each should be testable.

### How to confirm
Concrete checks (what to print / what URL to visit / what key to inspect).

### Fix
Step-by-step; “safe fixes first”.

### Prevention
How to avoid it next time (data conventions, naming, recommended workflow).

---

## Edge-case messaging guidelines (what to include)

When the failure is a common user mistake, the message should also mention:
- the most common fix path (e.g., “write the file with `prepare(...)` for faster reads”)
- any relevant constraints (for example, “Cellucid supports 1D, 2D, and 3D
  embeddings”)

When the failure is a security boundary (sessions, server exposure):
- clearly state the risk and safe alternative (e.g., SSH tunnel instead of binding `0.0.0.0`)
