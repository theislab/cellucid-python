# Sessions: persistence and serialization

This page documents the one current `.cellucid-session` writer/reader
contract: session format 5, in which the file **is the history** of the open
dataset (its histories, their steps, and every state value the steps refer to),
its load transaction, the starting views made from it, and the extension
discipline.

**Audience:** contributors changing persistent state, data-source owners, and
maintainers serving official starting views

**Time:** 35–60 minutes
**Prerequisites:** {doc}`29_action_layer_domains_and_history` (actions, state
domains, the history and its value pool) and
{doc}`06_state_datastate_and_events`

## Design invariants

- A session stores the dataset's history, not the dataset: every history
  with its step tree, every state domain value its steps refer to (by content
  hash), and, only when the save includes them, the conversations kept with a
  history. Loading it restores every history and shows the active one's head.
- The generic reader accepts exactly one session format — the version named
  in the file's signature, currently 4 — and restores the complete document
  all-or-nothing. A file of another format version is refused by its
  signature, before anything else is read; there is no migration.
- The file holds state domain values as they are: a value is a JSON skeleton
  plus the typed arrays it names. No feature has an encoder of its own, so a
  new piece of state needs no change here ({doc}`29_action_layer_domains_and_history`,
  "How to add a piece of state").
- Values name fields, genes, categories and views by name and cells by
  **original position** (the cell's row in the dataset as it was written),
  whatever order the cells are open in, so Python and R read a session's
  per-cell state without knowing any layout.
- Those positions are only applied to a dataset whose cells are proven to be
  the ones they were saved on (the dataset fingerprint); an unprovable
  ordering rejects the load.
- Sessions are untrusted input: the manifest, the chunk list, every size,
  every array digest, every value hash and every step tree are exact
  contracts, checked before success.
- A load is one awaited public operation; eager and lazy chunks are an
  internal ordering inside it.
- Cancellation and replacement remain observable to the caller but do not
  produce false success or red product diagnostics.

## Code map

All paths are under `cellucid/assets/js/app/`.

| Module | Owns |
|---|---|
| `session/index.js` | `createSessionSerializer({state, dataSourceManager, getHistory, dispatcher, onLoaded})` |
| `session/session-serializer.js` | `SessionSerializer`: writing (`createSessionBundle`), Load (`loadSessionFromFile`, `restoreFromBlob`), a saved state of this browser (`loadSavedHistory`), a session file as a replay plan (`pickSessionFile`, `openSessionFile`), a starting view (`restorePublishedDefaultState`), the manifest alone (`readSessionDataset`), one owned operation at a time |
| `session/share-scope.js` | What a Save or a Share chose (`ShareChoice`, `SAVE_DEFAULTS`, `SHARE_DEFAULTS`, `STATE_DEFAULTS`), made into the histories a file holds (`shareHistory`) |
| `history/persistence-actions.js` | The catalog actions that write, list or delete: `history.share` (a session file to download), `history.save` (a saved state of this browser), `history.saved.list`, `history.saved.delete` (one saved state of this browser, by its id; `deletes-saved`), and `history.methods`, `history.pseudocode`, `history.script`. Opening one to continue it (`history.saved.open`) is Open…'s Open, provided with the dataset opening (`ui/modules/dataset-open-action.js`) |
| `history/anndata-copy-save.js`, `history/exports/anndata-copy.js` | `history.anndata.save` (History ⋯ › **Save AnnData with this state…**; `writes-file`): the state shown, written as a "Current state" share to name it by its SHA-256, applied to a new Cellucid-ready AnnData `.zarr.zip` of the open dataset by the packages' apply plan ({ref}`history-anndata-save-action`) |
| `session/history-file.js` | The format: manifest and chunks, written (`writeHistoryFile`) and read in two stages (`openHistoryFile`: `readEager`, `readRest`), checked whole (`assertHistoryManifest`), the manifest alone (`readHistoryFileManifest`) |
| `session/bundle/` | The framing: `format.js` (signature, `SESSION_FORMAT_VERSION`, refusal sentences), `reader.js` (streamed, never the whole file in memory), `writer.js` |
| `session/codecs/` | `gzip.js` (bounded native gzip), `cell-set.js` (a set of cells in its smallest encoding), `varint.js` |
| `history/value-parts.js`, `history/value-pool.js` | A value as skeleton plus arrays (`splitValue`, `joinValue`); the content hash (`hashValue`, `typedArrayDigest`) |
| `session/session-context.js` | The dataset fingerprint (`getDatasetFingerprint`, `verifySessionFingerprint`), `requires` (`collectRequiredFields`, `describeMissingRequiredFields`) |
| `session/dataset-source-record.js`, `session/cell-subset-record.js` | Where the dataset opens from (`source`); the cells and genes it was saved on (`cells`, `genes`) |
| `session/published-default.js`, `session/catalog-default-session.js` | Starting views: their profile, the publish step, and the catalog's pinned file |
| `session/view-carry.js` | What a reading of the same dataset with other cells keeps (every domain but the cells and the highlights, through the domains' owners) |
| `session/linked-session.js` | A session behind a link: its start read (`readLinkedSession`), what is said of it before its data are asked for, and whether they lie on this computer or its network (`localHostOf`) |
| `ui/modules/session-controls.js` | Load (State › Session › **Open…** › **Open a session file…**), a session behind a link (`openLinkedSession`, `openSessionAddress`) and opening a saved state, its dataset first |
| `ui/modules/state/share-dialog.js`, `saved-states-dialog.js` | State › Session › **Save…** (what goes in, What's inside, `history.share`) and the **Open…** dialog (saved states; save as history, state or steps, `history.save`; open or replay a session file) |

## Container

A `.cellucid-session` file is:

1. the 19-byte signature `CELLUCID_SESSION/5\n` (`SESSION_FORMAT_VERSION` in
   `bundle/format.js`: the format version is part of the signature);
2. an unsigned 32-bit little-endian manifest length;
3. exactly that many bytes of UTF-8 JSON (the manifest); and
4. for every chunk of the manifest, in manifest order, an unsigned 32-bit
   little-endian stored length and exactly that many stored bytes, then the
   end of the file.

A frame length is a u32, so the manifest and each stored chunk hold at most
4 GiB − 1 bytes (`MAX_FRAME_BYTES`); that is the format's only size limit.
The reader streams the file (`bundle/reader.js`); it never holds it whole.

`sessionSignatureRefusal()` reads the first bytes: a session of another format
version is refused with `otherSessionFormatMessage(version)` — "This is a
Cellucid session file of format 6, and this version of Cellucid reads session
format 5. It was not opened. Open it in the version of Cellucid that saved
it." — and any other
file with `NOT_A_SESSION_FILE_MESSAGE`: "This file is not a Cellucid session
file of format 5 (it does not start with CELLUCID_SESSION/5)." A library file
of My datasets (`CELLUCID_LIBRARY/2\n`, the same framing,
`app/library/library-file.js`) is refused with
`LIBRARY_FILE_NOT_A_SESSION_MESSAGE`, which says where it is imported
(Session › Open data › My datasets › All… › Import…). `writeBundle` and
`readBundle` take the file kind's `signature` (`SESSION_SIGNATURE` by
default), so both kinds share one framing.

## Manifest

The manifest has exactly `createdAt`, `app`, `actions`, `scope`,
`datasetFingerprint`, `source`, `requires`, `chrome`, `activeHistory`,
`histories` and `chunks`, in that order, plus `cells` for a session saved on a subsample,
`genes` for one saved while genes were read for a sample of the open cells,
`fieldValues` for one whose state rests on observation fields, `citation` for
one of a dataset that names how it is to be cited, and
`stale` (before `chunks`) for one in which a step is stale at its history's head.
`assertHistoryManifest` checks it whole before any chunk is read. The layout
is written out in `app/session/README.md` ("The file"); every record is
`app/history/model.js`'s (`historyModelDocument()`, mirrored to Python and R as
`history_model.schema.json`).

| Key | Holds |
|---|---|
| `createdAt` | The save's time, a canonical ISO string (`toISOString()` gives it back unchanged) |
| `app` | `{version, catalog}`: the Cellucid version that wrote it and the SHA-256 of its action catalog document (`app-stamp.js`) |
| `actions` | `[{type, version, params}]`: one stamp per action type and parameters version its steps use, sorted by type then version, `params` the SHA-256 of that version's parameter schema as canonical JSON |
| `scope` | What the save or share chose (`Scope`: `histories`, `branches`, `content`, `results`, `notes`, `chats`, `journal`, `times`, `source`; `share-scope.js`): the file holds exactly that |
| `datasetFingerprint` | The dataset it was saved on, exactly six fields ([Dataset identity](#dataset-identity)) |
| `source` | Where that dataset opens from (`dataset-source-record.js`): `{kind: 'sample', dataset}`, `{kind: 'link', locator, dataset}` (the link in its public form: what it carried to grant access is never recorded), `{kind: 'remote', url, dataset}`, `{kind: 'file', name, dataset}` (a file's or folder's name, never a path or a handle), or `null` (a Python or R viewer) |
| `chrome` | Page chrome kept outside the history, put back after a load (`assertPageChrome`): `{pressed: {<group id>: <button id>}}`, the pressed button of each pressed-button group (the selection tool, `{'highlight-mode': 'highlight-mode-lasso'}`); `{pressed: {}}` from a file written without a page. Kept in every form (history, state, steps). An empty group id, or a button not named by a non-empty id, is refused |
| `requires` | `{obs, var}`: the sorted dataset keys of every observation field and gene the state shown at the save uses: a view is colored by it, filters on it or holds colors for it, or a highlight group is bound to it (a renamed field by its original key; user-defined fields excluded) |
| `cells` | `{spec, kept, digest}` (`cell-subset-record.js`): the subsample's specification, the kept original positions as LEB128 cell-set bytes in base64, and their cell-set digest ({doc}`19_subsampling_specification`); its `k` equals the fingerprint's `cellCount`. Absent: every cell |
| `genes` | `{cells, order, digest}`: how many of the open cells genes were read for (the first in their order), the cell order they were open in (`{method: 'blocks', seed, blockSize}` when every cell was open, else null), and the cell-set digest of their original positions |
| `fieldValues` | There when the state shown rests on observation fields of the dataset (`session-context.js` `collectComparedFields`: those of `requires`, and those a field of the person's own, a setting of an analysis or a computed result names): `[{key, kind, digest}]`, sorted by key, `kind` how the column was read (`category` or `continuous`: some files' integers are labels) and `digest` over the open cells (`data/field-digest.js`: each cell's original position with the MurmurHash3 of its label, or its value as float32, summed as `cellOrder.digest` is; the reader worker sums it, a part of the column at a time). A load compares them once everything is back. An autosave takes those whose values are in memory and reads none; a share of the steps only holds none, and a starting view may hold none |
| `citation` | There when the dataset names a citation (`uns['cellucid']['citation']`, `citationText`): its text, then its address, one line. A session read in Python or R writes its methods paragraph without the dataset, and quotes this. Left out of a share by the dataset's name only and of a starting view; never compared |
| `library` | There when the file carries a person's own library files its steps name (`app/session/own-files.js`): the history model's `OwnLibraryFile` list, sorted by digest, each `{sha256, kind, file, array}`, `array` the digest of the lazy `array` chunk that holds its content, whose SHA-256 is `sha256` (`history/model.js` `validateLibraryFiles`). A file of the library itself is named in the steps only. `scope.library` is written as `leave-out` when they were left out, else not at all |
| `activeHistory` | The id of the history shown |
| `histories` | Each the history model's `History` (`app/history/model.js`) whose `steps` lists its steps chunks, `journal` names its journal chunk (or null) and `chats` its conversation chunks |
| `stale` | There when a step is stale (a file without it names none): the history model's `StaleStep` list, every step stale at its history's head in the file, history by history, then in path order, each `{history, step, cause, inputs}` and each input `{input, cause, during, reason}` (its own cause, whether it changed while the step was computed, the sentence `history.stale` says). The writing history reads it by part (the `staleAt` of `history.readWhole()` at the head the file shows; a state shared alone holds none), so Python and R, which cannot compare a value by the part a step read, take it as it is; the web app derives it again from the steps. `validateSession` checks it against the steps |
| `chunks` | Every chunk, in file order |

Every chunk record has exactly `id`, `kind`, `priority` (`eager` or `lazy`),
`codec` (`gzip`, or `none` for a chunk stored as it is), `storedBytes`,
`uncompressedBytes`, and its kind's own keys: `history` (steps, journal);
`digest`, `encoding` (array); `history`, `conversation` (chat); `history`,
`conversation`, `figure`, `mimeType` (figure).

### Chunks

| Chunk id | Kind | Priority | Contains |
|---|---|---|---|
| `steps/<n>/<k>` | `steps` | eager | A run of the n-th history's steps as JSON, in id order (the history lists its steps chunks, read in order as one list): `before` and `after` name domain values by hash; `params` and `outcome` are skeletons |
| `parts/<priority>/<k>` | `parts` | eager for what the head's values name, else lazy | `{<name>: <skeleton>}`: sub-values stored once |
| `array/<digest>` | `array` | eager for what the head's values name, else lazy | One typed array, stored once whatever number of values and steps hold it |
| `values/<priority>/<k>` | `values` | eager: the values the active head shows; lazy: every other value a step or a journal entry refers to | `{<hash>: <skeleton>}` |
| `journal/<n>` | `journal` | lazy | The n-th history's journal (Recently deleted and changed); written only when the save includes it |
| `chat/<n>/<m>` | `chat` | lazy | One conversation of the n-th history, JSON ([Conversations](#conversations)); written only when the save includes conversations |
| `figure/<n>/<m>/<figure>` | `figure` | lazy | The picture of one figure of that conversation: the encoded image's bytes (`image/jpeg`) ([Figures' pictures](#figures-pictures)); written with the conversations |

Every eager chunk comes before any lazy one, and within each priority the kinds
come in the order of the table (`KIND_ORDER` in `history-file.js`). `steps`,
`parts` and `values` are JSON cut where their text passes 16 MiB
(`CHUNK_TEXT_CHARS`): no single string nears V8's longest (2^29 − 24
characters; one JSON string of every lazy value passed it near 70k steps), and
a reader inflates one piece at a time. Each chunk is stored gzip'd when that
saves at least a sixteenth of its bytes, else as it is (`codec: 'none'`,
`storedBytes` equal to `uncompressedBytes`): skeletons shrink about 5-8×,
float arrays and cell-set bytes barely. A step whose parameters name an array
or a part only the lazy chunks hold is read with them still a skeleton, and
given joined by `readRest` (`params`). Rejected before success: an unknown kind
or key, a missing or duplicate chunk, a chunk out of that order, no eager
`values` chunk (or any `values` chunk in a file of steps only), a steps,
journal or chat chunk no history names (or another history's), a figure chunk
whose conversation is not a chat chunk of its history, of a figure its
transcript does not keep, held twice or whose bytes do not start as its
image type's, an array stored twice, a chunk that inflates to another size than declared, a value, part or
array nothing refers to, a step that refers to a value the file lacks, and
bytes after the last chunk.

Every history is checked whole by the model (`validateSession`, `model.js`):
one root holding no action, parents and children that agree, each branch one
line from its fork step to its tip, groups that are runs of consecutive steps
holding whole runs of a turn, unique branch, group, history and bookmark
names, the head on the active branch's path, every id below its counter, a
paused history naming who paused it, a squashed step's carried notes and
bookmarks, each journal entry's own rules (a squash's range, a group edit's
memberships), the action stamps exactly those the steps use, and what the
scope promises.

### Conversations

A `chat` chunk holds one conversation the chat bar kept with the history
(`history.setChat`; the history's `chats` list `[conversation id,
transcript]`, `model.js`). The transcript is the chat's conversation as
`app/agent/chat/conversation.js` `transcriptOf` writes it: `{schema, id,
createdAt, updatedAt, summary, messages, figures, received?}` (`schema` is
`TRANSCRIPT_SCHEMA`, 2; a transcript of another schema is refused when
continued; `figures` the pictures its agent's tools returned, `[{id,
recipe}]` in order, `f1`, `f2`, …, each kept as its recipe:
`app/agent/chat/figures.js`; `received`, when present, the distinct turn ids
the conversation brought from a save or a share), each message one of

- `{role: 'user', text, turn, at, context?, attached?}` (one per message the
  person sent; `turn` names every step the agent took in answer; `context`
  what Cellucid told the model with it; `attached.selection` the selection
  reference: a page's name, its groups and counts, never cells);
- `{role: 'assistant', turn, provider, agent, model, parts, at, epoch, stop,
  detail?, usage?, otherCalls?}` (one per model call, `epoch` null, without
  the providers' reasoning parts, which are opaque and bound to the
  conversation);
- `{role: 'tool', turn, results: [{id, name, title, content, isError,
  step, figure?}]}` (`step` the history step a change made, `{id, label,
  sentence}`: its row's label and what it did in full, or null; each picture a tool returned replaced by a line saying it was there,
  `figure` the id it was numbered as);
- `{role: 'note', turn, kind, text, otherCalls?}` (`stopped`, `error`,
  `refusal`, `limit`, `empty`, `summary`, `saved`: what the chat told the
  person, never sent to a model).

No key, provider credential or picture is ever in it: a figure is its
recipe. A conversation loaded
from a file continues as a conversation of its own (`conversationFrom`); one
kept mid-turn has its calls with no result answered with what became of them
(`closeInterrupted`). A save or a share writes each conversation through
`transcriptForSave`: a turn the save was made in ends on a `saved` note, and
`received` names every turn it holds. Opened, those turns are the sender's:
none of their notes offers Try again (`offersRetry`) and a question of
theirs offers no choices (`ask.js` `pendingQuestion`), since either would act
again on what the history it came with already holds; the autosave keeps
`received` as it is, and turns sent after the opening are the page's own. With `chats: false` the chunks are left out, and so is
what the turns say of them (`conversation`, `message`). Python and R read the
chunk as JSON and do not interpret it. Times other than exact map the
transcript's own times and each figure's recipe's `at` as the records' are.

### Figures' pictures

A file that holds conversations carries, beside each, the picture of each of
its figures the page can give without showing another step
(`app/session/session-figures.js` `figurePicturesOf`, given by the chat):
the picture the page holds (the one the tool returned, one a card drew again,
one a file brought), else one drawn again by its read while the figure is
live (every state domain it depends on as when it was drawn). Any other
travels as its recipe alone. One `figure` chunk is one picture, encoded as
every picture that leaves the page is (`app/agent/chat/figure-image.js`
`encodeFigure`): a JPEG at quality 0.85 drawn on the colour it stood on (the
plots' background of the theme it was drawn in), since a plot's paper is
transparent and JPEG has none. Every engine encodes it (WebKit encodes no
WebP); its bytes differ by engine, as every format's do, and a picture is not
a result. A chunk is gzip'd only where that saves a sixteenth, as any chunk;
a JPEG is then stored as it is.

The file is refused, in the web app, Python and R alike, when a figure
chunk's conversation is not a chat chunk of its history, its figure is not
one of that transcript's `figures`, a figure is pictured twice, its
`mimeType` is not `image/jpeg`, or its bytes do not start as a JPEG's.

Opened, a file's pictures are held in memory for the history it was opened
into (`keepReceivedFigures`, counted in the memory budget as `received
figures`), from the moment the history shows the file's histories, before the
page computes what their head needs: a card shows one where the recipient cannot draw its figure again,
and draws its own where it can. They are never stored: a reload keeps the
conversations and not their pictures, and they go when another dataset's
history is shown. The share dialog says how many figures go and the size of
their pictures; nothing caps them. `results: 'recompute'` and the
intermediates leave them as they are: a picture is what its author saw.
Python (`CellucidSession.conversations`, each conversation's `figures`: id →
`(mime type, bytes)`) and R (`cellucid_conversations()`, `figures`: id →
`list(mime_type, bytes)`, raw) read them as they are; applying a session
ignores them.

### Arrays

An array's digest is `<TypeName>:<length>:<sha256 of its bytes>`
(`typedArrayDigest`). An array chunk is `raw` (its elements, little-endian,
exactly `length × BYTES_PER_ELEMENT` bytes) or `cell-set`: a non-empty,
strictly increasing `Uint32Array` (a highlight group's cells, cells hidden by
hand) stored as a uvarint bound (its last element + 1) followed by the
cell-set codec's bytes, when that is smaller than its raw bytes. The codec
keeps the smallest of sorted-delta uvarints (encoding 0), a bitset (1) and
runs of gap and length (2) (`codecs/cell-set.js`); any other encoding is
refused. Every decoded array is checked against its digest.

### Values: skeletons and content hashes

A value is stored as a **skeleton** (`value-parts.js`): the value as JSON with
every typed array as `{"$array": "<digest>"}`, every number JSON cannot
hold as `{"$number": "NaN" | "Infinity" | "-Infinity" | "-0"}`, and every
object or list whose skeleton text is at least 512 characters
(`PART_MIN_CHARS`) as `{"$part": "<name>"}`, its skeleton stored once in a
`parts` chunk under the SHA-256 of its text (bottom-up: a part names the parts
inside it). A part is storage only: a value is checked against its own hash
once joined, a part's name is never trusted, a part is joined once and shared
by every value that names it (`partJoiner`), and a part that names itself
(through others) or a value whose text would pass 2^29 − 24 characters
(`MAX_VALUE_TEXT`) is refused before anything is expanded. Its key in a
values chunk is its **content hash** (`value-pool.js` `hashValue`): the
SHA-256, 64 lowercase hex digits, of its canonical text, which is JSON with
object keys sorted, `undefined` properties left out, and typed arrays and
those numbers in the same marker forms. So NaN, ±Infinity and -0 never hash
like the text "NaN" or like 0, and two steps show the same state exactly when
their hashes agree. A value's own object may not use the key `$array` or
`$number` or `$part`, so no skeleton is ambiguous; a value is plain data (an object of
another prototype is refused when it is captured).

The reader rebuilds each value from its skeleton (object keys defined as own
properties, so a `__proto__` key in a crafted file is data, not a prototype),
recomputes its hash and refuses a mismatch. cellucid-python
(`src/cellucid/session.py`) and cellucid-r (`R/session-file.R`, `R/json.R`,
`src/number_text.c`) compute the same canonical text and hash, numbers written
as JavaScript's `Number::toString` writes them.

## Saving

`createSessionBundle({choice})` runs one save at a time, after any session
load under way, once the gene list is read (the capture settlement). A
change still loading its data when Save is asked for is waited for before
the save begins ({ref}`what takes the state whole <awaits-loads>`); a field
chosen while the file is written is not held, and lands after it. `choice` is a `share-scope.js` choice: `SAVE_DEFAULTS` (all of the
history, Recently deleted included, conversations left out), `SHARE_DEFAULTS`
(the history shown with its main and shown branches and the notes; no
conversation or Recently deleted), `STATE_DEFAULTS` (Current state: no
notes, conversations, authors or times) or one made from them:

1. the changes applying finish (`dispatcher.whenApplied()`: the changes past the history's gate, not one waiting behind it, which would wait for the save);
2. what changed while recording was paused becomes one squashed step
   (`history.settlePaused`), and `history.reconcile()` keeps a change made
   outside an action as its own step, so the file holds what is shown;
3. the dataset part (`captureSessionHeader`: fingerprint, `source`, `cells`,
   `genes`, `requires`) is taken with the open cells in use (`useOpenCells`,
   `data/open-cells-work.js`), and the history is read in the turn its fields
   are (`atOnce`), so both are of one moment: a growth step or **Apply** waits until it is
   taken, and a dataset replaced, remapped or resized meanwhile fails the save
   (`session-dataset-changed-while-saving`, "Save the session again.");
4. `shareHistory` (`share-scope.js`) makes what the choice keeps of
   `history.snapshot()` and its values, with what is shown read in the same
   turn (`readWhole`), so a choice that lands while the file is written is
   in neither, and `writeHistoryFile` writes it with
   the `app` and `actions` stamps (`app-stamp.js`), checking what it wrote
   with the reader's own manifest and model checks.

Writing a file is the catalog action `history.share` (State › Session ›
**Save…**, `ui/modules/state/share-dialog.js`: History, Current state
or Steps only; branches, notes, conversations, Recently deleted, results,
times, dataset; What's inside lists what the file will hold; or a
[starting view](#starting-views); an agent's
`history.share` is asked about as `writes-file`). Its parameters left out,
it writes `SHARE_DEFAULTS` (`shareScopeOf`, the catalog's one rule).
`history.save` keeps the same choice as a saved state of this browser (Save…
› This browser; the Open dialog lists it). The Python and R hosts' `requestSessionBundle` pass
`SAVE_DEFAULTS`, so conversations are left out (`chats: false`).

### What a choice keeps (`scope`)

The manifest's `scope` records the choice, and the file holds exactly that
(`validateSession`): the histories and branches named (a branch brings the
steps it starts from); notes and bookmarks only with `notes`; conversations
only with `chats`; the journal only with `journal`.

- `content: 'history'`: the histories and branches with every value their
  steps name.
- `content: 'state'` (Current state): one history of one branch holding
  the root (the dataset as opened) and one squashed step "Shared state"
  (`cause: 'share'`, no count, no author) shown, with no turn, group, note,
  journal or conversation. Python, R and this reader apply it as any file.
- `content: 'steps'` (Steps only): no `values` chunk; each step keeps its
  record with `null` in place of every parameter that names cells by
  position (`x-cells`) or holds a value per cell (`x-values`), so it replays
  as unmatched ("Its cells are not in this file."); the file opens as a
  replay plan (`history.replay`).
- `results: 'recompute'`: each analysis result is left out (`result: null`
  beside its `settings`), so its value is stored under its own hash and the
  analysis is run again from its settings (always so with `steps`).
- `times: 'dates'` rounds every time down to its UTC day, `'none'` writes
  every time as null (the file's own time 1970-01-01): the records' times,
  the times values hold (a user field's `createdAt`, an analysis result's
  `computedAt`, also inside its encoded payload, `share-scope.js`
  `VALUE_TIMES`) and a conversation's own.
- `source: 'name'` writes `source: null`. Chunks are compressed from paced slices
(`formats/io/inflate.js` `createSlicedInputStream`), so a large value is never
one long task.

## Loading

**Opening one** (State › Session › **Open…** › **Open a session file…**,
`session-controls.js`) reads only the manifest first (`readSessionDataset`), waits for a dataset change under way, then opens
the session's own dataset when another (or none) is open: from its `source`
through the same connection controls a person would use; a file of this
computer through the handle this browser kept of it (at once when the browser
allows reading it, else after the person's click on **Reopen <name>**); with
no handle, the restore names the dataset it needs. The dataset is then read
with the session's cells (`cells`: exactly the kept cells; none: every cell)
and genes for the cells the session read them for, and the file is loaded
(`restoreFromBlob`). A saved state of this browser takes the same path
(`loadSavedHistory`; State › Session › **Open…**, the Continue offer, My datasets'
Continue).

**Beside, not instead.** A file chosen with **Open…** is **added beside** the
person's histories (`history.importHistories`): a history whose id is taken
here is issued another (its conversations, Recently deleted and late
parameters follow it), a name taken is suffixed "(shared)", and each
history added is journaled (`load`, "Loaded … from <file>"): the notice
after the load offers **Undo**, which removes them to Recently deleted. A
saved state opened from this browser replaces the history (`history.load`).
A file of steps only opens as a replay. The page chrome a file carries is
planned against this page before anything is replaced (`planPageChrome`),
applied once its head is shown, and what this page lacks of it is said. A
file whose dataset fingerprint does not match can still be **replayed** on
the dataset shown (Open… › Replay a session file here…, `openSessionFile`):
it is read whole and checked as a file, its values are never put back, and
its steps are applied again by name in a new history
({doc}`29_action_layer_domains_and_history`, "Replay on another dataset").

**Behind a link** (`?session=`, the **Link or server** bar, an agent's
`session.open`). `readLinkedSession` reads the file's start through the
providers of `data/sources/`, before the interface stands, so the opening names
the session, its dataset and their hosts before any data are asked for. What
opens it is `openLinkedSession` (`session-controls.js`), the path of a file
opened by hand with these differences, each because the file is somebody
else's:

- the dataset it names on this computer or its network (`localHostOf`), a first
  view that takes `HEAVY_MS` or longer to compute, results left out and a file of
  steps only wait for a press on its box (`linked-session-card.js`); a file of
  somebody's computer waits for the person's copy, opened any way;
- its histories **replace** none and are kept nowhere:
  `dataset-history.js` `showLinked` shows them with an autosave that writes
  nothing until the first change of the person's own, which makes them a new
  saved state and takes `session` out of the address
  (`url-state.js`). The person's latest work on the dataset is read before
  (`autosave.js` `workKept`) and named on the box, in place of the offer to
  continue;
- a step's reference address is asked about under the origins `session` and
  `replay` (`actions/dispatcher.js` `WRITTEN_ELSEWHERE`).

A file a Python or R host pushes (`load_session` on the viewer
channel: `viewer.load_session()`, `cellucid_load_session()`; the program downloads
one named by its web address) is loaded by
the session controls too (`loadHostSession`), while the viewer shows the host's
dataset: the cells it was saved on are opened first, no other dataset is, and
`restoreFromBlob` loads it. It is
answered with the history then shown and its step shown (`session_loaded`).
With the command's `replay` (`viewer.replay_session()`,
`cellucid_replay_session()`) it is replayed instead, by `openSessionFile` as above,
and the answer carries the report of every step.
It keeps its place among the host's commands: it loads once the changes asked
for before it have landed (`whenLanded`), and the host's later commands are held
until it has loaded or failed (`ViewerHostDataSource`).

The load itself is one owned operation (`_runOwnedRestore`):

1. a newer load cancels the one under way and waits for it to settle;
2. the restore settlement is held, and a progress notification starts;
3. the manifest is checked whole (`openHistoryFile`);
4. the fingerprint is verified against the open dataset
   (`verifySessionFingerprint`); each mismatch has its own sentence
   ([Refusals](#refusals));
5. every key of `requires` is checked (`describeMissingRequiredFields` names
   every missing one at once; genes only when the saved mapping names genes the
   way the open one does, else the domain that holds a gene names it);
6. the eager chunks are read: the steps, the parts and arrays the head's
   values name, the head's values; the header and how the histories agree are
   checked whole, each tree on its own (`checkSession`: `validateSession`'s
   `unreadable` over `knownDomainsOnly` copies; a tree this version cannot read
   is left for the history to name), and the head's values must all be there;
7. `history.load` leaves a domain this version does not have out of every
   step (`model.js` `knownDomainsOnly`; `{part: 'unknown-domain', domain}`),
   keeps the value shown for a domain the file's root does not hold, and shows
   the active head: only the domains whose value differs are put back, in
   domain order (`cells` first, then `mapping`, then `views` before every
   per-view domain);
8. the lazy chunks are read once the head is back, or as soon as it asks for
   heavy work (`readSaved`: the load's `heavy`, asked by a computed result
   made again from its recipe or the cells' totals), and new actions wait:
   the other parts and arrays, the other values, the journal, the
   conversations, the figures' pictures; then the file must end, every value a
   step refers to must be held, and no value, part or array may be left
   unreferenced (values are not checked for a reference when a tree could not
   be read: its values cannot be listed);
9. the histories are added beside the history's (a saved state: they replace
   them) and the one shown is in use, with its conversations, and the
   pictures are held (`received`, `keepReceivedFigures`); the history says so
   (`loading`, its `loading` event, which the chat draws at once and the
   autosave and the viewer channel let pass) before the heavy work of step 8
   starts, so the conversation shows while the page computes what the head
   needs; the history's `loaded` follows once the head is back. A failure
   after it (Cancel, the dataset replaced) puts back the histories there were
   and lets the pictures go (`loading` with `shown` false);
10. `fieldsWithOtherValues` compares what the cells carry in the columns of
   `fieldValues` with the file's digests; the progress notification ends with
   **Session fully restored**, or, where some differ, gives way to a warning
   that names them (`describeOtherValues`, also the load's `notRestored`); and
   `onLoaded` runs: the camera path starts playing when it was saved with
   Autoplay on and has two keyframes (`cinematic-camera` `startAutoplay`).

The head is put back part by part (`history.js` `putBack`'s `failed`,
`readSaved`): a domain whose owner refuses its value keeps what is shown, is
listed in `unrestored` (`{part: 'domain', domain, error}`), and the next
domain is put back; each history is checked on its own (`validateHistories`),
one this version cannot read (`HistoryModelError`) is left out
(`{part: 'history', history, active, error}`), and when it is the one shown
its head is kept as a new history of its name with its conversations
(`showLoaded`). A domain this version does not have is left out of
every step, journal entry and paused draft before anything is checked
(`knownDomainsOnly`), named first in `unrestored`; nothing here shows it, so it
makes no step. A starting view puts back the domains it knows and names the
others in the same words (`history.showValues` resolves `{leftOut}`). A domain left as shown becomes a step of the active
history, *Not restored from the saved state: … (kept as shown)*
(`unrestoredLabel`), so the head and what is shown agree. So does what the head
says of clusters that came out different here (`leftOut`,
`app/state/domains/left-out.js`; *Left out on "leiden", whose clusters came out
different here: …*): every part was read, so it is counted among none that were
not, a continued saved state goes on being written into, and the notice says it
in one sentence for each field. The serializer
says each part in a sentence of its own (`describeUnrestored`): a part a
history written by another version holds (`app-stamp.js`
`writtenByOtherVersion`: an earlier or later version, or this version with
another catalog) that this version refused is said as saved by that version,
never as a problem inside Cellucid; the same holds for a whole-load failure
(`describeLoadFailure`). A continued autosave with a part not restored is not
written into (`autosave.js`: the `loaded` event's `unrestored`); the history
goes on as a new saved state. An agent's `history_saved_open` returns the
sentences as `not_restored`. A step a file recorded with an action this
catalogue cannot replay as recorded (`app-stamp.js` `foreignActions`, from the
file's `app` and `actions` stamps: a type it lacks, a newer version, or the
version it is at with another parameters shape) is shown and its values
restore; the import's notice counts such steps ("2 steps: Recorded with another
version (0.9.8): shown, not replayable."), and a replay of the file or of its
history and a delete's re-apply keep each flagged with that sentence, never
dispatched. The page keeps which steps they are while it is open: after a
reload the catalogue still names a type it lacks and a newer version, and the
parameter check refuses another shape. A kept conversation the chat cannot show is
said too (`conversation.js` `unreadConversationNotice`).

Heavy work a load finds once its file is read (the cells' totals a
normalized restore, a mapping onto another counts matrix or a replayed step
sums) is named on the load's own progress line, with its **Cancel**: the load
hands every restore and replayed step a `heavy` (`_restore`'s `loadHeavy`)
that asks an agent's load first (`history_saved_open`'s `ctx.heavy`) and then
shows the work's own words (`estimate.doing`, `expression-values.js`
`CELL_TOTALS_DOING`: *Summing each cell's counts for normalized values*),
whether the load is a session file, a saved state of this browser, a file of
steps replayed, or a starting view. Heavy work a step a replay applies again
finds is its replay's (`dispatcher.js`: an internal dispatch's `meta.heavy`).

Any failure of the structure after step 7 began (a value a step names
missing, a conversation of a history the file does not hold, a cancellation,
the dataset replaced), and **Cancel**, puts back what was shown before and
keeps the histories there were. A failure is
said once, on the load's own progress notification (marked reported, so the
session controls do not say it again). The autosave keeps a session loaded
in place of the history as a new saved state, whole; histories loaded beside
the others join the saved state the page writes, which writes them alone.

A session whose data mapping differs from the open dataset's, but which the
dataset can show and use (other embeddings turned on or as defaults, another
expression matrix the dataset holds), is not refused: the `mapping` domain is
put back right after the cells and before every view, so every view the
session names can be shown; a failure later puts the previous mapping back
with everything else.

### Bounded gzip

A chunk's declared `uncompressedBytes` is both its exact output length and the
allocation ceiling. Native `DecompressionStream` may produce one very large
output chunk at once (WebKit inflates everything written to it), so
`codecs/gzip.js`:

- checks the envelope's constant-size parts before constructing the native
  decompressor: at least a header and a trailer, the gzip magic, method 8
  (DEFLATE), no reserved flag bit, and a trailer ISIZE equal to the declared
  size modulo 2^32;
- feeds the input in slices (`createSlicedInputStream`), so the stream is
  canceled within one slice once its output passes the declared size, and
  the thread is handed back between slices;
- requires exactly the declared length.

What needs the DEFLATE stream decoded (block structure, the CRCs, the trailer
ISIZE against the real output, further members and trailing bytes) is the
native decoder's job: every supported engine rejects each of them, which
`tests/browser/gzip-native-envelope.spec.mjs` pins per engine. A refused
inflate is "Gzip input is not exactly one well-formed member: …".

### Cancellation outcomes

Two coded aborts exist: a load canceled by the person (**Cancel** on its
progress, `cancelled('user', …)`) and a load superseded by a newer one
(`cancelled('superseded', …)`). Direct serializer APIs reject with the coded
`AbortError` (its `kind` `user` or `superseded`), so lifecycle owners settle
correctly; the progress notification is dismissed for exactly those, and the
session controls map them to a no-op: nothing is logged or said.
`loadSessionFromFile` resolves `false` for them. An unrelated plain
`AbortError` remains a real failure.

## Starting views

An official catalog dataset may advertise one starting view: its catalog
entry's `session` names the file's path, its SHA-256 and its exact byte length
(`catalog-default-session.js`). It is a format-5 file of **one history of one
root**, checked on the manifest before any chunk is read
(`assertPublishedDefaultProfile`):

- one history whose root is its head and its active tip (no step, no branch),
  no conversation, every chunk eager;
- no `source` (it ships beside its dataset), no `cells` and no `genes` (it is
  captured on every cell and applies to any subsample of its dataset);
- its root holds neither `cells` (the cells open are the person's or the
  link's choice) nor `layout` (the person's own panels, sidebar and theme)
  (`STARTING_VIEW_OMITTED_DOMAINS`, `assertPublishedDefaultRoot`).

It is put back after the dataset is published, without a step, before the
dataset's first history starts (`restorePublishedDefaultState` →
`history.showValues`), so the history starts from it. It runs the same
fingerprint verification and the same `requires` check, so it must carry
`cellOrder` and `dataMapping` and be captured in the dataset's default data
mapping; on a subsample of its dataset the cell count compared is the
dataset's and the cell-order digest is not compared (the catalog pins the file
by SHA-256). A starting view succeeds without a word; when it fails, its
progress notification is dismissed and its caller says **Sample view
unavailable** (the dataset itself is open). The same dataset read again on
other cells keeps its history and puts no starting view back.

`startingViewFile` makes one of a history: the active history's head becomes
the one root (named "Starting view"), every step and conversation goes, `cells`
and `layout` are dropped, and the fingerprint is bound to the identity the
catalog serves the dataset under (`rebindPublishedDefaultFingerprint`, which
refuses, naming the field, a capture taken against other data). It refuses
content — highlights, gene sets, a camera path, cells hidden one by one, field
and category edits (`STARTING_VIEW_CONTENT_DOMAINS` must hold at the head the
value they held when the dataset opened: the root of its first history) —
rather than drop it silently. `requireStartingViewMapping` is the rule of its
data mapping: the file's own, with at most further stored embeddings enabled.
Two callers share them:

- **The page** (`history.share` with `content: 'starting-view'`: Save…, Keep:
  Starting view; `SessionSerializer.writeStartingView`), of the open history,
  under the id the person's catalog lists the dataset by. It refuses a view of
  some of the cells, whose cell-order record would be over those alone. The
  action answers the catalog's `session` entry (`catalog_entry`: path, bytes,
  SHA-256), which the dialog shows to copy. The manifest's `scope.content` is
  `history`, as in every starting view; `starting-view` is a word of the action
  alone (`STARTING_VIEW`, `history/model.js`).
- **`cellucid-datasets`** (`scripts/publish_session_preset.mjs`), of a saved
  file (`trimToPublishedDefault(source, publishedIdentity)`), against the store
  its catalog lists.

Do not route a starting view through the
generic **Load**: it is applied only by `restorePublishedDefaultState()`.
Applying it leaves `STARTING_VIEW_SHOWN_CONTROL_IDS` (the viewer background)
as shown: `history.showValues(values, keepShownControls)` reads what is shown
before putting the root back. The background is the person's look, as the
theme is: the settings hold its preference, a background chosen or `theme`
while none is (it follows the theme, `backgroundForTheme`), and a starting
view's would replace the person's own pick
({doc}`33_decisions_actions_domains_and_history`, Persistence).

## The library file (`.cellucid-library`)

My datasets' **All… › Export…** writes the datasets and saved states the
person chose into one file to take to another browser, and **Import…** adds
them (`app/library/library-file.js`: `exportLibrary`, `importLibrary`,
`readLibraryFile`). It is the session bundle's framing under its own
signature `CELLUCID_LIBRARY/2\n`. Its manifest is `{createdAt, app:
{version}, datasets: [<My datasets record>], histories: [{chunk, name, kind,
dataset: {id, name}, createdAt, updatedAt}], chunks: [{id, kind: 'session',
codec: 'none', storedBytes}]}`; each history chunk is one complete
`.cellucid-session` (format 5) of a saved state, read whole, with every
history and branch, results, notes, Recently deleted, conversations and exact
times (`LIBRARY_SCOPE`), stored without a second gzip. A computed result
travels as its recipe, with the cells of the scope it ran on, which the saved
state holds (`autosave.js`, the entry's `scopes`). The export takes, by
default, every dataset and its saved states this version opens. A saved
state's paused draft cannot be in a session file: the export leaves it out,
keeps the history paused, and says so. The dialog ends the export when its
choice of datasets goes (`signal`, asked between its reads and once more as the
file is handed over), so an export left gives no file.

A library file is untrusted input. The import checks all of it first (the
manifest, every record by `readRecord`, every history by `readHistoryFile`),
then adds only datasets the list does not hold (`library.add` never replaces
one) and keeps each history as a named saved state "<name> (imported)"
beside the others: nothing kept is replaced, and two imports keep two
copies. A session file given to the importer is refused saying it is one
(`SESSION_FILE_NOT_A_LIBRARY_MESSAGE`), and a library file given to **Open…**
(`LIBRARY_FILE_NOT_A_SESSION_MESSAGE`). Tests:
`tests/library-file.test.mjs`, `tests/browser/my-datasets-library-file.spec.mjs`.

## Dataset identity

`getDatasetFingerprint()` in `session-context.js` builds the record written
into the manifest at save and re-derived from the open dataset at load:

| Field | Derived from | Notes |
|---|---|---|
| `datasetId` | `dataSourceManager.getCurrentIdentityId()` | the id the dataset is open under (a local folder's `local-user:` key is not used); `null` only when no data-source manager owns the loaded state. Informational: one file has as many ids as ways to open it, so another id refuses nothing |
| `name` | `dataSourceManager.getCurrentMetadata().name` | trimmed display name or `null`; informational, never compared |
| `cellCount` | `state.pointCount` | |
| `varCount` | the dataset's own var fields in `state.varData.fields` | user-defined fields are not counted; at load, the count of the var axis the saved mapping names (`describeMappingVarCount`: `raw.X` has its own) |
| `cellOrder.embedding` | the live layout when it is an embedding the file stores, else the first enabled stored one, named under the data mapping; null when the mapping enables none the file stores (a dataset shown with no embedding, or only computed ones) | `{key, columns}`: an `obsm` key with its 0-based columns, or null |
| `cellOrder.dimension` | that embedding's dimension | exactly 1, 2, or 3; null with the names basis |
| `cellOrder.digest` | `state.dimensionManager.getCellOrderDigest(<that layout>)`: the reader worker's sums of that embedding's stored values; or `getCellOrderDigest(null)`: the sums over the open cells' obs names as stored (`data/cell-order-digest.js`) | 16 lowercase hex characters |
| `dataMapping` | `state.getDataMapping()` | a canonical data mapping (`data/data-mapping.js`): the embeddings turned on and each dimension's default, vector bindings, neighbor graph, gene names, expression matrix, `log1p`, highly variable genes, latent space, and `modality` for a dataset of several modalities |

`getDatasetFingerprint()` is asynchronous (the digest is the reader worker's)
and, when the live view shows a layout, throws unless `state.positionsArray`
is a `Float32Array` of exactly `cellCount ×` the live dimension's values, so a
fingerprint is never produced
from a partially published dataset. Once the digest is answered, the capture
re-checks every other field (`datasetFingerprintStillCurrent()`).
`assertDatasetFingerprint` validates a record from untrusted input (exact
six-key set, nullable strings for the id and name, safe integers for the
counts, a valid and already canonical `dataMapping`, a `cellOrder` with exactly
`embedding` and `dimension` (1–3) both set or both null and a
`/^[0-9a-f]{16}$/` digest);
`datasetFingerprintMatches(a, b)` compares every field but `name`.

### Cell-order digest

The digest is a function of the cells and their stored coordinates only, so
the same cells of the same file digest alike however they were opened: whole,
grown step by step, raised or lowered by **Apply**, cut in place to a
session's share, in priority order or in the order the file gives them.

- Each cell contributes a 64-bit hash, two 32-bit lanes: MurmurHash3 (x86,
  32-bit) of four little-endian 32-bit words, under seed `0x9e3779b1` (low
  lane) and `0x85ebca6b` (high lane). The words are the cell's **original
  position** ({doc}`19_subsampling_specification`) and the float32 bit
  patterns of its values on axes 0, 1 and 2 of the embedding's `obsm` columns,
  each stored value rounded to float32 (`+0.0`, the zero word, for an axis a
  1D or 2D embedding does not have; every NaN as `0x7fc00000`).
- A set of cells sums its cells' lanes, each modulo 2^32: the order of the
  cells does not matter, and a set's sums are the sums of its parts.
- The digest of `n` cells is `fmix32(high ^ fmix32(n ^ 0x297a2d39))` followed
  by `fmix32(low ^ fmix32(n ^ 0x2c1b3c6d))`, 16 lowercase hexadecimal digits
  (`fmix32` is MurmurHash3's finalizer).

It is never taken over display coordinates: those are centered and scaled by
the bounds of the cells an embedding was first read for, a frame an opening
grown or cut in place keeps, so they depend on how the cells were opened.

The reader worker sums an embedding as it reads it (`EmbeddingPayloads`,
`data/embedding-payload.js`), in blocks of 4,096 open rows
(`CELL_ORDER_BLOCK_ROWS`); a whole read is summed after its payload is handed
to the page, 262,144 rows a task, so the page's next requests are answered
between slices (anything that needs the sums first — a digest, a growth, an
opening cut in place — takes the rest at once): a growth step adds only the
rows it reads, an opening cut in place keeps the sums of the whole blocks it
keeps and reads the fewer than 4,096 rows of the block it cuts through when
the digest is asked for, and the same cells in another order keep the total.
A digest of an embedding not read in the opening reads its stored values. A
layout held only in memory (a generated dataset, every cell open) is digested
over the coordinates it holds.

Saving a session folds nothing on the page. The columns of `fieldValues` are
there already, and may hold more than the file does (text a session coded), so
nothing is read again: the page copies a part of a column at a time, 2^20 cells,
hands it to the reader worker (`sumObsField`), which knows the original position
of each open cell, and adds up what comes back (`data/field-digest.js`).

### Why `cellOrder` exists

A session's values name cells by original position. The counts
survive a row permutation: write a dataset again from re-sorted
input and `cellCount` and `varCount` are unchanged, so every
restored position would denote a different cell with nothing to detect it.
Observation and variable names do not help either: they are invariant under a
row permutation, which is the change being caught. Coordinates are what a
re-ordered export permutes: with each cell named by its original position,
another cell at a position changes that position's hash.

`cellOrder.embedding` travels with the digest because a digest is comparable
only within one embedding's columns. A load verifies the digest of the very
embedding the session names, over the cells the session names (opened first),
whichever embedding is on screen and without loading it for display, so a
session saved on a 2D t-SNE opens while a 3D UMAP is shown.

(same-cells)=
**One rule for "the same cells", and one for "the same dataset".**
`session/same-cells.js` holds both. The cells, for whatever takes a recorded
position for a cell here: the file holds as many
cells (`recordedCells`: the `cells` record's `nObs`, else `cellCount`), and the
recorded digest is that of the same positions here. The dataset
(`datasetHere`): the same cells, and as many genes. `datasetId` is no part of
either: a subset of a file keeps the id, and the same file has another one
opened from disk, by a link, from a server or in a notebook. A load compares the open cells, which it
opened to the session's first (`cellOrderHere`); a replay and the list of saved
states ask `cellsHere(state, header)`, which digests the cells the session was
saved on, open or not. When they are the open cells, that is the sum already
made; otherwise the reader reads that embedding's columns (or the names) at
those rows from the file (`data/anndata/reader/stored-cell-order.js`), once an
opening, and only when a step names cells by position. The offer to continue
and the lists of saved states compare two headers and read nothing
(`datasetsOfHeadersAgree`: yes, no, or not told); where they do not tell, the
question is asked once the state is opened. The answer names what differs (`count`, `map`, `no-map`, `names`,
`unsaid`), never why: other cells and a map computed again give the same digest
mismatch.

**The names basis.** When the data mapping enables no embedding the file
stores, there are no stored coordinates to digest, and the digest is over the
open cells' obs names as stored: each cell's four little-endian words are its
original position, MurmurHash3 x86_32 of its name's UTF-8 bytes (seed 0), 0 and
0, summed and finished as the embedding digest is. The reader worker reads the
names in blocks and keeps only the digest (`reader/names.js`); Python and R
compute the same from `adata.obs_names` and `colnames(object)`. A computed
embedding never becomes the basis (a session that carries only its recipe has
nothing to digest when it opens). A load digests the names whenever the saved
`cellOrder.embedding` is null, whatever the open dataset shows now. It is weaker
than the coordinates basis (it cannot tell two exports with the same names in
the same order but other values apart), so it applies only where there is no
stored embedding; every session of a dataset with one keeps its bytes.

The fingerprint is still not a content hash: the digest covers one embedding's
coordinates, not expression or metadata. Dataset publishers must assign a new
identity when scientific content changes; what `cellOrder` adds is that a
re-ordered republication under an unchanged identity is detected instead of
trusted.

### Refusals

`verifySessionFingerprint(ctx, saved)` returns `null` when the saved record can
be loaded here, otherwise the sentence the session controls show verbatim.
Every check runs before any value is put back, and each cause has its own
sentence: telling someone their data was re-ordered when the session only named
another embedding would make them distrust a sound dataset.

| Cause | Detected by | What the person is told |
|---|---|---|
| A session of another format version | the signature, `bundle/reader.js` | `otherSessionFormatMessage(version)` ([Container](#container)) |
| A dataset's published sample view of another format version (a push puts the datasets live at once, the app only after its tests: {ref}`web-app-goes-live`) | the signature, `session/bundle/format.js` (`isOtherSessionFormat`), `app/dataset/published-state.js` | the dataset opens on its default view, with one short line that the starting view isn't available right now; nothing about formats, and no other format is read |
| A library file of My datasets (`.cellucid-library`) | the signature, `bundle/reader.js` | `LIBRARY_FILE_NOT_A_SESSION_MESSAGE`: what it is, and where it is imported |
| A file without a session signature | the signature, `bundle/reader.js` | `NOT_A_SESSION_FILE_MESSAGE` |
| A damaged file (a manifest, chunk, array, value or tree that breaks the format) | `history-file.js` | "This session file is damaged: …", naming what |
| No dataset open | `verifySessionFingerprint()` | to open the dataset the session was saved on (named), then load the session again |
| A different dataset | the counts differ, or the counts agree and the cells differ under another id | first that the session is of other data (what a card has room for), then both datasets by name, cells and genes, to open the one the session was saved on, and how to replay its steps on the one open |
| An enabled embedding this dataset cannot show; a data-mapping group (neighbor graph, modality, gene names, expression, `log1p`, highly variable genes, latent space, vector fields) whose saved choice this dataset cannot use, or which this dataset cannot change and is shown with another value | `describeDataMappingMismatch()` | the embedding or the group is named, with the reason it cannot be used, or both values |
| `cellOrder.embedding` names no layout of this dataset | `verifySessionFingerprint()` | the embedding and its dimension are named |
| A digest over an embedding differs under the same id, everything else matches | `verifySessionFingerprint()` | the same name and counts but other cell coordinates: the cells are listed in another order, or were exported again from a re-computed embedding, so every saved selection could mark the wrong cells |
| A digest over the obs names differs, everything else matches | `verifySessionFingerprint()` | the cell names differ: the cells are listed in another order, or were renamed |
| A field or gene in `requires` is missing | `describeMissingRequiredFields()` | every missing key at once |
| A state domain this version does not have | `history.load` | not refused: left out of every step and named in the notice that ends the load |

None of these messages carries identifiers or internal vocabulary. No
dataset-agnostic part of a refused file (its layout, say) is salvaged: the
whole load rejects and rolls back.

Each refusal of a file carries a `code` naming the one rule it breaks
(`bundle-signature`, `bundle-chunk-truncated`, `session-chunk-order`,
`gzip-isize`, `cell-set-order`, …); a test asserts the code, never the
sentence. cellucid-python and cellucid-r refuse a file by the same codes:
`tests/fixtures/session-refusal-conformance.json` (a shared file) holds damaged
copies of the golden session, each with the code every reader refuses it by.

## Adding or changing persistence

A new persisted feature is a state domain's value, or part of one
({doc}`29_action_layer_domains_and_history`): the session file stores it as it
is, with no encoder, chunk or profile of its own. Name its fields, genes,
categories and views by name and its cells by original position, keep typed
arrays immutable, restore it exactly and idempotently, and add capture,
restore, undo and file round-trip coverage
(`tests/state-domains-contract.test.mjs`,
`tests/browser/state-domains-roundtrip.spec.mjs`,
`tests/session-history-file.test.mjs`).

A change to the file itself (the container, the manifest, a chunk kind, the
skeleton or the hash) changes the only current format. Do not introduce a
reader for an older shape. Update every current producer, consumer, fixture
and reference together:

- `app/session/README.md` and this page;
- the shared golden history: `scripts/generate-history-golden.mjs` makes it
  with this app's model and writer (every kind of record: three histories,
  branches, turns, groups, notes, a bookmark, squashed steps (a paused period
  and a squash in mid-branch with a fork after it), shared parts, the journal,
  a stale result) and writes `tests/fixtures/history-golden.cellucid-session` and
  `history-golden.expected.json` (what reading it and applying it must give,
  the apply plans row for row), byte for byte the same as cellucid-python
  `tests/fixtures/history_golden/` and cellucid-r
  `tests/testthat/fixtures/history_golden/` (also
  `inst/extdata/history_golden.cellucid-session`): the web repository's files
  are their home, `node scripts/sync-shared-files.mjs` writes the copies, and
  `tests/history-golden-fixture.test.mjs`, `tests/shared-files-contract.test.mjs`,
  cellucid-python `tests/test_sessions.py` and cellucid-r
  `tests/testthat/test-sessions.R` compare them byte for byte
  ({ref}`shared-files`);
- the packages that read a session and apply one of its steps
  (cellucid-python `src/cellucid/session.py`, `history.py` and
  `anndata_session/`, cellucid-r `R/session-file.R`, `R/history.R` and
  `R/session-apply.R`), which read every record and the `cells`,
  `field-overlays`, `highlights` and `gene-sets` values;
- the starting views `cellucid-datasets` publishes, and the user-facing session
  chapter ({doc}`../l_sessions_sharing/index`).

## What a session does not keep

- the dataset itself (a session names where it opens from and assumes it is
  loaded): points, observation tables, expression matrices;
- connection state beyond `source`, and nothing that granted access to a link;
- per-cell gene values an analysis read (they are read from the dataset again);
- the antialiasing preference (a device capability);
- community annotation state (votes, comments, moderation, GitHub sync and
  sign-in);
- benchmarking controls, dataset selection and connection controls;
- notifications, hover, focus, a pointer lock, a selection not confirmed, or
  in-flight requests; DOM, worker, network and WebGL runtime objects;
- the history settings (`history-settings.js`: per browser, never part of a
  session).

## Tests

`tests/session-history-file.test.mjs` (the format: round trip, eager and lazy,
arrays once, conversations only when included, every refusal),
`tests/session-serializer-contract.test.mjs` (save and load, settlements,
cancel and supersession, `requires`, starting views),
`tests/session-starting-view-contract.test.mjs`,
`tests/session-cell-order-identity-contract.test.mjs`,
`tests/session-cell-order-digest-contract.test.mjs`,
`tests/session-gzip-codec.test.mjs`, `tests/history-golden-fixture.test.mjs`,
`tests/session-share-scope.test.mjs` (every choice, the state-only form, the
steps-only form), `tests/session-selection-tool-contract.test.mjs` (page
chrome), `tests/library-file.test.mjs` (the library file's framing),
`tests/browser/history-share.spec.mjs` (Share and Load on a page),
`tests/browser/history-session-file.spec.mjs` (a saved history loads in
another page at its active step; a format-3 file is refused naming its
version, and nothing changes) and `tests/browser/gzip-native-envelope.spec.mjs`.

Next: {doc}`11_analysis_architecture`.
