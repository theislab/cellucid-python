# Decision record: Compute, writing into the opened Zarr folder

## At a glance

- **What it is.** Saving the state shown into the AnnData or MuData Zarr folder a dataset was opened from: the store
  writer for Zarr format 2 or 3 and a folder's files, the save's protocol in the reader worker (its marks, order,
  commit and recovery), the plan's in-place mode with its dialog and the folder's permission, the reader adopting the
  folder after the save, and the columns Cellucid wrote listed beside a launch's columns.
- **Where it lives.** `formats/zarr/writer.js`, `formats/zarr/format-v3.js`, `formats/zarr/stores/folder-writer.js`;
  `data/anndata/write/in-place.js` (`writeInPlace`, `recover`), `data/anndata/write/copy.js`;
  `app/history/exports/anndata-copy.js` (the in-place mode), `app/ui/modules/state/save-anndata-dialog.js`;
  `data/anndata-reader-worker.js` (`adoptSaved`), `data/anndata-cellucid-metadata.js` (`writtenObsKeys`). Tests:
  browser `anndata-in-place.spec`.
- **What binds it.** The owner's rule: a save replaces or removes only an element an earlier save into the folder wrote
  (recorded in `uns['cellucid']`), and never touches the file's own. Two marks, stages journalled first, and the
  consolidated metadata as the commit; one save a folder across tabs; a save that stops before it writes says why as
  a code (2026-12-06). This page's decisions are bullets by topic, not dated rows.
- **Numbers now.** Zarr v2 is unchanged byte for byte (67 of 67 archives); at Suo's size v3 writes in 2.97 s against
  v2's 2.68 s on one thread, the bytes within 0.2%.
- **Related.** The copy the save extends: {doc}`13_results_travel`. The save at Suo's full size in three engines:
  {doc}`02_budgets_and_acceptance` (workflow 3).

(compute-record-in-place)=
## Writing in place: Zarr v3, the folder writer, the save into the folder, after the save

Saving the state shown into the AnnData or MuData Zarr folder a dataset was opened from, rather than into a copy:
the store writer that writes Zarr format 2 or 3 and a folder's files, the save's protocol in the reader worker (its
marks, its order, its commit and its recovery), the plan's in-place mode with the dialog and the permission, the
reader adopting the folder after the save, and the columns Cellucid wrote listed beside a launch's named columns. The
owner's rule binds it: a save replaces or removes only an element an earlier save into the folder wrote (recorded in
`uns['cellucid']`), and never touches the file's own. {ref}`compute-record-travel` has the copy it extends.

### What it does now

#### The store writer: Zarr v2 or v3, and a folder's writer

**The store writer writes Zarr v2 or v3.**

`formats/zarr/writer.js` `ZarrStoreWriter(sink, {format: 2|3, consolidated, documentOrder, …})` writes either format
through one key sink; a format is a row of `STORE_FORMATS` (its documents, its chunk keys, its consolidated
metadata, how its chunks are encoded). Zarr v2 is the copy's format, unchanged byte for byte; Zarr v3 is written so
that writing into a folder can keep the folder's own version (a v3 folder gains v3 elements). `format-v3.js` is the
v3 format as the app writes it (data types, `zarr.json` of arrays and groups, codec list, fill values, chunk keys
`c/…`, inline consolidated metadata), the counterpart of `format-v2.js`, and in no kept store's code fingerprint.
`format-v2.js` and `element-writer.js` are untouched, so no browser converts its kept stores again.

**Every array says that all its chunks are stored** ({ref}`the mark <every-chunk-stored>`). `array()` puts it among the
array's attributes, and `finish()` writes no document of a store while an array lacks a chunk or was given one twice
(`zarr-write-every-chunk`). A save into a folder keeps it true at every stop: an array's documents follow its last
chunk, and a removal takes the documents before the chunks, so no document that says so is ever beside a missing
chunk. The crash tests read every array at every stop, and a read of a marked array that lacks a chunk is refused.

**Codecs follow the specification, not a simpler choice.** The v3 codecs are the Cellucid-ready AnnData
specification's (its §3, "Codecs"), the choices cellucid-python and cellucid-r already make: `blosc` (zlib, level 6,
byte shuffle, automatic block size) on every array Zarr v2 shuffles, `gzip` level 6 on every other, `vlen-utf8`
before it for text, no sharding. The design proposed gzip alone with no shuffle; it was not taken, because the
three writers would then write two different v3 stores, and the specification measured the shuffle's worth (He
atlas: 29.00 MB with blosc, 37.62 MB gzip unshuffled). The v3 specification has no shuffle codec
(`numcodecs.shuffle` is outside it), which is why a shuffled array is a Blosc frame.

**The Blosc frame is c-blosc 1's.** `bloscFrame` writes the frame c-blosc 1 writes compressing in one thread (as
numcodecs does under zarr-python, and cellucid-r's `.blosc_planes`): a 16-byte header, the start of every block,
each block byte-shuffled and cut into one stream per byte of a value when c-blosc splits it (values of at most 16
bytes, at least 128 a block), each stream its zlib data or the stream as it is where zlib gains nothing, the whole
buffer copied after the header when it is under 128 bytes or its streams would outgrow it. Block size: the whole
buffer under 32 KiB, else 512 KiB, which a split block replaces with 256 KiB of values held between 64 KiB and
1 MiB. Measured against numcodecs 0.16.3 (c-blosc 1.21.7) on every Blosc chunk of a written AnnData (99 frames:
smooth, noisy, under 128 bytes, multi-block): flags, value size, byte size and block size the same in 99 of 99; two
whole copies and nine raw streams among them, as numcodecs decides. The zlib streams are fflate's at level 6, so the
bytes of a stream differ from zlib's (as the R writer's differ by zlib version); every reader inflates either.

**gzip carries no time and names no system.** A gzip member's header holds a modification time; fflate writes the
current time unless told 0, which would make a store's bytes depend on the clock, so `mtime: 0`. Its header also
names Unix (operating system 3) and the level (extra flags), where cellucid-python and cellucid-r write 255 and 0, so
`encodeChunk` replaces fflate's ten header bytes with the one header every writer writes (`GZIP_HEADER`). zlib's own
gzip framing names the system zlib was built for (3 on Linux, 19 on macOS): no writer uses it.

**Documents.** As zarr-python writes them, member for member and in its order (`storage_transformers: []`, a
one-byte type's `bytes` codec without a byte order, a group's entry in consolidated metadata with its own empty
inline consolidated metadata). One difference: a record array's `bytes` codec names its byte order (little-endian);
zarr-python leaves it out for records (their fields carry theirs) and reads either; the app's reader asks for it
(see the known-regressions entry on reading anndata's own v3 record arrays). Fill values: NaN and the infinities
by name, a record's zero bytes as base64, fixed-width text `''`. A record field holding an array of values (a NumPy
subarray) has no v3 data type and is refused with that reason.

**Order of documents.** `finish()` writes every chunk first, then the documents, then the consolidated metadata.
`documentOrder: 'path'` (the default; the copy's ZIP, whose bytes are unchanged) writes them in path order;
`'innermost-first'` writes every node's documents after those of the nodes inside it and, of one node, its
attributes before the document that declares it: a folder that is listed (no consolidated metadata) then never shows
a node before what it holds. Consolidated keys are in path order by UTF-16 code unit: zarr-python groups a parent's
keys with `itertools.groupby` after a stable sort by depth, so any consistent lexicographic order keeps them together
(keys appended at the end do not: measured before the build).

**The store writer of a folder.**

`formats/zarr/stores/folder-writer.js` `folderStoreWriter(directoryHandle)` is the key sink of a folder of this
computer (the File System Access API): `put` (a whole file, its folders made: a writable stream opened through
`utils/file-writable.js`, which hands WebKit exactly the bytes of a view, then closed, which
Chromium turns into a swap-file replace; a failed write aborts and leaves the old file), `replace` (written under
`<name>.cellucid-replacing`, then moved over its file by a file's `move()`, as `.zmetadata` is, so
the commit point is one rename on the disk whatever the browser does with a stream; a folder has no `move()`),
`remove` (a file or a folder; absent is no error, for a save that finishes an interrupted one) and `file` (the
`File` as it is now). Folder handles of paths walked are kept, so the many chunk files of one array walk its path
once. Names are written exactly as given.

#### The save into a Zarr folder: its protocol

"Save AnnData with this state", into the folder (Chromium-family), adds the save's elements to the AnnData or
MuData Zarr folder the dataset was opened from, through the folder's `FileSystemDirectoryHandle`, from the reader
worker (`data/anndata/write/in-place.js` `writeInPlace`; worker method `writeInPlace`, client and adapter the
same name). The folder's own Zarr format is written (2 or 3, the store writer above), and consolidated metadata only
where the folder has it. Each element is written as the copy writes it: the same element code
(`copy.js` `prepareAnnDataElements` / `writeAnnDataElements`, the copy's `copyNode` and column writing) over the
same Cellucid-ready element layer (`ready-writer.js` `ReadyElementWriter`, now over any `ZarrStoreWriter`). On a
Zarr v2 folder each new element is, file for file, the copy's (the test compares them), less nothing and plus its
mark.

#### The plan's in-place mode, the action, the dialog, the permission

"Save AnnData with this state…" (`history.anndata.save`) saves the state shown either as a new `.zarr.zip` (the
copy, as before) or into the AnnData or MuData Zarr folder the dataset was opened from (`in_place`). A person's save
asks where first (the State panel's Save dialog); an agent's or a notebook's says it (`in_place`, false when left
out). The save into the folder is planned by the copy's own planner in its in-place mode
(`app/history/exports/anndata-copy.js`, `planAnnDataCopy({inPlace: true, mountedOnPath})`), which answers, beside
the copy's rows and changes, the `InPlaceSave` the reader worker writes (`{write, replace, remove, changes}`,
`data/anndata/write/in-place.js`).

#### After the save: the reader adopts the folder

A save into a Zarr folder of this computer (`data/anndata/write/in-place.js`) changes the folder the open dataset is
read from. Before the reader worker answers the save, the reader takes the folder as the save left it, with no reopen
and no listing of the folder (`anndata-reader-worker.js` `adoptSaved`):

1. **The store takes the files.** The save answers the `File` of every file it wrote or rewrote and every path it
   removed; the folder store's map takes them (`stores/directory.js` `update`), and so does the source the worker
   reads again with other cells and the source the page's client would send a new worker (`folderFilesAfter`).
2. **The metadata is read again** (`formats/zarr/open.js` `refresh`): the documents the listing names now, as at
   open (the consolidated metadata where the folder has it). The tree is made again: an array whose document is the
   same and below which no file changed is the node it was, with every chunk decoded and cached of it; any other node
   is made anew, its pieces cached under a name of its own (`array.js` `cacheId`), and a node of the tree before
   refuses to read a file that changed after it was made.
3. **The root is presented again** (`data/anndata/open.js` `refreshFolderStore`: `presentStore`, the MuData view
   where the folder is one), and the folder's identity made again from its files (`folderIdentity`).
4. **The reader adopts it** (`AnnDataReader.adoptFolderChanges`): the open cells presented over the new root as over
   the old (the same rows, the row pointers earlier views read, the store's whole decoded chunks), its frames'
   columns and `uns['cellucid']` read again; the elements written are the file's own and leave the mount (a result
   none of whose elements is still mounted is let go, as a mount lets it go); what was decoded of an element whose
   files another took the place of, or that was removed, goes (`decoded-chunks.js` `forgetUnder`). An element at a
   path gone that the folder held as read, holds no more and no result presents left the dataset, named by the save
   or not, and is removed as one named is (one an interrupted save had added to a listed folder, undone by the save
   that finished it, which names only what that save hid). Its answer is a
   mount snapshot: the client takes it as a mount's, and the page's computed data follows it
   (`computed-data.js` `fileChanged`: the record of results the file holds read again, the mapping moved off an
   element that left, the lists followed).
5. **What is kept of the folder is filed under its new identity.** The folder's identity is every file's name, size
   and time, so a save makes another; no stored array changed, so everything kept of the folder is still
   right. Each gene index run is filed under the new identity (`transcode/space.js` `refileKept`: its manifest
   written again, its catalog record moved, its bytes where they are; its group re-derived from its manifest and the
   matrix's shape, `AnnDataReader.keptIdentityChanged`, checked against the digest it was filed under). Each
   computed result likewise (`computed-store.js` `refile`: records, entries, scopes and every holder in one catalog
   transaction, `catalog.refile`), the store filing under the new identity from then on. A gene index run whose
   group the folder as it is now cannot name (of a matrix it no longer holds, or whose group cannot be made again
   from its manifest) is forgotten: no opening of the folder could find it again.
6. **A result the file holds whole has no holder** (`computedRefer` in the worker): its values are the file's, so
   its bytes go from the computed store at once; every holder is told again after the save. A step that names it
   finds it in the file; one whose element a later save replaced makes it again from its recipe.
7. **A result in the place of an element an earlier save wrote.** A mount may present a result under the key of a
   stored element only where both of a save's marks name that element (`in-place.js` `writtenInPlace`); it keeps the
   element's key and its place in every list (`views/mounted.js` `mountedRoot`, `over`). Every other stored key is
   refused as before. This is what lets a save replace an element an earlier save wrote. To the page such a result
   is another array under a key the dataset has, not a key that joined: the mount's difference names it replaced
   when it joins, and replaced again when it leaves (the folder's element under the key again), so the page reads
   that field again either way (`reader/mounted.js` `_mount`).
8. **A save that fails or is cancelled** is finished or undone at once (`in-place.js` `recover`). Past its commit
   (the journal at `show` or later), the recovery finishes it and the save resolves whole, as a cancel there does,
   so it is taken in as any save. Before it, the save is undone and fails; what the save and its undoing changed of
   the folder (the lists it rewrote, the elements it hid and removed: a replace cannot be undone without its old
   bytes) is handed to the reader first (`writeInPlace`'s `onRecovered`, the worker's `adoptSaved`), which takes it
   as after a save. The failure then carries it across the wire in a save's answer's shape (`utils/error-wire.js`
   `folderChanges`, `withFolderChanges`, `folderChangesOf`: `{written, removed, files, gone, mount}`). The client
   takes it as after a save (`AnnDataReaderClient._followFolder`: the source a new worker would open is the folder as
   it is now, the mount the reader's), the adapter reads the file's metadata again
   (`BaseAnnDataAdapter._followFolder`), and the page follows the mount (`anndata-copy-save.js` `saveIntoFolder`:
   `computed.fileChanged`) before the failure is said. An element the undoing removed (one this save was removing,
   whose removal had begun) leaves the page. The next save finds the folder as the reader has it, and asks for no
   reopen. An interrupted save that a save finishes first is handed over the same way, and that save fails
   `folder-save-finished`, to be made again on the folder as it is now (Decisions, "Recovery").

#### The columns Cellucid wrote, listed beside a launch's columns

A launch that names the file's columns (`uns['cellucid']['defaults']['obsKeys']`, or `obs_keys=`
of `show_anndata`/`serve_anndata`/`cellucid serve`/`cellucid_view`) lists those columns, then every obs column
Cellucid wrote into the file, then each computed column mounted since. What Cellucid wrote is what its records in
`uns['cellucid']` say: each apply's `history_applied[].columns` (the person's fields and highlights; a copy and a
save into the folder append one too), the `obs` keys of `computed` (a modality's `<modality>:obs/key` shown as
`<modality>:key`), the `obs` keys of `in_place`, and the columns of `pulled`. One function reads them
(`data/anndata-cellucid-metadata.js` `writtenObsKeys`); one rule shows them (`base-anndata-adapter.js`
`_shownObsKeys`). The launch defaults' meaning for the file's own columns is unchanged: a column the file had that
the launch does not name stays out.

### Decisions and why

#### The save into a Zarr folder: its protocol

- **Two marks** (the owner's rule: only what an earlier save wrote is replaced or removed). The attribute `cellucid-in-place: <id>` on the element's top node, and the entry
  `{key, id}` in `uns['cellucid']['in_place']` (JSON text, sorted by key). An element is replaced or removed only
  when both name it with the id the save expects. Any other writer that rewrites the element writes its attributes
  anew, so the element becomes the file's own. The record is the save's own: it is rebuilt by every save from what
  the folder holds (an entry whose element is gone is dropped), never a change a plan hands in. A copy never
  carries the attribute into another file (`copy.js` `attributesOf`).
- **No staging, the consolidated metadata the commit.** Chromium's directory handles have no
  `move()`, so new elements go under their final names; a file's `move()` works, over an existing file too
  (measured on the browser's private file system, the interface a local folder's handle has), so every rewritten file and
  every new **document** is written beside its name (`<name>.cellucid-replacing`) and moved there. Documents
  must appear whole: a file is made empty before its bytes are written, and a crash there left an empty `.zattrs`
  that a listing reader read (found by the fault test). Chunks are put directly (no reader opens one before its
  array's document names it).
- **Stages, each journalled first** (`.cellucid-in-place.json`): hide (replaced or removed elements out of the
  consolidated metadata, then their frame's `column-order`, then their documents, then their folders), write
  (chunks, then documents innermost first; the documents are recorded in the journal before the first is written,
  so a recovery knows every document below a path the save added for its own), show (frames' `column-order`, then the consolidated metadata: the
  commit), records (Cellucid's records the folder held already), the journal removed.
- **Records after the commit.** `uns['cellucid']`'s records are values in chunk files, which a reader reads at once:
  no order makes them change with the commit. Written before it, an adding save stopped before its commit would
  leave anndata a different `uns['cellucid']`; written after, the folder before the commit is exactly as read, and
  after it each record is old or new, whole. A record whose documents stay the same (the folder's codecs are ones
  the app writes) has its chunk file moved over; another (an anndata v3 `zstd` record) is hidden and written again
  (absent for that moment). A record the folder never held is a new element, shown with the commit.
- **A frame's `column-order` changes with the consolidated metadata.** A reader of the consolidated metadata reads a
  frame's columns from the frame's entry there, and anndata fails the whole frame on a column it lists that the
  metadata does not hold. So every rewrite of the consolidated metadata (hiding, showing, undoing) sets each touched
  frame's `column-order` in it too (found by the cross-language test: anndata's `KeyError: 'leiden' not found in
  consolidated metadata` after a replacing save stopped in its hide stage; the contract test now asserts it).
- **Removing an element**: its own documents first (no listing reader takes it for a node), then every document
  below it, outermost first (no array is ever read with chunks its document names gone), then its folder. A save
  undone while hiding shows again, as it was, an element none of whose documents were removed yet.
- **Keys in path order.** The merged consolidated metadata is sorted by UTF-16 code unit: strings
  with one prefix are one interval, so zarr-python's grouping by parent holds.
- **Checked before a byte is written.** Every document the save rewrites, and every element it replaces or removes,
  has the size and time of the file the reader read; every path it makes is absent; the changes are checked whole
  (the copy's `requireCopyChanges`); a replace is refused whose presented element is the folder's own (it carries
  the mark), so nothing is ever read from files the save is about to remove. Every path the save makes is checked
  on the disk, a group it makes above an element or a record included. A group the folder holds without listing it
  (written after its metadata was consolidated: anndata does not see it, but the files are the person's) is the
  folder's own: the save is refused, "… is in the folder already, outside what the folder lists: a save into it
  never writes over what the folder holds; a copy can." One that is on disk but was not when the folder was read is
  another tab's save (two tabs on a folder without consolidated metadata read it alike and take the lock in turn;
  the second's reading does not hold the `uns['cellucid']` the first made): the folder changed since it was opened.
  Before this check covered only an element's own path and a record path no made group covered, the second tab
  rewrote the first's `in_place` record (the first's element became the folder's own) and the planned
  `computed` and `history_applied`; a whole save rewrote the person's unlisted `uns/cellucid/.zattrs`; and a
  crashed or failed save's recovery removed that group whole.
- **One save a folder across tabs** (`navigator.locks`, `ifAvailable`): the lock is named by the SHA-256 of every
  file's name, size and time as read. Two tabs that read the folder alike take the same lock; a tab that read it
  otherwise finds it changed. A second save while one runs is refused at once rather than queued (it would find the
  folder changed anyway).
- **A save that stops before it writes says why as a code (2026-12-06)**, beside its words (`in-place.js`
  `stopped`): `folder-save-elsewhere` (another tab holds the folder's lock), `folder-changed` (the folder is not as read),
  `folder-holds-unlisted` (a path the save would make is on disk though the folder does not list it),
  `folder-save-finished` (this save finished an interrupted one), `save-folder-open-again` (it did, and the open
  dataset could not take what that changed, as after a save of its own it cannot take), `folder-changed-since-interrupted` (the folder changed after a save
  was interrupted, so that save is not finished). The reader worker carries the code to the page, and a test tells
  one stop from another by it, never by the sentence.
- **Recovery.** The next save finishes a journalled save first, but only a folder as that save could have left
  it: another program may have written into it since, and the journal's lists are the save's, not the folder's
  now. Before it writes anything the recovery checks what it would write over:
  - each frame's `column-order`, in its attributes and in the consolidated metadata, is as read, hidden, shown, or
    as the undo leaves it;
  - before the commit, the consolidated metadata lists nothing below a path the save added or removed, and an
    element shown again (whole after a stop while hiding) is as the consolidated metadata listed it;
  - each path it removes holds no node document but the save's, as the journal records them (none before the
    journal recorded them);
  - after the commit, every document the save wrote is as it wrote it, and each `uns['cellucid']` record holds the
    bytes the save read (their SHA-256 in the journal) or the bytes it writes.

  Otherwise it writes nothing and leaves the journal: "The folder changed after a save into it was interrupted (…),
  so that save cannot be finished and nothing was written. Save a copy instead, or remove the record of that save
  (.cellucid-in-place.json) to save into the folder as it is now." The card's **Remove the record** does that
  (`removeInterruptedRecord`, under the lock a save takes and the digest of the folder as read): nothing else of the
  folder is touched, and the next save meets no journal and writes into the folder as it is. Removing the file by hand
  works too, but a folder picker hides a name that starts with a dot. Stopped in hide or write, a save is undone (what it added removed,
  what it hid removed; a replaced element cannot come back without its old bytes); stopped in show or records, it
  is finished from the journal (frames, consolidated metadata, records, each written again whole). If that wrote a
  file, or undid what a listed folder showed, the reader takes in what it changed first (`onRecovered`, as for a
  save undone: under the folder's lock, no reopen), and the save stops with "A save into this folder had been
  interrupted; it is finished now, and the dataset shows the folder as it is. Save again to write this one."
  (2026-12-21): the save was planned, and the person asked, on the folder before the finish, which may have made an
  element it writes the folder's or an earlier save's mark another, so it is planned and asked again rather than
  planned again under the lock behind the person's answer. Otherwise it goes on. The journal
  is read with the Zarr JSON reader (a document holding a bare NaN reads back). The checks compare what the
  recovery writes over (a frame's column list, the documents below a path it removes, a record's bytes): without
  them, a save adding an obs column, cut short while writing, then another program dropping an obs column and
  consolidating again, had the recovery write the journal's `column-order` back, naming the dropped column, and
  anndata 0.12 then failed on the folder (`KeyError 'single' not found in consolidated metadata`).
  A failed or cancelled save finishes itself the same way at once. An empty journal (made, never written) is
  removed: the save stopped before it changed anything. A journal this version cannot read is refused, never taken
  for none. The open's reply says `interruptedSave` when a folder holds one.
- **A cancel past the commit is not taken** (2026-12-09). The journal's `show` stage is the save's commit: from it on
  the save checks no signal and finishes (`in-place.js`, `committing`). The reader client forwards the cancel and waits
  for the worker's answer for this one call (`cancelAnswered`), so the page learns what the folder holds, not what the
  button asked; it then follows the folder with no signal and says the save done. The job is one whose work answers a
  cancel (`CancellableJob`'s `answersCancel`): Cancel aborts its signal at once, and the card stays, its Cancel pressed,
  until the work ends it, done or cancelled. A copy's commit is the file's close: a cancel before it discards the file,
  one while it closes is not taken. Told as cancelled while the folder held all of it, a save left the page reading a
  folder it did not know, and the next save was refused because the folder had changed.
- **The app reads a consolidated folder by its consolidated metadata** (`formats/zarr/open.js`): a listed store with consolidated metadata is the tree it describes, as anndata and zarr-python read it, and
  a Zarr v2 node is declared by `.zgroup` or `.zarray`. Before, the app read every listed document the
  consolidated copy did not name, so the commit was anndata's alone, and a `.zattrs` written before its `.zarray`
  made a group of the wrong kind: `uns['cellucid']['computed']` "stored as 'string'", and the folder no longer
  opened after a crash at that operation.

#### The plan's in-place mode, the action, the dialog, the permission

- **One planner, two modes.** The in-place mode is the copy's plan with the owner's rule applied where the
  copy would write over something: an element the folder holds is replaced only when an earlier save into the
  folder wrote it (both marks name the same id: `uns['cellucid']['in_place']` and the element's own
  `cellucid-in-place` attribute, read by `copy-target.js` with the dataset as stored), whatever `overwrite` says;
  every other element it holds is its own and is not applied ("The folder's own … is never replaced"). The rows,
  the record of computed results, the provenance and the changes are the copy's code; no second planner.
- **What only a copy does.** A rename of a column, a relabel or merge of a column's categories, and colors
  over the folder's own `uns['<column>_colors']` are never written into the folder. Each is a `not-applied` row
  whose note begins "A save into the folder never…" and names that a copy does it; the dialog groups those rows in
  one line ("Left to a copy: N"), their words behind a click. Where it lists any, the question into the folder offers
  **Save a copy instead**: the copy is saved inside that click (the browser's save dialog needs it), the folder
  untouched, the save into it ended quietly first. A relabel of a column the save itself writes, or an
  earlier save into the folder wrote, is written (it is Cellucid's element). A column renamed is never applied in
  place, even one Cellucid wrote: a rename in place would be a remove and an add under another id, which the owner's rule
  allows but which the copy's plan does not express as one row; left to a copy.
- **Removal (`remove`, one of `history/model.js` `APPLY_ROW_STATUSES`).** An element an earlier save into the folder wrote of a computed
  result is removed when no result of the step holds its key and a step on the path from the history's opening to
  the saved step mounted that result (`mountedOnPath`: the results of every `computed` value on the path). A fresh
  opening's history never mounted it, so a later visit removes nothing it did not see. Columns (fields,
  highlights) are never removed: a deleted field is recorded, not applied, as in the copy. The `follows` rule's
  removal is the other `remove`, planned by every writer alike (the apply plan's rules above).
- **The record of computed results** drops, in place only, the keys of elements an earlier save wrote that the
  folder no longer holds (a replacing save stopped once it had hidden them: `copy-target.js` answers such an entry
  without an element). A copy keeps the record as it reads it, as the packages do (the golden's expectations stand).
- **Ids.** A computed element is marked with its result's id (what `uns['cellucid']['computed']` names it by, so a
  removal can find its result; the code of its values is in that record, not in the mark); a user field's column `field:<source>:<id>`, a highlight group's
  `highlight:<page id>:<group id>`, a gene set's column `gene-set:<name>`, an `uns` value `uns:<key>`. A replaced
  element is written under its new id and replaces the id both marks name now.
- **Letter case.** In place, a column or `uns` key held in another letter case is the same file on a folder of a
  file system that folds case: not applied (the copy, a ZIP, keeps its behaviour).
- **The copy drops `in_place`.** A copy is another file; the record of what saves into one folder wrote stays with
  that folder (`changes.cellucid.in_place = null` wherever the source holds it). The packages' applies drop it from
  the object they write (Python `_apply.py` `_write`, R `session-apply.R`), and only when they write.
- **Where it is offered (`folderOffer`).** All of: the browser writes into a folder of this computer (the pickers,
  a top frame, IndexedDB, and `FileSystemFileHandle.prototype.move`, which the save's commit needs), the
  dataset's store is a format whose container is Zarr opened as a folder (`input-formats.js`, the adapter's
  `openedStore()`), and the page holds that folder's handle: the one this opening read
  (`LocalUserDirDataSource.getOpenedHandle`), never the handle kept for the dataset's id. The kept record is one per
  id and the last opening wins, and every copy of a prepared dataset shares `uns['cellucid']['id']`: a second tab
  opening an unzip, a Finder duplicate or a `cp -p` of the folder would replace it, and the first tab's save would
  ask about, and write into, the copy (the size-and-time check cannot tell a copy with its times kept). The kept
  handle is the reopen card's only. Else the dialog
  disables the choice with one line: the browser; a file, a link or a served store; a folder without its handle.
  `in_place: true` where it is not offered is refused with the same line.
- **The questions.** The Save dialog asks where (one short line a choice: "Needs Chrome or Edge.", "Only a Zarr
  folder opened from this computer.", "Open the folder with Open data › Open… first."; the (i) on what a save into the folder
  writes and why only Chrome and Edge can; the dialog as wide as its longest line, so nothing wraps); the folder's question lists what the save adds, replaces, removes,
  leaves to a copy and leaves out, one line a group, the names behind a click (`<details>`), before anything is
  written. Both are the app's native modal dialogs, the same in every engine. The person's Save, then "Save into
  the folder", are the clicks the browser's dialogs that follow need (the save dialog's `showSaveFilePicker`;
  `requestPermission` read-write).
- **The write permission** (`local-file-handles.js` `writePermission`): `queryPermission({mode: 'readwrite'})`,
  then, when not granted, `requestPermission` inside the click that said yes; refused (or asked outside a click),
  the save stops before a byte is written: "The browser did not allow writing to <folder>." An agent's save asks
  the permission card first (kind `writes-dataset`), whose Allow is the click the browser needs where the card is
  in the page; through a connector in another app there is no click in the page, so the browser's leave must have
  been given already (an earlier save in this session), else the same sentence.
- **`writes-dataset`, a permission kind of its own.** Allowing files to be written never allows the person's data
  to be written into. It is asked by the implementation (`ctx.confirmDatasetWrite(detail)`, as `unseen-link` and
  `replaces-unkept` are), because an action has one `confirm` and the catalog requires each `confirm` kind to be
  some action's: `history.anndata.save` keeps `confirm: 'writes-file'` and asks at its handler
  (`confirmAt: 'handler'`), `writes-file` for a copy, `writes-dataset` with the save's groups in one sentence for
  the folder. Default Ask in every preset that runs anything.
- **The kept handle.** After a save the folder holds other files, so the handle kept for the dataset would be
  found "changed since" at the next reopen and forgotten. It is kept again from the folder as it now is
  (`keepWrittenFolder`: the folder listed as a reopen lists it), and the save waits for it before it says "Saved": a
  reload once "Saved" shows finds the folder kept (`history-anndata-copy-save` holds the order; found by lane B's
  acceptance walk, where the handle was first kept in the background and a reload in that window lost the folder).

- **After the save the page follows the file** (the reader's adoption, below, runs inside the save's request): the adapter reads
  `uns['cellucid']` again (`getFileMetadata()`: the results the file now holds), then the computed data is told
  (`computed-data.js` `fileChanged(result.mount)`), before the kept handle is remade. No other holder in the page
  reads the folder's files again: `AnnDataFileSource` keeps its source only to name the dataset and release remote
  accesses; a reread of other cells and a reopen after suspending go through the client, which follows the save.
- **A key an earlier save wrote is free to a run.** `storedKeys` (`reader/compute-reads.js`), what a computed key
  may never take, leaves out an element both marks name: the key chooser (`keys.js` `decideKeys`) then takes the
  usual key (`leiden`, not `leiden_2`), the result mounts over the folder's element (the mount allows it where both
  marks name it, or where Cellucid's record of computed results does, as a copy leaves it,
  {doc}`09_mounted_view_and_reads`), and the next save into the folder replaces it. Once another program rewrites the
  element (its mark gone), it is the file's own again and the key is taken.

#### After the save: the reader adopts the folder

- **Adopt in the worker, inside the save's request.** The save removes and rewrites files the store reads through
  `File`s taken at open (Chromium refuses a read of a changed file); taking the changes before anything else reads
  closes that window, and the request's signal does not stop it (the folder holds the save whatever the page does).
  A failure there says the save is done and the folder is to be opened again.
- **Re-read, not reopen.** A reopen reads the obs index and every frame's structure again and re-plans the cells.
  Nothing structural changes in a save (no cell, index or matrix), so the open cells, their order, every gene index
  and every decoded chunk of an unchanged array stay.
- **New nodes under new cache names; old nodes refuse changed files.** A replaced element sits at the same path, and
  every cache of the store is keyed by path; a node made again names its pieces anew, and an old node can never take
  the new files for its own (it refuses, loudly). Cheaper and surer than evicting by prefix from three caches and the
  reads in flight.
- **A failure past the commit resolves the save.** From the commit on, every way forward finishes the save (a cancel
  there is not taken); once the recovery finished it, the folder holds the save whole, and failing would leave the
  reader and the page on a folder that holds what they were told was not saved.
- **What an undone save changed goes to the reader with the failure, not after it.** The save holds the folder's lock
  while it hands the changes over, so no other save plans against the folder between the undoing and the reader
  taking it in; the reader takes it as it takes a save (`adoptSaved`), one path for both.
- **A save undone answers its failure with what its undoing changed** (2026-12-12), a field the error wire keeps
  (`folderChanges`), read on the failure or the one it explains (`folderChangesOf`). The page and the client heard
  only the failure: an element the undoing removed stayed listed until the dataset was read again, and the client's
  copy of the folder's files was the folder as opened. Not chosen: an event before the reply (the adapter and the
  save's job need it with the failure, so a second channel would be joined to the failure anyway).
- **A gene index the folder can no longer name is forgotten at the refile.** It was filed under a group of the
  folder as it was; the folder's identity changed, so no opening finds it, and kept it would hold its bytes until the
  person cleared it in the Stored dialog.
- **Refile, not move.** The open dataset reads its kept results through their files; moving OPFS files under those
  reads would break them. A result is found by what it is filed under (`[address, fileKey, 'computed', id]`) and read
  at its record's path, so its bytes stay; new results go to the store's own folder.
- **"Held whole" in the worker.** The worker has both what a result holds (the store's record) and what the file holds
  (`uns['cellucid']['computed']`); the page has neither without new wiring.
- **A result over a saved element is a replacement, in the reader's difference.** Only the reader knows that a stored
  element was under the key; the page and the adapter re-read a field only for a key named replaced (an added key
  they already list stays as read). A result presented there was named added, and its leaving removed, so after a
  save, refining `leiden_R` again left the page with the folder's categories, and undoing it dropped the field the
  folder holds. Every slot follows the same difference (a layout's coordinates, a graph's edges and a gene column are
  let go and read again alike).

#### The columns Cellucid wrote, listed beside a launch's columns

A launch chooses among the file's columns; it never hides the person's work. Before, a file whose launch
named columns (Pancreas does) showed only those and the computed columns mounted in this tab: every column a copy,
an apply (Python or R) or a save into the folder wrote was in the file and the reader, but not in the field lists.
After a save into the folder the computed columns left the mount (they are the file's own now) and vanished from the
lists in the same tab too.

- *Read only when asked.* Opening reads `computed` and `in_place` already; `history_applied` (as large as the
  sessions an apply kept with `keep_session`) and `pulled` stay unread at opening. The adapter asks the reader for
  the written columns (`writtenObsKeys`, worker-side, so a large record never crosses to the page and is parsed off
  the main thread) only where a launch names `obsKeys`; every column is shown otherwise and nothing is read. After a
  save into the folder the adapter asks again, before the page takes the save's mount.
- *Never refuses.* A record this viewer cannot read names nothing (`recordEntries`, now the one parser of
  Cellucid's JSON-text records: `computed` at opening and `in_place` in the save use it too).
- *One key parser.* `anndata/cellucid-records.js` `elementOfKey` reads `slot/key` and `<modality>:slot/key` (the form
  `elementKey`/`inPlaceKey` write), for the save, the opening and the `.rds` reader alike.
- *A named column the file lacks* is met at the opening only (`_requireNamedObsKeys`): a caller's list refuses it, with
  the columns the file has; the file's own list gives way, and every column is listed (`_named`). Before, that check was skipped whenever something was mounted; after a mount or an in-place save a
  named column the file no longer holds is simply not listed, never a failure in the middle of a save.
- *Order.* The named columns in their order, then the written and mounted ones in the file's order; a mount keeps its
  own order (`fieldsInMountOrder`).

**Siblings checked.** No other launch default hides an element: `embedding1d/2d/3d`, `knn`, `latentKey`,
`vectorFieldDefault`, `expression`, `geneIdColumn` choose a default and leave every element listed; there is no
`varKeys`. The obsm column fields are listed by the reader's own rule (`obsmColumnFields`), not by the launch.
Found and left for the three writers: a copy or an apply that **renames** a column leaves
`uns['cellucid']` naming the old one (`defaults.obsKeys`: the written file lists every column; `totalCounts.field`,
`outlierQuantiles.fields`: their records are lost). The fix is in the three writers.

### Measurements that justify it

#### The store writer: Zarr v2 or v3, and a folder's writer

- Zarr v2 unchanged: the base commit's code and this tree's copy every AnnData, MuData, Loom and 10x file under
  `tests/fixtures` (and Pancreas's folder) to a `.zarr.zip`, each tree opening its own source: 67 of 67 archives
  identical byte for byte; the 14 inputs either tree refuses are refused by both with the same words.
- What others read: an AnnData written through the element layer into folders in v2 and v3, consolidated and not
  (70,000 cells; X, obs of seven kinds, var, obsm, obsp, uns with text, numbers, nested dicts, a record array, null,
  noise): anndata 0.12.19 `read_zarr` every value equal in all four; zarr-python 3.1.4 opens and reads every array
  (32) consolidated and listed; the app's reader (a picked folder) every value equal in all four.
- Speed (one thread, Node, three Suo-sized elements: 561,947-cell categorical, 561,947 × 2 float32, a
  15-neighbour CSR graph, 74.7 MB raw; median of 5; load 19–23, so not a budget): v2 2.68 s → 34.63 MB, v3 2.97 s →
  34.55 MB. The Blosc frame costs about 11% over shuffle-and-zlib on the graph; the bytes are the same within 0.2%.
  The encoding stays the cost (the disk takes under 0.2 s), so the in-place save encodes on the decode workers
  (`pool-encoder.js`, which encodes v3's codecs as v2's).

#### The save into a Zarr folder: its protocol

For a reader of the consolidated metadata (anndata, zarr-python, the app): an adding save stopped at any operation
before its commit leaves the folder as it was read; after the commit every new element whole and each record old
or new, whole; a replacing save leaves each element whole as before, whole as after, or absent; the folder's own
elements are never touched. A folder without consolidated metadata has no commit: a listing reader sees each node
as its documents land, every array whole (a multi-file element can be partly added or removed for that reader;
no browser API makes several files one). The next save finishes every stop.

Proved by `tests/anndata-in-place-crashes-<k>-of-3.test.mjs` (`anndata-in-place-crashes.mjs`): a crash injected at every disk operation in turn (an entry
made, a stream opened, written, closed, aborted, a move, each entry removed), on anndata 0.12's Zarr v2 and v3
folders consolidated and not and a Cellucid-ready store (adding saves of about 150 operations), and on v2, v3 and
a listed v3 folder (replacing and removing saves of about 145): read after each stop by the consolidated metadata
alone and by the app's own opening, then saved again until done, the result equal to a save never stopped. And by
`tests/anndata-round-trip-cross-language-folders-<k>-of-3.test.mjs`, beside the round-trip matrix ({ref}`compute-record-round-trip`):
anndata, zarr-python (consolidated and listed), scanpy, mudata
and cellucid-r read every folder left, whole and stopped at every operation.

The save of the same three Suo-sized elements (a 100-category obs column, a 561,947 × 2 float32 obsm, a
15-neighbour obsp; 118 files, 516 disk operations) into an APFS clone of Suo's folder, in Node, chunks encoded in
one thread: median 1.72 s (1.08 to 2.56 s over five runs, load 8.2–24.1, free memory never under 64%). Not a
budget: the page's row is the scale rows' ({ref}`compute-record-workflow-refine`). The prototype measured 3.0 s for the same at load 6–10.

#### The plan's in-place mode, the action, the dialog, the permission

Nothing set a budget here (the Suo row of writing in place is a scale row, {ref}`compute-record-workflow-refine`). The planner's in-place mode costs what the
copy's plan costs plus one read of the `computed` values on the path (hashes already loaded by the history pool).

#### After the save: the reader adopts the folder

After a save of the three Suo-sized elements (a 100-category obs column, a 561,947 × 2 float32 obsm, a 15-neighbour obsp;
118 files written, the folder 6,322 files) into an APFS clone of Suo's folder, in Node, three runs at a one-minute load
of 18.7–28.6: the store's metadata read again and presented again 7–8 ms (median 8), the reader's adoption 5–10 ms
(median 7), the refile of three computed results 28–77 ms (median 41). The save itself took 1.7–2.6 s. Taking a save
costs a few hundredths of the save; no budget is set from it (the page's row is a scale row, {ref}`compute-record-workflow-refine`).

#### The columns Cellucid wrote, listed beside a launch's columns

Nothing timed: the read is one `uns` record, only for a launch naming `obsKeys`.

### Tried and reverted

#### The plan's in-place mode, the action, the dialog, the permission

- `writes-dataset` in `ACTION_CONFIRMS` with `ctx.confirm(detail, kind)`: the catalog contract requires every
  `ACTION_CONFIRMS` kind to be an action's `confirm`; a second definition key or a list-valued `confirm` would have
  changed the catalog JSON every package reads.
- A parser of `slot/key` names in `element-slots.js`: it moved the kept stores' code fingerprints (every browser
  would convert its kept stores again). `copy-target.js` instead names each element it lists forward, as
  `elementKey` writes names, and answers an `in_place` entry with its element or none.

#### After the save: the reader adopts the folder

- Clearing every decoded chunk on a replacing save: simple, but loses the caches of unchanged arrays, which the
  adoption is to keep.
- Evicting the store's caches by path prefix: the reads in flight share work by the same keys, and a new node could
  join an old read's decode; distinct cache names remove the class.

### Known limits and open items

#### The store writer: Zarr v2 or v3, and a folder's writer

- The folder writer needs a file's `move()` for `replace`, over an existing file (`.zmetadata`, the journal, every
  rewritten document). It is measured in Chromium on the private file system, through the interface a local
  folder's handle has; on a real local folder it is the owner's check (a save into the folder, then a second that
  replaces what the first wrote), as automation cannot grant a real folder's read-write permission. Where `move()`
  is missing the call says the browser cannot (the in-place save is offered only where it can).
- A record array with a subarray field cannot be written in Zarr v3 (no data type holds it).

#### The save into a Zarr folder: its protocol

- A listed folder (no consolidated metadata) has no single commit (above).
- A crash leaves Chromium's swap file (`<name>.crswap`) where it was writing; no reader takes it for a node, and
  the save does not remove a browser's own file.
- A replace needs the result presented in place of the folder's element, which the mount allows only over an element
  Cellucid wrote (both marks, or its record of computed results; below); a replace whose presentation is the folder's own is refused, never written.
- A recovery refused leaves the journal until the person removes it: the failure card's **Remove the record**, or by
  hand.
- The permission step and a real local folder are the page's and the owner's check: automation cannot grant read-write access to a real folder, so the specs run on the private file system through the same interface.

#### The plan's in-place mode, the action, the dialog, the permission

- An agent through a connector cannot be given the browser's write permission from its own app: a person's save
  into the folder (or one earlier in the session) gives it.
- A rename of a column Cellucid itself wrote into the folder is left to a copy.
- The check on a real folder with read-write permission in Chrome is the owner's (automation cannot grant it).

#### The columns Cellucid wrote, listed beside a launch's columns

`prepare()`/`cellucid_prepare()` write a new file without the packages' records: a column an
apply wrote, prepared again with `obs_keys` that do not name it, is the new file's own column and stays out, as
`obs_keys` says.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The store writer | `formats/zarr/writer.js` (`ZarrStoreWriter`, `STORE_FORMATS`), `formats/zarr/format-v3.js`, `formats/zarr/stores/folder-writer.js` | `zarr-writer-v3-contract`, `zarr-format-codecs` |
| The save's protocol | `data/anndata/write/in-place.js` (`writeInPlace`, `recover`), `write/copy.js` (`IN_PLACE_ATTRIBUTE`), `write/ready-writer.js`, `formats/zarr/open.js` | `anndata-in-place-contract`, `anndata-in-place-crashes-<k>-of-3`, `anndata-round-trip-in-place`, `anndata-round-trip-cross-language-folders-<k>-of-3`, `zarr-folder-reads` |
| The plan, the dialog, the permission | `app/history/exports/anndata-copy.js` (`planAnnDataCopy({inPlace})`), `app/history/anndata-copy-save.js` (`folderOffer`), `app/ui/modules/state/save-anndata-dialog.js`, `app/library/local-file-handles.js` (`writePermission`, `keepWrittenFolder`), `app/agent/presence/permissions.js` (`writes-dataset`) | `history-anndata-copy`, `history-anndata-copy-save`, `local-folder`; browser `anndata-in-place.spec` |
| After the save | `data/anndata-reader-worker.js` (`adoptSaved`), `data/anndata/open.js` (`refreshFolderStore`), the reader's `adoptFolderChanges`, `transcode/space.js` (`refileKept`), `data/kept/computed-store.js` (`refile`), `app/compute/computed-data.js` (`fileChanged`) | `anndata-reader-folder-changes`, `open-cells-folder-reuse`; browser `open-cells-in-place.spec` |
| The columns Cellucid wrote | `data/anndata-cellucid-metadata.js` (`writtenObsKeys`), `data/anndata/cellucid-records.js` (`recordEntries`, `elementOfKey`), `base-anndata-adapter.js` (`_shownObsKeys`) | the round-trip matrix's drivers (`tests/helpers/anndata-round-trip.mjs`: an apply's or a save's columns listed beside a launch's) |
