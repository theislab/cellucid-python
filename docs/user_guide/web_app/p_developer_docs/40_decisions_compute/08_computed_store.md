# Decision record: Compute, the computed store and the history's arrays in storage

## At a glance

- **What it is.** What a computation makes is kept in this browser as one small AnnData-shaped Zarr store a result,
  named by the SHA-256 of its recipe, so a result is computed once and read like stored data from then on. The same
  page covers the history's arrays (the value pool, kept by digest in memory or moved to IndexedDB) and the pushes
  (`embedding.push`, `graph.push`), which are computed results of the method `pushed`.
- **Where it lives.** `data/kept/computed-format.js`, `computed-store.js` (the reader worker is the one writer),
  `computed-results.js`, `catalog.js`, `room.js`; `app/compute/refs.js`; `app/history/value-pool.js`;
  `app/compute/pushes.js`. Python's and R's sides of the pushes are in the Where table.
- **What binds it.** One file a result in the origin-private file system, and a result under 1 MiB is kept with
  its entries. Arrays start on 16 KiB pages, and the checksum a read is checked against is the one the digest is
  made of. The history's arrays go to the saved states' own store, dropped from memory only after their write
  commits.
- **Numbers now.** WebKit writes 197 MB/s from a shared view against 4,364 MB/s from a worker's own buffer, and
  charges a 64 KiB file 1 MiB of its estimate. `embedding_push` is 1,228 characters and `graph_push` 1,611.
- **Related.** How a result is presented once kept: {doc}`09_mounted_view_and_reads`. The catalog of every kept
  kind: {doc}`../23_decisions_partial_reading`.

(compute-record-store)=
## The computed store

### What it does now

What a computation makes is kept in this browser, so a result is computed
once and read like stored data from then on. A **result** is one run of one
method. It is a small AnnData-shaped Zarr store (version 2, uncompressed):
each element the run made sits under the path it has in an AnnData
(`obs/leiden`, `obsm/X_umap`, `obsp/connectivities`, `uns/neighbors`; a
modality's own `var` and `varm` under `mod/<name>/`), encoded as anndata
encodes it. An array of one value per cell holds the cells of the result's
scope in ascending original position. A layer made of another matrix is kept as
what it is made of, never as its values ({ref}`compute-record-ambient-corrected`).

Where its bytes are:

| What | Where |
| --- | --- |
| Zarr documents, and arrays of up to 64 KiB | the result's `entries`, beside its record in the catalog of kept data (IndexedDB `cellucid-kept`) |
| every other array | one file a result, `cellucid-computed/<dataset>/<name>.bin` in the origin-private file system, each array starting on a 16 KiB page |
| a result whose arrays come to less than 1 MiB | no file: its bytes are kept with its entries |
| a result the browser has no room for (its record says `noRoom`, and its run's card says so), and every result of a window without storage | memory, for as long as the dataset is open in the tab |
| a result made while the storage gives no answer (its record says `waits`) | memory, then as above as soon as the storage answers |

No run waits for a storage that gives no answer ({doc}`../23_decisions_partial_reading`).
What it made then waits in memory and is written, byte for byte as it was laid
out, once the storage answers (`computed-store.js` `keep`); that question is
asked outside the budget, for nobody waits for it. A run that ends when the
storage answers again ends with its result kept. The reader worker tells the page with
`computed-settled` (`computed-data.js` `waiting`). Until then the result's row
reads *this visit only*, and leaving the page or replacing the dataset asks
first (`app/unkept-work-guard.js`). Only these two are told
(`onLastingChange`): the result and its values are as they were, so nothing
that reads or draws them (`subscribe`) has anything to do again. One there turns out to be no room for stays,
and says `noRoom`; a dataset without a version has no later visit, so nothing
of it waits.

A result an earlier visit kept that is looked for during such a silence is not
found, and `record` says `undefined`, not null
({doc}`../23_decisions_partial_reading`, "No answer is not 'not here'"). The
store tells whoever opened it once the storage answers (`onAnswered`, the
worker's `computed-answered`), and the page mounts what the state shown names
again where one it had not found is kept there (`computed-data.js` `onAnswered`):
nothing is made. What this store holds
already, in memory or open, it knows without asking (`inHand`). A session being
saved, and a run that reads a replaced result, ask as a person's press does, and
fail with the reason where there is still no answer.

A read's `[cellucid:read]` line says whether a computed result came
from the browser's storage or from the tab's memory.

`<dataset>` is the digest of the file with its version (and its address's);
a file whose version cannot be told gets a folder of the opening's own,
which goes when the dataset closes or its tab dies. A result's **id** is the
SHA-256 of its recipe (what was asked), and its **code** names every method
behind its values with the version that ran (below). Its values are kept by
the two (`<name>` is the SHA-256 of them), so asking for the same computation
again finds the result while the methods are the same.

The reader worker of the open dataset is the one writer
(`data/kept/computed-store.js`): `computedClaim(id, code)` answers the record
of the values kept or a write to store them with; `computedPut` stores one
element from arrays in hand or handed over by a kernel run (as they arrive
over a port from the gang's first member, a piece at a time, on both
transports);
`computedFinish` writes the record last. `put` writes an element at its
`elementPath` (`raw/var/<key>` for raw's genes, `mod/<name>/…` for a
modality's) in its slot's form, and `read(id, element)` finds it by the same
path and reads it by the same form (`slotOf(slot).form`); the store's round-trip
contract holds an element of every slot of `ELEMENT_SLOTS` (it compares the
slots it writes with the table, so a slot added there must be added to it), each
read back as it was given and stored again with the same digest. A second tab
that asks for a result being written waits and is answered the first one's
record. Reading goes
through the page checksums: a page that does not match forgets the result,
which is then made again.

Each element has a **digest**: of its arrays' data types, shapes and the
CRC-32 of each 16 KiB page, with its literals (categories, a shape, the JSON
of an `uns` value). It is taken as the bytes pass and is the same however the
array arrived and wherever it is kept.

A record says two things of the code behind it. `format`, the fingerprint of
how a result is laid out: one laid out by other code is never read, and is
made again from its recipe. And `code`, the code behind its **values**
(`data/kept/result-code.js`): each method behind them with the fingerprint of
its kernel, its own and those of every computed result it read, sorted, as one
text (`leiden:4f… neighbors:91…`; empty for an array a notebook pushed). A
fingerprint covers what decides the numbers and no word: a sentence, a title or a
comment changed moves none.

(compute-record-code-covers)=
#### What a method's fingerprint covers

`scripts/kept-code-fingerprints.mjs` follows the imports of a method's entries,
and derives the entries from what the method reads (`RUN_ORDER`, `GENE_LISTS`,
`libraryParser`, `LIBRARY_GENES` and `SUMMARY_MEDIANS` there, a row each):

| A method that | is covered with |
| --- | --- |
| has a kernel | the kernel's module, the programs it runs, and the WebAssembly binaries when one of them calls them |
| reads a field of the cells, or is sized by one | what reads the page's values of the cells and lays them out in a run's order (`obs-read.js`, `run-order.js`, `cell-identity.js`) |
| reads a list or a family of genes | what finds a name among the dataset's genes (`gene-sets.js`, and what reads a typed list) |
| reads a file of the library | the parser of the library's form of it and what finds its genes, through the tables of gene names and of orthologs (`gene-match.js`, `gene-tables.js`, `gene-names.js`) |
| takes a median into its summary | what takes it (`finite-median.js`) |

An analysis has a kind of its own as a method has (`compute:markers`,
`ANALYSIS_RUNS`): the tests, sums and corrections of a run, and which cells,
groups and gene values it is handed ({ref}`compute-record-analysis-code`).

What hands a run its input (`RUN_INPUTS`: `resolve.js`, `run.js`, an analysis's
form, the data layer) plans, says and draws as well, so its own lines are in no
fingerprint; what it imports that decides a value is in a module of its own.
`kept-code-fingerprints-contract` follows every import those modules make and
names one that is in no fingerprint, hands no input on itself, and is not listed
with the reason it decides none (`HANDS_NO_VALUE`: it names what is read, moves
bytes, says when work runs, refuses, or says and draws).

What stays outside: the reader, which takes a file's values out at the rows and
genes asked for; the lines of the modules that hand a run its input; and the
choice of which field, matrix, cells and genes a run reads, which its recipe or
its options say.

(compute-record-result-code)=
#### Values of another version

A mend of a method changes its values and not its recipes, so the same id has
other values. A result is therefore named by its id **and** its code wherever
it is held: the store's record, a state's value (`MountedResult.code`), a
session's `computed`, a saved AnnData's `uns['cellucid']['computed']`. Every
place compares the two texts, and nothing else. A comparison of two states leaves
the code out (Verify, a delete's look: `canonicalComputed`): it compares the
values themselves.

- **A run** asks for the values of today's code: the code of the plan's method
  with that of what it reads (`resolve.js` `codeOf`). Values of other code
  answer nothing, in the store, in a session or in a file: the result is made
  again, after what it read.
- **A state** shows the values it was made with. The mount asks for its code,
  then for what is kept of the result (today's code first, then the newest).
  Nothing is computed by an opening, a move or a load.
- **What is shown** says what it is. A result whose code names a method that is
  another version now is `out-of-date`, with one reason: which methods, and what
  to do (*Run again makes it with this one*, or which result to run again
  first). It is not removed or hidden: a session may be read on a machine that
  cannot compute it, and what a figure was drawn from stays to be seen.
- **An input named** is read as it is. What is made from it carries its code and
  says the same; an input left to Automatic is made again first.
- **Each code beside the other.** The values of one result by two codes are two
  kept results, so an undo after Run again finds the earlier ones, and
  Session › Stored › Manage says which was *made by another version of Cellucid*.

A record's **cost** (`cost.ms`, what the room weighs a result by when it must
remove one) is what making the result again would cost: for a method that reads
the expression matrix, its price in the run's own chain with nothing the kept
parts hold now, from the rates the run just measured (`made.remakeMs`), so a
PCA that read its file's kept parts is weighed by the download a remake needs
once they are gone ({ref}`compute-record-pass`); for every other method, what
the run took. A record's arrays keep the dtype they were made in when read back
(no 64-bit integer array can be an element; the read converts none).

Results are kept **by reference** (`computedRefer(holder, ids)`). The tab
refers to every result a step of the open history names, a saved state to
the results it names; what nothing refers to is the first to go when room
is needed, and is removed when a page idles. The saved state is told of a result after the write
of its step, since it must be listed first; in that moment only the tab names it.
Leaving the page then asks first, and replacing the dataset waits until it is
told (`dataset-history.js` `resultsUnnamed`, `whenResultsNamed`; no longer than
a storage may be silent). Session › Stored › Manage lists
a dataset's computed data as one row, with its results behind *Results*.

**The cells of a scope** (the cells a result was computed on, as ascending
original positions, named by their digest, held as an encoded cell set) are
kept exactly as long as something names the scope. In the catalog: beside
the first result computed on it, or beside the reference of a holder that
names it, so a result that is named and not made (one of a session opened
as recipes) still has its cells after a reload; the transaction that removes
the last record or reference that names a scope removes the scope. In the
store's memory (counted in the working set as `computed scopes`): only what
the catalog does not hold and something still needs: a scope told for work
that has not ended, one a result kept in memory is computed on, or, where
nothing lasts, one the open history names. A told scope is settled by its
result being written, by a holder naming it, or by `releaseScopes` (the work
ended with no result). `scope(digest)` answers either place.
`computedRecord(id)` answers whether a result is kept, with
no claim (a price asks it): its record, null, or `undefined` for no answer.

(compute-record-analysis-code)=
#### An analysis's result says its code too

A saved result of Marker genes, Differential expression, Enrichment, Dot plot,
Gene signature, Composition or Correlation holds the same text in its provenance
(`provenance.code`), in a session, in the history and in the record a saved
AnnData keeps of it (`uns['cellucid']['analyses']`), with the arrays computed in
the browser that it read, each by its name and digest (`provenance.arrays`). The
code is that of the analysis, that of every computed result it read (the clusters
its groups are, the scores a signature compares) and, for Enrichment, that of the
result it tests. The rule and the words are the ones above (`other-version.js`
`otherVersionOf`), and one more thing is told apart:

- **The page changed** (its cells, pages, fields, settings, or the clusters under
  a name it read): the result is of other data than what is shown. It is out of
  date and no file of it is written.
- **Another version made it**: it is of the data shown, by another version's
  code. It is out of date, says which method and what to run again, and its
  files are written, for a person may have no other way to them; the notice says
  the method and the version, and the file does where its format has a place for
  it: a PNG's `Description`, an SVG's `<desc>`, the credit line of an
  Enrichment's CSV, the description of a GMT set. A CSV of a table has none.

Run again computes it by the code of now. A computed result it reads that is
itself another version's is run again first, and the reason names it; Enrichment
runs its source first by itself.

(compute-record-pool)=
#### The history's arrays in storage, and the pushes

**The history's arrays are kept by digest, in memory or in the browser's
storage.** The history's value pool (`app/history/value-pool.js`) keeps
every typed array once, by digest, apart from the values and the step
parameters that name it. What shown state uses (what is shown, the head's
values, a paused draft, work under way, whatever is loaded for a move or a
writer) stays in page memory and is counted in the working set. Of the rest
the pool keeps the share `history` (1/32 of what the working set leaves) and
moves the least recently used to the saved states' own store of arrays in
IndexedDB (`cellucid-history`, `arrays`, with a record of `held` a pool and
an array). An array is dropped from memory only after the transaction that
wrote it has committed. A value with an array out is kept as its shape (each
array named `{"$array": digest}`); comparisons read shapes, a move loads
first. This is needed whether or not anything is computed, and it is what
lets a pushed array's history cost storage, not memory. The record of the
pool itself is in {doc}`../27_decisions_memory_model` (the share, its
measurements) and {doc}`../33_decisions_actions_domains_and_history`.

**A pushed embedding or graph is a computed result.** `embedding.push` and
`graph.push` (beside `field.push` for a column) take the arrays in their
parameters, as a binary frame of the viewer channel carries them or as plain
lists; Python's `viewer.push_embedding()` / `viewer.push_graph()` and R's
`cellucid_push_embedding()` / `cellucid_push_graph()` dispatch them. Each
push is a result of the method `pushed` (`app/compute/methods/index.js`
`PUSHED_METHOD`): its recipe names the digests of the arrays, its key and
the cells its rows are of; its values are stored on its cells' rows in the
dataset's computed store and it lands through `computedData.land`
(`app/compute/pushes.js`). From there it is listed, mapped, shown, saved and
applied by the code that does so for any computed array. The step's
parameters hold the arrays (the pool keeps them); the store's copy is the
first to go under pressure and is made again from the step (`pushes.make`).
The same arrays pushed again are the same result and make no step.

### Decisions and why

Of 2026-11-15 and from the measurements below, where a row gives no date.

| Decision | Why | Weighed against |
| --- | --- | --- |
| 2026-12-23: a write to the catalog that the browser refuses for room is answered as a write to a result's file is: room is made once (`makeRoom`), the write is made again, and refused again the result is held in memory, with a line on its run's card | The intent and the record are in IndexedDB, which a full browser refuses too: the result was lost there, with an error that said nothing | A run refused because its result cannot be kept; a result made room for by what a tab uses (a result can be made again) |
| one file a result, no manifest, no file an array | a result is the unit that is made, referred to and removed; one engine counts every small file as a megabyte | a directory a result with a manifest (four small files a result, and in every walk of what is kept); a file an array |
| a result under 1 MiB has no file | WebKit's storage estimate charges a 64 KiB file 1 MiB, and twenty of them 20 MiB (Measurements); a cluster column of a million cells is 1 MB | a file for every result (twenty small results would count as 20 MiB of the quota) |
| arrays start on a 16 KiB page, and an array's digest is made of its own pages' CRC-32s | the checksum a read is checked against is the checksum the digest is made of: taken once as the bytes pass, at the rate of a checksum, on either transport; SHA-256 over the values would be a second pass (46 MB/s without WebCrypto, and WebCrypto takes no shared view and no stream) | SHA-256 of the values; one digest a result |
| every piece is copied into a buffer of the worker's own before it is written (since 2026-11-18 a piece arrives over a port in an ordinary buffer of its own on both transports, and is written as it is: the reader never holds a computation's arena) | a synchronous access handle accepts a view of shared memory in every engine, but WebKit writes from one at 197 MB/s against 4.4 GB/s from an ordinary buffer (Measurements); one path for every engine and both transports | writing straight from the arena region where an engine is fast at it (two paths) |
| a categorical's codes are narrowed to anndata's width as they pass | a kernel labels in 32 bits; a million cells in 8 clusters are 1 MB kept, not 4, and the element is what anndata would write | storing the kernel's width |
| a write the browser refuses twice keeps the result in memory | the computation is done and the person waits for it: losing it to a full disk would run it again for the same refusal | failing the run; a size refused before the write (an estimate is not a limit) |
| a result made while the storage gives no answer is written once it does (2026-12-24) | on a slow disk an opening can use up the time a person waits for the storage, and the first result, often a neighbor graph, was then in memory for good, unsaid: a reload lost it, and a saved AnnData left it out | letting the run wait for the storage (the budget is there so that nothing does); only saying it (each such reload would compute the result again) |
| the page asks before it is left, and another dataset waits, while only the tab names a kept result (2026-12-24) | the step was kept and its result was nobody's: the next page to idle removed it. Seen by holding the list of saved states back: left or replaced then, the result was gone in every round | telling the saved state before its first write (a tab that dies in between leaves a holder nothing ever removes); keeping what a closed tab named (nothing would ever go) |
| a result of a file without a version belongs to the opening | nothing tells a later opening that the bytes are the same; a result of other bytes must never be shown | keeping them under the address (wrong values after the file changed) |
| the method's kernel has a fingerprint of its own | a fix to one kernel makes that method's results again, with what was made from them, and no other's; the layout's fingerprint covers only what decides a kept result's bytes and names | one fingerprint for all computed data (every kernel change would empty every result) |
| values are named by the result's id and the code of every method behind them (2026-12-22) | a mend of ComBat left the graph, the UMAP and the clusters made from the wrong values with a valid stamp of their own; and a session or a saved AnnData, which said no code, gave earlier values back as today's when a person ran the method again. One text made of the texts of what was read stays true wherever values travel, and is compared once | the code in the recipe, so in the id (every step of a history would name another result after a mend, a golden would change with a kernel, and a notebook's recipe names no code of ours); a list of a result's inputs with a fingerprint each, compared one by one (the inputs may not be there to ask); a version number raised by hand |
| values of other code are shown and said, never removed or made again on opening (2026-12-22) | a person may have no way to make them: the matrix is too large for the machine, the reference is not there, or the session is somebody else's | hiding them (a saved figure without its layout); making them again on a load (hours, unasked) |
| a method's fingerprint follows its kernel module and the programs it runs, never the engine (`numerics/engine/`), the pool (`app/worker-pool/`) or the description of a program (`numerics/program.js`) | those decide when and where work runs; a change to scheduling must not make every result again | covering everything a kernel imports |
| what turns the page's cells, groups and genes and a library file into what a run reads is in the fingerprint, in modules that hold no sentence and download nothing; a contract test follows every import of what hands a run its input (2026-12-22) | the worst wrong numbers were in no kernel: a field's codes handed over in the page's order (condition enrichment, batch mixing), and a human gene read as the wrong mouse one. Mended, neither marked a result out of date. A list of modules kept by hand is as good as the memory of who adds one | the whole of `resolve.js`, `library-inputs.js` or an analysis's form (a word changed would make every result out of date); a longer list with no test |
| an analysis's result says its code, by the same text, rule and words as a computed result (2026-12-22) | its statistics are mended as a kernel is, and it reads computed results that are; a session showed the older numbers as current | a second mechanism for the analyses; a number raised by hand; leaving them out until a later session format |
| a result of another version is exported, and its file says so; one the page changed since is not (2026-12-22) | the first is of the data shown and may be all a person has; the second is of other data, and a table without that word would pass for the data shown | refusing both (a published figure's numbers could not be written out); writing both |
| an array over a port is read and filled only under a signal, and the store adds one that ends with the dataset | a sender that is gone (a run stopped, a worker replaced) would leave the store waiting for a piece for ever, holding the result's writing lock | a wait without an end |
| an element that fails part-way stops its result | its bytes are already in the result's file; a result is written whole or not at all | removing the element's bytes from the middle of a file |
| the Stored listing and the place of results are a module the page loads without the writer | the page lists, removes and collects; only the reader worker writes | one module (the page would carry the writer) |
| a scope's cells are the store's, kept exactly as long as something names the scope (2026-11-16): in the catalog while a kept result computed on it, or a holder, names it, removed in the transaction that removes the last of them; in memory only for work that has not ended, for a result kept in memory, or where nothing lasts | the history names a scope by its digest alone, so the cells must outlive a result's mount somewhere, and the store is where a later visit looks anyway. As first built no code deleted a scope's record, and the memory copy of a scope whose run ended without a result had no owner | the reader holding every scope it was told of for as long as the dataset is open (4 bytes a cell for each, also for a run refused or stopped); holding a scope from a run's naming to its mount (the reader cannot tell which claim a scope is for, and a queued run may wait behind other mounts); scopes listed in Stored on their own |
| a run or a push that ends with no result hands its cells back (2026-11-16): the resolver records each telling of a scope, and the run hands them back once no method's action is under way (`run.js` `settleScopes`, on `actions.whenPrepared()`); a count of tellings lets two runs on the same cells end in either order | a scope told for a run that was refused, stopped or superseded stayed in the store's memory for as long as the dataset was open | a scope released by the run that told it, whatever other run still needs it |
| the cells of a result that is named and not made are kept in the catalog beside the reference (2026-11-16): the tab and each saved state say the scopes of the results they name (`catalog.setRefs(holder, ids, {named, cells})`) | a session opened as recipes had its scopes in the store's memory only, so after a reload the autosaved history named a scope nothing held and making the result was refused. The catalog is where the reader worker already looks, it is keyed by the dataset's version and shared by tabs, the sweep runs there, and an unsaved tab's history has no array store | the history's array store |
| a scope a holder names is found whatever file key the holder was told of (2026-12-22): `catalog.scopeNamed(digest)`, asked when this file's key has none; a holder told anew has it written under the new key in the same transaction (`setRefs`) | A host that names no version of a file gives it a new key at every opening, so the cells kept beside a history were never found again, and Continue brought back no result, filter or coloring. The digest says the cells, and what is read is checked against it, so a copy under another key is the same cells | Filing scopes by digest alone: one scope would then be swept by the holders of every dataset, where the sweep reads one file's keys |
| a kept result is not byte for byte what a saved AnnData holds | a result is uncompressed, on its scope's rows, each array at its real width; a copy lays an element out for the file it joins (the file's rows, chunked by role, deflated). The values are the same | one layout for both (a compressed result would be decoded on every read; a result on the file's rows would be mostly missing values for a subset) |
| (2026-11-17) A result's cost is the price of making it again with nothing kept, for a method that reads the matrix | A run that read its file's kept parts was fast because of them; once they are removed, making it again fetches the file. The room ranks a large intermediate by what it costs to have it back | The run's wall time for every method |
| (2026-11-20) the store reads an element by the path and the form it was written by (`elementPath`, `slotOf(slot).form`), and its round trip covers every slot of the table | `read` built its own path from the slot's name (`raw.var/<key>`) and chose the form by a list of slot names, so a computed `raw.var` column was never found, and a share with values and Save AnnData both failed on a raw-mapped dataset with a computed gene selection; a `raw.varm` array was read as an array only by the fall-through | a list of slots in the reader |

#### The history's arrays in storage, and the pushes

All of 2026-11-15.

| Decision | Why | Rules out |
| --- | --- | --- |
| The history's arrays out of memory live in the autosave's `arrays` store in IndexedDB, one array a transaction, kept alive by a Web Lock of a living page | The autosave writes every array there already, so there is no second copy and usually no second write; the array and its holder commit in one transaction, which is what "dropped only after its write is confirmed" needs; a restore reads arrays whole anyway. The origin-private file system measured faster and would have been a second copy and a third store | A third place for arrays; a drop before a commit |
| A push keeps its arrays in the step's parameters and stores a copy in the computed store | One rule serves a pushed column, embedding and graph; the dispatcher records what was dispatched, with no handler that rewrites a record; the history's storage bounds the memory | A third place for pushed arrays; a step that holds only an id whose values can be evicted for good |
| `pushed` is a result's method beside `METHODS`, never in it | Everything derived from `METHODS` (an action, a row, tips, a kept kind, the reference) would be wrong for it; a reader of a result's method asks only its id, title, outputs and recipe labels (`resultMethodOf`) | A kernel-less entry every derivation has to skip |
| A pushed result is made again from the step that pushed it, found by its outcome's `result` | The parameters may be a plain list (an agent's call) with no array in the pool; one path serves both; the recipe's digests still make the same arrays the same result | A lookup by digest that works for typed arrays only |
| A graph is pushed in compressed rows with neighbors as original positions, and passes the one check of a stored graph | "Original position" is how the protocol names a cell; a graph the viewer could not draw or compute from is refused where it enters, in the check's own words | A second check; a graph in scope rows the notebook would have to know |
| A key the file stores, and a key a computation wrote, are refused; a pushed key is replaced | The file is never overwritten; replacing a computed result by a push would silently detach the steps that computed it | A push that changes what `leiden` or `X_umap` means |
| Embeddings of 2 or 3 dimensions only | `STRUCTURES` has no latent structure yet; a pushed latent space comes with the structure a method that writes one adds | A push no structure describes |
| Not a `prepares` action | Storing is milliseconds a megabyte: nothing to run beside the person | A queue entry for a copy |

### Measurements that justify it

Chromium 158, Firefox 159 and WebKit 27.2 (Playwright's builds), macOS, one
machine, a page with cross-origin isolation on a loopback server, a
persistent profile; 2026-11-15.

| What | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| a synchronous access handle written from, and read into, a view of a `SharedArrayBuffer` (8 MiB, and a 4,000-byte view at an offset) | works, bytes the same | works | works |
| writing 8 MiB pieces from a shared view | 1,365 MB/s | 3,602 MB/s | 197 MB/s |
| the same from a buffer of the worker's own | 3,242 MB/s | 3,017 MB/s | 4,364 MB/s |
| what the storage estimate adds for one file of 64 KiB / 256 KiB / 1 MiB / 4 MiB / 16 MiB / 64 MiB | its size + about 160 bytes | its size | 1 MiB / 1 MiB / 2 MiB / 8 MiB / 32 MiB / 64 MiB |
| twenty files of 64 KiB (1.25 MiB of data) | 1.25 MiB | 1.25 MiB | 20 MiB |
| the estimate after everything was removed (87 MiB written) | 0 | 0.47 MiB | unchanged (384 MiB) |
| a page reading one result's `File` while a worker writes another file of the same folder, for 3 s | 5,932 reads, none wrong, no error | 6,567 | 3,961 |

The same small results as values of an IndexedDB store instead (random
bytes, one transaction each):

| What the estimate adds | Chromium | Firefox | WebKit |
| --- | --- | --- | --- |
| twenty values of 64 KiB (1.25 MiB) | 1.26 MiB | 1.53 MiB | 1.25 MiB |
| one value of 1 MiB | 1.00 MiB | 1.01 MiB | 1.00 MiB |
| after the store was cleared (2.25 MiB written) | 0.02 MiB | 1.62 MiB | unchanged (2.25 MiB) |

So: shared views can be written directly but are not (WebKit); small
results are not files but values beside their record (WebKit's megabyte a
file against the bytes themselves in IndexedDB, in every engine); WebKit's
estimate does not fall when files or values are removed (Firefox's falls
late for a database), which is why room is never refused on an
estimate and a refused write is the limit; two tabs may read one result
through `File` while another result is written beside it.

**What a question of whether a result is kept costs** (a price asks it of
every result it plans, `computedRecord(id)`; 2026-11-18, Chromium 158 headless,
Suo opened from a loopback host in a fresh profile, the price of QC metrics
asked five times at once after the opening and five times 12 s later, three
profiles each; load 7 to 8; times are the reader worker's, from the request's
arrival to its answer):

| What | Time |
| --- | --- |
| The store's first question (it files the store: the catalog's database, the storage's root, the dataset's folder and the store's hold on it) | 3.0–5.3 ms, of which filing 2.4–4.5 ms |
| Every later question (one read of the catalog) | 0.3–4.1 ms, median 0.6–0.8 ms |

`computed-store-contract` holds what a question asks of the storage: one
catalog transaction (one read of the path, two when the result is kept), and on
the store's first question only, also the storage's root, the dataset's folder
(two directories) and one lock request, never again.

**The price that waited 0.5 to 1.8 s after an opening is not the store.** A
price on Suo in headless Chromium took 0.5 to 1.8 s once or twice soon after
the opening, against 10 to 20 ms for every other. The worker answered the
store's question in 2 to 5 ms, and its reply waited 0.7 to 1.2 s to be read by
the page, whose main thread was blocked: headless Chromium draws WebGL with
SwiftShader and composites the page in software, so each frame that shows the
WebGL canvas reads it back in the main thread's commit
(`LayerTreeHost::DoUpdateLayers` › `GLES2::ReadPixels` ›
`CommandBufferHelper::Finish`) and waits for the GPU process. A frame of Suo's
561,947 points took 640 to 703 ms there, and the viewer draws twice after an
opening is idle. Any reply that arrives meanwhile is read after the frame (in
one run the reply that waited was the matrix facts', not the store's).

| The same page, Suo, three fresh profiles each | The five prices asked at once after the opening: those over 100 ms | The page's main thread blocked (stretches over 60 ms) |
| --- | --- | --- |
| Headless Chromium as every spec runs (SwiftShader, software compositing) | 517 and 1,105 ms; 1,799 ms; 717 ms | 474 and 1,095 ms; 89 and 1,691 ms; 671 and 1,529 ms |
| The same with `--use-angle=metal` (the Mac's GPU) | none (the slowest 38, 42, 67 ms) | none |

The five asked 12 s later took 10 to 30 ms in both. A person whose browser
draws on a GPU never sees the stall; a browser that draws in software (a
virtual machine, a hosted runner, a computer without GPU acceleration) blocks
the page this way at every redraw of a large dataset.

#### The history's arrays in storage, and the pushes

- **A history array to storage and back**, in three engines:
  {doc}`../27_decisions_memory_model`, "Measurements" (16 columns of 1 million
  cells, 61 MB: written in 114 / 296 / 1,362 ms and read back, checked, in
  77 / 277 / 86 ms in Chromium / Firefox / WebKit, with 0 MB of the arrays
  left in page memory).
- **The tools.** `embedding_push` is 1,228 characters and `graph_push`
  1,611 ({ref}`compute-record-methods`).
- **The push walk** (`compute-pushes.spec`, 300 cells): both pushes, the
  mapping, the view, the edges and the undo in 3.5 s of Chromium.

### Tried and reverted

| What | Why it went |
| --- | --- |
| Writing each piece of an array in shared memory straight from the arena region | 22 times slower in WebKit than a copy first (Measurements); one path was kept |
| The tab's lock (`cellucid-tab/<tab>`) as the lock a tab-only result goes with | the reader worker writes the results and holds no page's lock; the folder's own lock, held by the store for its life, says exactly whether the store that wrote them is gone |
| `release()` of a lock as a plain call | a lock is free some tasks after its holder lets go, so a removal right after a release found it held; `release()` now answers a promise |
| A trim in the microtask after a value was put | It moved a value out before the history had named it as shown; trims run in a task of their own |
| Classifying the pushes with the summary reads of the data guard | A stepful action is classified with the changes that declare a result |

### Known limits and open items

- **A result's record holds what a list needs of each element** (`about`:
  categories and their sizes, a range), so a categorical with very many
  categories makes a large record, and the Stored listing reads every
  record. Nothing is cut.
- **A result kept in memory** (a full disk, a window without storage) is the
  tab's only: another tab computes it again, and it is gone when the dataset
  closes.
- **The storage estimate is not trusted downward in WebKit**: it does not
  fall after a removal, so "free" in Stored › Where it's kept can understate
  what is free there.
- **`stored.list` / `stored.remove`** (an agent, a notebook) list and remove
  a dataset's computed data as one item; one result is removed in the dialog
  only. Naming results there changes the action catalog, a file shared with
  the Python and R packages.
- **A method's fingerprint needs the methods' module to load in Node** (the
  generator imports it): it must not touch the DOM when it is imported.
- **Values of an earlier version stay while something names the result**, by
  its id: a holder says ids, not codes, so nothing in use is removed. They count
  in the storage until then, or until they are removed in Session › Stored › Manage.
- A damaged page is found when it is read, not before: the read fails,
  the result is forgotten, and whoever shows it has it made again
  ({ref}`compute-record-mounted`).
- **A session's scopes of results the opened history never names** stay in
  the store's memory until the dataset closes.
- **Where a window keeps nothing** (no IndexedDB), the cells of a result
  that is named and not made die with the page, and making it after a
  reload is refused with a sentence.
- **The eviction order under pressure has no browser walk**: the long-day
  spec's results are each under 1 MiB and kept with their records.
- **A store's first question files it** (the catalog's database, the storage's
  root, the dataset's folder and the store's hold on it, 2 to 5 ms): a price on
  a dataset makes its results' folder before anything is computed. The folder
  is empty until a result is written; the store removes it when the dataset
  closes, and the idle collection removes an empty folder nobody holds.
- **Converted R objects and MatrixMarket folders kept in a browser are
  converted again once** after this change, and kept gene indexes rebuilt
  once: the element writer and the views their code stamps cover changed
  (the decoder record's module is in the gene index's fingerprint as well).
- **Kept data made again during wave 1, said once here.** Each change below
  moved a code fingerprint, so this browser removed what it kept under the old
  one and made it again from its recipe or its source the next time it was
  needed (there are no users; no migration):
  - converted stores and gene indexes: the canonical entry's
    one home and its key sort, the row rule, det-math's sweep of the reader and
    the formats, the names rule and the reserved names, the record array and
    data frame leaves of the element writer, the reader's radix orders;
  - stores converted from R objects and MatrixMarket folders: their
    transcoders' refusals removed;
  - computed results (`computed`): the slot table joining the layout's closure,
    the names rule, the element writer's leaves, the one rule of a modality's
    element on the cells;
  - UMAP results (`compute:umap`): its kernel's `widths`, the eigen solver, the
    latent copy step; neighbors results (`compute:neighbors`): the latent copy
    step; QC metrics, gene selection and PCA (and `matrix-totals`' chains): the
    gene-run rule of the pass programs; QC flags: its flag column's type.

  Later in the wave the same happened once more for each of these:
  - converted stores: scater's reducedDim names read through the shared table
    (`sce.js` is in the `store` closure), the matrix pass's lookups and the
    exports narrowed to what is imported;
  - gene indexes: the matrix pass's lookups, the reader's shared work,
    the exports narrowed;
  - computed results (`computed`): the arena held by the gang's workers alone,
    the exports narrowed;
  - every `compute:` kind: det-math's code under the analyses, each kernel's
    `examples` (a program's or a kernel's examples are part of the source its
    fingerprint reads), the kernels' coded refusals; QC metrics, gene selection
    and PCA: the pass programs' one block form, the flavour table (gene
    selection and every kernel that imports `counts.js`), the programs'
    declarations of their scratch, sends and reads, the arrays no phase makes;
    PCA: its values made in place, its QR and eigen work in scratch, the fold;
    QC flags: one map of its metrics to QC metrics' roles.

  And once more before the wave's end:
  - converted stores and gene indexes: the reader's work nobody waits for and a
    kept index written in pieces, a local file's rate from every decoder, one
    function for an element's group, the reader's intake counted where it is
    spent, and the members and exports only Node contract tests reached
    deleted;
  - computed results (`computed`): one function for an element's group, the
    exports deleted;
  - QC metrics, gene selection and PCA: their work stated over the genes that
    hold an entry, and the fold's units reading their ranges as numbers.

#### Kept data made again once

- every computed result, with the code of its values in what it is filed under
  (the `computed` fingerprint moved);
- `neighbors`, `palantir-diffmap`, `palantir` and `gene-trends`, with the
  adaptive kernel at distance 0 and the example inputs (their code
  fingerprints moved; {ref}`compute-record-after-trajectory`);
- `diffmap`, `dpt`, `paga`, `palantir`, `palantir-diffmap` and `umap`, with
  the single homes of {doc}`01_methods_and_registry` (the same values);
- converted stores and gene indexes, with the null element's rule
  ({doc}`09_mounted_view_and_reads`; the reader's code is in their closures).
  No computed result's fingerprint moved with it, nor with `openOriginalsOf`'s
  last callers.

#### The history's arrays in storage, and the pushes

- **A pushed result no step of the open history names any more** (the
  history cleared) cannot be made again here; it is pushed again from the
  notebook. A session file carries a pushed result's values whenever it
  holds values at all ({ref}`compute-record-travel`).
- **`push_graph` and `cellucid_push_graph` take a graph over every cell**;
  the action itself takes any subset (`cells`).
- **A pushed embedding's row with NaN is a cell without a position**; an
  infinite coordinate is refused.
- **One pushed array of hundreds of MB is held, for the length of the
  action**, as pushed, as its scope-ordered copy and (a graph) as its edge
  list while it is checked.
- **One large array in IndexedDB is slow in Firefox and WebKit**, as the
  autosave already is for it; **a save, a share or a named save reads the
  history whole into memory** for the write. Both are in
  {doc}`../27_decisions_memory_model`.

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| What a kept result is | `data/kept/computed-format.js` | `computed-store-contract` |
| The store, its place, listing and removal | `data/kept/computed-store.js`, `data/kept/computed-results.js`, `data/kept/handoff.js`, `data/anndata-reader-worker.js` (`computed*`), `data/anndata-reader-client.js`, `data/base-anndata-adapter.js` | `computed-store-contract`, browser `computed-store.spec` |
| The code behind a result's values | `data/kept/result-code.js`; `app/compute/resolve.js` (`codeOf`), `app/compute/other-version.js` (`otherVersionOf`), `app/compute/results.js`; an analysis's: `app/analysis/ui/analysis-types/base/form-based-analysis.js` (`getStanding`, `otherVersion`), `app/analysis/shared/result-provenance.js` | `result-code-contract` (the store, a session, a saved AnnData), `computed-store-contract`, `analysis-stale-result-contract` (the analyses); cellucid-python `tests/test_session_computed.py`; cellucid-r `tests/testthat/test-session-computed.R` |
| Code fingerprints | `scripts/kept-code-fingerprints.mjs` | `kept-code-fingerprints-contract` |
| Stored › Manage | `app/ui/modules/kept-stores-dialog.js` | `kept-stores-dialog`, browser `kept-stores-dialog.spec` |
| References from the tab and the saved states | `app/compute/refs.js`, `data/kept/catalog.js` (`setRefs`, `dropHolder`), `data/kept/room.js` | `computed-domain-contract`, browser `compute-long-day.spec` (the catalog ends holding exactly what the history's references name) |
| The catalog of every kept kind, its locks and its room | `data/kept/catalog.js`, `locks.js`, `room.js` ({doc}`../23_decisions_partial_reading`) | `kept-catalog-contract`, `kept-catalog-bounds` |
| The pool's two places | `app/history/value-pool.js`, `app/history/autosave-store.js` (`held`), `data/memory-budget.js` (the share `history`) | `history-pool-storage`, browser `history-pool-storage.spec` |
| The pushes | `app/compute/pushes.js`, `app/actions/definitions/compute.js`, `app/compute/methods/index.js` (`PUSHED_METHOD`) | `compute-pushes-contract`, browser `compute-pushes.spec` |
| Python and R | cellucid-python `src/cellucid/jupyter/_viewer.py`, `anndata_session/_results.py`; cellucid-r `R/round-trip.R` | cellucid-python `tests/test_round_trip_contract.py`; cellucid-r `tests/testthat/test-round-trip.R` |
