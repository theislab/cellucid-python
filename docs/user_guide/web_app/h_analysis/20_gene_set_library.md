# The library of gene sets, networks, interactions and models

**Audience:** anyone who runs an analysis that asks for gene sets, a network of regulators, ligands and their receptors, a model of cell types, or where the genes lie on the genome
**What you’ll learn:** where the sets come from, what is downloaded and when, how to use a file of your own, and what to cite

Some analyses compare your genes with published knowledge: **Enrichment**
({doc}`21_analysis_mode_enrichment`), and in Compute **Activity**
({ref}`compute-ulm`), **Copy number** ({ref}`compute-copy-number`),
**Ligand-receptor** ({ref}`compute-liana`) and **Cell type
prediction** ({ref}`compute-celltypist`). They read a **gene set** (the genes of a
pathway or a process), a **network** (which genes a pathway or a transcription
factor acts on, and how strongly), a list of **interactions** (which ligand binds
which receptor), a **model of cell types** (how much each gene speaks for each
type) or **gene positions** (where on which chromosome each gene lies). Cellucid keeps such files in one public place, the
[Cellucid library](https://github.com/theislab/cellucid-library), and
downloads one the first time an analysis you run uses it.

One set of a collection can also be scored or drawn: **From the library…**, beside
**Import**, puts it in the gene sets of Gene signature, Dot plot, Compute's **Gene
score** and the gene lists of Marker genes and Differential expression
([Gene sets](07_analysis_mode_gene_signature.md#gene-sets)).

---

## What the library is

Every entry of the library has a version, a license, a paper to cite and the
script that made it. The entries are listed, with their sizes and terms, in
[the library's README](https://github.com/theislab/cellucid-library#what-is-here).

| Kind | What it holds | Entries |
|---|---|---|
| Gene sets | named sets of genes, as MSigDB publishes them | Hallmark, Reactome, WikiPathways, Gene Ontology (biological process, molecular function, cellular component), for human and for mouse; KEGG MEDICUS for human |
| Networks | pathways or transcription factors, their target genes and the weight of each | PROGENy (pathways) and CollecTRI (transcription factors), for human and for mouse |
| Ligands and receptors | which ligand binds which receptor, a complex as its genes | LIANA consensus (five curated lists joined), for human and for mouse; CellPhoneDB for human |
| Cell type models | the cell types a model knows, its genes and the weight of each gene in each type | CellTypist's own (Immune_All_Low, Immune_All_High and one for each of many tissues, of human, mouse and other animals), and models of the human breast, the developing human brain and the mouse lung |
| Gene positions | the chromosome, start, end and chromosome arm of each gene, by its name and its Ensembl id | Ensembl's, for human (GRCh38) and for mouse (GRCm39) |
| Gene names | the name in use of each Ensembl gene and the names it had before | human, mouse |
| Common names of genes | every other name a gene goes by (PD-1, CD20) and its full name | human, mouse |
| Orthologs | which human gene is which mouse gene | human and mouse |

You choose files of the first five kinds. Those of the last three Cellucid reads by
itself: gene names and orthologs when genes cannot be found without them
([below](#how-genes-are-matched)), the common names when you type a gene by one
({ref}`common-gene-names`).

### Choosing an entry

A control that takes a library file is a button that says **Choose…**. It opens
a list: the entries under their organism, your data’s first, each with how much it
holds, then your own files, then **Open a GMT file…** (or
**Open a network table…**, **Open a table of pairs…**, **Open a model file…**, or
**Open a table of positions…**).
A long list, such as the models’, has a field above it: type part of a name or a
tissue (`blood`, `lung atlas`), and Enter takes the first one found. Choosing
downloads nothing.

Under the button, one line says what you chose, such as
`50 sets · CC-BY-4.0 · 21 kB`; behind its (i) are the version, the source, the
license and the paper. The size becomes `stored` once the file is in your
browser. Where the license leaves out commercial use, as that of CellTypist's
models does (CC BY-NC-ND 4.0), the line says `Not for commercial use` instead, and
the rest is behind the (i).

### What is downloaded, and when

- **Nothing before you ask.** The list of entries is read when you open the
  control (or an agent asks for it), and a file when an analysis first uses it;
  the common names of genes, when a gene is first typed by a name your data do not have.
- **Once.** The file is checked against the digest the library lists, and kept
  in this browser. From then on it needs no connection.
- **Whole or not at all.** A download that stops early, or that is not the file
  the library lists, is thrown away and the analysis says so. Nothing half
  downloaded is used or kept.
- **Your data stays here.** The request is for a file by its name. It says
  nothing about your dataset, your genes or your results
  ({doc}`../o_accessibility_privacy_security/02_privacy_model`).

Kept files are listed under **Session › Stored › Manage…**, in **Library
files**, each with its size; remove one there and it is downloaded again when
it is next used.

(library-versions)=
### Versions

A published version never changes and is never removed. A step of the history
records the entry, its version and the digest of its content, so running it
again, a year later or in another browser, reads the same file. When the library
gets a newer version, the list offers the newer one and your earlier steps stay
as they were.

---

## Your own file

Choose **Open a GMT file…** for gene sets, **Open a network table…** for a
network, **Open a table of pairs…** for ligands and receptors, **Open a model
file…** for cell types, or **Open a table of positions…** for gene positions. The file is read in your browser and sent nowhere. The raw
droplets of a run are a file of your own too, which the library has none of
({ref}`raw droplets <compute-decontx-droplets>`).

::::{tab-set}
:::{tab-item} Gene sets
- **GMT**, as MSigDB publishes: one set a line, its name, a description, then
  its genes, separated by tabs.
- **A table** (CSV or TSV) with a column of set names and a column of genes, one
  gene a row, as decoupler and clusterProfiler take them; or a column for each
  set, its name at the top.
- **A list of genes** (TXT), one a line: one set, named after the file. The (i)
  says that it was read as a list, and how many genes it names.
- Compressed files (`.gz`) are read as they are.
:::
:::{tab-item} Networks
A table (CSV or TSV) with the columns decoupler uses: `source` (the pathway or
regulator), `target` (the gene) and `weight`. Without a `weight`, each weight is
1, and a note says so.
:::
:::{tab-item} Ligands and receptors
A table (CSV or TSV) with the columns `ligand` and `receptor`, among any others;
LIANA's, OmniPath's, CellTalkDB's and connectomeDB's names of them are known too. A
complex is its genes with `_` between them, as LIANA writes one: `ITGA4_ITGB1`.
:::
:::{tab-item} Cell type models
The `.pkl` file CellTypist writes (`model.write("my_model.pkl")`), of a model you
trained or were given. Such a file can hold commands that Python would run on opening it.
Cellucid runs none: it reads the numbers and the names a model is made of, and refuses a
file that asks for anything else.
:::
:::{tab-item} Gene positions
A table (CSV or TSV) with a column each for the gene, its `chromosome`, its `start`
and its `end`, among any others, and an `arm` (`p` or `q`) where you have one; without
it a chromosome is one arm. The gene order file of inferCNV (gene, chromosome, start,
end, with no header) is read as it is. A gene on the mitochondrial genome, or on a
scaffold that is part of no chromosome, is left out, and a note says how many are.
:::
::::

The line under the control says how much was read, such as
`12 sets · your file · 1 note`; the notes, behind its (i), say what was left out
(a set without a gene) or taken as said. What Cellucid cannot read it refuses,
saying why: it never guesses which column is meant.

(library-own-file-kept)=
### Where your file goes

- It is **kept in this browser**, beside the library’s files, until you remove
  it. While a step of the history or a saved state uses it, it is not removed to
  make room.
- It **goes with a session file** you save, so your result can be repeated where
  the session is opened. In **Save…**, **Your files** says how many there are,
  and **Leave out** keeps them home: the session then names the file and its
  digest, and shows the results made with it, but making one again asks for the
  file.
- A file that is in the library already is recognized by its content and is not
  carried.

---

(how-genes-are-matched)=
## How genes are matched

A set names its genes as its source does, and your data as its annotation did.
Each gene of a set is looked for in your data in this order:

1. **By name**, exactly as it is written.
2. **By Ensembl id**, when your data have them.
3. **By another name** of the same gene: the one in use today, or one it had
   before.
4. **Ignoring upper and lower case**, as a last way. Human sets find mouse genes
   this way, and a note says so; choose the entry of your data’s organism when
   there is one.

**Gene positions** are asked the other way round: each gene of your data is looked for
in the file, by the same ways, and the line says how many of your data's genes have a
position.

Ligands and receptors, and the genes of a model, are looked for by the first three
ways. A file of the **other organism** (human interactions or a human model, mouse
cells) is first read as your data's organism's: a gene that has one ortholog there,
and is that gene's only one, is that gene, and any other is not found. The library's
table of orthologs says which (285 kB, kept like any other file), and the result says
how many of the file's genes have one.

A name that could be two genes finds none, and so does a name your file gives to
two genes, unless its Ensembl id says which of them it is
({ref}`gene-names-shared`); the result says how many were left out for that. For the
second and third way Cellucid
reads the library’s table of gene names (a few hundred kB, kept like any other
file), and only when genes were not found by name.

How many of the file's genes your data hold is said **before the run**, on the line
above Run or beside it, where some are missing: `4,120/6,147 genes`. The line warns
when under half are held, and its (i) or tooltip says what that means: choose a
matrix with every gene, or a file for your data's organism. Of a file that is not in
your browser yet, the line says how many genes it names (`Up to 6,147 genes`):
nothing is downloaded to say more.

The result says how many genes were found, and how:
`4,378 of 4,384 genes (53 by Ensembl id)`. The packages most people compare with
(decoupler, GSEApy, clusterProfiler) match by name alone, so they may use a few
genes fewer.

A result made again (by **Verify**, a replay, or a shared session that computes it on
open) finds its genes by the same table it was made with, whatever the library holds by
then. A new run reads the newest.

---

## Citing what you used

A result made with a library file shows its name, version, license and paper, and
they go with what you export. Cite the paper of the entry, and Cellucid
({doc}`/citing`).

---

## From an agent, Python or R

An entry is named by its id, and by its version when it must be a certain one:

- `"reactome-human"`: the newest version;
- `{"entry": "reactome-human", "version": "2026.2"}`: that version;
- a file of your own, sent from Python as `cellucid.library_file("my_model.pkl")`
  or from R as `cellucid_library_file("my_model.pkl")`: any file
  [Your own file](#your-own-file) names, read by the same rules, and what was left
  out is said in the result's `notes`;
- `{"name": "My sets", "sets": [{"name": "T cells", "genes": ["CD3D", "CD3E"]}]}`:
  sets of your own, kept as an own file is;
- `{"name": "My pairs", "pairs": [{"ligand": "CXCL12", "receptor": "CXCR4"}]}`:
  ligands and receptors of your own; a network's are its `edges`, each a `source`,
  a `target` and a `weight`;
- `{"name": "My genome", "genes": [{"gene": "sox2", "chromosome": "22", "start": 37747614, "end": 37749962}]}`:
  gene positions of your own;
- `"celltypist-immune-all-low"`: a model is an entry like any other.

The action **library.list** gives the entries, of one `kind` and `organism` where
you name them, with what each holds, its size and whether this browser has it;
the entries named in `ids` come with their license, the paper to cite and every
version, and your own files opened in this browser. It downloads no file of them.

---

## Troubleshooting

| What you see | Why | What to do |
|---|---|---|
| **The library cannot be reached** | no connection, and the list was never read in this browser, or the browser's storage does not say whether it was (the refusal says which) | connect once, or open a file of your own; a file kept already works without a connection. **Run** stays on in Enrichment, Ligand-receptor and the other methods that read a file of the library: pressing it is the next try |
| **No answer from storage** | the browser does not give back a file of your own that you opened on an earlier visit | wait: the form asks again once the browser answers. Or open the file again. If it lasts, restart the browser |
| An entry says **needs a connection** | it is not in this browser | connect once: it is then kept |
| **The download … stopped** | the connection broke | press **Run** again; nothing was kept of the first try |
| **Not in this browser: open it again** | a step names a file of yours that was left out of the session, or removed; **Run** is off (*Cannot run as set*) until it is here | open the same file again; it is recognized by its content |
| **None of the … genes … is in this dataset** | the set is of another organism, or your data name genes by numbers | choose the entry of your organism; check the gene names your data shows |

---

## Next steps

- {doc}`21_analysis_mode_enrichment` (which sets are higher or lower in a group)
- {ref}`Activity <compute-ulm>` (a score of each pathway or factor in every cell)
- {ref}`Ligand-receptor <compute-liana>` (which pairs the cell types express together)
- {ref}`Cell type prediction <compute-celltypist>` (each cell's type by a trained model)
- {doc}`07_analysis_mode_gene_signature` (one set, scored in every cell)
