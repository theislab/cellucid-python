# Contributing to Cellucid (Web App)

Cellucid is a web app (browser UI + state layer + WebGL renderer) hosted at `https://www.cellucid.com`.

## Where the web-app contribution guide lives

`cellucid/CONTRIBUTING.md`, in the [`cellucid`](https://github.com/theislab/cellucid)
repository, is the **authoritative** guide for working on the web app: which
repository a change belongs in, what to put in a bug report, how to run the app
locally, where the code lives, the coding and performance rules, how to run the
tests, and what a good pull request looks like. It ships beside the code it
describes and is the file GitHub shows a contributor when they open an issue or
a pull request, so it is kept self-sufficient.

**This page is not a copy of that file, and neither file is generated from the
other.** It owns the part of web-app contribution that only exists on this
documentation site:

| Question | Answer lives in |
|---|---|
| Which repository does my change belong in? | `cellucid/CONTRIBUTING.md` and {doc}`../contributing` |
| How do I report a UI or rendering bug? | `cellucid/CONTRIBUTING.md` |
| How do I run, test, and open a pull request against the web app? | `cellucid/CONTRIBUTING.md` |
| Where does the web app's code live, and what are the performance rules? | `cellucid/CONTRIBUTING.md` |
| How do I write or change a web-app page on this site? | this page, below |
| Which URL form and version marker do I use across repositories? | this page, below |
| Where does history go that would otherwise sit in a comment (a CI run, a date, an incident, a measurement)? | this page, below, and each repository's `CONTRIBUTING.md` |

The split is deliberate, not an oversight, and it is not a mirror that fell out
of date. The documentation build tree contains only `cellucid-python`
(`.readthedocs.yaml` clones no siblings and declares no submodules), so this
page **cannot** `{include}` a file from the `cellucid` repository the way
{doc}`python` includes `cellucid-python/CONTRIBUTING.md` from its own
repository. The choice was therefore between hand-copying content across a
repository boundary — which drifts, silently, because no build or test spans
both repositories — and giving each file one audience and cross-linking. Each
fact below has exactly one home.

---

## I want to work on docs for the web app

The documentation site is built from `cellucid-python/docs/`, so a web-app
documentation change is a pull request against `cellucid-python`, not against
`cellucid`. The web-app pages are:

- end-user documentation: {doc}`/user_guide/web_app/index`
  (`cellucid-python/docs/user_guide/web_app/`)
- developer documentation: {doc}`/user_guide/web_app/p_developer_docs/index`
  (`cellucid-python/docs/user_guide/web_app/p_developer_docs/`)

If you change UI or behavior in the `cellucid` repository, update the matching
page here in the same change, so the description users read on ReadTheDocs
matches the app they are running.

When one of those pages points at another page on this site, write the
reference as a `{doc}` role, never in bare backticks — a backtick is inline
literal text that Sphinx will not resolve, so a wrong target renders as plain
text and survives the `-W` build. The rule, the relative-path form, and where
backticks are still correct are in
{doc}`/user_guide/python_package/h_developer_docs/15_docs_development_and_style_guide`.

The reverse also holds: `cellucid/CONTRIBUTING.md` is read on GitHub, where a
`{doc}` role is meaningless, so references from that file are written as
repository-relative paths with their `.md` extension. A path on this page and a
role in that file are not drift; they are the same reference rendered for two
readers.

Build the site before opening the pull request — warnings are errors:

```bash
sphinx-build -W --keep-going -b html docs docs/_build/html
```

The web-app testing, CI, and release checklist is
{doc}`/user_guide/web_app/p_developer_docs/14_testing_ci_and_release_process`.

---

## Cross-repository conventions

These conventions span every Cellucid repository. The first two are enforced,
so a change that ignores them fails a check rather than drifting quietly; the
third is held by review.

### Canonical URL forms: `www` for links, bare apex for identifiers

`cellucid.com` is written two ways on purpose. They are not interchangeable and
neither is a typo for the other.

| Form | Use it for | Why |
|---|---|---|
| `https://www.cellucid.com` | Every **navigational** URL: documentation links, README links, `CITATION.cff` `url:`, package homepages, CORS origin the app is served from | This is the host `cellucid/CNAME` publishes and the host the app’s own `<link rel="canonical">` declares, so it is where a browser should land |
| `https://docs.cellucid.com/en/latest/…` | Every link **into this documentation** | This is the Read the Docs canonical domain: every page declares it in `<link rel="canonical">` (`html_baseurl` in `docs/conf.py`) and lists it in `sitemap.xml`. The former `readthedocs.io` subdomain only redirects here, so it is never written as a link |
| `https://cellucid.com/…` | Every **frozen identifier**: JSON Schema `$id`, XML namespace, exported-figure provenance strings | Identifiers must never change once published. A schema `$id` is a name, not an address — it is compared as a string and is not required to resolve |

The identifiers currently frozen at the bare apex are (a new version of a
schema gets a new identifier; an earlier one is no longer read):

- `https://cellucid.com/contracts/community-annotation/user-v3.schema.json`
- `https://cellucid.com/contracts/community-annotation/config-v1.schema.json`
- `https://cellucid.com/contracts/community-annotation/merges-v3.schema.json`
- `https://cellucid.com/ns#` (SVG export namespace)
- `https://cellucid.com` as the figure-export `generator` / `Website` provenance
  string embedded in every exported PNG, SVG and PDF

Rewriting any of those to the `www` form is a **breaking change**: it
invalidates already-published schema references and makes figures exported by
two builds disagree about their own origin. Adding a `www` prefix to them is a
bug, and so is using the bare apex for a link a reader is meant to click.

Separately, `https://cellucid.com` appears in the Python server’s CORS
documentation as an **origin**: `CORSMixin._get_allowed_origin` accepts the
hosted app's two origins exactly (`HOSTED_APP_ORIGINS`: the `www` form and the
apex), so that line is neither a link nor an identifier and stays as written.

Enforcement: `cellucid-python/tests/test_canonical_url_contract.py` sweeps the
documentation site and the Python sources, requires every navigational URL to
use `www`, and positively pins each frozen identifier at the apex — so drift in
either direction fails.

### `CELLUCID_VERSION` markers and the cross-repository sweep

Every hardcoded release version that a version bump must touch carries a
`CELLUCID_VERSION` marker comment on its line, so `grep -rn CELLUCID_VERSION`
lists the full edit set. `DESCRIPTION` in `cellucid-r` is DCF and cannot carry a
comment, so it declares the convention with a
`Config/cellucid/version-marker: CELLUCID_VERSION` field instead.

Markers only help inside one checkout. To confirm that all the repositories
agree, run the sweep from a workspace that contains them side by side:

```bash
python cellucid-python/scripts/sweep_versions.py
```

It enumerates every version declaration in every repository, groups them by
value with file and line, and separates two things that must not be confused:
declarations that have to agree (the npm name-reservation package in
`cellucid/npm/` among them, released under the same version), and artifact
stamps recording which exporter release produced a committed export. It exits
non-zero only on real drift. `npm/package.json` is JSON and cannot carry a
comment, so its marker is a `"cellucid-version-marker": "CELLUCID_VERSION"`
field of its `config` object, on the line after the version.

### Comments say what the code does; history goes to the decision records

A comment in any Cellucid repository says what the code does and why it must
be so, in the present tense. It holds no CI run number, no finding, audit or
plan id, no date of our own work, no account of who decided, no story of what
the code used to do, and no number measured on a machine. Each of those goes,
in the same change, to the **decision record** of the subsystem on this
site, and the comment keeps the reason in one clause and names the page.

The rule is written out, with a before-and-after pair for a reason told
through an incident and one for a measurement, in each repository's
`CONTRIBUTING.md` (`cellucid`, `cellucid-python`, `cellucid-r`), in that
repository's own terms. What this site owns is the records themselves:

- the web app's, one a subsystem, listed with their reference pages on
  {doc}`/user_guide/web_app/p_developer_docs/index`;
- the Python writer's measured choices, in
  {doc}`/user_guide/python_package/c_data_preparation_api/09_cellucid_ready_anndata_specification`;
- the served store and the notebook widgets of both packages, in
  {doc}`/user_guide/web_app/p_developer_docs/26_decisions_served_store_and_widgets`;
- the R package's own, in
  {doc}`/user_guide/r_package/h_developer_docs/01_codebase_architecture` and
  {doc}`/user_guide/r_package/h_developer_docs/02_testing_and_ci`.

Every record has the same sections: what it does now, decisions and why
(date, decision, why, what it rules out), measurements that justify it (the
machine and engine named), tried and reverted, known limits and open items,
where the code and tests live; one with many decisions opens with the rules in
force, as below. A record tells a story in plain words, with
its date and its numbers. It names no finding, audit or plan id and no file
of a repository a reader cannot open; a run of a public CI workflow is named
by its number. `cellucid-python/tests/test_comment_history_contract.py` reads
every page of this site for such ids.

**A decision that a later one overtakes.** The old row stays as it stood, for
its reason and its date, and a reader who meets it first must see that it no
longer holds:

- the old row gets, at the words that no longer hold, "(superseded on
  2026-12-20: what holds now, the row below)"; "superseded in part" where the
  rest of the row still holds; the section or page, or a link to the row,
  where the new row is not beside it;
- the new row says what it replaces, and why;
- no row is rewritten to say something new, and none is deleted.

What the page says under "In force" and "What it does now" is always of
today: it is rewritten, not marked.

**The rules in force come first.** A record with too many decisions to read
through opens with **In force**, right after At a glance: one line a rule, by
topic, as in
{doc}`/user_guide/web_app/p_developer_docs/33_decisions_actions_domains_and_history`.
A change of a rule changes its line and adds a row, together:

- the line is the rule: short, in the present tense, checked against the code
  and not against the row. It ends with the dates of the rows that made it,
  each a link: `([2026-11-04](#history-branch-record))`;
- the row is the reason. Its date carries its address,
  `| [2026-11-04]{#history-branch-record} | …`: the record's word
  (`history`, `interface`, `figure`, `analysis` or `testing`) and a few words
  of the decision. An address does not change afterwards;
- a row that no line leads to is no longer in force, and is marked as above;
- the docs build fails on a link to an address that is not there.

A record too long for one page is a folder: an index, and a page a topic.
{doc}`/user_guide/web_app/p_developer_docs/38_decisions_testing_and_hosted_runners/index`
has the rules in force on its index and a page for superseded decisions. A row
that a later one overtook whole moves there, as it stood and marked; one that
still holds in part stays where it is.

A reference page follows the comment's rule, not the record's: it says what
the code does now and the rule it keeps, and links to the record for the
story. Where a reference page and a record would say the same thing, it is
said once, in the record.
