# Community Annotation (Voting + Consensus; GitHub Sync)

Cellucid’s community annotation feature lets many people propose labels for cluster-like categories (e.g., Leiden clusters) and vote toward a consensus.

This documentation is intentionally written for **two audiences at once**:

- **Wet-lab scientists, clinicians, and non-technical collaborators** who want clear “click-by-click” instructions and plain-language explanations.
- **Computational users** who want the exact data model, file layout, and edge cases (GitHub, branches, caching, conflicts, validation).

If you only read one idea, read this: community annotation is **offline-first** and **scope-based** (dataset + repo + branch + user), and GitHub is just the shared synchronization layer.

- The **Community annotation** accordion starts collapsed. Open it only when
  you want to connect or work with an annotation repository.
- Each person writes only their own file (conflict-free collaboration).
- The merged consensus view is compiled in the browser during **Pull** (no “compiled” artifact is required in the repo).

A concrete use case is an endocrine atlas with cluster categories such as
`clusters`. One contributor can suggest “beta cell” with marker evidence,
another can vote or comment on the same category, and the author can keep the
bucket disputed until the configured evidence/voter threshold is met. Consensus
records group judgment; it does not replace marker, perturbation, or lineage
evidence.

:::{important}
Community annotation is “offline-first” after you connect a repo:

- Your votes, suggestions, and comments are saved locally in the browser immediately.
- **Publish** uploads your changes directly when GitHub reports push permission,
  or by fork + Pull Request only when the repository allows forking. If neither
  route is available, Publish is disabled. Cellucid selects one route before
  mutation; a failure is terminal and does not switch to the other route.
- Your GitHub sign-in token expires after 8 hours. It is stored only in this
  tab's `sessionStorage` (a reload keeps it until it expires; closing the tab
  ends it), and **Disconnect GitHub** (the GitHub sync dialog) revokes it at
  GitHub and disconnects this dataset's repository too.

Practical implication after a repository has been connected and its state is
available locally:

- You can annotate while offline (local saves still work), but you cannot **Pull** or **Publish** until you are online again.
:::

```{figure} ../../../_static/screenshots/community_annotation/lifecycle-01-disconnected.png
:alt: The Community annotation panel before any repository is connected: Repository with its (i), the line Not connected. and a Connect repo button, with the pointer on that button.
:width: 504px

The Community Annotation entry point reports that no repository is connected and offers the explicit Connect repo action.
```

---

## Quickstart (Choose Your Path)

If you’re in a hurry, follow the path that matches your role.

::::{tab-set}

:::{tab-item} Annotator (Vote + Suggest)

You are contributing labels, votes, and comments. You do **not** manage the repository settings.

1) Open Cellucid and load the dataset.
2) Open **Community annotation** in the left sidebar.
3) Click **Connect repo**.
4) In the four-step wizard, use **Continue with GitHub**, install/authorize the
   app if needed, select a repository, and choose **Connect**.
5) In **Sync**, click **Pull latest**.
6) In **Categorical fields**, pick a column under the heading **Voting** (e.g. `leiden`).
7) Click a category (cluster) to open the voting modal.
8) Vote, comment, and add suggestions; then **Publish** so others can see your work.

Next: read {doc}`01_annotator_guide` for the full workflow, edge cases, and troubleshooting.
:::

:::{tab-item} Author (Repo Setup + Moderation)

You are running an annotation round: you create/configure the GitHub repo, decide what is annotatable, tune consensus rules, and optionally moderate merges.

1) Confirm the dataset id is stable (`uns['cellucid']['id']` in the dataset file).
2) Create an annotation repo (recommended: start from the `cellucid-annotation` template).
3) Edit `annotations/config.json` to include your dataset id and fields to annotate.
4) Install the Cellucid GitHub App on the repo owner and ensure the repo is selected.
5) In Cellucid, connect to the repo and **Pull latest**.
6) Enable the annotatable columns under **Annotated columns**.
7) During the round, periodically Pull, resolve duplicates (optional merges), and communicate decisions.
8) At the end, close fields, Pull one last time, and export a consensus snapshot.

Next: read {doc}`02_author_guide` for full setup/ops, scaling guidance, and troubleshooting.
:::

::::

---

## Guides (Deep Dives)

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {octicon}`repo;1.5em;sd-mr-1` Author Guide (Repo Setup)
:link: 02_author_guide
:link-type: doc

Create and operate an annotation repo, configure votable columns, tune consensus thresholds, and moderate/merge duplicates.
:::

:::{grid-item-card} {octicon}`checklist;1.5em;sd-mr-1` Annotator Guide (UI + Voting)
:link: 01_annotator_guide
:link-type: doc

Sign in, choose a repo, Pull/Publish, vote, comment, propose suggestions, and finish an annotation round.
:::

:::{grid-item-card} {octicon}`tools;1.5em;sd-mr-1` UI Reference + Troubleshooting
:link: 03_ui_reference
:link-type: doc

Button-by-button explanation of the Community Annotation UI, plus large troubleshooting sections for authors and annotators.
:::

::::

---

## Glossary (Plain-Language First)

This section defines terms you will see across all pages. (Computational readers: many of these map directly to files and scopes.)

- **Dataset id**: a stable identifier for the dataset (from `uns['cellucid']['id']` in the dataset file). Changing it makes annotation “disappear” because it’s treated as a different dataset.
- **Annotatable column / field**: a categorical `obs` column the author enables for voting (e.g. `leiden`, `cluster`, `cell_type_coarse`).
- **Category**: one value/level inside a categorical column (e.g. Leiden cluster `"7"`). You vote per category.
- **Suggestion**: a proposed label for a category (e.g. “CD4 T cell”).
- **Vote**: an upvote (▲) or downvote (▼) on a suggestion.
- **Consensus**: the current “winning” label for a category under the author’s rules.
- **Pull**: download the GitHub files that changed into your local cache and rebuild the merged view in your browser. A file that is not valid is left out on its own and reported; it never stops the Pull.
- **Publish**: upload your changes directly when GitHub reports push
  permission, or by fork + Pull Request only when the repository allows
  forking. The selected route never switches to another mutation route.
- **Branch**: a GitHub branch (e.g. `main`, `v1-round1`). Your group must agree on which branch to use.
- **Fork + Pull Request (PR)**: a safe way to contribute without direct write access; your changes become visible after the PR is merged.

---

## Roles (Author vs Annotator)

Cellucid derives roles from GitHub repository permissions after you connect an annotation repo:

- **Author**: you have **maintain** or **admin** access on the annotation repo. Authors can change repo-level settings (which columns are annotatable, consensus thresholds, closing fields) and can moderate merges.
- **Annotator**: any other role. Annotators can vote, comment, and propose
  suggestions. They can publish their own user file directly when GitHub
  reports push permission, or by fork + Pull Request only when the repository
  allows forking; without either route, they cannot publish.

If your role cannot be determined (e.g., GitHub API access issue), Cellucid may disconnect the repo to avoid ambiguous permission state.

---

## What Gets Annotated (Mental Model)

Community annotation is per **dataset**, per **categorical obs column**, per **category**:

- **Dataset**: identified by its dataset id, `uns['cellucid']['id']` in the file (see the Author Guide for why this must be stable).
- **Annotatable column**: a categorical field (e.g. `leiden`, `cluster`, `cell_type_coarse`) that the author enables for annotation.
- **Category**: one category/level within that column (e.g. Leiden cluster `"7"`). Each category gets its own vote/suggestion “bucket”.

Annotations name a column and a category, never a cell, so they do not depend
on which cells are open or on the order a file stores them in: a subsample
({doc}`../b_data_loading/21_subsampled_loading`) and a file Cellucid wrote (its
cells in priority order) read and write the same annotation files as every
cell does. The consensus column the app derives from them labels the cells
that are open.

Within each bucket, annotators can:

- propose one or more **suggestions** (candidate labels),
- vote **▲ up** or **▼ down** on suggestions,
- add **comments** to suggestions.

---

## How Consensus Is Computed

For each bucket (one column + one category), Cellucid computes:

- `voters`: unique users who cast any vote in that bucket (across all suggestions)
- `netVotes`: for the current leading suggestion, `upvotes - downvotes`
- `confidence`: `netVotes / voters` (ranges from `-1` to `+1`)

Consensus status:

- **Pending**: `voters < minAnnotators`, or nobody voted
- **Consensus**: one suggestion leads after ranking first by net vote and then
  by upvote count, somebody upvoted it, and `confidence >= threshold`
- **Disputed**: otherwise. A top tie exists only when suggestions have both
  equal net vote and equal upvote count.

Authors can configure `minAnnotators` and `threshold` per annotatable column in `annotations/config.json` (and can update those settings via the UI).

---

## Where Data Lives (Local vs GitHub)

If you are not technical, think of this like “drafts” vs “shared document”:

- **Local** = your private draft (saved immediately in your browser)
- **GitHub** = the shared document everyone can Pull

There are two different local storage layers (both scoped by dataset + repo + user):

1) **Annotation local state** (local intent)
   - Stores your votes/suggestions/comments and author settings you changed locally.
   - Purpose: preserve your work immediately, even before you Publish.

2) **Downloaded files cache** (raw GitHub files)
   - Stores what each file fetched from the repo holds for this dataset (`annotations/users/*.json`, optional `annotations/moderation/merges.json`), by Git blob id, with the reason for any file a Pull left out.
   - Purpose: make Pull fast and deterministic without re-downloading unchanged files, and let an interrupted Pull resume.
   - Opened again, the page shows everybody's votes and suggestions from it as your last Pull read them, with no request; **Pull latest** brings what is new since.

The annotation repo is the shared source of truth. The exact local scope is
dataset id + `owner/repo` + branch + numeric GitHub user id. If any component
changes, Cellucid opens a different annotation scope.

:::{important}
Annotation local state is **not** part of an ordinary `.cellucid-session`
bundle. The Community Annotation subtree is intentionally excluded because it
is network/auth-driven. Session Save/Load does not carry votes, suggestions,
comments, repository connection, or GitHub authentication.

- GitHub tokens live in `sessionStorage` and expire after 8 hours.
- Votes/suggestions/comments and the repo connection use annotation-specific
  local storage.
- Raw pulled GitHub file bodies use IndexedDB, keyed by Git blob id (there is
  no index in local storage). The persistent raw-file cache requires
  IndexedDB, and annotation state requires local storage. Cellucid never
  switches to an in-memory cache. If either storage boundary is unavailable,
  Pull fails without replacing the current annotation view, and the repository
  stays connected.

Use **Publish** for collaboration, not session export. See
{doc}`../l_sessions_sharing/02_what_gets_saved_and_restored`.
:::

---

## “Fast Fix” Troubleshooting Map

Use this as a first-stop map. Each row links to the page where the full troubleshooting lives.

| Symptom | Most likely cause | First thing to try | Deep dive |
|---|---|---|---|
| Repo doesn’t appear at **Choose repository** | GitHub App not installed / repo not selected | **Add repo**, then **Reload** | {doc}`03_ui_reference` |
| “Dataset mismatch” / can’t Pull | Dataset id missing in `annotations/config.json` | Ask an author to connect + Publish config | {doc}`02_author_guide` |
| You voted, but others don’t see it | You didn’t Publish, or PR not merged | Publish (or check PR merge) → others Pull | {doc}`01_annotator_guide` |
| Everything is disabled | Column is closed (**voting closed** beside **Categorical fields**), or you’re signed out | Look beside the select's label → re-sign-in → Pull | {doc}`01_annotator_guide` |
| Pull/Publish keeps failing | Network / rate limits / storage restrictions | Retry; then check browser storage and exact error text | {doc}`03_ui_reference` |
| Pull warns that files were left out | Those contributor files are not valid annotation files | Open the warning's details; ask the author to fix them | {doc}`02_author_guide` |

---

## Shareable Links

You can share a Cellucid link that pre-selects an annotation repo:

- `?annotations=owner/repo`
- `?annotations=owner/repo@branch`

This link never includes a token; users still need to sign in.

---

## Next Steps

- If you maintain the dataset/repo: start with the Author Guide ({doc}`02_author_guide`).
- If you are contributing votes/suggestions: start with the Annotator Guide ({doc}`01_annotator_guide`).
- If your dataset has no labels yet: let a model propose them, then vote ({doc}`../h_analysis/23_tutorial_labels_and_votes`).
- If you want a button-by-button explanation: see UI Reference ({doc}`03_ui_reference`).

:::{tip}
Adding more community-annotation docs:

- Put new pages in `cellucid-python/docs/user_guide/web_app/j_community_annotation/`.
- Use numeric prefixes like `04_...` so they naturally sort.
- This page includes them automatically via a globbed toctree.
:::

```{toctree}
:maxdepth: 1
:hidden:
:glob:

[0-9]*
```
