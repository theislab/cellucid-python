# Releasing Cellucid

Every Cellucid package is released by one habit: **publish a GitHub Release
named `vX.Y.Z` in its repository, and that repository's workflow publishes
it.** The web app and the Python and R packages share one version, and the
npm package is released under it too.

| To release | Publish a GitHub Release `vX.Y.Z` in | The workflow | Publishes to |
|---|---|---|---|
| The Python package `cellucid` | `theislab/cellucid-python` | `pypi-publish.yml` ("Publish to PyPI") | PyPI, through trusted publishing |
| The R package `cellucid` | `theislab/cellucid-r` | `release.yaml` ("Publish to CRAN") | CRAN: attaches the checked tarball to the release and submits it; the maintainer confirms CRAN's email |
| The npm package `cellucid` (a name-reservation placeholder) | `theislab/cellucid` | `npm-publish.yml` ("Publish to npm") | npm, through trusted publishing, with provenance |

Each workflow runs on `release: published` and on nothing else. Pushing a tag
publishes nothing, none of them has a manual trigger, and none reads a stored
token. The web app itself is not published by a release: `app.cellucid.com`
takes a commit of `main` of `theislab/cellucid` once its tests have passed
({ref}`web-app-goes-live`).

## What a push puts live

| A push to `main` of | Puts live |
|---|---|
| `cellucid-library`, `cellucid-datasets` | The reference data and the sample datasets, within a minute |
| `cellucid-python` | This documentation |
| `cellucid-website` | The front page, `www.cellucid.com`, once its test has passed |
| `cellucid-r` | The R help site, and what `install_github("theislab/cellucid-r")` installs |
| `cellucid` | **Nothing.** The web app goes live once the tests of the commit have passed and, when the number of the viewer protocol moved, once PyPI has the package that speaks it ({ref}`web-app-goes-live`) |

So the web app's `main` can be pushed long before the release, and it has to
be: the tests of the Python package read it.

Between two releases every such commit meets the package people have. An action
that goes, or takes less than it did, therefore needs a raised number
(`VIEWER_PROTOCOL_SCHEMA`), and so do changed frames: the page then waits for
the release that knows it. The web app's tests run the newest package on PyPI
beside the page and fail where the number was forgotten
({ref}`released-package-beside-page`).

## Before the push

From a workspace that holds the repositories side by side:

1. **Versions agree.** `python cellucid-python/scripts/generate_agent_apps.py`
   writes the new version into what the AI apps install (the plugin, and the
   Claude Desktop extension in `cellucid/cellucid.mcpb`) and the page that tells an
   app how to set Cellucid up (`cellucid/setup.md`), and
   `python cellucid-python/scripts/sweep_versions.py`
   ends with `VERDICT: OK`; every declaration, `cellucid/npm/package.json`
   included, names the version being released. The same command compares the
   viewer protocol with the last release's (it needs the tags:
   `git -C cellucid-python fetch --tags`) and fails when a frame changed and
   its number, `VIEWER_PROTOCOL_SCHEMA`, did not.
2. **The Python release contract holds.** In `cellucid-python`,
   `python scripts/validate_release.py --tag vX.Y.Z` prints
   `Cellucid Python release contract is valid for vX.Y.Z.`
   ({doc}`/user_guide/python_package/h_developer_docs/14_release_process`).
3. **The R package checks clean.** `tools/test.R` and `tools/check-cran.R`
   (the check as CRAN runs it) pass, and `cran-comments.md` is current
   ({doc}`/user_guide/r_package/h_developer_docs/03_release_process`).
4. **The changelogs are ready and undated.** The current
   `cellucid-python/CHANGELOG.md` heading is `## [X.Y.Z]` with no date, and
   the current `cellucid-r/NEWS.md` heading is `# cellucid X.Y.Z`.
5. **The list prices are looked at once.** `PRICES` in
   `cellucid/assets/js/app/agent/providers/prices.js`, from which the
   assistant's panel estimates what a chat cost, agrees with the providers'
   pricing pages its header names, and `PRICES_AS_OF` is the day they were read.

## Order

1. **Push `main` of every repository that changed**, within minutes:
   `cellucid-library`, `cellucid-datasets`, `cellucid-annotation`,
   `cellucid-python`, `cellucid-r`, and `cellucid` last. The tests of each read
   the `main` of the others. A sample catalog the published page cannot read
   goes out here too, with the code that reads it, and so only when the release
   itself follows at once ({ref}`catalog-the-page-cannot-read`).
2. **Wait until the tests on every `main` are green.** A run that started before
   a repository it reads was pushed compared with the old one: **Re-run failed
   jobs** makes it again (`cellucid-datasets` reads `cellucid`, which is pushed
   after it). A push of `cellucid-python` or `cellucid-r` runs on one Mac, so
   each also needs a whole run of the commit to be released: the night's, or
   **Actions** → **Python package** (in `cellucid-r`, **R-CMD-check**) →
   **Run workflow**. The Python release relies on that run: with a green, whole one of
   exactly its commit, and a green **Docs Check**, it tests nothing again, and builds,
   installs both files on three systems and publishes. Where there is none it
   runs all its tests itself, beside the `main` the others have at that moment.
3. **Publish the Python release** in `theislab/cellucid-python`, and see the
   version on PyPI.
4. **Put the web app live**, at once: **Actions** → **Deploy app.cellucid.com**
   → **Run workflow** in `theislab/cellucid`, both fields empty. It does so by
   itself within about an hour of the Python release. When the viewer protocol
   did not move it has been live since step 2.
5. **Publish the R release** in `theislab/cellucid-r`, any time after step 2:
   the packages are peers, and neither waits for the other. The web app does
   not wait for CRAN, which may take days to accept a version; until it does,
   the installation page of the R package gives the command that installs it.
6. **The plugin's own repository**, any time after step 3:
   `python cellucid-python/scripts/generate_agent_apps.py --repository cellucid-plugin`
   writes `cellucid-python/agent-plugin/` into the checkout of
   `theislab/cellucid-plugin` and names every other file there. Commit and push what
   it changed. An installed plugin takes the new version at its app's next update; the
   Cellucid it starts is the newest without that.
7. **npm**, once both have published: the release in `theislab/cellucid`. The
   placeholder points at the Python and R packages, so it goes last.

(catalog-the-page-cannot-read)=
### When the published page cannot read the new sample catalog

The page refuses a catalog with a key it does not know, or without one it needs.
Such a catalog cannot wait for the new page: the web app goes live only once the
tests of its commit are green, and those read `cellucid-datasets` from its
`main`. So it takes two pushes:

1. **The code of every repository, over the catalog that is published**, on any
   day before the release: the new page reads the old catalog too. This run
   shows what only Windows and macOS can show. The tests that need the new
   stores fail in it, and only those.
2. **The catalog with its stores and starting views, and with it the code** that
   mends what the first push showed, on a day the whole order can be gone through.
   From this push until step 4 the published page has no samples, so the steps
   follow each other at once.

### What people meet in between

| Between | What they meet |
|---|---|
| Steps 1 and 3, once the web app is live | The Claude Desktop extension it offers asks for a release PyPI does not have yet: one installed then does not start until step 3 |
| Steps 3 and 4, when the viewer protocol moved | The Claude Desktop extension and the plugin take the new package at their next start and find the page of the release before: they say so, and work again from step 4 on |
| Steps 1 and 4, when the session format moved | The samples' new starting views are live and the page that reads them is not: a sample opens on its default view, with one line that its starting view isn't available right now |
| Steps 1 and 4, when the published page cannot read the new sample catalog | The page lists no samples and says that they could not be loaded, and a link to a sample opens nothing; people's own files open as before |
| Steps 1 and 4, when the viewer protocol moved | An R package installed from GitHub now opens no viewer; from step 3 on, neither does a Python package installed now. The start says that the web app of this version is not published yet and to try again in a few minutes, keeps nothing of the older one, and the next start after step 4 works. A notebook's widget, whose page comes from the site itself, says it in the page |
| After step 4, when the viewer protocol moved | A package of the release before opens no viewer: the page and the package say which one to update |

## Publishing one of the releases

In each repository: **Releases** → **Draft a new release** → **Choose a tag**
→ type `vX.Y.Z` → **Create new tag**, target `main` → a title and the
version's changelog section as notes → leave **Set as a pre-release**
unticked → **Publish release**. Then watch the workflow under **Actions**.

Every workflow refuses, before it builds or publishes anything:

- a draft release;
- a release whose **pre-release** mark does not match the version (an
  `X.Y.Z` version is never published from a release marked pre-release; the
  Python and R packages declare only `X.Y.Z` versions);
- a tag other than `v` plus the package's version (`pyproject.toml`,
  `DESCRIPTION`, `npm/package.json`);
- a tagged commit that is not on `main`.

## Re-running a release

A run that failed for a passing reason (a runner, the network, CRAN's upload
form, a trusted publisher set up late) is retried from the run itself:
**Actions** → the run → **Re-run jobs** (or **Re-run failed jobs**). It runs
the same release and the same tag again.

Do not re-run a CRAN run whose submission step already succeeded: that submits
the package to CRAN a second time. Answer CRAN's confirmation email instead.

When the source has to change instead, delete the GitHub Release and its tag,
fix `main`, and publish the release again. Once a registry has accepted a
version (any PyPI file, the npm version), it can never be replaced: release
the corrected source under the next version.

## Dates

- `cellucid-python/CHANGELOG.md`: the current version's heading stays
  undated until its GitHub Release is published (`validate_release.py`
  refuses a date before publication). The version bump that opens the next
  version dates it, `## [X.Y.Z] - YYYY-MM-DD`, with the day the Python
  release was published:
  `gh release view vX.Y.Z --repo theislab/cellucid-python --json publishedAt`
  (UTC).
- What changes once a version is final and before the next one is opened is
  written in `cellucid-python/CHANGELOG.md` under `## After X.Y.Z`, above that
  version's section, which is not changed any more. The version bump turns this
  heading into the new version's.
- `cellucid-r/NEWS.md`: headings carry no date; CRAN records the
  publication day.
- `CITATION.cff` files carry no `date-released:`.

## One-time setup

Done once, by an owner, outside the repositories:

- **The web app**: in `theislab/cellucid`, **Settings** → **Pages** →
  **Source**: **GitHub Actions**, with the custom domain `app.cellucid.com`,
  and an environment `github-pages` that only `main` may deploy to. While the
  source is a branch, a push to it is live within a minute and no test is
  waited for.
- **The front page**: in `theislab/cellucid-website`, the same source, with the
  custom domain `www.cellucid.com`.
- **PyPI**: the trusted publisher of the `cellucid` project names owner
  `theislab`, repository `cellucid-python`, workflow `pypi-publish.yml` and
  environment `pypi`, and the repository has a protected `pypi` environment
  ({doc}`/user_guide/python_package/h_developer_docs/14_release_process`).
- **CRAN**: nothing beyond the maintainer in `cellucid-r/DESCRIPTION`, who
  receives and confirms CRAN's email for each submission; the workflow asks
  for `contents: write` itself to attach the tarball
  (`cellucid-r/publishing.md`).
- **npm**: on npmjs.com, signed in as an owner of the package,
  **https://www.npmjs.com/package/cellucid** → **Settings** →
  **Trusted Publisher** → **Select your publisher**: **GitHub Actions**, with
  these exact, case-sensitive fields:

  | Field | Value |
  |---|---|
  | Organization or user | `theislab` |
  | Repository | `cellucid` |
  | Workflow filename | `npm-publish.yml` |
  | Environment name | (empty) |

  npm requires a new trusted-publisher configuration to complete its first
  publish within 2 days, or it expires: set it up shortly before the first
  release that should reach npm. Afterwards, **Settings** → **Publishing
  access** → **Require two-factor authentication and disallow tokens**
  refuses any token-based publish (`cellucid/npm/publishing.md`).
