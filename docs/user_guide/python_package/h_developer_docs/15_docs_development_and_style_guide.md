# Docs development and style guide

This page documents how the Cellucid docs site is built and how to write documentation that works for mixed audiences (wet lab, computational, developer).

This repo uses:
- Sphinx
- MyST Markdown (`.md`)
- MyST-NB for notebooks (`.ipynb`)

---

## Where the docs live

The documentation site is in:
- `cellucid-python/docs/`

Key files/folders:

- `cellucid-python/docs/index.md`: docs home page
- `cellucid-python/docs/user_guide/`: main documentation “book”
  - `web_app/`: user guide for the web app (even though code is in `cellucid/`)
  - `python_package/`: user guide for the Python package + CLI
  - `r_package/`: user guide for the R package (code in `cellucid-r/`)

Developer docs you are reading now:
- `cellucid-python/docs/user_guide/python_package/h_developer_docs/`

---

## Build the docs locally (the one command)

From `cellucid-python/`:

```bash
make -C docs html
```

Open:
- `cellucid-python/docs/_build/html/index.html`

Clean rebuild:

```bash
make -C docs clean html
```

CI (`docs-check.yml`) and the release gate build with warnings as errors,
which the `make` target does not; run the same command before you push:

```bash
sphinx-build -W --keep-going -b html docs docs/_build/html
```

---

## Writing style: layered pages for mixed audiences

Cellucid docs use layered writing:

1) **Fast path**: minimal steps, minimal theory, “what to click / what to run”.
2) **Practical path**: parameters, data requirements, performance.
3) **Deep path**: architecture, schemas, edge cases, debugging.

For developer docs:
- keep a short “why this exists” at the top,
- then provide a step-by-step workflow,
- then include an explicit “do not break these invariants” list,
- then a troubleshooting section.

---

## Page templates (recommended)

Most pages should contain:

- **Audience** (who should read what)
- **Prerequisites**
- **Fast path**
- **Deep details**
- **Edge cases**
- **Troubleshooting**
- **Related pages**

This consistency is what makes the docs usable for both beginners and experts.

---

## Screenshots and figures

Cellucid is a UI-heavy project. Screenshots are often the difference between:
- a wet-lab user succeeding vs giving up,
- and a maintainer understanding a bug report vs guessing.

### Every picture of the app is taken by a script

The pictures are `cellucid-python/docs/_static/screenshots/<topic>/<name>.png`, and
none is made by hand. `cellucid-python/docs/_tooling/screenshots/` holds the tool:
`scenarios.mjs` has one entry per picture (the dataset, what is pressed, the size
and the crop, and the words that describe it), and `capture.mjs` takes them. After a
change of the app's look, one command takes them all again and brings the pages up to
date:

```bash
cd cellucid-python/docs/_tooling/screenshots
node capture.mjs shoot --all --emit         # or the ids of some, in place of --all
node capture.mjs list                       # the ids, and the pages that show each
node capture.mjs shoot <id> --out /tmp/try  # try one, changing nothing in the docs
```

An entry whose steps no longer find their controls is named at the end, and its
picture stays as it was: mend the entry. The tool's `README.md` says what it needs
and how an entry is written.

### How to add a picture

Write its entry, put a MyST `{figure}` directive on the page, and take it with
`--emit`, which writes the width and the `:alt:` text from the entry.

Example:

````md
```{figure} ../../../_static/screenshots/figure_export/style.png
:alt: The Style group open: background, font family and the text sizes for the base text, legend, ticks, axis labels, title and centroid labels.
:width: 532px

Style controls expose background, typography, and text sizing.
```
````

Before committing, look at the picture at full resolution: the caption describes
only what is visible, and nothing in it is a person's own (a path, a name, a key).

---

## Notebooks in docs (MyST-NB)

Notebooks under `docs/` are rendered via MyST-NB.

Current config:
- notebook execution is disabled in the doc build (`nb_execution_mode = "off"`)

That means:
- notebooks are documentation artifacts, not CI-executed tests.

Writing expectations for notebooks (especially important for Cellucid):
- be verbose and explicit (copy/pasteable steps),
- explain edge cases and failure modes,
- include a big troubleshooting section per notebook section,
- avoid embedding private data or identifiers.

If you need something to be tested in CI, write a unit test under `tests/` instead.

---

## Linking and cross-references

**Every reference to another page on this site is written as a `{doc}` role.**
Never name a page in bare backticks.

```md
See: {doc}`12_debugging_playbook`
See: {doc}`../../web_app/e_filtering/index`
```

This is not a style preference. A bare backtick is inline literal text, so
Sphinx does not resolve it, does not check that the target exists, and does not
turn it into a link. A `{doc}` role does all three, and the docs build runs with
`-W`, so a `{doc}` target that does not exist **fails the build**. Written in
backticks, the same wrong target renders as plain gray text and ships silently,
because nothing is asked to resolve it.

Rules:

- **Targets are relative to the page doing the linking**, exactly as a file path
  would be: `06_troubleshooting_highlighting` for a sibling page,
  `../e_filtering/index` for another section, `../../python_package/index` for
  the other guide. A section page is always named by its folder (or, as a
  filename, `index.md`): every folder has an `index`, so the word alone names no
  page and stays a literal. Do not write the path from the `docs/` root or from
  a section root — Sphinx resolves it against the current document, so
  `` {doc}`a_orientation/04_ui_glossary_terminology` `` written *inside*
  `a_orientation/` points at a page that does not exist.
- **Use custom link text when the page title does not fit the sentence.** The
  default renders the target page's title, which is usually what you want:

  ```md
  Load it over HTTP with {doc}`Python server <04_server_tutorial>`.
  ```

- **Keep bare backticks for things that really are literals**: filenames and
  paths (`cellucid-web-assets.json`), JSON keys and API parameters
  (`vector_fields`), CSS classes, code identifiers, and literal values
  (`local-user`). Converting one of those to `{doc}` is a regression that no
  test will catch — `vector_fields` happens to collide with a generated API page
  name, so it *would* resolve, and it would still be wrong.

Section `index.md` pages also list their children in a `{toctree}`; that is
navigation, and it does not remove the need for `{doc}` roles in prose.

---

## Troubleshooting

### Symptom: “Sphinx build fails with MyST errors”

Common causes:
- unclosed code fences,
- incorrect directive indentation,
- broken `{doc}` targets.

Fix:
1) run `sphinx-build -W --keep-going -b html docs docs/_build/html`
2) search the error message for the filename + line

### Symptom: “My notebook renders strangely”

Confirm:
- the notebook outputs are not enormous,
- the notebook does not rely on execution during build.

If you need “live execution”, that is a separate design choice and should be discussed before enabling it.

## Decisions and why

| Date | Decision | Why | Rules out |
|---|---|---|---|
| by 2026-08-02 | The server tutorial's terminal transcripts are generated text compared with the command, not screenshots | Two screenshots had gone stale against the code and printed the capture machine's home directory into a committed image | A picture of a terminal |
| by 2026-08-02 | Every page that lists the viewer's hooks is tied to the class by a test, and the number of actions is said only by the generated reference | The web app's Jupyter tutorial silently lost `on_command_error`; a hand-kept count on the R reference page went stale whenever an action was added or replaced | A hook list or a count kept by hand |
| 2026-10-25 | Every published image is a scenario capture with a record, so `capture.mjs check` can verify it; the allowance for unrecorded images is zero | An empty screenshot once shipped | An image nothing can re-verify |
