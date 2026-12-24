# Contributing

(report-a-problem)=
## Report a problem

Open an issue where the problem is; if you are not sure, choose the web app.

| What went wrong | Where to report it |
|---|---|
| Something in the viewer: a file that does not open, a wrong plot, an analysis, a session, an export | [Web app issues](https://github.com/theislab/cellucid/issues) |
| `prepare()`, `cellucid serve`, a notebook, this documentation | [Python package issues](https://github.com/theislab/cellucid-python/issues) |
| The R package | [R package issues](https://github.com/theislab/cellucid-r/issues) |
| A built-in sample dataset | [Sample dataset issues](https://github.com/theislab/cellucid-datasets/issues) |
| A gene set, a network, a gene name, a license or a citation of the library | [Library issues](https://github.com/theislab/cellucid-library/issues) |

Say what you did, what you expected and what happened; copy the message, and
the **Version** and **Build** of the sidebar's footer (in Python
`cellucid.__version__`, in R `packageVersion("cellucid")`). An issue is public:
leave out private data and patient identifiers. A security problem is reported
in private, as each repository's `SECURITY.md` says.

## Change something

Cellucid is an ecosystem of repositories. Choose where you want to contribute:

::::{grid} 1 1 3 3
:gutter: 3

:::{grid-item-card} {octicon}`browser;1.5em;sd-mr-1` Web App (`cellucid`)
:link: contributing/web_app
:link-type: doc

UI workflows, rendering/performance, sessions, figure export, and community annotation frontend.
:::

:::{grid-item-card} {octicon}`package;1.5em;sd-mr-1` Python Package + CLI (`cellucid-python`)
:link: contributing/python
:link-type: doc

`prepare()` and the Cellucid-ready AnnData, `serve` backend, Jupyter integration, Python APIs, and this documentation site.
:::

:::{grid-item-card} {octicon}`beaker;1.5em;sd-mr-1` R Package (`cellucid-r`)
:link: contributing/r
:link-type: doc

R writer (`cellucid_prepare()`), R-side recipes (Seurat/SCE), and R testing + docs.
:::

::::

## Releasing

Every Cellucid package is released the same way: publish a GitHub Release
named `vX.Y.Z` in its repository, and that repository's workflow publishes it.
{doc}`contributing/releasing` lists the three repositories in order, the
checklist before each release, and how to re-run one.

```{toctree}
:maxdepth: 1
:hidden:

contributing/web_app
contributing/python
contributing/r
contributing/releasing
```

