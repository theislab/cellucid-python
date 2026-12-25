#!/usr/bin/env python3
"""Report every version declaration across the Cellucid repositories.

The `CELLUCID_VERSION` marker comment makes `grep -rn CELLUCID_VERSION` list the
edit set for a bump *inside one checkout*. It cannot answer the question a
release actually asks — do all the repositories agree? — because they are
separate checkouts with separate CI, so no single test suite can see them all.
This script is that answer: run it once from a workspace that holds the
repositories side by side and read the verdict.

    python cellucid-python/scripts/sweep_versions.py

It classifies every declaration it finds, because "all version literals must be
equal" is false here and a sweep that pretends otherwise is useless:

* ``release``  -- must equal the release version. Drift here is a defect.
                  The npm name-reservation package (``cellucid/npm``) is one
                  of them: it is released under the same version.
* ``artifact`` -- the producer release that wrote a committed dataset, or
                  prose that describes one. Datasets built earlier
                  legitimately record older values; these are printed for
                  visibility and never counted as drift.

Every ``release`` declaration must also be reachable from inside its own
checkout, so each one carries the marker on its declaring line. A line that
cannot carry a comment — a DCF field, a JSON file, a transcript of a tool's
output — records how it carries the marker instead and why, in
``marker_alternative``/``marker_reason``. An unrecorded gap fails the sweep:
a declaration nobody can grep for is a declaration a bump will miss.

Only files in each repository's Git index are read. A glob that walked the
working tree would pick up ignored scratch directories, so the verdict would
depend on what happened to be lying around and a stale local build could inject
a version into a release report.

It also holds the number of the viewer protocol to its rule (the web app's
`VIEWER_PROTOCOL_SCHEMA`): a frame the last release knows may change only with a
new number, so the declarations of `viewer_protocol.json` are compared with the
last release tag's.

Repositories that are not checked out are reported as such rather than skipped
silently, so a partial workspace cannot produce a falsely clean verdict.

Exit status is 0 only when every repository was swept, every ``release``
declaration agrees, every one of them is marked, and no frame of the viewer
protocol changed under the last release's number. A partial workspace exits
non-zero: an unswept repository cannot be confirmed, and a release gate that
cannot see a repository must not look like a pass.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

RELEASE = "release"
ARTIFACT = "artifact"

MARKER = "CELLUCID_VERSION"

# `marker_alternative` sentinel: the marker comment sits on the line after the
# declaration instead of on it.
NEXT_LINE = "<next-line>"

# One spelling of "a release version" for every pattern that has no surrounding
# delimiter to bound the match. The suffix must end alphanumerically, so a
# version quoted at the end of a sentence yields `0.9.1` and not `0.9.1.`; and
# the match ends where the version does, so a pattern that refuses what follows
# `0.9.10` is not met by its first characters, `0.9.1`.
VERSION = r"(\d+\.\d+\.\d+(?:[0-9A-Za-z._-]*[0-9A-Za-z])?)(?![0-9A-Za-z])"

REPOSITORIES = (
    "cellucid",
    "cellucid-python",
    "cellucid-r",
    "cellucid-datasets",
    "cellucid-library",
    "cellucid-demo-custom-datasets",
    "cellucid-annotation",
)

# Repositories that declare no release version at all, and why. Recorded so the
# sweep can prove the absence is intentional instead of leaving a silent gap.
NO_VERSION_BY_DESIGN = {
    "cellucid-annotation": (
        "reference repository layout, not a released artifact; the annotation "
        "contract is versioned by its schema $id suffix (`-v1`), not by a "
        "package version"
    ),
    "cellucid-library": (
        "reference data, not a released artifact; each entry carries the version "
        "of its own source, and the catalog's format is versioned by its `schema`"
    ),
}

# The release version is read from the one place that defines it.
VERSION_SOURCE = ("cellucid-python", "pyproject.toml")
VERSION_SOURCE_PATTERN = r'(?m)^version = "([^"]+)"\s+# CELLUCID_VERSION$'


#: The viewer protocol's declarations, as each release of cellucid-python holds them.
PROTOCOL = ("cellucid-python", "tests/fixtures/viewer_protocol.json")
#: What of them is no form of a frame: the number itself, the lists a viewer
#: reads to learn what is new, codes, examples, a bound the receiver is lenient
#: with, and the sentences that describe a body.
PROTOCOL_NOT_COMPARED = frozenset({
    "schema", "protocolDocument", "refusalCodes", "examples", "commandErrorReasonLimit",
    "body", "turn", "loadSession", "binaryFrame",
})
#: Where a new entry needs no new number: the lists of `GET /_cellucid/protocol` tell it.
PROTOCOL_GROWS = frozenset({"commands", "binaryCommands", "events", "binaryEvents"})


@dataclass(frozen=True)
class Declaration:
    """One place a version literal is written down."""

    repository: str
    relative_path: str
    pattern: str
    kind: str
    note: str = ""
    # Changelogs list every past release. Only the topmost heading declares the
    # current version; the history below it must stay as written.
    first_only: bool = False
    # How this declaration carries its `CELLUCID_VERSION` marker when its own
    # line cannot. `NEXT_LINE` puts the comment on the following line; any other
    # value is a literal that must appear somewhere in the file. Empty means the
    # ordinary rule: the marker is on the declaring line.
    marker_alternative: str = ""
    # Why the ordinary rule cannot apply. Required whenever `marker_alternative`
    # is set, so an exemption is always an argument and never a convenience.
    marker_reason: str = ""


@dataclass(frozen=True)
class Finding:
    declaration: Declaration
    path: str
    line: int
    value: str
    marked: bool


@dataclass
class Sweep:
    """Everything one pass over a workspace learned."""

    findings: list[Finding] = field(default_factory=list)
    # Present in `REPOSITORIES` but not checked out here.
    missing_repositories: list[str] = field(default_factory=list)
    # Checked out, but with no readable Git index, so "tracked" is unanswerable
    # and nothing in them can be reported reproducibly.
    unindexed_repositories: list[str] = field(default_factory=list)
    # Declarations whose pattern found nothing in a tracked file.
    unmatched: list[Declaration] = field(default_factory=list)


DECLARATIONS: tuple[Declaration, ...] = (
    # -- cellucid (web app) --------------------------------------------------
    # The web app shares the release version of the Python and R packages; a
    # deployment is additionally identified by its build id, which is not a
    # version and is not swept.
    Declaration("cellucid", "CITATION.cff", r"(?m)^version: (\S+)", RELEASE),
    Declaration(
        "cellucid",
        "index.html",
        r'(?m)^  <meta name="cellucid-version" content="([^"]+)" />',
        RELEASE,
        "the version the footer prints beside the build id",
    ),
    Declaration(
        "cellucid",
        "index.html",
        r'(?m)^ +"softwareVersion": "([^"]+)",$',
        RELEASE,
        "the structured data search engines read (the WebApplication node of its @graph)",
        marker_alternative='<meta name="cellucid-version"',
        marker_reason=(
            "JSON-LD has no comment syntax and the block is hashed into the "
            "Content-Security-Policy; the marked cellucid-version meta element "
            "in the same file declares the same value"
        ),
    ),
    Declaration(
        "cellucid",
        "relay/server.json",
        r'(?m)^  "version": "([^"]+)",$',
        RELEASE,
        "the relay's entry in the official MCP Registry, published once per "
        "release with mcp-publisher",
        marker_alternative=f'"cellucid-version-marker": "{MARKER}"',
        marker_reason=(
            "JSON has no comment syntax, so the marker is a field of the "
            "registry's publisher-provided _meta object, as npm's is a field of "
            "its config object"
        ),
    ),
    Declaration(
        "cellucid",
        "npm/package.json",
        r'(?m)^  "version": "([^"]+)",$',
        RELEASE,
        "npm name-reservation package, released under the same version by "
        "npm-publish.yml",
        marker_alternative=f'"cellucid-version-marker": "{MARKER}"',
        marker_reason=(
            "JSON has no comment syntax, so the marker is a field of npm's "
            "`config` object on the line below, as DESCRIPTION's is a field"
        ),
    ),
    # -- cellucid-python -----------------------------------------------------
    Declaration("cellucid-python", "pyproject.toml", VERSION_SOURCE_PATTERN, RELEASE),
    Declaration("cellucid-python", "src/cellucid/__init__.py", r'(?m)^__version__ = "([^"]+)"', RELEASE, "what the package says of itself"),
    Declaration("cellucid-python", "CITATION.cff", r"(?m)^version: (\S+)", RELEASE),
    Declaration(
        "cellucid-python",
        "agent-plugin/.claude-plugin/plugin.json",
        r'(?m)^  "version": "([^"]+)",$',
        RELEASE,
        "the plugin of the AI apps; an installed one updates when this moves",
        marker_alternative=f'"cellucid-version-marker": "{MARKER}"',
        marker_reason=(
            "JSON has no comment syntax; the plugin manifest leaves `metadata` "
            "to its author, so the marker is a field of it"
        ),
    ),
    Declaration(
        "cellucid-python",
        "CHANGELOG.md",
        r"(?m)^## \[([^\]]+)\]$",
        RELEASE,
        "current release heading",
        first_only=True,
        marker_alternative=NEXT_LINE,
        marker_reason=(
            "the release validator and the docs contract both require the exact "
            "line `## [<version>]`, so the marker goes on the line below it"
        ),
    ),
    Declaration(
        "cellucid-python",
        "docs/conf.py",
        r'(?m)^\s*release = version = "([^"]+)"',
        RELEASE,
    ),
    Declaration(
        "cellucid-python",
        "scripts/publishing/meta.yaml",
        r'(?m)^\{% set version = "([^"]+)" %\}',
        RELEASE,
        "conda-forge recipe",
        marker_alternative=NEXT_LINE,
        marker_reason=(
            "the recipe validator requires the exact line "
            "`{% set version = \"<version>\" %}`, so the YAML comment goes below it"
        ),
    ),
    Declaration(
        "cellucid-python",
        "scripts/publishing/PUBLISHING.md",
        rf"For release {VERSION}, validate the candidate with:",
        RELEASE,
        "release-runbook heading",
    ),
    Declaration(
        "cellucid-python",
        "scripts/publishing/PUBLISHING.md",
        rf"python scripts/validate_release\.py --tag v{VERSION}",
        RELEASE,
        "the tag a maintainer copies out of the runbook; a bump that misses it "
        "validates the previous release",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/installation.md",
        r'pip install "cellucid==([^"]+)"',
        RELEASE,
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/installation.md",
        rf"lists\n{VERSION}, the normal install and pin commands",
        RELEASE,
        "PyPI availability note",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/installation.md",
        rf"when validating {VERSION} before publication",
        RELEASE,
        "pre-publication source-checkout note",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/index.md",
        rf"admonition\}} Active package version — {VERSION}",
        RELEASE,
        "status admonition title on the Python guide home page",
        marker_alternative=f"<!-- {MARKER} -->",
        marker_reason=(
            "a MyST directive title cannot carry a comment (it enters the rendered title) and the line below it is a directive option; the marked status line inside the same admonition declares the same value"
        ),
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/index.md",
        rf"Version \*\*{VERSION}\*\* is the current Cellucid Python source",
        RELEASE,
        "status line on the Python guide home page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/installation.md",
        rf"\*\*Active package version: {VERSION}\.\*\*",
        RELEASE,
        "status line on the Python installation page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/installation.md",
        rf"Version {VERSION} is the PyPI submission",
        RELEASE,
        "status line on the Python installation page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"(?m)^python scripts/validate_release\.py --tag v{VERSION}(?! --sdist)",
        RELEASE,
        "the validator command a maintainer copies",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"validate_release\.py --tag v{VERSION} --sdist dist",
        RELEASE,
        "the source-distribution validator command a maintainer copies",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"assert cellucid\.__version__ == '{VERSION}'",
        RELEASE,
        "the installed-version checks a maintainer copies",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"publish a GitHub Release named `v{VERSION}`",
        RELEASE,
        "the GitHub Release a maintainer publishes",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        r'pip install "cellucid==([^"]+)"',
        RELEASE,
        "the post-publication install check",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/04_build_install_and_packaging.md",
        r'`version = "([^"]+)"` \(beta\)',
        RELEASE,
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        r"`cellucid` is currently in beta \(`([^`]+)`\)",
        RELEASE,
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"with a `v` prefix, such as `v{VERSION}`",
        RELEASE,
        "the tag-naming example",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"Cellucid Python release contract is valid for v{VERSION}\.",
        RELEASE,
        "the exact line the release validator prints",
        marker_alternative=f"<!-- {MARKER} -->",
        marker_reason=(
            "a documented tool transcript has to reproduce the output byte for "
            "byte, and the validator prints no comment; the marker is on the "
            "versioning-policy line of the same page"
        ),
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/python_package/h_developer_docs/14_release_process.md",
        rf"checks out complete Git history, validates `v{VERSION}`",
        RELEASE,
        "the tag the publishing workflow validates",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        r"Version `([^`]+)` from `packageVersion`",
        RELEASE,
        "R release, declared on the shared documentation site",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"install Cellucid for R, verify version {VERSION}",
        RELEASE,
        "page goal",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"### From CRAN when version {VERSION} is listed",
        RELEASE,
        "CRAN install section heading",
        marker_alternative=NEXT_LINE,
        marker_reason=(
            "an inline comment inside a heading enters the heading text and the "
            "anchor MyST generates from it, so the marker goes on the line below"
        ),
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"When the CRAN package index lists `cellucid` {VERSION}, install it with",
        RELEASE,
        "the CRAN install instruction",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"If the index does not list version {VERSION} yet",
        RELEASE,
        "the source-install instruction for when CRAN does not list it yet",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"\*\*Active package version: {VERSION}\.\*\*",
        RELEASE,
        "status line on the R installation page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"Version {VERSION} is the CRAN submission",
        RELEASE,
        "status line on the R installation page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/installation.md",
        rf"the index lists `cellucid` {VERSION}; otherwise install",
        RELEASE,
        "which install path applies",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/index.md",
        rf"admonition\}} Active package version — {VERSION}",
        RELEASE,
        "status admonition title on the R guide home page",
        marker_alternative=f"<!-- {MARKER} -->",
        marker_reason=(
            "a MyST directive title cannot carry a comment (it enters the rendered title) and the line below it is a directive option; the marked status line inside the same admonition declares the same value"
        ),
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/index.md",
        rf"Version \*\*{VERSION}\*\* is the active Cellucid for R source",
        RELEASE,
        "status line on the R guide home page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/r_package/index.md",
        rf"Install version {VERSION} from the source currently available",
        RELEASE,
        "installation card on the R guide home page",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/web_app/b_data_loading/04_server_tutorial.md",
        rf"(?m)^Cellucid v{VERSION}$",
        ARTIFACT,
        "the version banner inside the recorded `cellucid serve` transcripts; it "
        "states what that run printed, so it changes when the transcript is "
        "re-recorded, not at a bump. These were screenshots until a capture was "
        "found to have baked a local path into the image pixels — terminal "
        "output now ships as text, which is also why this pattern is greppable",
    ),
    Declaration(
        "cellucid-python",
        "docs/user_guide/web_app/b_data_loading/10_standard_pancreas_dataset.md",
        rf"the exact Cellucid {VERSION} producer-source digest",
        ARTIFACT,
        "describes the producer release recorded in "
        "cellucid-datasets/sources/build-environment.json; it changes when the "
        "sample stores are rebuilt, not at a bump",
    ),
    # -- cellucid-r ----------------------------------------------------------
    Declaration(
        "cellucid-r",
        "DESCRIPTION",
        r"(?m)^Version: (\S+)$",
        RELEASE,
        "DCF cannot carry a comment; the marker is the "
        "Config/cellucid/version-marker field",
        marker_alternative=f"Config/cellucid/version-marker: {MARKER}",
        marker_reason="DCF has no comment syntax, so the convention is a field",
    ),
    Declaration(
        "cellucid-r",
        "NEWS.md",
        r"(?m)^# cellucid (\S+)",
        RELEASE,
        "current release heading",
        first_only=True,
    ),
    Declaration("cellucid-r", "CITATION.cff", r"(?m)^version: (\S+)", RELEASE),
    Declaration(
        "cellucid-r",
        "README.md",
        rf"Active package version — {VERSION}",
        RELEASE,
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"source and documentation version is {VERSION}",
        RELEASE,
    ),
    Declaration(
        "cellucid-r",
        "README.md",
        rf"> Version {VERSION} is the active Cellucid for R source",
        RELEASE,
        "status line under the version heading",
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"the index lists `cellucid` {VERSION}; otherwise use the GitHub",
        RELEASE,
        "which install path applies",
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"## Install version {VERSION} from CRAN",
        RELEASE,
        "CRAN install section heading",
        marker_alternative=f"<!-- {MARKER} -->",
        marker_reason=(
            "an inline comment inside a heading enters the heading text and its "
            "anchor; the marked status line of the same vignette declares the "
            "same value"
        ),
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"When the CRAN package index lists `cellucid` {VERSION}, install",
        RELEASE,
        "the CRAN install instruction",
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"If the index does not list version {VERSION} yet",
        RELEASE,
        "the source-install instruction",
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"package index lists version {VERSION}:",
        RELEASE,
        "the source-install note",
    ),
    Declaration(
        "cellucid-r",
        "vignettes/installation.Rmd",
        rf"#> \[1\] '{VERSION}'",
        RELEASE,
        "the packageVersion() output shown",
        marker_alternative=f"<!-- {MARKER} -->",
        marker_reason=(
            "a transcript of R's output has to reproduce it exactly, and R "
            "prints no comment; the marked status line of the same vignette "
            "declares the same value"
        ),
    ),
    # -- cellucid-datasets ---------------------------------------------------
    Declaration(
        "cellucid-datasets",
        "sources/build-environment.json",
        r'(?s)"cellucid_producer": \{.*?"version": "([^"]+)"',
        ARTIFACT,
        "producer release every sample store (anndata/<id>.zarr) is built "
        "with; the stores themselves carry no version stamp",
    ),
    # -- cellucid-demo-custom-datasets ---------------------------------------
    Declaration(
        "cellucid-demo-custom-datasets",
        "generate_datasets.py",
        r'(?m)^CELLUCID_RELEASE = "([^"]+)"',
        RELEASE,
    ),
    Declaration(
        "cellucid-demo-custom-datasets",
        "generate_datasets.py",
        r'(?m)^#\s+"cellucid==([^"]+)",',
        RELEASE,
        "PEP 723 inline script dependency",
    ),
    Declaration(
        "cellucid-demo-custom-datasets",
        "README.md",
        r'python -m pip install "cellucid==([^"]+)"',
        RELEASE,
    ),
    Declaration(
        "cellucid-demo-custom-datasets",
        "README.md",
        rf"`{VERSION}` is the version these example files were built with",
        RELEASE,
    ),
)


def default_workspace() -> Path:
    """The directory that holds every Cellucid checkout side by side."""
    return Path(__file__).resolve().parents[2]


def tracked_files(root: Path) -> frozenset[str] | None:
    """Repository-relative paths in ``root``'s Git index, or None if unreadable.

    The sweep reads only these. A working-tree walk would also pick up ignored
    scratch directories — the build stages beside `cellucid-datasets/anndata/`
    are ignored precisely so local builds stay local — and a release verdict that depends on
    uncommitted files is not reproducible from a clean checkout.
    """
    if not (root / ".git").exists():
        return None
    try:
        completed = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z"],
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return frozenset(entry for entry in completed.stdout.split("\0") if entry)


def _resolve(
    workspace: Path, declaration: Declaration, tracked: frozenset[str]
) -> list[Path]:
    root = workspace / declaration.repository
    path = root / declaration.relative_path
    return [path] if path.is_file() and declaration.relative_path in tracked else []


def _line_of(text: str, offset: int) -> int:
    return text.count("\n", 0, offset) + 1


def _is_marked(text: str, line_number: int, declaration: Declaration) -> bool:
    """Whether a bump sweep (`grep -rn CELLUCID_VERSION`) would list this line."""
    lines = text.splitlines()
    if line_number <= len(lines) and MARKER in lines[line_number - 1]:
        return True
    alternative = declaration.marker_alternative
    if not alternative:
        return False
    if alternative == NEXT_LINE:
        return line_number < len(lines) and MARKER in lines[line_number]
    return alternative in text


def collect(workspace: Path) -> Sweep:
    """Read every declaration the workspace can answer for."""
    sweep = Sweep()
    indexes: dict[str, frozenset[str]] = {}
    for name in REPOSITORIES:
        root = workspace / name
        if not root.is_dir():
            sweep.missing_repositories.append(name)
            continue
        tracked = tracked_files(root)
        if tracked is None:
            sweep.unindexed_repositories.append(name)
            continue
        indexes[name] = tracked

    for declaration in DECLARATIONS:
        tracked = indexes.get(declaration.repository)
        if tracked is None:
            continue
        matched_any = False
        for path in _resolve(workspace, declaration, tracked):
            text = path.read_text(encoding="utf-8")
            for match in re.finditer(declaration.pattern, text):
                matched_any = True
                line = _line_of(text, match.start(1))
                sweep.findings.append(
                    Finding(
                        declaration=declaration,
                        path=path.relative_to(workspace).as_posix(),
                        line=line,
                        value=match.group(1),
                        marked=_is_marked(text, line, declaration),
                    )
                )
                if declaration.first_only:
                    break
        if not matched_any:
            sweep.unmatched.append(declaration)

    return sweep


def release_version(workspace: Path) -> str | None:
    path = workspace / VERSION_SOURCE[0] / VERSION_SOURCE[1]
    if not path.is_file():
        return None
    match = re.search(VERSION_SOURCE_PATTERN, path.read_text(encoding="utf-8"))
    return match.group(1) if match else None


def protocol_changes(last: Any, now: Any, where: str = "") -> list[str]:
    """Every declaration of the viewer protocol that differs between a release
    and now, but for what may change under one number."""
    if where in {"action.unrecorded", "runtimes"}:
        last, now = sorted(last), sorted(now)  # the words of the protocol, not the sentences said for them
    if isinstance(last, dict) and isinstance(now, dict):
        added = [key for key in now if key not in last and key not in PROTOCOL_NOT_COMPARED]
        changes = [] if where in PROTOCOL_GROWS else [f"{where}.{key} is new".lstrip(".") for key in added]
        for key, value in last.items():
            if key in PROTOCOL_NOT_COMPARED:
                continue
            path = f"{where}.{key}".lstrip(".")
            changes += protocol_changes(value, now[key], path) if key in now else [f"{path} is gone"]
        return changes
    if isinstance(last, list) and isinstance(now, list):
        return [] if sorted(last) == sorted(now) else [f"{where} was {sorted(last)} and is {sorted(now)}"]
    return [] if last == now else [f"{where} was {last!r} and is {now!r}"]


def protocol_verdict(workspace: Path, version: str | None) -> tuple[list[str], str | None]:
    """What to print of the viewer protocol, and why it fails (None: it does not)."""
    repository, relative = PROTOCOL
    root = workspace / repository
    if relative not in (tracked_files(root) or ()):
        return [f"  {repository}/{relative} is not tracked here: nothing to compare"], None

    def git(*arguments: str) -> str | None:
        done = subprocess.run(["git", "-C", str(root), *arguments], capture_output=True, encoding="utf-8")
        return done.stdout if done.returncode == 0 else None

    tags = [tag for tag in (git("tag", "--list", "v*", "--sort=-v:refname") or "").split() if tag != f"v{version}"]
    if not tags:
        return ["  no release tag in this checkout: git fetch --tags"], "the viewer protocol has no release to be compared with"
    released = git("show", f"{tags[0]}:{relative}")
    if released is None:
        return [f"  {tags[0]} holds no {relative}"], "the viewer protocol has no release to be compared with"
    last, now = json.loads(released), json.loads((root / relative).read_text(encoding="utf-8"))
    changes = protocol_changes(last, now)
    lines = [f"  {tags[0]}: {last['schema']}, now: {now['schema']}, frames changed since: {len(changes)}"]
    lines += [f"    {change}" for change in changes]
    if changes and now["schema"] <= last["schema"]:
        return lines, f"a frame of the viewer protocol changed since {tags[0]} and its number did not (VIEWER_PROTOCOL_SCHEMA)"
    return lines, None


def _grouped(findings: list[Finding], kind: str) -> dict[str, list[Finding]]:
    grouped: dict[str, list[Finding]] = {}
    for finding in findings:
        if finding.declaration.kind == kind:
            grouped.setdefault(finding.value, []).append(finding)
    return dict(sorted(grouped.items()))


def report(workspace: Path) -> int:
    sweep = collect(workspace)
    findings = sweep.findings
    expected = release_version(workspace)
    out: list[str] = []
    unswept = len(sweep.missing_repositories) + len(sweep.unindexed_repositories)

    out.append(f"Cellucid version sweep — workspace: {workspace}")
    out.append(f"Repositories swept: {len(REPOSITORIES) - unswept}"
               f" of {len(REPOSITORIES)}")
    source = "/".join(VERSION_SOURCE)
    out.append(f"Release version (source of truth: {source}): {expected or 'UNKNOWN'}")
    out.append("Files read: Git-tracked only")
    out.append("")

    release_groups = _grouped(findings, RELEASE)
    total_release = sum(len(group) for group in release_groups.values())
    out.append(f"RELEASE DECLARATIONS — must all agree ({total_release} found)")
    for value, group in release_groups.items():
        flag = "" if value == expected else "   <-- DRIFT"
        out.append(f"  {value}{flag}")
        for finding in group:
            marker = "marker" if finding.marked else "NO MARKER"
            note = f"  ({finding.declaration.note})" if finding.declaration.note else ""
            out.append(f"    {finding.path}:{finding.line}  [{marker}]{note}")
    out.append("")

    artifact_groups = _grouped(findings, ARTIFACT)
    out.append(
        "ARTIFACT STAMPS — producer release recorded in a committed artifact; "
        "older values are expected"
    )
    for value, group in artifact_groups.items():
        out.append(f"  {value}")
        for finding in group:
            out.append(f"    {finding.path}:{finding.line}")
    if not artifact_groups:
        out.append("  (none)")
    out.append("")

    out.append("NO RELEASE VERSION BY DESIGN")
    for name, reason in NO_VERSION_BY_DESIGN.items():
        out.append(f"  {name}")
        out.append(f"        {reason}")
    out.append("")

    exempted = [
        finding
        for finding in findings
        if finding.declaration.kind == RELEASE and finding.declaration.marker_alternative
    ]
    out.append(
        "MARKERS CARRIED ELSEWHERE — the declaring line cannot hold a comment "
        f"({len(exempted)} of {total_release})"
    )
    for finding in exempted:
        where = (
            "next line"
            if finding.declaration.marker_alternative == NEXT_LINE
            else finding.declaration.marker_alternative
        )
        out.append(f"  {finding.path}:{finding.line}  [{where}]")
        out.append(f"        {finding.declaration.marker_reason}")
    if not exempted:
        out.append("  (none)")
    out.append("")

    unmarked = [
        finding
        for finding in findings
        if finding.declaration.kind == RELEASE and not finding.marked
    ]
    out.append(
        "UNMARKED RELEASE DECLARATIONS — a bump sweep inside the owning "
        f"checkout will not list these ({len(unmarked)} of {total_release})"
    )
    for finding in unmarked:
        out.append(f"  {finding.path}:{finding.line}")
    if not unmarked:
        out.append("  (none)")
    out.append("")

    failures: list[str] = []
    protocol_lines, protocol_failure = protocol_verdict(workspace, expected)
    out.append("VIEWER PROTOCOL — a frame the last release knows changes only with a new number")
    out.extend(protocol_lines)
    out.append("")
    if protocol_failure is not None:
        failures.append(protocol_failure)
    if sweep.unindexed_repositories:
        failures.append(
            f"{len(sweep.unindexed_repositories)} repositories have no readable "
            "Git index"
        )
        out.append("REPOSITORIES WITHOUT A GIT INDEX — trackedness is unanswerable")
        for name in sweep.unindexed_repositories:
            out.append(f"  {name}")
        out.append("")
    if sweep.missing_repositories:
        out.append("REPOSITORIES NOT CHECKED OUT — not swept, verdict is partial")
        for name in sweep.missing_repositories:
            out.append(f"  {name}")
        out.append("")
    if sweep.unmatched:
        failures.append(f"{len(sweep.unmatched)} declarations matched nothing")
        out.append(
            "DECLARATIONS THAT MATCHED NOTHING — the sweep is out of date, or "
            "the file is not tracked"
        )
        for declaration in sweep.unmatched:
            out.append(f"  {declaration.repository}/{declaration.relative_path}")
        out.append("")

    drifted = [value for value in release_groups if value != expected]
    if expected is None:
        failures.append("could not read the release version")
    elif drifted:
        failures.append(
            "release declarations disagree: "
            f"{', '.join(sorted(set(drifted) | {expected}))}"
        )
    if unmarked:
        failures.append(
            f"{len(unmarked)} release declarations carry no {MARKER} marker"
        )

    if failures:
        out.append(f"VERDICT: FAIL — {'; '.join(failures)}")
    elif sweep.missing_repositories:
        out.append(
            f"VERDICT: PARTIAL — {total_release} release declarations agree at "
            f"{expected}, but {len(sweep.missing_repositories)} repositories "
            "were not swept"
        )
    else:
        out.append(
            f"VERDICT: OK — all {total_release} release declarations across "
            f"{len(REPOSITORIES)} repositories agree at {expected} and every "
            f"one of them is reachable from `grep -rn {MARKER}`"
        )

    print("\n".join(out))
    return 1 if failures or sweep.missing_repositories else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--workspace",
        type=Path,
        default=default_workspace(),
        help="directory containing the Cellucid repositories side by side",
    )
    arguments = parser.parse_args()
    return report(arguments.workspace.resolve())


if __name__ == "__main__":
    sys.exit(main())
