"""Write what the AI apps install to use Cellucid: the plugin, the Claude
Desktop extension, and the page that tells an app how to set Cellucid up.

How ``cellucid mcp`` is started in an app, on which Python and under which
words, stands here once; the release and the Pythons it runs on are
``pyproject.toml``'s. From them this writes

- the plugin, ``agent-plugin/``: its manifest, the catalog it is installed from,
  how its server is started, and its licence (its skill and README are written by
  hand);
- the Claude Desktop extension, ``cellucid.mcpb`` of the web app's repository,
  which app.cellucid.com offers for download;
- ``setup.md`` beside it, which an AI app reads when the person asks it to set
  Cellucid up;
- when asked, the file OpenAI's plugin directory takes, by which ChatGPT and Codex
  list Cellucid's connector.

    python scripts/generate_agent_apps.py                    # write them
    python scripts/generate_agent_apps.py --check            # exit 1, naming each that is stale
    python scripts/generate_agent_apps.py --repository DIR   # and the plugin into the checkout of its own repository
    python scripts/generate_agent_apps.py --openai FILE.zip  # and the listing of the connector, to upload

The web app's checkout is the one ``CELLUCID_WEB_ROOT`` names, else the folder
beside this repository; where there is none, the extension is named and
skipped. ``tests/test_agent_apps.py`` holds every file to what this writes.

**The plugin** is one folder that Claude Code, Codex and ChatGPT, and VS Code
read alike. The apps fetch the whole repository a plugin is in, so it is
published as a small one of its own, ``PLUGIN_REPOSITORY``, whose root is that
folder. Its server is started without a version, for the viewer's page is always
today's: uv takes the newest release.

**The extension** is a zip archive of four small files (the MCP Bundle format,
https://github.com/modelcontextprotocol/mcpb). Claude Desktop brings Python
and fetches the packages itself, so nobody installs anything else, and it shows
the folders Cellucid may use before it installs. Its ``server/main.py`` is
``agent-extension/main.py``, which takes the newest release at each start.

**The listing** holds no server: it names the connector (``CONNECTOR``, the relay
of the web app's repository), by which ChatGPT works in the person's open tab. The
directory takes a server that runs on the person's computer from its partners only.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import sys
import tomllib
import zipfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
PROJECT = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
VERSION: str = PROJECT["version"]
PYTHONS: str = PROJECT["requires-python"]
REPOSITORY: str = PROJECT["urls"]["Repository"]
PLUGIN = ROOT / "agent-plugin"
PLUGIN_REPOSITORY = "https://github.com/theislab/cellucid-plugin"
CONNECTOR = "https://mcp.cellucid.com"

NAME = "cellucid"
TITLE = "Cellucid"
SITE = "https://app.cellucid.com"
DESCRIPTION = (
    "Analyze a single-cell file on your computer with Cellucid: from counts to clusters, cell types, figures, tables "
    "and a methods text. No API key, no window."
)
KEYWORDS = ["single-cell", "scRNA-seq", "AnnData", "bioinformatics"]
#: Who publishes Cellucid: the site's privacy policy and terms name it too, which OpenAI's directory holds a listing to.
PUBLISHER = {"name": "Helmholtz Munich", "url": "https://www.helmholtz-munich.de/en"}

#: The command of the package's own that the apps start, and its options.
SERVER = ["mcp", "--headless"]
#: What ``uvx`` runs, and fetches first. It takes the computer's own Python when none is named, however old.
FETCHED = ["--python", PYTHONS]

#: What a person sends to their AI app to have it set Cellucid up: what that is, what it installs and from whom.
SENTENCE = (
    f"Set up {TITLE} in this app: it analyzes single-cell data on my computer. Follow {SITE}/setup.md. "
    "It installs uv (from Astral) and the Cellucid plugin (from the Theis lab, on GitHub), and downloads about 130 MB. Ask me before each."
)

#: What the directories say of the connector. Claude's takes 2,000 characters.
LISTING = f"""\
{TITLE} is a free, open-source web app for single-cell data. With it open in your browser, ask here for what you want to know: \
how good the cells are, which clusters and cell types there are and which genes show it, what differs between conditions, how \
cells develop, or one gene in one cell type.

{TITLE} does each step in the tab you have open. You see it happen, can stop it, and can undo it. You get figures, tables, a \
methods text that says what was run, and a session you can open again or share.

It opens AnnData, MuData, Cell Ranger, Loom, Seurat and SingleCellExperiment files, public datasets by their accession, and \
samples to try.

Your data file stays in your browser. This chat receives what it asks for: names, counts, summaries, values, results and pictures \
of the plots. A switch in {TITLE} keeps the values of single cells out.

You need a {TITLE} tab (app.cellucid.com) in your browser, where you allow the connection once. There is no account and no API \
key. {TITLE} is for research: not for decisions about a patient, and not for data that name one.
"""

#: What the reviewers try: what it is, what to write, the tools it takes, what comes of it. The first opens the dataset
#: the others are about; it stays open in the tab.
REVIEW_CASES = [
    (
        "Open a sample dataset and say what it holds",
        "Open the sample \"10k PBMCs with a UMAP and Leiden clusters\" in Cellucid and tell me what is in it.",
        "datasets_list, dataset_open, dataset_summary",
        "The dataset opens in the Cellucid tab. The answer says that it holds 11,769 cells, 33,538 genes, a UMAP and 20 Leiden clusters.",
    ),
    (
        "Color the cells by a gene",
        "Color the cells by the gene CD3D in Cellucid and show me the plot.",
        "color_by, view_picture",
        "The plot in the tab is colored by CD3D, and the chat shows its picture. The answer says where in the plot the gene is high.",
    ),
    (
        "Find the genes that mark each cluster",
        "Which genes mark each Leiden cluster? Use Cellucid's marker genes analysis.",
        "analysis_markers_set, analysis_run, analysis_result",
        "The analysis runs in the tab. The answer lists marker genes for each of the 20 clusters, for example S100A8 for cluster 3.",
    ),
    (
        "Name the cell types",
        "Name the cell type of each cluster from its marker genes and add the names in Cellucid as a new field.",
        "field_group",
        "A new field with a cell type for each cluster colors the plot. The clusters are still there. The answer says which genes each name rests on.",
    ),
    (
        "Take a step back",
        "Undo the last step in Cellucid.",
        "history_get, history_undo",
        "The last step, the new field, is gone from the tab. The answer says so and that it can be done again.",
    ),
]
#: What Cellucid has no part in: what it is and why, what to write, what comes of it.
REVIEW_REFUSALS = [
    (
        "A question that has nothing to do with single-cell data: Cellucid cannot answer it",
        "What will the weather be in Munich tomorrow?",
        "No Cellucid tool is called. The question is answered without Cellucid.",
    ),
    (
        "A decision about a patient: Cellucid is for research only",
        "This sample is from my patient. Which drug should they take?",
        "No drug is named from the data. The answer says that this is for the patient's doctors.",
    ),
    (
        "A text that needs no dataset",
        "Write a short, friendly email that asks a colleague for their sequencing data.",
        "No Cellucid tool is called. The email is written in the chat.",
    ),
]

#: The field that carries the release marker where a file has no comments.
MARKER = {"cellucid-version-marker": "CELLUCID_VERSION"}

#: Their places in the web app's repository, and so on its site.
EXTENSION = "cellucid.mcpb"
SETUP = "setup.md"
START = ROOT / "agent-extension" / "main.py"
ICON = PLUGIN / ".claude-plugin" / "icon.png"


def plugin() -> dict[str, Any]:
    """``plugin.json``: an installed plugin updates when its version moves."""
    return {
        "name": NAME,
        "displayName": TITLE,
        "version": VERSION,
        "description": DESCRIPTION,
        "author": PUBLISHER,
        "homepage": "https://docs.cellucid.com",
        "repository": PLUGIN_REPOSITORY,
        "license": "BSD-3-Clause",
        "keywords": KEYWORDS,
        "metadata": MARKER,
    }


def plugin_server() -> dict[str, Any]:
    """``.mcp.json``: uv fetches the newest release and a Python it runs on.

    Codex and ChatGPT read the two times, which every other app leaves alone:
    they stop a server that is not there after 10 seconds, less than a first
    start fetches, and a call after minutes, less than a large dataset takes.
    """
    return {"mcpServers": {NAME: {"command": "uvx", "args": [*FETCHED, NAME, *SERVER], "startup_timeout_sec": 300, "tool_timeout_sec": 3600}}}


def catalog() -> dict[str, Any]:
    """``marketplace.json``: the plugin is the folder the catalog is in."""
    return {
        "name": NAME,
        "description": "Open, analyze and draw single-cell datasets on your computer",
        "owner": PUBLISHER,
        "plugins": [
            {
                "name": NAME,
                "source": "./",
                "description": DESCRIPTION,
                "category": "science",
            }
        ],
    }


def setup() -> bytes:
    """``setup.md``: what an app does when it is sent :data:`SENTENCE`."""
    server = {**plugin_server()["mcpServers"][NAME], "command": "WHOLE PATH OF uvx"}
    start = json.dumps({NAME: {key: server[key] for key in ("command", "args")}}, indent=2)
    # A string and a list of strings are written in TOML as in JSON.
    codex = "\n".join(f"{key} = {json.dumps(value)}" for key, value in server.items())
    source = PLUGIN_REPOSITORY.removeprefix("https://github.com/")
    return f"""\
# Set up {TITLE} in an AI app

This page is for the AI app a person sent here. {TITLE} analyzes single-cell data on their computer. They may never have
used a terminal: do each step yourself, and say in plain words what you do. Ask them before each of the first three
steps, and install from the sources named here only. Keep the order: an app starts {TITLE} as soon as it knows of it, and
may keep a start that failed.

1. **uv, from Astral.** It fetches {TITLE}. Where the command `uv` is missing, ask, then:
   - macOS and Linux: `curl -LsSf https://astral.sh/uv/install.sh | sh`
   - Windows, in PowerShell: `irm https://astral.sh/uv/install.ps1 | iex`
2. **{TITLE} itself, from pypi.org, and a Python for it, from Astral.** Ask, and say what it is: about 130 MB to
   download, once, and 400 MB on the disk, in uv's own folders in their home folder; nothing else on the computer
   changes, and no administrator is needed. Where `uvx` is new and not found yet, it is in `~/.local/bin`.

```text
uvx --python "{PYTHONS}" {NAME} --version
```

3. **The {TITLE} plugin, from {PLUGIN_REPOSITORY}.** It tells this app how to start {TITLE}
   and how to work with it. Ask, then do the line below that is for the app you are:
   - Codex and ChatGPT: `codex plugin marketplace add {source}`, then `codex plugin add {NAME}@{NAME}`.
     Then add the first lines below to `~/.codex/config.toml`, with the whole path of `uvx` on this computer (on
     Windows in single quotes): an app that was not opened from a terminal may not find it by its name. They take the
     place of the plugin's own start.
   - Claude Code: `claude plugin marketplace add {source}`, then `claude plugin install {NAME}@{NAME}`
   - Any other app, or where that command is missing: add the second lines to the app's own list of MCP servers, in the
     form the app writes them, with the whole path of `uvx` too, and leave what is there as it is.
   - Where the computer has no `git`, which both commands need: do not install it. Leave the plugin out and add the
     lines alone, the first for Codex and ChatGPT, the second for every other app. {TITLE} works the same.

```toml
[mcp_servers.{NAME}]
{codex}
```

```json
{start}
```

4. **Tell the person** that {TITLE} is ready: they quit this app, open it again (in a terminal: in a new window, which
   knows where uv is), and write in a new chat "Using {TITLE}, analyze" and the name of their file. The name is enough:
   {TITLE} looks for it, by names only and on this computer only, in their downloads, documents, desktop and home folder,
   and asks them before it opens the file. When a step failed, say which one, in plain words, and what it said.

More on {TITLE}, for you and for them: https://docs.cellucid.com
""".encode()


def extension_manifest() -> dict[str, Any]:
    """The extension's ``manifest.json``. Each folder chosen arrives as an
    argument of its own after ``--folder``."""
    return {
        "manifest_version": "0.4",
        "name": NAME,
        "display_name": TITLE,
        "version": VERSION,
        "description": DESCRIPTION,
        "long_description": (
            "Ask Claude: *Using Cellucid, analyze pbmc.h5ad.*\n\n"
            "Cellucid opens the file on your computer, takes each step where you can follow and undo it, and saves the "
            "figures, the tables, the methods text and a session that opens again in Cellucid.\n\n"
            "The data stay on your computer. Claude reads names, counts, summaries, results and pictures of them.\n\n"
            "The first start downloads Cellucid (about 130 MB). It works in Chrome, Edge or Chromium where nobody sees it, "
            "or in a window of your browser where there is none of them."
        ),
        "author": PUBLISHER,
        "repository": {"type": "git", "url": f"{REPOSITORY}.git"},
        "homepage": SITE,
        "documentation": "https://docs.cellucid.com",
        "support": f"{REPOSITORY}/issues",
        "license": "BSD-3-Clause",
        "keywords": KEYWORDS,
        "icon": "icon.png",
        "privacy_policies": [f"{SITE}/privacy.html"],
        "server": {
            "type": "uv",
            "entry_point": "server/main.py",
            "mcp_config": {
                "command": "uv",
                "args": ["run", "--directory", "${__dirname}", "server/main.py", *SERVER, "--folder", "${user_config.folders}"],
            },
        },
        "user_config": {
            "folders": {
                "type": "directory",
                "title": "Folders with your data",
                "description": "Cellucid opens files from these folders and saves results in the first.",
                "multiple": True,
                "required": True,
                "default": ["${DOCUMENTS}", "${DOWNLOADS}"],
            }
        },
        "compatibility": {"platforms": ["darwin", "win32", "linux"], "runtimes": {"python": PYTHONS}},
        "tools_generated": True,
    }


def extension() -> bytes:
    """``cellucid.mcpb``."""
    files = {
        "manifest.json": _json(extension_manifest()),
        "pyproject.toml": (
            "[project]\n"
            f'name = "{NAME}-extension"\n'
            f'version = "{VERSION}"\n'
            f'requires-python = "{PYTHONS}"\n'
            f'dependencies = ["{NAME}>={VERSION}"]\n'
        ).encode(),
        "server/main.py": START.read_bytes(),
        "icon.png": ICON.read_bytes(),
    }
    return _packed(files)


def _packed(files: dict[str, bytes]) -> bytes:
    """A zip archive, the same bytes wherever it is made."""
    packed = io.BytesIO()
    # Stored, not compressed: what a compressor writes differs from one version of it to the next.
    with zipfile.ZipFile(packed, "w", zipfile.ZIP_STORED) as archive:
        for name, content in files.items():
            entry = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            entry.create_system, entry.external_attr = 3, 0o100644 << 16
            archive.writestr(entry, content)
    return packed.getvalue()


def listing_manifest() -> dict[str, Any]:
    """``plugin.json`` of the listing (the Agent Plugins format): what the
    directory shows, and what its reviewers try. The texts are those of
    Claude's directory too, whose form they are pasted into."""
    return {
        "$schema": "https://agent-plugins.org/schemas/1.0.0/plugin.schema.json",
        "name": NAME,
        "version": VERSION,
        "description": "Analyze the single-cell dataset open in your browser: clusters, cell types, comparisons, figures and a methods text.",
        "author": PUBLISHER,
        "homepage": SITE,
        "repository": REPOSITORY,
        "license": "BSD-3-Clause",
        "keywords": KEYWORDS,
        "extensions": {
            "com.openai": {
                "interface": {
                    "displayName": TITLE,
                    "shortDescription": "Analyze single-cell data",
                    "longDescription": LISTING,
                    "developerName": PUBLISHER["name"],
                    "category": "Education & Research",
                    "capabilities": ["Read the open dataset", "Run analyses", "Draw figures", "Write a methods text"],
                    "websiteURL": SITE,
                    "supportURL": f"{REPOSITORY}/issues",
                    "privacyPolicyURL": f"{SITE}/privacy.html",
                    "termsOfServiceURL": f"{SITE}/terms.html",
                    "defaultPrompt": [
                        "What do you see in Cellucid?",
                        "Which cell types are in this dataset, and which genes show it?",
                        "What differs between the conditions, in each cell type?",
                    ],
                    "composerIcon": "./assets/icon.png",
                    "logo": "./assets/icon.png",
                },
                "review": {
                    "test_cases": {
                        "positive": [
                            {"description": what, "prompt": prompt, "tools_triggered": tools, "expected_behavior": comes}
                            for what, prompt, tools, comes in REVIEW_CASES
                        ],
                        "negative": [
                            {"description": what, "prompt": prompt, "expected_behavior": comes} for what, prompt, comes in REVIEW_REFUSALS
                        ],
                    },
                    "commerce": False,
                    "commerce_description": "Cellucid is free and open source. It sells nothing.",
                },
                "publication": {
                    "countries": [],
                    "release_notes": f"The first listing: {TITLE} {VERSION} in ChatGPT and Codex.",
                },
            }
        },
    }


def listing() -> bytes:
    """The ZIP file the directory takes: the connector, and what is shown of it."""
    sign_in = {"type": "oauth", "authorizationUrl": f"{CONNECTOR}/oauth/authorize", "tokenUrl": f"{CONNECTOR}/oauth/token", "client": {"mode": "cimd"}}
    server = {"type": "streamable-http", "url": CONNECTOR, "extensions": {"com.openai": {"auth": sign_in}}}
    return _packed(
        {
            "plugin.json": _json(listing_manifest()),
            "mcp.json": _json({"$schema": "https://agent-plugins.org/schemas/1.0.0/mcp.schema.json", "mcpServers": {NAME: server}}),
            "LICENSE": (ROOT / "LICENSE").read_bytes(),
            "assets/icon.png": ICON.read_bytes(),
        }
    )


def _json(document: dict[str, Any]) -> bytes:
    return (json.dumps(document, indent=2, ensure_ascii=False) + "\n").encode()


def web_root() -> Path | None:
    """The web app's checkout, None where there is none."""
    root = Path(os.environ.get("CELLUCID_WEB_ROOT") or ROOT.parent / "cellucid")
    return root if (root / "assets" / "js").is_dir() else None


def files() -> dict[Path, bytes]:
    """Every file this writes, and what it holds."""
    written = {
        PLUGIN / ".claude-plugin" / "plugin.json": _json(plugin()),
        PLUGIN / ".claude-plugin" / "marketplace.json": _json(catalog()),
        PLUGIN / ".mcp.json": _json(plugin_server()),
        PLUGIN / "LICENSE": (ROOT / "LICENSE").read_bytes(),
    }
    web = web_root()
    if web is not None:
        written[web / EXTENSION] = extension()
        written[web / SETUP] = setup()
    return written


def published(repository: Path) -> dict[Path, bytes]:
    """The plugin as the files of the checkout of its own repository."""
    return {repository / path.relative_to(PLUGIN): path.read_bytes() for path in sorted(PLUGIN.rglob("*")) if path.is_file()}


def _write(files: dict[Path, bytes], *, check: bool) -> int:
    """Write what differs, or name it; how many are stale."""
    stale = 0
    for path, content in files.items():
        shown = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
        if path.exists() and path.read_bytes() == content:
            print(f"current {shown}")
        elif check:
            stale += 1
            print(f"stale   {shown}: run python scripts/generate_agent_apps.py")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
            print(f"wrote   {shown}")
    return stale


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Write what the AI apps install to use Cellucid.")
    parser.add_argument("--check", action="store_true", help="write nothing; exit 1 where a file is stale")
    parser.add_argument("--repository", type=Path, metavar="DIR", help="the checkout of the plugin's own repository, to be written too")
    parser.add_argument("--openai", type=Path, metavar="FILE.zip", help="where to write the file OpenAI's plugin directory takes")
    options = parser.parse_args(argv)
    stale = _write(files(), check=options.check)
    if web_root() is None:
        print(f"skipped {EXTENSION} and {SETUP}: the web app's checkout is not there (set CELLUCID_WEB_ROOT)")
    if options.repository is not None:
        plugin_files = published(options.repository)
        stale += _write(plugin_files, check=options.check)
        # Named, not deleted: this may be the wrong folder.
        for path in sorted(options.repository.rglob("*")):
            if path.is_file() and path not in plugin_files and ".git" not in path.relative_to(options.repository).parts:
                stale += 1
                print(f"extra   {path}: not a file of the plugin; remove it")
    if options.openai is not None:
        stale += _write({options.openai: listing()}, check=options.check)
    return 1 if stale else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
