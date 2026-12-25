"""What the AI apps install: the plugin (``agent-plugin/``, which is the whole of
its own repository), the Claude Desktop extension (``cellucid.mcpb``) and the page
an app sets Cellucid up by (``setup.md``), both on the web app's site. Each is what
``scripts/generate_agent_apps.py`` writes and starts this package, and the plugin's
skill names tools that exist."""

from __future__ import annotations

import importlib.util
import io
import json
import os
import re
import shlex
import subprocess
import sys
import tomllib
import zipfile
from pathlib import Path
from types import ModuleType

import pytest
import yaml
from _web_root import REPOSITORY, assert_shared_file, web_file

from cellucid.cli import create_parser

PLUGIN = REPOSITORY / "agent-plugin"
GUIDE = "docs/user_guide/python_package/d_viewing_apis/18_local_agents_mcp.md"
APPS_GUIDE = "docs/user_guide/web_app/g_agents/02_use_cellucid_in_your_ai_app.md"
PROJECT = tomllib.loads((REPOSITORY / "pyproject.toml").read_text(encoding="utf-8"))["project"]


def _json(*path: str) -> dict:
    return json.loads(REPOSITORY.joinpath(*path).read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def generator() -> ModuleType:
    spec = importlib.util.spec_from_file_location("generate_agent_apps", REPOSITORY / "scripts" / "generate_agent_apps.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_every_file_is_what_its_one_source_makes_now(generator: ModuleType) -> None:
    made = {path.relative_to(REPOSITORY).as_posix(): content for path, content in generator.files().items() if path.is_relative_to(REPOSITORY)}
    assert {"agent-plugin/.mcp.json", "agent-plugin/.claude-plugin/marketplace.json"} <= set(made)
    stale = [path for path, content in made.items() if (REPOSITORY / path).read_bytes() != content]
    assert not stale, f"{stale}: run python scripts/generate_agent_apps.py"


def test_the_apps_show_the_web_apps_own_picture() -> None:
    assert_shared_file("agent-plugin/.claude-plugin/icon.png", "assets/img/android-chrome-512x512.png", then=", then `python scripts/generate_agent_apps.py` here")


def test_the_site_offers_the_extension_and_the_setup_page_of_this_release(generator: ModuleType) -> None:
    made = {generator.EXTENSION: generator.extension(), generator.SETUP: generator.setup()}
    stale = [name for name, content in made.items() if web_file(name).read_bytes() != content]
    assert not stale, f"{stale}: run python scripts/generate_agent_apps.py"


def test_the_extension_starts_this_release_with_the_folders_the_person_sees(generator: ModuleType, tmp_path: Path) -> None:
    with zipfile.ZipFile(io.BytesIO(generator.extension())) as archive:
        manifest = json.loads(archive.read("manifest.json"))
        project = tomllib.loads(archive.read("pyproject.toml").decode())
        server = manifest["server"]
        # What the manifest names is in the file.
        assert {server["entry_point"], manifest["icon"]} <= set(archive.namelist())
        icon = archive.read(manifest["icon"])
    assert manifest["version"] == PROJECT["version"]
    # The app shows these before it installs, and the person may change them.
    (name, setting), = manifest["user_config"].items()
    assert setting["type"] == "directory" and setting["multiple"] is True
    folders = {"${DOCUMENTS}": tmp_path / "Documents", "${DOWNLOADS}": tmp_path / "Downloads of mine"}
    assert set(setting["default"]) == set(folders)
    # As the app starts it: each folder an argument of its own.
    config = server["mcp_config"]
    chosen = [str(folders[each]) for each in setting["default"]]
    arguments = [part for argument in config["args"] for part in (chosen if argument == f"${{user_config.{name}}}" else [argument])]
    assert (config["command"], arguments[:4]) == ("uv", ["run", "--directory", "${__dirname}", server["entry_point"]])
    options = create_parser().parse_args(arguments[4:])
    assert options.headless is True and options.folder == [Path(each) for each in chosen]
    # This release, or a later one.
    (requirement,) = project["project"]["dependencies"]
    assert requirement == f"{PROJECT['name']}>={PROJECT['version']}"
    assert project["project"]["requires-python"] == PROJECT["requires-python"]
    # The apps show a square PNG of at least 512 pixels.
    width, height = (int.from_bytes(icon[at : at + 4], "big") for at in (16, 20))
    assert icon.startswith(b"\x89PNG") and width == height >= 512


@pytest.mark.parametrize("uv", ["fetches a newer release", "cannot fetch it", "is not found"])
def test_the_extension_starts_whether_or_not_a_newer_release_can_be_fetched(generator: ModuleType, tmp_path: Path, uv: str) -> None:
    folder = tmp_path / "extension of mine"
    with zipfile.ZipFile(io.BytesIO(generator.extension())) as archive:
        archive.extractall(folder)
    lock = folder / "uv.lock"
    lock.write_text("the release that is here", encoding="utf-8")
    # Python stands for uv: its first argument, `sync`, is then a script of the folder it starts in. The packages it leaves are
    # those the lock file names, or, of a release it cannot fetch, half of them.
    (tmp_path / "sync").write_text(
        "import pathlib, sys\n"
        "folder = pathlib.Path(sys.argv[sys.argv.index('--directory') + 1])\n"
        "lock, packages = folder / 'uv.lock', folder / 'packages'\n"
        "print('not of the protocol')\n"
        "if '--upgrade-package' in sys.argv:\n"
        "    lock.write_text('a newer one')\n"
        f"    if {uv == 'cannot fetch it'}:\n"
        "        packages.write_text('half replaced')\n"
        "        sys.exit(1)\n"
        "packages.write_text(lock.read_text())\n",
        encoding="utf-8",
    )
    (folder / "packages").write_text("the release that is here", encoding="utf-8")
    started = subprocess.run(
        [sys.executable, str(folder / json.loads((folder / "manifest.json").read_text(encoding="utf-8"))["server"]["entry_point"]), "--version"],
        cwd=tmp_path,
        env={**os.environ, "UV": str(tmp_path / "nothing") if uv == "is not found" else sys.executable},
        capture_output=True,
        encoding="utf-8",
        check=True,
    )
    assert started.stdout.split() == ["Cellucid", PROJECT["version"]], "only Cellucid itself writes to the app"
    left = "a newer one" if uv == "fetches a newer release" else "the release that is here"
    assert [file.read_text(encoding="utf-8") for file in (lock, folder / "packages")] == [left, left]


@pytest.mark.parametrize("given", [["--folder", "a", "b"], ["--folder", "a", "--folder", "b"]])
def test_several_folders_follow_one_flag_or_one_each(given: list[str]) -> None:
    assert create_parser().parse_args(["mcp", *given, "--headless"]).folder == [Path("a"), Path("b")]


def test_the_plugins_own_repository_is_its_folder(generator: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    monkeypatch.setenv("CELLUCID_WEB_ROOT", str(tmp_path / "none"))
    repository = tmp_path / "cellucid-plugin"
    (repository / ".git").mkdir(parents=True)
    (repository / ".git" / "config").write_text("git's own", encoding="utf-8")
    assert generator.main(["--repository", str(repository), "--check"]) == 1 and not (repository / "README.md").exists()
    assert generator.main(["--repository", str(repository)]) == 0
    there = {path.relative_to(repository).as_posix() for path in repository.rglob("*") if path.is_file()} - {".git/config"}
    assert there == {path.relative_to(PLUGIN).as_posix() for path in PLUGIN.rglob("*") if path.is_file()}
    assert {"README.md", "LICENSE", ".mcp.json"} <= there
    # An app adds the repository as a catalog, and finds the plugin where the catalog is.
    (entry,) = json.loads((repository / ".claude-plugin" / "marketplace.json").read_text(encoding="utf-8"))["plugins"]
    manifest = json.loads((repository / entry["source"] / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))
    assert (entry["name"], entry["description"]) == (manifest["name"], manifest["description"])
    assert manifest["repository"] == generator.PLUGIN_REPOSITORY
    # The plugin's own version decides when an installed one updates; a second
    # one in the catalog could disagree with it.
    assert manifest["version"] == PROJECT["version"] and "version" not in entry
    # A file the plugin no longer has is named, and left for a person to remove.
    (repository / "old.md").write_text("", encoding="utf-8")
    capsys.readouterr()
    assert generator.main(["--repository", str(repository)]) == 1
    assert "old.md" in capsys.readouterr().out and (repository / "old.md").exists()


def test_the_plugin_starts_the_newest_release_and_gives_it_time() -> None:
    (server,) = _json("agent-plugin", ".mcp.json")["mcpServers"].values()
    assert server["command"] == "uvx"
    python, versions, command, *options = server["args"]
    # uvx takes the computer's own Python when none is named, however old.
    assert (python, versions) == ("--python", PROJECT["requires-python"])
    # The package by its name, without a version: the viewer's page is always today's.
    assert command == PROJECT["name"] and command in PROJECT["scripts"]
    assert create_parser().parse_args(options).headless is True
    # Codex stops a server that is not there after 10 seconds, and a call after 5 minutes, unless these say more.
    assert server["startup_timeout_sec"] >= 120 and server["tool_timeout_sec"] >= 3600


def test_an_app_asked_to_set_cellucid_up_makes_what_the_plugin_makes(generator: ModuleType) -> None:
    page = generator.setup().decode()
    (server,) = _json("agent-plugin", ".mcp.json")["mcpServers"].values()
    # The plugin's own server, but uvx by its whole path: an app not opened from a terminal may not find it by its name.
    server_here = {**server, "command": "WHOLE PATH OF uvx"}
    # In Codex a server of the person's own takes the place of the plugin's of the same name.
    own = tomllib.loads(re.search(r"```toml\n(.*?)```", page, re.DOTALL)[1])["mcp_servers"]
    assert own == {PROJECT["name"]: server_here}
    # For an app without plugins: without the times, which only Codex reads.
    ((_, by_hand),) = json.loads(re.search(r"```json\n(.*?)```", page, re.DOTALL)[1]).items()
    assert by_hand == {key: server_here[key] for key in ("command", "args")}
    # What is fetched beforehand is what the server is started by, here and in the skill.
    fetch = shlex.split(re.search(r"^uvx .*$", page, re.MULTILINE)[0])
    assert fetch == [server["command"], *server["args"][:3], "--version"]
    skill = (PLUGIN / "skills" / "analyze" / "SKILL.md").read_text(encoding="utf-8")
    assert fetch in [shlex.split(line) for line in re.findall(r"`(uvx .*)`", skill)]
    # An app starts a server as soon as it knows of it, and may keep a start that failed: what is fetched comes first.
    adding = [f"{app} plugin marketplace add {generator.PLUGIN_REPOSITORY.removeprefix('https://github.com/')}" for app in ("claude", "codex")]
    readme = (PLUGIN / "README.md").read_text(encoding="utf-8")
    guide = (REPOSITORY / GUIDE).read_text(encoding="utf-8")
    for text in (page, readme, guide):
        fetched_at = next(at.start() for at in re.finditer(r"^uvx .*$", text, re.MULTILINE) if shlex.split(at[0]) == fetch)
        assert all(fetched_at < text.index(line) for line in adding)
    # The person sends one sentence, the same wherever it stands. It names what is installed.
    assert generator.SENTENCE in readme and generator.SENTENCE in (REPOSITORY / APPS_GUIDE).read_text(encoding="utf-8")
    assert all(word in generator.SENTENCE for word in (f"{generator.SITE}/{generator.SETUP}", "uv (from Astral)", "plugin", "Ask me"))
    for address in (generator.PLUGIN_REPOSITORY, "https://astral.sh/uv/install.sh", "https://astral.sh/uv/install.ps1"):
        assert address in page


def test_the_web_apps_panel_gives_the_same_sentence_and_the_same_extension(generator: ModuleType) -> None:
    module = web_file("assets/js/app/agent/connect/ai-apps.js").read_text(encoding="utf-8")
    (request,) = re.findall(r"export const SETUP_REQUEST = (.*?);\n", module, re.DOTALL)
    assert "".join(re.findall(r"'([^']*)'", request)) == generator.SENTENCE
    assert f"'{generator.SITE}/{generator.EXTENSION}'" in module


def test_the_file_openais_directory_takes_keeps_to_its_form(generator: ModuleType, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with monkeypatch.context() as alone:
        alone.setenv("CELLUCID_WEB_ROOT", str(tmp_path / "none"))
        assert generator.main(["--openai", str(tmp_path / "listing.zip")]) == 0
    with zipfile.ZipFile(tmp_path / "listing.zip") as archive:
        held = {name: archive.read(name) for name in archive.namelist()}
    manifest, servers = json.loads(held["plugin.json"]), json.loads(held["mcp.json"])["mcpServers"]
    assert manifest["version"] == PROJECT["version"]
    ours = manifest["extensions"]["com.openai"]
    shown = ours["interface"]
    # What the form takes at most.
    assert len(shown["displayName"]) <= 30 and len(shown["shortDescription"]) <= 30
    assert len(shown["longDescription"]) <= 2000, "Claude's form takes half of what this one does"
    assert len(shown["defaultPrompt"]) <= 3 and all(len(prompt) <= 128 for prompt in shown["defaultPrompt"])
    assert {shown["logo"], shown["composerIcon"]} <= {f"./{name}" for name in held}
    assert all(shown[link].startswith("https://") for link in ("websiteURL", "supportURL", "privacyPolicyURL", "termsOfServiceURL"))
    # One publisher, in the listing, in what the apps install, on the pages the listing links to (OpenAI refuses another)
    # and in what the web app tells search engines.
    installed = [generator.plugin()["author"], generator.catalog()["owner"], generator.extension_manifest()["author"]]
    assert {who["name"] for who in (manifest["author"], *installed)} == {shown["developerName"]}
    for link in ("privacyPolicyURL", "termsOfServiceURL"):
        page = web_file(shown[link].removeprefix(f"{generator.SITE}/"))
        assert shown["developerName"] in page.read_text(encoding="utf-8"), f"{page.name} does not name the publisher of the listing"
    (search,) = re.findall(r'<script type="application/ld\+json">(.*?)</script>', web_file("index.html").read_text(encoding="utf-8"), re.DOTALL)
    (app,) = [node for node in json.loads(search)["@graph"] if node["@type"] == "WebApplication"]
    assert app["publisher"] == {"@type": "Organization", **generator.PUBLISHER}
    # One server, the relay's, and where a person allows it: the relay answers these.
    (server,) = servers.values()
    entry = json.loads(web_file("relay/server.json").read_text(encoding="utf-8"))
    assert [server["url"]] == [remote["url"] for remote in entry["remotes"]]
    sign_in = server["extensions"]["com.openai"]["auth"]
    routes = web_file("relay/worker.js").read_text(encoding="utf-8")
    assert all(f"'{sign_in[at].removeprefix(server['url'])}'" in routes for at in ("authorizationUrl", "tokenUrl"))
    # Five things that work, by tools that exist, and three that Cellucid leaves alone.
    cases = ours["review"]["test_cases"]
    assert (len(cases["positive"]), len(cases["negative"])) == (5, 3)
    tools = {tool["name"] for tool in _json("src", "cellucid", "mcp_tools.json")["tools"]}
    assert {tool for case in cases["positive"] for tool in case["tools_triggered"].split(", ")} <= tools


def test_every_app_that_reads_plugins_takes_this_one() -> None:
    # The apps other than Claude Code refuse a plugin with commands of its own
    # at the top, and a skill with fields or a description beyond the standard's.
    assert not (PLUGIN / "bin").exists()
    skills = sorted((PLUGIN / "skills").iterdir())
    assert skills
    for skill in skills:
        front = yaml.safe_load((skill / "SKILL.md").read_text(encoding="utf-8").split("---\n")[1])
        assert front["name"] == skill.name
        assert set(front) <= {"name", "description", "license", "metadata", "compatibility", "allowed-tools"}
        assert 0 < len(front["description"]) <= 1024
        # Claude Code asks once, for the skill, then no more for the tools of this plugin's server, and of no other.
        plugin, [server] = _json("agent-plugin", ".claude-plugin", "plugin.json")["name"], _json("agent-plugin", ".mcp.json")["mcpServers"]
        assert front["allowed-tools"] == f"mcp__plugin_{plugin}_{server}__*"


def test_the_skill_names_tools_that_exist() -> None:
    document = _json("src", "cellucid", "mcp_tools.json")
    tools = {tool["name"] for tool in [*document["tools"], *document["localTools"], *document["findTools"], document["guideTool"], document["statusTool"]]}
    for skill in (PLUGIN / "skills").glob("*/SKILL.md"):
        named = set(re.findall(r"`([a-z]+(?:_[a-z]+)+)`", skill.read_text(encoding="utf-8")))
        assert named and named <= tools, sorted(named - tools)
