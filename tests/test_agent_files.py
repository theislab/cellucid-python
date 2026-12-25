"""What an agent may open and where its results go (:mod:`cellucid._agent_files`)."""

from __future__ import annotations

import contextlib
import os
import stat
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from _refusals import refused
from _shut_folder import CAN_BE_SHUT, shut_folder

from cellucid import _agent_search
from cellucid._agent_files import (
    RESULTS_NAME,
    AgentFiles,
    AgentFilesError,
    folder_worked_in,
    usual_folders,
)
from cellucid._agent_search import Found, look_for
from cellucid._owners import owner_tag
from cellucid._whole_file import WriteError


@pytest.mark.core
def test_the_folder_worked_in_is_the_apps_project_and_never_the_home_folder_or_one_above(tmp_path: Path) -> None:
    home, project = tmp_path / "home", tmp_path / "home" / "study"
    project.mkdir(parents=True)
    where = lambda here, environment=None: folder_worked_in(environment or {}, here=here, home=home)  # noqa: E731
    assert where(home, {"CLAUDE_PROJECT_DIR": str(project)}) == project.resolve()
    assert where(project) == project.resolve()
    for nowhere in (home, tmp_path, Path(tmp_path.anchor)):
        assert where(nowhere) is None
    assert where(project, {"CLAUDE_PROJECT_DIR": str(home)}) is None, "an app opened in the home folder names no project"
    if os.name == "posix":
        assert where(Path("/usr/share")) is None


@pytest.mark.core
def test_only_what_the_person_named_is_allowed_with_links_followed(tmp_path: Path) -> None:
    study, other = tmp_path / "study", tmp_path / "study-2"
    study.mkdir()
    other.mkdir()
    (other / "b.h5ad").touch()
    files = AgentFiles([study])
    assert files.allows(files.named("a.h5ad")) and files.named("a.h5ad") == study.resolve() / "a.h5ad"
    assert files.allows(study.resolve())
    # A folder whose name starts as an allowed one's, a way out of it, and a link out of it are outside.
    outside = [str(other / "b.h5ad"), "../study-2/b.h5ad"]
    if os.name == "posix":
        (study / "link.h5ad").symlink_to(other / "b.h5ad")
        outside.append("link.h5ad")
    for path in outside:
        assert files.named(path) == (other / "b.h5ad").resolve() and not files.allows(files.named(path)), path
    files.allow(files.named(outside[0]))
    assert files.allows(files.existing(outside[-1])) and not files.allows(other.resolve()), "that file, and nothing beside it"
    with refused("agent-path-missing", AgentFilesError) as caught:
        files.existing("nothing.h5ad")
    assert str(study.resolve() / "nothing.h5ad") in str(caught.value)


@pytest.mark.core
def test_what_no_file_is_called_is_a_name_for_the_page(tmp_path: Path) -> None:
    study = tmp_path / "study"
    for place in (study / "pancreas" / "a.h5ad", study / "10.1234" / "b.h5ad", study / "2026" / "Retina.h5ad"):
        place.parent.mkdir(parents=True)
        place.touch()
    files = AgentFiles([study])
    for name in ("PBMC 3k", "GSE123456", " lung "):
        file, no_file = files.file_or_name(name)
        assert file is None and str(study.resolve()) in str(no_file), name
    for name in ("https://example.org/a.h5ad", "10.5281/zenodo.1234", "doi:10.5281/zenodo.1234"):
        assert files.file_or_name(name) == (None, None), name
    for path, place in {
        "pancreas": study / "pancreas",
        "retina": study / "2026" / "Retina.h5ad",
        "10.1234/b.h5ad": study / "10.1234" / "b.h5ad",
        "../lung": tmp_path / "lung",
        str(study / "lung"): study / "lung",
    }.items():
        assert files.file_or_name(path) == (place.resolve(), None), path
    for path in ("nothing.h5ad", "atlases/lung", "./lung"):
        with refused("agent-path-missing", AgentFilesError):
            files.file_or_name(path)


@pytest.mark.core
def test_a_path_is_looked_for_in_every_folder_and_named_by_its_place_there(tmp_path: Path) -> None:
    study, atlases = tmp_path / "study", tmp_path / "atlases"
    for place in (study / "a.h5ad", study / "both.h5ad", atlases / "lung" / "b.h5ad", atlases / "both.h5ad", tmp_path / "alone.h5ad"):
        place.parent.mkdir(parents=True, exist_ok=True)
        place.touch()
    files = AgentFiles([study, atlases])
    files.allow((tmp_path / "alone.h5ad").resolve())
    names = {
        study / "a.h5ad": "a.h5ad",
        atlases / "lung" / "b.h5ad": "lung/b.h5ad",
        # Two folders hold one of this name: the second's is named with its folder.
        study / "both.h5ad": "both.h5ad",
        atlases / "both.h5ad": "atlases/both.h5ad",
        tmp_path / "alone.h5ad": "alone.h5ad",
    }
    for place, name in names.items():
        assert files.name_of(place.resolve()) == name
        assert files.named(name) == place.resolve(), "found again by its name"
    assert files.named("nothing.h5ad") == study.resolve() / "nothing.h5ad"


def _made(*places: Path) -> None:
    for place in places:
        place.parent.mkdir(parents=True, exist_ok=True)
        place.touch()


@pytest.mark.core
def test_a_dataset_is_found_by_its_name_however_deep_in_the_folders(tmp_path: Path) -> None:
    study, downloads = tmp_path / "study", tmp_path / "downloads"
    _made(
        study / "2026" / "runs" / "PBMC.h5ad",
        study / "2026" / "runs" / "pbmc.csv",
        study / "2026" / "mu\u0308de.h5ad",  # as a Mac's older disk writes an umlaut
        study / "2026" / "atlas.zarr" / "zarr.json",
        study / "2026" / "atlas.zarr" / "inside.h5ad",
        study / "sample 1" / "matrix.mtx.gz",
        study / "2026" / "plans" / "notes.txt",
        study / ".trash" / "deleted.h5ad",
        downloads / "new" / "liver.zarr.zip",
        downloads / "new" / "monday.cellucid-session",
        downloads / "near.h5ad",
        study / "old" / "near.h5ad",
    )
    files = AgentFiles([study, downloads])
    for name, place in {
        "PBMC.h5ad": study / "2026" / "runs" / "PBMC.h5ad",
        "pbmc.H5AD": study / "2026" / "runs" / "PBMC.h5ad",
        "pbmc": study / "2026" / "runs" / "PBMC.h5ad",
        "runs/pbmc.h5ad": study / "2026" / "runs" / "PBMC.h5ad",
        "m\u00fcde": study / "2026" / "mu\u0308de.h5ad",
        "atlas": study / "2026" / "atlas.zarr",
        "sample 1": study / "sample 1",
        "liver": downloads / "new" / "liver.zarr.zip",
        # What lies in a folder itself is meant before any of that name deeper.
        "near.h5ad": downloads / "near.h5ad",
    }.items():
        assert files.meant(name) == place.resolve(), name
    assert files.meant("monday", session=True) == (downloads / "new" / "monday.cellucid-session").resolve()
    # Inside a store, hidden, a folder that is no dataset, a saved session, and a folder of another name.
    for name in ("inside.h5ad", "deleted.h5ad", "plans", "monday", "2025/pbmc.h5ad"):
        with refused("agent-path-missing", AgentFilesError):
            files.meant(name)


@pytest.mark.core
def test_of_several_of_a_name_the_person_is_asked_and_an_agent_reads_of_no_other_file(tmp_path: Path) -> None:
    study = tmp_path / "study"
    _made(study / "a" / "pbmc.h5ad", study / "b" / "pbmc.h5ad", study / "b" / "patients-by-name.h5ad", tmp_path / "second" / "both.h5ad", study / "both.h5ad")
    files = AgentFiles([study, tmp_path / "second"])
    for name, places in {
        "pbmc.h5ad": [study / "a" / "pbmc.h5ad", study / "b" / "pbmc.h5ad"],
        "both.h5ad": [study / "both.h5ad", tmp_path / "second" / "both.h5ad"],
    }.items():
        with refused("agent-path-several", AgentFilesError) as caught:
            files.meant(name)
        assert all(str(place.resolve()) in str(caught.value) for place in places) and "patients" not in str(caught.value)
    # A whole path is its own word; a wrong one hears what is called so.
    assert files.meant(str(study / "b" / "pbmc.h5ad")) == (study / "b" / "pbmc.h5ad").resolve()
    with refused("agent-path-missing", AgentFilesError) as caught:
        files.existing(str(study / "pbmc.h5ad"))
    assert str((study / "a" / "pbmc.h5ad").resolve()) in str(caught.value)
    # Not there: which folders, and how another is allowed in the person's app.
    for agent, how in {"Codex": "open Codex in the folder", "Claude Desktop": "Settings > Extensions > Cellucid"}.items():
        files.agent = agent
        with refused("agent-path-missing", AgentFilesError) as caught:
            files.meant("nothing.h5ad")
        assert how in str(caught.value) and str(study.resolve()) in str(caught.value) and "patients" not in str(caught.value)
        assert how in files.not_allowed([tmp_path])


@pytest.mark.core
def test_where_the_person_named_no_folder_a_file_is_found_where_people_keep_theirs_and_allowed_by_their_word(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    home, project = tmp_path / "home", tmp_path / "home" / "project"
    _made(
        home / "Downloads" / "new" / "pbmc.h5ad", home / "Documents" / "liver.h5ad", home / "at-home.h5ad", home / "Music" / "song.h5ad",
        project / "liver.h5ad",
    )  # fmt: skip
    monkeypatch.setattr(Path, "home", lambda: home)
    usual = usual_folders({}, home=home)
    assert usual == [(home / name).resolve() for name in ("Downloads", "Documents")], "those that are there"
    files = AgentFiles([], usual=lambda: usual)
    pbmc = (home / "Downloads" / "new" / "pbmc.h5ad").resolve()
    assert files.meant("pbmc") == pbmc and files.outside(pbmc) == [pbmc], "found, and not allowed by that"
    with refused("agent-path-missing", AgentFilesError):
        files.kept("pbmc.h5ad")
    # An agent that made a whole path of the name means the file too; of a path elsewhere nothing is said before it is allowed.
    assert files.meant(str(home / "pbmc.h5ad")) == files.meant(str(home / "Downloads" / "pbmc.h5ad")) == pbmc
    assert files.meant(str(home / "Music" / "pbmc.h5ad")) == home / "Music" / "pbmc.h5ad"
    # The home folder holds everything: what lies in it is found, what lies deeper is not looked at.
    assert files.meant("at-home.h5ad") == (home / "at-home.h5ad").resolve()
    with refused("agent-path-missing", AgentFilesError) as caught:
        files.meant("song.h5ad")
    assert all(str(folder) in str(caught.value) for folder in usual) and "none yet" not in str(caught.value) and "Music" not in str(caught.value)
    # The first dataset allowed brings the folder of its results, which is not made before one is written.
    beside = files.results_beside(pbmc)
    assert beside == pbmc.parent / RESULTS_NAME
    files.allow(pbmc)
    files.allow_results(beside)
    assert files.results == beside and files.allows(beside / "table.csv") and not beside.exists() and files.results_beside(pbmc) is None
    assert not files.allows(pbmc.parent / "patients.h5ad")
    # What lies in the folder worked in comes first, and is not asked about.
    files = AgentFiles([project], usual=lambda: usual)
    assert files.meant("liver") == (project / "liver.h5ad").resolve() and files.meant("pbmc") == pbmc
    assert files.results_beside(pbmc) is None, "the folder worked in takes the results"


@pytest.mark.core
@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="how a Linux desktop writes them down")
def test_the_usual_folders_are_those_a_linux_desktop_names_in_the_persons_language(tmp_path: Path) -> None:
    (tmp_path / "T\u00e9l\u00e9chargements").mkdir()
    (tmp_path / ".config").mkdir()
    (tmp_path / "scans").mkdir()
    lines = ['XDG_DOWNLOAD_DIR="$HOME/T\u00e9l\u00e9chargements"', 'XDG_DESKTOP_DIR="$HOME/"', f'XDG_DOCUMENTS_DIR="{tmp_path / "scans"}"', 'XDG_MUSIC_DIR="$HOME/Music"']
    (tmp_path / ".config" / "user-dirs.dirs").write_text("\n".join(lines), encoding="utf-8")
    assert usual_folders({}, home=tmp_path) == [(tmp_path / name).resolve() for name in ("T\u00e9l\u00e9chargements", "scans")]


@pytest.mark.core
def test_a_search_ends_in_time_and_says_so_and_a_link_out_stays_outside(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _made(tmp_path / "study" / "deep" / "a.h5ad", tmp_path / "other" / "b.h5ad")
    assert look_for("a.h5ad", [tmp_path / "study"], seconds=-1) == ([], False, 0)
    assert look_for("a.h5ad", [tmp_path / "study"]) == ([tmp_path / "study" / "deep" / "a.h5ad"], True, 2)
    assert look_for("a.h5ad", [], flat=[tmp_path / "study"]) == ([], True, 1), "only what lies in it"
    with monkeypatch.context() as patch:
        patch.setattr(_agent_search, "look_for", lambda *args, **options: Found([], False, 1200))
        with refused("agent-path-missing", AgentFilesError) as caught:
            AgentFiles([tmp_path / "study"], usual=lambda: [tmp_path / "other"]).meant("a.h5ad")
        assert "2,400" in str(caught.value), "how much of the folders was seen"
    if os.name == "posix":
        (tmp_path / "study" / "deep" / "b.h5ad").symlink_to(tmp_path / "other" / "b.h5ad")
        (tmp_path / "study" / "deep" / "folder").symlink_to(tmp_path / "other")
        (tmp_path / "study" / "deep" / "round").symlink_to(tmp_path / "study")
        files = AgentFiles([tmp_path / "study"])
        assert files.meant("b.h5ad") == (tmp_path / "other" / "b.h5ad").resolve()
        assert files.outside(files.meant("b.h5ad")) == [(tmp_path / "other" / "b.h5ad").resolve()]


@pytest.mark.core
def test_a_name_is_a_path_when_it_is_written_as_one(tmp_path: Path) -> None:
    (tmp_path / "pancreas").mkdir()
    (tmp_path / "refs").mkdir()
    (tmp_path / "refs" / "trial.h5ad").touch()
    files = AgentFiles([tmp_path])
    assert files.written_as_path("refs/trial.h5ad") == (tmp_path / "refs" / "trial.h5ad").resolve()
    assert files.written_as_path("./pancreas") == (tmp_path / "pancreas").resolve()
    # A whole path is one whether or not something is there: the person is asked before that is said.
    assert files.written_as_path(str(tmp_path / "nothing.h5ad")) == (tmp_path / "nothing.h5ad").resolve()
    # A sample of a folder's name, an accession, a DOI, a web address, and an address of a host's own.
    for name in ("pancreas", "GSE123456", "10.1038/s41586-024", "https://example.org/a.h5ad", "gh:theislab/data", "trial.h5ad", ""):
        assert files.written_as_path(name) is None, name


@pytest.mark.core
@pytest.mark.skipif(os.name != "posix", reason="symbolic links")
def test_a_link_inside_a_datasets_folder_is_followed_too(tmp_path: Path) -> None:
    """A chunk of a Zarr store, or a matrix of a folder of files, that is a link to a file elsewhere."""
    study, other = tmp_path / "study", tmp_path / "other"
    store = study / "cells.zarr"
    (store / "obs" / "code" / "c").mkdir(parents=True)
    (other / "deep").mkdir(parents=True)
    (other / "secret.txt").touch()
    (other / "deep" / "more.txt").touch()
    (study / "shared").mkdir()
    (store / "zarr.json").touch()
    files = AgentFiles([study])
    path = files.named("cells.zarr")
    (store / "obs" / "names").symlink_to(study / "shared")
    (study / "shared" / "back").symlink_to(store)
    assert files.outside(path) == [], "a link that stays in the folders is no way out, and one that goes round ends"
    (store / "obs" / "code" / "c" / "0").symlink_to(other / "secret.txt")
    (study / "shared" / "1").symlink_to(other / "deep")
    assert files.outside(path) == [(other / "deep").resolve(), (other / "secret.txt").resolve()]
    for target in files.outside(path):
        files.allow(target)
    assert files.outside(path) == []
    assert files.outside(files.named(str(other))) == [other.resolve()], "not looked into before it is allowed"


@pytest.mark.core
def test_a_folder_that_stands_for_another_is_no_way_out(tmp_path: Path) -> None:
    """A link to a folder; on Windows a junction, which needs no right to make and is no symbolic link."""
    study, other = tmp_path / "study", tmp_path / "other"
    (study / "cells.zarr").mkdir(parents=True)
    other.mkdir()
    (other / "secret.h5ad").touch()
    way = study / "cells.zarr" / "obs"
    if sys.platform == "win32":
        import _winapi

        _winapi.CreateJunction(str(other), str(way))
        _winapi.CreateJunction(str(study), str(study / "round"))
    else:
        way.symlink_to(other)
        (study / "round").symlink_to(study)
    files = AgentFiles([study])
    assert files.outside(files.named("cells.zarr")) == [other.resolve()]
    assert files.outside(files.named(str(way))) == [other.resolve()]
    assert look_for("secret.h5ad", [study]) == ([], True, 1), "neither followed out nor round"


@pytest.mark.core
@pytest.mark.skipif(not CAN_BE_SHUT, reason="no folder is shut to root")
def test_a_results_folder_nobody_may_write_in_is_said_before_the_work(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    files = AgentFiles([])
    for windows in (False, True):
        with shut_folder(tmp_path / "shut") as shut, monkeypatch.context() as patch:
            if windows:
                # What os.access says of such a folder there: it reads the read-only mark, not who may write.
                patch.setattr(sys, "platform", "win32")
                patch.setattr(os, "access", lambda path, mode: True)
            with refused("write-not-allowed", WriteError):
                files.choose_results(shut)
        files.choose_results(tmp_path)
        assert list(tmp_path.iterdir()) == [], "nothing is left of the asking"


@pytest.mark.core
def test_results_go_beside_each_other_and_never_over_a_file(tmp_path: Path) -> None:
    files = AgentFiles([tmp_path])
    assert files.results == tmp_path.resolve() / RESULTS_NAME and not files.results.exists(), "made when first needed"
    folder = files.make_results()
    (folder / "source.zarr.zip").write_text("the person's")

    browsers = tmp_path / "browser"
    browsers.mkdir(mode=0o700)

    def arrive(name: str, text: str) -> str:
        arrived = browsers / "4c2f"
        arrived.write_text(text)
        arrived.chmod(0o600)
        placed = files.place(arrived, name).name
        assert not arrived.exists(), "its space is given back"
        return placed

    assert [arrive("source.zarr.zip", "1"), arrive("source.zarr.zip", "2"), arrive("PBMC 3.1 markers.csv", "3"), arrive("notes", "4"), arrive("notes", "5")] == [
        "source (2).zarr.zip", "source (3).zarr.zip", "PBMC 3.1 markers.csv", "notes", "notes (2)",
    ]
    assert (folder / "source.zarr.zip").read_text() == "the person's"
    assert [path.read_text() for path in files.written] == ["1", "2", "3", "4", "5"]
    assert sorted(path.name for path in folder.iterdir()) == sorted(["source.zarr.zip", *(path.name for path in files.written)])
    if os.name == "posix":
        plain = folder / "plain"
        plain.touch()
        assert stat.S_IMODE(files.written[0].stat().st_mode) == stat.S_IMODE(plain.stat().st_mode), "read by whom any new file is"


@pytest.mark.core
def test_a_file_the_browser_or_another_program_still_holds_is_a_result_all_the_same(tmp_path: Path) -> None:
    files, folder = AgentFiles([]), tmp_path / "results"
    files.choose_results(folder)
    (tmp_path / "browser").mkdir()
    arrived = tmp_path / "browser" / "4c2f"
    arrived.write_text("whole")
    # A name as long as a disk takes (Windows counts its folders too), and what a killed process was writing.
    name = f"{'x' * (251 if os.name == 'posix' else 50)}.csv"
    ended = subprocess.Popen([sys.executable, "-c", ""])
    ended.wait()
    (folder / f".cellucid.{owner_tag().rpartition('.')[0]}.{ended.pid}.1f.partial").touch()
    (folder / f".cellucid.{owner_tag()}.2e.partial").touch()
    if sys.platform == "win32":
        held: Any = arrived.open("rb")
    else:
        # What is held can be read and neither moved nor removed, as in a folder that may not be changed.
        held = contextlib.nullcontext()
        arrived.parent.chmod(0o500)
    try:
        with held:
            assert files.place(arrived, name).read_text() == "whole"
            assert arrived.exists() or not CAN_BE_SHUT
    finally:
        arrived.parent.chmod(0o700)
    assert sorted(path.name for path in folder.iterdir()) == sorted([name, f".cellucid.{owner_tag()}.2e.partial"]), "one on its way is left alone"


@pytest.mark.core
def test_a_results_folder_is_chosen_or_said_to_be_missing(tmp_path: Path) -> None:
    files = AgentFiles([])
    assert files.results is None
    with refused("agent-results-none", AgentFilesError):
        files.make_results()
    (tmp_path / "file").touch()
    with refused("agent-path-folder", AgentFilesError):
        files.choose_results(tmp_path / "file")
    files.choose_results(tmp_path / "new" / "results")
    assert files.results == tmp_path / "new" / "results" and files.results.is_dir()
