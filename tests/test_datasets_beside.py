"""Another dataset of this computer for the viewer's page: who may ask for it, which files it is, and how long it is served."""

from __future__ import annotations

import contextlib
import json
import sys
import urllib.error
import urllib.request
from collections.abc import Iterator
from pathlib import Path
from urllib.parse import urlencode

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from cellucid._agent_files import AgentFiles
from cellucid._datasets_beside import DatasetsBeside
from cellucid.anndata_server import AnnDataServer

TOKEN = "viewer-token"


def _write(path: Path, cells: int = 4) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    ad.AnnData(
        X=np.ones((cells, 2), dtype=np.float32), obs=pd.DataFrame(index=[f"c{i}" for i in range(cells)]), var=pd.DataFrame(index=["g0", "g1"])
    ).write_h5ad(path)
    return path


@contextlib.contextmanager
def _serving(tmp_path: Path, beside: DatasetsBeside | None = None) -> Iterator[AnnDataServer]:
    server = AnnDataServer(_write(tmp_path / "study" / "query.h5ad"), port=0, quiet=True, serve_web_ui=False)
    server.dataset_at = None if beside is None else (TOKEN, beside.at)
    server.start_background()
    try:
        yield server
    finally:
        server.stop()


def _get(url: str, token: str | None = None) -> tuple[int, dict]:
    request = urllib.request.Request(url, headers={} if token is None else {"Authorization": f"Bearer {token}"})
    try:
        with urllib.request.urlopen(request, timeout=30) as answer:
            return answer.status, json.load(answer)
    except urllib.error.HTTPError as error:
        with error:
            return error.code, {}


def _ask(server: AnnDataServer, name: str, token: str | None = TOKEN) -> tuple[int, dict]:
    return _get(f"{server.url}/_cellucid/dataset?{urlencode({'name': name})}", token)


def test_only_the_viewers_page_may_ask_and_only_a_server_that_reads_paths_answers(tmp_path: Path) -> None:
    with _serving(tmp_path) as server:
        assert _ask(server, "query.h5ad")[0] == 404
    beside = DatasetsBeside(AgentFiles([tmp_path / "study"]))
    with contextlib.closing(beside), _serving(tmp_path, beside) as server:
        for token in (None, "", "another", "viewer-token\u00e9".encode().decode("latin-1")):
            assert _ask(server, "query.h5ad", token) == (403, {}), token
        status, answer = _ask(server, "query.h5ad")
        assert status == 200 and set(answer) == {"name", "url"}


def test_a_file_is_served_alone_named_by_its_place_and_as_it_is_now(tmp_path: Path) -> None:
    reference = _write(tmp_path / "study" / "atlases" / "lung.h5ad")
    beside = DatasetsBeside(AgentFiles([tmp_path / "study"]))
    with contextlib.closing(beside), _serving(tmp_path, beside) as server:
        _, first = _ask(server, str(reference))
        assert first["name"] == "atlases/lung.h5ad" and first["url"] != server.url
        assert _get(f"{first['url']}/_cellucid/health")[1]["n_cells"] == 4
        assert _get(f"{first['url']}/_cellucid/dataset?name=query.h5ad", TOKEN)[0] == 404, "it reads no other file"
        assert _ask(server, "atlases/lung.h5ad")[1] == first, "one server while the file is as it was"
        assert _ask(server, "lung.h5ad")[1] == first, "found by its name alone, and kept by its place"
        if sys.platform == "win32":
            # A file that is open is neither replaced nor removed there: it stays the one that is served.
            with pytest.raises(PermissionError):
                reference.unlink()
            again = first
        else:
            reference.unlink()
            _write(reference, cells=6)
            _, again = _ask(server, "atlases/lung.h5ad")
            assert _get(f"{again['url']}/_cellucid/health")[1]["n_cells"] == 6
        beside.close()
        reference.unlink()
        _write(reference, cells=6)
        for ended in (first, again):
            with pytest.raises(OSError):
                urllib.request.urlopen(f"{ended['url']}/_cellucid/health", timeout=5)
        assert "ended" in _ask(server, "atlases/lung.h5ad")[1]["refused"]


def test_what_is_not_allowed_not_there_or_no_dataset_is_one_sentence(tmp_path: Path) -> None:
    outside = _write(tmp_path / "private" / "patients.h5ad")
    (tmp_path / "study").mkdir()
    (tmp_path / "study" / "notes.h5ad").write_text("no dataset")
    beside = DatasetsBeside(AgentFiles([tmp_path / "study"]))
    try:
        assert "--folder" in beside.at(str(outside))["refused"]
        assert "nothing.h5ad" in beside.at("nothing.h5ad")["refused"]
        refused = beside.at("notes.h5ad")["refused"]
        assert refused.startswith("Cellucid could not read notes.h5ad: ") and str(tmp_path) not in refused.split(":")[0]
    finally:
        beside.close()
