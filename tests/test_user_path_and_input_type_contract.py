"""Contract for user-supplied paths and rejected input types.

Three behaviors are pinned here:

1. A relative ``out_path`` is resolved against the working directory that is
   current when :func:`cellucid.prepare` is called.
2. Every user-supplied path entry point expands a leading ``~``.
3. ``obs`` and ``var`` must be ``pandas.DataFrame`` objects, and a wrong type is
   reported as a ``TypeError`` naming the received type instead of being fed
   into a length comparison that produces a false row count.
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from _refusals import refused

from cellucid import prepare

N_CELLS = 3


@contextmanager
def _working_directory(directory: Path) -> Iterator[None]:
    previous = Path.cwd()
    os.chdir(directory)
    try:
        yield
    finally:
        os.chdir(previous)


def _prepare_kwargs(**overrides: object) -> dict[str, object]:
    embedding = np.array(
        [
            [-3.0, 1.0],
            [0.5, 5.0],
            [8.0, -2.0],
        ],
        dtype=np.float32,
    )
    kwargs: dict[str, object] = {
        "obs": pd.DataFrame({"score": [0.25, 0.5, 0.75]}),
        "embeddings": {"X_umap": embedding},
        "dataset_name": "Path contract",
        "dataset_id": "path-contract",
    }
    kwargs.update(overrides)
    return kwargs


# ---------------------------------------------------------------------------
# 1. A relative output path follows the call-time working directory
# ---------------------------------------------------------------------------


def test_prepare_resolves_a_relative_out_path_at_call_time(tmp_path: Path) -> None:
    first = tmp_path / "first"
    second = tmp_path / "second"
    first.mkdir()
    second.mkdir()
    with _working_directory(second):
        written = prepare(
            "dataset.h5ad",
            format="h5ad",
            **_prepare_kwargs(
                gene_expression=np.ones((N_CELLS, 1), dtype=np.float32),
                var=pd.DataFrame(index=["gene-1"]),
            ),
        )

    assert written == (second / "dataset.h5ad").resolve()
    assert written.is_file()
    assert not (first / "dataset.h5ad").exists()


# ---------------------------------------------------------------------------
# 2. Home-directory expansion
# ---------------------------------------------------------------------------


def test_prepare_expands_the_home_directory_instead_of_creating_a_literal_tilde(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    home = tmp_path / "home"
    home.mkdir()
    workdir = tmp_path / "workdir"
    workdir.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))

    with _working_directory(workdir):
        written = prepare("~/prepared/path-contract.zarr", format="zarr", **_prepare_kwargs())

    assert written == (home / "prepared" / "path-contract.zarr").resolve()
    assert (written / ".zgroup").is_file()
    assert not (workdir / "~").exists()


def test_anndata_server_expands_the_home_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from cellucid.anndata_server import AnnDataServer

    home = tmp_path / "home"
    home.mkdir()
    workdir = tmp_path / "workdir"
    workdir.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))

    with _working_directory(workdir), pytest.raises(FileNotFoundError) as error:
        AnnDataServer(
            "~/never-prepared.h5ad",
            quiet=True,
            dataset_name="Path contract",
            dataset_id="path-contract",
        )

    message = str(error.value)
    assert "~" not in message
    assert str(home / "never-prepared.h5ad") in message


HISTORY_GOLDEN = Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session"


def _home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    return home


def test_every_other_user_supplied_path_expands_the_home_directory(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The whole class: each entry point that takes a path finds ``~`` as the home directory."""
    from _serverless_viewer import serverless_viewer

    from cellucid import read_session
    from cellucid._anndata_files import classify_anndata_path
    from cellucid.anndata_server import AnnDataServer
    from cellucid.web_cache import clear_web_cache

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    dataset = prepare(str(tmp_path / "dataset.zarr"), format="zarr", **_prepare_kwargs())
    home = _home(tmp_path, monkeypatch)
    with _working_directory(workdir):
        # A web cache, for a notebook viewer, a data server and its removal.
        assert serverless_viewer(web_cache_dir="~/web-cache").web_cache_dir == home / "web-cache"
        server = AnnDataServer(
            str(dataset), quiet=True, dataset_name="Path contract", dataset_id="path-contract", web_cache_dir="~/web-cache"
        )
        assert server.web_cache_dir == home / "web-cache"
        assert clear_web_cache(cache_dir="~/web-cache") == home / "web-cache"
        # A data file looked up, a session read and a session saved.
        with pytest.raises(FileNotFoundError) as missing:
            classify_anndata_path("~/never-prepared.h5ad")
        assert str(home / "never-prepared.h5ad") in str(missing.value)
        with pytest.raises(FileNotFoundError) as missing:
            read_session("~/never-saved.cellucid-session")
        assert str(home / "never-saved.cellucid-session") in str(missing.value)
        saved = read_session(HISTORY_GOLDEN).save("~/sessions/copy.cellucid-session")
        assert saved == home / "sessions" / "copy.cellucid-session"
        assert saved.read_bytes() == HISTORY_GOLDEN.read_bytes()
    assert not (workdir / "~").exists()


# ---------------------------------------------------------------------------
# 3. obs / var type validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("obs", "type_name"),
    [
        ({"cell_type": ["a", "b", "c"]}, "dict"),
        (np.zeros((N_CELLS, 2), dtype=np.float32), "ndarray"),
        ([{"cell_type": "a"}], "list"),
    ],
)
def test_prepare_rejects_non_dataframe_obs_with_the_received_type(
    tmp_path: Path,
    obs: object,
    type_name: str,
) -> None:
    with refused("argument-frame") as error:
        prepare(tmp_path / "generation.h5ad", format="h5ad", **_prepare_kwargs(obs=obs))

    assert str(error.value) == f"obs must be a pandas DataFrame, got {type_name}."


@pytest.mark.parametrize(
    ("var", "type_name"),
    [
        ({"gene": ["g1", "g2"]}, "dict"),
        (np.zeros((2, 1), dtype=np.float32), "ndarray"),
        (["g1", "g2"], "list"),
    ],
)
def test_prepare_rejects_non_dataframe_var_with_the_received_type(
    tmp_path: Path,
    var: object,
    type_name: str,
) -> None:
    with refused("argument-frame") as error:
        prepare(
            tmp_path / "generation.h5ad",
            format="h5ad",
            **_prepare_kwargs(
                var=var,
                gene_expression=np.ones((N_CELLS, 2), dtype=np.float32),
            ),
        )

    assert str(error.value) == f"var must be a pandas DataFrame, got {type_name}."


def test_row_count_mismatch_still_reports_the_real_row_counts(tmp_path: Path) -> None:
    with pytest.raises(ValueError) as error:
        prepare(
            tmp_path / "generation.h5ad",
            format="h5ad",
            **_prepare_kwargs(obs=pd.DataFrame({"score": [0.1, 0.2]})),
        )

    assert str(error.value) == "obs has 2 rows, but embedding 'X_umap' has 3."
