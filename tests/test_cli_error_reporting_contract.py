"""What ``cellucid serve`` prints when it fails, and to whom it is addressed.

The person running ``cellucid serve`` is usually a wet-lab scientist, and the
failures they actually hit -- a forgotten ``--dataset-name``, a port another
program already holds, a path that is not a dataset -- are conditions they can
correct. Printing a Python traceback for those tells them nothing they can act
on and leaks the machine's directory layout into whatever they paste for help.

A defect inside Cellucid is the opposite case: its traceback is the bug report,
so it is printed in full, always, even under ``--quiet``.

These tests hold both halves of that line, and the shape of the output the
documentation tells readers to look for: the last line is a single ``Error:``
line and it carries the whole message.
"""

from __future__ import annotations

import argparse
import errno
import os
import platform
import socket
import sys
from pathlib import Path
from unittest import mock

import pytest

TRACEBACK_MARKER = "Traceback (most recent call last)"
REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
SERVER_TUTORIAL = (
    REPOSITORY_ROOT / "docs" / "user_guide" / "web_app" / "b_data_loading" / "04_server_tutorial.md"
)


def _prepared_export(root: Path) -> Path:
    """A Cellucid-ready AnnData that declares its own identity in ``uns``."""
    import numpy as np
    import pandas as pd

    from cellucid import prepare

    root.mkdir(parents=True)
    return prepare(
        root / "cli-export.h5ad",
        format="h5ad",
        embeddings={"X_umap": np.zeros((2, 2), dtype=np.float32)},
        dataset_id="cli-export",
        dataset_name="CLI export",
        gene_expression=np.ones((2, 1), dtype=np.float32),
        var=pd.DataFrame(index=["gene-1"]),
    )


def _zarr_store(root: Path) -> Path:
    root.mkdir(parents=True)
    (root / ".zgroup").write_text('{"zarr_format":2}', encoding="utf-8")
    (root / ".zattrs").write_text("{}", encoding="utf-8")
    return root


def _error_lines(stderr: str) -> list[str]:
    return [line for line in stderr.splitlines() if line.startswith("Error:")]


def _assert_operator_report(stderr: str) -> str:
    """One ``Error:`` line, last, and no traceback above it."""
    assert TRACEBACK_MARKER not in stderr, stderr
    lines = [line for line in stderr.splitlines() if line.strip()]
    assert lines, stderr
    errors = _error_lines(stderr)
    assert len(errors) == 1, stderr
    assert lines[-1] == errors[0], stderr
    return errors[0]


def test_a_taken_port_is_reported_as_a_port_the_operator_can_change(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    holder = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    holder.bind(("127.0.0.1", 0))
    holder.listen(1)
    taken_port = holder.getsockname()[1]
    try:
        status = main(
            [
                "serve",
                str(_prepared_export(tmp_path / "export")),
                "--quiet",
                "--no-browser",
                "--no-web-ui",
                "--port",
                str(taken_port),
            ]
        )
    finally:
        holder.close()

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert str(taken_port) in message
    assert "already in use" in message
    assert "--port 0" in message


def test_an_unresolvable_host_is_reported_as_a_host_the_operator_can_change(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    status = main(
        [
            "serve",
            str(_prepared_export(tmp_path / "export")),
            "--quiet",
            "--no-browser",
            "--no-web-ui",
            "--host",
            "203.0.113.9",
        ]
    )

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "203.0.113.9" in message
    assert "--host 127.0.0.1" in message


def test_a_missing_path_is_reported_without_a_traceback(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    status = main(["serve", str(tmp_path / "does-not-exist"), "--quiet"])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "Nothing exists at " in message

    # An address is no path: the report holds the link the web app opens it by.
    assert main(["serve", "https://data.example.org/pbmc.h5ad", "--quiet"]) == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "https://www.cellucid.com/?data=https%3A%2F%2Fdata.example.org%2Fpbmc.h5ad" in message


def test_an_unrecognized_input_is_reported_without_a_traceback(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    unrecognized = tmp_path / "notes.txt"
    unrecognized.write_text("not a dataset", encoding="utf-8")
    status = main(["serve", str(unrecognized), "--quiet"])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert message.count(str(unrecognized)) == 1
    assert (
        f"{unrecognized} is not a file Cellucid opens (an .h5ad file, a .loom file, an .h5 file, an .h5mu file, "
        "an .rds file, an .rda/.robj/.rdata file or a .zarr.zip archive)."
    ) in message


@pytest.mark.parametrize("cut", ["empty", "half"])
def test_an_empty_or_truncated_h5ad_is_said_so_with_what_to_do(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    cut: str,
) -> None:
    from cellucid.cli import main

    whole = _prepared_export(tmp_path / "export").read_bytes()
    broken = tmp_path / "broken.h5ad"
    broken.write_bytes(b"" if cut == "empty" else whole[: len(whole) // 2])
    status = main(["serve", str(broken), "--quiet"])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    said = (
        "it is empty (0 bytes)" if cut == "empty"
        else f"it is truncated: its superblock says it is {len(whole):,} bytes long, but it is {len(whole) // 2:,} bytes"
    )
    assert f"broken.h5ad cannot be read as AnnData (.h5ad): {said}. Copy it again" in message


@pytest.mark.parametrize("missing", ["var", "obs/cell_type/codes"])
@pytest.mark.parametrize("name", ["broken.h5ad", "broken.zarr"])
def test_a_store_that_lacks_an_element_is_named_with_the_element(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], name: str, missing: str
) -> None:
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    import zarr

    from cellucid.cli import main

    path = tmp_path / name
    adata = ad.AnnData(X=np.ones((4, 2), dtype=np.float32), obs=pd.DataFrame({"cell_type": pd.Categorical(list("abab"))}, index=list("wxyz")))
    if path.suffix == ".h5ad":
        adata.write_h5ad(path)
        with h5py.File(path, "r+") as file:
            del file[missing]
    else:
        adata.write_zarr(path)
        del zarr.open_group(str(path), mode="r+", use_consolidated=False)[missing]
        (path / ".zmetadata").unlink(missing_ok=True)

    assert main(["serve", str(path), "--quiet", "--no-browser", "--no-web-ui"]) == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert name in message and f"its element {missing.rpartition('/')[2]} is missing" in message


def test_a_file_that_is_not_damaged_is_never_said_to_be(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A file another program holds open for writing, and one this user may not read."""
    fcntl = pytest.importorskip("fcntl", reason="HDF5 locks its files with the system's own lock on Windows")
    from cellucid.cli import main

    path = _prepared_export(tmp_path / "export")
    with path.open("rb+") as writer:
        fcntl.flock(writer, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert main(["serve", str(path), "--quiet"]) == 1
    messages = [_assert_operator_report(capsys.readouterr().err)]
    assert path.name in messages[0] and "another program" in messages[0]

    path.chmod(0)
    if not os.access(path, os.R_OK):  # an administrator reads every file
        assert main(["serve", str(path), "--quiet"]) == 1
        messages.append(_assert_operator_report(capsys.readouterr().err))
        assert f"{os.strerror(errno.EACCES)}: {path}" in messages[1]
    assert [message for message in messages if "corrupted" in message or "truncated" in message] == []


@pytest.mark.parametrize(
    ("flags", "said"),
    [
        (["--embedding-2d", "X_tsne"], "--embedding-2d names obsm['X_tsne'], which this store does not have."),
        (["--embedding-2d", "X_umap:0,5"], "--embedding-2d (obsm['X_umap']):"),
        (["--knn", "connectivities"], "or leave --knn unset."),
        (["--latent-key", "X_scvi"], "--latent-key names obsm['X_scvi'], which this store does not have."),
        (["--obs-key", "leiden"], "--obs-key names obs['leiden'], which this store does not have."),
        (["--expression", "layer:counts"], "--expression 'layer:counts' names a layer this store does not have."),
        (["--expression", "counts"], "--expression must be 'X', 'raw', or 'layer:<name>'"),
        (["--var-gene-id-column", "symbol"], "--var-gene-id-column names var['symbol'], which this store does not have."),
        (["--vector-field-default", "velocity"], "--vector-field-default names field 'velocity', which this store"),
        (["--modality", "rna"], "Leave --modality unset."),
        (["--dataset-id", "a/b"], "--dataset-id 'a/b' must be"),
        (["--dataset-name", " "], "--dataset-name must be a non-empty string."),
        (["--cache-bytes", "-1"], "--cache-bytes must be a whole number of bytes"),
        (["--port", "99999"], "--port must be between 0 and 65535"),
        (["--allowed-host", "http://hub"], "--allowed-host entry 'http://hub' looks like a URL"),
        (["--host", "no such host", "--no-web-ui"], "Use --host 127.0.0.1"),
        (["--web-source-url", "ftp://hub"], "--web-source-url must be an absolute HTTP or HTTPS URL"),
        (["--web-cache-dir", "/"], "--web-cache-dir must name a dedicated web cache directory"),
    ],
)
def test_a_refused_flag_is_named_as_it_was_typed(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    flags: list[str],
    said: str,
) -> None:
    from cellucid.cli import _ARGUMENT_FLAGS, main

    status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet", "--no-browser", *flags])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert said in message
    # The API's argument names (``embedding_defaults['2d']``, ``host='127.0.0.1'``) are no flag.
    assert "host=" not in message
    assert [name for name in _ARGUMENT_FLAGS if "_" in name and name in message] == []


def test_a_missing_optional_dependency_names_the_package_to_install(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    with mock.patch(
        "cellucid.anndata_server._serve_viewer",
        side_effect=ModuleNotFoundError("No module named 'zarr'", name="zarr"),
    ):
        status = main(
            [
                "serve",
                str(_zarr_store(tmp_path / "fixture.zarr")),
                "--quiet",
                "--dataset-name",
                "My study",
                "--dataset-id",
                "my-study-v1",
            ]
        )

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "pip install zarr" in message


def test_a_standard_library_module_is_never_reported_as_a_pip_install(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """An interpreter too old for a stdlib name is a Python condition, not a pip one.

    ``from datetime import UTC`` on Python 3.10 raises ImportError with
    ``name='datetime'``. Advising ``pip install datetime`` would name an
    unrelated distribution on PyPI and would not fix anything.
    """
    from cellucid.cli import main

    with mock.patch(
        "cellucid.anndata_server._serve_viewer",
        side_effect=ImportError(
            "cannot import name 'UTC' from 'datetime'",
            name="datetime",
            path="/opt/python3.10/lib/python3.10/datetime.py",
        ),
    ):
        status = main(
            [
                "serve",
                str(_zarr_store(tmp_path / "fixture.zarr")),
                "--quiet",
                "--dataset-name",
                "My study",
                "--dataset-id",
                "my-study-v1",
            ]
        )

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "pip install datetime" not in message
    assert "pip install" not in message
    assert "standard-library module 'datetime'" in message
    assert platform.python_version() in message
    assert sys.executable in message


def test_an_installed_package_missing_a_name_is_told_to_upgrade_not_install(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A package that imported but lacks the name asked of it is a version condition."""
    from cellucid.cli import main

    with mock.patch(
        "cellucid.anndata_server._serve_viewer",
        side_effect=ImportError(
            "cannot import name 'read_elem' from 'anndata'",
            name="anndata",
            path="/env/lib/python3.11/site-packages/anndata/__init__.py",
        ),
    ):
        status = main(
            [
                "serve",
                str(_zarr_store(tmp_path / "fixture.zarr")),
                "--quiet",
                "--dataset-name",
                "My study",
                "--dataset-id",
                "my-study-v1",
            ]
        )

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "pip install --upgrade anndata" in message
    assert "read_elem" in message


def test_a_headless_machine_without_a_browser_is_told_to_use_no_browser(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    with mock.patch(
        "cellucid.anndata_server._serve_viewer",
        side_effect=RuntimeError("Could not open the browser for http://127.0.0.1:8765/"),
    ):
        status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet"])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "Could not open the browser" in message


def test_an_internal_defect_keeps_its_traceback_and_asks_for_a_bug_report(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    with mock.patch(
        "cellucid.anndata_server._serve_viewer",
        side_effect=AttributeError("'NoneType' object has no attribute 'shape'"),
    ):
        status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet"])

    assert status == 1
    stderr = capsys.readouterr().err
    assert TRACEBACK_MARKER in stderr
    assert "AttributeError" in stderr
    errors = _error_lines(stderr)
    assert len(errors) == 1, stderr
    assert [line for line in stderr.splitlines() if line.strip()][-1] == errors[0]
    assert "defect in Cellucid" in errors[0]
    assert "https://github.com/theislab/cellucid-python/issues" in errors[0]


def test_an_operator_error_still_records_its_traceback_for_verbose_runs(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Nothing is destroyed; ``--verbose`` still surfaces the full stack."""
    from cellucid.cli import main

    status = main(["serve", str(_zarr_store(tmp_path / "fixture.zarr")), "--verbose"])

    assert status == 1
    stderr = capsys.readouterr().err
    assert TRACEBACK_MARKER in stderr
    errors = _error_lines(stderr)
    assert len(errors) == 1, stderr
    assert [line for line in stderr.splitlines() if line.strip()][-1] == errors[0]


def test_interrupting_the_server_is_not_reported_as_an_error(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from cellucid.cli import main

    with mock.patch("cellucid.anndata_server._serve_viewer", side_effect=KeyboardInterrupt):
        status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet"])

    assert status == 130
    stderr = capsys.readouterr().err
    assert TRACEBACK_MARKER not in stderr
    assert _error_lines(stderr) == []
    assert "Interrupted by user" in stderr


@pytest.mark.parametrize(
    "error",
    [
        AttributeError("internal"),
        IndexError("internal"),
        AssertionError("internal"),
        NameError("internal"),
        ZeroDivisionError("internal"),
    ],
)
def test_every_defect_signature_keeps_its_traceback(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    error: Exception,
) -> None:
    from cellucid.cli import main

    with mock.patch("cellucid.anndata_server._serve_viewer", side_effect=error):
        status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet"])

    assert status == 1
    stderr = capsys.readouterr().err
    assert TRACEBACK_MARKER in stderr
    assert "defect in Cellucid" in _error_lines(stderr)[0]


def test_the_tutorial_quotes_the_line_the_cli_actually_prints(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The transcripts on the server tutorial are generated output, not prose.

    A screenshot of a terminal goes stale against the code and can print a
    home directory into a committed image. A quoted transcript only stays
    honest while something compares it to the command.
    """
    from cellucid.cli import _operating_system_message

    tutorial = SERVER_TUTORIAL.read_text(encoding="utf-8")

    import anndata as ad
    import numpy as np

    h5ad = tmp_path / "lung_atlas.h5ad"
    ad.AnnData(X=np.zeros((2, 1), dtype=np.float32)).write_h5ad(h5ad)
    # A store that declares no identity is named after its file, and the id
    # it was given is said in the line the tutorial quotes.
    from cellucid.anndata_server import AnnDataServer

    server = AnnDataServer(h5ad, port=0, serve_web_ui=False)
    server.stop()
    named = next(line for line in capsys.readouterr().out.splitlines() if "Dataset id:" in line)
    assert named in tutorial

    taken_port = _operating_system_message(
        OSError(errno.EADDRINUSE, "Address already in use"),
        argparse.Namespace(host="127.0.0.1", port=8765),
    )
    assert f"Error: {taken_port}" in tutorial

    unbindable_host = _operating_system_message(
        OSError(errno.EADDRNOTAVAIL, "Can't assign requested address"),
        argparse.Namespace(host="203.0.113.9", port=8765),
    )
    assert unbindable_host.split(".")[0] in " ".join(tutorial.split())

    # The page never tells a reader to ignore a traceback.
    assert "ignore the traceback above it" not in tutorial
    assert "Errno 48" not in tutorial


@pytest.mark.parametrize(
    "error",
    [
        ValueError("knn_key names obsp['connectivities'], which this store does not have."),
        TypeError("embedding_defaults must map '1d', '2d', or '3d' to an obsm key."),
        OSError("cli-export.h5ad changed while it was opened."),
    ],
)
def test_every_reported_condition_stays_a_single_actionable_line(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    error: Exception,
) -> None:
    from cellucid.cli import main

    with mock.patch("cellucid.anndata_server._serve_viewer", side_effect=error):
        status = main(["serve", str(_prepared_export(tmp_path / "export")), "--quiet"])

    assert status == 1
    message = _assert_operator_report(capsys.readouterr().err)
    assert "defect in Cellucid" not in message
