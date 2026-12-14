from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from _repository_source import CHILD_PROCESS_FENCE, repository_source_environment


def _run_with_cp1252(script: str, *arguments: str) -> subprocess.CompletedProcess[bytes]:
    environment = repository_source_environment(PYTHONIOENCODING="cp1252:strict")
    return subprocess.run(
        [sys.executable, "-c", script, *arguments],
        env=environment,
        capture_output=True,
        timeout=CHILD_PROCESS_FENCE,
        check=False,
    )


def test_console_output_escapes_only_unencodable_cp1252_text() -> None:
    completed = _run_with_cp1252(
        "import sys\n"
        "from cellucid._console import console_print\n"
        "from cellucid._server_base import print_detail, print_success\n"
        "console_print('ASCII | → | ✓ | 细胞 | 🧬 | ×')\n"
        "console_print('错误', file=sys.stderr)\n"
        "print_detail('标签', '值🧬')\n"
        "print_success('完成🧬')\n"
    )

    assert completed.returncode == 0, completed.stderr.decode("cp1252")
    stdout = completed.stdout.decode("cp1252")
    stderr = completed.stderr.decode("cp1252")
    assert stdout == os.linesep.join(
        (
            "ASCII | \\u2192 | \\u2713 | \\u7ec6\\u80de | \\U0001f9ec | ×",
            "      \\u6807\\u7b7e: \\u503c\\U0001f9ec",
            "      \\u2713 \\u5b8c\\u6210\\U0001f9ec",
            "",
        )
    )
    assert stderr == f"\\u9519\\u8bef{os.linesep}"


def test_prepare_accepts_unicode_values_with_strict_cp1252_console(
    tmp_path: Path,
) -> None:
    """prepare() says renamed cells on standard error (a note, logged with no
    logging set up), which must not fail and must not lose the line."""
    target = tmp_path / "输出-🧬.h5ad"
    completed = _run_with_cp1252(
        "import sys\n"
        "from pathlib import Path\n"
        "import numpy as np\n"
        "import pandas as pd\n"
        "from cellucid import prepare\n"
        "embedding = np.array([[-3.0, 1.0], [0.5, 5.0], [8.0, -2.0]], "
        "dtype=np.float32)\n"
        "prepare(\n"
        "    Path(sys.argv[1]),\n"
        "    format='h5ad',\n"
        "    obs=pd.DataFrame({'score': [0.25, 0.5, 0.75]}, index=['细胞🧬', '细胞🧬', 'b']),\n"
        "    embeddings={'X_umap': embedding},\n"
        "    dataset_name='细胞 atlas 🧬',\n"
        "    dataset_id='unicode-console',\n"
        ")\n",
        str(target),
    )

    stderr = completed.stderr.decode("cp1252")
    assert completed.returncode == 0, stderr
    assert "UnicodeEncodeError" not in stderr and "Logging error" not in stderr
    assert "\\u7ec6\\u80de\\U0001f9ec-1" in stderr
    assert "\\u2192" in stderr
    assert target.is_file()


def test_a_note_is_said_once_whoever_handles_it() -> None:
    """With no logging set up the notes logger writes a note itself; once a
    handler is set up (``logging.basicConfig``), that handler alone writes it."""
    script = (
        "import logging, sys\n"
        "if sys.argv[1] == 'configured':\n"
        "    logging.basicConfig(format='logged: %(message)s', stream=sys.stdout)\n"
        "from cellucid.prepare_data._data import Note, say_note\n"
        "say_note(Note('embeddings', 'no-embedding', (), 'no embedding 🧬'))\n"
    )
    bare = _run_with_cp1252(script, "bare")
    assert bare.returncode == 0, bare.stderr.decode("cp1252")
    assert bare.stderr.decode("cp1252") == f"no embedding \\U0001f9ec{os.linesep}"
    configured = subprocess.run(
        [sys.executable, "-c", script, "configured"],
        env=repository_source_environment(PYTHONIOENCODING="utf-8"),
        capture_output=True, timeout=CHILD_PROCESS_FENCE, check=False,
    )
    assert configured.returncode == 0, configured.stderr.decode("utf-8")
    assert configured.stdout.decode("utf-8").splitlines() == ["logged: no embedding 🧬"]
    assert configured.stderr == b""


def test_cli_help_usage_and_version_survive_strict_cp1252_console() -> None:
    completed = _run_with_cp1252(
        "from cellucid.cli import create_parser, main\n"
        "codes = [main(['--help']), main(['serve', '--help']), main(['--version'])]\n"
        "parser = create_parser()\n"
        "serve = parser._subparsers._group_actions[0].choices['serve']\n"
        "serve.description = '细胞 → 🧬'\n"
        "try:\n"
        "    parser.parse_args(['serve', '--help'])\n"
        "except SystemExit as error:\n"
        "    codes.append(error.code)\n"
        "assert codes == [0, 0, 0, 0], codes\n"
    )

    stderr = completed.stderr.decode("cp1252")
    assert completed.returncode == 0, stderr
    assert "UnicodeEncodeError" not in stderr
    stdout = completed.stdout.decode("cp1252")
    assert "usage: cellucid serve" in stdout
    assert "\\u7ec6\\u80de \\u2192 \\U0001f9ec" in stdout
