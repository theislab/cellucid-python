from __future__ import annotations

import ast
import binascii
import contextlib
import gzip
import hashlib
import inspect
import json
import os
import re
import shutil
import struct
import subprocess
import textwrap
from collections.abc import Iterator
from pathlib import Path

import h5py
import pytest
from _r_package import evaluated_by_r
from _repository_source import CHILD_PROCESS_FENCE
from _web_root import exported_by_web, node_executable, sibling_file, web_file

import cellucid
from cellucid.data_mapping import EMBEDDING_KEY_PREFIX, parse_vector_field_key
from cellucid.jupyter._actions import action_catalog, tool_name, writes_file

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
README = REPOSITORY_ROOT / "README.md"
DOCS_ROOT = REPOSITORY_ROOT / "docs"
EXAMPLES_ROOT = REPOSITORY_ROOT / "examples"
TUTORIAL_H5AD = (
    DOCS_ROOT
    / "user_guide"
    / "python_package"
    / "f_notebooks_tutorials"
    / "datasets"
    / "endocrinogenesis_day15.5_raw.h5ad"
)
PYTHON_FENCE_PATTERN = re.compile(
    r"(?ms)^[ \t]*```(?P<info>[^\n]*)\n(?P<source>.*?)^[ \t]*```[ \t]*$"
)
PYTHON_FENCE_INFO = {
    "python",
    "py",
    "{code-block} python",
    "{code-block} py",
    "{code-cell} python",
    "{code-cell} py",
}
R_FENCE_INFO = {"r", "{code-block} r", "{code-cell} r"}
PUBLIC_CALL_NAMES = {name for name in cellucid.__all__ if callable(getattr(cellucid, name))} | {
    "from_file",
}
COMMENTED_CALL_START = re.compile(
    r"^\s*"
    r"(?:(?:await|return)\s+)?"
    r"(?:[A-Za-z_]\w*\s*=\s*)?"
    r"(?:[A-Za-z_]\w*\.)*"
    rf"(?:{'|'.join(sorted(map(re.escape, PUBLIC_CALL_NAMES), key=len, reverse=True))})"
    r"\s*\("
)
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


def _validated_png_dimensions(path: Path) -> tuple[int, int]:
    payload = path.read_bytes()
    assert payload.startswith(PNG_SIGNATURE), path

    offset = len(PNG_SIGNATURE)
    dimensions: tuple[int, int] | None = None
    saw_image_data = False
    saw_end = False
    while offset < len(payload):
        assert offset + 12 <= len(payload), path
        chunk_length = struct.unpack(">I", payload[offset : offset + 4])[0]
        chunk_type = payload[offset + 4 : offset + 8]
        chunk_data_start = offset + 8
        chunk_data_end = chunk_data_start + chunk_length
        chunk_crc_end = chunk_data_end + 4
        assert chunk_crc_end <= len(payload), (path, chunk_type)

        chunk_data = payload[chunk_data_start:chunk_data_end]
        expected_crc = struct.unpack(">I", payload[chunk_data_end:chunk_crc_end])[0]
        actual_crc = binascii.crc32(chunk_type + chunk_data) & 0xFFFFFFFF
        assert actual_crc == expected_crc, (path, chunk_type)

        if chunk_type == b"IHDR":
            assert dimensions is None and offset == len(PNG_SIGNATURE), path
            assert chunk_length == 13, path
            width, height = struct.unpack(">II", chunk_data[:8])
            assert width > 0 and height > 0, path
            assert chunk_data[10:12] == b"\x00\x00", path
            assert chunk_data[12] in {0, 1}, path
            dimensions = (width, height)
        elif chunk_type == b"IDAT":
            assert dimensions is not None, path
            saw_image_data = True
        elif chunk_type == b"IEND":
            assert chunk_length == 0 and not saw_end, path
            saw_end = True
            offset = chunk_crc_end
            break

        offset = chunk_crc_end

    assert dimensions is not None and saw_image_data and saw_end, path
    assert offset == len(payload), path
    return dimensions


def _markdown_files() -> list[Path]:
    return [README, *sorted(DOCS_ROOT.rglob("*.md"))]


def _notebook_files() -> list[Path]:
    files = [
        *DOCS_ROOT.rglob("*.ipynb"),
        *EXAMPLES_ROOT.rglob("*.ipynb"),
    ]
    return sorted(path for path in files if "_build" not in path.parts)


def _without_doctest_output(source: str) -> str:
    """The code of a doctest-style example: its ``>>>``/``...`` lines, unprompted.

    An interactive transcript shows a call and what it printed; only the call
    is Python, and only the call is checked against the current API.
    """
    lines = source.splitlines()
    if not lines or not lines[0].startswith(">>>"):
        return source
    return "\n".join(
        line[4:] for line in lines if line.startswith((">>> ", "... ")) or line in (">>>", "...")
    )


def _markdown_python_sources() -> Iterator[tuple[str, str]]:
    for path in _markdown_files():
        text = path.read_text(encoding="utf-8")
        for match in PYTHON_FENCE_PATTERN.finditer(text):
            if match.group("info").strip().lower() not in PYTHON_FENCE_INFO:
                continue
            source = textwrap.dedent(match.group("source"))
            line = text[: match.start("source")].count("\n") + 1
            yield f"{path.relative_to(REPOSITORY_ROOT)}:{line}", _without_doctest_output(source)


def _notebook_python_sources() -> Iterator[tuple[str, str]]:
    from IPython.core.inputtransformer2 import TransformerManager

    # IPython syntax (``%pip``, also inside an ``if`` block) is valid notebook
    # code but not Python: IPython's own transformer turns it into the Python
    # it runs as. A notebook of another kernel (the R tutorials) holds no Python.
    to_python = TransformerManager()
    for path in _notebook_files():
        notebook = json.loads(path.read_text(encoding="utf-8"))
        language = notebook.get("metadata", {}).get("kernelspec", {}).get("language", "python")
        if language.lower() != "python":
            continue
        for cell_number, cell in enumerate(notebook.get("cells", []), start=1):
            if cell.get("cell_type") != "code":
                continue
            source = to_python.transform_cell("".join(cell.get("source", [])))
            if not source.strip():
                continue
            yield f"{path.relative_to(REPOSITORY_ROOT)}:cell {cell_number}", source


def _python_sources() -> Iterator[tuple[str, str]]:
    yield from _markdown_python_sources()
    yield from _notebook_python_sources()


def _commented_api_sources() -> Iterator[tuple[str, str]]:
    """Yield exact public-API calls intentionally shown as commented code."""
    for location, source in _python_sources():
        lines = source.splitlines()
        line_index = 0
        while line_index < len(lines):
            stripped = lines[line_index].lstrip()
            if not stripped.startswith("#"):
                line_index += 1
                continue

            first = stripped[1:].lstrip()
            if not COMMENTED_CALL_START.match(first):
                line_index += 1
                continue

            candidate_lines = [first]
            try:
                ast.parse(first)
            except SyntaxError:
                # A documented multiline call must begin with an open call.
                # This condition excludes prose such as
                # ``# prepare(...) writes an export``.
                if not first.rstrip().endswith("("):
                    line_index += 1
                    continue
                next_index = line_index + 1
                while next_index < len(lines):
                    continuation = lines[next_index].lstrip()
                    if not continuation.startswith("#"):
                        break
                    candidate_lines.append(continuation[1:].lstrip())
                    next_index += 1
                    try:
                        ast.parse("\n".join(candidate_lines))
                    except SyntaxError:
                        continue
                    break
                line_index = next_index
            else:
                line_index += 1

            yield (
                f"{location} (commented line {line_index + 1})",
                textwrap.dedent("\n".join(candidate_lines)),
            )


def _all_python_sources() -> Iterator[tuple[str, str]]:
    yield from _python_sources()
    yield from _commented_api_sources()


def _python_examples() -> Iterator[tuple[str, ast.Module]]:
    for location, source in _all_python_sources():
        try:
            tree = ast.parse(source)
        except SyntaxError as error:
            raise AssertionError(
                f"{location}: syntactically incomplete Python example: {error.msg}"
            ) from error
        yield location, tree


def _call_name(call: ast.Call) -> str | None:
    if isinstance(call.func, ast.Name):
        return call.func.id
    if isinstance(call.func, ast.Attribute):
        return call.func.attr
    return None


def _made_by_others(tree: ast.Module) -> set[str]:
    """The names an example gives to what a function of another package answers (``model = cnmf.cNMF(...)``).

    A package is a name the example calls a function of and gives to nothing itself.
    """
    made = {
        target.id: node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        for target in node.targets
        if isinstance(target, ast.Name)
    }
    return {
        name
        for name, value in made.items()
        if isinstance(value, ast.Call)
        and isinstance(value.func, ast.Attribute)
        and isinstance(value.func.value, ast.Name)
        and value.func.value.id not in {"cellucid", "viewer", *made}
    }


def test_python_examples_are_syntactically_complete() -> None:
    failures: list[str] = []
    for location, source in _all_python_sources():
        try:
            ast.parse(source)
        except SyntaxError as error:
            failures.append(
                f"{location}:{error.lineno}: {error.msg}\n"
                f"{error.text.rstrip() if error.text else source.rstrip()}"
            )

    assert not failures, "\n\n".join(failures)


def test_runnable_python_examples_match_current_public_signatures() -> None:
    public_objects = {
        name: getattr(cellucid, name)
        for name in cellucid.__all__
        if callable(getattr(cellucid, name))
    }
    signatures = {
        name: inspect.signature(public_object) for name, public_object in public_objects.items()
    }
    failures: list[str] = []

    for location, tree in _python_examples():
        made_by_others = _made_by_others(tree)
        for node in ast.walk(tree):
            # A name imported from the package is one the package exports.
            if isinstance(node, ast.ImportFrom) and node.module == "cellucid" and node.level == 0:
                failures.extend(
                    f"{location}:{node.lineno}: cellucid exports no {alias.name!r}"
                    for alias in node.names
                    if alias.name not in cellucid.__all__
                )
            if not isinstance(node, ast.Call):
                continue
            name = _call_name(node)
            # A call written cellucid.<name>(...) is a call of the package: the
            # name is one the package has, or the page documents a function
            # that does not exist.
            if (
                isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id == "cellucid"
                and name not in cellucid.__all__
            ):
                failures.append(f"{location}:{node.lineno}: cellucid.{name} is not a function of the package")
                continue
            # A method of what another package made is that package's (cNMF's model.prepare(...)).
            if (
                isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id in made_by_others
            ):
                continue
            # A method called on a viewer is the viewer's (viewer.pull(adata)
            # is AnnDataViewer.pull, not cellucid.pull(adata, source)).
            viewer_method = (
                isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name)
                and node.func.value.id == "viewer"
                and callable(getattr(cellucid.AnnDataViewer, name, None))
            )
            if viewer_method:
                signature = inspect.signature(getattr(cellucid.AnnDataViewer, name))
            elif name in signatures:
                signature = signatures[name]
            else:
                continue
            keywords = {keyword.arg for keyword in node.keywords if keyword.arg is not None}
            has_expansion = any(keyword.arg is None for keyword in node.keywords)
            has_starred_args = any(isinstance(argument, ast.Starred) for argument in node.args)
            takes_any_keyword = any(
                parameter.kind is inspect.Parameter.VAR_KEYWORD for parameter in signature.parameters.values()
            )
            unknown = [] if takes_any_keyword else sorted(keywords - set(signature.parameters))
            if unknown:
                failures.append(f"{location}:{node.lineno}: {name} has removed keywords {unknown}")
            if has_expansion or has_starred_args:
                failures.append(
                    f"{location}:{node.lineno}: {name} uses dynamic argument expansion, "
                    "so its exact current call contract cannot be verified"
                )
                continue

            parameters = list(signature.parameters.values())
            if (
                isinstance(node.func, ast.Attribute)
                and parameters
                and parameters[0].name in {"self", "cls"}
            ):
                parameters = parameters[1:]
            positional_parameters = [
                parameter
                for parameter in parameters
                if parameter.kind
                in {
                    inspect.Parameter.POSITIONAL_ONLY,
                    inspect.Parameter.POSITIONAL_OR_KEYWORD,
                }
            ]
            has_varargs = any(
                parameter.kind is inspect.Parameter.VAR_POSITIONAL for parameter in parameters
            )
            if len(node.args) > len(positional_parameters) and not has_varargs:
                failures.append(
                    f"{location}:{node.lineno}: {name} has too many positional arguments"
                )
            consumed_positionals = {
                parameter.name for parameter in positional_parameters[: len(node.args)]
            }
            missing_positionals = sorted(
                parameter.name
                for parameter in positional_parameters
                if parameter.default is inspect.Parameter.empty
                and parameter.name not in consumed_positionals
                and parameter.name not in keywords
            )
            if missing_positionals:
                failures.append(
                    f"{location}:{node.lineno}: {name} misses required positional "
                    f"arguments {missing_positionals}"
                )

            required_keywords = {
                parameter.name
                for parameter in parameters
                if parameter.kind is inspect.Parameter.KEYWORD_ONLY
                and parameter.default is inspect.Parameter.empty
            }
            missing = sorted(required_keywords - keywords)
            if missing:
                failures.append(
                    f"{location}:{node.lineno}: {name} misses required keywords {missing}"
                )

    assert not failures, "\n".join(failures)


def _r_sources() -> Iterator[tuple[str, str]]:
    """The R examples of the pages and of the R notebooks, as :func:`_python_sources`."""
    for path in _markdown_files():
        text = path.read_text(encoding="utf-8")
        for match in PYTHON_FENCE_PATTERN.finditer(text):
            if match.group("info").strip().lower() in R_FENCE_INFO:
                line = text[: match.start("source")].count("\n") + 1
                yield f"{path.relative_to(REPOSITORY_ROOT)}:{line}", textwrap.dedent(match.group("source"))
    for path in _notebook_files():
        notebook = json.loads(path.read_text(encoding="utf-8"))
        if notebook.get("metadata", {}).get("kernelspec", {}).get("language", "").lower() != "r":
            continue
        for cell_number, cell in enumerate(notebook.get("cells", []), start=1):
            if cell.get("cell_type") == "code":
                yield f"{path.relative_to(REPOSITORY_ROOT)}:cell {cell_number}", "".join(cell.get("source", []))


#: What is wrong with the R examples of the JSON file EXAMPLES ([where, source] each): an
#: example that does not parse, a call of a cellucid function that does not
#: exist, and a call its function does not take. R matches the arguments
#: itself (match.call); what lands in the dots of cellucid_view() and
#: cellucid_serve() must be an argument of cellucid_prepare().
_WRONG_R_CALLS = """local({
  exported <- getNamespaceExports('cellucid')
  wrong <- character()
  say <- function(...) wrong <<- c(wrong, paste0(...))
  check <- function(call, where) {
    named <- call[[1L]]
    if (is.call(named) && identical(named[[1L]], as.name('::'))) named <- named[[3L]]
    if (!is.name(named)) return()
    name <- as.character(named)
    if (!name %in% exported) {
      if (startsWith(name, 'cellucid_')) say(where, ': the package exports no ', name, '()')
      return()
    }
    fn <- getExportedValue('cellucid', name)
    given <- as.list(call)[-1L]
    if (!is.function(fn) || any(vapply(given, identical, NA, as.name('...')))) return()
    matched <- tryCatch(match.call(fn, call), error = function(e) {
      say(where, ': ', name, '(): ', conditionMessage(e))
      NULL
    })
    if (is.null(matched) || !name %in% c('cellucid_view', 'cellucid_serve')) return()
    unknown <- setdiff(names(given), c('', names(formals(fn)), names(formals(cellucid_prepare))))
    if (length(unknown)) say(where, ': ', name, '() takes no ', paste(unknown, collapse = ', '))
  }
  walk <- function(expression, where) {
    if (is.call(expression)) check(expression, where)
    if (!is.recursive(expression)) return()
    parts <- as.list(expression)
    # x[i, ] holds an empty argument, which cannot be passed on.
    for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) walk(parts[[i]], where)
  }
  for (example in jsonlite::fromJSON(EXAMPLES, simplifyVector = FALSE)) {
    parsed <- tryCatch(parse(text = example[[2L]], keep.source = FALSE), error = function(e) {
      say(example[[1L]], ': ', conditionMessage(e))
      NULL
    })
    for (expression in as.list(parsed)) walk(expression, example[[1L]])
  }
  wrong
})"""


def test_r_examples_match_the_current_signatures_of_the_r_package(tmp_path: Path) -> None:
    examples = tmp_path / "examples.json"
    examples.write_text(json.dumps(list(_r_sources())), encoding="utf-8")
    assert evaluated_by_r(_WRONG_R_CALLS.replace("EXAMPLES", json.dumps(examples.as_posix()))) == []


#: What the viewer refuses of the calls on standard input ([where, action, parameters] each), by the web app's own
#: check of each parameter.
_REFUSED_BY_THE_VIEWER = """
import { readFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const [catalogModule, schemaModule] = process.argv.slice(1).map(file => pathToFileURL(file).href);
const catalog = (await import(catalogModule)).getActionCatalog();
const { schemaProblem } = await import(schemaModule);
const refused = [];
for (const [where, action, params] of JSON.parse(readFileSync(0, 'utf8'))) {
  const properties = catalog.get(action).params.properties;
  for (const [name, value] of Object.entries(params)) {
    if (!Object.hasOwn(properties, name)) { refused.push(`${where}: ${action} takes no ${name}`); continue; }
    const schema = properties[name];
    const problem = schemaProblem(schema, value, name);
    if (problem !== null) refused.push(`${where}: ${action}: ${problem.message}`);
  }
}
process.stdout.write(JSON.stringify(refused));
"""


def _refused_by_the_viewer(calls: list[tuple[str, str, dict[str, object]]]) -> list[str]:
    # The packages' own parameter, of an action that writes a file: they put the file there, and the viewer hears nothing of it.
    catalog = action_catalog()
    calls = [
        (where, action, {name: value for name, value in params.items() if name != "save_to" or not writes_file(catalog[action])})
        for where, action, params in calls
    ]
    completed = subprocess.run(
        [
            node_executable("the check of the printed action calls"), "--input-type=module", "-e", _REFUSED_BY_THE_VIEWER,
            str(web_file("assets/js/app/actions/index.js")), str(web_file("assets/js/app/actions/schema.js")),
        ],
        input=json.dumps(calls), capture_output=True, text=True, encoding="utf-8", check=False, timeout=CHILD_PROCESS_FENCE,
    )
    assert completed.returncode == 0, completed.stderr
    return json.loads(completed.stdout)


def test_the_python_pages_call_the_viewers_actions_with_values_it_takes() -> None:
    """``viewer.<action>(...)`` and ``viewer.act("<action>", ...)`` as the pages print them: a value written out
    (not a variable) is one the viewer takes."""
    by_method = {tool_name(action): action for action in action_catalog()}
    calls = []
    for location, tree in _python_examples():
        for node in ast.walk(tree):
            if not (
                isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and isinstance(node.func.value, ast.Name) and node.func.value.id == "viewer"
            ):
                continue
            action = by_method.get(node.func.attr)
            if node.func.attr == "act" and node.args and isinstance(node.args[0], ast.Constant):
                action = node.args[0].value
            if action is None:
                continue
            params = {}
            for keyword in node.keywords:
                if keyword.arg is None:
                    continue
                with contextlib.suppress(ValueError):
                    params[keyword.arg.rstrip("_")] = ast.literal_eval(keyword.value)
            calls.append((f"{location}:{node.lineno}", action, params))
    assert calls, "the pages call the viewer's actions"
    assert _refused_by_the_viewer(calls) == []


#: The calls of cellucid-r's action functions among the R examples of the JSON file EXAMPLES, as
#: [where, action, parameters], each with the values it writes out (constants, c() and list() of them).
_R_ACTION_CALLS = """local({
  actions <- unlist(TYPES)
  names(actions) <- paste0('cellucid_', gsub('[.-]', '_', actions))
  calls <- list()
  written_out <- function(value) all(all.names(value) %in% c('c', 'list', '-', '(', ':'))
  check <- function(call, where) {
    name <- as.character(call[[1L]])
    if (length(name) != 1L || !name %in% names(actions)) return()
    given <- tryCatch(as.list(match.call(getExportedValue('cellucid', name), call))[-(1:2)], error = function(e) list())
    given <- given[vapply(given, written_out, NA)]
    params <- lapply(given, eval, baseenv())
    calls[[length(calls) + 1L]] <<- list(where, actions[[name]], params)
  }
  walk <- function(expression, where) {
    if (is.call(expression) && is.name(expression[[1L]])) check(expression, where)
    if (!is.recursive(expression)) return()
    parts <- as.list(expression)
    for (i in seq_along(parts)) if (!identical(parts[[i]], quote(expr = ))) walk(parts[[i]], where)
  }
  for (example in jsonlite::fromJSON(EXAMPLES, simplifyVector = FALSE)) {
    for (expression in as.list(parse(text = example[[2L]], keep.source = FALSE))) walk(expression, example[[1L]])
  }
  as.character(jsonlite::toJSON(calls, auto_unbox = TRUE, null = 'null', digits = NA))
})"""


def test_the_r_pages_call_the_viewers_actions_with_values_it_takes(tmp_path: Path) -> None:
    examples = tmp_path / "examples.json"
    examples.write_text(json.dumps(list(_r_sources())), encoding="utf-8")
    catalog = action_catalog()
    types = f"c({', '.join(map(json.dumps, catalog))})"
    [made] = evaluated_by_r(
        _R_ACTION_CALLS.replace("EXAMPLES", json.dumps(examples.as_posix())).replace("TYPES", types)
    )
    calls = json.loads(made)
    for _where, action, params in calls:
        if params == []:
            continue
        for name, value in params.items():
            # R has no single value apart from a list of one: cellucid-r sends either as the action takes it.
            if catalog[action]["params"]["properties"].get(name, {}).get("type") == "array" and not isinstance(value, list):
                params[name] = [value]
    assert calls, "the pages call the viewer's actions"
    assert _refused_by_the_viewer([(where, action, params or {}) for where, action, params in calls]) == []


def test_the_api_map_names_every_public_name() -> None:
    api_map = (
        DOCS_ROOT / "user_guide" / "python_package" / "g_api_reference_coverage" / "01_public_functions_and_classes.md"
    ).read_text(encoding="utf-8")
    assert [name for name in cellucid.__all__ if not re.search(rf"cellucid\.{re.escape(name)}\b", api_map)] == []


def test_documented_vector_declarations_follow_the_vector_field_key_rule() -> None:
    """Every documented vector declaration binds by the vector-field key rule.

    A vector field is ``obsm['<field>_<basis>']`` over ``obsm['X_<basis>']``
    (:func:`cellucid.data_mapping.parse_vector_field_key`). A documented
    ``obsm`` dictionary must therefore name the embedding each of its vector
    keys is drawn over, and a per-dimension UMAP grammar, which is not the
    rule, is not described as one.
    """
    failures: list[str] = []
    for location, tree in _python_examples():
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            for keyword in node.keywords:
                # prepare() binds each vector field to the embedding it is
                # drawn over, so every value of its vector_fields= mapping is
                # a mapping of 'X_<basis>' embedding keys to arrays.
                if (
                    _call_name(node) == "prepare"
                    and keyword.arg == "vector_fields"
                    and isinstance(keyword.value, ast.Dict)
                ):
                    for value in keyword.value.values:
                        if not isinstance(value, ast.Dict):
                            failures.append(
                                f"{location}:{value.lineno}: prepare vector field is not "
                                "bound to embedding keys"
                            )
                            continue
                        for key in value.keys:
                            if (
                                isinstance(key, ast.Constant)
                                and isinstance(key.value, str)
                                and not key.value.startswith(EMBEDDING_KEY_PREFIX)
                            ):
                                failures.append(
                                    f"{location}:{key.lineno}: prepare binds a vector field "
                                    f"to {key.value!r}, which is not an 'X_<basis>' key"
                                )
                # An obsm dictionary that declares a vector-looking key next to
                # embeddings must name the embedding that key is drawn over.
                if keyword.arg != "obsm" or not isinstance(keyword.value, ast.Dict):
                    continue
                keys = [
                    key.value
                    for key in keyword.value.keys
                    if isinstance(key, ast.Constant) and isinstance(key.value, str)
                ]
                if not any(key.startswith(EMBEDDING_KEY_PREFIX) for key in keys):
                    continue
                for key in keys:
                    if key.startswith(("velocity", "T_fwd", "T_bwd")) and (
                        parse_vector_field_key(key, set(keys)) is None
                    ):
                        failures.append(
                            f"{location}:{keyword.value.lineno}: obsm vector {key!r} names no "
                            f"embedding among {sorted(keys)}"
                        )

    assert not failures, "\n".join(failures)


_FIGURE = re.compile(r"(?ms)^(?P<fence>`{3,})\{figure\}.*?^(?P=fence)[ \t]*$")


def _lists_from_the_first(names: list[str], text: str) -> Iterator[list[str]]:
    """Each list of ``text`` that starts at the first of ``names`` and goes on with others of them.

    ``Prepare (from counts), Integration and Clustering`` is one: a name may
    carry its words in brackets, and the last ``and``.
    """
    name = "|".join(sorted(map(re.escape, names), key=len, reverse=True))
    item = rf"(?:{name})(?: \([^()]*\))?"
    flat = re.sub(r"\s+", " ", text.replace("**", ""))
    for found in re.finditer(rf"\b{re.escape(names[0])}(?: \([^()]*\))?(?:(?:, and |, | and ){item})+", flat):
        yield re.findall(rf"(?:^|, and |, | and )({name})", re.sub(r" \([^()]*\)", "", found.group()))


def test_every_list_of_the_families_of_compute_names_them_all() -> None:
    """A new family reaches every page and README that lists them.

    What a picture shows is said by its own words, so a figure is not read.
    """
    sections = exported_by_web("app/compute/rows.js", "ACCORDION_SECTIONS")["ACCORDION_SECTIONS"]
    families = [row["title"] for section in sections for row in section["rows"] if row["kind"] == "family"]
    pages = [*_markdown_files(), sibling_file("cellucid", "README.md"), sibling_file("cellucid-r", "README.md")]
    lists = [
        (path, listed)
        for path in pages if "_build" not in path.parts
        for listed in _lists_from_the_first(families, _FIGURE.sub("", path.read_text(encoding="utf-8")))
    ]
    assert lists
    assert [f"{path}: {', '.join(listed)}" for path, listed in lists if listed != families] == []


def test_the_pages_say_how_large_the_downloaded_web_app_is() -> None:
    """The size a page gives for the first download is that of what a start fetches, compressed, within a tenth of it."""
    needed = [name.split("?")[0] for name in json.loads(web_file("assets/offline-files.json").read_text(encoding="utf-8"))]
    fetched = sum(
        len(gzip.compress(web_file(name).read_bytes(), 6))
        for name in {"index.html", "assets/offline-files.json", *needed}
    ) / 1e6
    stated = {
        path.relative_to(DOCS_ROOT).as_posix(): int(size)
        for path in sorted((DOCS_ROOT / "user_guide").rglob("*.md"))
        for size in re.findall(
            r"(?:\bapp|\bit|www\.cellucid\.com`)\s+\(about\s+(\d+)\s+MB\b", path.read_text(encoding="utf-8")
        )
    }
    assert len(stated) >= 5, stated
    wrong = {page: size for page, size in stated.items() if abs(size - fetched) > fetched / 10}
    assert not wrong, f"a first start fetches {fetched:.1f} MB: {wrong}"


def test_server_and_jupyter_docs_state_exact_current_security_and_loading() -> None:
    text_by_path = {
        path.relative_to(REPOSITORY_ROOT): path.read_text(encoding="utf-8")
        for path in _markdown_files()
    }
    failures: list[str] = []
    # ``?data=http://127.0.0.1:8000/`` names a static host for the web app to
    # read from, not a Cellucid server's launch, so it is not a Viewer URL.
    bare_loopback_viewer = re.compile(
        r"(?<!data=)http://127\.0\.0\.1:(?:<port>|\d+)/"
        r"(?=(?:\s|[`)\],.;:]|$))"
    )
    launch_text_by_path = dict(text_by_path)
    launch_text_by_path.update(
        {
            path.relative_to(REPOSITORY_ROOT): path.read_text(encoding="utf-8")
            for path in _notebook_files()
        }
    )
    for path, text in launch_text_by_path.items():
        for line_number, line in enumerate(text.splitlines(), start=1):
            if bare_loopback_viewer.search(line):
                failures.append(
                    f"{path}:{line_number}: server launch "
                    "must use its exact printed Viewer URL"
                )

    session_route = re.compile(r"/_cellucid/session_bundle\?[^\s`]*")
    for path, text in text_by_path.items():
        for line_number, line in enumerate(text.splitlines(), start=1):
            for match in session_route.finditer(line):
                if "viewerToken=" not in match.group(0):
                    failures.append(f"{path}:{line_number}: session upload route omits viewerToken")
    assert not failures, "\n".join(failures)


def test_bundled_tutorial_h5ad_uses_the_exact_current_root_encoding() -> None:
    with h5py.File(TUTORIAL_H5AD, "r") as handle:
        assert handle.attrs["encoding-type"] == "anndata"
        assert handle.attrs["encoding-version"] == "0.1.0"
        assert "X_umap_2d" in handle["obsm"]
        assert "X_umap" not in handle["obsm"]


def test_every_documented_screenshot_uses_its_intrinsic_responsive_width() -> None:
    screenshot_root = (DOCS_ROOT / "_static" / "screenshots").resolve()
    referenced: set[Path] = set()
    declared_widths: dict[Path, set[str]] = {}
    figure_count = 0

    for page in sorted(DOCS_ROOT.rglob("*.md")):
        lines = page.read_text(encoding="utf-8").splitlines()
        for index, line in enumerate(lines):
            if not line.startswith("```{figure} "):
                continue
            target = line.removeprefix("```{figure} ")
            image = (page.parent / target).resolve()
            if image.suffix.lower() != ".png":
                continue
            assert image.is_relative_to(screenshot_root), (page, target)
            assert image.is_file(), (page, target)

            closing_index = lines.index("```", index + 1)
            options = lines[index + 1 : closing_index]
            alt_options = [
                option.removeprefix(":alt: ") for option in options if option.startswith(":alt: ")
            ]
            width_options = [
                option.removeprefix(":width: ")
                for option in options
                if option.startswith(":width: ")
            ]
            assert len(alt_options) == 1 and alt_options[0].strip()
            assert len(width_options) == 1

            intrinsic_width, _ = _validated_png_dimensions(image)
            expected_width = f"{intrinsic_width}px"
            assert width_options[0] == expected_width, (
                page.relative_to(REPOSITORY_ROOT),
                target,
                intrinsic_width,
                width_options[0],
            )

            referenced.add(image)
            declared_widths.setdefault(image, set()).add(width_options[0])
            figure_count += 1

    screenshots = {path.resolve() for path in screenshot_root.rglob("*.png")}
    assert len(screenshots) >= 38
    assert figure_count >= 97
    assert referenced == screenshots
    assert all(len(widths) == 1 for widths in declared_widths.values())

# Published images that ``docs/_tooling/screenshots/captures.json`` has no record
# for, so ``node capture.mjs check`` cannot re-verify them (an empty screenshot
# would pass unseen). Every published image is a scenario capture: a new image
# gets a scenario and a record, never an allowance here.
UNPROVENANCED_SCREENSHOT_BUDGET = 0

# Records whose ``sha256`` does not describe the file they name, so the published
# bytes have no provenance even though a record exists. Recapturing the scenario
# is the fix; correcting the digest in place would be inventing provenance for an
# image nobody can show came from that run.
DIVERGENT_SCREENSHOT_RECORDS: frozenset[str] = frozenset()

# What a record holds, as ``capture.mjs`` writes it: the image (``sha256``, its
# sizes and format), how it was taken, the Cellucid version of the application
# it shows (``cellucid_version``) and the browser. ``quality`` is a WebP's.
SCREENSHOT_RECORD_FIELDS = frozenset({
    "id", "topic", "name", "describes", "dataset", "theme", "viewport", "device_scale_factor", "crop",
    "captured_css", "native_px", "emitted_px", "format", "cursor", "rings", "settled", "uses_timeout",
    "page_errors", "sha256", "cellucid_version", "browser", "captured_at",
})  # fmt: skip


def _version_tuple(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def test_screenshot_provenance_records_describe_the_published_images() -> None:
    """``captures.json`` must describe the bytes actually published, and the
    set of images it cannot account for must only ever shrink."""
    screenshot_root = (DOCS_ROOT / "_static" / "screenshots").resolve()
    manifest = json.loads(
        (DOCS_ROOT / "_tooling" / "screenshots" / "captures.json").read_text(
            encoding="utf-8"
        )
    )
    assert manifest["version"] == 1

    recorded: set[Path] = set()
    divergent: set[str] = set()
    for capture_id, record in manifest["captures"].items():
        assert set(record) - {"quality"} == SCREENSHOT_RECORD_FIELDS, (
            capture_id,
            sorted(set(record) ^ SCREENSHOT_RECORD_FIELDS),
        )
        for field in ("topic", "name", "sha256", "cellucid_version"):
            assert record.get(field), (capture_id, field)
        # The release the image shows: a Cellucid version, and never one
        # newer than this repository's.
        assert re.fullmatch(r"\d+\.\d+\.\d+", record["cellucid_version"]), (capture_id, record["cellucid_version"])
        assert _version_tuple(record["cellucid_version"]) <= _version_tuple(cellucid.__version__), (
            capture_id,
            record["cellucid_version"],
        )
        extension = record.get("format", "png")
        assert extension in {"png", "webp"}, (capture_id, extension)
        image = (screenshot_root / record["topic"] / f"{record['name']}.{extension}").resolve()
        assert image.is_file(), (capture_id, image)
        recorded.add(image)
        digest = hashlib.sha256(image.read_bytes()).hexdigest()
        if digest != record["sha256"]:
            divergent.add(capture_id)

    assert divergent == set(DIVERGENT_SCREENSHOT_RECORDS), sorted(
        divergent.symmetric_difference(DIVERGENT_SCREENSHOT_RECORDS)
    )

    published = {path.resolve() for path in screenshot_root.rglob("*.png")}
    unprovenanced = published - recorded
    assert len(unprovenanced) <= UNPROVENANCED_SCREENSHOT_BUDGET, sorted(
        str(path.relative_to(screenshot_root)) for path in unprovenanced
    )
    # WebP captures are new, so none of them is allowed to lack a record.
    webp = {path.resolve() for path in screenshot_root.rglob("*.webp")}
    assert webp <= recorded, sorted(
        str(path.relative_to(screenshot_root)) for path in webp - recorded
    )


def test_the_capture_tool_emits_only_from_a_web_tree_without_uncommitted_changes(tmp_path: Path) -> None:
    """``capture.mjs --emit`` writes the published images and their records,
    and the application it serves is the web repository's files on disk: it
    refuses, before anything starts, while that tree has uncommitted changes."""
    node = node_executable("the screenshot capture tool")
    git = shutil.which("git")
    if git is None:
        pytest.skip("git is not installed: the capture tool's check of the web tree cannot run.")
    tooling = DOCS_ROOT / "_tooling" / "screenshots"
    manifest_before = (tooling / "captures.json").read_bytes()
    scenario = next(iter(json.loads(manifest_before)["captures"]))

    web = tmp_path / "cellucid"
    web.mkdir()
    (web / "index.html").write_text('<meta name="cellucid-version" content="0.0.1" />\n', encoding="utf-8")
    # The first thing the tool asks the web tree once it goes on is its ports: this stand-in records that, and fails.
    started = tmp_path / "web-tree-asked"
    (web / "scripts").mkdir()
    (web / "scripts" / "browser-test-ports.mjs").write_text(
        "import { writeFileSync } from 'node:fs';\n"
        "export function resolveBrowserTestPorts() {\n"
        "  writeFileSync(process.env.CELLUCID_TEST_STARTED_MARKER, 'asked');\n"
        "  throw new Error('a stand-in holds no app');\n"
        "}\n",
        encoding="utf-8",
    )

    def run_git(*arguments: str) -> None:
        subprocess.run(
            [git, "-c", "user.name=test", "-c", "user.email=test@example.invalid", *arguments],
            cwd=web, check=True, capture_output=True,
        )

    run_git("init", "--quiet")
    run_git("add", "index.html", "scripts")
    run_git("commit", "--quiet", "-m", "a web tree")

    def emit() -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [node, str(tooling / "capture.mjs"), "shoot", scenario, "--emit"],
            env={**os.environ, "CELLUCID_WEB_ROOT": str(web), "CELLUCID_TEST_STARTED_MARKER": str(started)},
            capture_output=True, text=True, encoding="utf-8", check=False, timeout=CHILD_PROCESS_FENCE,
        )

    # A committed tree is not refused: the run goes on to the web tree, which this stand-in fails.
    committed = emit()
    assert committed.returncode != 0
    assert started.exists(), committed.stderr

    # A tree with uncommitted changes is refused before anything starts or is written, and the paths are named.
    started.unlink()
    (web / "index.html").write_text('<meta name="cellucid-version" content="0.0.2" />\n', encoding="utf-8")
    (web / "scratch.js").write_text("// not committed\n", encoding="utf-8")
    refused = emit()
    assert refused.returncode != 0
    assert not started.exists(), refused.stderr
    assert "index.html" in refused.stderr and "scratch.js" in refused.stderr
    assert (tooling / "captures.json").read_bytes() == manifest_before


def test_the_capture_tool_knows_every_picture_and_places_what_it_publishes(tmp_path: Path) -> None:
    """A recapture is one command. Every picture a page shows, a placeholder
    too, is a scenario's and every scenario's picture is shown; and what is
    published is written into the pages that show it, a placeholder replaced."""
    node = node_executable("the screenshot capture tool")
    tooling = DOCS_ROOT / "_tooling" / "screenshots"

    listed = subprocess.run(
        [node, str(tooling / "capture.mjs"), "list"],
        capture_output=True, text=True, encoding="utf-8", check=False, timeout=CHILD_PROCESS_FENCE,
    )
    assert listed.returncode == 0, listed.stderr
    assert "NO PAGE SHOWS IT" not in listed.stdout

    docs = tmp_path / "docs"
    pictures = docs / "_static" / "screenshots" / "topic"
    pictures.mkdir(parents=True)
    (pictures / "new.svg").write_text("<svg/>", encoding="utf-8")
    (docs / "guide").mkdir()
    page = docs / "guide" / "page.md"
    kept = "```{figure} ../_static/screenshots/topic/other.png\n:alt: Another.\n:width: 10px\n\nKept.\n```\n"
    # Lines end as in every checkout of the docs, on Windows too (.gitattributes).
    page.write_text(
        "```{figure} ../_static/screenshots/topic/new.svg\n:alt: Placeholder.\n:width: 480px\n\nThe caption.\n```\n" + kept,
        encoding="utf-8", newline="\n",
    )
    home = docs / "index.md"
    home.write_text(
        '<img src="_static/screenshots/topic/wide.webp" width="1" height="1" alt="Old">\n', encoding="utf-8", newline="\n"
    )
    script = """
        const [module, docs] = process.argv.slice(1);
        const { pagesByPicture, placePicture } = await import(module);
        const pages = await pagesByPicture(docs);
        const describes = 'What "it" shows, $& included.';
        await placePicture(docs, pages.get('topic/new'), { topic: 'topic', name: 'new', describes, emitted_px: '640x20', format: 'png' });
        await placePicture(docs, pages.get('topic/wide'), { topic: 'topic', name: 'wide', describes, emitted_px: '1080x750', format: 'webp' });
    """
    subprocess.run(
        [node, "--input-type=module", "-e", script, (tooling / "pages.mjs").as_uri(), str(docs)],
        check=True, timeout=CHILD_PROCESS_FENCE,
    )
    assert page.read_text(encoding="utf-8") == (
        '```{figure} ../_static/screenshots/topic/new.png\n:alt: What "it" shows, $& included.\n:width: 640px\n\nThe caption.\n```\n' + kept
    )
    assert home.read_text(encoding="utf-8") == (
        '<img src="_static/screenshots/topic/wide.webp" width="1080" height="750" alt="What &quot;it&quot; shows, $&amp; included.">\n'
    )
    assert not (pictures / "new.svg").exists()


def _webp_dimensions(path: Path) -> tuple[int, int]:
    payload = path.read_bytes()
    assert payload[:4] == b"RIFF" and payload[8:12] == b"WEBP", path
    chunk = payload[12:16]
    if chunk == b"VP8X":
        width = int.from_bytes(payload[24:27], "little") + 1
        height = int.from_bytes(payload[27:30], "little") + 1
        return width, height
    if chunk == b"VP8 ":
        assert payload[23:26] == b"\x9d\x01\x2a", path
        width, height = struct.unpack("<HH", payload[26:30])
        return width & 0x3FFF, height & 0x3FFF
    assert chunk == b"VP8L" and payload[20] == 0x2F, path
    bits = int.from_bytes(payload[21:25], "little")
    return (bits & 0x3FFF) + 1, ((bits >> 14) & 0x3FFF) + 1


HTML_IMAGE = re.compile(r"<img\b[^>]*>", re.DOTALL)
HTML_ATTRIBUTE = re.compile(r'([a-z]+)="([^"]*)"')


def test_every_page_placed_image_declares_its_intrinsic_size() -> None:
    """A page that places a WebP capture itself (the home page) states the
    file's own size, so the browser reserves its box before it loads, names
    only files that exist, and leaves no WebP capture unreferenced."""
    screenshot_root = (DOCS_ROOT / "_static" / "screenshots").resolve()
    referenced: set[Path] = set()
    for page in sorted(DOCS_ROOT.rglob("*.md")):
        if "_build" in page.parts:
            continue
        for tag in HTML_IMAGE.findall(page.read_text(encoding="utf-8")):
            attributes = dict(HTML_ATTRIBUTE.findall(tag))
            if "_static/screenshots/" not in attributes.get("src", ""):
                continue
            image = (page.parent / attributes["src"]).resolve()
            assert image.suffix == ".webp" and image.is_file(), (page, attributes["src"])
            assert attributes.get("alt", "").strip(), (page, attributes["src"])
            assert (int(attributes["width"]), int(attributes["height"])) == _webp_dimensions(
                image
            ), (page, attributes["src"])
            referenced.add(image)
            for candidate in attributes.get("srcset", "").split(","):
                if not candidate.strip():
                    continue
                source, descriptor = candidate.split()
                variant = (page.parent / source).resolve()
                assert variant.is_file(), (page, source)
                assert descriptor == f"{_webp_dimensions(variant)[0]}w", (page, source)
                referenced.add(variant)

    published = {path.resolve() for path in screenshot_root.rglob("*.webp")}
    assert referenced == published, sorted(
        str(path.relative_to(screenshot_root)) for path in published ^ referenced
    )


# Every page that enumerates the viewer's hook decorators, and the name of the
# heading or lead-in that makes the list read as complete. A hook added to
# ``AnnDataViewer`` has to reach all of them: with no check tying these lists to
# the class, a page silently lacks one.
HOOK_ENUMERATION_PAGES = (
    "docs/user_guide/web_app/b_data_loading/05_jupyter_tutorial.md",
    "docs/user_guide/python_package/e_jupyter_hooks/"
    "01_overview_bidirectional_communication.md",
    "docs/user_guide/python_package/e_jupyter_hooks/16_reference.md",
    "docs/user_guide/python_package/b_concepts_mental_models/"
    "01_what_is_a_viewer_object.md",
    "docs/user_guide/python_package/h_developer_docs/"
    "10_jupyter_embedding_architecture.md",
)

# The web build reports a refused command as ``command_error``
# (``data/viewer-host-source.js`` ``_reportMessageFailure``) whenever the host's
# ``/_cellucid/protocol`` lists the event, and the Python and R hosts list it.
# A page that still hedges the hook as arriving "only from the web build that
# emits it" tells a reader to doubt a working hook.
COMMAND_ERROR_HEDGE = re.compile(
    r"(?:only the web build that emits|sent only by the web build that emits)"
    r" `command_error`",
    re.IGNORECASE,
)


def test_every_documented_hook_list_matches_the_viewer_decorator_surface() -> None:
    from cellucid.jupyter import AnnDataViewer

    hooks = {
        name
        for name, member in inspect.getmembers(AnnDataViewer, lambda value: isinstance(value, property))
        if name.startswith("on_")
    }
    assert hooks == {
        "on_selection",
        "on_hover",
        "on_click",
        "on_ready",
        "on_command_error",
        "on_data_mapping",
        "on_message",
        "on_history_change",
    }, hooks

    failures: list[str] = []
    for relative in HOOK_ENUMERATION_PAGES:
        page = (REPOSITORY_ROOT / relative).read_text(encoding="utf-8")
        # The sentence is wrapped differently on every page, so match it against
        # the page with its line breaks collapsed rather than as written.
        unwrapped = " ".join(page.split())
        for hook in sorted(hooks):
            if hook not in page:
                failures.append(f"{relative}: hook list omits {hook}")
        if COMMAND_ERROR_HEDGE.search(unwrapped) is not None:
            failures.append(
                f"{relative}: hedges on_command_error as arriving only from a web build "
                "that emits command_error; the current web build emits it"
            )

    assert not failures, "\n".join(failures)


# The pages that print the route's body. A capability list written out in prose
# is a claim about what the server answers, so it is checked against the answer
# rather than proof-read.
PROTOCOL_BODY_PAGES = (
    "docs/user_guide/python_package/h_developer_docs/"
    "09_server_mode_architecture_endpoints_and_security.md",
    "docs/user_guide/python_package/h_developer_docs/"
    "11_hooks_events_protocol_and_schema.md",
)


def test_every_documented_capability_body_matches_the_served_document() -> None:
    from cellucid.jupyter._wire import _protocol_capability_document

    served = _protocol_capability_document()
    failures: list[str] = []
    for relative in PROTOCOL_BODY_PAGES:
        page = (REPOSITORY_ROOT / relative).read_text(encoding="utf-8")
        bodies = [
            match.group("source")
            for match in PYTHON_FENCE_PATTERN.finditer(page)
            if match.group("info").strip() == "json" and '"commands"' in match.group("source")
        ]
        if len(bodies) != 1:
            failures.append(f"{relative}: expected exactly one capability body, found {len(bodies)}")
            continue
        if json.loads(bodies[0]) != served:
            failures.append(f"{relative}: capability body does not match /_cellucid/protocol")

    assert not failures, "\n".join(failures)


PREPARATION_DOCS = DOCS_ROOT / "user_guide" / "python_package" / "c_data_preparation_api"
SPECIFICATION = PREPARATION_DOCS / "09_cellucid_ready_anndata_specification.md"


def _table_keys(section: str) -> list[str]:
    """The backticked first-column keys of the first Markdown table in ``section``."""
    keys: list[str] = []
    for line in section.splitlines():
        if not line.startswith("| `"):
            if keys:
                break
            continue
        keys.extend(re.findall(r"`([A-Za-z0-9_]+)`", line.split("|")[1]))
    return keys


def test_prepare_reference_signature_is_the_runtime_signature() -> None:
    """The signature block in the API reference is ``inspect.signature(prepare)``."""
    page = (
        DOCS_ROOT / "user_guide" / "python_package" / "g_api_reference_coverage" / "api" / "prepare.md"
    ).read_text(encoding="utf-8")
    block = page.split("## Signature", 1)[1].split("```text", 1)[1].split("```", 1)[0]
    documented: list[tuple[str, str | None]] = []
    keyword_only = False
    for raw in block.splitlines():
        entry = raw.strip().rstrip(",")
        if not entry or entry.endswith("(") or entry.startswith(")"):
            continue
        if entry == "*":
            keyword_only = True
            continue
        name, _, default = entry.partition("=")
        documented.append((name, default or None))
        assert keyword_only or name == "out_path", name

    signature = inspect.signature(cellucid.prepare)
    runtime = [
        (name, None if parameter.default is inspect.Parameter.empty else repr(parameter.default))
        for name, parameter in signature.parameters.items()
    ]
    assert documented == runtime
    assert [
        name
        for name, parameter in signature.parameters.items()
        if parameter.kind is not inspect.Parameter.KEYWORD_ONLY
    ] == ["out_path"]


def test_the_prepare_reference_names_the_logger_and_the_fields_of_a_note(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The reference's "Reading the notes" names the logger ``prepare()``
    logs its notes to and, in its table, the attributes each record carries:
    those of a note logged by a real call."""
    from dataclasses import fields

    import numpy as np
    import pandas as pd

    from cellucid.prepare_data._data import NOTES_LOGGER, Note

    page = (
        DOCS_ROOT / "user_guide" / "python_package" / "g_api_reference_coverage" / "api" / "prepare.md"
    ).read_text(encoding="utf-8")
    section = page.split("## Reading the notes", 1)[1].split("\n## ", 1)[0]
    assert f"logging.getLogger({NOTES_LOGGER!r})".replace("'", '"') in section
    table = re.findall(r"^\| `(\w+)` \|", section, re.M)
    assert table == [field.name for field in fields(Note)]
    cellucid.prepare(
        tmp_path / "n.zarr", format="zarr", gene_expression=np.ones((2, 3)),
        var=pd.DataFrame(index=["g1", "g2", "g3"]), dataset_id="n", dataset_name="N",
    )
    records = [record for record in caplog.records if record.name == NOTES_LOGGER]
    assert records and all(all(hasattr(record, name) for name in table) for record in records)


#: The records the packages keep in ``uns['cellucid']`` on the object a person
#: works with (an apply, a pull); ``prepare()`` never writes them.
PACKAGE_RECORD_KEYS = {"history_applied", "gene_sets", "pulled", "computed", "analyses"}
#: The record the web app keeps in a Zarr folder it saved into (``in_place``);
#: ``prepare()`` never writes it.
FOLDER_RECORD_KEYS = {"in_place"}


def test_specification_lists_exactly_the_uns_cellucid_keys_the_writer_and_viewer_use(
    tmp_path: Path,
) -> None:
    """The ``uns['cellucid']`` and ``defaults`` tables match what ``prepare()`` writes.

    The viewer's own key lists (``anndata-cellucid-metadata.js`` and
    ``requireAnnDataLaunchDefaults``) are restated here; a change to either is
    a change to the specification page and to this list together.
    """
    import anndata as ad
    import numpy as np
    import pandas as pd

    text = SPECIFICATION.read_text(encoding="utf-8")
    top = _table_keys(text.split("## 2. `uns['cellucid']`", 1)[1])
    defaults = _table_keys(text.split("### `defaults`", 1)[1])
    assert top == [
        "schema", "id", "name", "description", "citation", "source", "defaults", "outlierQuantiles", "totalCounts",
        "priority", "history_applied", "gene_sets", "pulled", "computed", "analyses", "in_place",
    ]
    assert defaults == [
        "embedding1d",
        "embedding2d",
        "embedding3d",
        "knn",
        "modality",
        "expression",
        "geneIdColumn",
        "latentKey",
        "vectorFieldDefault",
        "obsKeys",
        "normalizeEmbeddings",
        "centroidMinPoints",
    ]

    rng = np.random.default_rng(0)
    path = cellucid.prepare(
        tmp_path / "every-key.h5ad",
        format="h5ad",
        embeddings={"X_umap": rng.normal(size=(6, 2)), "X_umap_3d": rng.normal(size=(6, 3))},
        dataset_id="every-key",
        dataset_name="Every key",
        # Counts, so each cell's total is recorded (totalCounts).
        gene_expression=rng.poisson(2.0, size=(6, 3)).astype(np.float32),
        var=pd.DataFrame(index=["g1", "g2", "g3"]),
        vector_fields={"velocity": {"X_umap": rng.normal(size=(6, 2))}},
        dataset_description="All of them.",
        citation_text="Doe 2026",
        citation_url="https://example.org",
        source_name="Synthetic",
        source_url="https://example.org/source",
        embedding_defaults={"1d": ("X_umap", [1]), "2d": "X_umap", "3d": "X_umap_3d"},
        latent_key="X_umap_3d",
        vector_field_default="velocity",
        normalize_embeddings=False,
        centroid_min_points=3,
    )
    written = ad.read_h5ad(path).uns["cellucid"]
    assert set(written) <= set(top) - PACKAGE_RECORD_KEYS - FOLDER_RECORD_KEYS
    assert set(written["defaults"]) <= set(defaults)
    # Everything prepare() can write is written here, except the two defaults
    # it leaves to the viewer (knn, expression), the two it needs obs/var for,
    # and the modality, which only a MuData has.
    assert set(written) == set(top) - PACKAGE_RECORD_KEYS - FOLDER_RECORD_KEYS
    assert set(written["defaults"]) == set(defaults) - {
        "knn",
        "expression",
        "obsKeys",
        "geneIdColumn",
        "modality",
    }
