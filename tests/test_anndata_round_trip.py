"""The AnnData round-trip matrix in Python: every case of the shared case table
(``fixtures/anndata_round_trip.json``, written by the web repository's
``scripts/generate-round-trip-cases.mjs``) whose driver is cellucid-python,
run as a person runs it.

A case's input is a file of the web repository's ``tests/fixtures/round-trip/``
read by anndata or mudata; its step is cellucid's apply of each of the case's
entries of a golden session (writer ``python``: every plan compared with the
golden's, then the object written as the step says), or ``prepare()`` of the
input (``prepare-py``). Each reader then reads what was written:

- ``anndata``: anndata reads the file (a MuData's every element through
  ``anndata.io.read_elem``), and each element the expectation names equals
  the golden's, or the input's for a prepared file;
- ``mudata``: mudata reads it, held to the same;
- ``scanpy``: each element's scanpy calls run (``round_trip_dump.scanpy_reads``).

Expectations are the table's, made from the goldens; the values come from the
golden's expected file and the session itself, never from the table. A
case's ``open`` marks name what an open defect holds back: each must fail,
and one that passes fails the case as an unrecorded fix.

The tier comes from ``CELLUCID_ROUND_TRIP_TIER``: ``core``, ``full`` (the
default) or ``heavy``; the core cases also carry the ``core`` mark.
"""

from __future__ import annotations

import json
import os
import re
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from _golden_elements import assert_analysis, assert_element, element
from _web_root import assert_shared_file, sibling_root, siblings_required
from round_trip_dump import _Opened, dump_path, scanpy_reads

import cellucid
from cellucid import CellucidSession, prepare, read_session
from cellucid.anndata_session._apply import GENE_SET_PREFIX
from cellucid.anndata_session._computed import computed_structures
from cellucid.anndata_session._highlights import highlight_column

HERE = Path(__file__).parent
TABLE = json.loads((HERE / "fixtures" / "anndata_round_trip.json").read_text(encoding="utf-8"))
STRUCTURES = computed_structures()["structures"]
TIERS = {"core": ("core",), "full": ("core", "full"), "heavy": ("core", "full", "heavy")}


def _tiers() -> tuple[str, ...]:
    tier = os.environ.get("CELLUCID_ROUND_TRIP_TIER", "full")
    if tier not in TIERS:
        raise ValueError(f"CELLUCID_ROUND_TRIP_TIER must be core, full or heavy, not {tier}.")
    return TIERS[tier]


#: The cases this package's driver runs at the current tier.
CASES = [kase for kase in TABLE["cases"] if kase["driver"] == "cellucid-python" and kase["tier"] in _tiers()]


def test_the_case_table_is_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("tests/fixtures/anndata_round_trip.json", "tests/fixtures/anndata-round-trip.json")


# =============================================================================
# The goldens and the inputs
# =============================================================================


@dataclass
class Golden:
    """A golden of the table (golden, mudata, categoricals): its session read, its expected file, and each apply entry
    by name. The package's copies of the web repository's files (``history_golden/``, names with underscores)."""

    session: CellucidSession
    path: Path
    expected: dict[str, Any]
    entries: dict[str, dict[str, Any]]


_GOLDENS: dict[str, Golden] = {}


def _golden(name: str) -> Golden:
    if name not in _GOLDENS:
        files = TABLE["sessions"][name]

        def copy(file: str) -> Path:
            # history-golden-mudata.expected.json is history_golden_mudata.expected.json: the name's dashes, not its
            # extension's.
            stem, _, extension = file.partition(".")
            return HERE / "fixtures" / "history_golden" / f"{stem.replace('-', '_')}.{extension}"

        expected = json.loads(copy(files["expected"]).read_text(encoding="utf-8"))
        path = copy(files["session"])
        _GOLDENS[name] = Golden(read_session(path), path, expected, {entry["name"]: entry for entry in expected["apply"]["sequence"]})
    return _GOLDENS[name]


def _input_path(input_id: str) -> Path:
    """An input fixture of the web checkout (``tests/fixtures/<fixture>``, a file or a Zarr folder): skipped without
    that checkout, unless the siblings are required."""
    root = sibling_root("cellucid")
    if root is None:
        if siblings_required():
            pytest.fail("The web checkout (cellucid) is required (CELLUCID_REQUIRE_SIBLINGS=1) and is not found.")
        pytest.skip("No web checkout (cellucid) beside this one: the round-trip inputs are its files.")
    where: Path = root / "tests" / "fixtures" / str(TABLE["inputs"][input_id]["fixture"])
    if not where.exists():
        pytest.fail(f"The web checkout ({root}) has no tests/fixtures/{TABLE['inputs'][input_id]['fixture']}.")
    return where


def _read(where: Path, *, reader: str = "anndata") -> Any:
    """What ``reader`` reads of a file of the matrix: anndata's AnnData (of a MuData, each element anndata reads, as
    :class:`_ElementsRead`), or mudata's MuData."""
    opened = _Opened(where)
    try:
        if reader == "mudata" or not opened.mudata:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return opened.read()
        return _ElementsRead(opened.root.raw)
    finally:
        opened.close()


class _ElementsRead:
    """A MuData file as anndata reads it, element by element (``anndata.io.read_elem``): each modality an AnnData, the
    MuData's own obs, obsm, obsp, obsmap and uns."""

    def __init__(self, root: Any) -> None:
        read = ad.io.read_elem
        self.mod = {name: read(root["mod"][name]) for name in root["mod"]}
        self.obs = read(root["obs"])
        self.obsm, self.obsp, self.obsmap, self.uns = ({} if slot not in root else read(root[slot]) for slot in ("obsm", "obsp", "obsmap", "uns"))
        self.obs_names = self.obs.index
        self.n_obs = len(self.obs.index)


# =============================================================================
# The writers
# =============================================================================


@dataclass
class Written:
    """What a case's step wrote: where, the object it wrote, and what failed on the way (``plan:<entry>``, or
    ``write:<writer>`` when the writer refused, nothing then written)."""

    where: Path | None
    data: Any
    failures: dict[str, str] = field(default_factory=dict)


def _plan_rows(plan: Any) -> list[dict[str, Any]]:
    return [
        {"kind": row.kind, "domain": row.domain, "name": row.name, "column": row.column, "from": list(row.from_),
         "cells": row.cells, "status": row.status, "note": row.note}
        for row in plan.rows
    ]


def _gene_set_frame(data: Any, axis: str) -> pd.DataFrame:
    frame: pd.DataFrame = data.raw.var if axis == "raw" else data.var
    return frame


def _apply_entries(data: Any, golden: Golden, entries: list[str], failures: dict[str, str]) -> None:
    """Each entry of the golden applied to ``data``, every plan compared row for row with the golden's (failures as
    ``plan:<entry>``)."""
    for name in entries:
        entry = golden.entries[name]
        plan = golden.session.apply(data, history=entry["history"], branch=entry["branch"], step=entry["step"], overwrite=entry["overwrite"])
        why = []
        if [plan.history, plan.branch, plan.step] != [entry["expect"][key] for key in ("history", "branch", "step")]:
            why.append("not the step the golden names")
        if plan.session_sha256 != golden.expected["sha256"]:
            why.append("another session's SHA-256")
        if {"obs": list(plan.requires.obs), "var": list(plan.requires.var)} != entry["requires"]:
            why.append("requires other elements")
        rows = _plan_rows(plan)
        if rows != entry["rows"]:
            wrong = [row["name"] for at, row in enumerate(rows) if at >= len(entry["rows"]) or row != entry["rows"][at]]
            why.append(f"rows {', '.join(map(str, wrong[:8]))} differ ({len(rows)} rows, the golden's {len(entry['rows'])})")
        frame = _gene_set_frame(data, entry["var_axis"])
        before = {column: frame[column].tolist() for column in frame.columns}
        report = plan.apply()
        frame = _gene_set_frame(data, entry["var_axis"])
        # The gene sets' columns of the var the step's mapping reads, new or changed, as the web app and cellucid-r write them.
        written = [
            {"name": column, "values": frame[column].tolist()}
            for column in frame.columns if column.startswith(GENE_SET_PREFIX) and before.get(column) != frame[column].tolist()
        ]
        if written != entry["var_columns"]:
            why.append("the gene sets' var columns differ")
        if report.applied is not entry["applied"]:
            why.append("applied is not the golden's")
        if why:
            failures[f"plan:{name}"] = f"plan:{name}: {'; '.join(why)}"


def _write(data: Any, where: Path, writes: str) -> None:
    if writes == "h5ad":
        data.write_h5ad(where)
    elif writes == "h5mu":
        data.write_h5mu(where)
    else:
        with ad.settings.override(zarr_write_format=3 if writes == "zarr3" else 2):
            data.write_zarr(where)


_SUFFIX = {"h5ad": ".h5ad", "h5mu": ".h5mu", "zarr2": ".zarr", "zarr3": ".zarr", "zarr-zip": ".zarr.zip"}


def _run_steps(kase: dict[str, Any], scratch: Path) -> Written:
    """Each step of ``kase`` run by its writer onto what the input holds (one step a case, the table's every Python
    case)."""
    if len(kase["steps"]) != 1:
        raise AssertionError(f"{kase['id']}: this driver runs cases of one step, and this one has {len(kase['steps'])}")
    step = kase["steps"][0]
    data = _read(_input_path(kase["input"]), reader="mudata")
    where = scratch / f"written{_SUFFIX[step['writes']]}"
    failures: dict[str, str] = {}
    try:
        if step["writer"] == "python":
            _apply_entries(data, _golden(kase["session"]), step["entries"], failures)
            _write(data, where, step["writes"])
        elif step["writer"] == "prepare-py":
            zarr = {"zarr2": ("zarr", 2), "zarr3": ("zarr", 3), "zarr-zip": ("zarr.zip", None)}
            output, zarr_format = zarr.get(step["writes"], (step["writes"], None))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                prepare(where, format=output, zarr_format=zarr_format, data=data, dataset_id=kase["input"], dataset_name=kase["input"])
        else:
            raise AssertionError(f"No writer {step['writer']} is run by this driver.")
    except AssertionError:
        raise
    except Exception as error:  # noqa: BLE001 - a writer's refusal is the case's one failure, held against its marks
        key = f"write:{step['writer']}"
        return Written(None, data, {**failures, key: f"{key}: {type(error).__name__}: {error}"})
    return Written(where, data, failures)


# =============================================================================
# An element against the golden
# =============================================================================


def _differs(name: str, have: Any, want: Any, source: str = "the golden") -> str:
    """Empty when ``have`` is ``want`` (lists of values, NaN equal to NaN), else a sentence naming the element."""
    a, b = np.asarray(have, dtype=object), np.asarray(want, dtype=object)
    same = a.shape == b.shape and all(
        (x is None and y is None) or (isinstance(x, float) and isinstance(y, float) and np.isnan(x) and np.isnan(y)) or x == y
        for x, y in zip(a.ravel().tolist(), b.ravel().tolist(), strict=True)
    )
    return "" if same else f"{name}: {str(a.ravel().tolist())[:160]} where {source} holds {str(b.ravel().tolist())[:160]}"


def _float32(values: Any) -> np.ndarray:
    """Numbers as float32 holds them, a missing value NaN: a session's field values and a viewer's copies are float32."""
    if isinstance(values, pd.Series | pd.Index):
        values = values.to_numpy(dtype=np.float64, na_value=np.nan)
    return np.asarray(values, dtype=np.float64).astype(np.float32)


def _same_float32(name: str, have: Any, want: Any, source: str = "the golden") -> str:
    a, b = _float32(have), _float32(want)
    if a.shape == b.shape and np.array_equal(a, b, equal_nan=True):
        return ""
    return f"{name}: {a.ravel()[:6].tolist()}… where {source} holds {b.ravel()[:6].tolist()}…"


def _labels(name: str, column: Any, categories: list[Any], codes: list[int], source: str = "the golden") -> str:
    """A categorical column against its categories and each cell's code (-1 for none)."""
    if not isinstance(getattr(column, "dtype", None), pd.CategoricalDtype):
        return f"{name}: not a categorical"
    labels = [None if code < 0 else categories[code] for code in codes]
    have = [None if value is None or value is pd.NA or (isinstance(value, float) and np.isnan(value)) else value for value in column.tolist()]
    if column.cat.categories.tolist() != list(categories):
        return f"{name}: categories {column.cat.categories.tolist()[:8]} where {source} holds {list(categories)[:8]}"
    return "" if have == labels else f"{name}: other labels where {source} holds its own"


def _held(obj: Any, name: str) -> Any:
    """The element ``name`` of an object (``X`` its matrix), or None when it holds none."""
    try:
        if name == "X":
            return obj.X
        return element(obj, name)
    except (KeyError, AttributeError):
        return None


def _carried(golden: Golden, result: str | None, name: str) -> tuple[Any, Any] | None:
    """The session's own element ``name`` of the result ``result``, with the cells it was computed on."""
    held = next((one for one in golden.session.computed.values() if one.id == result), None)
    if held is None or not held.elements:
        return None
    modality, _, path = name.rpartition(":")
    slot, _, key = path.partition("/")
    carried = held.elements.get((slot, key, modality or None))
    return None if carried is None else (carried, held.cells)


def _result_of(golden: Golden, held: dict[str, Any]) -> str | None:
    """The result an element is held under at the end of the case: the expectation's, else the last the golden records
    it under."""
    if held.get("result"):
        return str(held["result"])
    records = [record for record in golden.expected["computed"]["record"] if held["key"] in record["keys"]]
    return str(records[-1]["id"]) if records else None


def _graph_entries(name: str, graph: Any, carried: tuple[Any, Any], n: int) -> str:
    """Every entry of a graph against the session's own, its rows and columns placed on the result's cells."""
    element_, cells = carried
    parts, literals = element_.parts, element_.literals
    at = np.arange(n) if cells is None else np.asarray(cells, dtype=np.int64)
    shape = literals["shape"]
    held = sp.csr_matrix((parts["data"], parts["indices"], parts["indptr"]), shape=shape)
    if literals["format"] == "csc":
        held = sp.csc_matrix((parts["data"], parts["indices"], parts["indptr"]), shape=shape).tocsr()
    coo = held.tocoo()
    wanted = sp.csr_matrix((coo.data, (at[coo.row], at[coo.col])), shape=(n, n))
    have = sp.csr_matrix(graph)
    same = have.shape == wanted.shape and (have != wanted).nnz == 0 and have.dtype == wanted.dtype
    return "" if same else f"{name}: entries differ from the session's"


def _computed(obj: Any, name: str, held: dict[str, Any], golden: Golden) -> str:
    computed = golden.expected["computed"]
    if held["from"] == "computed.replaced":
        want = computed["replaced"].get(held.get("result"), {}).get(held["key"])
    else:
        want = computed["elements"].get(held["key"])
    if want is None:
        return f"{name}: the golden holds no such computed element"
    if _held(obj, name) is None:
        return f"{name}: absent"
    if "categories" in held and "categories" in want:
        want = {**want, "categories": held["categories"]}
    try:
        assert_element(obj, name, want, relabel=held.get("names"))
    except AssertionError as error:
        return f"{name}: not the golden's ({error})"
    value = element(obj, name)
    if isinstance(value, pd.DataFrame) and "table" not in want:
        # A table of the cells or the genes is indexed by the object's own names of them, in their own type.
        modality, _, path = name.rpartition(":")
        owner = obj.mod[modality] if modality else obj
        names = owner.obs_names if path.startswith("obsm/") else owner.var_names
        if not (value.index.equals(names) and value.index.dtype == names.dtype):
            return f"{name}: not indexed by the object's names"
    # A graph (counts without their ambient RNA are no values of a session: only what makes them).
    if "nnz" in want and "of" not in want:
        carried = _carried(golden, _result_of(golden, held), held["key"])
        if carried is not None:
            return _graph_entries(name, value, carried, golden.expected["dataset"]["n_obs"])
    return ""


def _states(golden: Golden, through: str) -> list[dict[str, Any]]:
    """The session's states at each entry of the golden through ``through``, the latest first: a highlight group or a
    field an earlier entry wrote stays on the object when a later step no longer holds it."""
    names = list(golden.entries)
    return [
        golden.session.history(entry["expect"]["history"]).step(entry["expect"]["step"]).state()
        for entry in reversed([golden.entries[name] for name in names[: names.index(through) + 1]])
    ]


def _part(part: dict[str, Any], n: int) -> tuple[np.ndarray, np.ndarray]:
    """A session column's part (``{cells, values}``, ``cells`` None for every cell) as each cell's row and value."""
    cells = np.arange(n) if part["cells"] is None else np.asarray(part["cells"], dtype=np.int64)
    return cells, np.asarray(part["values"])


def _domain(obj: Any, name: str, held: dict[str, Any], golden: Golden, states: list[dict[str, Any]]) -> str:
    """A highlight group's, user field's, gene set's or Marker genes result's element against the session's own (the
    latest state through the expectation that holds it)."""
    have = _held(obj, name)
    if have is None:
        return f"{name}: absent"
    n = golden.expected["dataset"]["n_obs"]
    kind = held["kind"]
    if kind == "gene-set":
        at = int(re.search(r"\[(\d+)\]", held["from"])[1])  # type: ignore[index]
        column = next((each for each in golden.expected["apply"]["sequence"][at]["var_columns"] if each["name"] == name.partition("/")[2]), None)
        if column is None:
            return ""
        if have.dtype != bool:
            return f"{name}: {have.dtype}, not bool"
        return _differs(name, have.tolist(), column["values"], "the session")
    if kind == "analysis-result":
        try:
            assert_analysis(have, golden.expected["apply"]["analyses"][held["key"]], name)
        except AssertionError as error:
            return f"{name}: not the session's ({error})"
        return ""
    if kind == "highlight":
        for state in states:
            for page in state["highlights"]["pages"]:
                for group in page["groups"]:
                    if highlight_column(page["name"], page["id"], group["label"], group["id"]) != held["row"]:
                        continue
                    wanted = np.zeros(n, dtype=bool)
                    wanted[np.asarray(group["cells"], dtype=np.int64)] = True
                    if have.dtype != bool:
                        return f"{name}: {have.dtype}, not bool"
                    return _differs(name, have.tolist(), wanted.tolist(), "the session")
        return f"{name}: the session holds no such group"
    fields = [
        each for state in states for each in state["field-overlays"]["userFields"]
        if not each.get("deleted") and each["key"] == held["row"]
    ]
    if not fields:
        return f"{name}: the session holds no such field"
    user_field = fields[0]
    if user_field["kind"] == "category":
        cells, values = _part(user_field["codes"], n)
        codes = np.full(n, -1, dtype=np.int64)
        placed = values.astype(np.int64)
        placed[values == np.iinfo(values.dtype).max] = -1
        codes[cells] = placed
        return _labels(name, have, list(user_field["categories"]), codes.tolist(), "the session")
    cells, values = _part(user_field["values"], n)
    placed = np.full(n, np.nan, dtype=np.float64)
    placed[cells] = values
    return _same_float32(name, have, placed, "the session")


def _own(obj: Any, name: str, held: dict[str, Any], golden: Golden) -> str:
    """An element of the dataset's own (renamed, relabelled as the applies left it) against the golden's dataset, or a
    column an apply wrote as the object then holds it (``apply.sequence[<i>].obs``)."""
    have = _held(obj, name)
    if have is None:
        return f"{name}: absent"
    slot, _, key = held["key"].partition("/")
    dataset = golden.expected["dataset"]
    if held["from"] != "dataset":
        at = int(re.search(r"\[(\d+)\]", held["from"])[1])  # type: ignore[index]
        want = golden.expected["apply"]["sequence"][at]["obs"][key]
        return _labels(name, have, want["categories"], want["codes"])
    if slot == "obs":
        own = dataset["obs"][key]
        return _labels(name, have, held.get("categories", own["categories"]), own["codes"])
    if slot == "var":
        return _differs(name, [str(value) for value in have.tolist()], dataset["var"][key])
    if slot == "obsm":
        return _same_float32(name, np.asarray(have), dataset["obsm"][key])
    return f"{name}: no comparison for {slot}"


def _object_failures(obj: Any, kase: dict[str, Any], expectation: dict[str, Any], golden: Golden) -> dict[str, str]:
    """Each element the expectation names, against the golden, and each it took off, absent; the record of computed
    results names each computed element under its result; the first apply's record is the golden's, by this
    package. Answers failures by element."""
    failures: dict[str, str] = {}

    def fail(name: str, why: str) -> None:
        if why:
            failures[name] = why

    if [str(name) for name in obj.obs_names] != golden.expected["dataset"]["obs_names"]:
        fail("obs_names", "obs_names: not the golden's cells in its order")
    states = _states(golden, expectation["through"])
    compare: dict[str, Callable[[str, dict[str, Any]], str]] = {
        "own": lambda name, held: _own(obj, name, held, golden),
        "computed": lambda name, held: _computed(obj, name, held, golden),
        "domain": lambda name, held: _domain(obj, name, held, golden, states),
        "record": lambda name, held: "" if cellucid.computed_applied(obj) or cellucid.history_applied(obj) else f"{name}: absent",
    }
    for name, held in expectation["elements"].items():
        run = compare.get(held["content"])
        try:
            fail(name, run(name, held) if run is not None else f"{name}: no comparison for {held['content']}")
        except Exception as error:  # noqa: BLE001 - each element's failure is its own, not the case's end
            fail(name, f"{name}: {type(error).__name__}: {error}")
    for name, held in expectation["absent"].items():
        if _held(obj, name) is not None:
            fail(name, f"{name}: still here after the apply took it off ({held['gone']}{' to ' + held['to'] if held.get('to') else ''})")
    # The record of computed results names every computed element held, under its result, and no other.
    keys = {record["id"]: record["keys"] for record in cellucid.computed_applied(obj)}
    for result, named in keys.items():
        for key in named:
            if key not in expectation["elements"]:
                fail(key, f"{key}: uns['cellucid']['computed'] names it under {result}, yet the case holds no such element")
    for name, held in expectation["elements"].items():
        if held["content"] == "computed" and name not in failures and name not in keys.get(_result_of(golden, held) or "", []):
            fail(name, f"{name}: held, yet uns['cellucid']['computed'] does not name it under its result")
    # The first apply that wrote is recorded as the golden says it, by this package.
    provenance = golden.expected["apply"].get("provenance")
    if provenance is not None:
        records = cellucid.history_applied(obj)
        first = records[0] if records else {}
        for key, want in provenance.items():
            if first.get(key) != want:
                fail(f"provenance.{key}", f"history_applied's first apply: {key} differs from the golden's")
        if first.get("package") != "python":
            fail("provenance.package", f"history_applied's first apply is by {first.get('package')}, not python")
    return failures


def _again(obj: Any, golden: Golden, kase: dict[str, Any]) -> dict[str, str]:
    """The case's last entry applied once more to what was read back: the record the file holds says it is applied,
    and nothing is written (``check:again``)."""
    entry = golden.entries[kase["steps"][-1]["entries"][-1]]
    report = golden.session.apply(obj, history=entry["history"], branch=entry["branch"], step=entry["step"], dry_run=False)
    return {"check:again": "check:again: the last entry applied again to what was read back writes again"} if report.applied else {}


# =============================================================================
# A prepared file against its input
# =============================================================================


def _store_name(name: str) -> str:
    """An element of the table as the dump names it: ``mod/<modality>/<path>`` is ``<modality>:<path>``."""
    if name.startswith("mod/") and name.count("/") >= 2:
        _, modality, rest = name.split("/", 2)
        return f"{modality}:{rest}"
    return name


def _positions(written: Any, source: Any) -> np.ndarray:
    """Each written row's row in the input, by the cells' names (-1 for a name the input lacks)."""
    at = {str(cell): index for index, cell in enumerate(source.obs_names)}
    return np.asarray([at.get(str(cell), -1) for cell in written.obs_names], dtype=np.int64)


def _column(values: Any) -> dict[str, Any]:
    """A column as typed: a categorical's categories (numbers stay numbers) and each row's label, None for none."""
    if isinstance(getattr(values, "dtype", None), pd.CategoricalDtype):
        return {"categories": values.cat.categories.tolist(), "rows": [None if code < 0 else values.cat.categories[code] for code in values.cat.codes]}
    rows = values.tolist() if hasattr(values, "tolist") else list(values)
    return {"rows": [None if value is None or value is pd.NA or (isinstance(value, float) and np.isnan(value)) else value for value in rows]}


def _dense(matrix: Any) -> np.ndarray:
    return np.asarray(matrix.toarray() if sp.issparse(matrix) else matrix)


def _kept(name: str, have: Any, want: Any, cells: np.ndarray, held: dict[str, Any]) -> str:
    """One element prepare kept of the input, against the input's, each written row matched to its cell."""
    local = name.partition(":")[2] if ":" in name.partition("/")[0] else name
    slot = local.partition("/")[0]
    if slot == "X":
        cast = np.float32 if held.get("dtype") == "float32" else np.float64
        same = np.array_equal(_dense(have).astype(cast), _dense(want)[cells].astype(cast), equal_nan=True)
        return "" if same else f"{name}: other values"
    if slot == "obs":
        expected = _column(want)
        expected["rows"] = [expected["rows"][cell] for cell in cells]
        got = _column(have)
        if "categories" not in expected or "categories" not in got:
            got.pop("categories", None)
            expected.pop("categories", None)
        return "" if got == expected else f"{name}: {json.dumps(got, default=str)[:160]} where the input holds {json.dumps(expected, default=str)[:160]}"
    if slot == "var":
        return "" if _column(have) == _column(want) else f"{name}: other values"
    if slot == "obsm":
        cast = np.float32 if held.get("dtype") == "float32" else np.float64
        same = np.array_equal(np.asarray(have, dtype=cast), np.asarray(want)[cells].astype(cast), equal_nan=True)
        return "" if same else f"{name}: other values"
    if slot == "obsp":
        cast = np.float32 if held.get("dtype") == "float32" else np.float64
        back = sp.csr_matrix(want)[cells][:, cells]
        return "" if (sp.csr_matrix(have).astype(cast) != back.astype(cast)).nnz == 0 else f"{name}: other entries"
    if "without" in held:
        # A record kept less some of its entries (scanpy's distances_key of a graph whose distances are left out).
        left = sorted(key for key in want if key not in held["without"])
        if sorted(have) != left:
            return f"{name}: entries {sorted(have)} where the input's less {held['without']} are {left}"
        differ = [key for key in left if json.dumps(have[key], default=str, sort_keys=True) != json.dumps(want[key], default=str, sort_keys=True)]
        return "" if not differ else f"{name}: entries {differ} differ from the input's"
    return "" if json.dumps(have, default=str, sort_keys=True) == json.dumps(want, default=str, sort_keys=True) else f"{name}: other values"


def _modality(name: str, have: Any, want: Any, held: dict[str, Any], rows: dict[str, dict[str, Any]], modality: str) -> str:
    """A modality prepare kept whole: its cells (by name) and genes, X, and each obs column and obsm array of the
    input's, each written row matched to its cell."""
    cells = _positions(have, want)
    why = []
    if (cells < 0).any() or len(cells) != want.n_obs:
        why.append("the written cells are not the input's")
    if [str(gene) for gene in have.var_names] != [str(gene) for gene in want.var_names]:
        why.append("other genes")
    if not why:
        matrix = held.get("X", {})
        why.append(_kept("X", have.X, want.X, cells, matrix))
        row = rows.get(f"{modality}:X")
        if matrix.get("dtype") and (row is None or row["dtype"] != matrix["dtype"]):
            why.append(f"X is {None if row is None else row['dtype']}, not {matrix['dtype']}")
        if matrix.get("major") == "gene" and row is not None and row["encoding"] == "csr_matrix":
            why.append("X is cell-major")
        for column in want.obs.columns:
            if column not in have.obs.columns:
                why.append(f"obs/{column} not written")
            else:
                why.append(_kept(f"obs/{column}", have.obs[column], want.obs[column], cells, {}))
        for key in want.obsm:
            why.append(f"obsm/{key} not written" if key not in have.obsm else _kept(f"obsm/{key}", have.obsm[key], want.obsm[key], cells, {}))
    said = [each for each in why if each]
    return f"{name}: {'; '.join(said)}" if said else ""


def _prepared_failures(written: Written, source: Any, kase: dict[str, Any], expectation: dict[str, Any], obj: Any) -> dict[str, str]:
    """What prepare() wrote of the input (``prepared:<input>``, the Cellucid-ready AnnData specification, §1 and §5),
    read back: every element the expectation keeps, against the input's own, each written row matched to its cell by
    name; the dtype, encoding and gene-major layout the file declares (its canonical dump); the elements prepare adds
    (each cell's original position, each cell's total count of the matrix it sums, the title and the record); and
    nothing it leaves out."""
    failures: dict[str, str] = {}
    assert written.where is not None
    rows = {row["path"]: row for row in dump_path(written.where)}
    cells = _positions(obj, source)
    if (cells < 0).any() or len(cells) != len(source.obs_names):
        failures["obs_names"] = "obs_names: the written cells are not the input's"
        return failures
    for name, held in expectation["elements"].items():
        try:
            why = _prepared_element(obj, source, name, held, cells, rows, kase)
        except Exception as error:  # noqa: BLE001 - each element's failure is its own, not the case's end
            why = f"{name}: {type(error).__name__}: {error}"
        row = rows.get(_store_name(name))
        if not why and held["content"] in ("own", "prepared") and not name.startswith("mod/") and name != "uns/title" and row is None and name not in ("obs_names", "var_names"):
            why = f"{name}: not read"
        if not why and row is not None and held.get("dtype") and row["dtype"] != held["dtype"]:
            why = f"{name}: {row['dtype']}, not {held['dtype']}"
        if not why and row is not None and held.get("encoding") and row["encoding"] != held["encoding"]:
            why = f"{name}: {row['encoding']}, not {held['encoding']}"
        # A gene-major X is a CSC matrix of cells by genes (or a dense one).
        if not why and row is not None and held.get("major") == "gene" and row["encoding"] == "csr_matrix":
            why = f"{name}: cell-major"
        if why:
            failures[name] = why
    for name in expectation["absent"]:
        path = _store_name(name)
        if path in rows or any(each.startswith(f"{path}/") for each in rows):
            failures[name] = f"{name}: written, yet prepare leaves it out"
    return failures


def _prepared_element(obj: Any, source: Any, name: str, held: dict[str, Any], cells: np.ndarray, rows: dict[str, dict[str, Any]], kase: dict[str, Any]) -> str:
    content = held["content"]
    if content == "record":
        record = obj.uns.get("cellucid")
        return "" if isinstance(record, dict) and record.get("id") == kase["input"] else f"{name}: the record's id is not {kase['input']}"
    if content == "prepared":
        if name == "uns/title":
            title = obj.uns.get("title")
            return "" if isinstance(title, str) and title else f"{name}: not one text"
        have = _held(obj, name)
        if have is None:
            return f"{name}: absent"
        if name.endswith("obs/cellucid_original_position"):
            return _differs(name, np.asarray(have).tolist(), cells.tolist(), "the cells' rows in the input")
        if "sums" in held:
            matrix = obj.mod[held["sums"].split("/")[1]].X if held["sums"].startswith("mod/") else obj.X
            sums = np.asarray(_dense(matrix).astype(np.float64).sum(axis=1)).ravel()
            return _differs(name, np.asarray(have, dtype=np.float64).tolist(), sums.tolist(), "the sums of the matrix")
        return f"{name}: no comparison for it"
    if content != "own":
        return f"{name}: no comparison for {content}"
    key = held["key"]
    if name == "obs_names":
        return ""
    if name == "var_names":
        genes = source.raw.var_names if key == "raw/var_names" else source.var_names
        return _differs(name, [str(gene) for gene in obj.var_names], [str(gene) for gene in genes], "the input")
    if name.startswith("mod/"):
        modality = name.split("/")[1]
        return _modality(name, obj.mod[modality], source.mod[modality], held, rows, modality)
    have = _held(obj, name)
    if have is None:
        return f"{name}: absent"
    want = source.raw.X if key == "raw/X" else source.X if key == "X" else element(source, key)
    return _kept(name, have, want, cells, held)


# =============================================================================
# The readers, and the open marks
# =============================================================================


def _scanpy_elements(expectation: dict[str, Any]) -> list[dict[str, Any]]:
    """The elements a case expects that scanpy reads: each with a structure the structure table names scanpy calls for,
    and each whose calls the case table states (an analysis's record)."""
    elements = []
    for name, held in expectation["elements"].items():
        if isinstance(held.get("consumers", {}).get("scanpy"), list):
            elements.append({"path": name, "consumers": held["consumers"]["scanpy"]})
        elif isinstance(STRUCTURES.get(held.get("structure"), {}).get("consumers", {}).get("scanpy"), list):
            elements.append({"path": name, "structure": held["structure"]})
    return elements


def _held_open(kase: dict[str, Any], reader: str, failures: dict[str, str]) -> list[str]:
    """A case's open marks for ``reader``, held against its failures: each element or check a mark names must have
    failed, and is taken off; one that passed is an unrecorded fix. Answers what is left, and the fixes found."""
    left = dict(failures)
    fixed = []
    for mark in (each for each in kase.get("open") or [] if each["reader"] == reader):
        for name in [*mark.get("elements", []), *([f"check:{mark['check']}"] if mark.get("check") else [])]:
            if name in left:
                del left[name]
            else:
                fixed.append(f"{name} (open {mark['entry']}) passes: drop the mark")
    return [*left.values(), *fixed]


def _held_nowhere(store: Path) -> set[str]:
    """The ``uns`` elements of a Zarr v2 folder with a value the store does not hold: an array whose fill value is null
    and a chunk of which is left out, whose contents the format leaves undefined."""
    elements = set()
    for document in (store / "uns").rglob(".zarray"):
        array = json.loads(document.read_text(encoding="utf-8"))
        grid = [-(-extent // size) for extent, size in zip(array["shape"], array["chunks"], strict=True)]
        chunks = [name for name in os.listdir(document.parent) if name not in (".zarray", ".zattrs")]
        if array["fill_value"] is None and len(chunks) < np.prod(grid, dtype=int):
            elements.add("/".join(document.relative_to(store).parts[:2]))
    return elements


def _null_fill_failure(kase: dict[str, Any], store: Path) -> str:
    """Empty when the elements the table marks as lost to anndataR (``outside:null-fill``), on the web's leg that reads
    the store this case writes, are the ones the store holds no value of; else which are not."""
    writes = ("input", "slice", "session", "steps")
    legs = [each for each in TABLE["cases"] if "anndataR" in each["readers"] and all(each[key] == kase[key] for key in writes)]
    if not legs or kase["steps"][-1]["writes"] != "zarr2":
        return ""
    marked = {name for mark in legs[0].get("open") or [] if mark["entry"] == "outside:null-fill" for name in mark["elements"]}
    lost = _held_nowhere(store)
    if lost == marked:
        return ""
    return f"check:null-fill: the store holds no value of {sorted(lost - marked)}, which no mark says; marked and held: {sorted(marked - lost)}"


_WRITTEN: dict[str, Written] = {}


def _written(kase: dict[str, Any], tmp_path_factory: pytest.TempPathFactory) -> Written:
    """What the case's step wrote, written once for all its readers."""
    if kase["id"] not in _WRITTEN:
        _WRITTEN[kase["id"]] = _run_steps(kase, tmp_path_factory.mktemp("round_trip"))
    return _WRITTEN[kase["id"]]


def _legs() -> list[Any]:
    legs = []
    for kase in CASES:
        for reader in kase["readers"]:
            marks = [pytest.mark.core] if kase["tier"] == "core" else []
            legs.append(pytest.param(kase, reader, id=f"{kase['id']} ({reader})", marks=marks))
    return legs


@pytest.mark.parametrize(("kase", "reader"), _legs())
def test_round_trip(kase: dict[str, Any], reader: str, tmp_path_factory: pytest.TempPathFactory) -> None:
    written = _written(kase, tmp_path_factory)
    expectation = TABLE["expectations"][kase["expect"]]
    first = reader == kase["readers"][0]
    # A step its writer refuses stops the case there, held against the first reader's marks; and what failed on the
    # way (the plans) is the first reader's too.
    failures = dict(written.failures) if first else {}
    if written.where is None:
        if not first:
            pytest.skip(f"{kase['steps'][0]['writer']} wrote nothing to read")
    elif reader in ("anndata", "mudata"):
        obj = _read(written.where, reader=reader)
        if kase["steps"][-1]["writer"] == "prepare-py":
            source = _read(_input_path(kase["input"]), reader=reader)
            failures.update(_prepared_failures(written, source, kase, expectation, obj))
        else:
            golden = _golden(kase["session"])
            failures.update(_object_failures(obj, kase, expectation, golden))
            # An apply takes an AnnData or a MuData: a MuData read element by element is none.
            if not isinstance(obj, _ElementsRead):
                failures.update(_again(obj, golden, kase))
    elif reader == "scanpy":
        for answer in scanpy_reads(written.where, _scanpy_elements(expectation)):
            if answer["error"] is not None:
                path = answer["path"]
                said = f"{answer['call']}: {answer['error']}"
                failures[path] = f"{failures[path]}; {said}" if path in failures else f"{path}: {said}"
    else:
        raise AssertionError(f"No reader {reader} is run by this driver.")
    if first and written.where is not None and (why := _null_fill_failure(kase, written.where)):
        failures["check:null-fill"] = why
    left = _held_open(kase, reader, failures)
    assert not left, f"{kase['id']} ({reader}):\n" + "\n".join(left[:40]) + (f"\n... and {len(left) - 40} more" if len(left) > 40 else "")

