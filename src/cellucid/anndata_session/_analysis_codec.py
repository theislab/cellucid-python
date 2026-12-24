"""
An analysis result as a session holds it, decoded.

A result the viewer showed (Marker genes, and every other analysis) is kept
in the session's ``analysis`` value as an envelope ``{kind, version,
payload, provenance}`` whose ``payload`` the web app's
``app/analysis/shared/analysis-result-codec.js`` encoded: JSON values and
typed arrays, every value JSON cannot hold written as a tagged node (each
tag an object with the key ``$``; nothing else has it). This is that
codec's decoder, node for node; the shared fixture
``tests/fixtures/analysis_codec.json`` (values and what the web's encoder
makes of them) holds the two to each other.

The nodes, and what each decodes to here:

==============================================  ==============================================
Node                                            Decoded
==============================================  ==============================================
``null``, booleans, strings, finite numbers     themselves
``{$: 'number', value}``                        ``nan``, ``inf``, ``-inf`` or ``-0.0``
``{$: 'undefined'}``                            :data:`UNDEFINED`
``{$: 'typed', type, values}``                  a numpy array of the type (``Int8Array`` and
                                                ``Int16Array`` from the ``Int32Array`` they are
                                                written as, ``Uint8ClampedArray`` from a
                                                ``Uint8Array``)
``{$: 'numbers', values}``                      a list of floats (from a ``Float64Array``)
``{$: 'counts', values}``                       a list of ints (from a ``Uint32Array``)
``{$: 'labels', labels, codes}``                a list of strings
``{$: 'records', length, keys, present,         a list of dicts, a key absent where its
columns}``                                      ``present`` flag is 0
``{$: 'array', items}``                         a list
``{$: 'object', keys, values, nullPrototype}``  a dict
``{$: 'ref', id}``                              the value already decoded under that id (the same
                                                object: a value reached twice stays one)
==============================================  ==============================================

Ids count the objects, lists and typed arrays in the order the decoder
creates them, as the encoder numbered them: a list before its items, a
record list's records before its columns, a records column not at all.

The typed arrays are read from the session as numpy arrays of their
JavaScript type (:meth:`cellucid.history.Step.state`). A node that is not
one the codec writes is refused with its path.
"""

from __future__ import annotations

import math
from typing import Any, Final

import numpy as np

from .._plural import plural
from ._primitives import RoundTripError

__all__ = ["UNDEFINED", "decode_analysis_result"]


class _Undefined:
    """JavaScript's ``undefined``: a value the result holds as absent, not as ``null``."""

    _instance: _Undefined | None = None

    def __new__(cls) -> _Undefined:
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __repr__(self) -> str:
        return "UNDEFINED"

    def __bool__(self) -> bool:
        return False


#: A field the result holds as ``undefined`` (an option not set), apart from ``None`` (``null``).
UNDEFINED: Final = _Undefined()

#: Each typed array the codec writes as itself, by its JavaScript type.
_NATIVE: Final[dict[str, np.dtype[Any]]] = {
    "Uint8Array": np.dtype("u1"),
    "Uint16Array": np.dtype("<u2"),
    "Uint32Array": np.dtype("<u4"),
    "Int32Array": np.dtype("<i4"),
    "Float32Array": np.dtype("<f4"),
    "Float64Array": np.dtype("<f8"),
}
#: Each typed array the codec writes widened: its own type, and the type its values are written as.
_WIDENED: Final[dict[str, tuple[np.dtype[Any], np.dtype[Any]]]] = {
    "Int8Array": (np.dtype("i1"), np.dtype("<i4")),
    "Int16Array": (np.dtype("<i2"), np.dtype("<i4")),
    "Uint8ClampedArray": (np.dtype("u1"), np.dtype("u1")),
}
_SPECIAL_NUMBERS: Final[dict[str, float]] = {"NaN": math.nan, "Infinity": math.inf, "-Infinity": -math.inf, "-0": -0.0}
#: The arrays a ``labels`` node's codes may be.
_CODE_TYPES: Final = (np.dtype("u1"), np.dtype("<u2"), np.dtype("<u4"))


def _fail(code: str, path: str, what: str) -> RoundTripError:
    return RoundTripError(code, f"{path} {what}")


def _is_number(value: Any) -> bool:
    return isinstance(value, int | float) and not isinstance(value, bool)


def _require_tag(node: dict[str, Any], path: str, keys: tuple[str, ...]) -> None:
    expected = sorted(("$", *keys))
    if sorted(node) != expected:
        raise _fail("apply-result-keys", path, f"must hold exactly {', '.join(expected)}")


def _array(values: Any, dtype: np.dtype[Any], path: str, name: str) -> np.ndarray:
    """A node's typed values, which must be a numpy array of ``dtype`` (the session reads them so)."""
    if not isinstance(values, np.ndarray) or values.ndim != 1 or values.dtype != dtype:
        raise _fail("apply-result-array", path, f"values must be a {name}")
    return values


def decode_analysis_result(encoded: Any, label: str = "Analysis result") -> Any:
    """The value a payload encodes (``decodeAnalysisResult``).

    Parameters
    ----------
    encoded : Any
        The payload as the session holds it: JSON values, and typed arrays
        as numpy arrays of their JavaScript type.
    label : str
        What the payload is, the start of every path a refusal names.

    Returns
    -------
    Any
        The decoded value; see the module's table.

    Raises
    ------
    RoundTripError
        A node the codec does not write, named by its path.
    """
    nodes: list[Any] = []

    def node(value: Any, path: str) -> Any:
        if value is None or isinstance(value, bool | str):
            return value
        if _is_number(value):
            if not math.isfinite(value):
                raise _fail("apply-result-number", path, "must be a finite number")
            return value
        if not isinstance(value, dict) or not isinstance(value.get("$"), str):
            raise _fail("apply-result-node", path, "must be an encoded result node")
        tag = value["$"]
        if tag == "undefined":
            _require_tag(value, path, ())
            return UNDEFINED
        if tag == "number":
            _require_tag(value, path, ("value",))
            if value["value"] not in _SPECIAL_NUMBERS:
                raise _fail("apply-result-number", path, "names an unknown number")
            return _SPECIAL_NUMBERS[value["value"]]
        if tag == "ref":
            _require_tag(value, path, ("id",))
            at = value["id"]
            if not isinstance(at, int) or isinstance(at, bool) or not 0 <= at < len(nodes):
                raise _fail("apply-result-reference", path, "refers to a value not yet decoded")
            return nodes[at]
        if tag == "typed":
            _require_tag(value, path, ("type", "values"))
            kind = value["type"]
            native = _NATIVE.get(kind) if isinstance(kind, str) else None
            if native is not None:
                typed = _array(value["values"], native, path, kind)
            else:
                widened = _WIDENED.get(kind) if isinstance(kind, str) else None
                if widened is None:
                    raise _fail("apply-result-array-type", path, "names an unknown typed array type")
                written = _array(value["values"], widened[1], path, next(name for name, dtype in _NATIVE.items() if dtype == widened[1]))
                typed = written.astype(widened[0])
                if not np.array_equal(typed.astype(widened[1]), written):
                    raise _fail("apply-result-array-value", path, f"holds a value outside {kind}")
            nodes.append(typed)
            return typed
        if tag == "object":
            _require_tag(value, path, ("keys", "values", "nullPrototype"))
            keys, items = value["keys"], value["values"]
            if (
                not isinstance(keys, list) or not isinstance(items, list) or len(keys) != len(items)
                or any(not isinstance(key, str) for key in keys) or len(set(keys)) != len(keys)
                or not isinstance(value["nullPrototype"], bool)
            ):
                raise _fail("apply-result-keys", path, "must list distinct string keys and one value per key")
            out: dict[str, Any] = {}
            nodes.append(out)
            for key, item in zip(keys, items, strict=True):
                out[key] = node(item, f"{path}.{key}")
            return out
        listed: list[Any] = []
        nodes.append(listed)
        listed.extend(list_of(value, path))
        return listed

    def list_of(value: Any, path: str) -> list[Any]:
        """The decoded elements of a list node (a list that is a node itself was registered by its caller)."""
        if not isinstance(value, dict) or not isinstance(value.get("$"), str):
            raise _fail("apply-result-node", path, "must be an encoded list")
        tag = value["$"]
        if tag == "numbers":
            _require_tag(value, path, ("values",))
            return [float(item) for item in _array(value["values"], _NATIVE["Float64Array"], path, "Float64Array")]
        if tag == "counts":
            _require_tag(value, path, ("values",))
            return [int(item) for item in _array(value["values"], _NATIVE["Uint32Array"], path, "Uint32Array")]
        if tag == "labels":
            _require_tag(value, path, ("labels", "codes"))
            labels, codes = value["labels"], value["codes"]
            if (
                not isinstance(labels, list) or any(not isinstance(item, str) for item in labels)
                or not isinstance(codes, np.ndarray) or codes.ndim != 1 or codes.dtype not in _CODE_TYPES
            ):
                raise _fail("apply-result-labels", path, "must hold string labels and integer codes")
            if codes.size and int(codes.max()) >= len(labels):
                raise _fail("apply-result-labels", path, f"code {int(codes.max())} has no label")
            return [labels[int(code)] for code in codes]
        if tag == "records":
            return records(value, path)
        if tag == "array":
            _require_tag(value, path, ("items",))
            if not isinstance(value["items"], list):
                raise _fail("apply-result-node", path, "items must be an array")
            return [node(item, f"{path}[{index}]") for index, item in enumerate(value["items"])]
        raise _fail("apply-result-node", path, f'has an unknown tag "{tag}"')

    def records(value: dict[str, Any], path: str) -> list[dict[str, Any]]:
        _require_tag(value, path, ("length", "keys", "present", "columns"))
        length, keys, present, columns = value["length"], value["keys"], value["present"], value["columns"]
        if (
            not isinstance(length, int) or isinstance(length, bool) or length < 1
            or not isinstance(keys, list) or any(not isinstance(key, str) for key in keys) or len(set(keys)) != len(keys)
            or not isinstance(present, list) or len(present) != len(keys)
            or not isinstance(columns, list) or len(columns) != len(keys)
        ):
            raise _fail("apply-result-records", path, "must describe records by keys, presence and columns")
        out: list[dict[str, Any]] = [{} for _ in range(length)]
        nodes.extend(out)
        lists: list[list[Any]] = []
        for key, flags, column in zip(keys, present, columns, strict=True):
            if flags is not None and not (isinstance(flags, np.ndarray) and flags.dtype == np.dtype("u1") and flags.shape == (length,)):
                raise _fail("apply-result-records", f"{path}.{key}", "presence must be null or one Uint8Array flag per record")
            if flags is not None and bool(((flags != 0) & (flags != 1)).any()):
                raise _fail("apply-result-records", f"{path}.{key}", "presence flags must be 0 or 1")
            items = list_of(column, f"{path}[*].{key}")
            expected = length if flags is None else int(np.count_nonzero(flags))
            if len(items) != expected:
                raise _fail(
                    "apply-result-records",
                    f"{path}[*].{key}",
                    f"holds {len(items):,} {plural(len(items), 'value')} for {expected:,} {plural(expected, 'record')}",
                )
            lists.append(items)
        cursors = [0] * len(keys)
        for index, record in enumerate(out):
            for k, key in enumerate(keys):
                flags = present[k]
                if flags is not None and flags[index] == 0:
                    continue
                record[key] = lists[k][cursors[k]]
                cursors[k] += 1
        return out

    return node(encoded, label)
