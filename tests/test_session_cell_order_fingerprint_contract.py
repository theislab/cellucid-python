"""The session fingerprint requires a cell-order record naming its embedding.

The viewer records which cell ordering a session was saved against, so a dataset
republished with the same name and counts but a different row order cannot
silently re-point every saved selection at different cells. The digest is over
the coordinates of one embedding, so the record names that embedding: an
AnnData ``obsm`` key with the 0-based columns read. The record and the data mapping are both required;
the viewer refuses a session without them and so does this reader, by the
web app's codes (``assertDatasetFingerprint``; a mapping's rules by the data
mapping's own, ``data_mapping_conformance.json``). The digest
itself cannot be re-derived here, which is the viewer's job; its shape is.
"""

from __future__ import annotations

import copy
from typing import Any

import pytest

from cellucid.session import SessionFileError, _validate_fingerprint

_KEYED_MAPPING: dict[str, Any] = {
    "kind": "anndata",
    "embeddings": {
        "enabled": [
            {"key": "X_tsne", "columns": [0, 1]},
            {"key": "X_umap", "columns": [0, 1]},
            {"key": "X_umap_3d", "columns": [0, 1, 2]},
        ],
        "defaults": {
            "1d": None,
            "2d": {"key": "X_tsne", "columns": [0, 1]},
            "3d": {"key": "X_umap_3d", "columns": [0, 1, 2]},
        },
    },
    "knn": None,
    "geneNames": "index",
    "expression": "X",
    "log1p": {},
    "highlyVariable": None,
    "latent": None,
    "vectorFields": [],
}

_ANNDATA_MAPPING: dict[str, Any] = {
    "kind": "anndata",
    "embeddings": {
        "enabled": [{"key": "X_pca", "columns": [3, 1]}],
        "defaults": {"1d": None, "2d": {"key": "X_pca", "columns": [3, 1]}, "3d": None},
    },
    "knn": None,
    "geneNames": "column:gene_symbols",
    "expression": "X",
    "log1p": {},
    "highlyVariable": None,
    "latent": None,
    "vectorFields": [],
}


def _fingerprint(*, mapping: dict[str, Any] | None = None, **overrides: Any) -> dict[str, Any]:
    base: dict[str, Any] = {
        "datasetId": "pancreas",
        "name": "Pancreas",
        "cellCount": 3696,
        "varCount": 3753,
        "cellOrder": {
            "embedding": {"key": "X_tsne", "columns": [0, 1]},
            "dimension": 2,
            "digest": "0123456789abcdef",
        },
        "dataMapping": copy.deepcopy(_KEYED_MAPPING if mapping is None else mapping),
    }
    base.update(overrides)
    return base


def _refused(fingerprint: dict[str, Any], code: str) -> None:
    """The fingerprint is refused by the code of the rule it breaks."""
    with pytest.raises(SessionFileError) as refused:
        _validate_fingerprint(fingerprint)
    assert refused.value.code == code


def test_a_complete_fingerprint_is_accepted() -> None:
    validated = _validate_fingerprint(_fingerprint())
    assert validated["cellOrder"]["embedding"] == {"key": "X_tsne", "columns": [0, 1]}
    assert validated["dataMapping"] == _KEYED_MAPPING


def test_a_complete_anndata_fingerprint_is_accepted() -> None:
    fingerprint = _fingerprint(
        mapping=_ANNDATA_MAPPING,
        cellOrder={
            "embedding": {"key": "X_pca", "columns": [3, 1]},
            "dimension": 2,
            "digest": "fedcba9876543210",
        },
    )
    assert _validate_fingerprint(fingerprint)["dataMapping"] == _ANNDATA_MAPPING


@pytest.mark.parametrize("dimension", [1, 2, 3])
def test_every_embedding_dimension_is_accepted(dimension: int) -> None:
    _validate_fingerprint(
        _fingerprint(
            cellOrder={
                "embedding": {"key": "X_tsne", "columns": list(range(dimension))},
                "dimension": dimension,
                "digest": "a" * 16,
            }
        )
    )


_NO_EMBEDDING_MAPPING: dict[str, Any] = {
    **_ANNDATA_MAPPING,
    "embeddings": {"enabled": [], "defaults": {"1d": None, "2d": None, "3d": None}},
}


def test_a_session_of_a_dataset_shown_with_no_embedding_digests_its_obs_names() -> None:
    # Nothing drawn: the mapping enables no embedding, and the digest is over
    # the cells' obs names (embedding and dimension both null).
    names_basis = {"embedding": None, "dimension": None, "digest": "ea48ecd4fb41d8e9"}
    validated = _validate_fingerprint(_fingerprint(mapping=_NO_EMBEDDING_MAPPING, cellOrder=names_basis))
    assert validated["cellOrder"] == names_basis
    assert validated["dataMapping"] == _NO_EMBEDDING_MAPPING
    # A mapping that enables embeddings may still be digested over the names
    # (every embedding it shows was computed).
    assert _validate_fingerprint(_fingerprint(cellOrder=names_basis))["cellOrder"] == names_basis


def test_the_cell_order_embedding_need_not_be_a_dimension_default() -> None:
    # A session saved while the live view showed another enabled representation
    # digests that representation.
    _validate_fingerprint(
        _fingerprint(
            cellOrder={
                "embedding": {"key": "X_umap", "columns": [0, 1]},
                "dimension": 2,
                "digest": "a" * 16,
            }
        )
    )


_EMBEDDING = {"key": "X_tsne", "columns": [0, 1]}


@pytest.mark.parametrize(
    ("cell_order", "code"),
    [
        ("not-an-object", "record-type"),
        ({"embedding": _EMBEDDING, "dimension": 2}, "record-keys"),
        ({"embedding": _EMBEDDING, "digest": "a" * 16}, "record-keys"),
        ({"dimension": 2, "digest": "a" * 16}, "record-keys"),
        (
            {"embedding": _EMBEDDING, "dimension": 2, "digest": "a" * 16, "extra": 1},
            "record-keys",
        ),
        ({"embedding": _EMBEDDING, "dimension": 0, "digest": "a" * 16}, "session-safe-integer"),
        ({"embedding": _EMBEDDING, "dimension": 4, "digest": "a" * 16}, "session-safe-integer"),
        (
            {"embedding": _EMBEDDING, "dimension": True, "digest": "a" * 16},
            "session-safe-integer",
        ),
        ({"embedding": _EMBEDDING, "dimension": 2, "digest": "A" * 16}, "session-digest"),
        ({"embedding": _EMBEDDING, "dimension": 2, "digest": "a" * 15}, "session-digest"),
        ({"embedding": _EMBEDDING, "dimension": 2, "digest": "a" * 17}, "session-digest"),
        ({"embedding": _EMBEDDING, "dimension": 2, "digest": "g" * 16}, "session-digest"),
        ({"embedding": _EMBEDDING, "dimension": 2, "digest": 1}, "session-trimmed-text"),
        (
            {"embedding": "X_tsne", "dimension": 2, "digest": "a" * 16},
            "mapping-not-object",
        ),
        (
            {"embedding": {"key": "X_tsne"}, "dimension": 2, "digest": "a" * 16},
            "mapping-keys",
        ),
        (
            {"embedding": {"key": "", "columns": None}, "dimension": 2, "digest": "a" * 16},
            "mapping-not-string",
        ),
        (
            {"embedding": None, "dimension": 2, "digest": "a" * 16},
            "session-embedding-pair",
        ),
        (
            {"embedding": _EMBEDDING, "dimension": None, "digest": "a" * 16},
            "session-embedding-pair",
        ),
        (
            {"embedding": None, "dimension": None, "digest": "A" * 16},
            "session-digest",
        ),
    ],
)
def test_a_malformed_cell_order_is_rejected(cell_order: Any, code: str) -> None:
    _refused(_fingerprint(cellOrder=cell_order), code)


@pytest.mark.parametrize(
    ("embedding", "dimension", "code"),
    [
        ({"key": "X_pca", "columns": None}, 2, "mapping-columns-not-list"),
        ({"key": "X_pca", "columns": [0, 1, 2]}, 2, "mapping-column-count"),
        ({"key": "X_pca", "columns": [1, 1]}, 2, "mapping-column-duplicate"),
        ({"key": "X_pca", "columns": [0, -1]}, 2, "mapping-column-not-integer"),
        ({"key": "X_pca", "columns": [0, True]}, 2, "mapping-column-not-integer"),
    ],
)
def test_an_anndata_cell_order_lists_one_column_per_axis(embedding: dict[str, Any], dimension: int, code: str) -> None:
    fingerprint = _fingerprint(
        mapping=_ANNDATA_MAPPING,
        cellOrder={"embedding": embedding, "dimension": dimension, "digest": "a" * 16},
    )
    _refused(fingerprint, code)


@pytest.mark.parametrize("missing", ["cellOrder", "dataMapping", "varCount", "name"])
def test_every_fingerprint_field_is_required(missing: str) -> None:
    incomplete = _fingerprint()
    del incomplete[missing]
    _refused(incomplete, "record-keys")


def test_an_unknown_fingerprint_field_is_still_rejected() -> None:
    _refused(_fingerprint(somethingElse=1), "record-keys")


@pytest.mark.parametrize(
    ("change", "code"),
    [
        ({"kind": "h5ad"}, "mapping-kind"),
        ({"kind": "export"}, "mapping-kind"),
        ({"dimension": 2}, "mapping-keys"),
        ({"geneNames": "symbols"}, "mapping-gene-names"),
        (
            {
                "embeddings": {
                    "enabled": [{"key": "X_tsne", "columns": [0, 1]}],
                    "defaults": {"1d": None, "2d": None, "3d": None},
                }
            },
            "mapping-no-default",
        ),
        (
            {
                "embeddings": {
                    "enabled": [],
                    "defaults": {"1d": None, "2d": {"key": "X_tsne", "columns": [0, 1]}, "3d": None},
                }
            },
            "mapping-default-not-enabled",
        ),
        (
            {
                "embeddings": {
                    "enabled": [{"key": "X_tsne", "columns": [0, 1]}],
                    "defaults": {"1d": None, "2d": {"key": "X_umap", "columns": [0, 1]}, "3d": None},
                }
            },
            "mapping-default-not-enabled",
        ),
        (
            {"embeddings": {"1d": None, "2d": {"key": "X_tsne", "columns": [0, 1]}, "3d": None}},
            "mapping-keys",
        ),
        (
            {
                "vectorFields": [
                    {"key": "velocity_draw_graph_fa", "embedding": {"key": "X_draw_graph_fa", "columns": [0, 1]}}
                ]
            },
            "mapping-vector-not-enabled",
        ),
        (
            {"vectorFields": [{"key": "velocity_tsne", "embedding": {"key": "X_tsne", "columns": [0, 1]}}] * 2},
            "mapping-vector-duplicate",
        ),
    ],
)
def test_a_malformed_data_mapping_is_rejected_by_the_mapping_rule_it_breaks(change: dict[str, Any], code: str) -> None:
    mapping = copy.deepcopy(_KEYED_MAPPING)
    mapping.update(change)
    _refused(_fingerprint(mapping=mapping), code)


def test_the_returned_fingerprint_is_a_copy() -> None:
    fingerprint = _fingerprint()
    validated = _validate_fingerprint(fingerprint)
    validated["dataMapping"]["embeddings"]["defaults"]["2d"]["key"] = "changed"
    validated["dataMapping"]["embeddings"]["enabled"][0]["key"] = "changed"
    assert fingerprint["dataMapping"]["embeddings"]["defaults"]["2d"]["key"] == "X_tsne"
    assert fingerprint["dataMapping"]["embeddings"]["enabled"][0]["key"] == "X_tsne"


def test_an_unknown_source_type_is_refused() -> None:
    _refused(_fingerprint(sourceType="local-demo"), "record-keys")


def test_the_dataset_name_is_a_trimmed_string_or_null() -> None:
    assert _validate_fingerprint(_fingerprint(name=None))["name"] is None
    for name in ("", " Pancreas", 3):
        _refused(_fingerprint(name=name), "session-trimmed-text")
