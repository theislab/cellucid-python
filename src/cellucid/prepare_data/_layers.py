"""
``layers=``: the matrices :func:`~cellucid.prepare` writes beside ``X``, on its cells and genes.

A layer is another reading of the same genes in the same cells: the spliced
and the unspliced counts RNA velocity is computed from, the counts beside
normalized values. It is asked for by its name in the object (an AnnData's,
or a modality's of a MuData), or given as a matrix, checked and laid out as
``X`` is (:mod:`._gene_major`), and written as ``layers/<name>``. Of an
object's layers those not asked for are named in a note
(:func:`._data.matrices_not_read`).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from .._contracts import ArgumentError
from .._plural import plural
from ._inputs import require_distinct_element_keys, require_element_key, resolve_expression


def layer_label(name: str, where: str = "") -> str:
    """How a layer is named in a refusal: ``layers['spliced']``, of a modality ``mdata.mod['rna'].layers['spliced']``."""
    return f"{where}layers[{name!r}]"


def layer_names(value: object) -> tuple[str, ...]:
    """The names of an object's layers ``layers=`` lists, each once."""
    if isinstance(value, str | bytes) or not isinstance(value, Sequence) or not all(isinstance(name, str) for name in value):
        raise ArgumentError(
            "argument-layers",
            "layers must be a list of the names of data's layers, such as ['spliced', 'unspliced'], or a mapping of each "
            f"layer's name to its cells x genes matrix; got {repr(value) if isinstance(value, str) else type(value).__name__}."
        )
    names = tuple(value)
    if len(set(names)) != len(names):
        raise ArgumentError("argument-layers-each-once", f"layers must name each layer once; got {list(names)}.")
    return names


def layers_by_modality(layers: object, modalities: Sequence[str]) -> dict[str, tuple[str, ...]]:
    """The layers written of each modality of a MuData: ``{'rna': ['spliced', 'unspliced']}``."""
    if layers is None:
        return {}
    if not isinstance(layers, Mapping):
        raise ArgumentError(
            "argument-layers",
            "A MuData's layers are each modality's own, so layers must be a mapping of a modality to the names of its "
            f"layers, such as {{{modalities[0]!r}: ['spliced', 'unspliced']}}; got {type(layers).__name__}."
        )
    unknown = [name for name in layers if name not in modalities]
    if unknown:
        raise ArgumentError("argument-layers-modality", f"layers names {unknown}, which are not modalities written: {list(modalities)}.")
    return {name: layer_names(names) for name, names in layers.items()}


def held_layers(adata: Any, names: Sequence[str], *, where: str = "adata") -> dict[str, Any]:
    """The layers ``names`` of ``adata`` (an AnnData, or the modality ``where`` names), as it holds them."""
    of = "data" if where == "adata" else where
    unknown = [name for name in names if name not in adata.layers]
    if unknown:
        raise ArgumentError("argument-layer-unknown", f"layers names {unknown}, which {of} does not hold. Its layers: {[str(name) for name in adata.layers]}.")
    return {name: adata.layers[name] for name in names}


def require_layer_genes(adata: Any, written: Any, *, where: str = "adata") -> None:
    """Refuse the layers of ``adata`` beside a matrix of other genes: they
    have those of its ``X``, and ``raw``'s are written where ``raw.X`` is the
    matrix chosen. ``written``: that matrix's ``var`` (None: a matrix given,
    whose shape :func:`resolve_layers` checks)."""
    if written is None or list(written.index) == list(adata.var.index):
        return
    fix = "gene_expression=adata.X, var=adata.var" if where == "adata" else f"set {where}.raw = None first"
    raise ArgumentError(
        "argument-layers-genes",
        f"layers have the {adata.n_vars:,} {plural(adata.n_vars, 'gene')} of X, and the matrix written is raw.X, with raw's "
        f"{len(written):,}. Write X with its layers: {fix}."
    )


def resolve_layers(layers: object, shape: tuple[int, int], *, where: str = "") -> dict[str, Any]:
    """Each layer of ``layers`` (``{name: matrix}``) checked as ``X`` is
    (:func:`._inputs.resolve_expression`), of ``X``'s shape (``shape``, before
    any gene is selected)."""
    if not isinstance(layers, Mapping):
        layer_names(layers)
        raise ArgumentError("argument-layers-without-data", "layers names layers of data, and no data was supplied: give each layer's matrix, layers={'spliced': matrix}.")
    checked = {}
    for name, matrix in layers.items():
        label = layer_label(require_element_key(name, "layers"), where)
        checked[name] = resolve_expression(matrix, label)
        if tuple(checked[name].shape) != tuple(shape):
            rows, columns = checked[name].shape
            raise ArgumentError(
                "argument-layer-shape",
                f"{label} is {rows:,} x {columns:,}, and gene_expression is {shape[0]:,} x {shape[1]:,}: a layer has a row per cell "
                "and a column per gene of the matrix it is written beside."
            )
    require_distinct_element_keys(list(checked), "layers")
    return checked
