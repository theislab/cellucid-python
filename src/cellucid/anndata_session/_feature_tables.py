"""
An AnnData that keeps its surface proteins (or hashtags) as a table beside
the genes, as the viewer shows it: a dataset of several modalities.

AnnData has one feature axis, so tools keep the proteins of the same cells
elsewhere, and the web app presents the table as a modality of the dataset
(``data/anndata/views/feature-tables.js``): the genes are ``rna``, the table
``prot`` (hashtags ``hto``). It is found by what it is named
(:mod:`cellucid._modality_roles`), here as there:

- an ``obsm`` data frame of numbers, its columns the proteins, or an ``obsm``
  array whose columns ``uns`` names (totalVI's, :mod:`._obsm_fields`): the
  first key in alphabetical order;
- else a curated CITE-seq file's matrices in ``uns`` (``antibody_raw.X``,
  ``antibody_X``), the proteins named by the index of
  ``uns['antibody_features']``.

A session saved on such a dataset names what it made by that modality
(``rna:total_counts``, ``prot:X_pca``), and the object has one set of keys, so
this is where each element goes (:func:`on_object`): one a cell, or a record,
under ``<key>_<modality>`` (``obs['total_counts_rna']``,
``obsm['X_pca_prot']``, ``uns['pca_rna']``: a name a Zarr store holds on every
platform, as cellucid-r names a modality's in an object of one set of keys);
one a gene in the object's own ``var``, ``varm`` or raw matrix, as a matrix of
the genes in its ``layers``; one a protein
in ``uns['prot_var']``, a data frame indexed by the proteins, and
``uns['prot_varm']``, a matrix of them (their values by dsb) in
``uns['prot_layers']`` (:class:`TableAxis`), which the web app reads back as the
modality's own. What the session calls each is kept beside
(:class:`HeldNames`), for its names of columns to be read by.
"""

from __future__ import annotations

from collections.abc import Collection, Mapping
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from scipy import sparse

from .._anndata_files import is_mudata
from .._modality_roles import GENES_MODALITY, TABLE_MODALITIES, table_role
from ..data_mapping import (
    MODALITY_KEY,
    default_expression,
    is_numeric_frame,
    own_name,
    resolve_gene_names,
    shown_name,
)
from ._mudata import ModalityGenes, MuDataSessionView, genes_on
from ._obsm_fields import held_column_names

if TYPE_CHECKING:
    from ..session import CarriedElement, CarriedResult
    from ._computed import ValuesName

#: Where the proteins of a curated CITE-seq AnnData are in ``uns``: their names, the counts, and the values made from them.
_ANTIBODY_FEATURES = "antibody_features"
_ANTIBODY_COUNTS = ("antibody_raw.X", "antibody.raw.X")
_ANTIBODY_VALUES = ("antibody_X", "antibody.X")

#: The slots whose elements hold a value a gene, or a matrix of them.
_GENE_SLOTS = ("var", "varm", "layers", "raw.var", "raw.varm")

#: The parts a matrix a session says how to make is made of that are ``obs`` columns of its own result.
_PARTS_OF_CELLS = ("share", "groups", "noise")


@dataclass(frozen=True)
class FeatureTable:
    """A table of proteins or hashtags an AnnData keeps beside its genes."""

    #: The modality it is shown as.
    name: str
    #: Its proteins, in the table's order.
    features: list[str]
    #: Cells by proteins, as the object keeps it: a data frame, an array, a sparse matrix.
    X: Any
    #: The values a file made of the counts, by their ``uns`` key.
    layers: Mapping[str, Any]
    #: The slot it is in, and the keys it takes there.
    slot: str
    keys: tuple[str, ...]


def _numbers(value: Any, n_obs: int, width: int | None = None) -> bool:
    """Whether ``value`` is a matrix of numbers, dense or sparse, of the cells by ``width`` (any but none when not given)."""
    shape = tuple(getattr(value, "shape", ()))
    kind = getattr(getattr(value, "dtype", None), "kind", None)
    return len(shape) == 2 and shape[0] == n_obs and kind in ("i", "u", "f") and (shape[1] > 0 if width is None else shape[1] == width)


def _obsm_table(adata: Any, key: str, name: str) -> FeatureTable | None:
    value = adata.obsm[key]
    if isinstance(value, pd.DataFrame):
        if not is_numeric_frame(value):
            return None
        return FeatureTable(name, [str(column) for column in value.columns], value, {}, "obsm", (key,))
    if not _numbers(value, int(adata.n_obs)):
        return None
    held = held_column_names(key, value, adata.uns)
    return None if held is None else FeatureTable(name, held[1], value, {}, "obsm", (key,))


def antibody_matrices(uns: Mapping[str, Any], n_obs: int) -> tuple[str | None, str | None]:
    """The ``uns`` keys of the matrices a curated CITE-seq file keeps its
    proteins in, a row a cell: of the counts, and of the values made from them;
    None for one it does not hold."""
    features = uns.get(_ANTIBODY_FEATURES)
    if not isinstance(features, pd.DataFrame):
        return None, None
    width = len(features.index)
    counts, values = (next((key for key in keys if _numbers(uns.get(key), n_obs, width)), None) for keys in (_ANTIBODY_COUNTS, _ANTIBODY_VALUES))
    return counts, values


def _uns_table(adata: Any, name: str) -> FeatureTable | None:
    counts, values = antibody_matrices(adata.uns, int(adata.n_obs))
    main = counts or values
    if main is None:
        return None
    features = adata.uns[_ANTIBODY_FEATURES]
    return FeatureTable(
        name, [str(feature) for feature in features.index], adata.uns[main],
        {} if counts is None or values is None else {values: adata.uns[values]},
        "uns", (_ANTIBODY_FEATURES, *(key for key in (counts, values) if key is not None)),
    )


#: The ``obsm`` key ``prepare()`` writes proteins an AnnData keeps in ``uns`` under: scvi-tools' name for them.
PROTEIN_TABLE = "protein_expression"


def proteins_of_uns(adata: Any) -> pd.DataFrame | None:
    """The proteins a curated CITE-seq file keeps in ``uns``, as an ``obsm``
    data frame holds them (:data:`PROTEIN_TABLE`): their counts, else the
    values made from them, a column a protein. None without any."""
    table = feature_tables(adata).get(TABLE_MODALITIES["proteins"])
    if table is None or table.slot != "uns":
        return None
    values = table.X.toarray() if sparse.issparse(table.X) else np.asarray(table.X)
    return pd.DataFrame(values, index=adata.obs_names, columns=table.features)


def feature_tables(adata: Any) -> dict[str, FeatureTable]:
    """The tables of an AnnData the viewer shows as modalities, by the name of
    each; none for a MuData, whose modalities are its own."""
    if is_mudata(adata) or not hasattr(adata, "obsm"):
        return {}
    tables: dict[str, FeatureTable] = {}
    keys = sorted(str(key) for key in adata.obsm)
    for role, name in TABLE_MODALITIES.items():
        found = next((table for key in keys if table_role(key) == role and (table := _obsm_table(adata, key, name)) is not None), None)
        if found is None and role == "proteins":
            found = _uns_table(adata, name)
        if found is not None:
            tables[name] = found
    return tables


class TableAxis:
    """What an object holds a value a feature of one of its tables, as the
    ``var``, ``varm`` and ``layers`` of a modality whose ``X`` is the table:
    ``uns['<name>_var']``, a data frame indexed by the features,
    ``uns['<name>_varm']`` and ``uns['<name>_layers']``. One written of other
    features (the table was changed since) is none of these, and is written anew."""

    def __init__(self, adata: Any, table: FeatureTable) -> None:
        self._uns = adata.uns
        self._table = table
        self._keys = f"{table.name}_var", f"{table.name}_varm"
        self.var_names = pd.Index(table.features, dtype=object)
        self.n_vars = len(table.features)

    @property
    def X(self) -> Any:
        """The table's values, the cells by its features."""
        return self._table.X.to_numpy() if isinstance(self._table.X, pd.DataFrame) else self._table.X

    @property
    def var(self) -> pd.DataFrame:
        held = self._uns.get(self._keys[0])
        if isinstance(held, pd.DataFrame) and [str(name) for name in held.index] == list(self.var_names):
            return held
        return pd.DataFrame(index=self.var_names)

    @var.setter
    def var(self, frame: pd.DataFrame) -> None:
        self._uns[self._keys[0]] = frame

    @property
    def varm(self) -> _TableArrays:
        return _TableArrays(self, self._keys[1], {})

    @property
    def layers(self) -> _TableArrays:
        return _TableArrays(self, f"{self._table.name}_layers", self._table.layers)


class _TableArrays(dict[str, Any]):
    """``uns['<name>_varm']`` or ``uns['<name>_layers']`` (with the matrices the file itself keeps beside the table), with
    its features' frame beside it, which says what its rows or its columns are: put anew at each write."""

    def __init__(self, axis: TableAxis, key: str, own: Mapping[str, Any]) -> None:
        held = axis._uns.get(key)
        frame = axis._uns.get(axis._keys[0])
        super().__init__({**own, **(held if isinstance(held, Mapping) and frame is axis.var else {})})
        self._axis, self._key, self._own = axis, key, own

    def __setitem__(self, key: str, value: Any) -> None:
        super().__setitem__(key, value)
        self._axis.var = self._axis.var
        self._axis._uns[self._key] = {name: held for name, held in self.items() if name not in self._own}


class TablesSessionView:
    """An AnnData as the viewer showed it with its modality ``modality``, its
    tables taken out of ``obsm`` and ``uns``: with the attributes the session
    checks and planners read from an AnnData."""

    def __init__(self, adata: Any, tables: Mapping[str, FeatureTable], modality: str) -> None:
        self._adata, self._tables = adata, tables
        self.n_obs = int(adata.n_obs)
        self.obs_names = adata.obs_names
        self.obs = adata.obs
        self.obsp = adata.obsp
        self.isbacked = bool(getattr(adata, "isbacked", False))

        def without(slot: str) -> dict[str, Any]:
            taken = {key for table in tables.values() if table.slot == slot for key in table.keys}
            return {key: value for key, value in getattr(adata, slot).items() if key not in taken}

        self.obsm = without("obsm")
        self.uns = without("uns")
        genes = self.genes_of(modality)
        self.var, self.n_vars, self.X, self.raw, self.layers = genes.var, genes.n_vars, genes.X, genes.raw, genes.layers

    @property
    def modalities(self) -> list[str]:
        """The names the viewer shows its feature spaces by, the genes first."""
        return [GENES_MODALITY, *self._tables]

    def genes_of(self, modality: str) -> ModalityGenes:
        """One feature space's names and matrices, a row a cell of the object."""
        if modality == GENES_MODALITY:
            adata = self._adata
            return ModalityGenes(var=adata.var, n_vars=int(adata.n_vars), X=adata.X, raw=adata.raw, layers=adata.layers)
        axis = TableAxis(self._adata, self._tables[modality])
        return genes_on(axis.var, axis.X, None, axis.layers, np.arange(self.n_obs, dtype=np.int64))


def shown_modalities(adata: Any, mapping: Mapping[str, Any]) -> list[str] | None:
    """The modalities the viewer shows an object as, for a session of data
    mapping ``mapping``: a MuData's; those of an AnnData's tables, where the
    session names one; None for an object of one feature space."""
    if is_mudata(adata):
        return [str(name) for name in adata.mod]
    tables = feature_tables(adata) if MODALITY_KEY in mapping else {}
    return [GENES_MODALITY, *tables] if tables else None


def as_shown(adata: Any, mapping: Mapping[str, Any]) -> Any:
    """The object as the viewer showed it under a data mapping: itself, or
    with the modality the mapping names as its genes."""
    if is_mudata(adata):
        return MuDataSessionView(adata, mapping[MODALITY_KEY])
    if shown_modalities(adata, mapping) is None:
        return adata
    return TablesSessionView(adata, feature_tables(adata), mapping[MODALITY_KEY])


def gene_axis_modality(adata: Any, mapping: Mapping[str, Any]) -> str | None:
    """Whose gene axis a data mapping reads, as an element on it is placed: a
    modality of a MuData, a table of an AnnData; None for the object's own genes."""
    modality = mapping.get(MODALITY_KEY)
    names = shown_modalities(adata, mapping)
    return None if names is None or (modality == GENES_MODALITY and not is_mudata(adata)) else modality


def feature_named(shown: Any, name: str) -> tuple[ModalityGenes, int, dict[str, Any]] | None:
    """The feature of any modality a field ``<modality>:<feature>`` is
    (``prot:CD3``), shown beside the genes the data mapping names: its
    modality, its place there and the mapping it is read by, which is the one
    a dataset that opens with that modality takes: its default expression
    matrix, its features by their own index. None when the object has none of
    that name (or one feature space)."""
    for modality in getattr(shown, "modalities", []):
        feature = own_name(name, modality)
        if feature is None:
            continue
        genes = shown.genes_of(modality)
        expression = default_expression(has_x=genes.X is not None, has_raw=genes.raw is not None, layers=sorted(genes.layers)).expression
        if expression is None:
            continue
        mapping = {"expression": expression, "geneNames": "index"}
        names = resolve_gene_names(genes, mapping).names
        if feature in names:
            return genes, names.index(feature), mapping
    return None


class HeldNames(dict[str, str]):
    """The key each computed ``obs`` column and ``obsm`` element a session
    names by a modality has in an AnnData, by the session's name of it."""

    def of(self, key: str) -> str:
        """The object's name of a column the session calls ``key``: an
        ``obs`` column, or one of an ``obsm`` element (``prot:X_pca[1]``)."""
        # A result by no labeling (every cell together) names none.
        if not key or key in self:
            return self.get(key, key)
        if key.endswith("]"):
            for at in (place for place, character in enumerate(key) if character == "["):
                if key[:at] in self:
                    return f"{self[key[:at]]}{key[at:]}"
        return key


def element_on_object(slot: str, key: str, modality: str | None, names: Collection[str]) -> tuple[str, str, str | None]:
    """Where an element of a modality of an AnnData goes in it (see the
    module); one of a modality it is not shown as (``names``) stays that
    modality's, for the apply to say so."""
    if modality not in names or (slot in _GENE_SLOTS and modality != GENES_MODALITY):
        return slot, key, modality
    return (slot, key, None) if slot in _GENE_SLOTS else (slot, f"{key}_{modality}", None)


def on_object(
    value: Any, carried: Mapping[ValuesName, CarriedResult], adata: Any,
) -> tuple[Any, Mapping[ValuesName, CarriedResult], HeldNames]:
    """The computed results a step mounts (its ``computed`` value) and those
    the session carries, each element named where it goes in ``adata``, with
    what the session calls those of the cells: as they are for a MuData, or an
    object of one feature space."""
    tables = {} if is_mudata(adata) else feature_tables(adata)
    held = HeldNames()
    if not tables or not isinstance(value, Mapping):
        return value, carried, held
    names = (GENES_MODALITY, *tables)

    def placed(element: Mapping[str, Any]) -> dict[str, Any]:
        slot, key, modality = element_on_object(element["slot"], element["key"], element.get("modality"), names)
        if slot in ("obs", "obsm") and modality is None:
            held[shown_name(element["key"], element.get("modality"))] = key
        return {**element, "slot": slot, "key": key, "modality": modality}

    results = [{**result, "elements": [placed(element) for element in result["elements"]]} for result in value.get("results", [])]
    def of_parts(element: CarriedElement, modality: str | None) -> CarriedElement:
        """A matrix the session says how to make, its parts by what the object calls them."""
        by = element.literals.get("matrix")
        if by is None:
            return element
        named = {part: element_on_object("obs", by[part], modality, names)[1] for part in _PARTS_OF_CELLS if part in by}
        return replace(element, literals={**element.literals, "matrix": {**by, **named}})

    moved = {
        name: kept if kept.elements is None else replace(kept, elements={
            element_on_object(slot, key, of, names): of_parts(element, of) for (slot, key, of), element in kept.elements.items()
        })
        for name, kept in carried.items()
    }
    return {**value, "results": results}, moved, held
