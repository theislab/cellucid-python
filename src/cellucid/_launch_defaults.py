"""
The launch defaults a dataset opens with, checked against what its store holds.

The same choices reach the viewer two ways: a server passes them in its
``/_cellucid/datasets`` entry (``serve_anndata``, ``show_anndata``, ``cellucid
serve``), and :func:`cellucid.prepare` writes them into the file itself as
``uns['cellucid']['defaults']``. Both are checked here, against the names and
widths of what the store holds (metadata only), and produce the same document,
which the web app checks again with ``requireAnnDataLaunchDefaults``. Keys are
the web app's: ``embedding1d``/``embedding2d``/``embedding3d``, ``knn``,
``modality``, ``expression``, ``geneIdColumn``, ``latentKey``,
``vectorFieldDefault``, ``obsKeys``, ``normalizeEmbeddings`` and
``centroidMinPoints``. A choice left at None is not written.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from ._anndata_files import AnnDataContents
from ._contracts import (
    Argument,
    ArgumentError,
    _require_native_boolean,
    _require_positive_native_integer,
)
from .data_mapping import (
    DIMENSION_SLOTS,
    DataMappingError,
    EmbeddingKeySpec,
    ObsmEntry,
    UniqueNames,
    column_gene_names,
    default_columns,
    default_modality,
    enabled_embedding_keys,
    slot_dimension,
    validate_embedding_columns,
    vector_field_keys,
)


def named_genes(var: Any, column: str) -> UniqueNames:
    """The genes of ``var`` by its column ``var_gene_id_column`` names, which
    ``var`` has; refused when that column cannot name them (decimals,
    true/false values)."""
    try:
        return column_gene_names(var, column)
    except DataMappingError as error:
        raise ArgumentError("argument-gene-column-unusable", Argument("var_gene_id_column"), f": {error}") from error


def _require_expression_source(value: object) -> str:
    """Validate ``expression_source``: ``"X"``, ``"raw"`` or ``"layer:<name>"``,
    the layer's name holding no ``/`` (the web app's ``defaults.expression``,
    ``layers/<name>``, names one group; cellucid-r's ``.served_expression()``
    takes the same)."""
    layer = value[len("layer:") :] if isinstance(value, str) and value.startswith("layer:") else None
    if not isinstance(value, str) or not (value in ("X", "raw") or (layer and "/" not in layer)):
        raise ArgumentError(
            "argument-expression-source",
            Argument("expression_source"),
            f" must be 'X', 'raw', or 'layer:<name>' (a layer's name, without '/'), got {value!r}.",
        )
    return value


def _require_embedding_defaults(
    value: object, *, label: str
) -> dict[str, tuple[str, list[int] | None]]:
    """Validate ``{"2d": "X_tsne"}`` or ``{"2d": ("X_pca", [0, 1])}``, named ``label``."""
    if value is None:
        return {}
    if isinstance(value, str | bytes) or not isinstance(value, Mapping):
        raise ArgumentError(
            "argument-embedding-defaults",
            Argument(label), " must map '1d', '2d', or '3d' to an obsm key or to a "
            "(key, columns) pair, for example {'2d': 'X_tsne'}."
        )
    resolved: dict[str, tuple[str, list[int] | None]] = {}
    for slot, spec in value.items():
        if slot not in DIMENSION_SLOTS:
            raise ArgumentError("argument-embedding-defaults", Argument(label), f" key {slot!r} must be '1d', '2d', or '3d'.")
        if isinstance(spec, str):
            key, columns = spec, None
        elif isinstance(spec, tuple) and len(spec) == 2 and isinstance(spec[0], str):
            key = spec[0]
            if isinstance(spec[1], str | bytes) or not isinstance(spec[1], Sequence):
                raise ArgumentError("argument-embedding-defaults-columns", Argument(f"{label}[{slot!r}]"), " columns must be a sequence of integers.")
            columns = list(spec[1])
        else:
            raise ArgumentError(
                "argument-embedding-defaults",
                Argument(f"{label}[{slot!r}]"), " must be an obsm key or a (key, columns) pair."
            )
        if not key:
            raise ArgumentError("argument-embedding-defaults", Argument(f"{label}[{slot!r}]"), " must name a non-empty obsm key.")
        resolved[slot] = (key, columns)
    return resolved


def _optional_key(value: object, *, label: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value or not value.strip():
        raise ArgumentError("argument-text", Argument(label), " must be a non-blank string, or left unset.")
    return value


def _require_obsm_key(contents: AnnDataContents, key: str, *, label: str) -> int:
    """The width of ``obsm[key]``, which must be a 2-D array, or a data frame the viewer shows as one."""
    if key not in contents.obsm:
        raise ArgumentError(
            "argument-embedding-unknown",
            Argument(label), f" names obsm[{key!r}], which this store does not have. obsm holds: {sorted(contents.obsm)}."
        )
    width = contents.obsm[key]
    if width is None:
        raise ArgumentError("argument-matrix-shape", Argument(label), f" names obsm[{key!r}], which is not a 2-D array.")
    return width


def launch_defaults(
    contents: AnnDataContents | None,
    *,
    latent_key: str | None,
    var_gene_id_column: str | None,
    normalize_embeddings: bool | None,
    centroid_min_points: int | None,
    obs_keys: Sequence[str] | None,
    embedding_defaults: Mapping[str, EmbeddingKeySpec] | None,
    knn_key: str | None,
    expression_source: str | None,
    vector_field_default: str | None,
    modality: str | None = None,
) -> dict[str, Any]:
    """Check every launch choice against the store and return the ``defaults`` document.

    Only metadata is consulted: each named element must exist and have a shape
    the choice can use. A choice left at None is not written: the viewer then
    takes it from the store's own ``uns['cellucid']['defaults']``, else applies
    its default rule. A choice the store cannot honor is refused with a
    :class:`ArgumentError`, whose message names the arguments as
    ``prepare()``, ``serve_anndata()`` and ``show_anndata()`` all take them
    (``embedding_defaults``, ``var_gene_id_column``); ``cellucid serve`` says
    it with its flags (``--embedding-2d``, ``--var-gene-id-column``).

    ``contents`` is None for a store Python does not read (an R object, a
    MatrixMarket folder, Loom, a 10x file, served as bytes for the browser to
    read): every choice is then checked as written -- its type and form, and
    an embedding's columns against its dimension -- and the browser checks
    what the store holds when it opens it.

    ``modality`` is the modality a multimodal store (a MuData) opens on, one of
    ``contents.modalities``; a store with one feature space has none. For a
    MuData, ``contents`` describes what the viewer shows: the cells' ``obs``,
    ``obsm`` and ``obsp`` (with each modality's as ``<modality>:<name>``), and
    the genes (``var``, ``X``, layers, ``raw``) of the modality it opens on.
    """
    defaults: dict[str, Any] = {}

    chosen = _optional_key(modality, label="modality")
    if chosen is not None:
        if contents is not None:
            modalities = contents.modalities
            if modalities is None:
                raise ArgumentError(
                    "argument-modality-one-space",
                    Argument("modality"),
                    f" names {chosen!r}, and this data has one feature space: a modality is one of a MuData's "
                    "mdata.mod. Leave ",
                    Argument("modality"),
                    " unset.",
                )
            if chosen not in modalities:
                raise ArgumentError(
                    "argument-modality-unknown",
                    Argument("modality"),
                    f" names {chosen!r}, which this data does not have. Its modalities: {list(modalities)}.",
                )
        defaults["modality"] = chosen

    for slot, (key, columns) in _require_embedding_defaults(embedding_defaults, label="embedding_defaults").items():
        dimension = slot_dimension(slot)
        width = (
            _UNKNOWN_WIDTH
            if contents is None
            else _require_obsm_key(contents, key, label=f"embedding_defaults[{slot!r}]")
        )
        try:
            resolved = validate_embedding_columns(
                default_columns(dimension) if columns is None else columns,
                dimension=dimension,
                width=width,
            )
        except DataMappingError as error:
            raise ArgumentError("argument-embedding-defaults-columns", Argument(f"embedding_defaults[{slot!r}]"), f" (obsm[{key!r}]): {error}") from error
        defaults[f"embedding{slot}"] = {"key": key, "columns": resolved}

    knn = _optional_key(knn_key, label="knn_key")
    if knn is not None:
        if contents is not None and knn not in contents.obsp:
            raise ArgumentError(
                "argument-graph-unknown",
                Argument("knn_key"),
                f" names obsp[{knn!r}], which this store does not have. obsp holds: {sorted(contents.obsp)}. "
                "Compute the neighbor graph with sc.pp.neighbors(adata), or leave ",
                Argument("knn_key"),
                " unset.",
            )
        defaults["knn"] = knn

    gene_axis_columns = None if contents is None else contents.var_columns
    if expression_source is not None:
        expression = _require_expression_source(expression_source)
        if contents is not None:
            if expression == "X" and not contents.has_x:
                raise ArgumentError("argument-expression-unknown", Argument("expression_source"), " 'X' names X, which this store does not have.")
            if expression == "raw":
                if contents.raw_var_columns is None:
                    raise ArgumentError(
                        "argument-expression-unknown",
                        Argument("expression_source"), " 'raw' names raw.X, which this store does not have."
                    )
                gene_axis_columns = contents.raw_var_columns
            if expression.startswith("layer:") and expression[len("layer:") :] not in contents.layers:
                raise ArgumentError(
                    "argument-expression-unknown",
                    Argument("expression_source"),
                    f" {expression!r} names a layer this store does not have. layers holds: {sorted(contents.layers)}.",
                )
        # The viewer names matrices by their place in the store.
        defaults["expression"] = (
            "raw/X"
            if expression == "raw"
            else f"layers/{expression[len('layer:') :]}"
            if expression.startswith("layer:")
            else "X"
        )

    column = _optional_key(var_gene_id_column, label="var_gene_id_column")
    if column is not None:
        if gene_axis_columns is not None and column not in gene_axis_columns:
            axis = "raw.var" if expression_source == "raw" else "var"
            raise ArgumentError(
                "argument-gene-column",
                Argument("var_gene_id_column"),
                f" names {axis}[{column!r}], which this store does not have. {axis} holds: {sorted(gene_axis_columns)}.",
            )
        defaults["geneIdColumn"] = column

    latent = _optional_key(latent_key, label="latent_key")
    if latent is not None:
        if contents is not None:
            _require_obsm_key(contents, latent, label="latent_key")
        defaults["latentKey"] = latent

    field = _optional_key(vector_field_default, label="vector_field_default")
    if field is not None:
        if contents is not None:
            _require_drawn_vector_field(contents, field, defaults)
        defaults["vectorFieldDefault"] = field

    if obs_keys is not None:
        if isinstance(obs_keys, str | bytes) or not isinstance(obs_keys, Sequence):
            raise ArgumentError("argument-obs-keys", Argument("obs_keys"), " must be None or a sequence of obs column names.")
        names = list(obs_keys)
        if not names:
            raise ArgumentError("argument-obs-keys-none", Argument("obs_keys"), " must name at least one obs column, or be None.")
        for name in names:
            if not isinstance(name, str) or not name:
                raise ArgumentError("argument-obs-keys", Argument("obs_keys"), " must hold non-empty strings.")
            if contents is not None and name not in contents.obs_columns:
                raise ArgumentError(
                    "argument-obs-key-unknown",
                    Argument("obs_keys"),
                    f" names obs[{name!r}], which this store does not have. "
                    f"obs holds: {sorted(contents.obs_columns)}.",
                )
        if len(set(names)) != len(names):
            raise ArgumentError("argument-obs-key-twice", Argument("obs_keys"), " names a column more than once.")
        defaults["obsKeys"] = names

    if normalize_embeddings is not None:
        defaults["normalizeEmbeddings"] = _require_native_boolean(
            normalize_embeddings, label="normalize_embeddings"
        )
    if centroid_min_points is not None:
        defaults["centroidMinPoints"] = _require_positive_native_integer(
            centroid_min_points, label="centroid_min_points"
        )
    return defaults


#: The width an embedding's columns are checked against when the store is not
#: read here: any column index fits, so only the columns' own form is checked.
_UNKNOWN_WIDTH = 2**62


def _require_drawn_vector_field(contents: AnnDataContents, field: str, defaults: Mapping[str, Any]) -> None:
    """``field`` is declared by the store and drawn on an embedding shown when it opens.

    A field is drawn from a key ``<field>_<basis>`` as wide as the embedding
    ``X_<basis>`` it is named for, when the viewer shows that embedding as the
    store opens (the web app's ``defaultVectorBindings``): only such a field
    can be the one selected first.
    """
    shown = enabled_embedding_keys(
        [
            ObsmEntry(key=key, width=width, usable=width is not None and width >= 1)
            for key, width in contents.obsm.items()
        ],
        named_slots={
            slot[len("embedding") :]: ref["key"]
            for slot, ref in defaults.items()
            if slot.startswith("embedding")
        },
        latent_key=defaults.get("latentKey"),
        # A MuData opens on its named modality, else the default one: its
        # representations are the guess after the store's own.
        modality=(
            None
            if contents.modalities is None
            else defaults.get("modality") or default_modality(list(contents.modalities))
        ),
    )
    declared: dict[str, bool] = {}
    for key, parsed in vector_field_keys(contents.obsm).items():
        vector_width = contents.obsm[key]
        if vector_width is not None and vector_width == contents.obsm.get(parsed.embedding_key):
            drawn = parsed.embedding_key in shown
            declared[parsed.field] = declared.get(parsed.field, False) or drawn
    if field not in declared:
        raise ArgumentError(
            "argument-vector-field-default",
            Argument("vector_field_default"),
            f" names field {field!r}, which this store does not declare. Its vector fields "
            f"(obsm '<field>_<basis>' as wide as 'X_<basis>'): {sorted(declared)}.",
        )
    if not declared[field]:
        drawn_fields = sorted(name for name, drawn in declared.items() if drawn)
        raise ArgumentError(
            "argument-vector-field-default-undrawn",
            Argument("vector_field_default"),
            f" names field {field!r}, whose embeddings (obsm 'X_<basis>' of each '{field}_<basis>') the viewer "
            "does not show when the store opens, so the field is not drawn. Show one of them (",
            Argument("embedding_defaults"),
            f"), or choose a field drawn on a shown embedding: {drawn_fields}.",
        )
