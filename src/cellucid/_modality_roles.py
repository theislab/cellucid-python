"""
What a modality measures, told by its name: genes, surface proteins or
hashtags; and which tables of an AnnData are a feature space of their own.

A name is read by its words, in any case and however they are joined
(``Antibody Capture``, ``protein_expression``, ``ADT.integrated``): MuData's
``rna`` and ``prot``, 10x's feature types, Seurat's ``RNA``, ``SCT``, ``ADT``
and ``HTO``, totalVI's arrays. A name none of whose words is known measures
something else (``atac``), and is None.

The web app (``assets/js/data/modality-roles.js``) and cellucid-r
(``R/modality-roles.R``) hold the same rule; ``modality_roles.json`` (the web
app's ``tests/fixtures/modality-roles.json``) is the cases the three run.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from typing import Literal

ModalityRole = Literal["genes", "proteins", "hashtags"]

#: The words that say what a modality measures, by role; hashtags first: a hashtag is read by an antibody too.
_ROLE_WORDS: tuple[tuple[ModalityRole, frozenset[str]], ...] = (
    ("hashtags", frozenset({"hto", "htos", "hashtag", "hashtags", "hashing", "multiplexing"})),
    ("proteins", frozenset({"prot", "protein", "proteins", "adt", "adts", "antibody", "antibodies", "ab", "cite", "citeseq"})),
    ("genes", frozenset({"rna", "gex", "gene", "genes", "sct"})),
)

#: The words of a table that is made from measured values, not of them: a layout, a latent space, a model's own estimate.
_MADE_WORDS = frozenset({
    "pca", "apca", "umap", "tsne", "wnn", "totalvi", "latent", "harmony", "lsi", "svd", "scvi", "denoised", "foreground", "background",
})

#: The name the genes of an AnnData go by beside a table of proteins or hashtags, as MuData names them.
GENES_MODALITY = "rna"

#: The name such a table goes by as a modality, by its role: MuData's ``prot``, and ``hto``.
TABLE_MODALITIES: Mapping[Literal["proteins", "hashtags"], str] = {"proteins": "prot", "hashtags": "hto"}


def _words_of(name: str) -> list[str]:
    return [word for word in re.split(r"[^a-z0-9]+", name.lower()) if word]


def modality_role(name: str | None) -> ModalityRole | None:
    """What the modality ``name`` measures, or None for something else."""
    if not isinstance(name, str):
        return None
    words = _words_of(name)
    return next((role for role, known in _ROLE_WORDS if any(word in known for word in words)), None)


def table_role(key: str) -> Literal["proteins", "hashtags"] | None:
    """What the values of an ``obsm`` table named ``key`` are measurements of:
    ``proteins`` or ``hashtags``; None for any other table (a layout, scores,
    a model's estimate of the proteins)."""
    if any(word in _MADE_WORDS for word in _words_of(key)):
        return None
    role = modality_role(key)
    return None if role == "genes" else role
