"""
The shapes of the state-domain values a session is applied from.

A session file holds every state domain's value at every step
(:mod:`cellucid.session`); applying one to an AnnData reads four of them, as
``cellucid/assets/js/app/state/domains/`` captures them (``README.md``, and
each module's header): ``cells`` (which cells were open), ``field-overlays``
(renames, deletions and the fields a person or a notebook made),
``highlights`` (pages of highlight groups) and ``gene-sets`` (the notebook's
gene sets). Every key set is written once here and is closed on purpose: a
key this version does not know is a value it does not understand, and
applying it partly would put data on an AnnData that nothing describes.
"""

from __future__ import annotations

#: The state domains a session is applied from.
CELLS_DOMAIN = "cells"
FIELD_OVERLAYS_DOMAIN = "field-overlays"
HIGHLIGHTS_DOMAIN = "highlights"
GENE_SETS_DOMAIN = "gene-sets"
#: Presentation, recorded in the provenance (never applied to the values).
EXPRESSION_DOMAIN = "expression"
#: Presentation, read for the colors a user field's column is written with
#: (:mod:`._colors`): each view's colors, and which view is in focus.
COLORS_DOMAIN = "colors"
VIEWS_DOMAIN = "views"

#: ``expression``: ``{normalize, log1p, target, proteins}``, the expression values the
#: genes were shown in (``app/state/domains/expression.js``); both switches
#: false: as stored. ``target``: ``{rule, sum, cells}``, the total each cell is
#: scaled to -- ``{"rule": "fixed", "sum": 10000, "cells": None}``, or the
#: median of the cells' totals as taken (``rule`` ``"median"``, ``sum`` above 0,
#: ``cells`` the cells it was taken over), held while normalize is off.
#: ``proteins``: the values of the proteins and hashtags of a CITE-seq dataset,
#: ``"raw"`` (as stored), ``"clr"`` (centered log ratio within each cell) or
#: ``"dsb"`` (the layer dsb's values are in: standard deviations above each
#: protein's background).
EXPRESSION_KEYS = frozenset({"normalize", "log1p", "target"})
PROTEIN_VALUES = ("raw", "clr", "dsb")
EXPRESSION_TARGET_KEYS = frozenset({"rule", "sum", "cells"})
#: The fixed target's total (the web app's ``EXPRESSION_TARGET_SUM``).
EXPRESSION_FIXED_SUM = 10_000

#: ``cells``: ``{open: null | the subsample's specification (without nObs), genes}``.
CELLS_KEYS = frozenset({"open", "genes"})

#: ``field-overlays``; the optional member is there once a field's categories were given an order.
OVERLAY_KEYS = frozenset({"renamedFields", "renamedCategories", "deletedFields", "userFields"})
OVERLAY_OPTIONAL_KEYS = frozenset({"categoryOrders"})
RENAMED_FIELD_KEYS = frozenset({"source", "key", "name"})
RENAMED_CATEGORY_KEYS = frozenset({"source", "field", "category", "name"})
CATEGORY_ORDER_KEYS = frozenset({"source", "field", "categories"})
#: What a named category of numbered groups (a Leiden's cluster 3), an order
#: of them, or a named column of a numbered table (a gene program), also
#: holds: the digest of the values it was numbered in. Cellucid leaves out what names
#: clusters that came out different where it opens; here a column is applied
#: with the values the session carries, or not at all.
GROUPS_KEYS = frozenset({"of"})
DELETED_FIELD_KEYS = frozenset({"source", "key", "purged"})
#: Every user field; a purged one, and a copy of a numeric column of the dataset or of a gene
#: (``sourceField`` set: its values are read from that column), hold only these.
USER_FIELD_KEYS = frozenset({
    "id", "source", "kind", "key", "deleted", "purged", "createdAt", "sourceField", "operation",
})
#: A categorical user field that is not purged.
USER_CATEGORY_KEYS = USER_FIELD_KEYS | {
    "categories", "codes", "groups", "sourcePages", "overlapStrategy", "overlapLabel", "intersectionLabels",
    "uncoveredLabel", "palette",
}
#: What it holds once its categories were given an order.
USER_CATEGORY_OPTIONAL_KEYS = frozenset({"order"})
#: A continuous user field holding its own values (a column a notebook pushed, a copy of one or of a computed one), not purged.
USER_VALUES_KEYS = USER_FIELD_KEYS | {"values"}
#: A per-cell column: ``cells`` null (every cell, ``values[p]`` is original
#: position ``p``'s) or the ascending original positions it holds a value for.
COLUMN_KEYS = frozenset({"cells", "values"})
#: What a continuous copy's ``sourceField`` may name.
SOURCE_FIELD_KEYS = frozenset({"sourceKey", "sourceIndex", "kind"})
OVERLAP_STRATEGIES = frozenset({"first", "last", "overlap-label", "intersections"})
#: A categorical field's codes: each code type's largest value marks a cell
#: with no category.
CODE_TYPES = {"Uint8Array": 0xFF, "Uint16Array": 0xFFFF, "Uint32Array": 0xFFFF_FFFF}

#: ``highlights``.
HIGHLIGHTS_KEYS = frozenset({"active", "pages"})
PAGE_KEYS = frozenset({"id", "name", "color", "groups"})
GROUP_KEYS = frozenset({"id", "type", "label", "enabled", "cells"})
CATEGORY_GROUP_KEYS = GROUP_KEYS | {"field", "category"}
RANGE_GROUP_KEYS = GROUP_KEYS | {"field", "range"}
#: What a group that follows a gene also holds (a range of the gene, a category of a column cut from it): for how many of
#: the open cells the viewer had read the gene when it last brought the group up to date.
KNOWN_KEYS = frozenset({"known"})
GROUP_TYPES = frozenset({"annotation", "box", "category", "combined", "knn", "lasso", "proximity", "range"})
FIELD_REF_KEYS = frozenset({"source", "key"})
RANGE_KEYS = frozenset({"min", "max"})

#: ``gene-sets``.
GENE_SETS_KEYS = frozenset({"sets"})
GENE_SET_KEYS = frozenset({"name", "description", "genes"})
