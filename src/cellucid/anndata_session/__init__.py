"""Apply one step of a Cellucid session to :class:`anndata.AnnData`, and pull results.

The module is a package. Its public surface is the entry points and the
records they return; everything else is split by responsibility across
private submodules:

``_schema``
    Every closed key set of the state-domain values an application reads,
    written once.
``_records``
    The internal plan records (a column to write, a column a step holds).
``_primitives``
    :class:`RoundTripError`, which every refusal here is, and the exact value
    checks the rest of the package is built on.
``_cells``
    Which cells a step's state knows (the cells the viewer had open).
``_labels`` / ``_highlights`` / ``_fields``
    The planners that turn renames, highlight groups and user-defined fields
    into renamed and prepared ``obs`` columns.
``_mudata``
    A MuData as the viewer showed it.
``_apply``
    The dataset checks (fingerprint, cell order, the fields a step uses),
    the plan (:class:`ApplyPlan`, one row per change), the atomic apply
    (:class:`ApplyReport`) and its record in ``uns['cellucid']['history_applied']``.
``_computed``
    The computed results of a step (a clustering, an embedding, a neighbor
    graph, an ``uns`` record), written by structure from the values the
    session file carries, and their record in ``uns['cellucid']['computed']``.
``_analyses``
    The analysis results of a step an apply writes into ``uns``, and their
    record in ``uns['cellucid']['analyses']``; ``_rank_genes_groups`` makes a
    Marker genes result's, as scanpy keeps it, ``_enrichment`` an Enrichment
    result's.
``_columns``
    The ``obs`` columns Cellucid writes (one rule per kind) and the one writer
    sessions and pulls share.
``_viewer_names``
    The names a person gave the dataset's columns and categories in the
    viewer, written by a pull as an apply writes them.
``_results``
    The viewer's results (highlights, fields, gene sets), the web
    app's exports (obs-column CSV, GMT, session files), and :func:`pull`, the
    one call that writes them onto an AnnData or MuData.
"""

from ._analyses import analyses_applied
from ._apply import ApplyPlan, ApplyReport, apply_cellucid_session_to_anndata, history_applied
from ._computed import computed_applied
from ._primitives import RoundTripError
from ._results import PullSummary, Selection, ViewerResult, pull, read_gmt, write_gmt

__all__ = [
    "ApplyPlan",
    "ApplyReport",
    "analyses_applied",
    "computed_applied",
    "history_applied",
    "PullSummary",
    "RoundTripError",
    "Selection",
    "ViewerResult",
    "apply_cellucid_session_to_anndata",
    "pull",
    "read_gmt",
    "write_gmt",
]
