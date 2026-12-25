"""
Cellucid: explore and analyze single-cell data in your browser.

Writes Cellucid-ready AnnData files, serves AnnData files and objects to the
Cellucid web viewer (which reads them itself), and shows the viewer in
notebooks as a widget.

Main exports:
    - prepare: Write a Cellucid-ready AnnData (.h5ad, .zarr or .zarr.zip)
    - ArgumentError: Why prepare(), a viewer or another call refused what it was
      given; its code names the rule
    - restore_original_order: Put a Cellucid-ready file's cells back in the order given
    - serve_anndata / AnnDataServer: Serve an AnnData file, store or object
    - show_anndata / Widget: Show an AnnData file, store or object in a notebook
    - AnnDataViewer: The same viewer API, in a browser tab of its own
    - replay / Replay: Apply a saved session's steps again on another dataset, without
      a window, its results in a folder
    - viewers / stop_all: The session's running viewers, and stopping them all
    - library_file: A file of your own (a CellTypist model, gene sets, a network,
      ligand-receptor pairs) for a viewer's method to read
    - read_session / CellucidSession: Read a saved session's histories (their
      branches, steps, notes, turns, the journal; cellucid.history); a file it
      refuses raises SessionFileError, whose code names the rule
    - apply_cellucid_session_to_anndata / ApplyPlan / ApplyReport: Plan and apply
      the state at one of its steps to an AnnData (history_applied reads the record,
      computed_applied the computed results written, analyses_applied the Marker
      genes results and the values each was tested on)
    - WebCacheError: Why the web app cannot be served from this computer (what the
      source sent, or the cache holds, is not its build); its code names the rule
    - ViewerError: Why a viewer, its server or a request made to it is in no state
      to do what was asked; its code names the reason
    - ServerBindError: Why the server could not take its address (an OSError: a port
      in use, a host that is not this machine's); its code names the reason
    - RoundTripError: Why a session, a pull or a push was refused before anything
      was written or sent; its code names the rule
    - DataMappingError: What in an AnnData a session's data mapping cannot read; its
      code names the rule
    - WriteError: Why a file or a store could not be written (an OSError: a full disk,
      a file that is not this process's to write); its code names the reason
    - SubsampleError: Why subsample_cells() or a priority_seed was refused; its code
      names the rule
"""

from typing import TYPE_CHECKING, Any

# Written here and not read from the installed metadata, whose reader costs every
# start of the command and every import a tenth of a second.
__version__ = "0.9.10"  # CELLUCID_VERSION

if TYPE_CHECKING:
    # Type-checking-only re-exports of every name in ``__all__``.
    #
    # ``TYPE_CHECKING`` is ``False`` at runtime, so this block never executes and
    # the lazy ``__getattr__`` below still keeps ``import cellucid`` free of
    # numpy, pandas, scipy, and anndata. A static checker does read it, and
    # without it the module ``__getattr__`` erases the public API: every export
    # resolves to ``Any``, so ``prepare(nonexistent_argument=123)`` checks clean
    # even though the package ships ``py.typed``.
    from ._contracts import ArgumentError, ViewerError, WebCacheError
    from ._replay import Replay, replay
    from ._whole_file import WriteError
    from .anndata_server import AnnDataServer, ServerBindError, serve_anndata
    from .anndata_session import (
        ApplyPlan,
        ApplyReport,
        PullSummary,
        RoundTripError,
        Selection,
        ViewerResult,
        analyses_applied,
        apply_cellucid_session_to_anndata,
        computed_applied,
        history_applied,
        pull,
        read_gmt,
        write_gmt,
    )
    from .data_mapping import DataMappingError
    from .jupyter import AnnDataViewer, Widget, library_file, show_anndata, stop_all, viewers
    from .prepare_data import prepare, restore_original_order
    from .session import CellucidSession, SessionFileError, read_session
    from .subsample import SubsampleError, subsample_cells
    from .vector_fields import add_transition_drift_to_obsm, compute_transition_drift
    from .web_cache import clear_web_cache, get_web_cache_dir


# All imports are lazy to ensure fast CLI startup.
# Heavy dependencies (numpy, scipy, pandas) are only loaded when needed.
def __getattr__(name: str) -> Any:
    # Writing a Cellucid-ready AnnData (imports numpy, pandas, scipy)
    if name == "prepare":
        from .prepare_data import prepare

        return prepare
    if name in {"ArgumentError", "ViewerError", "WebCacheError"}:
        from . import _contracts

        return getattr(_contracts, name)
    if name == "restore_original_order":
        from .prepare_data import restore_original_order

        return restore_original_order

    # AnnData in a notebook
    if name == "show_anndata":
        from .jupyter import show_anndata

        return show_anndata
    if name == "Widget":
        from .jupyter._widget import Widget

        return Widget
    if name in {"AnnDataViewer", "viewers", "stop_all", "library_file"}:
        from . import jupyter

        return getattr(jupyter, name)

    # A saved history on another dataset, without a window
    if name in {"replay", "Replay"}:
        from . import _replay

        return getattr(_replay, name)

    # AnnData server
    if name == "serve_anndata":
        from .anndata_server import serve_anndata

        return serve_anndata
    if name in {"AnnDataServer", "ServerBindError"}:
        from . import anndata_server

        return getattr(anndata_server, name)

    # Session files + applying one step of them to AnnData
    if name in {"CellucidSession", "SessionFileError", "read_session"}:
        from . import session

        return getattr(session, name)
    if name == "DataMappingError":
        from .data_mapping import DataMappingError

        return DataMappingError
    if name in {
        "apply_cellucid_session_to_anndata", "ApplyPlan", "ApplyReport", "history_applied", "computed_applied", "analyses_applied",
    }:
        from . import anndata_session

        return getattr(anndata_session, name)

    # The round trip: results back from the viewer and its exports
    if name in {"pull", "write_gmt", "read_gmt", "PullSummary", "RoundTripError", "Selection", "ViewerResult"}:
        from . import anndata_session

        return getattr(anndata_session, name)
    if name == "clear_web_cache":
        from .web_cache import clear_web_cache

        return clear_web_cache
    if name == "get_web_cache_dir":
        from .web_cache import get_web_cache_dir

        return get_web_cache_dir

    if name == "WriteError":
        from ._whole_file import WriteError

        return WriteError

    # Subsampling: the cells a Cellucid subsample keeps
    if name in {"SubsampleError", "subsample_cells"}:
        from . import subsample

        return getattr(subsample, name)

    # Vector field utilities (CellRank drift, etc.)
    if name == "compute_transition_drift":
        from .vector_fields import compute_transition_drift

        return compute_transition_drift
    if name == "add_transition_drift_to_obsm":
        from .vector_fields import add_transition_drift_to_obsm

        return add_transition_drift_to_obsm

    raise AttributeError(f"module {__name__!r} has no attribute {name!r}", name=name)


__all__ = [
    # Writing a Cellucid-ready AnnData
    "prepare",
    "restore_original_order",
    "ArgumentError",
    # Viewing AnnData
    "show_anndata",
    "Widget",
    "AnnDataViewer",
    "viewers",
    "stop_all",
    "replay",
    "Replay",
    "library_file",
    "serve_anndata",
    "AnnDataServer",
    "ServerBindError",
    "ViewerError",
    "WebCacheError",
    # What prepare() and every other writer of a file raise
    "WriteError",
    # Sessions
    "read_session",
    "CellucidSession",
    "SessionFileError",
    "DataMappingError",
    "apply_cellucid_session_to_anndata",
    "ApplyPlan",
    "ApplyReport",
    "history_applied",
    "computed_applied",
    "analyses_applied",
    # The round trip
    "pull",
    "write_gmt",
    "read_gmt",
    "PullSummary",
    "Selection",
    "ViewerResult",
    "RoundTripError",
    "clear_web_cache",
    "get_web_cache_dir",
    # Subsampling
    "subsample_cells",
    "SubsampleError",
    # Vector field utilities
    "compute_transition_drift",
    "add_transition_drift_to_obsm",
    # Version
    "__version__",
]
