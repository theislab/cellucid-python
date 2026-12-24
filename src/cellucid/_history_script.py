"""
A saved history as a script for scanpy: :meth:`cellucid.CellucidSession.script`.

The web app writes it (``app/history/exports/script/``), the one maker of its
lines: it knows each method's call and reads the state before and after every
step. So the session is opened on its dataset in an unseen browser
(:mod:`cellucid._hidden_page`) and asked for it, and the page is closed.
"""

from __future__ import annotations

import time
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

from ._agent_viewer import answer_of
from ._hidden_page import HiddenPage

if TYPE_CHECKING:
    from .session import CellucidSession

#: How often the page is looked at while it opens its connection.
_LOOK_SECONDS = 0.05


def history_script(
    session: CellucidSession, data: Any, *, history: str | None, branch: str | None, web_source_url: str | None, web_cache_dir: str | Path | None,
) -> str:
    """The script of a branch of ``session``, as the page that shows ``data`` with it writes it."""
    from .jupyter import AnnDataViewer

    recorded = session.history(history)
    asked = {"history": recorded.id} if branch is None else {"history": recorded.id, "branch": recorded.branch(branch).id}
    if isinstance(data, (str, Path)):
        data = str(Path(data).expanduser())
        asked["file"] = Path(data).name
    elif session.source is not None and session.source["kind"] == "file":
        asked["file"] = session.source["name"]
    options: dict[str, Any] = {} if web_source_url is None else {"web_source_url": web_source_url}
    page = HiddenPage()
    viewer = None
    try:
        viewer = AnnDataViewer(data, auto_open=False, web_cache_dir=web_cache_dir, **options)
        page.show(viewer.viewer_url)
        while page.running() and not viewer._agent_port.connected():
            time.sleep(_LOOK_SECONDS)
        answer_of(viewer, viewer.load_session(session))
        return cast(str, answer_of(viewer, viewer.act("history.script", **asked))["text"])
    finally:
        if viewer is not None:
            viewer.stop()
        page.close()
