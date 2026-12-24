"""
Event hook registration and the latest-event snapshot.

:class:`HookRegistry` owns the callbacks a notebook registers with
``@viewer.on_selection`` and friends, and :class:`ViewerState` keeps the most
recent payload per event type. Neither touches a viewer, a server, or a socket,
so hook dispatch semantics can be exercised on their own.
"""

from __future__ import annotations

import threading
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

from .._contracts import ArgumentError
from ._wire import _AGENT_EVENT_TYPES, _INBOUND_EVENT_FIELDS

# Type alias for hook callbacks
HookCallback = Callable[[dict[str, Any]], None]

#: Every event a hook can be registered for: each event the viewer sends a
#: notebook (the protocol's events, ``_wire._INBOUND_EVENT_FIELDS``) other than
#: an agent app's own (``_AGENT_EVENT_TYPES``, delivered to the agent port), and
#: ``message``, which catches them all. cellucid-r's ``cellucid_on()`` takes the
#: same names (``.hook_events``); both are pinned to the shared protocol fixture.
HOOK_EVENTS: tuple[str, ...] = (
    *sorted(set(_INBOUND_EVENT_FIELDS) - _AGENT_EVENT_TYPES - {"action_file"}),
    "message",
)


#: The events a callback registered after them still hears: ``ready`` comes
#: once per page load, usually before the cell that registers for it runs (a
#: notebook widget loads only after the cell that showed it ends), so a
#: ``ready`` callback registered once the viewer is ready is called at once
#: with the event the viewer sent, as ``viewer.wait_for_ready()`` returns it.
REPLAYED_HOOK_EVENTS: frozenset[str] = frozenset({"ready"})


def require_hook_event(event: object) -> str:
    """``event`` when it is an event a hook can be registered for, else a
    :class:`~cellucid.ArgumentError` naming them (a misspelt event would otherwise never fire)."""
    if not isinstance(event, str) or event not in HOOK_EVENTS:
        raise ArgumentError("argument-event", f"event must be one of {', '.join(map(repr, HOOK_EVENTS))}; got {event!r}.")
    return event


@dataclass
class HookRegistry:
    """
    Manages event hooks for viewer interactions.

    This class provides a clean interface for registering, unregistering,
    and triggering callbacks for various viewer events.

    Supported events:
        - selection: User selected cells (via lasso, click, etc.)
        - hover: User hovering over a cell
        - click: User clicked on a cell
        - ready: Viewer finished initial load
        - command_error: A command sent from the notebook failed in the viewer
        - data_mapping: The viewer's data mapping was resolved or changed
        - history_changed: The viewer's history changed (a step, a move, an
          edit, another history, a loaded session)
        - every other event of the viewer channel (:data:`HOOK_EVENTS`:
          ``action_result``, ``color_by``, ``results``, ``session_loaded``, ...)
        - message: Raw message (catches all events)

    Any other event name is refused (:class:`~cellucid.ArgumentError`): a misspelt one would
    never fire. A ``ready`` callback registered after the viewer was ready is
    called at once, in the registering thread, with the ``ready`` event it
    sent (``REPLAYED_HOOK_EVENTS``).

    Example:
        hooks = HookRegistry()

        @hooks.on('selection')
        def my_handler(event):
            print(event['cells'])

        # Or without decorator:
        hooks.register('selection', my_handler)

        # Trigger (called internally when frontend sends message):
        hooks.trigger('selection', {'cells': [1, 2, 3]})
    """

    _callbacks: dict[str, list[HookCallback]] = field(default_factory=dict)
    #: The last payload of each event of :data:`REPLAYED_HOOK_EVENTS` triggered.
    _replayed: dict[str, dict[str, Any]] = field(default_factory=dict)
    #: Registration and a trigger's choice of callbacks are one step each, so a
    #: callback registered while an event is dispatched is called exactly once.
    _lock: threading.Lock = field(default_factory=threading.Lock, repr=False, compare=False)

    def register(self, event: str, callback: HookCallback) -> HookCallback:
        """
        Register a callback for an event.

        Args:
            event: Event name, one of :data:`HOOK_EVENTS` ('selection',
                'hover', 'click', 'ready', 'command_error', 'data_mapping',
                'history_changed', ..., and 'message'); any other name is
                refused.
            callback: Function to call when event fires. Receives event dict.
                Registered for ``ready`` after the viewer was ready, it is
                called at once with that ``ready`` event; an exception it
                raises then reaches the caller, and it stays registered.

        Returns:
            The callback (for decorator usage)
        """
        require_hook_event(event)
        with self._lock:
            self._callbacks.setdefault(event, []).append(callback)
            replay = self._replayed.get(event)
        if replay is not None:
            callback(replay)
        return callback

    def unregister(self, event: str, callback: HookCallback) -> bool:
        """
        Remove a callback from an event.

        Args:
            event: Event name
            callback: The callback function to remove

        Returns:
            True if callback was found and removed, False otherwise
        """
        require_hook_event(event)
        with self._lock:
            try:
                self._callbacks.get(event, []).remove(callback)
            except ValueError:
                return False
        return True

    def has_callbacks(self, event: str) -> bool:
        """
        Report whether at least one callback is registered for an event.

        A caller that reports an event itself when nothing is listening -- as
        :class:`~cellucid.jupyter.AnnDataViewer` does for ``command_error`` -- uses
        this to stand aside once the notebook has taken the event over.

        Args:
            event: Event name

        Returns:
            True if at least one callback is registered for that event
        """
        return bool(self._callbacks.get(event))

    def clear(self, event: str | None = None):
        """
        Clear callbacks for an event, or all events if event is None.

        Args:
            event: Event name to clear, or None to clear all
        """
        if event is not None:
            require_hook_event(event)
        with self._lock:
            if event is None:
                self._callbacks.clear()
            else:
                self._callbacks.pop(event, None)

    def trigger(self, event: str, data: dict[str, Any]):
        """
        Run every callback for an event, ``message`` callbacks first.

        One failing callback does not stop the others: each runs, and the
        failures are raised together afterwards (the one exception itself when
        only one failed, else an :class:`ExceptionGroup`), for the caller to
        report. The caller records the event before it triggers, so a failing
        hook never costs ``viewer.state`` or ``wait_for_event`` the event.

        Args:
            event: Event name to trigger
            data: Event data dict passed to callbacks
        """
        failures: list[Exception] = []
        with self._lock:
            if event in REPLAYED_HOOK_EVENTS:
                self._replayed[event] = data
            calls: list[tuple[HookCallback, dict[str, Any]]] = [
                (callback, {"event": event, **data}) for callback in self._callbacks.get("message", ())
            ]
            if event != "message":
                calls.extend((callback, data) for callback in self._callbacks.get(event, ()))
        for callback, payload in calls:
            try:
                callback(payload)
            except Exception as error:
                failures.append(error)
        if len(failures) == 1:
            raise failures[0]
        if failures:
            raise ExceptionGroup(f"{len(failures)} viewer hooks for {event!r} failed", failures)

    def on(self, event: str) -> Callable[[HookCallback], HookCallback]:
        """
        Decorator for registering event callbacks.

        Example:
            @hooks.on('selection')
            def handle_selection(event):
                print(event['cells'])
        """
        require_hook_event(event)

        def decorator(callback: HookCallback) -> HookCallback:
            self.register(event, callback)
            return callback

        return decorator


@dataclass
class ViewerState:
    """
    Thread-safe (read-mostly) snapshot of the latest viewer → Python events.

    This is intentionally small: it stores *the latest* payload per event type.
    For awaiting new events, use `viewer.wait_for_event(...)`.
    """

    ready: dict[str, Any] | None = None
    selection: dict[str, Any] | None = None
    hover: dict[str, Any] | None = None
    click: dict[str, Any] | None = None
    command_error: dict[str, Any] | None = None
    data_mapping: dict[str, Any] | None = None
    #: The latest ``history_changed``: ``{"kind", "history", "head", "step", "branch"}``.
    history: dict[str, Any] | None = None

    last_event_type: str | None = None
    last_event: dict[str, Any] | None = None
    last_updated_at: float | None = None
