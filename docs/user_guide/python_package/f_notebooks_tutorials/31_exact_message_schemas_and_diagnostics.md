# Exact message schemas and diagnostics

This tutorial shows how to inspect the closed Python↔viewer protocol without
inventing message types or accepting undeclared fields.

## Prerequisites

- A viewer that has reached `ready`: a notebook widget from
  `show_anndata(...)`, or a browser-tab viewer from `cellucid.AnnDataViewer(...)`
  (the request/response exchanges below wait for the viewer's answer, which a
  notebook widget can only hear between cells: run them with an
  `AnnDataViewer`)
- Familiarity with Python dictionaries

## The two authenticated directions

Both directions travel on the viewer channel, which the viewer authenticates
once with its exact `viewerId` and `viewerToken`: carried by the notebook's
own connection for a widget, a WebSocket to this machine for a browser-tab
viewer. Python's commands are the command-specific record only (an action
whose parameters hold cells or a column travels as one binary frame of its
arrays); the viewer's events come back as JSON text frames, and selections,
an action's answer, results and sessions as binary frames. The server checks each closed event record and gives it to the
Python viewer that owns the channel.

Neither direction accepts arbitrary message types.

## Inspect accepted events

`@viewer.on_message` sees every accepted event after routing fields have been
removed:

```python
received = []

@viewer.on_message
def record_current_event(event):
    received.append(event)
    print(event)          # under the viewer
```

The `event` discriminator is one of:

- `ready`
- `selection`
- `hover`
- `click`
- `pong`
- `debug_snapshot`
- `session_bundle`
- `action_result`
- `command_error`
- `data_mapping`
- `color_by`
- `result`, `result_removed`, `results` (what `viewer.pull()` reads)
- `history_changed` (every change of the viewer's history)
- `session_loaded` (a session `viewer.load_session()` pushed in)

The remaining fields are the exact payload for that discriminator. See
{doc}`../e_jupyter_hooks/07_frontend_to_python_events` for every field and
value constraint.

## Exercise the request/response diagnostics

A browser-tab viewer answers while the cell waits:

```python
from cellucid import AnnDataViewer

viewer = AnnDataViewer(adata, dataset_name="My study", dataset_id="my-study-v1")
viewer.wait_for_ready(timeout=60)
```

### Ping → pong

```python
import secrets

request_id = secrets.token_hex(8)
viewer.send_message({"type": "ping", "requestId": request_id})
pong = viewer.wait_for_event(
    "pong",
    timeout=5,
    predicate=lambda event: event["requestId"] == request_id,
)
assert pong["requestId"] == request_id
assert isinstance(pong["t"], int)
```

### Debug snapshot

```python
request_id = secrets.token_hex(8)
viewer.send_message({"type": "debug_snapshot", "requestId": request_id})
snapshot = viewer.wait_for_event(
    "debug_snapshot",
    timeout=5,
    predicate=lambda event: event["requestId"] == request_id,
)
assert snapshot["connected"] is True
print(snapshot["locationHref"])
print(snapshot["serverUrl"])
```

### Full diagnostic report

```python
report = viewer.debug_connection(timeout=5)
print(report["server_health"])
print(report["anndata_store_probes"])  # the AnnData store the viewer reads
print(report["frontend_roundtrip"])
print(report["frontend_debug_snapshot"])
print(report["recent_events"])
```

The report uses only the two diagnostic exchanges above plus direct probes of
the server and the web app it serves. A notebook widget's `debug_connection()`
waits for nothing and reports the widget's side instead (`transport`,
`connected_outputs`, `channel_connected`, `state`, `recent_events`).

## Use the generated action methods

Every action of the viewer is a typed method, generated from the action
catalog, and its parameters are checked before anything is sent:

```python
viewer.highlight_cells(cells=[1, 2, 3], label="Three cells")
viewer.highlight_clear_all()
viewer.color_by(field={"source": "obs", "key": "cell_type"})
viewer.cells_visibility_set(cells=[1, 2, 3], visible=False)
viewer.camera_reset(view="View 1")
```

`viewer.act(type, **params)` sends the same action named in data, and
`cellucid.jupyter.action_catalog()` lists every action with its parameter
schema. The low-level `send_message(...)` entry point is still closed: it
accepts exactly the protocol's command records (`action`, the session request
and the diagnostics); an unknown type or an undeclared field raises before
anything is sent.

## Failure checks

### Unknown command

```python
viewer.send_message({"type": "my_custom_command"})
```

This raises {class}`~cellucid.jupyter.ProtocolError`, whose `code` is
`"host-command-unknown"`. Cellucid does not publish or reinterpret the record.

### Undeclared command field

```python
viewer.send_message(
    {
        "type": "ping",
        "requestId": "probe",
        "extra": True,
    }
)
```

This raises {class}`~cellucid.jupyter.ProtocolError` (`code` `"record-keys"`)
before the command reaches the viewer.

### Undeclared event field

An authenticated event with an extra property fails before `@viewer.on_message`
or an event-specific hook runs. The failed event is not written to
`viewer.state` and does not wake `wait_for_event(...)`, and the server closes
that viewer's channel (WebSocket close code 1008, policy violation).

## Adding a new protocol variant

A new action needs nothing here: defined once in the web app's catalog, it
reaches Python by regenerating the catalog copy and the methods
({doc}`../h_developer_docs/11_hooks_events_protocol_and_schema`). A new
message type is a coordinated contract change, not a runtime extension:

1. Define one exact field and value schema.
2. Implement and validate the web producer or consumer.
3. Add the matching Python command or event validator.
4. Add positive payload-preservation tests in both repositories.
5. Add negative tests for unknown, missing, and undeclared fields.
6. Update the protocol reference and user-facing example in the same change.

Until all six steps are present, the current builds reject the new type.

## Next steps

- {doc}`23_programmatic_highlighting_and_selection_callbacks`
- {doc}`32_session_persistence_and_restoring_analysis_artifacts`
- {doc}`../e_jupyter_hooks/06_python_to_frontend_commands`
- {doc}`../e_jupyter_hooks/07_frontend_to_python_events`
