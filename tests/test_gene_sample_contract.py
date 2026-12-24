"""The gene sample, as the notebook side reads it.

A large dataset stored cell by cell opens every cell on the map in the
viewer and reads a gene for a sample of the open cells (the first of them in
their order). Two records cross into Python: a session's ``genes`` (how many
open cells, every cell's order when every cell was open, their digest) and
the ``color_by`` event's ``cells_read``. Both are checked exactly as the web
app checks them (``app/session/cell-subset-record.js``
``decodeGeneSampleRecord``, ``data/viewer-host-source.js`` ``notifyColorBy``);
R checks them the same way (``tests/testthat/test-gene-sample.R``).
"""

from __future__ import annotations

import pytest

from cellucid._protocol_error import ProtocolError
from cellucid.jupyter._wire import _require_inbound_jupyter_event
from cellucid.session import SessionFileError, _check_manifest, _decode_genes

GENES = {"cells": 40, "order": {"method": "blocks", "seed": 0, "blockSize": 19}, "digest": "0123456789abcdef"}


def test_a_session_gene_sample_is_read_as_recorded() -> None:
    assert _decode_genes(GENES, 100) == {"cells": 40, "order": {"method": "blocks", "seed": 0, "blockSize": 19}, "digest": "0123456789abcdef"}
    assert _decode_genes({**GENES, "order": None}, 100)["order"] is None


@pytest.mark.parametrize(
    ("genes", "code"),
    [
        ({**GENES, "cells": 100}, "session-genes-cells"),
        ({**GENES, "cells": 0}, "session-genes-cells"),
        ({**GENES, "cells": True}, "session-genes-cells"),
        ({**GENES, "extra": 1}, "record-keys"),
        ({**GENES, "order": [0, 19]}, "record-type"),
        ({**GENES, "order": {"method": "uniform", "seed": 0, "blockSize": 19}}, "cell-order-method"),
        ({**GENES, "order": {"method": "blocks", "seed": -1, "blockSize": 19}}, "cell-order-seed"),
        ({**GENES, "order": {"method": "blocks", "seed": 0, "blockSize": 0}}, "cell-order-block-size"),
        ({**GENES, "digest": "ABC"}, "session-digest-format"),
    ],
)
def test_a_session_gene_sample_out_of_its_contract_is_refused(genes, code) -> None:
    with pytest.raises(SessionFileError) as refused:
        _decode_genes(genes, 100)
    assert refused.value.code == code


def test_a_manifest_names_the_gene_sample_beside_its_other_keys() -> None:
    import json
    from pathlib import Path

    from _session_files import unframe

    fixture = Path(__file__).parent / "fixtures" / "history_golden" / "history_golden.cellucid-session"
    manifest, _ = unframe(fixture.read_bytes())
    genes = {**GENES, "cells": 500}
    assert _check_manifest({**manifest, "genes": genes}).genes == genes
    # The gene sample is a known key; any other is still refused.
    with pytest.raises(SessionFileError) as refused:
        _check_manifest(json.loads(json.dumps({**manifest, "genes": genes, "unexpected": 1})))
    assert refused.value.code == "record-keys"


def test_color_by_says_the_cells_a_gene_is_read_for() -> None:
    event = {"type": "color_by", "field": "ENSG00000168484", "source": "var", "symbol": "SFTPC", "cells_read": 40_000}
    assert _require_inbound_jupyter_event(event)[1]["cells_read"] == 40_000
    assert _require_inbound_jupyter_event({**event, "cells_read": None})[1]["cells_read"] is None
    for bad, code in [
        ({"type": "color_by", "field": "leiden", "source": "obs", "symbol": None, "cells_read": 3}, "host-color-by-cells"),
        ({**event, "cells_read": -1}, "host-integer"),
        ({key: value for key, value in event.items() if key != "cells_read"}, "record-keys"),
    ]:
        with pytest.raises(ProtocolError) as refused:
            _require_inbound_jupyter_event(bad)
        assert refused.value.code == code
