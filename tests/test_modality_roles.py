"""What a modality measures, told by its name (``cellucid._modality_roles``): the web app's rule, on its own cases."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from _web_root import assert_shared_file

from cellucid._modality_roles import (
    GENES_MODALITY,
    TABLE_MODALITIES,
    modality_role,
    table_role,
)

CASES: dict[str, Any] = json.loads((Path(__file__).parent / "fixtures" / "modality_roles.json").read_text(encoding="utf-8"))


def test_the_cases_are_the_web_apps_byte_for_byte() -> None:
    assert_shared_file("tests/fixtures/modality_roles.json", "tests/fixtures/modality-roles.json")


@pytest.mark.core
def test_every_name_measures_what_the_shared_cases_say() -> None:
    assert CASES["schema"] == 1
    assert (CASES["genes"], CASES["tableModalities"]) == (GENES_MODALITY, dict(TABLE_MODALITIES))
    assert {case["name"]: modality_role(case["name"]) for case in CASES["roles"]} == {case["name"]: case["role"] for case in CASES["roles"]}
    assert {case["key"]: table_role(case["key"]) for case in CASES["tables"]} == {case["key"]: case["role"] for case in CASES["tables"]}
