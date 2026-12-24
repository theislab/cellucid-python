"""Every size or count limit in the package is a real one, and says why.

A refusal constant -- a name with MAX, LIMIT, CAP, CAPACITY, BUDGET or CEILING
in it, or a byte size written as ``N * 1024 * 1024`` -- has to appear below
with its class and the reason it exists. A new one fails this test until
someone classifies it, and a limit made up for convenience has no class to
take: the classes are

- FORMAT: fixed by a file or wire format (a u32 length, a DNS label);
- PLAT: a real limit of a platform the package runs on or publishes to;
- HOST: a bound on untrusted input, tied to what that input may declare;
- PERF: a cache or scheduling size that decides what is kept, never what is
  refused;
- MSG: how much of something is quoted in a message.
"""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCANNED = ("src/cellucid", "scripts")
NAME = re.compile(r"(^|_)(MAX|MAXIMUM|LIMIT|LIMITS|CAP|CAPACITY|BUDGET|CEILING)(_|$)")
DECLARATION = re.compile(r"^\s*(_?[A-Z][A-Z0-9_]*)\s*(?::[^=\n]+)?=(?!=)", re.M)
MIB_LITERAL = re.compile(r"^\s*(_?[A-Z][A-Z0-9_]*)\s*(?::[^=\n]+)?=\s*[^\n]*\b1024\s*\*\s*1024", re.M)
MIB_INLINE = re.compile(r"\b1024\s*\*\s*1024")
CLASSES = {"FORMAT", "PLAT", "HOST", "PERF", "MSG"}

ALLOWLIST: dict[str, tuple[str, str]] = {
    "src/cellucid/_agent_endpoint.py:COMMAND_BODY_LIMIT_BYTES": (
        "HOST",
        "Bounds one command a local process posts to a viewer's agents endpoint: one tool call "
        "a model wrote (a model writes at most a few hundred kilobytes in one answer); the relay's "
        "MCP endpoint reads the same bound.",
    ),
    "src/cellucid/_agent_link.py:EVENT_WAIT_LIMIT_SECONDS": (
        "PERF",
        "How long the endpoint holds an events request open before answering none; the client asks "
        "again at once, so it decides scheduling, never what is refused.",
    ),
    "src/cellucid/prepare_data/_gene_major.py:FLOAT32_EXACT_INTEGER_LIMIT": (
        "FORMAT",
        "The largest integer float32 holds exactly (2**24); counts above it are stored as float64.",
    ),
    "src/cellucid/prepare_data/_gene_major.py:FLOAT32_MAX": (
        "FORMAT",
        "The largest finite float32; a larger magnitude would be stored as an infinity.",
    ),
    "src/cellucid/_exact_integers.py:SAFE_INTEGER_MAX": (
        "PLAT",
        "The largest integer a JavaScript number (an IEEE 754 double) holds exactly, 2**53 - 1: "
        "the viewer reads numbers as doubles, so a column past it is carried as exact text.",
    ),
    "src/cellucid/_scratch.py:_CGROUP_V1_NO_LIMIT": (
        "PLAT",
        "How Linux's cgroup v1 writes \"no memory limit\" (the largest multiple of the page size below "
        "2**63): a value from it up reads as no limit; the package imposes none of its own.",
    ),
    "src/cellucid/prepare_data/_inputs.py:MAX_ELEMENT_NAME_BYTES": (
        "PLAT",
        "The longest file name every platform takes (255 bytes on Linux file systems, 255 UTF-8 "
        "characters on macOS, 255 UTF-16 units on Windows); an element name is a Zarr file name.",
    ),
    "scripts/normalize_sdist.py:MAX_NORMALIZED_SDIST_BYTES": (
        "PLAT",
        "PyPI's upload limit for one distribution file (100 MB).",
    ),
    "src/cellucid/_server_base.py:_MAXIMUM_HOST_LABEL_LENGTH": (
        "FORMAT",
        "A DNS label is at most 63 octets (RFC 1035).",
    ),
    "src/cellucid/_server_base.py:_MAXIMUM_HOST_NAME_LENGTH": (
        "FORMAT",
        "A DNS name is at most 253 characters in text form (RFC 1035).",
    ),
    "src/cellucid/_non_finite.py:NON_FINITE_EXAMPLE_LIMIT": (
        "MSG",
        "How many offending values a diagnosis quotes; every value is still checked.",
    ),
    "src/cellucid/jupyter/_viewer.py:_DEBUG_COMMAND_ERROR_LIMIT": (
        "MSG",
        "How many viewer command errors debug_connection() quotes.",
    ),
    "src/cellucid/jupyter/_wire.py:_MAX_CELL_INDEX": (
        "FORMAT",
        "A command's cells are little-endian u32 on the viewer channel.",
    ),
    "src/cellucid/jupyter/_wire.py:_COMMAND_ERROR_REASON_LIMIT": (
        "HOST",
        "Bounds a command_error reason string the viewer reports over the wire.",
    ),
    "src/cellucid/session.py:MAX_FRAME_BYTES": (
        "FORMAT",
        "A session file frame length is a little-endian u32.",
    ),
    "src/cellucid/session.py:MAX_VALUE_TEXT": (
        "PLAT",
        "The longest text one session value may expand to: V8's longest string (2**29 - 24), the web app's MAX_VALUE_TEXT; "
        "a file whose parts would expand a value past it is refused before it is expanded.",
    ),
    "src/cellucid/session.py:MAX_SAFE_INTEGER": (
        "FORMAT",
        "The largest integer a JavaScript number holds exactly (2**53 - 1).",
    ),
    "src/cellucid/session.py:_MAX_UINT32": (
        "FORMAT",
        "A subsample specification's counts and seed are uint32 (data/subsample.js).",
    ),
    "src/cellucid/session_codecs.py:MAX_SAFE_INTEGER": (
        "FORMAT",
        "The largest integer a JavaScript number holds exactly (2**53 - 1).",
    ),
    "src/cellucid/session_codecs.py:_MAX_DELTA_BYTES": (
        "FORMAT",
        "A gap between two cells is a uint32, five bytes of varint (cell-set.js reads no longer one).",
    ),
    "src/cellucid/_viewer_channel.py:MAX_EVENT_TEXT_BYTES": (
        "HOST",
        "One text event frame on the viewer channel; selections and sessions are binary frames.",
    ),
    "src/cellucid/jupyter/_widget.py:_ANSWER_MESSAGE_BYTES": (
        "PERF",
        "how many body bytes one widget message carries to the page; a larger "
        "body is sent in a message of its own, so nothing is refused",
    ),
    "src/cellucid/_viewer_channel.py:_BUNDLE_CHUNK_BYTES": (
        "PERF",
        "The read buffer a session bundle streams to disk through; the bundle itself has no bound.",
    ),
}


def _scanned_limits() -> set[str]:
    found: set[str] = set()
    for directory in SCANNED:
        for path in sorted((ROOT / directory).rglob("*.py")):
            text = path.read_text(encoding="utf-8")
            relative = path.relative_to(ROOT).as_posix()
            for match in DECLARATION.finditer(text):
                if NAME.search(match.group(1).lstrip("_")):
                    found.add(f"{relative}:{match.group(1)}")
            for match in MIB_LITERAL.finditer(text):
                found.add(f"{relative}:{match.group(1)}")
            # A byte size written inline is a limit nobody named or classified.
            for number, line in enumerate(text.splitlines(), 1):
                if MIB_INLINE.search(line) and not MIB_LITERAL.match(line + "\n"):
                    found.add(f"{relative}:line {number}")
    return found


def test_every_size_or_count_limit_is_classified() -> None:
    unclassified = sorted(_scanned_limits() - ALLOWLIST.keys())
    assert unclassified == [], (
        "These limits have no class and reason in tests/test_size_limit_allowlist.py: "
        f"{unclassified}. A limit stays only if it is FORMAT, PLAT, HOST, PERF or MSG."
    )


def test_the_allowlist_names_only_limits_that_exist() -> None:
    stale = sorted(ALLOWLIST.keys() - _scanned_limits())
    assert stale == [], f"Remove these entries; the limits are gone: {stale}"


def test_every_entry_has_a_real_class_and_a_reason() -> None:
    for key, (kind, reason) in ALLOWLIST.items():
        assert kind in CLASSES, f"{key}: {kind!r} is not a limit class"
        assert reason.strip(), f"{key}: say why the limit exists"
