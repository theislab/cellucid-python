"""PNG files written from known values by the format's rules: an encoder of
every color type, bit depth and filter, which an image library's own does not
offer."""

from __future__ import annotations

import struct
import zlib

import numpy as np

#: Values a pixel, by color type: gray, colors, palette, gray and opacity, colors and opacity.
STORED = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}


def _predicted(filter_: int, left: int, up: int, corner: int) -> int:
    if filter_ == 3:
        return (left + up) // 2
    if filter_ == 4:
        return min((left, up, corner), key=lambda value: abs(left + up - corner - value))
    return {1: left, 2: up}.get(filter_, 0)


def png_of(values: np.ndarray, *, kind: int, depth: int, palette: bytes | None = None, interlace: int = 0, filters: tuple[int, ...] = (0, 1, 2, 3, 4)) -> bytes:
    """A PNG file of ``values`` (rows x columns x stored values), its rows under each of ``filters`` in turn."""
    height, width = values.shape[:2]
    across = values.reshape(height, -1).astype(np.int64)
    bits = (across[:, :, None] >> np.arange(depth)[::-1]) & 1
    raw = np.packbits(bits.reshape(height, -1).astype(np.uint8), axis=1)
    step = max(1, STORED[kind] * depth // 8)
    rows = bytearray()
    for y in range(height):
        filter_ = filters[y % len(filters)]
        rows.append(filter_)
        for x in range(raw.shape[1]):
            left = int(raw[y, x - step]) if x >= step else 0
            up = int(raw[y - 1, x]) if y else 0
            corner = int(raw[y - 1, x - step]) if y and x >= step else 0
            rows.append((int(raw[y, x]) - _predicted(filter_, left, up, corner)) & 0xFF)

    def chunk(name: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + name + data + struct.pack(">I", zlib.crc32(name + data))

    packed = zlib.compress(bytes(rows))
    return b"".join([
        b"\x89PNG\r\n\x1a\n",
        chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, depth, kind, 0, 0, interlace)),
        chunk(b"PLTE", palette) if palette is not None else b"",
        # The pixels cut in two, as an encoder writes them.
        chunk(b"IDAT", packed[:20]),
        chunk(b"IDAT", packed[20:]),
        chunk(b"IEND", b""),
    ])
