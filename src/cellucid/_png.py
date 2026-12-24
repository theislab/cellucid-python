"""PNG images read as arrays of 8-bit pixels: the pictures of a slide a folder
keeps beside its matrix (:mod:`cellucid._space_ranger`).

The web app's ``assets/js/formats/png/decode.js`` twin, by the same rules:
every color type and bit depth is read, an interlaced image is refused; the
pixels are the file's own numbers, one color for a gray image, three for one
of colors or of a palette, four with an opacity; values of fewer than 8 bits
spread over 0 to 255, those of 16 bits rounded to 8, the opacity of a gray
image left out.
"""

from __future__ import annotations

import struct
import zlib

import numpy as np

from ._plural import plural

_SIGNATURE = b"\x89PNG\r\n\x1a\n"

#: By color type: the values a pixel is stored as, the colors it is read as, the bit depths there are.
_COLOR_TYPES: dict[int, tuple[int, int, tuple[int, ...]]] = {
    0: (1, 1, (1, 2, 4, 8, 16)),
    2: (3, 3, (8, 16)),
    3: (1, 3, (1, 2, 4, 8)),
    4: (2, 1, (8, 16)),
    6: (4, 4, (8, 16)),
}
_PALETTE = 3


class PngError(ValueError):
    """A PNG image that is damaged or not one Cellucid reads."""


def _unfiltered(filtered: np.ndarray, filters: np.ndarray) -> np.ndarray:
    """The rows with their filters taken off.

    ``filtered``: rows x pixels x bytes; ``filters``: what was subtracted from
    each row's bytes: 1, the byte of the pixel to the left; 2, of the row
    above; 3, their mean; 4, the one of left, above and the corner between
    them nearest to ``left + above - corner`` (Paeth). A pixel needs only the
    ones left of it and above it, so the pixels of one diagonal, from the lower
    left to the upper right, are taken together.
    """
    rows, columns, width = filtered.shape
    pixels = filtered.copy()
    # The pixels of the last two diagonals by their row, one place down: place 0 is above the first row. A row not
    # reached yet holds the zeros there are left of its first pixel.
    last = np.zeros((rows + 1, width), dtype=np.int16)
    before = np.zeros((rows + 1, width), dtype=np.int16)
    kinds = filters[:, None]
    for diagonal in range(rows + columns - 1):
        first, end = max(0, diagonal - columns + 1), min(rows, diagonal + 1)
        row = np.arange(first, end)
        left, above, corner = last[first + 1 : end + 1], last[first:end], before[first:end]
        to_left, to_above = np.abs(above - corner), np.abs(left - corner)
        to_corner = np.abs(left + above - 2 * corner)
        nearest = np.where(
            (to_left <= to_above) & (to_left <= to_corner), left, np.where(to_above <= to_corner, above, corner)
        )
        kind = kinds[first:end]
        taken = np.where(
            kind == 4, nearest, np.where(kind == 2, above, np.where(kind == 1, left, np.where(kind == 3, (left + above) >> 1, 0)))
        )
        now = (pixels[row, diagonal - row] + taken) & 0xFF
        pixels[row, diagonal - row] = now
        before[first + 1 : end + 1] = now
        last, before = before, last
    return pixels


def read_png(data: bytes, label: str) -> np.ndarray:
    """The pixels of an image, rows from the top: rows x columns, by colors where it has several."""
    if len(data) < 29 or data[:8] != _SIGNATURE or data[12:16] != b"IHDR":
        raise PngError(f"{label} is not a PNG image.")
    width, height, depth, kind, _, _, interlaced = struct.unpack(">IIBBBBB", data[16:29])
    if kind not in _COLOR_TYPES or depth not in _COLOR_TYPES[kind][2] or width == 0 or height == 0:
        raise PngError(f"{label} is not a PNG image.")
    if interlaced:
        raise PngError(f"{label} is an interlaced PNG image, which Cellucid does not read: save it without interlacing.")
    stored, colors, _ = _COLOR_TYPES[kind]
    palette: bytes | None = None
    packed: list[bytes] = []
    at = len(_SIGNATURE)
    while True:
        if at + 12 > len(data):
            raise PngError(f"{label} ends before its last chunk: the file is cut short.")
        (length,), name = struct.unpack(">I", data[at : at + 4]), data[at + 4 : at + 8]
        if name == b"IEND":
            break
        if name == b"PLTE":
            palette = data[at + 8 : at + 8 + length]
        elif name == b"IDAT":
            packed.append(data[at + 8 : at + 8 + length])
        at += 12 + length
    if kind == _PALETTE and palette is None:
        raise PngError(f"{label} is damaged: it has no palette.")
    try:
        unpacked = zlib.decompress(b"".join(packed))
    except zlib.error as error:
        raise PngError(f"{label} is damaged: {error}.") from error
    stride = -(-width * stored * depth // 8)
    if len(unpacked) != (stride + 1) * height:
        held = len(unpacked)
        raise PngError(f"{label} is damaged: its pixels are {held:,} {plural(held, 'byte')} where its size takes {(stride + 1) * height:,}.")
    rows = np.frombuffer(unpacked, dtype=np.uint8).reshape(height, stride + 1)
    step = max(1, stored * depth // 8)
    filters = rows[:, 0]
    if filters.max() > 4:
        row = int(np.argmax(filters > 4))
        raise PngError(f"{label} is damaged: row {row + 1} names a filter there is none of ({filters[row]}).")
    plain = rows[:, 1:]
    if filters.any():
        plain = _unfiltered(plain.reshape(height, stride // step, step), filters).reshape(height, stride)
    if depth == 8:
        values = plain
    elif depth == 16:
        values = np.rint(plain.reshape(height, width * stored, 2) @ np.asarray([256.0, 1.0]) / 257).astype(np.uint8)
    else:
        bits = np.unpackbits(plain, axis=1)[:, : width * depth].reshape(height, width, depth)
        values = (bits @ (1 << np.arange(depth)[::-1])).astype(np.uint8)
        if kind != _PALETTE:
            values = values * np.uint8(255 // ((1 << depth) - 1))
    if kind == _PALETTE:
        assert palette is not None
        # A value past the palette's end is black.
        table = np.frombuffer(palette.ljust(768, b"\0"), dtype=np.uint8).reshape(-1, 3)
        return table[values]
    pixels = values.reshape(height, width, stored)
    return np.ascontiguousarray(pixels[:, :, 0] if colors == 1 else pixels)
