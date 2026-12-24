"""PNG images read as their own numbers (``cellucid._png``): images of every
color type and bit depth, their rows under each of the five filters, made
from known values by the format's rules (``_png_images``) and read back; the web app's
``tests/formats-png-decode.test.mjs`` is the same of its reader, and its
``tests/served-priority-store.test.mjs`` holds the two to each other."""

from __future__ import annotations

import numpy as np
import pytest
from _png_images import STORED, png_of

from cellucid._png import PngError, read_png

DEPTHS = {0: (1, 2, 4, 8, 16), 2: (8, 16), 3: (1, 2, 4, 8), 4: (8, 16), 6: (8, 16)}


@pytest.mark.parametrize(("kind", "depth"), [(kind, depth) for kind, depths in DEPTHS.items() for depth in depths])
def test_an_image_of_every_color_type_and_depth_is_read_as_its_own_numbers(kind: int, depth: int) -> None:
    rng = np.random.default_rng(depth * 10 + kind)
    values = rng.integers(0, 2**depth, (11, 13, STORED[kind]))
    values[0, :2, 0] = (0, 2**depth - 1)
    palette = rng.integers(0, 256, 3 * 2**depth, dtype=np.uint8) if kind == 3 else None
    read = read_png(png_of(values, kind=kind, depth=depth, palette=None if palette is None else palette.tobytes()), "a.png")
    if palette is not None:
        expected = palette.reshape(-1, 3)[values[:, :, 0]]
    else:
        expected = np.rint(values * 255 / (2**depth - 1)).astype(np.uint8)
        if kind in (0, 4):
            expected = expected[:, :, 0]
    assert read.dtype == np.uint8
    np.testing.assert_array_equal(read, expected)


@pytest.mark.parametrize("shape", [(1, 13, 3), (11, 1, 3), (9, 4, 3), (4, 9, 3)])
def test_each_filter_is_taken_off_an_image_of_any_shape(shape: tuple[int, int, int]) -> None:
    values = np.random.default_rng(1).integers(0, 256, shape)
    for filter_ in range(5):
        np.testing.assert_array_equal(read_png(png_of(values, kind=2, depth=8, filters=(filter_,)), "a.png"), values)


def test_a_file_that_is_damaged_or_not_read_is_refused_by_what_is_wrong_with_it() -> None:
    values = np.random.default_rng(2).integers(0, 256, (11, 13, 3))
    good = png_of(values, kind=2, depth=8)
    damaged = bytearray(good)
    damaged[-20] ^= 0xFF
    for data, said in (
        (b"\xff\xd8" + good[2:], "is not a PNG image"),
        (good[:-40], "ends before its last chunk"),
        (png_of(values, kind=2, depth=8, interlace=1), "is an interlaced PNG image"),
        (png_of(values[:, :, :1], kind=3, depth=8), "has no palette"),
        (png_of(values, kind=2, depth=8, filters=(0, 7)), "row 2 names a filter there is none of \\(7\\)"),
        (bytes(damaged), "is damaged"),
    ):
        with pytest.raises(PngError, match=said):
            read_png(data, "spatial/a.png")
