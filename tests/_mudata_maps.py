"""A MuData whose ``obsmap`` and ``varmap`` are arrays of one column, as mudata
0.3 before 0.3.9 holds and writes them; the others hold one number per cell or
gene."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import mudata
import zarr

from cellucid._source_arrays import placement_map


class _MuDataOfColumns(mudata.MuData):  # type: ignore[misc]
    @property
    def obsmap(self) -> Any:
        return {name: placement_map(placed)[:, None] for name, placed in super().obsmap.items()}

    @property
    def varmap(self) -> Any:
        return {name: placement_map(placed)[:, None] for name, placed in super().varmap.items()}


def with_column_maps(mdata: Any) -> Any:
    """``mdata`` itself, its maps read as arrays of one column."""
    mdata.__class__ = _MuDataOfColumns
    return mdata


def write_column_maps(path: Path) -> None:
    """The maps of a MuData file or Zarr folder, stored as arrays of one column."""
    root = h5py.File(path, "r+") if path.suffix == ".h5mu" else zarr.open_group(path, mode="r+")
    for axis in ("obsmap", "varmap"):
        for name in list(root[axis]):
            stored = root[axis][name]
            placed, attributes = placement_map(stored[...]), dict(stored.attrs)
            del root[axis][name]
            if isinstance(root, h5py.File):
                column = root[axis].create_dataset(name, data=placed[:, None])
            else:
                column = root[axis].create_array(name, data=placed[:, None])
            column.attrs.update(attributes)
    if isinstance(root, h5py.File):
        root.close()
    else:
        zarr.consolidate_metadata(path)
