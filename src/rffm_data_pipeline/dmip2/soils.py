"""DMIP2 soil texture grids: STATSGO dominant texture classes as WetSpa soil classes.

The DMIP2 soil grids use the texture codes of Miller and White (1998): 1 sand,
2 loamy sand, 3 sandy loam, 4 silt loam, 5 silt, 6 loam, 7 sandy clay loam, 8 silty
clay loam, 9 clay loam, 10 sandy clay, 11 silty clay, 12 clay, then 13 organic,
14 water, 15 bedrock, 16 other and 0 no data. Codes 1-12 are the twelve USDA classes
in the same order as the WetSpa soil table (``soil_remap.csv``), so they are kept;
the others have no WetSpa class and become nodata unless ``extra`` maps them.

Grids come either in HRAP units (``stxt``, ``stxtclip``, ``smax``, ``smin``: cell size
1, corners in HRAP columns and rows) or in degrees (the 30 arc-second layers).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from ..maps.grid import NODATA, Grid, Lattice, read_ascii, write_ascii
from .hrap import MESH_M, POLE_X, POLE_Y

TEXTURE_NAMES = {
    1: "sand",
    2: "loamy sand",
    3: "sandy loam",
    4: "silt loam",
    5: "silt",
    6: "loam",
    7: "sandy clay loam",
    8: "silty clay loam",
    9: "clay loam",
    10: "sandy clay",
    11: "silty clay",
    12: "clay",
    13: "organic materials",
    14: "water",
    15: "bedrock",
    16: "other",
}


def read_grid(path: str | Path, dtype: str = "float") -> Grid:
    """Read an ESRI ASCII grid, plain or gzipped (the DMIP2 ``.asc.gz``)."""
    import gzip
    import tempfile

    path = Path(path)
    data = path.read_bytes()
    if data[:2] != b"\x1f\x8b":
        return read_ascii(path, dtype)
    with tempfile.TemporaryDirectory() as tmp:
        plain = Path(tmp) / path.name.removesuffix(".gz")
        plain.write_bytes(gzip.decompress(data))
        return read_ascii(plain, dtype)


def hrap_lattice_to_metres(lattice: Lattice) -> Lattice:
    """The lattice of a grid in HRAP units, expressed in HRAP metres."""
    return Lattice(
        lattice.ncols,
        lattice.nrows,
        (lattice.xll - POLE_X) * MESH_M,
        (lattice.yll - POLE_Y) * MESH_M,
        lattice.cellsize * MESH_M,
    )


def clip(grid: Grid, xmin: float, ymin: float, xmax: float, ymax: float) -> Grid:
    """Cells of ``grid`` that overlap the box (in the grid's own coordinates)."""
    lat = grid.lattice
    c0 = max(0, int(np.floor((xmin - lat.xll) / lat.cellsize)))
    c1 = min(lat.ncols, int(np.ceil((xmax - lat.xll) / lat.cellsize)))
    top = lat.yll + lat.nrows * lat.cellsize
    r0 = max(0, int(np.floor((top - ymax) / lat.cellsize)))
    r1 = min(lat.nrows, int(np.ceil((top - ymin) / lat.cellsize)))
    if c0 >= c1 or r0 >= r1:
        raise ValueError("the clip box does not overlap the grid")
    new = Lattice(
        c1 - c0,
        r1 - r0,
        lat.xll + c0 * lat.cellsize,
        top - r1 * lat.cellsize,
        lat.cellsize,
    )
    return Grid(grid.data[r0:r1, c0:c1].copy(), new)


def texture_to_wetspa(grid: Grid, extra: dict[int, int] | None = None) -> tuple[Grid, dict]:
    """Texture codes to WetSpa soil classes 1-12, with a count of each code seen."""
    codes = np.where(grid.valid, grid.data, -1).astype(np.int64)
    mapping = {k: k for k in range(1, 13)}
    mapping.update(extra or {})
    out = np.full(codes.shape, NODATA, dtype=np.int64)
    counts: dict[str, int] = {}
    for code in np.unique(codes):
        if code < 0:
            continue
        n = int(np.sum(codes == code))
        target = mapping.get(int(code))
        label = TEXTURE_NAMES.get(int(code), "no data" if code == 0 else f"code {code}")
        counts[f"{int(code)} {label}"] = n
        if target is not None:
            out[codes == code] = target
    return Grid(out, grid.lattice), counts


def convert_soil(
    src: str | Path,
    dest: str | Path,
    window: tuple[float, float, float, float] | None = None,
    metres: bool = True,
    extra: dict[int, int] | None = None,
) -> dict:
    """Clip a DMIP2 texture grid and write it as WetSpa soil classes.

    ``window`` is ``(xmin, ymin, xmax, ymax)`` in the source grid's coordinates (HRAP
    units for the HRAP grids). With ``metres``, an HRAP-unit grid is written in HRAP
    metres with a ``.prj`` next to it.
    """
    from .hrap import HRAP_PRJ

    grid = read_grid(src, "int")
    partial = False
    if window is not None:
        xmin, xmax, ymin, ymax = grid.lattice.extent()
        partial = window[0] < xmin or window[1] < ymin or window[2] > xmax or window[3] > ymax
        grid = clip(grid, *window)
    hrap_units = grid.lattice.cellsize == 1.0 and grid.lattice.xll >= 0
    soil, counts = texture_to_wetspa(grid, extra)
    if metres and hrap_units:
        soil = Grid(soil.data, hrap_lattice_to_metres(soil.lattice))
    dest = Path(dest)
    write_ascii(dest, soil)
    if metres and hrap_units:
        dest.with_suffix(".prj").write_text(HRAP_PRJ + "\n")
    return {
        "source": str(src),
        "output": str(dest),
        "cells": int(soil.valid.sum()),
        "codes": counts,
        "crs": "HRAP metres" if (metres and hrap_units) else "as source",
        "window_partly_outside_grid": partial,
    }
