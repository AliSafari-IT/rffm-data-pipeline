"""Inverse distance weighting of a station table onto the model grid.

An alternative to the Thiessen grids: every cell of the model grid gets a weighted mean of
the stations, with weights 1/d^power, from the stations within ``radius`` (map units)
or, with ``max_stations``, from the nearest ones. A cell with no station within the
radius takes its nearest station; a cell on a station takes that station's value.

The weights only depend on the geometry, so they are computed once (cells × stations)
and applied to the gap-filled station table: the grid of each step is ``W @ values``.
Areal means of the grid therefore sum to a fixed share per station, reported as
``station_shares`` beside the Thiessen shares.

Output: one band per model step, rows as in the station table, in the ESRI BIL/BSQ
format (``<name>.bsq`` + ``<name>.hdr``): float32, little-endian, band sequential,
north row first, ``NODATA`` (-9999) outside the model grid's valid cells. GDAL opens it
(EHdr driver, so QGIS does), numpy reads it with :func:`read_gridded`, Fortran with
``access='stream'``. This is the proposed gridded forcing input of rffm-wetspa#7.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..maps.grid import NODATA, Grid, Lattice

CHUNK_BYTES = 64 * 1024 * 1024  # grid values written per block of steps


@dataclass
class IdwOptions:
    power: float = 2.0
    radius: float | None = None  # map units; None: all stations
    max_stations: int | None = None  # nearest N stations within the radius
    grid: Path | None = None  # model grid; default <maps>/mask.asc
    file: str = ""  # output data file, e.g. P_idw.bsq


def weights(
    cells_xy: np.ndarray,
    stations_xy: np.ndarray,
    power: float = 2.0,
    radius: float | None = None,
    max_stations: int | None = None,
) -> tuple[np.ndarray, int]:
    """IDW weights (cells × stations, rows summing to 1) and the cells left to nearest.

    ``cells_xy`` is (ncells, 2), ``stations_xy`` (nstations, 2).
    """
    d = np.hypot(
        cells_xy[:, None, 0] - stations_xy[None, :, 0],
        cells_xy[:, None, 1] - stations_xy[None, :, 1],
    )
    use = np.ones_like(d, dtype=bool) if radius is None else d <= radius
    if max_stations is not None and max_stations < d.shape[1]:
        order = np.argsort(d, axis=1, kind="stable")[:, :max_stations]
        keep = np.zeros_like(use)
        np.put_along_axis(keep, order, True, axis=1)
        use &= keep
    with np.errstate(divide="ignore"):
        w = np.where(use, 1.0 / np.maximum(d, 1e-300) ** power, 0.0)
    nearest = np.argmin(d, axis=1)
    rows = np.arange(d.shape[0])
    on_station = d[rows, nearest] <= 0.0
    empty = ~use.any(axis=1)
    snap = on_station | empty
    w[snap] = 0.0
    w[rows[snap], nearest[snap]] = 1.0
    w /= w.sum(axis=1, keepdims=True)
    return w, int((empty & ~on_station).sum())


def cell_centres(lattice: Lattice, valid: np.ndarray) -> np.ndarray:
    """(x, y) of the valid cells, row by row from the north."""
    rows, cols = np.nonzero(valid)
    x = lattice.xll + (cols + 0.5) * lattice.cellsize
    y = lattice.yll + (lattice.nrows - rows - 0.5) * lattice.cellsize
    return np.column_stack([x, y])


def header_text(lattice: Lattice, nbands: int) -> str:
    cs = lattice.cellsize
    return (
        f"NROWS {lattice.nrows}\n"
        f"NCOLS {lattice.ncols}\n"
        f"NBANDS {nbands}\n"
        "NBITS 32\n"
        "PIXELTYPE FLOAT\n"
        "BYTEORDER I\n"
        "LAYOUT BSQ\n"
        f"ULXMAP {lattice.xll + cs / 2!r}\n"
        f"ULYMAP {lattice.yll + (lattice.nrows - 0.5) * cs!r}\n"
        f"XDIM {cs!r}\n"
        f"YDIM {cs!r}\n"
        f"NODATA {NODATA}\n"
    )


def write_gridded(
    path: Path, matrix: np.ndarray, w: np.ndarray, lattice: Lattice, valid: np.ndarray
) -> Path:
    """Write ``w @ matrix`` (stations × steps) as one band per step; returns the .hdr."""
    nsteps = matrix.shape[1]
    path.parent.mkdir(parents=True, exist_ok=True)
    per_step = lattice.nrows * lattice.ncols * 4 + w.shape[0] * 8
    chunk = max(1, CHUNK_BYTES // per_step)
    with open(path, "wb") as fh:
        for k0 in range(0, nsteps, chunk):
            values = (w @ matrix[:, k0 : k0 + chunk]).T  # steps × cells
            block = np.full((values.shape[0], *lattice.shape), NODATA, dtype="<f4")
            block[:, valid] = values
            fh.write(block.tobytes())
    hdr = path.with_suffix(".hdr")
    hdr.write_text(header_text(lattice, nsteps), encoding="ascii")
    return hdr


def read_gridded(path: str | Path) -> tuple[np.ndarray, Lattice]:
    """Bands (steps × rows × cols, NaN for NODATA) and lattice of a gridded forcing file."""
    path = Path(path)
    keys = {}
    for line in path.with_suffix(".hdr").read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 2:
            keys[parts[0].upper()] = parts[1]
    if keys.get("LAYOUT", "BIL").upper() != "BSQ" or keys.get("PIXELTYPE") != "FLOAT":
        raise ValueError(f"{path}: expected a float BSQ file")
    nrows, ncols, nbands = int(keys["NROWS"]), int(keys["NCOLS"]), int(keys["NBANDS"])
    cs = float(keys["XDIM"])
    dtype = "<f4" if keys.get("BYTEORDER", "I").upper() == "I" else ">f4"
    data = np.fromfile(path, dtype=dtype).astype(np.float64)
    if data.size != nrows * ncols * nbands:
        raise ValueError(f"{path}: {data.size} values for {nbands} bands of {nrows}x{ncols}")
    data = data.reshape(nbands, nrows, ncols)
    data[data == float(keys.get("NODATA", NODATA))] = np.nan
    xll = float(keys["ULXMAP"]) - cs / 2
    yll = float(keys["ULYMAP"]) - (nrows - 0.5) * cs
    return data, Lattice(ncols, nrows, xll, yll, cs)


def interpolate(
    opts: IdwOptions,
    grid: Grid,
    grid_path: Path,
    stations_xy: np.ndarray,
    columns: list[int],
    matrix: np.ndarray,
    out_dir: Path,
    how: str,
    years: float,
    thiessen: Grid | None = None,
) -> tuple[Path, dict[str, Any]]:
    """Write the IDW grids of ``matrix`` (stations × steps) and return the data file and report."""
    data = grid.as_float()
    valid = grid.valid
    if set(np.unique(data[valid]).tolist()) <= {0.0, 1.0}:  # a 0/1 mask: cells with 1
        valid = valid & (data == 1)
    if not valid.any():
        raise ValueError(f"{grid_path}: no valid cells")
    if not np.isfinite(stations_xy).all():
        raise ValueError("IDW needs x and y for every station of the station layer")
    xy = cell_centres(grid.lattice, valid)
    w, fallback = weights(xy, stations_xy, opts.power, opts.radius, opts.max_stations)
    path = out_dir / opts.file
    hdr = write_gridded(path, matrix, w, grid.lattice, valid)
    shares = w.mean(axis=0)  # share of each station in the areal mean
    areal = shares @ matrix
    info: dict[str, Any] = {
        "file": opts.file,
        "header": hdr.name,
        "format": "ESRI BSQ, float32 little-endian, one band per table row",
        "grid": str(grid_path),
        "cells": int(valid.sum()),
        "bands": int(matrix.shape[1]),
        "power": opts.power,
        "radius": opts.radius,
        "max_stations": opts.max_stations,
        "cells_nearest_fallback": fallback,
        "station_shares": {
            str(c): round(float(s), 4) for c, s in zip(columns, shares, strict=True)
        },
        "areal_mean": float(areal.mean()),
    }
    if how == "sum":
        info["areal_mean_per_year"] = float(areal.sum() / years)
    if thiessen is not None and thiessen.lattice.same_as(grid.lattice):
        t = thiessen.as_float()[valid]
        info["thiessen_shares"] = {str(c): round(float(np.mean(t == c)), 4) for c in columns}
    return path, info
