"""The GIS parts of the terrain step without a GIS: sinks, slope and Thiessen polygons.

They work on arrays, in Fortran when it is there (:mod:`.native`), else in Python. The
results are those of the QGIS tools that ``rffm-maps prepare`` calls: the filled DEM of
``native:fillsinkswangliu`` with minimum slope 0, the slope of ``gdal:slope`` and the
nearest station per cell centre.
"""

from __future__ import annotations

import heapq

import numpy as np

from . import native
from .d8 import DCOL, DROW
from .grid import Lattice


def fill_sinks(z: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """Raise every pit to the level at which it spills over the edge or into no data."""
    if native.available():
        return np.where(valid, native.fill(np.where(valid, z, 0.0), valid), np.nan)
    nrows, ncols = z.shape
    out = np.where(valid, z, np.nan)
    padded = np.pad(valid, 1)
    edge = np.zeros(z.shape, dtype=bool)
    for dr, dc in zip(DROW, DCOL, strict=True):
        edge |= ~padded[1 + dr : 1 + dr + nrows, 1 + dc : 1 + dc + ncols]
    seen = ~valid | edge
    heap = [(float(out[r, c]), int(r), int(c)) for r, c in np.argwhere(valid & edge)]
    heapq.heapify(heap)
    steps = [(int(a), int(b)) for a, b in zip(DROW, DCOL, strict=True)]
    while heap:
        level, r, c = heapq.heappop(heap)
        for dr, dc in steps:
            r2, c2 = r + dr, c + dc
            if not (0 <= r2 < nrows and 0 <= c2 < ncols) or seen[r2, c2]:
                continue
            seen[r2, c2] = True
            out[r2, c2] = max(out[r2, c2], level)
            heapq.heappush(heap, (float(out[r2, c2]), r2, c2))
    return out


def horn_slope(z: np.ndarray, valid: np.ndarray, cellsize: float) -> np.ndarray:
    """Slope in percent; a neighbour without a value counts as the cell itself."""
    if native.available():
        return native.slope(np.where(valid, z, 0.0), valid, cellsize)
    a = np.where(valid, z, np.nan).astype(np.float32)
    # One row outside the grid: the line through the two cells inside.
    a = np.vstack([2 * a[:1] - a[1:2], a, 2 * a[-1:] - a[-2:-1]])
    sides = 2 * a[:, :1] - a[:, 1:2], 2 * a[:, -1:] - a[:, -2:-1]
    slope = _horn(np.hstack([sides[0], a, sides[1]]), cellsize)
    # In the first and last row GDAL takes the cell itself for a column outside.
    for row, rows in ((0, slice(0, 3)), (-1, slice(-3, None))):
        slope[row] = _horn(np.pad(a[rows], ((0, 0), (1, 1)), mode="edge"), cellsize)[0]
    return np.where(valid, slope, np.nan)


def _horn(a: np.ndarray, cellsize: float) -> np.ndarray:
    """Percent rise of the inner cells of ``a`` in single precision, as GDAL."""
    centre = a[1:-1, 1:-1]

    def at(row: int, col: int) -> np.ndarray:
        window = a[1 + row : a.shape[0] - 1 + row, 1 + col : a.shape[1] - 1 + col]
        return np.where(np.isnan(window), centre, window)

    west, east, north, south = at(0, -1), at(0, 1), at(-1, 0), at(1, 0)
    nw, ne, sw, se = at(-1, -1), at(-1, 1), at(1, -1), at(1, 1)
    dx = ((nw + west + west + sw) - (ne + east + east + se)).astype(np.float64) / cellsize
    dy = ((sw + south + south + se) - (nw + north + north + ne)).astype(np.float64) / cellsize
    return (100.0 * np.sqrt(dx * dx + dy * dy) / 8.0).astype(np.float32).astype(np.float64)


def slope_percent(
    filled: np.ndarray, streams: np.ndarray, cellsize: float, min_slope: float
) -> np.ndarray:
    """Land slope with the slope of the stream cells alone laid over it, at least
    ``min_slope`` (as :func:`.terrain.slope_percent`)."""
    valid = ~np.isnan(filled)
    land = horn_slope(filled, valid, cellsize)
    channel = horn_slope(filled, valid & streams, cellsize)
    slope = np.where(streams & valid, channel, land)
    if min_slope > 0:
        slope = np.where(slope < min_slope, min_slope, slope)
    return np.where(valid, slope, np.nan)


def thiessen(
    points: list[tuple[float, float, int]], lattice: Lattice, mask: np.ndarray
) -> np.ndarray:
    """The value of the nearest station in every ``mask`` cell, 0 elsewhere."""
    if not points:
        raise ValueError("no station points")
    if native.available():
        x, y = np.array([p[0] for p in points]), np.array([p[1] for p in points])
        values = np.array([p[2] for p in points], dtype=np.int64)
        return np.where(mask, values[native.nearest(x, y, lattice, mask)], 0)
    from .terrain import nearest_station

    return np.where(mask, nearest_station(points, lattice), 0).astype(np.int64)
