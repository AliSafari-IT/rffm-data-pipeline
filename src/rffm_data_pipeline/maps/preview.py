"""Small pictures of maps for the website: a thinned grid of real values, not an image.

A map of a large basin has tens of millions of cells. The preview keeps one cell of every
block, so that its values are values of the map. On a map of streams it keeps the largest
value of the block, because a river is one cell wide and would break up otherwise.

``data`` holds unsigned 16-bit numbers (little-endian, row by row from the north, base64).
65535 is no data. For ``kind`` "values", number n is ``min + n * (max - min) / 65534``; for
"classes" and "directions" it is the value itself.
"""

from __future__ import annotations

import base64
from typing import Any

import numpy as np

from .grid import Grid

MAX_CELLS = 480
EMPTY = 65535


def preview(name: str, grid: Grid, kind: str = "values", lines: bool = False) -> dict[str, Any]:
    lat = grid.lattice
    block = max(1, -(-max(lat.shape) // MAX_CELLS))
    data = grid.as_float()
    small = _largest(data, block) if lines else _sampled(data, block)
    known = ~np.isnan(small)
    low = high = None
    if grid.valid.any():
        low, high = float(np.nanmin(data)), float(np.nanmax(data))
    if kind != "values" and (low is None or low < 0 or high >= EMPTY):
        kind = "values"  # does not fit as it is
    numbers = np.full(small.shape, EMPTY, dtype="<u2")
    if low is not None:
        if kind == "values":
            width = (high - low) or 1.0
            numbers[known] = np.rint((small[known] - low) / width * (EMPTY - 1))
        else:
            numbers[known] = np.rint(small[known])
    return {
        "name": name,
        "kind": kind,
        "min": low,
        "max": high,
        "cells": int(grid.valid.sum()),
        "ncols": lat.ncols,
        "nrows": lat.nrows,
        "cellsize": lat.cellsize,
        "xll": lat.xll,
        "yll": lat.yll,
        "block": block,
        "width": small.shape[1],
        "height": small.shape[0],
        "data": base64.b64encode(numbers.tobytes()).decode("ascii"),
    }


def _sampled(data: np.ndarray, block: int) -> np.ndarray:
    rows, cols = (np.minimum(np.arange(0, n, block) + block // 2, n - 1) for n in data.shape)
    return data[np.ix_(rows, cols)]


def _largest(data: np.ndarray, block: int) -> np.ndarray:
    if block == 1:
        return data
    nrows, ncols = (-(-n // block) for n in data.shape)
    full = np.full((nrows * block, ncols * block), -np.inf)
    full[: data.shape[0], : data.shape[1]] = np.where(np.isnan(data), -np.inf, data)
    out = full.reshape(nrows, block, ncols, block).max(axis=(1, 3))
    return np.where(np.isinf(out), np.nan, out)
