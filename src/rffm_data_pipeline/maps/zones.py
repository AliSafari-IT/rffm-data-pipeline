"""Values of a map per subbasin: sums, averages and extremes over the cells of each one.

Subbasins are numbered 1..n in ``labels``; other cells count for none. A cell without a value
(NaN) is left out of the average of its subbasin, and a subbasin without any value gives NaN.
"""

from __future__ import annotations

import numpy as np


def _cells(labels: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    inside = (labels > 0) & ~np.isnan(values)
    return labels[inside], values[inside]


def count(labels: np.ndarray, n: int) -> np.ndarray:
    return np.bincount(labels[labels > 0], minlength=n + 1)[1:]


def total(labels: np.ndarray, values: np.ndarray, n: int) -> np.ndarray:
    where, what = _cells(labels, values)
    return np.bincount(where, weights=what, minlength=n + 1)[1:]


def mean(labels: np.ndarray, values: np.ndarray, n: int) -> np.ndarray:
    where, what = _cells(labels, values)
    cells = np.bincount(where, minlength=n + 1)[1:]
    summed = np.bincount(where, weights=what, minlength=n + 1)[1:]
    return np.divide(summed, cells, out=np.full(n, np.nan), where=cells > 0)


def extremes(labels: np.ndarray, values: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """The smallest and the largest value of each subbasin."""
    where, what = _cells(labels, values)
    low, high = np.full(n + 1, np.inf), np.full(n + 1, -np.inf)
    np.minimum.at(low, where, what)
    np.maximum.at(high, where, what)
    low[np.isinf(low)] = np.nan
    high[np.isinf(high)] = np.nan
    return low[1:], high[1:]


def largest_cell(labels: np.ndarray, values: np.ndarray, n: int) -> np.ndarray:
    """Flat number of the cell with the largest value of each subbasin, -1 without one."""
    flat, height = labels.ravel(), values.ravel()
    cells = np.flatnonzero((flat > 0) & ~np.isnan(height))
    cells = cells[np.lexsort((-height[cells], flat[cells]))]
    found, first = np.unique(flat[cells], return_index=True)
    out = np.full(n + 1, -1, dtype=np.int64)
    out[found] = cells[first]
    return out[1:]


def shares(labels: np.ndarray, classes: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """The class numbers, and the share of the cells of each subbasin that has each class.

    ``classes`` holds whole numbers, NaN where there is none. Shares add up to 1 over the
    cells that have a class.
    """
    where, what = _cells(labels, classes)
    numbers, column = np.unique(what.astype(np.int64), return_inverse=True)
    width = max(numbers.size, 1)
    cells = np.bincount((where - 1) * width + column.ravel(), minlength=n * width)
    cells = cells.reshape(n, width)[:, : numbers.size].astype(float)
    whole = cells.sum(axis=1, keepdims=True)
    return numbers, np.divide(cells, whole, out=np.full(cells.shape, np.nan), where=whole > 0)
