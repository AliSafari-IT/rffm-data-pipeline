"""A share of a land cover that changes: how many cells, and which ones.

The cells get an order by a rule, and the first ones change. So 20 % of a class is a part of 40 %
of it, with the same rule, seed and subbasins. Everything is exact and repeatable: the count
comes from a fraction and not from a float, distances are whole numbers of cells, and cells that
the rule puts on the same place go by row and then column.
"""

from __future__ import annotations

import math
import random
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from typing import Any

import numpy as np

from .steps import StepError, Work

RULES = ("nearest", "flattest", "random")
#: What the percentage is of.
OF = ("class", "subbasins", "basin")
MAX_SEED = 2**31 - 1


def check_percent(value: Any) -> int | float:
    """A percentage as a person writes it, with at most six decimals."""
    fine = isinstance(value, int | float) and not isinstance(value, bool)
    try:
        exact = Decimal(str(value)) if fine else Decimal(0)
    except InvalidOperation:  # pragma: no cover - str of a number is a number
        exact = Decimal(0)
    if not exact.is_finite() or not 0 < exact <= 100 or exact != round(exact, 6):
        raise StepError("Percentage: give a number above 0 and up to 100, with at most 6 decimals")
    return int(exact) if exact == int(exact) else float(exact)


def check_seed(value: Any) -> int:
    whole = isinstance(value, int) and not isinstance(value, bool)
    if isinstance(value, float) and math.isfinite(value):
        whole = value == int(value)
    if not whole or not 0 <= value <= MAX_SEED:
        raise StepError(f"Seed: give a whole number from 0 to {MAX_SEED}")
    return int(value)


def choose(
    work: Work, recipe: dict[str, Any], before: np.ndarray, inside: np.ndarray, can: np.ndarray
) -> tuple[np.ndarray, dict[str, Any], list[str]]:
    """The cells that change out of those that ``can``, what was asked and reached, and notes."""
    eligible = int(can.sum())
    if not eligible:
        raise StepError("nothing changes: every chosen cell has the new land cover already")
    whole = {
        "class": eligible,
        "subbasins": int(inside.sum()),
        "basin": int((~np.isnan(before)).sum()),
    }[recipe["percent_of"]]
    exact = Fraction(str(recipe["percent"])) * whole / 100
    count = math.floor(exact + Fraction(1, 2))
    if count > eligible:
        # The last one with six decimals that is not rounded up to one cell more.
        millionths = math.ceil(Fraction(2 * eligible + 1, 2 * whole) * 100 * 10**6) - 1
        most = f"{Decimal(millionths).scaleb(-6).normalize():f}"
        raise StepError(
            f"Percentage: {recipe['percent']} % is {count:,} cells, but only {eligible:,} cells of "
            f"the chosen subbasins can change. The most is {most} %"
        )
    if not count:
        raise StepError(
            f"Percentage: {recipe['percent']} % of {whole:,} cells is less than half a cell"
        )
    rows, columns = np.nonzero(can)
    values = _values(work, recipe, before, can, count)
    order = np.lexsort((columns, rows, values))
    taken = order[:count]
    chosen = np.zeros_like(can)
    chosen[rows[taken], columns[taken]] = True

    last = values[order[count - 1]]
    same = values == last
    told = {
        "eligible_cells": eligible,
        "of_cells": whole,
        "asked_cells": round(float(exact), 6),
        "cells": count,
        "achieved_percent": round(100 * count / whole, 6),
        "equal_cells": int(same.sum()),
        "equal_taken": int(same[taken].sum()),
    }
    notes = []
    if told["equal_taken"] < told["equal_cells"]:
        notes.append(
            f"{recipe['name']}: {told['equal_cells']:,} cells are equal for the rule at its end, "
            f"and {told['equal_taken']:,} of them change: the northernmost first, then the "
            "westernmost"
        )
    return chosen, told, notes


def _values(
    work: Work, recipe: dict[str, Any], before: np.ndarray, can: np.ndarray, count: int
) -> np.ndarray:
    """What the rule sorts by, for the cells that can change, row by row."""
    if recipe["rule"] == "random":
        # The one generator whose numbers Python promises to keep the same for a seed.
        draw = random.Random(recipe["seed"])
        return np.array([draw.random() for _ in range(int(can.sum()))])
    if recipe["rule"] == "flattest":
        slope = work.kept("slope")[can]
        if np.isnan(slope).any():
            raise StepError("Rule: some cells that can change have no slope")
        return slope
    there = before == recipe["to"]
    if not there.any():
        raise StepError(
            "Rule: the basin has no cell with the new land cover now, so none is the nearest. "
            "Choose another rule"
        )
    return squared_distance(there, can, count)


def squared_distance(there: np.ndarray, where: np.ndarray, need: int | None = None) -> np.ndarray:
    """The square of the distance from each cell of ``where`` to the nearest cell of ``there``,
    from centre to centre and in cells. With ``need``, only the ``need`` smallest are certain: the
    others are larger than those, but can be too large."""
    nrows, ncols = there.shape
    far = nrows + ncols  # farther than any two cells
    need = int(where.sum()) if need is None else need
    kind = np.int32 if 2 * far * far < np.iinfo(np.int32).max else np.int64
    along = np.full(there.shape, far, dtype=kind)  # to the nearest one in the same column
    for rows in (range(nrows), range(nrows - 1, -1, -1)):
        left = np.full(ncols, far, dtype=kind)
        for row in rows:
            left = np.where(there[row], 0, np.minimum(left + 1, far))
            along[row] = np.minimum(along[row], left)
    square = along * along
    best = square.copy()
    for step in range(1, ncols):
        # The columns from here on are at least this far away, so what is nearer is certain.
        if step % 16 == 1 and (best[where] < step * step).sum() >= need:
            break
        for to, from_ in (
            (np.s_[:, step:], np.s_[:, :-step]),
            (np.s_[:, :-step], np.s_[:, step:]),
        ):
            np.minimum(best[to], square[from_] + kind(step * step), out=best[to])
    return best[where].astype(np.int64)
