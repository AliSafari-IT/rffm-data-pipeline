"""Specific discharge and the water balance of each gauge's catchment.

Observed discharge Q (m³/s, step mean) becomes a depth over the gauge's catchment::

    Q [mm per step] = Q [m³/s] · dt [s] / A [m²] · 1000

The catchment's P and PET are the station columns weighted by their Thiessen cells in the
catchment (``thiessen_p.asc``, ``thiessen_e.asc``), or the plain mean of the columns
when there is no Thiessen grid or catchment grid. Per calendar year (by the start of a
step) and for the whole period, over the steps where Q is known: P, PET and Q in mm, the
runoff ratio Q/P and P − Q (the evaporation and storage change the balance leaves) against
PET.

Warnings (``[forcing.qc]``): Q above P in a year, and a runoff ratio outside
``runoff_ratio`` (default 0.05–0.9). Years where Q covers fewer than
``balance_min_coverage`` of the steps are reported but not checked.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..maps.grid import read_ascii

RUNOFF_RATIO = (0.05, 0.9)
MIN_COVERAGE = 0.8


class BalanceError(ValueError):
    """The catchment of a gauge cannot be found or measured."""


@dataclass
class Catchment:
    area_km2: float
    source: str  # what the area was taken from
    cells: np.ndarray | None = None  # boolean mask on the grid, if there is one
    lattice: Any = None


def catchment(
    area_km2: float | None,
    grid: Path | None,
    ids: list[int] | None,
) -> Catchment:
    """The catchment of a gauge: from a grid (cells that are valid and non-zero, or whose
    value is in ``ids``), or from ``area_km2`` alone. ``area_km2`` wins for the area."""
    cells = lattice = None
    source = "area_km2"
    if grid is not None:
        if not grid.exists():
            raise BalanceError(f"no catchment grid {grid}")
        g = read_ascii(grid)
        data = g.as_float()
        valid = np.isfinite(data)
        if ids:
            cells = valid & np.isin(data, [float(i) for i in ids])
        else:
            cells = valid & (data != 0)
        if not cells.any():
            which = f" with values {ids}" if ids else ""
            raise BalanceError(f"{grid.name} has no catchment cells{which}")
        lattice = g.lattice
        if area_km2 is None:
            area_km2 = float(cells.sum()) * g.lattice.cell_area / 1e6
            source = grid.name + (f" ({', '.join(map(str, ids))})" if ids else "")
    if area_km2 is None:
        raise BalanceError("no catchment area: set area_km2 or catchment")
    if not area_km2 > 0:
        raise BalanceError(f"catchment area must be > 0 km², got {area_km2}")
    return Catchment(float(area_km2), source, cells, lattice)


def q_to_mm(q: np.ndarray, area_km2: float, dt_hours: float) -> np.ndarray:
    """Step-mean discharge (m³/s) as depth over the catchment (mm per step)."""
    return np.asarray(q, dtype=float) * dt_hours * 3600.0 / (area_km2 * 1e6) * 1000.0


def column_weights(
    ncolumns: int, thiessen: Path | None, basin: Catchment
) -> tuple[np.ndarray, str]:
    """Weights of the station columns over the catchment, and how they were found."""
    if thiessen is not None and thiessen.exists() and basin.cells is not None:
        g = read_ascii(thiessen)
        if g.lattice.same_as(basin.lattice):
            data = g.as_float()[basin.cells]
            data = data[np.isfinite(data) & (data > 0)].astype(int)
            counts = np.bincount(data, minlength=ncolumns + 1)[1 : ncolumns + 1]
            if counts.sum():
                return counts / counts.sum(), f"Thiessen cells ({thiessen.name})"
    return np.full(ncolumns, 1.0 / ncolumns), "mean of the stations"


def water_balance(
    q: np.ndarray,
    starts: np.ndarray,
    dt_hours: float,
    basin: Catchment,
    p: np.ndarray,
    pet: np.ndarray | None = None,
    runoff_ratio: tuple[float, float] = RUNOFF_RATIO,
    min_coverage: float = MIN_COVERAGE,
) -> tuple[dict[str, Any], list[str]]:
    """Balance per year and for the whole period; ``p`` and ``pet`` are catchment means
    per step (mm), ``q`` the step-mean discharge (m³/s, NaN where missing)."""
    q_mm = q_to_mm(q, basin.area_km2, dt_hours)
    known = np.isfinite(q_mm)
    years = starts.astype("datetime64[Y]").astype(int) + 1970
    rows = []
    warnings: list[str] = []
    lo, hi = runoff_ratio

    def row(label: str, sel: np.ndarray) -> dict[str, Any]:
        n = int(sel.sum())
        k = sel & known
        coverage = float(k.sum() / n) if n else 0.0
        out: dict[str, Any] = {"period": label, "steps": n, "q_coverage": round(coverage, 4)}
        if not k.any():
            out.update(p_mm=None, pet_mm=None, q_mm=None, runoff_ratio=None, p_minus_q_mm=None)
            return out
        pm = float(p[k].sum())
        qm = float(q_mm[k].sum())
        out["p_mm"] = round(pm, 2)
        out["pet_mm"] = round(float(pet[k].sum()), 2) if pet is not None else None
        out["q_mm"] = round(qm, 2)
        out["runoff_ratio"] = round(qm / pm, 4) if pm > 0 else None
        out["p_minus_q_mm"] = round(pm - qm, 2)
        if pet is not None and out["pet_mm"]:
            out["et_over_pet"] = round((pm - qm) / out["pet_mm"], 4)
        return out

    for year in np.unique(years):
        r = row(str(year), years == year)
        rows.append(r)
        if r["q_coverage"] < min_coverage or r["q_mm"] is None:
            continue
        if r["q_mm"] > r["p_mm"]:
            warnings.append(
                f"water balance {year}: Q {r['q_mm']:.0f} mm > P {r['p_mm']:.0f} mm "
                f"(catchment {basin.area_km2:.4g} km² from {basin.source}): check the area, "
                "the units of Q or the precipitation"
            )
        elif r["runoff_ratio"] is not None and not lo <= r["runoff_ratio"] <= hi:
            warnings.append(
                f"water balance {year}: runoff ratio {r['runoff_ratio']:.2f} outside "
                f"{lo:g}–{hi:g} (Q {r['q_mm']:.0f} mm, P {r['p_mm']:.0f} mm)"
            )
    total = row("all", np.ones_like(known))
    info = {
        "area_km2": round(basin.area_km2, 4),
        "area_from": basin.source,
        "q_mm_per_step_per_m3s": dt_hours * 3600.0 / (basin.area_km2 * 1e6) * 1000.0,
        "runoff_ratio_range": [lo, hi],
        "min_coverage": min_coverage,
        "years": rows,
        "period": total,
    }
    return info, warnings


def markdown(balance: dict[str, Any]) -> list[str]:
    """The water-balance section of ``qc-report.md``."""
    if not balance:
        return []
    lines = ["## Water balance", ""]
    for name, b in balance.items():
        title = f"### {name}" + (f" ({b['gauge']})" if b.get("gauge") else "")
        if "skipped" in b:
            lines += [title, "", f"Not computed: {b['skipped']}", ""]
            continue
        lines += [
            title,
            "",
            f"Catchment {b['area_km2']:g} km² ({b['area_from']}); P from "
            f"{b['p_from']}"
            + (f", PET from {b['pet_from']}" if b.get("pet_from") else "")
            + ". Sums over the steps with Q.",
            "",
            "| Year | Q coverage | P mm | PET mm | Q mm | Q/P | P − Q mm | (P − Q)/PET |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for r in [*b["years"], b["period"]]:
            lines.append(
                f"| {r['period']} | {r['q_coverage']:.0%} | {_f(r['p_mm'])} "
                f"| {_f(r.get('pet_mm'))} | {_f(r['q_mm'])} | {_f(r['runoff_ratio'], 2)} "
                f"| {_f(r['p_minus_q_mm'])} | {_f(r.get('et_over_pet'), 2)} |"
            )
        lines.append("")
        if b.get("warnings"):
            lines += ["Warnings:", "", *[f"- {w}" for w in b["warnings"]], ""]
    return lines


def _f(v: float | None, decimals: int = 0) -> str:
    return "-" if v is None else f"{v:.{decimals}f}"
