"""DMIP2 hourly precipitation (xmrg grids) to station series for ``rffm-maps forcing``.

Every HRAP cell of a window becomes a "station" at the cell centre. The converter
writes

* ``precip_hrap.csv``: the ``wide`` layout, ``time`` (end of the hour, UTC) and one
  column per cell (mm per hour; empty where missing);
* ``stations_hrap.geojson``: the cell centres as points with ``ID`` (the column name,
  ``h<x>_<y>``), ``NR1`` (1..N, the station-table column), ``hrap_x``, ``hrap_y``,
  ``lon`` and ``lat``; coordinates in HRAP metres (default) or degrees;
* ``precip_hrap.json``: what was read and what is missing.

The station layer feeds the Thiessen map of ``rffm-maps prepare``: Thiessen polygons
of a regular grid of cell centres are the HRAP cells themselves (exactly so in HRAP
metres), so ``thiessen_p.asc`` assigns each model cell the HRAP cell it lies in.
"""

from __future__ import annotations

import json
import tarfile
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from .hrap import HRAP_PROJ4, hrap_to_lonlat, hrap_to_xy, window_of_bbox
from .xmrg import XmrgError, read_xmrg, xmrg_time

# Approximate lon/lat boxes around the DMIP2 Oklahoma basins, with a margin of a few
# HRAP cells. Check them against the DMIP2 basin boundaries before production use.
BASIN_BOXES: dict[str, tuple[float, float, float, float]] = {
    # Illinois River (talo2, wtto2, sloa4 and interior gauges), Baron Fork (eldo2),
    # Elk River (tifm7)
    "illinois": (-95.10, 35.60, -93.60, 37.10),
    # Blue River (bluo2, connr)
    "blue": (-96.95, 33.90, -96.10, 34.90),
}


@dataclass(frozen=True)
class _Source:
    time: datetime
    label: str
    archive: Path | None
    member: str | Path


def _members(path: Path) -> Iterator[_Source]:
    if path.is_dir():
        for item in sorted(path.iterdir()):
            yield from _members(item)
        return
    if tarfile.is_tarfile(path):
        with tarfile.open(path) as tar:
            for info in tar.getmembers():
                if info.isfile():
                    try:
                        t = xmrg_time(info.name)
                    except XmrgError:
                        continue
                    yield _Source(t, f"{path.name}:{info.name}", path, info.name)
        return
    try:
        t = xmrg_time(path.name)
    except XmrgError:
        return
    yield _Source(t, str(path), None, path)


def index_sources(paths: Iterable[str | Path]) -> dict[datetime, _Source]:
    """End-of-hour time → xmrg source, from folders, tar archives and files."""
    index: dict[datetime, _Source] = {}
    for p in paths:
        p = Path(p)
        if not p.exists():
            raise FileNotFoundError(f"{p}: no such file or folder")
        for src in _members(p):
            index.setdefault(src.time, src)  # first one wins
    return index


def _read(src: _Source, tars: dict[Path, tarfile.TarFile]):
    if src.archive is None:
        return read_xmrg(src.member)
    tar = tars.get(src.archive)
    if tar is None:
        tar = tars[src.archive] = tarfile.open(src.archive)
    fh = tar.extractfile(str(src.member))
    assert fh is not None
    return read_xmrg(str(src.member), fh.read())


def convert_precip(
    sources: Iterable[str | Path],
    output: str | Path,
    window: tuple[int, int, int, int],
    start: datetime | None = None,
    end: datetime | None = None,
    lonlat: bool = False,
) -> dict:
    """Write the precipitation of HRAP ``window`` ``(x0, y0, x1, y1)`` as station series.

    ``start`` and ``end`` (inclusive) bound the end-of-hour times; by default the
    period of the files found. Hours without a file are written as missing.
    """
    x0, y0, x1, y1 = window
    if x1 < x0 or y1 < y0:
        raise ValueError(f"empty HRAP window {window}")
    index = index_sources(sources)
    if not index:
        raise ValueError("no xmrg files found (names xmrgMMDDYYYYHHz)")
    start = start or min(index)
    end = end or max(index)
    if end < start:
        raise ValueError("end is before start")
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)

    hx, hy = np.meshgrid(np.arange(x0, x1 + 1), np.arange(y0, y1 + 1))
    hx, hy = hx.ravel(), hy.ravel()  # south row first, west to east
    names = [f"h{x}_{y}" for x, y in zip(hx, hy, strict=True)]

    hours = int((end - start) / timedelta(hours=1)) + 1
    missing_hours: list[str] = []
    bad_files: list[str] = []
    partial = 0
    total = np.zeros(hx.size)
    counted = np.zeros(hx.size, dtype=np.int64)
    tars: dict[Path, tarfile.TarFile] = {}
    csv_path = out / "precip_hrap.csv"
    try:
        with open(csv_path, "w", encoding="ascii", newline="\n") as fh:
            fh.write(",".join(["time", *names]) + "\n")
            empty = "," * (len(names) - 1)
            for k in range(hours):
                t = start + timedelta(hours=k)
                stamp = t.strftime("%Y-%m-%dT%H:00")
                src = index.get(t)
                if src is None:
                    missing_hours.append(stamp)
                    fh.write(f"{stamp},{empty}\n")
                    continue
                try:
                    grid = _read(src, tars)
                except (XmrgError, OSError, tarfile.TarError) as exc:
                    bad_files.append(f"{src.label}: {exc}")
                    missing_hours.append(stamp)
                    fh.write(f"{stamp},{empty}\n")
                    continue
                vals = grid.window(x0, y0, x1, y1).ravel()
                ok = ~np.isnan(vals)
                if not ok.all():
                    partial += 1
                total[ok] += vals[ok]
                counted += ok
                cells = ("" if np.isnan(v) else f"{v:.2f}".rstrip("0").rstrip(".") for v in vals)
                fh.write(stamp + "," + ",".join(cells) + "\n")
    finally:
        for tar in tars.values():
            tar.close()

    lon, lat = hrap_to_lonlat(hx + 0.5, hy + 0.5)
    if lonlat:
        px, py = lon, lat
    else:
        px, py = hrap_to_xy(hx + 0.5, hy + 0.5)
    features = [
        {
            "type": "Feature",
            "properties": {
                "ID": names[i],
                "NR1": i + 1,
                "hrap_x": int(hx[i]),
                "hrap_y": int(hy[i]),
                "lon": round(float(lon[i]), 6),
                "lat": round(float(lat[i]), 6),
            },
            "geometry": {"type": "Point", "coordinates": [float(px[i]), float(py[i])]},
        }
        for i in range(hx.size)
    ]
    layer = {"type": "FeatureCollection", "features": features}
    if not lonlat:
        layer["crs_proj4"] = HRAP_PROJ4
    (out / "stations_hrap.geojson").write_text(json.dumps(layer, indent=1) + "\n")

    report = {
        "window": {"x0": x0, "y0": y0, "x1": x1, "y1": y1, "cells": int(hx.size)},
        "start": start.strftime("%Y-%m-%dT%H:00"),
        "end": end.strftime("%Y-%m-%dT%H:00"),
        "hours": hours,
        "files_found": len(index),
        "hours_missing": len(missing_hours),
        "missing": missing_hours[:200],
        "hours_with_missing_cells": partial,
        "unreadable": bad_files[:200],
        "coordinates": "lon/lat degrees" if lonlat else "HRAP metres",
        "mean_total_mm": round(float(np.mean(total)), 2) if hx.size else 0.0,
        "outputs": ["precip_hrap.csv", "stations_hrap.geojson"],
    }
    (out / "precip_hrap.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def window_for(
    basin: str | None = None,
    bbox: tuple[float, float, float, float] | None = None,
    hrap: tuple[int, int, int, int] | None = None,
) -> tuple[int, int, int, int]:
    """HRAP window from a basin preset, a lon/lat box or HRAP cell numbers."""
    given = [v is not None for v in (basin, bbox, hrap)]
    if sum(given) != 1:
        raise ValueError("give exactly one of a basin, a lon/lat box or an HRAP window")
    if hrap is not None:
        return tuple(int(v) for v in hrap)  # type: ignore[return-value]
    if basin is not None:
        try:
            bbox = BASIN_BOXES[basin.lower()]
        except KeyError:
            raise ValueError(
                f"unknown basin {basin!r}; known: {', '.join(sorted(BASIN_BOXES))}"
            ) from None
    assert bbox is not None
    return window_of_bbox(*bbox)
