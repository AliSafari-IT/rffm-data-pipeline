"""A small synthetic basin for tests and CI (no real data needed).

A valley draining south, with two side valleys, a few pits to fill and a flat reach,
nodata corners, five land-use and three soil classes, and three stations; plus a month
of synthetic station series (hourly rain, daily PET, 3-hourly temperature, hourly
discharge, each in another layout and with gaps) for the forcing tables.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .grid import NODATA, Grid, Lattice, write_ascii

LATTICE = Lattice(ncols=60, nrows=80, xll=500000.0, yll=4500000.0, cellsize=30.0)

CONFIG = """\
# Synthetic basin for tests and CI: rffm-maps prepare examples/synthetic
[project]
name = "synthetic"
description = "Synthetic 60 x 80 basin, January 2001, for tests and CI"
model = "wetspa"
crs = "EPSG:32631"
dt_hours = 24

[inputs]
elevation = "data/elevation.asc"
landuse = "data/landuse.asc"
soil = "data/soil.asc"

[inputs.stations]
p = "stations/precip.geojson"
e = "stations/pet.geojson"

[terrain]
outlet = [500915.0, 4500015.0]   # south edge of the main valley; snapped to the stream
stream_threshold = 20
subcatchment_threshold = 150
min_slope = 0.01

[wetspa]
radius_frequency = "T2"
initial_moisture = { min_saturation = 0.2 }

# Forcing tables: rffm-maps forcing examples/synthetic
[forcing]                        # dt_hours from [project]
start = "2001-01-01"
end = "2001-01-31"

[forcing.precipitation]          # hourly totals, one row per value; a gap at station 1002
series = "series/precip_hourly.csv"
layout = "long"
missing_values = [-9999]

[forcing.pet]                    # daily, one column per station; a missing day at 1002
series = "series/pet_daily.csv"
layout = "wide"

[forcing.temperature]            # 3-hourly means, one file per station, stamped at the start
series = "series/temperature"
layout = "files"
stations = "stations/pet.geojson"
timestamp = "start"
min_coverage = 0.75

[[forcing.discharge]]            # hourly, at the outlet; two days missing
name = "outlet"
series = "series/discharge_hourly.csv"
layout = "wide"
station = "Q_outlet"
"""


def basin_arrays(seed: int = 7) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Elevation (float, NaN outside), land use and soil (int, NODATA outside)."""
    rng = np.random.default_rng(seed)
    nr, nc = LATTICE.shape
    r, c = np.mgrid[0:nr, 0:nc].astype(float)
    # Main valley along column 30, falling southward; side valleys from the north-east
    # and north-west.
    elev = 300.0 - 1.2 * r + 0.9 * np.abs(c - 30.0)
    elev -= 6.0 * np.exp(-(((c - 45.0) - 0.4 * (r - 20.0)) ** 2) / 8.0) * (r < 45)
    elev -= 6.0 * np.exp(-(((c - 14.0) + 0.3 * (r - 30.0)) ** 2) / 8.0) * (r < 55)
    elev += rng.normal(0.0, 0.3, elev.shape)
    # Pits that the fill must remove, and a flat reach in the main valley.
    for pr, pc in [(20, 30), (50, 31), (35, 45), (60, 15)]:
        elev[pr, pc] -= 4.0
    elev[40:44, 28:33] = elev[44, 30] + 0.0
    elev = np.round(elev, 2)
    # Nodata corners (outside the study area), keeping the outlet on the south edge.
    outside = ((r < 8) & (c < 10)) | ((r < 6) & (c > 52)) | ((r > 74) & (c < 6))
    elev[outside] = np.nan

    landuse = np.full((nr, nc), 10, dtype=np.int64)  # grassland
    landuse[r < 30] = 1  # forest uplands
    landuse[(r > 45) & (np.abs(c - 30) > 8)] = 12  # cropland
    landuse[(r > 62) & (c > 40)] = 13  # urban
    landuse[(np.abs(c - 30) <= 1) & (r > 66)] = 17  # water
    soil = np.full((nr, nc), 6, dtype=np.int64)  # loam
    soil[c < 20] = 3  # sandy loam
    soil[(r > 50) & (c >= 20)] = 9  # clay loam
    landuse[outside] = NODATA
    soil[outside] = NODATA
    return elev, landuse, soil


STATIONS = {
    "precip": [(500300.0, 4502100.0, 1), (501400.0, 4501500.0, 2), (500800.0, 4500400.0, 3)],
    "pet": [(500900.0, 4501800.0, 1), (500500.0, 4500300.0, 2)],
}


def write_basin(folder: str | Path, seed: int = 7) -> Path:
    """Write the synthetic project (grids, stations, maps.toml) into ``folder``."""
    folder = Path(folder)
    elev, landuse, soil = basin_arrays(seed)
    write_ascii(folder / "data" / "elevation.asc", Grid(elev, LATTICE))
    write_ascii(folder / "data" / "landuse.asc", Grid(landuse, LATTICE))
    write_ascii(folder / "data" / "soil.asc", Grid(soil, LATTICE))
    for name, pts in STATIONS.items():
        fc = {
            "type": "FeatureCollection",
            "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::32631"}},
            "features": [
                {
                    "type": "Feature",
                    "properties": {"ID": 1000 + n, "NR1": n},
                    "geometry": {"type": "Point", "coordinates": [x, y]},
                }
                for x, y, n in pts
            ],
        }
        path = folder / "stations" / f"{name}.geojson"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(fc, indent=1) + "\n")
    write_series(folder / "series", seed)
    (folder / "maps.toml").write_text(CONFIG)
    return folder


Q_SCALE = 0.03  # m³/s per unit of the recession level


def write_series(folder: Path, seed: int = 7) -> None:
    """A month (January 2001) of station series in four layouts, with gaps."""
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    hours = np.arange(
        np.datetime64("2001-01-01T01:00"), np.datetime64("2001-02-01T01:00"), np.timedelta64(1, "h")
    )
    n = hours.size

    # Rain: storms of a few hours, wetter in the north; hourly totals stamped at the end.
    storm = np.zeros(n)
    for start in rng.choice(n - 12, size=9, replace=False):
        storm[start : start + rng.integers(3, 12)] += rng.gamma(2.0, 0.8)
    lines = ["station,time,value"]
    for sid, factor in ((1001, 1.2), (1002, 1.0), (1003, 0.8)):
        rain = np.round(storm * factor * rng.uniform(0.7, 1.3, n), 1)
        if sid == 1002:
            rain[200:230] = -9999  # station down for 30 hours
        for t, v in zip(hours, rain, strict=True):
            lines.append(f"{sid},{str(t).replace('T', ' ')},{v:g}")
    (folder / "precip_hourly.csv").write_text("\n".join(lines) + "\n")

    # PET: daily totals, one column per station; day 10 missing at 1002.
    days = np.arange(np.datetime64("2001-01-01"), np.datetime64("2001-02-01"))
    base = 0.6 + 0.3 * np.sin(np.arange(days.size) / 5.0)
    lines = ["date,1001,1002"]
    for i, d in enumerate(days):
        a = base[i] + rng.normal(0, 0.05)
        b = "" if i == 9 else f"{base[i] * 1.1 + rng.normal(0, 0.05):.2f}"
        lines.append(f"{d},{a:.2f},{b}")
    (folder / "pet_daily.csv").write_text("\n".join(lines) + "\n")

    # Temperature: 3-hourly means stamped at the start of their interval.
    three = np.arange(np.datetime64("2001-01-01T00:00"), np.datetime64("2001-02-01T00:00"),
                      np.timedelta64(3, "h"))  # fmt: skip
    daily = 2.0 + 4.0 * np.sin(np.arange(three.size) * 2 * np.pi / 8 - 2.0)
    tdir = folder / "temperature"
    tdir.mkdir(exist_ok=True)
    for sid, offset in ((1001, 0.0), (1002, -1.5)):
        temp = daily + offset + rng.normal(0, 0.3, three.size)
        lines = ["time;temp_c"]
        for i, (t, v) in enumerate(zip(three, temp, strict=True)):
            if sid == 1002 and i in (40, 41):  # two readings of day 6 missing
                v = float("nan")
            lines.append(f"{str(t).replace('T', ' ')};{'' if np.isnan(v) else f'{v:.1f}'}")
        (tdir / f"{sid}.csv").write_text("\n".join(lines) + "\n")

    # Discharge: hourly at the outlet, recession with storm peaks; days 20-21 missing.
    # Scaled to the few km² of the basin: about a third of the rain runs off.
    q = np.empty(n)
    level = 0.8
    for i in range(n):
        level = 0.97 * level + 0.03 * 0.5 + 0.04 * storm[i]
        q[i] = level * Q_SCALE
    lines = ["time,Q_outlet"]
    for i, (t, v) in enumerate(zip(hours, q, strict=True)):
        missing = 19 * 24 <= i < 21 * 24
        lines.append(f"{str(t).replace('T', ' ')},{'NA' if missing else f'{v:.4f}'}")
    (folder / "discharge_hourly.csv").write_text("\n".join(lines) + "\n")
