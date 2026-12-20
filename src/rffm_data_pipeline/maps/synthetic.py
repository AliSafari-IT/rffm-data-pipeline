"""A small synthetic basin for tests and CI (no real data needed).

A valley draining south, with two side valleys, a few pits to fill and a flat reach,
nodata corners, five land-use and three soil classes, and three stations.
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
model = "wetspa"
crs = "EPSG:32631"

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
    (folder / "maps.toml").write_text(CONFIG)
    return folder
