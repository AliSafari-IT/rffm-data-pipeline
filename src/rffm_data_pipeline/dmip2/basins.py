"""Basin boundaries of the DMIP2 gauges, and the HRAP cells that touch a basin.

The DMIP2 boundary files are gone (HTTP 404). The USGS Network-Linked Data Index
(NLDI) returns the drainage basin of any NWIS gauge as GeoJSON in lon/lat:
``https://api.water.usgs.gov/nldi/linked-data/nwissite/USGS-<site>/basin``
(refused from some cloud networks, like waterservices).

A boundary limits the precipitation and temperature series to the HRAP cells that
overlap the basin, instead of a whole rectangle.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

from .hrap import hrap_to_lonlat, window_of_bbox
from .usgs import GAUGES

NLDI_URL = "https://api.water.usgs.gov/nldi/linked-data/nwissite"

Ring = np.ndarray  # (n, 2) lon, lat


def read_boundary(path: str | Path) -> list[Ring]:
    """Outer rings of the (Multi)Polygons of a GeoJSON file, lon/lat."""
    data = json.loads(Path(path).read_text())
    geoms = []
    if data.get("type") == "FeatureCollection":
        geoms = [f["geometry"] for f in data["features"] if f.get("geometry")]
    elif data.get("type") == "Feature":
        geoms = [data["geometry"]]
    else:
        geoms = [data]
    rings: list[Ring] = []
    for g in geoms:
        if g["type"] == "Polygon":
            rings.append(np.asarray(g["coordinates"][0], dtype=float)[:, :2])
        elif g["type"] == "MultiPolygon":
            rings.extend(np.asarray(p[0], dtype=float)[:, :2] for p in g["coordinates"])
        else:
            raise ValueError(f"{path}: geometry {g['type']} is not a polygon")
    if not rings:
        raise ValueError(f"{path}: no polygon")
    return rings


def points_in_rings(lon: np.ndarray, lat: np.ndarray, rings: list[Ring]) -> np.ndarray:
    """True where a point lies inside any ring (even-odd rule)."""
    inside = np.zeros(lon.shape, dtype=bool)
    for ring in rings:
        x, y = ring[:, 0], ring[:, 1]
        xj, yj = np.roll(x, 1), np.roll(y, 1)
        hit = np.zeros(lon.shape, dtype=bool)
        for k in range(x.size):
            cond = (y[k] > lat) != (yj[k] > lat)
            with np.errstate(divide="ignore", invalid="ignore"):
                xc = (xj[k] - x[k]) * (lat - y[k]) / (yj[k] - y[k]) + x[k]
            hit ^= cond & (lon < xc)
        inside |= hit
    return inside


def bounds(rings: list[Ring]) -> tuple[float, float, float, float]:
    allp = np.vstack(rings)
    return (
        float(allp[:, 0].min()),
        float(allp[:, 1].min()),
        float(allp[:, 0].max()),
        float(allp[:, 1].max()),
    )


def window_of_boundary(rings: list[Ring]) -> tuple[int, int, int, int]:
    return window_of_bbox(*bounds(rings))


def cells_touching(
    window: tuple[int, int, int, int], rings: list[Ring], samples: int = 5
) -> np.ndarray:
    """Mask over the window's cells (south row first) of cells that overlap the rings.

    A cell counts when any of ``samples`` x ``samples`` points spread over it, corners
    included, lies inside, or when a boundary vertex lies in the cell.
    """
    x0, y0, x1, y1 = window
    nx, ny = x1 - x0 + 1, y1 - y0 + 1
    offs = np.linspace(0.0, 1.0, samples)
    gx = x0 + np.arange(nx)[None, :, None, None] + offs[None, None, None, :]
    gy = y0 + np.arange(ny)[:, None, None, None] + offs[None, None, :, None]
    gx, gy = np.broadcast_arrays(gx, gy)
    lon, lat = hrap_to_lonlat(gx, gy)
    hit = points_in_rings(lon, lat, rings).any(axis=(2, 3))
    from .hrap import lonlat_to_hrap

    for ring in rings:
        hx, hy = lonlat_to_hrap(ring[:, 0], ring[:, 1])
        cx, cy = np.floor(hx).astype(int) - x0, np.floor(hy).astype(int) - y0
        ok = (cx >= 0) & (cx < nx) & (cy >= 0) & (cy < ny)
        hit[cy[ok], cx[ok]] = True
    return hit.ravel()


def fetch_basin(gauge: str, folder: str | Path, timeout: float = 120.0) -> Path:
    """Download the NLDI basin of a DMIP2 gauge (or USGS site) to ``folder/<gauge>.geojson``."""
    site = GAUGES.get(gauge.lower(), gauge)
    url = f"{NLDI_URL}/USGS-{site}/basin"
    req = urllib.request.Request(url, headers={"User-Agent": "rffm-data-pipeline"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read()
    except urllib.error.HTTPError as exc:
        raise ValueError(f"{url}: HTTP {exc.code}") from None
    target = Path(folder) / f"{gauge.lower()}.geojson"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    read_boundary(target)  # check it parses
    return target
