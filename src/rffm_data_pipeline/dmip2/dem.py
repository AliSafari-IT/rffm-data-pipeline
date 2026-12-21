"""USGS 3DEP 1 arc-second DEM tiles (about 30 m) for the DMIP2 basins, from AWS.

The National Map stages its DEM tiles as public objects on AWS:
``https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/current/n36w095/
USGS_1_n36w095.tif`` covers 35-36° N, 95-94° W (the tile is named by its north-west
corner). The tiles are Cloud-Optimised GeoTIFF in NAD83 geographic coordinates; the map
preparation (GDAL/QGIS) mosaics and projects them, e.g.::

    gdalbuildvrt dem.vrt dem/USGS_1_*.tif
    gdalwarp -t_srs EPSG:26915 -tr 30 30 -r bilinear dem.vrt elevation.tif
"""

from __future__ import annotations

import json
import math
import urllib.error
import urllib.request
from pathlib import Path

TILE_URL = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/current"


def tile_names(lon_min: float, lat_min: float, lon_max: float, lat_max: float) -> list[str]:
    """3DEP 1" tile names (``n36w095``) covering a lon/lat box (western hemisphere)."""
    names = []
    for lat in range(math.floor(lat_min) + 1, math.ceil(lat_max) + 1):
        for lon in range(math.floor(lon_min), math.ceil(lon_max)):
            if lon >= 0:
                raise ValueError("only western longitudes are supported")
            names.append(f"n{lat:02d}w{-lon:03d}")
    return names


def tile_url(name: str) -> str:
    return f"{TILE_URL}/{name}/USGS_1_{name}.tif"


def download_tiles(
    folder: str | Path,
    bbox: tuple[float, float, float, float],
    force: bool = False,
    timeout: float = 300.0,
) -> dict:
    """Download the tiles covering ``bbox`` into ``folder``; write ``dem_tiles.json``."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    results = []
    for name in tile_names(*bbox):
        target = folder / f"USGS_1_{name}.tif"
        if target.exists() and not force:
            results.append({"tile": name, "result": "kept", "bytes": target.stat().st_size})
            continue
        try:
            req = urllib.request.Request(
                tile_url(name), headers={"User-Agent": "rffm-data-pipeline"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            target.write_bytes(data)
            results.append({"tile": name, "result": "downloaded", "bytes": len(data)})
        except urllib.error.HTTPError as exc:
            results.append({"tile": name, "result": f"HTTP {exc.code}"})
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            results.append({"tile": name, "result": f"failed: {exc}"})
    report = {"bbox": list(bbox), "source": TILE_URL, "tiles": results}
    (folder / "dem_tiles.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
