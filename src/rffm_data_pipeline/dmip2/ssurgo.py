"""STATSGO and SSURGO, the general and the detailed USDA soil survey, as a WetSpa soil map.

``rffm-maps dmip2 ssurgo -o ssurgo --forcing ...`` downloads the map unit polygons of an
area and the sand and clay content of their soil horizons from USDA Soil Data Access
(``https://sdmdataaccess.sc.egov.usda.gov``, public, no key). ``rffm-maps dmip2 project
--soil ssurgo`` then gives each model cell the USDA texture class of its map unit:

1. sand and clay of each soil component, averaged over the horizons between 0 and
   ``depth`` cm (default 100, the root depth of forest in the WetSpa land-use table);
2. averaged over the components of the map unit, weighted by their share of it;
3. the USDA texture class (1-12, the WetSpa soil classes) of that mean.

``rffm-maps dmip2 statsgo`` does the same with the general soil map of the United States
(STATSGO2, 1:250 000). Its map units join soils that differ a lot, so a mean of sand and clay
would be a soil that none of them has. Each unit takes its **dominant texture class** instead:
the class with the largest thickness between 0 and ``depth`` cm times component share. The class
of a horizon is the one of the survey, or the USDA class of its sand and clay where that is
missing.

Map units without texture (water, rock, quarries, towns) take the class of the nearest cell
that has one. Rock fragments are not in the texture.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import time
import urllib.error
import urllib.request
from collections import defaultdict
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import NamedTuple

import numpy as np

from .soils import TEXTURE_NAMES

SDA_URL = "https://sdmdataaccess.sc.egov.usda.gov/Tabular/post.rest"
POLYGONS, HORIZONS, REPORT = "polygons.csv.gz", "horizons.csv", "ssurgo.json"
STATSGO_REPORT = "statsgo.json"
HORIZON_COLUMNS = ("mukey", "cokey", "comppct", "top_cm", "bottom_cm", "sand", "clay")
#: Polygon outlines are simplified by the service, degrees (about 20 m).
TOLERANCE = 0.0002
DEPTH_CM = 100.0


class Survey(NamedTuple):
    """One of the two soil surveys of Soil Data Access."""

    name: str
    table: str  # polygons
    tiles_per_degree: int  # small enough for the size limit of the service
    report: str  # file that marks a complete download


SURVEYS = {
    "ssurgo": Survey("SSURGO", "mupolygon", 10, REPORT),
    "statsgo": Survey("STATSGO", "gsmmupolygon", 2, STATSGO_REPORT),
}
#: Texture names of the survey, without a sand size in front ("fine sandy loam").
TEXTURE_CLASSES = {name: number for number, name in TEXTURE_NAMES.items() if number <= 12}

Query = Callable[[str], list[list[str | None]]]


class SsurgoError(ValueError):
    """The soil survey could not be downloaded or read."""


def query(sql: str, timeout: float = 120.0, attempts: int = 3) -> list[list[str | None]]:
    """Rows of a Soil Data Access query, every value as text or None."""
    body = json.dumps({"format": "JSON", "query": sql}).encode()
    headers = {"Content-Type": "application/json", "User-Agent": "rffm-data-pipeline"}
    for attempt in range(1, attempts + 1):
        try:
            req = urllib.request.Request(SDA_URL, body, headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read() or b"{}").get("Table", [])
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            if attempt == attempts:
                raise SsurgoError(f"Soil Data Access: {exc}") from exc
            time.sleep(2.0 * attempt)
    raise AssertionError("unreachable")


def tiles(
    bbox: tuple[float, float, float, float], n: int = SURVEYS["ssurgo"].tiles_per_degree
) -> list[tuple[float, float, float, float]]:
    """The tiles, ``n`` per degree, that cover a lon/lat box."""
    x0, y0 = (math.floor(round(v * n, 6)) for v in bbox[:2])
    x1, y1 = (math.ceil(round(v * n, 6)) for v in bbox[2:])
    if x0 >= x1 or y0 >= y1:
        raise SsurgoError(f"empty box {bbox}")
    return [(i / n, j / n, (i + 1) / n, (j + 1) / n) for i in range(x0, x1) for j in range(y0, y1)]


def _polygon_sql(tile: tuple[float, float, float, float], table: str) -> str:
    a, b, c, d = tile
    box = f"POLYGON(({a} {b},{c} {b},{c} {d},{a} {d},{a} {b}))"
    return (
        f"SELECT mupolygonkey, mukey, mupolygongeo.Reduce({TOLERANCE}).STAsText() "
        f"FROM {table} WHERE mupolygongeo.STIntersects("
        f"geometry::STGeomFromText('{box}', 4326)) = 1"
    )


def _horizon_sql(mukeys: Iterable[int]) -> str:
    keys = ",".join(f"'{int(k)}'" for k in mukeys)
    return (
        "SELECT c.mukey, c.cokey, c.comppct_r, h.hzdept_r, h.hzdepb_r, h.sandtotal_r, "
        "h.claytotal_r FROM component c JOIN chorizon h ON h.cokey = c.cokey "
        f"WHERE c.mukey IN ({keys}) ORDER BY c.mukey, c.cokey, h.hzdept_r"
    )


def _texture_sql(mukeys: Iterable[int]) -> str:
    """As :func:`_horizon_sql`, with the texture class of the survey."""
    keys = ",".join(f"'{int(k)}'" for k in mukeys)
    return (
        "SELECT c.mukey, c.cokey, c.comppct_r, h.hzdept_r, h.hzdepb_r, h.sandtotal_r, "
        "h.claytotal_r, t.texcl FROM component c JOIN chorizon h ON h.cokey = c.cokey "
        "LEFT JOIN chtexturegrp g ON g.chkey = h.chkey AND g.rvindicator = 'Yes' "
        "LEFT JOIN chtexture t ON t.chtgkey = g.chtgkey "
        f"WHERE c.mukey IN ({keys}) ORDER BY c.mukey, c.cokey, h.hzdept_r"
    )


def download(
    folder: str | Path,
    bbox: tuple[float, float, float, float],
    force: bool = False,
    workers: int = 4,
    run: Query = query,
    survey: str = "ssurgo",
) -> dict:
    """Polygons and horizons of a soil survey (``SURVEYS``) over ``bbox`` into ``folder``."""
    folder = Path(folder)
    kind = SURVEYS[survey]
    dominant = survey == "statsgo"
    for other in SURVEYS.values():
        if other is not kind and (folder / other.report).exists():
            raise SsurgoError(f"{folder} holds {other.name}; give {kind.name} its own folder")
    if (folder / kind.report).exists() and not force:
        old = json.loads((folder / kind.report).read_text())
        if tuple(old["bbox"]) == tuple(bbox):
            return {**old, "result": "kept"}
        raise SsurgoError(f"{folder} holds another area (use --force to replace it)")
    folder.mkdir(parents=True, exist_ok=True)
    (folder / kind.report).unlink(missing_ok=True)  # written last: marks a complete download

    # polygons on a tile border come twice, but STATSGO has other polygons under one key
    polygons: dict[tuple[str, str], tuple[int, str]] = {}
    with ThreadPoolExecutor(workers) as pool:
        for rows in pool.map(
            lambda t: run(_polygon_sql(t, kind.table)), tiles(bbox, kind.tiles_per_degree)
        ):
            polygons.update({(key, wkt): (int(mukey), wkt) for key, mukey, wkt in rows if wkt})
    if not polygons:
        raise SsurgoError(f"no soil survey polygons in {bbox}")
    mukeys = sorted({m for m, _ in polygons.values()})
    horizons = []
    for i in range(0, len(mukeys), 300):
        sql = _texture_sql if dominant else _horizon_sql
        horizons += run(sql(mukeys[i : i + 300]))

    with gzip.open(folder / POLYGONS, "wt", newline="", encoding="utf-8") as fh:
        out = csv.writer(fh)
        out.writerow(("mukey", "wkt"))
        out.writerows(polygons.values())
    with open(folder / HORIZONS, "w", newline="", encoding="utf-8") as fh:
        out = csv.writer(fh)
        out.writerow((*HORIZON_COLUMNS, "texture") if dominant else HORIZON_COLUMNS)
        out.writerows(horizons)
    report = {
        "source": f"USDA NRCS {kind.name}, Soil Data Access",
        "url": SDA_URL,
        "bbox": list(bbox),
        "polygons": len(polygons),
        "map_units": len(mukeys),
        "horizons": len(horizons),
    }
    (folder / kind.report).write_text(json.dumps(report, indent=2) + "\n")
    return {**report, "result": "downloaded"}


def usda_texture(sand: float, clay: float) -> int:
    """USDA texture class, numbered as the WetSpa soil table, from sand and clay in %."""
    silt = 100.0 - sand - clay
    if silt + 1.5 * clay < 15:
        return 1  # sand
    if silt + 2 * clay < 30:
        return 2  # loamy sand
    if (7 <= clay < 20 and sand > 52) or (clay < 7 and silt < 50):
        return 3  # sandy loam
    if clay >= 40:
        if silt >= 40:
            return 11  # silty clay
        return 12 if sand <= 45 else 10  # clay, sandy clay
    if clay >= 35 and sand > 45:
        return 10  # sandy clay
    if clay >= 27 and sand <= 45:
        return 8 if sand <= 20 else 9  # silty clay loam, clay loam
    if clay >= 20 and silt < 28 and sand > 45:
        return 7  # sandy clay loam
    if silt >= 80 and clay < 12:
        return 5  # silt
    return 4 if silt >= 50 else 6  # silt loam, loam


def map_unit_classes(horizons: str | Path, depth: float = DEPTH_CM) -> dict[int, int]:
    """Texture class of each map unit, over 0 to ``depth`` cm; units without texture left out."""
    if depth <= 0:
        raise SsurgoError(f"the soil depth must be positive, not {depth}")
    components: dict[tuple[int, str, float], list[tuple[float, float, float]]] = defaultdict(list)
    with open(horizons, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if not all(r[k] for k in HORIZON_COLUMNS):
                continue
            thickness = min(float(r["bottom_cm"]), depth) - float(r["top_cm"])
            if thickness > 0 and float(r["comppct"]) > 0:
                components[int(r["mukey"]), r["cokey"], float(r["comppct"])].append(
                    (thickness, float(r["sand"]), float(r["clay"]))
                )
    units: dict[int, list[tuple[float, float, float]]] = defaultdict(list)
    for (mukey, _, share), layers in components.items():
        units[mukey].append((share, *_mean(layers)))
    return {mukey: usda_texture(*_mean(parts)) for mukey, parts in units.items()}


def texture_class(name: str | None, sand: str | None, clay: str | None) -> int | None:
    """Class of a horizon from the survey's texture name, else from its sand and clay."""
    text = (name or "").strip().lower()
    for prefix in ("very fine ", "coarse ", "fine "):
        text = text.removeprefix(prefix)
    if text in TEXTURE_CLASSES:
        return TEXTURE_CLASSES[text]
    return usda_texture(float(sand), float(clay)) if sand and clay else None


def dominant_classes(horizons: str | Path, depth: float = DEPTH_CM) -> dict[int, int]:
    """Texture class with the most thickness times component share in each map unit, over 0 to
    ``depth`` cm; units without texture left out. Of equal classes, the lowest number."""
    if depth <= 0:
        raise SsurgoError(f"the soil depth must be positive, not {depth}")
    weights: dict[int, dict[int, float]] = defaultdict(lambda: defaultdict(float))
    with open(horizons, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if not all(r[k] for k in ("comppct", "top_cm", "bottom_cm")):
                continue
            thickness = min(float(r["bottom_cm"]), depth) - float(r["top_cm"])
            soil = texture_class(r["texture"], r["sand"], r["clay"])
            if soil and thickness > 0 and float(r["comppct"]) > 0:
                weights[int(r["mukey"])][soil] += thickness * float(r["comppct"])
    return {mukey: min(w, key=lambda c: (-w[c], c)) for mukey, w in weights.items()}


def survey_of(folder: str | Path) -> str:
    """Which survey a complete download in ``folder`` holds."""
    for key, kind in SURVEYS.items():
        if (Path(folder) / kind.report).exists():
            return key
    raise SsurgoError(f"{folder}: no complete download (rffm-maps dmip2 statsgo or ssurgo)")


def _mean(parts: list[tuple[float, float, float]]) -> tuple[float, float]:
    total = sum(w for w, _, _ in parts)
    return sum(w * s for w, s, _ in parts) / total, sum(w * c for w, _, c in parts) / total


def fill_nearest(classes: np.ndarray) -> np.ndarray:
    """Cells of value 0 with the value of the nearest other cell."""
    known = classes > 0
    if not known.any():
        raise SsurgoError("no cell of the model grid has a soil texture")
    out = classes.copy()
    for i, j in zip(*np.nonzero(~known), strict=True):
        r = 1
        while True:
            top, left = max(0, i - r), max(0, j - r)
            rows, cols = np.nonzero(known[top : i + r + 1, left : j + r + 1])
            if rows.size:
                d2 = (rows + top - i) ** 2 + (cols + left - j) ** 2
                k = int(np.argmin(d2))
                # a corner of the square can be farther than a cell just outside it
                if d2[k] <= r * r:
                    out[i, j] = classes[rows[k] + top, cols[k] + left]
                    break
                r = math.isqrt(int(d2[k]) - 1) + 1
            else:
                r *= 2
    return out


def soil_classes(
    folder: str | Path,
    crs: str,
    geotransform: tuple[float, ...],
    ncols: int,
    nrows: int,
    depth: float = DEPTH_CM,
) -> tuple[np.ndarray, dict]:
    """WetSpa soil classes on a model grid from a folder of :func:`download`, and a report."""
    from osgeo import gdal, ogr, osr

    folder = Path(folder)
    dominant = survey_of(folder) == "statsgo"
    classes = (dominant_classes if dominant else map_unit_classes)(folder / HORIZONS, depth)
    source, target = osr.SpatialReference(), osr.SpatialReference()
    source.ImportFromEPSG(4326)
    target.SetFromUserInput(crs)
    for ref in (source, target):
        ref.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(source, target)

    # 0 outside the survey, 100 a map unit without texture
    vector = ogr.GetDriverByName("MEM" if gdal.VersionInfo() >= "3110000" else "Memory")
    data = vector.CreateDataSource("ssurgo")
    layer = data.CreateLayer("polygons", target, ogr.wkbUnknown)
    layer.CreateField(ogr.FieldDefn("soil", ogr.OFTInteger))
    csv.field_size_limit(2**31 - 1)
    with gzip.open(folder / POLYGONS, "rt", newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            shape = ogr.CreateGeometryFromWkt(row["wkt"])
            # simplifying can leave a line of a narrow polygon; it has no area
            shape = ogr.ForceToMultiPolygon(shape) if shape is not None else None
            if shape is None or shape.IsEmpty() or shape.GetArea() == 0:
                continue
            shape.Transform(transform)
            feature = ogr.Feature(layer.GetLayerDefn())
            feature["soil"] = classes.get(int(row["mukey"]), 100)
            feature.SetGeometry(shape)
            layer.CreateFeature(feature)
    raster = gdal.GetDriverByName("MEM").Create("", ncols, nrows, 1, gdal.GDT_Int32)
    raster.SetGeoTransform(geotransform)
    raster.SetProjection(target.ExportToWkt())
    gdal.RasterizeLayer(raster, [1], layer, options=["ATTRIBUTE=soil"])
    burned = raster.GetRasterBand(1).ReadAsArray()

    outside = int(np.sum(burned == 0))
    if outside > 0.05 * burned.size:
        raise SsurgoError(f"{folder} does not cover {outside} of {burned.size} cells of the grid")
    known = np.where(burned == 100, 0, burned)
    report = {
        "depth_cm": depth,
        "texture": "dominant class" if dominant else "mean sand and clay",
        "cells_without_texture": int(np.sum(burned == 100)),
        "cells_outside_survey": outside,
    }
    return fill_nearest(known), report
