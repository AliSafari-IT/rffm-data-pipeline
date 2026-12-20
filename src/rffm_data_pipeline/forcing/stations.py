"""Station layers: which station feeds which column of a WetSpa station table.

A station layer is the point layer the Thiessen grid was made from. Each station has an
id (``ID``, used to find its series) and a column number (``NR1``, the value of its
Thiessen cells and its column in the station table). Read without GDAL for GeoJSON,
Shapefile (points) and CSV (``id, column, x, y``); other formats go through OGR.
"""

from __future__ import annotations

import json
import struct
from dataclasses import dataclass
from pathlib import Path

from ..maps.tables import read_csv, read_dbf


class StationError(ValueError):
    """A station layer is unreadable or inconsistent."""


@dataclass(frozen=True)
class Station:
    id: str
    column: int
    x: float
    y: float
    latitude: float | None = None  # degrees, from the layer's latitude field


def station_id(value) -> str:
    """Station ids compare as text; 1001.0 (dBASE numbers) becomes "1001"."""
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    return str(value).strip()


def _pick(props: dict, name: str | None) -> object | None:
    if not name:
        return None
    lower = {str(k).lower(): v for k, v in props.items()}
    return lower.get(name.lower())


def _shapefile_points(path: Path) -> list[tuple[float, float]]:
    data = path.read_bytes()
    points = []
    pos = 100
    while pos + 8 <= len(data):
        length = struct.unpack(">i", data[pos + 4 : pos + 8])[0] * 2
        content = data[pos + 8 : pos + 8 + length]
        shape = struct.unpack("<i", content[:4])[0]
        if shape in (1, 11, 21):  # Point, PointZ, PointM
            points.append(struct.unpack("<2d", content[4:20]))
        elif shape == 0:
            points.append((float("nan"), float("nan")))
        else:
            raise StationError(f"{path}: shape type {shape} is not a point")
        pos += 8 + length
    return points


def _records(path: Path) -> list[tuple[dict, float, float]]:
    suffix = path.suffix.lower()
    if suffix in (".geojson", ".json"):
        fc = json.loads(path.read_text(encoding="utf-8"))
        out = []
        for feature in fc.get("features", []):
            geom = feature.get("geometry") or {}
            if geom.get("type") != "Point":
                raise StationError(f"{path}: station geometries must be points")
            x, y = geom["coordinates"][:2]
            out.append((feature.get("properties") or {}, float(x), float(y)))
        return out
    if suffix == ".shp":
        rows = read_dbf(path.with_suffix(".dbf"))
        points = _shapefile_points(path)
        if len(rows) != len(points):
            raise StationError(f"{path}: {len(points)} points but {len(rows)} attribute rows")
        return [(row, x, y) for row, (x, y) in zip(rows, points, strict=True)]
    if suffix == ".csv":
        out = []
        for row in read_csv(path):
            x, y = _pick(row, "x"), _pick(row, "y")
            out.append((row, float(x) if x not in (None, "") else float("nan"),
                        float(y) if y not in (None, "") else float("nan")))  # fmt: skip
        return out
    from ..maps.gdalio import _gdal

    _gdal()
    from osgeo import ogr

    ds = ogr.Open(str(path))
    if ds is None:
        raise StationError(f"cannot open station layer {path}")
    layer = ds.GetLayer(0)
    out = []
    for feature in layer:
        geom = feature.GetGeometryRef()
        pt = geom.Centroid() if geom.GetGeometryName() != "POINT" else geom
        out.append((feature.items(), pt.GetX(), pt.GetY()))
    return out


def read_stations(
    path: str | Path,
    id_field: str = "ID",
    column_field: str = "NR1",
    latitude_field: str | None = None,
) -> list[Station]:
    """Stations of a layer, sorted by column.

    Without a ``column_field`` the stations are numbered 1..N in file order (as the
    Thiessen grid does); without an ``id_field`` the column number is the id.
    """
    path = Path(path)
    if not path.exists():
        raise StationError(f"no station layer {path}")
    stations = []
    for n, (props, x, y) in enumerate(_records(path), start=1):
        col = _pick(props, column_field)
        column = int(float(col)) if col not in (None, "") else n
        sid = _pick(props, id_field)
        lat = _pick(props, latitude_field)
        if latitude_field and lat in (None, ""):
            raise StationError(f"{path}: no latitude ({latitude_field}) for station {sid}")
        stations.append(
            Station(
                station_id(sid if sid not in (None, "") else column),
                column,
                x,
                y,
                float(lat) if lat not in (None, "") else None,
            )
        )
    if not stations:
        raise StationError(f"{path}: no stations")
    columns = [s.column for s in stations]
    if len(set(columns)) != len(columns):
        raise StationError(f"{path}: column numbers ({column_field}) repeat: {columns}")
    if min(columns) < 1:
        raise StationError(f"{path}: column numbers ({column_field}) must start at 1")
    ids = [s.id for s in stations]
    if len(set(ids)) != len(ids):
        raise StationError(f"{path}: station ids ({id_field}) repeat: {ids}")
    return sorted(stations, key=lambda s: s.column)
