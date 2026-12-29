"""A map-preparation project for one DMIP2 basin, from the public data.

``rffm-maps dmip2 project eldo2 -o projects/eldo2`` puts together everything
``rffm-maps prepare``, ``forcing``, ``status`` and ``package`` need for one parent basin:

* ``data/elevation.asc``: the 3DEP 1" DEM (``rffm-maps dmip2 dem``) averaged onto a
  square grid in NAD83 / UTM (``--cell``, default 100 m) over the basin's HRAP cells;
* ``data/landuse.asc``: ESA WorldCover 2021 (10 m, ``rffm-maps dmip2 landcover``), the most
  common class per model cell, as IGBP classes of the WetSpa land-use table;
* ``data/soil.asc``: the texture of the soil map unit over 0 to 100 cm when ``soil`` is a
  folder of ``rffm-maps dmip2 statsgo`` (recommended) or ``ssurgo``, or the DMIP2 STATSGO
  texture grid (``stxt``) as WetSpa soil classes, the class of the HRAP cell each model cell
  lies in;
* ``stations/hrap_cells.geojson``: the HRAP cells of ``rffm-maps dmip2 aorc``, with their
  CRS, so ``prepare`` projects them; ``stations/gauges.geojson``: the interior gauges;
* ``series/``: the AORC precipitation and temperature and the USGS discharge;
* ``maps.toml``: outlet, interior gauges (link breaks, discharge tables with their area,
  package gauges), PET and the forcing window of the series.

PET is by default the free water surface (FWS) evaporation climatology of DMIP2, the
potential evaporation the published WetSpa parameters were calibrated with; ``pet="oudin"``
computes it from the AORC temperature instead.

GDAL is needed (the QGIS image). Gauge locations are the NWIS site coordinates (USGS
NLDI, December 2026); areas are those of the DMIP2 instructions.
"""

from __future__ import annotations

import json
import math
import shutil
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

from ..maps.translate import load_translation
from .hrap import HRAP_PROJ4

#: NWIS site coordinates, lon/lat NAD83 (USGS NLDI ``linked-data/nwissite``, 2026-12).
GAUGE_LONLAT: dict[str, tuple[float, float]] = {
    "talo2": (-94.921703, 35.925547),  # Illinois River near Tahlequah, OK
    "sloa4": (-94.533333, 36.108611),  # Illinois River south of Siloam Springs, AR
    "eldo2": (-94.837247, 35.921622),  # Baron Fork at Eldon, OK
    "tifm7": (-94.586889, 36.631461),  # Elk River near Tiff City, MO
    "bluo2": (-96.241099, 33.997041),  # Blue River near Blue, OK
    "wtto2": (-94.572164, 36.130082),  # Illinois River near Watts, OK
    "savoy": (-94.344444, 36.103056),  # Illinois River at Savoy, AR
    "knso2": (-94.706891, 36.186472),  # Flint Creek near Kansas, OK
    "peach": (-94.696337, 35.954808),  # Peacheater Creek at Christie, OK
    "dutch": (-94.486389, 35.880000),  # Baron Fork at Dutch Mills, AR
    "caves": (-94.227984, 36.281466),  # Osage Creek near Cave Springs, AR
    "elmsp": (-94.288333, 36.221944),  # Osage Creek near Elm Springs, AR
    "sprin": (-94.433611, 36.256111),  # Flint Creek at Springtown, AR
    "wsilo": (-94.605221, 36.201748),  # Sager Creek near West Siloam Springs, OK
    "powel": (-94.182222, 36.615861),  # Big Sugar Creek near Powell, MO
    "lanag": (-94.449639, 36.599278),  # Indian Creek near Lanagan, MO
    "connr": (-96.600558, 34.383426),  # Blue River near Connerville, OK
}

#: Drainage areas, km² (DMIP2 modelling instructions; docs/data-inventory.md).
GAUGE_AREA_KM2: dict[str, float] = {
    "talo2": 2484, "sloa4": 1489, "eldo2": 795, "tifm7": 2258, "bluo2": 1233,
    "wtto2": 1645, "savoy": 433, "knso2": 285, "peach": 65, "dutch": 105, "caves": 90,
    "elmsp": 337, "sprin": 37, "wsilo": 49, "powel": 365, "lanag": 619, "connr": 420,
}  # fmt: skip

#: Interior gauges of each parent basin.
INTERIOR: dict[str, list[str]] = {
    "talo2": ["wtto2", "sloa4", "savoy", "elmsp", "caves", "knso2", "sprin", "wsilo"],
    "sloa4": ["savoy", "elmsp", "caves"],
    "wtto2": ["sloa4", "savoy", "elmsp", "caves"],
    "eldo2": ["dutch", "peach"],
    "tifm7": ["powel", "lanag"],
    "bluo2": ["connr"],
}

#: ESA WorldCover classes → IGBP classes, the ready table ``worldcover`` (rffm_data_pipeline/
#: maps/translations). Tree cover is taken as deciduous broadleaf forest, the oak-hickory
#: forest of the Ozarks (Illinois, Baron Fork, Elk); edit data/landuse.asc for other forests.
WORLDCOVER_TO_IGBP: dict[int, int] = load_translation("worldcover", Path()).numbers

#: Mean monthly free water surface evaporation, mm/day, January to December: the PE data of
#: DMIP2 (https://www.weather.gov/owp/oh_hrl_dmip_2_evap, read 2026-12-22). DMIP2 gives no
#: values for sloa4; those of the Illinois River near Watts (wtto2) are used.
FWS_MM_DAY: dict[str, tuple[float, ...]] = {
    "tifm7": (0.86, 1.38, 2.24, 3.32, 4.29, 4.90, 4.97, 4.48, 3.57, 2.49, 1.52, 0.93),
    "wtto2": (0.81, 1.34, 2.19, 3.28, 4.25, 4.85, 4.91, 4.41, 3.51, 2.42, 1.46, 0.87),
    "sloa4": (0.81, 1.34, 2.19, 3.28, 4.25, 4.85, 4.91, 4.41, 3.51, 2.42, 1.46, 0.87),
    "talo2": (0.84, 1.36, 2.23, 3.34, 4.32, 4.92, 5.00, 4.49, 3.58, 2.48, 1.49, 0.90),
    "eldo2": (0.87, 1.40, 2.28, 3.38, 4.38, 5.00, 5.07, 4.57, 3.63, 2.53, 1.53, 0.92),
    "bluo2": (1.68, 2.18, 2.98, 4.03, 4.98, 5.58, 5.67, 5.22, 4.36, 3.31, 2.36, 1.76),
}
PET_SOURCES = ("fws", "oudin")

WORLDCOVER_URL = "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map"


class ProjectError(ValueError):
    """The inputs do not make a project."""


def utm_epsg(lon: float) -> str:
    """NAD83 / UTM zone of a longitude in the conterminous US (zones 10-19)."""
    zone = int(math.floor((lon + 180.0) / 6.0)) + 1
    if not 10 <= zone <= 19:
        raise ProjectError(f"longitude {lon} is outside the NAD83 UTM zones 10-19")
    return f"EPSG:{26900 + zone}"


def worldcover_tiles(lon_min: float, lat_min: float, lon_max: float, lat_max: float):
    """WorldCover 3° tile names (``N33W096``, named by the south-west corner)."""
    names = []
    for lat in range(int(math.floor(lat_min / 3) * 3), int(math.ceil(lat_max / 3) * 3), 3):
        for lon in range(int(math.floor(lon_min / 3) * 3), int(math.ceil(lon_max / 3) * 3), 3):
            ns = f"N{lat:02d}" if lat >= 0 else f"S{-lat:02d}"
            ew = f"E{lon:03d}" if lon >= 0 else f"W{-lon:03d}"
            names.append(ns + ew)
    return names


def download_worldcover(
    folder: str | Path,
    bbox: tuple[float, float, float, float],
    force: bool = False,
    timeout: float = 600.0,
) -> dict:
    """Download the WorldCover 2021 tiles covering ``bbox``; write ``landcover_tiles.json``."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    results = []
    for name in worldcover_tiles(*bbox):
        target = folder / f"ESA_WorldCover_10m_2021_v200_{name}_Map.tif"
        if target.exists() and not force:
            results.append({"tile": name, "result": "kept", "bytes": target.stat().st_size})
            continue
        try:
            req = urllib.request.Request(
                f"{WORLDCOVER_URL}/{target.name}", headers={"User-Agent": "rffm-data-pipeline"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            target.write_bytes(data)
            results.append({"tile": name, "result": "downloaded", "bytes": len(data)})
        except urllib.error.HTTPError as exc:
            results.append({"tile": name, "result": f"HTTP {exc.code}"})
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            results.append({"tile": name, "result": f"failed: {exc}"})
    report = {"bbox": list(bbox), "source": WORLDCOVER_URL, "tiles": results}
    (folder / "landcover_tiles.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def forcing_bbox(forcing_dir: str | Path, margin: float = 0.06) -> tuple[float, ...]:
    """lon/lat box of the HRAP cells of ``rffm-maps dmip2 aorc``, plus ``margin`` degrees."""
    cells = json.loads(_find(Path(forcing_dir), ["stations_hrap.geojson"]).read_text())
    lon = [f["properties"]["lon"] for f in cells["features"]]
    lat = [f["properties"]["lat"] for f in cells["features"]]
    return (min(lon) - margin, min(lat) - margin, max(lon) + margin, max(lat) + margin)


def _find(folder: Path, names: list[str]) -> Path:
    for name in names:
        for candidate in (folder / name, folder / f"{name}.gz"):
            if candidate.exists():
                return candidate
    raise ProjectError(f"{folder}: none of {', '.join(names)}")


def _transformer(dst: str):
    from osgeo import osr

    src, out = osr.SpatialReference(), osr.SpatialReference()
    src.ImportFromEPSG(4326)
    out.SetFromUserInput(dst)
    for ref in (src, out):
        ref.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    ct = osr.CoordinateTransformation(src, out)
    return lambda lon, lat: tuple(ct.TransformPoint(float(lon), float(lat))[:2])


def build_project(
    gauge: str,
    output: str | Path,
    forcing_dir: str | Path,
    discharge: str | Path,
    dem_dir: str | Path,
    landcover_dir: str | Path,
    soil: str | Path,
    cell: float = 100.0,
    crs: str | None = None,
    start: str | None = None,
    end: str | None = None,
    margin_cells: int = 1,
    force: bool = False,
    pet: str = "fws",
    soil_depth: float | None = None,
) -> dict:
    """Write the project folder of a DMIP2 parent basin; see the module docstring."""
    from ..maps.elevation import warp_elevation, write_asc
    from ..maps.gdalio import _gdal
    from .soils import TEXTURE_NAMES, convert_soil
    from .ssurgo import DEPTH_CM, SURVEYS, soil_classes, survey_of

    gdal, _ = _gdal()
    gauge = gauge.lower()
    if gauge not in GAUGE_LONLAT:
        raise ProjectError(f"unknown DMIP2 gauge {gauge!r}: one of {', '.join(GAUGE_LONLAT)}")
    if pet not in PET_SOURCES:
        raise ProjectError(f"pet must be one of {', '.join(PET_SOURCES)}, not {pet!r}")
    if pet == "fws" and gauge not in FWS_MM_DAY:
        raise ProjectError(f"DMIP2 has no evaporation climatology for {gauge}: use --pet oudin")
    survey = Path(soil).is_dir()
    if soil_depth is not None and not survey:
        raise ProjectError("a soil depth needs a folder of rffm-maps dmip2 statsgo or ssurgo")
    out = Path(output)
    if out.exists() and any(out.iterdir()) and not force:
        raise ProjectError(f"{out} is not empty (use --force to replace its files)")
    forcing_dir, dem_dir, landcover_dir = Path(forcing_dir), Path(dem_dir), Path(landcover_dir)
    for sub in ("data", "stations", "series"):
        (out / sub).mkdir(parents=True, exist_ok=True)

    # HRAP cells of the basin (rffm-maps dmip2 aorc --boundary): extent and forcing window
    aorc = json.loads(_find(forcing_dir, ["aorc.json"]).read_text())
    cells = json.loads(_find(forcing_dir, ["stations_hrap.geojson"]).read_text())
    lon = np.array([f["properties"]["lon"] for f in cells["features"]])
    lat = np.array([f["properties"]["lat"] for f in cells["features"]])
    half = 0.03 * (1 + margin_cells)  # HRAP cells are about 4 km (0.04°) wide
    bbox = (lon.min() - half, lat.min() - half, lon.max() + half, lat.max() + half)
    olon, olat = GAUGE_LONLAT[gauge]
    crs = crs or utm_epsg(olon)
    to_xy = _transformer(crs)

    # elevation: 3DEP tiles, block averages on the model grid
    tiles = sorted(dem_dir.glob("USGS_1_*.tif"))
    if not tiles:
        raise ProjectError(f"{dem_dir}: no 3DEP tiles (rffm-maps dmip2 dem)")
    dem = warp_elevation(
        tiles, crs, cell, "average", outputBounds=bbox, outputBoundsSRS="EPSG:4326"
    )
    band = dem.GetRasterBand(1).ReadAsArray()
    if not np.any(band > -9999):
        raise ProjectError("the DEM tiles do not cover the basin (rffm-maps dmip2 dem)")
    write_asc(dem, out / "data" / "elevation.asc", decimals=2)
    gt, nx, ny = dem.GetGeoTransform(), dem.RasterXSize, dem.RasterYSize
    grid_bounds = (gt[0], gt[3] + gt[5] * ny, gt[0] + gt[1] * nx, gt[3])
    dem_projection = dem.GetProjection()
    dem = None
    on_grid = dict(
        dstSRS=crs, outputBounds=grid_bounds, xRes=cell, yRes=cell, format="MEM"
    )  # fmt: skip

    # land use: WorldCover, most common class per cell, as IGBP classes
    lc_tiles = sorted(landcover_dir.glob("ESA_WorldCover_*_Map.tif"))
    if not lc_tiles:
        raise ProjectError(f"{landcover_dir}: no WorldCover tiles (rffm-maps dmip2 landcover)")
    lc_vrt = gdal.BuildVRT("", [str(t) for t in lc_tiles])
    lc = gdal.Warp("", lc_vrt, resampleAlg="mode", srcNodata=0, dstNodata=0, **on_grid)
    classes = lc.GetRasterBand(1).ReadAsArray().astype(np.int32)
    lut = np.full(256, -9999, dtype=np.int32)
    for wc, igbp in WORLDCOVER_TO_IGBP.items():
        lut[wc] = igbp
    igbp = lut[np.clip(classes, 0, 255)]
    lu = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Int32)
    lu.SetGeoTransform(lc.GetGeoTransform())
    lu.SetProjection(lc.GetProjection())
    lu.GetRasterBand(1).WriteArray(igbp)
    lu.GetRasterBand(1).SetNoDataValue(-9999)
    write_asc(lu, out / "data" / "landuse.asc")
    lc = lc_vrt = lu = None
    values, counts = np.unique(igbp[igbp > 0], return_counts=True)
    lu_counts = {int(k): int(v) for k, v in zip(values, counts, strict=True)}

    # soil: map units of a survey, or the STATSGO texture of the HRAP cell each model cell lies in
    soil_name = "STATSGO grid"
    if survey:
        soil_name = SURVEYS[survey_of(soil)].name
        depth = DEPTH_CM if soil_depth is None else soil_depth
        soils, soil_report = soil_classes(soil, crs, gt, nx, ny, depth)
        so = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Int32)
        so.SetGeoTransform(gt)
        so.SetProjection(dem_projection)
        so.GetRasterBand(1).WriteArray(soils)
        so.GetRasterBand(1).SetNoDataValue(-9999)
        write_asc(so, out / "data" / "soil.asc")
        so = None
        soil_name += f" 0-{depth:g} cm"
        values, counts = np.unique(soils, return_counts=True)
        soil_report["codes"] = {
            f"{k} {TEXTURE_NAMES[int(k)]}": int(v) for k, v in zip(values, counts, strict=True)
        }
    else:
        w = aorc["window"]
        pad = 2 + margin_cells
        window = (w["x0"] - pad, w["y0"] - pad, w["x1"] + 1 + pad, w["y1"] + 1 + pad)
        hrap_soil = out / "data" / "soil_hrap.asc"
        soil_report = convert_soil(soil, hrap_soil, window)
        so = gdal.Warp("", str(hrap_soil), resampleAlg="near", **on_grid)
        write_asc(so, out / "data" / "soil.asc")
        so = None
        for p in out.joinpath("data").glob("soil_hrap.*"):
            p.unlink()
        soil_report = {"codes": soil_report["codes"]}

    # stations: the HRAP cells, with their CRS so that prepare projects them
    if not cells.get("crs") and "crs_proj4" in cells:
        cells["crs"] = {"type": "name", "properties": {"name": HRAP_PROJ4}}
    if not cells.get("crs"):
        raise ProjectError("stations_hrap.geojson has no CRS; write it with --lonlat or again")
    (out / "stations" / "hrap_cells.geojson").write_text(json.dumps(cells, indent=1) + "\n")

    # series: copied as they are (plain or .gz)
    precip = _find(forcing_dir, ["precip_hrap.csv"])
    temp = _find(forcing_dir, ["temperature_hrap.csv"])
    series = {}
    for key, src in (("precip", precip), ("temperature", temp), ("q", Path(discharge))):
        dest = out / "series" / (f"{key}.csv" + (".gz" if src.suffix == ".gz" else ""))
        shutil.copyfile(src, dest)
        series[key] = dest.name
    q_columns = _header(Path(discharge))

    # gauges: outlet, and the interior gauges with a discharge series inside the grid
    x0, y0, x1, y1 = grid_bounds
    interior = []
    for name in INTERIOR.get(gauge, []):
        x, y = to_xy(*GAUGE_LONLAT[name])
        if x0 <= x <= x1 and y0 <= y <= y1:
            interior.append((name, x, y))
    gauges_fc = {
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": crs}},
        "features": [
            {"type": "Feature", "properties": {"ID": n},
             "geometry": {"type": "Point", "coordinates": [round(x, 1), round(y, 1)]}}
            for n, x, y in interior
        ],
    }  # fmt: skip
    if interior:
        (out / "stations" / "gauges.geojson").write_text(json.dumps(gauges_fc, indent=1) + "\n")
    ox, oy = to_xy(olon, olat)

    # forcing window: the whole AORC period, as model steps (start of each hour)
    first = np.datetime64(aorc["start"], "m") - np.timedelta64(60, "m")
    last = np.datetime64(aorc["end"], "m") - np.timedelta64(60, "m")
    start = start or str(first)
    end = end or str(last)
    if len(start) > 10 and not start.endswith("T00:00"):
        raise ProjectError("start must be at midnight (PET is daily)")
    if pet == "fws":
        series["pet"] = "pet.csv"
        write_fws_pet(out / "series" / "pet.csv", gauge, start, end)
        station = {
            "type": "FeatureCollection",
            "crs": {"type": "name", "properties": {"name": crs}},
            "features": [
                {"type": "Feature", "properties": {"ID": "fws"},
                 "geometry": {"type": "Point", "coordinates": [round(ox, 1), round(oy, 1)]}}
            ],
        }  # fmt: skip
        (out / "stations" / "pet.geojson").write_text(json.dumps(station, indent=1) + "\n")

    toml = _maps_toml(
        gauge,
        crs,
        cell,
        ox,
        oy,
        interior,
        series,
        q_columns,
        start,
        end,
        bool(interior),
        soil_name,
    )
    (out / "maps.toml").write_text(toml)
    report = {
        "gauge": gauge,
        "crs": crs,
        "cell_m": cell,
        "grid": {"ncols": nx, "nrows": ny, "bounds": [round(v, 1) for v in grid_bounds]},
        "outlet": [round(ox, 1), round(oy, 1)],
        "interior_gauges": [n for n, _, _ in interior],
        "hrap_cells": len(cells["features"]),
        "landuse_cells": lu_counts,
        "soil": {"source": str(soil), **soil_report},
        "forcing_window": [start, end],
        "pet": pet,
        "dem_tiles": [t.name for t in tiles],
        "landcover_tiles": [t.name for t in lc_tiles],
    }
    (out / "project.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def write_fws_pet(path: Path, gauge: str, first: str, last: str) -> None:
    """Hourly PET (mm) from the monthly FWS climatology, one column ``fws``.

    Every hour has 1/24 of the monthly mean day, stamped at its start (the forcing stage
    does not disaggregate daily values). ``first`` and ``last`` are ISO times; the series
    covers whole days.
    """
    monthly = FWS_MM_DAY[gauge]
    end = np.datetime64(last, "D") + np.timedelta64(1, "D")
    hours = np.arange(np.datetime64(first, "D"), end, np.timedelta64(1, "h"))
    months = hours.astype("datetime64[M]").astype(int) % 12
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("time,fws\n")
        for hour, m in zip(hours, months, strict=True):
            fh.write(f"{hour}:00,{monthly[m] / 24:.5f}\n")


def _header(path: Path) -> list[str]:
    import gzip

    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as fh:
        return [c.strip() for c in fh.readline().split(",")]


def _maps_toml(gauge, crs, cell, ox, oy, interior, series, q_columns, start, end, has_gauges, soil):
    lines = [
        f"# DMIP2 basin {gauge}: rffm-maps dmip2 project (public data, docs/dmip2.md)",
        "[project]",
        f'name = "{gauge}"',
        f'description = "DMIP2 {gauge}: 3DEP DEM, WorldCover 2021, {soil}, AORC, USGS"',
        'model = "wetspa"',
        f'crs = "{crs}"',
        "dt_hours = 1",
        "",
        "[inputs]",
        'elevation = "data/elevation.asc"',
        'landuse = "data/landuse.asc"',
        'soil = "data/soil.asc"',
        "",
        "[inputs.stations]",
        'p = "stations/hrap_cells.geojson"',
        f'e = "stations/{"pet" if "pet" in series else "hrap_cells"}.geojson"',
        't = "stations/hrap_cells.geojson"',
        "",
        "[terrain]",
        f"outlet = [{ox:.1f}, {oy:.1f}]   # USGS site; snapped to the stream",
        f"stream_threshold = {max(1, round(1e6 / cell**2))}       # 1 km²",
        f"subcatchment_threshold = {max(1, round(1e7 / cell**2))}  # 10 km²",
        "min_slope = 0.01",
    ]
    if has_gauges:
        lines.append('gauges = "stations/gauges.geojson"')
    lines += [
        "",
        "[wetspa]",
        'radius_frequency = "T2"',
        "initial_moisture = { min_saturation = 0.2 }",
        "",
        "[forcing]",
        f'start = "{start}"',
        f'end = "{end}"',
        "",
        "[forcing.precipitation]          # AORC, mm per hour on HRAP cells",
        f'series = "series/{series["precip"]}"',
        'layout = "wide"',
        'timestamp = "end"',
        "",
        "[forcing.temperature]            # AORC, °C",
        f'series = "series/{series["temperature"]}"',
        'layout = "wide"',
        'timestamp = "end"',
        "",
    ]
    if "pet" in series:
        lines += [
            "[forcing.pet]                    # DMIP2 free water surface evaporation, mm",
            f'series = "series/{series["pet"]}"',
            'layout = "wide"',
            'timestamp = "start"',
        ]
    else:
        lines += [
            "[forcing.pet]                    # from the AORC temperature",
            'method = "oudin"',
            f'series = "series/{series["temperature"]}"',
            'layout = "wide"',
            'timestamp = "end"',
            'latitude_field = "lat"',
        ]
    for name in [gauge, *(n for n, _, _ in interior)]:
        if name not in q_columns:
            continue
        lines += [
            "",
            "[[forcing.discharge]]            # USGS, hourly means, m³/s",
            f'name = "{name}"',
            f'series = "series/{series["q"]}"',
            'layout = "wide"',
            f'station = "{name}"',
            'timestamp = "end"',
        ]
        if name != gauge:
            lines.append(f"area_km2 = {GAUGE_AREA_KM2[name]}")
    for name, x, y in interior:
        if name in q_columns:
            lines += ["", f"[package.gauges.{name}]", f"location = [{x:.1f}, {y:.1f}]"]
    return "\n".join(lines) + "\n"
