"""rffm-maps dmip2 project: a map-preparation project for one DMIP2 basin."""

from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.dmip2 import project as dp
from rffm_data_pipeline.dmip2.usgs import GAUGES
from rffm_data_pipeline.forcing.series import read_rows


def test_gauge_tables_are_consistent():
    assert set(dp.GAUGE_LONLAT) == set(GAUGES) == set(dp.GAUGE_AREA_KM2)
    for parent, inner in dp.INTERIOR.items():
        assert parent in GAUGES and parent not in inner
        assert all(g in GAUGES and dp.GAUGE_AREA_KM2[g] < dp.GAUGE_AREA_KM2[parent] for g in inner)


def test_utm_zone_and_worldcover_tiles():
    assert dp.utm_epsg(-94.84) == "EPSG:26915" and dp.utm_epsg(-96.24) == "EPSG:26914"
    with pytest.raises(dp.ProjectError):
        dp.utm_epsg(4.4)
    assert dp.worldcover_tiles(-94.9, 35.7, -94.3, 36.2) == ["N33W096", "N36W096"]
    assert dp.worldcover_tiles(-96.9, 33.9, -96.1, 34.5) == ["N33W099"]


def test_series_may_be_gzipped(tmp_path):
    path = tmp_path / "q.csv.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("time,eldo2\n1995-10-01T01:00,1.5\n")
    assert read_rows(path) == (["time", "eldo2"], [["1995-10-01T01:00", "1.5"]])


def test_fws_evaporation(tmp_path):
    assert set(dp.INTERIOR) == set(dp.FWS_MM_DAY)
    path = tmp_path / "pet.csv"
    dp.write_fws_pet(path, "eldo2", "1995-12-31T00:00", "1996-01-01T23:00")
    header, rows = read_rows(path)
    assert header == ["time", "fws"] and len(rows) == 48
    assert rows[23] == ["1995-12-31T23:00", "0.03833"]  # 0.92 mm/day
    assert rows[24] == ["1996-01-01T00:00", "0.03625"]  # 0.87 mm/day
    dp.write_fws_pet(path, "talo2", "2001-01-01", "2001-12-31T23:00")
    total = sum(float(v) for _, v in read_rows(path)[1])
    assert total == pytest.approx(1066, abs=1)  # the paper gives about 1050 mm/yr


def _tif(gdal, path: Path, data: np.ndarray, west: float, north: float, step: float, dtype):
    ds = gdal.GetDriverByName("GTiff").Create(str(path), data.shape[1], data.shape[0], 1, dtype)
    ds.SetGeoTransform((west, step, 0, north, 0, -step))
    ds.SetProjection('GEOGCS["NAD83",DATUM["North_American_Datum_1983",SPHEROID["GRS 1980",'
                     '6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["degree",'
                     '0.0174532925199433],AUTHORITY["EPSG","4269"]]')  # fmt: skip
    ds.GetRasterBand(1).WriteArray(data)
    ds = None


@pytest.mark.qgis
@pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process")
def test_project_of_a_basin(tmp_path):
    from osgeo import gdal

    from rffm_data_pipeline.dmip2.precip import write_stations
    from rffm_data_pipeline.dmip2.ssurgo import download
    from rffm_data_pipeline.forcing.build import build_forcing
    from rffm_data_pipeline.forcing.config import ForcingConfig
    from rffm_data_pipeline.maps.config import ProjectConfig
    from rffm_data_pipeline.status import project_status

    # forcing of a 6 x 4 block of HRAP cells around the Baron Fork (eldo2)
    forcing = tmp_path / "forcing"
    forcing.mkdir()
    hx, hy = np.meshgrid(np.arange(628, 634), np.arange(344, 348))
    write_stations(forcing / "stations_hrap.geojson", hx.ravel(), hy.ravel())
    ids = [f"h{x}_{y}" for x, y in zip(hx.ravel(), hy.ravel(), strict=True)]
    rows = ["time," + ",".join(ids)]
    rows += [f"1995-10-01T{h:02d}:00," + ",".join(["0.5"] * len(ids)) for h in range(1, 24)]
    rows += ["1995-10-02T00:00," + ",".join(["0.5"] * len(ids))]
    for name in ("precip_hrap.csv", "temperature_hrap.csv"):
        (forcing / name).write_text("\n".join(rows) + "\n")
    window = {"x0": 628, "y0": 344, "x1": 633, "y1": 347, "cells": 24}
    (forcing / "aorc.json").write_text(json.dumps(
        {"window": window, "start": "1995-10-01T01:00", "end": "1995-10-02T00:00"}))  # fmt: skip
    q = tmp_path / "q.csv"
    q.write_text("time,eldo2,dutch\n" + "".join(r.split(",")[0] + ",3,1\n" for r in rows[1:]))

    # a DEM falling to the west, WorldCover forest and grass, STATSGO silt loam
    dem, lc = tmp_path / "dem", tmp_path / "lc"
    dem.mkdir(), lc.mkdir()
    n = 600  # 1/600° cells over 35.5-36.5 N, 95-94 W
    cols = np.arange(n)[None, :].repeat(n, axis=0)
    _tif(gdal, dem / "USGS_1_n37w095.tif", 200.0 + cols * 0.5, -95.0, 36.5, 1 / n,
         gdal.GDT_Float32)  # fmt: skip
    classes = np.where(cols < n // 2, 10, 30).astype(np.uint8)
    _tif(gdal, lc / "ESA_WorldCover_10m_2021_v200_N36W096_Map.tif", classes, -95.0, 36.5,
         1 / n, gdal.GDT_Byte)  # fmt: skip
    soil = tmp_path / "stxt.asc"
    soil.write_text("ncols 30\nnrows 20\nxllcorner 615\nyllcorner 335\ncellsize 1\n"
                    "NODATA_value -1\n" + ("4 " * 30 + "\n") * 20)  # fmt: skip

    out = tmp_path / "eldo2"
    r = dp.build_project("eldo2", out, forcing, q, dem, lc, soil, cell=500.0)
    assert r["crs"] == "EPSG:26915" and r["interior_gauges"] == ["dutch", "peach"]
    assert set(r["landuse_cells"]) == {4, 10}
    for f in ("elevation", "landuse", "soil"):
        assert (out / "data" / f"{f}.asc").exists() and (out / "data" / f"{f}.prj").exists()
    cfg = ProjectConfig.load(out)
    assert cfg.crs == "EPSG:26915" and set(cfg.stations) == {"p", "e", "t"}
    toml = (out / "maps.toml").read_text()
    assert 'name = "dutch"' in toml and "area_km2 = 105" in toml
    assert 'name = "peach"' not in toml  # no discharge column for it
    assert "[package.gauges.dutch]" in toml
    assert 'start = "1995-10-01T00:00"' in toml and 'end = "1995-10-01T23:00"' in toml
    assert r["pet"] == "fws" and cfg.stations["e"].name == "pet.geojson"
    assert 'series = "series/pet.csv"' in toml and "oudin" not in toml
    built = build_forcing(ForcingConfig.load(out), tmp_path / "tables")
    assert built and (tmp_path / "tables" / "PET.txt").read_text().splitlines()[1].endswith("0.105")
    status = project_status(out)
    errors = [p for p in status["problems"] if p["level"] == "error"]
    assert not [e for e in errors if e["section"] in ("stations", "grids", "project")], errors
    with pytest.raises(dp.ProjectError, match="not empty"):
        dp.build_project("eldo2", out, forcing, q, dem, lc, soil, cell=500.0)
    other = tmp_path / "oudin"
    r = dp.build_project("eldo2", other, forcing, q, dem, lc, soil, cell=500.0, pet="oudin")
    assert r["pet"] == "oudin" and 'method = "oudin"' in (other / "maps.toml").read_text()
    assert not (other / "stations" / "pet.geojson").exists()
    with pytest.raises(dp.ProjectError, match="oudin"):
        dp.build_project("savoy", tmp_path / "x", forcing, q, dem, lc, soil)

    # the detailed soil survey instead of STATSGO: one map unit of clay over the basin
    survey = tmp_path / "ssurgo"
    ring = "-96 35, -93 35, -93 37, -96 37, -96 35"
    tables = {"mupolygon": [["1", "5", f"POLYGON (({ring}))"]],
              "chorizon": [["5", "50", "100", "0", "20", "20", "15"],
                           ["5", "50", "100", "20", "150", "20", "60"]]}  # fmt: skip
    download(
        survey,
        (-94.8, 35.8, -94.7, 35.9),
        run=lambda sql: tables["mupolygon" if "mupolygon" in sql else "chorizon"],
    )
    detailed = tmp_path / "detailed"
    r = dp.build_project("eldo2", detailed, forcing, q, dem, lc, survey, cell=500.0)
    assert list(r["soil"]["codes"]) == ["12 clay"] and r["soil"]["depth_cm"] == 100
    assert "SSURGO 0-100 cm" in (detailed / "maps.toml").read_text()
    general = tmp_path / "statsgo"
    named = [
        [*row, name] for row, name in zip(tables["chorizon"], ("Loam", "Clay loam"), strict=True)
    ]
    download(
        general,
        (-94.8, 35.8, -94.7, 35.9),
        run=lambda sql: tables["mupolygon"] if "mupolygon" in sql else named,
        survey="statsgo",
    )
    r = dp.build_project("eldo2", tmp_path / "g", forcing, q, dem, lc, general, cell=500.0)
    assert list(r["soil"]["codes"]) == ["9 clay loam"]
    assert "STATSGO 0-100 cm" in (tmp_path / "g" / "maps.toml").read_text()
    top = tmp_path / "top"
    r = dp.build_project("eldo2", top, forcing, q, dem, lc, survey, cell=500.0, soil_depth=20)
    assert list(r["soil"]["codes"]) == ["4 silt loam"]
    with pytest.raises(dp.ProjectError, match="statsgo or ssurgo"):
        dp.build_project("eldo2", tmp_path / "y", forcing, q, dem, lc, soil, soil_depth=20)
