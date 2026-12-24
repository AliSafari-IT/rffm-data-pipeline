"""Checks on the elevation map and the coordinate system that need GDAL (the QGIS image)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.maps import prepare_maps
from rffm_data_pipeline.maps.grid import NODATA, read_ascii
from rffm_data_pipeline.maps.inputs import InputMapError, crs_unit
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.status import project_status

gdal = pytest.importorskip("osgeo.gdal")
gdal.UseExceptions()


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _dem_tif(
    basin: Path,
    *,
    crs: str | None = "EPSG:32631",
    dtype: int = gdal.GDT_Float32,
    bands: int = 1,
    unit: str | None = None,
    position: bool = True,
) -> None:
    """The synthetic elevation map as a GeoTIFF that differs from a good one in one way."""
    dem = read_ascii(basin / "data" / "elevation.asc")
    values, lat = dem.data, dem.lattice
    nodata = NODATA
    if dtype == gdal.GDT_Byte:  # a grayscale picture of the relief
        low, high = np.nanmin(values), np.nanmax(values)
        values, nodata = np.rint((values - low) / (high - low) * 254), 255
    path = basin / "data" / "elevation.tif"
    ds = gdal.GetDriverByName("GTiff").Create(str(path), lat.ncols, lat.nrows, bands, dtype)
    if position:
        top = lat.yll + lat.nrows * lat.cellsize
        ds.SetGeoTransform((lat.xll, lat.cellsize, 0.0, top, 0.0, -lat.cellsize))
    if crs:
        from osgeo import osr

        srs = osr.SpatialReference()
        srs.SetFromUserInput(crs)
        ds.SetProjection(srs.ExportToWkt())
    for n in range(1, bands + 1):
        band = ds.GetRasterBand(n)
        band.SetNoDataValue(nodata)
        band.WriteArray(np.where(np.isnan(values), nodata, values))
        if unit:
            band.SetUnitType(unit)
    ds = band = None
    _edit(basin, "data/elevation.asc", "data/elevation.tif")


def _edit(basin: Path, old: str, new: str) -> None:
    toml = basin / "maps.toml"
    text = toml.read_text()
    assert old in text
    toml.write_text(text.replace(old, new, 1))


def _messages(basin: Path, level: str) -> list[str]:
    return [p["message"] for p in project_status(basin)["problems"] if p["level"] == level]


@pytest.mark.parametrize("unit", [None, "m", "metre"])
def test_a_normal_dem_gives_no_message(basin, unit):
    _dem_tif(basin, unit=unit)
    status = project_status(basin)
    assert status["problems"] == []
    info = status["grids"]["elevation"]
    assert (info["bands"], info["data_type"], info["unit"]) == (1, "Float32", unit)


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"bands": 3}, "elevation: the file has 3 bands"),
        ({"unit": "ft"}, "elevation: the file says that its unit is 'ft'"),
        ({"crs": "EPSG:32631+6360"}, "elevation: the file says that its unit is 'US survey foot'"),
        ({"crs": None, "position": False}, "elevation: the file has no georeference"),
    ],
)
def test_not_an_elevation_map_in_metres(basin, options, message):
    _dem_tif(basin, **options)
    errors = _messages(basin, "error")
    assert any(e.startswith(message) for e in errors), errors
    assert not any("station" in e for e in errors)
    with pytest.raises(InputMapError, match="elevation"):
        prepare_maps(basin)


def test_grayscale_picture_is_a_warning(basin):
    _dem_tif(basin, dtype=gdal.GDT_Byte)
    assert _messages(basin, "error") == []
    warnings = _messages(basin, "warning")
    assert len(warnings) == 1 and "looks like a picture, not elevations" in warnings[0]


@pytest.mark.parametrize(
    ("crs", "unit"),
    [("EPSG:4326", "degrees"), ("EPSG:2277", "feet (US survey foot)")],
)
def test_project_crs_not_in_metres(basin, crs, unit):
    _edit(basin, "EPSG:32631", crs)
    message = f"{crs} has coordinates in {unit}. The model needs metres."
    assert any(e.startswith(message) for e in _messages(basin, "error"))
    with pytest.raises(InputMapError, match="The model needs metres"):
        prepare_maps(basin)


def test_elevation_crs_in_degrees(basin):
    _dem_tif(basin, crs="EPSG:4326")
    errors = _messages(basin, "error")
    assert [e.split(".")[0] for e in errors] == ["elevation: WGS 84 has coordinates in degrees"]
    _edit(basin, "EPSG:32631", "EPSG:4326")  # the same system in both places: one message
    errors = _messages(basin, "error")
    assert [e.split(".")[0] for e in errors] == ["EPSG:4326 has coordinates in degrees"]


def test_crs_unit():
    assert crs_unit("EPSG:32631") is None and crs_unit("EPSG:31370") is None
    assert crs_unit(None) is None and crs_unit("no such system") is None
