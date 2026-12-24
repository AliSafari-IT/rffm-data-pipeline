"""rffm-maps elevation: a ready elevation map from downloaded files (GDAL; QGIS image)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps.elevation import (
    US_SURVEY_FOOT,
    ElevationError,
    make_elevation,
    maps_toml_lines,
)
from rffm_data_pipeline.maps.gdalio import band_info, read_any
from rffm_data_pipeline.maps.grid import NODATA, read_ascii
from rffm_data_pipeline.maps.synthetic import LATTICE, write_basin
from rffm_data_pipeline.status import project_status

gdal = pytest.importorskip("osgeo.gdal")
gdal.UseExceptions()
from osgeo import osr  # noqa: E402

UTM = "EPSG:32631"


def _tif(
    path: Path,
    data: np.ndarray,
    west: float,
    north: float,
    step: float,
    crs: str | None = UTM,
    unit: str | None = "m",
    dtype: int = gdal.GDT_Float32,
    bands: int = 1,
    scale: float | None = None,
) -> Path:
    ds = gdal.GetDriverByName("GTiff").Create(str(path), data.shape[1], data.shape[0], bands, dtype)
    ds.SetGeoTransform((west, step, 0, north, 0, -step))
    if crs:
        srs = osr.SpatialReference()
        srs.SetFromUserInput(crs)
        ds.SetProjection(srs.ExportToWkt())
    for n in range(1, bands + 1):
        band = ds.GetRasterBand(n)
        band.SetNoDataValue(NODATA if dtype != gdal.GDT_Byte else 255)
        band.WriteArray(data)
        if unit:
            band.SetUnitType(unit)
        if scale:
            band.SetScale(scale)
    ds = band = None
    return path


@pytest.fixture
def dem(tmp_path: Path) -> Path:
    """100 x 100 cells of 10 m around (500500, 4500500), rising 1 m per cell to the east."""
    data = 100.0 + np.arange(100.0)[None, :].repeat(100, axis=0)
    return _tif(tmp_path / "dem.tif", data, 500000.0, 4501000.0, 10.0)


def _area(path: Path, corners: list[tuple[float, float]], crs: str | None) -> Path:
    ring = [*corners, corners[0]]
    layer = {
        "type": "FeatureCollection",
        "features": [
            {"type": "Feature", "properties": {},
             "geometry": {"type": "Polygon", "coordinates": [ring]}}
        ],
    }  # fmt: skip
    if crs:
        layer["crs"] = {"type": "name", "properties": {"name": crs}}
    path.write_text(json.dumps(layer))
    return path


def test_larger_cells_get_the_average(dem, tmp_path):
    r = make_elevation([dem], tmp_path / "out" / "e.tif", UTM, 50.0)
    grid = read_any(r.path)
    assert (r.ncols, r.nrows, r.resampling) == (20, 20, "average")
    assert r.bounds == (500000.0, 4500000.0, 501000.0, 4501000.0)
    np.testing.assert_allclose(grid.data[0], 102.0 + 5.0 * np.arange(20))
    assert (r.min, r.max) == pytest.approx((102.0, 197.0)) and r.warnings == []
    info = band_info(r.path)
    assert (info["unit"], info["data_type"], info["bands"]) == ("m", "Float32", 1)
    assert make_elevation([dem], tmp_path / "fine.tif", UTM, 5.0).resampling == "bilinear"


def test_degrees_to_metres(tmp_path):
    n = 200
    lat = 50.1 - (np.arange(n) + 0.5) * 0.0005
    data = ((lat - 50.0) * 1000)[:, None].repeat(n, axis=1)  # 1 m per 0.001 degree north
    src = _tif(tmp_path / "ll.tif", data, 3.0, 50.1, 0.0005, "EPSG:4326")
    corners = [(3.04, 50.04), (3.06, 50.04), (3.06, 50.06), (3.04, 50.06)]
    area = _area(tmp_path / "a.geojson", corners, "EPSG:4326")
    r = make_elevation([src], tmp_path / "e.asc", UTM, 100.0, area=area)
    assert r.warnings == [] and r.crs == UTM
    grid = read_ascii(r.path)
    assert grid.lattice.cellsize == 100.0 and (tmp_path / "e.prj").exists()
    # 0.02 degrees: about 1430 m by 2220 m, and ten cells on each side
    assert 14 + 20 <= r.ncols <= 18 + 20 and 22 + 20 <= r.nrows <= 25 + 20
    to_ll = osr.CoordinateTransformation(_srs(UTM), _srs("EPSG:4326"))
    x, y = grid.lattice.center_of(20, 15)
    _, lat = to_ll.TransformPoint(x, y)[:2]
    assert grid.data[20, 15] == pytest.approx((lat - 50.0) * 1000, abs=0.3)


def _srs(crs: str):
    srs = osr.SpatialReference()
    srs.SetFromUserInput(crs)
    srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return srs


def test_two_tiles_and_a_missing_one(tmp_path):
    west = _tif(tmp_path / "w.tif", np.full((50, 50), 10.0), 500000.0, 4500500.0, 10.0)
    east = _tif(tmp_path / "e.tif", np.full((50, 50), 20.0), 500500.0, 4500500.0, 10.0)
    bounds = (500100.0, 4500100.0, 500900.0, 4500400.0)
    r = make_elevation([west, east], tmp_path / "both.tif", UTM, 50.0, bounds=bounds, margin=2)
    assert (r.min, r.max) == (10.0, 20.0) and r.warnings == []
    assert r.bounds == (500000.0, 4500000.0, 501000.0, 4500500.0)
    r = make_elevation([west], tmp_path / "one.tif", UTM, 50.0, bounds=bounds, margin=2)
    assert any("(50.0%) have no elevation" in w for w in r.warnings)


@pytest.mark.parametrize(
    ("file_unit", "crs", "option", "factor", "warned"),
    [
        ("ft", UTM, None, 0.3048, False),
        ("US survey foot", UTM, None, US_SURVEY_FOOT, False),
        (None, "EPSG:32631+6360", None, US_SURVEY_FOOT, False),  # vertical system in feet
        (None, UTM, "feet", 0.3048, False),
        ("US survey foot", UTM, "feet", US_SURVEY_FOOT, False),
        (None, UTM, "metres", 1.0, False),
        ("m", UTM, "feet", 0.3048, True),
        ("ft", UTM, "metres", 1.0, True),
    ],
)
def test_units(tmp_path, file_unit, crs, option, factor, warned):
    src = _tif(tmp_path / "s.tif", np.full((20, 20), 1000.0), 500000.0, 4500200.0, 10.0, crs,
               file_unit)  # fmt: skip
    r = make_elevation([src], tmp_path / "e.tif", UTM, 20.0, unit=option)
    assert r.factor == factor and r.max == pytest.approx(1000.0 * factor)
    assert read_any(r.path).data[5, 5] == pytest.approx(1000.0 * factor)
    assert band_info(r.path)["unit"] == "m"
    assert bool(r.warnings) == warned


def test_unknown_or_missing_unit(tmp_path):
    data = np.full((20, 20), 1000.0)
    src = _tif(tmp_path / "s.tif", data, 500000.0, 4500200.0, 10.0, unit=None)
    with pytest.raises(ElevationError, match="does not name its unit.*--unit metres"):
        make_elevation([src], tmp_path / "e.tif", UTM, 20.0)
    _tif(src, data, 500000.0, 4500200.0, 10.0, unit="dm")
    with pytest.raises(ElevationError, match="names the unit 'dm'"):
        make_elevation([src], tmp_path / "e.tif", UTM, 20.0)


def test_scaled_numbers(tmp_path):
    data = np.full((20, 20), 1234)
    src = _tif(tmp_path / "s.tif", data, 500000.0, 4500200.0, 10.0, dtype=gdal.GDT_Int16, scale=0.1)
    assert make_elevation([src], tmp_path / "e.tif", UTM, 20.0).max == pytest.approx(123.4)
    assert read_any(tmp_path / "e.tif").data[3, 3] == pytest.approx(123.4)


def test_margin_around_an_area(dem, tmp_path):
    corners = [(500405, 4500405), (500595, 4500405), (500595, 4500595), (500405, 4500595)]
    area = _area(tmp_path / "a.geojson", corners, None)  # no crs: in --crs
    for margin, low in ((0, 500400.0), (3, 500370.0)):
        r = make_elevation([dem], tmp_path / f"m{margin}.tif", UTM, 10.0, area=area, margin=margin)
        assert r.bounds == (low, low + 4e6, 1001000.0 - low, 5001000.0 - low)
        assert r.ncols == r.nrows == 20 + 2 * margin
        col = round((low - 500000.0) / 10)
        assert read_any(r.path).data[0, 0] == pytest.approx(100.0 + col)


def test_files_that_cannot_be_used(dem, tmp_path):
    data = np.full((20, 20), 5.0)
    out = tmp_path / "e.tif"

    def fails(match: str, files, **options):
        with pytest.raises(ElevationError, match=match):
            make_elevation(files, out, options.pop("crs", UTM), options.pop("cell", 20.0),
                           **options)  # fmt: skip
        assert not out.exists()

    at = (500000.0, 4500200.0, 10.0)
    fails("has no coordinate system", [_tif(tmp_path / "a.tif", data, *at, None)])
    other = _tif(tmp_path / "b.tif", data, *at, "EPSG:32632")
    fails("another coordinate system than", [dem, other])
    fails("has 3 bands", [_tif(tmp_path / "c.tif", data, *at, bands=3)])
    fails("different units", [dem, _tif(tmp_path / "d.tif", data, *at, unit="ft")])
    fails("same way", [dem, _tif(tmp_path / "f.tif", data, *at, dtype=gdal.GDT_Int16)])
    fails("no file", [tmp_path / "none.tif"])
    (tmp_path / "text.tif").write_text("no map")
    fails("cannot be read", [tmp_path / "text.tif"])
    fails("does not overlap", [dem], bounds=(600000, 4600000, 601000, 4601000))
    lonlat = _area(tmp_path / "g.geojson", [(3.0, 40.6), (3.01, 40.6), (3.01, 40.7)], None)
    fails("does not overlap.*GeoJSON without", [dem], area=lonlat)
    fails("coordinates in degrees", [dem], crs="EPSG:4326")
    fails("coordinates in feet", [dem], crs="EPSG:2277")
    fails("unknown coordinate system", [dem], crs="UTM")
    fails("million cells", [dem], cell=0.01)
    fails("each MIN below its MAX", [dem], bounds=(5, 5, 1, 1))
    fails("not both", [dem], bounds=(1, 1, 5, 5), area=lonlat)


def test_warnings_about_the_values(tmp_path):
    at = (500000.0, 4500200.0, 10.0)
    gray = _tif(tmp_path / "g.tif", np.arange(200).reshape(10, 20), *at, dtype=gdal.GDT_Byte)
    assert any("looks like a picture" in w for w in
               make_elevation([gray], tmp_path / "1.tif", UTM, 20.0).warnings)  # fmt: skip
    data = np.full((20, 20), 5.0)
    data[:4] = -32768
    low = _tif(tmp_path / "l.tif", data, *at)
    assert any("not possible on land" in w for w in
               make_elevation([low], tmp_path / "2.tif", UTM, 20.0).warnings)  # fmt: skip


def test_command(dem, tmp_path, capsys):
    out = tmp_path / "mybasin" / "data" / "elevation.tif"
    args = ["elevation", str(dem), "--crs", UTM, "--cell", "50", "-o", str(out)]
    assert main(args) == 0
    text = capsys.readouterr().out
    assert "20 x 20 cells of 50 m, EPSG:32631" in text and "lowest 102 m, highest 197 m" in text
    assert '[project]\ncrs = "EPSG:32631"\n\n[inputs]\nelevation = "data/elevation.tif"' in text
    assert main(args) == 2
    assert "exists already (use --force" in capsys.readouterr().err
    assert main([*args, "--force"]) == 0
    same = [*args[:-1], str(dem), "--force"]
    assert main(same) == 2 and "one of the input files" in capsys.readouterr().err


@pytest.mark.qgis
@pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process")
def test_prepare_takes_the_result(tmp_path):
    from rffm_data_pipeline.maps import prepare_maps

    basin = write_basin(tmp_path / "basin")
    source = read_ascii(basin / "data" / "elevation.asc")
    lat = LATTICE
    feet = np.where(source.valid, source.data / 0.3048, NODATA)
    top = lat.yll + lat.nrows * lat.cellsize
    tif = _tif(tmp_path / "feet.tif", feet, lat.xll, top, lat.cellsize, unit="ft")
    r = make_elevation([tif], basin / "data" / "elevation.tif", UTM, lat.cellsize)
    # Grid lines on multiples of the cell size: a third of a cell beside the old ones.
    assert (r.min, r.max) == pytest.approx(
        (np.nanmin(source.data), np.nanmax(source.data)), abs=3.0
    )
    assert maps_toml_lines(r).endswith('elevation = "data/elevation.tif"\n')
    toml = basin / "maps.toml"
    toml.write_text(toml.read_text().replace("data/elevation.asc", "data/elevation.tif"))
    assert project_status(basin)["ready"]
    assert (prepare_maps(basin).output_dir / "t0_h.asc").exists()
