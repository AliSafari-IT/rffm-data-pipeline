"""check-grids with GDAL inputs: GeoTIFF headers and subbasin polygons (QGIS image)."""

import json
import shutil

import numpy as np
import pytest

from rffm_data_pipeline.maps.check import check_grids
from rffm_data_pipeline.maps.grid import NODATA, Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.synthetic import LATTICE, write_basin

pytestmark = [
    pytest.mark.qgis,
    pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process"),
]


def _rect(x0, y0, x1, y1, sid):
    ring = [[x0, y0], [x1, y0], [x1, y1], [x0, y1], [x0, y0]]
    return {"type": "Feature", "properties": {"SUB": sid},
            "geometry": {"type": "Polygon", "coordinates": [ring]}}  # fmt: skip


def test_tif_header_and_subbasin_polygons(tmp_path):
    from rffm_data_pipeline.maps.gdalio import write_tif

    basin = write_basin(tmp_path / "basin")
    soil = read_ascii(basin / "data" / "soil.asc", "int")
    write_tif(basin / "data" / "soil.tif", soil, "EPSG:32637")
    xmin, xmax, ymin, ymax = LATTICE.extent()
    xmid = LATTICE.xll + 30 * LATTICE.cellsize
    halves = [_rect(xmin, ymin, xmid, ymax, 11), _rect(xmid, ymin, xmax, ymax, 12)]
    fc = {"type": "FeatureCollection", "features": halves}
    (basin / "data" / "subbasins.geojson").write_text(json.dumps(fc))
    maps = basin / "maps"
    mask = read_ascii(basin / "data" / "elevation.asc").valid
    cols = np.broadcast_to(np.arange(LATTICE.ncols), LATTICE.shape)
    ws = np.where(mask, 1 + (cols >= 30), NODATA).astype(np.int64)
    write_ascii(maps / "watershed.asc", Grid(ws, LATTICE))
    extra = 'subbasins = "data/subbasins.geojson"\nsubbasin_id_field = "SUB"\n'
    old = 'soil = "data/soil.asc"\n'
    toml = (basin / "maps.toml").read_text().replace(old, f'soil = "data/soil.tif"\n{extra}')
    (basin / "maps.toml").write_text(toml)

    check = check_grids(basin)
    soil_head = next(h for h in check.layers if h.name == "soil")
    assert soil_head.crs_source == "raster" and "37N" in soil_head.crs
    assert any(d.startswith("CRS") for d in soil_head.differences)
    sub = check.comparisons[0]
    assert sub.name == "subbasins" and sub.differing_cells == 0
    assert sub.compared_cells == int(mask.sum())
