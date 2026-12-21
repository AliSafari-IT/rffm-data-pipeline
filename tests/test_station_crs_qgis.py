"""Station layers in another CRS than the model grid are projected onto it (GDAL)."""

import json
import shutil

import numpy as np
import pytest

from rffm_data_pipeline.dmip2.hrap import lonlat_to_hrap
from rffm_data_pipeline.dmip2.precip import write_stations
from rffm_data_pipeline.maps.gdalio import declared_crs, vector_points

pytestmark = [
    pytest.mark.qgis,
    pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process"),
]


def test_hrap_stations_are_projected_onto_utm(tmp_path):
    from osgeo import osr

    # two HRAP cells over the Baron Fork (DMIP2 eldo2)
    path = write_stations(tmp_path / "h.geojson", np.array([632, 625]), np.array([343, 346]))
    assert declared_crs(path) is not None
    layer = json.loads(path.read_text())
    lonlat = [(f["properties"]["lon"], f["properties"]["lat"]) for f in layer["features"]]
    src, dst = osr.SpatialReference(), osr.SpatialReference()
    src.ImportFromEPSG(4326)
    dst.ImportFromEPSG(26915)
    for ref in (src, dst):
        ref.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    to_utm = osr.CoordinateTransformation(src, dst)
    points = vector_points(path, "NR1", "EPSG:26915")
    for (x, y, nr), (lon, lat), n in zip(points, lonlat, (1, 2), strict=True):
        ex, ey = to_utm.TransformPoint(lon, lat)[:2]
        assert nr == n and abs(x - ex) < 1.0 and abs(y - ey) < 1.0
    # the cell centre is inside its HRAP cell
    hx, hy = lonlat_to_hrap(np.array([lonlat[0][0]]), np.array([lonlat[0][1]]))
    assert int(hx[0]) == 632 and int(hy[0]) == 343


def test_layers_without_a_declared_crs_are_left_as_they_are(tmp_path):
    path = tmp_path / "s.geojson"
    path.write_text(json.dumps({"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"NR1": 1},
         "geometry": {"type": "Point", "coordinates": [500300.0, 4501000.0]}}]}))  # fmt: skip
    assert declared_crs(path) is None
    assert vector_points(path, "NR1", "EPSG:32631") == [(500300.0, 4501000.0, 1)]
