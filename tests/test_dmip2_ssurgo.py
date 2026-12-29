"""SSURGO soil survey: download, texture per map unit and soil classes on a model grid."""

from __future__ import annotations

import csv
import json

import numpy as np
import pytest

from rffm_data_pipeline.dmip2 import ssurgo as sv

BBOX = (-94.75, 35.92, -94.65, 35.98)
#  map unit 1: silt loam over clay; 2: water, without horizons
HORIZONS = [
    ["1", "10", "80", "0", "30", "20", "15"],
    ["1", "10", "80", "30", "150", "15", "45"],
    ["1", "11", "20", "0", "100", "60", "10"],
    ["1", "12", "5", "0", None, "60", "10"],
]


def box(x0, y0, x1, y1):
    return f"POLYGON (({x0} {y0}, {x1} {y0}, {x1} {y1}, {x0} {y1}, {x0} {y0}))"


def service(calls):
    """Soil Data Access with one map unit in the west and one in the east."""

    def run(sql):
        calls.append(sql)
        if "mupolygon" in sql:
            return [
                ["7", "1", box(-94.9, 35.8, -94.7, 36.1)],
                ["8", "2", box(-94.7, 35.8, -94.5, 36.1)],
            ]
        return HORIZONS

    return run


@pytest.mark.parametrize(
    "sand,clay,name",
    [
        (92, 3, 1), (82, 6, 2), (65, 10, 3), (20, 15, 4), (8, 6, 5), (40, 18, 6),
        (60, 28, 7), (10, 34, 8), (32, 34, 9), (52, 42, 10), (6, 47, 11), (20, 60, 12),
        (20, 27, 8), (20.1, 27, 9), (20, 26.9, 4),
    ],
)  # fmt: skip
def test_usda_texture(sand, clay, name):
    assert sv.usda_texture(sand, clay) == name


def test_every_mixture_has_a_class():
    found = {sv.usda_texture(s, c) for s in range(101) for c in range(101 - s)}
    assert found == set(range(1, 13))


def test_tiles_cover_the_box():
    assert sv.tiles((-94.7, 35.9, -94.6, 36.0)) == [(-94.7, 35.9, -94.6, 36.0)]
    assert len(sv.tiles(BBOX)) == 2
    with pytest.raises(sv.SsurgoError, match="empty"):
        sv.tiles((-94.6, 35.9, -94.7, 36.0))


def test_download(tmp_path):
    calls = []
    r = sv.download(tmp_path, BBOX, run=service(calls))
    assert r["result"] == "downloaded" and r["map_units"] == 2
    assert r["polygons"] == 2  # both tiles return both
    assert len(calls) == 3
    assert sv.download(tmp_path, BBOX, run=service(calls))["result"] == "kept"
    assert len(calls) == 3
    with pytest.raises(sv.SsurgoError, match="another area"):
        sv.download(tmp_path, (-94.7, 35.9, -94.6, 36.0), run=service(calls))
    with pytest.raises(sv.SsurgoError, match="no soil survey"):
        sv.download(tmp_path / "sea", BBOX, run=lambda sql: [])


def test_texture_is_averaged_over_depth_and_components(tmp_path):
    sv.download(tmp_path, BBOX, run=service([]))
    path = tmp_path / sv.HORIZONS
    # 0-30 cm: sand 0.8 * 20 + 0.2 * 60 = 28, clay 14: silt loam
    assert sv.map_unit_classes(path, 30) == {1: 4}
    # 0-100 cm: sand 0.8 * 16.5 + 12 = 25.2, clay 0.8 * 36 + 2 = 30.8: clay loam
    assert sv.map_unit_classes(path, 100) == {1: 9}
    with pytest.raises(sv.SsurgoError, match="positive"):
        sv.map_unit_classes(path, 0)


def test_statsgo_takes_the_dominant_class(tmp_path):
    calls = []
    horizons = [
        ["1", "10", "60", "0", "50", "20", "15", "Silt loam"],
        ["1", "10", "60", "50", "150", None, None, "Silty clay"],
        ["1", "11", "40", "0", "150", "10", "50", None],  # silty clay from sand and clay
        ["2", "12", "90", "0", "20", None, None, "Unweathered bedrock"],
        ["3", "13", "50", "0", "100", "65", "10", "Fine sandy loam"],
        ["3", "14", "50", "0", "100", "10", "50", "Clay"],  # a tie: the lowest number
    ]

    def run(sql):
        calls.append(sql)
        if "FROM gsmmupolygon" in sql:
            # the service gives several polygons under one key
            return [["7", k, box(-95, 35, -94, 36 + int(k) / 10)] for k in "123"]
        return horizons

    r = sv.download(tmp_path, BBOX, run=run, survey="statsgo")
    assert len(calls) == 2 and "texcl" in calls[-1]  # one half-degree tile
    assert r["source"].startswith("USDA NRCS STATSGO") and sv.survey_of(tmp_path) == "statsgo"
    assert r["polygons"] == 3 and r["map_units"] == 3
    path = tmp_path / sv.HORIZONS
    assert sv.dominant_classes(path) == {1: 11, 3: 3}
    assert sv.dominant_classes(path, 50) == {1: 4, 3: 3}
    with pytest.raises(sv.SsurgoError, match="positive"):
        sv.dominant_classes(path, 0)
    with pytest.raises(sv.SsurgoError, match="own folder"):
        sv.download(tmp_path, BBOX, run=run, force=True)


def test_fill_nearest():
    a = np.array([[3, 0, 0, 0, 8], [0, 0, 0, 0, 0]])
    assert sv.fill_nearest(a)[:, [0, 1, 3, 4]].tolist() == [[3, 3, 8, 8], [3, 3, 8, 8]]
    rng = np.random.default_rng(1)
    a = np.where(rng.random((30, 40)) < 0.03, rng.integers(1, 13, (30, 40)), 0)
    y, x = np.nonzero(a)
    filled = sv.fill_nearest(a)
    for i, j in np.ndindex(a.shape):
        d2 = (y - i) ** 2 + (x - j) ** 2
        assert filled[i, j] in a[y, x][d2 == d2.min()]
    with pytest.raises(sv.SsurgoError, match="no cell"):
        sv.fill_nearest(np.zeros((2, 2), dtype=int))


def test_soil_classes_on_a_grid(tmp_path):
    pytest.importorskip("osgeo")
    with pytest.raises(sv.SsurgoError, match="no complete download"):
        sv.soil_classes(tmp_path, "EPSG:4326", (0, 1, 0, 0, 0, -1), 2, 2)
    sv.download(tmp_path, BBOX, run=service([]))
    grid = ((-94.75, 0.01, 0, 35.98, 0, -0.01), 10, 6)
    soil, report = sv.soil_classes(tmp_path, "EPSG:4326", *grid)
    assert soil.shape == (6, 10) and (soil == 9).all()  # the lake takes its neighbour's class
    assert report["cells_without_texture"] == 30 and report["cells_outside_survey"] == 0
    assert (sv.soil_classes(tmp_path, "EPSG:4326", *grid, depth=30)[0] == 4).all()
    with pytest.raises(sv.SsurgoError, match="does not cover"):
        sv.soil_classes(tmp_path, "EPSG:4326", (-94.6, 0.01, 0, 35.98, 0, -0.01), 40, 6)


def test_files_are_plain_tables(tmp_path):
    sv.download(tmp_path, BBOX, run=service([]))
    with open(tmp_path / sv.HORIZONS, newline="") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == list(sv.HORIZON_COLUMNS) and len(rows) == 5
    assert json.loads((tmp_path / sv.REPORT).read_text())["bbox"] == list(BBOX)
