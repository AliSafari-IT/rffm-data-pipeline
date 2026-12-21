import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.forcing import ForcingConfig, ForcingError, build_forcing
from rffm_data_pipeline.forcing.idw import read_gridded, weights
from rffm_data_pipeline.maps.config import ConfigError
from rffm_data_pipeline.maps.grid import NODATA, Grid, Lattice, write_ascii

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def test_weights_basic():
    cells = np.array([[0.0, 0.0], [1.0, 0.0], [5.0, 0.0], [100.0, 0.0]])
    st = np.array([[0.0, 0.0], [2.0, 0.0]])
    w, fallback = weights(cells, st, power=2.0)
    np.testing.assert_allclose(w.sum(axis=1), 1.0)
    np.testing.assert_allclose(w[0], [1, 0])  # on a station
    np.testing.assert_allclose(w[1], [0.5, 0.5])  # halfway
    # 5 m from A, 3 m from B: weights 1/25 and 1/9
    np.testing.assert_allclose(w[2], np.array([1 / 25, 1 / 9]) / (1 / 25 + 1 / 9))
    assert fallback == 0

    w, fallback = weights(cells, st, power=1.0, radius=4.0)
    np.testing.assert_allclose(w[2], [0, 1])  # only B within 4 m
    np.testing.assert_allclose(w[3], [0, 1])  # none within: the nearest
    assert fallback == 1

    w, _ = weights(cells, st, power=2.0, max_stations=1)
    np.testing.assert_allclose(w, [[1, 0], [1, 0], [0, 1], [0, 1]])


def project_with_mask(tmp_path, idw_toml):
    project = tmp_path / "p"
    shutil.copytree(EXAMPLE, project, ignore=shutil.ignore_patterns("maps"))
    # A 4 x 3 grid around the three precipitation stations, one cell outside the basin.
    lat = Lattice(4, 3, 500000.0, 4500600.0, 600.0)
    mask = np.ones((3, 4), dtype=np.int64)
    mask[2, 0] = NODATA
    write_ascii(project / "maps" / "mask.asc", Grid(mask, lat))
    toml = project / "maps.toml"
    text = toml.read_text().replace(
        "[forcing.pet]", f"[forcing.precipitation.idw]\n{idw_toml}\n\n[forcing.pet]", 1
    )
    toml.write_text(text)
    return project, lat


def test_idw_grids_of_synthetic_project(tmp_path):
    project, lat = project_with_mask(tmp_path, "power = 2")
    result = build_forcing(project, tmp_path / "f")
    assert "P_idw.bsq" in result.tables
    bands, glat = read_gridded(result.tables["P_idw.bsq"])
    assert glat.same_as(lat)
    assert bands.shape == (31, 3, 4)
    assert np.isnan(bands[:, 2, 0]).all() and np.isfinite(bands[:, :2, :]).all()

    p = np.loadtxt(result.output_dir / "P.txt", skiprows=1)[:, 4:]
    # Each cell lies between the smallest and largest station value of the step.
    inside = bands[:, np.isfinite(bands[0])]
    assert (inside >= p.min(axis=1, keepdims=True) - 1e-4).all()
    assert (inside <= p.max(axis=1, keepdims=True) + 1e-4).all()

    info = json.loads(result.manifest.read_text())["tables"]["P.txt"]["idw"]
    assert info["cells"] == 11 and info["bands"] == 31 and info["power"] == 2.0
    assert abs(sum(info["station_shares"].values()) - 1) < 1e-3
    # The areal mean equals the mean of the grid cells.
    np.testing.assert_allclose(info["areal_mean"], np.nanmean(bands), rtol=1e-5)
    hdr = (result.output_dir / "P_idw.hdr").read_text()
    assert "LAYOUT BSQ" in hdr and "NBANDS 31" in hdr and "ULXMAP 500300.0" in hdr


def test_idw_radius_nearest_and_thiessen_shares(tmp_path):
    project, lat = project_with_mask(tmp_path, 'radius = 1.0\nfile = "rain.bsq"')
    write_ascii(project / "maps" / "thiessen_p.asc", Grid(np.full((3, 4), 2), lat))
    result = build_forcing(project, tmp_path / "f")
    info = result.report["tables"]["P.txt"]["idw"]
    # Station 1001 sits on a cell centre; no other cell has a station within 1 m.
    assert info["cells_nearest_fallback"] == 10
    assert info["thiessen_shares"] == {"1": 0.0, "2": 1.0, "3": 0.0}
    bands, _ = read_gridded(result.output_dir / "rain.bsq")
    p = np.loadtxt(result.output_dir / "P.txt", skiprows=1)[:, 4:]
    # Every cell holds the value of one station (its nearest).
    for k in range(31):
        assert set(np.round(bands[k][np.isfinite(bands[k])], 3)) <= set(np.round(p[k], 3))


def test_idw_config_errors(tmp_path):
    project, _ = project_with_mask(tmp_path, "power = 0")
    with pytest.raises(ConfigError, match="power"):
        ForcingConfig.load(project)
    project, _ = project_with_mask(tmp_path / "b", "colour = 1")
    with pytest.raises(ConfigError, match="unknown keys: colour"):
        ForcingConfig.load(project)
    project, _ = project_with_mask(tmp_path / "c", 'file = "P.txt"')
    with pytest.raises(ConfigError, match="data extension|same file twice"):
        ForcingConfig.load(project)
    project, _ = project_with_mask(tmp_path / "d", "max_stations = 0")
    with pytest.raises(ConfigError, match="max_stations"):
        ForcingConfig.load(project)
    project, _ = project_with_mask(tmp_path / "e", 'grid = "maps/none.asc"')
    with pytest.raises(ForcingError, match="no model grid"):
        build_forcing(project, tmp_path / "f")
