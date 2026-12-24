"""Checks on the elevation map and the coordinate system (status, prepare), without GDAL."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps import prepare_maps
from rffm_data_pipeline.maps.config import ProjectConfig
from rffm_data_pipeline.maps.grid import Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.inputs import InputMapError, check_inputs, crs_text
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.status import project_status, text_report


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _messages(status: dict, level: str) -> list[str]:
    return [p["message"] for p in status["problems"] if p["level"] == level]


def test_lowest_and_highest_elevation(basin, tmp_path, capsys):
    values = read_ascii(basin / "data" / "elevation.asc").data
    toml = basin / "maps.toml"
    toml.write_text(
        toml.read_text().replace("[project]\n", '[project]\nvertical_datum = "EGM2008"\n', 1)
    )
    out = tmp_path / "status.json"
    assert main(["status", str(basin), "-o", str(out)]) == 0
    text = capsys.readouterr().out
    assert f"lowest {np.nanmin(values):.6g}, highest {np.nanmax(values):.6g}" in text
    assert "vertical datum EGM2008" in text
    status = json.loads(out.read_text())
    assert status["problems"] == []
    assert status["project"]["vertical_datum"] == "EGM2008"
    assert status["grids"]["elevation"] == {
        "min": pytest.approx(np.nanmin(values)),
        "max": pytest.approx(np.nanmax(values)),
        "unit": None,
        "bands": None,
        "data_type": None,
    }


@pytest.mark.parametrize(
    ("value", "message"), [(12.0, "the same value (12)"), (np.nan, "no cell has a value")]
)
def test_flat_or_empty_elevation_map_is_an_error(basin, value, message):
    path = basin / "data" / "elevation.asc"
    dem = read_ascii(path)
    write_ascii(path, dem.with_data(np.full(dem.data.shape, value)))
    assert any(message in e for e in _messages(project_status(basin), "error"))
    with pytest.raises(InputMapError):
        prepare_maps(basin)
    assert not (basin / "maps").exists()


def test_ascii_grid_without_a_position(basin):
    path = basin / "data" / "elevation.asc"
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join(ln for ln in lines if not ln.startswith(("xll", "yll"))))
    errors = _messages(project_status(basin), "error")
    assert any("elevation.asc: no georeference" in e for e in errors)
    text_report(project_status(basin))


def test_coordinates_that_look_like_degrees(basin):
    path = basin / "data" / "elevation.asc"
    dem = read_ascii(path)
    lat = replace(dem.lattice, xll=5.0, yll=50.0, cellsize=0.0003, header_text=("", ""))
    write_ascii(path, Grid(dem.data, lat))
    check = check_inputs(ProjectConfig.load(basin))
    assert [f.level for f in check.findings] == ["warning"]
    assert "look like degrees" in check.findings[0].message
    assert any("look like degrees" in w for w in _messages(project_status(basin), "warning"))


def test_missing_elevation_map_is_reported_once(basin):
    (basin / "data" / "elevation.asc").unlink()
    status = project_status(basin)
    assert status["grids"]["elevation"] is None
    assert len([e for e in _messages(status, "error") if "elevation" in e]) == 1


def test_crs_text():
    assert crs_text(32631) == crs_text(" EPSG:32631 ") == "EPSG:32631"
    assert crs_text(None) is None and crs_text(True) is None and crs_text("") is None
