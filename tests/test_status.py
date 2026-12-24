"""rffm-maps status: the project readiness check and status.json."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.forcing.config import ForcingConfig
from rffm_data_pipeline.maps.config import ConfigError
from rffm_data_pipeline.maps.grid import Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.status import project_status, text_report

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _edit(folder: Path, old: str, new: str) -> None:
    path = folder / "maps.toml"
    text = path.read_text()
    assert old in text, old
    path.write_text(text.replace(old, new, 1))


def _errors(status: dict) -> list[str]:
    return [f"{p['section']}: {p['message']}" for p in status["problems"] if p["level"] == "error"]


def _warnings(status: dict) -> list[str]:
    return [
        f"{p['section']}: {p['message']}" for p in status["problems"] if p["level"] == "warning"
    ]


def test_synthetic_project_is_ready(tmp_path, capsys):
    out = tmp_path / "status.json"
    assert main(["status", str(REPO / "examples" / "synthetic"), "-o", str(out)]) == 0
    text = capsys.readouterr().out
    assert "Project synthetic (EPSG:32631, dt 24 h): READY" in text
    assert "forcing window inside: yes" in text
    status = json.loads(out.read_text())
    assert status["schema"] == 1 and status["status"] == "ready" and status["ready"]
    assert status["problems"] == []
    assert status["project"] == {
        "name": "synthetic",
        "description": "Synthetic 60 x 80 basin, January 2001, for tests and CI",
        "crs": "EPSG:32631",
        "dt_hours": 24,
        "vertical_datum": None,
        "model": "wetspa",
    }
    layers = {g["name"]: g for g in status["grids"]["layers"]}
    assert set(layers) == {"elevation", "landuse", "soil"}
    assert all(g["present"] and g["aligned"] and g["nodata_holes"] == 0 for g in layers.values())
    assert [s["key"] for s in status["stations"]] == ["e", "p"]
    tables = {t["file"]: t for t in status["forcing"]["tables"]}
    assert list(tables) == ["P.txt", "PET.txt", "T.txt", "Q.txt"]
    assert tables["P.txt"]["stations"] == 3 and tables["P.txt"]["qc_passed"]
    assert tables["P.txt"]["missing_steps"] == tables["P.txt"]["filled"] == 2
    assert tables["P.txt"]["gaps_left"] == 0
    assert tables["Q.txt"]["gaps_left"] == 2  # Q is not filled
    assert status["forcing"]["window"] == {
        "start": "2001-01-01T00:00",
        "end": "2001-02-01T00:00",
        "dt_hours": 24,
        "steps": 31,
    }
    assert status["period"]["common"] == ["2001-01-01T00:00", "2001-02-01T00:00"]
    assert status["period"]["window_inside"]


def test_default_output_is_beside_maps_toml(basin, capsys):
    assert main(["status", str(basin)]) == 0
    assert json.loads((basin / "status.json").read_text())["ready"]
    assert main(["status", str(basin / "maps.toml"), "-o", "-"]) == 0
    assert "written" not in capsys.readouterr().out.splitlines()[-1]


def test_water_balance_with_a_catchment_area(basin):
    _edit(basin, 'station = "Q_outlet"\n', 'station = "Q_outlet"\narea_km2 = 2.0\n')
    wb = next(t for t in project_status(basin)["forcing"]["tables"] if t["file"] == "Q.txt")
    wb = wb["water_balance"]
    assert wb["area_km2"] == 2.0 and wb["area_from"] == "area_km2"
    assert wb["runoff_ratio"] is not None and wb["p_mm"] > 0


def test_crs_is_required_as_an_epsg_code(basin, capsys):
    _edit(basin, 'crs = "EPSG:32631"\n', "")
    assert main(["status", str(basin), "-o", "-"]) == 1
    assert "NOT READY" in capsys.readouterr().out
    assert any("needs 'crs'" in e for e in _errors(project_status(basin)))

    _edit(basin, 'model = "wetspa"\n', 'model = "wetspa"\ncrs = "UTM 31N"\n')
    assert any("not an EPSG code" in e for e in _errors(project_status(basin)))

    _edit(basin, 'crs = "UTM 31N"\n', "crs = 32631\n")
    status = project_status(basin)
    assert status["ready"] and status["project"]["crs"] == "EPSG:32631"


def test_missing_grid_and_station_layer(basin):
    (basin / "data" / "landuse.asc").unlink()
    (basin / "stations" / "pet.geojson").unlink()
    status = project_status(basin)
    assert status["status"] == "not_ready"
    landuse = next(g for g in status["grids"]["layers"] if g["name"] == "landuse")
    assert not landuse["present"] and landuse["aligned"] is False
    errors = _errors(status)
    assert any(e.startswith("grids: landuse") for e in errors)
    assert any("station layer e" in e for e in errors)
    report = text_report(status)
    assert "landuse     data/landuse.asc         NO" in report


def test_misaligned_grid_warns_and_fails_in_strict_mode(basin):
    soil = read_ascii(basin / "data" / "soil.asc")
    shifted = replace(soil.lattice, xll=soil.lattice.xll + 15.0, header_text=("", ""))
    write_ascii(basin / "data" / "soil.asc", Grid(soil.data, shifted))
    status = project_status(basin)
    assert status["status"] == "warnings" and status["ready"]
    soil_info = next(g for g in status["grids"]["layers"] if g["name"] == "soil")
    assert soil_info["present"] and not soil_info["aligned"]
    assert any(
        "soil is off the elevation grid and will be resampled" in w for w in _warnings(status)
    )

    _edit(basin, 'crs = "EPSG:32631"\n', 'crs = "EPSG:32631"\nstrict = true\n')
    status = project_status(basin)
    assert status["status"] == "not_ready"
    assert any("soil is off the elevation grid:" in e for e in _errors(status))


def test_nodata_holes_warn(basin):
    lu = read_ascii(basin / "data" / "landuse.asc")
    data = lu.data.copy()
    data[40, 30] = -9999
    write_ascii(basin / "data" / "landuse.asc", Grid(data, lu.lattice))
    status = project_status(basin)
    assert any("landuse: 1 NODATA cell(s)" in w for w in _warnings(status))


def test_missing_series_and_no_forcing(basin):
    (basin / "series" / "pet_daily.csv").unlink()
    status = project_status(basin)
    pet = next(t for t in status["forcing"]["tables"] if t["file"] == "PET.txt")
    assert not pet["present"]
    assert any("PET.txt: no series series/pet_daily.csv" in e for e in _errors(status))

    text = (basin / "maps.toml").read_text()
    (basin / "maps.toml").write_text(text[: text.index("# Forcing tables")])
    status = project_status(basin)
    assert status["forcing"] is None
    assert _errors(status) == ["forcing: no [forcing] section: no P, PET, T or Q tables"]


def test_window_outside_the_series(basin):
    _edit(basin, 'end = "2001-01-31"', 'end = "2001-02-05"')
    status = project_status(basin)
    assert status["status"] == "not_ready"
    assert any("P.txt" in e and "still missing after filling" in e for e in _errors(status))
    assert status["period"]["window_inside"] is False
    assert any("is not inside the common period" in w for w in _warnings(status))
    assert "forcing window inside: NO" in text_report(status)


def test_broken_toml_and_missing_config(tmp_path):
    status = project_status(tmp_path)
    assert status["status"] == "not_ready" and "no configuration file" in _errors(status)[0]
    (tmp_path / "maps.toml").write_text("[project\n")
    assert project_status(tmp_path)["problems"][0]["section"] == "project"


def test_dt_hours_from_project(basin):
    assert ForcingConfig.load(basin).dt_hours == 24
    _edit(basin, "[forcing]", "[forcing]\ndt_hours = 1")
    with pytest.raises(ConfigError, match="differs from project.dt_hours"):
        ForcingConfig.load(basin)
    assert any("differs" in e for e in _errors(project_status(basin)))
    _edit(basin, "dt_hours = 24\n", "")
    _edit(basin, "dt_hours = 1", "")
    with pytest.raises(ConfigError, match="needs 'dt_hours'"):
        ForcingConfig.load(basin)
    _edit(basin, 'model = "wetspa"\n', 'model = "wetspa"\ndt_hours = 0\n')
    with pytest.raises(ConfigError, match="project.dt_hours must be"):
        ForcingConfig.load(basin)


def test_raw_period_in_forcing_json(basin, tmp_path):
    from rffm_data_pipeline.forcing import build_forcing

    report = build_forcing(basin, tmp_path / "out").report
    p = report["tables"]["P.txt"]["columns"][0]
    # hourly totals stamped at the end of their hour: the first covers 00:00-01:00
    assert p["raw_period"] == ["2001-01-01T00:00", "2001-02-01T00:00"]
    assert report["tables"]["Q.txt"]["raw_period"][0] == "2001-01-01T00:00"
    assert np.isfinite(p["total"])


def _move_stations(path: Path, dx: float, dy: float, crs: str | None = None) -> None:
    layer = json.loads(path.read_text())
    for f in layer["features"]:
        x, y = f["geometry"]["coordinates"][:2]
        f["geometry"]["coordinates"] = [x + dx, y + dy]
    if crs:
        layer["crs"] = {"type": "name", "properties": {"name": crs}}
    path.write_text(json.dumps(layer))


def test_station_layer_in_another_crs_is_an_error(basin):
    status = project_status(basin)
    p = next(s for s in status["stations"] if s["key"] == "p")
    assert p["points"] == 3 and p["near_grid"] == 3
    # lon/lat (or HRAP metres) coordinates against a UTM grid: nowhere near it
    _move_stations(basin / "stations" / "precip.geojson", -500000.0, -4500000.0)
    status = project_status(basin)
    assert status["status"] == "not_ready"
    p = next(s for s in status["stations"] if s["key"] == "p")
    assert p["near_grid"] == 0
    assert any("station layer p: none of its 3 points" in e for e in _errors(status))


def test_station_layer_declaring_its_crs(basin):
    _move_stations(basin / "stations" / "precip.geojson", -500000.0, -4500000.0, "EPSG:4326")
    status = project_status(basin)
    p = next(s for s in status["stations"] if s["key"] == "p")
    assert p["declared_crs"] == "EPSG:4326" and p["near_grid"] is None
    assert not any("station layer p" in e for e in _errors(status))
    assert not any("station layer p" in w for w in _warnings(status))
    idw = "[forcing.precipitation.idw]\n\n[forcing.precipitation]"
    _edit(basin, "[forcing.precipitation]", idw)
    status = project_status(basin)
    assert any("IDW in the forcing stage" in w for w in _warnings(status))
