"""The map preparation step by step, without QGIS: the synthetic basin from start to end."""

import base64
import json
import os
import re
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline import cli
from rffm_data_pipeline.maps import project_file
from rffm_data_pipeline.maps.grid import NODATA, Grid, Lattice, read_ascii, write_ascii
from rffm_data_pipeline.maps.preview import EMPTY, preview
from rffm_data_pipeline.maps.steps import Project, StepError, list_projects, new_project
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.package import verify_package

GOLDEN = Path(__file__).parent / "data" / "synthetic_expected.json"


@pytest.fixture
def basin(tmp_path):
    return write_basin(tmp_path / "basin")


def run_until(folder, last):
    for name in list(Project(folder).steps):
        Project(folder).run(name)
        if name == last:
            return Project(folder)
    raise AssertionError(last)


def states(folder):
    project = Project(folder)
    return {name: project.status(name)[0] for name in project.steps}


def test_all_steps_give_the_maps_of_prepare(basin):
    project = run_until(basin, "package")
    assert set(states(basin).values()) == {"done"}
    golden = json.loads(GOLDEN.read_text())["maps"]  # made with QGIS
    for name, expected in golden.items():
        values = read_ascii(project.path_of(name)).data
        values = values[~np.isnan(values)]
        assert values.size == expected["cells"], name
        for key in ("min", "max", "mean"):
            assert getattr(values, key)() == pytest.approx(expected[key], rel=1e-6), (name, key)
    assert verify_package(basin / "run") == []
    assert project.done["package"]["info"]["config"] == "run/wetspa.json"


def test_a_step_waits_for_the_ones_before(basin):
    assert states(basin)["inputs"] == "todo"
    with pytest.raises(StepError, match="cannot run yet. First: Fill sinks"):
        run_until(basin, "inputs").run("flowdir")
    with pytest.raises(StepError, match="unknown step"):
        Project(basin).run("prepare")


def test_what_must_be_done_again(basin):
    run_until(basin, "soil")
    Project(basin).run("streams", {"terrain.stream_threshold": 30})
    now = states(basin)
    assert now["streams"] == "done" and now["subcatchments"] == "outdated"
    assert now["slope"] == "outdated" and now["thiessen"] == now["soil"] == "done"
    # another soil map does not touch what comes from the elevation
    soil = basin / "data" / "soil.asc"
    os.utime(soil, ns=(1, 1))
    now = states(basin)
    assert now["inputs"] == "outdated" and now["fill"] == "done" and now["soil"] == "outdated"
    Project(basin).run("soil")
    assert states(basin)["soil"] == "done"
    (basin / "maps" / "elevation.asc").unlink()
    now = states(basin)
    assert now["fill"] == "outdated" and now["flowdir"] == "waiting"


def test_choices_lie_over_the_settings_file(basin):
    before = (basin / "maps.toml").read_text()
    run_until(basin, "flowacc")
    Project(basin).run("outlet", {"terrain.outlet": [500915, 4500615], "terrain.outlet_snap": 2})
    assert (basin / "maps.toml").read_text() == before
    assert project_file.read_choices(basin / "maps.toml")["terrain.outlet"] == [500915.0, 4500615.0]
    smaller = Project(basin)
    assert smaller.config.terrain.outlet == (500915.0, 4500615.0)
    cells = int(read_ascii(basin / "maps" / "mask.asc").valid.sum())
    Project(basin).run("outlet", {"terrain.outlet": None, "terrain.outlet_snap": None})
    assert not (basin / "maps.choices.json").exists()
    assert read_ascii(basin / "maps" / "mask.asc").valid.sum() == 4578 > cells


@pytest.mark.parametrize(
    ("step", "choices", "message"),
    [
        ("streams", {"terrain.stream_threshold": 0}, "at least 1"),
        ("streams", {"terrain.stream_threshold": "20"}, "give a number"),
        ("streams", {"terrain.stream_threshold": True}, "give a number"),
        ("streams", {"terrain.min_slope": 1}, "has no option"),
        ("streams", {"project.output_dir": "/tmp"}, "has no option"),
        ("outlet", {"terrain.outlet": [1]}, "one point"),
        ("outlet", {"terrain.outlet": [1, 2]}, "outside the grid"),
        ("inputs", {"inputs.soil": "../other/soil.asc"}, "outside|no file"),
        ("inputs", {"inputs.soil": "/etc/passwd"}, "in the folder of the project"),
        ("inputs", {"inputs.soil": "link.asc"}, "outside the folder"),
        ("inputs", {"translate.landuse": "../x"}, "choose one of"),
        ("forcing", {"forcing.start": "1 May"}, "a date such as"),
    ],
)
def test_wrong_choices(basin, tmp_path, step, choices, message):
    (tmp_path / "secret.asc").write_text("x")
    (basin / "link.asc").symlink_to(tmp_path / "secret.asc")
    run_until(basin, "outlet")
    with pytest.raises(StepError, match=message):
        Project(basin).run(step, choices)


def test_stations_in_another_coordinate_system(basin):
    run_until(basin, "slope")
    file = basin / "stations" / "precip.geojson"
    file.write_text(file.read_text().replace("EPSG::32631", "EPSG::4326"))
    if not _has_gdal():
        with pytest.raises(StepError, match="is in urn:ogc:def:crs:EPSG::4326"):
            Project(basin).run("thiessen")


def _has_gdal():
    try:
        import osgeo.gdal  # noqa: F401
    except ImportError:
        return False
    return True


def test_a_failed_step_is_not_done(basin):
    run_until(basin, "outlet")
    Project(basin).run("streams")
    with pytest.raises(StepError, match="smaller threshold"):
        Project(basin).run("streams", {"terrain.stream_threshold": 1e9})
    assert states(basin)["streams"] == "todo"


def test_new_project_from_a_folder_with_maps(basin, tmp_path):
    (basin / "maps.toml").unlink()
    found = list_projects(tmp_path)
    assert found["projects"] == [] and found["folders"][0]["path"] == "basin"
    assert "data/elevation.asc" in found["folders"][0]["files"]
    choices = {
        "project.name": 'My "first" basin',
        "project.crs": "EPSG:32631",
        "inputs.elevation": "data/elevation.asc",
        "inputs.landuse": "data/landuse.asc",
        "inputs.soil": "data/soil.asc",
    }
    with pytest.raises(StepError, match="Elevation map: choose"):
        new_project(basin, {"project.crs": "EPSG:32631"})
    with pytest.raises(StepError, match="EPSG code"):
        new_project(basin, {**choices, "project.crs": "UTM 31"})
    assert not (basin / "maps.toml").exists()
    assert new_project(basin, choices).config.name == 'My "first" basin'
    with pytest.raises(StepError, match="already has"):
        new_project(basin, choices)
    run_until(basin, "fill")
    Project(basin).run("flowdir")
    Project(basin).run("flowacc")
    outlet = {"terrain.outlet": Project(basin).done["flowacc"]["info"]["largest"]}
    Project(basin).run("outlet", outlet)
    Project(basin).run("thiessen", {"inputs.stations.p": "stations/precip.geojson"})
    series = {
        "forcing.start": "2001-01-01",
        "forcing.end": "2001-01-31",
        "forcing.precipitation.series": "series/precip_hourly.csv",
        "forcing.precipitation.layout": "long",
        "forcing.discharge.0.series": "series/discharge_hourly.csv",
        "forcing.discharge.0.layout": "wide",
        "forcing.discharge.0.station": "Q_outlet",
    }
    Project(basin).run("forcing", series)
    assert Project(basin).done["forcing"]["facts"][1] == ["Time steps", "31 of 24 h"]
    [entry] = list_projects(tmp_path)["projects"]
    assert entry["path"] == "basin/maps.toml" and entry["done"] == 7 and entry["steps"] == 16


def test_command_line(basin, tmp_path, capsys):
    out, failure = tmp_path / "out.json", tmp_path / "failure.json"
    args = ["step", str(basin), "-o", str(out), "--failure", str(failure)]
    assert cli.main([*args[:2], "flowdir", *args[2:]]) == 1
    assert "cannot run yet" in json.loads(failure.read_text())["error"]
    assert not out.exists()
    assert cli.main([*args[:2], "inputs", *args[2:]]) == 0
    data = json.loads(out.read_text())
    assert (data["format"], data["schema"], data["step"]) == ("rffm-map-step", 1, "inputs")
    assert [p["name"] for p in data["previews"]] == [
        "input_elevation", "input_landuse", "input_soil",
    ]  # fmt: skip
    assert str(tmp_path) not in out.read_text()  # no names of folders on this computer
    choices = tmp_path / "choices.json"
    choices.write_text("{}")
    assert cli.main([*args[:2], "fill", *args[2:], "--choices", str(choices)]) == 0
    assert cli.main([*args[:2], "look", *args[2:], "--map", "elevation"]) == 0
    [shown] = json.loads(out.read_text())["previews"]
    assert shown["name"] == "elevation" and shown["unit"] == "m"
    assert cli.main([*args[:2], "look", *args[2:], "--map", "../../secret"]) == 1
    assert re.search(r"done +fill +Fill sinks", capsys.readouterr().out)


def numbers(p):
    return np.frombuffer(base64.b64decode(p["data"]), "<u2").reshape(p["height"], p["width"])


def test_preview_keeps_values_rivers_and_holes():
    lat = Lattice(1000, 700, 0.0, 0.0, 30.0)
    values = np.add.outer(np.arange(700.0), np.arange(1000.0))
    values[:300, :300] = np.nan
    p = preview("elevation", Grid(values, lat))
    assert (p["block"], p["width"], p["height"]) == (3, 334, 234)
    got = numbers(p)
    assert got[0, 0] == EMPTY
    value = p["min"] + got[200, 200] * (p["max"] - p["min"]) / 65534
    assert value == pytest.approx(601 + 601, abs=0.02)
    river = np.full(lat.shape, NODATA)
    river[:, 500] = 7
    thin = numbers(preview("link", Grid(river, lat), "classes", lines=True))
    assert (thin[:, 500 // 3] == 7).all() and (thin == 7).sum() == 234


def test_preview_of_an_empty_and_a_constant_map(tmp_path):
    lat = Lattice(5, 4, 0.0, 0.0, 1.0)
    empty = preview("x", Grid(np.full(lat.shape, np.nan), lat))
    assert empty["min"] is None and (numbers(empty) == EMPTY).all()
    write_ascii(tmp_path / "c.asc", Grid(np.full(lat.shape, 3.5), lat))
    flat = preview("x", read_ascii(tmp_path / "c.asc"))
    assert flat["min"] == flat["max"] == 3.5 and (numbers(flat) == 0).all()
