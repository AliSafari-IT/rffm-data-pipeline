"""Tables per subbasin, their averages, and the data that all models share."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline import cli
from rffm_data_pipeline.maps import zones
from rffm_data_pipeline.maps.grid import Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.steps import Project, StepError
from rffm_data_pipeline.maps.synthetic import write_basin

#: Written by legacy/source/mean.f90 of rffm-wetspa from the maps of the synthetic basin.
MEAN_F90 = Path(__file__).parent / "data" / "synthetic_mean_f90.txt"


@pytest.fixture(scope="module")
def prepared(tmp_path_factory):
    folder = write_basin(tmp_path_factory.mktemp("basin") / "basin")
    for name, step in Project(folder).steps.items():
        if name != "package" and not step.optional:
            Project(folder).run(name)
    return folder


@pytest.fixture
def basin(prepared, tmp_path):
    import shutil

    return Path(shutil.copytree(prepared, tmp_path / "basin"))  # with the times of the files


def rows_of(path):
    with open(path, newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file))


def numbers(rows, key):
    return np.array([float(r[key]) if r[key] else np.nan for r in rows])


def test_zones_leave_out_cells_without_a_value():
    labels = np.array([[1, 1, 2], [0, 3, 2]])
    values = np.array([[1.0, 3.0, np.nan], [9.0, np.nan, 5.0]])
    assert zones.count(labels, 3).tolist() == [2, 2, 1]
    np.testing.assert_array_equal(zones.mean(labels, values, 3), [2, 5, np.nan])
    np.testing.assert_array_equal(
        zones.extremes(labels, values, 3), [[1, 5, np.nan]] + [[3, 5, np.nan]]
    )
    assert zones.largest_cell(labels, values, 3).tolist() == [1, 5, -1]
    classes, share = zones.shares(labels, np.array([[4, 7, 4], [4, 7, 7]]), 3)
    assert classes.tolist() == [4, 7] and share.tolist() == [[0.5, 0.5], [0.5, 0.5], [0, 1]]


def test_averages_are_those_of_mean_f90(basin):
    old = np.genfromtxt(MEAN_F90, skip_header=1, delimiter=[7] + 12 * [8] + 3 * [7] + [8, 8, 9])
    new = np.loadtxt(basin / "maps" / "mean.txt", skiprows=1)
    assert new.shape == old.shape == (8, 19)
    # Not the stations, 13 to 15: mean.f90 compares a number of cells with the number of a
    # station there, and does not take the station with the most cells, as it means to.
    same = [c for c in range(19) if c not in (13, 14, 15)]
    np.testing.assert_allclose(new[:, same], old[:, same], atol=0.00101)  # it adds in real(4)
    head = [p.read_text().splitlines()[0] for p in (basin / "maps" / "mean.txt", MEAN_F90)]
    assert head[0] == head[1]
    assert (new[:, 16] > 0).any()  # there are towns in the test


def test_table_of_subbasins(basin):
    rows = rows_of(basin / "maps" / "subbasins.csv")
    sheds = read_ascii(basin / "maps" / "watershed.asc")
    area, above = numbers(rows, "area_km2"), numbers(rows, "upstream_km2")
    assert area.sum() == pytest.approx(sheds.valid.sum() * sheds.lattice.cell_area / 1e6)
    follows = numbers(rows, "flows_to")
    for s in range(len(rows)):  # the area above an outlet is its own and that of all before it
        assert above[s] == pytest.approx(area[s] + above[follows == s + 1].sum())
    assert np.isnan(follows).sum() == 1 and above.max() == pytest.approx(area.sum())
    for kind in ("landuse_", "soil_"):
        columns = [k for k in rows[0] if k.startswith(kind)]
        total = sum(numbers(rows, k) for k in columns)
        np.testing.assert_allclose(total, 100, rtol=1e-5)
    stations = read_ascii(basin / "maps" / "thiessen_p.asc").as_float()
    for s, row in enumerate(rows, 1):
        cells = np.bincount(stations[sheds.as_float() == s].astype(int))
        assert int(row["station_p"]) == cells.argmax()
        assert float(row["longest_path_km"]) >= 0


def test_shared_data_agree_with_the_station_tables(basin):
    folder = basin / "basin-data"
    about = json.loads((folder / "basin.json").read_text())
    assert (about["format"], about["schema"], about["subbasins"]) == ("rffm-basin-data", 1, 8)
    for name, entry in about["files"].items():
        assert hashlib.sha256((folder / name).read_bytes()).hexdigest() == entry["sha256"]
    rows = rows_of(folder / "catchment.csv")
    assert len(rows) == about["steps"] == 31 and rows[0]["time"] == "2001-01-01T00:00"
    # The rain of the catchment by hand: each cell has the rain of its station.
    stations = read_ascii(basin / "maps" / "thiessen_p.asc")
    used = stations.data[stations.valid].astype(int)
    rain = np.loadtxt(basin / "forcing" / "P.txt", skiprows=1)[:, 4:]
    by_hand = np.array([day[used - 1].mean() for day in rain])
    np.testing.assert_allclose(numbers(rows, "precipitation_mm"), by_hand, rtol=1e-4, atol=1e-6)
    flow = numbers(rows, "flow_m3s")
    assert np.isnan(flow).sum() == 2  # no -999 in the shared data
    np.testing.assert_allclose(numbers(rows, "flow_mm"), flow * 86.4 / about["area_km2"], rtol=1e-4)
    per_subbasin = rows_of(folder / "precipitation_subbasins.csv")
    assert list(per_subbasin[0]) == ["time", *map(str, range(1, 9))]


def dates(*ends):
    keys = ("calibration_start", "calibration_end", "validation_start", "validation_end")
    return {f"periods.{k}": e for k, e in zip(keys, ends, strict=False)}


def test_periods(basin):
    project = Project(basin)
    assert "no calibration and validation periods" in project.done["basin_data"]["notes"][0]
    project.run("basin_data", dates("2001-01-05", "2001-01-15", "2001-01-16", "2001-01-31"))
    about = json.loads((basin / "basin-data" / "basin.json").read_text())
    expected = {
        "calibration": ["2001-01-05", "2001-01-15"],
        "validation": ["2001-01-16", "2001-01-31"],
    }
    assert about["periods"] == project.done["basin_data"]["info"]["periods"] == expected
    [table] = project.shown_tables
    assert [r[0] for r in table["rows"]] == ["Whole record", "Calibration", "Validation"]
    assert table["rows"][1][1] == pytest.approx(11 / 365.25)


@pytest.mark.parametrize(
    ("ends", "message"),
    [
        (("2001-01-05",), "first and the last day of the calibration"),
        (("2001-01-15", "2001-01-05"), "ends before it starts"),
        (("2000-01-15", "2001-01-05"), "must lie inside the series"),
        (("2001-01-02", "2001-01-10", "2001-01-10", "2001-01-20"), "days in common"),
    ],
)
def test_wrong_periods(basin, ends, message):
    with pytest.raises(StepError, match=message):
        Project(basin).run("basin_data", dates(*ends))


def test_average_of_another_map(basin):
    grid = read_ascii(basin / "data" / "elevation.asc")
    write_ascii(basin / "data" / "double.asc", Grid(grid.as_float() * 0 + 7.5, grid.lattice))
    Project(basin).run("averages", {"averages.map": "data/double.asc"})
    assert set(numbers(rows_of(basin / "maps" / "averages.csv"), "own_map")) == {7.5}


def test_tables_in_the_results_file(basin, tmp_path):
    out = tmp_path / "out.json"
    assert cli.main(["step", str(basin), "averages", "-o", str(out)]) == 0
    data = json.loads(out.read_text())
    [table] = data["tables"]
    assert table["per_subbasin"] and table["total"] == len(table["rows"]) == 8
    assert len(table["columns"]) == len(table["rows"][0])
    assert [p["name"] for p in data["previews"]] == ["watershed"]
    args = ["step", str(basin), "look", "-o", str(out), "--map", "subbasins"]
    assert cli.main(args) == 0
    data = json.loads(out.read_text())
    assert [t["name"] for t in data["tables"]] == ["subbasins"]
    groups = [s["group"] for s in data["project"]["steps"]]
    assert all(groups) and len(dict.fromkeys(groups)) == sum(
        a != b for a, b in zip(["", *groups], groups, strict=False)
    )


def test_days_of_the_series(basin):
    toml = basin / "maps.toml"
    text = toml.read_text().replace('end = "2001-01-31"', 'end = "2001-01-31T00:00"')
    toml.write_text(text)
    about = Project(basin).describe()
    january = ["2001-01-01", "2001-01-31"]
    assert about["series"] == {
        "series/discharge_hourly.csv": january,
        "series/pet_daily.csv": january,
        "series/precip_hourly.csv": january,
        "series/temperature": january,
        # On their own nothing says that their values are stamped at the start.
        "series/temperature/1001.csv": ["2001-01-01", "2001-01-30"],
        "series/temperature/1002.csv": ["2001-01-01", "2001-01-30"],
    }
    [forcing] = [s for s in about["steps"] if s["name"] == "forcing"]
    # A field for a day cannot show a time.
    assert [o["value"] for o in forcing["options"][:2]] == january

    # A file is read again when it changed, and not otherwise.
    pet = basin / "series" / "pet_daily.csv"
    kept = basin / "maps" / ".steps" / "series.json"
    kept.write_text(kept.read_text().replace("2001-01-31", "2001-01-30"))
    pet.write_text("\n".join(pet.read_text().splitlines()[:11]) + "\n")
    again = Project(basin).describe()["series"]
    assert again["series/pet_daily.csv"] == ["2001-01-01", "2001-01-10"]
    assert again["series/precip_hourly.csv"] == ["2001-01-01", "2001-01-30"]


def test_the_last_day_is_whole_with_hourly_steps(basin):
    toml = basin / "maps.toml"
    text = toml.read_text().replace("dt_hours = 24", "dt_hours = 1")
    text = text.replace('series = "series/pet_daily.csv"', 'series = "series/pet_hourly.csv"')
    text = text.replace('series = "series/temperature"', 'series = "series/temperature_hourly"')
    toml.write_text(text)
    hours = np.arange("2001-01-01T01", "2001-02-01T01", dtype="datetime64[h]")
    rows = [f"{h},0.1,0.1" for h in np.datetime_as_string(hours, unit="m")]
    (basin / "series" / "pet_hourly.csv").write_text("\n".join(["time,1001,1002", *rows]))
    folder = basin / "series" / "temperature_hourly"
    folder.mkdir()
    for old in (basin / "series" / "temperature").iterdir():
        rows = [f"{h},4" for h in np.datetime_as_string(hours - np.timedelta64(1, "h"), unit="m")]
        (folder / old.name).write_text("\n".join(["time,value", *rows]))
    project = Project(basin)
    project.run("forcing")
    project.run("basin_data", dates("2001-01-05", "2001-01-15", "2001-01-16", "2001-01-31"))
    about = json.loads((basin / "basin-data" / "basin.json").read_text())
    assert about["steps"] == 31 * 24 and about["last_row"] == "2001-01-31T23:00"
    assert about["periods"]["validation"] == ["2001-01-16", "2001-01-31"]


def test_days_of_the_gauge_of_the_project(basin):
    file = basin / "series" / "discharge_hourly.csv"
    lines = file.read_text().splitlines()
    rows = [f"{r},{'' if r < '2001-01-10' else 1}" for r in lines[1:]]
    file.write_text("\n".join([f"{lines[0]},Q_late", *rows]) + "\n")

    def days():
        return Project(basin).describe()["series"]["series/discharge_hourly.csv"]

    assert days() == ["2001-01-01", "2001-01-31"]
    toml = basin / "maps.toml"
    toml.write_text(toml.read_text().replace('station = "Q_outlet"', 'station = "Q_late"'))
    assert days() == ["2001-01-10", "2001-01-31"]
    # Also when another table names the same file first.
    text = toml.read_text().replace("series/pet_daily.csv", "series/discharge_hourly.csv")
    toml.write_text(text)
    assert days() == ["2001-01-10", "2001-01-31"]
