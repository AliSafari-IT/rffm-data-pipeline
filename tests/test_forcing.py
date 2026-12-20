"""Forcing tables: series readers, aggregation, gap filling, tables, the synthetic project."""

import json
import shutil
import struct
from pathlib import Path

import numpy as np
import pytest
from test_grid_tables import write_dbf

from rffm_data_pipeline import cli
from rffm_data_pipeline.forcing import ForcingConfig, ForcingError, build_forcing
from rffm_data_pipeline.forcing.series import (
    Series,
    SeriesError,
    parse_times,
    read_series,
    read_wetspa,
)
from rffm_data_pipeline.forcing.stations import Station, StationError, read_stations
from rffm_data_pipeline.forcing.steps import (
    StepError,
    Steps,
    fill_interpolate,
    fill_nearest,
    infer_interval,
    to_steps,
    write_station_table,
)
from rffm_data_pipeline.maps.config import ConfigError
from rffm_data_pipeline.maps.grid import Grid, Lattice, write_ascii

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"


def t(*texts):
    return parse_times(list(texts))


# -- series ---------------------------------------------------------------------------


def test_parse_times_iso_and_format():
    got = parse_times(["2001-01-02", "2001-01-02 13", "2001-01-02T13:30", "2001-01-02 13:30:00"])
    assert [str(x) for x in got] == [
        "2001-01-02T00:00",
        "2001-01-02T13:00",
        "2001-01-02T13:30",
        "2001-01-02T13:30",
    ]
    assert str(parse_times(["02/01/2001 06:00"], "%d/%m/%Y %H:%M")[0]) == "2001-01-02T06:00"
    with pytest.raises(SeriesError, match="time_format"):
        parse_times(["02/01/2001"])


def test_read_layouts(tmp_path):
    (tmp_path / "long.csv").write_text(
        "# comment\nStation;Time;Value\nA1;2001-01-01 01:00;1.5\nA1;2001-01-01 02:00;NA\n"
        "B2;2001-01-01 01:00;-9999\n"
    )
    long = read_series(tmp_path / "long.csv", "long", missing_values=[-9999], scale=2.0)
    assert set(long) == {"A1", "B2"}
    assert long["A1"].values[0] == 3.0 and np.isnan(long["A1"].values[1])
    assert np.isnan(long["B2"].values[0])

    (tmp_path / "wide.txt").write_text("year\tmonth\tday\tQ_out\n2001\t1\t2\t4\n2001\t1\t1\t3\n")
    wide = read_series(tmp_path / "wide.txt", "wide")
    assert list(wide) == ["Q_out"]
    assert [str(x)[:10] for x in wide["Q_out"].times] == ["2001-01-01", "2001-01-02"]
    assert list(wide["Q_out"].values) == [3.0, 4.0]  # sorted by time

    folder = tmp_path / "files"
    folder.mkdir()
    (folder / "1001.csv").write_text("date,v\n2001-01-01,1\n")
    (folder / "1002.txt").write_text("date v\n2001-01-01 2\n")
    files = read_series(folder, "files")
    assert {k: float(v.values[0]) for k, v in files.items()} == {"1001": 1.0, "1002": 2.0}

    (tmp_path / "P.txt").write_text("year month day hour 1 2\n2001 1 1 0 0.5 1\n2001 1 1 6 0 2\n")
    wet = read_wetspa(tmp_path / "P.txt", {1: "1001"})
    assert set(wet) == {"1001", "2"}
    assert str(wet["2"].times[1]) == "2001-01-01T06:00"


def test_wetspa_table_with_impossible_date(tmp_path):
    (tmp_path / "P.txt").write_text(
        "year\tmonth\tdate\thour\t1\n2011\t2\t28\t0\t1\n2011\t2\t29\t0  \t2\n"
    )
    with pytest.raises(SeriesError, match="data row 2: no such date 2011-02-29"):
        read_wetspa(tmp_path / "P.txt")


def test_series_errors(tmp_path):
    (tmp_path / "dup.csv").write_text("time,a\n2001-01-01,1\n2001-01-01,2\n")
    with pytest.raises(SeriesError, match="repeated time"):
        read_series(tmp_path / "dup.csv", "wide")
    (tmp_path / "bad.csv").write_text("time,a\n2001-01-01,x\n")
    with pytest.raises(SeriesError, match="not a number"):
        read_series(tmp_path / "bad.csv", "wide")
    (tmp_path / "notime.csv").write_text("when,a\n2001-01-01,1\n")
    with pytest.raises(SeriesError, match="no time column"):
        read_series(tmp_path / "notime.csv", "wide")
    with pytest.raises(SeriesError, match="needs a folder"):
        read_series(tmp_path / "bad.csv", "files")
    with pytest.raises(SeriesError, match="unknown layout"):
        read_series(tmp_path / "bad.csv", "excel")


# -- steps ----------------------------------------------------------------------------


def hourly(values, first="2001-01-01T01:00"):
    times = np.datetime64(first, "m") + np.arange(len(values)) * np.timedelta64(60, "m")
    return Series(times, np.array(values, dtype=float))


def test_steps_between():
    s = Steps.between("2001-01-01", "2001-01-03", 24)
    assert s.n == 3
    assert str(s.labels("end")[-1]) == "2001-01-04T00:00"
    with pytest.raises(StepError, match="whole number of steps"):
        Steps.between("2001-01-01", "2001-01-03 06:00", 24)
    with pytest.raises(StepError, match="before"):
        Steps.between("2001-01-03", "2001-01-01", 24)


def test_hourly_sums_to_days_with_end_stamps():
    steps = Steps.between("2001-01-01", "2001-01-02", 24)
    values = np.arange(48.0)
    series = hourly(values)  # stamped 01:00 … 00:00 (+2 days): ends of each hour
    assert infer_interval(series) == 60
    got, counts = to_steps(series, steps, 60, "end", "sum")
    assert list(counts) == [24, 24]
    assert got[0] == values[:24].sum() and got[1] == values[24:].sum()
    # Stamped at the start the same values shift by one hour: the last one falls outside.
    got, counts = to_steps(series, steps, 60, "start", "sum")
    assert list(counts) == [23, 24] and np.isnan(got[0])


def test_mean_coverage_auto_and_errors():
    steps = Steps.between("2001-01-01", "2001-01-01", 24)
    three = Series(
        np.datetime64("2001-01-01T00:00", "m") + np.arange(8) * np.timedelta64(180, "m"),
        np.array([1, 2, 3, np.nan, 5, 6, 7, 8.0]),
    )
    got, _ = to_steps(three, steps, 180, "start", "mean", min_coverage=1.0)
    assert np.isnan(got[0])
    got, _ = to_steps(three, steps, 180, "start", "mean", min_coverage=0.75)
    assert got[0] == pytest.approx(32 / 7)
    daily = Series(t("2001-01-01"), np.array([4.0]))
    got, _ = to_steps(daily, steps, 1440, "auto", "sum")  # a date names its day
    assert got[0] == 4.0
    with pytest.raises(StepError, match="not disaggregated"):
        to_steps(daily, Steps.between("2001-01-01", "2001-01-01", 1), 1440)
    with pytest.raises(StepError, match="line up"):
        to_steps(hourly([1, 2], "2001-01-01T00:30"), steps, 60, "end", "sum")
    with pytest.raises(StepError, match="multiple"):
        to_steps(daily, Steps.between("2001-01-01", "2001-01-01", 5), 120)


def test_fill_interpolate_and_nearest():
    row = np.array([1.0, np.nan, np.nan, 4.0, np.nan, np.nan, np.nan, np.nan, 9.0, np.nan])
    assert fill_interpolate(row, 2) == 2
    assert list(row[:4]) == [1, 2, 3, 4] and np.isnan(row[4:8]).all() and np.isnan(row[9])
    m = np.array([[1.0, np.nan, np.nan], [2.0, 2.0, np.nan], [3.0, 3.0, 3.0]])
    st = [Station("a", 1, 0, 0), Station("b", 2, 10, 0), Station("c", 3, 50, 0)]
    filled = fill_nearest(m, st)
    assert m.tolist() == [[1, 2, 3], [2, 2, 3], [3, 3, 3]]
    assert list(filled) == [2, 1, 0]
    with pytest.raises(StepError, match="coordinates"):
        fill_nearest(np.array([[np.nan]]), [Station("a", 1, np.nan, np.nan)])


def test_table_text_roundtrip(tmp_path):
    labels = Steps.between("2001-01-01", "2001-01-01 18:00", 6).labels("start")
    m = np.array([[0.0, 1.25, 2.0001, np.nan], [10.0, 0.5, 0.0, 3.0]])
    path = write_station_table(tmp_path / "P.txt", labels, m, ["1", "2"], decimals=3)
    lines = path.read_text().splitlines()
    assert lines[0] == "year\tmonth\tday\thour\t1\t2"
    assert lines[1] == "2001\t1\t1\t0\t0\t10"
    assert lines[2] == "2001\t1\t1\t6\t1.25\t0.5"
    assert lines[4] == "2001\t1\t1\t18\t-999\t3"
    back = read_wetspa(path)
    np.testing.assert_allclose(back["1"].values[:3], [0, 1.25, 2.0])


# -- stations -------------------------------------------------------------------------


def write_point_shapefile(path, points):
    records = b""
    for i, (x, y) in enumerate(points, start=1):
        content = struct.pack("<i2d", 1, x, y)
        records += struct.pack(">2i", i, len(content) // 2) + content
    header = struct.pack(">7i", 9994, 0, 0, 0, 0, 0, (100 + len(records)) // 2)
    header += struct.pack("<2i", 1000, 1) + struct.pack("<8d", 0, 0, 0, 0, 0, 0, 0, 0)
    path.write_bytes(header + records)


def test_read_stations_formats(tmp_path):
    shp = tmp_path / "precip.shp"
    write_point_shapefile(shp, [(10.0, 20.0), (30.0, 40.0)])
    write_dbf(tmp_path / "precip.dbf", [("ID", "N", 6), ("NR1", "N", 3)], [[1002, 2], [1001, 1]])
    st = read_stations(shp)
    assert [(s.id, s.column, s.x) for s in st] == [("1001", 1, 30.0), ("1002", 2, 10.0)]

    (tmp_path / "s.csv").write_text("id,nr1,x,y\nA,2,0,0\nB,1,5,5\n")
    assert [s.id for s in read_stations(tmp_path / "s.csv")] == ["B", "A"]
    st = read_stations(EXAMPLE / "stations" / "precip.geojson")
    assert [(s.id, s.column) for s in st] == [("1001", 1), ("1002", 2), ("1003", 3)]
    (tmp_path / "dup.csv").write_text("id,nr1,x,y\nA,1,0,0\nB,1,5,5\n")
    with pytest.raises(StationError, match="repeat"):
        read_stations(tmp_path / "dup.csv")
    (tmp_path / "none.csv").write_text("id,x,y\nA,0,0\nB,5,5\n")
    assert [s.column for s in read_stations(tmp_path / "none.csv")] == [1, 2]


# -- whole projects -------------------------------------------------------------------


@pytest.fixture
def built(tmp_path):
    return build_forcing(EXAMPLE, tmp_path / "forcing")


def rows(path):
    lines = path.read_text().splitlines()
    return lines[0].split("\t"), [ln.split("\t") for ln in lines[1:]]


def test_synthetic_forcing_tables(built):
    out = built.output_dir
    assert set(built.tables) == {"P.txt", "PET.txt", "T.txt", "Q.txt"}
    for name in built.tables:
        header, body = rows(out / name)
        assert header[:4] == ["year", "month", "day", "hour"]
        assert len(body) == 31
        assert body[0][:4] == ["2001", "1", "1", "0"] and body[-1][:3] == ["2001", "1", "31"]
    assert rows(out / "P.txt")[0][4:] == ["1", "2", "3"]
    assert rows(out / "T.txt")[0][4:] == ["1", "2"]

    # Daily rain is the sum of the hourly values of each day (hours ending 01:00 … 24:00).
    raw = read_series(EXAMPLE / "series" / "precip_hourly.csv", "long", missing_values=[-9999])
    hours = raw["1001"].values
    p = np.array([[float(v) for v in r[4:]] for r in rows(out / "P.txt")[1]])
    np.testing.assert_allclose(p[:, 0], hours.reshape(31, 24).sum(axis=1), atol=5e-4)

    report = json.loads(built.manifest.read_text())
    cols = {c["station"]: c for c in report["tables"]["P.txt"]["columns"]}
    assert cols["1002"]["filled"] == {"nearest": 2} and cols["1001"]["filled"] == {}
    pet = {c["station"]: c for c in report["tables"]["PET.txt"]["columns"]}
    assert pet["1002"]["filled"] == {"interpolate": 1}
    assert report["tables"]["Q.txt"]["missing_steps"] == 2
    q = [r[4] for r in rows(out / "Q.txt")[1]]
    assert q[19] == q[20] == "-999" and q.count("-999") == 2
    # A filled PET value lies between its neighbours.
    pet2 = [float(r[5]) for r in rows(out / "PET.txt")[1]]
    assert min(pet2[8], pet2[10]) <= pet2[9] <= max(pet2[8], pet2[10])


def test_thiessen_grid_is_checked(tmp_path):
    project = tmp_path / "p"
    shutil.copytree(EXAMPLE, project, ignore=shutil.ignore_patterns("maps"))
    lat = Lattice(2, 2, 0.0, 0.0, 10.0)
    grid = Grid(np.array([[1, 2], [3, 3]]), lat)
    write_ascii(project / "maps" / "thiessen_p.asc", grid)
    result = build_forcing(project, tmp_path / "f")
    assert result.report["tables"]["P.txt"]["thiessen"]["columns_used"] == [1, 2, 3]
    write_ascii(project / "maps" / "thiessen_p.asc", Grid(np.array([[1, 4], [3, 3]]), lat))
    with pytest.raises(ForcingError, match=r"uses station column\(s\) \[4\]"):
        build_forcing(project, tmp_path / "f")


def test_missing_values_without_fill_fail(tmp_path):
    cfg = ForcingConfig.load(EXAMPLE)
    cfg.tables = [t for t in cfg.tables if t.variable == "precipitation"]
    cfg.tables[0].fill = []
    cfg.discharge = []
    with pytest.raises(ForcingError, match="still missing.*station 1002"):
        build_forcing(cfg, tmp_path)
    cfg.tables[0].fill = ["zero"]
    result = build_forcing(cfg, tmp_path)
    assert result.report["tables"]["P.txt"]["columns"][1]["filled"] == {"zero": 2}


def test_wetspa_tables_resampled(tmp_path):
    """An hourly WetSpa table read back and summed to days."""
    labels = Steps.between("2001-01-01", "2001-01-02 23:00", 1).labels("end")
    m = np.vstack([np.ones(48), np.arange(48.0)])
    write_station_table(tmp_path / "P_hourly.txt", labels, m, ["1", "2"])
    (tmp_path / "maps.toml").write_text(
        '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-02"\n'
        '[forcing.precipitation]\nseries = "P_hourly.txt"\nlayout = "wetspa"\n'
    )
    result = build_forcing(tmp_path, tmp_path / "out")
    body = rows(result.tables["P.txt"])[1]
    assert [r[4:] for r in body] == [["24", str(int(sum(range(24))))],
                                     ["24", str(int(sum(range(24, 48))))]]  # fmt: skip


def test_config_errors(tmp_path):
    base = '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-02"\n'
    cases = {
        "": "no table",
        '[forcing.precipitation]\nlayout = "long"\n': "needs 'series'",
        '[forcing.precipitation]\nseries = "x"\nlayout = "excel"\n': "layout",
        '[forcing.precipitation]\nseries = "x"\nfill = ["mean"]\n': "unknown 'mean'",
        '[forcing.precipitation]\nseries = "x"\ncolour = 1\n': "unknown keys: colour",
        '[forcing.rain]\nseries = "x"\n': "unknown keys: rain",
    }
    for extra, message in cases.items():
        with pytest.raises(ConfigError, match=message):
            ForcingConfig.from_dict(__import__("tomllib").loads(base + extra), tmp_path)
    with pytest.raises(ConfigError, match="no \\[forcing\\]"):
        ForcingConfig.from_dict({}, tmp_path)


def test_cli_forcing(tmp_path, capsys):
    assert cli.main(["forcing", str(EXAMPLE), "-o", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "4 forcing tables" in out and "Q.txt: 2 of 31 steps missing" in out
    assert cli.main(["forcing", str(tmp_path / "nowhere")]) == 2
    assert "error: no configuration file" in capsys.readouterr().err
