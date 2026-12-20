"""Quality control of raw series (forcing/qc.py) and its place in the forcing stage."""

import json
import tomllib

import numpy as np
import pytest

from rffm_data_pipeline.forcing import ForcingConfig, build_forcing
from rffm_data_pipeline.forcing.qc import (
    DEFAULTS,
    check_series,
    gaps,
    max_valid,
    options,
    table_checks,
)
from rffm_data_pipeline.forcing.series import Series
from rffm_data_pipeline.maps.config import ConfigError


def series(values, minutes=60, first="2001-01-01T01:00", times=None):
    if times is None:
        times = np.datetime64(first, "m") + np.arange(len(values)) * np.timedelta64(minutes, "m")
    return Series(np.array(times, dtype="datetime64[m]"), np.array(values, dtype=float))


# -- per-series checks ----------------------------------------------------------------


def test_invalid_values_are_removed_by_default():
    s = series([1.0, -2.0, 0.0, 500.0, 3.0])  # 500 mm in an hour: above the record envelope
    out, info = check_series(s, "precipitation", 60, DEFAULTS["precipitation"])
    assert info["invalid"]["count"] == 2 and info["removed"] == 2
    assert info["invalid"]["first"] == ["2001-01-01T02:00", "2001-01-01T04:00"]
    assert np.isnan(out.values[[1, 3]]).all() and out.values[4] == 3.0
    kept, info = check_series(
        s, "precipitation", 60, options("precipitation", {"invalid": "keep"}, "x")
    )
    assert info["removed"] == 0 and kept.values[1] == -2.0


def test_record_envelope_grows_with_the_interval():
    p = DEFAULTS["precipitation"]
    assert max_valid("precipitation", 60, p) == pytest.approx(422.0)
    assert max_valid("precipitation", 1440, p) == pytest.approx(422.0 * 24**0.475)
    assert max_valid("pet", 1440, DEFAULTS["pet"]) == pytest.approx(25.0)
    assert max_valid("pet", 60, DEFAULTS["pet"]) == pytest.approx(2.0)
    assert max_valid("temperature", 60, DEFAULTS["temperature"]) == 60.0
    assert max_valid("precipitation", 0, p) is None


def test_rain_outlier_against_the_station_wet_values():
    rng = np.random.default_rng(1)
    values = np.where(rng.random(400) < 0.3, rng.gamma(0.8, 2.0, 400), 0.0)
    values[200] = 150.0
    _, info = check_series(series(values), "precipitation", 60, DEFAULTS["precipitation"])
    assert info["suspect"]["outlier"]["count"] == 1
    assert info["suspect"]["outlier"]["first"] == [str(np.datetime64("2001-01-01T01:00") +
                                                     np.timedelta64(200, "h"))]  # fmt: skip
    assert info["removed"] == 0  # suspect values are flagged, not removed


def test_temperature_spike_and_flatline():
    t = 10 + 3 * np.sin(np.arange(72) / 24 * 2 * np.pi)
    t[30] = 35.0  # spike
    t[40:66] = 12.5  # 26 h the same value
    _, info = check_series(series(t), "temperature", 60, DEFAULTS["temperature"])
    assert info["suspect"]["spike"]["count"] == 1
    assert info["suspect"]["flatline"]["count"] == 26
    out, info = check_series(
        series(t), "temperature", 60, options("temperature", {"suspect": "remove"}, "x")
    )
    assert info["removed"] == 27 and np.isnan(out.values[30])


def test_flatline_ignores_dry_spells_and_gaps():
    p = np.zeros(100)
    p[50:80] = 0.2  # a stuck gauge repeating 0.2 mm for 30 h
    _, info = check_series(series(p), "precipitation", 60, DEFAULTS["precipitation"])
    assert info["suspect"]["flatline"]["count"] == 30  # the 50 dry hours do not count
    # Equal values on either side of a gap are not a run.
    times = np.datetime64("2001-01-01T01:00", "m") + np.r_[0:13, 20:33] * np.timedelta64(60, "m")
    _, info = check_series(series([5.0] * 26, times=times), "discharge", 60,
                           options("discharge", {"flatline_hours": 20}, "x"))  # fmt: skip
    assert info["suspect"]["flatline"]["count"] == 0


def test_irregular_intervals_and_disabled_qc():
    times = np.array(["2001-01-01T01:00", "2001-01-01T02:00", "2001-01-01T02:30"], "datetime64[m]")
    _, info = check_series(series([1, 2, 3], times=times), "discharge", 60, DEFAULTS["discharge"])
    assert info["irregular_intervals"] == 1
    s = series([-1.0, 2.0])
    out, info = check_series(s, "discharge", 60, options("discharge", {"enabled": False}, "x"))
    assert info == {"values": 2, "missing": 0, "enabled": False} and out is s


def test_gaps_before_filling():
    starts = np.datetime64("2001-01-01", "m") + np.arange(8) * np.timedelta64(1, "D")
    v = np.array([1, np.nan, 2, np.nan, np.nan, np.nan, 3, np.nan])
    assert gaps(v, starts) == {
        "missing_steps": 5,
        "gaps": 3,
        "longest_gap": 3,
        "longest_gap_start": "2001-01-04T00:00",
    }
    assert gaps(np.ones(3), starts[:3]) == {"missing_steps": 0, "gaps": 0, "longest_gap": 0}


# -- table checks ---------------------------------------------------------------------


def test_unit_and_neighbour_warnings():
    rng = np.random.default_rng(2)
    base = rng.gamma(0.5, 4.0, 365)
    m = np.vstack([base, base * 1.1 + rng.random(365) * 0.1, rng.permutation(base) * 10])
    per_station, warnings = table_checks(
        "precipitation", m, m, ["A", "B", "C"], 1.0, DEFAULTS["precipitation"]
    )
    assert per_station[0]["best_correlation"]["station"] == "B"
    assert per_station[0]["best_correlation"]["r"] > 0.9
    text = "\n".join(warnings)
    assert "station C: mean annual precipitation" in text and "tenths of mm" in text
    assert "station C: best correlation" in text
    assert "station A" not in text

    kelvin = np.full((1, 10), 283.0)
    _, warnings = table_checks("temperature", kelvin, kelvin, ["T1"], 0.03,
                               DEFAULTS["temperature"])  # fmt: skip
    assert "kelvin" in warnings[0]


def test_qc_options_errors():
    assert options("pet", None, "x") is DEFAULTS["pet"]
    assert options("pet", {"annual_range": [200, 900]}, "x").annual_range == (200.0, 900.0)
    for bad, message in [
        ({"colour": 1}, "unknown keys: colour"),
        ({"suspect": "delete"}, "qc.suspect"),
        ({"invalid": "flag"}, "qc.invalid"),
        ({"annual_range": [900, 200]}, "low, high"),
    ]:
        with pytest.raises(ConfigError, match=message):
            options("pet", bad, "forcing.pet")


# -- in the forcing stage -------------------------------------------------------------


def project(tmp_path, precip_rows, extra=""):
    (tmp_path / "stations.csv").write_text("id,nr1,x,y\nA,1,0,0\nB,2,1000,0\n")
    (tmp_path / "p.csv").write_text("station,date,value\n" + "\n".join(precip_rows) + "\n")
    (tmp_path / "maps.toml").write_text(
        '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-05"\n' + extra +
        '[forcing.precipitation]\nseries = "p.csv"\nstations = "stations.csv"\n'
        'id_field = "id"\ncolumn_field = "nr1"\n'
    )  # fmt: skip
    return tmp_path


def test_removed_values_are_filled_and_reported(tmp_path):
    rows = [f"A,2001-01-0{d},{v}" for d, v in zip(range(1, 6), [1, 2, -5, 4, 5], strict=True)]
    rows += [f"B,2001-01-0{d},{d}" for d in range(1, 6)]
    result = build_forcing(project(tmp_path, rows), tmp_path / "out")
    table = rows_of(result.tables["P.txt"])
    assert [r[4] for r in table] == ["1", "2", "3", "4", "5"]  # day 3 from station B
    col = result.report["tables"]["P.txt"]["columns"][0]
    assert col["qc"]["invalid"]["count"] == 1 and col["qc"]["removed"] == 1
    assert col["gaps"]["missing_steps"] == 1 and col["filled"] == {"nearest": 1}
    report = (tmp_path / "out" / "qc-report.md").read_text()
    assert "| A | 5 | 1 | 1 |" in report and "A, invalid: 2001-01-03T00:00" in report
    assert json.loads(result.manifest.read_text())["qc_report"] == "qc-report.md"


def test_time_shift_and_no_report(tmp_path):
    rows = [f"{s},2001-01-0{d} 01:00,{d}" for s in "AB" for d in range(1, 6)]
    rows += [f"{s},2001-01-06 01:00,6" for s in "AB"]
    extra = "[forcing.qc]\nreport = false\n"
    project(tmp_path, rows, extra)
    text = (tmp_path / "maps.toml").read_text() + "time_shift_hours = -1\ninterval_hours = 24\n"
    (tmp_path / "maps.toml").write_text(text)
    result = build_forcing(tmp_path, tmp_path / "out")
    assert not (tmp_path / "out" / "qc-report.md").exists()
    assert "qc_report" not in result.report
    # Shifted from 01:00 to midnight, the daily values line up with the steps again.
    assert [r[4] for r in rows_of(result.tables["P.txt"])] == ["1", "2", "3", "4", "5"]


def test_forcing_qc_config(tmp_path):
    base = '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-02"\n'
    table = '[forcing.precipitation]\nseries = "x"\n'
    cfg = ForcingConfig.from_dict(tomllib.loads(base + "[forcing.qc]\nenabled = false\n" + table),
                                  tmp_path)  # fmt: skip
    assert cfg.tables[0].qc_options.enabled is False
    cfg = ForcingConfig.from_dict(
        tomllib.loads(base + table + 'qc = { outlier_factor = 8, suspect = "remove" }\n'), tmp_path
    )
    assert cfg.tables[0].qc_options.outlier_factor == 8.0
    assert cfg.tables[0].qc_options.min == 0.0  # the other defaults stay
    for extra, message in [
        ("[forcing.qc]\ncolour = 1\n" + table, r"\[forcing.qc\] unknown keys"),
        ("[forcing.qc]\nreport = 3\n" + table, "report must be"),
        (table + "qc = 1\n", "qc must be a table"),
        (table + "qc = { spikes = 1 }\n", "unknown keys: spikes"),
    ]:
        with pytest.raises(ConfigError, match=message):
            ForcingConfig.from_dict(tomllib.loads(base + extra), tmp_path)


def rows_of(path):
    return [ln.split("\t") for ln in path.read_text().splitlines()[1:]]


def test_negative_discharge_in_wetspa_tables_is_missing_not_invalid(tmp_path):
    (tmp_path / "Q_in.txt").write_text(
        "year\tmonth\tday\thour\tq\n2001\t1\t1\t0\t2.5\n2001\t1\t2\t0\t-999\n2001\t1\t3\t0\t3\n"
    )
    (tmp_path / "maps.toml").write_text(
        '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-03"\n'
        '[[forcing.discharge]]\nseries = "Q_in.txt"\nlayout = "wetspa"\n'
    )
    result = build_forcing(tmp_path, tmp_path / "out")
    info = result.report["tables"]["Q.txt"]
    assert info["qc"]["invalid"]["count"] == 0 and info["qc"]["missing"] == 1
    assert info["gaps"]["missing_steps"] == 1
    assert [r[4] for r in rows_of(result.tables["Q.txt"])] == ["2.5", "-999", "3"]
