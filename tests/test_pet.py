"""PET from air temperature: FAO-56 geometry, the three methods, and the forcing build."""

import json
import shutil
import tomllib
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.forcing import ForcingConfig, ForcingError, build_forcing
from rffm_data_pipeline.forcing.pet import (
    daily_pet,
    day_length,
    day_of_year,
    extraterrestrial_radiation,
    hamon,
    hargreaves,
    oudin,
)
from rffm_data_pipeline.forcing.series import Series
from rffm_data_pipeline.forcing.steps import Steps, to_steps
from rffm_data_pipeline.maps.config import ConfigError

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"


def test_fao56_examples():
    # FAO-56 example 8: 20°S, 3 September (J = 246): Ra = 32.2 MJ m-2 d-1.
    assert extraterrestrial_radiation(-20.0, np.array([246]))[0] == pytest.approx(32.2, abs=0.05)
    # FAO-56 example 9: same place and day, N = 11.7 h.
    assert day_length(-20.0, np.array([246]))[0] == pytest.approx(11.7, abs=0.05)
    # FAO-56 example 8 (Rio de Janeiro, 22°54'S, 15 May, J = 135): Ra = 25.1.
    ra = extraterrestrial_radiation(-(22 + 54 / 60), np.array([135]))[0]
    assert ra == pytest.approx(25.1, abs=0.05)
    # Equator at the equinox: 12 h of daylight; polar night: no radiation, no daylight.
    assert day_length(0.0, np.array([80]))[0] == pytest.approx(12.0, abs=0.01)
    assert extraterrestrial_radiation(80.0, np.array([355]))[0] == pytest.approx(0.0, abs=1e-9)
    assert day_length(80.0, np.array([355]))[0] == pytest.approx(0.0, abs=1e-9)
    with pytest.raises(ValueError, match="latitude"):
        extraterrestrial_radiation(95.0, np.array([1]))


def test_day_of_year():
    days = np.array(["2001-01-01", "2000-12-31", "2001-12-31", "2004-03-01"], dtype="datetime64[D]")
    assert list(day_of_year(days)) == [1, 366, 365, 61]


def test_methods_by_hand():
    ra = np.array([30.0])
    # Hargreaves: 0.0023 · (20 + 17.8) · √10 · 0.408 · 30
    expect = 0.0023 * 37.8 * np.sqrt(10) * 0.408 * 30
    assert hargreaves(np.array([15.0]), np.array([25.0]), ra)[0] == pytest.approx(expect)
    assert hargreaves(np.array([-30.0]), np.array([-25.0]), ra)[0] == 0.0
    # Oudin: Ra / λ · (T + 5) / 100, zero below −5 °C.
    assert oudin(np.array([15.0]), ra)[0] == pytest.approx(30 / 2.45 * 0.20)
    assert oudin(np.array([-6.0]), ra)[0] == 0.0
    # Hamon at 20 °C and 12 h of daylight: es = 23.37 hPa, ρsat = 17.27 g/m³ → 3.42 mm.
    assert hamon(np.array([20.0]), np.array([12.0]))[0] == pytest.approx(3.42, abs=0.01)


def test_daily_pet_missing_and_factor():
    days = np.array(["2001-07-01", "2001-07-02"], dtype="datetime64[D]")
    t = np.array([18.0, np.nan])
    got = daily_pet("oudin", days, 50.0, tmean=t, factor=2.0)
    assert np.isnan(got[1]) and got[0] == pytest.approx(2 * daily_pet("oudin", days, 50.0, t)[0])
    with pytest.raises(ValueError, match="minimum and maximum"):
        daily_pet("hargreaves", days, 50.0, tmean=t)
    with pytest.raises(ValueError, match="unknown PET method"):
        daily_pet("penman", days, 50.0, tmean=t)


def test_min_max_aggregation():
    times = np.datetime64("2001-01-01T00:00", "m") + np.arange(8) * np.timedelta64(180, "m")
    series = Series(times, np.array([1, 5, -2, 4, np.nan, 3, 0, 2.0]))
    steps = Steps.between("2001-01-01", "2001-01-01", 24)
    lo, _ = to_steps(series, steps, 180, "start", "min", 0.75)
    hi, _ = to_steps(series, steps, 180, "start", "max", 0.75)
    assert (lo[0], hi[0]) == (-2.0, 5.0)
    lo, _ = to_steps(series, steps, 180, "start", "min", 1.0)
    assert np.isnan(lo[0])


# -- in the forcing build ---------------------------------------------------------------

PET_SECTION = {
    "series": "series/temperature",
    "layout": "files",
    "stations": "stations/pet.geojson",
    "timestamp": "start",
    "min_coverage": 0.75,
    "latitude": 40.6,
}


def config(tmp_path, dt=24, end="2001-01-31", **pet):
    project = tmp_path / "p"
    if not project.exists():
        shutil.copytree(EXAMPLE, project)
    raw = {"forcing": {"dt_hours": dt, "start": "2001-01-01", "end": end,
                       "pet": {**PET_SECTION, **pet}}}  # fmt: skip
    return ForcingConfig.from_dict(raw, project)


def table(result, name="PET.txt"):
    lines = result.tables[name].read_text().splitlines()[1:]
    return np.array([[float(v) for v in ln.split("\t")[4:]] for ln in lines])


@pytest.mark.parametrize("method", ["hargreaves", "oudin", "hamon"])
def test_computed_pet_table(tmp_path, method):
    result = build_forcing(config(tmp_path, method=method), tmp_path / "out")
    pet = table(result)
    assert pet.shape == (31, 2)
    assert (pet > 0).all() and (pet < 3).all()  # January, 40.6°N, around 0–5 °C
    report = result.report["tables"]["PET.txt"]
    assert report["method"] == method
    col = report["columns"][0]
    assert col["latitude"] == 40.6 and col["temperature_days"] == 31
    assert ("mean_daily_range" in col) == (method == "hargreaves")


def test_hargreaves_from_tmin_tmax_and_latitude_field(tmp_path):
    project = tmp_path / "p"
    shutil.copytree(EXAMPLE, project)
    days = np.arange(np.datetime64("2001-01-01"), np.datetime64("2001-02-01"))
    for name, base in (("tmin", -3.0), ("tmax", 7.0)):
        folder = project / "series" / name
        folder.mkdir()
        for sid in ("1001", "1002"):
            lines = ["date,t"] + [f"{d},{base + 0.1 * i}" for i, d in enumerate(days)]
            (folder / f"{sid}.csv").write_text("\n".join(lines) + "\n")
    layer = project / "stations" / "pet.geojson"
    fc = json.loads(layer.read_text())
    for f, lat in zip(fc["features"], (40.0, 60.0), strict=True):
        f["properties"]["LAT"] = lat
    layer.write_text(json.dumps(fc))
    raw = {
        "forcing": {
            "dt_hours": 24, "start": "2001-01-01", "end": "2001-01-31",
            "pet": {"method": "hargreaves", "tmin_series": "series/tmin",
                    "tmax_series": "series/tmax", "layout": "files",
                    "stations": "stations/pet.geojson", "latitude_field": "LAT"},
        }
    }  # fmt: skip
    result = build_forcing(ForcingConfig.from_dict(raw, project), tmp_path / "out")
    pet = table(result)
    lat = [c["latitude"] for c in result.report["tables"]["PET.txt"]["columns"]]
    assert lat == [40.0, 60.0]
    assert (pet[:, 0] > pet[:, 1]).all()  # less winter radiation further north
    ra = extraterrestrial_radiation(40.0, day_of_year(days))
    expect = hargreaves(-3.0 + 0.1 * np.arange(31), 7.0 + 0.1 * np.arange(31), ra)
    np.testing.assert_allclose(pet[:, 0], expect, atol=5e-4)


def test_pet_spread_over_sub_daily_and_summed_over_multi_day_steps(tmp_path):
    daily = table(build_forcing(config(tmp_path, method="oudin"), tmp_path / "d"))
    six = table(build_forcing(config(tmp_path, dt=6, end="2001-01-31 18:00",
                                     method="oudin"), tmp_path / "h"))  # fmt: skip
    assert six.shape == (124, 2)
    np.testing.assert_allclose(six.reshape(31, 4, 2).sum(axis=1), daily, atol=3e-3)
    two = table(build_forcing(config(tmp_path, dt=48, end="2001-01-29", method="oudin"),
                              tmp_path / "w"))  # fmt: skip
    np.testing.assert_allclose(two, daily[:30].reshape(15, 2, 2).sum(axis=1), atol=2e-3)


def test_pet_errors(tmp_path):
    (tmp_path / "daily").mkdir()
    (tmp_path / "daily" / "1001.csv").write_text("date,t\n2001-01-01,3\n2001-01-02,4\n")
    (tmp_path / "daily" / "1002.csv").write_text("date,t\n2001-01-01,3\n2001-01-02,4\n")
    cfg = config(tmp_path, end="2001-01-02", method="hargreaves",
                 series=str(tmp_path / "daily"), timestamp="auto")  # fmt: skip
    with pytest.raises(ForcingError, match="daily temperature range"):
        build_forcing(cfg, tmp_path / "o")
    raw = {"forcing": {"dt_hours": 6, "start": "2001-01-01 06:00", "end": "2001-01-02 06:00",
                       "pet": {**PET_SECTION, "method": "oudin"}}}  # fmt: skip
    with pytest.raises(ForcingError, match="start at midnight"):
        build_forcing(ForcingConfig.from_dict(raw, tmp_path / "p"), tmp_path / "o")
    base = '[forcing]\ndt_hours = 24\nstart = "2001-01-01"\nend = "2001-01-02"\n'
    cases = {
        '[forcing.pet]\nseries = "x"\nmethod = "penman"\nlatitude = 1\n': "method must be",
        '[forcing.pet]\nseries = "x"\nmethod = "oudin"\n': "needs 'latitude'",
        '[forcing.pet]\nseries = "x"\nmethod = "oudin"\nlatitude = 91\n': "between -90",
        '[forcing.pet]\nseries = "x"\nmethod = "hargreaves"\nlatitude = 1\n'
        'tmin_series = "a"\n': "both tmin_series",
        '[forcing.precipitation]\nseries = "x"\nmethod = "oudin"\nlatitude = 1\n': "only applies",
    }
    for extra, message in cases.items():
        with pytest.raises(ConfigError, match=message):
            ForcingConfig.from_dict(tomllib.loads(base + extra), tmp_path)
