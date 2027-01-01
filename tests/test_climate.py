"""Another weather for a finished model: what changes, how much, and what must not."""

import csv
import json
import os
import shutil

import numpy as np
import pytest

from rffm_data_pipeline import cli
from rffm_data_pipeline.forcing.steps import Steps
from rffm_data_pipeline.maps import climate
from rffm_data_pipeline.maps.climate_trend import linear_trend, t_quantile
from rffm_data_pipeline.maps.steps import Project, StepError, answer
from rffm_data_pipeline.maps.synthetic import write_basin

YEARS = np.arange(2001, 2013)
CHANGE = {"climate.name": "wet", "climate.method": "change", "climate.precipitation": 10}
WARM = {"climate.name": "warm", "climate.method": "change", "climate.temperature": 2}
DETREND = {"climate.name": "flat", "climate.method": "detrend", "climate.reference": 2001}
OUDIN = '[forcing.pet]\nseries = "series/t.csv"\nlayout = "wide"\nmethod = "{}"\nlatitude = 50.8\n'
FORCING = """[forcing]
start = "2001-01-01"
end = "2012-12-31"

[forcing.precipitation]
series = "series/p.csv"
layout = "wide"

[forcing.pet]
series = "series/pet.csv"
layout = "wide"

[forcing.temperature]
series = "series/t.csv"
layout = "wide"
stations = "stations/pet.geojson"
"""
#: scipy 1.18.1: linregress with the quantile of t, and theilslopes, for the numbers below.
REFERENCE = {
    "slope": 0.15244755244755245,
    "low": 0.10338637439815102,
    "high": 0.2015087304969539,
    "sen": 0.14722222222222242,
    "sen_low": 0.09999999999999994,
    "sen_high": 0.20000000000000007,
}


def write_wide(path, days, columns):
    with path.open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(["time", *columns])
        out.writerows(zip(days, *(v.tolist() for v in columns.values()), strict=True))


def basin_with(folder, forcing=FORCING, more="", stations=""):
    """Twelve years of days in which the rainfall falls and the temperature rises."""
    write_basin(folder)
    days = np.arange("2001-01-01", "2013-01-01", dtype="datetime64[D]")
    year = days.astype("datetime64[Y]").astype(int) + 1970
    of_year = (days - days.astype("datetime64[Y]")).astype(int)
    rng = np.random.default_rng(3)
    rain = np.where(rng.random(days.size) < 0.4, rng.gamma(0.7, 9, days.size), 0)
    rain = rain * (1 - 0.02 * (year - 2001))
    warm = 10 - 9 * np.cos(2 * np.pi * (of_year - 20) / 365) + rng.normal(0, 2, days.size)
    warm = warm + 0.1 * (year - 2001)
    pet = np.maximum(0.1, 0.2 * (warm + 2))
    series = folder / "series"
    write_wide(series / "p.csv", days, {1001 + i: np.round(rain * f, 1) for i, f in
                                        enumerate((1, 1.2, 0.8))})  # fmt: skip
    write_wide(series / "pet.csv", days, {1001: np.round(pet, 2), 1002: np.round(pet * 1.1, 2)})
    write_wide(series / "t.csv", days, {1001: np.round(warm, 1), 1002: np.round(warm - 1, 1)})
    text = (folder / "maps.toml").read_text()
    text = text[: text.index("# Forcing tables")].replace("[terrain]", stations + "[terrain]")
    (folder / "maps.toml").write_text(text + forcing + more)
    for name in list(Project(folder).steps):
        Project(folder).run(name)
    return folder


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    return basin_with(tmp_path_factory.mktemp("measured") / "basin")


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    """Evapotranspiration comes from temperature, and there is no table of temperatures."""
    start = FORCING.index("[forcing.pet]")
    return basin_with(
        tmp_path_factory.mktemp("computed") / "basin", FORCING[:start] + OUDIN.format("oudin")
    )


@pytest.fixture(scope="module")
def snowy(tmp_path_factory):
    return basin_with(
        tmp_path_factory.mktemp("snowy") / "basin",
        more="\n[package.config.parameters]\nk_snow = 2.5\n",
        stations='t = "stations/pet.geojson"\n\n',
    )


@pytest.fixture
def basin(finished, tmp_path):
    return shutil.copytree(finished, tmp_path / "basin")


def make(folder, base=CHANGE, **choices):
    project = Project(folder)
    given = base | {f"climate.{k}": v for k, v in choices.items()}
    assert climate.make(project, given) == []
    return project.climate["manifest"], folder / "climate-alternatives" / given["climate.name"]


def table(path):
    return np.loadtxt(path, skiprows=1)


def both(folder, out, name):
    """The values before and after. The times must be the same."""
    old, new = table(folder / "run/tables" / name), table(out / "tables" / name)
    assert np.array_equal(old[:, :4], new[:, :4])
    return old[:, 4:], new[:, 4:]


def snapshot(folder):
    return {p.relative_to(folder): p.read_bytes() for p in folder.rglob("*") if p.is_file()}


def months_of(folder):
    return table(folder / "run/tables/P.txt")[:, 1].astype(int)


def years_of(folder):
    return table(folder / "run/tables/P.txt")[:, 0].astype(int)


# --- A change that the person gives ------------------------------------------------------


def test_more_rain_changes_the_table_of_the_rain_and_nothing_else(basin):
    before = snapshot(basin)
    manifest, out = make(basin)
    after = {k: v for k, v in snapshot(basin).items() if k.parts[0] != "climate-alternatives"}
    assert after == before  # neither the project nor its model
    assert {p.name for p in (out / "tables").iterdir()} == {"P.txt"}
    old, new = both(basin, out, "P.txt")
    assert np.array_equal(new, np.round(old * 1.1, 3))
    assert np.array_equal(new == 0, old == 0) and (old == 0).any()  # dry days stay dry
    (told,) = manifest["tables"]
    assert told["input"] == "precip_file" and told["changed"] == (old > 0).sum()
    rain, pet, warm = manifest["change"]
    assert rain["percent"] == pytest.approx(10, abs=1e-3)
    assert pet["difference"] == warm["difference"] == 0
    assert manifest["kind"] == "perturbed" and manifest["trends"] == {}
    assert manifest["recipe"] == {
        "name": "wet", "method": "change", "precipitation": [10.0], "temperature": [0.0],
        "pet": "unchanged",
    }  # fmt: skip


def test_a_value_per_month_changes_that_month(basin):
    monthly = "0,0,0,0,0,-20,-20,-20,0,0,0,12.5"
    manifest, out = make(basin, precipitation=monthly)
    old, new = both(basin, out, "P.txt")
    month = months_of(basin)
    summer, december = np.isin(month, (6, 7, 8)), month == 12
    assert np.array_equal(new[summer], np.round(old[summer] * 0.8, 3))
    assert np.array_equal(new[december], np.round(old[december] * 1.125, 3))
    rest = ~summer & ~december
    assert np.array_equal(new[rest], old[rest])
    june = manifest["months"][5]
    assert june["precipitation_after"] == pytest.approx(0.8 * june["precipitation_before"], 1e-4)
    assert manifest["rain_factors"] == {"lowest": 0.8, "highest": 1.125}


def test_the_mean_of_the_basin_has_the_weight_of_each_station(basin):
    from rffm_data_pipeline.maps.grid import read_ascii

    manifest, _ = make(basin)
    nearest = read_ascii(basin / "run/grids/thiessen_p.asc", "int")
    share = np.array([(nearest.data[nearest.valid] == i).mean() for i in (1, 2, 3)])
    rain = table(basin / "run/tables/P.txt")[:, 4:]
    per_year = (rain @ share).sum() / (rain.shape[0] / 365.25)
    assert manifest["change"][0]["before"] == pytest.approx(per_year, rel=1e-6)


# --- Warmer, and what evapotranspiration does --------------------------------------------


def test_measured_evapotranspiration_follows_by_the_ratio_of_oudin(basin):
    manifest, out = make(basin, WARM, pet="ratio")
    assert {p.name for p in (out / "tables").iterdir()} == {"PET.txt"}
    old, new = both(basin, out, "PET.txt")
    warm = table(basin / "run/tables/T.txt")[:, 4:]
    from rffm_data_pipeline.maps.grid import read_ascii

    nearest = read_ascii(basin / "run/grids/thiessen_e.asc", "int")
    assert nearest.valid.any()
    mean = warm.mean(axis=1)  # no map of the temperature stations here
    at = (years_of(basin) == 2005) & (months_of(basin) == 1)
    ratio = np.maximum(mean[at] + 7, 0).sum() / np.maximum(mean[at] + 5, 0).sum()
    assert np.array_equal(new[at], np.round(old[at] * ratio, 3))
    assert manifest["pet_formula"] == "oudin" and manifest["pet_factors"]["lowest"] > 1
    # Warming counts more in winter, when the formula starts from less.
    assert manifest["pet_factors"]["highest"] > 1.2 > manifest["pet_factors"]["lowest"]
    assert manifest["change"][2]["difference"] == 2
    assert any("temperature alone" in text for text in manifest["limitations"])


@pytest.mark.parametrize("method", ["oudin", "hamon", "hargreaves"])
def test_computed_evapotranspiration_is_that_of_a_warmer_record(computed, tmp_path, method):
    """The same as a project whose own temperature series is two degrees higher."""
    basin = shutil.copytree(computed, tmp_path / "basin")
    toml = (basin / "maps.toml").read_text()
    more = ""
    if method == "hargreaves":
        more = 'tmin_series = "series/tmin.csv"\ntmax_series = "series/tmax.csv"\n'
        rows = list(csv.reader((basin / "series/t.csv").open()))
        for name, add in (("tmin", -4), ("tmax", 5)):
            text = [rows[0], *([d, *(round(float(v) + add, 1) for v in vs)] for d, *vs in rows[1:])]
            with (basin / f"series/{name}.csv").open("w", newline="") as file:
                csv.writer(file).writerows(text)
    (basin / "maps.toml").write_text(
        toml.replace('method = "oudin"\n', f'method = "{method}"\n{more}')
    )
    for name in ("forcing", "package"):
        Project(basin).run(name)
    manifest, out = make(basin, WARM, pet="recompute")
    assert manifest["pet_formula"] == method and manifest["temperature_from"] == "pet"

    for name in ("t", "tmin", "tmax"):
        path = basin / f"series/{name}.csv"
        if path.exists():
            head, *rows = list(csv.reader(path.open()))
            with path.open("w", newline="") as file:
                csv.writer(file).writerows(
                    [head, *([d, *(round(float(v) + 2, 1) for v in vs)] for d, *vs in rows)]
                )
    for name in ("forcing", "package"):
        Project(basin).run(name)
    assert (basin / "run/tables/PET.txt").read_bytes() == (out / "tables/PET.txt").read_bytes()


def test_a_table_that_the_program_cannot_make_again_is_refused(computed, tmp_path):
    basin = shutil.copytree(computed, tmp_path / "basin")
    path = basin / "series/t.csv"
    stamp = path.stat()
    lines = path.read_text().split("\n")
    lines[200] = lines[200].replace(",1", ",2").replace(",9", ",3")  # of the same length
    path.write_text("\n".join(lines))
    os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    with pytest.raises(StepError, match="does not come out the same for the present"):
        make(basin, WARM, pet="recompute")
    assert not (basin / "climate-alternatives").exists()


def test_a_percentage_for_evapotranspiration_needs_no_temperature(basin):
    manifest, out = make(basin, CHANGE, precipitation=0, pet_percent="5")
    assert manifest["recipe"]["pet"] == "percent"
    old, new = both(basin, out, "PET.txt")
    assert np.array_equal(new, np.round(old * 1.05, 3))
    assert not (out / "tables/P.txt").exists()


def test_snow_reads_the_warmer_air(snowy):
    manifest, out = make(snowy, WARM, pet="unchanged")
    old, new = both(snowy, out, "T.txt")
    assert np.allclose(new, old + 2, atol=1e-9)
    assert [t["input"] for t in manifest["tables"]] == ["temp_file"]
    assert any("only acts on snow" in note for note in manifest["notes"])


def test_warming_that_the_model_cannot_feel_is_refused(basin):
    with pytest.raises(StepError, match="nothing changes.*only works through evapotranspiration"):
        make(basin, WARM, pet="unchanged")
    with pytest.raises(StepError, match="nothing changes.*not zero"):
        make(basin, CHANGE, precipitation=0)


# --- Without the trend -------------------------------------------------------------------


def yearly(folder, out, name):
    old, new = both(folder, out, name)
    at = years_of(folder) - 2001
    return [np.stack([np.bincount(at, weights=c) for c in v.T], axis=1) for v in (old, new)]


def test_rain_without_its_trend_has_the_level_of_the_year_of_reference(basin):
    manifest, out = make(basin, DETREND, remove="precipitation", reference=2004)
    old, new = yearly(basin, out, "P.txt")
    trend = manifest["trends"]["precipitation"]
    years = manifest["years"]
    before = np.array([y["precipitation_before"] for y in years])
    slope, start = np.polyfit(YEARS, before, 1)
    assert trend["slope"] == pytest.approx(slope, rel=1e-4) and slope < 0
    line = start + slope * YEARS
    expected = line[3] / line
    for station in range(3):  # all stations get the same factor
        assert new[:, station] / old[:, station] == pytest.approx(expected, rel=1e-3)
    assert expected[3] == 1
    at = years_of(basin) == 2004
    was, now = both(basin, out, "P.txt")
    assert np.array_equal(was[at], now[at])  # the year of reference keeps its days
    assert np.array_equal(now == 0, was == 0)
    after = np.array([y["precipitation_after"] for y in years])
    assert abs(np.polyfit(YEARS, after, 1)[0]) < 0.03 * abs(slope)
    assert manifest["kind"] == "detrended"
    assert "not the weather of a world without climate change" in manifest["limitations"][0]


def test_temperature_without_its_trend_has_no_slope_left(snowy):
    manifest, out = make(snowy, DETREND, name="cool", remove="temperature", pet="ratio")
    after = np.array([y["temperature_after"] for y in manifest["years"]])
    before = np.array([y["temperature_before"] for y in manifest["years"]])
    assert np.polyfit(YEARS, before, 1)[0] == pytest.approx(0.1, abs=0.03)
    assert np.polyfit(YEARS, after, 1)[0] == pytest.approx(0, abs=1e-3)  # two decimals
    assert after[0] == pytest.approx(before[0], abs=0.006)
    old, new = both(snowy, out, "T.txt")
    moved = (new - old)[years_of(snowy) == 2012]
    assert np.ptp(moved) < 0.011  # one shift for the year, in the digits of the table
    old, new = yearly(snowy, out, "PET.txt")
    assert (new[-1] < old[-1]).all()  # less warm, less evapotranspiration


def test_both_trends_together(basin):
    manifest, out = make(basin, DETREND, remove="both", pet="ratio")
    assert set(manifest["trends"]) == {"precipitation", "temperature"}
    assert {t["variable"] for t in manifest["tables"]} == {"precipitation", "pet"}
    assert any("12 years. Less than 30" in note for note in manifest["notes"])


def test_a_short_record_has_no_trend(finished, tmp_path):
    basin = shutil.copytree(finished, tmp_path / "basin")
    toml = (basin / "maps.toml").read_text()
    (basin / "maps.toml").write_text(toml.replace('end = "2012-12-31"', 'end = "2010-06-30"'))
    for name in ("forcing", "package"):
        Project(basin).run(name)
    project = Project(basin)
    climate.series(project, {})
    assert project.climate["trends"] == {"precipitation": None, "temperature": None}
    assert [y["whole"] for y in project.climate["years"]] == [True] * 9 + [False]
    with pytest.raises(StepError, match="less than 10 whole years"):
        make(basin, DETREND, remove="precipitation")


# --- The statistics of a trend -----------------------------------------------------------


def test_the_trend_of_known_numbers():
    """The same as scipy, and the test of Mann and Kendall by hand."""
    y = [3.1, 2.9, 3.6, 3.3, 4.0, 3.8, 3.7, 4.4, 4.1, 4.6, 4.2, 4.9]
    found = linear_trend(YEARS, np.array(y))
    assert found["slope"] == pytest.approx(REFERENCE["slope"], rel=1e-9)
    assert found["slope_low"] == pytest.approx(REFERENCE["low"], rel=1e-9)
    assert found["slope_high"] == pytest.approx(REFERENCE["high"], rel=1e-9)
    assert found["sen_slope"] == pytest.approx(REFERENCE["sen"], rel=1e-9)
    assert found["sen_low"] == pytest.approx(REFERENCE["sen_low"], rel=1e-9)
    assert found["sen_high"] == pytest.approx(REFERENCE["sen_high"], rel=1e-9)
    s = sum(np.sign(b - a) for i, a in enumerate(y) for b in y[i + 1 :])
    assert found["mann_kendall_s"] == s
    assert found["mann_kendall_z"] == pytest.approx((s - 1) / (12 * 11 * 29 / 18) ** 0.5)


@pytest.mark.parametrize(("freedom", "value"), [(1, 12.7062), (8, 2.3060), (9, 2.2622),
                                                (28, 2.0484), (97, 1.9847)])  # fmt: skip
def test_the_quantiles_of_student(freedom, value):
    assert t_quantile(freedom) == pytest.approx(value, abs=5e-5)


def test_noise_has_a_trend_in_five_of_a_hundred_records():
    rng = np.random.default_rng(11)
    years = np.arange(30)
    found = [linear_trend(years, rng.normal(size=30)) for _ in range(1000)]
    assert 0.03 < np.mean([f["mann_kendall_p"] < 0.05 for f in found]) < 0.07
    missed = [not f["slope_low"] <= 0 <= f["slope_high"] for f in found]
    assert 0.03 < np.mean(missed) < 0.07
    missed = [not f["sen_low"] <= 0 <= f["sen_high"] for f in found]
    assert 0.03 < np.mean(missed) < 0.07


def test_equal_years_and_ties():
    flat = linear_trend(YEARS, np.full(12, 4.0))
    assert flat["slope"] == flat["sen_slope"] == 0 and flat["mann_kendall_p"] == 1
    assert linear_trend(YEARS, np.array([1, 1, 2, 2, 3, 3] * 2))["mann_kendall_p"] > 0.05


# --- What is there, and what is asked ----------------------------------------------------


def test_the_same_again_is_the_same_one(basin):
    first, out = make(basin)
    files = snapshot(out)
    assert make(basin)[0] == first and snapshot(out) == files
    with pytest.raises(StepError, match="already an alternative wet.*choose another name"):
        make(basin, precipitation=11)
    (out / "tables/P.txt").write_text("x")
    with pytest.raises(StepError, match="changed after it was made: tables/P.txt"):
        make(basin)


def test_the_series_tell_what_is_possible(basin, computed, snowy):
    make(basin)
    project = Project(basin)
    assert climate.series(project, {}) == []
    told = answer(project, "climate_series", [])["climate"]
    json.dumps(told, allow_nan=False)
    assert told["pet"] == {"computed": None, "choices": ["ratio", "percent", "unchanged"]}
    assert told["temperature"] == "table" and not told["snow"]
    assert [a["name"] for a in told["alternatives"]] == ["wet"]
    assert len(told["years"]) == 12 and len(told["months"]) == 12
    assert told["trends"]["precipitation"]["years"] == 12
    assert str(basin) not in json.dumps(told)
    project = Project(computed)
    climate.series(project, {})
    assert project.climate["pet"]["choices"] == ["recompute", "percent", "unchanged"]
    assert project.climate["temperature"] == "pet"
    project = Project(snowy)
    climate.series(project, {})
    assert project.climate["snow"]


@pytest.mark.parametrize(
    ("choices", "message"),
    [
        ({"climate.name": "Wet"}, "Name"),
        ({"climate.method": "gcm"}, "Method"),
        ({"climate.reference": 2001}, "does not use reference"),
        ({"climate.precipitation": "1,2"}, "one number, or twelve"),
        ({"climate.precipitation": -101}, "from -100 to 200"),
        ({"climate.precipitation": "1e1"}, "one number"),
        ({"climate.precipitation": True}, "one number"),
        ({"climate.precipitation": float("nan")}, "one number"),
        ({"climate.temperature": 11, "climate.pet": "ratio"}, "from -10 to 10"),
        ({"climate.temperature": 2}, "choose how it follows"),
        ({"climate.pet": "ratio"}, "a temperature that changes"),
        ({"climate.temperature": 2, "climate.pet": "recompute"}, "has a measured series"),
        ({"climate.pet": "unchanged", "climate.pet_percent": 4}, "only the choice percent"),
        ({"climate.pet": "percent"}, "Change of evapotranspiration"),
        ({"climate.colour": 2}, "no option climate.colour"),
    ],
)
def test_wrong_choices_say_what_is_wrong(finished, choices, message):
    with pytest.raises(StepError, match=message):
        climate.make(Project(finished), CHANGE | choices)
    assert not (finished / "climate-alternatives").exists()


@pytest.mark.parametrize(
    ("choices", "message"),
    [
        ({"climate.remove": "flow"}, "Trend to remove"),
        ({"climate.remove": "precipitation", "climate.reference": 1999}, "from 2001 to 2012"),
        ({"climate.remove": "precipitation", "climate.reference": 2001.5}, "whole year"),
        ({"climate.remove": "precipitation", "climate.precipitation": 5}, "does not use"),
        ({"climate.remove": "temperature"}, "choose how it follows"),
    ],
)
def test_wrong_choices_for_a_trend(finished, choices, message):
    with pytest.raises(StepError, match=message):
        climate.make(Project(finished), DETREND | choices)


def test_a_table_that_is_not_that_of_the_preparation_is_refused(basin):
    path = basin / "run/tables/P.txt"
    path.write_text(path.read_text().replace("2001", "2002", 1))
    with pytest.raises(StepError, match="P.txt in the model folder is not the file"):
        make(basin)


def test_hours_get_the_change_of_their_month(tmp_path):
    """The last hour of a month belongs to that month, also when a row names its end."""
    steps = Steps.between("2001-01-31", "2001-02-01", 1)
    assert steps.n == 48
    basin = write_basin(tmp_path / "basin")
    toml = (basin / "maps.toml").read_text().replace("dt_hours = 24", "dt_hours = 1")
    toml = toml.replace("[forcing]  ", '[forcing]\nlabel = "end"\n#')
    start = toml.index("[forcing.pet]")
    pet = '[forcing.pet]\nseries = "series/hourly.csv"\nlayout = "long"\nmissing_values = [-9999]\n'
    toml = toml[:start] + pet
    (basin / "maps.toml").write_text(toml)
    text = (basin / "series/precip_hourly.csv").read_text()
    (basin / "series/hourly.csv").write_text("\n".join(
        line for line in text.splitlines() if not line.startswith("1003")))  # fmt: skip
    for name in list(Project(basin).steps):
        Project(basin).run(name)
    _, out = make(basin, precipitation="50" + ",0" * 11)
    old, new = both(basin, out, "P.txt")
    assert table(out / "tables/P.txt")[-1, :4].tolist() == [2001, 2, 1, 0]
    assert np.array_equal(new, np.round(old * 1.5, 3)) and old[-1].max() >= 0


def test_the_command_line_writes_the_answer(basin, tmp_path):
    choices, out = tmp_path / "c.json", tmp_path / "r.json"
    choices.write_text(json.dumps(CHANGE))
    assert cli.main(["step", str(basin), "climate", "--choices", str(choices), "-o", str(out)]) == 0
    told = json.loads(out.read_text())
    assert told["climate"]["manifest"]["name"] == "wet" and told["previews"] == []
    assert [t["name"] for t in told["tables"]] == ["climate_change", "climate_years"]
    assert len(told["tables"][1]["rows"]) == 12


@pytest.fixture(scope="module")
def rough(tmp_path_factory):
    """The rainfall table has whole millimetres."""
    part = "[forcing.precipitation]\n"
    return basin_with(
        tmp_path_factory.mktemp("rough") / "basin", FORCING.replace(part, part + "decimals = 0\n")
    )


def test_a_change_that_the_table_cannot_hold_is_refused(rough, snowy):
    """The plan has the decimals of the files, so it cannot tell of a change that is not there."""
    with pytest.raises(StepError, match="not too small for the decimals"):
        make(rough, precipitation=0.1)
    with pytest.raises(StepError, match="not too small for the decimals"):
        make(snowy, WARM, temperature=0.000001, pet="unchanged")


def test_the_mean_change_is_that_of_the_files(rough, snowy, tmp_path):
    folder = shutil.copytree(rough, tmp_path / "rough")
    told, out = make(folder, precipitation=5)
    old, new = both(folder, out, "P.txt")
    assert np.array_equal(new, np.round(new)) and told["tables"][0]["changed"] == (old != new).sum()
    weights = climate._weather(Project(folder)).precipitation.weights
    [rain] = [c for c in told["change"] if c["variable"] == "precipitation"]
    assert rain["percent"] == pytest.approx(100 * ((new - old) @ weights).sum()
                                            / (old @ weights).sum(), abs=1e-3)  # fmt: skip
    folder = shutil.copytree(snowy, tmp_path / "snowy")
    told, _ = make(folder, WARM, name="little", temperature=0.014, pet="unchanged")
    [warm] = [c for c in told["change"] if c["variable"] == "temperature"]
    assert warm["difference"] == pytest.approx(0.01, abs=1e-6)


def test_other_weights_make_another_alternative(basin, monkeypatch):
    """The means and trends come from the weights of the stations, which are in no table."""
    make(basin)
    equal = lambda self, station, columns: (np.full(columns, 1 / columns), "other")  # noqa: E731
    monkeypatch.setattr(climate.Weather, "_weights", equal)
    with pytest.raises(StepError, match="wet"):
        make(basin)


def test_a_station_without_any_temperature(computed, tmp_path):
    """Its evapotranspiration is that of a neighbour, and other alternatives stay possible."""
    folder = shutil.copytree(computed, tmp_path / "basin")
    file = folder / "series/t.csv"
    rows = [line.split(",") for line in file.read_text().splitlines()]
    file.write_text("".join(f"{r[0]},{r[1]},{r[2] if n == 0 else ''}\n"
                            for n, r in enumerate(rows)))  # fmt: skip
    for name in list(Project(folder).steps):
        Project(folder).run(name)
    project = Project(folder)
    climate.series(project, {})
    assert project.climate["trends"]["temperature"]["years"] == 12
    told, _ = make(folder)
    assert [t["input"] for t in told["tables"]] == ["precip_file"]
    told, _ = make(folder, WARM, pet="recompute")
    assert [t["input"] for t in told["tables"]] == ["pet_file"]
