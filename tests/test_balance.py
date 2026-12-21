"""Specific discharge and water balance per gauge (forcing/balance.py)."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.forcing import ForcingConfig, ForcingError, build_forcing
from rffm_data_pipeline.forcing.balance import (
    BalanceError,
    Catchment,
    catchment,
    column_weights,
    q_to_mm,
    water_balance,
)
from rffm_data_pipeline.maps.config import ConfigError
from rffm_data_pipeline.maps.grid import Grid, Lattice, write_ascii

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"
LAT = Lattice(4, 3, 0.0, 0.0, 100.0)  # 4 columns, 3 rows of 1 ha


def grid(path: Path, rows) -> Path:
    write_ascii(path, Grid(np.array(rows, dtype=np.int32), LAT))
    return path


# -- units and area -------------------------------------------------------------------


def test_q_to_mm():
    # 1 m³/s for a day over 86.4 km² is 1 mm.
    np.testing.assert_allclose(q_to_mm(np.array([1.0, 2.0]), 86.4, 24), [1.0, 2.0])
    # 1 m³/s for an hour over 3.6 km² is 1 mm; NaN stays missing.
    out = q_to_mm(np.array([1.0, np.nan]), 3.6, 1)
    assert out[0] == pytest.approx(1.0) and np.isnan(out[1])


def test_catchment_area_from_grid(tmp_path):
    mask = grid(tmp_path / "mask.asc", [[1, 1, 0, -9999], [1, 1, 1, 1], [0, 0, 0, 1]])
    basin = catchment(None, mask, None)
    assert basin.area_km2 == pytest.approx(7 * 0.01)  # seven 100 m cells
    assert basin.source == "mask.asc" and basin.cells.sum() == 7

    ws = grid(tmp_path / "watershed.asc", [[1, 1, 2, 2], [1, 3, 3, 2], [3, 3, 3, 2]])
    sub = catchment(None, ws, [2, 3])
    assert sub.area_km2 == pytest.approx(0.09) and sub.source == "watershed.asc (2, 3)"
    # area_km2 wins over the grid's cells for the area, the cells stay for the weights.
    given = catchment(12.5, ws, [1])
    assert given.area_km2 == 12.5 and given.cells.sum() == 3

    with pytest.raises(BalanceError, match="no catchment cells with values"):
        catchment(None, ws, [9])
    with pytest.raises(BalanceError, match="no catchment grid"):
        catchment(None, tmp_path / "none.asc", None)
    with pytest.raises(BalanceError, match="set area_km2 or catchment"):
        catchment(None, None, None)


def test_column_weights_from_thiessen(tmp_path):
    mask = grid(tmp_path / "mask.asc", [[1, 1, 1, 1], [1, 1, 1, 1], [0, 0, 0, 0]])
    thiessen = grid(tmp_path / "thiessen_p.asc", [[1, 1, 1, 2], [2, 2, 2, 2], [3, 3, 3, 3]])
    basin = catchment(None, mask, None)
    w, how = column_weights(3, thiessen, basin)
    np.testing.assert_allclose(w, [3 / 8, 5 / 8, 0.0])  # station 3 lies outside
    assert how == "Thiessen cells (thiessen_p.asc)"
    w, how = column_weights(3, tmp_path / "none.asc", basin)
    np.testing.assert_allclose(w, [1 / 3] * 3)
    assert how == "mean of the stations"
    w, _ = column_weights(2, None, Catchment(10.0, "area_km2"))
    np.testing.assert_allclose(w, [0.5, 0.5])


# -- the balance ----------------------------------------------------------------------


def daily(start: str, end: str) -> np.ndarray:
    return np.arange(np.datetime64(start), np.datetime64(end)).astype("datetime64[m]")


def test_balance_per_year_and_warnings():
    starts = daily("2001-01-01", "2004-01-01")
    n = starts.size
    years = starts.astype("datetime64[Y]").astype(int) + 1970
    basin = Catchment(86.4, "area_km2")  # 1 m³/s for a day = 1 mm
    p = np.full(n, 2.0)  # 2 mm a day
    pet = np.full(n, 1.5)
    q = np.where(years == 2001, 0.8, 0.0)  # ratio 0.4
    q[years == 2002] = 2.5  # Q > P
    q[years == 2003] = 0.02  # ratio 0.01, but Q is mostly missing
    q[(years == 2003) & (np.arange(n) % 2 == 0)] = np.nan
    info, warnings = water_balance(q, starts, 24, basin, p, pet)

    y = {r["period"]: r for r in info["years"]}
    assert set(y) == {"2001", "2002", "2003"}
    assert y["2001"]["p_mm"] == pytest.approx(730) and y["2001"]["q_mm"] == pytest.approx(292)
    assert y["2001"]["runoff_ratio"] == pytest.approx(0.4)
    assert y["2001"]["p_minus_q_mm"] == pytest.approx(438)
    assert y["2001"]["pet_mm"] == pytest.approx(547.5)
    assert y["2001"]["et_over_pet"] == pytest.approx(438 / 547.5, rel=1e-3)
    assert y["2003"]["q_coverage"] == pytest.approx(0.5, abs=0.01)
    # Sums over the steps with Q only.
    assert y["2003"]["p_mm"] == pytest.approx(2.0 * 182)
    assert info["period"]["steps"] == n
    assert len(warnings) == 1 and warnings[0].startswith("water balance 2002: Q 912 mm > P 730")

    # A stricter coverage, then the incomplete year is checked too.
    _, warnings = water_balance(q, starts, 24, basin, p, pet, (0.05, 0.9), 0.45)
    assert any("2003: runoff ratio 0.01 outside 0.05–0.9" in w for w in warnings)
    _, warnings = water_balance(q, starts, 24, basin, p, None, (0.5, 0.9), 0.9)
    assert any("2001: runoff ratio 0.40 outside 0.5–0.9" in w for w in warnings)


def test_balance_without_discharge():
    starts = daily("2001-01-01", "2001-01-11")
    info, warnings = water_balance(
        np.full(10, np.nan), starts, 24, Catchment(1.0, "area_km2"), np.ones(10)
    )
    assert info["years"][0]["q_mm"] is None and info["years"][0]["q_coverage"] == 0
    assert warnings == []


# -- in the forcing stage -------------------------------------------------------------


def project(tmp_path, extra: str = "") -> Path:
    p = tmp_path / "p"
    shutil.copytree(EXAMPLE, p, ignore=shutil.ignore_patterns("maps"))
    if extra:
        with (p / "maps.toml").open("a") as f:
            f.write(extra)
    return p


def test_synthetic_balance_from_the_mask(tmp_path):
    p = project(tmp_path)
    (p / "maps").mkdir()
    lat = Lattice(60, 80, 500000.0, 4500000.0, 30.0)  # the synthetic DEM's lattice
    mask = np.zeros((80, 60), dtype=np.int32)
    mask[20:70, 10:50] = 1  # 2,000 cells of 900 m², 1.8 km²
    write_ascii(p / "maps" / "mask.asc", Grid(mask, lat))
    th = np.ones((80, 60), dtype=np.int32)
    th[:, 30:] = 2
    write_ascii(p / "maps" / "thiessen_p.asc", Grid(th, lat))
    result = build_forcing(p, tmp_path / "out")

    b = json.loads(result.manifest.read_text())["water_balance"]["Q.txt"]
    assert b["area_km2"] == pytest.approx(1.8) and b["area_from"] == "mask.asc"
    assert b["p_from"] == "Thiessen cells (thiessen_p.asc)"
    assert b["pet_from"] == "mean of the stations"  # no thiessen_e.asc
    (year,) = b["years"]
    assert year["period"] == "2001" and year["steps"] == 31
    assert year["q_coverage"] == pytest.approx(29 / 31, abs=1e-4)
    assert 0 < year["runoff_ratio"] < 1 and year["p_mm"] > year["q_mm"]

    # Q in mm is the mean flow times the step over the area.
    q_txt = [ln.split("\t")[4] for ln in result.tables["Q.txt"].read_text().splitlines()[1:]]
    q = np.array([float(v) for v in q_txt if v != "-999"])
    assert year["q_mm"] == pytest.approx(q.sum() * 86400 / 1.8e6 * 1000, rel=1e-3)
    p_txt = [ln.split("\t") for ln in result.tables["P.txt"].read_text().splitlines()[1:]]
    pm = np.array([[float(v) for v in r[4:]] for r in p_txt])
    known = np.array([v != "-999" for v in q_txt])
    weights = np.array([1000, 1000, 0]) / 2000  # mask cells west and east of column 30
    assert year["p_mm"] == pytest.approx((pm[known] @ weights).sum(), abs=0.01)

    report = (tmp_path / "out" / "qc-report.md").read_text()
    assert "## Water balance" in report and "| 2001 | 94% |" in report


def test_balance_skipped_or_set_by_area(tmp_path):
    p = project(tmp_path)
    result = build_forcing(p, tmp_path / "a")
    assert "no catchment area" in result.report["water_balance"]["Q.txt"]["skipped"]
    assert "Not computed: no catchment area" in (tmp_path / "a" / "qc-report.md").read_text()

    p = project(tmp_path / "b")
    toml = (
        (p / "maps.toml")
        .read_text()
        .replace('station = "Q_outlet"', 'station = "Q_outlet"\narea_km2 = 0.1')
    )
    (p / "maps.toml").write_text(toml + "\n[forcing.qc]\nrunoff_ratio = [0.05, 0.8]\n")
    result = build_forcing(p, tmp_path / "b" / "out")
    b = result.report["water_balance"]["Q.txt"]
    assert b["area_from"] == "area_km2" and b["years"][0]["q_mm"] > b["years"][0]["p_mm"]
    assert any("Q " in w and "> P" in w for w in result.report["tables"]["Q.txt"]["qc_warnings"])

    p = project(tmp_path / "c", "\n[forcing.qc]\nbalance = false\n")
    assert "water_balance" not in build_forcing(p, tmp_path / "c" / "out").report


def test_balance_catchment_grid_missing(tmp_path):
    p = project(tmp_path)
    toml = (
        (p / "maps.toml")
        .read_text()
        .replace('station = "Q_outlet"', 'station = "Q_outlet"\ncatchment = "maps/none.asc"')
    )
    (p / "maps.toml").write_text(toml)
    with pytest.raises(ForcingError, match="outlet: no catchment grid"):
        build_forcing(p, tmp_path / "out")


@pytest.mark.parametrize(
    "extra, message",
    [
        ("[forcing.qc]\nbalance = 1\n", "balance must be true or false"),
        ("[forcing.qc]\nrunoff_ratio = [0.9, 0.1]\n", "runoff_ratio must be"),
        ("[forcing.qc]\nbalance_min_coverage = 0\n", "balance_min_coverage"),
    ],
)
def test_balance_config_errors(tmp_path, extra, message):
    p = project(tmp_path, "\n" + extra)
    with pytest.raises(ConfigError, match=message):
        ForcingConfig.load(p)


@pytest.mark.parametrize(
    "line, message",
    [
        ("area_km2 = -1", "area_km2 must be"),
        ("catchment_ids = [1]", "catchment_ids needs 'catchment'"),
        ('catchment = "maps/watershed.asc"\ncatchment_ids = ["a"]', "catchment_ids must be"),
    ],
)
def test_discharge_catchment_config_errors(tmp_path, line, message):
    p = project(tmp_path)
    toml = (
        (p / "maps.toml")
        .read_text()
        .replace('station = "Q_outlet"', f'station = "Q_outlet"\n{line}')
    )
    (p / "maps.toml").write_text(toml)
    with pytest.raises(ConfigError, match=message):
        ForcingConfig.load(p)
