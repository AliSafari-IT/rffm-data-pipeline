"""The WetSpa recipe's formulas, checked against values worked out by hand."""

import numpy as np
import pytest

from rffm_data_pipeline.maps import d8
from rffm_data_pipeline.maps.recipes import get_recipe, wetspa


@pytest.fixture(scope="module")
def default_tables():
    tabs, used = wetspa.load_tables([])
    assert set(used.values()) == {"default"}
    return tabs


def test_default_tables_cover_classes(default_tables):
    assert len(default_tables["soil_remap"]) == 12
    assert len(default_tables["landuse_remap"]) == 17
    idx = {int(r["index"]) for r in default_tables["runoff_coefficient"]}
    assert idx == {g * 100 + s for g in range(1, 7) for s in range(1, 13)}


def test_runoff_coefficient(default_tables):
    # forest (group 1) on sand: C0 = 0.03, S0 = 0.68; slope 10 % -> S = 0.1
    index = np.array([[101, 601]])
    valid = np.ones_like(index, dtype=bool)
    s = np.array([[0.1, 0.1]])
    opts = wetspa.merge_options({})
    c = wetspa.runoff_coefficient(
        index, valid, s, np.array([[1, 17]]), default_tables["runoff_coefficient"], opts
    )
    c0, s0 = 3 / 100.0001, 680 / 1000.0001
    assert c[0, 0] == pytest.approx(c0 + (1 - c0) * 0.1 / (0.1 + s0))
    assert c[0, 1] == pytest.approx(1.0, abs=1e-5)  # impervious: S0 = 0
    # urban cells: C (1 - imp) + imp
    cu = wetspa.runoff_coefficient(
        index[:, :1], valid[:, :1], s[:, :1], np.array([[13]]),
        default_tables["runoff_coefficient"], opts,
    )  # fmt: skip
    assert cu[0, 0] == pytest.approx(c[0, 0] * 0.7 + 0.3)


def test_depression(default_tables):
    index = np.array([[101]])
    d = wetspa.depression(index, index > 0, np.array([[0.05]]), default_tables["depression"])
    assert d[0, 0] == pytest.approx(np.exp(np.log(800 / 100.0001 + 0.0001) - 9.5 * 0.05))


def test_radius_and_velocity(default_tables):
    acc = np.array([[0.0, 999.0]])
    opts = wetspa.merge_options({"radius_frequency": "T10"})
    r = wetspa.hydraulic_radius(acc, 30.0, default_tables["radius"], opts)
    assert r[0, 1] == pytest.approx(0.12 * (1000 * 900 / 1e6) ** 0.52)
    v = wetspa.flow_velocity(np.array([[0.05, 0.05]]), r, np.array([[0.04, 4.0]]), opts)
    raw = 1 / 0.05 * r[0, 0] ** (2 / 3) * 0.2
    assert v[0, 0] == pytest.approx(max(raw, 0.005))
    assert v[0, 1] == 3.0  # clamped to the upper limit
    unclamped = wetspa.flow_velocity(
        np.array([[0.05]]), r[:, 1:], np.array([[4.0]]), {"velocity_limits": []}
    )
    assert unclamped[0, 0] > 3.0


def test_manning_methods(default_tables):
    landuse = np.array([[1, 10, 10, 10]])
    valid = np.ones_like(landuse, dtype=bool)
    order = np.array([[0, 1, 3, 5]])
    streams = order > 0
    rows = default_tables["landuse_remap"]
    opts = wetspa.merge_options({})
    n = wetspa.manning_n(landuse, valid, order, streams, rows, opts)
    assert n[0, 0] == pytest.approx(40 / 100.001)  # land: forest
    assert n[0, 1] == pytest.approx(0.055)  # order 1: lowest-order n
    assert n[0, 3] == pytest.approx(0.025)  # highest order
    assert n[0, 2] == pytest.approx(0.04)  # halfway
    const = wetspa.merge_options({"channel_manning": {"method": "constant", "value": 0.03}})
    assert wetspa.manning_n(landuse, valid, order, streams, rows, const)[0, 2] == 0.03
    table = wetspa.merge_options({"channel_manning": {"method": "table"}})
    n_table = wetspa.manning_n(landuse, valid, order, streams, rows, table)
    assert n_table[0, 2] == pytest.approx(35 / 100.001)  # 14th row: IGBP class 14


def test_travel_times_on_a_line():
    # 3 cells flowing east, v = 0.6 m/s (c = 1 m/s), R = 1, S = 0.01
    net = d8.build_network(np.array([[1, 1, 1]]))
    v = np.full((1, 3), 0.6)
    t = wetspa.travel_times(net, 100.0, v, np.ones((1, 3)), np.full((1, 3), 0.01), None)
    assert t["t0_h"][0].tolist() == pytest.approx([200 / 3600, 100 / 3600, 0.0])
    damp = 0.6 * 1.0 / (0.01 * 2.0)
    assert t["delta_h"][0, 0] == pytest.approx(np.sqrt(200 * damp * 2 / 1.0) / 3600)
    # the last cell is a river cell: t0_s stops there, half a step on the way in
    link = np.array([[False, False, True]])
    t = wetspa.travel_times(net, 100.0, v, np.ones((1, 3)), np.full((1, 3), 0.01), link)
    assert t["t0_s"][0].tolist() == pytest.approx([150 / 3600, 50 / 3600, 0.0])


def test_initial_moisture_range():
    acc = np.array([[0.0, 10.0, 1000.0, 100000.0]])
    slope = np.array([[50.0, 10.0, 1.0, 0.01]])
    m = wetspa.initial_moisture(acc, slope, 900.0, 0.3)
    assert m[0, 0] == pytest.approx(0.3)
    assert m[0, 3] == 1.0
    assert np.all(np.diff(m[0]) > 0)


def test_options_and_registry():
    with pytest.raises(ValueError):
        wetspa.merge_options({"nope": 1})
    assert get_recipe("WetSpa").name == "wetspa"
    with pytest.raises(ValueError):
        get_recipe("unknown")
