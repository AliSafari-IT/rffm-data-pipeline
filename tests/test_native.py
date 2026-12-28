"""The Fortran kernels and their Python versions give the same maps."""

import shutil

import numpy as np
import pytest

from rffm_data_pipeline.maps import d8, grids, native
from rffm_data_pipeline.maps.grid import Lattice

needs_fortran = pytest.mark.skipif(shutil.which("gfortran") is None, reason="no gfortran")


@pytest.fixture
def both(monkeypatch):
    """Runs a function with the kernels and without them."""

    def run(function):
        monkeypatch.delenv("RFFM_MAPS_NATIVE", raising=False)
        native.library.cache_clear()
        assert native.available()
        fortran = function()
        monkeypatch.setenv("RFFM_MAPS_NATIVE", "0")
        native.library.cache_clear()
        assert not native.available()
        python = function()
        return fortran, python

    yield run
    native.library.cache_clear()


def rough_dem(seed, shape=(70, 90)):
    """Whole metres, so that flats and ties are common, with holes and a ragged edge."""
    rng = np.random.default_rng(seed)
    rows, cols = np.mgrid[0 : shape[0], 0 : shape[1]]
    z = np.round(60 - 0.3 * rows + 3 * np.sin(cols / 7) + rng.normal(size=shape) * 1.5)
    valid = (rows - 35) ** 2 / 1200 + (cols - 45) ** 2 / 2100 < 1 + 0.1 * rng.random(shape)
    valid[30:33, 40:44] = False
    return z, valid


@needs_fortran
@pytest.mark.parametrize("seed", range(4))
def test_whole_chain_is_the_same(both, seed):
    z, valid = rough_dem(seed)
    if seed == 0:
        valid[:] = True  # up to the edge of the grid

    def chain():
        filled = grids.fill_sinks(z, valid)
        fdir = d8.esri_flow_direction(filled, valid)
        net = d8.build_network(fdir, valid)
        acc = d8.flow_accumulation(net)
        streams = valid & (acc >= 25)
        breaks = streams & (acc == np.median(acc[streams]))
        links = d8.stream_links(net, streams, breaks)
        weight = np.where(valid, 1 / (1 + filled), np.nan)
        out = {
            "filled": filled,
            "fdir": fdir,
            "acc": acc,
            "order": d8.shreve_order(net, streams),
            "links": links,
            "watershed": d8.watersheds(net, links),
            "length": d8.flow_length(net, 30.0, weight),
            "slope": grids.slope_percent(filled, streams, 30.0, 0.01),
        }
        return out

    fortran, python = both(chain)
    for name in fortran:
        np.testing.assert_array_equal(fortran[name], python[name], err_msg=name)
    assert (fortran["filled"][valid] >= z[valid]).all()
    assert (fortran["fdir"][valid] > 0).all()  # a filled map has no pits


@needs_fortran
def test_order_of_streams_with_a_gap(both):
    fdir = np.array([[1, 1, 1, 1]])
    streams = np.array([[True, False, True, True]])
    fortran, python = both(lambda: d8.shreve_order(d8.build_network(fdir), streams))
    assert fortran.tolist() == python.tolist() == [[1, 0, 1, 1]]


@needs_fortran
def test_loop_is_reported(both):
    def loop():
        with pytest.raises(d8.FlowCycleError, match="2 cells"):
            d8.build_network(np.array([[1, 16]]))

    both(loop)


@needs_fortran
def test_thiessen_takes_the_nearest_station(both):
    lat = Lattice(40, 30, 1000.0, 2000.0, 10.0)
    mask = np.ones(lat.shape, dtype=bool)
    mask[:, :3] = False
    # the last two are equally far from many cells: the first one counts
    points = [(1100.0, 2100.0, 4), (1350.0, 2250.0, 7), (1200.0, 2020.0, 2), (1200.0, 2020.0, 9)]
    fortran, python = both(lambda: grids.thiessen(points, lat, mask))
    np.testing.assert_array_equal(fortran, python)
    assert set(np.unique(fortran)) == {0, 2, 4, 7}


def test_pit_is_raised_to_its_spill_level():
    z = np.array([[9, 9, 9, 9], [9, 1, 2, 5], [9, 9, 9, 9]], dtype=float)
    filled = grids.fill_sinks(z, np.ones(z.shape, dtype=bool))
    assert filled[1].tolist() == [9, 5, 5, 5]


def test_slope_of_a_plane():
    rows, cols = np.mgrid[0:6, 0:7]
    slope = grids.horn_slope(100.0 - 3.0 * cols, np.ones(rows.shape, dtype=bool), 30.0)
    np.testing.assert_allclose(slope[1:-1], 10.0, rtol=1e-6)


def test_without_a_compiler_numpy_is_used(monkeypatch, tmp_path):
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    monkeypatch.setattr(native.shutil, "which", lambda _: None)
    native.library.cache_clear()
    assert not native.available()
    native.library.cache_clear()
