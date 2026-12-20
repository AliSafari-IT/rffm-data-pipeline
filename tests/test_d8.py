import numpy as np
import pytest

from rffm_data_pipeline.maps import d8

E, SE, S, SW, W, NW, N, NE = 1, 2, 4, 8, 16, 32, 64, 128


def net_of(fdir, valid=None):
    return d8.build_network(np.asarray(fdir), valid)


def test_build_network_downstream_and_steps():
    # 1x3 row flowing east, last cell leaves the grid.
    net = net_of([[E, E, E]])
    assert net.down.tolist() == [1, 2, -1]
    assert net.step.tolist() == [1.0, 1.0, 0.0]
    # diagonal step length is sqrt(2)
    net = net_of([[SE, 0], [0, E]], np.array([[True, False], [False, True]]))
    assert net.down[0] == 3
    assert net.step[0] == pytest.approx(np.sqrt(2))


def test_flow_into_nodata_ends_the_path():
    valid = np.array([[True, False]])
    net = net_of([[E, E]], valid)
    assert net.down.tolist() == [-1, -1]


def test_cycle_is_reported():
    with pytest.raises(d8.FlowCycleError):
        net_of([[E, W]])


def confluence():
    # Two sources (row 0, cols 0 and 2) meet at (1, 1), then flow south twice.
    fdir = np.array(
        [
            [SE, S, SW],
            [0, S, 0],
            [0, S, 0],
        ]
    )
    valid = fdir > 0
    return net_of(fdir, valid), valid


def test_flow_accumulation_counts_upstream_cells_only():
    net, valid = confluence()
    acc = d8.flow_accumulation(net)
    assert acc[0, 0] == 0 and acc[0, 1] == 0
    assert acc[1, 1] == 3
    assert acc[2, 1] == 4
    assert np.isnan(acc[1, 0])
    weighted = d8.flow_accumulation(net, weight=np.full((3, 3), 2.0))
    assert weighted[2, 1] == 8


def test_shreve_links_and_watersheds():
    net, valid = confluence()
    streams = valid.copy()
    order = d8.shreve_order(net, streams)
    assert order[0, 0] == order[0, 1] == order[0, 2] == 1
    assert order[1, 1] == 3 and order[2, 1] == 3
    links = d8.stream_links(net, streams)
    # three source links (each one cell) and one link from the junction down
    assert sorted(np.unique(links[links > 0]).tolist()) == [1, 2, 3, 4]
    assert links[1, 1] == links[2, 1]
    assert len({links[0, 0], links[0, 1], links[0, 2], links[1, 1]}) == 4
    ws = d8.watersheds(net, links)
    assert np.array_equal(ws[valid], links[valid])


def test_stream_links_split_at_breaks():
    net = net_of([[E, E, E, E]])
    streams = np.ones((1, 4), dtype=bool)
    assert d8.stream_links(net, streams).tolist() == [[1, 1, 1, 1]]
    breaks = np.array([[False, True, False, False]])
    assert d8.stream_links(net, streams, breaks).tolist() == [[1, 1, 2, 2]]


def test_watersheds_follow_flow_to_first_label():
    net = net_of([[E, E, E, E]])
    labels = np.array([[0, 0, 7, 0]])
    assert d8.watersheds(net, labels).tolist() == [[7, 7, 7, 0]]


def test_flow_length_uses_mean_of_end_weights():
    net = net_of([[E, E, E]])
    assert d8.flow_length(net, 10.0).tolist() == [[20.0, 10.0, 0.0]]
    w = np.array([[1.0, 3.0, 5.0]])
    # steps: (1+3)/2*10 = 20, (3+5)/2*10 = 40
    assert d8.flow_length(net, 10.0, w).tolist() == [[60.0, 40.0, 0.0]]
    # a NaN weight at either end makes the step free
    w = np.array([[1.0, np.nan, 5.0]])
    assert d8.flow_length(net, 10.0, w).tolist() == [[0.0, 0.0, 0.0]]


def test_flow_length_diagonal():
    valid = np.array([[True, False], [False, True]])
    net = net_of([[SE, 0], [0, E]], valid)
    fl = d8.flow_length(net, 30.0)
    assert fl[0, 0] == pytest.approx(30 * np.sqrt(2))


def test_upstream_of():
    net, valid = confluence()
    up = d8.upstream_of(net, 1 * 3 + 1)
    assert up.sum() == 4 and not up[2, 1]


def test_code_conversions():
    # GRASS: 1 NE, 2 N, 3 NW, 4 W, 5 SW, 6 S, 7 SE, 8 E; negative = leaves region
    grass = np.array([1, 2, 3, 4, 5, 6, 7, 8, -8, 0])
    assert d8.grass_to_esri(grass).tolist() == [NE, N, NW, W, SW, S, SE, E, E, 0]
    # degrees counter-clockwise from east (r.fill.dir format=grass)
    deg = np.array([45, 90, 135, 180, 225, 270, 315, 360, 0])
    assert d8.degrees_to_esri(deg).tolist() == [NE, N, NW, W, SW, S, SE, E, 0]
    # QGIS Wang & Liu: 0 N, 1 NE, ... 7 NW
    wl = np.array([0, 1, 2, 3, 4, 5, 6, 7, -1, np.nan])
    assert d8.wangliu_to_esri(wl).tolist() == [N, NE, E, SE, S, SW, W, NW, 0, 0]


def test_esri_direction_steepest_and_ties():
    z = np.array(
        [
            [9.0, 9.0, 9.0],
            [9.0, 5.0, 4.0],
            [9.0, 3.0, 9.0],
        ]
    )
    d = d8.esri_flow_direction(z)
    assert d[1, 1] == S  # drop 2 south beats 1 east
    # equal drops to east and south: ArcInfo prefers south
    z = np.array([[5.0, 4.0], [4.0, 9.0]])
    assert d8.esri_flow_direction(z)[0, 0] == S
    # equal drops to west and north: ArcInfo prefers west
    z = np.array([[9.0, 4.0], [4.0, 5.0]])
    assert d8.esri_flow_direction(z)[1, 1] == W


def test_esri_direction_edges_and_flats():
    # A flat plateau draining through one exit on the east edge; edge cells with no
    # lower neighbour flow out of the grid.
    z = np.full((3, 5), 10.0)
    z[1, 4] = 9.0  # exit
    d = d8.esri_flow_direction(z)
    net = d8.build_network(d)
    acc = d8.flow_accumulation(net)
    # every interior flat cell drains, the network has no loops
    assert (d[1, 1:4] > 0).all()
    assert d[1, 3] == E  # next to the exit, cardinal first
    assert acc[1, 4] >= 3
