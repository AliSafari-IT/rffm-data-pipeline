"""Terrain maps rebuilt from their grids (what the QGIS model's last step does), and the
QGIS plugin installer. No QGIS needed."""

import numpy as np
import pytest

from rffm_data_pipeline import cli
from rffm_data_pipeline.maps import d8
from rffm_data_pipeline.maps.grid import Lattice
from rffm_data_pipeline.maps.recipes.base import terrain_maps
from rffm_data_pipeline.maps.terrain import (
    TerrainMaps,
    catchment,
    link_maps,
    stream_network,
    terrain_from_grids,
)
from rffm_data_pipeline.qgis_plugin import METADATA, PLUGIN_NAME, default_plugins_dir


def terrain():
    rng = np.random.default_rng(3)
    nrows, ncols = 30, 40
    rows, cols = np.mgrid[0:nrows, 0:ncols]
    dem = 100 - 0.8 * rows + 0.05 * np.abs(cols - ncols / 2) ** 1.5 + rng.random((nrows, ncols))
    dem[:3, :3] = np.nan
    lat = Lattice(ncols, nrows, 1000.0, 2000.0, 25.0)
    valid = ~np.isnan(dem)
    fdir = d8.esri_flow_direction(np.where(valid, dem, np.nan), valid)
    net = d8.build_network(fdir, valid)
    acc = d8.flow_accumulation(net)
    outlet = lat.center_of(nrows - 1, ncols // 2)
    fdir, valid, cell = catchment(fdir, valid, lat, outlet, 3, net, acc)
    net = d8.build_network(fdir, valid)
    acc = d8.flow_accumulation(net)
    streams, order = stream_network(net, acc, valid, 8)
    links, sheds, _ = link_maps(net, acc, valid, lat, 20)
    return TerrainMaps(
        lattice=lat,
        elevation=np.where(valid, dem, np.nan),
        mask=valid,
        flow_direction=np.where(valid, fdir, 0),
        network=net,
        accumulation=acc,
        streams=streams,
        stream_order=order,
        links=links,
        subcatchments=sheds,
        slope=np.where(valid, 1.0 + rng.random(dem.shape), np.nan),
        thiessen={"p": np.where(valid, 1 + (cols > 20), 0)},
        outlet_cell=cell,
    )


def test_terrain_rebuilt_from_its_maps():
    t = terrain()
    assert t.mask.sum() > 100 and t.links.max() >= 2
    g = terrain_maps(t)
    r = terrain_from_grids(
        g["elevation"], g["flowdir"], g["streamorder"], g["link"], g["watershed"], g["slope"],
        {"p": g["thiessen_p"]},
    )  # fmt: skip
    assert np.array_equal(r.mask, t.mask)
    for name in ("flow_direction", "stream_order", "links", "subcatchments"):
        assert np.array_equal(getattr(r, name), getattr(t, name)), name
    assert np.array_equal(r.streams, t.streams)
    assert np.array_equal(r.accumulation[t.mask], t.accumulation[t.mask])
    assert np.array_equal(r.thiessen["p"], t.thiessen["p"])
    np.testing.assert_array_equal(r.slope, t.slope)
    rebuilt = terrain_maps(r)
    for name, grid in g.items():
        np.testing.assert_array_equal(rebuilt[name].data, grid.data, err_msg=name)


def test_terrain_from_grids_checks_the_grid():
    t = terrain()
    g = terrain_maps(t)
    other = Lattice(40, 30, 0.0, 0.0, 25.0)
    with pytest.raises(ValueError, match="slope"):
        terrain_from_grids(
            g["elevation"], g["flowdir"], g["streamorder"], g["link"], g["watershed"],
            type(g["slope"])(g["slope"].data, other),
        )  # fmt: skip


def test_qgis_plugin_install(tmp_path, capsys):
    assert cli.main(["qgis-plugin", "--plugins-dir", str(tmp_path)]) == 0
    target = tmp_path / PLUGIN_NAME
    meta = (target / "metadata.txt").read_text()
    assert "hasProcessingProvider=yes" in meta and "qgisMaximumVersion=4.99" in meta
    init = (target / "__init__.py").read_text()
    compile(init, "__init__.py", "exec")
    assert "def classFactory(iface)" in init
    assert "qgis_process plugins enable rffm_maps" in capsys.readouterr().out
    assert METADATA.count("{") == METADATA.count("}") == 2


def test_default_plugins_dir(monkeypatch, tmp_path):
    monkeypatch.setattr("sys.platform", "linux")
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path))
    assert default_plugins_dir() == (
        tmp_path / "QGIS" / "QGIS4" / "profiles" / "default" / "python" / "plugins"
    )
