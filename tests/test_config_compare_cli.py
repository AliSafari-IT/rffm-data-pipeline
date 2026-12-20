import filecmp
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps.compare import compare_arrays, compare_dirs, markdown_report
from rffm_data_pipeline.maps.config import ConfigError, ProjectConfig
from rffm_data_pipeline.maps.grid import Grid, Lattice, write_ascii
from rffm_data_pipeline.maps.synthetic import write_basin

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"


def test_synthetic_example_is_up_to_date(tmp_path):
    """examples/synthetic is what `rffm-maps synthetic` writes."""
    write_basin(tmp_path)
    for path in tmp_path.rglob("*"):
        if path.is_file():
            committed = EXAMPLE / path.relative_to(tmp_path)
            assert committed.exists(), committed
            assert filecmp.cmp(path, committed, shallow=False), committed


def test_load_example_config():
    cfg = ProjectConfig.load(EXAMPLE)
    assert cfg.model == "wetspa"
    assert cfg.elevation == EXAMPLE / "data" / "elevation.asc"
    assert set(cfg.stations) == {"p", "e"}
    assert cfg.terrain.stream_threshold == 20
    assert cfg.terrain.link_threshold == 150
    assert cfg.terrain.outlet == (500915.0, 4500015.0)
    assert cfg.terrain.direction == "arcinfo"
    assert cfg.model_options["initial_moisture"] == {"min_saturation": 0.2}


@pytest.mark.parametrize(
    "raw",
    [
        {"inputs": {}},
        {"inputs": {"elevation": "e.asc"}, "terrain": {"bogus": 1}},
        {"inputs": {"elevation": "e.asc"}, "terrain": {"fill": "magic"}},
        {"inputs": {"elevation": "e.asc"}, "terrain": {"direction": "magic"}},
        {"inputs": {"elevation": "e.asc"}, "terrain": {"outlet": [1]}},
        {"inputs": {"elevation": "e.asc"}, "terrain": {"drainage": [{"path": "x"}]}},
    ],
)
def test_config_errors(raw, tmp_path):
    with pytest.raises(ConfigError):
        ProjectConfig.from_dict(raw, tmp_path)


def test_drainage_layers(tmp_path):
    cfg = ProjectConfig.from_dict(
        {
            "inputs": {"elevation": "e.asc"},
            "terrain": {"drainage": [{"path": "roads.gpkg", "lower": 0.4}]},
        },
        tmp_path,
    )
    assert cfg.terrain.drainage[0].path == tmp_path.resolve() / "roads.gpkg"
    assert cfg.terrain.drainage[0].lower == 0.4


def test_compare_values_and_ids():
    ref = np.array([[1.0, 2.0, np.nan], [4.0, 5.0, 6.0]])
    new = np.array([[1.0, 2.1, 3.0], [4.0, 5.0, np.nan]])
    r = compare_arrays("t0_h", new, ref)
    assert r.common_cells == 4 and r.same_share == 0.75
    assert r.max_abs == pytest.approx(0.1)
    ids_ref = np.array([[1.0, 1.0, 2.0, 2.0]])
    ids_new = np.array([[5.0, 5.0, 9.0, 5.0]])
    r = compare_arrays("link", ids_new, ids_ref)
    assert r.kind == "id" and r.same_share == 0 and r.match_share == 0.75
    assert "link (id)" in markdown_report([r])


def test_compare_dirs_and_cli(tmp_path, capsys):
    lat = Lattice(2, 2, 0.0, 0.0, 10.0)
    for name, folder, value in [("slope", "a", 1.0), ("slope", "b", 1.005)]:
        write_ascii(tmp_path / folder / f"{name}.asc", Grid(np.full((2, 2), value), lat))
    results = compare_dirs(tmp_path / "a", tmp_path / "b")
    assert [r.name for r in results] == ["slope"]
    assert results[0].match_share == 1.0  # within 1 %
    assert main(["compare", str(tmp_path / "a"), str(tmp_path / "b")]) == 0
    assert "| slope |" in capsys.readouterr().out
    assert main(["compare", str(tmp_path / "a"), str(tmp_path / "b"), "--min-match", "1.1"]) == 1


def test_cli_tables_and_synthetic(tmp_path):
    assert main(["tables", str(tmp_path / "t")]) == 0
    assert (tmp_path / "t" / "soil_remap.csv").exists()
    assert main(["synthetic", str(tmp_path / "s")]) == 0
    assert (tmp_path / "s" / "maps.toml").exists()
