"""End-to-end run on the synthetic basin; needs qgis_process (the QGIS Docker image).

Regenerate the golden summary after an intended change with
``RFFM_UPDATE_GOLDEN=1 pytest -m qgis`` inside the image.
"""

import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.maps import d8, prepare_maps
from rffm_data_pipeline.maps.grid import read_ascii
from rffm_data_pipeline.maps.recipes.wetspa import WetSpa

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"
GOLDEN = Path(__file__).parent / "data" / "synthetic_expected.json"

pytestmark = [
    pytest.mark.qgis,
    pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process"),
]


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("maps")
    result = prepare_maps(EXAMPLE, out)
    return result, out


def grid(out, name):
    return read_ascii(out / f"{name}.asc").data


def test_all_wetspa_maps_written(run):
    result, out = run
    expected = set(WetSpa.maps) | {"thiessen_p", "thiessen_e", "moisture"}
    assert expected <= set(result.maps)
    lat = read_ascii(out / "mask.asc").lattice
    for name in result.maps:
        assert read_ascii(out / f"{name}.asc").lattice.same_as(lat), name
    assert {"flowdir", "flowacc", "manning", "velocity"} <= set(result.intermediate)
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["terrain"]["outlet_cell"] == [79, 30]


def test_maps_are_physically_sensible(run):
    _, out = run
    mask = ~np.isnan(grid(out, "mask"))
    for name in ("elevation", "slope", "runoff_co", "t0_h", "conductivity", "thiessen_p"):
        assert np.array_equal(~np.isnan(grid(out, name)), mask), name
    assert np.nanmin(grid(out, "slope")) >= 0.01
    runoff = grid(out, "runoff_co")
    assert np.nanmin(runoff) > 0 and np.nanmax(runoff) <= 1.0 + 1e-6
    t0_h, t0_s = grid(out, "t0_h"), grid(out, "t0_s")
    assert np.all(t0_s[mask] <= t0_h[mask] + 1e-9)
    assert t0_h[79, 30] == 0  # the outlet
    # travel time decreases downstream along every flow path
    fdir = np.nan_to_num(read_ascii(out / "intermediate" / "flowdir.asc").data).astype(int)
    net = d8.build_network(fdir, mask)
    has = net.down >= 0
    flat_t = t0_h.ravel()
    assert np.all(flat_t[has] >= flat_t[net.down[has]])
    # one subcatchment per link, numbered alike
    link, ws = grid(out, "link"), grid(out, "watershed")
    assert set(np.unique(link[~np.isnan(link)])) == set(np.unique(ws[~np.isnan(ws)]))
    assert set(np.unique(grid(out, "thiessen_p")[mask])) == {1, 2, 3}
    vel = read_ascii(out / "intermediate" / "velocity.asc").data
    assert np.nanmin(vel) >= 0.005 and np.nanmax(vel) <= 3.0


def test_matches_golden_summary(run):
    result, out = run
    manifest = json.loads((out / "manifest.json").read_text())
    summary = {"terrain": manifest["terrain"], "maps": manifest["maps"]}
    if os.environ.get("RFFM_UPDATE_GOLDEN"):
        GOLDEN.parent.mkdir(exist_ok=True)
        GOLDEN.write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    golden = json.loads(GOLDEN.read_text())
    assert summary["terrain"] == golden["terrain"]
    assert set(summary["maps"]) == set(golden["maps"])
    for name, stats in golden["maps"].items():
        for key, value in stats.items():
            assert summary["maps"][name][key] == pytest.approx(value, rel=1e-6, abs=1e-9), (
                name,
                key,
            )


def test_forcing_matches_the_thiessen_grids(run, tmp_path):
    """The forcing tables have a column for every station the Thiessen grids use."""
    from rffm_data_pipeline.forcing import ForcingConfig, build_forcing

    _, out = run
    cfg = ForcingConfig.load(EXAMPLE)
    cfg.maps_dir = out
    report = build_forcing(cfg, tmp_path).report["tables"]
    assert report["P.txt"]["thiessen"]["columns_used"] == [1, 2, 3]
    assert report["PET.txt"]["thiessen"]["columns_used"] == [1, 2]
    assert report["T.txt"]["thiessen"] == {"grid": None}  # no thiessen_t in this project


def test_forcing_water_balance_on_the_prepared_mask(run, tmp_path):
    """The outlet's balance uses the prepared mask and the Thiessen cells inside it."""
    from rffm_data_pipeline.forcing import ForcingConfig, build_forcing

    _, out = run
    cfg = ForcingConfig.load(EXAMPLE)
    cfg.maps_dir = out
    b = build_forcing(cfg, tmp_path).report["water_balance"]["Q.txt"]
    assert b["area_from"] == "mask.asc" and 0 < b["area_km2"] <= 4.32
    assert b["p_from"] == "Thiessen cells (thiessen_p.asc)"
    (year,) = b["years"]
    assert 0.05 < year["runoff_ratio"] < 0.9, year
