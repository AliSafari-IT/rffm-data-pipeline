"""rffm-maps check-grids: headers, extent, NODATA holes, user flowdir and subbasins."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps.check import check_grids, crs_name, enclosed_holes, text_report
from rffm_data_pipeline.maps.config import ConfigError, ProjectConfig
from rffm_data_pipeline.maps.grid import NODATA, Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.pipeline import _aligned
from rffm_data_pipeline.maps.synthetic import LATTICE, write_basin

UTM31 = 'PROJCS["WGS_1984_UTM_Zone_31N",GEOGCS["GCS_WGS_1984"]]'
UTM37 = 'PROJCS["WGS 84 / UTM zone 37N",GEOGCS["WGS 84"]]'


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _toml(folder: Path, project: str = "", inputs: str = "") -> None:
    path = folder / "maps.toml"
    text = path.read_text()
    text = text.replace('crs = "EPSG:32631"\n', f'crs = "EPSG:32631"\n{project}', 1)
    text = text.replace('soil = "data/soil.asc"\n', f'soil = "data/soil.asc"\n{inputs}', 1)
    path.write_text(text)


def _prepared(folder: Path) -> Path:
    """Stand-in prepared maps: mask, flowdir and watershed on the elevation grid."""
    maps = folder / "maps"
    elev = read_ascii(folder / "data" / "elevation.asc")
    mask = elev.valid
    fdir = np.where(mask, 4, NODATA).astype(np.int64)  # everything flows south
    cols = np.broadcast_to(np.arange(LATTICE.ncols), LATTICE.shape)
    ws = np.where(mask, 1 + (cols >= 30), NODATA).astype(np.int64)  # west 1, east 2
    write_ascii(maps / "mask.asc", Grid(np.where(mask, 1, NODATA).astype(np.int64), LATTICE))
    write_ascii(maps / "flowdir.asc", Grid(fdir, LATTICE))
    write_ascii(maps / "watershed.asc", Grid(ws, LATTICE))
    return maps


def test_synthetic_basin_is_consistent(basin):
    check = check_grids(basin)
    assert [h.name for h in check.layers] == ["elevation", "landuse", "soil"]
    assert not check.mismatches and not check.failed
    assert all(h.cells == 0 for h in check.holes)
    elev = check.layers[0]
    assert (elev.ncols, elev.nrows, elev.cellsize, elev.nodata) == (60, 80, 30.0, -9999.0)
    assert elev.crs == "EPSG:32631" and elev.crs_source == "[project] crs"
    assert "elevation extent" in check.mask_source
    report = text_report(check)
    assert "all layers on the elevation grid" in report and "4500000" in report


def test_shifted_and_coarser_maps_are_flagged(basin):
    soil = read_ascii(basin / "data" / "soil.asc", "int")
    shifted = replace(soil.lattice, xll=soil.lattice.xll + 15.0, header_text=("", ""))
    write_ascii(basin / "data" / "soil.asc", Grid(soil.data, shifted))
    lu = read_ascii(basin / "data" / "landuse.asc", "int")
    coarse = replace(lu.lattice, ncols=30, nrows=40, cellsize=60.0)
    write_ascii(basin / "data" / "landuse.asc", Grid(lu.data[::2, ::2].copy(), coarse))

    check = check_grids(basin)
    by = {h.name: h for h in check.layers}
    assert any("lower-left corner" in d and "+0.5" in d for d in by["soil"].differences)
    assert any("size 30 x 40" in d for d in by["landuse"].differences)
    assert any("cellsize 60" in d for d in by["landuse"].differences)
    assert not check.failed  # not strict: prepare would resample
    assert "would be resampled" in text_report(check)
    assert [h.name for h in check.holes] == ["elevation"]  # off-grid maps not hole-checked

    assert check_grids(basin, strict=True).failed
    _toml(basin, project="strict = true\n")
    assert check_grids(basin).failed
    assert main(["check-grids", str(basin)]) == 1


def test_crs_from_prj(basin):
    (basin / "data" / "elevation.prj").write_text(UTM31)
    (basin / "data" / "landuse.prj").write_text(UTM37)
    (basin / "data" / "soil.prj").write_text(UTM31)
    check = check_grids(basin)
    by = {h.name: h for h in check.layers}
    assert by["elevation"].crs == "WGS_1984_UTM_Zone_31N" and by["elevation"].crs_source == ".prj"
    assert any("CRS WGS 84 / UTM zone 37N" in d for d in by["landuse"].differences)
    assert by["soil"].on_grid
    assert crs_name(None) is None and crs_name("EPSG:4326") == "EPSG:4326"


def test_nodata_holes_inside_the_catchment(basin):
    soil = read_ascii(basin / "data" / "soil.asc", "int")
    soil.data[40, 20:23] = NODATA
    write_ascii(basin / "data" / "soil.asc", soil)
    elev = read_ascii(basin / "data" / "elevation.asc")
    elev.data[30:32, 40] = np.nan  # an enclosed hole in the DEM
    write_ascii(basin / "data" / "elevation.asc", elev)

    check = check_grids(basin)
    holes = {h.name: h for h in check.holes}
    assert holes["elevation"].cells == 2
    assert holes["soil"].cells == 3
    assert holes["landuse"].cells == 0
    r, c, x, y = holes["soil"].sample[0]
    assert (r, c) == (40, 20) and (x, y) == LATTICE.center_of(40, 20)
    assert "NODATA holes soil: 3 cell(s)" in text_report(check)


def test_enclosed_holes_ignore_the_outside():
    valid = np.ones((6, 6), dtype=bool)
    valid[0, :3] = False  # touches the border: outside
    valid[2:4, 2:4] = False  # enclosed
    valid[5, 5] = False
    assert enclosed_holes(valid).sum() == 4
    assert enclosed_holes(valid)[2:4, 2:4].all()


def test_prepared_mask_is_used(basin):
    maps = _prepared(basin)
    mask = read_ascii(maps / "mask.asc", "int")
    mask.data[10, 10] = NODATA
    write_ascii(maps / "mask.asc", mask)
    check = check_grids(basin)
    assert "prepared mask" in check.mask_source
    assert check.mask_cells == 4648 - 1


def test_user_flowdir_and_subbasins(basin, tmp_path):
    maps = _prepared(basin)
    derived = read_ascii(maps / "flowdir.asc", "int")
    user = derived.data.copy()
    user[50, 30:34] = 2  # four cells to the south-east instead of south
    user[60, 20] = 3  # not an ArcInfo code
    write_ascii(basin / "data" / "flowdir.asc", Grid(user, LATTICE))
    ws = read_ascii(maps / "watershed.asc", "int").data
    sub = np.where(ws == 1, 7, np.where(ws == 2, 3, NODATA))  # other numbering
    sub[20, 30:32] = 7  # two east cells put in the west subbasin
    write_ascii(basin / "data" / "subbasins.asc", Grid(sub.astype(np.int64), LATTICE))
    _toml(basin, inputs='flowdir = "data/flowdir.asc"\nsubbasins = "data/subbasins.asc"\n')

    diff = tmp_path / "diff"
    check = check_grids(basin, diff_dir=diff)
    assert [h.name for h in check.layers][-2:] == ["flowdir", "subbasins"]
    assert [h.name for h in check.holes] == ["elevation", "landuse", "soil"]
    by = {c.name: c for c in check.comparisons}
    assert by["flowdir"].differing_cells == 5 and by["flowdir"].compared_cells == 4648
    assert any("other than ArcInfo" in n for n in by["flowdir"].notes)
    assert by["subbasins"].differing_cells == 2
    assert "2 user subbasin(s), 2 derived watershed(s)" in by["subbasins"].notes
    grid = read_ascii(diff / "flowdir_diff.asc", "int")
    assert int((grid.data == 1).sum()) == 5

    out = tmp_path / "check.json"
    assert main(["check-grids", str(basin), "--json", str(out)]) == 0
    data = json.loads(out.read_text())
    assert data["comparisons"][0]["differing_cells"] == 5 and data["failed"] is False


def test_user_layers_without_prepared_maps(basin):
    write_ascii(basin / "data" / "flowdir.asc", Grid(np.full(LATTICE.shape, 4), LATTICE))
    _toml(basin, inputs='flowdir = "data/flowdir.asc"\n')
    check = check_grids(basin)
    assert not check.comparisons
    assert any("run prepare" in n for n in check.notes)


def test_missing_layer_is_reported(basin):
    (basin / "data" / "soil.asc").unlink()
    check = check_grids(basin)
    soil = next(h for h in check.layers if h.name == "soil")
    assert soil.error == "file not found" and not soil.on_grid
    assert "error: file not found" in text_report(check)


def test_strict_config_and_prepare(basin):
    _toml(basin, project="strict = true\n")
    cfg = ProjectConfig.load(basin)
    assert cfg.strict
    text = (basin / "maps.toml").read_text().replace("strict = true", 'strict = "yes"')
    (basin / "maps.toml").write_text(text)
    with pytest.raises(ConfigError, match="true or false"):
        ProjectConfig.load(basin)

    # prepare's alignment refuses a map on another grid when strict.
    soil = read_ascii(basin / "data" / "soil.asc", "int")
    moved = replace(soil.lattice, xll=0.0, header_text=("", ""))
    write_ascii(basin / "data" / "soil.asc", Grid(soil.data, moved))
    terrain = SimpleNamespace(lattice=LATTICE, mask=np.ones(LATTICE.shape, dtype=bool))
    with pytest.raises(ValueError, match="strict"):
        _aligned(basin / "data" / "soil.asc", "soil", terrain, None, {}, strict=True)
    same = _aligned(basin / "data" / "landuse.asc", "landuse", terrain, None, {}, strict=True)
    assert same.lattice == LATTICE
