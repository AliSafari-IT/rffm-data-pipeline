"""Land-use and soil numbers that the lookup tables do not know (status, prepare)."""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps import prepare_maps
from rffm_data_pipeline.maps.config import ProjectConfig
from rffm_data_pipeline.maps.grid import NODATA, Grid, Lattice, read_ascii, write_ascii
from rffm_data_pipeline.maps.inputs import check_classes
from rffm_data_pipeline.maps.recipes import get_recipe
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.maps.tables import TableError, number_ranges
from rffm_data_pipeline.status import project_status

ADVICE = "Translate the map first ([translate] in maps.toml), or add rows to your own tables"


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _set(basin: Path, name: str, *cells: tuple[int, slice | int, int]) -> None:
    path = basin / "data" / f"{name}.asc"
    grid = read_ascii(path, "int")
    for row, cols, value in cells:
        grid.data[row, cols] = value
    write_ascii(path, grid)


def _mask(basin: Path, rows: slice) -> None:
    """A prepared mask that holds only ``rows`` of the grid."""
    dem = read_ascii(basin / "data" / "elevation.asc")
    mask = np.full(dem.data.shape, NODATA, dtype=np.int64)
    mask[rows] = 1
    write_ascii(basin / "maps" / "mask.asc", Grid(mask, dem.lattice))


def _findings(basin: Path) -> list[tuple[str, str]]:
    return [(p["level"], p["message"]) for p in project_status(basin)["problems"]]


def test_all_numbers_known(basin):
    assert _findings(basin) == []
    _mask(basin, slice(20, 60))
    assert _findings(basin) == []


def test_unknown_numbers_inside_the_basin(basin):
    _mask(basin, slice(20, 60))
    _set(basin, "landuse", (40, slice(10, 22), 311), (41, 10, 312), (0, 5, 999))
    message = (
        "landuse: 2 numbers are not in the table landuse_remap: 311 (12 cells), 312 (1 cell). "
        f"Known numbers: 1 to 17. {ADVICE}"
    )
    assert _findings(basin) == [("error", message)]  # 999 lies outside the basin

    # A cell without data keeps its own warning and is not counted here.
    _set(basin, "landuse", (41, 10, NODATA))
    levels = _findings(basin)
    assert ("warning", "landuse: 1 NODATA cell(s) inside the catchment") in levels
    assert any("1 number is not in the table landuse_remap: 311 (12" in m for _, m in levels)
    assert len(levels) == 2


def test_before_prepare_it_is_a_warning(basin):
    _set(basin, "soil", (40, 10, 99))
    ((level, message),) = _findings(basin)
    assert level == "warning"
    assert message.startswith("soil: 1 number is not in the table soil_remap: 99 (1 cell)")
    assert message.endswith("(counted in the whole elevation map)")
    assert main(["status", str(basin), "-o", "-"]) == 0


def test_all_numbers_unknown(basin):
    _mask(basin, slice(20, 60))
    grid = read_ascii(basin / "data" / "landuse.asc", "int")
    many = 100 + np.indices(grid.data.shape)[1]  # one number per column
    write_ascii(basin / "data" / "landuse.asc", grid.with_data(many))
    ((level, message),) = _findings(basin)
    assert level == "error"
    assert message.startswith("landuse: 60 numbers are not") and " and 50 more. Known" in message


def test_tables_of_the_project(basin, tmp_path):
    _mask(basin, slice(20, 60))
    _set(basin, "landuse", (40, 10, 311))
    _set(basin, "soil", (40, 11, 13))
    assert main(["tables", str(basin / "tables")]) == 0

    def add(table: str, row: str) -> None:
        with open(basin / "tables" / f"{table}.csv", "a", encoding="utf-8") as fh:
            fh.write(row + "\n")

    add("landuse_remap", "311,Broad-leaved forest,10,80,300,50,80,60,10")
    add("soil_remap", "13,peat,60,475,378,121,90,251,890,407,81")
    # Each table counts: the maps need a row in every one of them.
    messages = [m for _, m in _findings(basin)]
    assert any("landuse: 1 number is not in the table landuse_reclass: 311" in m for m in messages)
    assert any(m.startswith("land-use group x 100 + soil: 1 number") for m in messages)
    group = int(_group_of(basin, 40, 11))
    add("landuse_reclass", "311,1")
    add("runoff_coefficient", _row(basin, "runoff_coefficient", group * 100 + 12, group * 100 + 13))
    add("depression", _row(basin, "depression", group * 100 + 12, group * 100 + 13))
    assert _findings(basin) == []

    folder = tmp_path / "elsewhere"
    shutil.move(basin / "tables", folder)
    assert [level for level, _ in _findings(basin)] == ["error", "error"]
    toml = basin / "maps.toml"
    toml.write_text(toml.read_text().replace("[wetspa]\n", f'[wetspa]\ntables = "{folder}"\n', 1))
    assert _findings(basin) == []


def _group_of(basin: Path, row: int, col: int) -> float:
    from rffm_data_pipeline.maps import tables

    rows = tables.read_table(basin / "tables" / "landuse_reclass.csv")
    number = int(read_ascii(basin / "data" / "landuse.asc", "int").data[row, col])
    return tables.mapping(rows, "frmcover", "outcover")[number]


def _row(basin: Path, table: str, like: int, index: int) -> str:
    """The row of ``like`` in a table with an ``index`` column, for another index."""
    lines = (basin / "tables" / f"{table}.csv").read_text().splitlines()
    lines = [ln for ln in lines if not ln.startswith("#")]
    at = lines[0].lower().split(",").index("index")
    row = next(ln for ln in lines[1:] if ln.split(",")[at] == str(like)).split(",")
    row[at] = str(index)
    return ",".join(row)


def test_a_broken_table_is_an_error(basin):
    (basin / "tables").mkdir()
    (basin / "tables" / "soil_remap.csv").write_text("number,ks\n1,20\n")
    ((level, message),) = _findings(basin)
    assert level == "error" and "column 'soiltype' not in table" in message


def test_model_without_class_maps(basin):
    _set(basin, "landuse", (40, 10, 311))
    cfg = ProjectConfig.load(basin)
    assert len(check_classes(cfg)) == 1
    cfg.model = "none"
    assert check_classes(cfg) == []


def test_map_on_another_grid(basin):
    grid = read_ascii(basin / "data" / "landuse.asc", "int")
    lat = grid.lattice
    coarse = Lattice(lat.ncols // 2, lat.nrows // 2, lat.xll, lat.yll, lat.cellsize * 2)
    data = grid.data[::2, ::2].copy()
    data[20, 5] = 311
    write_ascii(basin / "data" / "landuse.asc", Grid(data, coarse))
    _mask(basin, slice(20, 60))
    ((level, message),) = [(f.level, f.message) for f in check_classes(ProjectConfig.load(basin))]
    try:
        import osgeo  # noqa: F401
    except ImportError:
        assert level == "warning" and "311 (1 cell)" in message
        assert message.endswith("(counted in the whole map)")
    else:  # resampled as prepare does: four model cells
        assert level == "error" and "311 (4 cells)" in message


def test_recipe_names_the_numbers():
    recipe = get_recipe("wetspa")
    landuse, soil = np.array([[1.0, 311.0, np.nan]]), np.array([[1.0, 2.0, 99.0]])
    messages = recipe.unknown_classes(landuse, soil, {}, [])
    assert [m.split(".")[0] for m in messages] == [
        "landuse: 1 number is not in the table landuse_remap: 311 (1 cell)",
        "soil: 1 number is not in the table soil_remap: 99 (1 cell)",
    ]
    assert number_ranges([1, 2, 3, 7, 9, 10]) == "1 to 3, 7, 9 to 10"


@pytest.mark.qgis
@pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process")
def test_prepare_stops_with_the_message_of_status(basin):
    _set(basin, "landuse", (40, slice(10, 22), 311))
    with pytest.raises(TableError) as exc:
        prepare_maps(basin)
    assert not (basin / "maps" / "mask.asc").exists()
    ((level, message),) = _findings(basin)
    assert level == "warning"  # no mask yet, so the same cells in the whole map
    assert message == f"{exc.value} (counted in the whole elevation map)"
