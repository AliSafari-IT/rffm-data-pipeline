"""[translate]: land-use and soil numbers of other maps to those of the model."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.maps import prepare_maps
from rffm_data_pipeline.maps.config import ConfigError, ProjectConfig
from rffm_data_pipeline.maps.grid import NODATA, Grid, read_ascii, write_ascii
from rffm_data_pipeline.maps.pipeline import translated
from rffm_data_pipeline.maps.synthetic import write_basin
from rffm_data_pipeline.maps.tables import TableError
from rffm_data_pipeline.maps.translate import READY, READY_TABLES, load_translation
from rffm_data_pipeline.status import project_status

CORINE = [
    111, 112, 121, 122, 123, 124, 131, 132, 133, 141, 142,
    211, 212, 213, 221, 222, 223, 231, 241, 242, 243, 244,
    311, 312, 313, 321, 322, 323, 324, 331, 332, 333, 334, 335,
    411, 412, 421, 422, 423, 511, 512, 521, 522, 523,
]  # fmt: skip
CODES = {
    "corine": CORINE,
    "corine-raster": [*range(1, 45), 48],
    "nlcd": [11, 12, 21, 22, 23, 24, 31, 41, 42, 43, 52, 71, 81, 82, 90, 95],
    "worldcover": [*range(10, 91, 10), 95, 100],
}


@pytest.fixture
def basin(tmp_path: Path) -> Path:
    return write_basin(tmp_path / "basin")


def _translate(basin: Path, text: str) -> None:
    toml = basin / "maps.toml"
    toml.write_text(toml.read_text() + f"\n[translate]\n{text}\n")


def _recode(basin: Path, name: str, numbers: dict[int, int]) -> None:
    """Write a map with other numbers: ``{model number: number in the map}``."""
    path = basin / "data" / f"{name}.asc"
    grid = read_ascii(path, "int")
    data = grid.data.copy()
    for old, new in numbers.items():
        data[grid.data == old] = new
    write_ascii(path, grid.with_data(data))


@pytest.mark.parametrize("name", READY)
def test_ready_tables_are_complete(name):
    numbers = load_translation(name, Path()).numbers
    assert sorted(numbers) == sorted(CODES[name])
    results = {k: v for k, v in numbers.items() if v is not None}
    assert set(numbers) - set(results) == ({48} if name == "corine-raster" else set())
    assert set(results.values()) <= set(range(1, 18))


def test_every_ready_table_is_listed():
    assert {p.name for p in READY_TABLES.iterdir()} == {f"{n}.csv" for n in READY}


def test_corine_tables_agree():
    codes = load_translation("corine", Path()).numbers
    raster = load_translation("corine-raster", Path()).numbers
    assert [codes[c] for c in CORINE] == [raster[n] for n in range(1, 45)]
    assert codes[311] == 4 and raster[12] == 12 and raster[1] == 13


def test_status_checks_the_translated_numbers(basin):
    landuse = read_ascii(basin / "data" / "landuse.asc", "int")
    present = sorted(set(landuse.data[landuse.valid].tolist()))
    codes = load_translation("corine", Path()).numbers
    back = {model: next(c for c, m in codes.items() if m == model) for model in present}
    _recode(basin, "landuse", back)
    assert any("not in the table landuse_remap" in p["message"]
               for p in project_status(basin)["problems"])  # fmt: skip
    before = (basin / "data" / "landuse.asc").read_bytes()
    _translate(basin, 'landuse = "corine"')
    assert project_status(basin)["problems"] == []
    assert (basin / "data" / "landuse.asc").read_bytes() == before

    # A number that the table lacks is not passed on, also when the model knows it.
    grid = read_ascii(basin / "data" / "landuse.asc", "int")
    grid.data[40, 10:13] = 5
    write_ascii(basin / "data" / "landuse.asc", grid)
    ((level, message),) = [(p["level"], p["message"]) for p in project_status(basin)["problems"]]
    assert level == "warning"
    assert message.startswith("landuse: 1 number is not in the translation table corine: 5 (3 ")


def test_own_table(basin):
    soils = read_ascii(basin / "data" / "soil.asc", "int")
    present = sorted(set(soils.data[soils.valid].tolist()))
    _recode(basin, "soil", {n: 100 + n for n in present})
    (basin / "tables").mkdir()
    rows = "".join(f"{100 + n},{n},soil {n}\n" for n in present)
    (basin / "tables" / "my-soil.csv").write_text("# my soils\nfrom,to,name\n" + rows)
    _translate(basin, 'soil = "tables/my-soil.csv"')
    assert project_status(basin)["problems"] == []
    # Translated to a number that the model does not know.
    (basin / "tables" / "my-soil.csv").write_text("from,to,name\n" + rows.replace(
        f",{present[0]},", ",77,", 1))  # fmt: skip
    ((_, message),) = [(p["level"], p["message"]) for p in project_status(basin)["problems"]]
    assert message.startswith("soil: 1 number is not in the table soil_remap: 77")


def test_translated_grids(basin):
    lat = read_ascii(basin / "data" / "landuse.asc").lattice
    data = np.full(lat.shape, 311.0)
    data[0, 0], data[0, 1], data[1, 1] = 999.0, np.nan, 312.0
    mask = np.ones(lat.shape, dtype=bool)
    mask[0, 0] = False  # an unknown number outside the basin does not count
    tables = {"landuse": load_translation("corine", Path())}
    landuse, soil = translated(Grid(data, lat), None, mask, tables)
    assert soil is None and data[1, 1] == 312.0
    assert np.isnan(landuse.data[0, :2]).all()
    assert landuse.data[1, 1] == 1 and landuse.data[2, 2] == 4
    with pytest.raises(TableError, match=r"translation table corine: 999 \(1 cell\)"):
        translated(Grid(data, lat), None, np.ones(lat.shape, dtype=bool), tables)
    same = Grid(data, lat)
    assert translated(same, None, mask, {})[0] is same


def test_no_data_in_the_raster_table():
    out = load_translation("corine-raster", Path()).apply(np.array([48.0, 1.0, np.nan]))
    assert np.isnan(out[0]) and out[1] == 13 and np.isnan(out[2])


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ('land = "corine"', "unknown keys: land"),
        ("landuse = 5", "must be the name or the path"),
    ],
)
def test_wrong_section(basin, text, message):
    _translate(basin, text)
    with pytest.raises(ConfigError, match=message):
        ProjectConfig.load(basin)


@pytest.mark.parametrize(
    ("table", "message"),
    [
        (None, "is not a ready table"),
        ("from,name\n1,x\n", "column 'to' not in table"),
        ("from,to,name\n1,x,a\n", "must be whole numbers"),
        ("from,to,name\n1.5,2,a\n", "must be whole numbers"),
        ("from,to,name\n1,2,a\n1,3,b\n", "the number 1 is there twice"),
        ("from,to,name\n", "the table is empty"),
    ],
)
def test_wrong_table(basin, table, message):
    if table is not None:
        (basin / "mine.csv").write_text(table)
    _translate(basin, 'landuse = "mine.csv"')
    errors = [p["message"] for p in project_status(basin)["problems"] if p["level"] == "error"]
    assert len(errors) == 1 and message in errors[0]
    with pytest.raises(TableError, match=message):  # before the long steps
        prepare_maps(basin)


def test_tables_command_copies_the_translations(tmp_path):
    assert main(["tables", str(tmp_path)]) == 0
    names = {p.name for p in tmp_path.iterdir()}
    assert {f"{n}.csv" for n in READY} < names and "soil_remap.csv" in names
    assert (tmp_path / "corine.csv").read_text().startswith("# CORINE")


@pytest.mark.qgis
@pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process")
def test_prepare_with_a_translation(basin, tmp_path):
    plain = prepare_maps(basin, tmp_path / "plain")
    assert json.loads(plain.manifest.read_text())["translations"] == {}
    landuse = read_ascii(basin / "data" / "landuse.asc", "int")
    codes = load_translation("corine-raster", Path()).numbers
    present = set(landuse.data[landuse.data != NODATA].tolist())
    data = landuse.data.copy()
    for model in present:
        data[landuse.data == model] = next(c for c, m in codes.items() if m == model)
    write_ascii(basin / "data" / "landuse.asc", landuse.with_data(data))
    _translate(basin, 'landuse = "corine-raster"')
    result = prepare_maps(basin, tmp_path / "translated")
    manifest = json.loads(result.manifest.read_text())["translations"]
    assert manifest["landuse"]["table"] == "corine-raster"
    assert manifest["landuse"]["numbers"]["1"] == 13
    for name in ("rootdepth", "runoff_co", "t0_h"):
        assert result.maps[name].read_bytes() == plain.maps[name].read_bytes(), name
