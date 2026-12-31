"""Alternatives to the land cover of a finished model: what changes, where, and what must not."""

import csv
import json
import shutil

import numpy as np
import pytest

from rffm_data_pipeline import cli
from rffm_data_pipeline.maps import landcover
from rffm_data_pipeline.maps.grid import read_ascii, write_ascii
from rffm_data_pipeline.maps.steps import Project, StepError, answer
from rffm_data_pipeline.maps.synthetic import write_basin

#: The maps that WetSpa reads and that follow from the land cover.
NINE = {
    "rootdepth", "interc_max", "interc_min", "runoff_co", "depression",
    "t0_h", "delta_h", "t0_s", "delta_s",
}  # fmt: skip
TOWN = 13
CONVERT = {
    "landcover.name": "town",
    "landcover.method": "convert",
    "landcover.from": "10, 12",
    "landcover.to": TOWN,
    "landcover.subbasins": "3",
}


@pytest.fixture(scope="module")
def finished(tmp_path_factory):
    folder = write_basin(tmp_path_factory.mktemp("finished") / "basin")
    for name in list(Project(folder).steps):
        Project(folder).run(name)
    return folder


@pytest.fixture
def basin(finished, tmp_path):
    return shutil.copytree(finished, tmp_path / "basin")


def make(folder, **choices):
    project = Project(folder)
    given = CONVERT | {f"landcover.{k.rstrip('_')}": v for k, v in choices.items()}
    previews = landcover.make(project, {k: v for k, v in given.items() if v is not ...})
    out = folder / "land-cover-alternatives" / given["landcover.name"]
    return project.landcover["manifest"], out, previews


def by_map(folder, **choices):
    return make(folder, method="map", from_=..., to=..., **choices)


def snapshot(folder):
    return {p.relative_to(folder): p.read_bytes() for p in folder.rglob("*") if p.is_file()}


def test_only_the_maps_of_the_land_cover_change_and_only_there(basin):
    before = snapshot(basin)
    manifest, out, previews = make(basin)
    after = {k: v for k, v in snapshot(basin).items() if k.parts[0] != "land-cover-alternatives"}
    assert after == before  # neither the project nor its model

    run = basin / "run" / "grids"
    assert {p.name for p in run.iterdir()} == {p.name for p in (out / "grids").iterdir()}
    changed = {
        p.stem for p in run.iterdir() if p.read_bytes() != (out / "grids" / p.name).read_bytes()
    }
    assert changed == NINE == {m["name"] for m in manifest["maps"]}

    sheds = read_ascii(basin / "maps" / "watershed.asc", "int").data
    cover = read_ascii(basin / "data" / "landuse.asc", "int").data
    new = read_ascii(out / "landuse.asc", "int").data
    expected = (sheds == 3) & np.isin(cover, [10, 12])
    assert np.array_equal(new != read_ascii(out / "landuse_before.asc", "int").data, expected)
    assert (new[expected] == TOWN).all()
    for name in NINE:
        old, now = (read_ascii(p / f"{name}.asc").data for p in (run, out / "grids"))
        differs = (old != now) & ~np.isnan(old)
        assert differs.any() and not (differs & (sheds != 3)).any(), name
        assert np.array_equal(np.isnan(old), np.isnan(now)), name
    assert [p["name"] for p in previews][:2] == ["landcover_before", "landcover_after"]


def test_the_values_are_those_of_the_tables(basin):
    """A cell that becomes a town has the values of a town, by the formulas of the recipe."""
    _, out, _ = make(basin, from_="all", subbasins="all")
    folder = out / "grids"
    root = read_ascii(folder / "rootdepth.asc").data
    assert np.unique(root[~np.isnan(root)]).tolist() == [0.499995]  # 5 dm
    held = read_ascii(folder / "interc_max.asc").data
    assert np.nanmax(held) == 0
    # A project whose own map is all town gives the same model.
    cover = read_ascii(basin / "data" / "landuse.asc", "int")
    all_town = cover.with_data(np.where(cover.valid, TOWN, cover.data))
    write_ascii(basin / "data" / "landuse.asc", all_town)
    for name in ("inputs", "landuse", "runoff", "routing", "package"):
        Project(basin).run(name)
    for name in NINE:
        assert (basin / "run/grids" / f"{name}.asc").read_bytes() == (
            folder / f"{name}.asc"
        ).read_bytes(), name


def test_the_manifest_adds_up(basin):
    manifest, out, _ = make(basin)
    assert manifest == json.loads((out / "landcover.json").read_text())
    moved = manifest["transitions"]
    assert {(t["from"], t["to"]) for t in moved} == {(10, TOWN), (12, TOWN)}
    assert sum(t["cells"] for t in moved) == manifest["change"]["cells"]
    before, after = (sum(c[k] for c in manifest["classes"]) for k in ("before_km2", "after_km2"))
    assert before == pytest.approx(after) == pytest.approx(4578 * 0.0009)
    share = 100 * manifest["change"]["cells"] / 4578
    assert manifest["change"]["percent_of_catchment"] == pytest.approx(share, abs=1e-6)
    assert manifest["active_cells"] == {"before": 4578, "after": 4578}
    assert landcover.changed_files(out, manifest) == []
    assert str(basin) not in (out / "landcover.json").read_text()
    assert len(manifest["limitations"]) == 5


def test_the_same_again_is_the_same_one(basin):
    first, out, _ = make(basin)
    files = snapshot(out)
    assert make(basin)[0] == first and snapshot(out) == files
    with pytest.raises(StepError, match="already an alternative town.*choose another name"):
        make(basin, to=1)
    (out / "grids" / "runoff_co.asc").write_text("something else")
    with pytest.raises(StepError, match="was changed after it was made: grids/runoff_co.asc"):
        make(basin)


def test_another_map_in_the_model_folder_is_another_model(basin):
    make(basin)
    shutil.copy(basin / "run/grids/slope.asc", basin / "run/grids/extra.asc")
    with pytest.raises(StepError, match="already an alternative town"):
        make(basin)
    _, out, _ = make(basin, name="more")
    assert (out / "grids" / "extra.asc").is_file()


def test_other_numbers_for_the_same_second_map(basin, monkeypatch):
    cover = read_ascii(basin / "data" / "landuse.asc", "int")
    write_ascii(
        basin / "data" / "future.asc",
        cover.with_data(np.where(cover.data == 10, 1, cover.data)),
    )
    real = landcover.Work.classes_of
    for to, fine in ((1, True), (1, True), (13, False)):

        def classes(self, path, kind, tables, to=to):
            found = real(self, path, kind, tables)
            return np.where(found == 1, to, found) if path.name == "future.asc" else found

        monkeypatch.setattr(landcover.Work, "classes_of", classes)
        if fine:
            by_map(basin, name="future", map="data/future.asc", subbasins="1-2")
        else:
            with pytest.raises(StepError, match="already an alternative future"):
                by_map(basin, name="future", map="data/future.asc", subbasins="1-2")


@pytest.mark.parametrize("field", ["created", "change", "notes", "grid_dir"])
def test_a_damaged_alternative_is_not_listed(basin, field):
    _, out, _ = make(basin)
    file = out / landcover.MANIFEST
    manifest = json.loads(file.read_text())
    del manifest[field]
    file.write_text(json.dumps(manifest))
    assert landcover.alternatives(Project(basin)) == []


def test_subbasins_above(basin):
    manifest, _, _ = make(basin, subbasins="4", upstream=True, from_="all")
    assert manifest["selection"]["subbasins"] == [2, 3, 4]
    assert manifest["recipe"]["subbasins"] == [4]
    everything, _, _ = make(basin, name="all", subbasins="all", from_="all")
    assert everything["selection"]["cells"] == 4578


def test_a_second_map(basin):
    cover = read_ascii(basin / "data" / "landuse.asc", "int")
    other = basin / "data" / "future.asc"
    write_ascii(other, cover.with_data(np.where(cover.data == 10, 1, cover.data)))
    with_map = {"map": "data/future.asc", "subbasins": "1-2"}
    manifest, out, _ = by_map(basin, name="future", **with_map)
    assert [(t["from"], t["to"]) for t in manifest["transitions"]] == [(10, 1)]
    assert manifest["change"]["subbasins"] == [1, 2]
    assert manifest["sources"]["map"]["path"] == "data/future.asc"
    # the same as a conversion of that class
    _, converted, _ = make(basin, name="forest", from_="10", to=1, subbasins="1,2")
    for name in NINE:
        assert (out / "grids" / f"{name}.asc").read_bytes() == (
            converted / "grids" / f"{name}.asc"
        ).read_bytes()

    write_ascii(other, cover)
    with pytest.raises(StepError, match="nothing changes"):
        by_map(basin, name="same", **with_map)
    write_ascii(other, cover.with_data(np.where(cover.data == 10, -9999, cover.data)))
    with pytest.raises(StepError, match="no land cover in .* cells of the chosen subbasins"):
        by_map(basin, name="holes", **with_map)
    write_ascii(other, cover.with_data(np.where(cover.data == 10, 99, cover.data)))
    with pytest.raises(ValueError, match="99"):
        by_map(basin, name="unknown", **with_map)
    assert {p.name for p in (basin / "land-cover-alternatives").iterdir()} == {"future", "forest"}


def test_numbers_of_the_second_map(basin):
    cover = read_ascii(basin / "data" / "landuse.asc", "int")
    write_ascii(basin / "data" / "clc.asc", cover.with_data(np.where(cover.valid, 111, cover.data)))
    manifest, _, _ = by_map(basin, map="data/clc.asc", translate="corine")
    assert {t["to"] for t in manifest["transitions"]} == {TOWN}  # 111 is a dense town


@pytest.mark.parametrize(
    ("choices", "message"),
    [
        ({"name": "../town"}, "Name: give 1 to 40"),
        ({"name": "Town"}, "Name: give 1 to 40"),
        ({"method": "percent"}, "choose one of convert, map"),
        ({"subbasins": "9"}, "there is no 9; they go from 1 to 8"),
        ({"subbasins": "x"}, "give numbers such as"),
        ({"subbasins": ""}, "give numbers such as"),
        ({"subbasins": ...}, "give numbers such as"),
        ({"subbasins": "1-999999"}, "give numbers such as"),
        ({"from_": "5"}, "have no class 5"),
        ({"to": 40}, "the model has no class 40"),
        ({"to": True}, "give the number of a class"),
        ({"to": float("inf")}, "give the number of a class"),
        ({"to": float("nan")}, "give the number of a class"),
        ({"to": 10**400}, "give the number of a class"),
        ({"to": 1.5}, "give the number of a class"),
        ({"to": -1}, "give the number of a class"),
        ({"to": 12, "from_": "12"}, "nothing changes"),
        ({"map": "data/landuse.asc"}, "convert does not use map"),
        ({"percent": 5}, "no option landcover.percent"),
    ],
)
def test_wrong_choices(finished, choices, message):
    with pytest.raises(StepError, match=message):
        make(finished, **choices)
    assert not (finished / "land-cover-alternatives").exists()


def test_a_map_outside_the_project(finished):
    for path in ("/etc/passwd", "../x.asc", "data/none.asc"):
        with pytest.raises(StepError, match="Second land-cover map"):
            by_map(finished, map=path)


def test_nothing_is_made_when_the_model_is_not_that_of_the_project(basin):
    tables = basin / "tables"
    tables.mkdir()
    default = landcover.Path(landcover.__file__).parent / "recipes/wetspa_tables/landuse_remap.csv"
    rows = [r for r in csv.reader(default.open()) if not r[0].startswith("#")]
    place = rows[0].index("root")
    rows[1][place] = str(float(rows[1][place]) + 1)
    with (tables / "landuse_remap.csv").open("w", newline="") as file:
        csv.writer(file).writerows(rows)
    with pytest.raises(StepError, match="rootdepth.asc does not come out the same"):
        make(basin)
    assert not any((basin / "land-cover-alternatives").iterdir())
    shutil.rmtree(tables)

    grid = basin / "run" / "grids" / "slope.asc"
    kept = grid.read_bytes()
    grid.write_bytes(kept + b"\n")
    with pytest.raises(StepError, match="grids/slope.asc in the model folder is not the file"):
        make(basin)
    grid.write_bytes(kept)

    (basin / "run/grids/imperviousness.asc").write_bytes(kept)
    with pytest.raises(StepError, match="own map of paved areas"):
        make(basin)
    (basin / "run/grids/imperviousness.asc").unlink()

    Project(basin).run("streams", {"terrain.stream_threshold": 30})
    with pytest.raises(StepError, match="first finish the model"):
        make(basin)


def test_places(basin):
    make(basin)
    project = Project(basin)
    previews = landcover.places(project, {})
    found = answer(project, "landcover_places", previews)
    about = found["landcover"]
    assert about["config"] == "run/wetspa.json" and about["outlets"] == [7]
    assert about["gauges"] == [{"name": "outlet", "subbasin": 7}]
    assert [a["name"] for a in about["alternatives"]] == ["town"]
    table = found["tables"][0]
    keys = [c["key"] for c in table["columns"]]
    assert [row[1] for row in table["rows"]] == [5, 4, 4, 5, 7, 7, None, 7]
    for row in table["rows"]:
        shares = [v for k, v in zip(keys, row, strict=True) if k.startswith("class_")]
        assert sum(shares) == pytest.approx(100, abs=1e-4)
    # the grids of an alternative are no input maps of the project
    assert not any("alternatives" in f for f in found["project"]["files"])


def test_command_line(basin, tmp_path, capsys):
    choices, out, failure = (tmp_path / n for n in ("choices.json", "out.json", "failure.json"))
    choices.write_text(json.dumps(CONVERT))
    call = ["step", str(basin), "landcover", "--choices", str(choices), "-o", str(out)]
    assert cli.main(call) == 0
    result = json.loads(out.read_text())
    assert result["format"] == "rffm-map-step" and result["step"] == "landcover"
    assert result["landcover"]["manifest"]["name"] == "town"
    assert [t["name"] for t in result["tables"]] == [
        "landcover_transitions", "landcover_classes", "landcover_maps",
    ]  # fmt: skip
    choices.write_text(json.dumps(CONVERT | {"landcover.to": 1}))
    assert cli.main([*call, "--failure", str(failure)]) == 1
    assert "choose another name" in json.loads(failure.read_text())["error"]
