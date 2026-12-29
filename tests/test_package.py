"""rffm-maps package: the run-ready WetSpa folder and its manifest."""

from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.forcing import build_forcing
from rffm_data_pipeline.maps.grid import NODATA, Grid, write_ascii
from rffm_data_pipeline.maps.synthetic import LATTICE, basin_arrays
from rffm_data_pipeline.package import (
    REQUIRED_GRIDS,
    PackageError,
    build_package,
    first_values,
    kg_per_step,
    verify_package,
)

REPO = Path(__file__).resolve().parents[1]
OUTLET_COL = 30  # x = 500915 on the synthetic lattice


def fake_maps(folder: Path) -> Path:
    """WetSpa grids for the synthetic basin without QGIS: two subbasins split at the
    middle row, a river down column 30 to the outlet on the south edge, and travel
    times that fall towards the outlet."""
    folder.mkdir(parents=True, exist_ok=True)
    elevation, _, _ = basin_arrays()
    mask = ~np.isnan(elevation)
    rows, cols = np.indices(mask.shape)
    shed = np.where(rows < LATTICE.nrows // 2, 2, 1)
    river = cols == OUTLET_COL
    hill_s = np.abs(cols - OUTLET_COL) * LATTICE.cellsize / 0.1 / 3600 + 0.1
    t0_h = hill_s + (LATTICE.nrows - 1 - rows) * LATTICE.cellsize / 1.0 / 3600
    ints = {
        "watershed": shed,
        "link": np.where(river, shed, 0),
        "thiessen_p": 1 + np.minimum(cols // 20, 2),
        "thiessen_e": 1 + (cols >= 30),
        "thiessen_t": 1 + (cols >= 30),
    }
    floats = {
        "runoff_co": 0.3, "porosity": 0.45, "fieldcap": 0.3, "wiltingpoint": 0.12,
        "residual": 0.05, "conductivity": 10.0, "poreindex": 0.3, "rootdepth": 0.8,
        "interc_min": 0.5, "interc_max": 2.0, "depression": 2.0, "slope": 5.0,
        "t0_h": t0_h, "delta_h": 0.4 * t0_h, "t0_s": hill_s, "delta_s": 0.4 * hill_s,
        "moisture": 0.5,
    }  # fmt: skip
    for name, values in ints.items():
        data = np.where(mask, values, NODATA).astype(np.int64)
        write_ascii(folder / f"{name}.asc", Grid(data, LATTICE))
    for name, value in floats.items():
        data = np.where(mask, np.broadcast_to(value, mask.shape), np.nan).astype(float)
        write_ascii(folder / f"{name}.asc", Grid(data, LATTICE))
    write_ascii(folder / "mask.asc", Grid(mask.astype(np.int64), LATTICE))
    return folder


@pytest.fixture
def project(tmp_path: Path) -> Path:
    """The synthetic example with prepared maps (fake) and forcing tables."""
    p = tmp_path / "project"
    shutil.copytree(REPO / "examples" / "synthetic", p)
    fake_maps(p / "maps")
    build_forcing(p)
    return p


def _append(project: Path, text: str) -> None:
    toml = project / "maps.toml"
    toml.write_text(toml.read_text() + "\n" + text)


def test_package_layout_config_and_manifest(project, tmp_path, capsys):
    run = tmp_path / "run"
    assert main(["package", str(project), "-o", str(run)]) == 0
    out = capsys.readouterr().out
    assert "31 steps of 24 h, 2001-01-01T00:00 to 2001-01-31T00:00" in out
    assert "gauge outlet: subbasin 1 (outlet), Q.txt" in out

    for name in REQUIRED_GRIDS:
        assert (run / "grids" / f"{name}.asc").exists(), name
    assert not (run / "grids" / "mask.asc").exists()  # WetSpa does not read it
    assert {p.name for p in (run / "tables").iterdir()} == {"P.txt", "PET.txt", "T.txt", "Q.txt"}
    assert {p.name for p in (run / "reports").iterdir()} == {
        "status.json",
        "forcing.json",
        "qc-report.md",
    }

    config = json.loads((run / "wetspa.json").read_text())
    assert config == {
        "title": "synthetic",
        "grid_dir": "grids",
        "precip_file": "tables/P.txt",
        "pet_file": "tables/PET.txt",
        "temp_file": "tables/T.txt",
        "obs_discharge_file": "tables/Q.txt",
        "output_dir": "output",
        "dt_hours": 24,
        "model": "distributed",
        "routing": "river",
        "gauges": [{"name": "outlet", "subbasin": 1, "obs_file": "tables/Q.txt"}],
    }

    m = json.loads((run / "package.json").read_text())
    assert m["stage"] == "package" and m["schema"] == 1 and m["model"] == "wetspa"
    assert m["status"] == "ready" and m["warnings"] == []
    assert m["project"]["crs"] == "EPSG:32631"
    assert m["period"] == {
        "start": "2001-01-01",
        "end": "2001-01-31",
        "dt_hours": 24,
        "steps": 31,
        "label": "start",
        "first_row": "2001-01-01T00:00",
        "last_row": "2001-01-31T00:00",
    }
    assert m["lattice"]["ncols"] == 60 and m["lattice"]["nrows"] == 80
    assert m["gauges"] == [
        {"name": "outlet", "file": "Q.txt", "subbasin": 1, "from": "outlet", "at_outlet": True}
    ]
    paths = [f["path"] for f in m["files"]]
    assert "wetspa.json" in paths and "grids/t0_h.asc" in paths and "package.json" not in paths
    assert all(len(f["sha256"]) == 64 and f["bytes"] > 0 for f in m["files"])
    assert verify_package(run) == []
    assert main(["verify-package", str(run)]) == 0

    (run / "tables" / "P.txt").write_text("changed\n")
    (run / "grids" / "slope.asc").unlink()
    assert verify_package(run) == ["grids/slope.asc: missing", "tables/P.txt: SHA-256 differs"]
    assert main(["verify-package", str(run)]) == 1


def test_package_options_and_gauges(project, tmp_path):
    _append(
        project,
        """
[[forcing.discharge]]
name = "upper reach"
series = "series/discharge_hourly.csv"
layout = "wide"
station = "Q_outlet"

[package]
output_dir = "out/run"
config = { model = "semi", parameters = { kg = 0.02, k_snow = 2.0 } }

[package.gauges."upper reach"]
location = [500915.0, 4502000.0]
""",
    )
    build_forcing(project)
    result = build_package(project)
    assert result.output_dir == project / "out" / "run"
    c = result.config
    assert c["model"] == "semi" and c["parameters"] == {"kg": 0.02, "k_snow": 2.0}
    assert c["gauges"] == [
        {"name": "outlet", "subbasin": 1, "obs_file": "tables/Q.txt"},
        {"name": "upper_reach", "subbasin": 2, "obs_file": "tables/Q_upper reach.txt"},
    ]
    g = result.manifest["gauges"][1]
    assert g["from"] == "location" and g["at_outlet"] is False

    # An existing package is replaced only with force.
    with pytest.raises(PackageError, match="not empty"):
        build_package(project)
    build_package(project, force=True)
    # ... and never a folder that is not a package.
    other = tmp_path / "other"
    other.mkdir()
    (other / "keep.txt").write_text("x")
    with pytest.raises(PackageError, match="holds no package.json"):
        build_package(project, other, force=True)


def test_force_keeps_what_the_package_did_not_write(project, tmp_path, capsys):
    run = tmp_path / "run"
    build_package(project, run)
    mine = {
        "calibrations/x/report.md": "hours of work",
        "scenario-wet.json": "{}",
        "output/run.json": "{}",
        "grids/notes.txt": "my note",
    }
    for name, text in mine.items():
        (run / name).parent.mkdir(parents=True, exist_ok=True)
        (run / name).write_text(text)

    (project / "maps" / "moisture.asc").unlink()  # an optional grid of the old package
    assert main(["package", str(project), "-o", str(run), "--force"]) == 0
    out = capsys.readouterr().out
    assert "kept in the folder: calibrations/, grids/notes.txt, output/, scenario-wet.json" in out
    assert "belong to the old data" in out
    assert {name: (run / name).read_text() for name in mine} == mine
    assert not (run / "grids" / "moisture.asc").exists()
    assert not (run / "wetspa.json.bak").exists()  # it was not edited
    # The manifest lists the package only, so a second --force keeps them too.
    paths = {f["path"] for f in json.loads((run / "package.json").read_text())["files"]}
    assert not paths & set(mine)
    assert verify_package(run) == []
    build_package(project, run, force=True)
    assert {name: (run / name).read_text() for name in mine} == mine


def test_force_keeps_a_copy_of_an_edited_config(project, tmp_path):
    run = tmp_path / "run"
    build_package(project, run)
    for n, name in enumerate(("wetspa.json.bak", "wetspa.json.bak.2")):
        config = json.loads((run / "wetspa.json").read_text())
        config["title"] = f"edited {n}"
        (run / "wetspa.json").write_text(json.dumps(config))
        result = build_package(project, run, force=True)
        assert result.config_backup == name
        assert json.loads((run / name).read_text())["title"] == f"edited {n}"
        assert json.loads((run / "wetspa.json").read_text())["title"] == "synthetic"


def test_force_never_removes_files_outside_the_folder(project, tmp_path):
    run = tmp_path / "run"
    build_package(project, run)
    outside = tmp_path / "outside.txt"
    outside.write_text("x")
    manifest = json.loads((run / "package.json").read_text())
    manifest["files"].append({"path": "../outside.txt", "sha256": ""})
    (run / "package.json").write_text(json.dumps(manifest))
    build_package(project, run, force=True)
    assert outside.read_text() == "x"

    (run / "package.json").write_text("{}")
    with pytest.raises(PackageError, match="cannot be read"):
        build_package(project, run, force=True)


def test_package_refuses_incomplete_projects(project, tmp_path, capsys):
    run = tmp_path / "run"
    (project / "maps" / "t0_s.asc").unlink()
    (project / "forcing" / "PET.txt").unlink()
    _append(project, "[package.gauges.nowhere]\nsubbasin = 1\n")
    assert main(["package", str(project), "-o", str(run)]) == 1
    err = capsys.readouterr().err
    assert "no t0_s.asc (run rffm-maps prepare)" in err
    assert "no PET.txt (run rffm-maps forcing)" in err
    assert "no [[forcing.discharge]] named 'nowhere'" in err
    assert not run.exists()


def test_package_refuses_stale_forcing_and_unready_projects(project, tmp_path):
    toml = project / "maps.toml"
    toml.write_text(toml.read_text().replace('end = "2001-01-31"', 'end = "2001-01-30"'))
    with pytest.raises(PackageError, match="run rffm-maps forcing again"):
        build_package(project, tmp_path / "run")
    toml.write_text(toml.read_text().replace('crs = "EPSG:32631"\n', ""))
    with pytest.raises(PackageError, match="rffm-maps status: project: .*crs"):
        build_package(project, tmp_path / "run")


def test_package_checks_grids_and_gauges(project, tmp_path):
    other = project / "maps" / "slope.asc"
    text = re.sub(r"xllcorner\s+500000.0", "xllcorner 500030.0", other.read_text())
    assert text != other.read_text()
    other.write_text(text)
    _append(
        project,
        """
[[forcing.discharge]]
name = "second"
series = "series/discharge_hourly.csv"
layout = "wide"
station = "Q_outlet"
""",
    )
    build_forcing(project)
    with pytest.raises(PackageError) as exc:
        build_package(project, tmp_path / "run")
    text = "\n".join(exc.value.problems)
    assert "slope.asc (60 x 80 cells of 30 from (500030" in text
    assert "[package.gauges.second]: give the gauge's subbasin or location" in text


def test_package_runs_in_wetspa(project, tmp_path):
    """The package runs as it is in WetSpa, where rffm-wetspa and its binary are installed."""
    wetspa = pytest.importorskip("rffm_wetspa")
    try:
        wetspa.find_executable()
    except Exception as exc:  # noqa: BLE001
        pytest.skip(str(exc))
    result = build_package(project, tmp_path / "run")
    cfg = wetspa.WetSpaConfig.load(result.output_dir / "wetspa.json")
    wetspa.run(cfg.resolved(result.output_dir))
    out = result.output_dir / "output"
    lines = (out / "discharge.csv").read_text().splitlines()
    assert len(lines) == 1 + 31 and "q_obs_m3s" in lines[0]
    assert (out / "gauges.csv").exists()


def test_package_gives_kg_per_step_for_other_steps(project):
    toml = project / "maps.toml"
    text = toml.read_text().replace("dt_hours = 24", "dt_hours = 48", 1)
    toml.write_text(text.replace('end = "2001-01-31"', 'end = "2001-01-29"', 1))
    build_forcing(project)
    c = build_package(project).config
    assert c["dt_hours"] == 48
    assert c["parameters"] == {"kg": pytest.approx(1 - 0.99**2)}
    assert kg_per_step(1) == pytest.approx(1 - 0.99 ** (1 / 24))
    assert kg_per_step(24) == pytest.approx(0.01)
    assert first_values(1) == {"kg": kg_per_step(1), "g_max": 250}
    assert first_values(24) == {}


def test_package_of_an_hourly_basin_uses_the_brooks_corey_drainage(project):
    toml = project / "maps.toml"
    toml.write_text(toml.read_text().replace("dt_hours = 24", "dt_hours = 12", 1))
    # sub-daily PET cannot be made from daily values: take the hourly table for it
    toml.write_text(
        toml.read_text().replace(
            'series = "series/pet_daily.csv"\nlayout = "wide"',
            'series = "series/precip_hourly.csv"\nlayout = "long"\nmissing_values = [-9999]',
        )
    )
    build_forcing(project)
    assert build_package(project).config["drainage_exponent"] == "brooks_corey"
    _append(project, '[package]\nconfig = { drainage_exponent = "table" }\n')
    assert build_package(project, force=True).config["drainage_exponent"] == "table"
    text = toml.read_text().replace('drainage_exponent = "table"', "legacy_compat = true")
    toml.write_text(text)
    assert "drainage_exponent" not in build_package(project, force=True).config
