"""The ``rffm`` processing provider and the map-preparation model, inside QGIS.

Needs the QGIS Python bindings and ``qgis_process`` (the QGIS Docker image). The model
must give exactly the maps of ``rffm-maps prepare`` on the synthetic basin.
"""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

qgis_core = pytest.importorskip("qgis.core", reason="needs the QGIS Python bindings")

from rffm_data_pipeline.maps import d8, prepare_maps  # noqa: E402
from rffm_data_pipeline.maps.compare import compare_dirs  # noqa: E402
from rffm_data_pipeline.maps.grid import read_ascii  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"
MODEL_FILE = REPO / "qgis-model" / "map_preparation.model3"

pytestmark = [
    pytest.mark.qgis,
    pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process"),
]


@pytest.fixture(scope="module")
def processing():
    from qgis.core import QgsApplication

    app = QgsApplication.instance()
    if app is None:
        app = QgsApplication([], False)
        app.initQgis()
    plugins = os.path.join(QgsApplication.pkgDataPath(), "python", "plugins")
    if plugins not in sys.path:
        sys.path.append(plugins)
    import processing as proc
    from processing.core.Processing import Processing

    Processing.initialize()
    from rffm_data_pipeline.qgis_provider import RffmProvider

    registry = QgsApplication.processingRegistry()
    if registry.providerById("rffm") is None:
        registry.addProvider(RffmProvider())
    yield proc


def model_inputs(**extra):
    params = {
        "MODEL": 1,  # index in rffm_data_pipeline.qgis_provider.algorithms.MODEL_NAMES
        "DEM": str(EXAMPLE / "data" / "elevation.asc"),
        "LANDUSE": str(EXAMPLE / "data" / "landuse.asc"),
        "SOIL": str(EXAMPLE / "data" / "soil.asc"),
        "STATIONS_P": str(EXAMPLE / "stations" / "precip.geojson"),
        "STATIONS_E": str(EXAMPLE / "stations" / "pet.geojson"),
        "OUTLET": "500915.0,4500015.0",
        "STREAM_THRESHOLD": 20,
        "SUBCATCHMENT_THRESHOLD": 150,
        "MIN_SLOPE": 0.01,
        "OPTIONS": str(EXAMPLE / "maps.toml"),
    }
    params.update(extra)
    return params


@pytest.fixture(scope="module")
def cli_maps(tmp_path_factory):
    out = tmp_path_factory.mktemp("cli")
    prepare_maps(EXAMPLE, out)
    return out


def test_provider_lists_every_step(processing):
    from qgis.core import QgsApplication

    from rffm_data_pipeline.qgis_provider.algorithms import MODEL_NAMES

    assert MODEL_NAMES[1] == "wetspa"
    ids = {a.id() for a in QgsApplication.processingRegistry().providerById("rffm").algorithms()}
    assert {
        "rffm:lowerdrainage",
        "rffm:d8flowdirection",
        "rffm:convertflowdirection",
        "rffm:catchment",
        "rffm:flowaccumulation",
        "rffm:streamnetwork",
        "rffm:streamlinks",
        "rffm:slopepercent",
        "rffm:thiessen",
        "rffm:modelmaps",
        "rffm:preparemaps",
        "rffm:mappreparation",
    } <= ids


def test_model_file_is_current(processing, tmp_path):
    from rffm_data_pipeline.qgis_provider.model import build_model

    fresh = tmp_path / "map_preparation.model3"
    assert build_model().toFile(str(fresh))
    assert fresh.read_text() == MODEL_FILE.read_text(), (
        "qgis-model/map_preparation.model3 is out of date: run "
        "python3 -m rffm_data_pipeline.qgis_provider.model qgis-model/map_preparation.model3"
    )


def test_model_file_loads_and_validates(processing):
    from qgis.core import QgsProcessingModelAlgorithm

    model = QgsProcessingModelAlgorithm()
    assert model.fromFile(str(MODEL_FILE))
    assert model.name() == "Map preparation"
    ok, errors = model.validate()
    assert ok, errors


def assert_same_maps(new: Path, ref: Path, names=None):
    results = compare_dirs(new, ref, names)
    assert results, "no maps in common"
    for r in results:
        assert r.same_share == 1.0, (r.name, r.same_share)
    return {r.name for r in results}


def test_model_gives_the_cli_maps(processing, cli_maps, tmp_path):
    from rffm_data_pipeline.qgis_provider.model import OUTPUT

    out = tmp_path / "model"
    result = processing.run("rffm:mappreparation", model_inputs(**{OUTPUT: str(out)}))
    assert Path(result[OUTPUT]) == out
    written = {p.stem for p in out.glob("*.asc")}
    assert written == {p.stem for p in cli_maps.glob("*.asc")}
    assert assert_same_maps(out, cli_maps) == written
    assert_same_maps(out / "intermediate", cli_maps / "intermediate")


def test_saved_model_file_runs_too(processing, cli_maps, tmp_path):
    from qgis.core import QgsProcessingModelAlgorithm

    model = QgsProcessingModelAlgorithm()
    assert model.fromFile(str(MODEL_FILE))
    out = tmp_path / "model_file"
    processing.run(model, model_inputs(maps_folder=str(out)))
    for name in ("t0_h", "link", "thiessen_p", "runoff_co"):
        assert_same_maps(out, cli_maps, [name])


def test_model_terrain_only(processing, tmp_path):
    from rffm_data_pipeline.qgis_provider.model import OUTPUT

    out = tmp_path / "terrain"
    params = {
        "MODEL": 0,  # "none"
        "DEM": str(EXAMPLE / "data" / "elevation.asc"),
        "STREAM_THRESHOLD": 20,
        "SUBCATCHMENT_THRESHOLD": 150,
        OUTPUT: str(out),
    }
    processing.run("rffm:mappreparation", params)
    written = {p.stem for p in out.glob("*.asc")}
    assert written == {
        "elevation", "mask", "flowdir", "flowacc", "streamnet", "streamorder", "link",
        "watershed", "slope",
    }  # fmt: skip
    # Without an outlet every cell with an elevation stays in.
    assert np.sum(~np.isnan(read_ascii(out / "mask.asc").as_float())) == np.sum(
        ~np.isnan(read_ascii(EXAMPLE / "data" / "elevation.asc").as_float())
    )


def test_preparemaps_runs_a_project(processing, cli_maps, tmp_path):
    out = tmp_path / "prepare"
    result = processing.run(
        "rffm:preparemaps", {"CONFIG": str(EXAMPLE / "maps.toml"), "OUTPUT_FOLDER": str(out)}
    )
    manifest = json.loads(Path(result["MANIFEST"]).read_text())
    assert manifest["qgis"].endswith("(in-process)")
    assert manifest["terrain"]["outlet_cell"] == [79, 30]
    assert_same_maps(out, cli_maps)


def test_single_steps(processing, tmp_path):
    from qgis.core import QgsProcessingException

    dem = str(EXAMPLE / "data" / "elevation.asc")
    filled = processing.run(
        "native:fillsinkswangliu",
        {"INPUT": dem, "OUTPUT_FILLED_DEM": str(tmp_path / "filled.tif"),
         "OUTPUT_FLOW_DIRECTIONS": str(tmp_path / "wl.tif")},
    )  # fmt: skip
    converted = processing.run(
        "rffm:convertflowdirection",
        {"INPUT": filled["OUTPUT_FLOW_DIRECTIONS"], "SOURCE": 0, "OUTPUT": str(tmp_path / "c.asc")},
    )
    codes = read_ascii(converted["OUTPUT"]).as_float()
    assert set(np.unique(codes[~np.isnan(codes)])) <= {0, *d8.ESRI_CODES}

    # A line across the grid lowers the cells under it by 2 m.
    line = tmp_path / "ditch.geojson"
    line.write_text(
        json.dumps(
            {
                "type": "FeatureCollection",
                "features": [
                    {
                        "type": "Feature",
                        "properties": {},
                        "geometry": {
                            "type": "LineString",
                            "coordinates": [[500000.0, 4501000.0], [502400.0, 4501000.0]],
                        },
                    }
                ],
            }
        )
    )
    lowered = processing.run(
        "rffm:lowerdrainage",
        {"INPUT": dem, "DRAINAGE": str(line), "LOWER": 2.0, "OUTPUT": str(tmp_path / "low.asc")},
    )
    before = read_ascii(dem).as_float()
    after = read_ascii(lowered["OUTPUT"]).as_float()
    diff = before - after
    assert np.nanmax(diff) == pytest.approx(2.0)
    assert 0 < np.sum(diff > 1) <= before.shape[1]

    # Thiessen with FIELD "" numbers the stations 1..N; an empty layer is an error.
    mask = str(EXAMPLE / "data" / "elevation.asc")
    th = processing.run(
        "rffm:thiessen",
        {"STATIONS": str(EXAMPLE / "stations" / "precip.geojson"), "FIELD": "",
         "MASK": mask, "OUTPUT": str(tmp_path / "th.asc")},
    )  # fmt: skip
    values = read_ascii(th["OUTPUT"]).as_float()
    n = len(json.loads((EXAMPLE / "stations" / "precip.geojson").read_text())["features"])
    assert set(np.unique(values[~np.isnan(values)])) == set(range(1, n + 1))
    none = processing.run("rffm:thiessen", {"MASK": mask, "OUTPUT": str(tmp_path / "x.asc")})
    assert none["OUTPUT"] is None
    with pytest.raises(QgsProcessingException):
        processing.run(
            "rffm:modelmaps",
            {"MODEL": 1, "ELEVATION": dem, "FLOW_DIRECTION": dem, "STREAM_ORDER": dem,
             "LINKS": dem, "WATERSHEDS": dem, "SLOPE": dem,
             "OUTPUT_FOLDER": str(tmp_path / "m")},
        )  # fmt: skip


def test_qgis_process_runs_the_model_with_the_plugin(cli_maps, tmp_path):
    """The plugin route: install, enable, then ``qgis_process run rffm:mappreparation``."""
    from rffm_data_pipeline.qgis_plugin import PLUGIN_NAME, install_plugin

    home = tmp_path / "home"
    env = dict(os.environ, HOME=str(home))
    env.pop("XDG_DATA_HOME", None)
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    install_plugin(home / ".local/share/QGIS/QGIS4/profiles/default/python/plugins")

    def qp(*args, stdin=None):
        proc = subprocess.run(
            ["qgis_process", *args], input=stdin, capture_output=True, text=True, env=env
        )
        assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
        return proc.stdout

    for plugin in ("gdalprovider", "qgisprovider", PLUGIN_NAME):
        qp("plugins", "enable", plugin)
    assert "rffm:mappreparation" in qp("list")
    out = tmp_path / "qp"
    params = model_inputs(maps_folder=str(out))
    qp("--json", "run", "rffm:mappreparation", "-", stdin=json.dumps({"inputs": params}))
    assert_same_maps(out, cli_maps)
