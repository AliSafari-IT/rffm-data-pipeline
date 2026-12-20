"""The map-preparation chain as a QGIS processing model.

:func:`build_model` assembles the model from QGIS's fill and the ``rffm`` algorithms; the
provider registers it as ``rffm:mappreparation``, and ``qgis-model/map_preparation.model3``
is the same model saved for the graphical modeler (regenerate it with
``python3 -m rffm_data_pipeline.qgis_provider.model qgis-model/map_preparation.model3``
inside QGIS; a test checks that it is current).

Chain (child ids in brackets)::

    DEM ─ [lower] rffm:lowerdrainage ─ [fill] native:fillsinkswangliu
        ─ [direction] rffm:d8flowdirection ─ [catchment] rffm:catchment
        ─ [accumulation] rffm:flowaccumulation ─┬ [streams] rffm:streamnetwork
                                                └ [links] rffm:streamlinks
        [slope] rffm:slopepercent (catchment DEM, streams)
        [thiessen_p], [thiessen_e] rffm:thiessen (stations, catchment mask)
        ─ [maps] rffm:modelmaps → maps folder

It computes what ``rffm-maps prepare`` does with ``fill = "wangliu"`` and
``direction = "arcinfo"`` (the defaults), for up to two station layers (``p``, ``e``)
and one drainage layer.
"""

from __future__ import annotations

import sys
from pathlib import Path

from qgis.core import (
    Qgis,
    QgsProcessingModelAlgorithm,
    QgsProcessingModelChildAlgorithm,
    QgsProcessingModelChildParameterSource,
    QgsProcessingModelOutput,
    QgsProcessingModelParameter,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterFile,
    QgsProcessingParameterNumber,
    QgsProcessingParameterPoint,
    QgsProcessingParameterRasterLayer,
    QgsProcessingParameterString,
)
from qgis.PyQt.QtCore import QPointF

from .algorithms import ANY_VECTOR, DOUBLE, INTEGER, MODEL_NAMES, POINTS

MODEL_NAME = "Map preparation"
MODEL_GROUP = "RFFM"
#: Name of the model's output folder parameter (QGIS derives it from the description).
OUTPUT = "maps_folder"

HELP = (
    "Derives every map a hydrological model needs from a DEM, land use, soil and station "
    "layers: fill sinks (Wang & Liu), D8 flow direction with ArcInfo's rules, catchment "
    "of the outlet, flow accumulation, stream network and Shreve order, stream links and "
    "subcatchments, slope in percent (channel over land), Thiessen grids, then the model "
    "recipe's maps (WetSpa: soil and land-use parameters, runoff coefficient, depression "
    "storage, travel times …), written as ESRI ASCII grids to the maps folder. The same "
    "chain as 'rffm-maps prepare' with its default options."
)


def _param(model, definition, x: float, y: float) -> None:
    component = QgsProcessingModelParameter(definition.name())
    component.setPosition(QPointF(x, y))
    model.addModelParameter(definition, component)


def _child(
    model,
    child_id: str,
    algorithm: str,
    description: str,
    x: float,
    y: float,
    outputs: dict | None = None,
    **sources,
) -> None:
    child = QgsProcessingModelChildAlgorithm(algorithm)
    child.setChildId(child_id)
    child.setDescription(description)
    child.setPosition(QPointF(x, y))
    for name, source in sources.items():
        child.addParameterSources(name, [source])
    if outputs:
        child.setModelOutputs(outputs)
    model.addChildAlgorithm(child)


def _p(name: str) -> QgsProcessingModelChildParameterSource:
    return QgsProcessingModelChildParameterSource.fromModelParameter(name)


def _c(child_id: str, output: str) -> QgsProcessingModelChildParameterSource:
    return QgsProcessingModelChildParameterSource.fromChildOutput(child_id, output)


def _v(value) -> QgsProcessingModelChildParameterSource:
    return QgsProcessingModelChildParameterSource.fromStaticValue(value)


def populate(model: QgsProcessingModelAlgorithm) -> QgsProcessingModelAlgorithm:
    """Add the parameters and steps of the map-preparation chain to ``model``."""
    model.setName(MODEL_NAME)
    model.setGroup(MODEL_GROUP)
    model.setHelpContent({"ALG_DESC": HELP, "ALG_CREATOR": "RFFM platform"})

    x0 = 120.0
    params = [
        QgsProcessingParameterEnum(
            "MODEL", "Model", MODEL_NAMES, defaultValue=MODEL_NAMES.index("wetspa")
        ),
        QgsProcessingParameterRasterLayer("DEM", "Elevation (DEM)"),
        QgsProcessingParameterRasterLayer("LANDUSE", "Land use", optional=True),
        QgsProcessingParameterRasterLayer("SOIL", "Soil", optional=True),
        QgsProcessingParameterFeatureSource(
            "STATIONS_P", "Precipitation stations", POINTS, optional=True
        ),
        QgsProcessingParameterFeatureSource(
            "STATIONS_E", "Evapotranspiration stations", POINTS, optional=True
        ),
        QgsProcessingParameterString(
            "STATION_FIELD", "Station field", defaultValue="NR1", optional=True
        ),
        QgsProcessingParameterPoint("OUTLET", "Outlet", optional=True),
        QgsProcessingParameterNumber(
            "SNAP", "Outlet and gauge snap distance (cells)", INTEGER, defaultValue=5, minValue=0
        ),
        QgsProcessingParameterNumber(
            "STREAM_THRESHOLD", "Stream threshold (cells)", DOUBLE, defaultValue=100.0, minValue=0
        ),
        QgsProcessingParameterNumber(
            "SUBCATCHMENT_THRESHOLD",
            "Subcatchment threshold (cells)",
            DOUBLE,
            defaultValue=100.0,
            minValue=0,
        ),
        QgsProcessingParameterNumber(
            "MIN_SLOPE", "Minimum slope (%)", DOUBLE, defaultValue=0.01, minValue=0
        ),
        QgsProcessingParameterFeatureSource("GAUGES", "Gauges", POINTS, optional=True),
        QgsProcessingParameterFeatureSource(
            "DRAINAGE", "Drainage features (sewers, roads, canals)", ANY_VECTOR, optional=True
        ),
        QgsProcessingParameterNumber(
            "DRAINAGE_LOWER", "Drainage lowering (m)", DOUBLE, defaultValue=1.0, minValue=0
        ),
        QgsProcessingParameterFile(
            "OPTIONS",
            "Model options (TOML)",
            Qgis.ProcessingFileParameterBehavior.File,
            extension="toml",
            optional=True,
        ),
    ]
    for i, definition in enumerate(params):
        _param(model, definition, x0 + 200.0 * (i % 4), 60.0 + 70.0 * (i // 4))

    y, dy, x = 400.0, 110.0, 500.0
    _child(
        model, "lower", "rffm:lowerdrainage", "Lower drainage features", x, y,
        INPUT=_p("DEM"), DRAINAGE=_p("DRAINAGE"), LOWER=_p("DRAINAGE_LOWER"),
        OUTPUT=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    _child(
        model, "fill", "native:fillsinkswangliu", "Fill sinks (Wang & Liu)", x, y + dy,
        INPUT=_c("lower", "OUTPUT"), BAND=_v(1), MIN_SLOPE=_v(0.0),
        OUTPUT_FILLED_DEM=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    _child(
        model, "direction", "rffm:d8flowdirection", "D8 flow direction", x, y + 2 * dy,
        INPUT=_c("fill", "OUTPUT_FILLED_DEM"), OUTPUT=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    _child(
        model, "catchment", "rffm:catchment", "Catchment of the outlet", x, y + 3 * dy,
        FLOW_DIRECTION=_c("direction", "OUTPUT"), ELEVATION=_c("fill", "OUTPUT_FILLED_DEM"),
        OUTLET=_p("OUTLET"), SNAP=_p("SNAP"),
        OUTPUT_FLOW_DIRECTION=_v("TEMPORARY_OUTPUT"), OUTPUT_ELEVATION=_v("TEMPORARY_OUTPUT"),
        OUTPUT_MASK=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    fdir = _c("catchment", "OUTPUT_FLOW_DIRECTION")
    _child(
        model, "accumulation", "rffm:flowaccumulation", "Flow accumulation", x, y + 4 * dy,
        FLOW_DIRECTION=fdir, OUTPUT=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    acc = _c("accumulation", "OUTPUT")
    _child(
        model, "streams", "rffm:streamnetwork", "Stream network", x - 220, y + 5 * dy,
        FLOW_DIRECTION=fdir, FLOW_ACCUMULATION=acc, THRESHOLD=_p("STREAM_THRESHOLD"),
        OUTPUT_STREAMS=_v("TEMPORARY_OUTPUT"), OUTPUT_ORDER=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    _child(
        model, "links", "rffm:streamlinks", "Stream links and subcatchments", x + 220, y + 5 * dy,
        FLOW_DIRECTION=fdir, FLOW_ACCUMULATION=acc, THRESHOLD=_p("SUBCATCHMENT_THRESHOLD"),
        GAUGES=_p("GAUGES"), SNAP=_p("SNAP"),
        OUTPUT_LINKS=_v("TEMPORARY_OUTPUT"), OUTPUT_WATERSHEDS=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    _child(
        model, "slope", "rffm:slopepercent", "Slope (%)", x - 220, y + 6 * dy,
        ELEVATION=_c("catchment", "OUTPUT_ELEVATION"), STREAMS=_c("streams", "OUTPUT_STREAMS"),
        MIN_SLOPE=_p("MIN_SLOPE"), OUTPUT=_v("TEMPORARY_OUTPUT"),
    )  # fmt: skip
    for i, key in enumerate(("P", "E")):
        _child(
            model, f"thiessen_{key.lower()}", "rffm:thiessen", f"Thiessen grid {key.lower()}",
            x + 880 + 220 * i, y + 3 * dy,
            STATIONS=_p(f"STATIONS_{key}"), FIELD=_p("STATION_FIELD"),
            MASK=_c("catchment", "OUTPUT_MASK"), OUTPUT=_v("TEMPORARY_OUTPUT"),
        )  # fmt: skip
    output = QgsProcessingModelOutput("OUTPUT_FOLDER", "Maps folder")
    output.setChildId("maps")
    output.setChildOutputName("OUTPUT_FOLDER")
    output.setPosition(QPointF(x + 220, y + 8 * dy))
    _child(
        model, "maps", "rffm:modelmaps", "Model maps", x, y + 7 * dy,
        outputs={"OUTPUT_FOLDER": output},
        MODEL=_p("MODEL"), ELEVATION=_c("catchment", "OUTPUT_ELEVATION"),
        FLOW_DIRECTION=fdir, STREAM_ORDER=_c("streams", "OUTPUT_ORDER"),
        LINKS=_c("links", "OUTPUT_LINKS"), WATERSHEDS=_c("links", "OUTPUT_WATERSHEDS"),
        SLOPE=_c("slope", "OUTPUT"), LANDUSE=_p("LANDUSE"), SOIL=_p("SOIL"),
        THIESSEN_P=_c("thiessen_p", "OUTPUT"), THIESSEN_E=_c("thiessen_e", "OUTPUT"),
        OPTIONS=_p("OPTIONS"),
    )  # fmt: skip
    return model


class MapPreparationModel(QgsProcessingModelAlgorithm):
    """The chain as ``rffm:mappreparation`` in the ``rffm`` provider."""

    def name(self) -> str:
        return "mappreparation"

    def displayName(self) -> str:
        return "Map preparation (model)"

    def group(self) -> str:
        return "Models"

    def groupId(self) -> str:
        return "models"

    def createInstance(self) -> MapPreparationModel:
        return MapPreparationModel.build()

    @classmethod
    def build(cls) -> MapPreparationModel:
        return populate(cls())


def build_model() -> QgsProcessingModelAlgorithm:
    """The chain as a plain model, as saved in ``qgis-model/map_preparation.model3``."""
    return populate(QgsProcessingModelAlgorithm())


def main(argv: list[str] | None = None) -> int:  # pragma: no cover - needs QGIS
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        print("usage: python3 -m rffm_data_pipeline.qgis_provider.model OUT.model3")
        return 2
    from qgis.core import QgsApplication

    from .provider import RffmProvider

    app = QgsApplication.instance()
    if app is None:
        app = QgsApplication([], False)
        app.initQgis()
    # With the provider registered the model resolves its rffm steps and saves their
    # destination parameters too, as QGIS Desktop would.
    registry = QgsApplication.processingRegistry()
    if registry.providerById("rffm") is None:
        registry.addProvider(RffmProvider())
    path = Path(args[0])
    path.parent.mkdir(parents=True, exist_ok=True)
    if not build_model().toFile(str(path)):
        print(f"could not write {path}")
        return 1
    print(f"wrote {path}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
