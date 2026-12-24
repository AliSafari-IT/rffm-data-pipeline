"""Processing algorithms of the ``rffm`` provider: the map-preparation steps QGIS lacks.

Each algorithm wraps one function of :mod:`rffm_data_pipeline.maps`, so the QGIS model
and the ``rffm-maps`` command line compute the same maps. Rasters are exchanged as
GeoTIFF (or ESRI ASCII when an output path ends in ``.asc``); integer maps use -9999 for
nodata, and flow directions use ArcInfo codes (1, 2, 4 … 128; 0 for a pit).
"""

from __future__ import annotations

import tempfile
import tomllib
from pathlib import Path
from typing import Any

import numpy as np
from qgis.core import (
    Qgis,
    QgsCoordinateReferenceSystem,
    QgsCoordinateTransform,
    QgsProcessingAlgorithm,
    QgsProcessingContext,
    QgsProcessingException,
    QgsProcessingFeedback,
    QgsProcessingOutputFile,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterFile,
    QgsProcessingParameterFolderDestination,
    QgsProcessingParameterNumber,
    QgsProcessingParameterPoint,
    QgsProcessingParameterRasterDestination,
    QgsProcessingParameterRasterLayer,
    QgsProcessingParameterString,
    QgsProcessingUtils,
)
from qgis.PyQt.QtCore import QCoreApplication

from ..maps import d8
from ..maps.config import ProjectConfig, translate_section
from ..maps.gdalio import read_any, write_tif
from ..maps.grid import NODATA, Grid, Lattice, write_ascii
from ..maps.pipeline import prepare_maps, translated, write_maps
from ..maps.qgis import QgisInProcess
from ..maps.recipes import RECIPES, RecipeInputs, get_recipe
from ..maps.terrain import (
    catchment,
    link_maps,
    rasterize,
    slope_percent,
    stream_network,
    terrain_from_grids,
    thiessen_grid,
)
from ..maps.translate import Translation, load_translation

DOUBLE = Qgis.ProcessingNumberParameterType.Double
INTEGER = Qgis.ProcessingNumberParameterType.Integer
POINTS = [Qgis.ProcessingSourceType.VectorPoint]
ANY_VECTOR = [Qgis.ProcessingSourceType.VectorAnyGeometry]
MODEL_NAMES = sorted(RECIPES)  # enum options of the "Model maps" algorithm


class RffmAlgorithm(QgsProcessingAlgorithm):
    """Common parts: naming, help, raster and point I/O."""

    ID = ""
    NAME = ""
    GROUP = "Terrain"
    HELP = ""

    def name(self) -> str:
        return self.ID

    def displayName(self) -> str:
        return self.tr(self.NAME)

    def group(self) -> str:
        return self.tr(self.GROUP)

    def groupId(self) -> str:
        return self.GROUP.lower().replace(" ", "")

    def shortHelpString(self) -> str:
        return self.tr(self.HELP)

    def createInstance(self) -> RffmAlgorithm:
        return type(self)()

    def tr(self, text: str) -> str:
        return QCoreApplication.translate("rffm", text)

    # -- input -------------------------------------------------------------------------

    def raster(
        self, params: dict, name: str, context: QgsProcessingContext
    ) -> tuple[Grid, QgsCoordinateReferenceSystem] | tuple[None, None]:
        """A raster parameter read as a float :class:`Grid` (NaN for nodata), and its CRS."""
        layer = self.parameterAsRasterLayer(params, name, context)
        if layer is None:
            return None, None
        source = layer.source().split("|")[0]
        try:
            return read_any(source), layer.crs()
        except Exception as exc:
            raise QgsProcessingException(f"{name}: cannot read {source}: {exc}") from exc

    def required_raster(
        self, params: dict, name: str, context: QgsProcessingContext
    ) -> tuple[Grid, QgsCoordinateReferenceSystem]:
        grid, crs = self.raster(params, name, context)
        if grid is None:
            raise QgsProcessingException(f"{name} is required")
        return grid, crs

    def points(
        self,
        params: dict,
        name: str,
        context: QgsProcessingContext,
        crs: QgsCoordinateReferenceSystem | None,
        field: str | None = None,
    ) -> list[tuple[float, float, int]] | None:
        """(x, y, value) of every feature; value from ``field`` (any case) or 1..N.

        Points are transformed to ``crs`` when both it and the layer's CRS are known.
        """
        source = self.parameterAsSource(params, name, context)
        if source is None:
            return None
        xform = None
        if crs is not None and crs.isValid() and source.sourceCrs().isValid():
            if source.sourceCrs() != crs:
                xform = QgsCoordinateTransform(source.sourceCrs(), crs, context.transformContext())
        index = source.fields().lookupField(field) if field else -1
        out = []
        for n, feature in enumerate(source.getFeatures(), start=1):
            geom = feature.geometry()
            if geom is None or geom.isEmpty():
                continue
            pt = geom.centroid().asPoint()
            if xform is not None:
                pt = xform.transform(pt)
            value = int(feature.attributes()[index]) if index >= 0 else n
            out.append((pt.x(), pt.y(), value))
        return out

    # -- output ------------------------------------------------------------------------

    def write(
        self,
        params: dict,
        name: str,
        context: QgsProcessingContext,
        grid: Grid,
        crs: QgsCoordinateReferenceSystem | None,
    ) -> str:
        """Write ``grid`` to the raster destination ``name``; ``.asc`` gives ESRI ASCII."""
        path = self.parameterAsOutputLayer(params, name, context)
        if path.lower().endswith(".asc"):
            write_ascii(path, grid)
        else:
            wkt = crs.toWkt() if crs is not None and crs.isValid() else None
            write_tif(path, grid, wkt)
        return path

    @staticmethod
    def codes(grid: Grid) -> tuple[np.ndarray, np.ndarray]:
        """Flow-direction codes as int (0 where none) and the valid cells."""
        valid = grid.valid
        return np.where(valid, np.nan_to_num(grid.data), 0).astype(np.int64), valid

    @staticmethod
    def int_grid(values: np.ndarray, valid: np.ndarray, lat: Lattice, keep_zero=False) -> Grid:
        """Integer map with -9999 outside ``valid`` (and on 0 unless ``keep_zero``)."""
        keep = valid if keep_zero else valid & (values != 0)
        return Grid(np.where(keep, values, NODATA).astype(np.int64), lat)

    @staticmethod
    def work_dir(context: QgsProcessingContext) -> Path:
        """A fresh folder in QGIS's processing temp folder (QGIS removes it on exit)."""
        return Path(tempfile.mkdtemp(prefix="rffm-", dir=QgsProcessingUtils.tempFolder(context)))


class LowerDrainage(RffmAlgorithm):
    ID = "lowerdrainage"
    NAME = "Lower drainage features"
    HELP = (
        "Lowers the DEM under a vector layer of sewers, roads or canals before the sinks "
        "are filled (WetSpa manual 4.3.7). Cells whose centre the layer covers are "
        "lowered by the given depth. Without a layer the DEM passes through unchanged."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("INPUT", self.tr("Elevation (DEM)")))
        self.addParameter(
            QgsProcessingParameterFeatureSource(
                "DRAINAGE", self.tr("Drainage features"), ANY_VECTOR, optional=True
            )
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                "LOWER", self.tr("Lowering (m)"), DOUBLE, defaultValue=1.0, minValue=0.0
            )
        )
        self.addParameter(QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Lowered DEM")))

    def processAlgorithm(self, params, context, feedback):
        dem, crs = self.required_raster(params, "INPUT", context)
        elev = dem.data.copy()
        if self.parameterAsSource(params, "DRAINAGE", context) is not None:
            path = self.parameterAsCompatibleSourceLayerPath(
                params, "DRAINAGE", context, ["gpkg", "shp", "geojson"], "gpkg", feedback
            )
            work = self.work_dir(context)
            burnt = rasterize(
                QgisInProcess(context, feedback), Path(path), dem.lattice, work / "drain.tif"
            )
            elev = np.where(
                burnt > 0, elev - self.parameterAsDouble(params, "LOWER", context), elev
            )
        return {"OUTPUT": self.write(params, "OUTPUT", context, Grid(elev, dem.lattice), crs)}


class D8FlowDirection(RffmAlgorithm):
    ID = "d8flowdirection"
    NAME = "D8 flow direction (ArcInfo rules)"
    HELP = (
        "D8 flow direction of a filled DEM in ArcInfo codes (1 E, 2 SE, 4 S, 8 SW, 16 W, "
        "32 NW, 64 N, 128 NE), with ArcInfo's rules: steepest drop, ties in the order W, N, "
        "S, E, SW, NW, NE, SE, cells at the edge without a lower neighbour flow outward, "
        "flats drain towards their exits. Remaining pits get 0. On project1 this reproduces "
        "ArcView's FLOWDIRECTION on 98.7 % of the cells."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("INPUT", self.tr("Filled DEM")))
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Flow direction"))
        )

    def processAlgorithm(self, params, context, feedback):
        dem, crs = self.required_raster(params, "INPUT", context)
        valid = dem.valid
        fdir = d8.esri_flow_direction(dem.data, valid)
        out = self.int_grid(fdir, valid, dem.lattice, keep_zero=True)
        return {"OUTPUT": self.write(params, "OUTPUT", context, out, crs)}


class ConvertFlowDirection(RffmAlgorithm):
    ID = "convertflowdirection"
    NAME = "Convert flow direction to ArcInfo codes"
    SOURCES = (
        ("Wang & Liu (native:fillsinkswangliu, 0 = N, clockwise)", d8.wangliu_to_esri),
        ("GRASS r.fill.dir (degrees CCW from east)", d8.degrees_to_esri),
    )
    HELP = (
        "Converts the flow directions returned by a QGIS fill algorithm to ArcInfo codes, "
        "for the 'qgis' direction mode of the command line."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("INPUT", self.tr("Flow direction")))
        self.addParameter(
            QgsProcessingParameterEnum(
                "SOURCE", self.tr("Coding"), [s for s, _ in self.SOURCES], defaultValue=0
            )
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Flow direction (ArcInfo)"))
        )

    def processAlgorithm(self, params, context, feedback):
        grid, crs = self.required_raster(params, "INPUT", context)
        convert = self.SOURCES[self.parameterAsEnum(params, "SOURCE", context)][1]
        valid = grid.valid
        out = self.int_grid(convert(grid.data), valid, grid.lattice, keep_zero=True)
        return {"OUTPUT": self.write(params, "OUTPUT", context, out, crs)}


class Catchment(RffmAlgorithm):
    ID = "catchment"
    NAME = "Catchment of an outlet"
    HELP = (
        "Restricts the flow direction and the filled DEM to the cells draining through the "
        "outlet, which snaps to the cell of largest flow accumulation within the snap "
        "distance. Without an outlet, every cell with a direction and an elevation is kept. "
        "The mask output is 1 inside, nodata outside."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterRasterLayer("FLOW_DIRECTION", self.tr("Flow direction"))
        )
        self.addParameter(QgsProcessingParameterRasterLayer("ELEVATION", self.tr("Filled DEM")))
        self.addParameter(QgsProcessingParameterPoint("OUTLET", self.tr("Outlet"), optional=True))
        self.addParameter(
            QgsProcessingParameterNumber(
                "SNAP", self.tr("Snap distance (cells)"), INTEGER, defaultValue=5, minValue=0
            )
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination(
                "OUTPUT_FLOW_DIRECTION", self.tr("Catchment flow direction")
            )
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_ELEVATION", self.tr("Catchment DEM"))
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_MASK", self.tr("Catchment mask"))
        )

    def processAlgorithm(self, params, context, feedback):
        fgrid, crs = self.required_raster(params, "FLOW_DIRECTION", context)
        dem, _ = self.required_raster(params, "ELEVATION", context)
        if not dem.lattice.same_as(fgrid.lattice):
            raise QgsProcessingException("flow direction and DEM must share their grid")
        lat = fgrid.lattice
        fdir, valid = self.codes(fgrid)
        valid &= dem.valid
        fdir = np.where(valid, fdir, 0)
        if params.get("OUTLET") not in (None, ""):
            pt = self.parameterAsPoint(params, "OUTLET", context, crs)
            snap = self.parameterAsInt(params, "SNAP", context)
            try:
                fdir, valid, cell = catchment(fdir, valid, lat, (pt.x(), pt.y()), snap)
            except ValueError as exc:
                raise QgsProcessingException(str(exc)) from exc
            feedback.pushInfo(f"outlet cell (row, col) {cell}: {int(valid.sum())} cells")
        return {
            "OUTPUT_FLOW_DIRECTION": self.write(
                params,
                "OUTPUT_FLOW_DIRECTION",
                context,
                self.int_grid(fdir, valid, lat, keep_zero=True),
                crs,
            ),
            "OUTPUT_ELEVATION": self.write(
                params,
                "OUTPUT_ELEVATION",
                context,
                Grid(np.where(valid, dem.data, np.nan), lat),
                crs,
            ),
            "OUTPUT_MASK": self.write(
                params, "OUTPUT_MASK", context, self.int_grid(valid.astype(int), valid, lat), crs
            ),
        }


class FlowAccumulation(RffmAlgorithm):
    ID = "flowaccumulation"
    NAME = "Flow accumulation"
    HELP = (
        "Number of cells draining into each cell along the D8 flow direction (the cell "
        "itself not counted), as ArcInfo's FLOWACCUMULATION."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterRasterLayer("FLOW_DIRECTION", self.tr("Flow direction"))
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Flow accumulation"))
        )

    def processAlgorithm(self, params, context, feedback):
        fgrid, crs = self.required_raster(params, "FLOW_DIRECTION", context)
        fdir, valid = self.codes(fgrid)
        try:
            net = d8.build_network(fdir, valid)
        except d8.FlowCycleError as exc:
            raise QgsProcessingException(str(exc)) from exc
        acc = np.where(valid, d8.flow_accumulation(net), np.nan)
        return {"OUTPUT": self.write(params, "OUTPUT", context, Grid(acc, fgrid.lattice), crs)}


def _network(alg: RffmAlgorithm, params, context):
    fgrid, crs = alg.required_raster(params, "FLOW_DIRECTION", context)
    acc_grid, _ = alg.required_raster(params, "FLOW_ACCUMULATION", context)
    if not acc_grid.lattice.same_as(fgrid.lattice):
        raise QgsProcessingException("flow direction and accumulation must share their grid")
    fdir, valid = alg.codes(fgrid)
    net = d8.build_network(fdir, valid)
    acc = np.where(valid, np.nan_to_num(acc_grid.data), 0.0)
    return fgrid.lattice, crs, net, acc, valid


def _network_inputs(alg: RffmAlgorithm, threshold_label: str, default: float) -> None:
    alg.addParameter(QgsProcessingParameterRasterLayer("FLOW_DIRECTION", alg.tr("Flow direction")))
    alg.addParameter(
        QgsProcessingParameterRasterLayer("FLOW_ACCUMULATION", alg.tr("Flow accumulation"))
    )
    alg.addParameter(
        QgsProcessingParameterNumber(
            "THRESHOLD", alg.tr(threshold_label), DOUBLE, defaultValue=default, minValue=0.0
        )
    )


class StreamNetwork(RffmAlgorithm):
    ID = "streamnetwork"
    NAME = "Stream network and Shreve order"
    HELP = (
        "Stream cells are those with a flow accumulation of at least the threshold. The "
        "stream order is Shreve's magnitude: 1 at the sources, summed at junctions."
    )

    def initAlgorithm(self, config=None):
        _network_inputs(self, "Stream threshold (cells)", 100.0)
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_STREAMS", self.tr("Stream network"))
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_ORDER", self.tr("Stream order"))
        )

    def processAlgorithm(self, params, context, feedback):
        lat, crs, net, acc, valid = _network(self, params, context)
        threshold = self.parameterAsDouble(params, "THRESHOLD", context)
        streams, order = stream_network(net, acc, valid, threshold)
        feedback.pushInfo(f"{int(streams.sum())} stream cells, max. order {int(order.max())}")
        return {
            "OUTPUT_STREAMS": self.write(
                params,
                "OUTPUT_STREAMS",
                context,
                self.int_grid(streams.astype(int), valid, lat),
                crs,
            ),
            "OUTPUT_ORDER": self.write(
                params, "OUTPUT_ORDER", context, self.int_grid(order, valid, lat), crs
            ),
        }


class StreamLinks(RffmAlgorithm):
    ID = "streamlinks"
    NAME = "Stream links and subcatchments"
    HELP = (
        "Numbers the stream links on the cells with a flow accumulation of at least the "
        "subcatchment threshold, as ArcInfo's STREAMLINK, and gives each cell the link it "
        "drains to (WATERSHED). Gauges, if given, end a link at the stream cell of largest "
        "accumulation within the snap distance."
    )

    def initAlgorithm(self, config=None):
        _network_inputs(self, "Subcatchment threshold (cells)", 100.0)
        self.addParameter(
            QgsProcessingParameterFeatureSource("GAUGES", self.tr("Gauges"), POINTS, optional=True)
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                "SNAP", self.tr("Snap distance (cells)"), INTEGER, defaultValue=5, minValue=0
            )
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_LINKS", self.tr("Stream links"))
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT_WATERSHEDS", self.tr("Subcatchments"))
        )

    def processAlgorithm(self, params, context, feedback):
        lat, crs, net, acc, valid = _network(self, params, context)
        threshold = self.parameterAsDouble(params, "THRESHOLD", context)
        gauges = self.points(params, "GAUGES", context, crs)
        snap = self.parameterAsInt(params, "SNAP", context)
        try:
            links, sheds, n = link_maps(net, acc, valid, lat, threshold, gauges, snap)
        except ValueError as exc:
            raise QgsProcessingException(str(exc)) from exc
        feedback.pushInfo(f"{int(links.max())} links" + (f", split at {n} gauges" if n else ""))
        return {
            "OUTPUT_LINKS": self.write(
                params, "OUTPUT_LINKS", context, self.int_grid(links, valid, lat), crs
            ),
            "OUTPUT_WATERSHEDS": self.write(
                params, "OUTPUT_WATERSHEDS", context, self.int_grid(sheds, valid, lat), crs
            ),
        }


class SlopePercent(RffmAlgorithm):
    ID = "slopepercent"
    NAME = "Slope in percent (channel over land)"
    HELP = (
        "Slope in percent rise with Horn's method (gdal:slope). On stream cells the slope "
        "is computed from the stream cells alone and laid over the land slope, as ArcView's "
        "WetSpa extension does. Slopes below the minimum are raised to it (0 disables)."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("ELEVATION", self.tr("Filled DEM")))
        self.addParameter(
            QgsProcessingParameterRasterLayer("STREAMS", self.tr("Stream network"), optional=True)
        )
        self.addParameter(
            QgsProcessingParameterNumber(
                "MIN_SLOPE", self.tr("Minimum slope (%)"), DOUBLE, defaultValue=0.01, minValue=0
            )
        )
        self.addParameter(QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Slope (%)")))

    def processAlgorithm(self, params, context, feedback):
        dem, crs = self.required_raster(params, "ELEVATION", context)
        lat = dem.lattice
        streams_grid, _ = self.raster(params, "STREAMS", context)
        if streams_grid is None:
            streams = np.zeros(lat.shape, dtype=bool)
        else:
            streams = streams_grid.valid & (np.nan_to_num(streams_grid.data) > 0)
        min_slope = self.parameterAsDouble(params, "MIN_SLOPE", context)
        wkt = crs.toWkt() if crs is not None and crs.isValid() else None
        slope = slope_percent(
            QgisInProcess(context, feedback),
            dem.data,
            streams,
            lat,
            min_slope,
            self.work_dir(context),
            wkt,
        )
        return {"OUTPUT": self.write(params, "OUTPUT", context, Grid(slope, lat), crs)}


class Thiessen(RffmAlgorithm):
    ID = "thiessen"
    NAME = "Thiessen grid"
    HELP = (
        "Value of the nearest station for every cell of the mask: Voronoi polygons of the "
        "stations (native:voronoipolygons) rasterised on the mask's grid. The value comes "
        "from the station field (any case; default NR1, as in WetSpa's station tables), or "
        "is the station's position 1..N when the layer has no such field. With fewer than "
        "three stations each cell takes the nearest one. Without stations there is no output."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFeatureSource(
                "STATIONS", self.tr("Stations"), POINTS, optional=True
            )
        )
        self.addParameter(
            QgsProcessingParameterString(
                "FIELD", self.tr("Station field"), defaultValue="NR1", optional=True
            )
        )
        self.addParameter(
            QgsProcessingParameterRasterLayer("MASK", self.tr("Mask (any map of the domain)"))
        )
        self.addParameter(
            QgsProcessingParameterRasterDestination("OUTPUT", self.tr("Thiessen grid"))
        )

    def processAlgorithm(self, params, context, feedback):
        mask_grid, crs = self.required_raster(params, "MASK", context)
        # Unset (also when a model passes no value): NR1; set to "": stations 1..N.
        field = "NR1" if params.get("FIELD") is None else params["FIELD"]
        field = self.parameterAsString({"FIELD": field}, "FIELD", context) or None
        points = self.points(params, "STATIONS", context, crs, field)
        if points is None:
            feedback.pushInfo("no stations: no Thiessen grid")
            return {"OUTPUT": None}
        if not points:
            raise QgsProcessingException("the station layer has no points")
        lat = mask_grid.lattice
        mask = mask_grid.valid
        values = thiessen_grid(
            QgisInProcess(context, feedback), points, lat, mask, self.work_dir(context), "s"
        )
        return {
            "OUTPUT": self.write(params, "OUTPUT", context, self.int_grid(values, mask, lat), crs)
        }


class ModelMaps(RffmAlgorithm):
    ID = "modelmaps"
    NAME = "Model maps"
    GROUP = "Models"
    HELP = (
        "Runs a model recipe on the terrain maps and writes the model's input maps as ESRI "
        "ASCII grids to the output folder (intermediates in its 'intermediate' subfolder). "
        "'wetspa' needs land use and soil; 'none' writes the terrain maps only.\n\n"
        "Options: an optional TOML file with the recipe's options, either a whole maps.toml "
        "(its [wetspa] table is used) or the options alone. A relative 'tables' folder is "
        "taken relative to that file, and a 'tables' folder next to it is searched too."
    )
    THIESSEN = ("P", "E")

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterEnum(
                "MODEL", self.tr("Model"), MODEL_NAMES, defaultValue=MODEL_NAMES.index("wetspa")
            )
        )
        for key, label in (
            ("ELEVATION", "Filled DEM (catchment)"),
            ("FLOW_DIRECTION", "Flow direction"),
            ("STREAM_ORDER", "Stream order"),
            ("LINKS", "Stream links"),
            ("WATERSHEDS", "Subcatchments"),
            ("SLOPE", "Slope (%)"),
        ):
            self.addParameter(QgsProcessingParameterRasterLayer(key, self.tr(label)))
        self.addParameter(
            QgsProcessingParameterRasterLayer("LANDUSE", self.tr("Land use"), optional=True)
        )
        self.addParameter(QgsProcessingParameterRasterLayer("SOIL", self.tr("Soil"), optional=True))
        for key in self.THIESSEN:
            self.addParameter(
                QgsProcessingParameterRasterLayer(
                    f"THIESSEN_{key}", self.tr(f"Thiessen grid '{key.lower()}'"), optional=True
                )
            )
        self.addParameter(
            QgsProcessingParameterFile(
                "OPTIONS",
                self.tr("Model options (TOML)"),
                Qgis.ProcessingFileParameterBehavior.File,
                extension="toml",
                optional=True,
            )
        )
        self.addParameter(
            QgsProcessingParameterFolderDestination("OUTPUT_FOLDER", self.tr("Maps folder"))
        )

    def processAlgorithm(self, params, context, feedback):
        model = MODEL_NAMES[self.parameterAsEnum(params, "MODEL", context)]
        recipe = get_recipe(model)
        grids = {}
        crs = None
        for key in ("ELEVATION", "FLOW_DIRECTION", "STREAM_ORDER", "LINKS", "WATERSHEDS", "SLOPE"):
            grids[key], layer_crs = self.required_raster(params, key, context)
            crs = crs or layer_crs
        thiessen = {}
        for key in self.THIESSEN:
            grid, _ = self.raster(params, f"THIESSEN_{key}", context)
            if grid is not None:
                thiessen[key.lower()] = grid
        try:
            terrain = terrain_from_grids(
                grids["ELEVATION"],
                grids["FLOW_DIRECTION"],
                grids["STREAM_ORDER"],
                grids["LINKS"],
                grids["WATERSHEDS"],
                grids["SLOPE"],
                thiessen,
            )
        except (ValueError, d8.FlowCycleError) as exc:
            raise QgsProcessingException(str(exc)) from exc
        landuse, _ = self.raster(params, "LANDUSE", context)
        soil, _ = self.raster(params, "SOIL", context)
        for name, grid in (("land use", landuse), ("soil", soil)):
            if grid is not None and not grid.lattice.same_as(terrain.lattice):
                raise QgsProcessingException(f"the {name} map does not share the DEM's grid")
        if recipe.needs_landuse and landuse is None:
            raise QgsProcessingException(f"the {model} model needs a land-use map")
        if recipe.needs_soil and soil is None:
            raise QgsProcessingException(f"the {model} model needs a soil map")

        options, table_dirs, translations = self.options(params, context, model)
        try:
            landuse, soil = translated(landuse, soil, terrain.mask, translations)
            result = recipe.build(
                RecipeInputs(terrain, landuse, soil, options, table_dirs=table_dirs)
            )
        except (ValueError, KeyError) as exc:
            raise QgsProcessingException(f"{model}: {exc}") from exc
        out = Path(self.parameterAsString(params, "OUTPUT_FOLDER", context))
        written, inter = write_maps(out, result)
        for note in result.notes:
            feedback.pushInfo(note)
        feedback.pushInfo(f"{len(written)} maps written to {out}")
        return {"OUTPUT_FOLDER": str(out)}

    def options(
        self, params, context, model: str
    ) -> tuple[dict[str, Any], list[Path], dict[str, Translation]]:
        """Model options, table folders and translation tables of the TOML file."""
        path = self.parameterAsFile(params, "OPTIONS", context)
        if not path:
            return {}, [], {}
        path = Path(path)
        try:
            raw = tomllib.loads(path.read_text(encoding="utf-8"))
        except (OSError, tomllib.TOMLDecodeError) as exc:
            raise QgsProcessingException(f"{path}: {exc}") from exc
        try:
            names = translate_section(raw)
            translations = {k: load_translation(v, path.parent) for k, v in names.items()}
        except ValueError as exc:
            raise QgsProcessingException(f"{path}: {exc}") from exc
        raw.pop("translate", None)
        options = dict(raw.get(model, raw))
        if options.get("tables"):
            options["tables"] = str(path.parent / Path(options["tables"]).expanduser())
        return options, [path.parent / "tables"], translations


class PrepareMaps(RffmAlgorithm):
    ID = "preparemaps"
    NAME = "Prepare maps from a project (maps.toml)"
    GROUP = "Models"
    HELP = (
        "Runs the whole map preparation of a project folder from its maps.toml, exactly as "
        "'rffm-maps prepare' does, with the QGIS steps run inside this QGIS. Writes the "
        "maps, the intermediates and manifest.json to the output folder (default: the "
        "project's output_dir)."
    )

    def initAlgorithm(self, config=None):
        self.addParameter(
            QgsProcessingParameterFile(
                "CONFIG",
                self.tr("Project configuration (maps.toml)"),
                Qgis.ProcessingFileParameterBehavior.File,
                extension="toml",
            )
        )
        self.addParameter(
            QgsProcessingParameterFolderDestination(
                "OUTPUT_FOLDER", self.tr("Maps folder"), optional=True
            )
        )
        self.addOutput(QgsProcessingOutputFile("MANIFEST", self.tr("Manifest")))

    def processAlgorithm(self, params, context, feedback: QgsProcessingFeedback):
        config = self.parameterAsFile(params, "CONFIG", context)
        out = self.parameterAsString(params, "OUTPUT_FOLDER", context) or None
        try:
            cfg = ProjectConfig.load(config, out)
            result = prepare_maps(cfg, out, qgis=QgisInProcess(context, feedback))
        except (ValueError, OSError) as exc:
            raise QgsProcessingException(str(exc)) from exc
        for note in result.terrain.notes if result.terrain else []:
            feedback.pushInfo(note)
        feedback.pushInfo(f"{len(result.maps)} maps written to {result.output_dir}")
        return {"OUTPUT_FOLDER": str(result.output_dir), "MANIFEST": str(result.manifest)}


ALGORITHMS = (
    LowerDrainage,
    D8FlowDirection,
    ConvertFlowDirection,
    Catchment,
    FlowAccumulation,
    StreamNetwork,
    StreamLinks,
    SlopePercent,
    Thiessen,
    ModelMaps,
    PrepareMaps,
)
