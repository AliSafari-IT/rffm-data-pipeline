"""Map preparation one step at a time (``rffm-maps step``), for the website and the shell.

``rffm-maps prepare`` makes all maps at once with QGIS. Here each step is run by itself,
with its own options, and its maps can be looked at before the next one. The formulas are
the same; sinks, slope and Thiessen polygons come from :mod:`.grids`, so no QGIS is needed.

A step reads what the earlier steps left behind. The maps for the model are ``.asc`` files in
the output folder, named and placed as ``prepare`` does. Beside them ``.steps/`` keeps the
exact arrays and ``steps.json``: when each step ran, with which options and files. From that
follows what must be done again after a change.

The steps here and in :mod:`.basin_steps` serve every model. A model adds its own through its
recipe (``Recipe.steps``).
"""

from __future__ import annotations

import csv
import json
import math
import re
import time
import uuid
from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import UTC, date, datetime
from functools import cached_property
from pathlib import Path
from typing import Any

import numpy as np

from ..forcing import days
from . import d8, grids, project_file
from .config import ProjectConfig
from .grid import NODATA, Grid, Lattice, read_ascii, write_ascii
from .preview import preview
from .recipes import get_recipe
from .terrain import TerrainMaps, catchment, link_maps, load_base_map, stream_network
from .translate import Translation

SCHEMA = 1
FORMAT = "rffm-map-step"
STATE_FOLDER = ".steps"
#: Maps that only explain others; ``prepare`` writes them in ``intermediate/`` too.
INTERMEDIATE = {
    "flowdir", "flowacc", "streamnet", "streamorder", "radius", "manning", "velocity",
}  # fmt: skip
#: Files that can be chosen as an input.
INPUT_SUFFIXES = {".asc", ".tif", ".tiff", ".geojson", ".json", ".shp", ".gpkg", ".csv", ".txt"}
MAX_FILES = 300
#: Settings of a table in ``[forcing]`` that say how its times and missing values are read.
SERIES_SETTINGS = ("layout", "time_column", "time_format", "station_column", "value_column",
                   "missing_values", "time_shift_hours", "timestamp")  # fmt: skip
#: What every model of the project shares (:mod:`.basin_steps`), in the folder of the project.
DATA_FOLDER = "basin-data"
#: Alternatives to the land cover of the project (:mod:`.landcover`), a folder for each.
LANDCOVER_FOLDER = "land-cover-alternatives"
#: Alternatives to its weather (:mod:`.climate`), a folder for each.
CLIMATE_FOLDER = "climate-alternatives"


class StepError(ValueError):
    """The step cannot be carried out; the message says why and what to do."""


@dataclass(frozen=True)
class Option:
    """Something the user can choose in a step. ``key`` is its place in ``maps.toml``."""

    key: str
    label: str
    type: str  # number | whole | text | date | choice | file | point | yesno
    default: Any = None
    unit: str = ""
    help: str = ""
    min: float | None = None
    max: float | None = None
    choices: tuple[str, ...] = ()
    required: bool = False

    def check(self, value: Any, root: Path) -> Any:
        """The value as it is stored. None goes back to maps.toml, or to the default."""
        if value is None:
            return None

        def wrong(text: str) -> StepError:
            return StepError(f"{self.label}: {text}")

        if self.type in ("number", "whole"):
            if isinstance(value, bool) or not isinstance(value, int | float):
                raise wrong("give a number")
            if not math.isfinite(value) or (self.type == "whole" and value != int(value)):
                raise wrong("give a whole number" if self.type == "whole" else "give a number")
            if self.min is not None and value < self.min:
                raise wrong(f"must be at least {self.min:g}")
            if self.max is not None and value > self.max:
                raise wrong(f"must be at most {self.max:g}")
            return int(value) if self.type == "whole" else float(value)
        if self.type == "yesno":
            if not isinstance(value, bool):
                raise wrong("choose yes or no")
            return value
        if self.type == "point":
            numbers = isinstance(value, list) and len(value) == 2
            if not numbers or not all(
                isinstance(v, int | float) and not isinstance(v, bool) and math.isfinite(v)
                for v in value
            ):
                raise wrong("give the x and y of one point")
            return [float(v) for v in value]
        if not isinstance(value, str) or not value.strip() or len(value) > 300:
            raise wrong("give a text")
        value = value.strip()
        if any(ord(c) < 32 for c in value):
            raise wrong("the text has a character that is not allowed")
        if self.type == "choice" and value not in self.choices:
            raise wrong(f"choose one of {', '.join(self.choices)}")
        if self.type == "date":
            try:
                date.fromisoformat(value)
            except ValueError:
                raise wrong("give a date such as 2001-01-31") from None
        if self.type == "file":
            inside_project(root, value, self.label)
        return value


def inside_project(root: Path, value: str, label: str) -> Path:
    """An existing file or folder in the project. The website may not name any other."""
    path = Path(value)
    if path.is_absolute() or "\\" in value or value.startswith("~"):
        raise StepError(f"{label}: give a file in the folder of the project")
    try:
        full = (root / path).resolve(strict=True)
    except (OSError, RuntimeError):
        raise StepError(f"{label}: there is no file {value} in the project") from None
    if not full.is_relative_to(root.resolve()):
        raise StepError(f"{label}: {value} is outside the folder of the project")
    return full


@dataclass(frozen=True)
class Column:
    key: str  # its name in the CSV file
    label: str
    unit: str = ""


#: Rows of a table that the website gets. The file has them all.
MAX_ROWS = 3000


@dataclass
class Table:
    """A table for the person, also written as ``<name>.csv`` beside the maps."""

    title: str
    columns: list[Column]
    rows: list[list[Any]]  # numbers, texts, or None for no value
    #: The first column holds the numbers of ``watershed.asc``, so a map can show the others.
    per_subbasin: bool = False

    def __post_init__(self) -> None:
        self.rows = [[_cell(v) for v in row] for row in self.rows]

    def write(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        new = path.with_name(path.name + ".new")
        with open(new, "w", newline="", encoding="utf-8") as file:
            out = csv.writer(file, lineterminator="\n")
            out.writerow([c.key for c in self.columns])
            out.writerows([["" if v is None else v for v in row] for row in self.rows])
        new.replace(path)

    def as_json(self, name: str, file: str) -> dict[str, Any]:
        return {
            "name": name,
            "title": self.title,
            "file": file,
            "per_subbasin": self.per_subbasin,
            "columns": [{"key": c.key, "label": c.label, "unit": c.unit} for c in self.columns],
            "rows": self.rows[:MAX_ROWS],
            "total": len(self.rows),
        }


def _cell(value: Any) -> Any:
    if value is None or isinstance(value, str):
        return value
    if isinstance(value, int | np.integer):
        return int(value)
    return float(f"{value:.7g}") if math.isfinite(value) else None


@dataclass
class Made:
    """What a step made: maps, and short facts and notes for the person."""

    maps: dict[str, Grid] = field(default_factory=dict)
    tables: dict[str, Table] = field(default_factory=dict)
    #: Maps to show that are no result, such as an input map. They are not written.
    shown: dict[str, Grid] = field(default_factory=dict)
    facts: list[tuple[str, str]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    files: list[str] = field(default_factory=list)  # other files, relative to the project
    info: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class Step:
    name: str
    title: str
    about: str
    run: Callable[[Work], Made]
    needs: tuple[str, ...] = ()
    options: tuple[Option, ...] = ()
    #: Input files it reads, by their key in maps.toml, besides options of type "file".
    reads: tuple[str, ...] = ()
    #: Settings of other steps that it uses.
    uses: tuple[str, ...] = ()
    optional: bool = False
    #: The part of the preparation it belongs to. Steps of one part follow each other.
    group: str = ""


@dataclass(frozen=True)
class MapInfo:
    title: str
    unit: str = ""
    kind: str = "values"  # values | classes | directions
    lines: bool = False
    log: bool = False


FILES, TERRAIN = "Your maps", "Terrain and rivers"
SERIES, BASIN = "Weather and flow", "Basin data for every model"

TERRAIN_MAPS = {
    "input_elevation": MapInfo("Elevation, as given", "m"),
    "input_landuse": MapInfo("Land use, as given", kind="classes"),
    "input_soil": MapInfo("Soil type, as given", kind="classes"),
    "elevation": MapInfo("Elevation without sinks", "m"),
    "filled_depth": MapInfo("How much each sink was raised", "m"),
    "flowdir": MapInfo("Flow direction", kind="directions"),
    "flowacc": MapInfo("Flow accumulation", "cells", log=True, lines=True),
    "mask": MapInfo("Catchment", kind="classes"),
    "streamnet": MapInfo("Stream network", kind="classes", lines=True),
    "streamorder": MapInfo("Stream order (Shreve)", lines=True, log=True),
    "link": MapInfo("Stream links", kind="classes", lines=True),
    "watershed": MapInfo("Subcatchments", kind="classes"),
    "slope": MapInfo("Slope", "%"),
    "thiessen_p": MapInfo("Thiessen polygons, rainfall", kind="classes"),
    "thiessen_e": MapInfo("Thiessen polygons, evapotranspiration", kind="classes"),
    "thiessen_t": MapInfo("Thiessen polygons, temperature", kind="classes"),
}


class Work:
    """A project while a step runs: its settings, and the arrays of earlier steps."""

    def __init__(self, project: Project) -> None:
        self.project = project
        self.cfg: ProjectConfig = project.config
        self.root = project.root
        self.folder = project.folder

    def keep(self, **arrays: np.ndarray) -> None:
        self.folder.mkdir(parents=True, exist_ok=True)
        for name, array in arrays.items():
            new = self.folder / f"{name}.new.npy"
            np.save(new, array)
            new.replace(self.folder / f"{name}.npy")

    def kept(self, name: str) -> np.ndarray:
        try:
            return np.load(self.folder / f"{name}.npy", allow_pickle=False)
        except (OSError, ValueError):
            raise StepError(f"the result {name} of an earlier step is gone; run it again") from None

    def keep_lattice(self, lattice: Lattice) -> None:
        self.folder.mkdir(parents=True, exist_ok=True)
        values = {k: getattr(lattice, k) for k in ("ncols", "nrows", "xll", "yll", "cellsize")}
        values["header_text"] = list(lattice.header_text)
        (self.folder / "lattice.json").write_text(json.dumps(values))

    @cached_property
    def lattice(self) -> Lattice:
        values = json.loads((self.folder / "lattice.json").read_text())
        return Lattice(**{**values, "header_text": tuple(values["header_text"])})

    @cached_property
    def mask(self) -> np.ndarray:
        return self.kept("mask")

    @cached_property
    def flow_direction(self) -> np.ndarray:
        """Inside the catchment, 0 elsewhere."""
        return np.where(self.mask, self.kept("flowdir"), 0).astype(np.int64)

    @cached_property
    def network(self) -> d8.FlowNetwork:
        return d8.build_network(self.flow_direction, self.mask)

    @cached_property
    def accumulation(self) -> np.ndarray:
        return np.where(self.mask, self.kept("flowacc"), np.nan)

    @cached_property
    def elevation(self) -> np.ndarray:
        """Without sinks, inside the catchment."""
        return np.where(self.mask, self.kept("filled"), np.nan)

    @cached_property
    def terrain(self) -> TerrainMaps:
        """Everything the recipes ask for. Needs all steps up to the slope."""
        order = self.kept("streamorder")
        return TerrainMaps(
            lattice=self.lattice,
            elevation=self.elevation,
            mask=self.mask,
            flow_direction=self.flow_direction,
            network=self.network,
            accumulation=self.accumulation,
            streams=order > 0,
            stream_order=order,
            links=self.kept("link"),
            subcatchments=self.kept("watershed"),
            slope=self.kept("slope"),
        )

    def whole(self, data: np.ndarray) -> Grid:
        """Whole numbers, no data where it is 0 or outside the catchment."""
        inside = self.mask & (data != 0)
        return Grid(np.where(inside, data, NODATA).astype(np.int64), self.lattice)

    def class_map(self, name: str) -> np.ndarray:
        """Land use or soil in the numbers of the model, NaN outside the catchment."""
        path = getattr(self.cfg, name)
        if path is None:
            raise StepError(f"no {name} map is chosen; choose it in the step Input maps")
        return self.classes_of(path, name, self.cfg.translations())

    def classes_of(self, path: Path, name: str, translations: dict[str, Translation]) -> np.ndarray:
        """Any land-use or soil map, on the grid and in the numbers of the model."""
        from .pipeline import aligned, translated

        try:
            grid = aligned(path, name, self.lattice, self.mask, self.cfg.crs, {}, self.cfg.strict)
        except RuntimeError:
            raise StepError(
                f"the {name} map is on another grid than the elevation map. Save it with the same "
                "extent and cell size, or install GDAL for Python on this computer"
            ) from None
        table = {k: t for k, t in translations.items() if k == name}
        pair = (grid, None) if name == "landuse" else (None, grid)
        grid = next(g for g in translated(*pair, self.mask, table) if g is not None)
        return np.where(self.mask, grid.as_float(), np.nan)


# --- The steps that every model shares -----------------------------------------------


def _inputs(work: Work) -> Made:
    from .inputs import check_inputs

    cfg = work.cfg
    check = check_inputs(cfg)
    if check.errors:
        raise StepError("; ".join(check.errors))
    dem = load_base_map(cfg.elevation)
    lat = dem.lattice
    made = Made(notes=[f.message for f in check.findings])
    made.shown["input_elevation"] = dem
    area = dem.valid.sum() * lat.cell_area / 1e6
    made.facts = [
        ("Grid", f"{lat.ncols} x {lat.nrows} cells of {lat.cellsize:g} m"),
        ("Area with elevations", f"{area:,.1f} km²"),
        ("Elevation", f"{np.nanmin(dem.data):g} to {np.nanmax(dem.data):g} m"),
    ]
    for name in ("landuse", "soil"):
        path = getattr(cfg, name)
        if path is None:
            continue
        grid = load_base_map(path)
        made.shown[f"input_{name}"] = grid
        classes = np.unique(grid.data[grid.valid]).size
        made.facts.append((f"Classes in the {name} map", str(classes)))
        if not grid.lattice.same_as(lat):
            made.notes.append(
                f"the {name} map is on another grid than the elevation map: it is fitted to it, "
                "which needs GDAL on this computer"
            )
    return made


def _fill(work: Work) -> Made:
    cfg = work.cfg
    if cfg.terrain.drainage:
        raise StepError(
            "this project lowers the elevation under roads or canals ([[terrain.drainage]]); "
            "that needs QGIS, so use 'rffm-maps prepare' for it"
        )
    dem = load_base_map(cfg.elevation)
    valid = dem.valid
    if not valid.any():
        raise StepError("the elevation map has no values")
    filled = grids.fill_sinks(dem.data, valid)
    depth = np.where(valid, filled - dem.data, np.nan)
    work.keep(filled=filled)
    work.keep_lattice(dem.lattice)
    raised = int((depth > 0).sum())
    return Made(
        maps={"elevation": Grid(filled, dem.lattice)},
        shown={"filled_depth": Grid(np.where(depth > 0, depth, np.nan), dem.lattice)},
        facts=[
            ("Cells raised", f"{raised:,} ({100 * raised / valid.sum():.1f} %)"),
            ("Deepest sink", f"{np.nanmax(depth):.2f} m"),
        ],
    )


def _flow_direction(work: Work) -> Made:
    filled = work.kept("filled")
    valid = ~np.isnan(filled)
    fdir = np.where(valid, d8.esri_flow_direction(filled, valid), 0)
    work.keep(flowdir=fdir.astype(np.uint8))
    grid = Grid(np.where(valid & (fdir > 0), fdir, NODATA).astype(np.int64), work.lattice)
    return Made(maps={"flowdir": grid})


def _flow_accumulation(work: Work) -> Made:
    fdir = work.kept("flowdir").astype(np.int64)
    valid = ~np.isnan(work.kept("filled"))
    acc = d8.flow_accumulation(d8.build_network(fdir, valid))
    work.keep(flowacc=acc)
    row, col = np.unravel_index(int(np.nanargmax(acc)), acc.shape)
    x, y = work.lattice.center_of(int(row), int(col))
    area = (np.nanmax(acc) + 1) * work.lattice.cell_area / 1e6
    return Made(
        maps={"flowacc": Grid(acc, work.lattice)},
        facts=[("Largest catchment on the map", f"{area:,.1f} km², at {x:.0f}, {y:.0f}")],
        info={"largest": [x, y]},
    )


def _outlet(work: Work) -> Made:
    opts, lat = work.cfg.terrain, work.lattice
    filled, acc = work.kept("filled"), work.kept("flowacc")
    fdir, valid = work.kept("flowdir").astype(np.int64), ~np.isnan(filled)
    made = Made()
    if opts.outlet is None:
        mask = valid
        made.notes.append("no outlet is given, so the whole elevation map is the catchment")
    else:
        net = d8.build_network(fdir, valid)
        try:
            _, mask, cell = catchment(fdir, valid, lat, opts.outlet, opts.outlet_snap, net, acc)
        except ValueError as problem:
            raise StepError(f"Outlet: {problem}") from None
        x, y = lat.center_of(*cell)
        made.info["outlet"] = [x, y]
        moved = math.dist((x, y), opts.outlet)
        made.facts.append(("Outlet cell", f"{x:.1f}, {y:.1f} ({moved:.0f} m from your point)"))
        if mask.sum() < 100:
            made.notes.append(
                "the catchment has fewer than 100 cells: the outlet is probably beside the "
                "river. Place it on a cell with a large flow accumulation"
            )
    area = mask.sum() * lat.cell_area / 1e6
    made.facts.append(("Catchment", f"{area:,.2f} km², {int(mask.sum()):,} cells"))
    work.keep(mask=mask)
    direction = np.where(mask & (fdir > 0), fdir, NODATA).astype(np.int64)
    made.maps = {
        "mask": Grid(np.where(mask, 1, NODATA).astype(np.int64), lat),
        "elevation": Grid(np.where(mask, filled, np.nan), lat),
        "flowdir": Grid(direction, lat),
        "flowacc": Grid(np.where(mask, acc, np.nan), lat),
    }
    return made


def _streams(work: Work) -> Made:
    threshold = work.cfg.terrain.stream_threshold
    streams, order = stream_network(work.network, work.accumulation, work.mask, threshold)
    if not streams.any():
        raise StepError(
            f"no cell gets water from {threshold:g} cells or more; choose a smaller threshold"
        )
    work.keep(streamorder=order)
    length = np.nansum(np.where(streams.ravel(), work.network.step, 0)) * work.lattice.cellsize
    return Made(
        maps={"streamnet": work.whole(streams.astype(int)), "streamorder": work.whole(order)},
        facts=[
            ("Length of all streams", f"{length / 1000:,.1f} km"),
            ("Highest order", str(int(order.max()))),
        ],
    )


def _subcatchments(work: Work) -> Made:
    opts = work.cfg.terrain
    gauges = station_points(work, opts.gauges) if opts.gauges else None
    links, sheds, breaks = link_maps(
        work.network, work.accumulation, work.mask, work.lattice,
        opts.link_threshold, gauges, opts.outlet_snap,
    )  # fmt: skip
    count = int(links.max())
    if count == 0:
        raise StepError(
            f"no cell gets water from {opts.link_threshold:g} cells or more; "
            "choose a smaller threshold"
        )
    work.keep(link=links, watershed=sheds)
    made = Made(maps={"link": work.whole(links), "watershed": work.whole(sheds)})
    sizes = np.bincount(sheds[sheds > 0])[1:] * work.lattice.cell_area / 1e6
    made.facts = [
        ("Subcatchments", str(count)),
        ("Their size", f"{sizes.min():.2f} to {sizes.max():.2f} km²"),
    ]
    if gauges:
        made.facts.append(("Gauges that end a link", str(breaks)))
    return made


def _slope(work: Work) -> Made:
    streams = work.kept("streamorder") > 0
    slope = grids.slope_percent(
        work.elevation, streams, work.lattice.cellsize, work.cfg.terrain.min_slope
    )
    work.keep(slope=slope)
    return Made(
        maps={"slope": Grid(slope, work.lattice)},
        facts=[("Mean slope", f"{np.nanmean(slope):.2f} %")],
    )


def _thiessen(work: Work) -> Made:
    if not work.cfg.stations:
        raise StepError("choose a file with the places of the stations")
    made = Made()
    for key, path in sorted(work.cfg.stations.items()):
        points = station_points(work, path)
        values = grids.thiessen(points, work.lattice, work.mask)
        made.maps[f"thiessen_{key}"] = work.whole(values)
        used = np.unique(values[work.mask]).size
        made.facts.append(
            (f"thiessen_{key}.asc", f"{used} of {len(points)} stations have cells in the catchment")
        )
    return made


def station_points(work: Work, path: Path) -> list[tuple[float, float, int]]:
    """x, y and number of each station, in the coordinates of the grid."""
    from ..forcing.stations import StationError, read_stations

    field_name = work.cfg.terrain.station_id_field
    try:
        from .gdalio import _gdal, vector_points

        _gdal()
    except RuntimeError:
        pass
    else:
        points = vector_points(path, field_name, work.cfg.crs)
        return _near(points, path, work.lattice)
    try:
        stations = read_stations(path, column_field=field_name or "")
    except (StationError, RuntimeError, OSError, KeyError, ValueError) as problem:
        raise StepError(f"{path.name}: {problem}") from None
    if other := _other_crs(path, work.cfg.crs):
        raise StepError(
            f"{path.name} is in {other} and the maps are in {work.cfg.crs}. Save the stations in "
            f"{work.cfg.crs}, or install GDAL for Python on this computer"
        )
    return _near([(s.x, s.y, s.column) for s in stations], path, work.lattice)


def _other_crs(path: Path, crs: str | None) -> str | None:
    """The coordinate system that a GeoJSON file names, when it is not that of the maps."""
    from ..status import _epsg

    if path.suffix.lower() not in (".geojson", ".json"):
        return None
    member = json.loads(path.read_text(encoding="utf-8")).get("crs")
    name = ((member or {}).get("properties") or {}).get("name") if member else None
    return str(name) if name and _epsg(name) != _epsg(crs) else None


def _near(points: list, path: Path, lat: Lattice) -> list:
    x0, x1, y0, y1 = lat.extent()
    pad = max(x1 - x0, y1 - y0)
    if not any(x0 - pad <= x <= x1 + pad and y0 - pad <= y <= y1 + pad for x, y, _ in points):
        raise StepError(
            f"{path.name}: no station lies on or near the elevation map. The stations are "
            "probably in another coordinate system"
        )
    return points


COMMON_STEPS = (
    Step(
        "inputs",
        "Input maps",
        "Looks at your own maps: elevation, land use and soil. Every other map is made from "
        "these.",
        _inputs,
        options=(
            Option("project.crs", "Coordinate system", "text", required=True,
                   help="EPSG code of the maps, in metres, such as EPSG:32631"),
            Option("inputs.elevation", "Elevation map", "file", required=True, unit="m"),
            Option("inputs.landuse", "Land-use map", "file"),
            Option("translate.landuse", "Numbers in the land-use map", "choice",
                   choices=("corine", "corine-raster", "nlcd", "worldcover"),
                   help="Leave empty when they are the 17 IGBP classes of WetSpa"),
            Option("inputs.soil", "Soil map", "file",
                   help="The 12 USDA texture classes of WetSpa"),
        ),
        group=FILES,
    ),
    Step(
        "fill",
        "Fill sinks",
        "Raises every pit in the elevation map to the level where it spills, so that all water "
        "reaches the edge.",
        _fill,
        needs=("inputs",),
        reads=("inputs.elevation",),
        group=TERRAIN,
    ),
    Step(
        "flowdir",
        "Flow direction",
        "Water leaves each cell to its steepest lower neighbour (D8, in ArcInfo codes 1 to 128).",
        _flow_direction,
        needs=("fill",),
        group=TERRAIN,
    ),
    Step(
        "flowacc",
        "Flow accumulation",
        "Counts the cells whose water passes through each cell. Rivers have high numbers.",
        _flow_accumulation,
        needs=("flowdir",),
        group=TERRAIN,
    ),
    Step(
        "outlet",
        "Outlet and catchment",
        "Everything that drains to the outlet is the catchment. The outlet moves to the largest "
        "flow accumulation near your point.",
        _outlet,
        needs=("flowacc",),
        options=(
            Option("terrain.outlet", "Outlet", "point", unit="m",
                   help="Click on the river in the map of the flow accumulation"),
            Option("terrain.outlet_snap", "Search distance", "whole", 5, "cells", min=0, max=500),
        ),
        group=TERRAIN,
    ),
    Step(
        "streams",
        "Stream network",
        "A cell is a stream when enough cells drain into it. A smaller threshold gives more "
        "streams.",
        _streams,
        needs=("outlet",),
        options=(
            Option("terrain.stream_threshold", "Threshold", "number", 100.0, "cells", min=1),
        ),
        group=TERRAIN,
    ),
    Step(
        "subcatchments",
        "Subcatchments",
        "Splits the streams into links between junctions, and gives each link the area that "
        "drains to it.",
        _subcatchments,
        needs=("streams",),
        options=(
            Option("terrain.subcatchment_threshold", "Threshold", "number", unit="cells", min=1,
                   help="Empty: the threshold of the stream network"),
            Option("terrain.gauges", "Gauges inside the catchment", "file",
                   help="Points where a link must end"),
        ),
        group=TERRAIN,
    ),
    Step(
        "slope",
        "Slope",
        "The slope of the land, and along the streams the slope of the river bed.",
        _slope,
        needs=("streams",),
        options=(
            Option("terrain.min_slope", "Smallest slope", "number", 0.01, "%", min=0, max=100),
        ),
        group=TERRAIN,
    ),
    Step(
        "thiessen",
        "Thiessen polygons",
        "Each cell gets the number of its nearest station, for rainfall (p), evapotranspiration "
        "(e) and temperature (t).",
        _thiessen,
        needs=("outlet",),
        options=(
            Option("inputs.stations.p", "Rainfall stations", "file"),
            Option("inputs.stations.e", "Evapotranspiration stations", "file"),
            Option("inputs.stations.t", "Temperature stations", "file"),
        ),
        group=SERIES,
    ),
)  # fmt: skip


# --- Running steps and telling how far a project is ------------------------------------


class Project:
    def __init__(self, path: str | Path) -> None:
        self.toml = project_file.toml_path(path)
        self.root = self.toml.parent.resolve()
        try:
            self.raw = project_file.read_project(self.toml)
        except FileNotFoundError:
            raise StepError(f"there is no {self.toml.name} in this folder") from None
        self.config = ProjectConfig.from_dict(self.raw, self.root)
        self.folder = self.config.output_dir / STATE_FOLDER
        recipe = get_recipe(self.config.model)
        from .basin_steps import BASIN_STEPS

        steps = (*COMMON_STEPS, *BASIN_STEPS, *recipe.steps())
        self.recipe = recipe
        self.steps: dict[str, Step] = {s.name: s for s in steps}
        self.map_info = {**TERRAIN_MAPS, **recipe.map_info()}
        self.shown_tables: list[dict[str, Any]] = []
        #: What :mod:`.landcover` tells the website besides maps and tables.
        self.landcover: dict[str, Any] | None = None
        #: The same of :mod:`.climate`.
        self.climate: dict[str, Any] | None = None

    def step(self, name: str) -> Step:
        try:
            return self.steps[name]
        except KeyError:
            raise StepError(f"unknown step {name!r}; known: {', '.join(self.steps)}") from None

    # What was done

    @cached_property
    def done(self) -> dict[str, dict]:
        try:
            data = json.loads((self.folder / "steps.json").read_text(encoding="utf-8"))
            return data["steps"] if data["schema"] == SCHEMA else {}
        except (OSError, ValueError, KeyError, TypeError):
            return {}

    def _save_done(self) -> None:
        self.folder.mkdir(parents=True, exist_ok=True)
        new = self.folder / "steps.new.json"
        new.write_text(json.dumps({"schema": SCHEMA, "steps": self.done}, indent=1) + "\n")
        new.replace(self.folder / "steps.json")

    def values(self, step: Step) -> dict[str, Any]:
        out = {}
        for o in step.options:
            value = project_file.get(self.raw, o.key)
            out[o.key] = o.default if value is None else plain(value)
        return out

    def _settings_of(self, step: Step) -> dict[str, Any]:
        return self.values(step) | {k: plain(project_file.get(self.raw, k)) for k in step.uses}

    def _inputs_of(self, step: Step) -> dict[str, list[int] | None]:
        """Size and time of each file the step reads: a changed file makes it outdated."""
        keys = [o.key for o in step.options if o.type == "file"] + list(step.reads)
        out = {}
        for key in keys:
            value = project_file.get(self.raw, key)
            if value is None:
                continue
            path = self.root / Path(str(value)).expanduser()
            out[key] = _stamp(path)
        return out

    def status(self, name: str) -> tuple[str, str]:
        """``todo``, ``waiting`` (for an earlier step), ``done`` or ``outdated``, and why."""
        step, was = self.step(name), self.done.get(name)
        # The steps after Input maps look at the files themselves, so that step only has to be
        # done once: another soil map must not make the flow directions outdated.
        waits = [n for n in step.needs if n != "inputs" and self.status(n)[0] != "done"]
        if "inputs" in step.needs and "inputs" not in self.done:
            waits.append("inputs")
        if waits:
            titles = ", ".join(self.steps[n].title for n in waits)
            return "waiting", f"First: {titles}"
        if was is None:
            return "todo", ""
        if any(was["after"].get(n) != self.done[n]["id"] for n in was["after"]):
            return "outdated", "An earlier step was run again"
        if was["options"] != self._settings_of(step):
            return "outdated", "The options changed"
        if was["inputs"] != self._inputs_of(step):
            return "outdated", "An input file changed"
        if any(not (self.root / f).exists() for f in was["files"]):
            return "outdated", "A file of this step is gone"
        return "done", ""

    def describe(self) -> dict[str, Any]:
        """The whole project for the website. No values of maps, and no full paths."""
        steps = []
        for name, step in self.steps.items():
            status, why = self.status(name)
            was, values = self.done.get(name), self.values(step)
            steps.append(
                {
                    "name": name,
                    "title": step.title,
                    "about": step.about,
                    "group": step.group,
                    "optional": step.optional,
                    "needs": list(step.needs),
                    "status": status,
                    "why": why,
                    "options": [
                        {
                            **{k: getattr(o, k) for k in (
                                "key", "label", "type", "default", "unit", "help", "min", "max",
                                "required",
                            )},
                            "choices": list(o.choices),
                            # The page asks for a day; maps.toml can hold its time as well.
                            "value": values[o.key][:10]
                            if o.type == "date" and isinstance(values[o.key], str)
                            else values[o.key],
                        }
                        for o in step.options
                    ],
                    "done": was and {
                        **{k: was[k] for k in ("at", "seconds", "maps", "files", "facts",
                                               "notes", "info")},
                        "tables": was.get("tables", {}),  # not there in older projects
                    },
                }
            )  # fmt: skip
        return {
            "name": self.config.name,
            "description": self.config.description,
            "model": self.config.model,
            "crs": self.config.crs,
            "steps": steps,
            "files": (files := self.input_files()),
            "series": self.series_days(files),
        }

    def series_days(self, files: list[str]) -> dict[str, list[str]]:
        """The first and last day of each file or folder with measured series.

        Long files take seconds to read, so the answer is kept until the file changes.
        """
        # A file that the project uses already is read with its settings.
        used: dict[str, dict[str, Any]] = {}
        forcing = self.raw.get("forcing", {})
        forcing = forcing if isinstance(forcing, dict) else {}
        gauges, outlets = forcing.get("discharge"), set()
        for section in forcing.values():
            for table in section if isinstance(section, list) else [section]:
                if isinstance(table, dict) and isinstance(table.get("series"), str):
                    settings = {k: table[k] for k in SERIES_SETTINGS if k in table}
                    if section is not gauges:
                        used.setdefault(table["series"], settings)
                    elif table["series"] not in outlets:  # the first gauge is the outlet
                        outlets.add(table["series"])
                        # One file can hold many gauges, and only this one counts.
                        if table.get("station") is not None:
                            settings["station"] = str(table["station"])
                        used[table["series"]] = settings
        kept_in = self.folder / "series.json"
        try:
            before = json.loads(kept_in.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            before = {}
        if not isinstance(before, dict):
            before = {}
        now: dict[str, Any] = {}
        for name in dict.fromkeys([*(f for f in files if days.is_table(f)), *used]):
            path, settings = self.root / Path(name).expanduser(), used.get(name, {})
            inside = sorted(path.iterdir()) if path.is_dir() else []
            key = json.loads(
                json.dumps([[_stamp(path), *map(_stamp, inside)], settings], default=str)
            )
            old = before.get(name)
            if isinstance(old, dict) and old.get("key") == key:
                now[name] = old
            else:
                now[name] = {"key": key, "days": days.covered_days(path, **settings)}
        if now != before:
            try:
                self.folder.mkdir(parents=True, exist_ok=True)
                new = kept_in.with_name("series.new.json")
                new.write_text(json.dumps(now), encoding="utf-8")
                new.replace(kept_in)
            except OSError:
                pass  # it is only read again the next time
        return {name: list(each["days"]) for name, each in now.items() if each["days"]}

    def input_files(self) -> list[str]:
        """Files in the project that can be chosen as an input."""
        own = {self.config.output_dir.resolve(), (self.root / "run").resolve(),
               (self.root / "forcing").resolve(), (self.root / DATA_FOLDER).resolve(),
               (self.root / LANDCOVER_FOLDER).resolve(),
               (self.root / CLIMATE_FOLDER).resolve()}  # fmt: skip
        return list_files(self.root, own)

    # Doing something

    def choose(self, step: Step, choices: dict[str, Any]) -> None:
        """Check and store choices of a step, beside maps.toml."""
        known = {o.key: o for o in step.options}
        unknown = set(choices) - set(known)
        if unknown:
            raise StepError(f"{step.title} has no option {', '.join(sorted(unknown))}")
        if not choices:
            return
        stored = project_file.read_choices(self.toml)
        for key, value in choices.items():
            value = known[key].check(value, self.root)
            if value is None:
                stored.pop(key, None)
            else:
                stored[key] = value
        before = project_file.read_choices(self.toml)
        project_file.write_choices(self.toml, stored)
        try:
            self.__init__(self.toml)  # the settings as a whole must still be right
        except ValueError:
            project_file.write_choices(self.toml, before)
            raise

    def run(self, name: str, choices: dict[str, Any] | None = None) -> list[dict[str, Any]]:
        """Carry out one step and return the previews of its maps. ``shown_tables`` gets its
        tables."""
        step = self.step(name)
        self.choose(step, choices or {})
        step = self.step(name)
        status, why = self.status(name)
        if status == "waiting":
            raise StepError(f"{step.title} cannot run yet. {why}")
        for o in step.options:
            if o.required and self.values(step)[o.key] is None:
                raise StepError(f"{o.label}: choose a value first")
        used, inputs = self._settings_of(step), self._inputs_of(step)
        missing = [key for key, stamp in inputs.items() if stamp is None]
        if missing:
            files = ", ".join(str(project_file.get(self.raw, key)) for key in missing)
            raise StepError(f"there is no file {files} in the project")
        started = time.monotonic()
        # Until it is finished, its old result does not count: the files are half replaced.
        if self.done.pop(name, None) is not None:
            self._save_done()
        made = step.run(Work(self))
        files, stats = [], {}
        for map_name, grid in made.maps.items():
            path = self.path_of(map_name)
            write_ascii(path, grid)
            files.append(_relative(path, self.root))
        tables = {}
        for table_name, table in made.tables.items():
            path = self.config.output_dir / f"{table_name}.csv"
            table.write(path)
            files.append(_relative(path, self.root))
            data = table.as_json(table_name, files[-1])
            self.folder.mkdir(parents=True, exist_ok=True)
            self._table_file(table_name).write_text(json.dumps(data), encoding="utf-8")
            tables[table_name] = {"title": table.title, "file": files[-1]}
            self.shown_tables.append(data)
        everything = {**made.shown, **made.maps}
        for map_name in everything:
            stats[map_name] = self.describe_map(map_name, map_name in made.maps)
        self.done[name] = {
            "id": uuid.uuid4().hex,
            "at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "seconds": round(time.monotonic() - started, 1),
            "options": used,
            "inputs": inputs,
            "after": {n: self.done[n]["id"] for n in step.needs if n != "inputs"},
            "maps": stats,
            "tables": tables,
            "files": files + made.files,
            "facts": [list(f) for f in made.facts],
            "notes": made.notes,
            "info": made.info,
        }
        self._save_done()
        return [self.preview(n, g) for n, g in everything.items()]

    def _table_file(self, name: str) -> Path:
        return self.folder / f"table_{name}.json"

    def path_of(self, map_name: str) -> Path:
        folder = self.config.output_dir
        return (folder / "intermediate" if map_name in INTERMEDIATE else folder) / (
            f"{map_name}.asc"
        )

    def describe_map(self, name: str, written: bool = True) -> dict[str, Any]:
        info = self.map_info.get(name, MapInfo(name))
        return {
            "title": info.title,
            "unit": info.unit,
            "log": info.log,
            "file": _relative(self.path_of(name), self.root) if written else None,
        }

    def preview(self, name: str, grid: Grid) -> dict[str, Any]:
        info = self.map_info.get(name, MapInfo(name))
        about = {"title": info.title, "unit": info.unit, "log": info.log}
        return {**preview(name, grid, info.kind, info.lines), **about}

    def look(self, names: list[str]) -> list[dict[str, Any]]:
        """Previews of maps that earlier steps wrote. A name can also be one of a table, which
        goes to ``shown_tables``."""
        written = {n for was in self.done.values() for n, m in was["maps"].items() if m["file"]}
        tables = {n for was in self.done.values() for n in was.get("tables", {})}
        out = []
        for name in names:
            if name in tables:
                try:
                    self.shown_tables.append(json.loads(self._table_file(name).read_text()))
                except (OSError, ValueError):
                    raise StepError(f"the table {name} is gone; run its step again") from None
                continue
            if name not in written:
                raise StepError(f"there is no map {name!r} yet")
            kind = self.map_info.get(name, MapInfo(name)).kind
            grid = read_ascii(self.path_of(name), "float" if kind == "values" else "int")
            out.append(self.preview(name, grid))
        return out


def answer(project: Project, step: str, previews: list[dict[str, Any]]) -> dict[str, Any]:
    """The results file of one step, which the website reads."""
    result = {
        "format": FORMAT,
        "schema": SCHEMA,
        "step": step,
        "project": project.describe(),
        "previews": previews,
        "tables": project.shown_tables,
    }
    if project.landcover is not None:
        result["landcover"] = project.landcover
    if project.climate is not None:
        result["climate"] = project.climate
    return result


def list_files(root: Path, leave_out: set[Path] = frozenset()) -> list[str]:
    """Data files below ``root``, three folders deep. Links are not followed."""
    found: list[str] = []

    def look(folder: Path, depth: int) -> None:
        try:
            entries = sorted(folder.iterdir(), key=lambda p: (p.is_dir(), p.name.lower()))
        except OSError:
            return
        for path in entries:
            if len(found) >= MAX_FILES:
                return
            if path.name.startswith(".") or path.is_symlink():
                continue
            if path.is_dir():
                if depth < 3 and path.resolve() not in leave_out:
                    look(path, depth + 1)
            elif path.name != project_file.CHOICES_NAME and (
                path.suffix.lower() in INPUT_SUFFIXES or days.is_table(path.name)
            ):
                found.append(path.relative_to(root).as_posix())

    look(root, 0)
    return found


def new_project(folder: str | Path, choices: dict[str, Any]) -> Project:
    """Write a first ``maps.toml`` in a folder that holds the input maps."""
    folder = Path(folder)
    toml = folder / project_file.CONFIG_NAME
    if not folder.is_dir():
        raise StepError("there is no such folder")
    if toml.exists():
        raise StepError(f"this folder already has a {toml.name}")
    options = {o.key: o for o in (*NEW_OPTIONS, *COMMON_STEPS[0].options)}
    unknown = set(choices) - set(options)
    if unknown:
        raise StepError(f"unknown option {', '.join(sorted(unknown))}")
    values = {k: options[k].check(v, folder) for k, v in choices.items()}
    values = {k: v for k, v in values.items() if v is not None}
    values.setdefault("project.name", folder.resolve().name)
    for option in NEW_OPTIONS:
        if option.default is not None:
            values.setdefault(option.key, option.default)
    for key, option in options.items():
        if option.required and key not in values:
            raise StepError(f"{option.label}: choose a value first")
    if not re.fullmatch(r"(EPSG:)?\d{4,6}", values["project.crs"], re.IGNORECASE):
        raise StepError("Coordinate system: give an EPSG code such as EPSG:32631")
    lines = ["# Written by RFFM. Your own changes here are kept."]
    for section in ("project", "inputs", "translate"):
        rows = [(k.split(".")[1], v) for k, v in values.items() if k.startswith(f"{section}.")]
        if rows:
            lines += ["", f"[{section}]"]
            # JSON writes texts and whole numbers as TOML does.
            lines += [f"{k} = {json.dumps(v, ensure_ascii=False)}" for k, v in rows]
    with open(toml, "x", encoding="utf-8") as file:  # never over a file that came meanwhile
        file.write("\n".join(lines) + "\n")
    try:
        return Project(toml)
    except ValueError:
        toml.unlink()
        raise


NEW_OPTIONS = (
    Option("project.name", "Name", "text"),
    Option("project.description", "Description", "text"),
    Option("project.model", "Model", "choice", "wetspa", choices=("wetspa",)),
    Option("project.dt_hours", "Time step of the model", "whole", 24, "hours", min=1, max=24),
)


def list_projects(workspace: str | Path) -> dict[str, Any]:
    """The map projects in a workspace folder, and folders that could become one."""
    root = Path(workspace).resolve()
    projects, folders = [], []

    def look(folder: Path, depth: int) -> None:
        toml = folder / project_file.CONFIG_NAME
        relative = folder.relative_to(root).as_posix()
        # A finished model has its settings file beside its grids. It is no input.
        if (folder / "wetspa.json").exists() or (folder / "config.json").exists():
            return
        if toml.is_file() and not toml.is_symlink():
            entry: dict[str, Any] = {"path": toml.relative_to(root).as_posix(), "title": None,
                                     "problem": None, "done": 0, "steps": 0}  # fmt: skip
            try:
                project = Project(toml)
                states = [project.status(n)[0] for n in project.steps]
                entry.update(title=project.config.name, model=project.config.model,
                             done=states.count("done"), steps=len(states))  # fmt: skip
            except (ValueError, OSError) as problem:
                entry["problem"] = str(problem).replace(str(root), "")[:500]
            projects.append(entry)
            return
        if depth and any(f.lower().endswith((".asc", ".tif", ".tiff")) for f in own(folder)):
            folders.append({"path": relative, "files": list_files(folder)[:MAX_FILES]})
            return
        if depth < 3:
            for path in children(folder):
                look(path, depth + 1)

    def children(folder: Path) -> list[Path]:
        try:
            folders = [p for p in folder.iterdir() if p.is_dir() and not p.is_symlink()]
            return sorted(p for p in folders if not p.name.startswith("."))
        except OSError:
            return []

    def own(folder: Path) -> list[str]:
        """Data files in the folder itself, or in a folder ``data`` in it."""
        places = [folder, folder / "data"]
        return [p.name for place in places if place.is_dir() for p in place.iterdir()]

    look(root, 0)
    return {"projects": projects[:200], "folders": folders[:50]}


def plain(value: Any) -> Any:
    """A TOML value as JSON has it: dates become text."""
    if isinstance(value, datetime | date):
        return value.isoformat()
    if isinstance(value, list | tuple):
        return [plain(v) for v in value]
    return value


def _stamp(path: Path) -> list[int] | None:
    try:
        stat = path.stat()
    except OSError:
        return None
    return [stat.st_size, stat.st_mtime_ns]


def _relative(path: Path, root: Path) -> str:
    try:
        return path.resolve().relative_to(root).as_posix()
    except ValueError:
        return path.name
