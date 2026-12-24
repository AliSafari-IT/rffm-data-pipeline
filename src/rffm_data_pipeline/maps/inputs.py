"""Checks on the values of a project's input maps, before anything is derived from them.

:mod:`.check` compares the maps with the elevation grid (size, place, holes). This module
asks whether they can mean what the tools take them for:

- the **elevation map** holds real elevations in metres, not a picture of the relief;
- the **coordinate system** is projected, in metres, so that slope and area are right;
- every **land-use and soil number** is in the lookup tables of the model recipe.

``rffm-maps status`` reports all findings; ``rffm-maps prepare`` stops on the errors.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .check import _catchment_mask, _same_crs, read_layer_header
from .config import ProjectConfig
from .grid import Grid, Lattice, read_ascii
from .recipes import get_recipe
from .translate import translate_maps

#: Spellings of the metre as a raster's unit.
METRES = {"m", "metre", "metres", "meter", "meters"}
#: Coordinates and cell sizes below these look like degrees.
DEGREE_LIMIT = 360.0
DEGREE_CELL = 0.1


class InputMapError(ValueError):
    """An input map cannot be used; the message says why."""


@dataclass
class Finding:
    level: str  # "error" or "warning"
    section: str  # "project" or "grids", as in status.json
    message: str


@dataclass
class ElevationInfo:
    """What the elevation map holds; ``None`` where its file format does not say."""

    min: float | None = None
    max: float | None = None
    unit: str | None = None
    bands: int | None = None
    data_type: str | None = None


@dataclass
class InputCheck:
    elevation: ElevationInfo | None = None
    georeferenced: bool = True
    findings: list[Finding] = field(default_factory=list)

    def add(self, level: str, section: str, message: str) -> None:
        self.findings.append(Finding(level, section, message))

    @property
    def errors(self) -> list[str]:
        return [f.message for f in self.findings if f.level == "error"]


def _load(path: Path) -> Grid:
    if path.suffix.lower() == ".asc":
        return read_ascii(path)
    from .gdalio import read_any

    return read_any(path)


def check_inputs(cfg: ProjectConfig) -> InputCheck:
    """The elevation map and the coordinate system of a project.

    A map that is missing or unreadable gives no finding here: ``check_grids`` reports it.
    """
    out = InputCheck()
    crs = crs_text(cfg.crs)
    head, lat, wkt = read_layer_header("elevation", cfg.elevation)
    if lat is not None:
        _check_elevation(cfg.elevation, wkt, out)
    unit = crs_unit(crs)
    if unit:
        out.add("error", "project", _unit_message(crs, unit))
    own = crs_unit(wkt)
    if own and not (unit and _same_crs(head.crs, crs, wkt, None)):
        out.add("error", "grids", _unit_message(f"elevation: {head.crs}", own))
    if lat is not None and out.georeferenced and not unit and not own and _like_degrees(lat):
        x0, x1, y0, y1 = lat.extent()
        out.add(
            "warning",
            "grids",
            f"elevation: the coordinates (x {x0:g} to {x1:g}, y {y0:g} to {y1:g}) and the cell "
            f"size {lat.cellsize:g} look like degrees. The model needs metres",
        )
    return out


def _check_elevation(path: Path, wkt: str | None, out: InputCheck) -> None:
    info = out.elevation = ElevationInfo()
    if path.suffix.lower() != ".asc":
        from .gdalio import band_info

        band = band_info(path)
        info.bands, info.data_type = band["bands"], band["data_type"]
        info.unit = band["unit"]
        out.georeferenced = band["georeferenced"]
    info.unit = info.unit or vertical_unit(wkt)
    if not out.georeferenced:
        out.add(
            "error",
            "grids",
            "elevation: the file has no georeference (no position and cell size). A picture "
            "of the relief cannot be used; the model needs an elevation map (DEM)",
        )
    if info.bands is not None and info.bands > 1:
        out.add(
            "error",
            "grids",
            f"elevation: the file has {info.bands} bands, like a colour picture. An elevation "
            "map (DEM) has one band with elevations in metres",
        )
        return  # its values are no elevations: no lowest and highest
    if info.unit and info.unit.strip().lower() not in METRES:
        out.add(
            "error",
            "grids",
            f"elevation: the file says that its unit is {info.unit!r}. The model needs metres; "
            "convert the elevations first, for example with 'rffm-maps elevation'",
        )
    if info.data_type in ("Byte", "Int8"):
        out.add(
            "warning",
            "grids",
            "elevation: the file holds 8-bit whole numbers (0 to 255); this looks like a "
            "picture, not elevations in metres",
        )
    grid = _load(path)
    values = grid.data[grid.valid]
    if values.size == 0:
        out.add("error", "grids", "elevation: no cell has a value")
        return
    info.min, info.max = float(values.min()), float(values.max())
    if info.min == info.max:
        out.add("error", "grids", f"elevation: all cells have the same value ({info.min:g})")


def check_classes(cfg: ProjectConfig) -> list[Finding]:
    """Land-use and soil numbers that the tables of the project's model do not know, after
    the translation of the project (``[translate]``).

    Only cells inside the catchment count, and then an unknown number is an error. Before
    ``prepare`` the catchment is not known: the whole elevation map counts, as a warning.
    ``prepare`` itself checks its own catchment (the recipe's ``build``).
    """
    recipe = get_recipe(cfg.model)
    paths = {
        "landuse": cfg.landuse if recipe.needs_landuse else None,
        "soil": cfg.soil if recipe.needs_soil else None,
    }
    paths = {name: p for name, p in paths.items() if p is not None and p.exists()}
    if not paths or not cfg.elevation.exists():
        return []
    dem = _load(cfg.elevation)
    mask, source = _catchment_mask(dem, cfg.output_dir)
    level = "error" if source.startswith("prepared mask") else "warning"
    where = "" if level == "error" else " (counted in the whole elevation map)"
    classes: dict[str, np.ndarray | None] = {"landuse": None, "soil": None}
    for name, path in paths.items():
        grid = _load(path)
        if grid.lattice.same_as(dem.lattice):
            classes[name] = np.where(mask, grid.data, np.nan)
            continue
        try:  # on another grid: as prepare will resample it
            from .gdalio import warp_to

            data = warp_to(path, dem.lattice, crs_text(cfg.crs), "mode")
            classes[name] = np.where(mask, data, np.nan)
        except RuntimeError:  # no GDAL: the map as it is, which may reach beyond the basin
            classes[name] = grid.data
            level, where = "warning", " (counted in the whole map)"
    classes, messages = translate_maps(classes, cfg.translations())
    options, table_dirs = cfg.recipe_options()
    messages += recipe.unknown_classes(classes["landuse"], classes["soil"], options, table_dirs)
    return [Finding(level, "grids", message + where) for message in messages]


def crs_text(crs: object) -> str | None:
    """``[project] crs`` as text; a bare number is an EPSG code."""
    if crs is None or isinstance(crs, bool):
        return None
    return f"EPSG:{crs}" if isinstance(crs, int) else str(crs).strip() or None


def _srs(text: str | None):
    """The GDAL spatial reference of an EPSG code or WKT; None if unknown or without GDAL."""
    if not text:
        return None
    try:
        from osgeo import osr
    except ImportError:
        return None
    osr.UseExceptions()
    srs = osr.SpatialReference()
    try:
        srs.SetFromUserInput(text)
    except RuntimeError:
        return None
    return srs


def crs_unit(text: str | None) -> str | None:
    """The unit of a coordinate system that is not in metres, e.g. ``degrees``; else None."""
    srs = _srs(text)
    if srs is None:
        return None
    if srs.IsGeographic():
        return "degrees"
    if srs.IsProjected() and abs(srs.GetLinearUnits() - 1.0) > 1e-9:
        name = srs.GetLinearUnitsName() or "another unit"
        return f"feet ({name})" if re.search(r"foot|feet|\bft", name, re.IGNORECASE) else name
    return None


def vertical_unit(wkt: str | None) -> str | None:
    """The unit of the vertical part of a coordinate system, if it has one."""
    srs = _srs(wkt)
    if srs is None or not srs.IsVertical():
        return None
    return srs.GetAttrValue("VERT_CS|UNIT")


def _unit_message(name: str | None, unit: str) -> str:
    return (
        f"{name} has coordinates in {unit}. The model needs metres. Reproject the elevation "
        "map with 'rffm-maps elevation', for example to the UTM zone of your basin, and use its "
        "EPSG code as crs"
    )


def _like_degrees(lat: Lattice) -> bool:
    return lat.cellsize < DEGREE_CELL and max(abs(v) for v in lat.extent()) <= DEGREE_LIMIT
