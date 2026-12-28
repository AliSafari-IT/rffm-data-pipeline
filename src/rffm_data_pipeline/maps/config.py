"""Project configuration for the map-preparation stage (``maps.toml``).

A project folder holds the base maps, station layers and a TOML file::

    [project]
    name = "demo"
    description = "..."         # optional
    model = "wetspa"            # recipe; "none" for the terrain maps only
    crs = "EPSG:32631"          # EPSG code of the model grid (rffm-maps status requires it)
    vertical_datum = "EGM2008"  # optional note, copied to status.json; not used to compute
    dt_hours = 24               # model time step; [forcing] dt_hours defaults to it
    strict = false              # true: fail on a map off the elevation grid, never resample

    [inputs]
    elevation = "data/elevation.asc"
    landuse = "data/landuse.asc"
    soil = "data/soil.asc"

    flowdir = "data/flowdir.asc"      # optional, checked only (rffm-maps check-grids)
    subbasins = "data/subbasins.shp"  # optional, raster or polygons, checked only

    [inputs.stations]           # one Thiessen grid per entry: thiessen_<key>.asc
    p = "stations/precip.geojson"
    e = "stations/pet.geojson"

    [translate]                 # optional: other class numbers than the model's
    landuse = "corine"          # a ready table (.translate.READY)
    soil = "tables/soil.csv"    # or an own table: from, to, name

    [terrain]
    stream_threshold = 100      # cells
    subcatchment_threshold = 5000

    [wetspa]
    radius_frequency = "T2"

Paths are relative to the TOML file. Every key not given takes the default below.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

from .project_file import read_project
from .translate import Translation, load_translation


class ConfigError(ValueError):
    """The project configuration is invalid."""


@dataclass
class DrainageLayer:
    """A vector layer whose cells are lowered before filling (WetSpa manual 4.3.7)."""

    path: Path
    lower: float  # metres


@dataclass
class TerrainOptions:
    fill: str = "wangliu"  # "wangliu" (native:fillsinkswangliu) or "grass" (r.fill.dir)
    # "arcinfo": ArcInfo's D8 rules (ties, flats) on the filled DEM; "qgis": the
    # directions the fill algorithm itself returns.
    direction: str = "arcinfo"
    stream_threshold: float = 100.0  # cells draining into a cell to start a stream
    subcatchment_threshold: float | None = None  # cells; default: stream_threshold
    min_slope: float = 0.01  # percent; lower slopes are raised to it (0 disables)
    outlet: tuple[float, float] | None = None  # map coordinates; None keeps the whole DEM
    outlet_snap: int = 5  # cells searched around the outlet for the largest accumulation
    gauges: Path | None = None  # points that end a stream link (pour points)
    station_id_field: str | None = "NR1"  # Thiessen value; falls back to 1..N
    drainage: list[DrainageLayer] = field(default_factory=list)

    @property
    def link_threshold(self) -> float:
        if self.subcatchment_threshold is None:
            return self.stream_threshold
        return self.subcatchment_threshold


@dataclass
class ProjectConfig:
    root: Path
    name: str
    model: str
    crs: str | None
    elevation: Path
    landuse: Path | None
    soil: Path | None
    stations: dict[str, Path]
    terrain: TerrainOptions
    model_options: dict[str, Any]
    output_dir: Path
    strict: bool = False
    # User layers compared with the derived ones by ``check-grids``; never used to derive.
    flowdir: Path | None = None
    subbasins: Path | None = None
    subbasin_id_field: str | None = None
    description: str | None = None
    dt_hours: int | None = None
    # Map ("landuse", "soil") -> name or path of its translation table.
    translate: dict[str, str] = field(default_factory=dict)

    def translations(self) -> dict[str, Translation]:
        """The translation tables of the project, by map."""
        return {key: load_translation(name, self.root) for key, name in self.translate.items()}

    def recipe_options(self) -> tuple[dict[str, Any], list[Path]]:
        """The model options with an absolute ``tables`` folder, and the project's own
        table folders."""
        options = dict(self.model_options)
        if options.get("tables"):
            options["tables"] = str(self.root / Path(options["tables"]).expanduser())
        return options, [self.root / "tables"]

    @classmethod
    def load(cls, path: str | Path, output_dir: str | Path | None = None) -> ProjectConfig:
        path = Path(path)
        if path.is_dir():
            path = path / "maps.toml"
        try:
            raw = read_project(path)
        except FileNotFoundError:
            raise ConfigError(f"no configuration file {path}") from None
        except tomllib.TOMLDecodeError as exc:
            raise ConfigError(f"{path}: {exc}") from None
        return cls.from_dict(raw, path.parent, output_dir)

    @classmethod
    def from_dict(
        cls, raw: dict[str, Any], root: Path, output_dir: str | Path | None = None
    ) -> ProjectConfig:
        root = Path(root).resolve()
        project = raw.get("project", {})
        inputs = raw.get("inputs", {})
        model = str(project.get("model", "wetspa")).lower()

        def rel(value: Any) -> Path:
            p = Path(str(value)).expanduser()
            return p if p.is_absolute() else root / p

        def opt(key: str) -> Path | None:
            return rel(inputs[key]) if inputs.get(key) else None

        if "elevation" not in inputs:
            raise ConfigError("[inputs] needs 'elevation'")
        stations = {str(k).lower(): rel(v) for k, v in inputs.get("stations", {}).items()}
        terrain = _terrain_options(raw.get("terrain", {}), rel)
        out = output_dir or project.get("output_dir", "maps")
        return cls(
            root=root,
            name=str(project.get("name", root.name)),
            model=model,
            crs=project.get("crs"),
            elevation=rel(inputs["elevation"]),
            landuse=opt("landuse"),
            soil=opt("soil"),
            stations=stations,
            terrain=terrain,
            model_options=dict(raw.get(model, {})),
            output_dir=rel(out),
            strict=_bool(project.get("strict", False), "project.strict"),
            flowdir=opt("flowdir"),
            subbasins=opt("subbasins"),
            subbasin_id_field=inputs.get("subbasin_id_field"),
            description=project.get("description"),
            dt_hours=dt_hours(project.get("dt_hours"), "project.dt_hours"),
            translate=translate_section(raw),
        )


def dt_hours(value: Any, key: str) -> int | None:
    """A model time step in whole hours (>= 1), or None when not given."""
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ConfigError(f"{key} must be a whole number of hours >= 1")
    return value


def translate_section(raw: dict[str, Any]) -> dict[str, str]:
    """``[translate]``: the table per map, as written."""
    section = raw.get("translate", {})
    if not isinstance(section, dict):
        raise ConfigError("[translate] must be a section with landuse and/or soil")
    unknown = set(section) - {"landuse", "soil"}
    if unknown:
        raise ConfigError(f"[translate] unknown keys: {', '.join(sorted(unknown))}")
    for key, value in section.items():
        if not isinstance(value, str) or not value.strip():
            raise ConfigError(f"[translate] {key} must be the name or the path of a table")
    return dict(section)


def _bool(value: Any, key: str) -> bool:
    if not isinstance(value, bool):
        raise ConfigError(f"{key} must be true or false")
    return value


def _terrain_options(raw: dict[str, Any], rel) -> TerrainOptions:
    known = {f.name for f in fields(TerrainOptions)}
    unknown = set(raw) - known
    if unknown:
        raise ConfigError(f"[terrain] unknown keys: {', '.join(sorted(unknown))}")
    opts = TerrainOptions()
    for key, value in raw.items():
        if key == "drainage":
            layers = []
            for item in value:
                if "path" not in item or "lower" not in item:
                    raise ConfigError("[[terrain.drainage]] needs 'path' and 'lower' (m)")
                layers.append(DrainageLayer(rel(item["path"]), float(item["lower"])))
            opts.drainage = layers
        elif key == "outlet":
            if len(value) != 2:
                raise ConfigError("terrain.outlet must be [x, y]")
            opts.outlet = (float(value[0]), float(value[1]))
        elif key == "gauges":
            opts.gauges = rel(value)
        elif key == "fill":
            if value not in ("wangliu", "grass"):
                raise ConfigError("terrain.fill must be 'wangliu' or 'grass'")
            opts.fill = value
        elif key == "direction":
            if value not in ("arcinfo", "qgis"):
                raise ConfigError("terrain.direction must be 'arcinfo' or 'qgis'")
            opts.direction = value
        else:
            setattr(opts, key, value)
    if opts.stream_threshold <= 0:
        raise ConfigError("terrain.stream_threshold must be > 0")
    return opts
