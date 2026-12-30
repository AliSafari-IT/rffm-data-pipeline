"""The ``[forcing]`` section of a project's ``maps.toml``.

::

    [forcing]
    dt_hours = 24                   # model time step (default: [project] dt_hours)
    start = "2001-01-01"            # start of the first step
    end = "2001-12-31"              # start of the last step; a date: that whole day
    label = "start"                 # rows are dated by the start of their step, or "end"
    output_dir = "forcing"

    [forcing.qc]
    report = "qc-report.md"         # false: no Markdown report (forcing.json keeps the QC)
    enabled = true                  # false: no QC unless a table turns it on
    balance = true                  # water balance per gauge (forcing/balance.py)
    runoff_ratio = [0.05, 0.9]      # plausible yearly Q/P
    balance_min_coverage = 0.8      # share of steps with Q a checked year needs

    [forcing.precipitation]         # P.txt; also [forcing.pet] (PET.txt), [forcing.temperature]
    series = "series/precip.csv"
    layout = "long"                 # long | wide | files | wetspa
    # stations = "stations/precip.geojson"   default: [inputs.stations] p / e / t
    # timestamp = "auto"            raw values stamped at the "end" or "start" of their
    #                               interval; auto: start for dates, else end
    # interval_hours = 1            default: the most common spacing
    # fill = ["nearest"]            interpolate | nearest | zero, applied in order
    # time_shift_hours = 0          added to the raw times (time zones)
    # qc = { suspect = "remove" }   QC thresholds and actions (docs/forcing.md, QC)

    [forcing.pet]                   # or computed from air temperature:
    method = "hargreaves"           # hargreaves | oudin | hamon
    series = "series/temperature"   # temperatures (°C); hargreaves takes the daily range
    latitude = 50.8                 # degrees (or latitude_field in the station layer)

    [[forcing.discharge]]           # observed discharge, one table per gauge
    name = "outlet"                 # file Q.txt for the first gauge, Q_<name>.txt after
    series = "series/discharge.csv"
    layout = "wide"
    station = "Q1"                  # the gauge's series id
    # catchment = "maps/mask.asc"   its catchment grid (default for the first gauge)
    # catchment_ids = [3, 4]        cells with these values (e.g. of watershed.asc)
    # area_km2 = 128.0              or the area alone (wins over the grid's)

Paths are relative to the TOML file.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

from ..maps.config import ConfigError, dt_hours
from ..maps.project_file import read_project
from . import qc


@dataclass(frozen=True)
class Variable:
    file: str
    station_key: str  # [inputs.stations] key and thiessen_<key>.asc
    how: str
    fill: tuple[str, ...]
    decimals: int


VARIABLES = {
    "precipitation": Variable("P.txt", "p", "sum", ("nearest",), 3),
    "pet": Variable("PET.txt", "e", "sum", ("interpolate", "nearest"), 3),
    "temperature": Variable("T.txt", "t", "mean", ("interpolate", "nearest"), 2),
}
FILLS = ("interpolate", "nearest", "zero")
LAYOUTS = ("long", "wide", "files", "wetspa")


@dataclass
class SeriesOptions:
    """Where a variable's raw series are and how to read them."""

    series: Path
    layout: str = "long"
    # Raw value stamped at the "end" or the "start" of its interval; "auto": "start" for
    # daily (or longer) values at midnight, i.e. dates that name their day, else "end".
    timestamp: str = "auto"
    interval_hours: float | None = None
    scale: float = 1.0  # unit conversion, e.g. 0.1 for tenths of mm
    missing_values: list[float] = field(default_factory=list)
    time_column: str | None = None
    time_format: str | None = None
    station_column: str = "station"  # layout "long"
    value_column: str = "value"  # layout "long"
    min_coverage: float = 1.0  # share of raw values a "mean" step needs
    time_shift_hours: float = 0.0  # added to the raw times, e.g. -1 for UTC+1 to UTC
    qc: dict[str, Any] | None = None  # overrides of the QC defaults (forcing/qc.py)
    qc_options: Any = None  # the resolved QcOptions

    def reader_options(self) -> dict[str, Any]:
        opts: dict[str, Any] = {"missing_values": self.missing_values, "scale": self.scale}
        if self.layout != "wetspa":
            opts.update(time_column=self.time_column, time_format=self.time_format)
        if self.layout == "long":
            opts.update(station_column=self.station_column, value_column=self.value_column)
        return opts


@dataclass
class StationTable(SeriesOptions):
    """One station table (P, PET or T): a column per station of the station layer."""

    variable: str = "precipitation"
    stations: Path | None = None
    id_field: str = "ID"
    column_field: str = "NR1"
    fill: list[str] = field(default_factory=list)
    max_gap_steps: int = 3  # longest gap "interpolate" fills
    decimals: int = 3
    file: str = ""
    # PET computed from air temperature (°C) instead of read: method and its inputs.
    method: str | None = None  # hargreaves | oudin | hamon (see forcing/pet.py)
    tmin_series: Path | None = None  # daily minimum temperatures (hargreaves)
    tmax_series: Path | None = None  # daily maximum temperatures (hargreaves)
    latitude: float | None = None  # degrees, for every station
    latitude_field: str | None = None  # or per station, from the station layer
    factor: float = 1.0  # multiplies the computed PET
    # IDW grids of the table beside it ([forcing.<variable>.idw], see forcing/idw.py).
    idw: dict[str, Any] | None = None
    idw_options: Any = None  # the resolved IdwOptions

    @property
    def spec(self) -> Variable:
        return VARIABLES[self.variable]


@dataclass
class DischargeTable(SeriesOptions):
    """Observed discharge of one gauge (m³/s, step mean; -999 where missing)."""

    name: str = "outlet"
    station: str | None = None
    file: str = ""
    decimals: int = 3
    area_km2: float | None = None  # catchment area for the water balance
    catchment: Path | None = None  # catchment grid: valid non-zero cells, or catchment_ids
    catchment_ids: list[int] | None = None


@dataclass
class ForcingConfig:
    root: Path
    dt_hours: int
    start: str
    end: str
    label: str
    output_dir: Path
    tables: list[StationTable]
    discharge: list[DischargeTable]
    maps_dir: Path | None  # for checking the Thiessen grids
    qc_report: str | None = "qc-report.md"
    balance: bool = True
    runoff_ratio: tuple[float, float] = (0.05, 0.9)
    balance_min_coverage: float = 0.8

    @classmethod
    def load(cls, path: str | Path, output_dir: str | Path | None = None) -> ForcingConfig:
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
    ) -> ForcingConfig:
        root = Path(root).resolve()
        if "forcing" not in raw:
            raise ConfigError("no [forcing] section")
        f = dict(raw["forcing"])

        def rel(value: Any) -> Path:
            p = Path(str(value)).expanduser()
            return p if p.is_absolute() else root / p

        for key in ("start", "end"):
            if key not in f:
                raise ConfigError(f"[forcing] needs '{key}'")
        project_dt = dt_hours(raw.get("project", {}).get("dt_hours"), "project.dt_hours")
        dt = dt_hours(f.pop("dt_hours", None), "forcing.dt_hours")
        if dt is None:
            if project_dt is None:
                raise ConfigError("[forcing] needs 'dt_hours' (or set it in [project])")
            dt = project_dt
        elif project_dt is not None and dt != project_dt:
            raise ConfigError(
                f"forcing.dt_hours = {dt} differs from project.dt_hours = {project_dt}"
            )
        label = f.pop("label", "start")
        if label not in ("start", "end"):
            raise ConfigError("forcing.label must be 'start' or 'end'")
        out = rel(output_dir or f.pop("output_dir", "forcing"))
        f.pop("output_dir", None)
        start, end = str(f.pop("start")), str(f.pop("end"))
        layers = {
            str(k).lower(): rel(v) for k, v in raw.get("inputs", {}).get("stations", {}).items()
        }
        qc_section = dict(f.pop("qc", {}))
        qc_report = qc_section.pop("report", "qc-report.md")
        qc_enabled = qc_section.pop("enabled", True)
        balance = qc_section.pop("balance", True)
        ratio = qc_section.pop("runoff_ratio", [0.05, 0.9])
        min_cov = qc_section.pop("balance_min_coverage", 0.8)
        if not isinstance(balance, bool):
            raise ConfigError("forcing.qc.balance must be true or false")
        if (
            not isinstance(ratio, list | tuple)
            or len(ratio) != 2
            or not all(isinstance(v, int | float) and not isinstance(v, bool) for v in ratio)
            or not 0 <= ratio[0] < ratio[1]
        ):
            raise ConfigError("forcing.qc.runoff_ratio must be [low, high] with 0 <= low < high")
        if (
            isinstance(min_cov, bool)
            or not isinstance(min_cov, int | float)
            or not 0 < min_cov <= 1
        ):
            raise ConfigError("forcing.qc.balance_min_coverage must be in (0, 1]")
        if qc_section:
            raise ConfigError(f"[forcing.qc] unknown keys: {', '.join(sorted(qc_section))}")
        if qc_report is False:
            qc_report = None
        elif not isinstance(qc_report, str) or not qc_report:
            raise ConfigError("forcing.qc.report must be a file name or false")
        if not isinstance(qc_enabled, bool):
            raise ConfigError("forcing.qc.enabled must be true or false")

        def resolve_qc(table, variable: str, where: str) -> None:
            overrides = dict(table.qc or {})
            if not qc_enabled:
                overrides.setdefault("enabled", False)
            table.qc_options = qc.options(variable, overrides, where)

        tables = []
        for variable, spec in VARIABLES.items():
            if variable in f:
                section = dict(f.pop(variable))
                table = _build(StationTable, section, f"forcing.{variable}", rel)
                table.variable = variable
                if table.stations is None:
                    table.stations = layers.get(spec.station_key)
                table.fill = list(section.get("fill", spec.fill))
                table.decimals = int(section.get("decimals", spec.decimals))
                table.file = section.get("file", spec.file)
                for method in table.fill:
                    if method not in FILLS:
                        raise ConfigError(f"forcing.{variable}.fill: unknown {method!r}")
                # Computed PET is checked as the temperatures it is computed from.
                checked = "temperature" if table.method else variable
                resolve_qc(table, checked, f"forcing.{variable}")
                if table.idw is not None:
                    table.idw_options = _idw_options(table, f"forcing.{variable}.idw", rel)
                tables.append(table)
        discharge = []
        for i, section in enumerate(f.pop("discharge", [])):
            table = _build(DischargeTable, dict(section), "forcing.discharge", rel)
            if not table.file:
                table.file = "Q.txt" if i == 0 else f"Q_{table.name}.txt"
            resolve_qc(table, "discharge", "forcing.discharge")
            discharge.append(table)
        if f:
            raise ConfigError(f"[forcing] unknown keys: {', '.join(sorted(f))}")
        if not tables and not discharge:
            raise ConfigError("[forcing] defines no table")
        names = [t.file for t in tables] + [d.file for d in discharge]
        names += [t.idw_options.file for t in tables if t.idw_options is not None]
        if len(set(names)) != len(names):
            raise ConfigError(f"[forcing] writes the same file twice: {names}")
        project = raw.get("project", {})
        maps_dir = rel(project.get("output_dir", "maps")) if "project" in raw else None
        for t in tables:
            if t.idw_options is not None and t.idw_options.grid is None:
                if maps_dir is None:
                    raise ConfigError(
                        f"[forcing.{t.variable}.idw] needs 'grid' (no [project] for maps/mask.asc)"
                    )
                t.idw_options.grid = maps_dir / "mask.asc"
        return cls(
            root,
            dt,
            start,
            end,
            label,
            out,
            tables,
            discharge,
            maps_dir,
            qc_report,
            balance,
            (float(ratio[0]), float(ratio[1])),
            float(min_cov),
        )


def _idw_options(table: StationTable, where: str, rel):
    from .idw import IdwOptions

    raw = table.idw
    if not isinstance(raw, dict):
        raise ConfigError(f"[{where}] must be a table, e.g. idw = {{ power = 2 }}")
    raw = dict(raw)
    extra = set(raw) - {"power", "radius", "max_stations", "grid", "file"}
    if extra:
        raise ConfigError(f"[{where}] unknown keys: {', '.join(sorted(extra))}")
    opts = IdwOptions()
    power = raw.get("power", opts.power)
    if isinstance(power, bool) or not isinstance(power, int | float) or power <= 0:
        raise ConfigError(f"[{where}] power must be a number > 0")
    opts.power = float(power)
    if "radius" in raw:
        radius = raw["radius"]
        if isinstance(radius, bool) or not isinstance(radius, int | float) or radius <= 0:
            raise ConfigError(f"[{where}] radius must be a distance > 0 in map units")
        opts.radius = float(radius)
    if "max_stations" in raw:
        n = raw["max_stations"]
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            raise ConfigError(f"[{where}] max_stations must be a whole number >= 1")
        opts.max_stations = n
    if "grid" in raw:
        opts.grid = rel(raw["grid"])
    stem = Path(table.file).stem
    opts.file = str(raw.get("file", f"{stem}_idw.bsq"))
    if Path(opts.file).suffix.lower() == ".hdr" or not Path(opts.file).suffix:
        raise ConfigError(f"[{where}] file needs a data extension such as .bsq, not .hdr")
    return opts


def _build(cls, section: dict[str, Any], where: str, rel):
    computed_from_extremes = (
        section.get("method") and section.get("tmin_series") and section.get("tmax_series")
    )
    if "series" not in section and not computed_from_extremes:
        raise ConfigError(f"[{where}] needs 'series'")
    known = {f.name for f in fields(cls)} - {
        "variable",
        "fill",
        "file",
        "decimals",
        "qc_options",
        "idw_options",
    }
    extra = set(section) - known - {"fill", "file", "decimals"}
    if extra:
        raise ConfigError(f"[{where}] unknown keys: {', '.join(sorted(extra))}")
    kwargs = {k: v for k, v in section.items() if k in known}
    if "series" in kwargs:
        kwargs["series"] = rel(kwargs["series"])
    else:  # PET from tmin and tmax series only
        kwargs["series"] = rel(section["tmin_series"])
    for key in ("stations", "tmin_series", "tmax_series"):
        if kwargs.get(key):
            kwargs[key] = rel(kwargs[key])
    if cls is DischargeTable:
        kwargs.update({k: section[k] for k in ("file", "decimals") if k in section})
        if "station" in kwargs:
            kwargs["station"] = str(kwargs["station"])
        if kwargs.get("catchment"):
            kwargs["catchment"] = rel(kwargs["catchment"])
        area = kwargs.get("area_km2")
        if area is not None and (
            isinstance(area, bool) or not isinstance(area, int | float) or area <= 0
        ):
            raise ConfigError(f"[{where}] area_km2 must be an area > 0 in km²")
        ids = kwargs.get("catchment_ids")
        if ids is not None:
            whole = all(isinstance(i, int) and not isinstance(i, bool) for i in ids or [None])
            if not isinstance(ids, list) or not ids or not whole:
                raise ConfigError(f"[{where}] catchment_ids must be a list of whole numbers")
            if not kwargs.get("catchment"):
                raise ConfigError(f"[{where}] catchment_ids needs 'catchment' (a grid)")
    obj = cls(**kwargs)
    if obj.layout not in LAYOUTS:
        raise ConfigError(f"[{where}] layout must be one of {', '.join(LAYOUTS)}")
    if obj.timestamp not in ("auto", "start", "end"):
        raise ConfigError(f"[{where}] timestamp must be 'auto', 'start' or 'end'")
    if obj.qc is not None and not isinstance(obj.qc, dict):
        raise ConfigError(f'[{where}] qc must be a table, e.g. qc = {{ suspect = "remove" }}')
    if not 0 < obj.min_coverage <= 1:
        raise ConfigError(f"[{where}] min_coverage must be in (0, 1]")
    if getattr(obj, "method", None) is not None:
        from .pet import METHODS

        if where != "forcing.pet":
            raise ConfigError(f"[{where}] 'method' only applies to [forcing.pet]")
        if obj.method not in METHODS:
            raise ConfigError(f"[{where}] method must be one of {', '.join(METHODS)}")
        if obj.latitude is None and not obj.latitude_field:
            raise ConfigError(f"[{where}] needs 'latitude' (degrees) or 'latitude_field'")
        if obj.latitude is not None and not -90 < obj.latitude < 90:
            raise ConfigError(f"[{where}] latitude must be between -90 and 90 degrees")
        if (obj.tmin_series is None) != (obj.tmax_series is None):
            raise ConfigError(f"[{where}] give both tmin_series and tmax_series, or neither")
    return obj
