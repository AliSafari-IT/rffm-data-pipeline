"""The steps after the terrain that every model shares: series, subbasin tables, basin data.

They end in the folder ``basin-data``: one set of subbasins, weather, measured flow and
periods. Every model of the project can start from it, so that their results can be compared.
"""

from __future__ import annotations

import csv
import hashlib
import json
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np

from . import d8, zones
from .steps import (
    BASIN,
    DATA_FOLDER,
    SERIES,
    Column,
    Made,
    Option,
    Step,
    StepError,
    Table,
    Work,
)

#: More numbers than this in a land-use or soil map: it is no map of classes.
MAX_CLASSES = 60
STATIONS = {"p": "Rainfall", "e": "Evapotranspiration", "t": "Temperature"}
#: Variable of the forcing tables -> name in the basin data, station map, unit.
WEATHER = {
    "precipitation": ("precipitation", "p", "mm"),
    "pet": ("pet", "e", "mm"),
    "temperature": ("temperature", "t", "°C"),
}


def _forcing(work: Work) -> Made:
    from ..forcing import build_forcing
    from ..forcing.config import ForcingConfig

    if "forcing" not in work.project.raw:
        raise StepError("choose the period and the files with the measured series first")
    result = build_forcing(ForcingConfig.from_dict(work.project.raw, work.root))
    report = result.report
    made = Made(
        facts=[("Period", f"{report['first_row']} to {report['last_row']}"),
               ("Time steps", f"{report['steps']:,} of {report['dt_hours']} h")]
    )  # fmt: skip
    for name, info in report["tables"].items():
        if info["variable"] == "discharge":
            made.facts.append((name, f"{info['missing_steps']} steps without a measurement"))
        else:
            filled = sum(sum(c["filled"].values()) for c in info["columns"])
            text = f"{len(info['columns'])} stations, {filled} missing values filled"
            made.facts.append((name, text))
        made.notes += [f"{name}: {warning}" for warning in info["qc_warnings"]]
    root = work.root
    made.files = [
        p.resolve().relative_to(root).as_posix()
        for p in (*result.tables.values(), result.manifest)
        if p.resolve().is_relative_to(root)
    ]
    return made


def subbasin_grid(work: Work) -> tuple[np.ndarray, int]:
    """The number of the subbasin of each cell (0: none), and how many there are."""
    sheds = np.where(work.mask, work.kept("watershed"), 0).astype(np.int64)
    return sheds, int(sheds.max())


def subbasin_links(
    work: Work, sheds: np.ndarray, n: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per subbasin the cell where its water leaves, the next subbasin (0: none), and the area
    above that cell in km²."""
    # The cell where the water leaves a subbasin has its largest accumulation.
    leaves = zones.largest_cell(sheds, work.accumulation, n)
    down = work.network.down[leaves]
    follows = np.where(down >= 0, sheds.ravel()[down], 0)
    upstream = (work.accumulation.ravel()[leaves] + 1) * work.lattice.cell_area / 1e6
    return leaves, follows, upstream


def main_station(work: Work, key: str, sheds: np.ndarray, n: int) -> np.ndarray:
    """The station with the most cells in each subbasin; the lowest number when two are equal."""
    if key not in work.cfg.stations:
        return np.zeros(n, dtype=np.int64)
    numbers, share = zones.shares(sheds, station_map(work, key), n)
    return numbers[np.argmax(np.nan_to_num(share), axis=1)]


def station_map(work: Work, key: str) -> np.ndarray:
    from .grid import read_ascii

    path = work.project.path_of(f"thiessen_{key}")
    if not path.exists():
        raise StepError(f"there is no {path.name}; run the step Thiessen polygons again")
    data = read_ascii(path, "int").as_float()
    return np.where(data > 0, data, np.nan)


def _subbasin_table(work: Work) -> Made:
    sheds, n = subbasin_grid(work)
    lat, net = work.lattice, work.network
    cells = zones.count(sheds, n)
    if (cells == 0).any():
        raise StepError("a subbasin has no cells; run the step Subcatchments again")
    area = cells * lat.cell_area / 1e6
    leaves, follows, upstream = subbasin_links(work, sheds, n)
    low, high = zones.extremes(sheds, work.elevation, n)
    to_outlet = d8.flow_length(net, lat.cellsize)
    longest = zones.extremes(sheds, to_outlet, n)[1] - to_outlet.ravel()[leaves]
    river = np.where(work.kept("streamorder") > 0, net.step.reshape(lat.shape), 0.0)
    river_length = zones.total(sheds, river, n) * lat.cellsize
    places = [lat.center_of(*divmod(int(cell), lat.ncols)) for cell in leaves]

    columns = [
        Column("subbasin", "Subbasin"),
        Column("flows_to", "Flows to"),
        Column("area_km2", "Area", "km²"),
        Column("upstream_km2", "Area above its outlet", "km²"),
        Column("elevation_mean", "Mean elevation", "m"),
        Column("elevation_min", "Lowest", "m"),
        Column("elevation_max", "Highest", "m"),
        Column("slope_mean", "Mean slope", "%"),
        Column("river_km", "Length of the streams", "km"),
        Column("longest_path_km", "Longest flow path", "km"),
        Column("outlet_x", "Outlet x", "m"),
        Column("outlet_y", "Outlet y", "m"),
    ]
    values: list[Any] = [
        np.arange(1, n + 1),
        [int(f) if f else None for f in follows],
        area,
        upstream,
        zones.mean(sheds, work.elevation, n),
        low,
        high,
        zones.mean(sheds, work.kept("slope"), n),
        river_length / 1000,
        longest / 1000,
        [x for x, _ in places],
        [y for _, y in places],
    ]
    made = Made(shown={"watershed": work.whole(sheds)})
    weights: list[list[Any]] = []
    for key, name in STATIONS.items():
        if key not in work.cfg.stations:
            continue
        numbers, share = zones.shares(sheds, station_map(work, key), n)
        columns.append(Column(f"station_{key}", f"{name}: main station"))
        values.append(main_station(work, key, sheds, n))
        weights += [
            [key, s + 1, int(number), share[s, k]]
            for s in range(n)
            for k, number in enumerate(numbers)
            if share[s, k] > 0
        ]
    names = work.project.recipe.class_names(*work.cfg.recipe_options())
    for name, title in (("landuse", "Land use"), ("soil", "Soil")):
        if getattr(work.cfg, name) is None:
            continue
        numbers, share = zones.shares(sheds, work.class_map(name), n)
        if numbers.size > MAX_CLASSES:
            made.notes.append(
                f"the {name} map has {numbers.size} different numbers, so its classes are left out"
            )
            continue
        for k, number in enumerate(numbers):
            known = names.get(name, {}).get(int(number))
            label = f"{title} {number}" + (f": {known}" if known else "")
            columns.append(Column(f"{name}_{number}", label, "%"))
            values.append(100 * share[:, k])
    rows = [list(row) for row in zip(*values, strict=True)]
    made.tables["subbasins"] = Table("Subbasins", columns, rows, per_subbasin=True)
    if weights:
        made.tables["station_weights"] = Table(
            "Share of each station in a subbasin",
            [Column("variable", "Variable"), Column("subbasin", "Subbasin"),
             Column("station", "Station"), Column("share", "Share")],
            weights,
        )  # fmt: skip
    made.facts = [
        ("Subbasins", str(n)),
        ("Area", f"{area.sum():,.2f} km²"),
        ("Smallest and largest", f"{area.min():.3g} and {area.max():.3g} km²"),
        ("Mean elevation", f"{np.nanmean(np.where(sheds > 0, work.elevation, np.nan)):,.0f} m"),
    ]
    return made


# --- One set of data for all models ----------------------------------------------------


def _read_station_table(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Times and values (columns x steps) of a table that the step ``forcing`` wrote."""
    data = np.loadtxt(path, delimiter="\t", skiprows=1, ndmin=2)
    y, m, d = (data[:, k].astype(int) for k in range(3))
    days = (y - 1970).astype("datetime64[Y]").astype("datetime64[M]")
    days += (m - 1).astype("timedelta64[M]")
    minutes = np.rint(data[:, 3] * 60).astype("timedelta64[m]")
    times = days.astype("datetime64[D]") + (d - 1).astype("timedelta64[D]")
    return times.astype("datetime64[m]") + minutes, data[:, 4:].T


def _periods(work: Work, first: date, last: date) -> dict[str, list[str]]:
    """The chosen periods, whole days with both ends in them."""
    from . import project_file

    found: dict[str, list[str]] = {}
    for name in ("calibration", "validation"):
        ends = [project_file.get(work.project.raw, f"periods.{name}_{e}") for e in ("start", "end")]
        if ends == [None, None]:
            continue
        if None in ends:
            raise StepError(f"give the first and the last day of the {name}")
        start, end = (date.fromisoformat(str(e)) for e in ends)
        if start > end:
            raise StepError(f"the {name} ends before it starts")
        if start < first or end > last:
            raise StepError(f"the {name} must lie inside the series, {first} to {last}")
        found[name] = [start.isoformat(), end.isoformat()]
    if len(found) == 2:
        (a, b), (c, d) = found["calibration"], found["validation"]
        if a <= d and c <= b:
            raise StepError("the calibration and the validation have days in common")
    return found


def _basin_data(work: Work) -> Made:
    from ..forcing.balance import q_to_mm
    from ..forcing.config import ForcingConfig

    sheds, n = subbasin_grid(work)
    area = zones.count(sheds, n) * work.lattice.cell_area / 1e6
    share = area / area.sum()
    folder = ForcingConfig.from_dict(work.project.raw, work.root).output_dir
    report = json.loads((folder / "forcing.json").read_text(encoding="utf-8"))
    hours = report["dt_hours"]

    times = None
    series: dict[str, np.ndarray] = {}
    flow = gauge = None
    for file, info in report["tables"].items():
        variable = info["variable"]
        if variable == "discharge":
            if flow is None:  # the first gauge is the outlet
                times, values = _read_station_table(folder / file)
                flow, gauge = np.where(values[0] <= info["missing_value"], np.nan, values[0]), info
            continue
        key = WEATHER[variable][1]
        if key not in work.cfg.stations:
            continue
        times, values = _read_station_table(folder / file)
        numbers, weight = zones.shares(sheds, station_map(work, key), n)
        if numbers.max() > values.shape[0]:
            raise StepError(f"{file} has no station {numbers.max()}; run the step before it again")
        series[variable] = weight @ values[numbers - 1]
    if times is None or "precipitation" not in series:
        raise StepError("there is no rainfall yet; choose it in the step Weather and flow series")
    # A row can be dated by the end of its step; a period counts the days of the starts.
    late = np.timedelta64(hours * 60 if report["label"] == "end" else 0, "m")
    days = (times - late).astype("datetime64[D]")
    periods = _periods(work, days[0].item(), days[-1].item())

    out = work.root / DATA_FOLDER
    out.mkdir(exist_ok=True)
    stamps = np.datetime_as_string(times, unit="m")
    files: dict[str, dict[str, Any]] = {}

    def write(name: str, about: str, header: list[str], columns: list[np.ndarray]) -> None:
        new = out / f"{name}.new"
        with open(new, "w", newline="", encoding="utf-8") as file:
            rows = csv.writer(file, lineterminator="\n")
            rows.writerow(["time", *header])
            for stamp, *values in zip(stamps, *columns, strict=True):  # long: not all as text
                rows.writerow([stamp, *("" if np.isnan(v) else f"{v:.6g}" for v in values)])
        new.replace(out / name)
        files[name] = {"about": about}

    whole: dict[str, np.ndarray] = {}
    for variable, (name, _, unit) in WEATHER.items():
        if variable not in series:
            (out / f"{name}_subbasins.csv").unlink(missing_ok=True)  # of an earlier run
            continue
        whole[variable] = share @ series[variable]
        write(
            f"{name}_subbasins.csv",
            f"{name} of each subbasin per step, {unit}",
            [str(s + 1) for s in range(n)],
            list(series[variable]),
        )
    columns = {
        f"{WEATHER[v][0]}_{'c' if v == 'temperature' else 'mm'}": a for v, a in whole.items()
    }
    if flow is not None:
        depth = q_to_mm(flow, area.sum(), hours)
        columns |= {"flow_m3s": flow, "flow_mm": depth}
    write("catchment.csv", "averages of the whole catchment, and the measured flow at its outlet",
          list(columns), list(columns.values()))  # fmt: skip
    for name, about in (
        ("subbasins.csv", "area, terrain, stations, land use and soil of each subbasin"),
        ("station_weights.csv", "share of the cells of a subbasin that each station has"),
    ):
        content = (work.cfg.output_dir / name).read_bytes()
        (out / name).write_bytes(content)
        files[name] = {"about": about}
    for name, entry in files.items():
        entry["sha256"] = hashlib.sha256((out / name).read_bytes()).hexdigest()

    about = {
        "format": "rffm-basin-data",
        "schema": 1,
        "name": work.cfg.name,
        "crs": work.cfg.crs,
        "area_km2": round(float(area.sum()), 6),
        "subbasins": n,
        "dt_hours": hours,
        "steps": len(times),
        "first_row": str(stamps[0]),
        "last_row": str(stamps[-1]),
        "rows_are_dated_by": report["label"],
        "gauge": gauge and gauge["gauge"],
        "periods": periods,
        "files": files,
    }
    text = json.dumps(about, indent=2, ensure_ascii=False) + "\n"
    (out / "basin.json").write_text(text, encoding="utf-8")

    made = Made(info={"periods": periods})
    made.files = [f"{DATA_FOLDER}/{name}" for name in ("basin.json", *files)]
    made.facts = [
        ("Series", f"{days[0]} to {days[-1]}, steps of {hours} h"),
        ("Subbasins", str(n)),
    ]
    chosen = {"Whole record": np.ones(len(days), dtype=bool)}
    for name, (start, end) in periods.items():
        chosen[name.capitalize()] = (days >= np.datetime64(start)) & (days <= np.datetime64(end))
    made.tables["periods"] = _period_table(chosen, whole, flow, area.sum(), hours)
    if flow is None:
        made.notes.append(
            "there is no measured flow, so no model can be calibrated with these data"
        )
    else:
        for name, rows in chosen.items():
            if not np.isfinite(flow[rows]).any():
                raise StepError(f"{name}: there is no measured flow in this period")
    if not periods:
        made.notes.append(
            "no calibration and validation periods are chosen yet. Choose them here once, and "
            "every model of this project is judged on the same years"
        )
    elif min(p[0] for p in periods.values()) == str(days[0]):
        made.notes.append(
            "a period starts on the first day of the series, so a model gets no warm-up years to "
            "fill its soil and groundwater"
        )
    return made


def _period_table(
    chosen: dict[str, np.ndarray],
    weather: dict[str, np.ndarray],
    flow: np.ndarray | None,
    area_km2: float,
    hours: int,
) -> Table:
    from ..forcing.balance import q_to_mm

    columns = [Column("period", "Period"), Column("years", "Length", "years")]
    columns += [Column("p_mm_year", "Rainfall", "mm/year")]
    if "pet" in weather:
        columns.append(Column("pet_mm_year", "Evapotranspiration, potential", "mm/year"))
    if "temperature" in weather:
        columns.append(Column("temperature_c", "Temperature", "°C"))
    if flow is not None:
        columns += [Column("flow_measured", "Steps with measured flow", "%"),
                    Column("flow_mean_m3s", "Mean measured flow", "m³/s"),
                    Column("runoff_ratio", "Flow / rainfall, measured steps")]  # fmt: skip
    rows = []
    for name, use in chosen.items():
        years = use.sum() * hours / 8766
        row: list[Any] = [name, years, weather["precipitation"][use].sum() / years]
        if "pet" in weather:
            row.append(weather["pet"][use].sum() / years)
        if "temperature" in weather:
            row.append(weather["temperature"][use].mean())
        if flow is not None:
            known = use & np.isfinite(flow)
            rain = weather["precipitation"][known].sum()
            depth = q_to_mm(flow[known], area_km2, hours).sum()
            row += [
                100 * known.sum() / use.sum(),
                flow[known].mean() if known.any() else None,
                depth / rain if rain > 0 else None,
            ]
        rows.append(row)
    return Table("The periods, averaged over the catchment", columns, rows)


LAYOUTS = ("long", "wide", "files", "wetspa")
LAYOUT_HELP = (
    "long: a row per station and time. wide: a column per station. files: a file per station. "
    "wetspa: a table of WetSpa"
)


def _series(section: str, what: str, unit: str) -> tuple[Option, Option]:
    return (
        Option(f"forcing.{section}.series", what, "file", unit=unit),
        Option(f"forcing.{section}.layout", f"{what}: layout", "choice", choices=LAYOUTS,
               help=LAYOUT_HELP),
    )  # fmt: skip


BASIN_STEPS = (
    Step(
        "forcing",
        "Weather and flow series",
        "Brings rainfall, evapotranspiration, temperature and measured flow to the time step of "
        "the model, checks them and fills gaps.",
        _forcing,
        needs=("thiessen",),
        options=(
            Option("forcing.start", "First day", "date", required=True),
            Option("forcing.end", "Last day", "date", required=True),
            *_series("precipitation", "Rainfall", "mm"),
            *_series("pet", "Potential evapotranspiration", "mm"),
            *_series("temperature", "Temperature", "°C"),
            Option("forcing.discharge.0.series", "Measured flow at the outlet", "file",
                   unit="m³/s"),
            Option("forcing.discharge.0.layout", "Measured flow: layout", "choice",
                   choices=LAYOUTS, help=LAYOUT_HELP),
            Option("forcing.discharge.0.station", "Measured flow: name of the gauge", "text",
                   help="As the file names it"),
        ),
        group=SERIES,
    ),
    Step(
        "basin_table",
        "Subbasin table",
        "One row for each subbasin: its area, elevation, slope and streams, where it flows to, its "
        "stations, and the share of each land use and soil.",
        _subbasin_table,
        needs=("subcatchments", "slope", "thiessen"),
        reads=("inputs.landuse", "inputs.soil"),
        uses=("translate.landuse", "translate.soil"),
        group=BASIN,
    ),
    Step(
        "basin_data",
        "Shared data and periods",
        "Averages the weather over each subbasin and over the catchment, adds the measured flow, "
        "and keeps the calibration and validation periods. Every model of this project can start "
        "from these files, so that their results can be compared.",
        _basin_data,
        needs=("basin_table", "forcing"),
        options=(
            Option("periods.calibration_start", "Calibration, first day", "date",
                   help="Leave some time before it, to warm up the model"),
            Option("periods.calibration_end", "Calibration, last day", "date"),
            Option("periods.validation_start", "Validation, first day", "date",
                   help="Other years than the calibration"),
            Option("periods.validation_end", "Validation, last day", "date"),
        ),
        group=BASIN,
    ),
)  # fmt: skip
