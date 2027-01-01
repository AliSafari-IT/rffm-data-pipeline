"""Build the WetSpa forcing tables of a project (P.txt, PET.txt, T.txt, Q*.txt)."""

from __future__ import annotations

import hashlib
import json
import logging
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from .. import __version__
from ..maps.grid import read_ascii
from . import balance, idw, pet, qc
from .config import DischargeTable, ForcingConfig, StationTable
from .series import Series, SeriesError, read_series
from .stations import Station, StationError, read_stations
from .steps import (
    StepError,
    Steps,
    fill_interpolate,
    fill_nearest,
    infer_interval,
    resolve_timestamp,
    to_steps,
    write_station_table,
)

log = logging.getLogger(__name__)

MISSING_DISCHARGE = -999.0


class ForcingError(ValueError):
    """The forcing tables cannot be built from the given series."""


@dataclass
class DailyTemperature:
    """The air temperatures that computed PET came from, and a change to put on them first."""

    #: °C to add on each day, the same for every station.
    shift: np.ndarray | None = None
    #: Daily means per station (stations × days) as they were, filled by the calculation.
    means: list[np.ndarray] = field(default_factory=list)


@dataclass
class ForcingResult:
    output_dir: Path
    tables: dict[str, Path]
    manifest: Path
    report: dict[str, Any] = field(default_factory=dict)


def build_forcing(
    config: ForcingConfig | str | Path, output_dir: str | Path | None = None
) -> ForcingResult:
    """Write the station tables of ``config`` and ``forcing.json`` to ``output_dir``."""
    cfg = config if isinstance(config, ForcingConfig) else ForcingConfig.load(config, output_dir)
    out = Path(output_dir) if output_dir else cfg.output_dir
    out.mkdir(parents=True, exist_ok=True)
    try:
        steps = Steps.between(cfg.start, cfg.end, cfg.dt_hours)
    except StepError as exc:
        raise ForcingError(str(exc)) from None
    labels = steps.labels(cfg.label)
    written: dict[str, Path] = {}
    report: dict[str, Any] = {
        "stage": "forcing",
        "package": f"rffm-data-pipeline {__version__}",
        "dt_hours": cfg.dt_hours,
        "steps": steps.n,
        "first_row": str(labels[0]),
        "last_row": str(labels[-1]),
        "label": cfg.label,
        "tables": {},
    }
    matrices: dict[str, np.ndarray] = {}
    for table in cfg.tables:
        matrix, names, info, stations = station_matrix(table, steps, with_stations=True)
        matrices.setdefault(table.variable, matrix)
        if cfg.maps_dir is not None:
            info["thiessen"] = check_thiessen(cfg.maps_dir, table, len(names))
        path = write_station_table(out / table.file, labels, matrix, names, table.decimals)
        written[table.file] = path
        if table.idw_options is not None:
            thiessen = info.get("thiessen", {}).get("grid")
            gpath, info["idw"] = idw_grids(
                table, stations, matrix, out, steps, Path(thiessen) if thiessen else None
            )
            written[table.idw_options.file] = gpath
        report["tables"][table.file] = info
    balances: dict[str, Any] = {}
    for i, gauge in enumerate(cfg.discharge):
        values, info = discharge_series(gauge, steps)
        path = write_station_table(
            out / gauge.file, labels, values[None, :], ["q"], gauge.decimals, MISSING_DISCHARGE
        )
        written[gauge.file] = path
        report["tables"][gauge.file] = info
        if cfg.balance:
            balances[gauge.file] = {
                "gauge": gauge.name,
                **gauge_balance(cfg, gauge, i, values, matrices, steps),
            }
            info["qc_warnings"] += balances[gauge.file].get("warnings", [])
    if balances:
        report["water_balance"] = balances
    warnings = [w for info in report["tables"].values() for w in info.get("qc_warnings", [])]
    for w in warnings:
        log.warning("QC: %s", w)
    if cfg.qc_report:
        report["qc_report"] = cfg.qc_report
        qc.write_report(report, out / cfg.qc_report)
    manifest = out / "forcing.json"
    manifest.write_text(json.dumps(report, indent=2, default=str) + "\n")
    return ForcingResult(out, written, manifest, report)


def _read(opts, column_ids: dict[int, str] | None = None) -> dict[str, Series]:
    options = opts.reader_options()
    if opts.layout == "wetspa":
        options["column_ids"] = column_ids
    try:
        series = read_series(opts.series, opts.layout, **options)
    except SeriesError as exc:
        raise ForcingError(str(exc)) from None
    if opts.time_shift_hours:
        shift = np.timedelta64(int(round(opts.time_shift_hours * 60)), "m")
        series = {sid: Series(s.times + shift, s.values) for sid, s in series.items()}
    return series


def raw_period(series: Series, interval: int | None, timestamp: str) -> list[str] | None:
    """The time a raw series covers, [from, to), over its non-missing values.

    A value stamped at the end of its interval covers the interval before its time, one
    stamped at the start the interval after it. None when the series has no value.
    """
    finite = np.isfinite(series.values)
    if not finite.any():
        return None
    times = series.times[finite]
    first, last = times[0], times[-1]
    if interval:
        width = np.timedelta64(int(interval), "m")
        if resolve_timestamp(series, int(interval), timestamp) == "end":
            first = first - width
        else:
            last = last + width
    return [str(first), str(last)]


def _qc_options(opts, variable: str) -> qc.QcOptions:
    return opts.qc_options if opts.qc_options is not None else qc.DEFAULTS[variable]


def _checked(raw: Series, opts, variable: str) -> tuple[Series, dict[str, Any]]:
    """``raw`` after QC (forcing/qc.py), and the QC report of the station."""
    if opts.interval_hours:
        interval = int(round(opts.interval_hours * 60))
    else:
        try:
            interval = infer_interval(raw)
        except StepError:
            interval = 0
    return qc.check_series(raw, variable, interval, _qc_options(opts, variable))


def _steps_of(series: Series, opts, steps: Steps, how: str, where: str):
    try:
        interval = (
            int(round(opts.interval_hours * 60)) if opts.interval_hours else infer_interval(series)
        )
        values, counts = to_steps(series, steps, interval, opts.timestamp, how, opts.min_coverage)
    except StepError as exc:
        raise ForcingError(f"{where}: {exc}") from None
    return values, counts, interval


def station_matrix(
    table: StationTable,
    steps: Steps,
    with_stations: bool = False,
    temperature: DailyTemperature | None = None,
):
    """Step values per column (columns × steps), column names and a report.

    With ``with_stations`` the station records (with coordinates) are returned too.
    ``temperature`` is for PET that is computed: it takes the daily means, and can change them.
    """
    where = f"[forcing.{table.variable}]"
    if table.stations is not None:
        try:
            stations = read_stations(
                table.stations, table.id_field, table.column_field, table.latitude_field
            )
        except StationError as exc:
            raise ForcingError(f"{where}: {exc}") from None
    elif table.layout == "wetspa":
        stations = None
    else:
        raise ForcingError(
            f"{where}: no station layer; set 'stations' or [inputs.stations] "
            f"{table.spec.station_key}"
        )
    column_ids = {s.column: s.id for s in stations} if stations else None
    series = _read(table, column_ids)
    if stations is None:
        stations = [Station(sid, int(sid), np.nan, np.nan) for sid in series]
    columns = [s.column for s in stations]
    if columns != list(range(1, len(columns) + 1)):
        raise ForcingError(f"{where}: station columns must be 1..N without gaps, got {columns}")
    absent = [s.id for s in stations if s.id not in series]
    if absent:
        raise ForcingError(
            f"{where}: no series for station(s) {', '.join(absent)} in {table.series} "
            f"(series ids: {', '.join(list(series)[:10])})"
        )
    unused = [sid for sid in series if sid not in {s.id for s in stations}]

    extremes = None
    if table.method and table.tmin_series is not None:
        extremes = tuple(
            _read(replace(table, series=path, layout=table.layout))
            for path in (table.tmin_series, table.tmax_series)
        )
    matrix = np.full((len(stations), steps.n), np.nan)
    per_station = []
    checked_as = "temperature" if table.method else table.variable
    for i, st in enumerate(stations):
        raw, qc_info = _checked(series[st.id], table, checked_as)
        if table.method:
            values, interval, pet_info = pet_steps(
                table, st, raw, extremes, steps, where, temperature
            )
            matrix[i] = values
            per_station.append(
                {
                    "column": st.column,
                    "station": st.id,
                    "raw_interval_min": interval,
                    "raw_period": raw_period(series[st.id], interval, table.timestamp),
                    "complete_steps": int(np.isfinite(values).sum()),
                    **pet_info,
                    "qc": qc_info,
                    "filled": {},
                }
            )
            continue
        values, counts, interval = _steps_of(
            raw, table, steps, table.spec.how, f"{where} station {st.id}"
        )
        matrix[i] = values
        inside = (raw.times >= steps.start) & (
            raw.times <= steps.start + np.timedelta64(steps.n * steps.dt, "m")
        )
        per_station.append(
            {
                "column": st.column,
                "station": st.id,
                "raw_interval_min": interval,
                "raw_period": raw_period(series[st.id], interval, table.timestamp),
                "raw_values": int(np.isfinite(raw.values[inside]).sum()),
                "complete_steps": int(np.isfinite(values).sum()),
                "qc": qc_info,
                "filled": {},
            }
        )

    starts = steps.starts()
    before_fill = matrix.copy()
    for i in range(len(stations)):
        per_station[i]["gaps"] = qc.gaps(matrix[i], starts)

    for method in table.fill:
        if method == "interpolate":
            for i in range(len(stations)):
                n = fill_interpolate(matrix[i], table.max_gap_steps)
                if n:
                    per_station[i]["filled"]["interpolate"] = n
        elif method == "nearest":
            try:
                counts = fill_nearest(matrix, stations)
            except StepError as exc:
                raise ForcingError(f"{where}: {exc}") from None
            for i, n in enumerate(counts):
                if n:
                    per_station[i]["filled"]["nearest"] = int(n)
        elif method == "zero":
            for i in range(len(stations)):
                gaps = np.isnan(matrix[i])
                if gaps.any():
                    matrix[i, gaps] = 0.0
                    per_station[i]["filled"]["zero"] = int(gaps.sum())

    if np.isnan(matrix).any():
        i, k = np.argwhere(np.isnan(matrix))[0]
        n = int(np.isnan(matrix).sum())
        first = steps.starts()[k]
        fills = ", ".join(table.fill) or "none"
        raise ForcingError(
            f"{where}: {n} step value(s) still missing after filling ({fills}), "
            f"first: station {stations[i].id}, step starting {first}. Add a fill method "
            "(interpolate, nearest, zero) or complete the series."
        )
    for i, info in enumerate(per_station):
        row = matrix[i]
        if table.spec.how == "sum":
            info["total"] = float(row.sum())
            info["mean_per_year"] = float(row.sum() / (steps.n * steps.dt / 525960.0))
        info["mean"] = float(row.mean())
        info["min"] = float(row.min())
        info["max"] = float(row.max())
    table_opts = _qc_options(table, checked_as)
    if table.method:  # the checks of the table are those of PET, not temperature
        table_opts = replace(qc.DEFAULTS["pet"], enabled=table_opts.enabled)
    correlations, warnings = qc.table_checks(
        table.variable,
        matrix,
        before_fill,
        [s.id for s in stations],
        steps.n * steps.dt / 525960.0,
        table_opts,
    )
    for info, extra in zip(per_station, correlations, strict=True):
        info["qc"].update(extra)
    report = {
        "variable": table.variable,
        "series": str(table.series),
        "series_sha256": _sha256(table.series),
        "stations_layer": str(table.stations) if table.stations else None,
        "aggregation": table.spec.how,
        "method": table.method or "measured",
        "fill": table.fill,
        "columns": per_station,
        "unused_series": unused,
        "qc_warnings": warnings,
    }
    names = [str(s.column) for s in stations]
    if with_stations:
        return matrix, names, report, stations
    return matrix, names, report


def idw_grids(
    table: StationTable,
    stations: list[Station],
    matrix: np.ndarray,
    out: Path,
    steps: Steps,
    thiessen: Path | None,
) -> tuple[Path, dict[str, Any]]:
    """Interpolate the filled table onto the model grid (forcing/idw.py)."""
    where = f"[forcing.{table.variable}.idw]"
    opts = table.idw_options
    if not opts.grid.exists():
        raise ForcingError(
            f"{where}: no model grid {opts.grid}; run 'rffm-maps prepare' or set 'grid'"
        )
    try:
        grid = read_ascii(opts.grid)
        xy = np.array([[s.x, s.y] for s in stations], dtype=float)
        return idw.interpolate(
            opts,
            grid,
            opts.grid,
            xy,
            [s.column for s in stations],
            matrix,
            out,
            table.spec.how,
            steps.n * steps.dt / 525960.0,
            read_ascii(thiessen) if thiessen else None,
        )
    except ValueError as exc:
        raise ForcingError(f"{where}: {exc}") from None


def pet_steps(
    table: StationTable,
    station: Station,
    raw: Series,
    extremes: tuple[dict[str, Series], dict[str, Series]] | None,
    steps: Steps,
    where: str,
    temperature: DailyTemperature | None = None,
) -> tuple[np.ndarray, int, dict[str, Any]]:
    """PET per model step for one station, computed from its air temperatures.

    Temperatures are taken to days (mean, and minimum and maximum of sub-daily values
    unless ``tmin_series`` and ``tmax_series`` give them); daily PET is then split evenly
    over sub-daily steps or summed into multi-day steps. NaN where a day is incomplete.
    """
    where = f"{where} station {station.id}"
    if steps.dt % 1440 and 1440 % steps.dt:
        raise ForcingError(f"{where}: PET is daily; the model step must divide or be whole days")
    if steps.start != steps.start.astype("datetime64[D]"):
        raise ForcingError(f"{where}: computed PET needs steps that start at midnight")
    ndays = -(-steps.n * steps.dt // 1440)
    days = Steps(steps.start, 1440, ndays)
    latitude = station.latitude if table.latitude_field else table.latitude

    interval = None
    tmean = tmin = tmax = None
    if extremes is not None:
        tables = []
        for name, data in zip(("tmin_series", "tmax_series"), extremes, strict=True):
            if station.id not in data:
                raise ForcingError(f"{where}: no series in {name}")
            vals, _, interval = _steps_of(data[station.id], table, days, "mean", where)
            tables.append(vals)
        tmin, tmax = tables
        tmean = (tmin + tmax) / 2
    if table.method != "hargreaves" or extremes is None:
        tmean_raw, _, interval = _steps_of(raw, table, days, "mean", where)
        if extremes is None:
            tmean = tmean_raw
        if table.method == "hargreaves" and extremes is None:
            if interval >= 1440:
                raise ForcingError(
                    f"{where}: hargreaves needs the daily temperature range; daily means do not "
                    "give it: set tmin_series and tmax_series, or give sub-daily temperatures"
                )
            tmin, _, _ = _steps_of(raw, table, days, "min", where)
            tmax, _, _ = _steps_of(raw, table, days, "max", where)
    if temperature is not None:
        temperature.means.append(tmean)
        if temperature.shift is not None:
            tmean, tmin, tmax = (
                None if t is None else t + temperature.shift for t in (tmean, tmin, tmax)
            )
    try:
        daily = pet.daily_pet(
            table.method, days.starts(), latitude, tmean, tmin, tmax, table.factor
        )
    except ValueError as exc:
        raise ForcingError(f"{where}: {exc}") from None

    if steps.dt == 1440:
        values = daily[: steps.n]
    elif steps.dt < 1440:
        per_day = 1440 // steps.dt
        values = np.repeat(daily / per_day, per_day)[: steps.n]
    else:
        per_step = steps.dt // 1440
        values = daily[: steps.n * per_step].reshape(steps.n, per_step).sum(axis=1)
    info = {
        "method": table.method,
        "latitude": latitude,
        "factor": table.factor,
        "temperature_days": int(np.isfinite(tmean).sum()) if tmean is not None else None,
        "days": ndays,
        "mean_temperature": float(np.nanmean(tmean)) if tmean is not None else None,
    }
    if tmin is not None:
        info["mean_daily_range"] = float(np.nanmean(tmax - tmin))
    return values, interval, info


def discharge_series(gauge: DischargeTable, steps: Steps):
    where = f"[[forcing.discharge]] {gauge.name}"
    series = _read(gauge)
    if gauge.station is None:
        if len(series) != 1:
            raise ForcingError(f"{where}: {len(series)} series in {gauge.series}; set 'station'")
        sid = next(iter(series))
    else:
        sid = gauge.station
        if sid not in series:
            raise ForcingError(f"{where}: no series {sid!r} in {gauge.series}")
    raw = series[sid]
    if gauge.layout == "wetspa":  # negative values mark missing ones in WetSpa tables
        raw = Series(raw.times, np.where(raw.values < 0, np.nan, raw.values))
    raw, qc_info = _checked(raw, gauge, "discharge")
    values, counts, interval = _steps_of(raw, gauge, steps, "mean", where)
    complete = np.isfinite(values)
    info = {
        "variable": "discharge",
        "gauge": gauge.name,
        "station": sid,
        "series": str(gauge.series),
        "series_sha256": _sha256(gauge.series),
        "raw_interval_min": interval,
        "raw_period": raw_period(series[sid], interval, gauge.timestamp),
        "complete_steps": int(complete.sum()),
        "missing_steps": int((~complete).sum()),
        "missing_value": MISSING_DISCHARGE,
        "mean": float(values[complete].mean()) if complete.any() else None,
        "qc": qc_info,
        "gaps": qc.gaps(values, steps.starts()),
        "qc_warnings": [],
    }
    return values, info


def gauge_balance(
    cfg: ForcingConfig,
    gauge: DischargeTable,
    index: int,
    q: np.ndarray,
    matrices: dict[str, np.ndarray],
    steps: Steps,
) -> dict[str, Any]:
    """The water balance of a gauge's catchment (forcing/balance.py), or why it is skipped."""
    if "precipitation" not in matrices:
        return {"skipped": "no [forcing.precipitation] table"}
    grid = gauge.catchment
    if grid is None and gauge.area_km2 is None and index == 0 and cfg.maps_dir is not None:
        if (cfg.maps_dir / "mask.asc").exists():
            grid = cfg.maps_dir / "mask.asc"
    if grid is None and gauge.area_km2 is None:
        why = "set area_km2 or catchment" + (
            "" if index else ", or run 'rffm-maps prepare' for maps/mask.asc"
        )
        return {"skipped": f"no catchment area: {why}"}
    try:
        basin = balance.catchment(gauge.area_km2, grid, gauge.catchment_ids)
    except balance.BalanceError as exc:
        raise ForcingError(f"[[forcing.discharge]] {gauge.name}: {exc}") from None

    def basin_mean(variable: str, key: str):
        m = matrices[variable]
        thiessen = cfg.maps_dir / f"thiessen_{key}.asc" if cfg.maps_dir else None
        w, how = balance.column_weights(m.shape[0], thiessen, basin)
        return w @ m, how

    p, p_from = basin_mean("precipitation", "p")
    pet_values, pet_from = basin_mean("pet", "e") if "pet" in matrices else (None, None)
    info, warnings = balance.water_balance(
        q,
        steps.starts(),
        cfg.dt_hours,
        basin,
        p,
        pet_values,
        cfg.runoff_ratio,
        cfg.balance_min_coverage,
    )
    return {**info, "p_from": p_from, "pet_from": pet_from, "warnings": warnings}


def check_thiessen(maps_dir: Path, table: StationTable, ncolumns: int) -> dict[str, Any]:
    """Compare the table's columns with the stations of ``thiessen_<key>.asc``, if present."""
    path = maps_dir / f"thiessen_{table.spec.station_key}.asc"
    if not path.exists():
        return {"grid": None}
    data = read_ascii(path).as_float()
    used = sorted({int(v) for v in np.unique(data[np.isfinite(data) & (data > 0)])})
    beyond = [c for c in used if c > ncolumns]
    if beyond:
        raise ForcingError(
            f"{path.name} uses station column(s) {beyond}, but {table.file} has {ncolumns}"
        )
    return {"grid": str(path), "columns_used": used}


def _sha256(path: Path) -> str | None:
    if path.is_dir():
        h = hashlib.sha256()
        for p in sorted(path.iterdir()):
            if p.is_file():
                h.update(p.name.encode())
                h.update(p.read_bytes())
        return h.hexdigest()
    return hashlib.sha256(path.read_bytes()).hexdigest()
