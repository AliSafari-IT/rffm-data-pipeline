"""Raw series to model time steps: aggregation, gap filling, WetSpa table text."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .series import Series
from .stations import Station


class StepError(ValueError):
    """A series does not fit the model time steps."""


@dataclass(frozen=True)
class Steps:
    """``n`` model steps of ``dt`` minutes; step k covers [start + k·dt, start + (k+1)·dt)."""

    start: np.datetime64
    dt: int  # minutes
    n: int

    @classmethod
    def between(cls, start: str, end: str, dt_hours: int) -> Steps:
        """Steps whose starts run from ``start`` to ``end`` inclusive.

        An ``end`` without a time is a whole day: with hourly steps the last one starts at 23:00.
        """
        s = np.datetime64(start.replace(" ", "T"), "m")
        e = np.datetime64(end.replace(" ", "T"), "m")
        dt = int(dt_hours) * 60
        if dt <= 0:
            raise StepError("dt_hours must be a whole number of hours >= 1")
        if e < s:
            raise StepError(f"end {end} is before start {start}")
        span = int((e - s) / np.timedelta64(1, "m"))
        if dt < 1440 and len(end.strip()) == 10:
            span = (span + 1440) // dt * dt - dt
        if span % dt:
            raise StepError(f"end {end} is not a whole number of steps after start {start}")
        return cls(s, dt, span // dt + 1)

    def starts(self) -> np.ndarray:
        return self.start + np.arange(self.n) * np.timedelta64(self.dt, "m")

    def labels(self, label: str) -> np.ndarray:
        """Row times: the start of each step, or its end (``label = "end"``)."""
        return self.starts() + np.timedelta64(self.dt if label == "end" else 0, "m")


def infer_interval(series: Series) -> int:
    """The raw interval in minutes: the most common spacing of the timestamps."""
    if series.times.size < 2:
        raise StepError("one value only: set interval_hours")
    diffs = np.diff(series.times).astype("timedelta64[m]").astype(np.int64)
    values, counts = np.unique(diffs, return_counts=True)
    return int(values[np.argmax(counts)])


def resolve_timestamp(series: Series, interval: int, timestamp: str) -> str:
    """``auto``: dates (daily or longer values at midnight) name their day, so "start";
    anything else (hourly rain, logger readings) is stamped at the end of its interval."""
    if timestamp != "auto":
        return timestamp
    days = series.times.astype("datetime64[D]")
    at_midnight = bool(np.all(series.times == days))
    return "start" if interval % 1440 == 0 and at_midnight else "end"


def to_steps(
    series: Series,
    steps: Steps,
    interval: int,
    timestamp: str = "auto",
    how: str = "sum",
    min_coverage: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Aggregate a raw series to the model steps.

    Each raw value covers ``interval`` minutes ending at its timestamp
    (``timestamp = "end"``, usual for gauges and loggers) or starting at it
    (``"start"``; ``"auto"``: see :func:`resolve_timestamp`). ``sum``
    totals the values of a step and needs all of them; ``mean``, ``min`` and ``max``
    need ``min_coverage`` of them. Returns the step values (NaN where incomplete) and the
    number of raw values per step.
    """
    if interval <= 0:
        raise StepError("the raw interval must be positive")
    if interval > steps.dt:
        raise StepError(
            f"raw interval {interval / 60:g} h is longer than the model step "
            f"{steps.dt / 60:g} h; series are not disaggregated"
        )
    if steps.dt % interval:
        raise StepError(f"model step {steps.dt / 60:g} h is not a multiple of {interval} min")
    timestamp = resolve_timestamp(series, interval, timestamp)
    begin = series.times - np.timedelta64(interval if timestamp == "end" else 0, "m")
    offset = (begin - steps.start).astype("timedelta64[m]").astype(np.int64)
    ok = np.isfinite(series.values)
    misaligned = ok & (offset % interval != 0)
    if misaligned.any():
        t = series.times[misaligned][0]
        raise StepError(f"value at {t} does not line up with {interval}-minute intervals")
    idx = np.floor_divide(offset, steps.dt)
    keep = ok & (idx >= 0) & (idx < steps.n)
    counts = np.bincount(idx[keep], minlength=steps.n)
    sums = np.bincount(idx[keep], weights=series.values[keep], minlength=steps.n)
    expected = steps.dt // interval
    if how == "sum":
        values = np.where(counts == expected, sums, np.nan)
    elif how in ("mean", "min", "max"):
        need = max(1, int(np.ceil(expected * min_coverage - 1e-9)))
        if how == "mean":
            with np.errstate(invalid="ignore", divide="ignore"):
                values = sums / counts
        else:
            values = np.full(steps.n, np.inf if how == "min" else -np.inf)
            (np.minimum if how == "min" else np.maximum).at(values, idx[keep], series.values[keep])
        values = np.where(counts >= need, values, np.nan)
    else:
        raise StepError(f"unknown aggregation {how!r}")
    return values, counts


def fill_interpolate(values: np.ndarray, max_gap: int) -> int:
    """Fill gaps of at most ``max_gap`` steps linearly between their neighbours, in place."""
    missing = np.isnan(values)
    if not missing.any() or missing.all():
        return 0
    filled = 0
    idx = np.flatnonzero(missing)
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    for run in runs:
        a, b = run[0] - 1, run[-1] + 1
        if a < 0 or b >= values.size or run.size > max_gap:
            continue
        w = (run - a) / (b - a)
        values[run] = values[a] + w * (values[b] - values[a])
        filled += run.size
    return filled


def fill_nearest(matrix: np.ndarray, stations: list[Station]) -> np.ndarray:
    """Fill each missing value from the nearest station with a value at that step, in place.

    Returns the number of values filled per station.
    """
    xy = np.array([(s.x, s.y) for s in stations])
    filled = np.zeros(len(stations), dtype=int)
    if not np.isnan(matrix).any():
        return filled
    if not np.isfinite(xy).all():
        raise StepError("filling from the nearest station needs station coordinates")
    original = matrix.copy()
    for i in range(len(stations)):
        gaps = np.isnan(matrix[i])
        if not gaps.any():
            continue
        order = np.argsort(np.hypot(*(xy - xy[i]).T), kind="stable")
        for j in order[1:]:
            take = gaps & ~np.isnan(original[j])
            matrix[i, take] = original[j, take]
            filled[i] += int(take.sum())
            gaps &= ~take
            if not gaps.any():
                break
    return filled


def format_value(value: float, decimals: int, missing: float) -> str:
    if not np.isfinite(value):
        value = missing
    return np.format_float_positional(round(float(value), decimals), trim="-")


def write_station_table(
    path: Path,
    labels: np.ndarray,
    matrix: np.ndarray,
    names: list[str],
    decimals: int = 3,
    missing: float = -999.0,
) -> Path:
    """A WetSpa station table: tab-separated ``year month day hour v1 … vN``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    days = labels.astype("datetime64[D]")
    minutes = (labels - days).astype("timedelta64[m]").astype(np.int64)
    ymd = [str(d).split("-") for d in days]
    lines = ["\t".join(["year", "month", "day", "hour", *names])]
    for k, (y, m, d) in enumerate(ymd):
        hour = minutes[k] / 60
        hour_text = str(int(hour)) if hour.is_integer() else f"{hour:g}"
        row = [str(int(y)), str(int(m)), str(int(d)), hour_text]
        row += [format_value(v, decimals, missing) for v in matrix[:, k]]
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n")
    return path
