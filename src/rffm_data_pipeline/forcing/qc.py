"""Quality control of raw station series, before they become model forcing.

Every raw series is checked as it is read, per station:

* **invalid** values are physically impossible: negative rainfall, PET or discharge,
  rainfall above the world-record envelope for its interval, PET above 25 mm/day,
  temperatures outside -60..60 °C. By default they are removed (made missing), so the
  table's gap-filling rules apply to them.
* **suspect** values are possible but unlikely: rainfall far above the station's own
  wet-value 99th percentile (``outlier``), a temperature that jumps away from both
  neighbours (``spike``), the same value repeated for a long time (``flatline``). By
  default they are only reported.
* **timing**: raw intervals that are not a multiple of the series' interval.

After aggregation, each station's gaps (count, longest) are reported before filling;
after filling, each table gets plausibility checks of its units (annual totals, mean
temperature) and, for rainfall, the correlation of each station with its neighbours.

Thresholds have per-variable defaults (:data:`DEFAULTS`) and can be changed per table
with an inline ``qc = {...}`` table in ``maps.toml``.
"""

from __future__ import annotations

from dataclasses import dataclass, fields, replace
from pathlib import Path
from typing import Any

import numpy as np

from ..maps.config import ConfigError
from .series import Series

MAX_LISTED = 5  # times listed per check in the report


@dataclass(frozen=True)
class QcOptions:
    enabled: bool = True
    min: float | None = None  # lowest valid raw value
    max: float | None = None  # highest valid raw value (default depends on the interval)
    invalid: str = "remove"  # remove | keep
    suspect: str = "flag"  # flag | remove
    outlier_factor: float | None = None  # × the 99th percentile of the wet values
    spike: float | None = None  # jump away from both neighbours, in the series' unit
    flatline_hours: float | None = None  # repeated identical values for this long
    flatline_zero: bool = True  # whether repeated zeros count as a flat line
    annual_range: tuple[float, float] | None = None  # plausible mean annual total
    mean_range: tuple[float, float] | None = None  # plausible mean value
    min_correlation: float | None = None  # with the best-correlated other station


DEFAULTS = {
    "precipitation": QcOptions(
        min=0.0,
        outlier_factor=5.0,
        flatline_hours=24.0,
        flatline_zero=False,
        annual_range=(100.0, 4000.0),
        min_correlation=0.4,
    ),
    "pet": QcOptions(min=0.0, annual_range=(100.0, 3000.0)),
    "temperature": QcOptions(
        min=-60.0, max=60.0, spike=10.0, flatline_hours=24.0, mean_range=(-25.0, 35.0)
    ),
    "discharge": QcOptions(min=0.0, flatline_hours=240.0),
}


def options(variable: str, overrides: dict[str, Any] | None, where: str) -> QcOptions:
    """The defaults of ``variable`` with the table's ``qc = {...}`` overrides."""
    base = DEFAULTS[variable]
    if not overrides:
        return base
    known = {f.name for f in fields(QcOptions)}
    unknown = set(overrides) - known
    if unknown:
        raise ConfigError(f"[{where}] qc: unknown keys: {', '.join(sorted(unknown))}")
    values = dict(overrides)
    for key in ("annual_range", "mean_range"):
        if key in values:
            pair = values[key]
            if not (isinstance(pair, list | tuple) and len(pair) == 2 and pair[0] < pair[1]):
                raise ConfigError(f"[{where}] qc.{key} must be [low, high]")
            values[key] = (float(pair[0]), float(pair[1]))
    opts = replace(base, **values)
    if opts.invalid not in ("remove", "keep"):
        raise ConfigError(f"[{where}] qc.invalid must be 'remove' or 'keep'")
    if opts.suspect not in ("flag", "remove"):
        raise ConfigError(f"[{where}] qc.suspect must be 'flag' or 'remove'")
    return opts


def max_valid(variable: str, interval_min: int, opts: QcOptions) -> float | None:
    """Highest valid raw value for a value covering ``interval_min`` minutes."""
    if opts.max is not None:
        return opts.max
    if interval_min <= 0:
        return None
    hours = interval_min / 60.0
    if variable == "precipitation":
        # Envelope of world-record point rainfall, P = 422 D^0.475 mm, D in hours
        # (Jennings 1950; WMO Manual on Estimation of Probable Maximum Precipitation).
        return 422.0 * hours**0.475
    if variable == "pet":
        return max(25.0 * hours / 24.0, 2.0 * min(hours, 12.0))
    return None


def _first(times: np.ndarray, mask: np.ndarray) -> list[str]:
    return [str(t) for t in times[mask][:MAX_LISTED]]


def _check(times: np.ndarray, mask: np.ndarray) -> dict[str, Any]:
    return {"count": int(mask.sum()), "first": _first(times, mask)}


def check_series(
    series: Series, variable: str, interval_min: int, opts: QcOptions
) -> tuple[Series, dict[str, Any]]:
    """Check one raw series; return it with invalid (and, if asked, suspect) values removed."""
    t, v = series.times, series.values.astype(float)
    finite = np.isfinite(v)
    info: dict[str, Any] = {"values": int(v.size), "missing": int((~finite).sum())}
    if not opts.enabled:
        info["enabled"] = False
        return series, info

    # Invalid: outside the physical range.
    hi = max_valid(variable, interval_min, opts)
    invalid = np.zeros(v.size, dtype=bool)
    if opts.min is not None:
        invalid |= finite & (v < opts.min)
    if hi is not None:
        invalid |= finite & (v > hi)
    info["invalid"] = {
        **_check(t, invalid),
        "range": [opts.min, None if hi is None else round(hi, 3)],
        "action": opts.invalid,
    }
    ok = finite & ~invalid

    # Spacing: consecutive values one interval apart are neighbours.
    diffs = np.diff(t).astype("timedelta64[m]").astype(np.int64)
    info["irregular_intervals"] = int((diffs % interval_min != 0).sum()) if interval_min else 0
    adjacent = diffs == interval_min  # between value i and i + 1

    suspect: dict[str, np.ndarray] = {}
    if opts.outlier_factor is not None:
        wet = v[ok & (v > 0)]
        if wet.size >= 20:
            limit = opts.outlier_factor * float(np.percentile(wet, 99))
            suspect["outlier"] = ok & (v > limit)
    if opts.spike is not None and v.size >= 3:
        mid = np.zeros(v.size, dtype=bool)
        both = adjacent[:-1] & adjacent[1:] & ok[:-2] & ok[1:-1] & ok[2:]
        up = v[1:-1] - v[:-2]
        down = v[1:-1] - v[2:]
        mid[1:-1] = both & (np.abs(up) > opts.spike) & (np.abs(down) > opts.spike) & (up * down > 0)
        suspect["spike"] = mid
    if opts.flatline_hours is not None and interval_min:
        suspect["flatline"] = _flatlines(
            v, ok, adjacent, int(np.ceil(opts.flatline_hours * 60 / interval_min)), opts
        )
    info["suspect"] = {name: _check(t, mask) for name, mask in suspect.items()}
    info["suspect_action"] = opts.suspect

    remove = invalid if opts.invalid == "remove" else np.zeros(v.size, dtype=bool)
    if opts.suspect == "remove":
        for mask in suspect.values():
            remove = remove | mask
    info["removed"] = int(remove.sum())
    if remove.any():
        v = v.copy()
        v[remove] = np.nan
        series = Series(t.copy(), v)
    return series, info


def _flatlines(
    v: np.ndarray, ok: np.ndarray, adjacent: np.ndarray, min_run: int, opts: QcOptions
) -> np.ndarray:
    """Values in runs of at least ``min_run`` identical, adjacent, valid values."""
    flagged = np.zeros(v.size, dtype=bool)
    if v.size == 0 or min_run < 2:
        return flagged
    same = adjacent & ok[:-1] & ok[1:] & (v[:-1] == v[1:])
    if not opts.flatline_zero:
        same &= v[:-1] != 0
    start = None
    for i, s in enumerate(np.append(same, False)):
        if s and start is None:
            start = i
        elif not s and start is not None:
            if i - start + 1 >= min_run:
                flagged[start : i + 1] = True
            start = None
    return flagged


def gaps(values: np.ndarray, starts: np.ndarray) -> dict[str, Any]:
    """Missing model steps of one station before filling."""
    missing = np.isnan(values)
    out: dict[str, Any] = {"missing_steps": int(missing.sum()), "gaps": 0, "longest_gap": 0}
    if not missing.any():
        return out
    idx = np.flatnonzero(missing)
    runs = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    longest = max(runs, key=len)
    out.update(
        gaps=len(runs), longest_gap=int(longest.size), longest_gap_start=str(starts[longest[0]])
    )
    return out


def table_checks(
    variable: str,
    matrix: np.ndarray,
    before_fill: np.ndarray,
    stations: list[str],
    years: float,
    opts: QcOptions,
) -> tuple[list[dict[str, Any]], list[str]]:
    """Per-station correlations and the table's warnings (units, neighbours)."""
    warnings: list[str] = []
    per_station: list[dict[str, Any]] = [{} for _ in stations]
    if not opts.enabled:
        return per_station, warnings
    if opts.annual_range is not None and years > 0:
        lo, hi = opts.annual_range
        for i, sid in enumerate(stations):
            annual = float(matrix[i].sum() / years)
            if not lo <= annual <= hi:
                hint = ""
                if annual > 1.5 * hi:
                    hint = " (tenths of mm? check 'scale')"
                warnings.append(
                    f"station {sid}: mean annual {variable} {annual:.0f} mm is outside "
                    f"{lo:g}–{hi:g} mm{hint}"
                )
    if opts.mean_range is not None:
        lo, hi = opts.mean_range
        for i, sid in enumerate(stations):
            mean = float(matrix[i].mean())
            if not lo <= mean <= hi:
                hint = " (kelvin? subtract 273.15)" if 230 < mean < 330 else ""
                warnings.append(
                    f"station {sid}: mean {variable} {mean:.1f} is outside {lo:g}–{hi:g}{hint}"
                )
    if opts.min_correlation is not None and len(stations) > 1:
        r = _correlations(before_fill)
        for i, sid in enumerate(stations):
            row = r[i].copy()
            row[i] = np.nan
            if np.isnan(row).all():
                continue
            j = int(np.nanargmax(row))
            best = float(r[i, j])
            per_station[i]["best_correlation"] = {"station": stations[j], "r": round(best, 3)}
            if best < opts.min_correlation:
                warnings.append(
                    f"station {sid}: best correlation with another station is r = {best:.2f} "
                    f"({stations[j]}), below {opts.min_correlation:g}; check location and timing"
                )
    return per_station, warnings


def _correlations(m: np.ndarray, min_common: int = 30) -> np.ndarray:
    n = m.shape[0]
    r = np.full((n, n), np.nan)
    finite = np.isfinite(m)
    for i in range(n):
        for j in range(i + 1, n):
            both = finite[i] & finite[j]
            if both.sum() < min_common:
                continue
            a, b = m[i, both], m[j, both]
            if a.std() == 0 or b.std() == 0:
                continue
            r[i, j] = r[j, i] = float(np.corrcoef(a, b)[0, 1])
    return r


def write_report(report: dict[str, Any], path: Path) -> Path:
    """A Markdown summary of the QC sections of ``forcing.json``."""
    lines = [
        "# Forcing QC report",
        "",
        f"{report['steps']} steps of {report['dt_hours']} h, "
        f"{report['first_row']} to {report['last_row']}.",
        "",
    ]
    for name, table in report["tables"].items():
        lines += [f"## {name}", ""]
        columns = table.get("columns") or [table]
        lines += [
            "| Station | Values | Invalid | Removed | Suspect | Missing steps | Longest gap "
            "| Filled |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for col in columns:
            qc = col.get("qc", {})
            sus = ", ".join(
                f"{k} {s['count']}" for k, s in qc.get("suspect", {}).items() if s["count"]
            )
            gap = col.get("gaps", {})
            filled = ", ".join(f"{k} {n}" for k, n in col.get("filled", {}).items())
            lines.append(
                f"| {col.get('station', col.get('gauge'))} | {qc.get('values', '')} "
                f"| {qc.get('invalid', {}).get('count', '')} | {qc.get('removed', '')} "
                f"| {sus or '0'} | {gap.get('missing_steps', '')} | {gap.get('longest_gap', '')} "
                f"| {filled or '-'} |"
            )
        lines.append("")
        details = []
        for col in columns:
            qc = col.get("qc", {})
            sid = col.get("station", col.get("gauge"))
            checks = {"invalid": qc.get("invalid", {}), **qc.get("suspect", {})}
            for check, found in checks.items():
                if found.get("count"):
                    details.append(f"- {sid}, {check}: {', '.join(found['first'])}")
            if qc.get("irregular_intervals"):
                details.append(f"- {sid}: {qc['irregular_intervals']} irregular interval(s)")
        if details:
            lines += ["First values found per check:", "", *details, ""]
        warnings = table.get("qc_warnings", [])
        if warnings:
            lines += ["Warnings:", "", *[f"- {w}" for w in warnings], ""]
    from .balance import markdown

    lines += markdown(report.get("water_balance", {}))
    path.write_text("\n".join(lines))
    return path
