"""Raw station series: read from CSV-like text in four layouts.

``long``
    one row per value: ``station, time, value`` (column names configurable).
``wide``
    one row per time, one column per station named by its id: ``time, 1001, 1002 …``.
``files``
    a folder with one file per station, named ``<id>.csv`` (or ``.txt``): ``time, value``.
``wetspa``
    a WetSpa station table (``year month day hour v1 … vN``); columns are station
    column numbers, re-labelled with the station ids.

Times are ISO 8601 (``2001-05-03``, ``2001-05-03 14:00``, ``2001-05-03T14:00``), a
``time_format`` for :func:`datetime.strptime`, or separate ``year, month, day[, hour[,
minute]]`` columns. Delimiters (tab, comma, semicolon, spaces) are detected from the
header. Empty cells, ``NA``, ``NaN`` and the configured missing values are missing.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

from .stations import station_id

MISSING_TEXT = {"", "na", "nan", "null", "none", "-", "n/a"}
TIME_NAMES = ("time", "datetime", "date", "timestamp")
PART_NAMES = ("year", "month", "day", "hour", "minute")


class SeriesError(ValueError):
    """A series file is unreadable or inconsistent."""


@dataclass
class Series:
    """Values of one station; ``times`` (datetime64[m]) are sorted and unique."""

    times: np.ndarray
    values: np.ndarray

    def __post_init__(self) -> None:
        order = np.argsort(self.times, kind="stable")
        self.times = self.times[order]
        self.values = self.values[order]
        dup = self.times[1:] == self.times[:-1]
        if dup.any():
            raise SeriesError(f"repeated time {self.times[1:][dup][0]}")


def _split(line: str, delim: str | None) -> list[str]:
    return [c.strip() for c in (line.split(delim) if delim else line.split())]


def _delimiter(header: str) -> str | None:
    for delim in ("\t", ",", ";"):
        if delim in header:
            return delim
    return None


def read_rows(path: Path, whitespace: bool = False) -> tuple[list[str], list[list[str]]]:
    """Header names (as written) and rows of a delimited text file; ``#`` lines skipped."""
    import gzip

    opener = gzip.open if Path(path).suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        raise SeriesError(f"{path}: empty")
    delim = None if whitespace else _delimiter(lines[0])
    header = _split(lines[0], delim)
    rows = [_split(ln, delim) for ln in lines[1:]]
    for i, row in enumerate(rows, start=2):
        if len(row) < len(header):
            raise SeriesError(f"{path}: line {i} has {len(row)} fields, header {len(header)}")
    return header, rows


def parse_values(
    texts: Iterable[str], missing_values: Sequence[float] = (), scale: float = 1.0
) -> np.ndarray:
    out = []
    for text in texts:
        t = text.strip()
        if t.lower() in MISSING_TEXT:
            out.append(np.nan)
            continue
        try:
            out.append(float(t))
        except ValueError:
            raise SeriesError(f"not a number: {text!r}") from None
    values = np.array(out, dtype=float)
    for mv in missing_values:
        values[values == mv] = np.nan
    return values * scale


_ISO = re.compile(r"^\d{4}-\d{2}-\d{2}([ T]\d{2}(:\d{2}(:\d{2})?)?)?$")


def parse_times(texts: Sequence[str], time_format: str | None = None) -> np.ndarray:
    """Times as datetime64[m]."""
    if time_format:
        try:
            return np.array(
                [np.datetime64(datetime.strptime(t, time_format), "m") for t in texts],
                dtype="datetime64[m]",
            )
        except ValueError as exc:
            raise SeriesError(f"time does not match {time_format!r}: {exc}") from None
    bad = [t for t in texts if not _ISO.match(t)]
    if bad:
        raise SeriesError(
            f"time {bad[0]!r} is not ISO 8601 (YYYY-MM-DD[ HH[:MM]]); set time_format"
        )
    fixed = []
    for t in texts:
        t = t.replace(" ", "T")
        if len(t) == 13:  # YYYY-MM-DDTHH
            t += ":00"
        fixed.append(t)
    return np.array(fixed, dtype="datetime64[m]")


def parts_to_times(columns: dict[str, Sequence[str]]) -> np.ndarray:
    """Times from ``year, month, day[, hour[, minute]]`` columns (hour may be fractional)."""
    n = len(columns["year"])
    year = np.array([int(float(v)) for v in columns["year"]])
    month = np.array([int(float(v)) for v in columns["month"]])
    day = np.array([int(float(v)) for v in columns["day"]])
    minutes = np.zeros(n)
    if "hour" in columns:
        minutes += np.array([float(v) for v in columns["hour"]]) * 60
    if "minute" in columns:
        minutes += np.array([float(v) for v in columns["minute"]])
    texts = [f"{y:04d}-{m:02d}-{d:02d}" for y, m, d in zip(year, month, day, strict=True)]
    try:
        dates = np.array(texts, dtype="datetime64[m]")
    except ValueError:
        for i, text in enumerate(texts):
            try:
                np.datetime64(text)
            except ValueError:
                raise SeriesError(f"data row {i + 1}: no such date {text}") from None
        raise
    return dates + np.rint(minutes).astype("timedelta64[m]")


def _times(header: list[str], rows: list[list[str]], time_column: str | None, time_format):
    """Times of the rows and the header indices used for them (names in any case)."""
    header = [h.lower() for h in header]
    if all(p in header for p in PART_NAMES[:3]) and not (time_column and time_column in header):
        used = [header.index(p) for p in PART_NAMES if p in header]
        cols = {p: [r[header.index(p)] for r in rows] for p in PART_NAMES if p in header}
        return parts_to_times(cols), used
    names = [time_column.lower()] if time_column else list(TIME_NAMES)
    for name in names:
        if name in header:
            i = header.index(name)
            return parse_times([r[i] for r in rows], time_format), [i]
    raise SeriesError(f"no time column ({', '.join(names)} or year, month, day) in {header}")


def read_long(
    path: Path,
    station_column: str = "station",
    time_column: str | None = None,
    value_column: str = "value",
    time_format: str | None = None,
    missing_values: Sequence[float] = (),
    scale: float = 1.0,
) -> dict[str, Series]:
    header, rows = read_rows(path)
    lower = [h.lower() for h in header]
    for name in (station_column, value_column):
        if name.lower() not in lower:
            raise SeriesError(f"{path}: no column {name!r} in {header}")
    si, vi = lower.index(station_column.lower()), lower.index(value_column.lower())
    try:
        times, _ = _times(header, rows, time_column, time_format)
        values = parse_values([r[vi] for r in rows], missing_values, scale)
    except SeriesError as exc:
        raise SeriesError(f"{path}: {exc}") from None
    ids = np.array([station_id(r[si]) for r in rows])
    out = {}
    for sid in dict.fromkeys(ids):
        m = ids == sid
        try:
            out[sid] = Series(times[m], values[m])
        except SeriesError as exc:
            raise SeriesError(f"{path}, station {sid}: {exc}") from None
    return out


def read_wide(
    path: Path,
    time_column: str | None = None,
    time_format: str | None = None,
    missing_values: Sequence[float] = (),
    scale: float = 1.0,
) -> dict[str, Series]:
    """One series per non-time column, keyed by the column name."""
    header, rows = read_rows(path)
    try:
        times, used = _times(header, rows, time_column, time_format)
    except SeriesError as exc:
        raise SeriesError(f"{path}: {exc}") from None
    out = {}
    for i, name in enumerate(header):
        if i in used:
            continue
        try:
            values = parse_values([r[i] for r in rows], missing_values, scale)
            out[station_id(name)] = Series(times.copy(), values)
        except SeriesError as exc:
            raise SeriesError(f"{path}, column {name}: {exc}") from None
    if not out:
        raise SeriesError(f"{path}: no station columns")
    return out


def read_files(
    folder: Path,
    time_column: str | None = None,
    time_format: str | None = None,
    missing_values: Sequence[float] = (),
    scale: float = 1.0,
) -> dict[str, Series]:
    """A folder of ``<station id>.csv|.txt`` files with a time and a value column."""
    out = {}
    files = sorted(p for p in folder.iterdir() if p.suffix.lower() in (".csv", ".txt"))
    if not files:
        raise SeriesError(f"{folder}: no .csv or .txt files")
    for path in files:
        series = read_wide(path, time_column, time_format, missing_values, scale)
        if len(series) != 1:
            raise SeriesError(f"{path}: expected one value column, found {len(series)}")
        out[station_id(path.stem)] = next(iter(series.values()))
    return out


def read_wetspa(
    path: Path,
    column_ids: dict[int, str] | None = None,
    missing_values: Sequence[float] = (),
    scale: float = 1.0,
) -> dict[str, Series]:
    """A WetSpa station table; column k becomes the station whose column number is k.

    As in the WetSpa core, the columns are taken by position (legacy headers vary, e.g.
    ``year month date hour``): year, month, day, hour, then the stations, separated by
    any mix of tabs and spaces.
    """
    header, rows = read_rows(path, whitespace=True)
    if len(header) < 5:
        raise SeriesError(f"{path}: a WetSpa table has year, month, day, hour and stations")
    times = parts_to_times({p: [r[i] for r in rows] for i, p in enumerate(PART_NAMES[:4])})
    out = {}
    for k in range(1, len(header) - 3):
        values = parse_values([r[3 + k] for r in rows], missing_values, scale)
        sid = (column_ids or {}).get(k, str(k))
        out[sid] = Series(times.copy(), values)
    return out


def read_series(path: str | Path, layout: str, **options) -> dict[str, Series]:
    """Series per station id from ``path`` in ``layout`` (long, wide, files, wetspa)."""
    path = Path(path)
    if not path.exists():
        raise SeriesError(f"no series {path}")
    readers = {"long": read_long, "wide": read_wide, "files": read_files, "wetspa": read_wetspa}
    if layout not in readers:
        raise SeriesError(f"unknown layout {layout!r}; use one of {', '.join(readers)}")
    if (layout == "files") != path.is_dir():
        raise SeriesError(f"{path}: layout 'files' needs a folder, the others a file")
    return readers[layout](path, **options)
