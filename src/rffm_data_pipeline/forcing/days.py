"""Which days a file with measured series covers, for the person who has to choose a period."""

from __future__ import annotations

import gzip
import zlib
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from .series import (
    MISSING_TEXT,
    PART_NAMES,
    TIME_NAMES,
    Series,
    _delimiter,
    _split,
    parse_times,
    parts_to_times,
)
from .stations import station_id
from .steps import StepError, infer_interval, resolve_timestamp

SUFFIXES = (".csv", ".txt", ".csv.gz", ".txt.gz")
DAY = np.timedelta64(1, "D")


def is_table(name: str) -> bool:
    return name.lower().endswith(SUFFIXES)


def covered_days(
    path: Path,
    time_column: str | None = None,
    time_format: str | None = None,
    value_column: str = "value",
    missing_values: Sequence[float] = (-9999, -999),
    time_shift_hours: float = 0,
    timestamp: str = "auto",
    station: str | None = None,
    station_column: str = "station",
    layout: str | None = None,
) -> tuple[str, str] | None:
    """The first and the last whole day with a value of ``station``, or None.

    Without ``station`` a value of any station counts. Without ``layout`` it is read from the
    header.

    ``path`` is a table in any layout of :mod:`.series`, or a folder with one per station.
    None means that it is no such table, or has no whole day. The file is read line by line.
    """
    options = (time_column, time_format, value_column, missing_values, station_column, layout)
    try:
        if path.is_dir():
            files = [p for p in sorted(path.iterdir()) if p.suffix.lower() in (".csv", ".txt")]
            if station is not None:  # a file for each station, with its name
                files, station = [p for p in files if station_id(p.stem) == station], None
        else:
            files = [path]
        found = [
            t for file in files if (t := _times_with_values(file, station, *options)) is not None
        ]
        if not found:
            return None
        times = np.unique(np.concatenate(found))
        times += np.timedelta64(round(time_shift_hours * 60), "m")
        series = Series(times, np.zeros(times.size))
        interval = infer_interval(series)
        before = resolve_timestamp(series, interval, timestamp) == "end"
    except (OSError, EOFError, zlib.error, ValueError, StepError):
        return None
    width = np.timedelta64(interval, "m")
    begin, stop = (times[0] - width, times[-1]) if before else (times[0], times[-1] + width)
    first, last = begin.astype("datetime64[D]"), stop.astype("datetime64[D]") - DAY
    if first < begin:  # the day has begun already
        first += DAY
    return (str(first), str(last)) if first <= last else None


def _times_with_values(
    path: Path,
    station: str | None,
    time_column: str | None,
    time_format: str | None,
    value_column: str,
    missing_values: Sequence[float],
    station_column: str,
    layout: str | None,
) -> np.ndarray | None:
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig") as file:
        lines = (line for line in file if line.strip() and not line.lstrip().startswith("#"))
        head = next(lines, None)
        if head is None:
            return None
        delim = _delimiter(head)
        header = [name.lower() for name in _split(head, delim)]
        words = head.lower().split()
        wetspa = layout == "wetspa" or (
            layout is None
            and len(words) > 4
            and words[:2] == ["year", "month"]
            and words[3] == "hour"
        )
        parts = [p for p in PART_NAMES if p in header]
        if wetspa:  # by position, as WetSpa does
            delim, header, parts = None, words, list(PART_NAMES[:4])
            used = [0, 1, 2, 3]
        elif parts[:3] == list(PART_NAMES[:3]) and (time_column or "").lower() not in header:
            used = [header.index(p) for p in parts]
        else:
            names = [time_column.lower()] if time_column else TIME_NAMES
            used, parts = [header.index(n) for n in names if n in header][:1], []
            if not used:
                return None
        value, stations = value_column.lower(), station_column.lower()
        where = None  # the column that names the station of a row
        by_row = layout == "long" or (layout is None and stations in header)
        if value in header and by_row and stations in header:
            columns = [header.index(value)]
            where = header.index(stations) if station is not None else None
        else:
            columns = [i for i in range(len(header)) if i not in used]
            if station is not None:
                # As the readers name them: WetSpa tables count their columns from 1.
                names = _split(head, delim)
                columns = [
                    i
                    for k, i in enumerate(columns, start=1)
                    if (str(k) if wetspa else station_id(names[i])) == station
                ]

        def known(text: str) -> bool:
            text = text.strip()
            if text.lower() in MISSING_TEXT:
                return False
            number = float(text)
            return np.isfinite(number) and number not in missing_values

        found: set[tuple[str, ...]] = set()  # stations share their times
        for line in lines:
            row = line.rstrip("\r\n").split(delim)
            if len(row) < len(header):
                return None
            if where is not None and station_id(row[where].strip()) != station:
                continue
            time = tuple(row[i].strip() for i in used)
            if time not in found and any(known(row[i]) for i in columns):
                found.add(time)
    if not found:
        return None
    columns_of_time = list(zip(*sorted(found), strict=True))
    if parts:
        return parts_to_times(dict(zip(parts, columns_of_time, strict=True)))
    return parse_times(columns_of_time[0], time_format)
