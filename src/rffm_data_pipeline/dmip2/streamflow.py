"""Reader for the DMIP2 hourly streamflow files (``<gauge>.q01``, NWS "ORMS" text).

Lines starting with ``$`` are comments, then two header lines (the first starts with
``USGS`` or ``ORMS OUTPUTS``)::

     USGS         QIN  L3/T CMS  1    BASIN
    10  1995  9   2002  1   F13.2

(data type ``QIN`` instantaneous discharge in ``CMS`` m³/s, first month/year, last
month/year, step in hours, Fortran format), then one line per value::

    BASIN      11095   1         3.17

with the date as ``ddmmyy`` (leading zeros dropped) and the hour 1..24 of that UTC
day. Each value is the discharge at the *end* of that hour, so hour 24 is midnight of
the next day. ``-999`` (any negative value) is missing.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np


class StreamflowError(ValueError):
    """A ``.q01`` file is unreadable."""


@dataclass
class Q01:
    """An hourly streamflow series: ``times`` end of each hour (UTC), ``values`` m³/s."""

    name: str
    times: np.ndarray  # datetime64[h]
    values: np.ndarray  # float, NaN missing
    units: str = "CMS"
    comments: list[str] = field(default_factory=list)

    @property
    def usgs_id(self) -> str | None:
        for line in self.comments:
            if "STATION ID IS" in line.upper():
                token = line.split(":", 1)[-1].split()[0]
                return token.lstrip("U").split(".")[0]
        return None


def _open_text(path: Path) -> list[str]:
    data = path.read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode("latin-1").splitlines()


def _year(yy: int) -> int:
    return 1900 + yy if yy >= 50 else 2000 + yy


def read_q01(path: str | Path, name: str | None = None) -> Q01:
    """Read a DMIP2 ``.q01`` streamflow file (plain or gzipped)."""
    path = Path(path)
    if name is None:
        name = path.name.split(".")[0].lower()
    comments: list[str] = []
    header: list[str] = []
    times: list[datetime] = []
    values: list[float] = []
    for lineno, line in enumerate(_open_text(path), 1):
        if not line.strip():
            continue
        if line.startswith("$"):
            comments.append(line[1:].strip())
            continue
        if len(header) < 2:
            header.append(line)
            continue
        parts = line.split()
        try:
            code, hour, value = int(parts[1]), int(parts[2]), float(parts[3])
        except (IndexError, ValueError):
            raise StreamflowError(f"{path}:{lineno}: cannot read {line!r}") from None
        day, month, yy = code // 10000, code // 100 % 100, code % 100
        if not (1 <= hour <= 24 and 1 <= month <= 12 and 1 <= day <= 31):
            raise StreamflowError(f"{path}:{lineno}: bad date or hour in {line!r}")
        try:
            t = datetime(_year(yy), month, day) + timedelta(hours=hour)
        except ValueError:
            raise StreamflowError(f"{path}:{lineno}: bad date in {line!r}") from None
        times.append(t)
        values.append(value if value >= 0 else np.nan)
    if len(header) < 2:
        raise StreamflowError(f"{path}: missing the two header lines")
    tokens = header[0].upper().split()
    units = tokens[tokens.index("L3/T") + 1] if "L3/T" in tokens[:-1] else "?"
    if units != "CMS":
        raise StreamflowError(f"{path}: units {units}, expected CMS (m³/s)")
    if not times:
        raise StreamflowError(f"{path}: no data")
    t = np.array(times, dtype="datetime64[h]")
    if np.any(np.diff(t) <= np.timedelta64(0, "h")):
        raise StreamflowError(f"{path}: times are not increasing")
    return Q01(name, t, np.array(values), units, comments)


def write_wide_csv(path: str | Path, series: list[Q01]) -> Path:
    """Write gauges side by side: ``time`` (end of hour, ISO) and one column per gauge.

    Missing values are empty. This is the ``wide`` layout of ``rffm-maps forcing``.
    """
    start = min(s.times[0] for s in series)
    end = max(s.times[-1] for s in series)
    times = np.arange(start, end + np.timedelta64(1, "h"), np.timedelta64(1, "h"))
    table = np.full((times.size, len(series)), np.nan)
    for k, s in enumerate(series):
        idx = ((s.times - start) // np.timedelta64(1, "h")).astype(np.int64)
        table[idx, k] = s.values
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(",".join(["time", *(s.name for s in series)]) + "\n")
        for t, row in zip(times.astype(str), table, strict=True):
            cells = ("" if np.isnan(v) else f"{v:.6g}" for v in row)
            fh.write(f"{t[:13]}:00," + ",".join(cells) + "\n")
    return path
