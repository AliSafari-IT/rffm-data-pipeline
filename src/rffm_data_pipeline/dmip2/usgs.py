"""USGS instantaneous discharge (NWIS) for the DMIP2 gauges, as hourly series.

The DMIP2 ``.q01`` files stop in September 2002. USGS instantaneous values (``uv``)
for the DMIP2 outlets start on 1990-10-01, so the whole DMIP2 period (warm-up from
1995-10, verification to 2006-09) can be taken from NWIS. The service is
``https://waterservices.usgs.gov/nwis/iv/`` (RDB text, discharge parameter ``00060``
in ft³/s, local time with a ``tz_cd`` column). Note that waterservices refuses some
cloud networks; it works from a normal connection.

The hourly value at ``t`` is the mean of the readings in ``(t - 1 h, t]`` (UTC),
which is the "end of the hour" convention of the DMIP2 files and AORC. Readings
qualified as ice-affected (``Ice``), equipment malfunction (``Eqp``) or similar
non-numeric codes are dropped.
"""

from __future__ import annotations

import http.client
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from .streamflow import Q01

IV_URL = "https://waterservices.usgs.gov/nwis/iv/"
CFS_TO_CMS = 0.028316846592

# DMIP2 Oklahoma gauges (docs/data-inventory.md): DMIP2 id → USGS site number
GAUGES: dict[str, str] = {
    "talo2": "07196500",
    "sloa4": "07195430",
    "eldo2": "07197000",
    "tifm7": "07189000",
    "bluo2": "07332500",
    "wtto2": "07195500",
    "savoy": "07194800",
    "knso2": "07196000",
    "peach": "07196973",
    "dutch": "07196900",
    "caves": "07194880",
    "elmsp": "07195000",
    "sprin": "07195800",
    "wsilo": "07195865",
    "powel": "07188653",
    "lanag": "07188885",
    "connr": "07332390",
}

# offsets of the USGS time-zone codes from UTC, hours
TZ_OFFSETS = {
    "EST": -5, "EDT": -4, "CST": -6, "CDT": -5, "MST": -7, "MDT": -6,
    "PST": -8, "PDT": -7, "UTC": 0, "GMT": 0,
}  # fmt: skip


class UsgsError(ValueError):
    """An NWIS response could not be read."""


def parse_rdb(text: str) -> tuple[np.ndarray, np.ndarray]:
    """Readings of an NWIS ``iv`` RDB response: UTC times (datetime64[s]) and m³/s."""
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith("#")]
    if not lines:
        return np.array([], dtype="datetime64[s]"), np.array([])
    header = lines[0].split("\t")
    try:
        i_dt, i_tz = header.index("datetime"), header.index("tz_cd")
    except ValueError:
        raise UsgsError("RDB without datetime and tz_cd columns") from None
    value_cols = [i for i, h in enumerate(header) if h.endswith("_00060") and not h.endswith("_cd")]
    if not value_cols:
        raise UsgsError("RDB without a discharge (00060) column")
    i_v = value_cols[0]
    times, values = [], []
    for ln in lines[2:]:  # skip the column-format line
        parts = ln.split("\t")
        if len(parts) <= i_v:
            continue
        try:
            q = float(parts[i_v])
        except ValueError:
            continue  # Ice, Eqp, Ssn, empty
        tz = parts[i_tz].strip()
        if tz not in TZ_OFFSETS:
            raise UsgsError(f"unknown time zone {tz!r}")
        local = datetime.strptime(parts[i_dt].strip(), "%Y-%m-%d %H:%M")
        times.append(local - timedelta(hours=TZ_OFFSETS[tz]))
        values.append(q * CFS_TO_CMS)
    t = np.array(times, dtype="datetime64[s]")
    order = np.argsort(t, kind="stable")
    return t[order], np.array(values)[order]


def hourly(
    times: np.ndarray, values: np.ndarray, start: datetime, end: datetime
) -> tuple[np.ndarray, np.ndarray]:
    """Mean of the readings in each hour ``(t - 1 h, t]`` for ``t`` in ``start..end``."""
    grid = np.arange(
        np.datetime64(start, "h"),
        np.datetime64(end, "h") + np.timedelta64(1, "h"),
        np.timedelta64(1, "h"),
    )
    out = np.full(grid.size, np.nan)
    if times.size:
        # hour index of each reading: ceil to the next full hour
        secs = (times - grid[0].astype("datetime64[s]")).astype(np.int64)
        idx = -((-secs) // 3600)
        ok = (idx >= 0) & (idx < grid.size)
        sums = np.bincount(idx[ok], weights=values[ok], minlength=grid.size)
        n = np.bincount(idx[ok], minlength=grid.size)
        with np.errstate(invalid="ignore", divide="ignore"):
            out = np.where(n > 0, sums / n, np.nan)
    return grid, out


def http_get(url: str, retries: int = 3, timeout: float = 120.0) -> str:
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "rffm-data-pipeline"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as exc:
            if exc.code == 404:  # NWIS: no data in this period
                return ""
            if attempt == retries or exc.code == 403:
                raise UsgsError(f"{url}: HTTP {exc.code}") from None
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, OSError) as exc:
            if attempt == retries:
                raise UsgsError(f"{url}: {exc}") from None
        time.sleep(2**attempt)
    return ""


def from_rdb_files(name: str, folder: str | Path, start: datetime, end: datetime) -> Q01:
    """Hourly discharge of a gauge from saved NWIS responses ``folder/<site>*.rdb``."""
    site = GAUGES.get(name.lower(), name)
    files = sorted(Path(folder).glob(f"{site}*.rdb"))
    if not files:
        raise FileNotFoundError(f"{folder}: no {site}*.rdb files for {name}")
    parts = [parse_rdb(f.read_text(errors="replace")) for f in files]
    t = np.concatenate([p[0] for p in parts])
    v = np.concatenate([p[1] for p in parts])
    t, keep = np.unique(t, return_index=True)
    grid, q = hourly(t, v[keep], start, end)
    label = name.lower() if name.lower() in GAUGES else site
    files_text = ", ".join(f.name for f in files)
    return Q01(label, grid, q, "CMS", [f"USGS {site} instantaneous values ({files_text})"])


def fetch_gauge(
    name: str,
    start: datetime,
    end: datetime,
    get: Callable[[str], str] = http_get,
    raw_dir: Path | None = None,
) -> Q01:
    """Hourly discharge of a DMIP2 gauge (``talo2`` …) or USGS site number, ``start..end``.

    Requests one water year at a time; with ``raw_dir`` the RDB responses are kept.
    """
    site = GAUGES.get(name.lower(), name)
    if not site.isdigit():
        raise ValueError(f"unknown gauge {name!r}; known: {', '.join(GAUGES)}")
    parts_t, parts_v = [], []
    # local time is up to 6 h behind UTC: ask one day around the period
    lo = start - timedelta(days=1)
    while lo <= end:
        hi = min(datetime(lo.year + 1, lo.month, lo.day), end + timedelta(days=1))
        query = urllib.parse.urlencode(
            {
                "format": "rdb",
                "sites": site,
                "parameterCd": "00060",
                "startDT": lo.strftime("%Y-%m-%d"),
                "endDT": hi.strftime("%Y-%m-%d"),
            }
        )
        text = get(f"{IV_URL}?{query}")
        if raw_dir is not None:
            raw_dir.mkdir(parents=True, exist_ok=True)
            (raw_dir / f"{site}_{lo:%Y%m%d}_{hi:%Y%m%d}.rdb").write_text(text)
        t, v = parse_rdb(text)
        parts_t.append(t)
        parts_v.append(v)
        lo = hi + timedelta(days=1)
    t = np.concatenate(parts_t) if parts_t else np.array([], dtype="datetime64[s]")
    v = np.concatenate(parts_v) if parts_v else np.array([])
    t, keep = np.unique(t, return_index=True)
    grid, q = hourly(t, v[keep], start, end)
    label = name.lower() if name.lower() in GAUGES else site
    return Q01(label, grid, q, "CMS", [f"USGS {site} instantaneous values, hourly means"])
