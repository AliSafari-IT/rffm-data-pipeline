"""NOAA AORC hourly forcing (Analysis of Record for Calibration) averaged onto HRAP cells.

AORC v1.1 is a 1 km (1/120°), hourly analysis of precipitation, temperature and the
other surface forcings for CONUS from 1979 on, made for calibrating the National Water
Model. NOAA publishes it as one Zarr store per year on AWS (open data, no account):
``https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/<year>.zarr``. Each variable is an
int16 array ``(time, latitude, longitude)`` with a ``scale_factor`` and
``-32767`` missing, cut into zstd-compressed chunks of 144 hours x 128 x 256 cells;
latitudes run south to north and are cell centres. ``time`` is the end of the hour,
so ``APCP_surface`` at 01:00 is the precipitation of 00:00-01:00 UTC.

Only the chunks over the requested window are fetched. Every AORC cell whose centre
lies in an HRAP cell of the window counts towards that cell's mean (about 18 AORC cells
per HRAP cell over Oklahoma), giving the same 4 km layout as the DMIP2 radar
precipitation, so the station layer and the rest of the chain are those of
:mod:`.precip`.
"""

from __future__ import annotations

import http.client
import json
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from .hrap import hrap_to_lonlat, lonlat_to_hrap
from .precip import hrap_cells, write_stations

BASE = "https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com"

# name → (AORC variable, output file, conversion of the scaled value)
VARIABLES: dict[str, tuple[str, str, Callable[[np.ndarray], np.ndarray]]] = {
    "precipitation": ("APCP_surface", "precip_hrap.csv", lambda v: v),  # kg/m² = mm
    "temperature": ("TMP_2maboveground", "temperature_hrap.csv", lambda v: v - 273.15),
}

Fetch = Callable[[str], bytes | None]


class AorcError(RuntimeError):
    """AORC data could not be read."""


def _zstd_decompress(data: bytes) -> bytes:
    try:  # Python 3.14+
        from compression import zstd  # type: ignore[import-not-found]

        return zstd.decompress(data)
    except ImportError:
        pass
    try:
        import zstandard
    except ImportError:
        raise AorcError(
            "reading AORC needs zstd: pip install 'rffm-data-pipeline[aorc]' (zstandard)"
        ) from None
    return zstandard.ZstdDecompressor().decompressobj().decompress(data)


def http_fetch(key: str, base: str = BASE, retries: int = 3, timeout: float = 60.0):
    """Bytes of ``base/key``; ``None`` if the object does not exist (an all-missing chunk)."""
    url = f"{base}/{key}"
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "rffm-data-pipeline"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as exc:
            if exc.code in (403, 404):  # S3 answers 403 for a missing key without list rights
                return None
            if attempt == retries:
                raise AorcError(f"{url}: HTTP {exc.code}") from None
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, OSError) as exc:
            if attempt == retries:
                raise AorcError(f"{url}: {exc}") from None
        time.sleep(2**attempt)
    return None


class AorcYear:
    """The metadata and coordinates of one yearly AORC store."""

    def __init__(self, year: int, fetch: Fetch):
        self.year = year
        self.fetch = fetch
        raw = fetch(f"{year}.zarr/.zmetadata")
        if raw is None:
            raise AorcError(f"no AORC store for {year}")
        self.meta = json.loads(raw)["metadata"]
        self.latitude = self._coordinate("latitude")
        self.longitude = self._coordinate("longitude")
        seconds = self._coordinate("time")
        self.times = (np.rint(seconds).astype(np.int64)).astype("datetime64[s]")

    def array_meta(self, var: str) -> dict:
        try:
            return self.meta[f"{var}/.zarray"]
        except KeyError:
            raise AorcError(f"{self.year}: no variable {var}") from None

    def _coordinate(self, name: str) -> np.ndarray:
        meta = self.array_meta(name)
        (n,), (chunk,) = meta["shape"], meta["chunks"]
        parts = []
        for c in range((n + chunk - 1) // chunk):
            raw = self.fetch(f"{self.year}.zarr/{name}/{c}")
            if raw is None:
                raise AorcError(f"{self.year}: missing {name} chunk {c}")
            parts.append(np.frombuffer(_zstd_decompress(raw), dtype=meta["dtype"]))
        return np.concatenate(parts)[:n].astype(np.float64)

    def chunk(self, var: str, t: int, y: int, x: int) -> np.ndarray:
        """One chunk as int16 ``(time, lat, lon)``, full chunk shape, -32767 missing."""
        meta = self.array_meta(var)
        raw = self.fetch(f"{self.year}.zarr/{var}/{t}.{y}.{x}")
        shape = tuple(meta["chunks"])
        if raw is None:
            return np.full(shape, meta.get("fill_value", -32767), dtype=np.int16)
        arr = np.frombuffer(_zstd_decompress(raw), dtype=meta["dtype"])
        if arr.size != np.prod(shape):
            raise AorcError(f"{self.year} {var} chunk {t}.{y}.{x}: {arr.size} values")
        return arr.reshape(shape)

    def scale(self, var: str) -> tuple[float, int]:
        attrs = self.meta.get(f"{var}/.zattrs", {})
        return float(attrs.get("scale_factor", 1.0)), int(attrs.get("missing_value", -32767))


def _cell_map(year: AorcYear, window: tuple[int, int, int, int]):
    """AORC rows and columns in the window, and the HRAP cell index of each AORC cell."""
    x0, y0, x1, y1 = window
    nx = x1 - x0 + 1
    corners_x = np.array([x0, x1 + 1, x0, x1 + 1])
    corners_y = np.array([y0, y0, y1 + 1, y1 + 1])
    clon, clat = hrap_to_lonlat(corners_x, corners_y)
    # the HRAP window is not a lon/lat rectangle: take a margin, then test each cell
    pad = 0.1
    rows = np.flatnonzero((year.latitude >= clat.min() - pad) & (year.latitude <= clat.max() + pad))
    cols = np.flatnonzero(
        (year.longitude >= clon.min() - pad) & (year.longitude <= clon.max() + pad)
    )
    if rows.size == 0 or cols.size == 0:
        raise AorcError("the window lies outside the AORC domain")
    lon, lat = np.meshgrid(year.longitude[cols], year.latitude[rows])
    hx, hy = lonlat_to_hrap(lon, lat)
    hx, hy = np.floor(hx).astype(np.int64), np.floor(hy).astype(np.int64)
    inside = (hx >= x0) & (hx <= x1) & (hy >= y0) & (hy <= y1)
    index = np.where(inside, (hy - y0) * nx + (hx - x0), -1)
    return rows, cols, index


def _block(year: AorcYear, var: str, t: int, rows, cols, pool) -> np.ndarray:
    """Values of time chunk ``t`` over ``rows`` x ``cols`` (int16)."""
    meta = year.array_meta(var)
    ct, cy, cx = meta["chunks"]
    ys = range(rows[0] // cy, rows[-1] // cy + 1)
    xs = range(cols[0] // cx, cols[-1] // cx + 1)
    keys = [(y, x) for y in ys for x in xs]
    chunks = dict(zip(keys, pool.map(lambda k: year.chunk(var, t, *k), keys), strict=True))
    big = np.empty((ct, len(ys) * cy, len(xs) * cx), dtype=np.int16)
    for (y, x), arr in chunks.items():
        big[:, (y - ys[0]) * cy : (y - ys[0] + 1) * cy, (x - xs[0]) * cx : (x - xs[0] + 1) * cx] = (
            arr
        )
    r = rows - ys[0] * cy
    c = cols - xs[0] * cx
    return big[:, r[0] : r[-1] + 1, c[0] : c[-1] + 1]


def _fmt(v: float, digits: int) -> str:
    if np.isnan(v):
        return ""
    text = f"{v:.{digits}f}".rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


def convert_aorc(
    output: str | Path,
    window: tuple[int, int, int, int],
    start: datetime,
    end: datetime,
    variables: tuple[str, ...] = ("precipitation", "temperature"),
    lonlat: bool = False,
    fetch: Fetch | None = None,
    workers: int = 8,
    keep: np.ndarray | None = None,
) -> dict:
    """Write AORC hourly series per HRAP cell of ``window`` for ``start``..``end``.

    ``start`` and ``end`` are end-of-hour times (UTC), inclusive. Writes
    ``precip_hrap.csv`` (mm per hour) and/or ``temperature_hrap.csv`` (°C, hourly
    mean), the station layer ``stations_hrap.geojson`` and ``aorc.json``. ``keep``
    limits the series to some cells of the window (a basin, see :mod:`.basins`).
    """
    fetch = fetch or http_fetch
    for name in variables:
        if name not in VARIABLES:
            raise ValueError(f"unknown variable {name!r}; known: {', '.join(VARIABLES)}")
    if end < start:
        raise ValueError("end is before start")
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    hx, hy, names = hrap_cells(window, keep)
    ncell = hx.size
    nwin = (window[2] - window[0] + 1) * (window[3] - window[1] + 1)
    position = np.arange(nwin) if keep is None else np.where(keep, np.cumsum(keep) - 1, -1)

    files = {n: open(out / VARIABLES[n][1], "w", encoding="ascii", newline="\n") for n in variables}
    for fh in files.values():
        fh.write(",".join(["time", *names]) + "\n")
    empty = "," * (ncell - 1)
    expected = start
    stats = {n: {"hours": 0, "hours_missing": 0, "sum": np.zeros(ncell)} for n in variables}
    aorc_cells = None
    chunks_read = 0

    def write_missing(until: datetime) -> None:
        nonlocal expected
        while expected < until:
            stamp = expected.strftime("%Y-%m-%dT%H:00")
            for n, fh in files.items():
                fh.write(f"{stamp},{empty}\n")
                stats[n]["hours_missing"] += 1
            expected += timedelta(hours=1)

    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            # the hour ending at 00:00 on 1 January belongs to the previous year's store
            for y in range(start.year - (start.month == 1 and start.day == 1), end.year + 1):
                try:
                    year = AorcYear(y, fetch)
                except AorcError:
                    continue
                if aorc_cells is None:
                    rows, cols, index = _cell_map(year, window)
                    flat = index.ravel()
                    flat = np.where(flat >= 0, position[np.maximum(flat, 0)], -1)
                    valid_map = flat >= 0
                    counts = np.bincount(flat[valid_map], minlength=ncell)
                    aorc_cells = int(valid_map.sum())
                times = year.times.astype(datetime)
                sel = np.flatnonzero(
                    (year.times >= np.datetime64(start)) & (year.times <= np.datetime64(end))
                )
                if sel.size == 0:
                    continue
                for name in variables:
                    var = VARIABLES[name][0]
                    year.array_meta(var)
                ct = year.array_meta(VARIABLES[variables[0]][0])["chunks"][0]
                for t in range(sel[0] // ct, sel[-1] // ct + 1):
                    hours = sel[(sel >= t * ct) & (sel < (t + 1) * ct)]
                    blocks = {}
                    for name in variables:
                        var, _, convert = VARIABLES[name]
                        raw = _block(year, var, t, rows, cols, pool)
                        chunks_read += 1
                        scale, missing = year.scale(var)
                        blocks[name] = (raw, scale, missing, convert)
                    for h in hours:
                        when = times[h]
                        write_missing(when)
                        if when < expected:  # duplicate hour across stores
                            continue
                        stamp = when.strftime("%Y-%m-%dT%H:00")
                        for name, (raw, scale, missing, convert) in blocks.items():
                            v = raw[h - t * ct].ravel()
                            ok = valid_map & (v != missing)
                            sums = np.bincount(flat[ok], weights=v[ok] * scale, minlength=ncell)
                            n = np.bincount(flat[ok], minlength=ncell)
                            with np.errstate(invalid="ignore", divide="ignore"):
                                mean = convert(np.where(n > 0, sums / n, np.nan))
                            digits = 2 if name == "precipitation" else 1
                            files[name].write(
                                stamp + "," + ",".join(_fmt(m, digits) for m in mean) + "\n"
                            )
                            stats[name]["hours"] += 1
                            stats[name]["sum"] += np.nan_to_num(mean)
                        expected = when + timedelta(hours=1)
            write_missing(end + timedelta(hours=1))
    finally:
        for fh in files.values():
            fh.close()
    if aorc_cells is None:
        raise AorcError(f"no AORC data for {start.year}-{end.year}")

    write_stations(out / "stations_hrap.geojson", hx, hy, lonlat)
    hours_total = int((end - start) / timedelta(hours=1)) + 1
    report = {
        "source": BASE,
        "window": dict(zip(("x0", "y0", "x1", "y1"), window, strict=True), cells=int(ncell)),
        "cells_selected_by_boundary": keep is not None,
        "start": start.strftime("%Y-%m-%dT%H:00"),
        "end": end.strftime("%Y-%m-%dT%H:00"),
        "hours": hours_total,
        "aorc_cells": aorc_cells,
        "aorc_cells_per_hrap_cell": {
            "min": int(counts.min()),
            "max": int(counts.max()),
            "mean": round(float(counts.mean()), 1),
        },
        "chunk_blocks_read": chunks_read,
        "variables": {
            n: {
                "file": VARIABLES[n][1],
                "hours_written": s["hours"],
                "hours_missing": s["hours_missing"],
                "mean_total" if n == "precipitation" else "mean_value": round(
                    float(s["sum"].mean() / (1 if n == "precipitation" else max(s["hours"], 1))), 2
                ),
            }
            for n, s in stats.items()
        },
        "coordinates": "lon/lat degrees" if lonlat else "HRAP metres",
    }
    (out / "aorc.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
