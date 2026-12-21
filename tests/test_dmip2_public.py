"""DMIP2 basins on public data: AORC, USGS discharge, NLDI boundaries, 3DEP tiles."""

from __future__ import annotations

import csv
import json
from datetime import datetime

import numpy as np
import pytest

zstandard = pytest.importorskip("zstandard")

from rffm_data_pipeline.cli import main  # noqa: E402
from rffm_data_pipeline.dmip2 import aorc, basins, dem, usgs  # noqa: E402
from rffm_data_pipeline.dmip2.hrap import lonlat_to_hrap  # noqa: E402
from rffm_data_pipeline.dmip2.precip import hrap_cells  # noqa: E402

# --- a fake AORC store: 0.01° cells over 35.0-35.4 N, 95.0-94.6 W, two years ------------

LAT = np.round(np.arange(35.005, 35.4, 0.01), 3)
LON = np.round(np.arange(-94.995, -94.6, 0.01), 3)
CHUNK = (6, 16, 16)


def _z(arr: np.ndarray) -> bytes:
    return zstandard.ZstdCompressor().compress(np.ascontiguousarray(arr).tobytes())


def _store(years=(2000, 2001), hours=12, missing_chunk=None) -> dict[str, bytes]:
    store: dict[str, bytes] = {}
    for year in years:
        if year == years[0]:
            start = np.datetime64(f"{year}-12-31T13", "s")
        else:
            start = np.datetime64(f"{year}-01-01T01", "s")
        t = (start + np.arange(hours) * np.timedelta64(1, "h")).astype(np.int64).astype("<f8")
        shape = (hours, LAT.size, LON.size)
        meta = {
            "latitude/.zarray": {"shape": [LAT.size], "chunks": [LAT.size], "dtype": "<f8"},
            "longitude/.zarray": {"shape": [LON.size], "chunks": [LON.size], "dtype": "<f8"},
            "time/.zarray": {"shape": [hours], "chunks": [5], "dtype": "<f8"},
        }
        for var, value in (("APCP_surface", 15), ("TMP_2maboveground", 2932)):
            meta[f"{var}/.zarray"] = {
                "shape": list(shape),
                "chunks": list(CHUNK),
                "dtype": "<i2",
                "fill_value": -32767,
            }
            meta[f"{var}/.zattrs"] = {"scale_factor": 0.1, "missing_value": -32767}
            data = np.full(shape, value, dtype="<i2")
            data[:, :, 0] = -32767  # a missing column
            if var == "APCP_surface":
                data += np.arange(hours, dtype="<i2")[:, None, None] * (data > 0)
            for ti in range(-(-hours // CHUNK[0])):
                for yi in range(-(-LAT.size // CHUNK[1])):
                    for xi in range(-(-LON.size // CHUNK[2])):
                        if (var, year, ti, yi, xi) == missing_chunk:
                            continue
                        block = np.full(CHUNK, -32767, dtype="<i2")
                        part = data[
                            ti * CHUNK[0] : (ti + 1) * CHUNK[0],
                            yi * CHUNK[1] : (yi + 1) * CHUNK[1],
                            xi * CHUNK[2] : (xi + 1) * CHUNK[2],
                        ]
                        block[: part.shape[0], : part.shape[1], : part.shape[2]] = part
                        store[f"{year}.zarr/{var}/{ti}.{yi}.{xi}"] = _z(block)
        store[f"{year}.zarr/.zmetadata"] = json.dumps({"metadata": meta}).encode()
        store[f"{year}.zarr/latitude/0"] = _z(LAT.astype("<f8"))
        store[f"{year}.zarr/longitude/0"] = _z(LON.astype("<f8"))
        for c in range(-(-hours // 5)):
            store[f"{year}.zarr/time/{c}"] = _z(t[c * 5 : (c + 1) * 5])
    return store


def _window():
    hx, hy = lonlat_to_hrap(np.array([-94.95, -94.65]), np.array([35.05, 35.35]))
    return int(hx.min()), int(hy.min()), int(hx.max()), int(hy.max())


def test_aorc_hourly_means_across_the_year_boundary(tmp_path):
    store = _store()
    report = aorc.convert_aorc(
        tmp_path, _window(), datetime(2000, 12, 31, 22), datetime(2001, 1, 1, 3),
        fetch=store.get, workers=2,
    )  # fmt: skip
    rows = list(csv.reader((tmp_path / "precip_hrap.csv").open()))
    assert [r[0] for r in rows[1:]] == [
        "2000-12-31T22:00", "2000-12-31T23:00", "2001-01-01T00:00",
        "2001-01-01T01:00", "2001-01-01T02:00", "2001-01-01T03:00",
    ]  # fmt: skip
    # 2000 store: hour k (from 13:00) holds 1.5 + 0.1 k mm; 22:00 is k = 9
    assert float(rows[1][1]) == pytest.approx(2.4)
    assert float(rows[4][1]) == pytest.approx(1.5)  # 2001 store, k = 0
    temps = list(csv.reader((tmp_path / "temperature_hrap.csv").open()))
    assert float(temps[1][1]) == pytest.approx(293.2 - 273.15, abs=0.06)
    assert report["variables"]["precipitation"]["hours_missing"] == 0
    assert report["aorc_cells_per_hrap_cell"]["max"] > 10
    layer = json.loads((tmp_path / "stations_hrap.geojson").read_text())
    assert [f["properties"]["ID"] for f in layer["features"]] == rows[0][1:]


def test_aorc_missing_hours_and_chunks(tmp_path):
    store = _store(missing_chunk=("APCP_surface", 2001, 0, 0, 0))
    aorc.convert_aorc(
        tmp_path, _window(), datetime(2001, 1, 1, 1), datetime(2001, 1, 1, 14),
        variables=("precipitation",), fetch=store.get,
    )  # fmt: skip
    rows = list(csv.reader((tmp_path / "precip_hrap.csv").open()))
    assert len(rows) == 1 + 14
    assert rows[-1][1:] == [""] * (len(rows[0]) - 1)  # past the end of the store
    assert not (tmp_path / "temperature_hrap.csv").exists()


def test_aorc_keeps_only_selected_cells(tmp_path):
    window = _window()
    hx, hy, names = hrap_cells(window)
    keep = np.zeros(hx.size, dtype=bool)
    keep[[0, 2]] = True
    store = _store()
    aorc.convert_aorc(
        tmp_path, window, datetime(2001, 1, 1, 1), datetime(2001, 1, 1, 2),
        variables=("precipitation",), fetch=store.get, keep=keep,
    )  # fmt: skip
    rows = list(csv.reader((tmp_path / "precip_hrap.csv").open()))
    assert rows[0][1:] == [names[0], names[2]]


def test_aorc_rejects_unknown_variables(tmp_path):
    with pytest.raises(ValueError):
        aorc.convert_aorc(
            tmp_path, _window(), datetime(2001, 1, 1), datetime(2001, 1, 2), ("wind",)
        )


# --- USGS -----------------------------------------------------------------------------

RDB = """# comment
agency_cd\tsite_no\tdatetime\ttz_cd\t12345_00060\t12345_00060_cd
5s\t15s\t20d\t6s\t14n\t10s
USGS\t07197000\t1996-01-01 17:15\tCST\t100\tA
USGS\t07197000\t1996-01-01 17:45\tCST\t200\tA
USGS\t07197000\t1996-01-01 18:00\tCST\t300\tA
USGS\t07197000\t1996-01-01 18:30\tCST\tIce\tA
USGS\t07197000\t1996-07-01 12:00\tCDT\t50\tA
"""


def test_parse_rdb_converts_to_utc_and_cms():
    t, q = usgs.parse_rdb(RDB)
    assert str(t[0]) == "1996-01-01T23:15:00"  # CST is UTC-6
    assert str(t[-1]) == "1996-07-01T17:00:00"  # CDT is UTC-5
    assert q[0] == pytest.approx(100 * 0.0283168, rel=1e-5)
    assert t.size == 4  # "Ice" dropped


def test_hourly_means_cover_the_hour_ending_at_t():
    t, q = usgs.parse_rdb(RDB)
    grid, h = usgs.hourly(t, q, datetime(1996, 1, 1, 23), datetime(1996, 1, 2, 1))
    assert [str(g) for g in grid] == ["1996-01-01T23", "1996-01-02T00", "1996-01-02T01"]
    assert np.isnan(h[0])
    # 23:15, 23:45 and 00:00 fall in (23:00, 00:00]
    assert h[1] == pytest.approx(200 * 0.0283168, rel=1e-5)
    assert np.isnan(h[2])


def test_fetch_gauge_and_rdb_files(tmp_path):
    urls = []

    def get(url):
        urls.append(url)
        return RDB

    q = usgs.fetch_gauge("eldo2", datetime(1996, 1, 1, 1), datetime(1996, 1, 3), get, tmp_path)
    assert "sites=07197000" in urls[0]
    assert q.name == "eldo2" and np.nanmax(q.values) > 0
    q2 = usgs.from_rdb_files("eldo2", tmp_path, datetime(1996, 1, 1, 1), datetime(1996, 1, 3))
    np.testing.assert_array_equal(q.values, q2.values)
    with pytest.raises(ValueError):
        usgs.fetch_gauge("nile", datetime(1996, 1, 1), datetime(1996, 1, 2), get)


# --- boundaries and DEM tiles ---------------------------------------------------------


def _square(tmp_path):
    ring = [[-94.9, 35.1], [-94.7, 35.1], [-94.7, 35.3], [-94.9, 35.3], [-94.9, 35.1]]
    path = tmp_path / "b.geojson"
    feature = {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [ring]}}
    path.write_text(json.dumps({"type": "FeatureCollection", "features": [feature]}))
    return path


def test_points_in_rings_and_cells_touching(tmp_path):
    rings = basins.read_boundary(_square(tmp_path))
    inside = basins.points_in_rings(np.array([-94.8, -94.6]), np.array([35.2, 35.2]), rings)
    assert inside.tolist() == [True, False]
    window = basins.window_of_boundary(rings)
    keep = basins.cells_touching(window, rings)
    assert keep.any()
    # a window grown by one cell all round gains no cells
    x0, y0, x1, y1 = window
    big = basins.cells_touching((x0 - 1, y0 - 1, x1 + 1, y1 + 1), rings)
    assert big.sum() == keep.sum()


def test_dem_tile_names():
    assert dem.tile_names(-95.1, 35.6, -93.6, 37.1)[:2] == ["n36w096", "n36w095"]
    assert len(dem.tile_names(-95.1, 35.6, -93.6, 37.1)) == 9
    assert dem.tile_url("n36w095").endswith("/n36w095/USGS_1_n36w095.tif")


def test_cli_usgs_from_rdb_and_aorc_window(tmp_path, monkeypatch):
    (tmp_path / "rdb").mkdir()
    (tmp_path / "rdb" / "07197000_x.rdb").write_text(RDB)
    args = ["dmip2", "usgs", "eldo2", "-o", str(tmp_path / "q.csv"), "--rdb-dir"]
    period = ["--start", "1996-01-01T01:00", "--end", "1996-01-03T00:00"]
    assert main([*args, str(tmp_path / "rdb"), *period]) == 0
    assert (tmp_path / "q.csv").read_text().startswith("time,eldo2")

    store = _store()
    monkeypatch.setattr(aorc, "http_fetch", store.get)
    out = tmp_path / "aorc"
    cmd = ["dmip2", "aorc", "-o", str(out), "--boundary", str(_square(tmp_path))]
    assert main([*cmd, "--start", "2001-01-01T01:00", "--end", "2001-01-01T02:00"]) == 0
    report = json.loads((out / "aorc.json").read_text())
    assert report["cells_selected_by_boundary"] is True
