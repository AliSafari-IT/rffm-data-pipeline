"""DMIP2 Oklahoma import: HRAP, xmrg, streamflow, soils, precipitation and the CLI."""

from __future__ import annotations

import csv
import json
import tarfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.cli import main
from rffm_data_pipeline.dmip2 import catalogue
from rffm_data_pipeline.dmip2.hrap import (
    hrap_to_lonlat,
    hrap_to_xy,
    lonlat_to_hrap,
    window_of_bbox,
    xy_to_hrap,
)
from rffm_data_pipeline.dmip2.precip import convert_precip, window_for
from rffm_data_pipeline.dmip2.soils import convert_soil
from rffm_data_pipeline.dmip2.streamflow import StreamflowError, read_q01, write_wide_csv
from rffm_data_pipeline.dmip2.xmrg import (
    XmrgError,
    decompress_z,
    parse_xmrg,
    read_xmrg,
    write_xmrg,
    xmrg_time,
)
from rffm_data_pipeline.forcing.stations import read_stations
from rffm_data_pipeline.maps.grid import read_ascii

DATA = Path(__file__).parent / "data" / "dmip2"


# --- HRAP -----------------------------------------------------------------------------


def test_hrap_origin_and_pole():
    # NWS: HRAP point (1, 1) is at 23.098 N, 119.036 W; the pole is at (401, 1601).
    lon, lat = hrap_to_lonlat(1, 1)
    assert lon == pytest.approx(-119.036, abs=1e-3)
    assert lat == pytest.approx(23.098, abs=1e-3)
    assert hrap_to_lonlat(401, 1601)[1] == pytest.approx(90.0)


def test_hrap_round_trips():
    lon = np.array([-94.92, -96.24, -100.0])
    lat = np.array([35.92, 33.99, 40.0])
    hx, hy = lonlat_to_hrap(lon, lat)
    back = hrap_to_lonlat(hx, hy)
    np.testing.assert_allclose(back, (lon, lat), atol=1e-9)
    np.testing.assert_allclose(xy_to_hrap(*hrap_to_xy(hx, hy)), (hx, hy), atol=1e-9)


def test_hrap_mesh_is_about_4_km_over_oklahoma():
    hx, hy = lonlat_to_hrap(-95.0, 36.0)
    lon2, lat2 = hrap_to_lonlat(hx, hy + 1)
    dy_km = (lat2 - 36.0) * 111.2
    assert 3.8 < dy_km < 4.3


def test_window_of_bbox_covers_the_box():
    x0, y0, x1, y1 = window_of_bbox(-95.1, 35.6, -93.6, 37.1)
    for lon, lat in [(-95.1, 35.6), (-93.6, 37.1), (-95.1, 37.1), (-93.6, 35.6)]:
        hx, hy = lonlat_to_hrap(lon, lat)
        assert x0 <= np.floor(hx) <= x1 and y0 <= np.floor(hy) <= y1


# --- xmrg -----------------------------------------------------------------------------


def test_xmrg_time_is_end_of_hour():
    assert xmrg_time("xmrg0829200419z") == datetime(2004, 8, 29, 19)
    assert xmrg_time("1996_1/xmrg0101199601z.Z") == datetime(1996, 1, 1, 1)
    assert xmrg_time("xmrg1231199924z") == datetime(2000, 1, 1, 0)
    with pytest.raises(XmrgError):
        xmrg_time("precip.bin")


@pytest.mark.parametrize("big_endian", [False, True])
def test_xmrg_round_trip(tmp_path, big_endian):
    mm = np.array([[0.0, 1.25, np.nan], [3.5, 0.01, 12.0]])
    p = write_xmrg(tmp_path / "xmrg0101199601z", 600, 300, mm, big_endian=big_endian)
    g = read_xmrg(p)
    assert (g.xor, g.yor, g.maxx, g.maxy) == (600, 300, 3, 2)
    np.testing.assert_array_equal(g.data, mm)


def test_xmrg_skips_the_second_header_record(tmp_path):
    mm = np.array([[1.0, 2.0], [3.0, 4.0]])
    raw = bytearray(write_xmrg(tmp_path / "x", 10, 20, mm).read_bytes())
    extra = b"HP-UX   ABRFC   1997-01-01 00:00:00  1.0 "
    header = len(extra).to_bytes(4, "little") + extra + len(extra).to_bytes(4, "little")
    g = parse_xmrg(bytes(raw[:24]) + header + bytes(raw[24:]))
    np.testing.assert_array_equal(g.data, mm)


def test_xmrg_rejects_other_files():
    with pytest.raises(XmrgError):
        parse_xmrg(b"\0" * 64)


def test_xmrg_window_pads_outside_cells():
    mm = np.arange(6.0).reshape(2, 3)
    from rffm_data_pipeline.dmip2.xmrg import XmrgGrid

    g = XmrgGrid(10, 20, mm)
    w = g.window(9, 20, 11, 22)
    assert w.shape == (3, 3)
    np.testing.assert_array_equal(w[0], [np.nan, 0.0, 1.0])
    np.testing.assert_array_equal(w[1], [np.nan, 3.0, 4.0])
    assert np.isnan(w[2]).all()


def test_compressed_fixture_made_by_unix_compress():
    # Written by ncompress (the reference implementation), big-endian as on HP-UX.
    g = read_xmrg(DATA / "xmrg0601199913z.Z")
    assert (g.xor, g.yor, g.maxx, g.maxy) == (610, 330, 60, 40)
    assert np.isnan(g.data[0, 0])
    assert np.nanmax(g.data) > 1


def test_decompress_z_matches_ncompress_on_large_data():
    ncompress = pytest.importorskip("ncompress")
    rng = np.random.default_rng(3)
    # random bytes fill the 16-bit table and force CLEAR codes
    for data in (bytes(rng.integers(0, 256, 300_000, dtype=np.uint8)), b"rain " * 80_000):
        assert decompress_z(ncompress.compress(data)) == data


def test_decompress_z_rejects_other_data():
    with pytest.raises(XmrgError):
        decompress_z(b"\x1f\x8b\x08rest")


# --- streamflow -----------------------------------------------------------------------


def test_read_q01():
    q = read_q01(DATA / "bluo2.q01")
    assert q.name == "bluo2"
    assert q.usgs_id == "07332500"
    assert str(q.times[0]) == "1995-10-01T01"
    assert str(q.times[3]) == "1995-10-02T00"  # hour 24 is midnight of the next day
    assert str(q.times[-1]) == "1995-11-01T00"
    assert np.isnan(q.values[2])
    assert q.values[0] == pytest.approx(3.17)


def test_read_q01_rejects_bad_lines(tmp_path):
    p = tmp_path / "x.q01"
    p.write_text(" USGS QIN L3/T CMS 1 BASIN\n10 1995 10 1995 1 F13.2\nBASIN 11095 25 1.0\n")
    with pytest.raises(StreamflowError):
        read_q01(p)


def test_wide_csv_is_read_by_the_forcing_stage(tmp_path):
    from rffm_data_pipeline.forcing.series import read_series

    q = read_q01(DATA / "bluo2.q01")
    path = write_wide_csv(tmp_path / "q.csv", [q])
    rows = list(csv.reader(path.open()))
    assert rows[0] == ["time", "bluo2"]
    assert rows[1] == ["1995-10-01T01:00", "3.17"]
    assert rows[3] == ["1995-10-01T03:00", ""]
    assert len(rows) == 1 + 31 * 24
    series = read_series(path, "wide")
    assert set(series) == {"bluo2"}


# --- soils ----------------------------------------------------------------------------


def test_convert_soil_keeps_usda_classes_and_writes_hrap_metres(tmp_path):
    report = convert_soil(DATA / "stxt_small.asc", tmp_path / "soil.asc")
    g = read_ascii(tmp_path / "soil.asc", "int")
    assert g.data[0].tolist()[:3] == [1, 4, 6]
    assert g.data[1].tolist() == [12, -9999, -9999, 9]  # organic, water: no class
    assert g.lattice.cellsize == pytest.approx(4762.5)
    assert g.lattice.xll == pytest.approx((600 - 401) * 4762.5)
    assert (tmp_path / "soil.prj").read_text().startswith("PROJCS")
    assert report["codes"]["14 water"] == 1
    assert report["cells"] == 6
    assert report["window_partly_outside_grid"] is False


def test_convert_soil_clips_to_a_window(tmp_path):
    report = convert_soil(
        DATA / "stxt_small.asc", tmp_path / "s.asc", (601, 331, 603, 334), metres=False
    )
    assert report["window_partly_outside_grid"] is True
    g = read_ascii(tmp_path / "s.asc", "int")
    assert g.data.shape == (2, 2)
    assert g.data.tolist() == [[4, 6], [-9999, -9999]]


# --- precipitation --------------------------------------------------------------------


def _hour(folder: Path, t: str, value: float, compress: bool = False) -> Path:
    mm = np.full((4, 5), value)  # HRAP x 600..604, y 300..303
    return write_xmrg(folder / f"xmrg{t}z", 600, 300, mm)


def test_convert_precip_from_a_tar_archive(tmp_path):
    hours = tmp_path / "hours"
    hours.mkdir()
    _hour(hours, "0101199601", 1.0)
    _hour(hours, "0101199603", 2.5)  # 02 is missing
    archive = tmp_path / "1996_1.tar"
    with tarfile.open(archive, "w") as tar:
        for f in sorted(hours.iterdir()):
            tar.add(f, arcname=f"1996_1/{f.name}")
    out = tmp_path / "out"
    report = convert_precip([archive], out, (601, 301, 602, 302))
    assert report["hours"] == 3 and report["hours_missing"] == 1
    assert report["missing"] == ["1996-01-01T02:00"]
    rows = list(csv.reader((out / "precip_hrap.csv").open()))
    assert rows[0] == ["time", "h601_301", "h602_301", "h601_302", "h602_302"]
    assert rows[1] == ["1996-01-01T01:00", "1", "1", "1", "1"]
    assert rows[2] == ["1996-01-01T02:00", "", "", "", ""]
    assert rows[3][1:] == ["2.5"] * 4

    stations = read_stations(out / "stations_hrap.geojson")
    assert [s.id for s in stations] == rows[0][1:]
    assert [s.column for s in stations] == [1, 2, 3, 4]
    x, y = hrap_to_xy(601.5, 301.5)
    assert stations[0].x == pytest.approx(x) and stations[0].y == pytest.approx(y)


def test_convert_precip_marks_cells_outside_the_files(tmp_path):
    _hour(tmp_path, "0101199601", 0.0)
    report = convert_precip([tmp_path], tmp_path / "out", (604, 303, 605, 303), lonlat=True)
    rows = list(csv.reader((tmp_path / "out" / "precip_hrap.csv").open()))
    assert rows[1] == ["1996-01-01T01:00", "0", ""]
    assert report["hours_with_missing_cells"] == 1
    layer = json.loads((tmp_path / "out" / "stations_hrap.geojson").read_text())
    lon, lat = layer["features"][0]["geometry"]["coordinates"]
    assert -110 < lon < -90 and 30 < lat < 40


def test_window_for_presets_and_errors():
    x0, y0, x1, y1 = window_for("blue")
    assert x0 < x1 and y0 < y1
    assert window_for(hrap=(1, 2, 3, 4)) == (1, 2, 3, 4)
    with pytest.raises(ValueError):
        window_for("nile")
    with pytest.raises(ValueError):
        window_for()


# --- catalogue and CLI ----------------------------------------------------------------


def test_catalogue_lists_working_and_dead_links():
    ok = catalogue.items()
    assert {i.group for i in ok} == {"streamflow", "soil"}
    dead = [i for i in catalogue.ITEMS if i.status != "ok"]
    assert {i.group for i in dead} >= {"precipitation", "dem", "boundaries"}


def test_download_records_failures(tmp_path, monkeypatch):
    import urllib.error

    def refuse(req, timeout):
        raise urllib.error.HTTPError(req.full_url, 404, "Not Found", None, None)

    monkeypatch.setattr(catalogue.urllib.request, "urlopen", refuse)
    report = catalogue.download(tmp_path, ["soil"], retries=0)
    assert all(r["result"] == "HTTP 404" for r in report["items"])
    assert json.loads((tmp_path / "download.json").read_text())["items"]


def test_cli_dmip2(tmp_path, capsys):
    assert main(["dmip2", "sources"]) == 0
    assert "unreachable" in capsys.readouterr().out
    assert (
        main(["dmip2", "streamflow", str(DATA / "bluo2.q01"), "-o", str(tmp_path / "q.csv")]) == 0
    )
    _hour(tmp_path, "0101199601", 1.0)
    args = ["dmip2", "precip", str(tmp_path), "-o", str(tmp_path / "p"), "--hrap-window"]
    assert main([*args, "600,300,601,300"]) == 0
    assert (tmp_path / "p" / "precip_hrap.csv").exists()
    soil = ["dmip2", "soil", str(DATA / "stxt_small.asc"), "-o", str(tmp_path / "soil.asc")]
    assert main(soil) == 0
    assert main(["dmip2", "precip", str(tmp_path / "nothing"), "-o", "x", "--basin", "blue"]) == 2


def test_read_q01_orms_header(tmp_path):
    p = tmp_path / "eldo2.q01"
    p.write_text(
        "$ORMS OUTPUTS FOR ELD02\nORMS OUTPUTS  QIN  L3/T CMS  1    BASIN          \n"
        "10  1995  9   2002  1   F13.2   \nBASIN     011095   1         1.73\n"
    )
    q = read_q01(p)
    assert str(q.times[0]) == "1995-10-01T01" and q.values[0] == pytest.approx(1.73)
    p.write_text(p.read_text().replace("CMS", "CFS"))
    with pytest.raises(StreamflowError, match="CFS"):
        read_q01(p)
