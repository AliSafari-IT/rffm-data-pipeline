import struct

import numpy as np
import pytest

from rffm_data_pipeline.maps import tables
from rffm_data_pipeline.maps.grid import NODATA, Grid, Lattice, read_ascii, read_header, write_ascii

LAT = Lattice(ncols=3, nrows=2, xll=100.0, yll=200.0, cellsize=30.0)


def test_ascii_roundtrip_float_and_int(tmp_path):
    data = np.array([[1.5, np.nan, 3.0], [1e-9, 123456.789, -2.0]])
    p = write_ascii(tmp_path / "f.asc", Grid(data, LAT))
    g = read_ascii(p)
    assert g.lattice.same_as(LAT)
    assert np.isnan(g.data[0, 1])
    assert np.allclose(np.nan_to_num(g.data), np.nan_to_num(data), rtol=1e-6)
    text = p.read_text()
    assert "NODATA_value  -9999" in text and "123456.8" in text

    ints = np.array([[1, NODATA, 3], [4, 5, 6]])
    p = write_ascii(tmp_path / "i.asc", Grid(ints, LAT))
    assert p.read_text().splitlines()[6] == "1 -9999 3"
    gi = read_ascii(p, dtype="int")
    assert gi.is_int and gi.data[0, 1] == NODATA and gi.data[1, 2] == 6


def test_header_keeps_coordinates_text(tmp_path):
    p = tmp_path / "h.asc"
    p.write_text(
        "ncols 2\nnrows 1\nxllcorner 476280.83375504\nyllcorner 1514391.088666\n"
        "cellsize 30\nNODATA_value -9999\n1 2\n"
    )
    lat, nodata, n = read_header(p)
    assert n == 6 and nodata == -9999
    out = write_ascii(tmp_path / "o.asc", read_ascii(p))
    assert "476280.83375504" in out.read_text()


def test_center_header_and_bad_size(tmp_path):
    p = tmp_path / "c.asc"
    p.write_text("ncols 2\nnrows 1\nxllcenter 15\nyllcenter 15\ncellsize 30\n1 2\n")
    g = read_ascii(p)
    assert g.lattice.xll == 0 and g.lattice.yll == 0
    p.write_text("ncols 2\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize 30\n1 2\n")
    with pytest.raises(ValueError):
        read_ascii(p)


def test_lattice_cells():
    assert LAT.cell_of(101.0, 259.0) == (0, 0)
    assert LAT.cell_of(189.0, 201.0) == (1, 2)
    assert LAT.center_of(0, 0) == (115.0, 245.0)


def write_dbf(path, fields, rows):
    """Minimal dBASE III writer for tests: fields = [(name, type, length)]."""
    header_len = 32 + 32 * len(fields) + 1
    rec_len = 1 + sum(f[2] for f in fields)
    out = bytearray(struct.pack("<BBBBIHH20x", 3, 26, 1, 1, len(rows), header_len, rec_len))
    for name, ftype, flen in fields:
        out += struct.pack("<11sc4xBB14x", name.encode(), ftype.encode(), flen, 0)
    out += b"\r"
    for row in rows:
        out += b" "
        for (_, ftype, flen), value in zip(fields, row, strict=True):
            text = str(value)
            out += (text.rjust(flen) if ftype == "N" else text.ljust(flen)).encode()
    out += b"\x1a"
    path.write_bytes(bytes(out))


def test_dbf_and_csv_tables(tmp_path):
    write_dbf(
        tmp_path / "soil_remap.dbf",
        [("SOILTYPE", "N", 8), ("SOIL", "C", 16), ("KS", "N", 8)],
        [(1, "sand", 20880), (2, "loamy sand", 6120)],
    )
    rows = tables.read_table(tmp_path / "soil_remap.dbf")
    assert rows == [
        {"soiltype": 1.0, "soil": "sand", "ks": 20880.0},
        {"soiltype": 2.0, "soil": "loamy sand", "ks": 6120.0},
    ]
    (tmp_path / "t.csv").write_text("# comment\nCategory,Root\n1,8\n3,5\n")
    assert tables.mapping(tables.read_table(tmp_path / "t.csv"), "category", "root") == {
        1: 8.0,
        3: 5.0,
    }
    assert tables.find_table("soil_remap", [tmp_path]) == tmp_path / "soil_remap.dbf"
    with pytest.raises(tables.TableError):
        tables.column(rows, "nope")


def test_reclass_unknown_class_is_nodata():
    classes = np.array([[1, 2], [5, 0]])
    valid = np.array([[True, True], [True, False]])
    out = tables.reclass(classes, {1: 10.0, 2: 20.0}, valid)
    assert out[0, 0] == 10 and out[0, 1] == 20
    assert np.isnan(out[1, 0]) and np.isnan(out[1, 1])
