"""Reader for ``xmrg`` files: the NWS hourly multisensor precipitation grids.

An xmrg file is a Fortran unformatted sequential file on the HRAP grid:

1. a record of four int32: ``XOR, YOR, MAXX, MAXY``, the HRAP column and row of the
   lower-left cell and the grid size;
2. in files written after 1997 or so, a second header record (user, date, process
   flags), which is skipped;
3. ``MAXY`` records of ``MAXX`` int16, rows from south to north, in hundredths of a
   millimetre; negative values are missing.

Files written on HP-UX are big-endian, later Linux ones little-endian; the byte order
is detected from the first record marker. In the DMIP2 archives every hourly file is
compressed with Unix ``compress`` (``.Z``), which :func:`decompress_z` reads without
external tools. The name ``xmrgMMDDYYYYHHz`` gives the *end* of the hour (UTC), e.g.
``xmrg0829200419z`` holds 18:00 to 19:00 on 29 August 2004.
"""

from __future__ import annotations

import gzip
import re
import struct
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np


class XmrgError(ValueError):
    """Not an xmrg file, or a damaged one."""


@dataclass(frozen=True)
class XmrgGrid:
    """One xmrg grid. ``data`` is mm, NaN where missing, row 0 the **southern** edge."""

    xor: int
    yor: int
    data: np.ndarray

    @property
    def maxx(self) -> int:
        return self.data.shape[1]

    @property
    def maxy(self) -> int:
        return self.data.shape[0]

    def window(self, x0: int, y0: int, x1: int, y1: int) -> np.ndarray:
        """Cells of the HRAP window ``x0..x1, y0..y1`` (inclusive), south row first.

        Cells outside the file are NaN.
        """
        out = np.full((y1 - y0 + 1, x1 - x0 + 1), np.nan)
        sx0, sy0 = max(x0, self.xor), max(y0, self.yor)
        sx1, sy1 = min(x1, self.xor + self.maxx - 1), min(y1, self.yor + self.maxy - 1)
        if sx0 <= sx1 and sy0 <= sy1:
            out[sy0 - y0 : sy1 - y0 + 1, sx0 - x0 : sx1 - x0 + 1] = self.data[
                sy0 - self.yor : sy1 - self.yor + 1, sx0 - self.xor : sx1 - self.xor + 1
            ]
        return out


_NAME = re.compile(r"xmrg(\d{2})(\d{2})(\d{4})(\d{2})z", re.IGNORECASE)


def xmrg_time(name: str) -> datetime:
    """End of the hour (UTC, naive) named by an xmrg file name."""
    m = _NAME.search(Path(name).name)
    if not m:
        raise XmrgError(f"{name}: not an xmrg file name (xmrgMMDDYYYYHHz)")
    month, day, year, hour = (int(g) for g in m.groups())
    if hour == 24:  # some RFCs write the last hour of a day as 24
        return datetime(year, month, day) + _ONE_DAY
    return datetime(year, month, day, hour)


def decompress_z(data: bytes) -> bytes:
    """Decompress Unix ``compress`` (LZW, ``.Z``) data."""
    if data[:2] != b"\x1f\x9d":
        raise XmrgError("not compress (.Z) data")
    flags = data[2]
    max_bits = flags & 0x1F
    block_mode = bool(flags & 0x80)
    if not 9 <= max_bits <= 16:
        raise XmrgError(f"compress: unsupported maximum code size {max_bits}")
    table: list[bytes] = [bytes([i]) for i in range(256)]
    if block_mode:
        table.append(b"")  # 256 is CLEAR
    first_free = len(table)
    out = bytearray()
    bits = 9
    pos = 3 * 8  # bit position in data
    end = len(data) * 8
    prev = b""
    group_start = pos  # codes are read in groups of 8 of the same size
    while pos + bits <= end:
        byte = pos >> 3
        chunk = int.from_bytes(data[byte : byte + 3], "little")
        code = (chunk >> (pos & 7)) & ((1 << bits) - 1)
        pos += bits
        if block_mode and code == 256:
            table = table[:257]
            # skip to the end of the current group of 8 codes
            group = bits * 8
            pos = group_start + ((pos - group_start + group - 1) // group) * group
            bits = 9
            group_start = pos
            prev = b""
            continue
        if code < len(table):
            entry = table[code]
            if prev:
                table.append(prev + entry[:1])
        elif code == len(table) and prev:
            entry = prev + prev[:1]
            table.append(entry)
        else:
            raise XmrgError("compress: corrupt data")
        out += entry
        prev = entry
        if len(table) >= (1 << bits) and bits < max_bits:
            group = bits * 8
            pos = group_start + ((pos - group_start + group - 1) // group) * group
            bits += 1
            group_start = pos
    del first_free
    return bytes(out)


def _raw(path: Path, data: bytes | None) -> bytes:
    if data is None:
        data = path.read_bytes()
    if data[:2] == b"\x1f\x9d":
        return decompress_z(data)
    if data[:2] == b"\x1f\x8b":
        return gzip.decompress(data)
    return data


def parse_xmrg(raw: bytes, name: str = "xmrg") -> XmrgGrid:
    """Parse the bytes of an (uncompressed) xmrg file."""
    if len(raw) < 24:
        raise XmrgError(f"{name}: too short for an xmrg file")
    for order in ("<", ">"):
        if struct.unpack(order + "i", raw[:4])[0] == 16:
            break
    else:
        raise XmrgError(f"{name}: first record is not 16 bytes; not an xmrg file")
    xor, yor, maxx, maxy = struct.unpack(order + "4i", raw[4:20])
    if not (0 < maxx < 5000 and 0 < maxy < 5000):
        raise XmrgError(f"{name}: implausible grid size {maxx} x {maxy}")
    pos = 24
    row_bytes = maxx * 2
    marker = struct.unpack(order + "i", raw[pos : pos + 4])[0]
    if marker != row_bytes:  # second header record: skip it
        pos += 4 + marker + 4
    rows = np.empty((maxy, maxx), dtype=np.float64)
    dtype = np.dtype(order + "i2")
    for j in range(maxy):
        marker = struct.unpack(order + "i", raw[pos : pos + 4])[0]
        if marker != row_bytes:
            raise XmrgError(f"{name}: row {j + 1} has {marker} bytes, expected {row_bytes}")
        rows[j] = np.frombuffer(raw, dtype=dtype, count=maxx, offset=pos + 4)
        pos += 8 + row_bytes
    rows[rows < 0] = np.nan
    return XmrgGrid(xor, yor, rows / 100.0)


def read_xmrg(path: str | Path, data: bytes | None = None) -> XmrgGrid:
    """Read an xmrg file, plain, ``.Z`` or ``.gz`` (or its bytes, given as ``data``)."""
    path = Path(path)
    return parse_xmrg(_raw(path, data), str(path))


def write_xmrg(
    path: str | Path, xor: int, yor: int, mm: np.ndarray, big_endian: bool = False
) -> Path:
    """Write an xmrg file (no second header record); ``mm`` south row first, NaN missing.

    Used for tests and for subsetting archives.
    """
    order = ">" if big_endian else "<"
    maxy, maxx = mm.shape
    vals = np.where(np.isnan(mm), -1, np.rint(mm * 100)).astype(order + "i2")
    out = bytearray(struct.pack(order + "i4ii", 16, xor, yor, maxx, maxy, 16))
    for j in range(maxy):
        out += struct.pack(order + "i", maxx * 2) + vals[j].tobytes()
        out += struct.pack(order + "i", maxx * 2)
    path = Path(path)
    path.write_bytes(bytes(out))
    return path


_ONE_DAY = datetime(2000, 1, 2) - datetime(2000, 1, 1)
