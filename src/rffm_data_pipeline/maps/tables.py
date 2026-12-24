"""Lookup tables: CSV (default) or legacy dBASE (``.dbf``) as ArcView used them.

Column names are matched case-insensitively. Values stay as stored, e.g. the scaled
integers of the WetSpa tables (``ks = 20880`` for 208.80 mm/h); recipes apply the scale.
"""

from __future__ import annotations

import csv
import struct
from collections.abc import Iterable
from pathlib import Path

import numpy as np

Row = dict[str, float | str]

#: Unknown class numbers named in one message.
UNKNOWN_LISTED = 10


class TableError(ValueError):
    """A lookup table is missing, unreadable or lacks a column."""


def _number(text: str) -> float | str:
    text = text.strip()
    try:
        return float(text)
    except ValueError:
        return text


def read_dbf(path: str | Path) -> list[Row]:
    """Read a dBASE III table (the format of ArcView's ``.dbf`` lookup tables)."""
    data = Path(path).read_bytes()
    nrec, header_len, rec_len = struct.unpack("<IHH", data[4:12])
    fields = []
    pos = 32
    while data[pos] != 0x0D:
        name = data[pos : pos + 11].split(b"\0")[0].decode("ascii").lower()
        ftype = chr(data[pos + 11])
        flen = data[pos + 16]
        fields.append((name, ftype, flen))
        pos += 32
    rows: list[Row] = []
    for i in range(nrec):
        rec = data[header_len + i * rec_len : header_len + (i + 1) * rec_len]
        if rec[:1] == b"*":  # deleted record
            continue
        off = 1
        row: Row = {}
        for name, ftype, flen in fields:
            text = rec[off : off + flen].decode("latin-1")
            row[name] = _number(text) if ftype in "NF" else text.strip()
            off += flen
        rows.append(row)
    return rows


def read_csv(path: str | Path) -> list[Row]:
    """Read a CSV table; lines starting with ``#`` are comments."""
    with open(path, newline="", encoding="utf-8") as fh:
        lines = [ln for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    reader = csv.DictReader(lines)
    return [{k.strip().lower(): _number(v) for k, v in row.items()} for row in reader]


def read_table(path: str | Path) -> list[Row]:
    path = Path(path)
    if not path.exists():
        raise TableError(f"table not found: {path}")
    if path.suffix.lower() == ".dbf":
        return read_dbf(path)
    return read_csv(path)


def find_table(name: str, search: Iterable[Path]) -> Path | None:
    """First ``<name>.csv`` or ``<name>.dbf`` in the ``search`` folders."""
    for folder in search:
        for suffix in (".csv", ".dbf", ".DBF"):
            candidate = Path(folder) / f"{name}{suffix}"
            if candidate.exists():
                return candidate
    return None


def column(rows: list[Row], name: str) -> list[float | str]:
    name = name.lower()
    if rows and name not in rows[0]:
        raise TableError(f"column '{name}' not in table (has {', '.join(rows[0])})")
    return [r[name] for r in rows]


def mapping(rows: list[Row], key: str, value: str) -> dict[int, float]:
    """``{key: value}`` from two numeric columns."""
    return {int(k): float(v) for k, v in zip(column(rows, key), column(rows, value), strict=True)}


def missing_classes(classes: np.ndarray, known: Iterable[int]) -> dict[int, int]:
    """``{number: cells}`` of the numbers in ``classes`` that are not ``known``."""
    numbers, cells = np.unique(classes, return_counts=True)
    lost = ~np.isin(numbers, np.array(sorted(known), dtype=np.int64))
    return dict(zip(numbers[lost].tolist(), cells[lost].tolist(), strict=True))


def number_ranges(numbers: Iterable[int]) -> str:
    """``1 to 12, 14`` for the numbers 1..12 and 14."""
    runs: list[list[int]] = []
    for n in sorted(numbers):
        if runs and n == runs[-1][1] + 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(str(a) if a == b else f"{a} to {b}" for a, b in runs)


def unknown_message(
    what: str, numbers: np.ndarray, table: str, known: set[int], advice: str
) -> list[str]:
    """One message on the ``numbers`` that ``table`` does not know, most cells first, or none."""
    lost = missing_classes(numbers, known)
    if not lost:
        return []
    listed = sorted(lost.items(), key=lambda item: -item[1])
    text = ", ".join(f"{n} ({c:,} cell{'s' * (c != 1)})" for n, c in listed[:UNKNOWN_LISTED])
    if len(listed) > UNKNOWN_LISTED:
        text += f" and {len(listed) - UNKNOWN_LISTED} more"
    count = "1 number is" if len(lost) == 1 else f"{len(lost)} numbers are"
    return [
        f"{what}: {count} not in {table}: {text}. Known numbers: {number_ranges(known)}. {advice}"
    ]


def reclass(classes: np.ndarray, table: dict[int, float], valid: np.ndarray) -> np.ndarray:
    """Map integer classes through ``table``; classes not in it become NaN (ESRI NODATA)."""
    out = np.full(classes.shape, np.nan)
    if not table:
        return out
    keys = np.array(sorted(table), dtype=np.int64)
    vals = np.array([table[k] for k in keys], dtype=np.float64)
    c = classes.astype(np.int64)
    idx = np.searchsorted(keys, c)
    idx = np.clip(idx, 0, keys.size - 1)
    hit = valid & (keys[idx] == c)
    out[hit] = vals[idx[hit]]
    return out
