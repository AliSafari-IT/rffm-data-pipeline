"""Raster grids on one common lattice, read from and written to ESRI ASCII.

Every map of a project shares the extent and cell size of the elevation grid. A
:class:`Grid` holds the data as a float64 or int array with NaN (floats) or a
``nodata`` value (ints) outside the valid domain; row 0 is the northern edge.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

NODATA = -9999


@dataclass(frozen=True)
class Lattice:
    """Extent and resolution shared by all maps of a project."""

    ncols: int
    nrows: int
    xll: float
    yll: float
    cellsize: float
    # Header values as read, so a rewritten map keeps the input's exact text.
    header_text: tuple[str, str] = field(default=("", ""), compare=False)

    @property
    def shape(self) -> tuple[int, int]:
        return (self.nrows, self.ncols)

    @property
    def cell_area(self) -> float:
        return self.cellsize * self.cellsize

    def extent(self) -> tuple[float, float, float, float]:
        """(xmin, xmax, ymin, ymax)."""
        return (
            self.xll,
            self.xll + self.ncols * self.cellsize,
            self.yll,
            self.yll + self.nrows * self.cellsize,
        )

    def same_as(self, other: Lattice, tol: float = 1e-3) -> bool:
        return (
            self.shape == other.shape
            and abs(self.cellsize - other.cellsize) <= tol * self.cellsize
            and abs(self.xll - other.xll) <= tol * self.cellsize
            and abs(self.yll - other.yll) <= tol * self.cellsize
        )

    def cell_of(self, x: float, y: float) -> tuple[int, int]:
        """(row, col) of the cell containing map coordinate (x, y)."""
        col = int(np.floor((x - self.xll) / self.cellsize))
        row = int(np.floor((self.yll + self.nrows * self.cellsize - y) / self.cellsize))
        return row, col

    def center_of(self, row: int, col: int) -> tuple[float, float]:
        x = self.xll + (col + 0.5) * self.cellsize
        y = self.yll + (self.nrows - row - 0.5) * self.cellsize
        return x, y


@dataclass
class Grid:
    """A map on a :class:`Lattice`. Floats use NaN for nodata, ints use ``NODATA``."""

    data: np.ndarray
    lattice: Lattice

    def __post_init__(self) -> None:
        if self.data.shape != self.lattice.shape:
            raise ValueError(f"data shape {self.data.shape} != lattice {self.lattice.shape}")

    @property
    def is_int(self) -> bool:
        return np.issubdtype(self.data.dtype, np.integer)

    @property
    def valid(self) -> np.ndarray:
        if self.is_int:
            return self.data != NODATA
        return ~np.isnan(self.data)

    def as_float(self) -> np.ndarray:
        out = self.data.astype(np.float64)
        if self.is_int:
            out[self.data == NODATA] = np.nan
        return out

    def with_data(self, data: np.ndarray) -> Grid:
        return replace(self, data=data)


def describe_lattice(lat: Lattice) -> str:
    """``ncols x nrows cells of cellsize from (xll, yll)``, for messages."""
    return f"{lat.ncols} x {lat.nrows} cells of {lat.cellsize:g} from ({lat.xll:g}, {lat.yll:g})"


def read_header(path: str | os.PathLike[str]) -> tuple[Lattice, float | None, int]:
    """Lattice, nodata value and number of header lines of an ESRI ASCII grid."""
    keys: dict[str, str] = {}
    n = 0
    with open(path, encoding="ascii", errors="replace") as fh:
        while True:
            pos = fh.tell()
            line = fh.readline()
            parts = line.split()
            if len(parts) != 2 or not parts[0][:1].isalpha():
                fh.seek(pos)
                break
            keys[parts[0].lower()] = parts[1]
            n += 1
    try:
        ncols, nrows = int(keys["ncols"]), int(keys["nrows"])
        cellsize = float(keys["cellsize"])
    except KeyError as exc:
        raise ValueError(f"{path}: missing ESRI ASCII header key {exc}") from None
    if "xllcorner" in keys:
        xll, yll = float(keys["xllcorner"]), float(keys["yllcorner"])
        text = (keys["xllcorner"], keys["yllcorner"])
    elif "xllcenter" not in keys:
        raise ValueError(f"{path}: no georeference (xllcorner and yllcorner) in the header")
    else:
        xll = float(keys["xllcenter"]) - cellsize / 2
        yll = float(keys["yllcenter"]) - cellsize / 2
        text = ("", "")
    nodata = float(keys["nodata_value"]) if "nodata_value" in keys else None
    return Lattice(ncols, nrows, xll, yll, cellsize, text), nodata, n


def read_ascii(path: str | os.PathLike[str], dtype: str = "float") -> Grid:
    """Read an ESRI ASCII grid. ``dtype`` is ``"float"`` (NaN nodata) or ``"int"``."""
    lattice, nodata, nheader = read_header(path)
    with open(path, encoding="ascii", errors="replace") as fh:
        for _ in range(nheader):
            fh.readline()
        values = np.array(fh.read().split(), dtype=np.float64)
    if values.size != lattice.ncols * lattice.nrows:
        raise ValueError(f"{path}: {values.size} values for {lattice.nrows}x{lattice.ncols} cells")
    arr = values.reshape(lattice.shape)
    missing = np.isnan(arr) if nodata is None else (arr == nodata) | np.isnan(arr)
    if dtype == "int":
        out = np.rint(np.where(missing, NODATA, arr)).astype(np.int64)
        return Grid(out, lattice)
    arr[missing] = np.nan
    return Grid(arr, lattice)


def _format_header(lattice: Lattice) -> str:
    xll, yll = lattice.header_text
    xll = xll or repr(float(lattice.xll))
    yll = yll or repr(float(lattice.yll))
    cs = lattice.cellsize
    cs_text = str(int(cs)) if float(cs).is_integer() else repr(float(cs))
    return (
        f"ncols         {lattice.ncols}\n"
        f"nrows         {lattice.nrows}\n"
        f"xllcorner     {xll}\n"
        f"yllcorner     {yll}\n"
        f"cellsize      {cs_text}\n"
        f"NODATA_value  {NODATA}\n"
    )


def write_ascii(path: str | os.PathLike[str], grid: Grid, significant: int = 7) -> Path:
    """Write ``grid`` as ESRI ASCII, ints as ints and floats with ``significant`` digits.

    The value format follows ArcView's GRIDASCII output (7 significant digits).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(_format_header(grid.lattice))
        if grid.is_int:
            data = np.where(grid.valid, grid.data, NODATA).astype(np.int64)
            np.savetxt(fh, data, fmt="%d", delimiter=" ")
        else:
            data = np.where(np.isnan(grid.data), NODATA, grid.data)
            np.savetxt(fh, data, fmt=f"%.{significant}g", delimiter=" ")
    return path
