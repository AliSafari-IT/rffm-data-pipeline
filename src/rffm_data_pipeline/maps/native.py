"""The Fortran kernels of the terrain steps (``fortran/terrain.f90``), called through ctypes.

They need no QGIS and are many times faster than numpy on a large grid. The library is
compiled once with ``gfortran``, on first use, and kept in the user's cache folder; a change
of the source gives a new file. Without a compiler the callers use numpy, which gives the
same maps. ``RFFM_MAPS_NATIVE=0`` switches the kernels off.
"""

from __future__ import annotations

import ctypes
import hashlib
import logging
import os
import platform
import shutil
import subprocess
import tempfile
from functools import cache
from importlib import resources
from pathlib import Path

import numpy as np

log = logging.getLogger(__name__)

FLAGS = ("-O2", "-shared", "-fPIC")
COMPILE_SECONDS = 300


class NativeError(RuntimeError):
    """A kernel could not finish, for example because the memory is full."""


def cache_dir() -> Path:
    base = os.environ.get("XDG_CACHE_HOME")
    return (Path(base) if base else Path.home() / ".cache") / "rffm-maps"


@cache
def library() -> ctypes.CDLL | None:
    """The compiled kernels, or None when they are switched off or cannot be compiled."""
    if os.environ.get("RFFM_MAPS_NATIVE", "1") == "0":
        return None
    source = resources.files("rffm_data_pipeline.maps") / "fortran" / "terrain.f90"
    code = source.read_bytes()
    about = f"{platform.system()}-{platform.machine()}-{' '.join(FLAGS)}".encode()
    name = f"terrain-{hashlib.sha256(code + about).hexdigest()[:16]}.so"
    try:
        target = cache_dir() / name
        if not target.exists():
            compiler = shutil.which("gfortran")
            if compiler is None:
                log.info("no gfortran: the terrain steps use numpy, which is slower")
                return None
            _compile(compiler, code, target)
        return ctypes.CDLL(str(target))
    except (OSError, RuntimeError, subprocess.SubprocessError) as problem:
        log.warning("the Fortran kernels cannot be used (%s); using numpy", problem)
        return None


def _compile(compiler: str, code: bytes, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as folder:
        source, built = Path(folder) / "terrain.f90", Path(folder) / target.name
        source.write_bytes(code)
        done = subprocess.run(
            [compiler, *FLAGS, "-o", str(built), str(source)],
            cwd=folder,
            capture_output=True,
            text=True,
            timeout=COMPILE_SECONDS,
        )
        if done.returncode != 0:
            raise RuntimeError(f"gfortran: {done.stderr.strip()[-500:]}")
        built.replace(target)  # another process may be doing the same


def available() -> bool:
    return library() is not None


def _call(name: str, *args) -> None:
    """Call a kernel: arrays by address, whole numbers by the ctypes value given."""
    routine = getattr(library(), name)
    routine.restype = None
    routine(*[a.ctypes.data_as(ctypes.c_void_p) if isinstance(a, np.ndarray) else a for a in args])


def _size(shape: tuple[int, int]) -> tuple[ctypes.c_int, ctypes.c_int]:
    return ctypes.c_int(shape[1]), ctypes.c_int(shape[0])


def _array(a: np.ndarray, dtype) -> np.ndarray:
    return np.ascontiguousarray(a, dtype=dtype)


def _check(status: ctypes.c_int) -> None:
    if status.value:
        raise NativeError("not enough memory for this grid")


def fill(z: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """The elevations with every pit raised to its spill level."""
    out = np.array(z, dtype=np.float64, order="C")
    status = ctypes.c_int()
    _call("rffm_fill", *_size(out.shape), out, _array(valid, np.int8), ctypes.byref(status))
    _check(status)
    return out


def flow_direction(z: np.ndarray, valid: np.ndarray) -> np.ndarray:
    out = np.zeros(z.shape, dtype=np.int64)
    status = ctypes.c_int()
    _call(
        "rffm_flow_direction",
        *_size(z.shape),
        _array(z, np.float64),
        _array(valid, np.int8),
        out,
        ctypes.byref(status),
    )
    _check(status)
    return out


def order(down: np.ndarray, valid: np.ndarray) -> np.ndarray:
    """The valid cells from the divides down; cells of a loop are left out."""
    out = np.empty(down.size, dtype=np.int64)
    count, status = ctypes.c_int64(), ctypes.c_int()
    _call(
        "rffm_order",
        ctypes.c_int64(down.size),
        _array(down, np.int64),
        _array(valid, np.int8),
        out,
        ctypes.byref(count),
        ctypes.byref(status),
    )
    _check(status)
    return out[: count.value].copy()


def _walk(name: str, net, *arrays: np.ndarray) -> None:
    sizes = ctypes.c_int64(net.down.size), ctypes.c_int64(net.order.size)
    _call(name, *sizes, net.down, net.order, *arrays)


def accumulate(net, start: np.ndarray, weight: np.ndarray) -> np.ndarray:
    acc = np.array(start, dtype=np.float64)
    _walk("rffm_accumulate", net, _array(weight, np.float64), acc)
    return acc


def sum_downstream(net, part: np.ndarray) -> np.ndarray:
    total = np.zeros(net.size)
    _walk("rffm_sum_downstream", net, _array(part, np.float64), total)
    return total


def labels_upstream(net, label: np.ndarray) -> np.ndarray:
    out = np.array(label, dtype=np.int64)
    _walk("rffm_labels_upstream", net, out)
    return out


def links_downstream(net, stream: np.ndarray, head: np.ndarray, link: np.ndarray) -> np.ndarray:
    out = np.array(link, dtype=np.int64)
    _walk("rffm_links_downstream", net, _array(stream, np.int8), _array(head, np.int8), out)
    return out


def slope(z: np.ndarray, valid: np.ndarray, cellsize: float) -> np.ndarray:
    """Percent rise (Horn), as ``gdaldem slope -p -compute_edges``; NaN off ``valid``."""
    out = np.full(z.shape, np.nan)
    _call(
        "rffm_slope",
        *_size(z.shape),
        _array(z, np.float64),
        _array(valid, np.int8),
        ctypes.c_double(cellsize),
        out,
    )
    return out


def nearest(x: np.ndarray, y: np.ndarray, lattice, mask: np.ndarray) -> np.ndarray:
    """Number (from 0) of the station nearest to each ``mask`` cell, -1 elsewhere."""
    out = np.full(lattice.shape, -1, dtype=np.int64)
    _call(
        "rffm_nearest",
        *_size(lattice.shape),
        ctypes.c_int(len(x)),
        ctypes.c_double(lattice.xll),
        ctypes.c_double(lattice.yll),
        ctypes.c_double(lattice.cellsize),
        _array(x, np.float64),
        _array(y, np.float64),
        _array(mask, np.int8),
        out,
    )
    return out
