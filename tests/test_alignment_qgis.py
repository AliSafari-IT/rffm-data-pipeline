"""Class maps on another grid are resampled onto the elevation grid (GDAL; QGIS image)."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rffm_data_pipeline.maps import prepare_maps
from rffm_data_pipeline.maps.grid import Grid, Lattice, read_ascii, write_ascii

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "synthetic"

pytestmark = [
    pytest.mark.qgis,
    pytest.mark.skipif(shutil.which("qgis_process") is None, reason="needs qgis_process"),
]


def coarse(src: Path, dst: Path) -> Grid:
    """Every second cell of ``src``, as a grid of twice the cell size over the same extent."""
    g = read_ascii(src)
    lat = g.lattice
    out = Grid(g.data[::2, ::2], Lattice(lat.ncols // 2, lat.nrows // 2, lat.xll, lat.yll,
                                         lat.cellsize * 2))  # fmt: skip
    write_ascii(dst, out)
    return g


def test_warp_to_finer_and_coarser(tmp_path):
    from rffm_data_pipeline.maps.gdalio import warp_to

    data = np.array([[1, 1, 2, 2], [1, 1, 2, 2], [3, 3, 4, 4], [3, 4, 4, 4]], dtype=float)
    write_ascii(tmp_path / "fine.asc", Grid(data, Lattice(4, 4, 0.0, 0.0, 10.0)))
    # Coarser target: the most common class of each 2 x 2 block.
    got = warp_to(tmp_path / "fine.asc", Lattice(2, 2, 0.0, 0.0, 20.0), None, "mode")
    np.testing.assert_array_equal(got, [[1, 2], [3, 4]])
    # Finer target: each cell takes the class of the source cell it lies in.
    got = warp_to(tmp_path / "fine.asc", Lattice(8, 8, 0.0, 0.0, 5.0), "EPSG:32631", "mode")
    np.testing.assert_array_equal(got, np.repeat(np.repeat(data, 2, axis=0), 2, axis=1))


def test_prepare_with_coarser_landuse_and_soil(tmp_path):
    project = tmp_path / "p"
    shutil.copytree(EXAMPLE, project, ignore=shutil.ignore_patterns("maps"))
    for name in ("landuse", "soil"):
        coarse(EXAMPLE / "data" / f"{name}.asc", project / "data" / f"{name}.asc")
    result = prepare_maps(project, tmp_path / "maps")
    manifest = json.loads(result.manifest.read_text())
    assert manifest["alignment"]["landuse"].startswith("resampled (mode) from 30 x 40 cells of 60")
    assert manifest["alignment"]["soil"].startswith("resampled (mode)")
    mask = ~np.isnan(read_ascii(tmp_path / "maps" / "mask.asc").data)
    runoff = read_ascii(tmp_path / "maps" / "runoff_co.asc").data
    assert np.array_equal(~np.isnan(runoff), mask)
