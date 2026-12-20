"""Component check against ArcView's intermediate grids of project1 (local use only).

Each step of the chain gets ArcView's *own* inputs, read from the Spatial Analyst work
grids in ``ArcView/Temp``, so a difference shows the step itself, not an upstream
difference (fill, D8 tie-breaking). Which Temp grid holds what comes from the project's
Spatial Analyst log (``ArcView/log``, last run):

    fill1   filled elevation            grid1   FLOWDIRECTION(fill1)
    grid3   FLOWACCUMULATION(grid1)     grid4   SETNULL(grid3 LT 10, 1)
    grid5   STREAMORDER(grid4, grid1, SHREVE)
    grid7   0.05 * POW((grid3 + 1) * 30 * 30 / 1e6, 0.48)
    grid9   slope (percent, channel slope over land slope, min 0.01)
    grid10  STREAMLINK(SETNULL(grid3 LT 80000, 1), grid1)
    grid11  WATERSHED(grid1, grid10)    grid21  Manning (interpolated by order)
    grid27  velocity, clamped to 0.005..3 m/s
    grid37..grid40  t0_h, delta_h, t0_s, delta_s

Usage (inside the image, project1 mounted read-only at /project1):
    python3 regression/arcview_components.py /project1/ArcView /out/components.md
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np
from osgeo import gdal

from rffm_data_pipeline.maps import d8, tables
from rffm_data_pipeline.maps.compare import Tolerance, compare_arrays, markdown_report
from rffm_data_pipeline.maps.grid import Lattice, read_ascii
from rffm_data_pipeline.maps.qgis import QgisProcess
from rffm_data_pipeline.maps.recipes import wetspa
from rffm_data_pipeline.maps.terrain import fill_and_direction, slope_percent

gdal.UseExceptions()

OPTIONS = wetspa.merge_options(
    {
        "landuse_manning_divisor": 1000.001,
        "channel_manning": {"method": "interpolate", "lowest_order": 0.5, "highest_order": 0.025},
    }
)


def temp(arcview: Path, name: str) -> np.ndarray:
    ds = gdal.Open(str(arcview / "Temp" / name))
    band = ds.GetRasterBand(1)
    arr = band.ReadAsArray().astype(np.float64)
    nd = band.GetNoDataValue()
    if nd is not None:
        arr[arr == nd] = np.nan
    return arr


def main(arcview: Path, report: Path) -> None:
    arcview = Path(arcview)
    dem = read_ascii(arcview / "Data" / "elevation.asc")
    lat: Lattice = dem.lattice
    landuse = read_ascii(arcview / "Data" / "landuse.asc")
    soil = read_ascii(arcview / "Data" / "soil.asc")
    fill = temp(arcview, "fill1")
    fdir = temp(arcview, "grid1")
    valid = ~np.isnan(fdir)
    acc_ref = temp(arcview, "grid3")
    order_ref = temp(arcview, "grid5")
    slope_ref = temp(arcview, "grid9")
    link_ref = temp(arcview, "grid10")
    manning_ref = temp(arcview, "grid21")
    vel_ref = temp(arcview, "grid27")
    radius_ref = temp(arcview, "grid7")
    rows = []
    q = QgisProcess()
    ids = lambda a: np.where(a > 0, a, np.nan).astype(float)  # noqa: E731

    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        # Flow direction from ArcView's filled DEM: ArcInfo rules (the default), and
        # the directions of QGIS Wang & Liu, which on a filled DEM only resolves flats.
        arcinfo = np.where(valid, d8.esri_flow_direction(fill, valid), np.nan)
        rows.append(compare_arrays("flowdir (ArcInfo rules)", arcinfo, fdir))
        _, ours = fill_and_direction(q, dem.with_data(fill), "wangliu", work, None)
        ours = np.where(valid, ours, np.nan).astype(float)
        rows.append(compare_arrays("flowdir (QGIS Wang & Liu)", ours, fdir))

        net = d8.build_network(np.nan_to_num(fdir).astype(np.int64), valid)
        acc = d8.flow_accumulation(net)
        rows.append(compare_arrays("flowacc", acc, acc_ref))
        streams = valid & (acc >= 10)
        order = d8.shreve_order(net, streams)
        rows.append(compare_arrays("streamorder (Shreve)", ids(order), order_ref))
        links = d8.stream_links(net, valid & (acc >= 80000))
        rows.append(compare_arrays("link", ids(links), link_ref))
        rows.append(
            compare_arrays("watershed", ids(d8.watersheds(net, links)), temp(arcview, "grid11"))
        )

        slope = slope_percent(q, fill, ~np.isnan(temp(arcview, "grid4")), lat, 0.01, work, None)
        rows.append(compare_arrays("slope (gdal:slope)", slope, slope_ref))

    tabs, _ = wetspa.load_tables([arcview / "Table"])
    radius = wetspa.hydraulic_radius(acc_ref, lat.cellsize, tabs["radius"], OPTIONS)
    rows.append(compare_arrays("radius", np.where(valid, radius, np.nan), radius_ref))
    lu = np.nan_to_num(landuse.data).astype(np.int64)
    lu_valid = landuse.valid & valid
    stream_ref = ~np.isnan(order_ref)
    manning = wetspa.manning_n(
        lu, lu_valid, np.nan_to_num(order_ref), stream_ref, tabs["landuse_remap"], OPTIONS
    )
    rows.append(compare_arrays("manning", manning, manning_ref))
    s_ref = slope_ref / 100.0
    vel = wetspa.flow_velocity(manning_ref, radius_ref, s_ref, OPTIONS)
    rows.append(compare_arrays("velocity", vel, vel_ref))

    routing = wetspa.travel_times(
        net, lat.cellsize, vel_ref, radius_ref, s_ref, ~np.isnan(link_ref)
    )
    for i, name in enumerate(("t0_h", "delta_h", "t0_s", "delta_s")):
        rows.append(compare_arrays(name, routing[name], temp(arcview, f"grid{37 + i}")))

    so = np.nan_to_num(soil.data).astype(np.int64)
    so_valid = soil.valid
    group = tables.reclass(
        lu, tables.mapping(tabs["landuse_reclass"], "frmcover", "outcover"), landuse.valid
    )
    idx_valid = landuse.valid & so_valid & ~np.isnan(group)
    index = np.where(idx_valid, np.nan_to_num(group) * 100 + so, 0).astype(np.int64)
    runoff = wetspa.runoff_coefficient(
        index, idx_valid, s_ref, lu, tabs["runoff_coefficient"], OPTIONS
    )
    asc = arcview / "Ascii"
    rows.append(compare_arrays("runoff_co", runoff, read_ascii(asc / "runoff_co.asc").data))
    dep = wetspa.depression(index, idx_valid, s_ref, tabs["depression"])
    rows.append(compare_arrays("depression", dep, read_ascii(asc / "depression.asc").data))
    moist = wetspa.initial_moisture(acc_ref, slope_ref, lat.cell_area, 0.0)
    rows.append(
        compare_arrays(
            "moisture", moist, read_ascii(asc / "moisture.asc").data, Tolerance(abs=1e-6)
        )
    )

    text = markdown_report(rows, "project1 components, each step fed ArcView's own inputs")
    Path(report).write_text(text)
    print(text)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
