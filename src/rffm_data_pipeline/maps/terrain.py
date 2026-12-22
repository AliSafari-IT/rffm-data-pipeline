"""Generic terrain step: every DEM- and station-derived map, independent of any model.

GIS algorithms run through ``qgis_process`` (QGIS native, GRASS, GDAL); the walks along a
given D8 network are done in :mod:`.d8`. The chain mirrors the ArcView WetSpa extension:

1. optional lowering of drainage features (sewers, roads, canals; manual 4.3.7);
2. fill sinks (``native:fillsinkswangliu`` or ``grass:r.fill.dir``) and D8 flow direction
   in ArcInfo codes: ArcInfo's rules for ties and flats applied to the filled DEM
   (``direction = "arcinfo"``), or the fill algorithm's own directions converted
   (``direction = "qgis"``);
3. mask (cells with a flow direction, or the catchment of ``outlet``);
4. flow accumulation, stream network ``acc >= stream_threshold``, Shreve order;
5. stream links ``acc >= subcatchment_threshold`` (split at gauges) and their watersheds;
6. slope in percent (``gdal:slope``, Horn), the channel slope computed on the stream
   cells alone and laid over the land slope, raised to ``min_slope``;
7. Thiessen grids per station layer (``native:voronoipolygons`` + ``gdal:rasterize``).
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import d8
from .config import ProjectConfig, TerrainOptions
from .gdalio import read_any, read_tif, vector_points, write_tif
from .grid import NODATA, Grid, Lattice, read_ascii
from .qgis import Runner as QgisProcess

log = logging.getLogger(__name__)


@dataclass
class TerrainMaps:
    """Products of the terrain step; float arrays use NaN, int arrays 0 off the domain."""

    lattice: Lattice
    elevation: np.ndarray  # filled DEM
    mask: np.ndarray  # bool
    flow_direction: np.ndarray  # ArcInfo codes, 0 outside
    network: d8.FlowNetwork
    accumulation: np.ndarray
    streams: np.ndarray  # bool
    stream_order: np.ndarray  # Shreve, 0 off-stream
    links: np.ndarray  # link id, 0 off-link
    subcatchments: np.ndarray  # watershed id per link, 0 outside
    slope: np.ndarray  # percent
    thiessen: dict[str, np.ndarray] = field(default_factory=dict)  # station value, 0 outside
    outlet_cell: tuple[int, int] | None = None
    notes: list[str] = field(default_factory=list)

    def grid(self, data: np.ndarray) -> Grid:
        return Grid(data, self.lattice)

    def int_grid(self, data: np.ndarray) -> Grid:
        out = np.where(self.mask & (data != 0), data, NODATA).astype(np.int64)
        return Grid(out, self.lattice)

    def float_grid(self, data: np.ndarray) -> Grid:
        return Grid(np.where(self.mask, data, np.nan), self.lattice)


def load_base_map(path: Path) -> Grid:
    if path.suffix.lower() == ".asc":
        return read_ascii(path)
    return read_any(path)


def run_terrain(cfg: ProjectConfig, qgis: QgisProcess, work: Path) -> TerrainMaps:
    opts = cfg.terrain
    work.mkdir(parents=True, exist_ok=True)
    dem = load_base_map(cfg.elevation)
    lat = dem.lattice
    notes: list[str] = []

    elev = dem.data.copy()
    if opts.drainage:
        elev = lower_drainage(qgis, elev, lat, opts, work, cfg.crs)
        notes.append(f"lowered {len(opts.drainage)} drainage layer(s) before filling")

    filled, fdir = fill_and_direction(qgis, Grid(elev, lat), opts.fill, work, cfg.crs)
    valid = ~np.isnan(filled) & ~np.isnan(dem.data)
    if opts.direction == "arcinfo":
        fdir = d8.esri_flow_direction(filled, valid)
    fdir = np.where(valid, fdir, 0)

    net = d8.build_network(fdir, valid)
    acc = d8.flow_accumulation(net)

    outlet_cell = None
    if opts.outlet is not None:
        fdir, valid, outlet_cell = catchment(
            fdir, valid, lat, opts.outlet, opts.outlet_snap, net, acc
        )
        net = d8.build_network(fdir, valid)
        acc = d8.flow_accumulation(net)
        notes.append(f"catchment of outlet cell {outlet_cell}: {int(valid.sum())} cells")

    streams, order = stream_network(net, acc, valid, opts.stream_threshold)
    gauges = vector_points(opts.gauges, None, cfg.crs) if opts.gauges is not None else None
    links, subcatchments, n_breaks = link_maps(
        net, acc, valid, lat, opts.link_threshold, gauges, opts.outlet_snap
    )
    if gauges is not None:
        notes.append(f"stream links split at {n_breaks} gauge(s)")

    filled_masked = np.where(valid, filled, np.nan)
    slope = slope_percent(qgis, filled_masked, streams, lat, opts.min_slope, work, cfg.crs)

    thiessen = {}
    for key, path in cfg.stations.items():
        points = vector_points(path, opts.station_id_field, cfg.crs)
        if not points:
            raise ValueError(f"{path}: no station points")
        thiessen[key] = thiessen_grid(qgis, points, lat, valid, work, key)

    return TerrainMaps(
        lattice=lat,
        elevation=filled_masked,
        mask=valid,
        flow_direction=np.where(valid, fdir, 0),
        network=net,
        accumulation=acc,
        streams=streams,
        stream_order=order,
        links=links,
        subcatchments=subcatchments,
        slope=slope,
        thiessen=thiessen,
        outlet_cell=outlet_cell,
        notes=notes,
    )


def catchment(
    fdir: np.ndarray,
    valid: np.ndarray,
    lat: Lattice,
    outlet: tuple[float, float],
    snap: int,
    net: d8.FlowNetwork | None = None,
    acc: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, tuple[int, int]]:
    """Restrict ``fdir`` to the cells draining through ``outlet``.

    The outlet snaps to the cell of largest accumulation within ``snap`` cells. Returns
    the masked directions (0 outside), the catchment mask and the outlet cell. ``net``
    and ``acc`` may be passed when already computed for ``fdir``.
    """
    if net is None:
        net = d8.build_network(fdir, valid)
    if acc is None:
        acc = d8.flow_accumulation(net)
    cell = snap_to_max(np.where(valid, acc, np.nan), lat, outlet, snap)
    inside = d8.upstream_of(net, cell[0] * lat.ncols + cell[1])
    return np.where(inside, fdir, 0), inside, cell


def stream_network(
    net: d8.FlowNetwork, acc: np.ndarray, valid: np.ndarray, threshold: float
) -> tuple[np.ndarray, np.ndarray]:
    """Stream cells (``acc >= threshold``) and their Shreve order (0 off-stream)."""
    streams = valid & (acc >= threshold)
    return streams, d8.shreve_order(net, streams)


def link_maps(
    net: d8.FlowNetwork,
    acc: np.ndarray,
    valid: np.ndarray,
    lat: Lattice,
    threshold: float,
    gauges: list[tuple[float, float, int]] | None = None,
    snap: int = 5,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Stream links on ``acc >= threshold``, split at ``gauges``, and their watersheds.

    Each gauge snaps to the link cell of largest accumulation within ``snap`` cells.
    Returns links, watersheds and the number of gauge cells used.
    """
    link_streams = valid & (acc >= threshold)
    breaks = None
    if gauges:
        breaks = np.zeros(lat.shape, dtype=bool)
        for x, y, _ in gauges:
            r, c = snap_to_max(np.where(link_streams, acc, np.nan), lat, (x, y), snap)
            breaks[r, c] = True
    links = d8.stream_links(net, link_streams, breaks)
    n_breaks = int(breaks.sum()) if breaks is not None else 0
    return links, d8.watersheds(net, links), n_breaks


def terrain_from_grids(
    elevation: Grid,
    flow_direction: Grid,
    stream_order: Grid,
    links: Grid,
    subcatchments: Grid,
    slope: Grid,
    thiessen: dict[str, Grid] | None = None,
) -> TerrainMaps:
    """Rebuild :class:`TerrainMaps` from the terrain step's written maps.

    The mask is where ``elevation`` is valid; accumulation and the D8 network are
    recomputed from ``flow_direction`` and the streams are the cells of Shreve order > 0.
    Used to run a model recipe on terrain maps made elsewhere (the QGIS processing model).
    """
    lat = elevation.lattice
    for name, g in (
        ("flow_direction", flow_direction),
        ("stream_order", stream_order),
        ("links", links),
        ("subcatchments", subcatchments),
        ("slope", slope),
        *((f"thiessen_{k}", v) for k, v in (thiessen or {}).items()),
    ):
        if not g.lattice.same_as(lat):
            raise ValueError(f"{name} does not share the elevation grid's extent and cell size")

    def ints(g: Grid) -> np.ndarray:
        return np.where(mask, np.nan_to_num(g.as_float()), 0).astype(np.int64)

    mask = elevation.valid
    fdir = ints(flow_direction)
    net = d8.build_network(fdir, mask)
    order = ints(stream_order)
    return TerrainMaps(
        lattice=lat,
        elevation=np.where(mask, elevation.as_float(), np.nan),
        mask=mask,
        flow_direction=fdir,
        network=net,
        accumulation=d8.flow_accumulation(net),
        streams=order > 0,
        stream_order=order,
        links=ints(links),
        subcatchments=ints(subcatchments),
        slope=np.where(mask, slope.as_float(), np.nan),
        thiessen={k: ints(v) for k, v in (thiessen or {}).items()},
    )


def fill_and_direction(
    qgis: QgisProcess, dem: Grid, method: str, work: Path, crs: str | None
) -> tuple[np.ndarray, np.ndarray]:
    """Filled DEM (float, NaN outside) and ArcInfo-coded D8 directions (0 = none)."""
    src = write_tif(work / "elevation_in.tif", dem, crs)
    if method == "grass":
        qgis.run(
            "grass:r.fill.dir",
            {
                "input": src,
                "format": 0,
                "output": work / "filled.tif",
                "direction": work / "direction.tif",
                "areas": work / "fill_areas.tif",
            },
        )
        filled = read_tif(work / "filled.tif", dem.lattice)
        fdir = d8.degrees_to_esri(read_tif(work / "direction.tif", dem.lattice))
    else:
        qgis.run(
            "native:fillsinkswangliu",
            {
                "INPUT": src,
                "BAND": 1,
                "MIN_SLOPE": 0.0,
                "OUTPUT_FILLED_DEM": work / "filled.tif",
                "OUTPUT_FLOW_DIRECTIONS": work / "direction.tif",
            },
        )
        filled = read_tif(work / "filled.tif", dem.lattice)
        fdir = d8.wangliu_to_esri(read_tif(work / "direction.tif", dem.lattice))
    return filled, fdir


def lower_drainage(
    qgis: QgisProcess,
    elev: np.ndarray,
    lat: Lattice,
    opts: TerrainOptions,
    work: Path,
    crs: str | None,
) -> np.ndarray:
    """Lower the cells under each drainage layer; a cell takes the largest lowering."""
    lowering = np.zeros(lat.shape)
    for i, layer in enumerate(opts.drainage):
        burnt = rasterize(qgis, layer.path, lat, work / f"drainage_{i}.tif", burn=1.0)
        lowering = np.where(burnt > 0, np.maximum(lowering, layer.lower), lowering)
    return elev - lowering


def rasterize(
    qgis: QgisProcess,
    vector: Path,
    lat: Lattice,
    out: Path,
    burn: float | None = None,
    field_name: str | None = None,
) -> np.ndarray:
    """Burn a vector layer onto ``lat`` (cell centres); 0 where nothing is burnt."""
    xmin, xmax, ymin, ymax = lat.extent()
    params = {
        "INPUT": vector,
        "UNITS": 1,
        "WIDTH": lat.cellsize,
        "HEIGHT": lat.cellsize,
        "EXTENT": f"{xmin},{xmax},{ymin},{ymax}",
        "NODATA": 0,
        "INIT": 0,
        "DATA_TYPE": 5,  # Float32
        "OUTPUT": out,
    }
    if field_name:
        params["FIELD"] = field_name
    else:
        params["BURN"] = burn if burn is not None else 1.0
    qgis.run("gdal:rasterize", params)
    return np.nan_to_num(read_tif(out, lat), nan=0.0)


def slope_percent(
    qgis: QgisProcess,
    filled: np.ndarray,
    streams: np.ndarray,
    lat: Lattice,
    min_slope: float,
    work: Path,
    crs: str | None,
) -> np.ndarray:
    """Land slope with the channel slope laid over the stream cells (percent rise).

    ArcView: ``CON(ISNULL(stream), SLOPE(fill), SLOPE(stream * fill))`` with Horn's
    method; neighbours outside the grid or the stream take the centre value, as with
    ``gdaldem -compute_edges``.
    """
    valid = ~np.isnan(filled)
    land_src = write_tif(work / "slope_dem.tif", Grid(filled, lat), crs)
    stream_dem = np.where(streams & valid, filled, np.nan)
    stream_src = write_tif(work / "slope_stream_dem.tif", Grid(stream_dem, lat), crs)
    slopes = []
    for src, name in ((land_src, "slope_land.tif"), (stream_src, "slope_stream.tif")):
        qgis.run(
            "gdal:slope",
            {
                "INPUT": src,
                "BAND": 1,
                "SCALE": 1.0,
                "AS_PERCENT": True,
                "COMPUTE_EDGES": True,
                "ZEVENBERGEN": False,
                "OUTPUT": work / name,
            },
        )
        slopes.append(read_tif(work / name, lat))
    land, channel = slopes
    slope = np.where(streams, channel, land)
    if min_slope > 0:
        slope = np.where(slope < min_slope, min_slope, slope)
    return np.where(valid, slope, np.nan)


def snap_to_max(
    acc: np.ndarray, lat: Lattice, xy: tuple[float, float], radius: int
) -> tuple[int, int]:
    """Cell with the largest accumulation within ``radius`` cells of point ``xy``."""
    r0, c0 = lat.cell_of(*xy)
    if not (0 <= r0 < lat.nrows and 0 <= c0 < lat.ncols):
        raise ValueError(f"point {xy} lies outside the grid")
    r1, r2 = max(r0 - radius, 0), min(r0 + radius + 1, lat.nrows)
    c1, c2 = max(c0 - radius, 0), min(c0 + radius + 1, lat.ncols)
    window = acc[r1:r2, c1:c2]
    if np.all(np.isnan(window)):
        raise ValueError(f"no valid cell within {radius} cells of {xy}")
    k = int(np.nanargmax(window))
    return r1 + k // window.shape[1], c1 + k % window.shape[1]


def nearest_station(points: list[tuple[float, float, int]], lat: Lattice) -> np.ndarray:
    """Value of the station nearest to each cell centre (first station on ties)."""
    rows, cols = np.mgrid[0 : lat.nrows, 0 : lat.ncols]
    x = lat.xll + (cols + 0.5) * lat.cellsize
    y = lat.yll + (lat.nrows - rows - 0.5) * lat.cellsize
    d2 = np.stack([(x - px) ** 2 + (y - py) ** 2 for px, py, _ in points])
    values = np.array([v for _, _, v in points])
    return values[np.argmin(d2, axis=0)]


def thiessen_grid(
    qgis: QgisProcess,
    points: list[tuple[float, float, int]],
    lat: Lattice,
    mask: np.ndarray,
    work: Path,
    key: str,
) -> np.ndarray:
    """Station value of the nearest station for every mask cell (Voronoi, rasterised).

    ``points`` are (x, y, station value) in the grid's coordinates.
    """
    if not points:
        raise ValueError("no station points")
    if len(points) < 3:
        # QGIS's Voronoi needs 3 points; with 1 or 2 the cells are the nearest station's
        # (one station: the whole mask, as the WetSpa manual prescribes).
        return np.where(mask, nearest_station(points, lat), 0).astype(np.int64)
    # Points with a known value field, so Voronoi cells carry the station value.
    features = [
        {
            "type": "Feature",
            "properties": {"station": v},
            "geometry": {"type": "Point", "coordinates": [x, y]},
        }
        for x, y, v in points
    ]
    pts_path = work / f"stations_{key}.geojson"
    pts_path.write_text(json.dumps({"type": "FeatureCollection", "features": features}))
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    xmin, xmax, ymin, ymax = lat.extent()
    need = max(min(xs) - xmin, xmax - max(xs), min(ys) - ymin, ymax - max(ys), 0.0)
    base = max(max(xs) - min(xs), max(ys) - min(ys), lat.cellsize)
    buffer_pct = 100.0 * need / base + 50.0
    voronoi = work / f"thiessen_{key}.gpkg"
    qgis.run(
        "native:voronoipolygons",
        {"INPUT": pts_path, "BUFFER": buffer_pct, "COPY_ATTRIBUTES": True, "OUTPUT": voronoi},
    )
    values = rasterize(qgis, voronoi, lat, work / f"thiessen_{key}.tif", field_name="station")
    out = np.where(mask, np.rint(values), 0).astype(np.int64)
    if np.any(mask & (out == 0)):
        log.warning("thiessen_%s: %d mask cells not covered", key, int(np.sum(mask & (out == 0))))
    return out
