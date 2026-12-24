"""GeoTIFF exchange with the GIS tools (GDAL Python bindings, present in the QGIS image)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .grid import NODATA, Grid, Lattice


def _gdal():
    try:
        from osgeo import gdal, osr
    except ImportError as exc:  # pragma: no cover - only outside the QGIS image
        raise RuntimeError("GDAL Python bindings are needed: run in the QGIS Docker image") from exc
    gdal.UseExceptions()
    return gdal, osr


def write_tif(path: str | Path, grid: Grid, crs: str | None = None) -> Path:
    """Write ``grid`` as a single-band GeoTIFF (Float64, or Int32 for int grids)."""
    gdal, osr = _gdal()
    lat = grid.lattice
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    dtype = gdal.GDT_Int32 if grid.is_int else gdal.GDT_Float64
    ds = gdal.GetDriverByName("GTiff").Create(str(path), lat.ncols, lat.nrows, 1, dtype)
    top = lat.yll + lat.nrows * lat.cellsize
    ds.SetGeoTransform((lat.xll, lat.cellsize, 0.0, top, 0.0, -lat.cellsize))
    if crs:
        srs = osr.SpatialReference()
        srs.SetFromUserInput(crs)
        ds.SetProjection(srs.ExportToWkt())
    band = ds.GetRasterBand(1)
    band.SetNoDataValue(NODATA)
    if grid.is_int:
        band.WriteArray(np.where(grid.valid, grid.data, NODATA).astype(np.int32))
    else:
        band.WriteArray(np.where(np.isnan(grid.data), NODATA, grid.data))
    band.FlushCache()
    ds = None
    return path


def read_tif(path: str | Path, lattice: Lattice) -> np.ndarray:
    """Read band 1 as float64 with NaN for nodata; it must lie on ``lattice``."""
    gdal, _ = _gdal()
    ds = gdal.Open(str(path))
    if (ds.RasterYSize, ds.RasterXSize) != lattice.shape:
        raise ValueError(f"{path}: {ds.RasterYSize}x{ds.RasterXSize}, expected {lattice.shape}")
    band = ds.GetRasterBand(1)
    arr = band.ReadAsArray().astype(np.float64)
    nd = band.GetNoDataValue()
    if nd is not None:
        arr[arr == nd] = np.nan
    ds = None
    return arr


def read_any(path: str | Path) -> Grid:
    """Read any GDAL raster as a float :class:`Grid` (used for non-ASCII base maps)."""
    gdal, _ = _gdal()
    ds = gdal.Open(str(path))
    gt = ds.GetGeoTransform()
    if gt[2] or gt[4] or abs(abs(gt[5]) - gt[1]) > 1e-9 * gt[1]:
        raise ValueError(f"{path}: needs square, north-up cells")
    lat = Lattice(ds.RasterXSize, ds.RasterYSize, gt[0], gt[3] + gt[5] * ds.RasterYSize, gt[1])
    band = ds.GetRasterBand(1)
    arr = band.ReadAsArray().astype(np.float64)
    nd = band.GetNoDataValue()
    if nd is not None:
        arr[arr == nd] = np.nan
    ds = None
    return Grid(arr, lat)


def warp_to(
    path: str | Path, lattice: Lattice, crs: str | None = None, resampling: str = "mode"
) -> np.ndarray:
    """Resample any GDAL raster onto ``lattice`` (float64, NaN for nodata).

    ``crs`` is the lattice's CRS; a source without one is taken to be in it already (as
    ESRI ASCII grids without a ``.prj`` are). ``mode`` suits class maps (land use, soil):
    the most common class of the source cells in a target cell, or the nearest one when
    the target cells are smaller.
    """
    gdal, _ = _gdal()
    src = gdal.Open(str(path))
    xmin, xmax, ymin, ymax = lattice.extent()
    opts = {
        "format": "MEM",
        "outputBounds": (xmin, ymin, xmax, ymax),
        "width": lattice.ncols,
        "height": lattice.nrows,
        "resampleAlg": resampling,
        "outputType": gdal.GDT_Float64,
        "dstNodata": NODATA,
    }
    if crs:
        opts["dstSRS"] = crs
        if not src.GetProjection():
            opts["srcSRS"] = crs
    ds = gdal.Warp("", src, **opts)
    arr = ds.GetRasterBand(1).ReadAsArray().astype(np.float64)
    arr[arr == NODATA] = np.nan
    ds = src = None
    return arr


def declared_crs(path: str | Path) -> str | None:
    """CRS a vector layer declares itself, as WKT; None when it declares none.

    A GeoJSON file counts only with a ``crs`` member: OGR takes any other GeoJSON to be
    lon/lat (RFC 7946), but projects here often keep projected coordinates in GeoJSON
    without one, so those are taken to be in ``[project] crs`` already.
    """
    gdal, osr = _gdal()
    from osgeo import ogr

    path = Path(path)
    if path.suffix.lower() in (".geojson", ".json"):
        import json

        crs = json.loads(path.read_text(encoding="utf-8")).get("crs")
        name = ((crs or {}).get("properties") or {}).get("name") if isinstance(crs, dict) else None
        if not name:
            return None
        srs = osr.SpatialReference()
        srs.SetFromUserInput(str(name))
        return srs.ExportToWkt()
    ds = ogr.Open(str(path))
    if ds is None:
        return None
    srs = ds.GetLayer(0).GetSpatialRef()
    wkt = srs.ExportToWkt() if srs is not None else None
    ds = None
    return wkt


def vector_points(
    path: str | Path, field: str | None, crs: str | None = None
) -> list[tuple[float, float, int]]:
    """(x, y, value) of every point; value from ``field`` or 1..N in file order.

    With ``crs`` (the project CRS), points of a layer that declares another CRS are
    projected into it; a layer without a declared CRS is taken to be in ``crs`` already.
    """
    gdal, osr = _gdal()
    from osgeo import ogr

    transform = None
    source = declared_crs(path) if crs else None
    if source:
        src, dst = osr.SpatialReference(), osr.SpatialReference()
        src.ImportFromWkt(source)
        dst.SetFromUserInput(str(crs))
        if not src.IsSame(dst):
            for ref in (src, dst):
                ref.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
            transform = osr.CoordinateTransformation(src, dst)

    ds = ogr.Open(str(path))
    if ds is None:
        raise ValueError(f"cannot open vector layer {path}")
    layer = ds.GetLayer(0)
    names = [
        layer.GetLayerDefn().GetFieldDefn(i).GetName()
        for i in range(layer.GetLayerDefn().GetFieldCount())
    ]
    use = None
    if field:
        lower = {n.lower(): n for n in names}
        use = lower.get(field.lower())
    out = []
    for n, feat in enumerate(layer, start=1):
        geom = feat.GetGeometryRef()
        if geom is None:
            continue
        pt = geom.Centroid() if geom.GetGeometryName() != "POINT" else geom
        value = int(feat.GetField(use)) if use else n
        x, y = pt.GetX(), pt.GetY()
        if transform is not None:
            x, y = transform.TransformPoint(x, y)[:2]
        out.append((x, y, value))
    ds = None
    return out


def raster_header(path: str | Path) -> tuple[Lattice, float | None, str | None]:
    """Lattice, nodata value and CRS (WKT, None if none) of a GDAL raster, without its data."""
    gdal, _ = _gdal()
    ds = gdal.Open(str(path))
    gt = ds.GetGeoTransform()
    if gt[2] or gt[4] or abs(abs(gt[5]) - gt[1]) > 1e-9 * gt[1]:
        raise ValueError(f"{path}: needs square, north-up cells")
    lat = Lattice(ds.RasterXSize, ds.RasterYSize, gt[0], gt[3] + gt[5] * ds.RasterYSize, gt[1])
    nodata = ds.GetRasterBand(1).GetNoDataValue()
    wkt = ds.GetProjection() or None
    ds = None
    return lat, nodata, wkt


def band_info(path: str | Path) -> dict[str, Any]:
    """What a raster says about itself: ``bands``, ``data_type`` and ``unit`` of band 1
    (None if not given), and whether it is ``georeferenced``."""
    gdal, _ = _gdal()
    ds = gdal.Open(str(path))
    band = ds.GetRasterBand(1)
    out = {
        "bands": ds.RasterCount,
        "data_type": gdal.GetDataTypeName(band.DataType),
        "unit": band.GetUnitType() or None,
        "georeferenced": ds.GetGeoTransform(can_return_null=True) is not None,
    }
    band = ds = None
    return out


def rasterize_ids(path: str | Path, lattice: Lattice, field: str | None = None) -> np.ndarray:
    """Polygon ids burnt at cell centres of ``lattice`` (int64, 0 where no polygon).

    The id is the integer attribute ``field``, or 1..N in file order without one. The
    polygons must be in the grid's CRS (coordinates are burnt as they are).
    """
    gdal, _ = _gdal()
    from osgeo import ogr

    src = ogr.Open(str(path))
    if src is None:
        raise ValueError(f"cannot open vector layer {path}")
    layer = src.GetLayer(0)
    defn = layer.GetLayerDefn()
    names = {
        defn.GetFieldDefn(i).GetName().lower(): defn.GetFieldDefn(i).GetName()
        for i in range(defn.GetFieldCount())
    }
    use = names.get(field.lower()) if field else None
    if field and use is None:
        raise ValueError(f"{path}: no field {field!r}")
    mem = ogr.GetDriverByName("Memory").CreateDataSource("ids")
    out_layer = mem.CreateLayer("ids", None, ogr.wkbUnknown)
    out_layer.CreateField(ogr.FieldDefn("rffm_id", ogr.OFTInteger64))
    for n, feat in enumerate(layer, start=1):
        geom = feat.GetGeometryRef()
        if geom is None:
            continue
        f = ogr.Feature(out_layer.GetLayerDefn())
        f.SetGeometry(geom.Clone())
        f.SetField("rffm_id", int(feat.GetField(use)) if use else n)
        out_layer.CreateFeature(f)
    ds = gdal.GetDriverByName("MEM").Create("", lattice.ncols, lattice.nrows, 1, gdal.GDT_Int32)
    top = lattice.yll + lattice.nrows * lattice.cellsize
    ds.SetGeoTransform((lattice.xll, lattice.cellsize, 0.0, top, 0.0, -lattice.cellsize))
    gdal.RasterizeLayer(ds, [1], out_layer, options=["ATTRIBUTE=rffm_id"])
    arr = ds.GetRasterBand(1).ReadAsArray().astype(np.int64)
    ds = mem = src = None
    return arr
