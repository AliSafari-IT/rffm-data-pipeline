"""Make the elevation map of a project from downloaded files (``rffm-maps elevation``).

A downloaded DEM often comes in degrees, in several tiles, with other cells than the model
needs, or in feet. :func:`make_elevation` joins the files, puts them on a grid of square
cells in a projected coordinate system in metres, cuts them to a rectangle and converts feet
to metres. The result can be used as ``[inputs] elevation`` as it is.

The map is cut to a rectangle and never along a basin boundary: ``rffm-maps prepare`` finds
the boundary itself, and the flow near the edge needs the cells around it. The vertical datum
is not changed.

GDAL is needed (the QGIS image).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .gdalio import _gdal, declared_crs
from .grid import NODATA
from .inputs import METRES, crs_text, crs_unit, vertical_unit

FOOT = 0.3048
US_SURVEY_FOOT = 1200 / 3937
#: Metres per unit, by the names that GDAL and file formats use.
FEET = {
    **dict.fromkeys(("ft", "foot", "feet", "international foot"), FOOT),
    **dict.fromkeys(
        ("us survey foot", "us survey feet", "foot_us", "ftus", "us-ft", "us_survey_foot"),
        US_SURVEY_FOOT,
    ),
}
#: Largest result, in cells: a larger one is almost always a mistake in the cell size.
MAX_CELLS = 100_000_000
#: Elevations on land lie between these, in metres; others are often "no data" numbers.
LOWEST, HIGHEST = -500.0, 9000.0


class ElevationError(ValueError):
    """The elevation map cannot be made from these files and options."""


@dataclass
class ElevationResult:
    path: Path
    crs: str
    ncols: int
    nrows: int
    cell: float
    bounds: tuple[float, float, float, float]  # xmin, ymin, xmax, ymax
    min: float
    max: float
    resampling: str
    factor: float  # metres per unit of the input
    warnings: list[str] = field(default_factory=list)


def warp_elevation(files: Sequence[str | Path], crs: str, cell: float, resampling: str, **options):
    """The joined ``files`` on square cells of ``cell`` in ``crs``, as a GDAL dataset in memory.

    ``options`` go to ``gdal.Warp`` (e.g. ``outputBounds``). The grid lines lie on multiples
    of the cell size.
    """
    gdal, _ = _gdal()
    joined = gdal.BuildVRT("", [str(f) for f in files])
    return gdal.Warp(
        "",
        joined,
        format="MEM",
        dstSRS=crs,
        xRes=cell,
        yRes=cell,
        targetAlignedPixels=True,
        resampleAlg=resampling,
        dstNodata=NODATA,
        **options,
    )


def write_asc(source, path: Path, decimals: int | None = None) -> None:
    """Write a GDAL dataset as an ESRI ASCII grid with a ``.prj``."""
    gdal, _ = _gdal()
    opts = [f"DECIMAL_PRECISION={decimals}"] if decimals is not None else []
    gdal.Translate(str(path), source, format="AAIGrid", creationOptions=opts)
    path.with_name(path.name + ".aux.xml").unlink(missing_ok=True)


def make_elevation(
    files: Sequence[str | Path],
    output: str | Path,
    crs: str,
    cell: float,
    *,
    area: str | Path | None = None,
    bounds: Sequence[float] | None = None,
    margin: int = 10,
    unit: str | None = None,
    force: bool = False,
) -> ElevationResult:
    """Write the elevation map ``output`` (GeoTIFF or ``.asc``); see the module docstring.

    ``area`` is a vector layer and ``bounds`` is (xmin, ymin, xmax, ymax) in ``crs``; the map
    is cut to that rectangle with ``margin`` extra cells on each side. ``unit`` is ``metres``
    or ``feet`` for files that do not say it.
    """
    gdal, _ = _gdal()
    out = Path(output)
    files = [Path(f) for f in files]
    crs = _check_options(files, out, crs, cell, area, bounds, margin, unit, force)
    warnings: list[str] = []
    infos = _read_infos(files)
    factor = _factor(infos, unit, warnings)
    if any(i["data_type"] in ("Byte", "Int8") for i in infos):
        warnings.append(
            "the input holds 8-bit whole numbers (0 to 255); this looks like a picture, not "
            "elevations"
        )

    rectangle = None
    if area is not None:
        rectangle = area_bounds(area, crs)
    elif bounds is not None:
        rectangle = tuple(float(v) for v in bounds)
    # Without its vertical part: some GDAL versions convert feet themselves when it is there.
    source = _horizontal_wkt(infos[0]["wkt"])
    options: dict[str, Any] = {"srcSRS": source}
    if rectangle is not None:
        rectangle = _snap(rectangle, cell, margin)
        options["outputBounds"] = rectangle
        _check_size(rectangle, cell)

    try:
        joined = gdal.BuildVRT("", [str(f) for f in files])
        whole = gdal.AutoCreateWarpedVRT(joined, source, _reference(crs).ExportToWkt())
    except RuntimeError as exc:
        raise ElevationError(f"the files cannot be put in {crs}: {exc}") from None
    old_cell = whole.GetGeoTransform()[1]  # of the input, in metres
    if rectangle is None:
        size = (whole.RasterXSize * old_cell, whole.RasterYSize * old_cell)
        _check_size((0, 0, *size), cell)
    whole = joined = None
    resampling = "average" if cell > old_cell else "bilinear"
    grid = warp_elevation(files, crs, cell, resampling, outputType=gdal.GDT_Float64, **options)
    raw = grid.GetRasterBand(1).ReadAsArray()
    valid = np.isfinite(raw) & (raw != NODATA)
    if not valid.any():
        raise ElevationError(
            "the area does not overlap the elevation files. Check the coordinate system of the "
            "area: a GeoJSON without a 'crs' member is taken to be in --crs"
            if rectangle is not None
            else "no cell of the elevation files has a value"
        )
    scale, offset = infos[0]["scale"], infos[0]["offset"]
    values = np.where(valid, (raw * scale + offset) * factor, NODATA)
    low, high = float(values[valid].min()), float(values[valid].max())
    if rectangle is not None and not valid.all():
        share = 1 - valid.mean()
        warnings.append(
            f"{int((~valid).sum()):,} cells of the rectangle ({share:.1%}) have no elevation. "
            "Add the missing files if they lie in or near your basin"
        )
    if low < LOWEST or high > HIGHEST:
        warnings.append(
            f"elevations from {low:g} to {high:g} m are not possible on land. The files may have "
            "another unit, or a 'no data' number that they do not name"
        )

    _write(grid, values, out)
    gt = grid.GetGeoTransform()
    ncols, nrows = grid.RasterXSize, grid.RasterYSize
    return ElevationResult(
        path=out,
        crs=crs,
        ncols=ncols,
        nrows=nrows,
        cell=cell,
        bounds=(gt[0], gt[3] - nrows * cell, gt[0] + ncols * cell, gt[3]),
        min=low,
        max=high,
        resampling=resampling,
        factor=factor,
        warnings=warnings,
    )


def _check_options(files, out, crs, cell, area, bounds, margin, unit, force) -> str:
    if not files:
        raise ElevationError("give at least one elevation file")
    if not (math.isfinite(cell) and cell > 0):
        raise ElevationError("the cell size must be above 0 metres")
    if margin < 0:
        raise ElevationError("the margin must be 0 or more cells")
    if area is not None and bounds is not None:
        raise ElevationError("give an area or bounds, not both")
    if bounds is not None and not (bounds[0] < bounds[2] and bounds[1] < bounds[3]):
        raise ElevationError("bounds must be XMIN YMIN XMAX YMAX, with each MIN below its MAX")
    if unit not in (None, "metres", "feet"):
        raise ElevationError("the unit must be metres or feet")
    if out.suffix.lower() not in (".tif", ".tiff", ".asc"):
        raise ElevationError(f"{out}: the result must be a .tif or .asc file")
    if any(f.resolve() == out.resolve() for f in files):
        raise ElevationError(f"{out} is one of the input files; choose another name")
    if out.exists() and not force:
        raise ElevationError(f"{out} exists already (use --force to replace it)")
    text = crs_text(crs)
    srs = _reference(text)
    if srs is None:
        raise ElevationError(f"unknown coordinate system {crs!r}; use an EPSG code (EPSG:32631)")
    other = crs_unit(text)
    if other or not srs.IsProjected():
        what = f"has coordinates in {other}" if other else "is not a projected system"
        raise ElevationError(
            f"{text} {what}. The result must be in metres, for example in the UTM zone of "
            "your basin"
        )
    return text


def _reference(text: str | None):
    _, osr = _gdal()
    osr.UseExceptions()
    srs = osr.SpatialReference()
    try:
        srs.SetFromUserInput(text or "")
    except RuntimeError:
        return None
    srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return srs


def _horizontal_wkt(wkt: str) -> str:
    srs = _reference(wkt)
    srs.StripVertical()
    srs.DemoteTo2D()
    return srs.ExportToWkt()


def _read_infos(files: list[Path]) -> list[dict[str, Any]]:
    """Type, unit and scale of each file; stops when they cannot be joined."""
    gdal, _ = _gdal()
    infos = []
    first = None
    for path in files:
        if not path.exists():
            raise ElevationError(f"no file {path}")
        try:
            ds = gdal.Open(str(path))
        except RuntimeError as exc:
            raise ElevationError(f"{path} cannot be read as a map: {exc}") from None
        if ds.RasterCount != 1:
            raise ElevationError(
                f"{path} has {ds.RasterCount} bands. An elevation map (DEM) has one band"
            )
        if ds.GetGeoTransform(can_return_null=True) is None:
            raise ElevationError(f"{path} has no georeference (no position and cell size)")
        wkt = ds.GetProjection()
        if not wkt:
            raise ElevationError(
                f"{path} has no coordinate system. Look it up where you downloaded the file, "
                "and add it first, for example with gdal_edit.py -a_srs EPSG:<number>"
            )
        srs = _reference(wkt)
        if first is None:
            first = srs
        elif not srs.IsSame(first):
            raise ElevationError(
                f"{path} ({srs.GetName()}) has another coordinate system than {files[0]} "
                f"({first.GetName()}). Run the command for each group of files, or reproject them"
            )
        band = ds.GetRasterBand(1)
        infos.append(
            {
                "path": path,
                "wkt": wkt,
                "data_type": gdal.GetDataTypeName(band.DataType),
                "unit": band.GetUnitType() or vertical_unit(wkt),
                "scale": 1.0 if band.GetScale() is None else band.GetScale(),
                "offset": band.GetOffset() or 0.0,
            }
        )
        band = ds = None
    for what in ("data_type", "scale", "offset"):  # GDAL cannot join these
        if len({i[what] for i in infos}) > 1:
            raise ElevationError(
                f"the files do not store their numbers in the same way ({what}: "
                f"{', '.join(sorted({str(i[what]) for i in infos}))}); convert them first"
            )
    return infos


def _factor(infos: list[dict[str, Any]], unit: str | None, warnings: list[str]) -> float:
    """Metres per unit of the files."""
    names = {(i["unit"] or "").strip().lower() for i in infos}
    if len(names) > 1:
        listed = ", ".join(f"{i['path']}: {i['unit'] or 'not given'}" for i in infos)
        raise ElevationError(f"the files have different units ({listed}); convert them first")
    name = names.pop()
    known = 1.0 if name in METRES else FEET.get(name)
    if unit is None:
        if known is None:
            said = f"names the unit {name!r}" if name else "does not name its unit"
            raise ElevationError(
                f"{infos[0]['path']} {said}. Look it up where you downloaded the file, and add "
                "--unit metres or --unit feet"
            )
        return known
    if unit == "metres":
        chosen = 1.0
    else:
        chosen = known if known not in (None, 1.0) else FOOT
    if name and chosen != known:
        warnings.append(f"the files name the unit {name!r}, but --unit {unit} was used")
    return chosen


def area_bounds(path: str | Path, crs: str) -> tuple[float, float, float, float]:
    """(xmin, ymin, xmax, ymax) in ``crs`` of all shapes of a vector layer.

    As elsewhere, a layer that declares no coordinate system is taken to be in ``crs``.
    """
    _, osr = _gdal()
    from osgeo import ogr

    if not Path(path).exists():
        raise ElevationError(f"no file {path}")
    try:
        source = declared_crs(path)
        ds = ogr.Open(str(path))
    except (RuntimeError, ValueError) as exc:
        raise ElevationError(f"{path} cannot be read as a vector layer: {exc}") from None
    if ds is None:
        raise ElevationError(f"{path} cannot be read as a vector layer")
    transform = None
    if source:
        transform = osr.CoordinateTransformation(_reference(source), _reference(crs))
    boxes = []
    for feature in ds.GetLayer(0):
        shape = feature.GetGeometryRef()
        if shape is None or shape.IsEmpty():
            continue
        shape = shape.Clone()
        if transform is not None:
            shape.AssignSpatialReference(None)
            try:
                shape.Transform(transform)
            except RuntimeError as exc:
                raise ElevationError(f"{path} cannot be put in {crs}: {exc}") from None
        boxes.append(shape.GetEnvelope())  # xmin, xmax, ymin, ymax
    ds = None
    if not boxes:
        raise ElevationError(f"{path} has no shapes")
    x0, x1, y0, y1 = zip(*boxes, strict=True)
    box = (min(x0), min(y0), max(x1), max(y1))
    if not all(math.isfinite(v) for v in box):
        raise ElevationError(f"{path} lies outside the region of {crs}")
    return box


def _snap(box: Sequence[float], cell: float, margin: int) -> tuple[float, float, float, float]:
    """The box on multiples of the cell size, with ``margin`` cells around it."""
    x0, y0 = (math.floor(v / cell + 1e-6) - margin for v in box[:2])
    x1, y1 = (math.ceil(v / cell - 1e-6) + margin for v in box[2:])
    x1, y1 = max(x1, x0 + 1), max(y1, y0 + 1)  # a point without a margin: one cell
    return (x0 * cell, y0 * cell, x1 * cell, y1 * cell)


def _check_size(box: Sequence[float], cell: float) -> None:
    cells = (box[2] - box[0]) / cell * ((box[3] - box[1]) / cell)
    if cells > MAX_CELLS:
        raise ElevationError(
            f"the map would have {cells / 1e6:,.0f} million cells. Choose larger cells, or cut "
            "the map with --area or --bounds"
        )


def _write(grid, values: np.ndarray, out: Path) -> None:
    gdal, _ = _gdal()
    out.parent.mkdir(parents=True, exist_ok=True)
    ny, nx = values.shape
    result = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Float32)
    result.SetGeoTransform(grid.GetGeoTransform())
    result.SetProjection(grid.GetProjection())
    band = result.GetRasterBand(1)
    band.SetNoDataValue(NODATA)
    band.SetUnitType("m")
    band.WriteArray(values.astype(np.float32))
    if out.suffix.lower() == ".asc":
        write_asc(result, out, decimals=3)
    else:
        options = ["COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES"]
        gdal.Translate(str(out), result, format="GTiff", creationOptions=options)


def maps_toml_lines(result: ElevationResult) -> str:
    """The lines for ``maps.toml``; the path is relative to the likely project folder."""
    path = result.path.resolve()
    root = next((p for p in path.parents if (p / "maps.toml").exists()), None)
    if root is None:
        root = path.parent.parent if path.parent.name == "data" else path.parent
    return (
        f'[project]\ncrs = "{result.crs}"\n\n'
        f'[inputs]\nelevation = "{path.relative_to(root).as_posix()}"\n'
    )
