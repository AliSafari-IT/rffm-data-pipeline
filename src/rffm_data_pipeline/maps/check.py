"""Input grid check (``rffm-maps check-grids``): headers, extent, NODATA holes, user layers.

Every input raster of a project is compared with the elevation grid, which sets the model
grid: column and row counts, lower-left corner, cell size, NODATA value and CRS. A map off
that grid is resampled by ``prepare`` unless ``[project] strict = true``; this check says
which maps that would be, and, in strict mode, fails instead.

NODATA holes are cells inside the catchment mask where an input has no value. The mask is
the prepared ``mask.asc`` when ``prepare`` has run, else the elevation grid's own extent
(its valid cells plus the NODATA holes they enclose).

A user flow-direction grid (ArcInfo codes) and a subbasin layer (raster, or polygons burnt
at cell centres) are optional and only compared with the derived ``flowdir`` and
``watershed``: flow directions stay derived from the DEM, so runs stay reproducible.
"""

from __future__ import annotations

import re
from collections import deque
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from .compare import _relabel
from .config import ProjectConfig
from .grid import NODATA, Grid, Lattice, read_ascii, read_header, write_ascii

#: Vector formats taken as subbasin polygons; anything else is read as a raster.
VECTOR_SUFFIXES = {".shp", ".gpkg", ".geojson", ".json", ".kml", ".gml", ".sqlite", ".tab"}
#: ArcInfo D8 codes.
D8_CODES = (1, 2, 4, 8, 16, 32, 64, 128)
#: Cells listed per finding in the report.
SAMPLE = 5


@dataclass
class LayerHeader:
    name: str
    path: str
    ncols: int | None = None
    nrows: int | None = None
    xllcorner: float | None = None
    yllcorner: float | None = None
    cellsize: float | None = None
    nodata: float | None = None
    crs: str | None = None  # CRS name, or None when the layer has none
    crs_source: str = ""  # ".prj", "raster", "[project] crs" or ""
    differences: list[str] = field(default_factory=list)  # from the elevation grid
    notes: list[str] = field(default_factory=list)  # informational (NODATA value, CRS)
    error: str | None = None

    @property
    def on_grid(self) -> bool:
        return self.error is None and not self.differences


@dataclass
class Holes:
    name: str
    cells: int
    sample: list[tuple[int, int, float, float]]  # row, col, x, y


@dataclass
class LayerComparison:
    """A user layer against the derived one, inside the mask."""

    name: str  # "flowdir" or "subbasins"
    derived: str  # derived map it is compared with
    compared_cells: int
    differing_cells: int
    sample: list[tuple[int, int, float, float]]
    notes: list[str] = field(default_factory=list)
    diff_grid: str | None = None

    @property
    def differing_share(self) -> float:
        return self.differing_cells / self.compared_cells if self.compared_cells else 0.0


@dataclass
class GridCheck:
    project: str
    strict: bool
    mask_source: str
    mask_cells: int
    layers: list[LayerHeader]
    holes: list[Holes]
    comparisons: list[LayerComparison]
    notes: list[str] = field(default_factory=list)

    @property
    def mismatches(self) -> list[LayerHeader]:
        return [layer for layer in self.layers if not layer.on_grid]

    @property
    def failed(self) -> bool:
        """True when strict and a layer is off the elevation grid or unreadable."""
        return self.strict and bool(self.mismatches)

    def as_dict(self) -> dict:
        out = asdict(self)
        out["failed"] = self.failed
        for c, d in zip(self.comparisons, out["comparisons"], strict=True):
            d["differing_share"] = c.differing_share
        return out


def crs_name(wkt: str | None) -> str | None:
    """The CRS name of a WKT string (first quoted name), or the text itself if not WKT."""
    if not wkt or not wkt.strip():
        return None
    m = re.match(r'\s*[A-Z_]+\s*\[\s*"([^"]+)"', wkt)
    return m.group(1) if m else wkt.strip()


def _norm_crs(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", name.lower().replace("wgs_1984", "wgs84"))


def _same_crs(a: str, b: str, wkt_a: str | None, wkt_b: str | None) -> bool:
    if _norm_crs(a) == _norm_crs(b):
        return True
    try:  # an exact answer when GDAL is there (EPSG code vs WKT, aliases)
        from osgeo import osr
    except ImportError:
        return False
    sa, sb = osr.SpatialReference(), osr.SpatialReference()
    try:
        sa.SetFromUserInput(wkt_a or a)
        sb.SetFromUserInput(wkt_b or b)
    except Exception:  # noqa: BLE001 - an unparseable CRS is just "different"
        return False
    return bool(sa.IsSame(sb))


def read_layer_header(name: str, path: Path) -> tuple[LayerHeader, Lattice | None, str | None]:
    """Header of one raster; ``error`` set when it cannot be read."""
    head = LayerHeader(name, str(path))
    if not path.exists():
        head.error = "file not found"
        return head, None, None
    wkt = None
    try:
        if path.suffix.lower() == ".asc":
            lat, nodata, _ = read_header(path)
            prj = path.with_suffix(".prj")
            if prj.exists():
                wkt = prj.read_text(encoding="ascii", errors="replace")
                head.crs_source = ".prj"
        else:
            from .gdalio import raster_header

            lat, nodata, wkt = raster_header(path)
            head.crs_source = "raster" if wkt else ""
    except (ValueError, OSError, RuntimeError) as exc:
        head.error = str(exc)
        return head, None, None
    head.ncols, head.nrows = lat.ncols, lat.nrows
    head.xllcorner, head.yllcorner, head.cellsize = lat.xll, lat.yll, lat.cellsize
    head.nodata = nodata
    head.crs = crs_name(wkt)
    return head, lat, wkt


def _differences(head: LayerHeader, lat: Lattice, ref: Lattice, tol: float = 1e-3) -> list[str]:
    out = []
    if (lat.ncols, lat.nrows) != (ref.ncols, ref.nrows):
        out.append(f"size {lat.ncols} x {lat.nrows} (elevation {ref.ncols} x {ref.nrows})")
    if abs(lat.cellsize - ref.cellsize) > tol * ref.cellsize:
        out.append(f"cellsize {_num(lat.cellsize)} (elevation {_num(ref.cellsize)})")
    if abs(lat.xll - ref.xll) > tol * ref.cellsize or abs(lat.yll - ref.yll) > tol * ref.cellsize:
        dx = (lat.xll - ref.xll) / ref.cellsize
        dy = (lat.yll - ref.yll) / ref.cellsize
        out.append(
            f"lower-left corner ({_num(lat.xll)}, {_num(lat.yll)}) (elevation "
            f"({_num(ref.xll)}, {_num(ref.yll)}); shifted {dx:+.3g}, {dy:+.3g} cells)"
        )
    return out


def enclosed_holes(valid: np.ndarray) -> np.ndarray:
    """Invalid cells not 4-connected to the grid border through invalid cells."""
    nr, nc = valid.shape
    outside = np.zeros_like(valid, dtype=bool)
    queue: deque[int] = deque()
    border = np.zeros_like(valid, dtype=bool)
    border[0, :] = border[-1, :] = border[:, 0] = border[:, -1] = True
    start = np.flatnonzero(border & ~valid)
    flat_out = outside.ravel()
    flat_valid = valid.ravel()
    flat_out[start] = True
    queue.extend(start.tolist())
    while queue:
        i = queue.popleft()
        r, c = divmod(i, nc)
        for j, ok in ((i - nc, r > 0), (i + nc, r < nr - 1), (i - 1, c > 0), (i + 1, c < nc - 1)):
            if ok and not flat_valid[j] and not flat_out[j]:
                flat_out[j] = True
                queue.append(j)
    return ~valid & ~outside


def _sample(cells: np.ndarray, lat: Lattice) -> list[tuple[int, int, float, float]]:
    rows, cols = np.nonzero(cells)
    pairs = zip(rows[:SAMPLE].tolist(), cols[:SAMPLE].tolist(), strict=True)
    return [(r, c, *lat.center_of(r, c)) for r, c in pairs]


def _catchment_mask(dem: Grid, maps_dir: Path) -> tuple[np.ndarray, str]:
    mask_path = maps_dir / "mask.asc"
    if mask_path.exists():
        mask = read_ascii(mask_path, "int")
        if mask.lattice.same_as(dem.lattice):
            return mask.valid & (mask.data != 0), f"prepared mask ({mask_path})"
    return dem.valid | enclosed_holes(dem.valid), "elevation extent (no prepared mask.asc)"


def _derived(maps_dir: Path, name: str, lat: Lattice) -> Grid | None:
    path = maps_dir / f"{name}.asc"
    if not path.exists():
        return None
    grid = read_ascii(path, "int")
    return grid if grid.lattice.same_as(lat) else None


def check_grids(
    config: ProjectConfig | str | Path,
    maps_dir: str | Path | None = None,
    strict: bool | None = None,
    diff_dir: str | Path | None = None,
) -> GridCheck:
    """Check a project's input grids against the elevation grid.

    ``maps_dir`` holds the prepared maps (default ``[project] output_dir``) used for the
    mask and the derived ``flowdir`` and ``watershed``; ``strict`` overrides ``[project]
    strict``; ``diff_dir`` gets a 0/1 grid of the differing cells per user layer.
    """
    cfg = config if isinstance(config, ProjectConfig) else ProjectConfig.load(config)
    maps = Path(maps_dir) if maps_dir else cfg.output_dir
    strict = cfg.strict if strict is None else strict
    notes: list[str] = []

    ref_head, ref_lat, ref_wkt = read_layer_header("elevation", cfg.elevation)
    if ref_lat is None:
        raise ValueError(f"elevation grid {cfg.elevation}: {ref_head.error}")
    if ref_head.crs is None and cfg.crs:
        ref_head.crs, ref_head.crs_source, ref_wkt = cfg.crs, "[project] crs", cfg.crs
    elif ref_head.crs and cfg.crs and not _same_crs(ref_head.crs, cfg.crs, ref_wkt, None):
        notes.append(f"elevation CRS {ref_head.crs} differs from [project] crs {cfg.crs}")

    rasters: list[tuple[str, Path]] = [("elevation", cfg.elevation)]
    rasters += [(n, p) for n, p in (("landuse", cfg.landuse), ("soil", cfg.soil)) if p]
    if cfg.flowdir:
        rasters.append(("flowdir", cfg.flowdir))
    sub_is_vector = bool(cfg.subbasins and cfg.subbasins.suffix.lower() in VECTOR_SUFFIXES)
    if cfg.subbasins and not sub_is_vector:
        rasters.append(("subbasins", cfg.subbasins))

    layers = [ref_head]
    lattices: dict[str, Lattice] = {"elevation": ref_lat}
    for name, path in rasters[1:]:
        head, lat, wkt = read_layer_header(name, path)
        layers.append(head)
        if lat is None:
            continue
        lattices[name] = lat
        head.differences = _differences(head, lat, ref_lat)
        if head.crs is None:
            head.notes.append("no CRS of its own: taken to be the elevation grid's")
        elif ref_head.crs and not _same_crs(head.crs, ref_head.crs, wkt, ref_wkt):
            head.differences.append(f"CRS {head.crs} (elevation {ref_head.crs})")
        if head.nodata != ref_head.nodata:
            head.notes.append(f"NODATA {head.nodata} (elevation {ref_head.nodata})")

    dem = read_ascii(cfg.elevation) if cfg.elevation.suffix.lower() == ".asc" else None
    if dem is None:
        from .gdalio import read_any

        dem = read_any(cfg.elevation)
    mask, mask_source = _catchment_mask(dem, maps)

    holes = []
    for name, path in rasters:
        head = next(h for h in layers if h.name == name)
        if name in ("flowdir", "subbasins") or not head.on_grid:
            continue  # user layers: see their comparison
        is_asc = path.suffix.lower() == ".asc"
        grid = dem if name == "elevation" else read_ascii(path) if is_asc else None
        if grid is None:
            from .gdalio import read_any

            grid = read_any(path)
        cells = mask & ~grid.valid
        holes.append(Holes(name, int(cells.sum()), _sample(cells, ref_lat)))

    comparisons = []
    if cfg.flowdir:
        comparisons.append(
            _compare_flowdir(cfg.flowdir, layers, maps, ref_lat, mask, diff_dir, notes)
        )
    if cfg.subbasins:
        comparisons.append(
            _compare_subbasins(cfg, sub_is_vector, layers, maps, ref_lat, mask, diff_dir, notes)
        )
    comparisons = [c for c in comparisons if c is not None]
    return GridCheck(
        project=cfg.name,
        strict=strict,
        mask_source=mask_source,
        mask_cells=int(mask.sum()),
        layers=layers,
        holes=holes,
        comparisons=comparisons,
        notes=notes,
    )


def _on_grid(name: str, layers: list[LayerHeader]) -> bool:
    return next(h for h in layers if h.name == name).on_grid


def _write_diff(diff_dir, name: str, cells: np.ndarray, mask: np.ndarray, lat: Lattice) -> str:
    data = np.where(mask, cells.astype(np.int64), NODATA)
    return str(write_ascii(Path(diff_dir) / f"{name}_diff.asc", Grid(data, lat)))


def _compare_flowdir(path, layers, maps, lat, mask, diff_dir, notes) -> LayerComparison | None:
    if not _on_grid("flowdir", layers):
        notes.append("user flowdir not compared: it is not on the elevation grid")
        return None
    derived = _derived(maps, "flowdir", lat)
    if derived is None:
        notes.append(f"user flowdir not compared: no derived {maps / 'flowdir.asc'}; run prepare")
        return None
    user = read_ascii(path, "int") if path.suffix.lower() == ".asc" else None
    if user is None:
        from .gdalio import read_any

        f = read_any(path).data
        user = Grid(np.where(np.isnan(f), NODATA, np.rint(np.nan_to_num(f))).astype(np.int64), lat)
    both = mask & user.valid & derived.valid
    differ = both & (user.data != derived.data)
    out = LayerComparison(
        "flowdir", "flowdir", int(both.sum()), int(differ.sum()), _sample(differ, lat)
    )
    bad = mask & user.valid & ~np.isin(user.data, D8_CODES)
    if bad.any():
        out.notes.append(f"{int(bad.sum())} cell(s) with codes other than ArcInfo D8 1..128")
    missing = mask & ~user.valid
    if missing.any():
        out.notes.append(f"{int(missing.sum())} catchment cell(s) without a user direction")
    if diff_dir:
        out.diff_grid = _write_diff(diff_dir, "flowdir", differ, mask, lat)
    return out


def _compare_subbasins(cfg, is_vector, layers, maps, lat, mask, diff_dir, notes):
    derived = _derived(maps, "watershed", lat)
    if derived is None:
        notes.append(f"subbasins not compared: no derived {maps / 'watershed.asc'}; run prepare")
        return None
    if is_vector:
        from .gdalio import rasterize_ids

        ids = rasterize_ids(cfg.subbasins, lat, cfg.subbasin_id_field)
        user = Grid(np.where(ids == 0, NODATA, ids), lat)
    else:
        if not _on_grid("subbasins", layers):
            notes.append("subbasins not compared: the raster is not on the elevation grid")
            return None
        path = cfg.subbasins
        if path.suffix.lower() == ".asc":
            user = read_ascii(path, "int")
        else:
            from .gdalio import read_any

            f = read_any(path).data
            user = Grid(np.where(np.isnan(f), NODATA, np.rint(np.nan_to_num(f))).astype(int), lat)
    both = mask & user.valid & derived.valid
    # Two tools number subbasins differently: each user id stands for the derived id it
    # overlaps most, and a cell differs when that id is not the derived one.
    relabelled = _relabel(user.data[both], derived.data[both])
    differ = np.zeros_like(mask)
    differ[both] = relabelled != derived.data[both]
    out = LayerComparison(
        "subbasins", "watershed", int(both.sum()), int(differ.sum()), _sample(differ, lat)
    )
    n_user = np.unique(user.data[both]).size
    n_derived = np.unique(derived.data[both]).size
    out.notes.append(f"{n_user} user subbasin(s), {n_derived} derived watershed(s)")
    missing = mask & ~user.valid
    if missing.any():
        out.notes.append(f"{int(missing.sum())} catchment cell(s) in no user subbasin")
    if diff_dir:
        out.diff_grid = _write_diff(diff_dir, "subbasins", differ, mask, lat)
    return out


def _num(v: float | int | None) -> str:
    return "-" if v is None else f"{v:.12g}"


def _cells_text(sample: list[tuple[int, int, float, float]]) -> str:
    return "; ".join(f"row {r} col {c} ({_num(x)}, {_num(y)})" for r, c, x, y in sample)


def text_report(check: GridCheck) -> str:
    """A plain-text report: header table, mismatches, holes, user-layer comparisons."""
    lines = [f"Grid check: {check.project} (strict = {str(check.strict).lower()})", ""]
    rows = [("layer", "ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "NODATA", "CRS")]
    for h in check.layers:
        if h.error:
            rows.append((h.name, "-", "-", "-", "-", "-", "-", f"error: {h.error}"))
            continue
        crs = h.crs or "none"
        if h.crs_source and h.crs_source != ".prj":
            crs += f" ({h.crs_source})"
        rows.append(
            (h.name, str(h.ncols), str(h.nrows), _num(h.xllcorner), _num(h.yllcorner),
             _num(h.cellsize), _num(h.nodata), crs)
        )  # fmt: skip
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]) - 1)]
    for r in rows:
        cells = [v.ljust(w) for v, w in zip(r[:-1], widths, strict=True)]
        lines.append("  ".join([*cells, r[-1]]))
    lines.append("")
    for h in check.layers:
        for d in h.differences:
            lines.append(f"MISMATCH {h.name}: {d}")
        for n in h.notes:
            lines.append(f"note {h.name}: {n}")
    if check.mismatches:
        what = "fails (strict)" if check.strict else "would be resampled by prepare"
        names = ", ".join(h.name for h in check.mismatches)
        lines.append(f"{len(check.mismatches)} layer(s) off the elevation grid ({names}): {what}")
    else:
        lines.append("all layers on the elevation grid")
    lines += ["", f"catchment mask: {check.mask_cells} cells, from {check.mask_source}"]
    for hole in check.holes:
        if hole.cells:
            where = _cells_text(hole.sample)
            lines.append(f"NODATA holes {hole.name}: {hole.cells} cell(s), e.g. {where}")
        else:
            lines.append(f"NODATA holes {hole.name}: none")
    for c in check.comparisons:
        lines.append(
            f"user {c.name} vs derived {c.derived}: {c.differing_cells} of {c.compared_cells} "
            f"cells differ ({c.differing_share:.1%})"
        )
        if c.sample:
            lines.append(f"  e.g. {_cells_text(c.sample)}")
        for n in c.notes:
            lines.append(f"  {n}")
        if c.diff_grid:
            lines.append(f"  differing cells: {c.diff_grid}")
    for n in check.notes:
        lines.append(f"note: {n}")
    return "\n".join(lines) + "\n"
