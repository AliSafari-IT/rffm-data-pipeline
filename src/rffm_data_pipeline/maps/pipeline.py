"""Run the map-preparation stage for a project: terrain step, then the model recipe."""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .. import __version__
from .config import ProjectConfig
from .grid import Grid, Lattice, describe_lattice, write_ascii
from .inputs import InputMapError, check_inputs
from .qgis import QgisProcess, Runner
from .recipes import RecipeInputs, RecipeOutput, get_recipe
from .tables import TableError
from .terrain import TerrainMaps, load_base_map, run_terrain
from .translate import Translation, translate_maps

log = logging.getLogger(__name__)


@dataclass
class PrepareResult:
    output_dir: Path
    maps: dict[str, Path]
    intermediate: dict[str, Path] = field(default_factory=dict)
    manifest: Path | None = None
    terrain: TerrainMaps | None = None


def prepare_maps(
    config: ProjectConfig | str | Path,
    output_dir: str | Path | None = None,
    qgis: Runner | None = None,
    keep_work: bool = False,
) -> PrepareResult:
    """Derive all maps of a project and write them as ESRI ASCII grids.

    ``config`` is a :class:`ProjectConfig`, a ``maps.toml`` file or a project folder.
    Model maps go to ``output_dir``; intermediates to ``output_dir/intermediate``; a
    ``manifest.json`` records inputs (with SHA-256), options, tools and map statistics.
    An elevation map or coordinate system that cannot be used stops it (:mod:`.inputs`).
    """
    cfg = config if isinstance(config, ProjectConfig) else ProjectConfig.load(config, output_dir)
    errors = check_inputs(cfg).errors
    if errors:
        raise InputMapError("; ".join(errors))
    translations = cfg.translations()  # a wrong table stops before the long steps
    out = Path(output_dir) if output_dir else cfg.output_dir
    out.mkdir(parents=True, exist_ok=True)
    qgis = qgis or QgisProcess()
    recipe = get_recipe(cfg.model)
    started = time.time()

    work = Path(tempfile.mkdtemp(prefix="rffm-maps-"))
    try:
        terrain = run_terrain(cfg, qgis, work)
        landuse = soil = None
        alignment: dict[str, str] = {}
        if recipe.needs_landuse:
            landuse = aligned(
                cfg.landuse,
                "landuse",
                terrain.lattice,
                terrain.mask,
                cfg.crs,
                alignment,
                cfg.strict,
            )
        if recipe.needs_soil:
            soil = aligned(
                cfg.soil, "soil", terrain.lattice, terrain.mask, cfg.crs, alignment, cfg.strict
            )
        landuse, soil = translated(landuse, soil, terrain.mask, translations)
        options, table_dirs = cfg.recipe_options()
        result = recipe.build(RecipeInputs(terrain, landuse, soil, options, table_dirs=table_dirs))
    finally:
        if keep_work:
            log.info("work files kept in %s", work)
        else:
            shutil.rmtree(work, ignore_errors=True)

    written, inter = write_maps(out, result)
    manifest = {
        "stage": "map-preparation",
        "package": f"rffm-data-pipeline {__version__}",
        "qgis": qgis.version(),
        "project": cfg.name,
        "model": recipe.name,
        "runtime_s": round(time.time() - started, 1),
        "inputs": {
            name: {"path": str(p), "sha256": _sha256(p)}
            for name, p in [
                ("elevation", cfg.elevation),
                ("landuse", cfg.landuse),
                ("soil", cfg.soil),
                *[(f"stations_{k}", v) for k, v in cfg.stations.items()],
            ]
            if p is not None
        },
        "terrain": {
            "fill": cfg.terrain.fill,
            "direction": cfg.terrain.direction,
            "stream_threshold": cfg.terrain.stream_threshold,
            "subcatchment_threshold": cfg.terrain.link_threshold,
            "min_slope": cfg.terrain.min_slope,
            "outlet": cfg.terrain.outlet,
            "outlet_cell": terrain.outlet_cell,
            "cells": int(terrain.mask.sum()),
            "links": int(terrain.links.max()),
            "max_stream_order": int(terrain.stream_order.max()),
        },
        "model_options": cfg.model_options,
        "tables": result.tables,
        "translations": {
            key: {"table": t.name, "source": t.source, "numbers": t.numbers}
            for key, t in translations.items()
        },
        "alignment": alignment,
        "notes": terrain.notes + result.notes,
        "maps": {name: _stats(grid) for name, grid in result.maps.items()},
    }
    manifest_path = out / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, default=str) + "\n")
    return PrepareResult(out, written, inter, manifest_path, terrain)


def translated(
    landuse: Grid | None,
    soil: Grid | None,
    mask: np.ndarray,
    translations: dict[str, Translation],
) -> tuple[Grid | None, Grid | None]:
    """The class maps in the numbers of the model; a number inside ``mask`` that a
    translation table lacks is an error."""
    if not translations:
        return landuse, soil
    grids = {"landuse": landuse, "soil": soil}
    inside = {
        key: None if grid is None else np.where(mask, grid.as_float(), np.nan)
        for key, grid in grids.items()
    }
    maps, messages = translate_maps(inside, translations)
    if messages:
        raise TableError("; ".join(messages))
    for key in translations:
        if grids[key] is not None:
            grids[key] = Grid(maps[key], grids[key].lattice)
    return grids["landuse"], grids["soil"]


def write_maps(out: Path, result: RecipeOutput) -> tuple[dict[str, Path], dict[str, Path]]:
    """Write a recipe's maps to ``out`` and its intermediates to ``out/intermediate``."""
    out = Path(out)
    written = {name: write_ascii(out / f"{name}.asc", grid) for name, grid in result.maps.items()}
    inter = {
        name: write_ascii(out / "intermediate" / f"{name}.asc", grid)
        for name, grid in result.intermediate.items()
    }
    return written, inter


def aligned(
    path: Path | None,
    name: str,
    lattice: Lattice,
    mask: np.ndarray,
    crs: str | None,
    notes: dict[str, str],
    strict: bool = False,
) -> Grid:
    """A class map on the elevation grid; resampled (mode) when it is on another grid.

    With ``strict`` a map on another grid is an error instead (``[project] strict``).
    """
    if path is None:
        raise ValueError(f"[inputs] needs '{name}' for this model")
    grid = load_base_map(path)
    if grid.lattice.same_as(lattice):
        notes[name] = "same grid as the elevation"
        return Grid(grid.data, lattice)
    src = grid.lattice
    if strict:
        raise ValueError(
            f"{name} map {path} is not on the elevation grid ({describe_lattice(src)} vs "
            f"{describe_lattice(lattice)}) and [project] strict = true; "
            "run rffm-maps check-grids for details"
        )
    from .gdalio import warp_to

    data = warp_to(path, lattice, crs, "mode")
    if np.isnan(data[mask]).all():
        raise ValueError(f"{name} map {path} does not overlap the elevation grid")
    notes[name] = (
        f"resampled (mode) from {src.ncols} x {src.nrows} cells of {src.cellsize:g} "
        f"onto the elevation grid{f' in {crs}' if crs else ''}"
    )
    log.info("%s: %s", name, notes[name])
    return Grid(data, lattice)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _stats(grid: Grid) -> dict[str, float | int]:
    v = grid.as_float()
    v = v[~np.isnan(v)]
    if v.size == 0:
        return {"cells": 0}
    return {
        "cells": int(v.size),
        "min": float(v.min()),
        "max": float(v.max()),
        "mean": float(v.mean()),
    }
