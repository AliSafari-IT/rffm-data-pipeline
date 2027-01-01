"""The steps that WetSpa adds to the common ones (:mod:`..steps`), up to a model that runs."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .. import tables, zones
from ..basin_steps import main_station, subbasin_grid
from ..grid import Grid
from ..steps import Column, Made, MapInfo, Option, Step, StepError, Table, Work
from . import wetspa as w

WETSPA_MAPS = {
    "conductivity": MapInfo("Saturated hydraulic conductivity", "mm/h"),
    "porosity": MapInfo("Porosity", "m³/m³"),
    "fieldcap": MapInfo("Field capacity", "m³/m³"),
    "residual": MapInfo("Residual moisture", "m³/m³"),
    "poreindex": MapInfo("Pore size distribution index"),
    "wiltingpoint": MapInfo("Wilting point", "m³/m³"),
    "maxsatur": MapInfo("Maximum saturation"),
    "rootdepth": MapInfo("Root depth", "m"),
    "v_fraction": MapInfo("Vegetated fraction"),
    "interc_max": MapInfo("Largest interception storage", "mm"),
    "interc_min": MapInfo("Smallest interception storage", "mm"),
    "lai_max": MapInfo("Largest leaf area index"),
    "lai_min": MapInfo("Smallest leaf area index"),
    "runoff_co": MapInfo("Potential runoff coefficient"),
    "depression": MapInfo("Depression storage capacity", "mm"),
    "radius": MapInfo("Hydraulic radius", "m", log=True, lines=True),
    "manning": MapInfo("Manning's roughness", "s/m^(1/3)"),
    "velocity": MapInfo("Flow velocity", "m/s"),
    "t0_h": MapInfo("Travel time to the outlet", "h"),
    "delta_h": MapInfo("Spread of the travel time to the outlet", "h"),
    "t0_s": MapInfo("Travel time to the stream", "h"),
    "delta_s": MapInfo("Spread of the travel time to the stream", "h"),
    "moisture": MapInfo("Initial relative saturation"),
}


def _options(work: Work) -> tuple[dict[str, Any], dict, list[Path]]:
    options, folders = work.cfg.recipe_options()
    merged = w.merge_options(options)
    return merged, w._project_tables(merged, folders)[0], folders


def _classes(work: Work, *names: str) -> list[tuple[np.ndarray, np.ndarray]]:
    """Per class map its whole numbers and where it has one; every number must be known."""
    options, _, folders = _options(work)
    maps = {name: work.class_map(name) for name in names}
    return _known(maps, options, folders)


def _known(
    maps: dict[str, np.ndarray], options: dict[str, Any], folders: list[Path]
) -> list[tuple[np.ndarray, np.ndarray]]:
    unknown = w.WetSpa().unknown_classes(maps.get("landuse"), maps.get("soil"), options, folders)
    if unknown:
        raise tables.TableError("; ".join(unknown))
    return [(np.nan_to_num(m).astype(np.int64), ~np.isnan(m)) for m in maps.values()]


def landcover_maps(work: Work, landuse: np.ndarray) -> dict[str, Grid]:
    """The maps of the steps ``landuse``, ``runoff`` and ``routing`` for another land use."""
    opts, tabs, folders = _options(work)
    maps = {"landuse": landuse, "soil": work.class_map("soil")}
    (cover, valid), (soil, soil_valid) = _known(maps, opts, folders)
    lat = work.lattice
    return {
        **w.landuse_maps(cover, valid, lat, tabs),
        **w.runoff_maps(cover, valid, soil, soil_valid, work.kept("slope"), lat, tabs, opts),
        **w.routing_maps(work.terrain, cover, valid, tabs, opts)[0],
    }


def _soil(work: Work) -> Made:
    opts, tabs, _ = _options(work)
    [(soil, valid)] = _classes(work, "soil")
    return Made(maps=w.soil_maps(soil, valid, work.lattice, tabs, opts))


def _landuse(work: Work) -> Made:
    _, tabs, _ = _options(work)
    [(landuse, valid)] = _classes(work, "landuse")
    return Made(maps=w.landuse_maps(landuse, valid, work.lattice, tabs))


def _runoff(work: Work) -> Made:
    opts, tabs, _ = _options(work)
    (landuse, lu_valid), (soil, so_valid) = _classes(work, "landuse", "soil")
    maps = w.runoff_maps(
        landuse, lu_valid, soil, so_valid, work.kept("slope"), work.lattice, tabs, opts
    )
    mean = np.nanmean(maps["runoff_co"].data)
    return Made(maps=maps, facts=[("Mean runoff coefficient", f"{mean:.2f}")])


def _routing(work: Work) -> Made:
    opts, tabs, _ = _options(work)
    [(landuse, valid)] = _classes(work, "landuse")
    maps, inter = w.routing_maps(work.terrain, landuse, valid, tabs, opts)
    longest = np.nanmax(maps["t0_h"].data)
    return Made(
        maps={**inter, **maps}, facts=[("Longest travel time to the outlet", f"{longest:.1f} h")]
    )


def _moisture(work: Work) -> Made:
    opts, _, _ = _options(work)
    return Made(maps={"moisture": w.moisture_map(work.terrain, opts)[0]})


#: The averages of the old program mean.f90, in the order and with the heads of its mean.txt.
MEAN_TXT = (
    "runoff_co", "slope", "conductivity", "porosity", "fieldcap", "poreindex", "wiltingpoint",
    "residual", "interc_max", "interc_min", "depression", "rootdepth",
)  # fmt: skip
MEAN_TXT_HEAD = (
    "     No   runoff slope   conduc   poroci  fieldc  porein  wilting residu".ljust(75)
    + "in_max  in_min  depres  rootde Thie_p Thie_e Thie_t  imp  area  elevation"
)
ALSO_AVERAGED = ("maxsatur", "v_fraction", "lai_max", "lai_min", "t0_h", "delta_h", "t0_s",
                 "delta_s")  # fmt: skip
#: Capillary part of the runoff coefficient per conductivity (mm/h), as mean.f90 has it.
PERVIOUS_RUNOFF = ((100, 0.14), (50, 0.18), (20, 0.21), (10, 0.24), (5, 0.28), (4, 0.31),
                   (3, 0.34), (2, 0.38), (1.3, 0.41), (1, 0.44), (0.5, 0.48))  # fmt: skip


def paved_share(
    sheds: np.ndarray, n: int, runoff: np.ndarray, interc: np.ndarray, conductivity: np.ndarray
) -> np.ndarray:
    """The impervious share of each subbasin, as mean.f90 finds it.

    A cell is urban when it holds no rain on leaves. One paved share for all urban cells follows
    from the urban cell with the smallest runoff coefficient.
    """
    f = np.float32
    urban = (sheds > 0) & (runoff < 1) & (interc < 0.01)
    if not urban.any():
        return np.zeros(n)
    cell = np.argmin(np.where(urban, runoff, np.inf))
    k, speed = f(runoff.ravel()[cell]), conductivity.ravel()[cell]
    pervious = f(next((c for limit, c in PERVIOUS_RUNOFF if speed > limit), 0.51))
    paved = int((k - pervious) / (f(1) - pervious) * f(100)) / 100
    return zones.count(np.where(urban, sheds, 0), n) / zones.count(sheds, n) * paved


def _averages(work: Work) -> Made:
    from ..grid import read_ascii
    from ..terrain import load_base_map

    sheds, n = subbasin_grid(work)
    lat = work.lattice
    maps = {}
    for name in (*MEAN_TXT, "elevation", *ALSO_AVERAGED):
        path = work.project.path_of(name)
        if not path.exists():
            raise StepError(f"there is no {path.name}; run the step that makes it again")
        maps[name] = read_ascii(path).as_float()
    made = Made(shown={"watershed": work.whole(sheds)})
    columns = [Column("subbasin", "Subbasin"), Column("area_km2", "Area", "km²")]
    area = zones.count(sheds, n) * lat.cell_area / 1e6
    values: dict[str, np.ndarray] = {}
    info = work.project.map_info
    for name, data in maps.items():
        values[name] = zones.mean(sheds, data, n)
        columns.append(Column(name, info[name].title, info[name].unit))
        holes = int(((sheds > 0) & np.isnan(data)).sum())
        if holes:
            made.notes.append(
                f"{name}.asc has no value in {holes:,} cells of the catchment; the averages leave "
                "them out"
            )
    paved = paved_share(sheds, n, maps["runoff_co"], maps["interc_max"], maps["conductivity"])
    columns.append(Column("impervious", "Impervious share"))
    shown = [np.arange(1, n + 1), area, *values.values(), paved]

    own = work.project.raw.get("averages", {}).get("map")
    if own:
        path = work.root / own
        grid = load_base_map(path)
        if not grid.lattice.same_as(lat):
            raise StepError(f"{own} is on another grid than the elevation map")
        columns.append(Column("own_map", f"Your map {path.name}"))
        shown.append(zones.mean(sheds, grid.as_float(), n))
    rows = [list(row) for row in zip(*shown, strict=True)]
    title = "Average of each map per subbasin"
    made.tables["averages"] = Table(title, columns, rows, per_subbasin=True)

    stations = [main_station(work, key, sheds, n) for key in "pet"]
    lines = [MEAN_TXT_HEAD.ljust(149)]
    for s in range(n):
        lines.append(
            f"{s + 1:7d}"
            + "".join(f"{values[name][s]:8.3f}" for name in MEAN_TXT)
            + "".join(f"{station[s]:7d}" for station in stations)
            + f"{paved[s]:8.3f}{area[s]:8.3f}{values['elevation'][s]:9.3f}"
        )
    mean = work.cfg.output_dir / "mean.txt"
    mean.write_text("\n".join(lines) + "\n")
    if mean.resolve().is_relative_to(work.root):
        made.files = [mean.resolve().relative_to(work.root).as_posix()]
    made.facts = [("Averages", f"{len(columns) - 2} values for each of {n} subbasins")]
    return made


def _package(work: Work) -> Made:
    from ...package import PackageError, build_package

    out = work.root / work.project.raw.get("package", {}).get("output_dir", "run")
    try:
        result = build_package(work.project.toml, out, force=True)
    except PackageError as problem:
        raise StepError("; ".join(problem.problems)) from None
    config = (out / "wetspa.json").resolve()
    made = Made(facts=[("Files in the package", str(len(result.manifest["files"])))])
    if config.is_relative_to(work.root):
        made.files = [config.relative_to(work.root).as_posix()]
        made.info["config"] = made.files[0]
    made.notes = list(result.manifest["warnings"])
    if result.config_backup:
        made.notes.append(f"wetspa.json had changes; the old file is now {result.config_backup}")
    return made


GROUP = "WetSpa model"

WETSPA_STEPS = (
    Step(
        "soil",
        "Soil maps",
        "Looks up the properties of each soil type: conductivity, porosity, field capacity and "
        "others.",
        _soil,
        needs=("outlet",),
        reads=("inputs.soil",),
        uses=("translate.soil",),
        group=GROUP,
    ),
    Step(
        "landuse",
        "Land-use maps",
        "Looks up the properties of each land use: root depth, interception and leaf area.",
        _landuse,
        needs=("outlet",),
        reads=("inputs.landuse",),
        uses=("translate.landuse",),
        group=GROUP,
    ),
    Step(
        "runoff",
        "Runoff coefficient and depressions",
        "Combines slope, soil and land use into the share of the rain that runs off, and the "
        "water that stays in puddles.",
        _runoff,
        needs=("slope", "soil", "landuse"),
        options=(
            Option("wetspa.impervious", "Paved share of towns", "number", 0.30, min=0, max=1),
        ),
        group=GROUP,
    ),
    Step(
        "routing",
        "Travel times",
        "Flow velocity from slope, roughness and hydraulic radius, and the time the water needs "
        "to the stream and to the outlet.",
        _routing,
        needs=("slope", "subcatchments", "landuse"),
        options=(
            Option("wetspa.radius_frequency", "Flood that sets the hydraulic radius", "choice",
                   "T2", choices=("T2", "T10", "T100"), help="Return period in years"),
            Option("wetspa.channel_manning.lowest_order", "Roughness of the smallest streams",
                   "number", 0.055, "s/m^(1/3)", min=0.005, max=1),
            Option("wetspa.channel_manning.highest_order", "Roughness of the largest river",
                   "number", 0.025, "s/m^(1/3)", min=0.005, max=1),
        ),
        group=GROUP,
    ),
    Step(
        "moisture",
        "Initial moisture",
        "A first guess of the soil moisture from the shape of the land. Without it the model "
        "starts at one value everywhere.",
        _moisture,
        needs=("slope",),
        options=(
            Option("wetspa.initial_moisture.min_saturation", "Lowest saturation", "number", 0.0,
                   min=0, max=1),
        ),
        optional=True,
        group=GROUP,
    ),
    Step(
        "averages",
        "Averages per subbasin (mean)",
        "The average of every parameter map over each subbasin, as mean.f90 made them for the "
        "semi-distributed model. It also writes mean.txt in the old layout.",
        _averages,
        needs=("subcatchments", "thiessen", "runoff", "routing"),
        options=(
            Option("averages.map", "Another map to average", "file",
                   help="Any .asc map on the same grid"),
        ),
        group=GROUP,
    ),
    Step(
        "package",
        "Model ready to run",
        "Checks everything once more and puts maps, series and settings in one folder. After "
        "this you can calibrate.",
        _package,
        needs=("runoff", "routing", "forcing"),
        group=GROUP,
    ),
)  # fmt: skip
