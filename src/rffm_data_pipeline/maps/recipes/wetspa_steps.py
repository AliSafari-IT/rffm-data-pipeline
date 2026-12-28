"""The steps that WetSpa adds to the common ones (:mod:`..steps`), up to a model that runs."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .. import tables
from ..steps import Made, MapInfo, Option, Step, StepError, Work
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
    unknown = w.WetSpa().unknown_classes(maps.get("landuse"), maps.get("soil"), options, folders)
    if unknown:
        raise tables.TableError("; ".join(unknown))
    return [(np.nan_to_num(maps[name]).astype(np.int64), ~np.isnan(maps[name])) for name in names]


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


def _forcing(work: Work) -> Made:
    from ...forcing import build_forcing
    from ...forcing.config import ForcingConfig

    if "forcing" not in work.project.raw:
        raise StepError("choose the period and the files with the measured series first")
    result = build_forcing(ForcingConfig.from_dict(work.project.raw, work.root))
    report = result.report
    made = Made(
        facts=[("Period", f"{report['first_row']} to {report['last_row']}"),
               ("Time steps", f"{report['steps']:,} of {report['dt_hours']} h")]
    )  # fmt: skip
    for name, info in report["tables"].items():
        if info["variable"] == "discharge":
            made.facts.append((name, f"{info['missing_steps']} steps without a measurement"))
        else:
            filled = sum(sum(c["filled"].values()) for c in info["columns"])
            text = f"{len(info['columns'])} stations, {filled} missing values filled"
            made.facts.append((name, text))
        made.notes += [f"{name}: {warning}" for warning in info["qc_warnings"]]
    root = work.root
    made.files = [
        p.resolve().relative_to(root).as_posix()
        for p in (*result.tables.values(), result.manifest)
        if p.resolve().is_relative_to(root)
    ]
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


LAYOUTS = ("long", "wide", "files", "wetspa")
LAYOUT_HELP = (
    "long: a row per station and time. wide: a column per station. files: a file per station. "
    "wetspa: a table of WetSpa"
)


def _series(section: str, what: str, unit: str) -> tuple[Option, Option]:
    return (
        Option(f"forcing.{section}.series", what, "file", unit=unit),
        Option(f"forcing.{section}.layout", f"{what}: layout", "choice", choices=LAYOUTS,
               help=LAYOUT_HELP),
    )  # fmt: skip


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
    ),
    Step(
        "landuse",
        "Land-use maps",
        "Looks up the properties of each land use: root depth, interception and leaf area.",
        _landuse,
        needs=("outlet",),
        reads=("inputs.landuse",),
        uses=("translate.landuse",),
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
    ),
    Step(
        "forcing",
        "Weather and flow series",
        "Brings rainfall, evapotranspiration, temperature and measured flow to the time step of "
        "the model, checks them and fills gaps.",
        _forcing,
        needs=("thiessen",),
        options=(
            Option("forcing.start", "First day", "date", required=True),
            Option("forcing.end", "Last day", "date", required=True),
            *_series("precipitation", "Rainfall", "mm"),
            *_series("pet", "Potential evapotranspiration", "mm"),
            *_series("temperature", "Temperature", "°C"),
            Option("forcing.discharge.0.series", "Measured flow at the outlet", "file",
                   unit="m³/s"),
            Option("forcing.discharge.0.layout", "Measured flow: layout", "choice",
                   choices=LAYOUTS, help=LAYOUT_HELP),
            Option("forcing.discharge.0.station", "Measured flow: name of the gauge", "text",
                   help="As the file names it"),
        ),
    ),
    Step(
        "package",
        "Model ready to run",
        "Checks everything once more and puts maps, series and settings in one folder. After "
        "this you can calibrate.",
        _package,
        needs=("runoff", "routing", "forcing"),
    ),
)  # fmt: skip
