"""Command line: ``rffm-maps elevation | status | prepare | check-grids | forcing | package |
compare | synthetic | tables | qgis-plugin``, and ``rffm-maps dmip2 ...`` for the DMIP2 Oklahoma
import."""

from __future__ import annotations

import argparse
import json
import logging
import shutil
import sys
from pathlib import Path

from . import __version__


def _prepare(args: argparse.Namespace) -> int:
    from .maps.pipeline import prepare_maps

    result = prepare_maps(args.project, args.output, keep_work=args.keep_work)
    print(f"{len(result.maps)} maps written to {result.output_dir}")
    for name in sorted(result.maps):
        print(f"  {name}.asc")
    if result.intermediate:
        print(f"  intermediate/: {', '.join(sorted(result.intermediate))}")
    return 0


def _check_grids(args: argparse.Namespace) -> int:
    from .maps.check import check_grids, text_report

    strict = True if args.strict else None
    check = check_grids(args.project, args.maps, strict=strict, diff_dir=args.diff_dir)
    print(text_report(check), end="")
    if args.json:
        Path(args.json).write_text(json.dumps(check.as_dict(), indent=2) + "\n")
    if check.failed:
        print("rffm-maps: strict: input grids are not on the elevation grid", file=sys.stderr)
        return 1
    return 0


def _elevation(args: argparse.Namespace) -> int:
    from .maps.elevation import make_elevation, maps_toml_lines

    r = make_elevation(
        args.files,
        args.output,
        args.crs,
        args.cell,
        area=args.area,
        bounds=args.bounds,
        margin=args.margin,
        unit=args.unit,
        force=args.force,
    )
    print(f"elevation map written to {r.path}")
    print(f"  grid: {r.ncols} x {r.nrows} cells of {r.cell:g} m, {r.crs} ({r.resampling})")
    converted = f" (converted from feet, x {r.factor:.10g})" if r.factor != 1 else ""
    print(f"  elevation: lowest {r.min:.6g} m, highest {r.max:.6g} m{converted}")
    for warning in r.warnings:
        print(f"  warning: {warning}")
    print(f"\nLines for maps.toml:\n\n{maps_toml_lines(r)}", end="")
    return 0


def _status(args: argparse.Namespace) -> int:
    from .status import project_status, text_report, write_status

    status = project_status(args.project)
    print(text_report(status), end="")
    if args.output != "-":
        project = Path(args.project)
        default = (project if project.is_dir() else project.parent) / "status.json"
        path = write_status(status, args.output or default)
        print(f"written: {path}")
    return 0 if status["ready"] else 1


def _step(args: argparse.Namespace) -> int:
    from .maps import climate, landcover
    from .maps.steps import Project, StepError, answer, new_project

    try:
        choices = json.loads(Path(args.choices).read_text(encoding="utf-8")) if args.choices else {}
    except ValueError as problem:
        raise ValueError(f"{args.choices} is not valid JSON ({problem})") from None
    if not isinstance(choices, dict):
        raise ValueError(f"{args.choices} must hold one JSON object")
    actions = landcover.ACTIONS | climate.ACTIONS
    try:
        if args.name == "new":
            folder = Path(args.project)
            project = new_project(folder.parent if folder.name == "maps.toml" else folder, choices)
            previews = []
        else:
            project = Project(args.project)
            if args.name == "look":
                previews = project.look(args.map or [])
            elif args.name in actions:
                previews = actions[args.name](project, choices)
            else:
                previews = project.run(args.name, choices)
    except (OSError, MemoryError, RuntimeError, ValueError) as problem:
        text = "not enough memory for this grid" if isinstance(problem, MemoryError) else problem
        print(f"rffm-maps: {text}", file=sys.stderr)
        if args.failure:
            Path(args.failure).write_text(json.dumps({"error": str(text)}) + "\n")
        return 1 if isinstance(problem, StepError) else 2
    if args.output:
        result = answer(project, args.name, previews)
        Path(args.output).write_text(json.dumps(result, allow_nan=False) + "\n")
    for step in project.describe()["steps"]:
        print(f"  {step['status']:<9} {step['name']:<14} {step['title']}")
        if step["name"] == args.name and step["done"]:
            for label, value in step["done"]["facts"]:
                print(f"            {label}: {value}")
            for note in step["done"]["notes"]:
                print(f"            note: {note}")
    return 0


def _list_projects(args: argparse.Namespace) -> int:
    from .maps.steps import list_projects

    print(json.dumps(list_projects(args.workspace)))
    return 0


def _forcing(args: argparse.Namespace) -> int:
    from .forcing import build_forcing

    result = build_forcing(args.project, args.output)
    print(f"{len(result.tables)} forcing tables written to {result.output_dir}")
    for name, info in result.report["tables"].items():
        if info["variable"] == "discharge":
            print(f"  {name}: {info['missing_steps']} of {result.report['steps']} steps missing")
            continue
        filled = sum(sum(c["filled"].values()) for c in info["columns"])
        print(f"  {name}: {len(info['columns'])} stations, {filled} step value(s) filled")
    for name, info in result.report["tables"].items():
        columns = info.get("columns") or [info]
        removed = sum(c["qc"].get("removed", 0) for c in columns)
        suspect = sum(s["count"] for c in columns for s in c["qc"].get("suspect", {}).values())
        if removed or suspect or info["qc_warnings"]:
            print(f"  QC {name}: {removed} removed, {suspect} suspect")
        for warning in info["qc_warnings"]:
            print(f"    warning: {warning}")
    if result.report.get("qc_report"):
        print(f"  QC report: {result.output_dir / result.report['qc_report']}")
    return 0


def _package(args: argparse.Namespace) -> int:
    from .package import PackageError, build_package

    try:
        result = build_package(
            args.project,
            args.output,
            maps_dir=args.maps,
            forcing_dir=args.forcing,
            force=args.force,
        )
    except PackageError as exc:
        print(f"rffm-maps: {exc}", file=sys.stderr)
        return 1
    m = result.manifest
    period = m["period"]
    print(f"WetSpa package written to {result.output_dir} ({m['status']})")
    print(
        f"  {period['steps']} steps of {period['dt_hours']} h, {period['first_row']} to "
        f"{period['last_row']}"
    )
    if drainage := result.config.get("drainage_exponent"):
        print(f"  drainage_exponent: {drainage} (docs/package.md)")
    if result.kept:
        print(f"  kept in the folder: {', '.join(result.kept)}")
        print("  note: earlier calibrations and results in it belong to the old data")
    if result.config_backup:
        print(f"  wetspa.json had changes; the old file is now {result.config_backup}")
    for g in m["gauges"]:
        print(f"  gauge {g['name']}: subbasin {g['subbasin']} ({g['from']}), {g['file']}")
    print(
        f"  {len(m['files'])} files in package.json; run: rffm-wetspa run "
        f"{result.output_dir / 'wetspa.json'}"
    )
    return 0


def _verify_package(args: argparse.Namespace) -> int:
    from .package import verify_package

    bad = verify_package(args.run)
    for line in bad:
        print(f"  {line}")
    print(f"{args.run}: " + ("package differs from package.json" if bad else "package OK"))
    return 1 if bad else 0


def _compare(args: argparse.Namespace) -> int:
    from .maps.compare import compare_dirs, markdown_report

    names = args.maps.split(",") if args.maps else None
    results = compare_dirs(args.new, args.reference, names)
    if not results:
        print("no maps in common", file=sys.stderr)
        return 2
    report = markdown_report(results, args.title)
    if args.markdown:
        Path(args.markdown).write_text(report)
    if args.json:
        Path(args.json).write_text(json.dumps([r.as_dict() for r in results], indent=2) + "\n")
    print(report)
    failing = [r.name for r in results if r.match_share < args.min_match]
    if failing:
        print(f"below --min-match {args.min_match:.0%}: {', '.join(failing)}", file=sys.stderr)
        return 1
    return 0


def _synthetic(args: argparse.Namespace) -> int:
    from .maps.synthetic import write_basin

    folder = write_basin(args.folder)
    print(f"synthetic basin written to {folder}")
    return 0


def _tables(args: argparse.Namespace) -> int:
    from .maps.recipes.wetspa import DEFAULT_TABLES
    from .maps.translate import READY_TABLES

    dest = Path(args.folder)
    dest.mkdir(parents=True, exist_ok=True)
    for item in (*DEFAULT_TABLES.iterdir(), *READY_TABLES.iterdir()):
        if item.name.endswith(".csv"):
            target = dest / item.name
            if target.exists() and not args.force:
                print(f"kept existing {target}")
                continue
            with item.open("rb") as src, open(target, "wb") as out:
                shutil.copyfileobj(src, out)
            print(f"wrote {target}")
    return 0


def _qgis_plugin(args: argparse.Namespace) -> int:
    from .qgis_plugin import PLUGIN_NAME, install_plugin

    target = install_plugin(args.plugins_dir)
    print(f"QGIS plugin written to {target}")
    print("Enable it in QGIS (Plugins > Manage and Install Plugins > Installed) or with:")
    print(f"  qgis_process plugins enable {PLUGIN_NAME}")
    return 0


def _dmip2_sources(args: argparse.Namespace) -> int:
    from .dmip2.catalogue import CHECKED, items

    print(f"DMIP2 Oklahoma data links (checked {CHECKED}):")
    for item in items(args.group, status=None):
        print(f"  {item.status:<12} {item.group:<14} {item.name:<20} {item.url}")
        if item.note:
            print(f"  {'':<12} {'':<14} {item.note}")
    return 0


def _dmip2_download(args: argparse.Namespace) -> int:
    from .dmip2.catalogue import download

    report = download(args.folder, args.group, force=args.force)
    failed = 0
    for item in report["items"]:
        print(f"  {item['result']:<12} {item['group']}/{item['name']}")
        failed += not item["result"].startswith(("downloaded", "kept"))
    print(f"report: {Path(args.folder) / 'download.json'}")
    return 1 if failed else 0


def _dmip2_streamflow(args: argparse.Namespace) -> int:
    from .dmip2.streamflow import read_q01, write_wide_csv

    series = [read_q01(f) for f in args.files]
    path = write_wide_csv(args.output, series)
    for s in series:
        missing = int(sum(v != v for v in s.values))
        print(
            f"  {s.name}: {s.times[0]} to {s.times[-1]}, {s.values.size} hours, {missing} missing"
        )
    print(f"written to {path}")
    return 0


def _parse_numbers(text: str | None, kind=float, n: int = 4):
    if text is None:
        return None
    parts = [kind(v) for v in text.split(",")]
    if len(parts) != n:
        raise ValueError(f"expected {n} comma-separated numbers, got {text!r}")
    return tuple(parts)


def _parse_time(text: str | None):
    from datetime import datetime

    return datetime.fromisoformat(text) if text else None


def _window(args: argparse.Namespace):
    """HRAP window and cell mask (or None) from --basin, --bbox, --hrap-window, --boundary."""
    from .dmip2.precip import window_for

    if getattr(args, "boundary", None):
        from .dmip2.basins import cells_touching, read_boundary, window_of_boundary

        rings = read_boundary(args.boundary)
        window = window_of_boundary(rings)
        return window, cells_touching(window, rings)
    window = window_for(
        args.basin, _parse_numbers(args.bbox), _parse_numbers(args.hrap_window, int)
    )
    return window, None


def _dmip2_precip(args: argparse.Namespace) -> int:
    from .dmip2.precip import convert_precip

    window, keep = _window(args)
    report = convert_precip(
        args.sources,
        args.output,
        window,
        _parse_time(args.start),
        _parse_time(args.end),
        lonlat=args.lonlat,
        keep=keep,
    )
    w = report["window"]
    print(
        f"HRAP window x {w['x0']}-{w['x1']}, y {w['y0']}-{w['y1']} ({w['cells']} cells), "
        f"{report['start']} to {report['end']}: {report['hours']} hours, "
        f"{report['hours_missing']} missing"
    )
    print(f"written to {args.output}")
    return 0


def _dmip2_soil(args: argparse.Namespace) -> int:
    from .dmip2.precip import window_for
    from .dmip2.soils import convert_soil

    window = None
    if args.basin or args.bbox or args.hrap_window:
        x0, y0, x1, y1 = window_for(
            args.basin, _parse_numbers(args.bbox), _parse_numbers(args.hrap_window, int)
        )
        window = (x0, y0, x1 + 1, y1 + 1)
    report = convert_soil(args.grid, args.output, window, metres=not args.hrap_units)
    print(f"{report['cells']} soil cells written to {report['output']} ({report['crs']})")
    if report["window_partly_outside_grid"]:
        print("  warning: the window reaches beyond the grid; use the CONUS grid (stxt)")
    for code, n in report["codes"].items():
        print(f"  {code}: {n}")
    return 0


def _dmip2_aorc(args: argparse.Namespace) -> int:
    from .dmip2.aorc import convert_aorc

    window, keep = _window(args)
    start, end = _parse_time(args.start), _parse_time(args.end)
    variables = tuple(v.strip() for v in args.variables.split(","))
    report = convert_aorc(
        args.output, window, start, end, variables, args.lonlat, workers=args.workers, keep=keep
    )
    w = report["window"]
    print(
        f"AORC {report['start']} to {report['end']}: {report['hours']} hours on {w['cells']} "
        f"HRAP cells ({report['aorc_cells']} AORC cells)"
    )
    for info in report["variables"].values():
        print(f"  {info['file']}: {info['hours_written']} hours, {info['hours_missing']} missing")
    print(f"written to {args.output}")
    return 0


def _dmip2_usgs(args: argparse.Namespace) -> int:
    from .dmip2.streamflow import write_wide_csv
    from .dmip2.usgs import fetch_gauge, from_rdb_files

    start, end = _parse_time(args.start), _parse_time(args.end)
    if args.rdb_dir:
        series = [from_rdb_files(g, args.rdb_dir, start, end) for g in args.gauges]
    else:
        raw = Path(args.raw_dir) if args.raw_dir else None
        series = [fetch_gauge(g, start, end, raw_dir=raw) for g in args.gauges]
    path = write_wide_csv(args.output, series)
    for s in series:
        missing = int(sum(v != v for v in s.values))
        print(f"  {s.name}: {s.values.size} hours, {missing} missing")
    print(f"written to {path}")
    return 0


def _dmip2_boundary(args: argparse.Namespace) -> int:
    from .dmip2.basins import fetch_basin

    for g in args.gauges:
        print(f"  {fetch_basin(g, args.folder)}")
    return 0


def _dmip2_bbox(args: argparse.Namespace) -> tuple[float, float, float, float]:
    from .dmip2.precip import BASIN_BOXES

    if getattr(args, "forcing", None):
        from .dmip2.project import forcing_bbox

        return forcing_bbox(args.forcing)
    if args.boundary:
        from .dmip2.basins import bounds, read_boundary

        return bounds(read_boundary(args.boundary))
    if args.bbox:
        return _parse_numbers(args.bbox)
    if args.basin:
        return BASIN_BOXES[args.basin.lower()]
    raise ValueError("give --basin, --bbox, --boundary or --forcing")


def _print_tiles(report: dict) -> int:
    failed = 0
    for t in report["tiles"]:
        print(f"  {t['result']:<12} {t['tile']}")
        failed += t["result"] not in ("downloaded", "kept")
    return 1 if failed else 0


def _dmip2_dem(args: argparse.Namespace) -> int:
    from .dmip2.dem import download_tiles

    return _print_tiles(download_tiles(args.folder, _dmip2_bbox(args), force=args.force))


def _dmip2_landcover(args: argparse.Namespace) -> int:
    from .dmip2.project import download_worldcover

    return _print_tiles(download_worldcover(args.folder, _dmip2_bbox(args), force=args.force))


def _dmip2_survey(args: argparse.Namespace) -> int:
    from .dmip2.ssurgo import SURVEYS, download

    survey = args.dmip2_command
    r = download(args.folder, _dmip2_bbox(args), force=args.force, survey=survey)
    print(
        f"{SURVEYS[survey].name} {r['result']}: {r['polygons']} polygons, "
        f"{r['map_units']} map units, {r['horizons']} soil horizons in {args.folder}"
    )
    return 0


def _dmip2_project(args: argparse.Namespace) -> int:
    from .dmip2.project import build_project

    r = build_project(
        args.gauge,
        args.output,
        forcing_dir=args.forcing,
        discharge=args.discharge,
        dem_dir=args.dem,
        landcover_dir=args.landcover,
        soil=args.soil,
        cell=args.cell,
        crs=args.crs,
        start=args.start,
        end=args.end,
        force=args.force,
        pet=args.pet,
        soil_depth=args.soil_depth,
    )
    g = r["grid"]
    print(f"project {r['gauge']} written to {args.output}")
    print(f"  grid {g['ncols']} x {g['nrows']} cells of {r['cell_m']:g} m, {r['crs']}")
    print(f"  {r['hrap_cells']} HRAP cells; interior gauges: {', '.join(r['interior_gauges'])}")
    print(f"  forcing {r['forcing_window'][0]} to {r['forcing_window'][1]}")
    print(f"next: rffm-maps prepare {args.output} && rffm-maps forcing {args.output}")
    return 0


def _add_window(s: argparse.ArgumentParser, boundary: bool = True) -> None:
    g = s.add_mutually_exclusive_group()
    g.add_argument("--basin", help="window preset: illinois or blue")
    g.add_argument("--bbox", help="lon_min,lat_min,lon_max,lat_max (degrees)")
    g.add_argument("--hrap-window", help="x0,y0,x1,y1 HRAP cells (inclusive)")
    if boundary:
        g.add_argument("--boundary", help="basin polygon (GeoJSON): only the cells it touches")


def _dmip2_parser(sub) -> None:
    d = sub.add_parser("dmip2", help="import the DMIP2 Oklahoma data (docs/dmip2.md)")
    dsub = d.add_subparsers(dest="dmip2_command", required=True)

    s = dsub.add_parser("sources", help="list the DMIP2 links and their last known state")
    s.add_argument("--group", action="append", help="only this group (repeatable)")
    s.set_defaults(func=_dmip2_sources)

    s = dsub.add_parser("download", help="download the DMIP2 files that are still online")
    s.add_argument("folder")
    s.add_argument("--group", action="append", help="streamflow or soil (repeatable)")
    s.add_argument("--force", action="store_true", help="download again over existing files")
    s.set_defaults(func=_dmip2_download)

    s = dsub.add_parser("streamflow", help=".q01 files to a wide CSV of hourly discharge")
    s.add_argument("files", nargs="+", help=".q01 or .q01.gz files")
    s.add_argument("-o", "--output", required=True, help="CSV to write")
    s.set_defaults(func=_dmip2_streamflow)

    s = dsub.add_parser("precip", help="xmrg grids to per-HRAP-cell series and stations")
    s.add_argument("sources", nargs="+", help="xmrg files, folders or quarterly .tar archives")
    s.add_argument("-o", "--output", required=True, help="output folder")
    _add_window(s)
    s.add_argument("--start", help="first end-of-hour time, ISO (default: first file)")
    s.add_argument("--end", help="last end-of-hour time, ISO (default: last file)")
    s.add_argument("--lonlat", action="store_true", help="stations in degrees, not HRAP m")
    s.set_defaults(func=_dmip2_precip)

    s = dsub.add_parser("aorc", help="AORC hourly precipitation/temperature on HRAP cells")
    s.add_argument("-o", "--output", required=True, help="output folder")
    _add_window(s)
    s.add_argument("--start", required=True, help="first end-of-hour time (UTC), ISO")
    s.add_argument("--end", required=True, help="last end-of-hour time (UTC), ISO")
    s.add_argument("--variables", default="precipitation,temperature")
    s.add_argument("--lonlat", action="store_true", help="stations in degrees, not HRAP m")
    s.add_argument("--workers", type=int, default=8, help="parallel downloads")
    s.set_defaults(func=_dmip2_aorc)

    s = dsub.add_parser("usgs", help="USGS instantaneous discharge as hourly means (m³/s)")
    s.add_argument("gauges", nargs="+", help="DMIP2 ids (talo2, eldo2, ...) or USGS sites")
    s.add_argument("-o", "--output", required=True, help="CSV to write (wide layout)")
    s.add_argument("--start", required=True, help="first end-of-hour time (UTC), ISO")
    s.add_argument("--end", required=True, help="last end-of-hour time (UTC), ISO")
    s.add_argument("--raw-dir", help="keep the NWIS responses here")
    s.add_argument("--rdb-dir", help="read saved NWIS responses (<site>*.rdb) instead")
    s.set_defaults(func=_dmip2_usgs)

    s = dsub.add_parser("boundary", help="basin boundaries of gauges from the USGS NLDI")
    s.add_argument("gauges", nargs="+", help="DMIP2 ids or USGS sites")
    s.add_argument("-o", "--folder", required=True)
    s.set_defaults(func=_dmip2_boundary)

    for name, func, what in (
        ("dem", _dmip2_dem, "download USGS 3DEP 1 arc-second DEM tiles"),
        ("landcover", _dmip2_landcover, "download ESA WorldCover 2021 tiles (10 m)"),
        ("statsgo", _dmip2_survey, "download the general USDA soil map (STATSGO)"),
        ("ssurgo", _dmip2_survey, "download the detailed USDA soil survey (SSURGO)"),
    ):
        s = dsub.add_parser(name, help=what)
        s.add_argument("-o", "--folder", required=True)
        g = s.add_mutually_exclusive_group()
        g.add_argument("--basin", help="illinois or blue")
        g.add_argument("--bbox", help="lon_min,lat_min,lon_max,lat_max (degrees)")
        g.add_argument("--boundary", help="basin polygon (GeoJSON)")
        g.add_argument("--forcing", help="folder of rffm-maps dmip2 aorc (its HRAP cells)")
        s.add_argument("--force", action="store_true")
        s.set_defaults(func=func)

    s = dsub.add_parser("project", help="map-preparation project of one DMIP2 parent basin")
    s.add_argument("gauge", help="talo2, eldo2, tifm7, bluo2 (or sloa4, wtto2)")
    s.add_argument("-o", "--output", required=True, help="project folder to write")
    s.add_argument("--forcing", required=True, help="folder of rffm-maps dmip2 aorc")
    s.add_argument("--discharge", required=True, help="q.csv(.gz) of rffm-maps dmip2 usgs")
    s.add_argument("--dem", required=True, help="folder of 3DEP tiles (rffm-maps dmip2 dem)")
    s.add_argument("--landcover", required=True, help="folder of WorldCover tiles")
    s.add_argument(
        "--soil",
        required=True,
        help="folder of rffm-maps dmip2 statsgo (recommended) or ssurgo, or the DMIP2 STATSGO "
        "texture grid stxt.asc(.gz)",
    )
    s.add_argument(
        "--soil-depth",
        type=float,
        help="soil survey folder: texture over 0 to this depth, cm (100)",
    )
    s.add_argument("--cell", type=float, default=100.0, help="cell size, m (default 100)")
    s.add_argument("--crs", help="model CRS (default: NAD83 / UTM zone of the outlet)")
    s.add_argument(
        "--pet",
        choices=("fws", "oudin"),
        default="fws",
        help="fws: DMIP2 monthly evaporation climatology (default); oudin: from temperature",
    )
    s.add_argument("--start", help="forcing window start (default: start of the series)")
    s.add_argument("--end", help="start of the last forcing step (default: end of series)")
    s.add_argument("--force", action="store_true", help="write into a non-empty folder")
    s.set_defaults(func=_dmip2_project)

    s = dsub.add_parser("soil", help="STATSGO texture grid to WetSpa soil classes")
    s.add_argument("grid", help="texture grid on the HRAP grid (.asc or .asc.gz), e.g. stxtclip")
    s.add_argument("-o", "--output", required=True, help=".asc to write")
    _add_window(s, boundary=False)
    s.add_argument("--hrap-units", action="store_true", help="keep HRAP units, no .prj")
    s.set_defaults(func=_dmip2_soil)


def _step_parser(sub) -> None:
    s = sub.add_parser(
        "step",
        help="one step of the map preparation, without QGIS (docs/steps.md)",
        description="Carry out one step and list how far the project is.",
    )
    s.add_argument("project", help="project folder with maps.toml, or the TOML file")
    s.add_argument(
        "name",
        help="inputs, fill, flowdir, flowacc, outlet, streams, subcatchments, slope, thiessen, "
        "soil, landuse, runoff, routing, moisture, forcing, package; new: write a first "
        "maps.toml; look: only list the steps, and show maps; landcover_places and landcover: "
        "make another land cover for the finished model (docs/land-cover.md); climate_series and "
        "climate: another weather (docs/climate.md)",
    )
    s.add_argument("--choices", help="JSON file with options, {'terrain.min_slope': 0.05}")
    s.add_argument("--map", action="append", help="look: a map to show (repeatable)")
    s.add_argument("-o", "--output", help="JSON file with the steps and pictures of the maps")
    s.add_argument("--failure", help="JSON file that gets the reason when the step fails")
    s.set_defaults(func=_step)

    s = sub.add_parser("list-projects", help="map projects in a folder, as JSON")
    s.add_argument("workspace")
    s.set_defaults(func=_list_projects)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="rffm-maps",
        description="RFFM map preparation: derive model input grids from DEM, land use, "
        "soil and stations with QGIS processing.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument("-v", "--verbose", action="count", default=0)
    sub = p.add_subparsers(dest="command", required=True)

    _step_parser(sub)

    s = sub.add_parser(
        "status", help="is the project ready? grids, forcing, QC, period (status.json)"
    )
    s.add_argument("project", help="project folder with maps.toml, or the TOML file")
    s.add_argument(
        "-o", "--output", help="status JSON file (default: PROJECT/status.json; '-': none)"
    )
    s.set_defaults(func=_status)

    s = sub.add_parser(
        "elevation",
        help="make the elevation map (DEM) of a project from downloaded files",
        description="Joins elevation files (DEM), puts them on square cells in a projected "
        "coordinate system in metres, cuts them to a rectangle and converts feet to metres. "
        "The vertical datum is not changed.",
    )
    s.add_argument("files", nargs="+", help="one or more elevation rasters; they are joined")
    s.add_argument(
        "--crs", required=True, help="coordinate system of the result, in metres (EPSG:<n>)"
    )
    s.add_argument("--cell", type=float, required=True, help="cell size in metres")
    g = s.add_mutually_exclusive_group()
    g.add_argument("--area", help="polygon or point layer: keep the rectangle around it")
    g.add_argument(
        "--bounds",
        type=float,
        nargs=4,
        metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
        help="the rectangle to keep, in --crs (default: the whole input)",
    )
    s.add_argument(
        "--margin", type=int, default=10, help="extra cells around the rectangle (default 10)"
    )
    s.add_argument(
        "--unit",
        choices=("metres", "feet"),
        help="unit of the elevations, when the files do not name it or name a wrong one",
    )
    s.add_argument("-o", "--output", required=True, help="the result, a .tif or .asc file")
    s.add_argument("--force", action="store_true", help="replace an existing result")
    s.set_defaults(func=_elevation)

    s = sub.add_parser("prepare", help="derive all maps of a project")
    s.add_argument("project", help="project folder with maps.toml, or the TOML file")
    s.add_argument("-o", "--output", help="output folder (default: [project] output_dir)")
    s.add_argument("--keep-work", action="store_true", help="keep the GIS work files")
    s.set_defaults(func=_prepare)

    s = sub.add_parser(
        "check-grids",
        help="check input grid headers, extent, NODATA holes and user flowdir/subbasins",
    )
    s.add_argument("project", help="project folder with maps.toml, or the TOML file")
    s.add_argument(
        "--maps", help="prepared maps (mask, flowdir, watershed); default: [project] output_dir"
    )
    s.add_argument("--strict", action="store_true", help="fail on a mismatch ([project] strict)")
    s.add_argument("--json", help="write the check as JSON")
    s.add_argument("--diff-dir", help="write 0/1 grids of the cells where user layers differ")
    s.set_defaults(func=_check_grids)

    s = sub.add_parser("forcing", help="build the station tables (P, PET, T, Q) of a project")
    s.add_argument("project", help="project folder with maps.toml ([forcing]), or the TOML file")
    s.add_argument("-o", "--output", help="output folder (default: [forcing] output_dir)")
    s.set_defaults(func=_forcing)

    s = sub.add_parser(
        "package", help="write a run-ready WetSpa folder (maps, tables, wetspa.json, package.json)"
    )
    s.add_argument("project", help="project folder with maps.toml, or the TOML file")
    s.add_argument("-o", "--output", help="package folder (default: [package] output_dir, run)")
    s.add_argument("--maps", help="prepared maps (default: [project] output_dir)")
    s.add_argument("--forcing", help="forcing tables (default: [forcing] output_dir)")
    s.add_argument(
        "--force",
        action="store_true",
        help="replace the files of an earlier package; keeps all other files, such as "
        "calibrations/, scenario files and output/",
    )
    s.set_defaults(func=_package)

    s = sub.add_parser("verify-package", help="check a package's files against package.json")
    s.add_argument("run", type=Path, help="package folder")
    s.set_defaults(func=_verify_package)

    s = sub.add_parser("compare", help="compare derived maps with reference maps")
    s.add_argument("new", help="folder of derived maps")
    s.add_argument("reference", help="folder of reference maps (same names)")
    s.add_argument("--maps", help="comma-separated map names (default: all in common)")
    s.add_argument("--markdown", help="write the report as Markdown")
    s.add_argument("--json", help="write the numbers as JSON")
    s.add_argument("--title", default="Map comparison")
    s.add_argument(
        "--min-match", type=float, default=0.0, help="fail if a map's match share is lower"
    )
    s.set_defaults(func=_compare)

    s = sub.add_parser("synthetic", help="write the synthetic test basin")
    s.add_argument("folder")
    s.set_defaults(func=_synthetic)

    s = sub.add_parser(
        "tables",
        help="copy the default WetSpa lookup tables and the translation tables for editing",
    )
    s.add_argument("folder")
    s.add_argument("--force", action="store_true", help="overwrite existing tables")
    s.set_defaults(func=_tables)

    s = sub.add_parser(
        "qgis-plugin", help="install the QGIS plugin with the rffm processing provider"
    )
    s.add_argument(
        "--plugins-dir",
        help="QGIS plugin folder (default: the default QGIS 4 profile's python/plugins)",
    )
    s.set_defaults(func=_qgis_plugin)

    _dmip2_parser(sub)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    level = logging.WARNING - 10 * min(args.verbose, 2)
    logging.basicConfig(level=level, format="%(levelname)s %(name)s: %(message)s")
    try:
        return args.func(args)
    except (ValueError, OSError) as exc:
        if args.verbose:
            raise
        print(f"rffm-maps: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
