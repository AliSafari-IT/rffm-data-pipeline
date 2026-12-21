"""Command line: ``rffm-maps prepare | check-grids | forcing | compare | synthetic | tables``.

Also ``rffm-maps qgis-plugin``.
"""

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

    dest = Path(args.folder)
    dest.mkdir(parents=True, exist_ok=True)
    for item in DEFAULT_TABLES.iterdir():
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


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="rffm-maps",
        description="RFFM map preparation: derive model input grids from DEM, land use, "
        "soil and stations with QGIS processing.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument("-v", "--verbose", action="count", default=0)
    sub = p.add_subparsers(dest="command", required=True)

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

    s = sub.add_parser("tables", help="copy the default WetSpa lookup tables for editing")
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
