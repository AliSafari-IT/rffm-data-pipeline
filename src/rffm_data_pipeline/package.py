"""Model package export (``rffm-maps package``): a run-ready WetSpa folder with a manifest.

The hand-over from data preparation (stage 2) to the model (stage 3). One folder that
holds everything a WetSpa run needs, in the layout of the WetSpa docs, ``io-spec.md``::

    RUN/
      wetspa.json        model configuration (paths relative to this file)
      grids/*.asc        the WetSpa grids of ``rffm-maps prepare``
      tables/P.txt ...   the station tables of ``rffm-maps forcing`` (P, PET, T, Q, Q_<gauge>)
      reports/           status.json, forcing.json, qc-report.md of the project
      package.json       manifest: project, period, gauges, SHA-256 of every file

``rffm-wetspa run RUN/wetspa.json`` then writes its results to ``RUN/output``.

The package is built only when ``rffm-maps status`` says the project is ready (``ready``
or ``warnings``), the prepared maps are complete and on one grid, and the forcing tables
were built for the current ``[forcing]`` window. Options in ``maps.toml``::

    [package]
    output_dir = "run"                       # default for -o
    config = { parameters = { kg = 0.01 } }  # merged into wetspa.json (no paths)

    [package.gauges.outlet]                  # per [[forcing.discharge]] name
    subbasin = 3                             # or location = [x, y] in the project CRS

Without either, the first gauge sits on the subbasin of the catchment outlet (the
catchment cell with the smallest ``t0_h``); further gauges need one of them.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from . import __version__
from .maps.project_file import read_project

SCHEMA = 1
CONFIG_FILE = "wetspa.json"
PACKAGE_FOLDERS = ("grids", "tables", "reports")
MANIFEST = "package.json"

# The grids WetSpa reads (WetSpa docs, io-spec.md, Grids).
REQUIRED_GRIDS = (
    "watershed",
    "link",
    "runoff_co",
    "porosity",
    "fieldcap",
    "wiltingpoint",
    "residual",
    "conductivity",
    "poreindex",
    "rootdepth",
    "interc_min",
    "interc_max",
    "depression",
    "slope",
    "thiessen_p",
    "thiessen_e",
    "t0_h",
    "delta_h",
    "t0_s",
    "delta_s",
)
OPTIONAL_GRIDS = ("thiessen_t", "moisture", "imperviousness")
# Paths and run switches the package owns; [package] config cannot set them.
OWNED_KEYS = {
    "grid_dir",
    "precip_file",
    "pet_file",
    "temp_file",
    "obs_discharge_file",
    "output_dir",
    "dt_hours",
    "gauges",
}
GAUGE_NAME = re.compile(r"[^A-Za-z0-9_]")

#: A-priori groundwater recession coefficient per day (rffm_wetspa.parameters, ``kg``).
KG_PER_DAY = 0.01
#: A-priori maximum groundwater storage (mm) for steps below a day; the default of WetSpa,
#: 400 mm, lies above the calibration range of hourly models (rffm_wetspa.parameters).
G_MAX_BELOW_A_DAY = 250.0
#: Drainage of the unsaturated soil for steps below a day: 3 + 2/B, thesis Eq. 3.6 (WetSpa
#: docs, dmip2.md). WetSpa's own default, ``table``, stays for daily steps and old runs.
DRAINAGE_BELOW_A_DAY = "brooks_corey"


def kg_per_step(dt_hours: int, per_day: float = KG_PER_DAY) -> float:
    """``kg`` for a step of ``dt_hours``: exact for a linear reservoir."""
    return 1.0 - (1.0 - per_day) ** (dt_hours / 24.0)


def first_values(dt_hours: int) -> dict[str, float]:
    """Parameters whose first value differs from WetSpa's defaults, which are for a daily step
    (WetSpa docs, parameterization.md)."""
    if dt_hours == 24:
        return {}
    values = {"kg": kg_per_step(dt_hours)}
    if dt_hours < 24:
        values["g_max"] = G_MAX_BELOW_A_DAY
    return values


class PackageError(ValueError):
    """The project cannot be packaged; ``problems`` lists why."""

    def __init__(self, problems: list[str]):
        self.problems = problems
        super().__init__("cannot package the project:\n  " + "\n  ".join(problems))


@dataclass
class PackageResult:
    output_dir: Path
    config: dict[str, Any]
    manifest: dict[str, Any]
    files: list[str] = field(default_factory=list)
    #: What ``force`` left in the folder: files and folders that no package wrote.
    kept: list[str] = field(default_factory=list)
    #: Copy of a ``wetspa.json`` that was edited after the last package, if any.
    config_backup: str | None = None


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _toml(project: str | Path) -> Path:
    path = Path(project)
    return path / "maps.toml" if path.is_dir() else path


def _gauge_name(name: str) -> str:
    clean = GAUGE_NAME.sub("_", name)[:32]
    return clean or "gauge"


def build_package(
    project: str | Path,
    output: str | Path | None = None,
    *,
    maps_dir: str | Path | None = None,
    forcing_dir: str | Path | None = None,
    force: bool = False,
) -> PackageResult:
    """Write the run-ready WetSpa package of ``project`` to ``output``.

    ``maps_dir`` and ``forcing_dir`` default to ``[project] output_dir`` and
    ``[forcing] output_dir``; ``output`` to ``[package] output_dir`` (``run``).
    ``force`` replaces the files of an earlier package in ``output`` and keeps all others
    (calibrations, scenario files, model output).
    """
    from .forcing.config import ForcingConfig
    from .forcing.steps import Steps
    from .maps.config import ProjectConfig
    from .status import project_status

    toml = _toml(project)
    status = project_status(toml)
    if not status["ready"]:
        raise PackageError(
            [
                f"rffm-maps status: {p['section']}: {p['message']}"
                for p in status["problems"]
                if p["level"] == "error"
            ]
        )
    raw = read_project(toml)
    root = toml.parent.resolve()
    cfg = ProjectConfig.from_dict(raw, root)
    if "forcing" not in raw:
        raise PackageError(["no [forcing] section: the package needs the station tables"])
    fcfg = ForcingConfig.from_dict(raw, root)
    section = raw.get("package", {})
    unknown = set(section) - {"output_dir", "config", "gauges"}
    if unknown:
        raise PackageError([f"[package] unknown keys: {', '.join(sorted(unknown))}"])

    maps = Path(maps_dir) if maps_dir else cfg.output_dir
    tables = Path(forcing_dir) if forcing_dir else fcfg.output_dir
    out = Path(output) if output else root / section.get("output_dir", "run")
    problems: list[str] = []

    grids = _check_grids(maps, problems)
    forcing = _check_forcing(tables, fcfg, Steps, problems)
    gauges = _gauges(fcfg, section.get("gauges", {}), maps, grids, problems)
    extra = section.get("config", {})
    if not isinstance(extra, dict):
        problems.append("[package] config must be a table")
        extra = {}
    owned = OWNED_KEYS & set(extra)
    if owned:
        problems.append(f"[package] config cannot set {', '.join(sorted(owned))}")
    snow = float(extra.get("parameters", {}).get("k_snow", -1.0)) >= 0
    if snow and ("T.txt" not in forcing["files"] or "thiessen_t" not in grids):
        problems.append("snow (k_snow >= 0) needs T.txt and thiessen_t.asc")
    if problems:
        raise PackageError(problems)

    kept, backup = _prepare_output(out, force)
    files: list[str] = []  # what this package writes, for the manifest
    for folder in PACKAGE_FOLDERS:
        (out / folder).mkdir(parents=True, exist_ok=True)
    for name, path in grids.items():
        shutil.copyfile(path, out / "grids" / f"{name}.asc")
        files.append(f"grids/{name}.asc")
    for name in forcing["files"]:
        shutil.copyfile(tables / name, out / "tables" / name)
        files.append(f"tables/{name}")
    (out / "reports" / "status.json").write_text(json.dumps(status, indent=2) + "\n")
    shutil.copyfile(tables / "forcing.json", out / "reports" / "forcing.json")
    files += ["reports/status.json", "reports/forcing.json"]
    qc = forcing["report"].get("qc_report")
    if qc and (tables / qc).exists():
        shutil.copyfile(tables / qc, out / "reports" / qc)
        files.append(f"reports/{qc}")

    config: dict[str, Any] = {
        "title": str(status["project"]["name"]).replace("'", "")[:120] or "wetspa",
        "grid_dir": "grids",
        "precip_file": "tables/P.txt",
        "pet_file": "tables/PET.txt",
    }
    if "T.txt" in forcing["files"] and "thiessen_t" in grids:
        config["temp_file"] = "tables/T.txt"
    outlet_gauge = next((g for g in gauges if g["at_outlet"]), None)
    if outlet_gauge is not None:
        config["obs_discharge_file"] = f"tables/{outlet_gauge['file']}"
    config.update(
        {
            "output_dir": "output",
            "dt_hours": fcfg.dt_hours,
            "model": "distributed",
            "routing": "river",
        }
    )
    if parameters := first_values(fcfg.dt_hours):
        config["parameters"] = parameters
    if fcfg.dt_hours < 24 and not extra.get("legacy_compat"):  # WetSpa refuses the two together
        config["drainage_exponent"] = DRAINAGE_BELOW_A_DAY
    for key, value in extra.items():
        if isinstance(value, dict) and isinstance(config.get(key), dict):
            config[key] = {**config[key], **value}
        else:
            config[key] = value
    if gauges:
        config["gauges"] = [
            {"name": g["name"], "subbasin": g["subbasin"], "obs_file": f"tables/{g['file']}"}
            for g in gauges
        ]
    (out / CONFIG_FILE).write_text(json.dumps(config, indent=2) + "\n")

    files = sorted({*files, CONFIG_FILE})
    report = forcing["report"]
    manifest = {
        "stage": "package",
        "schema": SCHEMA,
        "package": f"rffm-data-pipeline {__version__}",
        "created": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model": "wetspa",
        "config": CONFIG_FILE,
        "project": status["project"],
        "status": status["status"],
        "warnings": [
            f"{p['section']}: {p['message']}" for p in status["problems"] if p["level"] == "warning"
        ],
        "period": {
            "start": fcfg.start,
            "end": fcfg.end,
            "dt_hours": fcfg.dt_hours,
            "steps": report["steps"],
            "label": report["label"],
            "first_row": report["first_row"],
            "last_row": report["last_row"],
        },
        "lattice": grids_lattice(grids),
        "gauges": gauges,
        "sources": {"maps": str(maps), "forcing": str(tables), "project": str(toml)},
        "files": [
            {"path": f, "bytes": (out / f).stat().st_size, "sha256": _sha256(out / f)}
            for f in files
        ],
    }
    (out / MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")
    return PackageResult(out, config, manifest, files, kept, backup)


def grids_lattice(grids: dict[str, Path]) -> dict[str, Any]:
    from .maps.grid import read_header

    lat, _, _ = read_header(grids["watershed"])
    return {
        "ncols": lat.ncols,
        "nrows": lat.nrows,
        "xll": lat.xll,
        "yll": lat.yll,
        "cellsize": lat.cellsize,
    }


def _prepare_output(out: Path, force: bool) -> tuple[list[str], str | None]:
    """An output folder without the files of an earlier package.

    Only files that the earlier ``package.json`` lists are removed. Returns what stays in the
    folder and the name of the copy of an edited ``wetspa.json``. The old manifest stays
    until the new one replaces it, so a run that stops halfway can be repeated.
    """
    out.mkdir(parents=True, exist_ok=True)
    if not any(out.iterdir()):
        return [], None
    if not force:
        raise PackageError(
            [
                f"{out} is not empty (--force replaces the package in it and keeps other "
                "files, such as calibrations)"
            ]
        )
    if not (out / MANIFEST).exists():
        raise PackageError([f"{out} is not empty and holds no {MANIFEST}; not replacing it"])
    try:
        manifest = json.loads((out / MANIFEST).read_text(encoding="utf-8"))
        old = {str(e["path"]): e.get("sha256") for e in manifest["files"]}
    except (ValueError, KeyError, TypeError) as exc:
        raise PackageError(
            [f"{out / MANIFEST} cannot be read ({exc!r}); not replacing it"]
        ) from exc

    backup = None
    config = out / CONFIG_FILE
    if config.is_file() and _sha256(config) != old.get(CONFIG_FILE):
        backup = _free_name(out, f"{CONFIG_FILE}.bak")
        shutil.copyfile(config, out / backup)
    root = out.resolve()
    for name in old:
        path = out / name
        if path.resolve().is_relative_to(root):  # never outside the package folder
            path.unlink(missing_ok=True)
    return _others(out, {MANIFEST, CONFIG_FILE, backup}), backup


def _free_name(folder: Path, name: str) -> str:
    """``name``, or ``name.2``, ``name.3``, ... when it is taken in ``folder``."""
    out, n = name, 1
    while (folder / out).exists():
        n += 1
        out = f"{name}.{n}"
    return out


def _others(out: Path, own: set[str | None]) -> list[str]:
    """Entries of ``out`` besides ``own``: folders end in ``/``; files in a package folder
    are named one by one."""
    names: list[str] = []
    for path in sorted(out.iterdir()):
        if path.name in own:
            continue
        if path.name in PACKAGE_FOLDERS and path.is_dir():
            names += [f"{path.name}/{p.name}{'/' if p.is_dir() else ''}" for p in path.iterdir()]
        else:
            names.append(path.name + ("/" if path.is_dir() else ""))
    return sorted(names)


def _check_grids(maps: Path, problems: list[str]) -> dict[str, Path]:
    """The grids of ``maps`` to package; missing ones and other grids go to ``problems``."""
    from .maps.grid import describe_lattice, read_header

    if not maps.is_dir():
        problems.append(f"no prepared maps in {maps} (run rffm-maps prepare)")
        return {}
    found: dict[str, Path] = {}
    for name in (*REQUIRED_GRIDS, *OPTIONAL_GRIDS):
        path = maps / f"{name}.asc"
        if path.exists():
            found[name] = path
        elif name in REQUIRED_GRIDS:
            problems.append(f"{maps}: no {name}.asc (run rffm-maps prepare)")
    if "watershed" not in found:
        return found
    ref, _, _ = read_header(found["watershed"])
    for name, path in found.items():
        try:
            lat, _, _ = read_header(path)
        except ValueError as exc:
            problems.append(str(exc))
            continue
        if not lat.same_as(ref):
            problems.append(
                f"{name}.asc ({describe_lattice(lat)}) is not on the grid of "
                f"watershed.asc ({describe_lattice(ref)})"
            )
    return found


def _check_forcing(tables: Path, fcfg, Steps, problems: list[str]) -> dict[str, Any]:
    """The station tables of ``tables``, checked against the current ``[forcing]``."""
    files: list[str] = []
    result: dict[str, Any] = {"files": files, "report": {}}
    report_path = tables / "forcing.json"
    if not report_path.exists():
        problems.append(f"no forcing tables in {tables} (run rffm-maps forcing)")
        return result
    report = json.loads(report_path.read_text(encoding="utf-8"))
    result["report"] = report
    steps = Steps.between(fcfg.start, fcfg.end, fcfg.dt_hours)
    first = str(steps.labels(fcfg.label)[0])
    if (report.get("dt_hours"), report.get("steps"), report.get("first_row")) != (
        fcfg.dt_hours,
        steps.n,
        first,
    ):
        problems.append(
            f"{report_path}: tables of {report.get('steps')} steps of {report.get('dt_hours')} h "
            f"from {report.get('first_row')}, [forcing] asks {steps.n} steps of "
            f"{fcfg.dt_hours} h from {first} (run rffm-maps forcing again)"
        )
    expected = [t.spec.file for t in fcfg.tables] + [d.file for d in fcfg.discharge]
    for name in ("P.txt", "PET.txt"):
        if name not in expected:
            problems.append(f"[forcing] builds no {name}; WetSpa needs P.txt and PET.txt")
    for name in expected:
        if not (tables / name).exists():
            problems.append(f"{tables}: no {name} (run rffm-maps forcing)")
        else:
            files.append(name)
    return result


def _gauges(
    fcfg, options: dict[str, Any], maps: Path, grids: dict[str, Path], problems: list[str]
) -> list[dict[str, Any]]:
    """One WetSpa gauge per ``[[forcing.discharge]]``, with its subbasin."""
    from .maps.grid import read_ascii

    if not isinstance(options, dict):
        problems.append("[package] gauges must be a table of gauge names")
        return []
    names = {d.name for d in fcfg.discharge}
    for name in set(options) - names:
        problems.append(f"[package.gauges.{name}]: no [[forcing.discharge]] named {name!r}")
    if not fcfg.discharge:
        return []
    if "watershed" not in grids or "t0_h" not in grids:
        return []
    shed = read_ascii(grids["watershed"], dtype="int")
    t0 = read_ascii(grids["t0_h"])
    inside = (shed.data > 0) & np.isfinite(t0.data)
    if not inside.any():
        problems.append("watershed.asc has no subbasin cells with a t0_h")
        return []
    masked = np.where(inside, t0.data, np.inf)
    outlet_row, outlet_col = np.unravel_index(int(np.argmin(masked)), masked.shape)
    outlet = int(shed.data[outlet_row, outlet_col])
    subbasins = set(np.unique(shed.data[shed.data > 0]).tolist())
    out: list[dict[str, Any]] = []
    for i, gauge in enumerate(fcfg.discharge):
        opt = options.get(gauge.name, {})
        where = f"[package.gauges.{gauge.name}]"
        entry: dict[str, Any] = {"name": _gauge_name(gauge.name), "file": gauge.file}
        if not isinstance(opt, dict):
            problems.append(f"{where} must be a table (subbasin or location)")
            continue
        if "subbasin" in opt and "location" in opt:
            problems.append(f"{where}: give subbasin or location, not both")
            continue
        if "subbasin" in opt:
            sub = opt["subbasin"]
            if isinstance(sub, bool) or not isinstance(sub, int):
                problems.append(f"{where} subbasin must be a whole number")
                continue
            entry.update(subbasin=sub, from_="subbasin")
        elif "location" in opt:
            loc = opt["location"]
            if not (isinstance(loc, list) and len(loc) == 2):
                problems.append(f"{where} location must be [x, y]")
                continue
            row, col = shed.lattice.cell_of(float(loc[0]), float(loc[1]))
            if not (0 <= row < shed.lattice.nrows and 0 <= col < shed.lattice.ncols):
                problems.append(f"{where} location {loc} is outside the grid")
                continue
            entry.update(subbasin=int(shed.data[row, col]), from_="location")
            entry["location"] = [float(loc[0]), float(loc[1])]
        elif i == 0:
            entry.update(subbasin=outlet, from_="outlet")
        else:
            problems.append(
                f"{where}: give the gauge's subbasin or location (only the first gauge "
                "defaults to the catchment outlet)"
            )
            continue
        if entry["subbasin"] not in subbasins:
            problems.append(f"{where}: subbasin {entry['subbasin']} is not in watershed.asc")
            continue
        entry["from"] = entry.pop("from_")
        entry["at_outlet"] = entry["subbasin"] == outlet
        out.append(entry)
    seen: set[str] = set()
    for g in out:
        if g["name"] in seen:
            problems.append(f"gauge name {g['name']!r} is used twice")
        seen.add(g["name"])
    return out


def verify_package(run: str | Path) -> list[str]:
    """Files of the package ``run`` that are missing or differ from ``package.json``."""
    run = Path(run)
    manifest = json.loads((run / MANIFEST).read_text(encoding="utf-8"))
    bad = []
    for entry in manifest["files"]:
        path = run / entry["path"]
        if not path.is_file():
            bad.append(f"{entry['path']}: missing")
        elif _sha256(path) != entry["sha256"]:
            bad.append(f"{entry['path']}: SHA-256 differs")
    return bad
