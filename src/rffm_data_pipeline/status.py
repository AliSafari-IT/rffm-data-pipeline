"""Project readiness check (``rffm-maps status``): is a project ready for a model run?

One pass over a project's ``maps.toml`` that answers, without writing any map or table:

- **project**: the ``[project]`` manifest (``name``, ``crs`` as an EPSG code, ``dt_hours``,
  ``description``, ``vertical_datum``);
- **grids**: whether the elevation map holds real elevations, the coordinate system is in
  metres and every land-use and soil number is in the lookup tables (:mod:`.maps.inputs`);
  each input grid present and on the elevation grid, with its NODATA holes in the catchment
  (the checks of ``rffm-maps check-grids``), and each station layer present;
- **forcing**: per table (P, PET, T) the series present, QC passed, step values missing
  and filled, and gaps left; per gauge (Q) the series present, missing steps and the water
  balance;
- **period**: the common period of all raw series and whether the forcing window
  (``[forcing] start`` to the end of the step starting at ``end``) lies inside it.

Every finding that needs attention is a *problem* of level ``error`` (the model cannot be
run: a missing input, a table that cannot be built, no ``crs``, a grid off the elevation
grid in strict mode) or ``warning`` (it runs, but check: a grid that will be resampled,
NODATA holes, QC warnings, a window outside the common period). ``status`` is ``ready``,
``warnings`` or ``not_ready``.

The result is written as ``status.json``, the contract for the status badges of the API
and the UI; its ``schema`` number changes only when a key is removed or changes meaning.
"""

from __future__ import annotations

import json
import re
import tomllib
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from . import __version__
from .maps.inputs import InputCheck, check_classes, check_inputs
from .maps.project_file import read_project

SCHEMA = 1
EPSG = re.compile(r"^EPSG:\d+$", re.IGNORECASE)


class _Problems(list):
    def add(self, level: str, section: str, message: str) -> None:
        self.append({"level": level, "section": section, "message": message})


def _rel(path: str | Path | None, root: Path) -> str | None:
    if path is None:
        return None
    p = Path(path)
    try:
        return p.resolve().relative_to(root).as_posix()
    except ValueError:
        return str(p)


def project_status(project: str | Path) -> dict[str, Any]:
    """The readiness of the project folder (or TOML file) ``project`` as a dict."""
    path = Path(project)
    toml = path / "maps.toml" if path.is_dir() else path
    root = toml.parent.resolve()
    problems = _Problems()
    out: dict[str, Any] = {
        "stage": "status",
        "schema": SCHEMA,
        "package": f"rffm-data-pipeline {__version__}",
        "config": str(toml),
        "status": "not_ready",
        "ready": False,
        "project": None,
        "grids": None,
        "stations": [],
        "forcing": None,
        "period": None,
        "problems": problems,
    }
    try:
        raw = read_project(toml)
    except FileNotFoundError:
        problems.add("error", "project", f"no configuration file {toml}")
        return _finish(out)
    except tomllib.TOMLDecodeError as exc:
        problems.add("error", "project", f"{toml}: {exc}")
        return _finish(out)

    from .maps.config import ProjectConfig

    try:
        cfg = ProjectConfig.from_dict(raw, root)
    except ValueError as exc:
        problems.add("error", "project", str(exc))
        cfg = None
    out["project"] = _project(raw.get("project", {}), cfg, root, problems)
    if cfg is not None:
        inputs = _inputs(cfg, problems)
        out["grids"] = _grids(cfg, root, problems)
        _classes(cfg, problems)
        out["grids"]["elevation"] = asdict(inputs.elevation) if inputs.elevation else None
        out["stations"] = [
            {"key": key, "path": _rel(p, root), "present": p.exists()}
            for key, p in sorted(cfg.stations.items())
        ]
        for s in out["stations"]:
            if not s["present"]:
                problems.add("error", "stations", f"station layer {s['key']}: no file {s['path']}")
            elif inputs.georeferenced:
                s.update(_station_position(s, cfg, raw, problems))
    out["forcing"], out["period"] = _forcing(raw, root, problems)
    return _finish(out)


def _inputs(cfg, problems: _Problems) -> InputCheck:
    """The elevation map and the coordinate system: real elevations, in metres."""
    try:
        check = check_inputs(cfg)
    except Exception as exc:  # noqa: BLE001 - any unreadable input is a finding here
        problems.add("error", "grids", f"elevation: {exc}")
        return InputCheck()
    for f in check.findings:
        problems.add(f.level, f.section, f.message)
    return check


def _classes(cfg, problems: _Problems) -> None:
    """Land-use and soil numbers without a row in the lookup tables."""
    try:
        findings = check_classes(cfg)
    except Exception as exc:  # noqa: BLE001 - e.g. a table without a column
        message = f"land-use and soil numbers not checked: {exc}"
        if not any(p["level"] == "error" and p["section"] == "grids" for p in problems):
            problems.add("error", "grids", message)
        return
    for f in findings:
        problems.add(f.level, f.section, f.message)


def _station_position(s: dict, cfg, raw: dict, problems: _Problems) -> dict[str, Any]:
    """Whether a station layer's points lie on or near the elevation grid.

    Stations may lie outside the catchment, but a layer none of whose points lies within
    one grid width of the grid is almost always in another CRS than the grid: its Thiessen
    or IDW weights would be meaningless. A GeoJSON ``crs`` member that names another CRS is
    projected by ``prepare``; the forcing stage (IDW) reads coordinates as they are.
    """
    from .forcing.stations import StationError, _records
    from .maps.check import read_layer_header

    path = cfg.stations[s["key"]]
    _, lat, _ = read_layer_header("elevation", cfg.elevation)
    declared = None
    if path.suffix.lower() in (".geojson", ".json"):
        try:
            crs = json.loads(path.read_text(encoding="utf-8")).get("crs")
        except (OSError, ValueError):
            crs = None
        if isinstance(crs, dict):
            declared = (crs.get("properties") or {}).get("name")
    try:
        points = [(x, y) for _, x, y in _records(path)]
    except (StationError, RuntimeError, OSError, ValueError, KeyError) as exc:
        return {"points": None, "near_grid": None, "note": f"not checked: {exc}"}
    info: dict[str, Any] = {"points": len(points), "near_grid": None}
    if declared and _epsg(declared) != _epsg(cfg.crs):
        info["declared_crs"] = declared
        forcing = raw.get("forcing", {})
        if any(isinstance(v, dict) and "idw" in v for v in forcing.values()):
            problems.add(
                "warning",
                "stations",
                f"station layer {s['key']} is in its own CRS ({declared}): prepare projects "
                "it, but IDW in the forcing stage needs it in [project] crs",
            )
        return info
    if lat is None or not points:
        return info
    x0, x1, y0, y1 = lat.extent()
    pad = max(x1 - x0, y1 - y0)
    near = sum(1 for x, y in points if x0 - pad <= x <= x1 + pad and y0 - pad <= y <= y1 + pad)
    info["near_grid"] = near
    if near == 0:
        problems.add(
            "error",
            "stations",
            f"station layer {s['key']}: none of its {len(points)} points lies on or near the "
            f"elevation grid (x {x0:.0f}-{x1:.0f}, y {y0:.0f}-{y1:.0f}); is it in another "
            "CRS than [project] crs? Project it, or give a GeoJSON a 'crs' member",
        )
    return info


def _epsg(name: object) -> str:
    """'EPSG:<n>' for the usual spellings (EPSG:n, urn:ogc:def:crs:EPSG::n, .../EPSG/0/n)."""
    text = str(name or "").strip()
    m = re.search(r"EPSG[:/]+(?:[\d.]*[:/])?(\d+)$", text, re.IGNORECASE)
    return f"EPSG:{m.group(1)}" if m else text.upper()


def _finish(out: dict[str, Any]) -> dict[str, Any]:
    levels = {p["level"] for p in out["problems"]}
    out["status"] = (
        "not_ready" if "error" in levels else "warnings" if "warning" in levels else "ready"
    )
    out["ready"] = out["status"] != "not_ready"
    out["problems"] = list(out["problems"])
    return out


def _project(section: dict, cfg, root: Path, problems: _Problems) -> dict[str, Any]:
    crs = section.get("crs")
    if isinstance(crs, int) and not isinstance(crs, bool):
        crs = f"EPSG:{crs}"
    info = {
        "name": cfg.name if cfg else section.get("name", root.name),
        "description": section.get("description"),
        "crs": crs,
        "dt_hours": section.get("dt_hours"),
        "vertical_datum": section.get("vertical_datum"),  # a note; nothing is computed with it
        "model": cfg.model if cfg else section.get("model", "wetspa"),
    }
    if not section:
        problems.add("error", "project", "no [project] block (name, crs, dt_hours)")
    elif crs is None:
        problems.add("error", "project", "[project] needs 'crs', an EPSG code like 'EPSG:32631'")
    elif not isinstance(crs, str) or not EPSG.match(crs.strip()):
        problems.add("error", "project", f"[project] crs {crs!r} is not an EPSG code (EPSG:<n>)")
    if section and "name" not in section:
        problems.add("warning", "project", f"[project] has no 'name'; using {info['name']!r}")
    if section and info["dt_hours"] is None:
        problems.add("warning", "project", "[project] has no 'dt_hours' (model time step)")
    return info


def _grids(cfg, root: Path, problems: _Problems) -> dict[str, Any]:
    from .maps.check import check_grids

    try:
        check = check_grids(cfg)
    except Exception as exc:  # noqa: BLE001 - any unreadable input is a finding here
        problems.add("error", "grids", str(exc))
        return {"error": str(exc), "layers": []}
    holes = {h.name: h.cells for h in check.holes}
    layers = []
    for head in check.layers:
        present = head.error is None
        layers.append(
            {
                "name": head.name,
                "path": _rel(head.path, root),
                "present": present,
                "aligned": head.on_grid,
                "differences": head.differences,
                "nodata_holes": holes.get(head.name),
                "error": head.error,
            }
        )
        if not present:
            problems.add("error", "grids", f"{head.name}: {head.error}")
        elif head.differences:
            what = "; ".join(head.differences)
            if check.strict:
                problems.add("error", "grids", f"{head.name} is off the elevation grid: {what}")
            else:
                problems.add(
                    "warning",
                    "grids",
                    f"{head.name} is off the elevation grid and will be resampled: {what}",
                )
        if holes.get(head.name):
            problems.add(
                "warning",
                "grids",
                f"{head.name}: {holes[head.name]} NODATA cell(s) inside the catchment",
            )
    for note in check.notes:
        problems.add("warning", "grids", note)
    return {
        "strict": check.strict,
        "mask_source": check.mask_source,
        "mask_cells": check.mask_cells,
        "prepared": (cfg.output_dir / "mask.asc").exists(),
        "layers": layers,
        "user_layers": [
            {
                "name": c.name,
                "differing_cells": c.differing_cells,
                "differing_share": round(c.differing_share, 4),
            }
            for c in check.comparisons
        ],
    }


def _forcing(raw: dict, root: Path, problems: _Problems):
    from .forcing.build import discharge_series, gauge_balance, station_matrix
    from .forcing.config import ForcingConfig
    from .forcing.steps import Steps

    if "forcing" not in raw:
        problems.add("error", "forcing", "no [forcing] section: no P, PET, T or Q tables")
        return None, None
    try:
        cfg = ForcingConfig.from_dict(raw, root)
        steps = Steps.between(cfg.start, cfg.end, cfg.dt_hours)
    except ValueError as exc:
        problems.add("error", "forcing", str(exc))
        return {"error": str(exc), "tables": []}, None
    window_end = steps.start + np.timedelta64(steps.n * steps.dt, "m")
    forcing: dict[str, Any] = {
        "window": {
            "start": str(steps.start),
            "end": str(window_end),
            "dt_hours": cfg.dt_hours,
            "steps": steps.n,
        },
        "tables": [],
    }
    periods: dict[str, list[str]] = {}
    matrices: dict[str, np.ndarray] = {}
    for table in cfg.tables:
        entry: dict[str, Any] = {
            "file": table.file,
            "variable": table.variable,
            "series": _rel(table.series, root),
            "present": table.series.exists(),
        }
        forcing["tables"].append(entry)
        if not entry["present"]:
            problems.add("error", "forcing", f"{table.file}: no series {entry['series']}")
            continue
        try:
            matrix, names, info = station_matrix(table, steps)
        except ValueError as exc:
            entry["error"] = str(exc)
            problems.add("error", "forcing", f"{table.file}: {exc}")
            continue
        matrices.setdefault(table.variable, matrix)
        columns = info["columns"]
        removed = sum(c["qc"].get("removed", 0) for c in columns)
        suspect = sum(s["count"] for c in columns for s in c["qc"].get("suspect", {}).values())
        entry.update(
            stations=len(names),
            method=info["method"],
            qc_passed=not info["qc_warnings"] and not suspect,
            qc_removed=removed,
            qc_suspect=suspect,
            qc_warnings=info["qc_warnings"],
            missing_steps=sum(c["gaps"]["missing_steps"] for c in columns),
            filled=sum(sum(c["filled"].values()) for c in columns),
            gaps_left=0,
            period=_common([c.get("raw_period") for c in columns]),
        )
        periods[table.file] = entry["period"]
        for w in info["qc_warnings"]:
            problems.add("warning", "forcing", f"{table.file}: {w}")
        if suspect:
            problems.add("warning", "forcing", f"{table.file}: {suspect} suspect value(s) (QC)")
    for i, gauge in enumerate(cfg.discharge):
        entry = {
            "file": gauge.file,
            "variable": "discharge",
            "gauge": gauge.name,
            "series": _rel(gauge.series, root),
            "present": gauge.series.exists(),
        }
        forcing["tables"].append(entry)
        if not entry["present"]:
            problems.add("error", "forcing", f"{gauge.file}: no series {entry['series']}")
            continue
        try:
            values, info = discharge_series(gauge, steps)
            wb = gauge_balance(cfg, gauge, i, values, matrices, steps) if cfg.balance else None
        except ValueError as exc:
            entry["error"] = str(exc)
            problems.add("error", "forcing", f"{gauge.file}: {exc}")
            continue
        warnings = list(info["qc_warnings"]) + list((wb or {}).get("warnings", []))
        entry.update(
            qc_passed=not warnings,
            qc_warnings=warnings,
            missing_steps=info["missing_steps"],
            gaps_left=info["missing_steps"],  # Q is not filled: -999 in Q.txt
            period=info["raw_period"],
            water_balance=_balance_summary(wb),
        )
        periods[gauge.file] = entry["period"]
        for w in warnings:
            problems.add("warning", "forcing", f"{gauge.file}: {w}")
    return forcing, _period(periods, forcing["window"], problems)


def _common(periods: list[list[str] | None]) -> list[str] | None:
    """The intersection of [from, to) periods; None if one is missing or they do not meet."""
    if not periods or any(p is None for p in periods):
        return None
    first = max(np.datetime64(p[0]) for p in periods)
    last = min(np.datetime64(p[1]) for p in periods)
    return [str(first), str(last)] if first < last else None


def _balance_summary(wb: dict[str, Any] | None) -> dict[str, Any] | None:
    if wb is None:
        return None
    if "skipped" in wb:
        return {"skipped": wb["skipped"]}
    total = wb["period"]
    return {
        "area_km2": wb["area_km2"],
        "area_from": wb["area_from"],
        "p_mm": total.get("p_mm"),
        "q_mm": total.get("q_mm"),
        "runoff_ratio": total.get("runoff_ratio"),
        "q_coverage": total.get("q_coverage"),
    }


def _period(periods: dict[str, list[str] | None], window: dict, problems: _Problems):
    if not periods:
        return None
    empty = [name for name, p in periods.items() if p is None]
    common = None if empty else _common(list(periods.values()))
    starts = {n: np.datetime64(p[0]) for n, p in periods.items() if p}
    ends = {n: np.datetime64(p[1]) for n, p in periods.items() if p}
    inside = bool(
        common
        and np.datetime64(common[0]) <= np.datetime64(window["start"])
        and np.datetime64(common[1]) >= np.datetime64(window["end"])
    )
    out = {
        "common": common,
        "window_inside": inside,
        "starts_latest": max(starts, key=starts.get) if starts else None,
        "ends_earliest": min(ends, key=ends.get) if ends else None,
        "tables": periods,
    }
    if empty:
        problems.add("warning", "period", f"no common period: no values in {', '.join(empty)}")
    elif common is None:
        problems.add("warning", "period", "the series have no common period")
    elif not inside:
        problems.add(
            "warning",
            "period",
            f"forcing window {window['start']} – {window['end']} is not inside the common "
            f"period {common[0]} – {common[1]} of all series (starts with "
            f"{out['starts_latest']}, ends with {out['ends_earliest']}): steps outside it "
            "are filled",
        )
    return out


def write_status(status: dict[str, Any], path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(status, indent=2, default=str) + "\n")
    return path


def _yes(value: Any) -> str:
    return "-" if value is None else "yes" if value else "NO"


def _table(rows: list[list[str]], indent: str = "  ") -> list[str]:
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    return [
        indent + "  ".join(c.ljust(w) for c, w in zip(r, widths, strict=True)).rstrip()
        for r in rows
    ]


def text_report(status: dict[str, Any]) -> str:
    """The status as a plain-text table."""
    p = status.get("project") or {}
    head = f"Project {p.get('name', '?')}"
    extras = [x for x in (p.get("crs"), p.get("dt_hours") and f"dt {p['dt_hours']} h") if x]
    if extras:
        head += f" ({', '.join(extras)})"
    lines = [f"{head}: {status['status'].replace('_', ' ').upper()}", ""]
    grids = status.get("grids")
    elevation = (grids or {}).get("elevation")
    if elevation and elevation["min"] is not None:
        datum = f", vertical datum {p['vertical_datum']}" if p.get("vertical_datum") else ""
        lines += [
            f"Elevation: lowest {elevation['min']:.6g}, highest {elevation['max']:.6g}, taken as "
            f"metres{datum}. Does this fit your basin?",
            "",
        ]
    if grids and grids.get("layers"):
        rows = [["grid", "path", "present", "aligned", "holes"]]
        for g in grids["layers"]:
            holes = "-" if g["nodata_holes"] is None else str(g["nodata_holes"])
            rows.append(
                [
                    g["name"],
                    g["path"] or "",
                    _yes(g["present"]),
                    _yes(g["aligned"] if g["present"] else None),
                    holes,
                ]
            )
        for s in status.get("stations", []):
            rows.append([f"stations {s['key']}", s["path"] or "", _yes(s["present"]), "", ""])
        lines += _table(rows) + [""]
    forcing = status.get("forcing")
    if forcing and forcing.get("tables"):
        w = forcing["window"]
        lines.append(
            f"Forcing window {w['start']} – {w['end']} ({w['steps']} steps of {w['dt_hours']} h)"
        )
        rows = [["table", "present", "QC", "missing", "filled", "left", "period"]]
        for t in forcing["tables"]:
            if "error" in t or not t["present"]:
                rows.append(
                    [
                        t["file"],
                        _yes(t["present"]),
                        "error" if "error" in t else "-",
                        "",
                        "",
                        "",
                        "",
                    ]
                )
                continue
            period = " – ".join(t["period"]) if t.get("period") else "-"
            rows.append(
                [
                    t["file"],
                    "yes",
                    "passed" if t["qc_passed"] else "warn",
                    str(t["missing_steps"]),
                    str(t.get("filled", "-")),
                    str(t["gaps_left"]),
                    period,
                ]
            )
        lines += _table(rows)
        for t in forcing["tables"]:
            wb = t.get("water_balance")
            if wb and "skipped" not in wb and wb.get("runoff_ratio") is not None:
                lines.append(
                    f"  {t['file']} water balance: P {wb['p_mm']:.0f} mm, Q {wb['q_mm']:.0f} mm, "
                    f"Q/P {wb['runoff_ratio']:.2f} ({wb['area_km2']:g} km²)"
                )
            elif wb and "skipped" in wb:
                lines.append(f"  {t['file']} water balance skipped: {wb['skipped']}")
        lines.append("")
    period = status.get("period")
    if period:
        common = " – ".join(period["common"]) if period["common"] else "none"
        lines.append(
            f"Common period: {common}; forcing window inside: {_yes(period['window_inside'])}"
        )
        lines.append("")
    if status["problems"]:
        lines.append("Problems:")
        for prob in status["problems"]:
            lines.append(f"  {prob['level']:<7}  {prob['section']}: {prob['message']}")
    else:
        lines.append("No problems.")
    return "\n".join(lines) + "\n"
