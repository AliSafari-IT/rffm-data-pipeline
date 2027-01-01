"""Another land cover for a model that is ready to run, for a controlled experiment.

``rffm-maps step PROJECT landcover_places`` shows where the land cover can change: the
subbasins, what drains into what, and the classes in each. ``rffm-maps step PROJECT landcover``
makes one alternative, in the folder ``land-cover-alternatives/<name>`` of the project::

    grids/               all maps of the model. Those that follow from the land cover are new,
                         the others are copies
    landuse_before.asc   the land cover of the project, in the numbers of the model
    landuse.asc          the land cover of the alternative
    landcover.json       the recipe, every transition, which maps changed and where, and the
                         SHA-256 of every file

The project itself stays as it is, and an alternative is never overwritten. First the maps of
the present land cover are made again and compared with those in the model folder. If they
differ, a comparison would mix the change of land cover with something else, so nothing is made.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import tempfile
from collections.abc import Callable
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from .. import __version__
from . import zones
from .basin_steps import MAX_CLASSES, subbasin_grid, subbasin_links
from .grid import NODATA, Grid, read_ascii, write_ascii
from .landcover_share import OF, RULES, check_percent, check_seed, choose
from .steps import (
    LANDCOVER_FOLDER,
    Column,
    MapInfo,
    Project,
    StepError,
    Table,
    Work,
    inside_project,
)
from .translate import READY, load_translation

FORMAT = "rffm-landcover"
SCHEMA = 1
MANIFEST = "landcover.json"
#: The step whose end means that there is a model to compare with.
LAST_STEP = "package"
MAX_ALTERNATIVES = 200
MAX_SUBBASINS = 20_000

#: What each method needs besides the name and the subbasins.
METHODS = {
    "convert": {"from", "to"},
    "share": {"from", "to", "percent", "percent_of", "rule", "seed"},
    "map": {"map", "translate"},
}
KEYS = {
    "landcover.name",
    "landcover.method",
    "landcover.from",
    "landcover.to",
    "landcover.percent",
    "landcover.percent_of",
    "landcover.rule",
    "landcover.seed",
    "landcover.map",
    "landcover.translate",
    "landcover.subbasins",
    "landcover.upstream",
}
#: No map has a class above this, and larger numbers do not fit in one.
MAX_NUMBER = 2**31 - 1
_NAME = re.compile(r"[a-z0-9][a-z0-9_-]{0,39}")
_RANGE = re.compile(r"(\d{1,6})(?:-(\d{1,6}))?")

MAPS = {
    "landcover_before": MapInfo("Land cover now", kind="classes"),
    "landcover_after": MapInfo("Land cover of the alternative", kind="classes"),
    "landcover_changed": MapInfo("Cells that change", kind="classes"),
}


def places(project: Project, choices: dict[str, Any]) -> list[dict[str, Any]]:
    """Where the land cover can change, and which alternatives there are already."""
    if choices:
        raise StepError("this step has no options")
    work, run, _ = _model(project)
    sheds, n = subbasin_grid(work)
    _, follows, upstream = subbasin_links(work, sheds, n)
    cover = work.class_map("landuse")
    names = _class_names(project)
    lat = work.lattice
    numbers, share = zones.shares(sheds, cover, n)
    shown = numbers[:MAX_CLASSES]
    columns = [
        Column("subbasin", "Subbasin"),
        Column("flows_to", "Flows to"),
        Column("area_km2", "Area", "km²"),
        Column("upstream_km2", "Area above its outlet", "km²"),
        *(Column(f"class_{c}", names.get(int(c), f"Class {c}"), "%") for c in shown),
    ]
    area = zones.count(sheds, n) * lat.cell_area / 1e6
    rows = [
        [s + 1, int(follows[s]) or None, area[s], upstream[s], *(100 * share[s, : shown.size])]
        for s in range(n)
    ]
    table = Table("Land cover per subbasin", columns, rows, per_subbasin=True)
    project.shown_tables.append(table.as_json("landcover_places", ""))
    project.map_info |= MAPS
    settings = json.loads((run / "wetspa.json").read_text(encoding="utf-8"))
    gauges = [
        {"name": g["name"], "subbasin": g["subbasin"]}
        for g in settings.get("gauges") or []
        if isinstance(g, dict) and {"name", "subbasin"} <= g.keys()
    ]
    cells = np.bincount(cover[~np.isnan(cover)].astype(np.int64))
    project.landcover = {
        "kind": "places",
        "config": _relative(run / "wetspa.json", project),
        "crs": project.config.crs,
        "classes": [
            {"number": int(c), "name": names.get(int(c)), "area_km2": _km2(cells[c], lat)}
            for c in np.flatnonzero(cells)
        ],
        "all_classes": [{"number": c, "name": text} for c, text in sorted(names.items())],
        "outlets": [int(s) + 1 for s in np.flatnonzero(follows == 0)],
        "gauges": gauges,
        "methods": list(METHODS),
        "translations": ["project", "none", *READY],
        "alternatives": alternatives(project),
        "limitations": list(project.recipe.landcover_limits),
    }
    return [
        project.preview("watershed", work.whole(sheds)),
        project.preview("landcover_before", _classes_grid(cover, work)),
    ]


def make(project: Project, choices: dict[str, Any]) -> list[dict[str, Any]]:
    """Make one alternative, or show it when the same one is there already."""
    recipe = check_choices(project, choices)
    work, run, package = _model(project)
    sheds, n = subbasin_grid(work)
    _, follows, _ = subbasin_links(work, sheds, n)
    chosen = _selection(recipe, follows, n)
    before = work.class_map("landuse")
    inside = np.isin(sheds, chosen) & ~np.isnan(before)
    after, source, notes, share = _changed_cover(work, recipe, before, inside)

    changed = inside & (after != before)
    if not changed.any():
        raise StepError(
            "nothing changes: no cell in the chosen subbasins gets another land cover. Choose "
            "other subbasins or classes"
        )
    out = project.root / LANDCOVER_FOLDER / recipe["name"]
    # The new maps too: they tell of a change in a table or in the numbers of the second map.
    maps = project.recipe.landcover_maps(work, after)
    same = {
        "recipe": recipe, "selection": chosen, "source": source, "base": package["sha256"],
        "landuse": _content(after), "maps": {n: _content(g.data) for n, g in maps.items()},
    }  # fmt: skip
    identity = hashlib.sha256(json.dumps(same, sort_keys=True).encode()).hexdigest()
    if out.exists() or out.is_symlink():
        manifest = _existing(out, identity)
    else:
        manifest = _write(work, run, out, {
            "recipe": recipe, "identity": identity, "chosen": chosen, "source": source,
            "notes": notes, "before": before, "after": after, "changed": changed,
            "sheds": sheds, "inside": inside, "package": package, "new": maps,
            "share": share,
        })  # fmt: skip
    _show(project, manifest)
    project.map_info |= MAPS
    return [
        project.preview("landcover_before", _classes_grid(before, work)),
        project.preview("landcover_after", _classes_grid(after, work)),
        project.preview("landcover_changed", work.whole(changed.astype(np.int64))),
    ]


#: The actions of ``rffm-maps step`` that are no step of the preparation: they come after it, any
#: number of times, and change neither the project nor its state.
ACTIONS: dict[str, Callable[[Project, dict[str, Any]], list[dict[str, Any]]]] = {
    "landcover_places": places,
    "landcover": make,
}


# --- What was asked ----------------------------------------------------------------------


def check_choices(project: Project, choices: dict[str, Any]) -> dict[str, Any]:
    """The recipe as it goes in the manifest, with every choice spelled out."""
    if unknown := set(choices) - KEYS:
        raise StepError(f"there is no option {', '.join(sorted(unknown))}")
    given = {k.removeprefix("landcover."): v for k, v in choices.items() if v is not None}
    name = given.get("name")
    if not isinstance(name, str) or not _NAME.fullmatch(name):
        raise StepError(
            "Name: give 1 to 40 small letters, digits, _ or -, and begin with a letter or digit"
        )
    method = given.get("method")
    if not isinstance(method, str) or method not in METHODS:
        raise StepError(f"Method: choose one of {', '.join(METHODS)}")
    upstream = given.get("upstream", False)
    if not isinstance(upstream, bool):
        raise StepError("Subbasins above them: choose yes or no")
    recipe: dict[str, Any] = {
        "name": name,
        "method": method,
        "subbasins": _numbers(given.get("subbasins"), "Subbasins"),
        "upstream": upstream,
    }
    wrong = set(given) & set().union(*METHODS.values()) - METHODS[method]
    if wrong:
        raise StepError(f"the method {method} does not use {', '.join(sorted(wrong))}")
    if method in ("convert", "share"):
        to = given.get("to")
        whole = isinstance(to, int) and not isinstance(to, bool)
        if isinstance(to, float) and math.isfinite(to):
            whole = to == int(to)
        if not whole or not 0 <= to <= MAX_NUMBER:
            raise StepError("New land cover: give the number of a class")
        recipe["from"] = _numbers(given.get("from"), "Land cover that changes")
        recipe["to"] = int(to)
        return recipe | (_share(given) if method == "share" else {})
    path = given.get("map")
    if not isinstance(path, str) or not path.strip():
        raise StepError("Second land-cover map: choose a file")
    inside_project(project.root, path, "Second land-cover map")
    translate = given.get("translate", "project")
    if translate not in ("project", "none", *READY):
        raise StepError(f"Numbers in the second map: choose project, none, {', '.join(READY)}")
    recipe["map"], recipe["translate"] = path, translate
    return recipe


def _share(given: dict[str, Any]) -> dict[str, Any]:
    share: dict[str, Any] = {"percent": check_percent(given.get("percent"))}
    share["percent_of"] = given.get("percent_of", "class")
    if share["percent_of"] not in OF:
        raise StepError(f"Percentage of: choose one of {', '.join(OF)}")
    share["rule"] = given.get("rule")
    if share["rule"] not in RULES:
        raise StepError(f"Rule: choose one of {', '.join(RULES)}")
    if share["rule"] == "random":
        share["seed"] = check_seed(given.get("seed"))
    elif "seed" in given:
        raise StepError("Seed: only the rule random has one")
    return share


def _numbers(value: Any, label: str) -> list[int] | str:
    """``"all"``, or the whole numbers of a text such as ``"1-3, 7"``."""
    if value == "all":
        return "all"
    parts = value.split(",") if isinstance(value, str) and len(value) <= 2000 else []
    found: set[int] = set()
    for part in parts:
        match = _RANGE.fullmatch(part.strip())
        if not match:
            parts = []
            break
        first, last = int(match[1]), int(match[2] or match[1])
        if last < first or last - first > MAX_SUBBASINS:
            parts = []
            break
        found |= set(range(first, last + 1))
    if not parts:
        raise StepError(f'{label}: give numbers such as "1-3, 7", or "all"')
    return sorted(found)


def _selection(recipe: dict[str, Any], follows: np.ndarray, n: int) -> list[int]:
    """The subbasins that change, with all that drain into them if the recipe says so."""
    if recipe["subbasins"] == "all":
        return list(range(1, n + 1))
    chosen = set(recipe["subbasins"])
    if unknown := sorted(s for s in chosen if not 1 <= s <= n):
        raise StepError(
            f"Subbasins: there is no {', '.join(map(str, unknown[:5]))}; they go from 1 to {n}"
        )
    while recipe["upstream"]:
        more = {s + 1 for s in range(n) if follows[s] in chosen} - chosen
        if not more:
            break
        chosen |= more
    return sorted(chosen)


def _changed_cover(
    work: Work, recipe: dict[str, Any], before: np.ndarray, inside: np.ndarray
) -> tuple[np.ndarray, dict[str, Any], list[str], dict[str, Any] | None]:
    """The new land cover, the files it came from, notes for the person, and for a share how
    many cells it is."""
    project = work.project
    source: dict[str, Any] = {"landuse": _file(project, project.config.landuse)}
    if recipe["method"] in ("convert", "share"):
        known = _class_names(project)
        if known and recipe["to"] not in known:
            raise StepError(f"New land cover: the model has no class {recipe['to']}")
        old = recipe["from"]
        hit = inside if old == "all" else inside & np.isin(before, old)
        if old != "all" and (absent := [c for c in old if not (inside & (before == c)).any()]):
            raise StepError(
                f"Land cover that changes: the chosen subbasins have no class "
                f"{', '.join(map(str, absent[:5]))}"
            )
        notes, share = [], None
        if recipe["method"] == "share":
            can = hit & (before != recipe["to"])
            hit, share, notes = choose(work, recipe, before, inside, can)
        return np.where(hit, recipe["to"], before), source, notes, share

    path = inside_project(project.root, recipe["map"], "Second land-cover map")
    translate = recipe["translate"]
    if translate == "project":
        tables = project.config.translations()
    else:
        tables = (
            {} if translate == "none" else {"landuse": load_translation(translate, project.root)}
        )
    other = work.classes_of(path, "landuse", tables)
    source["map"] = _file(project, path)
    holes = int((inside & np.isnan(other)).sum())
    if holes:
        raise StepError(
            f"{recipe['map']} has no land cover in {holes:,} cells of the chosen subbasins, where "
            "the present map has one. Fill them, or choose other subbasins"
        )
    notes = []
    extra = int((work.mask & np.isnan(before) & ~np.isnan(other)).sum())
    if extra:
        notes.append(
            f"{extra:,} cells without land cover in the present map stay empty, so that both "
            "models have the same cells"
        )
    return np.where(inside, other, before), source, notes, None


# --- The model it starts from ------------------------------------------------------------


def _model(project: Project) -> tuple[Work, Path, dict[str, Any]]:
    """The finished model of the project, unchanged since its last step."""
    if not project.recipe.landcover_limits:
        raise StepError(f"the model {project.config.model} cannot change its land cover yet")
    # The averages and the like do not matter here, and an outdated step before the package makes
    # the package outdated or waiting too.
    status, why = project.status(LAST_STEP)
    if status != "done":
        title = project.steps[LAST_STEP].title
        raise StepError(
            f"first finish the model of the present land cover: the step {title} is "
            f"{'not done' if status in ('todo', 'waiting') else status}. {why}".rstrip()
        )
    if project.status("landuse")[0] != "done":
        raise StepError("the land-use maps are older than the land-use map; run the steps again")
    run = project.root / project.raw.get("package", {}).get("output_dir", "run")
    try:
        text = (run / "package.json").read_bytes()
        files = {f["path"]: f["sha256"] for f in json.loads(text)["files"]}
    except (OSError, ValueError, KeyError, TypeError):
        raise StepError("the model folder has no usable package.json; run its step again") from None
    grids = {k: v for k, v in files.items() if k.startswith("grids/")}
    for name, sha256 in grids.items():
        if not (run / name).is_file() or _sha256(run / name) != sha256:
            raise StepError(
                f"{name} in the model folder is not the file that the preparation made. Run the "
                f"step {project.steps[LAST_STEP].title} again"
            )
    if (run / "grids" / "imperviousness.asc").exists():
        raise StepError(
            "the model has its own map of paved areas (imperviousness.asc), which does not follow "
            "the land cover. An alternative would keep the old paved areas, so it is not made"
        )
    # An alternative copies every file there, also one that the preparation did not make.
    grids = {
        p.relative_to(run).as_posix(): _sha256(p)
        for p in sorted((run / "grids").rglob("*"))
        if p.is_file()
    }
    base = {
        "sha256": hashlib.sha256(json.dumps(grids, sort_keys=True).encode()).hexdigest(),
        "folder": _relative(run, project),
    }
    return Work(project), run, base


def _write(work: Work, run: Path, out: Path, made: dict[str, Any]) -> dict[str, Any]:
    """Make the files beside their place, and move them there when all are right."""
    recipe = work.project.recipe
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".new-", dir=out.parent) as temporary:
        folder = Path(temporary) / "alternative"
        shutil.copytree(run / "grids", folder / "grids")
        base = {f"{name}.asc": g for name, g in recipe.landcover_maps(work, made["before"]).items()}
        again = Path(temporary) / "again"
        used = [name for name in base if (run / "grids" / name).is_file()]
        for name in used:
            write_ascii(again / name, base[name])
            if (again / name).read_bytes() != (run / "grids" / name).read_bytes():
                raise StepError(
                    f"{name} does not come out the same for the present land cover, so an "
                    "alternative would differ in more than the land cover. The tables, the "
                    "settings or the program changed after the model was made. Run all steps again"
                )
        new = {f"{n}.asc": g for n, g in made["new"].items()}
        for name in used:
            # A map without a value where the present one has it would drop cells from the model.
            lost = int((base[name].valid & ~new[name].valid).sum())
            if lost:
                raise StepError(f"{name} would lose its value in {lost:,} cells")
            write_ascii(folder / "grids" / name, new[name])
        write_ascii(folder / "landuse_before.asc", _classes_grid(made["before"], work))
        write_ascii(folder / "landuse.asc", _classes_grid(made["after"], work))
        manifest = _manifest(work, run, folder, used, base, new, made)
        text = json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        (folder / MANIFEST).write_text(text, encoding="utf-8")
        try:
            folder.rename(out)
        except OSError:
            raise StepError(f"{LANDCOVER_FOLDER}/{out.name} could not be written") from None
    return manifest


def _manifest(
    work: Work,
    run: Path,
    folder: Path,
    used: list[str],
    base: dict[str, Grid],
    new: dict[str, Grid],
    made: dict[str, Any],
) -> dict[str, Any]:
    project, lat = work.project, work.lattice
    before, after, changed, sheds = (made[k] for k in ("before", "after", "changed", "sheds"))
    names = _class_names(project)
    maps, notes = [], list(made["notes"])
    info = project.map_info
    for name in used:
        # As the model reads them, with the digits of the file.
        old = read_ascii(run / "grids" / name).data
        now = read_ascii(folder / "grids" / name).data
        differs = (old != now) & ~(np.isnan(old) & np.isnan(now))
        elsewhere = int((differs & ~made["inside"]).sum())
        stem = name.removesuffix(".asc")
        about = info.get(stem, MapInfo(stem))
        cells = made["inside"]
        maps.append(
            {
                "name": stem,
                "title": about.title,
                "unit": about.unit,
                "cells": int(differs.sum()),
                "outside": elsewhere,
                "mean_before": _mean(old, cells),
                "mean_after": _mean(now, cells),
                "sha256_before": _sha256(run / "grids" / name),
                "sha256_after": _sha256(folder / "grids" / name),
            }
        )
        if elsewhere:
            notes.append(
                f"{name} also changes in {elsewhere:,} cells outside the chosen subbasins, "
                "because their water passes through cells that change"
            )
    counted = [_active(project, maps) for maps in (base, new)]
    if counted[0] != counted[1]:
        notes.append(
            f"the model counts {counted[1]:,} cells instead of {counted[0]:,}, because it leaves "
            "out cells without roots or runoff. Areas and storages of the model change with that"
        )
    total = int((~np.isnan(before)).sum())
    pairs, sizes = np.unique(
        np.stack([before[changed], after[changed]]).astype(np.int64), axis=1, return_counts=True
    )
    return {
        "format": FORMAT,
        "schema": SCHEMA,
        "name": made["recipe"]["name"],
        "created": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "generator": f"rffm-data-pipeline {__version__}",
        "identity": made["identity"],
        "model": project.config.model,
        "recipe": made["recipe"],
        "sources": made["source"],
        "baseline": {k: made["package"][k] for k in ("folder", "sha256")},
        "grid_dir": f"{LANDCOVER_FOLDER}/{made['recipe']['name']}/grids",
        "selection": {
            "subbasins": made["chosen"],
            "cells": int(made["inside"].sum()),
            "area_km2": _km2(made["inside"].sum(), lat),
        },
        "change": {
            "cells": int(changed.sum()),
            "area_km2": _km2(changed.sum(), lat),
            "percent_of_selection": _percent(changed.sum(), made["inside"].sum()),
            "percent_of_catchment": _percent(changed.sum(), total),
            "subbasins": [int(s) for s in np.unique(sheds[changed])],
        },
        **({"share": made["share"]} if made["share"] else {}),
        "transitions": [
            {"from": int(a), "to": int(b), "cells": int(c), "area_km2": _km2(c, lat)}
            for (a, b), c in zip(pairs.T, sizes, strict=True)
        ],
        "classes": _totals(before, after, names, lat),
        "maps": maps,
        "active_cells": {"before": counted[0], "after": counted[1]},
        "notes": notes,
        "limitations": list(project.recipe.landcover_limits),
        "files": {
            p.relative_to(folder).as_posix(): _sha256(p)
            for p in sorted(folder.rglob("*"))
            if p.is_file()
        },
    }


def _existing(out: Path, identity: str) -> dict[str, Any]:
    """The alternative of an earlier time, only if it is the same one and still whole."""
    manifest = read_manifest(out)
    if manifest is None or manifest["identity"] != identity:
        raise StepError(
            f"there is already an alternative {out.name}, made in another way or from another "
            "model. It stays as it is: choose another name"
        )
    if bad := changed_files(out, manifest):
        raise StepError(
            f"the alternative {out.name} was changed after it was made: {', '.join(bad[:5])}. "
            "Choose another name"
        )
    return manifest


def read_manifest(folder: Path) -> dict[str, Any] | None:
    try:
        data = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
        fine = data["format"] == FORMAT and data["schema"] == SCHEMA and data["name"] == folder.name
        texts = all(isinstance(data[k], str) for k in ("created", "identity", "grid_dir"))
        parts = all(isinstance(data[k], dict) for k in ("files", "recipe", "selection", "change"))
        return data if fine and texts and parts and isinstance(data["notes"], list) else None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _content(values: np.ndarray) -> str:
    return hashlib.sha256(np.ascontiguousarray(values).tobytes()).hexdigest()


def changed_files(folder: Path, manifest: dict[str, Any]) -> list[str]:
    """Files that are gone, new, or no longer what the manifest says."""
    there = {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
    said = manifest["files"]
    wrong = (there ^ set(said)) - {MANIFEST}
    return sorted(wrong | {n for n in there & set(said) if _sha256(folder / n) != said[n]})


def alternatives(project: Project) -> list[dict[str, Any]]:
    """The alternatives that the project has, the newest first."""
    root = project.root / LANDCOVER_FOLDER
    try:
        folders = [p for p in root.iterdir() if p.is_dir() and not p.is_symlink()]
    except OSError:
        return []
    found = [m for p in folders if not p.name.startswith(".") and (m := read_manifest(p))]
    found.sort(key=lambda m: (m["created"], m["name"]), reverse=True)
    keys = ("name", "created", "recipe", "grid_dir", "selection", "change", "notes")
    return [{k: m[k] for k in keys} for m in found[:MAX_ALTERNATIVES]]


# --- Showing it --------------------------------------------------------------------------


def _show(project: Project, manifest: dict[str, Any]) -> None:
    names = _class_names(project)

    def name(number: int) -> str:
        return names.get(number, f"Class {number}")

    transitions = Table(
        "What changes into what",
        [Column("from", "Now"), Column("to", "Alternative"), Column("cells", "Cells"),
         Column("area_km2", "Area", "km²")],
        [[name(t["from"]), name(t["to"]), t["cells"], t["area_km2"]]
         for t in manifest["transitions"]],
    )  # fmt: skip
    classes = Table(
        "Land cover of the whole catchment",
        [Column("class", "Land cover"), Column("before", "Now", "km²"),
         Column("after", "Alternative", "km²"), Column("difference", "Difference", "km²")],
        [[name(c["number"]), c["before_km2"], c["after_km2"],
          round(c["after_km2"] - c["before_km2"], 6)] for c in manifest["classes"]],
    )  # fmt: skip
    maps = Table(
        "Maps of the model, average over the chosen subbasins",
        [Column("map", "Map"), Column("unit", "Unit"), Column("before", "Now"),
         Column("after", "Alternative"), Column("cells", "Cells that change"),
         Column("outside", "Of them outside the chosen subbasins")],
        [[m["title"], m["unit"], m["mean_before"], m["mean_after"], m["cells"], m["outside"]]
         for m in manifest["maps"]],
    )  # fmt: skip
    for key, table in (("transitions", transitions), ("classes", classes), ("maps", maps)):
        file = f"{LANDCOVER_FOLDER}/{manifest['name']}/{MANIFEST}"
        project.shown_tables.append(table.as_json(f"landcover_{key}", file))
    project.landcover = {"kind": "alternative", "manifest": manifest}


# --- Small things ------------------------------------------------------------------------


def _class_names(project: Project) -> dict[int, str]:
    options, folders = project.config.recipe_options()
    return project.recipe.class_names(options, folders).get("landuse", {})


def _classes_grid(cover: np.ndarray, work: Work) -> Grid:
    numbers = np.where(np.isnan(cover), NODATA, np.nan_to_num(cover)).astype(np.int64)
    return Grid(numbers, work.lattice)


def _active(project: Project, maps: dict[str, Grid]) -> int:
    above = [maps[f"{name}.asc"].as_float() > 0 for name in project.recipe.landcover_active]
    return int(np.logical_and.reduce(above).sum())


def _totals(before: np.ndarray, after: np.ndarray, names: dict, lat) -> list[dict[str, Any]]:
    numbers = np.union1d(before[~np.isnan(before)], after[~np.isnan(after)]).astype(np.int64)
    return [
        {
            "number": int(c),
            "name": names.get(int(c)),
            "before_km2": _km2((before == c).sum(), lat),
            "after_km2": _km2((after == c).sum(), lat),
        }
        for c in numbers
    ]


def _km2(cells: Any, lat) -> float:
    return round(int(cells) * lat.cell_area / 1e6, 9)


def _percent(part: Any, whole: Any) -> float:
    return round(100 * int(part) / int(whole), 6)


def _mean(values: np.ndarray, cells: np.ndarray) -> float | None:
    found = values[cells & ~np.isnan(values)]
    return float(f"{found.mean():.7g}") if found.size else None


def _file(project: Project, path: Path) -> dict[str, str]:
    return {"path": _relative(path, project), "sha256": _sha256(path)}


def _relative(path: Path, project: Project) -> str:
    try:
        return path.resolve().relative_to(project.root).as_posix()
    except ValueError:
        return path.name  # no full path of the computer in a file that can be shared


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()
