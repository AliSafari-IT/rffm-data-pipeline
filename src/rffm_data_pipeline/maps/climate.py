"""Another weather for a model that is ready to run, for a controlled experiment.

``rffm-maps step PROJECT climate_series`` shows the rainfall and temperature of the basin per year
and per month, with their trends. ``rffm-maps step PROJECT climate`` makes one alternative, in the
folder ``climate-alternatives/<name>`` of the project::

    tables/P.txt ...     the tables of the model that change, and only those
    yearly.csv           rainfall, evapotranspiration and temperature per year, before and after
    climate.json         the recipe, the trends, what changed and how much, and the SHA-256 of
                         every table before and after

There are two methods, and they answer different questions:

``change``
    The person gives the change: rainfall in percent, temperature in °C, one value or one per
    month. Every step of the record gets it, so this is a test of sensitivity.
``detrend``
    The straight line through the yearly values is removed: every year moves to the level that
    the line has in a year of reference. Rainfall gets a factor per year, temperature a shift.

Both put the same factor or shift on all stations, so the pattern over the basin stays. Neither is
a projection of a climate model. The project itself stays as it is, and an alternative is never
overwritten.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from .. import __version__
from ..forcing import pet as formulas
from ..forcing.build import DailyTemperature, station_matrix
from ..forcing.config import VARIABLES, ForcingConfig
from ..forcing.steps import Steps, write_station_table
from . import climate_trend
from .climate_trend import LEVEL, MIN_YEARS, NORMAL_YEARS
from .grid import read_ascii
from .steps import CLIMATE_FOLDER, Column, Project, StepError, Table

FORMAT = "rffm-climate"
SCHEMA = 1
MANIFEST = "climate.json"
LAST_STEP = "package"
MAX_ALTERNATIVES = 200
MONTHS = ("January", "February", "March", "April", "May", "June", "July", "August", "September",
          "October", "November", "December")  # fmt: skip

METHODS = ("change", "detrend")
REMOVE = ("precipitation", "temperature", "both")
#: How evapotranspiration follows a change of temperature.
PET = {
    "recompute": "Calculated again from the changed temperatures, by the formula of the project",
    "ratio": "The measured series times the ratio of Oudin's formula after and before, per month",
    "percent": "The measured series plus a percentage",
    "unchanged": "Stays as it is",
}
KEYS = {
    "climate.name",
    "climate.method",
    "climate.precipitation",
    "climate.temperature",
    "climate.remove",
    "climate.reference",
    "climate.pet",
    "climate.pet_percent",
}
#: Above these a change is a typing error, or far outside what the model was ever tried for.
MAX_PERCENT = 200.0
MAX_DEGREES = 10.0
#: A factor of a removed trend outside these is told, because it is large for a trend.
WIDE = (0.7, 1.4)
#: A year counts for the temperature when at most this share of its days had to be filled.
MAX_FILLED = 0.05
_NAME = re.compile(r"[a-z0-9][a-z0-9_-]{0,39}")
_NUMBER = re.compile(r"[+-]?\d{1,4}(\.\d{1,6})?")

LIMITATIONS = (
    "The order of wet and dry days stays that of the record. No storm is new, none goes away, and "
    "dry spells keep their length. A real change of climate can change all of that.",
    "Every step of a month or year gets the same factor, from drizzle to the largest storm. Short "
    "and heavy rain can respond to warming differently from the mean, so changes of flood peaks "
    "depend on this choice.",
    "All stations get the same factor and shift, so the pattern over the basin stays.",
    "Land cover, soil, streams and all calibrated parameters stay those of the present. Plants do "
    "not adapt to the other weather or to more carbon dioxide.",
    "No probability belongs to this weather. It is not a projection of a climate model.",
)
BY_TEMPERATURE = (
    "Evapotranspiration follows the temperature alone. Radiation, humidity and wind stay out, and "
    "formulas of this kind can react too strongly to warming, the one of Hamon most of all."
)
DETRENDED = (
    "This is a test of sensitivity: the record without its straight line. It is not the weather of "
    "a world without climate change. The line can have natural causes, and what is left can hold "
    "effects of climate change, such as heavier storms.",
    "The trend depends on the first and last year of the record, and on the straight line.",
)


# --- The actions -------------------------------------------------------------------------


def series(project: Project, choices: dict[str, Any]) -> list[dict[str, Any]]:
    """The weather of the model per year, its trends, and the alternatives that there are."""
    if choices:
        raise StepError("this step has no options")
    weather = _weather(project)
    yearly = weather.yearly()
    trends = weather.trends()
    project.shown_tables.append(_years_table(yearly, None).as_json("climate_years", ""))
    project.climate = {
        "kind": "series",
        "config": _relative(weather.run / "wetspa.json", project),
        "period": weather.period(),
        "pet": {"computed": weather.pet_table.method, "choices": weather.pet_choices()},
        "temperature": weather.temperature_from,
        "snow": weather.snow,
        "years": yearly,
        "months": weather.monthly(),
        "trends": trends,
        "min_years": MIN_YEARS,
        "normal_years": NORMAL_YEARS,
        "methods": list(METHODS),
        "max_percent": MAX_PERCENT,
        "max_degrees": MAX_DEGREES,
        "alternatives": alternatives(project),
        "limitations": [*LIMITATIONS, BY_TEMPERATURE, *DETRENDED],
    }
    return []


def make(project: Project, choices: dict[str, Any]) -> list[dict[str, Any]]:
    """Make one alternative, or show it when the same one is there already."""
    recipe = check_choices(choices)
    weather = _weather(project)
    plan = _plan(weather, recipe)
    same = {
        "recipe": recipe,
        "tables": weather.hashes,
        "weights": weather.weights(),
        "new": plan.contents(),
    }
    identity = hashlib.sha256(json.dumps(same, sort_keys=True).encode()).hexdigest()
    out = project.root / CLIMATE_FOLDER / recipe["name"]
    if out.exists() or out.is_symlink():
        manifest = _existing(out, identity)
    else:
        manifest = _write(weather, plan, recipe, identity, out)
    file = f"{CLIMATE_FOLDER}/{manifest['name']}/{MANIFEST}"
    for key, table in (
        ("climate_change", _change_table(manifest)),
        ("climate_years", _years_table(manifest["years"], "after")),
    ):
        project.shown_tables.append(table.as_json(key, file))
    project.climate = {"kind": "alternative", "manifest": manifest}
    return []


#: Like those of :mod:`.landcover`: no step of the preparation, and they change nothing of it.
ACTIONS: dict[str, Callable[[Project, dict[str, Any]], list[dict[str, Any]]]] = {
    "climate_series": series,
    "climate": make,
}


# --- What was asked ----------------------------------------------------------------------


def check_choices(choices: dict[str, Any]) -> dict[str, Any]:
    """The recipe as it goes in the manifest, with every choice spelled out."""
    if unknown := set(choices) - KEYS:
        raise StepError(f"there is no option {', '.join(sorted(unknown))}")
    given = {k.removeprefix("climate."): v for k, v in choices.items() if v is not None}
    name = given.get("name")
    if not isinstance(name, str) or not _NAME.fullmatch(name):
        raise StepError(
            "Name: give 1 to 40 small letters, digits, _ or -, and begin with a letter or digit"
        )
    method = given.get("method")
    if method not in METHODS:
        raise StepError(f"Method: choose one of {', '.join(METHODS)}")
    own = {"change": {"precipitation", "temperature"}, "detrend": {"remove", "reference"}}
    if wrong := set(given) & own["detrend" if method == "change" else "change"]:
        raise StepError(f"the method {method} does not use {', '.join(sorted(wrong))}")
    recipe: dict[str, Any] = {"name": name, "method": method}
    if method == "change":
        recipe["precipitation"] = _values(
            given.get("precipitation", 0), "Change of rainfall", "%", -100, MAX_PERCENT
        )
        recipe["temperature"] = _values(
            given.get("temperature", 0), "Change of temperature", "°C", -MAX_DEGREES, MAX_DEGREES
        )
        warmer = any(recipe["temperature"])
    else:
        if given.get("remove") not in REMOVE:
            raise StepError(f"Trend to remove: choose one of {', '.join(REMOVE)}")
        reference = given.get("reference")
        if isinstance(reference, bool) or not isinstance(reference, int | float):
            raise StepError("Year of reference: give a year")
        if not math.isfinite(reference) or reference != int(reference):
            raise StepError("Year of reference: give a whole year")
        recipe |= {"remove": given["remove"], "reference": int(reference)}
        warmer = recipe["remove"] != "precipitation"
    how = given.get("pet")
    if how is None:
        if warmer:
            raise StepError(
                "Evapotranspiration: choose how it follows the temperature, one of "
                f"{', '.join(PET)}"
            )
        how = "percent" if "pet_percent" in given else "unchanged"
    if how not in PET:
        raise StepError(f"Evapotranspiration: choose one of {', '.join(PET)}")
    if how in ("recompute", "ratio") and not warmer:
        raise StepError("Evapotranspiration: it can only follow a temperature that changes")
    recipe["pet"] = how
    if how == "percent":
        recipe["pet_percent"] = _values(
            given.get("pet_percent"), "Change of evapotranspiration", "%", -100, MAX_PERCENT
        )
    elif "pet_percent" in given:
        raise StepError("Change of evapotranspiration: only the choice percent uses it")
    return recipe


def _values(value: Any, label: str, unit: str, low: float, high: float) -> list[float]:
    """One number for the whole year, or twelve from January on."""
    parts = value.split(",") if isinstance(value, str) and len(value) <= 300 else [value]
    found = []
    for part in parts:
        if isinstance(part, str) and _NUMBER.fullmatch(part.strip()):
            part = float(part)
        fine = isinstance(part, int | float) and not isinstance(part, bool) and math.isfinite(part)
        if not fine or round(part, 6) != part or not low <= part <= high:
            found = []
            break
        found.append(float(part) + 0.0)
    if len(found) not in (1, 12):
        raise StepError(
            f"{label}: give one number, or twelve with commas from January to December, each from "
            f"{low:g} to {high:g} {unit} with at most 6 decimals"
        )
    return found[:1] if len(set(found)) == 1 else found


# --- The weather of the model -------------------------------------------------------------


@dataclass
class StationValues:
    """A table of the model: its text, and its values as stations × steps."""

    file: str
    values: np.ndarray
    weights: np.ndarray
    weights_from: str

    def mean(self, values: np.ndarray | None = None) -> np.ndarray:
        return self.weights @ (self.values if values is None else values)


class Weather:
    """The tables that the model reads, checked against its package, and the settings they have."""

    def __init__(self, project: Project, run: Path, settings: dict[str, Any], hashes: dict):
        self.project, self.run, self.settings = project, run, settings
        self.config = ForcingConfig.from_dict(project.raw, project.root)
        cfg = self.config
        if cfg.dt_hours > 24:
            raise StepError("the steps of the model are longer than a day, which has no method yet")
        self.steps = Steps.between(cfg.start, cfg.end, cfg.dt_hours)
        starts = self.steps.starts()
        self.year = starts.astype("datetime64[Y]").astype(int) + 1970
        self.month = starts.astype("datetime64[M]").astype(int) % 12
        self.day = (starts.astype("datetime64[D]") - starts[0].astype("datetime64[D]")).astype(int)
        #: Files of the model by the name that it gives them, such as ``precip_file``.
        self.files = {
            key: settings[key]
            for key in ("precip_file", "pet_file", "temp_file")
            if isinstance(settings.get(key), str)
        }
        self.hashes = {key: hashes.get(file) for key, file in self.files.items()}
        self.pet_table = next(t for t in cfg.tables if t.variable == "pet")
        self.precipitation = self._read("precip_file", "p")
        self.pet = self._read("pet_file", "e")
        parameters = settings.get("parameters")
        k_snow = parameters.get("k_snow", -1) if isinstance(parameters, dict) else -1
        self.snow = "temp_file" in self.files and k_snow >= 0
        self.temperature: StationValues | None = None
        self.daily: np.ndarray | None = None  # °C, mean of the basin
        self.temperature_from: str | None = None
        self.filled = np.zeros(self.day[-1] + 1)
        self._find_temperature(hashes)

    def _read(self, key: str, station: str, file: str | None = None) -> StationValues:
        file = file or self.files[key]
        path = self.run / file
        try:
            table = np.loadtxt(path, skiprows=1, ndmin=2)
        except (OSError, ValueError):
            raise StepError(f"{file} in the model folder cannot be read") from None
        if table.shape[0] != self.steps.n:
            raise StepError(
                f"{file} has {table.shape[0]:,} rows, and the project {self.steps.n:,} steps. Run "
                "the last steps again"
            )
        values = table[:, 4:].T
        return StationValues(file, values, *self._weights(station, values.shape[0]))

    def _weights(self, station: str, columns: int) -> tuple[np.ndarray, str]:
        """How much of the basin is nearest to each station."""
        path = self.run / "grids" / f"thiessen_{station}.asc"
        if path.is_file():
            data = read_ascii(path, "int")
            inside = data.data[data.valid & (data.data > 0) & (data.data <= columns)]
            counts = np.bincount(inside.astype(int), minlength=columns + 1)[1:]
            if counts.sum():
                return counts / counts.sum(), "area nearest to each station"
        return np.full(columns, 1 / columns), "mean of the stations"

    def _find_temperature(self, hashes: dict[str, str]) -> None:
        file = self.files.get("temp_file", "tables/T.txt")
        if file in hashes:
            self.temperature = self._read("temp_file", "t", file)
            self.daily = self.per_day(self.temperature.mean())
            self.temperature_from = "table"
        elif self.pet_table.method:
            found = DailyTemperature()
            self.rebuilt_pet(found)
            means = np.stack(found.means)
            known = np.isfinite(means)
            # A station without any temperature has its PET from a neighbour, and counts in no mean.
            some = known.any(axis=1)
            if not some.any():
                return
            means, known, weights = means[some], known[some], self.pet.weights[some]
            total = weights.sum()
            weights = weights / total if total else np.full(len(means), 1 / len(means))
            axis = np.arange(means.shape[1])
            for row, has in zip(means, known, strict=True):
                row[~has] = np.interp(axis[~has], axis[has], row[has])
            self.daily = weights @ means
            self.filled = (~known).any(axis=0).astype(float)
            self.temperature_from = "pet"

    def per_day(self, steps: np.ndarray) -> np.ndarray:
        return np.bincount(self.day, weights=steps) / np.bincount(self.day)

    def decimals(self, key: str, variable: str) -> int:
        """Of a table as the project writes it."""
        name = Path(self.files[key]).name
        digits = {t.file: t.decimals for t in self.config.tables}
        return digits.get(name, VARIABLES[variable].decimals)

    def weights(self) -> dict[str, list[float]]:
        """They decide the means of the basin, and so the trends, but are in no table."""
        parts = {"P": self.precipitation, "PET": self.pet, "T": self.temperature}
        return {k: part.weights.tolist() for k, part in parts.items() if part is not None}

    def rebuilt_pet(self, temperature: DailyTemperature) -> np.ndarray:
        """PET of the project from its raw temperatures, with a change on them."""
        try:
            return station_matrix(self.pet_table, self.steps, temperature=temperature)[0]
        except (OSError, ValueError) as problem:
            raise StepError(f"evapotranspiration cannot be calculated again: {problem}") from None

    def pet_choices(self) -> list[str]:
        """What is possible here. The best founded first."""
        found = []
        if self.pet_table.method:
            found.append("recompute")
        elif self.daily is not None:
            found.append("ratio")
        return [*found, "percent", "unchanged"]

    def period(self) -> dict[str, Any]:
        starts = self.steps.starts()
        return {
            "first_step": str(starts[0]),
            "last_step": str(starts[-1]),
            "dt_hours": self.config.dt_hours,
            "steps": self.steps.n,
            "stations": {
                "precipitation": self.precipitation.values.shape[0],
                "pet": self.pet.values.shape[0],
            },
            "weights": {
                "precipitation": self.precipitation.weights_from,
                "pet": self.pet.weights_from,
            },
        }

    # Per year and per month

    def whole(self) -> dict[int, bool]:
        """The calendar years, and whether every step of them is in the record."""
        years, counts = np.unique(self.year, return_counts=True)
        per_day = 24 / self.config.dt_hours
        return {
            int(y): bool(c == (366 if _leap(int(y)) else 365) * per_day)
            for y, c in zip(years, counts, strict=True)
        }

    def days(self) -> np.ndarray:
        first = self.steps.starts()[0].astype("datetime64[D]")
        return first + np.arange(self.day[-1] + 1).astype("timedelta64[D]")

    def _daily_years(self) -> np.ndarray:
        return self.days().astype("datetime64[Y]").astype(int) + 1970

    def yearly(self, new: Plan | None = None) -> list[dict[str, Any]]:
        """Of the basin: rainfall and PET in mm, temperature in °C."""
        whole = self.whole()
        first = min(whole)
        at = self.year - first
        rain = self.precipitation.mean(new.precipitation if new else None)
        pet = self.pet.mean(new.pet if new else None)
        rain, pet = (np.bincount(at, weights=v) for v in (rain, pet))
        warm = None
        if self.daily is not None:
            days = self._daily_years() - first
            daily = self.daily if new is None else new.daily
            warm = np.bincount(days, weights=daily) / np.bincount(days)
        return [
            {
                "year": year,
                "whole": full,
                "precipitation": _rounded(rain[year - first]),
                "pet": _rounded(pet[year - first]),
                "temperature": None if warm is None else _rounded(warm[year - first]),
            }
            for year, full in whole.items()
        ]

    def monthly(self, new: Plan | None = None) -> list[dict[str, Any]]:
        """The mean of each month over the record: mm per month of average length, and °C."""
        days = np.bincount(self.month, minlength=12) * self.config.dt_hours / 24
        length = np.array([31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
        rain = self.precipitation.mean(new.precipitation if new else None)
        pet = self.pet.mean(new.pet if new else None)
        warm = None
        if self.daily is not None:
            warm = (self.daily if new is None else new.daily)[self.day]
        out = []
        for m in range(12):
            here = self.month == m
            if not here.any():
                continue
            out.append(
                {
                    "month": m + 1,
                    "precipitation": _rounded(rain[here].sum() / days[m] * length[m]),
                    "pet": _rounded(pet[here].sum() / days[m] * length[m]),
                    "temperature": None if warm is None else _rounded(warm[here].mean()),
                }
            )
        return out

    def trends(self) -> dict[str, dict[str, Any] | None]:
        """Of the whole years. None when there are too few, or no temperature at all."""
        return {name: self.trend_of(name) for name in ("precipitation", "temperature")}

    def trend_of(self, name: str) -> dict[str, Any] | None:
        if name == "temperature" and self.daily is None:
            return None
        whole = self.whole()
        at = self._daily_years()
        years, values = [], []
        for year, full in whole.items():
            if not full:
                continue
            if name == "temperature":
                if self.filled[at == year].mean() > MAX_FILLED:
                    continue
                values.append(self.daily[at == year].mean())
            else:
                values.append(self.precipitation.mean()[self.year == year].sum())
            years.append(year)
        if len(years) < MIN_YEARS:
            return None
        return climate_trend.linear_trend(np.array(years), np.array(values))


def _leap(year: int) -> bool:
    return year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)


def _weather(project: Project) -> Weather:
    """The weather of the finished model, unchanged since its last step."""
    if project.config.model != "wetspa":
        raise StepError(f"the model {project.config.model} cannot change its weather yet")
    status, why = project.status(LAST_STEP)
    if status != "done":
        title = project.steps[LAST_STEP].title
        raise StepError(
            f"first finish the model with the present weather: the step {title} is "
            f"{'not done' if status in ('todo', 'waiting') else status}. {why}".rstrip()
        )
    run = project.root / project.raw.get("package", {}).get("output_dir", "run")
    try:
        files = json.loads((run / "package.json").read_bytes())["files"]
        said = {f["path"]: f["sha256"] for f in files}
        settings = json.loads((run / "wetspa.json").read_text(encoding="utf-8"))
        named = {settings["precip_file"], settings["pet_file"]}
    except (OSError, ValueError, KeyError, TypeError):
        raise StepError("the model folder has no usable package.json; run its step again") from None
    if grids := [
        k for k in ("precip_grid_file", "pet_grid_file", "temp_grid_file") if k in settings
    ]:
        raise StepError(
            f"the model reads its weather from maps ({', '.join(grids)}), which would stay the same"
        )
    tables = {k: v for k, v in said.items() if k.startswith("tables/")}
    for name in sorted(named | set(tables)):
        if name not in said or not (run / name).is_file() or _sha256(run / name) != said[name]:
            raise StepError(
                f"{name} in the model folder is not the file that the preparation made. Run the "
                f"step {project.steps[LAST_STEP].title} again"
            )
    return Weather(project, run, settings, tables)


# --- Making the change -------------------------------------------------------------------


@dataclass
class Plan:
    """The new values, before they are written."""

    factor: np.ndarray  # of the rainfall, per step
    shift: np.ndarray  # °C per step
    daily: np.ndarray | None  # °C per day, mean of the basin, as the tables have it
    precipitation: np.ndarray
    pet: np.ndarray
    temperature: np.ndarray | None  # only when the model reads it
    trends: dict[str, Any]
    pet_factors: dict[str, float] | None
    notes: list[str]

    def contents(self) -> dict[str, str]:
        arrays = {"P": self.precipitation, "PET": self.pet, "T": self.temperature}
        return {
            k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()
            for k, v in arrays.items()
            if v is not None
        }


def _plan(weather: Weather, recipe: dict[str, Any]) -> Plan:
    notes: list[str] = []
    used: dict[str, Any] = {}
    if recipe["method"] == "change":
        factor = 1 + _per_month(recipe["precipitation"])[weather.month] / 100
        shift = _per_month(recipe["temperature"])[weather.month]
    else:
        factor, shift, used = _without_trend(weather, recipe, notes)
    daily_shift = np.zeros(weather.day[-1] + 1)
    daily_shift[weather.day] = shift
    warmer = bool(shift.any())
    if warmer and weather.daily is None and recipe["pet"] in ("recompute", "ratio"):
        raise StepError(
            "the project has no air temperatures, so evapotranspiration cannot follow them. Give "
            "its change as a percentage, or leave it unchanged"
        )
    digits = weather.decimals("precip_file", "precipitation")
    rain = _scaled(weather.precipitation.values, factor, digits)
    pet, pet_factors = _new_pet(weather, recipe, daily_shift, notes)
    temperature = None
    daily = None if weather.daily is None else weather.daily + daily_shift
    felt = False  # in what the model reads
    if "temp_file" in weather.files:
        values = weather.temperature.values
        digits = weather.decimals("temp_file", "temperature")
        temperature = np.where(shift == 0, values, np.round(values + shift, digits))
        daily = weather.per_day(weather.temperature.mean(temperature))
        felt = bool((temperature != values).any())
    changed = (
        (rain != weather.precipitation.values).any()
        or (pet != weather.pet.values).any()
        or (weather.snow and felt)
    )
    if not changed:
        raise StepError(
            "nothing changes in what the model reads. "
            + (
                "This model has no snow, so temperature only works through evapotranspiration: "
                "choose how that follows"
                if warmer and not weather.snow
                else "Give a change that is not zero, and not too small for the decimals of the "
                "tables"
            )
        )
    if warmer and recipe["pet"] == "unchanged":
        notes.append(
            "Evapotranspiration stays that of the present temperatures. Warmer air only acts on "
            "snow here, so the effect of the warming is not complete"
        )
    if warmer and not weather.snow:
        notes.append(
            "This model has no snow in its settings, so temperature only works through "
            "evapotranspiration"
        )
    return Plan(
        factor, shift, daily, rain, pet, temperature, used, pet_factors, notes
    )  # fmt: skip


def _per_month(values: list[float]) -> np.ndarray:
    return np.array(values * 12 if len(values) == 1 else values)


def _scaled(values: np.ndarray, factor: np.ndarray, decimals: int) -> np.ndarray:
    """As the file will have them. Where the factor is 1 nothing moves, and zero stays zero."""
    return np.where(factor == 1, values, np.round(values * factor, decimals))


def _without_trend(
    weather: Weather, recipe: dict[str, Any], notes: list[str]
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    factor, shift = np.ones(weather.steps.n), np.zeros(weather.steps.n)
    reference = recipe["reference"]
    names = ("precipitation", "temperature") if recipe["remove"] == "both" else (recipe["remove"],)
    used = {}
    for name in names:
        if name == "temperature" and weather.daily is None:
            raise StepError("the project has no air temperatures, so they have no trend to remove")
        trend = weather.trend_of(name)
        label = {"precipitation": "rainfall", "temperature": "temperature"}[name]
        if trend is None:
            raise StepError(
                f"the record has less than {MIN_YEARS} whole years of {label}, which is too short "
                "for a trend"
            )
        if not trend["first_year"] <= reference <= trend["last_year"]:
            raise StepError(
                f"Year of reference: choose one from {trend['first_year']} to {trend['last_year']}"
            )
        at_reference = float(climate_trend.line(trend, np.array([reference]))[0])
        levels = climate_trend.line(trend, weather.year)
        if name == "precipitation":
            if min(levels.min(), at_reference) <= 0:
                raise StepError(
                    "the straight line through the yearly rainfall goes below zero, so it cannot "
                    "be removed with a factor"
                )
            factor = at_reference / levels
            if factor.min() < WIDE[0] or factor.max() > WIDE[1]:
                notes.append(
                    f"The factors of the rainfall go from {factor.min():.2f} to "
                    f"{factor.max():.2f}, which is much for a trend"
                )
        else:
            shift = at_reference - levels
        if trend["mann_kendall_p"] > LEVEL:
            notes.append(
                f"The trend of the {label} can be chance (Mann-Kendall p = "
                f"{trend['mann_kendall_p']:.2f}, above {LEVEL:g}). Removing it then changes the "
                "record by something that may not be there"
            )
        if trend["residual_correlation"] > trend["correlation_limit"]:
            notes.append(
                f"Years of {label} that follow each other resemble each other (correlation "
                f"{trend['residual_correlation']:.2f}). The test then finds a trend too easily, "
                "and the interval of the slope is too narrow"
            )
        if trend["years"] < NORMAL_YEARS:
            notes.append(
                f"The trend of the {label} is from {trend['years']} years. Less than "
                f"{NORMAL_YEARS} years cannot tell a lasting trend from slow natural variation"
            )
        used[name] = trend | {"level_at_reference": at_reference}
    partial = [y for y, full in weather.whole().items() if not full]
    if partial:
        notes.append(
            f"{', '.join(map(str, partial))} is not complete in the record. The line is from the "
            "whole years, and goes on through the others"
        )
    return factor, shift, used


def _new_pet(
    weather: Weather, recipe: dict[str, Any], daily_shift: np.ndarray, notes: list[str]
) -> tuple[np.ndarray, dict[str, float] | None]:
    how, old = recipe["pet"], weather.pet.values
    decimals = weather.pet_table.decimals
    if how not in weather.pet_choices() and how in ("recompute", "ratio"):
        raise StepError(
            "Evapotranspiration: the project calculates it from temperature, so choose recompute"
            if weather.pet_table.method
            else "Evapotranspiration: the project has a measured series, so there is no formula to "
            "calculate it again. Choose ratio, percent or unchanged"
        )
    if how == "unchanged":
        return old, None
    if how == "percent":
        factor = 1 + _per_month(recipe["pet_percent"])[weather.month] / 100
        return _scaled(old, factor, decimals), None
    if how == "recompute":
        again = np.round(weather.rebuilt_pet(DailyTemperature()), decimals)
        if not np.array_equal(again, old):
            raise StepError(
                "evapotranspiration does not come out the same for the present temperatures, so an "
                "alternative would differ in more than the temperature. The series, the settings "
                "or the program changed after the model was made. Run the last steps again"
            )
        return np.round(weather.rebuilt_pet(DailyTemperature(shift=daily_shift)), decimals), None
    # Oudin's formula is Ra (T + 5) / 100. Radiation hardly changes within a month, so it falls out.
    months = weather.days().astype("datetime64[M]").astype(int)
    months -= months[0]
    before, after = (
        np.bincount(months, weights=formulas.oudin(t, np.ones(t.size)))
        for t in (weather.daily, weather.daily + daily_shift)
    )
    cold = before <= 0
    ratio = np.where(cold, 1.0, after / np.where(cold, 1.0, before))
    if cold.any():
        notes.append(
            f"In {int(cold.sum())} months the formula gives no evapotranspiration, because every "
            "day was below -5 °C. They keep the measured values"
        )
    return _scaled(old, ratio[months[weather.day]], decimals), {
        "lowest": _rounded(ratio.min()),
        "median": _rounded(np.median(ratio)),
        "highest": _rounded(ratio.max()),
    }


# --- Writing it ---------------------------------------------------------------------------


def _write(
    weather: Weather, plan: Plan, recipe: dict[str, Any], identity: str, out: Path
) -> dict[str, Any]:
    """Make the files beside their place, and move them there when all are right."""
    out.parent.mkdir(parents=True, exist_ok=True)
    labels = weather.steps.labels(weather.config.label)
    parts = [
        ("precip_file", "precipitation", weather.precipitation, plan.precipitation),
        ("pet_file", "pet", weather.pet, plan.pet),
    ]
    if plan.temperature is not None:
        parts.append(("temp_file", "temperature", weather.temperature, plan.temperature))
    with tempfile.TemporaryDirectory(prefix=".new-", dir=out.parent) as temporary:
        folder = Path(temporary) / "alternative"
        tables = []
        for key, variable, old, new in parts:
            if np.array_equal(old.values, new):
                continue
            file = Path(old.file).name
            names = [str(i + 1) for i in range(new.shape[0])]
            digits = weather.decimals(key, variable)
            again = write_station_table(
                Path(temporary) / "again" / file, labels, old.values, names, digits
            )
            if again.read_bytes() != (weather.run / old.file).read_bytes():
                raise StepError(
                    f"{file} does not come out the same for the present weather, so an alternative "
                    "would differ in more than the weather. Run the last steps again"
                )
            path = write_station_table(folder / "tables" / file, labels, new, names, digits)
            tables.append(
                {
                    "input": key,
                    "variable": variable,
                    "file": f"{CLIMATE_FOLDER}/{recipe['name']}/tables/{file}",
                    "values": int(new.size),
                    "changed": int((new != old.values).sum()),
                    "sha256_before": weather.hashes[key],
                    "sha256_after": _sha256(path),
                }
            )
        manifest = _manifest(weather, plan, recipe, identity, tables)
        _write_years(folder / "yearly.csv", manifest["years"])
        manifest["files"] = {
            p.relative_to(folder).as_posix(): _sha256(p)
            for p in sorted(folder.rglob("*"))
            if p.is_file()
        }
        text = json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        (folder / MANIFEST).write_text(text, encoding="utf-8")
        try:
            folder.rename(out)
        except OSError:
            raise StepError(f"{CLIMATE_FOLDER}/{out.name} could not be written") from None
    return manifest


def _manifest(
    weather: Weather,
    plan: Plan,
    recipe: dict[str, Any],
    identity: str,
    tables: list[dict[str, Any]],
) -> dict[str, Any]:
    before, after = weather.yearly(), weather.yearly(plan)
    detrended = recipe["method"] == "detrend"
    text = json.dumps(weather.hashes, sort_keys=True).encode()
    return {
        "format": FORMAT,
        "schema": SCHEMA,
        "name": recipe["name"],
        "created": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "generator": f"rffm-data-pipeline {__version__}",
        "identity": identity,
        "model": weather.project.config.model,
        "kind": "detrended" if detrended else "perturbed",
        "recipe": recipe,
        "baseline": {
            "folder": _relative(weather.run, weather.project),
            "sha256": hashlib.sha256(text).hexdigest(),
            "tables": weather.hashes,
        },
        "period": weather.period(),
        "temperature_from": weather.temperature_from,
        "pet_formula": weather.pet_table.method or ("oudin" if recipe["pet"] == "ratio" else None),
        "pet_factors": plan.pet_factors,
        "rain_factors": {
            "lowest": _rounded(plan.factor.min()),
            "highest": _rounded(plan.factor.max()),
        },
        "temperature_shifts": {
            "lowest": _rounded(plan.shift.min()),
            "highest": _rounded(plan.shift.max()),
        },
        "change": _totals(weather, plan),
        "months": [
            {"month": b["month"]}
            | {f"{k}_before": b[k] for k in ("precipitation", "pet", "temperature")}
            | {f"{k}_after": a[k] for k in ("precipitation", "pet", "temperature")}
            for b, a in zip(weather.monthly(), weather.monthly(plan), strict=True)
        ],
        "years": [
            {"year": b["year"], "whole": b["whole"]}
            | {f"{k}_before": b[k] for k in ("precipitation", "pet", "temperature")}
            | {f"{k}_after": a[k] for k in ("precipitation", "pet", "temperature")}
            for b, a in zip(before, after, strict=True)
        ],
        "trends": plan.trends,
        "tables": tables,
        "notes": plan.notes,
        "limitations": [
            *(DETRENDED if detrended else ()),
            *LIMITATIONS,
            *((BY_TEMPERATURE,) if recipe["pet"] in ("recompute", "ratio") else ()),
        ],
    }


def _totals(weather: Weather, plan: Plan) -> list[dict[str, Any]]:
    """Over the whole record, as mean of the basin: mm per year of 365.25 days, and °C."""
    years = weather.steps.n * weather.config.dt_hours / 8766
    found = []
    for name, table, new in (
        ("precipitation", weather.precipitation, plan.precipitation),
        ("pet", weather.pet, plan.pet),
    ):
        before, after = (float(table.mean(v).sum() / years) for v in (table.values, new))
        found.append(
            {
                "variable": name,
                "unit": "mm/year",
                "before": _rounded(before),
                "after": _rounded(after),
                "difference": _rounded(after - before),
                "percent": _rounded(100 * (after - before) / before) if before else None,
            }
        )
    if weather.daily is not None:
        before, after = weather.daily.mean(), plan.daily.mean()
        found.append(
            {
                "variable": "temperature",
                "unit": "°C",
                "before": _rounded(before),
                "after": _rounded(after),
                "difference": _rounded(after - before),
                "percent": None,
            }
        )
    return found


def _write_years(path: Path, years: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, list(years[0]), lineterminator="\n")
        out.writeheader()
        out.writerows({k: "" if v is None else v for k, v in row.items()} for row in years)


# --- What there is already ---------------------------------------------------------------


def _existing(out: Path, identity: str) -> dict[str, Any]:
    """The alternative of an earlier time, only if it is the same one and still whole."""
    manifest = read_manifest(out)
    if manifest is None or manifest["identity"] != identity:
        raise StepError(
            f"there is already an alternative {out.name}, made in another way or from other "
            "weather. It stays as it is: choose another name"
        )
    there = {p.relative_to(out).as_posix(): p for p in out.rglob("*") if p.is_file()}
    there.pop(MANIFEST, None)
    said = manifest["files"]
    bad = set(there) ^ set(said) | {
        n for n in set(there) & set(said) if _sha256(there[n]) != said[n]
    }
    if bad:
        raise StepError(
            f"the alternative {out.name} was changed after it was made: "
            f"{', '.join(sorted(bad)[:5])}. Choose another name"
        )
    return manifest


def read_manifest(folder: Path) -> dict[str, Any] | None:
    try:
        data = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
        fine = data["format"] == FORMAT and data["schema"] == SCHEMA and data["name"] == folder.name
        texts = all(isinstance(data[k], str) for k in ("created", "identity", "kind"))
        parts = all(isinstance(data[k], dict) for k in ("files", "recipe"))
        lists = all(isinstance(data[k], list) for k in ("change", "tables", "notes", "years"))
        return data if fine and texts and parts and lists else None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def alternatives(project: Project) -> list[dict[str, Any]]:
    """The alternatives that the project has, the newest first."""
    try:
        folders = [
            p
            for p in (project.root / CLIMATE_FOLDER).iterdir()
            if p.is_dir() and not p.is_symlink()
        ]
    except OSError:
        return []
    found = [m for p in folders if not p.name.startswith(".") and (m := read_manifest(p))]
    found.sort(key=lambda m: (m["created"], m["name"]), reverse=True)
    keys = ("name", "created", "kind", "recipe", "change", "notes")
    return [{k: m[k] for k in keys} for m in found[:MAX_ALTERNATIVES]]


# --- Showing it --------------------------------------------------------------------------

LABELS = {
    "precipitation": "Rainfall",
    "pet": "Potential evapotranspiration",
    "temperature": "Temperature",
}


def _change_table(manifest: dict[str, Any]) -> Table:
    return Table(
        "Weather of the basin, mean of the whole record",
        [Column("variable", "What"), Column("unit", "Unit"), Column("before", "Now"),
         Column("after", "Alternative"), Column("difference", "Difference"),
         Column("percent", "Difference", "%")],
        [[LABELS[c["variable"]], c["unit"], c["before"], c["after"], c["difference"], c["percent"]]
         for c in manifest["change"]],
    )  # fmt: skip


def _years_table(years: list[dict[str, Any]], after: str | None) -> Table:
    units = {"precipitation": "mm", "pet": "mm", "temperature": "°C"}
    keys = [(name, "", "") for name in units]
    if after:
        keys = [
            (n, s, t) for n in units for s, t in (("_before", ", now"), ("_after", ", changed"))
        ]
    return Table(
        "Weather of the basin per calendar year",
        [Column("year", "Year"), Column("whole", "Complete"),
         *(Column(n + s, LABELS[n] + t, units[n]) for n, s, t in keys)],
        [[y["year"], "yes" if y["whole"] else "no", *(y[n + s] for n, s, _ in keys)]
         for y in years],
    )  # fmt: skip


# --- Small things ------------------------------------------------------------------------


def _rounded(value: Any) -> float:
    return float(f"{float(value):.7g}") + 0.0


def _relative(path: Path, project: Project) -> str:
    try:
        return path.resolve().relative_to(project.root).as_posix()
    except ValueError:
        return path.name  # no full path of the computer in a file that can be shared


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()
