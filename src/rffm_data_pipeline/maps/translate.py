"""Translate the numbers of land-use and soil maps to those of the model (``[translate]``).

Most public maps use other class numbers than the model, which knows land use 1 to 17 (IGBP)
and soil 1 to 12 (USDA texture). A project names a table per map::

    [translate]
    landuse = "corine-raster"     # a ready table
    soil = "tables/my-soil.csv"   # or an own table, relative to maps.toml

A table is a CSV file with the columns ``from``, ``to`` and ``name`` (for people only). An
empty ``to`` means "no data". The ready tables are in ``translations/``. The map itself is
never changed: ``prepare`` translates it after it is fitted to the elevation grid.
"""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources
from pathlib import Path

import numpy as np

from . import tables

READY_TABLES = resources.files("rffm_data_pipeline.maps") / "translations"
#: Names of the ready tables.
READY = ("corine", "corine-raster", "nlcd", "worldcover")


@dataclass(frozen=True)
class Translation:
    name: str  # as in maps.toml
    source: str  # "ready table", or the path of an own table
    numbers: dict[int, int | None]  # None: no data

    def apply(self, values: np.ndarray) -> np.ndarray:
        """The translated map (NaN: no data); numbers that are not in the table become NaN."""
        known = {k: np.nan if v is None else float(v) for k, v in self.numbers.items()}
        valid = ~np.isnan(values)
        return tables.reclass(np.where(valid, values, 0), known, valid)

    def unknown(self, what: str, values: np.ndarray) -> list[str]:
        """A message on the numbers in ``values`` (NaN: do not count) that are not in the
        table."""
        numbers = values[~np.isnan(values)].astype(np.int64)
        return tables.unknown_message(
            what,
            numbers,
            f"the translation table {self.name}",
            set(self.numbers),
            "Add them to a copy of the table, or choose the table that fits the map",
        )


def load_translation(name: str, root: Path) -> Translation:
    """The ready table ``name``, or the own table at that path (relative to ``root``)."""
    if name in READY:
        path, source = Path(str(READY_TABLES)) / f"{name}.csv", "ready table"
    else:
        path = Path(name).expanduser()
        path = path if path.is_absolute() else root / path
        source = str(path)
        if not path.exists():
            raise tables.TableError(
                f"[translate] {name!r} is not a ready table ({', '.join(READY)}), and there is "
                f"no file {path}"
            )
    return Translation(name, source, _numbers(path))


def _numbers(path: Path) -> dict[int, int | None]:
    rows = tables.read_table(path)
    if not rows:
        raise tables.TableError(f"{path}: the table is empty")
    out: dict[int, int | None] = {}
    pairs = zip(tables.column(rows, "from"), tables.column(rows, "to"), strict=True)
    for old, new in pairs:
        if not _whole(old) or not (new == "" or _whole(new)):
            raise tables.TableError(
                f"{path}: 'from' and 'to' must be whole numbers, not {old!r} and {new!r}"
            )
        key = int(old)
        if key in out:
            raise tables.TableError(f"{path}: the number {key} is there twice")
        out[key] = None if new == "" else int(new)
    return out


def _whole(value: object) -> bool:
    return isinstance(value, float) and value.is_integer()


def translate_maps(
    maps: dict[str, np.ndarray | None], translations: dict[str, Translation]
) -> tuple[dict[str, np.ndarray | None], list[str]]:
    """The ``maps`` (NaN outside the basin and without data) translated, and the messages on
    numbers that a table lacks."""
    out, messages = dict(maps), []
    for key, translation in translations.items():
        values = maps.get(key)
        if values is not None:
            messages += translation.unknown(key, values)
            out[key] = translation.apply(values)
    return out, messages
