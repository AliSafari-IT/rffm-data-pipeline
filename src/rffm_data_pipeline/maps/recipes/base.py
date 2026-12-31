"""What a model recipe declares and receives."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np

from ..grid import Grid
from ..terrain import TerrainMaps

if TYPE_CHECKING:
    from ..steps import MapInfo, Step, Work


@dataclass
class RecipeInputs:
    terrain: TerrainMaps
    landuse: Grid | None
    soil: Grid | None
    options: dict[str, Any]
    table_dirs: list[Path] = field(default_factory=list)


@dataclass
class RecipeOutput:
    """Maps for the model (``maps``) and helpful intermediates (``intermediate``)."""

    maps: dict[str, Grid]
    intermediate: dict[str, Grid] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    tables: dict[str, str] = field(default_factory=dict)  # table name -> path used


class Recipe:
    """A model's map recipe: the maps it needs, its lookup tables and formulas."""

    name: ClassVar[str] = ""
    #: Maps the recipe always writes, as file stems.
    maps: ClassVar[tuple[str, ...]] = ()
    needs_landuse: ClassVar[bool] = False
    needs_soil: ClassVar[bool] = False

    def unknown_classes(
        self,
        landuse: np.ndarray | None,
        soil: np.ndarray | None,
        options: dict[str, Any],
        table_dirs: list[Path],
    ) -> list[str]:
        """A message per lookup table that lacks numbers of the class maps (NaN: no data)."""
        return []

    def steps(self) -> tuple[Step, ...]:
        """The steps of this model after the common ones, for :mod:`..steps`."""
        return ()

    #: What a change of the land cover does not do in this model, for :mod:`..landcover`.
    landcover_limits: ClassVar[tuple[str, ...]] = ()
    #: The model leaves out a cell when one of these maps is not above zero there.
    landcover_active: ClassVar[tuple[str, ...]] = ()

    def landcover_maps(self, work: Work, landuse: np.ndarray) -> dict[str, Grid]:
        """Every map of the model that follows from the land use, made from ``landuse`` (numbers
        of the model, NaN outside the catchment) and all else as it is in the project."""
        raise NotImplementedError

    def map_info(self) -> dict[str, MapInfo]:
        """Title and unit of the maps of this model."""
        return {}

    def class_names(self, options: dict[str, Any], table_dirs: list[Path]) -> dict[str, dict]:
        """``{"landuse": {number: name}, "soil": ...}`` in the numbers of the model."""
        return {}

    def build(self, inputs: RecipeInputs) -> RecipeOutput:  # pragma: no cover - interface
        raise NotImplementedError


def terrain_maps(t: TerrainMaps) -> dict[str, Grid]:
    """The generic terrain products, under model-neutral names."""
    out = {
        "elevation": t.float_grid(t.elevation),
        "mask": t.int_grid(t.mask.astype(int)),
        "flowdir": t.int_grid(t.flow_direction),
        "flowacc": t.float_grid(t.accumulation),
        "streamnet": t.int_grid(t.streams.astype(int)),
        "streamorder": t.int_grid(t.stream_order),
        "link": t.int_grid(t.links),
        "watershed": t.int_grid(t.subcatchments),
        "slope": t.float_grid(t.slope),
    }
    for key, values in t.thiessen.items():
        out[f"thiessen_{key}"] = t.int_grid(values)
    return out


class TerrainOnly(Recipe):
    """No model: write the generic terrain products only."""

    name = "none"
    maps = (
        "elevation",
        "mask",
        "flowdir",
        "flowacc",
        "streamnet",
        "streamorder",
        "link",
        "watershed",
        "slope",
    )

    def build(self, inputs: RecipeInputs) -> RecipeOutput:
        return RecipeOutput(maps=terrain_maps(inputs.terrain))
