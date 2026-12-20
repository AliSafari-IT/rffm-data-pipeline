"""Model recipes: which maps a model needs, from which tables and formulas."""

from __future__ import annotations

from .base import Recipe, RecipeInputs, RecipeOutput, TerrainOnly
from .wetspa import WetSpa

RECIPES: dict[str, type[Recipe]] = {r.name: r for r in (WetSpa, TerrainOnly)}


def get_recipe(name: str) -> Recipe:
    try:
        return RECIPES[name.lower()]()
    except KeyError:
        raise ValueError(f"unknown model '{name}'; known: {', '.join(sorted(RECIPES))}") from None


__all__ = ["RECIPES", "Recipe", "RecipeInputs", "RecipeOutput", "get_recipe"]
