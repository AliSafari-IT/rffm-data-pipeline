"""The ``rffm`` processing provider."""

from __future__ import annotations

from qgis.core import QgsProcessingProvider

from .. import __version__
from .algorithms import ALGORITHMS
from .model import MapPreparationModel


class RffmProvider(QgsProcessingProvider):
    def id(self) -> str:
        return "rffm"

    def name(self) -> str:
        return "RFFM map preparation"

    def longName(self) -> str:
        return f"RFFM map preparation {__version__}"

    def versionInfo(self) -> str:
        return __version__

    def loadAlgorithms(self) -> None:
        for cls in ALGORITHMS:
            self.addAlgorithm(cls())
        self.addAlgorithm(MapPreparationModel.build())
