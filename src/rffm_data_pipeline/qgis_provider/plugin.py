"""QGIS plugin entry: registers the ``rffm`` provider in QGIS Desktop and qgis_process."""

from __future__ import annotations

from qgis.core import QgsApplication

from .provider import RffmProvider


class RffmPlugin:
    def __init__(self, iface=None) -> None:
        self.iface = iface
        self.provider: RffmProvider | None = None

    def initProcessing(self) -> None:
        if self.provider is None:
            self.provider = RffmProvider()
            QgsApplication.processingRegistry().addProvider(self.provider)

    def initGui(self) -> None:
        self.initProcessing()

    def unload(self) -> None:
        if self.provider is not None:
            QgsApplication.processingRegistry().removeProvider(self.provider)
            self.provider = None
