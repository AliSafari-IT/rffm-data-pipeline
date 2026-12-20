"""QGIS processing provider ``rffm``: the map-preparation steps and model inside QGIS.

Importable only where the QGIS Python bindings are (QGIS Desktop, ``qgis_process``, the
QGIS Docker image). Load it in a script with::

    from qgis.core import QgsApplication
    from rffm_data_pipeline.qgis_provider import RffmProvider

    QgsApplication.processingRegistry().addProvider(RffmProvider())

or install the QGIS plugin with ``rffm-maps qgis-plugin`` (see docs/map-preparation.md).
"""

from .provider import RffmProvider

__all__ = ["RffmProvider"]
