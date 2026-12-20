"""Map preparation: model input grids from base maps and stations, with QGIS processing.

Python API::

    from rffm_data_pipeline.maps import prepare_maps
    result = prepare_maps("path/to/project")          # reads path/to/project/maps.toml
    print(result.maps["t0_h"])                          # path of t0_h.asc
"""

from .config import ProjectConfig, TerrainOptions
from .pipeline import PrepareResult, prepare_maps

__all__ = ["PrepareResult", "ProjectConfig", "TerrainOptions", "prepare_maps"]
