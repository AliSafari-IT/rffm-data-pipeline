"""DMIP2 Oklahoma import: the NWS Distributed Model Intercomparison Project 2 data.

Readers for the DMIP2 file formats (hourly ``xmrg`` precipitation grids on the HRAP
grid, hourly streamflow ``.q01`` files, ASCII soil grids), the HRAP projection, a
catalogue of the download links with their state, and converters that write the raw
inputs of this pipeline (series CSV, station layers, ESRI ASCII grids), from which
``rffm-maps prepare`` and ``rffm-maps forcing`` build the WetSpa inputs.
See ``docs/dmip2.md``.
"""

from .hrap import HRAP_PRJ, hrap_to_lonlat, hrap_to_xy, lonlat_to_hrap, xy_to_hrap
from .streamflow import read_q01
from .xmrg import XmrgGrid, read_xmrg, xmrg_time

__all__ = [
    "HRAP_PRJ",
    "XmrgGrid",
    "hrap_to_lonlat",
    "hrap_to_xy",
    "lonlat_to_hrap",
    "read_q01",
    "read_xmrg",
    "xmrg_time",
    "xy_to_hrap",
]
