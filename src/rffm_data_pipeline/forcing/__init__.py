"""Forcing tables: station series to the WetSpa station tables P.txt, PET.txt, T.txt and Q.txt.

Raw station series (any of four text layouts) are aggregated to the model time step,
matched to the Thiessen grid's station columns through the station layer, checked and
gap-filled, and written in the format of rffm-wetspa ``docs/io-spec.md``. No GIS needed.
"""

from .build import ForcingError, ForcingResult, build_forcing
from .config import ForcingConfig

__all__ = ["ForcingConfig", "ForcingError", "ForcingResult", "build_forcing"]
