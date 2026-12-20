"""Potential evapotranspiration from air temperature, for catchments without PET records.

Daily values in mm/day, from the daily temperatures of a station, its latitude and the
day of year. Extraterrestrial radiation and day length follow FAO-56 (Allen et al.,
1998, eqs. 21–25 and 34); the methods:

``hargreaves``
    Hargreaves–Samani (FAO-56 eq. 52):
    ``0.0023 · (Tmean + 17.8) · √(Tmax − Tmin) · 0.408 Ra``, Tmean = (Tmax + Tmin) / 2.
    Needs daily minimum and maximum temperature.
``oudin``
    Oudin et al. (2005): ``Ra / (λ ρ) · (T + 5) / 100`` for T > −5 °C, else 0, with
    λ = 2.45 MJ/kg and ρ = 1000 kg/m³. Needs the daily mean temperature.
``hamon``
    Hamon (1963) as in Lu et al. (2005):
    ``0.1651 · (N / 12) · ρsat · 1.2``, ρsat = 216.7 · es / (T + 273.3) g/m³,
    es = 6.108 · exp(17.26939 T / (T + 237.3)) hPa, N the day length in hours. Needs the
    daily mean temperature.

All methods give 0 rather than negative values. A ``factor`` scales the result
(calibration against a reference PET, e.g. Penman–Monteith where it is available).
"""

from __future__ import annotations

import numpy as np

METHODS = ("hargreaves", "oudin", "hamon")
GSC = 0.0820  # solar constant, MJ m-2 min-1
LAMBDA = 2.45  # latent heat of vaporisation, MJ/kg


def day_of_year(days: np.ndarray) -> np.ndarray:
    """Day of the year (1–366) of datetime64 values."""
    d = days.astype("datetime64[D]")
    return (d - d.astype("datetime64[Y]")).astype(int) + 1


def _geometry(latitude_deg: float, doy: np.ndarray):
    phi = np.radians(latitude_deg)
    if abs(phi) >= np.pi / 2:
        raise ValueError(f"latitude {latitude_deg} is not between -90 and 90 degrees")
    j = np.asarray(doy, dtype=float)
    dr = 1 + 0.033 * np.cos(2 * np.pi * j / 365)  # inverse relative distance Earth–Sun
    delta = 0.409 * np.sin(2 * np.pi * j / 365 - 1.39)  # solar declination
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(delta), -1.0, 1.0))  # sunset hour angle
    return phi, dr, delta, ws


def extraterrestrial_radiation(latitude_deg: float, doy: np.ndarray) -> np.ndarray:
    """Ra in MJ m-2 day-1 (FAO-56 eq. 21)."""
    phi, dr, delta, ws = _geometry(latitude_deg, doy)
    return (
        24
        * 60
        / np.pi
        * GSC
        * dr
        * (ws * np.sin(phi) * np.sin(delta) + np.cos(phi) * np.cos(delta) * np.sin(ws))
    )


def day_length(latitude_deg: float, doy: np.ndarray) -> np.ndarray:
    """Daylight hours N (FAO-56 eq. 34)."""
    _, _, _, ws = _geometry(latitude_deg, doy)
    return 24 / np.pi * ws


def hargreaves(tmin: np.ndarray, tmax: np.ndarray, ra: np.ndarray) -> np.ndarray:
    tmean = (tmin + tmax) / 2
    spread = np.sqrt(np.maximum(tmax - tmin, 0.0))
    return np.maximum(0.0023 * (tmean + 17.8) * spread * 0.408 * ra, 0.0)


def oudin(tmean: np.ndarray, ra: np.ndarray) -> np.ndarray:
    return np.where(tmean + 5 > 0, ra / LAMBDA * (tmean + 5) / 100, 0.0)


def hamon(tmean: np.ndarray, daylight_hours: np.ndarray) -> np.ndarray:
    es = 6.108 * np.exp(17.26939 * tmean / (tmean + 237.3))
    rho_sat = 216.7 * es / (tmean + 273.3)
    return np.maximum(0.1651 * daylight_hours / 12 * rho_sat * 1.2, 0.0)


def daily_pet(
    method: str,
    days: np.ndarray,
    latitude_deg: float,
    tmean: np.ndarray | None = None,
    tmin: np.ndarray | None = None,
    tmax: np.ndarray | None = None,
    factor: float = 1.0,
) -> np.ndarray:
    """PET in mm/day for each day; NaN where a needed temperature is missing."""
    doy = day_of_year(days)
    if method == "hargreaves":
        if tmin is None or tmax is None:
            raise ValueError("hargreaves needs daily minimum and maximum temperatures")
        pet = hargreaves(tmin, tmax, extraterrestrial_radiation(latitude_deg, doy))
    elif method == "oudin":
        if tmean is None:
            raise ValueError("oudin needs the daily mean temperature")
        pet = oudin(tmean, extraterrestrial_radiation(latitude_deg, doy))
    elif method == "hamon":
        if tmean is None:
            raise ValueError("hamon needs the daily mean temperature")
        pet = hamon(tmean, day_length(latitude_deg, doy))
    else:
        raise ValueError(f"unknown PET method {method!r}; use one of {', '.join(METHODS)}")
    inputs = [a for a in (tmean, tmin, tmax) if a is not None]
    missing = np.zeros(days.shape, dtype=bool)
    for a in inputs:
        missing |= np.isnan(a)
    return np.where(missing, np.nan, pet * factor)
