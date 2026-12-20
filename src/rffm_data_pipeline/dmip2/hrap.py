"""The HRAP grid (Hydrologic Rainfall Analysis Project) of the NWS precipitation data.

HRAP is a polar stereographic projection of a sphere (radius 6371.2 km), true at 60° N,
with -105° as the vertical meridian. One HRAP unit is 4.7625 km at 60° N (about 4 km
over Oklahoma), and the North Pole lies at HRAP (401, 1601). HRAP coordinates are cell
*corners*: the cell with lower-left corner (i, j) has its centre at (i + 0.5, j + 0.5).

Besides HRAP units, the module works in "HRAP metres": the same projection in metres
with the pole at (0, 0), i.e. ``x = (hrap_x - 401) * 4762.5``. That is an ordinary
polar stereographic CRS (:data:`HRAP_PROJ4`, :data:`HRAP_PRJ`), so GIS software can
reproject grids written in it.
"""

from __future__ import annotations

import numpy as np

EARTH_RADIUS_M = 6371200.0
MESH_M = 4762.5  # HRAP unit at the standard latitude
STANDARD_LAT = 60.0
STANDARD_LON = -105.0
POLE_X = 401.0
POLE_Y = 1601.0

HRAP_PROJ4 = (
    "+proj=stere +lat_0=90 +lat_ts=60 +lon_0=-105 +x_0=0 +y_0=0 "
    "+a=6371200 +b=6371200 +units=m +no_defs"
)
# ESRI WKT (.prj) of the same CRS, as GDAL reads it.
HRAP_PRJ = (
    'PROJCS["HRAP_Polar_Stereographic",'
    'GEOGCS["GCS_Sphere_6371200",DATUM["D_Sphere_6371200",SPHEROID["Sphere_6371200",'
    "6371200.0,0.0]],"
    'PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],'
    'PROJECTION["Stereographic_North_Pole"],PARAMETER["False_Easting",0.0],'
    'PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-105.0],'
    'PARAMETER["Standard_Parallel_1",60.0],UNIT["Meter",1.0]]'
)

_SCALE = 1.0 + np.sin(np.radians(STANDARD_LAT))  # polar stereographic scale term


def lonlat_to_xy(lon, lat):
    """Degrees (east-positive longitude) to HRAP metres."""
    lon = np.radians(np.asarray(lon, dtype=float) - STANDARD_LON)
    lat = np.radians(np.asarray(lat, dtype=float))
    r = EARTH_RADIUS_M * _SCALE * np.cos(lat) / (1.0 + np.sin(lat))
    return r * np.sin(lon), -r * np.cos(lon)


def xy_to_lonlat(x, y):
    """HRAP metres to degrees (east-positive longitude)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    r = np.hypot(x, y) / (EARTH_RADIUS_M * _SCALE)
    lat = np.degrees(np.pi / 2 - 2 * np.arctan(r))
    lon = STANDARD_LON + np.degrees(np.arctan2(x, -y))
    lon = (lon + 180.0) % 360.0 - 180.0
    return lon, lat


def hrap_to_xy(hx, hy):
    """HRAP units to HRAP metres."""
    return (np.asarray(hx, dtype=float) - POLE_X) * MESH_M, (
        np.asarray(hy, dtype=float) - POLE_Y
    ) * MESH_M


def xy_to_hrap(x, y):
    """HRAP metres to HRAP units."""
    return np.asarray(x, dtype=float) / MESH_M + POLE_X, np.asarray(
        y, dtype=float
    ) / MESH_M + POLE_Y


def lonlat_to_hrap(lon, lat):
    """Degrees to HRAP units (real numbers; ``floor`` gives the cell)."""
    return xy_to_hrap(*lonlat_to_xy(lon, lat))


def hrap_to_lonlat(hx, hy):
    """HRAP units to degrees."""
    return xy_to_lonlat(*hrap_to_xy(hx, hy))


def window_of_bbox(
    lon_min: float, lat_min: float, lon_max: float, lat_max: float
) -> tuple[int, int, int, int]:
    """Smallest HRAP cell window ``(x0, y0, x1, y1)`` (inclusive) covering a lon/lat box."""
    lons = np.linspace(lon_min, lon_max, 33)
    lats = np.linspace(lat_min, lat_max, 33)
    lo, la = np.meshgrid(lons, lats)
    hx, hy = lonlat_to_hrap(lo, la)
    return (
        int(np.floor(hx.min())),
        int(np.floor(hy.min())),
        int(np.floor(hx.max())),
        int(np.floor(hy.max())),
    )
