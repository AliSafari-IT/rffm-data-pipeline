"""The linear trend of yearly values: its size, its uncertainty, and whether it can be chance.

Three ways to look at the same years, because none of them is enough alone:

* the least-squares line, with a 95 % confidence interval of its slope. It assumes that the
  residuals are independent and normal. This is the line that detrending removes;
* the slope of Theil and Sen (the median of the slopes between all pairs of years), with the
  interval of Sen (1968), which single extreme years hardly change;
* the test of Mann and Kendall, two-sided, with ties and a continuity correction, which needs no
  distribution.

Years that follow each other can resemble each other. All three then find a trend too easily
(Yue and others, 2002), so the correlation of the residuals with those of the year before is told.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

#: Below this a slope says little, and one year decides its sign.
MIN_YEARS = 10
#: The usual length of a climatological normal.
NORMAL_YEARS = 30
LEVEL = 0.05
_Z = 1.959963984540054


def linear_trend(years: np.ndarray, values: np.ndarray) -> dict[str, Any]:
    """Of whole years in ascending order, which need not follow each other."""
    x, y = np.asarray(years, dtype=float), np.asarray(values, dtype=float)
    n = x.size
    if n < MIN_YEARS:
        raise ValueError(f"a trend needs {MIN_YEARS} whole years, and there are {n}")
    xm, ym = x.mean(), y.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = float(((x - xm) * (y - ym)).sum() / sxx)
    rest = y - (ym + slope * (x - xm))
    error = math.sqrt(float((rest**2).sum()) / (n - 2) / sxx)
    half = t_quantile(n - 2) * error
    sen, sen_low, sen_high, s, z, p = _ranks(x, y)
    varies = float((rest**2).sum())
    next_to = np.diff(x) == 1
    correlation = float((rest[1:] * rest[:-1])[next_to].sum() / varies) if varies > 0 else 0.0
    return {
        "years": n,
        "first_year": int(x[0]),
        "last_year": int(x[-1]),
        "mean": float(ym),
        "middle": float(xm),
        "slope": slope,
        "slope_low": slope - half,
        "slope_high": slope + half,
        "sen_slope": sen,
        "sen_low": sen_low,
        "sen_high": sen_high,
        "mann_kendall_s": s,
        "mann_kendall_z": z,
        "mann_kendall_p": p,
        "residual_correlation": correlation,
        "correlation_limit": _Z / math.sqrt(n),
    }


def line(trend: dict[str, Any], years: np.ndarray) -> np.ndarray:
    """The least-squares line at ``years``."""
    return trend["mean"] + trend["slope"] * (np.asarray(years, dtype=float) - trend["middle"])


def _ranks(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float, int, float, float]:
    i, j = np.triu_indices(x.size, 1)
    slopes = np.sort((y[j] - y[i]) / (x[j] - x[i]))
    s = int(np.sign(y[j] - y[i]).sum())
    n = x.size
    _, ties = np.unique(y, return_counts=True)
    variance = (n * (n - 1) * (2 * n + 5) - (ties * (ties - 1) * (2 * ties + 5)).sum()) / 18
    if variance <= 0:  # all years are equal
        return 0.0, 0.0, 0.0, 0, 0.0, 1.0
    z = (s - np.sign(s)) / math.sqrt(variance)
    half = _Z * math.sqrt(variance)
    count = slopes.size
    low = min(max(int(round((count - half) / 2)) - 1, 0), count - 1)
    high = min(max(int(round((count + half) / 2)), 0), count - 1)
    p = math.erfc(abs(z) / math.sqrt(2))
    return float(np.median(slopes)), float(slopes[low]), float(slopes[high]), s, float(z), p


def t_quantile(freedom: int, level: float = LEVEL) -> float:
    """Of Student's t, two-sided: ``level`` of it lies further from zero on both sides."""
    low, high = 0.0, 1000.0
    for _ in range(80):
        middle = (low + high) / 2
        low, high = (middle, high) if _outside(middle, freedom) > level else (low, middle)
    return (low + high) / 2


def _outside(t: float, freedom: int) -> float:
    """The two-sided tail of Student's t, by the finite sums of Abramowitz and Stegun 26.7.3-4."""
    angle = math.atan(t / math.sqrt(freedom))
    cos, sin = math.cos(angle), math.sin(angle)
    if freedom % 2:
        term, total = cos, cos if freedom > 1 else 0.0
        for k in range(3, freedom - 1, 2):
            term *= cos * cos * (k - 1) / k
            total += term
        inside = 2 / math.pi * (angle + sin * total)
    else:
        term = total = 1.0
        for k in range(2, freedom - 1, 2):
            term *= cos * cos * (k - 1) / k
            total += term
        inside = sin * total
    return 1 - inside
