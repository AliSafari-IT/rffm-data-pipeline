"""Where the DMIP2 Oklahoma data are, and which links still worked when last checked.

The index page is <https://www.weather.gov/owp/oh_hrl_dmip_2_data_link>. Links were
checked on 2026-12-20 from a residential connection (weather.gov refuses some cloud
networks with HTTP 403). ``status`` is what that check found:

* ``ok``: downloads;
* ``gone``: HTTP 404;
* ``unreachable``: the server does not answer (the old ``hydrology.nws.noaa.gov`` FTP
  server holding the precipitation archives).

:func:`download` fetches the entries that worked, and records the outcome of every
attempt so a re-check is one command.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path

BASE = "https://www.weather.gov"
CHECKED = "2026-12-20"


@dataclass(frozen=True)
class Item:
    group: str
    name: str
    url: str
    status: str
    note: str = ""


def _q(gauge: str, note: str) -> Item:
    return Item(
        "streamflow", f"{gauge}.q01.gz", f"{BASE}/source/owp/oh/hrl/{gauge}.q01.gz", "ok", note
    )


ITEMS: list[Item] = [
    # Hourly USGS streamflow, m³/s, 1995-10 to 2002-09 (calibration period only).
    _q("talo2", "Illinois R. near Tahlequah"),
    _q("wtto2", "Illinois R. near Watts (interior)"),
    _q("isiloam", "Illinois R. south of Siloam Springs (sloa4)"),
    _q("eldo2", "Baron Fork at Eldon"),
    _q("tifm7", "Elk R. near Tiff City"),
    _q("bluo2", "Blue R. near Blue"),
    # STATSGO soil texture and water contents on the HRAP grid.
    Item(
        "soil",
        "stxt.asc.gz",
        f"{BASE}/source/owp/oh/hrl/stxt.asc.gz",
        "ok",
        "dominant texture, upper zone, CONUS, HRAP units",
    ),
    Item(
        "soil",
        "stxtclip.asc.gz",
        f"{BASE}/source/owp/oh/hrl/stxtclip.asc.gz",
        "ok",
        "dominant texture clipped to the DMIP2 soil-moisture area, HRAP units",
    ),
    Item(
        "soil",
        "smax.asc.gz",
        f"{BASE}/source/owp/oh/hrl/smax.asc.gz",
        "ok",
        "saturated water content, clipped, HRAP units",
    ),
    Item(
        "soil",
        "smin.asc.gz",
        f"{BASE}/source/owp/oh/hrl/smin.asc.gz",
        "ok",
        "residual water content, clipped, HRAP units",
    ),
    # Gone or unreachable: listed so a re-check, or a mirror, is easy to add.
    Item(
        "precipitation",
        "pcp/<yyyy>_<q>.tar",
        "ftp://hydrology.nws.noaa.gov/pub/dmip2/pcp/1996_1.tar",
        "unreachable",
        "quarterly tar archives of hourly xmrg files, 1995_4 to 2006_3; FTP times out",
    ),
    Item(
        "dem",
        "blue_dem.asc.gz",
        "http://www.weather.gov/oh/hrl/dmip/2/data/blue_dem.asc.gz",
        "gone",
        "and illinois_dem; HTTP 404",
    ),
    Item(
        "dem",
        "11110103.asc.gz",
        "http://www.weather.gov/ohd_files/data/dmip/dem/11110103.asc.gz",
        "gone",
        "HUC-8 DEMs and flow directions (…fd.asc.gz, abhrapfd); HTTP 404",
    ),
    Item(
        "boundaries",
        "okbndgeo.tar.gz",
        f"{BASE}/source/owp/oh/hrl/okbndgeo.tar.gz",
        "gone",
        "basin boundaries; HTTP 404",
    ),
    Item(
        "soil",
        "abregtxt_<depth>.asc",
        "http://www.weather.gov/ohd_files/data/dmip/soil/abregtxt_005.asc",
        "gone",
        "30 arc-second STATSGO layers for the Oklahoma basins; same server as the DEMs",
    ),
]


def items(groups: list[str] | None = None, status: str | None = "ok") -> list[Item]:
    out = [i for i in ITEMS if status is None or i.status == status]
    if groups:
        out = [i for i in out if i.group in groups]
    return out


def download(
    folder: str | Path,
    groups: list[str] | None = None,
    retries: int = 2,
    timeout: float = 60.0,
    force: bool = False,
) -> dict:
    """Download the working items into ``folder/<group>/``; write ``download.json``."""
    folder = Path(folder)
    results = []
    for item in items(groups):
        target = folder / item.group / item.name
        plain = target.with_suffix("") if target.suffix == ".gz" else target
        existing = target if target.exists() else plain if plain.exists() else None
        if existing is not None and not force:
            target = existing
            results.append({**asdict(item), "result": "kept", "bytes": target.stat().st_size})
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        outcome: dict = {}
        for attempt in range(retries + 1):
            try:
                req = urllib.request.Request(item.url, headers={"User-Agent": "rffm-data-pipeline"})
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    data = resp.read()
                if target.suffix == ".gz" and data[:2] != b"\x1f\x8b":
                    # weather.gov serves some .gz files already decompressed
                    target = target.with_suffix("")
                target.write_bytes(data)
                outcome = {"result": "downloaded", "bytes": len(data), "file": str(target)}
                break
            except urllib.error.HTTPError as exc:
                outcome = {"result": f"HTTP {exc.code}"}
                if exc.code in (403, 404):
                    break
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                outcome = {"result": f"failed: {exc}"}
            time.sleep(2 * (attempt + 1))
        results.append({**asdict(item), **outcome})
    report = {"items": results}
    (folder / "download.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
