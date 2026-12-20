# DMIP2 Oklahoma import

`rffm-maps dmip2` reads the data of the second Distributed Model Intercomparison
Project (NWS Office of Water Prediction) for the Oklahoma basins and writes them in the
raw formats this pipeline already takes: series CSV and station layers for
[`rffm-maps forcing`](forcing.md), ESRI ASCII grids for
[`rffm-maps prepare`](map-preparation.md). Those two stages then produce the WetSpa
inputs of rffm-wetspa `docs/io-spec.md`. Basins, gauges and periods are in
[data-inventory.md](data-inventory.md#test-basin-dmip2-oklahoma).

```
.q01 streamflow  ──► dmip2 streamflow ──► q.csv (wide) ─────────────────────┐
xmrg (.tar, .Z)  ──► dmip2 precip ─────► precip_hrap.csv + stations_hrap ──► forcing ──► P.txt, Q_*.txt
STATSGO texture  ──► dmip2 soil ───────► soil.asc (+ .prj) ──► prepare ──► soil maps
DEM, flow dirs   ──► (from Ali's thesis data, see below) ──► prepare
```

## Where the data are (checked 2026-12-20)

`rffm-maps dmip2 sources` prints this list from `src/rffm_data_pipeline/dmip2/catalogue.py`.
The links were tested from a residential connection; weather.gov answers HTTP 403 to
some cloud networks, including the Claude build containers.

| Data | Link on the DMIP2 pages | State |
|---|---|---|
| Hourly streamflow, m³/s: talo2, wtto2, sloa4 (`isiloam`), eldo2, tifm7, bluo2 | `https://www.weather.gov/source/owp/oh/hrl/<gauge>.q01.gz` | **works**; 1995-10-01 to 2002-09-30 only (warm-up and calibration). No files for the other interior gauges |
| STATSGO texture on the HRAP grid (`stxt`, `stxtclip`), saturated and residual water content (`smax`, `smin`) | `https://www.weather.gov/source/owp/oh/hrl/*.asc.gz` | **works** (served uncompressed despite the `.gz`) |
| Hourly multisensor precipitation, quarterly tar archives of `xmrg` files | `ftp://hydrology.nws.noaa.gov/pub/dmip2/pcp/` | **unreachable**: the FTP server times out, HTTPS on the same host too |
| DEMs, flow directions (HUC-8 30 m, 400 m, HRAP) | `http://www.weather.gov/ohd_files/data/dmip/dem/…`, `…/oh/hrl/dmip/2/data/…` | **gone**, HTTP 404 |
| Basin boundaries | `https://www.weather.gov/source/owp/oh/hrl/okbndgeo.tar.gz` | **gone**, HTTP 404 |
| 30 arc-second STATSGO layers for the Oklahoma basins | `http://www.weather.gov/ohd_files/data/dmip/soil/abregtxt_*.asc` | **gone**, HTTP 404 |
| Vegetation, SSURGO, evaporation | pages have no download links any more | — |

No public mirror of the precipitation archives or the DEMs was found. They come from
the DMIP2 data used in Ali's PhD thesis (VUB, 2012), kept outside git. For the
verification period (2002-10 to 2006-09) the streamflow can come from the same source,
or from USGS (instantaneous values online start around 2007, daily values earlier).

```bash
rffm-maps dmip2 download dmip2-data/raw            # streamflow and soil; writes download.json
```

## Streamflow

```bash
rffm-maps dmip2 streamflow dmip2-data/raw/streamflow/*.q01 -o dmip2-data/series/q.csv
```

A `.q01` file holds one value per UTC hour, at the end of the hour (`hour 24` is
midnight of the next day), in m³/s, `-999` missing. The output is the `wide` layout of
`rffm-maps forcing`, `time` the end of the hour, missing values empty:

```toml
[[forcing.discharge]]
name = "talo2"
series = "series/q.csv"
layout = "wide"
station = "talo2"
timestamp = "end"
```

With the 2026-12 files: 61 368 hours per gauge, 496 (sloa4) to 2 217 (eldo2) missing.

## Precipitation

```bash
rffm-maps dmip2 precip thesis/dmip2/pcp/*.tar -o dmip2-data/precip --basin illinois \
    --start 1995-10-01T01:00 --end 2002-10-01T00:00
```

Sources can be quarterly tar archives (read in place), folders, or single `xmrg`
files, compressed (`.Z`, read without external tools; `.gz`) or not. The file name
`xmrgMMDDYYYYHHz` is the end of the hour in UTC. The window is one of

* `--basin illinois` (Illinois River, Baron Fork and Elk River) or `--basin blue`:
  approximate boxes with a margin, to be checked against the basin boundaries;
* `--bbox lon_min,lat_min,lon_max,lat_max`;
* `--hrap-window x0,y0,x1,y1`, HRAP cells, inclusive.

Each HRAP cell becomes a station `h<x>_<y>` at its centre. Outputs:

* `precip_hrap.csv`: `wide` layout, mm per hour, empty where the cell or the hour is
  missing;
* `stations_hrap.geojson`: `ID`, `NR1` (the station-table column), `hrap_x`, `hrap_y`,
  `lon`, `lat`; coordinates in HRAP metres (below), or degrees with `--lonlat`;
* `precip_hrap.json`: hours read, hours missing, unreadable files.

The Thiessen polygons of the cell centres are the HRAP cells, so the `thiessen_p.asc`
that `rffm-maps prepare` makes from `stations_hrap.geojson` gives every model cell the
precipitation of the HRAP cell it lies in. With model cells much smaller than 4 km this
is the area-weighted (conservative) transfer that gap 6 of the inventory asks for. The
`--basin illinois` window has 1 927 cells; once the boundaries are known, a tighter
`--hrap-window` keeps the tables small.

## Soils

```bash
rffm-maps dmip2 soil dmip2-data/raw/soil/stxt.asc -o dmip2-data/maps/soil.asc --basin illinois
```

The DMIP2 texture codes 1-12 are the twelve USDA classes in the order of the WetSpa
soil table (`soil_remap.csv`), so they are kept as they are. 13 organic, 14 water,
15 bedrock, 16 other and 0 no data have no WetSpa class and become nodata; the command
lists how many cells each code has. `stxtclip` covers only the DMIP2 soil-moisture
area and misses the eastern part of the Illinois window; the command warns, and the
CONUS grid `stxt` covers it (the two agree cell for cell where they overlap). With the
2026-12 files: Illinois window 1 446 silt loam, 457 sandy loam, 21 loam,
3 silty clay loam cells; Blue window mostly sandy loam, loam, silt loam and clay.

## The HRAP grid

The precipitation and the HRAP soil grids are on the HRAP grid: a polar stereographic
projection of a sphere of radius 6 371.2 km, true at 60° N, vertical meridian 105° W,
one unit = 4.7625 km at 60° N (about 4 km over Oklahoma), North Pole at HRAP
(401, 1601). HRAP coordinates are cell corners. The importer writes HRAP grids in
"HRAP metres", `x = (hrap_x - 401) * 4762.5`, which is the ordinary CRS

```
+proj=stere +lat_0=90 +lat_ts=60 +lon_0=-105 +x_0=0 +y_0=0 +a=6371200 +b=6371200 +units=m
```

with a `.prj` next to each grid, so GDAL and QGIS can reproject them onto the model
grid. The model grid's own CRS comes with the DEM.

## Python

```python
from rffm_data_pipeline.dmip2 import read_q01, read_xmrg, lonlat_to_hrap

q = read_q01("talo2.q01")  # q.times (datetime64[h], end of hour), q.values (m³/s)
g = read_xmrg("xmrg0829200419z.Z")  # g.xor, g.yor, g.data (mm, south row first)
g.window(614, 337, 654, 383)  # HRAP cells x 614..654, y 337..383
```
