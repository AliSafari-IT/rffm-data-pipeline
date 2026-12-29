# DMIP2 Oklahoma import

The DMIP2 precipitation archives, DEMs and boundaries are no longer online, and the
thesis copy could not be found (December 2026). The same basins and periods are
therefore built from public sources, all hourly (see [Public data](#public-data-for-the-dmip2-basins)):
AORC precipitation and temperature, USGS discharge, NLDI basin boundaries and the
3DEP DEM. The readers for the original DMIP2 files stay, for anyone who has them.

`rffm-maps dmip2` reads the data of the second Distributed Model Intercomparison
Project (NWS Office of Water Prediction) for the Oklahoma basins and writes them in the
raw formats this pipeline already takes: series CSV and station layers for
[`rffm-maps forcing`](forcing.md), ESRI ASCII grids for
[`rffm-maps prepare`](map-preparation.md). Those two stages then produce the WetSpa
inputs of rffm-wetspa (WetSpa docs, `io-spec.md`). Basins, gauges and periods are in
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

No public mirror of the precipitation archives or the DEMs was found, and the thesis
copy is lost, so these inputs come from the public sources below.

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
  `lon`, `lat`; coordinates in HRAP metres (below), or degrees with `--lonlat`. The
  HRAP layer names its CRS in a GeoJSON `crs` member, so `rffm-maps prepare` projects
  the points onto the model grid;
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

## Public data for the DMIP2 basins

| Input | Source | Command |
|---|---|---|
| Precipitation, air temperature | NOAA AORC v1.1, hourly 1 km, 1979–, Zarr on AWS (`noaa-nws-aorc-v1-1-1km`), averaged onto the HRAP cells | `rffm-maps dmip2 aorc` |
| Discharge | USGS NWIS instantaneous values (from 1990-10 at the DMIP2 outlets), hourly means | `rffm-maps dmip2 usgs` |
| Basin boundaries | USGS NLDI (`api.water.usgs.gov/nldi`) | `rffm-maps dmip2 boundary` |
| DEM | USGS 3DEP 1 arc-second tiles on AWS (`prd-tnm`) | `rffm-maps dmip2 dem` |
| Soil, 0 to 100 cm (recommended) | USDA STATSGO2, 1:250 000, Soil Data Access (`sdmdataaccess.sc.egov.usda.gov`) | `rffm-maps dmip2 statsgo` |
| Soil, 4 km grid | DMIP2 STATSGO grids (above) | `rffm-maps dmip2 soil` |
| Soil, detailed | USDA SSURGO, 1:24 000, Soil Data Access (`sdmdataaccess.sc.egov.usda.gov`) | `rffm-maps dmip2 ssurgo` |

AWS (AORC, 3DEP) is reachable from anywhere, including the cloud build containers.
NWIS and NLDI refuse some cloud networks; run those two from a normal connection, or
download the responses and read them with `--rdb-dir`.

```bash
G="talo2 sloa4 eldo2 tifm7 bluo2 wtto2 savoy knso2 peach dutch caves elmsp sprin wsilo powel lanag connr"
P="--start 1995-10-01T01:00 --end 2006-10-01T00:00"     # warm-up to end of verification
rffm-maps dmip2 boundary $G -o dmip2-data/boundaries
rffm-maps dmip2 usgs $G -o dmip2-data/series/q.csv $P --raw-dir dmip2-data/raw/usgs
rffm-maps dmip2 aorc -o dmip2-data/forcing/talo2 --boundary dmip2-data/boundaries/talo2.geojson $P
rffm-maps dmip2 dem -o dmip2-data/dem --boundary dmip2-data/boundaries/talo2.geojson
```

**AORC.** Each AORC cell (1/120°) whose centre lies in an HRAP cell counts towards
that cell's mean, about 24 AORC cells per HRAP cell over Oklahoma. With `--boundary`
only the HRAP cells that overlap the basin are written. The outputs have the same
layout as the DMIP2 precipitation (`precip_hrap.csv`, `stations_hrap.geojson`), plus
`temperature_hrap.csv` (°C) for temperature-based PET, and `aorc.json`. AORC `time`
is the end of the hour, like the DMIP2 files. Reading needs zstd:
`pip install 'rffm-data-pipeline[aorc]'` (or Python 3.14).

**USGS.** The hourly value at `t` is the mean of the readings in `(t - 1 h, t]`,
converted from ft³/s and from local time (`tz_cd`) to UTC; readings flagged `Ice`,
`Eqp` and the like are dropped.

**Boundaries.** The NLDI basins agree with the DMIP2 areas within 2 % (talo2
2 460 km² vs 2 484, eldo2 808 vs 795, tifm7 2 222 vs 2 258, bluo2 1 239 vs 1 233,
sloa4 1 472 vs 1 489, wtto2 1 636 vs 1 645). HRAP cells overlapping each basin: talo2
194, eldo2 76, tifm7 172, bluo2 116.

**STATSGO, 0 to 100 cm (recommended).** The general soil map of the United States, from USDA
Soil Data Access:

```bash
rffm-maps dmip2 statsgo -o dmip2-data/statsgo/eldo2 --forcing dmip2-data/forcing/eldo2
rffm-maps dmip2 project eldo2 ... --soil dmip2-data/statsgo/eldo2    # --soil-depth 100 (cm)
```

Each map unit gets its dominant texture class: the class with the most thickness between 0 and
`--soil-depth` cm times component share. With this map the thesis drainage equation,
`drainage_exponent = "brooks_corey"`, reaches the published class in 5 of 10 results, more than
with SSURGO or the 4 km grid. `rffm-maps package` sets that equation for hourly basins
([package.md](package.md)). The map agrees with the one those tests used on 99.9 % of the cells
of talo2, eldo2 and bluo2.

**SSURGO.** The detailed soil survey:

```bash
rffm-maps dmip2 ssurgo -o dmip2-data/ssurgo/eldo2 --forcing dmip2-data/forcing/eldo2
rffm-maps dmip2 project eldo2 ... --soil dmip2-data/ssurgo/eldo2     # --soil-depth 100 (cm)
```

The first command writes the map unit polygons (`polygons.csv.gz`, outlines simplified to
about 20 m) and the sand and clay of their soil horizons (`horizons.csv`). `dmip2 project`
averages sand and clay from 0 to `--soil-depth` cm for each soil component, then over the
components of the map unit by their share, and takes the USDA texture class of the result.
Map units without texture (water, rock, quarries), under 2 % of each basin, get the class of
the nearest cell. The default depth, 100 cm, is close to the root depths of the model (0.8 m
for most grassland, 1 m for forest). Rock fragments, common in Ozark soils, are not in the
texture. Share of each basin, %:

| Class | talo2 | sloa4 | eldo2 | tifm7 | bluo2 |
|---|---|---|---|---|---|
| silt loam | 65 | 61 | 58 | 49 | 8 |
| silty clay loam | 13 | 14 | 8 | 42 | 13 |
| clay loam | 9 | 11 | 15 | 3 | 34 |
| clay | 3 | 4 | 2 | 1 | 13 |
| other | 9 | 11 | 18 | 5 | 33 |

What the soil map changes in the WetSpa scores is in `dmip2.md` of the WetSpa docs.
The 4 km STATSGO grid stays the soil map of the test basins stored there.

**Results (December 2026, 1995-10-01 to 2006-09-30, 96 432 hours).** AORC: no
missing hours; mean precipitation talo2 1 149 mm/yr, eldo2 1 204, tifm7 1 072,
bluo2 942; mean air temperature 13.6-16.4 °C. USGS: the six gauges that also have
DMIP2 `.q01` files agree with them hour by hour over 1995-10 to 2002-09 (correlation
0.999-1.000, mean flows within 0.2 %), which checks the time-zone and hour handling.
Missing hours: outlets 0.7-6.5 %; several interior gauges start late (peach, caves,
powel, lanag, connr: NWIS records begin 2000-2003), so they only serve the
verification period.

**Difference from the thesis.** AORC is a different precipitation analysis (gauge-
and radar-based, made for calibrating the National Water Model) from the DMIP2 ABRFC
multisensor grids, so simulations will not reproduce the thesis numbers exactly;
basins, gauges and periods are the same.

## A project per basin

`rffm-maps dmip2 project` puts the public data of one parent basin together as a
map-preparation project, so the usual chain runs on it unchanged:

```bash
F=dmip2-data/forcing/eldo2                                   # rffm-maps dmip2 aorc --boundary ...
rffm-maps dmip2 dem -o dmip2-data/dem --forcing $F          # 3DEP tiles over the basin's HRAP cells
rffm-maps dmip2 landcover -o dmip2-data/landcover --forcing $F   # ESA WorldCover 2021 tiles
rffm-maps dmip2 statsgo -o dmip2-data/statsgo/eldo2 --forcing $F   # USDA soil map, 0-100 cm
rffm-maps dmip2 project eldo2 -o projects/eldo2 --forcing $F \
    --discharge dmip2-data/series/q.csv.gz --dem dmip2-data/dem \
    --landcover dmip2-data/landcover --soil dmip2-data/statsgo/eldo2
rffm-maps prepare projects/eldo2 && rffm-maps forcing projects/eldo2
rffm-maps status projects/eldo2 && rffm-maps package projects/eldo2 -o runs/eldo2
```

| Project file | From |
|---|---|
| `data/elevation.asc` | 3DEP 1" DEM, block mean on a `--cell` (default 100 m) grid in NAD83 / UTM of the outlet (zone 15, Blue River zone 14), over the basin's HRAP cells plus a margin |
| `data/landuse.asc` | WorldCover 2021, most common class per cell, as IGBP classes: tree cover → 4 deciduous broadleaf forest (the Ozark oak-hickory forest), grassland and pasture → 10, cropland → 12, built-up → 13, water → 17, wetland → 11, bare → 16 (the ready translation table `worldcover`) |
| `data/soil.asc` | With a `dmip2 statsgo` or `ssurgo` folder as `--soil`: the texture of the map unit over 0 to 100 cm. With the grid `stxt.asc`: the texture of the 4 km HRAP cell each model cell lies in (`rffm-maps dmip2 soil`) |
| `stations/hrap_cells.geojson` | the HRAP cells of `dmip2 aorc`, in HRAP metres with their `crs`, projected by `prepare` |
| `stations/gauges.geojson` | interior gauges inside the grid (NWIS site coordinates), where links end |
| `stations/pet.geojson` | one PET station for the basin (not with `--pet oudin`) |
| `series/` | AORC precipitation and temperature, USGS discharge, copied as they are (`.gz` is read directly); `pet.csv`, below |
| `maps.toml` | outlet at the NWIS site, streams from 1 km², subbasins from 10 km², hourly steps over the whole AORC period, PET, one `[[forcing.discharge]]` per gauge with a series (interior ones with their DMIP2 `area_km2`), `[package.gauges]` locations |
| `project.json` | grid, CRS, tiles used, land-use and soil class counts |

**PET.** The default `--pet fws` is the free water surface evaporation of DMIP2 itself:
twelve mean monthly values per basin, still online on the
[DMIP2 evaporation page](https://www.weather.gov/owp/oh_hrl_dmip_2_evap) and kept in
`FWS_MM_DAY`. The WetSpa parameters published for these basins were calibrated with it, so
runs with those parameters need it. Each hour gets 1/24 of the mean day of its month. sloa4 has no
values of its own and uses those of wtto2, just downstream. `--pet oudin` computes PET from
the AORC temperature instead, which follows the weather of each day but is a different
quantity:

| mm/yr | talo2 | sloa4 | eldo2 | tifm7 | bluo2 |
|---|---|---|---|---|---|
| `fws` | 1 066 | 1 046 | 1 085 | 1 066 | 1 345 |
| `oudin` | 951 | 951 | 953 | 921 | 1 061 |

Interior gauges per basin (`INTERIOR`): talo2 wtto2, sloa4, savoy, elmsp, caves,
knso2, sprin, wsilo; eldo2 dutch, peach; tifm7 powel, lanag; bluo2 connr.

**Results (December 2026, 100 m cells, 1995-10 to 2006-09).** The catchments
delineated from the 3DEP DEM at the NWIS outlets: talo2 2 464 km² (DMIP2 2 484), eldo2
808 (795), tifm7 2 204 (2 258), bluo2 1 237 (1 233), with 143, 48, 133 and 72
subbasins. Water balance over the period with Q: Q/P 0.28 talo2, 0.29 eldo2, 0.24
tifm7, 0.19 bluo2. `rffm-maps status` warns that the forcing window is not inside the
common period of all series, because of the interior gauges that start late (above),
and about `flatline` precipitation: AORC holds about 14 runs of 24 equal hourly values
(0.1-0.4 mm) per cell over the 11 years, light days spread evenly over the day; they
are flagged, not removed. AORC temperature misses one day (1996-05-12) in most cells;
`nearest` fills it.

## Python

```python
from rffm_data_pipeline.dmip2 import read_q01, read_xmrg, lonlat_to_hrap

q = read_q01("talo2.q01")  # q.times (datetime64[h], end of hour), q.values (m³/s)
g = read_xmrg("xmrg0829200419z.Z")  # g.xor, g.yor, g.data (mm, south row first)
g.window(614, 337, 654, 383)  # HRAP cells x 614..654, y 337..383
```
