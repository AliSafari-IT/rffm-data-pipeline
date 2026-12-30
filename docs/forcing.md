# Forcing tables

The second half of WetSpa's inputs: the station tables `P.txt`, `PET.txt`, `T.txt` and
the observed discharge `Q.txt`, built from raw station series. The format is the one of
rffm-wetspa [`io-spec.md`](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/io-spec.md),
*Station tables*:

```
year	month	day	hour	1	2	3
2001	1	1	0	0	0	0
2001	1	2	0	9	6.5	5.7
```

one row per model step, then one column per station: column `k` is the station whose
Thiessen cells hold `k` (`thiessen_p.asc`, `thiessen_e.asc`, `thiessen_t.asc` from the
[map preparation](map-preparation.md)). P and PET are totals per step (mm), T a mean
(°C), Q a mean (m³/s; `-999` where missing).

```
raw series ──► read (4 layouts) ──► aggregate to dt ──► fill gaps ──► check ──► P.txt …
station layer (ID → NR1 column) ─┘                                    │
thiessen_*.asc ───────────────────────────────────────────────────────┘    forcing.json
```

No GIS is needed: the stage runs on the host as well as in the Docker image.

## Quick start

```bash
rffm-maps forcing examples/synthetic -o out/forcing
```

The synthetic project carries a month of series in every layout, with gaps (see
[examples/synthetic/series](../examples/synthetic/series)). Python:

```python
from rffm_data_pipeline.forcing import build_forcing

result = build_forcing("path/to/project")  # reads the [forcing] section of maps.toml
result.tables["P.txt"], result.report["tables"]["P.txt"]["columns"]
```

## Configuration (`[forcing]` in `maps.toml`)

```toml
[forcing]
dt_hours = 24              # model step, whole hours (default: [project] dt_hours)
start = "2001-01-01"       # start of the first step
end = "2001-12-31"         # start of the last step; without a time: that whole day
label = "start"            # rows dated by the start of their step (as the legacy tables), or "end"
output_dir = "forcing"

[forcing.precipitation]    # P.txt; [forcing.pet] → PET.txt; [forcing.temperature] → T.txt
series = "series/precip_hourly.csv"
layout = "long"

[[forcing.discharge]]      # Q.txt; further gauges → Q_<name>.txt
name = "outlet"
series = "series/discharge_hourly.csv"
layout = "wide"
station = "Q_outlet"
```

Options of a table (all but `series` optional):

| key | default | meaning |
|---|---|---|
| `series` | — | file, or folder for `layout = "files"` |
| `layout` | `"long"` | `long`: `station, time, value` rows; `wide`: a time column and one column per station id; `files`: `<id>.csv` per station; `wetspa`: a WetSpa table (columns by position) |
| `stations` | `[inputs.stations]` `p`, `e`, `t` | the station layer of the Thiessen grid (GeoJSON, Shapefile, CSV `id,nr1,x,y`, or any OGR format in the Docker image) |
| `id_field`, `column_field` | `"ID"`, `"NR1"` | station id (as in the series) and table column |
| `timestamp` | `"auto"` | a raw value covers the interval ending (`"end"`) or starting (`"start"`) at its time; `auto`: dates (daily values at midnight) name their own day, anything else is stamped at the end |
| `interval_hours` | most common spacing | raw interval |
| `scale` | `1.0` | unit factor, e.g. `0.1` for tenths of mm |
| `missing_values` | `[]` | numbers meaning missing (empty, `NA`, `NaN` always are) |
| `time_column`, `time_format` | `time`, `datetime`, `date` or `timestamp`; ISO 8601 | or `year, month, day[, hour[, minute]]` columns; `time_format` for `strptime` |
| `station_column`, `value_column` | `"station"`, `"value"` | layout `long` |
| `min_coverage` | `1.0` | share of raw values a mean (T, Q) step needs |
| `fill` | P `["nearest"]`; PET, T `["interpolate", "nearest"]` | gap filling, in order: `interpolate` (linear, gaps up to `max_gap_steps`), `nearest` (value of the nearest station with data at that step), `zero` |
| `max_gap_steps` | `3` | |
| `time_shift_hours` | `0` | added to the raw times (see Time zones) |
| `qc` | defaults below | QC thresholds and actions (see Quality control) |
| `decimals` | P, PET, Q `3`; T `2` | |
| `file` | `P.txt` … | output file name |
| `method`, `latitude`, `latitude_field`, `tmin_series`, `tmax_series`, `factor` | — | PET computed from temperature (`[forcing.pet]` only, see below) |

## IDW grids (instead of Thiessen)

A station table can also be interpolated onto the model grid by inverse distance
weighting, as an alternative to the Thiessen grids:

```toml
[forcing.precipitation.idw]   # also [forcing.pet.idw], [forcing.temperature.idw]
power = 2                     # weight 1/d^power (default 2)
radius = 30000                # map units; only stations this close (default: all)
max_stations = 8              # of those, the nearest N (default: all)
# grid = "maps/mask.asc"      model grid (default: mask.asc of the map preparation)
# file = "P_idw.bsq"          default: <table>_idw.bsq
```

The station table is written as before; the grids come from its filled values, so they
agree with it step by step. A cell on a station takes that station's value; a cell with
no station within `radius` takes its nearest station. The cells are those of `grid`: its
non-NODATA cells, or the cells holding 1 when it is a 0/1 mask. Weights depend only on the
geometry, so each station has a fixed share of the areal mean.

Output: `P_idw.bsq` and `P_idw.hdr`, an ESRI band-sequential file with one band per
table row: float32, little-endian, north row first, `-9999` outside the grid's cells.
GDAL and QGIS open it (EHdr driver), Python with
`rffm_data_pipeline.forcing.idw.read_gridded`, Fortran with `access='stream'`. It is the
proposed gridded forcing input of rffm-wetspa
[#7](https://github.com/AliSafari-IT/rffm-wetspa/issues/7). The file holds steps × rows ×
columns × 4 bytes (a 100 × 100 grid over ten hourly years: 3.5 GB).

`forcing.json` records under `tables.P.txt.idw` the grid, cells, options, the number of
cells left to their nearest station, `station_shares` (each station's share of the areal
mean) beside `thiessen_shares` when `thiessen_p.asc` is on the same grid, and the areal
mean (and mean per year for P and PET), for comparing IDW with Thiessen.

## PET from air temperature

Where a catchment has temperature records but no PET series, `PET.txt` can be computed:

```toml
[forcing.pet]
method = "hargreaves"            # hargreaves | oudin | hamon
series = "series/temperature"    # air temperature, °C, any layout and interval
layout = "files"
latitude = 50.8                  # degrees north (negative south), or:
# latitude_field = "LAT"         per station, from the station layer
# tmin_series = "series/tmin"    daily minimum and maximum (hargreaves); then
# tmax_series = "series/tmax"    'series' is optional
# factor = 1.0                   calibration factor on the result
```

| method | temperatures | formula (mm/day) |
|---|---|---|
| `hargreaves` | daily minimum and maximum | Hargreaves–Samani, FAO-56 eq. 52: 0.0023 (T + 17.8) √(Tmax − Tmin) · 0.408 Ra |
| `oudin` | daily mean | Oudin et al. (2005): Ra / (λρ) · (T + 5) / 100, 0 below −5 °C |
| `hamon` | daily mean | Hamon (1963) as in Lu et al. (2005): 0.1651 (N/12) ρsat · 1.2 |

Ra (extraterrestrial radiation) and N (day length) come from the latitude and the day
of year (FAO-56 eqs. 21–25, 34). Daily temperatures are the mean of the raw values of
each day (with `min_coverage`). For `hargreaves` they are also the day's minimum and
maximum, unless `tmin_series` and `tmax_series` give these; daily means alone give no
range and are refused. The minimum and maximum of hourly or 3-hourly values understate
the true range, so prefer measured daily extremes.

Daily PET is spread evenly over sub-daily model steps or summed into multi-day steps,
which must start at midnight. A missing temperature makes that day's PET missing, and the
table's `fill` rules apply as for measured PET. `forcing.json` records the method,
latitude, factor, mean temperature and mean daily range per station. Temperature-based
PET is a fallback: calibrate `factor` against Penman–Monteith or pan data where
available.

Discharge tables take the same reading options plus `name` and `station` (the gauge's
series id; not needed when the file holds one series). Their gaps are not filled:
WetSpa reads negative observed values as missing.

## Quality control

Every raw series is checked as it is read, station by station, before aggregation.
`forcing.json` holds the results per table and station (`qc`, `gaps`, `qc_warnings`),
and `qc-report.md` sums them up in a table per file, with the first times found per
check.

| Check | What it finds | Default action |
|---|---|---|
| **invalid** | Values outside the physical range: negative P, PET or Q; P above the world-record envelope 422·D^0.475 mm for its interval D (h), e.g. 422 mm in an hour, 1,909 mm in a day; PET above 25 mm/day (2 mm/h sub-daily); T outside −60…60 °C | removed (made missing), so the `fill` rules apply |
| **outlier** (P) | A value above 5 × the station's 99th percentile of wet values (needs 20 wet values) | reported |
| **spike** (T) | A value more than 10 °C away from both neighbours, in the same direction | reported |
| **flatline** | The same value for 24 h or more (T; P, not counting dry spells), 240 h or more (Q) | reported |
| **irregular intervals** | Time steps that are not a multiple of the series' interval | reported |
| **gaps** | Missing model steps per station before filling: count, number of gaps, longest gap and its start | reported |
| **units** | Mean annual P outside 100–4,000 mm, PET outside 100–3,000 mm; mean T outside −25…35 °C, with a hint for tenths of mm or kelvin | warning |
| **neighbours** (P) | A station whose best correlation with any other station (at the model step, over at least 30 common steps) is below 0.4: a wrong location, timing or unit | warning |

Computed PET is checked as the temperatures it comes from; the table checks are those
of PET. Negative values in a WetSpa discharge table (layout `wetspa`) mark missing
values and are read as missing, not as invalid. Warnings are also printed by
`rffm-maps forcing` and logged.

Each table can change the thresholds and actions with an inline `qc` table:

```toml
[forcing.qc]
report = "qc-report.md"   # false: no Markdown report
enabled = true            # false: no QC, unless a table sets qc = { enabled = true }

[forcing.precipitation]
series = "series/precip_hourly.csv"
qc = { outlier_factor = 8, suspect = "remove", annual_range = [300, 1500] }
```

| `qc` key | meaning |
|---|---|
| `enabled` | run the checks for this table |
| `min`, `max` | valid range of a raw value (`max` default depends on the variable and interval) |
| `invalid` | `remove` (default) or `keep` |
| `suspect` | `flag` (default) or `remove` |
| `outlier_factor`, `spike`, `flatline_hours`, `flatline_zero` | thresholds of the suspect checks; unset disables a check |
| `annual_range`, `mean_range` | plausible mean annual total (P, PET, mm) or mean (T) |
| `min_correlation` | neighbour check (P) |

The thresholds are first screens, not proof: look at what they flag before removing
suspect values, and tighten them for a basin once its climate is known.

## Water balance

For every discharge table, Q (m³/s, step mean) is turned into a depth over the gauge's
catchment, `Q [mm/step] = Q · dt [s] / A [m²] · 1000`, and set against the catchment's
P and PET. Per calendar year (by the start of a step) and for the whole period,
`forcing.json` (`water_balance`, per Q file) and `qc-report.md` (*Water balance*) give
P, PET and Q in mm, the runoff ratio Q/P, P − Q, and (P − Q)/PET. All sums run over the
steps where Q is known, so that gaps in Q do not lower the ratio.

The catchment:

| `[[forcing.discharge]]` key | meaning |
|---|---|
| `catchment` | a grid of the catchment: its valid, non-zero cells; default for the first gauge: `mask.asc` of the map preparation (`[project] output_dir`) |
| `catchment_ids` | only the cells with these values, e.g. the `watershed.asc` subcatchments upstream of an interior gauge |
| `area_km2` | the area, e.g. the agency's published one; wins over the grid's for the area |

P and PET over the catchment are the station columns weighted by their Thiessen cells
inside it (`thiessen_p.asc`, `thiessen_e.asc` on the same grid), else the plain mean of
the stations. A gauge without a catchment is reported as not computed.

Warnings, for years where Q covers at least `balance_min_coverage` of the steps:
Q > P (a wrong area, wrong Q units or missing precipitation), and a runoff ratio outside
`runoff_ratio`. (P − Q)/PET above 1 over several years is worth a look too: the
catchment loses more water than it can evaporate (groundwater export, a too large area
or too much rain), though a single year can also be storage change.

```toml
[forcing.qc]
balance = true                 # false: no water balance
runoff_ratio = [0.05, 0.9]     # plausible yearly Q/P
balance_min_coverage = 0.8     # share of steps with Q a year needs to be checked

[[forcing.discharge]]
name = "tifm7"
series = "series/q.csv"
layout = "wide"
station = "tifm7"
area_km2 = 2222                # NLDI basin; or catchment = "maps/mask.asc"
```

DMIP2 basins with the public data (AORC P, Hamon PET at 36° N, USGS Q, NLDI areas),
water years 1995-10 to 2006-09, daily steps: runoff ratios eldo2 0.29, talo2 0.28,
tifm7 0.24, bluo2 0.19, every year inside 0.05–0.9, (P − Q)/PET 0.64–0.81.

## Time zones

Times are read as they are written; the pipeline does not convert time zones or
daylight saving. A series in another time zone than the model is moved with
`time_shift_hours`, added to its times: for example `-1` for a series in UTC+1 when the
model runs in UTC, as the DMIP2 basins do. Hourly series logged in local time with
daylight saving show a repeated hour (rejected as a repeated time) and a missing hour
(a one-step gap): convert them to standard time first.

## Rules

- **Aggregation.** A step is the sum (P, PET) or mean (T, Q) of the raw values whose
  interval lies in it. A sum needs every raw value of the step; a mean needs
  `min_coverage` of them. Raw intervals must divide the model step and line up with it;
  coarser series are not disaggregated. Times are as written, moved by
  `time_shift_hours` (see Time zones).
- **Stations.** Every station of the layer needs a series; the columns must run 1..N.
  Series without a station in the layer are reported (`unused_series`) and ignored.
- **Gaps.** After filling, any missing value is an error naming the station and step:
  WetSpa has no missing-value code for P, PET and T.
- **Thiessen check.** When the project's maps folder (`[project] output_dir`) holds
  `thiessen_<p|e|t>.asc`, every station column the grid uses must be in the table.
- **Water balance.** See above; `rffm-maps forcing` prints its warnings with the QC ones.
- **Report.** `forcing.json` lists per table and station the raw interval, raw values,
  complete steps, values filled per method, totals, means per year, minimum and maximum,
  plus the SHA-256 of each series file, and the QC results.

## Validation

- **Tests and CI** cover the readers, the aggregation, the gap filling and the tables,
  and build the synthetic project's tables. CI checks them against the Thiessen grids
  that the map preparation produces.
- **Basin P1** (local, private): `python regression/forcing_project1.py PROJECT1_DIR OUT`.
  Basin P1 keeps no raw series, only its WetSpa tables. The script rebuilds them from
  the tables themselves, and from long and wide CSV files written with the stations' ids,
  then compares the results with the originals and checks the columns against
  `ArcView/Ascii/thiessen_*.asc`.
