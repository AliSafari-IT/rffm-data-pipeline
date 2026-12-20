# Forcing tables

The second half of WetSpa's inputs: the station tables `P.txt`, `PET.txt`, `T.txt` and
the observed discharge `Q.txt`, built from raw station series. The format is the one of
rffm-wetspa [`docs/io-spec.md`](https://github.com/AliSafari-IT/rffm-wetspa/blob/main/docs/io-spec.md),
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
dt_hours = 24              # model step, whole hours
start = "2001-01-01"       # start of the first step
end = "2001-12-31"         # start of the last step (inclusive)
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
| `decimals` | P, PET, Q `3`; T `2` | |
| `file` | `P.txt` … | output file name |
| `method`, `latitude`, `latitude_field`, `tmin_series`, `tmax_series`, `factor` | — | PET computed from temperature (`[forcing.pet]` only, see below) |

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

## Rules

- **Aggregation.** A step is the sum (P, PET) or mean (T, Q) of the raw values whose
  interval lies in it. A sum needs every raw value of the step; a mean needs
  `min_coverage` of them. Raw intervals must divide the model step and line up with it;
  coarser series are not disaggregated. Times are local; no time zones or daylight
  saving.
- **Stations.** Every station of the layer needs a series; the columns must run 1..N.
  Series without a station in the layer are reported (`unused_series`) and ignored.
- **Gaps.** After filling, any missing value is an error naming the station and step:
  WetSpa has no missing-value code for P, PET and T.
- **Thiessen check.** When the project's maps folder (`[project] output_dir`) holds
  `thiessen_<p|e|t>.asc`, every station column the grid uses must be in the table.
- **Report.** `forcing.json` lists per table and station the raw interval, raw values,
  complete steps, values filled per method, totals, means per year, minimum and maximum,
  plus the SHA-256 of each series file.

## Validation

- **Tests and CI** cover the readers, the aggregation, the gap filling and the tables,
  and build the synthetic project's tables. CI checks them against the Thiessen grids
  that the map preparation produces.
- **project1** (local, private): `python regression/forcing_project1.py PROJECT1_DIR OUT`.
  project1 keeps no raw series, only its WetSpa tables. The script rebuilds them from
  the tables themselves, and from long and wide CSV files written with the stations' ids,
  then compares the results with the originals and checks the columns against
  `ArcView/Ascii/thiessen_*.asc`.
