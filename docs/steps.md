# Map preparation step by step

`rffm-maps prepare` makes all maps at once, with QGIS. `rffm-maps step` makes them one step at a
time, so that you can look at each map and change an option before you go on. The website uses it
through the runner on your computer. It needs no QGIS and no Docker.

```bash
rffm-maps step my-basin inputs          # look at your own maps
rffm-maps step my-basin fill            # elevation.asc without sinks
rffm-maps step my-basin flowdir         # intermediate/flowdir.asc
rffm-maps step my-basin look            # only list the steps
```

A folder without `maps.toml` gets one with the step `new`:

```bash
echo '{"project.crs": "EPSG:32631", "inputs.elevation": "dem30.asc"}' > choices.json
rffm-maps step my-basin new --choices choices.json
```

## The steps

| Step | Maps and files | Options in `maps.toml` |
|---|---|---|
| `inputs` | none, it shows your own maps | `project.crs`, `inputs.elevation`, `inputs.landuse`, `inputs.soil`, `translate.landuse` |
| `fill` | `elevation` | |
| `flowdir` | `flowdir` | |
| `flowacc` | `flowacc` | |
| `outlet` | `mask`; cuts the three maps above to the catchment | `terrain.outlet`, `terrain.outlet_snap` |
| `streams` | `streamnet`, `streamorder` | `terrain.stream_threshold` |
| `subcatchments` | `link`, `watershed` | `terrain.subcatchment_threshold`, `terrain.gauges` |
| `slope` | `slope` | `terrain.min_slope` |
| `thiessen` | `thiessen_p`, `thiessen_e`, `thiessen_t` | `inputs.stations.p`, `.e`, `.t` |
| `forcing` | `P.txt`, `PET.txt`, `T.txt`, `Q.txt` | `[forcing]` |
| `basin_table` | `subbasins.csv`, `station_weights.csv` | |
| `basin_data` | the folder `basin-data` | `periods.calibration_start`, `_end`, `periods.validation_start`, `_end` |
| `soil` | `conductivity`, `porosity`, `fieldcap`, `residual`, `poreindex`, `wiltingpoint`, `maxsatur` | |
| `landuse` | `rootdepth`, `v_fraction`, `interc_max`, `interc_min`, `lai_max`, `lai_min` | |
| `runoff` | `runoff_co`, `depression` | `wetspa.impervious` |
| `routing` | `radius`, `manning`, `velocity`, `t0_h`, `delta_h`, `t0_s`, `delta_s` | `wetspa.radius_frequency`, `wetspa.channel_manning` |
| `moisture` (optional) | `moisture` | `wetspa.initial_moisture.min_saturation` |
| `averages` | `averages.csv`, `mean.txt` | `averages.map` |
| `package` | `run/wetspa.json` and all it needs | |

The names of the maps are those that WetSpa reads. The steps up to `basin_data` are the same for
every model. The later ones come from the recipe of the model (`Recipe.steps`), so another model
adds its own steps there and gets the website pages with them.

## Averages per subbasin

`averages` does what `mean.f90` of the old WetSpa did: the average of each parameter map over
each subbasin of `watershed.asc`. `averages.csv` has all maps, and `mean.txt` has the old layout.
`averages.map` adds any other `.asc` map on the same grid. The averages were checked against
`mean.f90` itself on the synthetic basin: they differ by at most 0.001, because it adds in single
precision. One thing differs on purpose. `mean.txt` names the station with the most cells in a
subbasin. `mean.f90` compares a number of cells with the number of a station there, so it often
names another one.

WetSpa of rffm-wetspa makes its own averages from the maps, so it does not read these files. They
are for looking, for the old programs and for other models.

## Another land cover

When the model is ready to run, `landcover_places` and `landcover` make alternatives to its land
cover for a controlled experiment. They are no steps of the preparation and do not change the
project. See [land-cover.md](land-cover.md).
`climate_series` and `climate` do the same for its rainfall, temperature and evapotranspiration. See
[climate.md](climate.md).

## Basin data for every model

`basin_data` writes one set of data that any model can start from, so that models can be compared
on the same subbasins, weather, measured flow and years:

| File in `basin-data/` | Content |
|---|---|
| `basin.json` | name, coordinate system, area, time step, calibration and validation period, SHA-256 of each file (`format` `rffm-basin-data`, `schema` 1) |
| `subbasins.csv` | area, elevation, slope, length of streams, where it flows to, main stations, % of each land use and soil |
| `station_weights.csv` | share of the cells of a subbasin that each station has |
| `precipitation_subbasins.csv`, `pet_subbasins.csv`, `temperature_subbasins.csv` | a column per subbasin, a row per step, weighted by the Thiessen polygons |
| `catchment.csv` | the same for the whole catchment, and the measured flow in m³/s and mm |

A missing value is empty. The periods hold whole days, first and last day included.

## Options

`--choices FILE` takes a JSON object with options, such as `{"terrain.stream_threshold": 200}`.
They are kept in `maps.choices.json` beside `maps.toml`, and `null` removes one. `maps.toml` itself
is never changed. All commands of `rffm-maps` read both files, and a choice wins.

A file must lie in the folder of the project.

A day without a time, as `forcing.end`, is a whole day: with hourly steps the last one starts at
23:00.

The state of a project (`project` in the results file) has the first and last whole day of each
file with measured series, in `series`: `{"series/precip.csv.gz": ["1995-10-01", "2006-09-30"]}`.
A day counts when any station has a value; for measured flow only the gauge in `station` counts.
The files are read once, and again when they change.

## What must be done again

`rffm-maps step` remembers which options and files each step used, in `.steps/` in the folder of
the maps. A step is `outdated` when one of them changed or when an earlier step ran again. A step
that needs an earlier one is `waiting` until that one is done. Another soil map makes only the
soil steps outdated, not the flow directions.

## Speed

Sinks, flow directions, accumulation, links, travel times, slope and Thiessen polygons are
computed by a Fortran library ([terrain.f90](../src/rffm_data_pipeline/maps/fortran/terrain.f90)).
It is compiled on first use with `gfortran`, which WetSpa needs too, and kept in
`~/.cache/rffm-maps`. Without `gfortran` the steps use Python and give the same maps, only slower.
`RFFM_MAPS_NATIVE=0` switches the library off.

On a made-up elevation map of 4000 x 4000 cells of 30 m (14,400 km²), with 4 processor cores, all
map steps together took about 2 minutes and 4 GB of memory. Much of that is writing the `.asc`
files. On 2000 x 2000 cells filling the sinks took 0.6 s instead of 10 s, and the flow directions
0.3 s instead of 6 s.

## Limits

These need `rffm-maps prepare` in Docker, or GDAL for Python on the computer:

- land-use or soil maps on another grid than the elevation map;
- maps that are not `.asc`, and stations in another coordinate system than the maps.

Lowering the elevation under roads or canals (`[[terrain.drainage]]`) always needs `prepare`.

## Results file

`-o FILE` writes what the website shows (`format` `rffm-map-step`, `schema` 1): the project with
the status, options and facts of every step, and the tables and a preview of each map of this step.
A table has at most 3,000 rows there; its CSV file has them all. A preview is
the map itself thinned to at most 480 cells a side, see
[preview.py](../src/rffm_data_pipeline/maps/preview.py). It holds no full paths of the computer.
