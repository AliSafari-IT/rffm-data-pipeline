# Map preparation

Stage 2 of the RFFM workflow (data preparation) turns three base grids and station
points into every spatial map a hydrological model needs, as the ArcView WetSpa extension
did, but headless, reproducible and model-independent:

```
elevation.asc ─┐                       ┌─ generic terrain maps (any model)
landuse.asc  ──┼─► terrain step ──────►├─ model recipe ─► model maps (WetSpa: 27 grids)
soil.asc     ──┤   (QGIS processing)   │   (tables + formulas)
stations     ──┘                       └─ manifest.json (inputs, options, statistics)
```

GIS algorithms run through `qgis_process` in the official QGIS Docker image
(`qgis/qgis:4.4.1`), so nothing GIS-related is installed on the host.

## Quick start

### Get the image

Download the ready image and give it a short name, which all commands on this page use:

```bash
docker pull ghcr.io/alisafari-it/rffm-data-pipeline:0.1.0
docker tag ghcr.io/alisafari-it/rffm-data-pipeline:0.1.0 rffm-data-pipeline   # a short name
```

The package is private for now, so log in first with a GitHub account that has access to it.
Use a personal access token (classic) with the scope `read:packages` as the password:

```bash
docker login ghcr.io -u <your GitHub name>
```

The second way is to build the image from the source code, in a clone of this repository:

```bash
docker build -f docker/Dockerfile -t rffm-data-pipeline .
```

**Mac with an Apple processor.** QGIS publishes its image only for Intel and AMD processors
(`linux/amd64`), so this image exists only for them too. Docker Desktop can emulate such a
processor: add `--platform linux/amd64` to `docker pull`, `docker build` and `docker run`. This
is slower than on an Intel or AMD computer, and we have not tested it.

### Prepare the example

In a clone of this repository, which holds the example project:

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/repo" -w /repo \
  rffm-data-pipeline prepare examples/synthetic -o examples/synthetic/maps
```

A project is a folder with the base maps, station layers and a `maps.toml`
(see [examples/synthetic/maps.toml](../examples/synthetic/maps.toml)). The elevation grid
sets the model grid: its extent, cell size and CRS (`[project] crs`).

**What the elevation map must have.** Slopes, flow directions, rivers and travel times all
come from it, so it must be a real elevation map (DEM or DTM):

- one band, with the elevation of the ground in **metres** in every cell. A grayscale picture
  of the relief, for example with values from 0 to 255, does not work: its values are relative,
  so the slopes have no meaning. Convert elevations in feet to metres first;
- a position and a cell size, in a **projected coordinate system in metres**, such as the UTM
  zone of the basin. Degrees (EPSG:4326) or feet do not work, because slope is elevation
  difference divided by distance and area is cell size times cell size.

`rffm-maps status` checks this, and `rffm-maps prepare` stops on its errors
(see [Readiness check](#readiness-check)).

A downloaded DEM often comes in degrees, in tiles, with very small cells or in feet.
[`rffm-maps elevation`](#make-the-elevation-map) makes one ready map from it.

**Stations.** Station layers may be
any OGR format (Shapefile, GeoPackage, GeoJSON). A layer that declares another CRS (a
Shapefile's `.prj`, a GeoPackage's CRS, a GeoJSON `crs` member) is projected onto the
model grid for the Thiessen grids and gauges; a GeoJSON without a `crs` member is taken to
be in `[project] crs` already. The forcing stage (IDW) reads coordinates as they are, so
keep IDW station layers in `[project] crs`.

**Alignment.** Land-use and soil maps on the elevation grid are used as they are. A map on
another grid (any GDAL raster: other cell size, extent or CRS) is resampled onto it with
GDAL's `mode` rule, which keeps the classes: the most common class of the source cells
in each model cell, or the class of the cell it lies in when the source is coarser. A
source without a CRS of its own (an `.asc` without `.prj`) is taken to be in `[project]
crs` already. `manifest.json` records what was done per map under `alignment`. Continuous
inputs are derived on the elevation grid itself, so no other resampling rule is needed
yet; gridded rainfall gets its own rule with rffm-wetspa#7.

Python API (inside the image):

```python
from rffm_data_pipeline.maps import prepare_maps

result = prepare_maps("path/to/project")  # reads path/to/project/maps.toml
result.maps["t0_h"]  # Path of t0_h.asc
```

The station tables (P, PET, T, Q) come from the [forcing stage](forcing.md):
`rffm-maps forcing PROJECT`.

CLI: `rffm-maps elevation FILES` (see [Make the elevation map](#make-the-elevation-map)),
`rffm-maps status PROJECT` (see [Readiness check](#readiness-check)),
`rffm-maps prepare PROJECT [-o OUT]`, `rffm-maps check-grids PROJECT` (see
[Grid check](#grid-check)), `rffm-maps compare NEW REFERENCE`,
`rffm-maps tables FOLDER` (copy the default WetSpa tables for editing),
`rffm-maps synthetic FOLDER`, `rffm-maps qgis-plugin` (see
[In QGIS](#in-qgis-processing-provider-and-model)).

## Make the elevation map

The elevation map sets the model grid, so it is the only map that must be ready before
`prepare`. Land-use and soil maps are fitted to it. One command makes it from one or more
downloaded files:

```bash
rffm-maps elevation tile1.tif tile2.tif \
    --crs EPSG:32631 --cell 100 --area basin.gpkg -o data/elevation.tif
```

| Option | Meaning |
|---|---|
| files | one or more rasters in the same coordinate system; they are joined first |
| `--crs` | coordinate system of the result, projected in metres, such as the UTM zone of the basin |
| `--cell` | cell size in metres |
| `--area FILE` | polygon or point layer (any OGR format); the map is cut to the rectangle around it |
| `--bounds XMIN YMIN XMAX YMAX` | the rectangle itself, in `--crs`; not together with `--area`. Without either, the whole input is kept |
| `--margin` | extra cells around the rectangle, default 10 |
| `--unit` | `metres` or `feet`; needed when the files do not name their unit, or name a wrong one |
| `-o` | result, `.tif` or `.asc`; an existing file is replaced only with `--force` |

It prints the grid size, the lowest and highest elevation and the lines for `maps.toml`.

- The map is cut to a rectangle, never along the basin boundary: `prepare` finds the boundary
  itself, and the flow near the edge needs the cells around it. Take the rectangle wide enough.
- New cells larger than the old ones get the average of the old cells, smaller ones a bilinear
  value.
- Feet are converted to metres (0.3048, or 1200/3937 for US survey feet) and the result says
  that its unit is `m`. The **vertical datum is not changed**: note it in `vertical_datum`.
- A file without a coordinate system is refused, because a guess would put it in the wrong
  place. An `--area` in GeoJSON without a `crs` member is taken to be in `--crs`.
- It warns when a part of the rectangle has no elevation, for example because a tile is missing.

## Readiness check

`rffm-maps status PROJECT [-o FILE]` runs every check of a project at once, writes no map
or table, and answers whether a model run can start. The project manifest is the
`[project]` block of `maps.toml`:

```toml
[project]
name = "synthetic"
description = "Synthetic 60 x 80 basin, January 2001"   # optional
crs = "EPSG:32631"   # required: EPSG code of the model grid (a bare 32631 works too)
vertical_datum = "EGM2008"   # optional note on the elevations; not used to compute
dt_hours = 24        # model time step; [forcing] dt_hours defaults to it and must match it
```

It reports:

- **project**: the manifest; no `crs`, a `crs` that is not an EPSG code, or a `crs` in
  degrees or feet instead of metres, is an error.
- **elevation map**: its lowest and highest value, to compare with the real basin, and:

  | Situation | Report |
  |---|---|
  | more than one band (a colour picture) | error |
  | the file says that its unit is not metres, for example feet | error |
  | no georeference (position and cell size) | error |
  | its coordinate system is in degrees or feet | error |
  | all cells have the same value, or no cell has one | error |
  | 8-bit whole numbers (0 to 255), as in a grayscale picture | warning |
  | coordinates and cell size look like degrees, but no CRS says so | warning |

  An `.asc` file does not say its unit, data type or number of bands, so only its values and
  coordinates are checked. Coordinate systems are looked up with GDAL (the Docker image);
  without GDAL only the last row covers degrees.
- **grids**: elevation, land use, soil (and a user flow direction or subbasin raster):
  present, aligned with the elevation grid, NODATA holes in the catchment (the
  [grid check](#grid-check) below); and each station layer present and on or near the
  grid: a layer none of whose points lies within one grid width of the elevation grid is
  an error, as it is almost always in another CRS (lon/lat or HRAP metres on a UTM grid).
  A layer that declares its own CRS is projected by `prepare`; with IDW configured that
  is a warning.
- **land-use and soil numbers**: every number must have a row in the lookup tables that the
  project uses (its own, or the defaults: land use 1 to 17, soil 1 to 12). A cell with another
  number would get no value, and the model would leave it out. The message lists the numbers
  and their cells. It is an error when `prepare` has made the `mask` of the basin, and only
  cells inside it count. Before that it is a warning for the whole elevation map. `prepare`
  stops with the same message. Translate the map with
  [`[translate]`](#other-land-use-and-soil-numbers-translate) (CORINE, for example, uses 311 for
  broad-leaved forest), or add rows to your own tables (`rffm-maps tables`, `[wetspa] tables`).
- **forcing**: per table (P, PET, T) the series present, QC passed (no QC warning or
  suspect value), step values missing and filled, and gaps left; per gauge (Q) missing
  steps and the water balance (P, Q, Q/P over the period, see [forcing](forcing.md)).
- **period**: the common period of all raw series (the time each covers, by its interval
  and timestamp) and whether the forcing window, `[forcing] start` to the end of the step
  that starts at `end`, lies inside it.

Each finding is an **error** (the run cannot start: a missing file, a table that cannot be
built, no `crs`, a grid off the elevation grid with `strict = true`) or a **warning** (it
runs, but check: a grid `prepare` will resample, NODATA holes, QC warnings, a window
outside the common period, whose steps are then filled). `status` is `ready`, `warnings`
or `not_ready`; the command exits with 1 for `not_ready`.

`status.json` (default beside `maps.toml`; `-o -` writes none) is the contract for the
status badges of the API and UI. Top-level keys: `schema` (1; changes only when a key is
removed or changes meaning), `status`, `ready`, `project`, `grids` (`elevation` with `min`,
`max`, `unit`, `bands`, `data_type`; `layers[]` with `name`, `path`, `present`, `aligned`, `differences`, `nodata_holes`), `stations[]`,
`forcing` (`window`, `tables[]` with `file`, `present`, `qc_passed`, `missing_steps`,
`filled`, `gaps_left`, `period`, `water_balance`), `period` (`common`, `window_inside`,
`starts_latest`, `ends_earliest`) and `problems[]` (`level`, `section`, `message`).

`forcing.json` records the same raw period per station (`raw_period`).

## Grid check

`rffm-maps check-grids PROJECT [--maps DIR] [--strict] [--json FILE] [--diff-dir DIR]`
reports, before or after `prepare`:

- **Headers.** `ncols`, `nrows`, lower-left corner, cell size, NODATA value and CRS of every
  input raster (elevation, land use, soil, and the user layers below), with each difference
  from the elevation grid. The CRS comes from the `.prj` beside an `.asc`, from a GeoTIFF
  itself, or for the elevation grid from `[project] crs`; a layer without one is taken to be
  in the elevation grid's CRS. A different NODATA value is a note, not a mismatch.
- **Strict mode.** A map off the elevation grid is resampled by `prepare` (see Alignment
  above). With `strict = true` in `[project]` (or `--strict`), `check-grids` exits with
  status 1 on any mismatch and `prepare` stops instead of resampling.
- **NODATA holes.** Cells inside the catchment mask where an input has no value, with
  counts and the first cells (row, column, map coordinates). The mask is the prepared
  `mask.asc` in `--maps` (default `[project] output_dir`) when `prepare` has run, else the
  elevation grid's valid cells plus the NODATA holes they enclose.
- **User flow direction and subbasins** (optional, checked only). Flow direction and
  accumulation stay derived from the DEM, so runs stay reproducible; a flow-direction grid
  (ArcInfo codes) or subbasin layer you have from elsewhere is compared with the derived
  `flowdir` and `watershed` of a prepared run. Subbasins may be a raster or polygons (any
  OGR format in the grid's CRS, burnt at cell centres, id from `subbasin_id_field` or 1..N);
  their ids are matched to the derived watershed each overlaps most before counting
  differing cells. `--diff-dir` writes `flowdir_diff.asc` and `subbasins_diff.asc` (1 where
  they differ).

```toml
[project]
strict = true

[inputs]
flowdir = "data/flowdir_user.asc"
subbasins = "data/subbasins.shp"
subbasin_id_field = "SUB_ID"
```

ESRI ASCII inputs need no GIS; GeoTIFF inputs and subbasin polygons need GDAL (the Docker
image).

## Terrain step (model-independent)

| Map | How | Tool |
|---|---|---|
| filled DEM (`elevation`) | fill sinks to the spill level | `native:fillsinkswangliu` (min. slope 0), or `grass:r.fill.dir` |
| drainage lowering (optional) | lower cells under sewer, road, canal layers before filling (manual 4.3.7) | `gdal:rasterize` |
| `flowdir` | D8 in ArcInfo codes 1, 2, 4 … 128 | ArcInfo rules on the filled DEM (default), or the fill tool's own directions |
| `mask` | cells with a flow direction, or the catchment of `outlet` | |
| `flowacc` | upstream cells (own cell excluded) | D8 walk |
| `streamnet` | `flowacc >= stream_threshold` | |
| `streamorder` | Shreve magnitude | D8 walk |
| `link` | stream links of `flowacc >= subcatchment_threshold`, split at `gauges` | D8 walk |
| `watershed` | subcatchment of each link | D8 walk |
| `slope` | percent rise, Horn; channel slope from the stream cells alone laid over the land slope; raised to `min_slope` | `gdal:slope` (compute edges) |
| `thiessen_<key>` | nearest station per cell (≥ 3 stations: Voronoi, rasterised) | `native:voronoipolygons`, `gdal:rasterize` |

**Why some steps are not QGIS algorithms.** No provider in the QGIS image works on a
*given* D8 grid: accumulation, links, Shreve order, per-link watersheds and weighted
downstream flow length need GRASS addons (`r.accumulate`, `r.stream.*`) or ArcGIS. They
are short graph walks, done in numpy ([d8.py](../src/rffm_data_pipeline/maps/d8.py)) and
checked against ArcView: fed ArcView's own flow directions they reproduce its
FLOWACCUMULATION, STREAMORDER, STREAMLINK, WATERSHED and weighted FLOWLENGTH grids
exactly (to float32 rounding). SAGA is not in the official image; QGIS 4 ships its own
ports of the SAGA hydrology tools (`native:fillsinkswangliu`, `native:flowdirection`).

**Flow directions.** QGIS's fill gives directions that differ from ArcInfo's on flats
and on exact ties between equally steep neighbours (common on integer DEMs): on
project1 they agree on 92 % of cells, and the flow paths come out 6 % longer, which makes
travel times 8 % longer. `direction = "arcinfo"` (default) therefore applies ArcInfo's
rules to the QGIS-filled DEM: steepest drop (dz/distance), ties broken W, N, S, E, then
SW, NW, NE, SE (inferred from project1's ArcView grid), edge cells without a lower
neighbour flowing outward, and flats drained breadth-first from their exits, cardinal
neighbours first (Jenson & Domingue 1988). On ArcView's own filled DEM this agrees with
ArcView on 98.7 % of cells (99.8 % of sloping cells, 89 % of flat cells).
`direction = "qgis"` keeps the QGIS directions.

## Model recipes

A recipe declares the maps a model needs, its lookup tables and formulas
([recipes/](../src/rffm_data_pipeline/maps/recipes)). `model = "none"` writes the terrain
maps only. A new model adds a `Recipe` subclass and registers it in `RECIPES`.

### WetSpa

Writes the grids rffm-wetspa reads (WetSpa docs, `io-spec.md`): `elevation`, `mask`,
`slope`, `link`, `watershed`, `thiessen_*`, `conductivity`, `porosity`, `fieldcap`,
`residual`, `poreindex`, `wiltingpoint`, `maxsatur`, `rootdepth`, `v_fraction`,
`interc_max`, `interc_min`, `lai_max`, `lai_min`, `runoff_co`, `depression`, `t0_h`,
`delta_h`, `t0_s`, `delta_s`, and optionally `moisture`; `intermediate/` holds
`flowdir`, `flowacc`, `streamnet`, `streamorder`, `radius`, `manning`, `velocity`.

The formulas are those of the extension's Avenue scripts (`WetSpa2009.avx`), listed per
map in [wetspa.py](../src/rffm_data_pipeline/maps/recipes/wetspa.py), including the
scripts' divisors so that a project's legacy `.dbf` tables give ArcView's values:

- runoff coefficient C = C0 + (1 − C0)·S/(S + S0), C0 and S0 by land-use group × soil;
  urban cells C·(1 − imp) + imp;
- depression storage exp(ln(Dmax + 0.0001) − 9.5·S);
- hydraulic radius R = a·Aᵇ, A the drained area in km², a and b per return period
  (`radius` table);
- velocity v = n⁻¹·R^(2/3)·S^(1/2), clamped to 0.005–3 m/s; channel Manning's n
  interpolated by Shreve order, the table's value, or a constant;
- `t0_h`, `delta_h`: weighted flow length with weights 1/c and 2D/c³ (c = 5v/3,
  D = vR/2S), to the outlet; `t0_s`, `delta_s`: the same with weights 0 on link cells;
- `moisture`: wetness index ln((acc + 1)·cell²/slope) scaled from `min_saturation` to 1.

Options (`[wetspa]` in `maps.toml`, defaults in `wetspa.DEFAULTS`):

| key | default | meaning |
|---|---|---|
| `tables` | — | folder with project tables (`.csv` or `.dbf`); missing ones come from the defaults |
| `radius_frequency` | `"T2"` | column of the radius table |
| `landuse_manning_divisor` | `100.001` | land Manning's n = table value / divisor |
| `channel_manning` | `{method = "interpolate", lowest_order = 0.055, highest_order = 0.025}` | or `{method = "table"}`, `{method = "constant", value = 0.035}` |
| `velocity_limits` | `[0.005, 3.0]` | m/s; `[]` disables |
| `impervious` | `0.30` | impervious share of urban cells |
| `urban_classes` | `[13]` | land-use classes treated as urban |
| `initial_moisture` | — | `{min_saturation = 0.2}` writes `moisture.asc` |
| `optional_maps` | `[]` | `arith_g`, `geome_g` |

Default tables ([wetspa_tables/](../src/rffm_data_pipeline/maps/recipes/wetspa_tables))
are the manual's (February 2009, chapter 3.1) for 12 USDA soil textures and 17 IGBP land
uses, stored as scaled integers like the extension's `.dbf` files. The IGBP → runoff
group mapping (`landuse_reclass.csv`) is an assumption from the manual's class
descriptions; check it for your land-use map.

### Other land-use and soil numbers (`[translate]`)

The model knows land use 1 to 17 (IGBP) and soil 1 to 12 (USDA texture). Most public maps use
other numbers. Name a translation table for them in `maps.toml`:

```toml
[translate]
landuse = "corine-raster"        # a ready table
soil = "tables/my-soil.csv"      # or an own table, relative to maps.toml
```

`prepare` translates the map after it is fitted to the elevation grid. Your file does not
change. A number inside the basin that the table does not have is an error, and `status` checks
the translated numbers. `manifest.json` records the tables under `translations`. Without
`[translate]` nothing changes.

| Ready table | For |
|---|---|
| `corine` | CORINE maps that hold the class codes 111 to 523 |
| `corine-raster` | the CORINE raster download, where the cells hold 1 to 44 instead of the codes |
| `nlcd` | NLCD of the USA, without the classes for Alaska |
| `worldcover` | ESA WorldCover |

**Choose the right CORINE table.** `corine-raster` has the same 44 classes in the same order,
numbered 1 to 44 (48 means no data). Its numbers 1 to 17 look like valid model numbers. For
example, 1 is continuous urban fabric in the raster and evergreen needleleaf forest in the
model. No check can see this mistake when you forget `[translate]`, so look at the numbers of
your map first. When the highest number is 44 or 48, it is the raster.

| Model (IGBP) | `corine` | `nlcd` | `worldcover` |
|---|---|---|---|
| 13 urban | 111, 112, 121, 122, 123, 124, 133 | 22, 23, 24 | 50 |
| 16 barren or sparsely vegetated | 131, 132, 331, 332, 333, 334, 423 | 31 | 60, 100 |
| 10 grasslands | 141, 142, 231, 321 | 21, 71, 81 | 30 |
| 12 croplands | 211, 212, 213, 221, 222, 223, 241 | 82 | 40 |
| 14 cropland and natural vegetation mosaic | 242, 243 | - | - |
| 8 woody savannah | 244, 324 | - | - |
| 4 deciduous broadleaf forest | 311 | 41 | 10 |
| 1 evergreen needleleaf forest | 312 | 42 | - |
| 5 mixed forest | 313 | 43 | - |
| 7 open shrublands | 322 | 52 | 20 |
| 6 closed shrublands | 323 | - | - |
| 15 snow and ice | 335 | 12 | 70 |
| 11 permanent wetlands | 411, 412, 421, 422 | 90, 95 | 90 |
| 17 water | 511, 512, 521, 522, 523 | 11 | 80 |
| 2 evergreen broadleaf forest | - | - | 95 (mangroves) |

WorldCover does not say which kind of forest a cell has. Its tree cover becomes deciduous
broadleaf forest, so change the table when your basin has conifers.

An own table is a CSV file with the columns `from`, `to` and `name`. `name` is only for people,
and an empty `to` means no data. `rffm-maps tables FOLDER` also copies the ready tables. To
change one, edit the copy and name its path, for example `landuse = "tables/corine.csv"`.

## Terrain options (`[terrain]`)

| key | default | meaning |
|---|---|---|
| `fill` | `"wangliu"` | or `"grass"` (`r.fill.dir`) |
| `direction` | `"arcinfo"` | or `"qgis"` |
| `stream_threshold` | `100` | cells draining into a cell for it to be a stream (stream order, Manning's n, channel slope) |
| `subcatchment_threshold` | stream threshold | cells, for links and subcatchments |
| `min_slope` | `0.01` | percent |
| `outlet`, `outlet_snap` | —, `5` | `[x, y]`; snapped to the largest accumulation within `outlet_snap` cells |
| `gauges` | — | points (snapped likewise) where a link ends |
| `station_id_field` | `"NR1"` | Thiessen value (WetSpa: station column); 1..N in file order if missing |
| `drainage` | — | `[[terrain.drainage]] path = "roads.gpkg"`, `lower = 0.4` (m) |

## In QGIS: processing provider and model

The same chain is available inside QGIS, as the processing provider `rffm` and the
processing model **Map preparation**:

```
DEM ─ rffm:lowerdrainage ─ native:fillsinkswangliu ─ rffm:d8flowdirection ─ rffm:catchment
    ─ rffm:flowaccumulation ─┬ rffm:streamnetwork ── rffm:slopepercent ─┐
                             └ rffm:streamlinks ────────────────────────┤
stations ─ rffm:thiessen (p, e) ────────────────────────────────────────┴ rffm:modelmaps ─► maps folder
```

| Algorithm | What it does |
|---|---|
| `rffm:lowerdrainage` | lowers the DEM under a sewer, road or canal layer (manual 4.3.7); passes the DEM through without one |
| `rffm:d8flowdirection` | D8 flow direction of a filled DEM with ArcInfo's rules (ArcInfo codes) |
| `rffm:convertflowdirection` | Wang & Liu or `r.fill.dir` directions → ArcInfo codes (the CLI's `direction = "qgis"`) |
| `rffm:catchment` | flow direction, filled DEM and mask restricted to an outlet's catchment (optional outlet) |
| `rffm:flowaccumulation` | cells draining into each cell |
| `rffm:streamnetwork` | stream cells (accumulation ≥ threshold) and Shreve order |
| `rffm:streamlinks` | stream links (optionally split at gauges) and their subcatchments |
| `rffm:slopepercent` | slope in percent, channel slope over land slope, minimum slope |
| `rffm:thiessen` | nearest-station grid on a mask (Voronoi + rasterise) |
| `rffm:modelmaps` | a model recipe (`wetspa`, `none`) on the terrain maps; writes the `.asc` maps to a folder |
| `rffm:preparemaps` | a whole project from its `maps.toml`, as `rffm-maps prepare` |
| `rffm:mappreparation` | the model above, as one algorithm |

The model computes exactly what `rffm-maps prepare` computes with the default `fill` and
`direction` (CI checks that every map is identical on the synthetic basin), for up to
two station layers (`STATIONS_P`, `STATIONS_E` → `thiessen_p`, `thiessen_e`) and one
drainage layer. Recipe options (`[wetspa]` …) come from an optional TOML file
(`OPTIONS`); a whole `maps.toml` works. Each step wraps the same Python function as the
CLI, so a fix applies to both.

**QGIS Desktop.** Install the package into the Python QGIS uses, or anywhere and let the
plugin point there, then install and enable the plugin:

```bash
pip install .                 # or: pip install -e . in a checkout
rffm-maps qgis-plugin         # writes rffm_maps into the default QGIS 4 profile
```

Enable *RFFM map preparation* under *Plugins › Manage and Install Plugins › Installed*.
The algorithms and the model appear in the Processing Toolbox under *RFFM map
preparation*. To edit the chain, open
[qgis-model/map_preparation.model3](../qgis-model/map_preparation.model3) in the Model
Designer (it is the same model, saved from `build_model()`; regenerate it inside QGIS
with `python3 -m rffm_data_pipeline.qgis_provider.model qgis-model/map_preparation.model3`).
QGIS 3.36 or later; tested with 4.4.1.

**qgis_process / Docker.** The image has the plugin installed and enabled:

```bash
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/repo" -w /repo --entrypoint qgis_process \
  rffm-data-pipeline run rffm:mappreparation -- MODEL=1 \
  DEM=examples/synthetic/data/elevation.asc LANDUSE=examples/synthetic/data/landuse.asc \
  SOIL=examples/synthetic/data/soil.asc STATIONS_P=examples/synthetic/stations/precip.geojson \
  STATIONS_E=examples/synthetic/stations/pet.geojson OUTLET=500915.0,4500015.0 \
  STREAM_THRESHOLD=20 SUBCATCHMENT_THRESHOLD=150 OPTIONS=examples/synthetic/maps.toml \
  maps_folder=out/model
```

`MODEL` is an index: 0 `none`, 1 `wetspa`. `qgis_process help rffm:mappreparation`
lists every parameter.

**Python inside QGIS** (a script or the console):

```python
from qgis.core import QgsApplication
from rffm_data_pipeline.qgis_provider import RffmProvider
import processing

QgsApplication.processingRegistry().addProvider(RffmProvider())
processing.run("rffm:preparemaps", {"CONFIG": "path/to/maps.toml", "OUTPUT_FOLDER": "out"})
```

Inside QGIS the GIS steps run in-process (`QgisInProcess`, `processing.run` as child
algorithms) instead of through the `qgis_process` command.

## Validation

- **CI** runs the synthetic basin (`examples/synthetic`, 60 × 80 cells) through the whole
  chain in the QGIS image, with physical checks and a golden summary, then through the
  QGIS model (`processing.run` and `qgis_process`) and checks the maps are identical.
- **project1 regression** (local only, project1 is private):
  `scripts/regress-project1.sh [PROJECT1_DIR] [OUTPUT_DIR]` rebuilds all maps from the
  base maps with the options ArcView used (`regression/project1.toml`, from the
  project's Spatial Analyst log), compares them with `ArcView/Ascii` and the intermediate
  grids in `ArcView/Temp`, and checks each step on ArcView's own inputs. The report
  holds numbers only. Results and the remaining differences are in the description of
  the pull request that introduced this stage.
