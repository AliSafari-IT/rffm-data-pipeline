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

```bash
docker build -f docker/Dockerfile -t rffm-data-pipeline .
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/repo" -w /repo \
  rffm-data-pipeline prepare examples/synthetic -o examples/synthetic/maps
```

A project is a folder with the base maps, station layers and a `maps.toml`
(see [examples/synthetic/maps.toml](../examples/synthetic/maps.toml)). The three grids
must share extent and cell size; station layers may be any OGR format (Shapefile,
GeoPackage, GeoJSON).

Python API (inside the image):

```python
from rffm_data_pipeline.maps import prepare_maps
result = prepare_maps("path/to/project")      # reads path/to/project/maps.toml
result.maps["t0_h"]                           # Path of t0_h.asc
```

CLI: `rffm-maps prepare PROJECT [-o OUT]`, `rffm-maps compare NEW REFERENCE`,
`rffm-maps tables FOLDER` (copy the default WetSpa tables for editing),
`rffm-maps synthetic FOLDER`.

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

Writes the grids rffm-wetspa reads (its `docs/io-spec.md`): `elevation`, `mask`,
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

## Validation

- **CI** runs the synthetic basin (`examples/synthetic`, 60 × 80 cells) through the whole
  chain in the QGIS image, with physical checks and a golden summary.
- **project1 regression** (local only, project1 is private):
  `scripts/regress-project1.sh [PROJECT1_DIR] [OUTPUT_DIR]` rebuilds all maps from the
  base maps with the options ArcView used (`regression/project1.toml`, from the
  project's Spatial Analyst log), compares them with `ArcView/Ascii` and the intermediate
  grids in `ArcView/Temp`, and checks each step on ArcView's own inputs. The report
  holds numbers only. Results and the remaining differences are in the description of
  the pull request that introduced this stage.
