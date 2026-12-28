# Data inventory

Stage 2 of the [RFFM roadmap](https://github.com/AliSafari-IT/rffm-wetspa#project-roadmap).
This file lists every dataset the models need: what it is, where it comes from, its
resolution, period, licence and access, and whether the pipeline can already turn it
into model inputs. The last section lists the gaps.

The WetSpa inputs themselves (grids, station tables, configuration) are specified in
rffm-wetspa [`io-spec.md`](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/io-spec.md).
Map preparation is described in [map-preparation.md](map-preparation.md) and the station
tables in [forcing.md](forcing.md).

Status codes used below:

| Code | Meaning |
|---|---|
| **have** | Data in hand and handled by the pipeline |
| **raw** | Data in hand, but the pipeline doesn't read it yet |
| **listed** | Source known, not downloaded yet |
| **gap** | No source chosen yet |
| **n/a** | Not needed for this basin |

## What the models need

### Hydrological model (WetSpa)

| Group | Dataset | Used for | Pipeline step |
|---|---|---|---|
| Terrain | DEM | Filled DEM, flow direction and accumulation, streams, subbasins, slope, travel times (`t0_h`, `delta_h`, `t0_s`, `delta_s`) | `rffm-maps prepare` |
| Terrain | Outlet and gauge locations | Pour points for the subbasins (each gauge sits at a subbasin outlet) | `rffm-maps prepare` |
| Land | Land use / land cover | Root depth, interception (via LAI), depression storage, runoff coefficient, Manning's n | `rffm-maps prepare` + lookup tables |
| Land | Imperviousness (optional) | `imperviousness.asc`, corrected mode only | not yet |
| Land | LAI (optional) | Interception capacity; WetSpa defaults to LAI per land-use class | lookup table |
| Soil | Soil texture classes | Porosity, field capacity, wilting point, residual moisture, conductivity, pore index | `rffm-maps prepare` + lookup tables |
| Climate | Precipitation (stations or grids) | `P.txt`, `thiessen_p.asc` | `rffm-maps forcing` (stations); grids not yet (rffm-wetspa#7) |
| Climate | PET, or air temperature to compute it | `PET.txt`, `thiessen_e.asc` | `rffm-maps forcing` (Hargreaves, Oudin, Hamon from T) |
| Climate | Air temperature | `T.txt`, only with snow (`k_snow ≥ 0`) or to compute PET | `rffm-maps forcing` |
| Flow | Observed discharge at the outlet and interior gauges | `Q.txt`, `Q_<gauge>.txt`; calibration and evaluation | `rffm-maps forcing` |

### Hydraulic models (later, rffm-simulation-engine#1)

| Group | Dataset | Used for |
|---|---|---|
| Terrain | High-resolution DEM or LiDAR (1–5 m) | Floodplain geometry, inundation maps |
| Channel | Bathymetry or surveyed cross-sections | Channel geometry under the water line |
| Channel | Roughness (Manning's n) for channel and floodplain | Friction; first guess from land use |
| Structures | Bridges, weirs, dikes | Hydraulic controls |
| Boundaries | Inflow hydrographs | From WetSpa (`gauges.csv`) |
| Validation | Observed water levels, flood extents | Hydraulic calibration |

## Basin P1 (private test basin)

A real catchment with an existing ArcView WetSpa project. The data are private and are
never committed. The regressions mount them read-only
(`scripts/regress-project1.sh`, `regression/forcing_project1.py`). Grid and period
details are from rffm-wetspa [`benchmarks.md`](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/benchmarks.md).

| Dataset | Source | Resolution | Period | Licence / access | Status |
|---|---|---|---|---|---|
| DEM | `ArcView/Data/elevation.asc` | 30 m, 2188 × 1608 cells; 1,798 km² active | static | Private | **have**: maps rebuilt and checked against ArcView |
| Land use | `ArcView/Data/landuse.asc` + project `.dbf` tables | 30 m | static, year unknown | Private | **have** |
| Soil texture | `ArcView/Data/soil.asc` + project `.dbf` tables | 30 m | static | Private | **have** |
| Precipitation | 7 stations (`ArcView/stations/Precip.shp`); tables `P.txt` and `P_2.txt` | daily | 1999–2009 and 2010–2014 | Private | **have**, but only as WetSpa tables. There are no raw series, so QA/QC (#9) has to work on the tables |
| PET | 7 stations (`pet.shp`); `PET.txt`, `PET_2.txt` | daily | 1999–2014 | Private | **have** (tables only; method of computation unknown) |
| Air temperature | none | — | — | — | **n/a** for now (no snow); a **gap** for computing PET ourselves |
| Discharge at the outlet | `Q.txt`, `Q_2.txt` | daily | 1999–2014 | Private | **have** (tables only; gauge name and agency not recorded) |
| Interior gauges | none | — | — | — | **gap**: needed for nested validation (rffm-wetspa#11) |
| Imperviousness, LAI maps | none | — | — | — | **gap** (optional; land-use tables are used instead) |
| Hydraulic data | none | — | — | — | **gap** |

Notes:

* The CRS of the ArcView grids is not recorded in the project. The `.asc` files carry no
  projection, so outputs inherit none. It should be written down with the basin data
  before any new layer (radar, satellite) is aligned to it (#9).
* With 14 subbasins delineated by a flow-accumulation threshold, not at gauges,
  Basin P1 has one gauge only: the outlet.

## Test basin: DMIP2 Oklahoma

The second Distributed Model Intercomparison Project (NWS Office of Water Prediction)
basins in Oklahoma, Arkansas and Missouri. This is the testbed of Ali's thesis and
papers (rffm-wetspa [`science-roadmap.md`](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/science-roadmap.md),
package 8). Data index: <https://www.weather.gov/owp/oh_hrl_dmip_2_data_link>. Basins,
gauges and periods are from the
[DMIP 2 modelling instructions for the Oklahoma basins](https://www.weather.gov/media/owp/oh/hrl/docs/ok_modeling_instructions.pdf).

### Gauges

| DMIP2 id | USGS id | Name | Area (km²) | Role |
|---|---|---|---|---|
| talo2 | 07196500 | Illinois R. near Tahlequah, OK | 2484 | outlet |
| sloa4 | 07195430 | Illinois R. south of Siloam Springs, AR | 1489 | outlet |
| eldo2 | 07197000 | Baron Fork at Eldon, OK | 795 | outlet |
| tifm7 | 07189000 | Elk R. near Tiff City, MO | 2258 | outlet |
| bluo2 | 07332500 | Blue R. near Blue, OK | 1233 | outlet |
| wtto2 | 07195500 | Illinois R. near Watts, OK | 1645 | interior |
| savoy | 07194800 | Illinois R. at Savoy, AR | 433 | interior |
| knso2 | 07196000 | Flint Cr. near Kansas, OK | 285 | interior |
| peach | 07196973 | Peacheater Cr. at Christie, OK | 65 | interior |
| dutch | 07196900 | Baron Fork at Dutch Mills, AR | 105 | interior |
| caves | 07194880 | Osage Cr. near Cave Springs, AR | 90 | interior |
| elmsp | 07195000 | Osage Cr. near Elm Springs, AR | 337 | interior |
| sprin | 07195800 | Flint Cr. at Springtown, AR | 37 | interior |
| wsilo | 07195865 | Sager Cr. near West Siloam Springs, OK | 49 | interior |
| powel | 07188653 | Big Sugar Cr. near Powell, MO | 365 | interior |
| lanag | 07188885 | Indian Cr. near Lanagan, MO | 619 | interior |
| connr | 07332390 | Blue R. near Connerville, OK | 420 | interior |

Periods: warm-up 1995-10-01 to 1996-09-30, calibration 1996-10-01 to 2002-09-30,
verification 2002-10-01 to 2006-09-30. All times in GMT, hourly.

### Datasets

| Dataset | Source (DMIP2 data page) | Resolution | Period | Licence / access | Status |
|---|---|---|---|---|---|
| Precipitation | Multisensor (NEXRAD + gauge) grids from the ABRFC, hourly `xmrg` files in quarterly tar archives | HRAP grid (~4 km), hourly | 1996-01 to 2006-09 | US Government work, public | **link dead**, thesis copy lost. **Replaced by AORC v1.1** (hourly, 1 km, averaged onto the HRAP cells; precipitation and temperature), `rffm-maps dmip2 aorc`, done for talo2, eldo2, tifm7, bluo2. Reader for the original files kept (`rffm-maps dmip2 precip`); gridded forcing in the model is rffm-wetspa#7 |
| PET | DMIP 1 monthly free-water-surface evaporation climatology, or NARR reanalysis | monthly / ~32 km | climatology / 1979– | Public | **climatology in use** (`rffm-maps dmip2 project`, default `--pet fws`); or computed from the AORC temperature (`--pet oudin`) |
| Energy forcing (T, radiation, wind) | DMIP2 energy forcing data (NARR-based) | ~hourly, gridded | 1996–2006 | Public | **listed**; AORC temperature is used instead |
| Discharge | DMIP2 hourly USGS streamflow, text files (m³/s) | hourly, instantaneous | 1995-10 to 2006-09 | Public | **downloads** (6 gauges, 1995-10 to 2002-09), `rffm-maps dmip2 streamflow`. USGS instantaneous values for the DMIP2 outlets start on 1990-10-01 (`rffm-maps dmip2 usgs`), covering the whole DMIP2 period |
| DEM | DMIP2 DEM, plus flow directions and filled DEMs | 30 m (USGS NED) | static | Public | **link dead** (HTTP 404). **Replaced by USGS 3DEP 1"** (`rffm-maps dmip2 dem`), averaged to 100 m in NAD83 / UTM by `rffm-maps dmip2 project` |
| Basin boundaries | DMIP2 basin boundary files | vector | static | Public | **link dead** (HTTP 404). USGS NLDI basins instead (`rffm-maps dmip2 boundary`); the delineation from the 3DEP DEM agrees with the DMIP2 areas within 3 % (see [dmip2.md](dmip2.md#a-project-per-basin)) |
| Soils | SSURGO and STATSGO (the soil moisture experiment uses STATSGO) | 1:24,000 / 1:250,000 | static | Public (USDA NRCS) | STATSGO on the HRAP grid **downloads**, `rffm-maps dmip2 soil` (codes 1-12 = WetSpa classes); the 1 km layers' links are dead. SSURGO **downloads** from Soil Data Access, `rffm-maps dmip2 ssurgo` |
| Vegetation / land cover | DMIP2 vegetation data (UMD 1 km classes) | 1 km | static | Public | **link gone** from the data page. **ESA WorldCover 2021** (10 m) instead, mapped to the IGBP classes of the WetSpa table (`rffm-maps dmip2 landcover`, `project`); NLCD is not reachable from the build containers |
| Channel cross-sections | DMIP2 cross-section and flow measurement data | points | various | Public | **listed**; the first hydraulic data we have |
| Unit hydrographs | DMIP2 NWS unit hydrographs | per basin | static | Public | **listed**; reference for comparison only |

Link check (#7, 2026-12-20): the streamflow files and the STATSGO grids on the HRAP grid
still download; the precipitation FTP server, the DEMs, flow directions and basin
boundaries do not, and no mirror was found. See [dmip2.md](dmip2.md) for the import
(`rffm-maps dmip2`) and the state of every link.

## Candidate sources for new (European) basins

Not used yet. Listed so a new basin can start from open, Europe-wide data with known
licences:

| Dataset | Source | Resolution | Licence |
|---|---|---|---|
| DEM | Copernicus DEM GLO-30 | 30 m | Copernicus DEM licence (free) |
| Land cover | CORINE Land Cover; ESA WorldCover | 100 m; 10 m | Copernicus open; CC BY 4.0 |
| Imperviousness | Copernicus HRL Imperviousness | 10–20 m | Copernicus open |
| Soil texture | SoilGrids 2.0; ESDAC European soil maps | 250 m; 500 m–1 km | CC BY 4.0; ESDAC terms |
| Precipitation, temperature | E-OBS (stations, gridded); ERA5-Land | ~11 km daily; ~9 km hourly | ECA&D terms; Copernicus licence |
| Radar rainfall | National services (e.g. RMI in Belgium) | ~1 km, 5 min | Varies, often on request |
| Discharge | National and regional hydrometric services; GRDC | station | Varies |

## Gaps

| # | Gap | Basin | Blocks | Proposed action |
|---|---|---|---|---|
| 1 | No raw station series, only WetSpa tables | Basin P1 | #9 QA/QC | The forcing QC runs on the tables (`regression/forcing_project1.py` lists its findings). Ask the data owner for raw series if any are left |
| 2 | CRS of the grids not recorded | Basin P1 | #9 alignment | Find it from the project's origin and store it as a `.prj` with the basin data |
| 3 | No interior discharge gauges | Basin P1 | rffm-wetspa#11 nested validation | Use DMIP2 for nested validation |
| 4 | No air temperature | Basin P1 | Own PET, snow | Not needed now; add a station or reanalysis series if PET is recomputed |
| 5 | DMIP2 precipitation, DEM and boundary links dead, thesis copy not found | DMIP2 | rffm-wetspa#10 | Replaced by public data: AORC, USGS NWIS, NLDI, 3DEP ([dmip2.md](dmip2.md#public-data-for-the-dmip2-basins)) |
| 6 | ~~No `xmrg` (HRAP) reader~~ done in #7: HRAP cells become stations, Thiessen = HRAP cells ([dmip2.md](dmip2.md#precipitation)) | DMIP2 | rffm-wetspa#7, #10 | Gridded forcing in the model stays rffm-wetspa#7 |
| 7 | No soil and vegetation class mappings to the WetSpa tables | DMIP2 | rffm-wetspa#18 parameterization | Mapping tables as part of #18 |
| 8 | No ingestion of NetCDF or GeoJSON | all | #2 | Needed once gridded or reanalysis data are used |
| 9 | No bathymetry, roughness or high-resolution DEM | all | Hydraulic models (rffm-simulation-engine#1) | DMIP2 cross-sections first; decide per basin when hydraulics start |
| 10 | Imperviousness and LAI maps not used | all | Optional | Copernicus HRL for European basins |
