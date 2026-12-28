# rffm-data-pipeline

Data ingestion, validation & preprocessing for the **River Flow & Flood Modelling (RFFM) Platform**.

## Role in the platform

Every simulation is only as good as its inputs. This component turns heterogeneous source data into
clean, validated, model-ready datasets:

- **Ingest** river networks, cross-sections, gauge time series and boundary conditions from GeoJSON, NetCDF and CSV.
- **Validate** against shared schemas (CRS, units, topology, time-series continuity) and reject or flag bad records.
- **Preprocess** DEMs, bathymetry and roughness rasters (reprojection, clipping, burning channels, resampling).
- **Store** raw and processed geospatial data in PostGIS, versioned so every model run is reproducible.

Outputs are consumed by [rffm-simulation-engine](https://github.com/AliSafari-IT/rffm-simulation-engine)
(model inputs) and [rffm-backend-api](https://github.com/AliSafari-IT/rffm-backend-api) (dataset catalogue).

## Map preparation

`rffm-maps` derives every spatial map a hydrological model needs (filled DEM, flow
direction, streams, subcatchments, slope, Thiessen grids, and per model the parameter
maps; WetSpa first) from elevation, land use, soil and station points, with QGIS
processing run headless in Docker. The same chain is a QGIS processing provider (`rffm`)
and model (*Map preparation*) for QGIS Desktop. See
[docs/map-preparation.md](docs/map-preparation.md).

`rffm-maps step` does the same one step at a time, without QGIS and with Fortran for the heavy
work. The website uses it. See [docs/steps.md](docs/steps.md).

```bash
docker pull ghcr.io/alisafari-it/rffm-data-pipeline:0.1.0
docker tag ghcr.io/alisafari-it/rffm-data-pipeline:0.1.0 rffm-data-pipeline   # a short name
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/repo" -w /repo \
  rffm-data-pipeline prepare examples/synthetic -o examples/synthetic/maps
```

Or build the image from the source code: `docker build -f docker/Dockerfile -t rffm-data-pipeline .`
The image is private for now, see [Get the image](docs/map-preparation.md#get-the-image).

`rffm-maps elevation FILES --crs EPSG:<n> --cell 100 --area basin.gpkg -o data/elevation.tif`
makes the elevation map of a project from downloaded DEM files: it joins tiles, reprojects,
cuts to a rectangle and converts feet to metres. See
[Make the elevation map](docs/map-preparation.md#make-the-elevation-map).

`rffm-maps status PROJECT` says whether a project is ready for a model run: the
`[project]` manifest (`name`, `crs` as an EPSG code, `dt_hours`), every input grid present
and on the elevation grid, each forcing table present, QC passed and gaps left, the
water balance per gauge, and whether the forcing window lies inside the common period of
all series. It prints a table, writes `status.json` (the contract for status badges in the
API and UI) and exits with 1 when the project is not ready. See
[Readiness check](docs/map-preparation.md#readiness-check).

`rffm-maps check-grids PROJECT` checks the input grids first: header, extent, cell size,
NODATA and CRS of each against the elevation grid, NODATA holes in the catchment, and an
optional user flow direction and subbasin layer against the derived ones. No GIS is needed
for ESRI ASCII inputs. See [Grid check](docs/map-preparation.md#grid-check).

## Forcing tables

`rffm-maps forcing` turns raw station series (hourly or daily, in long, wide or
per-station CSV files, or legacy WetSpa tables) into WetSpa's station tables `P.txt`,
`PET.txt`, `T.txt` and `Q.txt`. It aggregates them to the model step, matches them to
the Thiessen grids' station columns, fills gaps by rule and writes a `forcing.json`
report. Every raw series is quality-controlled first (impossible values removed, outliers,
spikes and flat lines flagged, unit and neighbour checks), with a `qc-report.md`
that also holds each gauge's yearly water balance (P, PET, Q in mm, runoff ratio). Without
PET records it computes PET from air temperature (Hargreaves, Oudin or Hamon). No GIS is needed. See [docs/forcing.md](docs/forcing.md).

```bash
rffm-maps forcing examples/synthetic -o out/forcing
```

## Model package

`rffm-maps package PROJECT -o RUN` hands a ready project over to the model: a folder with
the WetSpa grids, the station tables, `wetspa.json` (period, step, gauges with their
`obs_file`) and `package.json`, a manifest with the SHA-256 of every file. It refuses a
project that `rffm-maps status` calls not ready, incomplete maps or stale forcing tables.
`rffm-wetspa run RUN/wetspa.json` runs it as it is. See [docs/package.md](docs/package.md).

```bash
rffm-maps package examples/synthetic -o out/run --maps out/synthetic --forcing out/forcing
rffm-maps verify-package out/run
```

## Data inventory

The datasets each test basin needs, where they come from, and what is still missing:
[docs/data-inventory.md](docs/data-inventory.md). `rffm-maps dmip2` imports the DMIP2
Oklahoma test basin data, and `rffm-maps dmip2 project` turns them into a
map-preparation project per basin: [docs/dmip2.md](docs/dmip2.md#a-project-per-basin).

## Getting started

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
ruff check . && pytest
```

Large data files are git-ignored; put them under `data/raw/` locally or in object storage.

## Platform components

| Repository | Role |
|---|---|
| [rffm-data-pipeline](https://github.com/AliSafari-IT/rffm-data-pipeline) | Data ingestion, validation & preprocessing |
| [rffm-simulation-engine](https://github.com/AliSafari-IT/rffm-simulation-engine) | Hydraulic model execution & orchestration |
| [rffm-backend-api](https://github.com/AliSafari-IT/rffm-backend-api) | Scenario management, job queuing & result storage |
| [rffm-frontend-ui](https://github.com/AliSafari-IT/rffm-frontend-ui) | Web-based visualization & user interface |

Planning happens on the [RFFM Platform Roadmap](https://github.com/users/AliSafari-IT/projects/13) board.
Work is grouped into four milestones: Phase 1 (Prototype & Pilot), Phase 2 (Productionize Core Platform),
Phase 3 (Expand & Enhance) and Phase 4 (Operationalize & Scale).

## Contributing

- Branch from `main`, open a pull request, and reference the issue with `Closes #<n>` so the roadmap board moves it automatically.
- Open PRs as **draft** while work is in progress (board: *In Progress*); mark them *Ready for review* when done (board: *In Review*). Merging moves the issue to *Done*.
- Label issues with one `priority:`, one `type:` and one `component:` label, and a Phase milestone.
