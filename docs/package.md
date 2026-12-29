# Model package

`rffm-maps package` is the hand-over from data preparation (stage 2) to the model
(stage 3): one folder that holds everything a WetSpa run needs, in the layout of
rffm-wetspa [`io-spec.md`](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/io-spec.md).

```
maps/ (rffm-maps prepare) ──┐
forcing/ (rffm-maps forcing) ┼─► rffm-maps package ─► RUN/ ─► rffm-wetspa run RUN/wetspa.json
rffm-maps status: ready? ───┘
```

```bash
rffm-maps prepare PROJECT          # maps/
rffm-maps forcing PROJECT          # forcing/
rffm-maps package PROJECT -o RUN   # fails when the project is not ready
rffm-wetspa run RUN/wetspa.json    # results in RUN/output
rffm-maps verify-package RUN       # files still as in package.json?
```

`--maps` and `--forcing` point to other folders than `[project] output_dir` and
`[forcing] output_dir`.

**Packaging again.** When the data have changed, `--force` replaces the package in the same
folder. It removes only the files that the old `package.json` lists and then writes the new
ones. Everything else stays: `calibrations/`, scenario files, `output/` and any other file of
yours. The command prints what it kept. Earlier calibrations and results belong to the old
data, so check whether they still hold. If you changed `wetspa.json` by hand, the old file is
kept as `wetspa.json.bak`. A folder without a `package.json` is never replaced.

## Layout

| Path | Content |
|---|---|
| `wetspa.json` | WetSpa configuration, paths relative to the file |
| `grids/*.asc` | `watershed`, `link`, `runoff_co`, the soil and land-use grids, `slope`, `thiessen_p`, `thiessen_e`, `t0_h`, `delta_h`, `t0_s`, `delta_s`; `thiessen_t`, `moisture`, `imperviousness` when prepared |
| `tables/` | `P.txt`, `PET.txt`, and `T.txt`, `Q.txt`, `Q_<gauge>.txt` when built |
| `reports/` | `status.json`, `forcing.json`, `qc-report.md` of the project |
| `package.json` | Manifest (below) |
| `output/` | Written by `rffm-wetspa run`; not in the manifest |

## Checks

The package is written only when:

- `rffm-maps status` is `ready` or `warnings` (its errors are listed otherwise);
- every grid WetSpa reads is in the maps folder, all on the grid of `watershed.asc`;
- the forcing tables exist and `forcing.json` has the steps of the current `[forcing]`
  window (step, number of steps, first row); otherwise run `rffm-maps forcing` again;
- each gauge has a subbasin in `watershed.asc`;
- snow (`k_snow >= 0`) has `T.txt` and `thiessen_t.asc`.

## Configuration (`[package]` in `maps.toml`, optional)

```toml
[package]
output_dir = "run"                       # default for -o
config = { model = "semi", parameters = { kg = 0.01 } }  # merged into wetspa.json

[package.gauges.outlet]                  # a [[forcing.discharge]] name
subbasin = 3                             # or location = [x, y] in the project CRS
```

`wetspa.json` gets `title` (the project name), the paths, `dt_hours` from `[forcing]`,
`model = "distributed"`, `routing = "river"` and one gauge per `[[forcing.discharge]]`
(name with any character other than letters, digits and `_` replaced by `_`).
`config` may set any other key of the WetSpa configuration (`parameters`, `model`,
`runoff_scheme`, `maps`, ...); the paths, `dt_hours` and `gauges` belong to the package.
WetSpa's defaults hold for parameters left out, except that for a step other than
24 h the package sets `kg` to the a-priori 0.01 1/day converted to the step,
`1 − 0.99^(Δt/24)`, and for a step below 24 h `g_max` to 250 mm (rffm-wetspa [parameterization.md](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/parameterization.md)); `config` can still set it.

For a step below 24 h the package also sets `drainage_exponent = "brooks_corey"`, the drainage
equation of the thesis (rffm-wetspa [dmip2.md](https://github.com/AliSafari-IT/asafarim-docs/blob/main/ventures/rffm/wetspa/dmip2.md)).
Daily packages keep WetSpa's own default, `table`. It was chosen on hourly basins with a soil map
of the texture over 0 to 100 cm, so use such a map. Parameters calibrated with `table` do not fit
it: when you package an older hourly project again, calibrate again, or keep the old drainage with
`config = { drainage_exponent = "table" }`. With `legacy_compat` the key is left out.

Without `subbasin` or `location`, the first gauge sits on the subbasin of the catchment
outlet: the catchment cell with the smallest `t0_h`. Its table is also
`obs_discharge_file`, so `discharge.csv` carries `q_obs_m3s`. Further gauges need a
`subbasin` or a `location`.

## Manifest (`package.json`)

```json
{
  "stage": "package", "schema": 1, "package": "rffm-data-pipeline 0.1.0",
  "created": "2026-12-21T08:00:00Z", "model": "wetspa", "config": "wetspa.json",
  "project": {"name": "synthetic", "crs": "EPSG:32631", "dt_hours": 24, ...},
  "status": "ready", "warnings": [],
  "period": {"start": "2001-01-01", "end": "2001-01-31", "dt_hours": 24, "steps": 31,
             "label": "start", "first_row": "2001-01-01T00:00", "last_row": "2001-01-31T00:00"},
  "lattice": {"ncols": 60, "nrows": 80, "xll": 500000.0, "yll": 4500000.0, "cellsize": 30.0},
  "gauges": [{"name": "outlet", "file": "Q.txt", "subbasin": 1, "from": "outlet", "at_outlet": true}],
  "sources": {"maps": "...", "forcing": "...", "project": ".../maps.toml"},
  "files": [{"path": "grids/conductivity.asc", "bytes": 15020, "sha256": "..."}, ...]
}
```

`files` lists every file of the package except `package.json` itself; `schema` changes
only when a key is removed or changes meaning. A NetCDF bundle of the same content is
left to rffm-wetspa#15.

## CI

The `map-preparation` job packages `examples/synthetic` after `prepare` and `forcing`,
verifies it, and runs WetSpa on it. rffm-wetspa is private: the job clones it with the
repository secret `RFFM_WETSPA_TOKEN` (or `RFFM_PROJECT_TOKEN`), a token that can read
AliSafari-IT/rffm-wetspa. Without one the WetSpa run is skipped with a warning.
