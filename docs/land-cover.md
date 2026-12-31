# Alternatives to the land cover

What would the floods be with more forest, or with a larger town? To answer that, a model must run
twice with only the land cover different. `rffm-maps` makes the second set of maps from the project
of the first. It changes neither the project nor its model folder.

```bash
rffm-maps step my-basin landcover_places -o places.json     # subbasins, classes, alternatives
echo '{"landcover.name": "town_grows", "landcover.method": "convert",
       "landcover.from": "10,12", "landcover.to": 13,
       "landcover.subbasins": "3", "landcover.upstream": false}' > choices.json
rffm-maps step my-basin landcover --choices choices.json -o result.json
```

All steps up to `package` must be done. The website does the same through the runner.

## Choices

| Choice | Meaning |
|---|---|
| `landcover.name` | folder name: small letters, digits, `_` and `-` |
| `landcover.method` | `convert`: every cell of the chosen classes gets another class. `map`: the cells get their class from a second map |
| `landcover.subbasins` | where: numbers of `watershed.asc` such as `1-3, 7`, or `all` |
| `landcover.upstream` | also every subbasin that drains into those |
| `landcover.from`, `landcover.to` | for `convert`: numbers of classes or `all`, and the new class |
| `landcover.map`, `landcover.translate` | for `map`: a file in the project, and how to read its numbers: `project` (as the present map), `none` (they are those of the model), or a ready table |

A change of a part of a class, such as 25 % of the grassland, is not possible yet.

## What it makes

`land-cover-alternatives/<name>/` has:

| File | Content |
|---|---|
| `grids/` | every map of the model folder. The maps that follow from the land cover are new, the others are copies |
| `landuse_before.asc`, `landuse.asc` | the land cover now and in the alternative, in the numbers of the model |
| `landcover.json` | the choices, the subbasins that they led to, the transitions with cells and km², the average of each new map over the chosen cells before and after, and the SHA-256 of every file (`format` `rffm-landcover`, `schema` 1) |

To run it, give its `grids/` folder to the model in place of its own maps. `grid_dir` in
`landcover.json` is that folder, from the project folder. Use it as `inputs.grid_dir` in a run config
of rffm-simulation-engine, or as `grid_dir` in a settings file of WetSpa that `extends` the basin; there the path starts from the
folder of that settings file.

An alternative is never overwritten. The same choices for the same model give the one that is
there. Under that name, other choices are refused, and so is another table, translation or map of
the model since then.

## What makes the comparison fair

- The maps of the present land cover are made again first. They must equal those in the model
  folder byte for byte, otherwise nothing is made: a changed table or program would hide in the
  comparison as an effect of the land cover.
- Every map in the model folder must still have the SHA-256 of `package.json`.
- A second map must have a class in every chosen cell where the present map has one. Where the
  present map is empty, the alternative is empty too. The model can still count other cells, because
  WetSpa leaves out cells without roots or runoff. `active_cells` has both numbers, and a note tells
  when they differ.
- A map of paved areas (`imperviousness.asc`) does not follow the land cover, so a model with one
  is refused.

## What changes in WetSpa

Nine maps that WetSpa reads: `rootdepth`, `interc_max`, `interc_min`, `runoff_co`, `depression`,
`t0_h`, `delta_h`, `t0_s` and `delta_s`. They come from the same tables and formulas as in the steps
`landuse`, `runoff` and `routing`. The travel times of cells outside the chosen subbasins can change
when their water crosses land that changes. `landcover.json` counts those cells per map.

Not in the comparison:

- Potential evapotranspiration does not follow the land cover. Forest and grass get the same
  series and the same factor.
- Streams keep their course, size and roughness, and soils keep their properties.
- Calibrated parameters stay those of the present land cover. Whether they hold for another one
  is an assumption of the experiment, not a result.
- Every cell gets the table value of its class. Nothing is measured for the new land cover.
- The first soil moisture is a share of field capacity and root depth, so its depth in mm differs
  between the two models. Leave out a warm-up period.

`landcover.json` repeats these as `limitations`, so that a report can state them.
