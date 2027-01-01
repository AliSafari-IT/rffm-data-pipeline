# Alternatives to the weather

What would the floods be with 10 % more rain, or with air that is two degrees warmer? What would the
record look like without its trend? To answer that, a model must run twice with only the weather
different. `rffm-maps` makes the second set of tables from the project of the first. It changes
neither the project nor its model folder.

```bash
rffm-maps step my-basin climate_series -o series.json     # years, months, trends, alternatives
echo '{"climate.name": "wet_warm", "climate.method": "change",
       "climate.precipitation": 10, "climate.temperature": 2, "climate.pet": "ratio"}' > choices.json
rffm-maps step my-basin climate --choices choices.json -o result.json
```

All steps up to `package` must be done. The website does the same through the runner.

**Neither method is a projection of a climate model**, and no probability belongs to the result.
Series of climate models, with their correction of bias, are a later step.

## Choices

| Choice | Meaning |
|---|---|
| `climate.name` | folder name: small letters, digits, `_` and `-` |
| `climate.method` | `change`: you give the change. `detrend`: the straight line through the yearly values goes away |
| `climate.precipitation` | for `change`: rainfall in %, from -100 to 200 |
| `climate.temperature` | for `change`: °C, from -10 to 10 |
| `climate.remove` | for `detrend`: `precipitation`, `temperature` or `both` |
| `climate.reference` | for `detrend`: the year whose level all years get |
| `climate.pet` | how evapotranspiration follows, see below. No default when the temperature changes |
| `climate.pet_percent` | for `climate.pet` = `percent`: evapotranspiration in %, from -100 to 200 |

Changes are one number for all months, or twelve with commas from January to December, such as
`"5,5,5,0,0,-10,-10,-10,0,0,5,5"`. A month is that of the start of the step.

## The methods

### `change`: the delta-change method

Every rainfall value is multiplied by `1 + percent / 100` of its month, and every temperature gets the
degrees of its month. Dry steps stay dry. This is a test of sensitivity: the days stay in their
order, no storm is new, and the heaviest storm gets the same factor as drizzle. Where short storms
respond more strongly to warming than the mean, such a uniform factor makes the highest intensities
too low ([Manola and others, 2018](https://doi.org/10.5194/hess-22-3777-2018)).

### `detrend`: the record without its straight line

From the calendar years that the record covers whole, at least 10:

1. The mean of the basin per year: rainfall in mm, temperature in °C. Each station counts by the
   area that is nearest to it (`thiessen_*.asc`).
2. The least-squares line `L(year)` through them.
3. With the year of reference `r`, rainfall gets the factor `L(r) / L(year)` and temperature the
   shift `L(r) - L(year)`. Each calendar year has one value, for all stations.

Years before or after the whole ones get the line too. The year of reference keeps its own days. After
that the yearly temperature has no slope left but that of rounding. A factor leaves a very small slope in the rainfall.

All new values have the decimals of the tables of the project, and the means before and after are
those of the files. A change that is too small for these decimals is refused.

The program tells beside it, for you to judge:

- the slope with its 95 % confidence interval (least squares, independent residuals);
- the slope of Theil and Sen with its interval, which single years hardly change;
- the p-value of the test of Mann and Kendall. Above 0.05 the trend can be chance, and a note
  says so. The choice stays yours;
- the correlation of the residuals with those of the year before. When it is high, tests find a
  trend too easily ([Wang and others, 2020](https://doi.org/10.3389/feart.2020.00014)).

A detrended record is **not the weather of a world without climate change**. The line can have
natural causes, and what stays can hold effects of climate change. Studies that make such a record
say that it does not attribute anything to emissions either
([Mengel and others, 2021](https://doi.org/10.5194/gmd-14-5269-2021)). That study also changes the
number of wet days. This method does not.

### Evapotranspiration

| `climate.pet` | When | What happens |
|---|---|---|
| `recompute` | the project calculates it from temperature | the same formula, settings and raw series again, with the changed temperatures |
| `ratio` | the project has a measured series, and temperatures | each month of the record gets the factor `Σ max(T' + 5, 0) / Σ max(T + 5, 0)` over its days: Oudin's formula after and before, in which radiation falls out. `T` is the mean of the basin |
| `percent` | always | you give the change |
| `unchanged` | always | it stays. Without snow the model then does not feel the temperature, so a change of temperature alone is refused |

Formulas that use temperature alone leave out radiation, humidity and wind, and can react too strongly
to warming. In one study for France, Hamon's formula gave by far the largest increase, while Oudin's
gave a trend like that of Penman-Monteith
([Lemaitre-Basset and others, 2022](https://doi.org/10.5194/hess-26-2147-2022)). Another basin can
be different, so try more than one choice when the result depends on it.

## What it makes

`climate-alternatives/<name>/` has:

| File | Content |
|---|---|
| `tables/` | `P.txt`, `PET.txt` and `T.txt`, each only when it changes. `T.txt` is only there when the model reads temperatures |
| `yearly.csv` | rainfall, evapotranspiration and temperature of the basin per year, before and after |
| `climate.json` | the choices, the trends that were removed, the change per year, month and in total, notes, limitations, and the SHA-256 of every table before and after (`format` `rffm-climate`, `schema` 1) |

To run it, give each file of `tables` in `climate.json` to the model as the `input` that it names, such as
`inputs.precip_file` in a run config of rffm-simulation-engine.

The original tables and series stay where they are. An alternative is never overwritten: the same
choices for the same weather give the one that is there, and other choices under that name are refused.

## What makes the comparison fair

- The tables in the model folder must have the SHA-256 of `package.json`.
- A table that changes is first written again with the present values. It must equal the one in the
  model folder byte for byte. With `recompute`, evapotranspiration is also calculated again from the
  present temperatures, and must come out the same. Otherwise a changed series or program would hide in
  the comparison as an effect of the weather.
- A model that reads gridded weather is refused, because its maps would not change.
- Calibrated parameters, land cover, soil, and the first soil moisture stay the same. Leave out a
  warm-up period, and note as an assumption that the calibration holds for the other weather.

Steps longer than a day have no method yet.
