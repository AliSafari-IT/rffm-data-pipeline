"""WetSpa recipe: the parameter maps of the ArcView WetSpa extension (WetSpa2009.avx).

Each formula is the one in the extension's Avenue scripts, including their odd divisors
(``/100.0001`` turns a scaled-integer table value into its unit), so that a project's own
legacy ``.dbf`` tables give the same maps as ArcView did. Script per map:

=================  ======================  ============================================
map                Avenue script           formula
=================  ======================  ============================================
conductivity       WetSpa.Conductivity     ks / 100.0001                     (mm/h)
porosity           WetSpa.Porosity         porosity / 1000.0001
fieldcap           WetSpa.FieldCapacity    fc / 1000.0001
residual           WetSpa.ResidualMoisture rm / 1000.0001
poreindex          WetSpa.PoreIndex        p_index / 10.0001
wiltingpoint       WetSpa.WiltingPoint     wp / 1000.0001
maxsatur           WetSpa.MaxSaturation    max_s / 100.0001
rootdepth          WetSpa.RootDepth        root / 10.0001                    (m)
v_fraction         WetSpa.VegetatedFraction fraction / 100.0001
interc_max/min     WetSpa.Interception     i_max, i_min / 100.0001           (mm)
lai_max/min        WetSpa.LAI              lai_max, lai_min / 10.0001
runoff_co          WetSpa.RunoffCoeff      C0 + (1 − C0)·S/(S + S0); urban: C(1 − imp) + imp
depression         WetSpa.Depression       exp(ln(Dmax/100.0001 + 0.0001) − 9.5·S)  (mm)
radius             WetSpa.Radius           a·((acc + 1)·cell²/10⁶)^b         (m)
manning            WetSpa.Manning          land: n/100.001; channel: 3 options
velocity           WetSpa.Velocity         n⁻¹·R^(2/3)·√S, clamped           (m/s)
t0_h               WetSpa.t0_h             FLOWLENGTH(dir, 1/c)/3600, c = 5v/3  (h)
delta_h            WetSpa.Delta_h          √FLOWLENGTH(dir, 2D/c³)/3600, D = vR/(2S)  (h)
t0_s, delta_s      WetSpa.t0_s, Delta_s    same, weights 0 on the link cells  (h)
moisture           WetSpa.InitialMoisture  topographic wetness index, scaled (optional)
=================  ======================  ============================================

S is the slope as a fraction (slope.asc / 100); C0, S0 and Dmax are looked up by
``index = landuse_group·100 + soil``, with ``landuse_group`` from ``landuse_reclass``.
"""

from __future__ import annotations

from importlib import resources
from pathlib import Path
from typing import Any

import numpy as np

from .. import d8, tables
from ..grid import Grid, Lattice
from ..terrain import TerrainMaps
from .base import Recipe, RecipeInputs, RecipeOutput, terrain_maps

DEFAULT_TABLES = resources.files("rffm_data_pipeline.maps.recipes") / "wetspa_tables"

TABLE_NAMES = (
    "soil_remap",
    "landuse_remap",
    "landuse_reclass",
    "runoff_coefficient",
    "depression",
    "radius",
)

SOIL_MAPS = {
    # map: (column, divisor)
    "conductivity": ("ks", 100.0001),
    "porosity": ("porosity", 1000.0001),
    "fieldcap": ("fc", 1000.0001),
    "residual": ("rm", 1000.0001),
    "poreindex": ("p_index", 10.0001),
    "wiltingpoint": ("wp", 1000.0001),
    "maxsatur": ("max_s", 100.0001),
}
OPTIONAL_SOIL_MAPS = {"arith_g": ("g_arith", 1.0), "geome_g": ("g_geo", 1.0)}
LANDUSE_MAPS = {
    "rootdepth": ("root", 10.0001),
    "v_fraction": ("fraction", 100.0001),
    "interc_max": ("i_max", 100.0001),
    "interc_min": ("i_min", 100.0001),
    "lai_max": ("lai_max", 10.0001),
    "lai_min": ("lai_min", 10.0001),
}

DEFAULTS: dict[str, Any] = {
    "tables": None,  # folder with project tables (.csv or .dbf); defaults fill the gaps
    "radius_frequency": "T2",  # column of radius table: T2, T10 or T100
    "landuse_manning_divisor": 100.001,
    # Channel Manning's n: "interpolate" between lowest (n at order 1) and highest order,
    # "table" (the Avenue script's table row 14), or "constant".
    "channel_manning": {"method": "interpolate", "lowest_order": 0.055, "highest_order": 0.025},
    "velocity_limits": [0.005, 3.0],  # m/s; [] disables clamping
    "impervious": 0.30,  # impervious share of urban cells
    "urban_classes": [13],  # land-use classes treated as urban (IGBP 13)
    "initial_moisture": None,  # {"min_saturation": 0.0..1.0} to write moisture.asc
    "optional_maps": [],  # any of "arith_g", "geome_g"
    "write_intermediate": True,  # manning, radius, velocity, flowdir, ... in intermediate/
}


class WetSpa(Recipe):
    name = "wetspa"
    maps = (
        "elevation", "mask", "slope", "link", "watershed",
        *SOIL_MAPS, *LANDUSE_MAPS,
        "runoff_co", "depression", "t0_h", "delta_h", "t0_s", "delta_s",
    )  # fmt: skip
    needs_landuse = True
    needs_soil = True

    def steps(self):
        from .wetspa_steps import WETSPA_STEPS

        return WETSPA_STEPS

    def map_info(self):
        from .wetspa_steps import WETSPA_MAPS

        return WETSPA_MAPS

    landcover_active = ("rootdepth", "runoff_co")
    landcover_limits = (
        "Potential evapotranspiration does not follow the land cover: the series and its one "
        "correction factor stay the same. Actual evapotranspiration only changes through root "
        "depth, interception and the water that is stored.",
        "Streams keep their course, size and roughness. Only the roughness of the land changes.",
        "Soil properties and all calibrated parameters stay those of the present land cover.",
        "Every cell gets the values of its class from the tables of the model. Nothing is "
        "measured or calibrated for the new land cover.",
        "The first soil moisture is a share of field capacity and root depth, so its depth in mm "
        "differs between land covers. Leave out a warm-up period before you compare.",
    )

    def landcover_maps(self, work, landuse):
        from .wetspa_steps import landcover_maps

        return landcover_maps(work, landuse)

    def class_names(self, options: dict[str, Any], table_dirs: list[Path]) -> dict[str, dict]:
        tabs, _ = _project_tables(merge_options(options), table_dirs)
        columns = {"landuse": ("landuse_remap", "category", "cover"),
                   "soil": ("soil_remap", "soiltype", "soil")}  # fmt: skip
        # A table of a project can lack the names; nothing is calculated with them.
        return {
            key: {int(r[number]): str(r[name]) for r in tabs[table] if number in r and name in r}
            for key, (table, number, name) in columns.items()
        }

    def unknown_classes(
        self,
        landuse: np.ndarray | None,
        soil: np.ndarray | None,
        options: dict[str, Any],
        table_dirs: list[Path],
    ) -> list[str]:
        """Numbers without a row in the tables: their cells would get no value in the maps."""
        tabs, _ = _project_tables(merge_options(options), table_dirs)
        found = []
        known_soil = set(tables.mapping(tabs["soil_remap"], "soiltype", "ks"))
        known_landuse = set(tables.mapping(tabs["landuse_remap"], "category", "root"))
        group = tables.mapping(tabs["landuse_reclass"], "frmcover", "outcover")
        if landuse is not None:
            numbers = _classes(landuse)
            found += _unknown("landuse", numbers, "landuse_remap", known_landuse)
            rest = numbers[np.isin(numbers, list(known_landuse))]
            found += _unknown("landuse", rest, "landuse_reclass", set(group))
        if soil is not None:
            found += _unknown("soil", _classes(soil), "soil_remap", known_soil)
        if landuse is None or soil is None or landuse.shape != soil.shape:
            return found
        # Runoff and depression need a row per pair: landuse_group * 100 + soil.
        both = ~np.isnan(landuse) & ~np.isnan(soil)
        lu, so = landuse[both].astype(np.int64), soil[both].astype(np.int64)
        both = np.isin(lu, list(known_landuse & set(group))) & np.isin(so, list(known_soil))
        index = tables.reclass(lu[both], group, np.ones(int(both.sum()), dtype=bool)) * 100
        index = index.astype(np.int64) + so[both]
        for name, column in (("runoff_coefficient", "runoff"), ("depression", "d_max")):
            known = set(tables.mapping(tabs[name], "index", column))
            found += _unknown("land-use group x 100 + soil", index, name, known)
        return found

    def build(self, inputs: RecipeInputs) -> RecipeOutput:
        opts = merge_options(inputs.options)
        t = inputs.terrain
        lat = t.lattice
        mask = t.mask
        if inputs.landuse is None or inputs.soil is None:
            raise ValueError("the WetSpa recipe needs landuse and soil maps")
        landuse_valid = mask & inputs.landuse.valid
        soil_valid = mask & inputs.soil.valid
        landuse = np.where(landuse_valid, np.nan_to_num(inputs.landuse.data), 0).astype(np.int64)
        soil = np.where(soil_valid, np.nan_to_num(inputs.soil.data), 0).astype(np.int64)

        unknown = self.unknown_classes(
            np.where(mask, inputs.landuse.as_float(), np.nan),
            np.where(mask, inputs.soil.as_float(), np.nan),
            inputs.options,
            inputs.table_dirs,
        )
        if unknown:
            raise tables.TableError("; ".join(unknown))
        tabs, used = _project_tables(opts, inputs.table_dirs)

        generic = terrain_maps(t)
        maps: dict[str, Grid] = {k: generic[k] for k in ("elevation", "mask", "slope")}
        maps["link"] = generic["link"]
        maps["watershed"] = generic["watershed"]
        for key in t.thiessen:
            maps[f"thiessen_{key}"] = generic[f"thiessen_{key}"]

        maps.update(soil_maps(soil, soil_valid, lat, tabs, opts))
        maps.update(landuse_maps(landuse, landuse_valid, lat, tabs))
        maps.update(runoff_maps(landuse, landuse_valid, soil, soil_valid, t.slope, lat, tabs, opts))
        routing, routing_inter = routing_maps(t, landuse, landuse_valid, tabs, opts)
        maps.update(routing)

        notes = []
        if opts["initial_moisture"] is not None:
            maps["moisture"], smin = moisture_map(t, opts)
            notes.append(f"moisture.asc from the wetness index, min. saturation {smin}")

        intermediate = {}
        if opts["write_intermediate"]:
            intermediate = {
                "flowdir": generic["flowdir"],
                "flowacc": generic["flowacc"],
                "streamnet": generic["streamnet"],
                "streamorder": generic["streamorder"],
                **routing_inter,
            }
        return RecipeOutput(maps=maps, intermediate=intermediate, notes=notes, tables=used)


def soil_maps(
    soil: np.ndarray, valid: np.ndarray, lat: Lattice, tabs: dict, opts: dict[str, Any]
) -> dict[str, Grid]:
    """The maps that follow from the soil texture alone."""
    out = {}
    for name, (col, div) in {**SOIL_MAPS, **_optional(opts, OPTIONAL_SOIL_MAPS)}.items():
        values = tables.reclass(soil, tables.mapping(tabs["soil_remap"], "soiltype", col), valid)
        out[name] = Grid(values / div, lat)
    return out


def landuse_maps(
    landuse: np.ndarray, valid: np.ndarray, lat: Lattice, tabs: dict
) -> dict[str, Grid]:
    """The maps that follow from the land use alone."""
    out = {}
    for name, (col, div) in LANDUSE_MAPS.items():
        table = tables.mapping(tabs["landuse_remap"], "category", col)
        out[name] = Grid(tables.reclass(landuse, table, valid) / div, lat)
    return out


def runoff_maps(
    landuse: np.ndarray,
    landuse_valid: np.ndarray,
    soil: np.ndarray,
    soil_valid: np.ndarray,
    slope_pct: np.ndarray,
    lat: Lattice,
    tabs: dict,
    opts: dict[str, Any],
) -> dict[str, Grid]:
    """Runoff coefficient and depression storage, from land use, soil and slope."""
    s = slope_pct / 100.0
    group = tables.reclass(
        landuse, tables.mapping(tabs["landuse_reclass"], "frmcover", "outcover"), landuse_valid
    )
    valid = landuse_valid & soil_valid & ~np.isnan(group)
    index = np.where(valid, np.nan_to_num(group) * 100 + soil, 0).astype(np.int64)
    runoff = runoff_coefficient(index, valid, s, landuse, tabs["runoff_coefficient"], opts)
    return {
        "runoff_co": Grid(runoff, lat),
        "depression": Grid(depression(index, valid, s, tabs["depression"]), lat),
    }


def routing_maps(
    t: TerrainMaps,
    landuse: np.ndarray,
    landuse_valid: np.ndarray,
    tabs: dict,
    opts: dict[str, Any],
) -> tuple[dict[str, Grid], dict[str, Grid]]:
    """The travel times, and the radius, roughness and velocity they come from."""
    lat, s = t.lattice, t.slope / 100.0
    radius = hydraulic_radius(t.accumulation, lat.cellsize, tabs["radius"], opts)
    manning = manning_n(
        landuse, landuse_valid, t.stream_order, t.streams, tabs["landuse_remap"], opts
    )
    velocity = flow_velocity(manning, radius, s, opts)
    times = travel_times(t.network, lat.cellsize, velocity, radius, s, t.links > 0)
    maps = {name: Grid(np.where(t.mask, values, np.nan), lat) for name, values in times.items()}
    return maps, {
        "radius": Grid(np.where(t.mask, radius, np.nan), lat),
        "manning": Grid(manning, lat),
        "velocity": Grid(velocity, lat),
    }


def moisture_map(t: TerrainMaps, opts: dict[str, Any]) -> tuple[Grid, float]:
    """The initial moisture, and the lowest saturation it was made with."""
    smin = float((opts["initial_moisture"] or {}).get("min_saturation", 0.0))
    values = initial_moisture(t.accumulation, t.slope, t.lattice.cell_area, smin)
    return Grid(values, t.lattice), smin


def merge_options(options: dict[str, Any]) -> dict[str, Any]:
    unknown = set(options) - set(DEFAULTS)
    if unknown:
        raise ValueError(f"[wetspa] unknown keys: {', '.join(sorted(unknown))}")
    out = dict(DEFAULTS)
    out.update(options)
    channel = dict(DEFAULTS["channel_manning"]) if out["channel_manning"] is not None else {}
    if isinstance(options.get("channel_manning"), dict):
        if options["channel_manning"].get("method", "interpolate") != "interpolate":
            channel = {}
        channel.update(options["channel_manning"])
    out["channel_manning"] = channel
    return out


def _optional(opts: dict[str, Any], table: dict[str, tuple[str, float]]):
    wanted = set(opts.get("optional_maps") or [])
    unknown = wanted - set(table)
    if unknown:
        raise ValueError(f"[wetspa] unknown optional maps: {', '.join(sorted(unknown))}")
    return {k: v for k, v in table.items() if k in wanted}


def _project_tables(opts: dict[str, Any], table_dirs: list[Path]):
    """:func:`load_tables` with ``[wetspa] tables`` before the project's own folders."""
    search = [Path(p) for p in table_dirs]
    if opts["tables"]:
        search.insert(0, Path(opts["tables"]))
    return load_tables(search)


def _classes(values: np.ndarray) -> np.ndarray:
    return values[~np.isnan(values)].astype(np.int64)


def _unknown(what: str, numbers: np.ndarray, table: str, known: set[int]) -> list[str]:
    return tables.unknown_message(
        what,
        numbers,
        f"the table {table}",
        known,
        "Translate the map first ([translate] in maps.toml), or add rows to your own tables",
    )


def load_tables(search: list[Path]) -> tuple[dict[str, list[tables.Row]], dict[str, str]]:
    """Each table from the first search folder that has it, else the packaged default."""
    out, used = {}, {}
    default_dir = Path(str(DEFAULT_TABLES))
    for name in TABLE_NAMES:
        path = tables.find_table(name, [*search, default_dir])
        if path is None:
            raise tables.TableError(f"no table '{name}' (.csv or .dbf)")
        out[name] = tables.read_table(path)
        used[name] = "default" if path.parent == default_dir else str(path)
    return out, used


def runoff_coefficient(
    index: np.ndarray,
    valid: np.ndarray,
    s: np.ndarray,
    landuse: np.ndarray,
    rows: list[tables.Row],
    opts: dict[str, Any],
) -> np.ndarray:
    """WetSpa.RunoffCoeff: C = C0 + (1 − C0)·S/(S + S0); urban cells C·(1 − imp) + imp."""
    c0 = tables.reclass(index, tables.mapping(rows, "index", "runoff"), valid) / 100.0001
    s0 = tables.reclass(index, tables.mapping(rows, "index", "slope0"), valid) / 1000.0001
    with np.errstate(invalid="ignore", divide="ignore"):
        c = c0 + (1.0 - c0) * s / (s + s0)
    imp = float(opts["impervious"])
    urban = np.isin(landuse, list(opts["urban_classes"] or []))
    return np.where(urban, c * (1.0 - imp) + imp, c)


def depression(
    index: np.ndarray, valid: np.ndarray, s: np.ndarray, rows: list[tables.Row]
) -> np.ndarray:
    """WetSpa.Depression: exp(ln(Dmax + 0.0001) − 9.5·S), Dmax in mm, S as a fraction."""
    dmax = tables.reclass(index, tables.mapping(rows, "index", "d_max"), valid) / 100.0001
    return np.exp(np.log(dmax + 0.0001) + s * (-9.5))


def hydraulic_radius(
    acc: np.ndarray, cellsize: float, rows: list[tables.Row], opts: dict[str, Any]
) -> np.ndarray:
    """WetSpa.Radius: R = a·A^b, A = (acc + 1)·cell² in km²; a, b by return period."""
    freq = str(opts["radius_frequency"]).lower()
    coeff = {str(r["coeff"]).strip().lower(): r for r in rows}
    try:
        a, b = float(coeff["a"][freq]), float(coeff["b"][freq])
    except KeyError:
        raise tables.TableError(f"radius table has no a/b for '{freq}'") from None
    area = (acc + 1.0) * cellsize * cellsize / 1_000_000.0
    return a * np.power(area, b)


def manning_n(
    landuse: np.ndarray,
    landuse_valid: np.ndarray,
    order: np.ndarray,
    streams: np.ndarray,
    rows: list[tables.Row],
    opts: dict[str, Any],
) -> np.ndarray:
    """WetSpa.Manning: land n from the table; channel n by one of three methods.

    ``interpolate`` (method 1): n = n_low − (O − 1)/(O_max − 1)·(n_low − n_high), with
    n_low at order 1 (``lowest_order``) and n_high at the highest order. ``table``
    (method 2): the n of the table's 14th row (``ReturnValue(field, 13)``) / 100.001.
    ``constant`` (method 3): ``value``.
    """
    table = tables.mapping(rows, "category", "manning")
    land = tables.reclass(landuse, table, landuse_valid) / float(opts["landuse_manning_divisor"])
    ch = opts["channel_manning"]
    method = ch.get("method", "interpolate")
    if method == "interpolate":
        n_low, n_high = float(ch["lowest_order"]), float(ch["highest_order"])
        omax = float(order[streams].max()) if streams.any() else 1.0
        if omax > 1:
            t1 = (order - 1.0) * 10000.0 / (omax - 1.0)
            channel = (n_low * 10000.0 - t1 * (n_low - n_high)) / 10000.0
        else:
            channel = np.full(order.shape, n_low)
    elif method == "table":
        row = int(ch.get("table_row", 13))
        channel = np.full(order.shape, float(tables.column(rows, "manning")[row]) / 100.001)
    elif method == "constant":
        channel = np.full(order.shape, float(ch["value"]))
    else:
        raise ValueError(f"channel_manning.method '{method}' not in interpolate, table, constant")
    return np.where(streams, channel, land)


def flow_velocity(
    manning: np.ndarray, radius: np.ndarray, s: np.ndarray, opts: dict[str, Any]
) -> np.ndarray:
    """WetSpa.Velocity: v = n⁻¹·R^(2/3)·√S, then clamped to [lower, upper]."""
    with np.errstate(invalid="ignore", divide="ignore"):
        v = np.power(manning, -1.0) * np.power(radius, 2.0 / 3.0) * np.sqrt(s)
    limits = opts["velocity_limits"]
    if limits:
        lower, upper = float(limits[0]), float(limits[1])
        v = np.where(v < lower, lower, v)
        v = np.where(v > upper, upper, v)
    return v


def travel_times(
    net: d8.FlowNetwork,
    cellsize: float,
    velocity: np.ndarray,
    radius: np.ndarray,
    s: np.ndarray,
    link_cells: np.ndarray,
) -> dict[str, np.ndarray]:
    """t0_h, delta_h (to the outlet) and t0_s, delta_s (to the subcatchment's river), h.

    Celerity c = 5v/3, dispersion D = v·R/(2S); weights 1/c and 2D/c³ summed along the
    flow path (ESRI weighted FLOWLENGTH). For the subcatchment maps the weights are 0 on
    the link cells, so the sum stops where the flow joins the river.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        celerity = velocity * 5.0 / 3.0
        damp = velocity * radius / (s * 2.0)
        w_mean = np.power(celerity, -1.0)
        w_var = damp * 2.0 / np.power(celerity, 3)
    hill = np.where(link_cells, 0.0, 1.0)
    return {
        "t0_h": d8.flow_length(net, cellsize, w_mean) / 3600.0,
        "delta_h": np.sqrt(d8.flow_length(net, cellsize, w_var)) / 3600.0,
        "t0_s": d8.flow_length(net, cellsize, w_mean * hill) / 3600.0,
        "delta_s": np.sqrt(d8.flow_length(net, cellsize, w_var * hill)) / 3600.0,
    }


def initial_moisture(
    acc: np.ndarray, slope_pct: np.ndarray, cell_area: float, min_saturation: float
) -> np.ndarray:
    """WetSpa.InitialMoisture: relative saturation from Wi = ln((acc + 1)·cell²/slope).

    Linear from ``min_saturation`` at the lowest Wi to 1 at 0.8·max(Wi), 1 above.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        wi = np.log((acc + 1.0) * cell_area / slope_pct)
    wi_min, wi_max = np.nanmin(wi), np.nanmax(wi)
    upper = wi_max * 0.8
    aa = (1.0 - min_saturation) / (upper - wi_min)
    bb = min_saturation - aa * wi_min
    return np.where(wi > upper, 1.0, wi * aa + bb)
