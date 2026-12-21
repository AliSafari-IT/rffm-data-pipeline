"""project1 forcing regression (local only; project1 is private, nothing is written to the repo).

project1 keeps no raw station series, only its WetSpa station tables. This rebuilds the
tables from them and checks the result against the originals:

1. ``wetspa`` layout: the tables read back with the station layer (id -> NR1 column);
2. ``long`` and ``wide`` layouts: the same values written as raw series with the
   stations' ids (and the columns shuffled), as a data provider would deliver them;
3. the columns against the Thiessen grids in ``ArcView/Ascii``.

It also lists what the forcing QC finds in the tables (invalid values are kept here, so
that the rebuilt tables can still be compared with the originals), and the water balance
of each period: P, PET and Q in mm per year over the catchment of the first of
``ArcView/Ascii/{mask,watershed,basin}.asc`` found, P and PET weighted by the Thiessen
cells.

    python regression/forcing_project1.py PROJECT1_DIR OUTPUT_DIR

Prints a Markdown report (numbers only) and writes it to OUTPUT_DIR/forcing_report.md.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from rffm_data_pipeline.forcing import ForcingConfig, ForcingError, build_forcing
from rffm_data_pipeline.forcing.series import SeriesError, read_wetspa
from rffm_data_pipeline.forcing.stations import read_stations

REPO = Path(__file__).resolve().parents[1]
TABLES = [
    # (variable, file, station layer, start, end)
    ("precipitation", "P.txt", "Precip.shp", "1999-01-01", "2009-12-31"),
    ("pet", "PET.txt", "pet.shp", "1999-01-01", "2009-12-31"),
    ("precipitation", "P_2.txt", "Precip.shp", "2010-01-01", "2014-12-31"),
    ("pet", "PET_2.txt", "pet.shp", "2010-01-01", "2014-12-31"),
]
CATCHMENT = ("mask", "watershed", "basin")  # first grid found in ArcView/Ascii
PERIODS = [
    ("P.txt", "PET.txt", "Q.txt", "1999-01-01", "2009-12-31"),
    ("P_2.txt", "PET_2.txt", "Q_2.txt", "2010-01-01", "2014-12-31"),
]
GAUGES = [("Q.txt", "1999-01-01", "2009-12-31"), ("Q_2.txt", "2010-01-01", "2014-12-31")]


def matrix(path: Path) -> tuple[np.ndarray, np.ndarray]:
    series = read_wetspa(path)
    keys = sorted(series, key=int)
    return series[keys[0]].times, np.vstack([series[k].values for k in keys])


def write_long_and_wide(src: Path, stations, work: Path) -> tuple[Path, Path]:
    times, m = matrix(src)
    ids = {s.column: s.id for s in stations}
    dates = [str(t)[:10] for t in times]
    long = ["station,date,value"]
    for k in range(m.shape[0]):
        long += [f"{ids[k + 1]},{d},{v:g}" for d, v in zip(dates, m[k], strict=True)]
    order = list(range(m.shape[0]))[::-1]  # columns in another order than the table
    wide = ["date;" + ";".join(f"ST{ids[k + 1]}" for k in order)]
    for i, d in enumerate(dates):
        wide.append(d + ";" + ";".join(f"{m[k, i]:g}" for k in order))
    (work / "long.csv").write_text("\n".join(long) + "\n")
    (work / "wide.csv").write_text("\n".join(wide) + "\n")
    return work / "long.csv", work / "wide.csv"


def compare(new: Path, ref: Path) -> dict:
    t_new, a = matrix(new)
    t_ref, b = matrix(ref)
    rows = min(a.shape[1], b.shape[1])
    same_times = bool(np.array_equal(t_new[:rows], t_ref[:rows]))
    d = np.abs(a[:, :rows] - b[:, :rows])
    return {
        "rows": f"{a.shape[1]} / {b.shape[1]}",
        "columns": f"{a.shape[0]} / {b.shape[0]}",
        "times": "same" if same_times else "differ",
        "equal": float(np.mean(d <= 5e-4)),
        "max_abs": float(d.max()),
        "mean_new": float(a.mean()),
        "mean_ref": float(b.mean()),
    }


def qc_rows(name: str, table: dict) -> list[str]:
    """One QC row per station of a table's forcing.json entry."""
    rows = []
    for col in table.get("columns") or [table]:
        qc, gaps = col["qc"], col["gaps"]
        sid = col.get("station", col.get("gauge"))
        suspect = ", ".join(f"{k} {v['count']}" for k, v in qc["suspect"].items() if v["count"])
        warnings = "; ".join(w for w in table["qc_warnings"] if w.startswith(f"station {sid}:"))
        rows.append(
            f"| {name} | {sid} | {qc['invalid']['count']} | {suspect or 0} "
            f"| {gaps['missing_steps']} | {gaps['longest_gap']} | {warnings} |"
        )
    return rows


def balance_lines(project: Path, out: Path) -> list[str]:
    """The water balance of each period, built from the WetSpa tables together."""
    model, ascii_dir = project / "Model" / "Input", project / "ArcView" / "Ascii"
    layers = project / "ArcView" / "stations"
    grid = next(
        (ascii_dir / f"{n}.asc" for n in CATCHMENT if (ascii_dir / f"{n}.asc").exists()), None
    )
    lines = ["", "### Water balance of the project1 tables", ""]
    if grid is None:
        names = ", ".join(f"{n}.asc" for n in CATCHMENT)
        return lines + [f"No catchment grid ({names}) in {ascii_dir.name}: not computed."]
    for p_name, pet_name, q_name, start, end in PERIODS:
        stations = {"stations": None, "id_field": "id", "column_field": "nr1", "fill": [],
                    "layout": "wetspa", "qc": {"invalid": "keep"}}  # fmt: skip
        raw = {
            "project": {"output_dir": str(ascii_dir)},
            "forcing": {
                "dt_hours": 24, "start": start, "end": end,
                "precipitation": {**stations, "series": str(model / p_name),
                                  "stations": str(layers / "Precip.shp")},
                "pet": {**stations, "series": str(model / pet_name),
                        "stations": str(layers / "pet.shp")},
                "discharge": [{"name": "outlet", "series": str(model / q_name),
                               "layout": "wetspa", "file": q_name,
                               "catchment": str(grid)}],
            },
        }  # fmt: skip
        try:
            build_forcing(ForcingConfig.from_dict(raw, out), out / "balance" / q_name)
        except (ForcingError, SeriesError) as exc:
            lines += [f"{q_name}: not computed: {exc}", ""]
            continue
        text = (out / "balance" / q_name / "qc-report.md").read_text()
        lines += [f"#### {p_name}, {pet_name}, {q_name}", ""]
        lines += [*text[text.index("## Water balance") :].splitlines()[2:], ""]
    return lines


def main(project: Path, out: Path) -> int:
    out, project = out.resolve(), project.resolve()
    if out == REPO or REPO in out.parents:
        print(f"output must be outside the repository: {out}", file=sys.stderr)
        return 2
    model = project / "Model" / "Input"
    layers = project / "ArcView" / "stations"
    lines = [
        "### project1 forcing tables, rebuilt",
        "",
        "| table | layout | rows new / ref | columns | times | equal (≤ 5e-4) | max abs diff "
        "| mean new / ref | Thiessen columns used |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    qc_lines = [
        "",
        "### QC of the project1 tables",
        "",
        "| table | station | invalid | suspect | missing steps | longest gap | warnings |",
        "|---|---|---|---|---|---|---|",
    ]
    for variable, name, layer, start, end in TABLES:
        stations = read_stations(layers / layer, "id", "nr1")
        work = out / "work" / name.removesuffix(".txt")
        work.mkdir(parents=True, exist_ok=True)
        try:
            long, wide = write_long_and_wide(model / name, stations, work)
        except SeriesError as exc:
            lines.append(f"| {name} | all | not read: {exc} | | | | | | |")
            continue
        for layout, series, extra in (
            ("wetspa", model / name, {}),
            ("long", long, {}),
            ("wide", wide, {}),
        ):
            if layout == "wide":
                # Wide columns are named ST<id>: a layer whose ids carry the prefix.
                csv = work / "stations_st.csv"
                csv.write_text(
                    "id,nr1,x,y\n" + "".join(f"ST{s.id},{s.column},{s.x},{s.y}\n" for s in stations)
                )
                extra = {"stations": str(csv)}
            section = {"series": str(series), "layout": layout,
                       "stations": str(layers / layer), "id_field": "id",
                       "column_field": "nr1", "fill": [], "qc": {"invalid": "keep"},
                       **extra}  # fmt: skip
            raw = {
                "project": {"output_dir": str(project / "ArcView" / "Ascii")},
                "forcing": {"dt_hours": 24, "start": start, "end": end, variable: section},
            }
            cfg = ForcingConfig.from_dict(raw, work)
            cfg.tables[0].file = name
            result = build_forcing(cfg, out / layout)
            c = compare(result.tables[name], model / name)
            used = result.report["tables"][name]["thiessen"].get("columns_used")
            lines.append(
                f"| {name} | {layout} | {c['rows']} | {c['columns']} | {c['times']} | "
                f"{c['equal']:.2%} | {c['max_abs']:.3g} | {c['mean_new']:.4g} / "
                f"{c['mean_ref']:.4g} | {used} |"
            )
            if layout == "wetspa":
                qc_lines += qc_rows(name, result.report["tables"][name])
    for name, start, end in GAUGES:
        raw = {
            "forcing": {
                "dt_hours": 24, "start": start, "end": end,
                "discharge": [{"name": "outlet", "series": str(model / name),
                               "layout": "wetspa", "file": name}],
            }
        }  # fmt: skip
        try:
            result = build_forcing(ForcingConfig.from_dict(raw, out), out / "wetspa")
        except ForcingError as exc:
            lines.append(f"| {name} | wetspa | not read: {exc} | | | | | | |")
            continue
        c = compare(result.tables[name], model / name)
        lines.append(
            f"| {name} | wetspa | {c['rows']} | {c['columns']} | {c['times']} | "
            f"{c['equal']:.2%} | {c['max_abs']:.3g} | {c['mean_new']:.4g} / "
            f"{c['mean_ref']:.4g} | |"
        )
        qc_lines += qc_rows(name, result.report["tables"][name])
    report = "\n".join(lines + qc_lines + balance_lines(project, out)) + "\n"
    (out / "forcing_report.md").write_text(report)
    print(report)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2])))
