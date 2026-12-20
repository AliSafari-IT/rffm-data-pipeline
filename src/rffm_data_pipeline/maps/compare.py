"""Compare derived maps with reference maps (e.g. the ArcView WetSpa grids of a project).

For each map present in both folders the report gives the share of cells matching within
a tolerance, and statistics of the difference. ID maps (links, subcatchments, Thiessen)
are compared after relabelling each derived ID to the reference ID it overlaps most, since
two tools may number the same links differently. Only numbers are reported, no cell data.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from .grid import read_ascii

#: Maps whose values are identifiers, not quantities.
CATEGORICAL = {"link", "watershed", "mask", "flowdir", "streamnet"}
CATEGORICAL_PREFIXES = ("thiessen_",)


@dataclass
class Tolerance:
    abs: float = 0.0
    rel: float = 1e-4


#: Strict tolerance: the same value up to float32 rounding (ArcView stored float32).
STRICT = Tolerance(abs=0.0, rel=1e-4)
DEFAULT_TOLERANCE = STRICT

#: Tolerances for end-to-end comparisons, where flow paths may differ: a cell "matches"
#: if it is within these of the reference.
TOLERANCES: dict[str, Tolerance] = {
    "elevation": Tolerance(abs=0.5, rel=0.0),
    "slope": Tolerance(abs=0.01, rel=0.01),
    "runoff_co": Tolerance(abs=0.01, rel=0.0),
    "depression": Tolerance(abs=0.01, rel=0.01),
    "moisture": Tolerance(abs=0.05, rel=0.0),
    "t0_h": Tolerance(abs=0.01, rel=0.05),
    "delta_h": Tolerance(abs=0.01, rel=0.05),
    "t0_s": Tolerance(abs=0.01, rel=0.05),
    "delta_s": Tolerance(abs=0.01, rel=0.05),
    "flowacc": Tolerance(abs=0.5, rel=0.01),
    "streamorder": Tolerance(abs=0.5, rel=0.01),
    "radius": Tolerance(abs=0.0, rel=0.01),
    "manning": Tolerance(abs=0.0, rel=0.01),
    "velocity": Tolerance(abs=0.0, rel=0.01),
}


@dataclass
class MapComparison:
    name: str
    kind: str  # "value" or "id"
    ref_cells: int
    new_cells: int
    common_cells: int
    match_share: float  # share of common cells within tolerance (ids: after relabelling)
    same_share: float  # share of common cells equal up to STRICT (ids: raw ids equal)
    mean_diff: float | None = None  # new − ref
    mae: float | None = None
    rmse: float | None = None
    max_abs: float | None = None
    p95_abs: float | None = None
    ref_mean: float | None = None
    new_mean: float | None = None
    corr: float | None = None
    tolerance: str = ""

    def as_dict(self) -> dict:
        return asdict(self)


def is_categorical(name: str) -> bool:
    return name in CATEGORICAL or name.startswith(CATEGORICAL_PREFIXES)


def compare_arrays(
    name: str, new: np.ndarray, ref: np.ndarray, tol: Tolerance | None = None
) -> MapComparison:
    """Compare two float arrays (NaN = nodata) of the same shape.

    ``tol`` defaults to :data:`STRICT`; pass ``TOLERANCES.get(name)`` for end-to-end runs.
    """
    tol = tol or STRICT
    nv, rv = ~np.isnan(new), ~np.isnan(ref)
    both = nv & rv
    n_common = int(both.sum())
    a, b = new[both], ref[both]
    if is_categorical(name):
        exact = float(np.mean(a == b)) if n_common else 0.0
        relabelled = _relabel(a.astype(np.int64), b.astype(np.int64))
        match = float(np.mean(relabelled == b)) if n_common else 0.0
        return MapComparison(name, "id", int(rv.sum()), int(nv.sum()), n_common, match, exact)
    if n_common == 0:
        return MapComparison(name, "value", int(rv.sum()), int(nv.sum()), 0, 0.0, 0.0)
    diff = a - b
    adiff = np.abs(diff)
    within = adiff <= tol.abs + tol.rel * np.abs(b)
    same = adiff <= STRICT.abs + STRICT.rel * np.abs(b)
    corr = None
    if a.std() > 0 and b.std() > 0:
        corr = float(np.corrcoef(a, b)[0, 1])
    return MapComparison(
        name=name,
        kind="value",
        ref_cells=int(rv.sum()),
        new_cells=int(nv.sum()),
        common_cells=n_common,
        match_share=float(within.mean()),
        same_share=float(same.mean()),
        mean_diff=float(diff.mean()),
        mae=float(adiff.mean()),
        rmse=float(np.sqrt(np.mean(diff * diff))),
        max_abs=float(adiff.max()),
        p95_abs=float(np.percentile(adiff, 95)),
        ref_mean=float(b.mean()),
        new_mean=float(a.mean()),
        corr=corr,
        tolerance=_tol_text(tol),
    )


def _tol_text(tol: Tolerance) -> str:
    parts = []
    if tol.abs:
        parts.append(f"{tol.abs:g}")
    if tol.rel:
        parts.append(f"{tol.rel:.2%}".replace(".00%", "%"))
    return " + ".join(parts) or "0"


def _relabel(new: np.ndarray, ref: np.ndarray) -> np.ndarray:
    """Map each new ID to the reference ID it overlaps most."""
    if new.size == 0:
        return new
    pairs, counts = np.unique(np.stack([new, ref]), axis=1, return_counts=True)
    best: dict[int, tuple[int, int]] = {}
    for (n_id, r_id), c in zip(pairs.T.tolist(), counts.tolist(), strict=True):
        if n_id not in best or c > best[n_id][1]:
            best[n_id] = (r_id, c)
    keys = np.array(sorted(best))
    vals = np.array([best[k][0] for k in keys])
    return vals[np.searchsorted(keys, new)]


def compare_dirs(
    new_dir: str | Path,
    ref_dir: str | Path,
    names: list[str] | None = None,
    tolerances: dict[str, Tolerance] | None = None,
) -> list[MapComparison]:
    """Compare every ``<name>.asc`` found in both folders (end-to-end tolerances)."""
    new_dir, ref_dir = Path(new_dir), Path(ref_dir)
    tolerances = TOLERANCES if tolerances is None else tolerances
    if names is None:
        ref_names = {p.stem.lower(): p for p in ref_dir.glob("*.asc")}
        names = sorted(n for n in ref_names if (new_dir / f"{n}.asc").exists())
    out = []
    for name in names:
        ref_path = _find(ref_dir, name)
        new_path = _find(new_dir, name)
        if ref_path is None or new_path is None:
            continue
        ref = read_ascii(ref_path)
        new = read_ascii(new_path)
        if ref.data.shape != new.data.shape:
            raise ValueError(f"{name}: shape {new.data.shape} vs reference {ref.data.shape}")
        out.append(compare_arrays(name, new.data, ref.data, tolerances.get(name, STRICT)))
    return out


def _find(folder: Path, name: str) -> Path | None:
    for p in (folder / f"{name}.asc", folder / "intermediate" / f"{name}.asc"):
        if p.exists():
            return p
    for p in folder.glob("*.asc"):
        if p.stem.lower() == name:
            return p
    return None


def _fmt(v: float | None, digits: int = 4) -> str:
    if v is None:
        return "–"
    if v == 0:
        return "0"
    if abs(v) >= 1e4 or abs(v) < 1e-3:
        return f"{v:.2e}"
    return f"{v:.{digits}g}"


def markdown_report(results: list[MapComparison], title: str = "Map comparison") -> str:
    """A Markdown table of the comparison (numbers only)."""
    lines = [
        f"### {title}",
        "",
        "| map | cells ref / new | same | match | tolerance | mean diff | MAE | RMSE "
        "| p95 abs | max abs | mean ref → new | r |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in results:
        if r.kind == "id":
            lines.append(
                f"| {r.name} (id) | {r.ref_cells} / {r.new_cells} | {r.same_share:.2%} "
                f"| {r.match_share:.2%} | relabelled | | | | | | | |"
            )
        else:
            lines.append(
                f"| {r.name} | {r.ref_cells} / {r.new_cells} | {r.same_share:.2%} "
                f"| {r.match_share:.2%} | {r.tolerance} | {_fmt(r.mean_diff)} | {_fmt(r.mae)} "
                f"| {_fmt(r.rmse)} | {_fmt(r.p95_abs)} | {_fmt(r.max_abs)} "
                f"| {_fmt(r.ref_mean)} → {_fmt(r.new_mean)} | {_fmt(r.corr, 3)} |"
            )
    lines += [
        "",
        "Cells: valid cells in the reference / derived map; shares are of the cells valid in "
        "both. same: equal up to float32 rounding (|d| ≤ 0.01 % of the reference; ID maps: "
        "the same raw ID). match: within the tolerance (absolute + relative to the "
        "reference); ID maps after relabelling each derived ID to the reference ID it "
        "overlaps most. Differences are derived − reference.",
    ]
    return "\n".join(lines) + "\n"
