"""D8 flow-network operations on a given flow-direction grid, with ESRI semantics.

QGIS's processing providers derive flow directions, but none of the tools shipped with
the official QGIS image works on a *given* D8 grid: accumulation, stream links, Shreve
order, per-link watersheds and weighted downstream flow length all need GRASS addons
(``r.accumulate``, ``r.stream.*``) or ArcGIS. These operations are plain graph walks, so
they are done here, vectorised over topological levels, and checked against the grids
ArcView's Spatial Analyst produced for the same flow directions. With a Fortran compiler the
walks run in the kernels of :mod:`.native`, with the same results.

Flow directions use the ArcInfo codes::

    32  64  128
    16   x    1
     8   4    2

Any other value (0, sums of codes for undefined flow, nodata) means "no outflow".
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from . import native

ESRI_CODES = np.array([1, 2, 4, 8, 16, 32, 64, 128], dtype=np.int64)
#: Row and column offset of the neighbour each code points to (row grows southward).
DROW = np.array([0, 1, 1, 1, 0, -1, -1, -1], dtype=np.int64)
DCOL = np.array([1, 1, 0, -1, -1, -1, 0, 1], dtype=np.int64)


class FlowCycleError(ValueError):
    """The flow-direction grid contains a loop."""


@dataclass
class FlowNetwork:
    """Downstream links of every valid cell, in topological order.

    ``down[i]`` is the flat index of the cell that cell ``i`` drains to, or -1 where the
    flow leaves the domain or is undefined. ``order`` lists the valid cells from the
    divides to the outlets; ``levels`` splits it into groups whose cells only drain to
    later groups, so each group can be processed as one vectorised step. With ``native`` the
    order is walked cell by cell in Fortran, and there are no levels.
    """

    shape: tuple[int, int]
    valid: np.ndarray  # flat bool
    down: np.ndarray  # flat int64
    step: np.ndarray  # flat float64, length of the step to the downstream cell (cells)
    order: np.ndarray
    level_bounds: np.ndarray
    native: bool = False

    @property
    def size(self) -> int:
        return self.valid.size

    def levels(self, reverse: bool = False):
        b = self.level_bounds
        idx = range(len(b) - 1)
        for k in reversed(idx) if reverse else idx:
            yield self.order[b[k] : b[k + 1]]


def build_network(fdir: np.ndarray, valid: np.ndarray | None = None) -> FlowNetwork:
    """Build the :class:`FlowNetwork` of an ArcInfo-coded flow-direction array."""
    fdir = np.asarray(fdir)
    nrows, ncols = fdir.shape
    if valid is None:
        valid = np.isin(fdir, ESRI_CODES)
    valid = np.asarray(valid, dtype=bool)
    flat_valid = valid.ravel()
    n = fdir.size
    down = np.full(n, -1, dtype=np.int64)
    step = np.zeros(n, dtype=np.float64)

    rows, cols = np.nonzero(valid)
    codes = fdir[rows, cols].astype(np.int64)
    known = np.isin(codes, ESRI_CODES)
    rows, cols, codes = rows[known], cols[known], codes[known]
    k = np.log2(codes).astype(np.int64)
    r2, c2 = rows + DROW[k], cols + DCOL[k]
    inside = (r2 >= 0) & (r2 < nrows) & (c2 >= 0) & (c2 < ncols)
    src = rows[inside] * ncols + cols[inside]
    dst = r2[inside] * ncols + c2[inside]
    kk = k[inside]
    ok = flat_valid[dst]
    src, dst, kk = src[ok], dst[ok], kk[ok]
    down[src] = dst
    step[src] = np.where(kk % 2 == 1, np.sqrt(2.0), 1.0)

    if native.available():
        order = native.order(down, flat_valid)
        _check_loop(flat_valid, order.size)
        none = np.zeros(0, dtype=np.int64)
        return FlowNetwork((nrows, ncols), flat_valid, down, step, order, none, native=True)
    order, bounds = _topological_levels(down, flat_valid)
    return FlowNetwork((nrows, ncols), flat_valid, down, step, order, bounds)


def _topological_levels(down: np.ndarray, valid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = down.size
    has = down >= 0
    indeg = np.bincount(down[has], minlength=n).astype(np.int64)
    frontier = np.flatnonzero(valid & (indeg == 0))
    parts = []
    bounds = [0]
    total = 0
    while frontier.size:
        parts.append(frontier)
        total += frontier.size
        bounds.append(total)
        d = down[frontier]
        d = d[d >= 0]
        if d.size == 0:
            break
        u, cnt = np.unique(d, return_counts=True)
        indeg[u] -= cnt
        frontier = u[indeg[u] == 0]
    _check_loop(valid, total)
    order = np.concatenate(parts) if parts else np.zeros(0, dtype=np.int64)
    return order, np.asarray(bounds, dtype=np.int64)


def _check_loop(valid: np.ndarray, ordered: int) -> None:
    cells = int(valid.sum())
    if ordered != cells:
        raise FlowCycleError(f"flow directions form a loop: {cells - ordered} cells")


def _accumulate(net: FlowNetwork, start: np.ndarray, weight: np.ndarray | None) -> np.ndarray:
    """acc[d] += acc[c] + weight[c] over the network, from divides to outlets."""
    w = np.ones(net.size) if weight is None else weight
    if net.native:
        return native.accumulate(net, start, w)
    acc = start.astype(np.float64).copy()
    for lvl in net.levels():
        d = net.down[lvl]
        m = d >= 0
        if m.any():
            np.add.at(acc, d[m], acc[lvl[m]] + w[lvl[m]])
    return acc


def flow_accumulation(net: FlowNetwork, weight: np.ndarray | None = None) -> np.ndarray:
    """Number (or weighted sum) of upstream cells draining through each cell.

    Like ESRI FLOWACCUMULATION, a cell's own weight is not included. Returns a 2-D float
    array with NaN outside the valid domain.
    """
    flat_w = None if weight is None else np.nan_to_num(np.asarray(weight, float).ravel())
    acc = _accumulate(net, np.zeros(net.size), flat_w)
    acc[~net.valid] = np.nan
    return acc.reshape(net.shape)


def stream_inflows(net: FlowNetwork, stream: np.ndarray) -> np.ndarray:
    """Number of stream cells draining into each cell (flat)."""
    s = stream.ravel()
    src = np.flatnonzero(s & (net.down >= 0))
    dst = net.down[src]
    return np.bincount(dst, minlength=net.size)


def stream_links(
    net: FlowNetwork, stream: np.ndarray, breaks: np.ndarray | None = None
) -> np.ndarray:
    """Number each stream link, ESRI STREAMLINK style.

    A link starts at a source (no upstream stream cell) or at a junction (two or more
    upstream stream cells; the junction cell belongs to the downstream link) and runs down
    to the next junction. ``breaks`` marks extra link ends, e.g. gauges: the cell
    downstream of a break cell starts a new link. Links are numbered in the row-major order
    of their first cell. Returns an int array, 0 off the streams.
    """
    s = stream.ravel() & net.valid
    inflow = stream_inflows(net, s.reshape(net.shape))
    head = s & (inflow != 1)
    if breaks is not None:
        b = np.flatnonzero(breaks.ravel() & s)
        after = net.down[b]
        after = after[after >= 0]
        head[after[s[after]]] = True
    link = np.zeros(net.size, dtype=np.int64)
    heads = np.flatnonzero(head)
    link[heads] = np.arange(1, heads.size + 1)
    if net.native:
        return native.links_downstream(net, s, head, link).reshape(net.shape)
    for lvl in net.levels():
        lvl = lvl[s[lvl]]
        d = net.down[lvl]
        m = d >= 0
        lvl, d = lvl[m], d[m]
        cont = s[d] & ~head[d]
        link[d[cont]] = link[lvl[cont]]
    return link.reshape(net.shape)


def shreve_order(net: FlowNetwork, stream: np.ndarray) -> np.ndarray:
    """Shreve magnitude of every stream cell (sources 1, additive at junctions); 0 off-stream."""
    s = stream.ravel() & net.valid
    inflow = stream_inflows(net, s.reshape(net.shape))
    mag = np.where(s & (inflow == 0), 1.0, 0.0)
    if net.native:
        along = np.where((net.down >= 0) & s & s[net.down], net.down, -1)
        mag = native.accumulate(replace(net, down=along), mag, np.zeros(net.size))
        return mag.astype(np.int64).reshape(net.shape)
    for lvl in net.levels():
        lvl = lvl[s[lvl]]
        d = net.down[lvl]
        m = d >= 0
        lvl, d = lvl[m], d[m]
        on = s[d]
        if on.any():
            np.add.at(mag, d[on], mag[lvl[on]])
    return mag.astype(np.int64).reshape(net.shape)


def watersheds(net: FlowNetwork, labels: np.ndarray) -> np.ndarray:
    """ESRI WATERSHED: each cell takes the first non-zero label found downstream (0 if none)."""
    lab = labels.ravel().astype(np.int64).copy()
    lab[~net.valid] = 0
    if net.native:
        return native.labels_upstream(net, lab).reshape(net.shape)
    for lvl in net.levels(reverse=True):
        need = lab[lvl] == 0
        lvl = lvl[need]
        d = net.down[lvl]
        m = d >= 0
        lab[lvl[m]] = lab[d[m]]
    return lab.reshape(net.shape)


def flow_length(net: FlowNetwork, cellsize: float, weight: np.ndarray | None = None) -> np.ndarray:
    """Downstream (weighted) flow length to where the flow leaves the domain.

    Mirrors ESRI ``FLOWLENGTH(dir, weight)`` (downstream). Each step from a cell to its
    downstream neighbour counts its length (cellsize, or cellsize·√2 diagonally) times the
    mean weight of its two end cells; a step with a NaN weight at either end counts 0.
    This rule reproduces ArcView's t0_h grid for project1 to float32 precision.
    """
    if weight is None:
        w = np.ones(net.size)
    else:
        w = np.asarray(weight, float).ravel()
    has = net.down >= 0
    wd = np.full(net.size, np.nan)
    wd[has] = w[net.down[has]]
    mean_w = 0.5 * (w + wd)
    seg = np.where(has & np.isfinite(mean_w), net.step * cellsize * mean_w, 0.0)
    if net.native:
        fl = native.sum_downstream(net, seg)
    else:
        fl = np.zeros(net.size)
        for lvl in net.levels(reverse=True):
            d = net.down[lvl]
            m = d >= 0
            fl[lvl[m]] = fl[d[m]] + seg[lvl[m]]
    fl[~net.valid] = np.nan
    return fl.reshape(net.shape)


def upstream_of(net: FlowNetwork, cell: int) -> np.ndarray:
    """Boolean grid of the cells draining through flat index ``cell`` (itself included)."""
    lab = np.zeros(net.size, dtype=np.int64)
    lab[cell] = 1
    return watersheds(net, lab.reshape(net.shape)) == 1


#: ArcInfo's choice among equally steep neighbours, inferred from project1's ArcView
#: FLOWDIRECTION grid: west, north, south, east, then south-west, north-west, north-east,
#: south-east (as indices into ESRI_CODES).
TIE_PRIORITY = np.array([4, 6, 2, 0, 3, 5, 7, 1], dtype=np.int64)


def esri_flow_direction(filled: np.ndarray, valid: np.ndarray | None = None) -> np.ndarray:
    """D8 flow directions with ArcInfo's rules, on an already filled DEM.

    * steepest drop (dz / distance, diagonal distance √2), ties by :data:`TIE_PRIORITY`;
    * a cell with no lower neighbour next to the grid edge or nodata flows outward;
    * flats drain to their exits: flat cells are resolved outward from the cells that
      already drain, one ring per step, each pointing to a resolved neighbour of the same
      elevation (cardinal neighbours first, then by :data:`TIE_PRIORITY`), as in
      Jenson & Domingue (1988);
    * remaining pits get 0 (no flow).
    """
    z = np.asarray(filled, dtype=np.float64)
    if valid is None:
        valid = ~np.isnan(z)
    valid = valid & ~np.isnan(z)
    if native.available():
        return native.flow_direction(z, valid)
    nrows, ncols = z.shape
    zp = np.pad(np.where(valid, z, np.nan), 1, constant_values=np.nan)
    drops = np.empty((8, nrows, ncols))
    outside = np.empty((8, nrows, ncols), dtype=bool)
    for k in range(8):
        nb = zp[1 + DROW[k] : 1 + DROW[k] + nrows, 1 + DCOL[k] : 1 + DCOL[k] + ncols]
        outside[k] = np.isnan(nb)
        dist = np.sqrt(2.0) if k % 2 else 1.0
        drops[k] = np.where(outside[k], -np.inf, (z - nb) / dist)
    best = drops.max(axis=0)
    out = np.zeros((nrows, ncols), dtype=np.int64)

    # Steepest descent, ties by priority.
    down = valid & (best > 0)
    chosen = np.full((nrows, ncols), -1, dtype=np.int64)
    for k in TIE_PRIORITY[::-1]:
        hit = down & (drops[k] == best)
        chosen[hit] = k
    out[down] = ESRI_CODES[chosen[down]]

    # No lower neighbour but next to the edge or nodata: flow outward.
    edge = valid & ~down & outside.any(axis=0)
    chosen_edge = np.full((nrows, ncols), -1, dtype=np.int64)
    for k in TIE_PRIORITY[::-1]:
        chosen_edge[edge & outside[k]] = k
    out[edge] = ESRI_CODES[chosen_edge[edge]]

    # Flats: breadth-first from the cells that drain, through equal-elevation neighbours.
    resolved = valid & (out > 0)
    flat = valid & ~resolved & (best == 0)
    if flat.any():
        _resolve_flats(z, flat, resolved, out)
    return out


def _resolve_flats(z: np.ndarray, flat: np.ndarray, resolved: np.ndarray, out: np.ndarray) -> None:
    nrows, ncols = z.shape
    cells = np.flatnonzero(flat)
    rows, cols = np.divmod(cells, ncols)
    zf = z.ravel()
    res = resolved.ravel().copy()
    outf = out.ravel()
    # Neighbour flat index per candidate direction, in preference order: cardinals by
    # priority, then diagonals by priority.
    pref = [k for k in TIE_PRIORITY if k % 2 == 0] + [k for k in TIE_PRIORITY if k % 2 == 1]
    nbr = np.full((8, cells.size), -1, dtype=np.int64)
    for i, k in enumerate(pref):
        r2, c2 = rows + DROW[k], cols + DCOL[k]
        ok = (r2 >= 0) & (r2 < nrows) & (c2 >= 0) & (c2 < ncols)
        idx = np.where(ok, r2 * ncols + c2, 0)
        same = ok & (zf[idx] == zf[cells])
        nbr[i] = np.where(same, idx, -1)
    pending = np.ones(cells.size, dtype=bool)
    pref_codes = ESRI_CODES[np.array(pref)]
    while pending.any():
        idx = np.flatnonzero(pending)
        choice = np.full(idx.size, -1, dtype=np.int64)
        for i in range(8):
            n = nbr[i, idx]
            can = (choice < 0) & (n >= 0) & res[np.maximum(n, 0)]
            choice[can] = i
        got = choice >= 0
        if not got.any():
            break  # closed flats (pits): no exit
        done = idx[got]
        outf[cells[done]] = pref_codes[choice[got]]
        res[cells[done]] = True  # this ring is resolved only after the whole step
        pending[done] = False


def grass_to_esri(drain: np.ndarray) -> np.ndarray:
    """Convert GRASS drainage directions to ArcInfo codes.

    GRASS (r.watershed, r.fill.dir ``format=grass``) numbers the eight neighbours
    counter-clockwise from north-east: 1 NE, 2 N, 3 NW, 4 W, 5 SW, 6 S, 7 SE, 8 E.
    Negative values (flow leaving the region) keep their direction; 0 and nodata map to 0.
    """
    table = np.array([0, 128, 64, 32, 16, 8, 4, 2, 1], dtype=np.int64)
    d = np.abs(np.nan_to_num(np.asarray(drain, dtype=float), nan=0.0)).astype(np.int64)
    d[(d < 0) | (d > 8)] = 0
    return table[d]


def degrees_to_esri(aspect: np.ndarray) -> np.ndarray:
    """Convert directions in degrees counter-clockwise from east (45° steps) to ArcInfo codes."""
    a = np.nan_to_num(np.asarray(aspect, dtype=float), nan=-1.0)
    k = np.rint(a / 45.0).astype(np.int64) % 8  # 0 E, 1 NE, 2 N, ... (counter-clockwise)
    ccw_to_esri = np.array([1, 128, 64, 32, 16, 8, 4, 2], dtype=np.int64)
    out = ccw_to_esri[k]
    out[a <= 0] = 0
    return out


def wangliu_to_esri(direction: np.ndarray) -> np.ndarray:
    """Convert directions 0 N, 1 NE, ... 7 NW (clockwise; QGIS/SAGA) to ArcInfo codes."""
    d = np.nan_to_num(np.asarray(direction, dtype=float), nan=-1.0).astype(np.int64)
    table = np.array([64, 128, 1, 2, 4, 8, 16, 32], dtype=np.int64)
    out = np.zeros(d.shape, dtype=np.int64)
    ok = (d >= 0) & (d <= 7)
    out[ok] = table[d[ok]]
    return out
