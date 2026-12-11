"""
instability_plots.py — vedo helpers to visualise buckling/creasing final states.

Designed to be imported in a Jupyter notebook and called interactively, e.g.:

    from instability_plots import (instability_summary, plot_state, plot_states)

    folder = "/path/to/run"
    df = instability_summary(folder)          # table: prefix,time,class,mode_in/out,step
    plot_states(folder, which=2)              # 2D mesh of the 2nd buckling/creasing step
    plot_states(folder, time=12.5)            # 2D mesh of the step closest to t=12.5
    plot_states(folder, time=12.5, field="d") # ... colored by field "d" instead of plain mesh
    plot_state(folder + "/th0.35_167.vtm")    # a single .vtm as a 2D mesh

The representative step per run is, by default, the 2nd row whose ``class`` is
buckling/creasing (the 1st is often not fully developed, later ones deform too much).
Pass `time=<t>` to instead pick, for every run, the step whose time is closest
to `t` (regardless of class). `field="mesh"` (default) draws a plain white mesh
with a black wireframe; `field="None"` draws a plain cj_blue mesh (#00eee4)
with no wireframe; any other field name (e.g. "d", "phi") colors the mesh by
it, with no wireframe (mesh lines on top of a colored field don't add
anything).

Assumed instability CSV columns:
    step,time,eps_inner,eps_outer,ampl_inner,ampl_outer,
    mode_inner,mode_outer,lambda_inner,lambda_outer,class
"""

from __future__ import annotations

import glob
import math
import os
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import vedo

vedo.settings.default_backend = "2d"

BUCKLED_CLASSES = {"buckling", "creasing"}

# Publication-oriented font sizes, shared by plot_buckling_vs_thickness and
# plot_experimental_points so the two stay consistent when overlaid. All bold
# for legibility when the figure is shrunk into a multi-panel layout.
FS_TITLE = 26
FS_LABEL = 20
FS_TICK = 18
FS_LEGEND = 17
FS_WEIGHT = "bold"

# Column order written by analyzeSolution (Utils.cpp) into *_instability.csv. A bug in some
# Problem*.cpp apps (step incremented before the first analyzeSolution call) meant the header
# line never got written for some runs (e.g. old ProblemTetherAnnulusNecking.cpp CSVs) — see
# _read_instability_csv below, which falls back to this fixed order for headerless files.
INSTABILITY_COLUMNS = [
    "step", "time", "stretch_ratio", "rmean_inner", "rmean_outer",
    "eps_inner", "eps_outer", "ampl_inner", "ampl_outer",
    "mode_inner", "mode_outer", "lambda_inner", "lambda_outer", "class",
    "min_quality", "n_inverted", "selfx_inner", "selfx_outer", "rel_peak",
    "min_thickness", "max_thickness",
]


def _read_instability_csv(csv_path: str) -> pd.DataFrame:
    """Read a *_instability.csv, tolerating files with no header line.

    Normally the first line is ``#step,time,...`` and columns are read with
    that header (leading ``#`` stripped). Some runs have a headerless CSV
    instead (a bug meant analyzeSolution's first call never had step == 0, so
    the header-writing condition never fired) — for those, columns are
    assigned positionally from `INSTABILITY_COLUMNS`, truncated to the file's
    actual column count. Older headerless files are only ever missing the
    newest trailing columns (min_thickness, max_thickness), so the leading
    columns (in particular step/time) always line up correctly."""
    with open(csv_path) as f:
        first_line = f.readline()
    if first_line.lstrip().startswith("#"):
        df = pd.read_csv(csv_path)
        df.columns = [c.lstrip("#").strip() for c in df.columns]
        return df
    df = pd.read_csv(csv_path, header=None)
    n = df.shape[1]
    if n <= len(INSTABILITY_COLUMNS):
        df.columns = INSTABILITY_COLUMNS[:n]
    else:
        df.columns = INSTABILITY_COLUMNS + list(range(len(INSTABILITY_COLUMNS), n))
    return df


# ---------------------------------------------------------------------------
# Mesh helpers (same spirit as the old cardiac-jelly script)
# ---------------------------------------------------------------------------
def merge_mesh(mesh):
    """Merge a multiblock VTM (list of blocks from vedo.load) into one Mesh.

    `vedo.merge()` only concatenates the blocks — it doesn't weld coincident
    points at shared block boundaries (e.g. the 8 sectors of a symmetric
    annulus run), leaving duplicate points there. Those duplicates make
    boundary edges between blocks look like free/border edges (each used by
    only one polygon), which shows up as spurious seam lines in anything
    that traces borders, like `mesh.silhouette()`. `.clean()` welds exactly
    coincident points to fix that."""
    if isinstance(mesh, (list, tuple)):
        merged = mesh[0].tomesh() if hasattr(mesh[0], "tomesh") else mesh[0]
        for blk in mesh[1:]:
            merged = vedo.merge(merged, blk.tomesh() if hasattr(blk, "tomesh") else blk)
        return merged.clean()
    return mesh


def load_2d_mesh(file_path: str):
    """Load a .vtm/.vtu file and return a single merged vedo Mesh."""
    if not os.path.exists(file_path):
        raise FileNotFoundError(file_path)
    return merge_mesh(vedo.load(file_path))


_NO_FIELD_COLOR = "#00eee4"  # cj_blue endpoint (Plotter.py / cECMPlotter.py's project color)


def _style(mesh, field="mesh", colormap="plasma"):
    """Mesh style selector. Returns (mesh, wire), where `wire` is None when
    there is nothing to overlay.

    - `field="mesh"` (default, also `None`): plain white fill + black
      wireframe (element edges) — no field coloring.
    - `field="None"` (the string): plain `_NO_FIELD_COLOR` fill, no
      wireframe either — just the shape's silhouette.
    - any other field name: colored by that point/cell field, with no
      wireframe overlay (showing both together doesn't add anything). Falls
      back to `_NO_FIELD_COLOR` (still no wireframe) if the field isn't found
      on the mesh.
    """
    if field is None or field == "mesh":
        mesh.color("white").alpha(1.0)
        wire = mesh.clone().wireframe().color("black").lw(1.0)
        return mesh, wire

    mesh.color(_NO_FIELD_COLOR).alpha(1.0)
    if field != "None":
        if field in mesh.pointdata.keys():
            mesh.cmap(colormap, mesh.pointdata[field]).add_scalarbar(title=field)
        elif field in mesh.celldata.keys():
            mesh.cmap(colormap, mesh.celldata[field], on="cells").add_scalarbar(title=field)
    return mesh, None


def _threshold_mesh(mesh, field: str, threshold: float):
    """Extract the real sub-mesh of cells (or points, if `field` isn't cell
    data) whose `field` value is >= `threshold` — a proper ParaView-style
    Threshold filter. Unlike `_apply_field_mask`, this actually removes the
    masked-out region from the geometry, so the border/contour (traced or
    haloed from this mesh afterwards) follows the masked shape too, instead
    of the border tracing the original unmasked footprint while the fill
    shows a disconnected white patch underneath it."""
    on = "cells" if field in mesh.celldata.keys() else "points"
    return mesh.threshold(scalars=field, above=threshold, on=on)


def _apply_field_mask(mesh, field: str, threshold: float, mask_color="white"):
    """Paint cells (or points, if `field` isn't cell data) of `mesh` whose
    `field` value is below `threshold` in `mask_color`, overriding whatever
    fill color `_style` already set — a cheap equivalent of ParaView's
    Threshold filter (e.g. `phi < 0.3` for "fully broken" material) without
    extracting a submesh. Using a color that matches the render background
    (default white) makes the masked cells read as a hole, same as the
    mesh's own true gaps. Prefer `_threshold_mesh` when the border/contour
    should also follow the masked shape — this leaves the geometry (and
    hence any contour traced from it) untouched."""
    rgba = np.append(np.array(vedo.get_color(mask_color)) * 255, 255)
    if field in mesh.celldata.keys():
        mask = np.asarray(mesh.celldata[field]) < threshold
        cc = mesh.cellcolors.copy()
        cc[mask] = rgba
        mesh.cellcolors = cc
    elif field in mesh.pointdata.keys():
        mask = np.asarray(mesh.pointdata[field]) < threshold
        pc = mesh.pointcolors.copy()
        pc[mask] = rgba
        mesh.pointcolors = pc
    return mesh


def _mesh_at_field_coords(mesh, xfield: str = "xS", yfield: str = "yS", z: float = 0.0):
    """Clone `mesh` with its point coordinates replaced by the (xfield,
    yfield) point-data arrays instead of its actual geometry — e.g. the
    spatial/physical position ("xS","yS") rather than the raw mesh nodes,
    which can differ (a fracture opens a gap between the two). `z` offsets
    the clone along the view axis so it renders behind/in front of the main
    mesh instead of z-fighting with it."""
    bg = mesh.clone()
    x = np.asarray(bg.pointdata[xfield])
    y = np.asarray(bg.pointdata[yfield])
    bg.points = np.column_stack([x, y, np.full_like(x, z)])
    return bg


def _annulus_at_mesh_radius(mesh, z: float = 0.0, res=(1, 200)):
    """Build a flat annulus (vedo.Disc) centered at the origin whose inner
    and outer radii are the min/max distance-from-origin of the mesh's own
    (already assembled) point coordinates — a clean idealized ring, as
    opposed to `_mesh_at_field_coords`'s irregular actual shape. Uses
    `mesh.points` rather than a point-data field: for multiblock runs
    (several rotated/translated sectors merged into one ring) a field like
    "xS","yS" is only correct in each block's own local frame, so computing
    radius from it directly gives the wrong global min/max — the geometry
    points are already assembled into the global frame. `z` offsets the
    clone along the view axis like `_mesh_at_field_coords`."""
    r = np.hypot(mesh.points[:, 0], mesh.points[:, 1])
    return vedo.Disc(pos=(0, 0, z), r1=r.min(), r2=r.max(), res=res)


def _silhouette_loops(mesh, direction=(0, 0, 1)):
    """Trace `mesh`'s outer silhouette and split it into its connected
    boundary loops (`.clean()` first, since `silhouette()` gives each edge
    segment its own duplicate points, which would otherwise make every
    segment its own "component"). Returns (outer, inner):
    - `outer`: the loop with the largest mean distance-from-origin.
    - `inner`: every other loop merged into one Lines object (there can be
      more than one, e.g. several separate cracks), or None if there was
      only a single loop (e.g. a simply-connected shape with no hole)."""
    loops = mesh.silhouette(direction=direction).clean().split()
    if len(loops) <= 1:
        return mesh.silhouette(direction=direction), None
    radii = [np.hypot(l.points[:, 0], l.points[:, 1]).mean() for l in loops]
    outer_idx = int(np.argmax(radii))
    outer = loops[outer_idx]
    inner_loops = [l for i, l in enumerate(loops) if i != outer_idx]
    inner = vedo.merge(*inner_loops) if inner_loops else None
    return outer, inner


def _loop_line(P):
    """Build a closed vedo.Line from an ordered (N, 2) point array."""
    return vedo.Line(np.column_stack([P[:, 0], P[:, 1], np.zeros(len(P))]), closed=True)


def _boundary_loops(mesh, min_points: int = 8):
    """Like `_silhouette_loops`, but trace the mesh's true topological border
    (`mesh.boundaries()` — edges used by a single cell), NOT its projected
    `silhouette()`. On a creased/folded 2D mesh the silhouette also traces
    every internal fold (feature edge), producing a tangle of dozens of
    spurious, self-crossing loops that blow up once reconstructed into closed
    curves; the boundary is just the actual outer edge + hole/crack edge(s),
    which is what a flat cut-out figure wants. Loops shorter than `min_points`
    are dropped as mesh-noise specks.

    Returns (outer, inner) as closed vedo.Line objects — `outer` is the
    largest-mean-radius loop, `inner` is every other loop merged (or None) —
    matching `_silhouette_loops`' contract. Falls back to the raw boundaries
    (outer, None) if the points can't be ordered into loops."""
    b = mesh.boundaries()
    loops = [l for l in _order_loops(b.clone().clean()) if len(l) >= min_points]
    if not loops:
        return b, None
    radii = [np.hypot(l[:, 0], l[:, 1]).mean() for l in loops]
    outer_idx = int(np.argmax(radii))
    outer = _loop_line(loops[outer_idx])
    others = [_loop_line(l) for i, l in enumerate(loops) if i != outer_idx]
    inner = vedo.merge(*others) if others else None
    return outer, inner


def _order_loops(loop):
    """Order a line object's points into closed paths — one per connected
    component — and return them as a list of (N, 2) XY arrays.

    A raw `silhouette()` (even after `.clean()`) is a bag of 2-point segments
    whose coincident endpoints don't reliably share a point id, so a loop
    comes back as several disconnected chains; a merged silhouette (e.g. the
    several separate crack pieces of a fractured ring) has several genuine
    loops too. To handle both we weld by *coordinate* — round every point to
    a fine grid, collapse duplicates, build adjacency on the welded ids — then
    walk each connected component as its own cycle. Components with fewer than
    3 points are dropped. Returns [] if there are no line cells."""
    from collections import defaultdict
    xy = np.asarray(loop.points)[:, :2]
    if len(xy) < 3:
        return []
    try:
        cells = [list(seg) for seg in loop.lines]
    except Exception:  # noqa: BLE001 — no line cells / unexpected vedo version
        return []
    diag = float(np.ptp(xy, axis=0).max()) or 1.0
    keys = np.round(xy / (diag * 1e-6)).astype(np.int64)
    _, inv = np.unique(keys, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    uniq = np.zeros((int(inv.max()) + 1, 2))
    uniq[inv] = xy                                   # representative coord per welded id
    adj = defaultdict(set)
    for seg in cells:
        for a, b in zip(seg[:-1], seg[1:]):
            ua, ub = int(inv[int(a)]), int(inv[int(b)])
            if ua != ub:
                adj[ua].add(ub)
                adj[ub].add(ua)
    loops, seen = [], set()
    for node in adj:
        if node in seen:
            continue
        path, local, cur = [node], {node}, node
        while True:
            nxt = next((n for n in adj[cur] if n not in local), None)
            if nxt is None:
                break
            path.append(nxt)
            local.add(nxt)
            cur = nxt
        seen |= local
        if len(path) >= 3:
            loops.append(uniq[path])
    return loops


def _taubin_smooth_closed(P, niter: int, lam: float = 0.33, mu: float = -0.34):
    """Taubin-smooth a closed polyline `P` (N x 2), treating it as periodic
    (P[0] adjacent to P[-1]). Each iteration is a shrinking Laplacian pass
    (`lam`) followed by an unshrinking one (`mu`), so the loop smooths without
    the steady inward creep a plain moving average causes. `niter` is the
    strength — more = smoother."""
    P = np.asarray(P, dtype=float).copy()
    for _ in range(int(niter)):
        for factor in (lam, mu):
            avg = 0.5 * (np.roll(P, 1, axis=0) + np.roll(P, -1, axis=0))
            P = P + factor * (avg - P)
    return P


def _smooth_loop(loop, niter: int = 300, pass_band: float = 0.01):
    """Smooth a contour loop's high-frequency (mesh-resolution) jaggedness
    while preserving its large-scale shape (the actual buckling/creasing/
    necking wave).

    Done with a direct periodic Taubin filter over each loop's own ordered
    points (`_order_loops` + `_taubin_smooth_closed`), NOT VTK's Windowed-Sinc
    `smooth()`: that filter builds its Laplacian from *polygon* connectivity,
    so on a line-only `silhouette()` it effectively does nothing no matter how
    `niter`/`pass_band` are set. Every connected component is smoothed
    independently, so a merged multi-piece silhouette (e.g. the separate
    crack pieces of a fractured ring) all get smoothed. `niter` is the
    strength (more = smoother); `pass_band` is accepted for signature
    compatibility and is unused. Falls back to the plain cleaned loop if no
    orderable component is found."""
    clean = loop.clone().clean()
    loops = _order_loops(clean)
    if not loops:
        return clean
    lines = []
    for P in loops:
        if len(P) >= 5:
            P = _taubin_smooth_closed(P, niter)
        pts = np.column_stack([P[:, 0], P[:, 1], np.zeros(len(P))])
        lines.append(vedo.Line(pts, closed=True))
    return lines[0] if len(lines) == 1 else vedo.merge(*lines)


def _scaled_halo(mesh, scale: float, z: float = 0.0):
    """Clone `mesh`, scale it by `scale` in the XY plane about its own
    bounding-box center, and flatten it to `z`. Painted behind the real
    mesh, this reads as a border wherever the real mesh doesn't cover it —
    a thin rim just outside the shape if `scale > 1`, or peeking out of a
    hole if `scale < 1` — without ever tracing/cleaning/smoothing a 1D
    boundary curve. That matters because `_silhouette_loops`/`_smooth_loop`
    trace the mesh's actual edges: on a self-intersecting or creased mesh
    (material folded onto itself), that traced curve inherits the
    crossings and looks like a mess. A scaled *filled* copy has no such
    problem — it's just a solid region, self-intersections and all."""
    b = mesh.bounds()
    cx, cy = (b[0] + b[1]) / 2, (b[2] + b[3]) / 2
    halo = mesh.clone()
    pts = halo.points.copy()
    pts[:, 0] = cx + (pts[:, 0] - cx) * scale
    pts[:, 1] = cy + (pts[:, 1] - cy) * scale
    pts[:, 2] = z
    halo.points = pts
    return halo


def _crack_loop(loop, center=None, coarse_bins: int = 36,
                 spike_threshold: float = 0.03, cluster_gap: float = 0.08,
                 n_smooth: int = 300):
    """Turn a boundary loop into a simple (non-self-crossing) polygon,
    replacing any self-intersecting "petals" (from material folding onto
    itself, e.g. creasing self-contact) with clean zero-width radial
    "crack" spikes instead — representing a crease/tear reaching inward
    without the mess of `_silhouette_loops`'s raw traced petals.

    How: work in polar coordinates about `center` (defaults to the loop's
    own centroid). A coarse per-angle median (`coarse_bins` wide bins, wide
    enough that a spike's few points don't skew it) flags points that stick
    out past it by more than `spike_threshold` as "spike points". Those are
    then excluded entirely and the remaining points define a fine baseline
    (plain interpolation — with the spikes gone, they're just the true
    boundary, no filtering needed). Each contiguous run of spike points
    within `cluster_gap` of each other becomes one spike: a straight
    zero-width line from the baseline out to that cluster's peak radius and
    back, inserted at that cluster's peak angle. `n_smooth` sets the
    baseline's point count."""
    xy = loop.points[:, :2]
    if center is None:
        center = xy.mean(axis=0)
    rel = xy - center
    theta = np.arctan2(rel[:, 1], rel[:, 0])
    r = np.hypot(rel[:, 0], rel[:, 1])
    order = np.argsort(theta)
    th_s, r_s = theta[order], r[order]

    bins = ((th_s + np.pi) / (2 * np.pi) * coarse_bins).astype(int) % coarse_bins
    coarse_vals = np.array([np.median(r_s[bins == b]) if np.any(bins == b) else np.nan
                            for b in range(coarse_bins)])
    centers = (np.arange(coarse_bins) + 0.5) / coarse_bins * 2 * np.pi - np.pi
    ext_theta = np.concatenate([centers - 2 * np.pi, centers, centers + 2 * np.pi])
    ext_val = np.concatenate([coarse_vals, coarse_vals, coarse_vals])
    coarse_baseline = np.interp(th_s, ext_theta, ext_val)
    spike_mask = (r_s - coarse_baseline) > spike_threshold

    clean_theta, clean_r = th_s[~spike_mask], r_s[~spike_mask]
    ext_ct = np.concatenate([clean_theta - 2 * np.pi, clean_theta, clean_theta + 2 * np.pi])
    ext_cr = np.concatenate([clean_r, clean_r, clean_r])

    def fine_baseline(th):
        return np.interp(th, ext_ct, ext_cr)

    sp_theta, sp_r = th_s[spike_mask], r_s[spike_mask]
    so = np.argsort(sp_theta)
    sp_theta, sp_r = sp_theta[so], sp_r[so]
    clusters, cur = [], []
    for i in range(len(sp_theta)):
        if cur and sp_theta[i] - sp_theta[cur[-1]] > cluster_gap:
            clusters.append(cur)
            cur = []
        cur.append(i)
    if cur:
        clusters.append(cur)
    if len(clusters) > 1 and (sp_theta[clusters[0][0]] + 2 * np.pi
                              - sp_theta[clusters[-1][-1]]) < cluster_gap:
        clusters[0] = clusters[-1] + clusters[0]
        clusters.pop()
    spikes = []
    for c in clusters:
        i = c[int(np.argmax(sp_r[c]))]
        spikes.append((float(sp_theta[i]), float(sp_r[i])))
    spikes.sort(key=lambda s: s[0])

    base_thetas = np.linspace(-np.pi, np.pi, n_smooth, endpoint=False)
    all_theta = list(base_thetas)
    all_r = list(fine_baseline(base_thetas))
    for sp_th, sp_rr in spikes:
        base_here = float(fine_baseline(np.array([sp_th]))[0])
        all_theta += [sp_th, sp_th, sp_th]
        all_r += [base_here, sp_rr, base_here]
    all_theta = np.array(all_theta)
    all_r = np.array(all_r)
    o = np.argsort(all_theta, kind="stable")
    all_theta, all_r = all_theta[o], all_r[o]
    pts = np.column_stack([center[0] + all_r * np.cos(all_theta),
                           center[1] + all_r * np.sin(all_theta),
                           np.zeros_like(all_r)])
    return vedo.Line(pts, closed=True)


# ---------------------------------------------------------------------------
# Instability CSV selection
# ---------------------------------------------------------------------------
def _stretch_and_compression(df, row, config_path: str,
                             stretch_speed: float | None = None):
    """(stretch_ratio, compression) of `row`. Uses the ``compression`` /
    ``stretch_ratio`` columns when the CSV has them; else derives them from
    ``time`` as compression = stretchSpeed * time, reading stretchSpeed from the
    run's config file (overridable with `stretch_speed`; falls back to 1.0)."""
    if "compression" in df.columns:
        comp = float(row["compression"])
        sr = float(row["stretch_ratio"]) if "stretch_ratio" in df.columns else 1.0 - comp
    elif "stretch_ratio" in df.columns:
        sr = float(row["stretch_ratio"])
        comp = 1.0 - sr
    else:                                    # neither column: derive from time
        ss = stretch_speed
        if ss is None:                       # read stretchSpeed from <prefix>_config.txt
            ss = read_config_param(config_path, "stretchSpeed", float, 1.0)
        comp = ss * float(row["time"])
        sr = 1.0 - comp
    return sr, comp


def select_instability_step(csv_path: str, which: int = 2, fallback_last: bool = False,
                            stretch_speed: float | None = None, time: float | None = None):
    """Return a dict with the representative step of one run.

    Default mode (`time=None`): `which` is 1-based, picks the which-th
    buckling/creasing row, falling back to the last one when there are fewer
    than `which`. If the run never buckled: return the last step when
    `fallback_last` is True (class stays whatever the last row has), else None.

    Time mode (`time` given): ignores `which`/class and just returns the row
    whose `time` is closest to the requested value (any class)."""
    df = _read_instability_csv(csv_path)
    df["class"] = df["class"].astype(str).str.strip()
    if time is not None:
        row = df.iloc[(df["time"] - time).abs().idxmin()]
    else:
        buckled = df[df["class"].isin(BUCKLED_CLASSES)].reset_index(drop=True)
        if buckled.empty:
            if not fallback_last:
                return None
            row = df.iloc[-1]
        else:
            row = buckled.iloc[min(which - 1, len(buckled) - 1)]
    prefix = os.path.basename(csv_path)[:-len("_instability.csv")]
    config_path = os.path.join(os.path.dirname(csv_path), prefix + "_config.txt")
    sr, comp = _stretch_and_compression(df, row, config_path, stretch_speed)
    return {
        "prefix": prefix,
        "time": float(row["time"]),
        "stretch_ratio": sr,
        "compression": comp,
        "class": str(row["class"]),
        "mode_inner": int(row["mode_inner"]),
        "mode_outer": int(row["mode_outer"]),
        "step": int(row["step"]),
    }


def find_mesh(directory: str, prefix: str, step: int):
    """Locate <prefix>_<step>.vtm (or .vtu/.pvtu/.vtk, padded step) in directory."""
    for stepstr in (str(step), str(step).zfill(8)):
        for ext in (".vtm", ".vtu", ".pvtu", ".vtk"):
            path = os.path.join(directory, f"{prefix}_{stepstr}{ext}")
            if os.path.isfile(path):
                return path
    return None


def instability_summary(directory: str, which: int = 2,
                        pattern: str = "*_instability.csv",
                        fallback_last: bool = False,
                        stretch_speed: float | None = None,
                        time: float | None = None) -> pd.DataFrame:
    """Table with the representative state of every run in `directory`. With
    `fallback_last=True`, runs that never buckled use their last step instead
    of being skipped. Pass `time` to pick, for every run, the step closest to
    that simulation time instead of the which-th buckling/creasing step."""
    rows = []
    for csv in sorted(glob.glob(os.path.join(directory, pattern))):
        sel = select_instability_step(csv, which, fallback_last, stretch_speed, time)
        if sel is None:
            print(f"[skip] {os.path.basename(csv)}: never buckled/creased")
            continue
        sel["mesh"] = find_mesh(os.path.dirname(csv), sel["prefix"], sel["step"])
        rows.append(sel)
    cols = ["prefix", "time", "stretch_ratio", "compression", "class",
            "mode_inner", "mode_outer", "step", "mesh"]
    return pd.DataFrame(rows, columns=cols)


# ---------------------------------------------------------------------------
# Wall thickness (historic minimum over the run)
#
# Two independent sources, since older runs don't have the new CSV columns yet:
#
# - *_from_csv: reads the min_thickness/max_thickness columns that
#   analyzeSolution (Utils.cpp) now writes directly into *_instability.csv —
#   one value per step, no extra I/O. Doesn't carry theta_at_min. Only works
#   on runs launched after that change.
# - *_from_files: scans every <prefix>_thickness_<step>.csv (theta,r_inner,
#   r_outer,thickness — the full ray-cast sweep), which analyzeSolution has
#   always written every step (independently of --outEvery). Slower (one file
#   read per step) but works on any run, old or new, and also gives
#   theta_at_min. Use this on runs launched before the CSV-column change.
#
# The plain (no-suffix) names try the CSV columns first and fall back to the
# files automatically — convenient once every run has the new columns.
# ---------------------------------------------------------------------------
THICKNESS_FILE_RE = re.compile(r"_thickness_(\d+)\.csv$")
_THICKNESS_HIST_COLS = ["step", "time", "min_thickness", "max_thickness", "theta_at_min"]


def min_thickness_history_from_files(directory: str, prefix: str) -> pd.DataFrame:
    """Time series of the min/max wall thickness for one run, computed by
    scanning every ``<prefix>_thickness_<step>.csv`` in `directory` (rows with
    thickness < 0 are ray-cast misses and are ignored). Works on any run,
    including ones without the ``min_thickness`` CSV column. Returns a
    DataFrame sorted by step: step, time, min_thickness, max_thickness,
    theta_at_min (empty if no thickness files are found)."""
    rows = []
    for f in glob.glob(os.path.join(directory, f"{prefix}_thickness_*.csv")):
        m = THICKNESS_FILE_RE.search(os.path.basename(f))
        if not m:
            continue
        tdf = pd.read_csv(f)
        tdf.columns = [c.lstrip("#").strip() for c in tdf.columns]
        valid = tdf[tdf["thickness"] >= 0]
        if valid.empty:
            continue
        i = valid["thickness"].idxmin()
        rows.append({
            "step": int(m.group(1)),
            "min_thickness": float(valid.loc[i, "thickness"]),
            "max_thickness": float(valid["thickness"].max()),
            "theta_at_min": float(valid.loc[i, "theta"]),
        })
    if not rows:
        return pd.DataFrame(columns=_THICKNESS_HIST_COLS)
    hist = pd.DataFrame(rows).sort_values("step").reset_index(drop=True)

    csv_path = os.path.join(directory, prefix + "_instability.csv")
    if os.path.isfile(csv_path):
        main = _read_instability_csv(csv_path)
        hist = hist.merge(main[["step", "time"]], on="step", how="left")
    else:
        hist["time"] = np.nan
    return hist[_THICKNESS_HIST_COLS]


def min_thickness_history_from_csv(directory: str, prefix: str) -> pd.DataFrame:
    """Time series of the min/max wall thickness for one run, read straight
    from the ``min_thickness``/``max_thickness`` columns of
    ``<prefix>_instability.csv``. No ``theta_at_min`` (not stored there — use
    `min_thickness_history_from_files` for that). Empty if the CSV or those
    columns don't exist yet (older runs)."""
    csv_path = os.path.join(directory, prefix + "_instability.csv")
    if not os.path.isfile(csv_path):
        return pd.DataFrame(columns=_THICKNESS_HIST_COLS)
    main = _read_instability_csv(csv_path)
    if "min_thickness" not in main.columns:
        return pd.DataFrame(columns=_THICKNESS_HIST_COLS)
    hist = main[main["min_thickness"] >= 0][["step", "time", "min_thickness"]].copy()
    hist["max_thickness"] = main.loc[hist.index, "max_thickness"]
    hist["theta_at_min"] = np.nan
    return hist[_THICKNESS_HIST_COLS].sort_values("step").reset_index(drop=True)


def min_thickness_history(directory: str, prefix: str) -> pd.DataFrame:
    """`min_thickness_history_from_csv`, falling back to
    `min_thickness_history_from_files` when the CSV has no thickness columns
    (older runs)."""
    hist = min_thickness_history_from_csv(directory, prefix)
    if not hist.empty:
        return hist
    return min_thickness_history_from_files(directory, prefix)


def _historic_min_from_hist(hist: pd.DataFrame, prefix: str) -> dict | None:
    if hist.empty:
        return None
    row = hist.loc[hist["min_thickness"].idxmin()]
    return {
        "prefix": prefix,
        "step": int(row["step"]),
        "time": float(row["time"]) if pd.notna(row["time"]) else None,
        "min_thickness": float(row["min_thickness"]),
        "max_thickness": float(row["max_thickness"]) if pd.notna(row["max_thickness"]) else None,
        "theta_at_min": float(row["theta_at_min"]) if pd.notna(row["theta_at_min"]) else None,
    }


def historic_min_thickness_from_files(directory: str, prefix: str) -> dict | None:
    """The single lowest wall thickness ever reached by one run, with the
    step/time/angle it occurred at, computed from the per-step
    ``<prefix>_thickness_<step>.csv`` files. None if none are found."""
    return _historic_min_from_hist(min_thickness_history_from_files(directory, prefix), prefix)


def historic_min_thickness_from_csv(directory: str, prefix: str) -> dict | None:
    """The single lowest wall thickness ever reached by one run, read from the
    ``min_thickness``/``max_thickness`` columns of ``*_instability.csv``
    (``theta_at_min`` is always None here). None if those columns aren't
    present."""
    return _historic_min_from_hist(min_thickness_history_from_csv(directory, prefix), prefix)


def historic_min_thickness(directory: str, prefix: str) -> dict | None:
    """`historic_min_thickness_from_csv`, falling back to
    `historic_min_thickness_from_files` when the CSV has no thickness columns
    (older runs). None if neither source has data."""
    return _historic_min_from_hist(min_thickness_history(directory, prefix), prefix)


def _min_thickness_summary(directory: str, pattern: str, historic_fn) -> pd.DataFrame:
    matches = sorted(glob.glob(os.path.join(directory, pattern)))
    if not matches:
        print(f"[warn] no files matched {pattern!r} under {directory!r} — "
              f"check the pattern (remember '*' doesn't cross '/')")
    rows = []
    for csv in matches:
        prefix = os.path.basename(csv)[:-len("_instability.csv")]
        res = historic_fn(os.path.dirname(csv), prefix)
        if res is None:
            print(f"[skip] {prefix}: no thickness data found")
            continue
        rows.append(res)
    cols = ["prefix", "step", "time", "min_thickness", "max_thickness", "theta_at_min"]
    df = pd.DataFrame(rows, columns=cols)
    print(f"[done] {len(matches)} file(s) matched, {len(df)} row(s) with thickness data")
    return df


def min_thickness_summary_from_files(directory: str, pattern: str = "*_instability.csv") -> pd.DataFrame:
    """Table with the historic minimum wall thickness of every run in
    `directory`, computed from the per-step ``<prefix>_thickness_<step>.csv``
    files. Use this on runs launched before the ``min_thickness`` CSV column
    existed (slower, but works on any run and also reports ``theta_at_min``).

    Example: ``min_thickness_summary_from_files(folder, pattern="nx_500*_instability.csv")``
    """
    return _min_thickness_summary(directory, pattern, historic_min_thickness_from_files)


def min_thickness_summary_from_csv(directory: str, pattern: str = "*_instability.csv") -> pd.DataFrame:
    """Table with the historic minimum wall thickness of every run in
    `directory`, read straight from the ``min_thickness``/``max_thickness``
    columns of ``*_instability.csv`` (fast, but needs runs launched after that
    column was added)."""
    return _min_thickness_summary(directory, pattern, historic_min_thickness_from_csv)


def min_thickness_summary(directory: str, pattern: str = "*_instability.csv") -> pd.DataFrame:
    """`min_thickness_summary_from_csv`, falling back per-run to
    `min_thickness_summary_from_files` when a run's CSV has no thickness
    columns yet — convenient once every run has the new columns.

    Example: ``min_thickness_summary(folder, pattern="nx_500*_instability.csv")``
    """
    return _min_thickness_summary(directory, pattern, historic_min_thickness)


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def _display(plt_obj, png=None, scale=2.0):
    """Screenshot and, in a notebook, display it inline (like the old script)."""
    out = (png + ".png") if (png and not png.endswith(".png")) else (png or ".vedo_instability.png")
    plt_obj.screenshot(out, scale=scale)
    try:
        import IPython.display as ipd
        ipd.display(ipd.Image(filename=out))
    except Exception:  # noqa: BLE001 — not in a notebook
        pass
    return out


def plot_state(file_path: str, title: str = "", field="mesh",
               colormap="plasma", png=None, zoom=1.1, size=(900, 900),
               background: bool = False, background_fields=("xS", "yS"),
               background_mode: str = "field", contour: bool = False,
               contour_style: str = "silhouette",
               contour_color="black", contour_inner_color=None,
               contour_lw: float = 4, contour_smooth: bool = False,
               contour_smooth_iterations: int = 300,
               contour_smooth_pass_band: float = 0.01,
               contour_halo_scale: float = 1.03,
               contour_halo_inner_scale: float = 0.97,
               contour_crack_bins: int = 36, contour_crack_threshold: float = 0.03,
               contour_crack_gap: float = 0.08, contour_crack_points: int = 300,
               mesh_smooth: bool = False, mesh_smooth_iterations: int = 300,
               mesh_smooth_pass_band: float = 0.01,
               mask_field: str = None, mask_threshold: float = None,
               shading: bool = False):
    """Render a single .vtm/.vtu as a 2D mesh. `field` selects the style: "mesh"
    (default) for white + black wireframe, "None" for plain cj_blue with no
    wireframe, or a field name to color by it (no wireframe, see `_style`).

    `background=True` adds a plain black shape behind the main mesh.
    `background_mode` picks its shape:
    - "field" (default): built from the `background_fields` point-data
      coordinates (default "xS","yS", the spatial/physical node position)
      instead of the mesh's raw geometry — the actual (possibly irregular)
      shape traced by those coordinates, useful to reveal a gap (e.g. a
      fracture) against the raw mesh geometry.
    - "annulus": a clean idealized ring (vedo.Disc) whose inner/outer radii
      are the min/max distance-from-origin of the mesh's own (already
      assembled) points — useful for annulus-type runs where the raw mesh
      isn't a perfect ring, e.g. from buckling. Uses the mesh geometry
      rather than a field, since for multiblock runs (several
      rotated/translated sectors merged into one ring) a point-data field is
      only correct in each block's own local frame.

    `contour=True` adds a border around the mesh, on top of whatever `field`
    style is drawn. `contour_style` picks how:
    - "silhouette" (default): traces the mesh's actual boundary edges (see
      `_silhouette_loops`). `contour_color`/`contour_lw` set the outer
      loop's color and line width. `contour_inner_color`, if given, colors
      the other boundary loop(s) (e.g. the inner ring of an annulus, or a
      crack boundary) differently — split from the outer loop by whichever
      has the largest mean distance from the origin; left as None
      (default), every loop uses `contour_color`. `contour_smooth=True`
      smooths the loop's high-frequency mesh-resolution jaggedness (via
      `_smooth_loop`, Windowed Sinc) while preserving the actual
      large-scale buckling/creasing wave. `contour_smooth_iterations` is the
      strength knob (more = smoother; it's a periodic Taubin filter over the
      loop points, see `_smooth_loop`); `contour_smooth_pass_band` is unused
      (kept for back-compat). This traces real edges,
      so on a self-intersecting/creased mesh (material folded onto itself)
      the loop inherits those crossings and can look messy.
    - "halo": paints scaled copies of the whole mesh behind it instead (see
      `_scaled_halo`) — `contour_color` at `contour_halo_scale` (>1, grows
      outward) for the outer border, `contour_inner_color` (falling back to
      `contour_color` if None) at `contour_halo_inner_scale` (<1, shrinks
      inward) for the inner one. Since this never traces a 1D boundary
      curve, it stays clean on self-intersecting/creased meshes where
      "silhouette" looks bad — at the cost of a uniform-width-looking
      border that isn't quite tracing the true edge.
    - "crack": traces the true boundary like "silhouette", but replaces any
      self-intersecting petal with a clean zero-width radial spike instead
      (see `_crack_loop`) — reads as a crease/crack reaching inward rather
      than a tangle of loops, while still hugging the real boundary
      everywhere else (unlike "halo"'s uniform-width approximation).
      `contour_crack_bins`/`contour_crack_threshold`/`contour_crack_gap`
      control spike detection (coarse per-angle median, how far a point
      must stick out past it to count as a spike, and the angular gap used
      to group spike points into one spike); `contour_crack_points` sets
      the smooth baseline's resolution. Only applies to the inner loop
      (the outer one is plotted with the ordinary "silhouette" behavior,
      since self-contact typically only affects a hole boundary);
      `contour_inner_color` falls back to `contour_color` if not given,
      same as "halo".

    `shading=True` extrudes the mesh into a thin 3D slab and lights it
    (plastic-style), viewed from a slight angle — the flat cutout gets a
    subtle raised/beveled look instead of a uniform flat fill. Implies
    `contour=True` (the extruded rim alone reads poorly without one) and
    drops the "mesh" style's internal wireframe (it doesn't extrude well;
    the contour outlines the shape instead).

    `mesh_smooth=True` smooths the mesh's own geometry (Windowed Sinc, same
    idea as `_smooth_loop`) before anything else uses it — the actual filled
    shape gets a smooth boundary too, instead of just an auxiliary outline,
    so a "halo" or smoothed "silhouette" border matches the fill exactly
    (no thin gap at sharp mesh-resolution facets). Drops the "mesh" style's
    wireframe (drawn from the un-smoothed geometry, it would no longer
    align). `mesh_smooth_iterations` controls how aggressive it is.

    `mask_field`/`mask_threshold`, if both given, extract the real sub-mesh
    of cells (or points) whose `mask_field` value is >= `mask_threshold`
    (e.g. keep only `phi >= 0.3`, dropping fully-broken material) — a
    ParaView-style Threshold filter (see `_threshold_mesh`), applied before
    anything else uses the mesh, so the border/contour/halo — not just the
    fill — follows the masked-out region too."""
    mesh = load_2d_mesh(file_path)
    if mask_field is not None and mask_threshold is not None:
        mesh = _threshold_mesh(mesh, mask_field, mask_threshold)
    objs = []
    if background:
        if background_mode == "annulus":
            bg = _annulus_at_mesh_radius(mesh, z=-1e-3)
        else:
            xfield, yfield = background_fields
            bg = _mesh_at_field_coords(mesh, xfield, yfield, z=-1e-3)
        bg.color("black").alpha(1.0).lighting("off")
        objs.append(bg)
    mesh, wire = _style(mesh, field, colormap)
    if mesh_smooth:
        mesh = mesh.smooth(niter=mesh_smooth_iterations, pass_band=mesh_smooth_pass_band, boundary=True)
        wire = None
    top_z = 0.0
    if shading:
        diag = np.linalg.norm(np.array(mesh.bounds()[1::2]) - np.array(mesh.bounds()[0::2]))
        mesh = mesh.extrude(zshift=0.02 * diag, cap=True).lighting("plastic")
        top_z = mesh.bounds()[5]
        wire = None
        contour = True
    if contour and contour_style == "halo":
        outer_halo = _scaled_halo(mesh.clone(), contour_halo_scale, z=-3e-3)
        objs.append(outer_halo.color(contour_color).alpha(1.0).lighting("off"))
        inner_color = contour_inner_color if contour_inner_color is not None else contour_color
        inner_halo = _scaled_halo(mesh.clone(), contour_halo_inner_scale, z=-2e-3)
        objs.append(inner_halo.color(inner_color).alpha(1.0).lighting("off"))
    elif contour and contour_style == "crack":
        outer, inner = (_silhouette_loops(mesh.clone()) if shading
                        else _boundary_loops(mesh.clone()))
        if contour_smooth:
            outer = _smooth_loop(outer, niter=contour_smooth_iterations,
                                 pass_band=contour_smooth_pass_band)
        objs.append(outer.color(contour_color).lw(contour_lw).z(top_z + 1e-4))
        if inner is not None:
            inner_color = contour_inner_color if contour_inner_color is not None else contour_color
            crack = _crack_loop(inner, coarse_bins=contour_crack_bins,
                                spike_threshold=contour_crack_threshold,
                                cluster_gap=contour_crack_gap,
                                n_smooth=contour_crack_points)
            objs.append(crack.color(inner_color).lw(contour_lw).z(top_z + 1e-4))
    elif contour:
        if contour_inner_color is None:
            outline = (mesh.clone().silhouette(direction=(0, 0, 1)) if shading
                       else mesh.clone().boundaries())
            if contour_smooth:
                outline = _smooth_loop(outline, niter=contour_smooth_iterations,
                                       pass_band=contour_smooth_pass_band)
            outline.color(contour_color).lw(contour_lw).z(top_z + 1e-4)
            objs.append(outline)
        else:
            outer, inner = (_silhouette_loops(mesh.clone()) if shading
                            else _boundary_loops(mesh.clone()))
            if contour_smooth:
                outer = _smooth_loop(outer, niter=contour_smooth_iterations,
                                     pass_band=contour_smooth_pass_band)
                if inner is not None:
                    inner = _smooth_loop(inner, niter=contour_smooth_iterations,
                                         pass_band=contour_smooth_pass_band)
            objs.append(outer.color(contour_color).lw(contour_lw).z(top_z + 1e-4))
            if inner is not None:
                objs.append(inner.color(contour_inner_color).lw(contour_lw).z(top_z + 1e-4))
    objs.extend(o for o in (mesh, wire) if o is not None)
    plt_obj = vedo.Plotter(offscreen=True, interactive=False, axes=0, size=size)
    plt_obj.add(*objs).parallel_projection(not shading)
    if title:
        plt_obj.add(vedo.Text2D(title, pos="top-center", c="black", s=0.9))
    plt_obj.reset_camera()
    if shading:
        plt_obj.camera.Elevation(-15)
        plt_obj.camera.Azimuth(10)
    plt_obj.zoom(zoom)
    return _display(plt_obj, png)


def plot_states(directory: str, which: int = 2, pattern: str = "*_instability.csv",
                df=None, fallback_last: bool = False, stretch_speed: float | None = None,
                time: float | None = None,
                field="mesh", colormap="plasma", png=None, cols=None,
                panel=(720, 720), zoom=1.1, title_size=1.4):
    """Render the representative 2D mesh of every run in `directory` in a grid.

    Pass `pattern` to filter which runs, or a precomputed `df` from
    instability_summary(...) to plot exactly those. With `fallback_last=True`,
    runs that never buckled are shown at their last step. Pass `time` to plot
    the step closest to that simulation time for every run, instead of the
    which-th buckling/creasing step. `field` selects the mesh style: "mesh"
    (default) draws a plain white mesh with black wireframe, "None" draws
    plain white with no wireframe, and any other field name (e.g. "d", "phi")
    colors it with `colormap` and drops the wireframe (the two together don't
    add anything). Returns the summary DataFrame and displays the figure
    inline in a notebook."""
    if df is None:
        df = instability_summary(directory, which, pattern, fallback_last, stretch_speed, time)
    label = f"time = {time:.4g}" if time is not None else f"which = {which}"
    print(f"\n=== Instability summary ({label}) ===")
    if not df.empty:
        print(df.drop(columns=["mesh"]).to_string(index=False))

    drawable = df[df["mesh"].notna()].reset_index(drop=True)
    if drawable.empty:
        print("\nNo meshes found to plot (table only).")
        return df

    n = len(drawable)
    ncols = cols or min(n, math.ceil(math.sqrt(n)))
    nrows = math.ceil(n / ncols)
    plt_obj = vedo.Plotter(shape=(nrows, ncols), offscreen=True, interactive=False,
                           axes=0, size=(panel[0] * ncols, panel[1] * nrows), sharecam=False)

    for i, r in drawable.iterrows():
        try:
            mesh = load_2d_mesh(r["mesh"])
            mesh, wire = _style(mesh, field, colormap)
            title = (f"{r['prefix']}  step {r['step']} (t={r['time']:.4g})\n"
                     f"stretch={r['stretch_ratio']:.3g}  "
                     f"compression={r['compression']*100:.1f}%\n"
                     f"{r['class']}  m_in={r['mode_inner']} m_out={r['mode_outer']}")
            objs = [o for o in (mesh, wire) if o is not None]
            objs.append(vedo.Text2D(title, pos="top-center", c="black", s=title_size))
            plt_obj.at(i).add(*objs)
            plt_obj.at(i).parallel_projection(True)
            plt_obj.at(i).reset_camera().zoom(zoom)
        except Exception as exc:  # noqa: BLE001
            plt_obj.at(i).add(vedo.Text2D(f"{r['prefix']}\nread error:\n{exc}",
                                          pos="top-center", c="red", s=title_size))

    _display(plt_obj, png)
    return df


def find_last_mesh(directory: str, prefix: str):
    """Locate the highest-step ``<prefix>_<step>.vtm`` (or .vtu/.pvtu/.vtk) for a
    run by scanning the directory for matching filenames — no CSV involved.
    Returns (step, path), or None if no numbered mesh file is found (files like
    ``<prefix>_last.vtm`` are ignored since their step isn't numeric)."""
    best = None
    for ext in (".vtm", ".vtu", ".pvtu", ".vtk"):
        for path in glob.glob(os.path.join(directory, f"{prefix}_*{ext}")):
            stem = os.path.basename(path)[len(prefix) + 1: -len(ext)]
            if not stem.isdigit():
                continue
            step = int(stem)
            if best is None or step > best[0]:
                best = (step, path)
    return best


def _last_step_from_instability(csv_path: str):
    """Read just the last non-empty line of a *_instability.csv (seeking from
    the end of the file, no pandas) and return its `step` value. Much cheaper
    than parsing the whole CSV or globbing every mesh file in a run when all
    we need is the final step number. Returns None if the file is empty, the
    last line is a header, or the step field can't be parsed."""
    with open(csv_path, "rb") as f:
        f.seek(0, os.SEEK_END)
        size = f.tell()
        pos, buf = size, b""
        while pos > 0 and buf.count(b"\n") < 2:
            step_back = min(4096, pos)
            pos -= step_back
            f.seek(pos)
            buf = f.read(step_back) + buf
    lines = [l for l in buf.splitlines() if l.strip()]
    if not lines:
        return None
    last = lines[-1].decode(errors="replace")
    if last.lstrip().startswith("#"):
        return None
    try:
        return int(float(last.split(",")[0].strip()))
    except ValueError:
        return None


def find_last_state(directory: str, prefix: str):
    """Fast path for `find_last_mesh`: if `<prefix>_instability.csv` exists in
    `directory`, read its last line for the final step and locate that exact
    mesh file with `find_mesh` (a handful of `os.path.isfile` checks) instead
    of globbing every numbered mesh file in the run. Falls back to
    `find_last_mesh` if there's no instability CSV, or its last step has no
    matching mesh (e.g. still being written). Returns (step, path) or None."""
    csv_path = os.path.join(directory, f"{prefix}_instability.csv")
    if os.path.isfile(csv_path):
        step = _last_step_from_instability(csv_path)
        if step is not None:
            path = find_mesh(directory, prefix, step)
            if path is not None:
                return step, path
    return find_last_mesh(directory, prefix)


def find_state_at_time(directory: str, prefix: str, time: float):
    """Locate the mesh whose recorded `time` is closest to the requested
    value, using `<prefix>_instability.csv` (needs the full CSV, unlike
    `find_last_state`, since any row could be the closest one). Meshes are
    typically only saved every N steps, not every CSV row, so rows are tried
    in order of increasing distance from `time` until one has an actual mesh
    file on disk. Returns (step, time, path), or None if there's no CSV or
    no row has a matching mesh."""
    csv_path = os.path.join(directory, f"{prefix}_instability.csv")
    if not os.path.isfile(csv_path):
        return None
    df = _read_instability_csv(csv_path)
    if df.empty:
        return None
    order = (df["time"] - time).abs().argsort()
    for _, row in df.iloc[order].iterrows():
        step = int(row["step"])
        path = find_mesh(directory, prefix, step)
        if path is not None:
            return step, float(row["time"]), path
    return None


def plot_last_states(directory: str, pattern: str = "*_instability.csv",
                     folder_pattern: str | None = None, time: float | None = None,
                     field="mesh", colormap="plasma", png=None, cols=None,
                     panel=(720, 720), zoom=1.1, title_size=1.4,
                     one_by_one: bool = False):
    """Fast version of `plot_states`: for every run, grabs one mesh file
    already on disk and renders it — no buckling/creasing classification, no
    config lookups. `field` selects the mesh style exactly like in
    `plot_states` ("mesh" = white + wireframe, "None" = plain white, other =
    colored by that field with no wireframe). Returns a DataFrame (prefix,
    step, time, mesh).

    By default (`time=None`) grabs each run's last step, via `find_last_state`
    — cheap, since it only needs the last line of `<prefix>_instability.csv`
    (or falls back to globbing mesh files if there's no CSV). Pass `time` to
    instead grab, for every run, the step whose recorded time is closest to
    that value, via `find_state_at_time` — this needs the full CSV, so it's
    only available for runs that have `<prefix>_instability.csv` (runs
    without one are skipped).

    By default renders every run into one grid figure (`cols` columns, or a
    near-square grid if omitted) and displays it inline in a notebook — runs
    get small once there are many. Pass `one_by_one=True` to instead render
    and display each run as its own full-size image, one after another as
    they're computed (`png`, if given, is suffixed with the run's prefix so
    each gets its own file).

    Two ways to enumerate runs:
    - `pattern` (default): glob `*_instability.csv` files under `directory`
      (e.g. "*/*_instability.csv" for one subfolder per run) and derive the
      prefix from each filename.
    - `folder_pattern`: glob subfolders of `directory` directly (e.g.
      "kD_*_ref") and use each subfolder's own name as the prefix, assuming
      the ``<prefix>/<prefix>_<step>.vtm`` layout."""
    if folder_pattern is not None:
        pairs = [(os.path.basename(d), d)
                 for d in sorted(glob.glob(os.path.join(directory, folder_pattern)))
                 if os.path.isdir(d)]
    else:
        pairs = [(os.path.basename(csv)[:-len("_instability.csv")], os.path.dirname(csv))
                 for csv in sorted(glob.glob(os.path.join(directory, pattern)))]

    rows = []
    for prefix, subdir in pairs:
        if time is not None:
            found = find_state_at_time(subdir, prefix, time)
            if found is None:
                print(f"[skip] {prefix}: no instability CSV or no mesh for the matched step")
                continue
            step, row_time, mesh_path = found
        else:
            found = find_last_state(subdir, prefix)
            if found is None:
                print(f"[skip] {prefix}: no numbered mesh files found")
                continue
            step, mesh_path = found
            row_time = None
        rows.append({"prefix": prefix, "step": step, "time": row_time, "mesh": mesh_path})

    df = pd.DataFrame(rows, columns=["prefix", "step", "time", "mesh"])
    if df.empty:
        print("Nothing to plot.")
        return df

    def _title(r):
        if r["time"] is None:
            return f"{r['prefix']}\nstep {r['step']}"
        return f"{r['prefix']}\nstep {r['step']} (t={r['time']:.4g})"

    if one_by_one:
        for _, r in df.iterrows():
            title = _title(r)
            run_png = f"{png}_{r['prefix']}" if png else None
            plt_obj = vedo.Plotter(offscreen=True, interactive=False, axes=0, size=panel)
            try:
                mesh = load_2d_mesh(r["mesh"])
                mesh, wire = _style(mesh, field, colormap)
                objs = [o for o in (mesh, wire) if o is not None]
                objs.append(vedo.Text2D(title, pos="top-center", c="black", s=title_size))
                plt_obj.add(*objs).parallel_projection(True)
                plt_obj.reset_camera().zoom(zoom)
            except Exception as exc:  # noqa: BLE001
                plt_obj.add(vedo.Text2D(f"{r['prefix']}\nread error:\n{exc}",
                                        pos="top-center", c="red", s=title_size))
            _display(plt_obj, run_png)
        return df

    n = len(df)
    ncols = cols or min(n, math.ceil(math.sqrt(n)))
    nrows = math.ceil(n / ncols)
    plt_obj = vedo.Plotter(shape=(nrows, ncols), offscreen=True, interactive=False,
                           axes=0, size=(panel[0] * ncols, panel[1] * nrows), sharecam=False)

    for i, r in df.iterrows():
        try:
            mesh = load_2d_mesh(r["mesh"])
            mesh, wire = _style(mesh, field, colormap)
            title = _title(r)
            objs = [o for o in (mesh, wire) if o is not None]
            objs.append(vedo.Text2D(title, pos="top-center", c="black", s=title_size))
            plt_obj.at(i).add(*objs)
            plt_obj.at(i).parallel_projection(True)
            plt_obj.at(i).reset_camera().zoom(zoom)
        except Exception as exc:  # noqa: BLE001
            plt_obj.at(i).add(vedo.Text2D(f"{r['prefix']}\nread error:\n{exc}",
                                          pos="top-center", c="red", s=title_size))

    _display(plt_obj, png)
    return df


# ---------------------------------------------------------------------------
# Config file (<prefix>_config.txt: "key = value" lines with # comments)
# ---------------------------------------------------------------------------
def read_config_param(config_path: str, param: str, cast=float, default=None):
    """Read `param` from a hiperlife config file (lines like ``stretchSpeed = 3``,
    with optional ``#`` comments). Returns `default` if the file/param is missing."""
    try:
        with open(config_path, "r") as f:
            for raw in f:
                line = raw.split("#", 1)[0].strip()   # drop comments
                if "=" not in line:
                    continue
                key, val = line.split("=", 1)
                if key.strip() == param:
                    val = val.strip()
                    try:
                        return cast(val) if cast else val
                    except (ValueError, TypeError):
                        return val
    except FileNotFoundError:
        pass
    return default


# ---------------------------------------------------------------------------
# Experimental reference points (zebrafish heart, from the old plot_instability)
# y-values are stretch ratios; displayed as compression via 100 - y*100.
# ---------------------------------------------------------------------------
EXP_LABELS = ["30hpf", "36hpf", "42hpf", "48hpf"]

VENTRICLE_THICKNESS = np.array([9.3 / 36., 6.6 / 42., 4.3 / 40.5, 4.7 / 35.])
VENTRICLE_SYS_DIAS = np.array([0.75 + 0.02, 0.45, 0.5, 0.57])
VENTRICLE_SYS_REST = np.array([0.9, 0.73, 0.6, 0.65])

ATRIUM_THICKNESS = np.array([18. / 55.5, 12. / 59., 13. / 45., 16. / 59.])
ATRIUM_DIAS_SYS = np.array([0.8, 0.70, 0.65, 0.74])
ATRIUM_DIAS_REST = np.array([0.9, 0.68, 0.53, 0.57])


def plot_experimental_points(ax, points_to_show=(0, 1, 2, 3), annotate=True,
                             show_sys_dias=True, show_sys_rest=True):
    """Overlay the zebrafish ventricle/atrium sys-dias & sys-resting reference
    points (as in the old plot_instability). y-values are stretch ratios, so use
    together with the 100 - y*100 compression formatter. `show_sys_dias` and
    `show_sys_rest` toggle the sys/dias and sys/resting point families."""
    idx = list(points_to_show)
    marker_kw = dict(linestyle="None", markersize=10, markeredgecolor="white",
                     markeredgewidth=1.2, zorder=5)
    # sys-dias points are drawn larger so they stand out from the sys-resting family
    sys_dias_kw = {**marker_kw, "markersize": 15}
    if show_sys_dias:
        ax.plot(VENTRICLE_THICKNESS[idx], VENTRICLE_SYS_DIAS[idx], marker="o",
                color="lightgreen", label="Ventricle (systole-diastole)", **sys_dias_kw)
        ax.plot(ATRIUM_THICKNESS[idx], ATRIUM_DIAS_SYS[idx], marker="s",
                color="lightblue", label="Atrium (systole-diastole)", **sys_dias_kw)
    if show_sys_rest:
        ax.plot(VENTRICLE_THICKNESS[idx], VENTRICLE_SYS_REST[idx], marker="o",
                color="green", label="Ventricle (systole-resting)", **marker_kw)
        ax.plot(ATRIUM_THICKNESS[idx], ATRIUM_DIAS_REST[idx], marker="s",
                color="blue", label="Atrium (systole-resting)", **marker_kw)
    if annotate:
        # zorder above the markers (zorder=5) so labels are never hidden by them.
        # every label uses the same (-8, 7) offset (as the 48hpf systole-resting
        # ventricle point) so the tags line up consistently across families.
        annot_kw = dict(textcoords="offset points", fontsize=FS_LEGEND,
                        fontweight=FS_WEIGHT, zorder=6)
        tag_off = (-8, 10)
        for i in idx:
            if show_sys_dias:
                ax.annotate(EXP_LABELS[i], xy=(VENTRICLE_THICKNESS[i], VENTRICLE_SYS_DIAS[i]),
                            xytext=tag_off, **annot_kw)
                ax.annotate(EXP_LABELS[i], xy=(ATRIUM_THICKNESS[i], ATRIUM_DIAS_SYS[i]),
                            xytext=tag_off, **annot_kw)
            if show_sys_rest:
                ax.annotate(EXP_LABELS[i], xy=(VENTRICLE_THICKNESS[i], VENTRICLE_SYS_REST[i]),
                            xytext=tag_off, **annot_kw)
                ax.annotate(EXP_LABELS[i], xy=(ATRIUM_THICKNESS[i], ATRIUM_DIAS_REST[i]),
                            xytext=tag_off, **annot_kw)


# ---------------------------------------------------------------------------
# Buckling point vs thickness (sweep over thick_<T>_<pattern>)
# ---------------------------------------------------------------------------
def buckling_vs_thickness(directory: str, pattern: str, which: int = 1,
                          thickness_regex: str = r"thick_([0-9]*\.?[0-9]+)") -> pd.DataFrame:
    """Sweep every ``*<pattern>*_instability.csv`` in `directory`, read the initial
    thickness from the file name (``thick_<T>_...``), and find the buckling/creasing
    point of each run.

    `which` picks which buckling/creasing row to report (1 = onset, when it first
    buckles — the natural choice for a buckling-vs-thickness curve).

    The compression at that point is taken from the ``compression`` column if the
    file has it, else from ``stretch_ratio`` (compression = 1 - stretch_ratio),
    else computed from ``time`` as ``stretchSpeed * time``, where stretchSpeed is
    read from ``<prefix>_config.txt`` (falls back to 1.0 if unavailable).

    Runs that never buckle are kept with class ``none`` at their last step, so you
    can see they reached that compression without buckling.

    Returns a DataFrame sorted by thickness:
        thickness, prefix, step, time, stretch_ratio, compression, class,
        mode_inner, mode_outer
    """
    rows = []
    for csv in sorted(glob.glob(os.path.join(directory, f"*{pattern}*_instability.csv"))):
        name = os.path.basename(csv)
        prefix = name[:-len("_instability.csv")]
        m = re.search(thickness_regex, name)
        if not m:
            print(f"[skip] {name}: no thickness ('{thickness_regex}') in name")
            continue
        thickness = float(m.group(1))

        df = _read_instability_csv(csv)
        df["class"] = df["class"].astype(str).str.strip()

        buckled = df[df["class"].isin(BUCKLED_CLASSES)].reset_index(drop=True)
        if not buckled.empty:
            row = buckled.iloc[min(which - 1, len(buckled) - 1)]
            cls = str(row["class"])
        else:
            row = df.iloc[-1]        # never buckled: last step reached
            cls = "none"

        config_path = os.path.join(os.path.dirname(csv), prefix + "_config.txt")
        sr, comp = _stretch_and_compression(df, row, config_path)

        rows.append({
            "thickness": thickness,
            "prefix": prefix,
            "step": int(row["step"]),
            "time": float(row["time"]),
            "stretch_ratio": sr,
            "compression": comp,
            "class": cls,
            "mode_inner": int(row["mode_inner"]),
            "mode_outer": int(row["mode_outer"]),
        })

    cols = ["thickness", "prefix", "step", "time", "stretch_ratio",
            "compression", "class", "mode_inner", "mode_outer"]
    return pd.DataFrame(rows, columns=cols).sort_values("thickness").reset_index(drop=True)


def plot_buckling_vs_thickness(directory: str, pattern, which: int = 1,
                               thickness_regex: str = r"thick_([0-9]*\.?[0-9]+)",
                               df=None, ax=None, label=None, labels=None,
                               colors=None, fill=True, show_points=True,
                               show_grid=True,
                               unstable_label_offset=(0.0, 0.0),
                               experimental=True, points_to_show=(0, 1, 2, 3),
                               show_sys_dias=True, show_sys_rest=True,
                               xlim=None, ylim=(0, 60), title=None,
                               png=None, show=True):
    """Plot compression-at-buckling vs initial thickness for one or more
    families of runs.

    `pattern` may be a single glob string or a list of them — each gives one
    line (its own buckling-vs-thickness curve). `directory` may likewise be a
    single folder (searched for every pattern) or a list of folders matching
    `pattern` one-to-one (each pattern searched in its own folder). `labels`
    sets the legend text per pattern (falls back to `label` then to
    "Instability simulation 1/2/…"); `colors` overrides the per-line colors
    (a matplotlib color list; cycles if shorter than the pattern list). The
    shaded buckling region is drawn only for the FIRST pattern (`fill=True`).
    With `show_points=False` the per-simulation markers are hidden — the
    buckling curves are drawn as bare lines and the never-buckled crosses are
    omitted (useful for a cleaner, line-only figure). `show_grid=False` hides
    the background grid.

    The y-axis is the stretch ratio (so more compression is lower, matching the
    old plot_instability), but tick labels are shown as compression % via
    ``100 - stretch_ratio*100``. Runs that buckled are joined by a line and the
    buckling region is shaded *below* them (smaller stretch ratio = more
    compressed = buckled); runs that never buckled are gray crosses at the max
    compression they reached. With `experimental=True` the zebrafish ventricle/
    atrium reference points are overlaid. Pass `ax` to draw on your own axes.
    `xlim` is (min, max) in thickness units (None = auto); `ylim` is (min, max)
    in compression % (default 0-60%). `title` sets the plot title (None = none).
    `unstable_label_offset` is an (dx, dy) shift in axes fraction added to the
    default (0.5, 0.12) position of the "Unstable (creasing) region" label, to
    nudge it within the shaded region.

    Returns the underlying DataFrame for a single pattern, or a list of
    DataFrames (one per pattern) when `pattern` is a list."""
    single = isinstance(pattern, str)
    patterns = [pattern] if single else list(pattern)

    if isinstance(directory, (list, tuple)):
        directories = list(directory)
        if len(directories) != len(patterns):
            raise ValueError(
                f"directory list length ({len(directories)}) must match "
                f"pattern list length ({len(patterns)})")
    else:
        directories = [directory] * len(patterns)

    # per-pattern DataFrames: honor a caller-supplied `df` only for the
    # single-pattern case (it's ambiguous otherwise).
    if df is not None and single:
        dfs = [df]
    else:
        dfs = [buckling_vs_thickness(directories[i], p, which, thickness_regex)
               for i, p in enumerate(patterns)]

    default_colors = ["purple", "darkorange", "seagreen", "crimson",
                      "royalblue", "sienna", "magenta", "teal"]
    line_colors = colors if colors is not None else default_colors

    if labels is not None:
        line_labels = list(labels)
    elif label is not None and single:
        line_labels = [label]
    else:
        line_labels = [f"Instability simulation {i + 1}" for i in range(len(patterns))]

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 7.0))

    if experimental:
        plot_experimental_points(ax, points_to_show,
                                 show_sys_dias=show_sys_dias,
                                 show_sys_rest=show_sys_rest)

    for i, dfi in enumerate(dfs):
        if dfi.empty:
            print(f"[warn] pattern {patterns[i]!r}: no matching simulations")
            continue
        print(f"=== {line_labels[i] if i < len(line_labels) else patterns[i]} ===")
        print(dfi.to_string(index=False))

        color = line_colors[i % len(line_colors)]
        lbl = line_labels[i] if i < len(line_labels) else f"Instability simulation {i + 1}"
        buck = dfi[dfi["class"] != "none"]
        none = dfi[dfi["class"] == "none"]

        if not buck.empty:
            ax.plot(buck["thickness"], buck["stretch_ratio"],
                    marker="o" if show_points else "None",
                    linestyle="-", color=color, linewidth=2.2, markersize=8,
                    markeredgecolor="white", markeredgewidth=1.2, label=lbl,
                    zorder=2)
            # shade the buckling region only for the first pattern (see docstring)
            if fill and i == 0:
                # ...all the way down to the bottom of the axis (max
                # compression), not just to the lowest point. The bottom is the
                # most-compressed stretch ratio shown, i.e. 1 - ylim_max/100
                fill_bottom = 1.0 - ylim[1] / 100.0 if ylim is not None else 0.0
                ax.fill_between(buck["thickness"], buck["stretch_ratio"],
                                y2=fill_bottom,
                                color="red", alpha=0.15, label="_nolegend_",
                                zorder=1)
                # label the shaded region directly on top of it (axes-fraction
                # coords, so it stays put regardless of the thickness range)
                ax.text(0.5 + unstable_label_offset[0],
                        0.12 + unstable_label_offset[1],
                        "Unstable (creasing)\nregion",
                        transform=ax.transAxes, ha="center", va="center",
                        fontsize=FS_LEGEND, fontweight=FS_WEIGHT,
                        color="firebrick", alpha=0.8)
        if not none.empty and show_points:
            ax.plot(none["thickness"], none["stretch_ratio"], marker="x",
                    linestyle="None", color="gray", markersize=9, markeredgewidth=2,
                    label="_nolegend_")

    ax.set_xlabel("Initial thickness", fontsize=FS_LABEL, fontweight=FS_WEIGHT)
    ax.set_ylabel("Compression (%)", fontsize=FS_LABEL, fontweight=FS_WEIGHT)
    ax.tick_params(axis="both", labelsize=FS_TICK)
    for tick_label in ax.get_xticklabels() + ax.get_yticklabels():
        tick_label.set_fontweight(FS_WEIGHT)
    # y stores stretch ratio; show it as compression % (higher = more compressed = lower)
    # ylim is given in compression %; convert to stretch ratio (c% -> 1 - c/100)
    if ylim is not None:
        ax.set_ylim(1.0 - ylim[1] / 100.0, 1.0 - ylim[0] / 100.0)
    if xlim is not None:
        ax.set_xlim(*xlim)
    if title is not None:
        ax.set_title(title, fontsize=FS_TITLE, fontweight=FS_WEIGHT, pad=20)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda y, _: f"{(100 - y*100):.0f}%"))
    # NB: matplotlib ignores `False` when line props are also passed, so guard it
    if show_grid:
        ax.grid(True, alpha=0.3, linewidth=0.6)
    else:
        ax.grid(False)
    ax.spines[["top", "right"]].set_visible(False)
    legend = ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2,
                       fontsize=FS_LEGEND, frameon=False)
    for text in legend.get_texts():
        text.set_fontweight(FS_WEIGHT)

    if png is not None:
        out = png if os.path.splitext(png)[1] else png + ".png"
        ax.figure.savefig(out, dpi=300, bbox_inches="tight")
    if show:
        plt.show()
    return dfs[0] if single else dfs


# ---------------------------------------------------------------------------
# 3D buckling map: thickness (x) vs kL/kU ratio (y, log) vs compression (z)
# ---------------------------------------------------------------------------
def buckling_vs_thickness_and_k(directory: str, pattern: str, which: int = 1,
                                thickness_regex: str = r"thick_([0-9]*\.?[0-9]+)",
                                kl_regex: str = r"kL_([0-9]+)",
                                ku_regex: str = r"kU_([0-9]+)") -> pd.DataFrame:
    """Like `buckling_vs_thickness`, but also parses the lower/upper stiffnesses
    from the file name (``kL_<n>_kU_<n>``) and adds ``kL``, ``kU`` and their ratio
    ``k_ratio = kL/kU``. Runs with a missing or zero kU are dropped (ratio would be
    undefined). Returns the DataFrame sorted by (k_ratio, thickness)."""
    df = buckling_vs_thickness(directory, pattern, which, thickness_regex)
    if df.empty:
        return df

    kL, kU = [], []
    for prefix in df["prefix"]:
        ml = re.search(kl_regex, prefix)
        mu = re.search(ku_regex, prefix)
        kL.append(float(ml.group(1)) if ml else np.nan)
        kU.append(float(mu.group(1)) if mu else np.nan)
    df = df.copy()
    df["kL"] = kL
    df["kU"] = kU

    bad = df["kU"].isna() | (df["kU"] == 0) | df["kL"].isna()
    if bad.any():
        for p in df.loc[bad, "prefix"]:
            print(f"[skip] {p}: missing/zero kL or kU (no valid kL/kU ratio)")
        df = df[~bad]
    df["k_ratio"] = df["kL"] / df["kU"]
    return df.sort_values(["k_ratio", "thickness"]).reset_index(drop=True)


def plot_buckling_3d(directory: str, pattern: str, which: int = 1,
                     thickness_regex: str = r"thick_([0-9]*\.?[0-9]+)",
                     kl_regex: str = r"kL_([0-9]+)",
                     ku_regex: str = r"kU_([0-9]+)",
                     df=None, ax=None, surface=True, scatter=True,
                     include_none=True, cmap="viridis",
                     xlim=None, ylim=None, zlim=(0, 60), title=None,
                     png=None, show=True) -> pd.DataFrame:
    """3D buckling map: x = initial thickness, y = kL/kU ratio (log scale),
    z = compression (%) at buckling onset.

    Draws an interpolated surface (``surface=True``, needs >=3 non-collinear
    points) and/or the actual runs as points (``scatter=True``). `include_none`
    controls whether runs that never buckled are shown. `zlim` is (min,max) in
    compression % (default 0-60%); `xlim`/`ylim` set thickness / kL-kU-ratio
    limits (ylim in ratio units, not log). Returns the underlying DataFrame."""
    from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (registers '3d' proj)
    import matplotlib.tri as mtri

    if df is None:
        df = buckling_vs_thickness_and_k(directory, pattern, which,
                                         thickness_regex, kl_regex, ku_regex)
    if df.empty:
        print("No matching simulations.")
        return df
    print(df.to_string(index=False))

    if not include_none:
        df = df[df["class"] != "none"]
    if df.empty:
        print("Nothing to plot after filtering.")
        return df

    if ax is None:
        fig = plt.figure(figsize=(8, 6.5))
        ax = fig.add_subplot(111, projection="3d")

    x = df["thickness"].to_numpy(dtype=float)
    y = np.log10(df["k_ratio"].to_numpy(dtype=float))   # log axis via log10 coord
    z = df["compression"].to_numpy(dtype=float) * 100.0  # compression %

    if surface and len(df) >= 3 and np.unique(x).size >= 2 and np.unique(y).size >= 2:
        try:
            tri = mtri.Triangulation(x, y)
            ax.plot_trisurf(tri, z, cmap=cmap, alpha=0.6, linewidth=0.2,
                            antialiased=True)
        except (ValueError, RuntimeError) as e:
            print(f"[surface skipped] {e}")
    elif surface:
        print("[surface skipped] need >=3 points spanning >=2 thickness and >=2 ratios")

    if scatter:
        buck = df[df["class"] != "none"]
        none = df[df["class"] == "none"]
        if not buck.empty:
            ax.scatter(buck["thickness"], np.log10(buck["k_ratio"]),
                       buck["compression"] * 100.0, c="purple", s=35,
                       depthshade=False, label="buckling onset")
        if include_none and not none.empty:
            ax.scatter(none["thickness"], np.log10(none["k_ratio"]),
                       none["compression"] * 100.0, c="gray", marker="x",
                       s=35, depthshade=False, label="no buckling (max compression)")

    ax.set_xlabel("initial thickness (normalized)")
    ax.set_ylabel("kL / kU")
    ax.set_zlabel("compression (%)")
    # y coord is log10(ratio); label ticks with the actual ratio (10^v)
    ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{10**v:g}"))
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(np.log10(ylim[0]), np.log10(ylim[1]))
    if zlim is not None:
        ax.set_zlim(*zlim)
    if title is not None:
        ax.set_title(title)
    if scatter:
        ax.legend(loc="upper left")

    if png is not None:
        ax.figure.savefig(png if png.endswith(".png") else png + ".png",
                          dpi=200, bbox_inches="tight")
    if show:
        plt.show()
    return df
