#!/usr/bin/env python3
"""Report on a finished large-scale ATS-EcoSIM run of the Snodgrass Mountain watershed (unstructured mesh, one PFT per land cover).

    python3 tools/snodgrass_report.py RUN_DIR [--out docs/reports/snodgrass_aorc] [--start-date 2019-10-01]
                                      [--exo ../shared_files/depth_120m_structure1_geophysics.exo] [--name NAME]

RUN_DIR holds ats_vis_surface_data.h5, ats_vis_data.h5, ats_vis_surface_mesh.h5, ats_vis_mesh.h5 and the checkpoints.
Writes OUT/report.html (self-contained), OUT/figures/*.png, OUT/metrics.json. Needs numpy, scipy, h5py, netCDF4, matplotlib.

What it makes (the run itself is only read):
  1 vegetation type (map, areas, elevation, LAI)
  2 transpiration and total evapotranspiration (maps; time series of sample cells of each vegetation type)
  3 snow depth (maps; time series of the same cells)
  4 flow: water table depth (maps, time series), surface water leaving SUF1 (from the checkpoints, see the notes in the report)

The daily outputs are instantaneous values at the snapshot time (00:00 of each day), not daily totals; the report says so
wherever it matters. Written for one run layout: surface cells of one vertical column each (18 layers here).
"""
import argparse
import base64
import datetime as dt
import glob
import json
import re
import sys
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.spatial import cKDTree

PATM = 101325.0
INK, MUTED, GRID = "#191919", "#666666", "#e5e5e5"
# EcoSIM plant functional types of the land cover classes (Snodgrass_ATSEcoSIM_*.xml) and the pft_tests column they match
VEG = [  # pft id, name, colour (categorical slots of the dataviz palette; barren is a neutral)
    (19, "Evergreen forest", "#008a17", "pft_tests: evergreen"),
    (22, "Deciduous forest", "#f2a600", "pft_tests: deciduous"),
    (23, "Woody wetlands", "#257de0", "no pft_tests column (temperate broadleaf deciduous tree)"),
    (68, "Shrub/scrub", "#6a4ce2", "pft_tests: shrub"),
    (77, "Grassland/herbaceous", "#f47230", "pft_tests: grass"),
    (0, "Barren", "#8a8a8a", "pft_tests: bare ground"),
]
VEG_ID = [v[0] for v in VEG]
VEG_NAME = {v[0]: v[1] for v in VEG}
VEG_COL = {v[0]: v[2] for v in VEG}
LINESTYLES = ["-", "--", ":"]
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "figure.dpi": 110, "savefig.dpi": 130,
    "legend.frameon": False, "legend.fontsize": 8,
})


# ---------------------------------------------------------------- reading the run
def keys_sorted(g):
    return sorted(g.keys(), key=int)


def read_surface(run, names):
    out = {}
    with h5py.File(run / "ats_vis_surface_data.h5", "r") as f:
        ks = keys_sorted(f["surface-snow_depth"])
        out["time"] = np.array([f["surface-snow_depth"][k].attrs["Time"] for k in ks])
        for n in names:
            g = f["surface-" + n]
            out[n] = np.stack([g[k][:, 0] for k in ks])
    return out


def read_mesh(run):
    with h5py.File(run / "ats_vis_surface_mesh.h5", "r") as f:
        m = f["0/Mesh"]
        sn, se = m["Nodes"][:], m["MixedElements"][:, 0].reshape(-1, 4)[:, 1:]
    with h5py.File(run / "ats_vis_mesh.h5", "r") as f:
        m = f["0/Mesh"]
        nodes, el = m["Nodes"][:], m["MixedElements"][:, 0].reshape(-1, 7)[:, 1:]
    cen3 = nodes[el].mean(1)
    scen = sn[se].mean(1)
    col = cKDTree(scen[:, :2]).query(cen3[:, :2])[1]
    nlay = np.bincount(col)
    if len(set(nlay)) != 1:
        sys.exit("the cells are not in columns of equal height")
    idx = np.zeros((len(scen), nlay[0]), int)
    for c in range(len(scen)):
        cells = np.where(col == c)[0]
        idx[c] = cells[np.argsort(-cen3[cells, 2])]
    p = sn[se]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    return {"sn": sn, "se": se, "scen": scen, "cen3": cen3, "col": col, "idx": idx, "area": area}


def surface_edges(se):
    """edges in the order ATS numbers the faces of the surface mesh (first appearance, cell by cell, node order
    (a,b),(b,c),(c,a)); checked against the run: every non-zero checkpoint face flux is next to a ponded cell"""
    order, seen, cells = [], {}, {}
    for c, (a, b, d) in enumerate(se):
        for u, v in ((a, b), (b, d), (d, a)):
            k = (min(u, v), max(u, v))
            if k not in seen:
                seen[k] = len(order)
                order.append(k)
            cells.setdefault(k, []).append(c)
    return order, seen, cells


def read_exo_sets(exo, mesh, run):
    """SUF1 (cells) and the SUF1 boundary (edges of the surface mesh) from the Exodus mesh of the run"""
    d = netCDF4.Dataset(exo)
    X = np.stack([d["coordx"][:], d["coordy"][:], d["coordz"][:]], 1)
    fb = np.asarray(d["fbconn1"][:]) - 1
    cnt = np.asarray(d["fbepecnt1"][:])
    off = np.concatenate([[0], np.cumsum(cnt)])
    blocks = [b for b in range(1, 100) if "facconn%d" % b in d.variables]
    fac = np.vstack([np.asarray(d["facconn%d" % b][:]).reshape(-1, 5) - 1 for b in blocks])
    ecen = np.array([X[np.unique(np.concatenate([fb[off[f]:off[f + 1]] for f in fac[e]]))].mean(0) for e in range(len(fac))])
    exo2vis = cKDTree(mesh["cen3"]).query(ecen)[1]
    ids = [int(i) for i in d["ss_prop1"][:]]
    ss = {}
    for i, sid in enumerate(ids, 1):
        if "elem_ss%d" % i in d.variables:
            ss[sid] = (np.asarray(d["elem_ss%d" % i][:]) - 1, np.asarray(d["side_ss%d" % i][:]))
    tree = cKDTree(mesh["sn"])
    out = {"ids": sorted(ss)}
    e, s = ss[10001]
    out["suf_cells"] = np.unique(mesh["col"][exo2vis[e]])
    e, s = ss[10002]
    edges = set()
    for ee, side in zip(e, s):
        f = fac[ee][side - 1]
        nodes = fb[off[f]:off[f + 1]]
        if len(nodes) != 4:
            continue
        top = nodes[np.argsort(-X[nodes, 2])[:2]]
        a, b = tree.query(X[top])[1]
        edges.add((min(a, b), max(a, b)))
    out["suf_boundary_edges"] = sorted(edges)
    # the interior part of the boundary: faces between a SUF1 element and an element outside it (the rest of the SUF1
    # boundary is the outer boundary of the domain, where subsurface flow has no-flow conditions)
    f2e = {}
    for e_, fs in enumerate(fac):
        for f in fs:
            f2e.setdefault(f, []).append(e_)
    inside_exo = np.isin(mesh["col"][exo2vis], out["suf_cells"])
    rows = []
    e, s = ss[10002]
    for ee, side in zip(e, s):
        f = fac[ee][side - 1]
        els = f2e[f]
        if len(els) != 2 or inside_exo[els].sum() != 1:
            continue
        a_in = els[0] if inside_exo[els[0]] else els[1]
        a_out = els[1] if inside_exo[els[0]] else els[0]
        pts = X[fb[off[f]:off[f + 1]]]
        if len(pts) != 4:
            continue
        c = pts.mean(0)
        v1, v2 = pts[2] - pts[0], pts[3] - pts[1]                        # diagonals: area = |d1 x d2| / 2
        cross = np.cross(v1, v2)
        area_f = 0.5 * np.linalg.norm(cross)
        nrm = cross / np.linalg.norm(cross)
        centre_in = X[np.unique(np.concatenate([fb[off[g]:off[g + 1]] for g in fac[a_in]]))].mean(0)
        if np.dot(nrm, c - centre_in) < 0:
            nrm = -nrm
        rows.append((exo2vis[a_in], exo2vis[a_out], nrm[0], nrm[1], nrm[2], area_f, c[2]))
    out["interface"] = np.array(rows)
    return out


def checkpoints(run):
    rows = []
    for p in glob.glob(str(run / "checkpoint*.h5")):
        with h5py.File(p, "r") as f:
            if "surface-water_flux.face.0" not in f:
                continue
            rows.append({"t": float(f.attrs["time"]) / 86400.0, "q": f["surface-water_flux.face.0"][:, 0],
                         "pd": f["surface-ponded_depth@current.cell.0"][:, 0],
                         "rho": f["surface-molar_density_liquid.cell.0"][:, 0] if "surface-molar_density_liquid.cell.0" in f else None})
    return sorted(rows, key=lambda r: r["t"])


def interface_flow(run, iface):
    """net volumetric flow out of SUF1 through the interior faces of its boundary [m3 s-1] per day, and per face group by depth
    (face-normal Darcy flux taken as the mean of the cell-centred Darcy velocities of the two elements next to the face)"""
    cin, cout = iface[:, 0].astype(int), iface[:, 1].astype(int)
    nrm, area_f, zc = iface[:, 2:5], iface[:, 5], iface[:, 6]
    with h5py.File(run / "ats_vis_data.h5", "r") as f:
        ks = keys_sorted(f["darcy_velocity.x"])
        Q = np.zeros((len(ks), len(cin)))
        for i, k in enumerate(ks):
            u = [f[n][k][:, 0] for n in ("darcy_velocity.x", "darcy_velocity.y", "darcy_velocity.z")]
            for j in range(3):
                Q[i] += 0.5 * (u[j][cin] + u[j][cout]) * nrm[:, j]
    return Q * area_f[None, :]


def water_table_depth(run, mesh):
    """depth of the water table [m] per day and column: the pressure falls to atmospheric between a saturated cell and the
    first unsaturated one above it (interpolated); 0 when the top cell is saturated; nan where the column is dry to the bottom"""
    idx = mesh["idx"]
    with h5py.File(run / "ats_vis_data.h5", "r") as f:
        ks = keys_sorted(f["pressure"])
        depth = f["depth"][ks[0]][:, 0][idx]
        P = np.stack([f["pressure"][k][:, 0][idx] for k in ks])           # day, column, layer (top first)
    unsat = P <= PATM
    n = P.shape[2]
    last = np.where(unsat.any(2), n - 1 - np.argmax(unsat[:, :, ::-1], axis=2), -1)   # deepest unsaturated layer
    T, C = P.shape[:2]
    ti, ci = np.meshgrid(np.arange(T), np.arange(C), indexing="ij")
    wtd = np.zeros((T, C))
    below = last >= 0
    k = np.clip(last, 0, n - 2)
    p1, p2 = P[ti, ci, k], P[ti, ci, k + 1]
    d1, d2 = depth[ci, k], depth[ci, k + 1]
    frac = np.clip((PATM - p1) / np.where(p2 == p1, 1.0, p2 - p1), 0, 1)
    wtd[below] = (d1 + frac * (d2 - d1))[below]
    wtd[below & (last == n - 1)] = np.nan
    return wtd


# ---------------------------------------------------------------- helpers for the figures
def km(mesh):
    x0, y0 = mesh["sn"][:, 0].min(), mesh["sn"][:, 1].min()
    return (mesh["sn"][:, 0] - x0) / 1000.0, (mesh["sn"][:, 1] - y0) / 1000.0


def draw_map(ax, mesh, values, cmap, vmin=None, vmax=None, norm=None, outline=None):
    xk, yk = km(mesh)
    polys = [np.column_stack([xk[t], yk[t]]) for t in mesh["se"]]
    pc = PolyCollection(polys, array=np.asarray(values, float), cmap=cmap, edgecolors="face", linewidths=0.2)
    if norm is not None:
        pc.set_norm(norm)
    else:
        pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    if outline is not None:
        segs = [np.column_stack([xk[list(e)], yk[list(e)]]) for e in outline]
        ax.add_collection(LineCollection(segs, colors=INK, linewidths=1.3))
    ax.set_xlim(xk.min(), xk.max())
    ax.set_ylim(yk.min(), yk.max())
    ax.set_aspect("equal")
    ax.grid(False)
    ax.set_xlabel("east [km]")
    ax.set_ylabel("north [km]")
    return pc


def rolling(x, n):
    """centered running mean along axis 0, nan-safe at the ends (shorter window)"""
    k = np.ones(n)
    num = np.apply_along_axis(lambda v: np.convolve(np.nan_to_num(v), k, "same"), 0, x)
    den = np.apply_along_axis(lambda v: np.convolve(~np.isnan(v), k, "same"), 0, x)
    return num / np.maximum(den, 1)


def sample_cells(veg, elev, per_type=3):
    """per vegetation type: cells at the lower, middle and upper quartile of the elevation of that type"""
    out = {}
    for v in VEG_ID:
        cells = np.where(veg == v)[0]
        if not len(cells):
            continue
        order = cells[np.argsort(elev[cells])]
        picks = [order[int(round(q * (len(order) - 1)))] for q in (0.15, 0.5, 0.85)][:per_type]
        out[v] = list(dict.fromkeys(int(c) for c in picks))
    return out


def fig_save(fig, out, name):
    fig.savefig(out / "figures" / name, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return name


def series_by_type(ax_grid, dates, data, veg, samples, ylabel, smooth=15, title_fmt="{}", zero_line=False):
    """one panel per vegetation type: faint daily values and the running mean of three sample cells, and the type median"""
    for ax, v in zip(ax_grid.flat, [x for x in VEG_ID if x in samples]):
        col = VEG_COL[v]
        sm = rolling(data, smooth)
        med = np.nanmedian(sm[:, veg == v], axis=1)
        for j, c in enumerate(samples[v]):
            ax.plot(dates, data[:, c], color=col, lw=0.4, alpha=0.18)
            ax.plot(dates, sm[:, c], color=col, lw=1.1, ls=LINESTYLES[j % 3], alpha=0.95)
        ax.plot(dates, med, color=INK, lw=1.6, alpha=0.85)
        ax.set_title(f"{VEG_NAME[v]} ({(veg == v).sum()} cells)", loc="left", color=INK, fontsize=9.5)
        ax.set_ylabel(ylabel)
        if zero_line:
            ax.axhline(0, color=MUTED, lw=0.6)
        ax.xaxis.set_major_locator(mdates.YearLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    for ax in list(ax_grid.flat)[len([x for x in VEG_ID if x in samples]):]:
        ax.set_visible(False)


def aggregate_figure(dates, data, veg, ylabel, smooth, title):
    """one large axes with the five vegetation types (barren left out): the median over the cells of the type as a thick line,
    the interquartile range as a darker band and the full range (minimum to maximum) as a light band. data: day x cell."""
    types = [v for v in VEG_ID if v != 0]
    sm = rolling(data, smooth) if smooth > 1 else data
    fig, ax = plt.subplots(figsize=(13, 5.8))
    for v in types:
        d = sm[:, veg == v]
        lo, q1, med, q3, hi = (np.nanpercentile(d, q, axis=1) for q in (0, 25, 50, 75, 100))
        ax.fill_between(dates, lo, hi, color=VEG_COL[v], alpha=0.13, lw=0)
        ax.fill_between(dates, q1, q3, color=VEG_COL[v], alpha=0.35, lw=0)
        ax.plot(dates, med, color=VEG_COL[v], lw=2.8, label=f"{VEG_NAME[v]} ({(veg == v).sum()} cells)")
    ax.set_ylabel(ylabel, fontsize=11)
    ax.set_ylim(bottom=0)
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    ax.tick_params(labelsize=10)
    h, l = ax.get_legend_handles_labels()
    h += [Patch(fc=MUTED, alpha=0.35, label="interquartile range of the cells"), Patch(fc=MUTED, alpha=0.13, label="full range of the cells")]
    ax.legend(handles=h, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=9.5)
    ax.set_title(title, loc="left", fontsize=11.5)
    fig.tight_layout()
    return fig


def type_legend(fig, samples, smooth, extra=""):
    h = [Line2D([], [], color=MUTED, lw=1.1, ls=LINESTYLES[j], label=lab) for j, lab in
         enumerate(["lower-elevation cell", "mid-elevation cell", "upper-elevation cell"])]
    h.append(Line2D([], [], color=MUTED, lw=0.5, alpha=0.4, label="daily snapshot (faint)"))
    h.append(Line2D([], [], color=INK, lw=1.6, label=f"median of the type's cells ({smooth}-day mean)"))
    fig.legend(handles=h, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.02))


# ---------------------------------------------------------------- snow observations
def align_basin(mesh, cells, shp):
    """translation (dx, dy) that takes UTM 13N coordinates to the mesh coordinates: the discharge-basin polygon is moved
    until it covers the SUF1 cells best (intersection over union); returns dx, dy, iou"""
    import geopandas as gpd
    from shapely import affinity
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    sn, se = mesh["sn"], mesh["se"]
    sufpoly = unary_union([Polygon(sn[t][:, :2]).buffer(0) for t in se[cells]]).buffer(0)
    poly = gpd.read_file(shp).geometry.iloc[0]
    c0 = np.array(sufpoly.centroid.coords[0]) - np.array(poly.centroid.coords[0])

    def iou(tx, ty):
        q = affinity.translate(poly, tx, ty)
        return q.intersection(sufpoly).area / q.union(sufpoly).area
    best = (0, c0[0], c0[1])
    for step, half in ((25.0, 400.0), (5.0, 30.0)):
        cx, cy = best[1], best[2]
        for tx in np.arange(cx - half, cx + half + 1e-6, step):
            for ty in np.arange(cy - half, cy + half + 1e-6, step):
                v = iou(tx, ty)
                if v > best[0]:
                    best = (v, tx, ty)
    return best[1], best[2], best[0]


def read_dtp(obs):
    import pandas as pd
    d = pd.read_csv(obs / "snow_DTP" / "Snow_Depth_Snodgrass_WY2022_2023.csv", parse_dates=["time"]).set_index("time")
    d = d[d.index.notna()]
    loc = pd.read_csv(obs / "snow_DTP" / "Snow_DTPs_locations.csv")
    return d.clip(lower=0) / 100.0, loc                      # cm -> m


def read_snotel(obs):
    import pandas as pd
    s = pd.read_csv(obs / "SNOTEL_Butte_308" / "Snow_Density.csv")
    s.columns = [c.strip() for c in s.columns]
    s["Date"] = pd.to_datetime(s["Date"], format="%m/%d/%y")
    s = s.set_index("Date")
    return pd.DataFrame({"depth": s["Snow Depth (in)"] * 0.0254, "swe": s["SWE (in)"] * 0.0254, "density": s["Snow Density"]})


def meltout(dates_arr, depth, year, thresh=0.02):
    """first day after 1 March of that year on which the depth is at most thresh [m], as day of year (nan if the record
    does not reach it or has fewer than 60 days of data in March-August: the observed series stop soon after the melt-out)"""
    m = (dates_arr >= np.datetime64(f"{year}-03-01")) & (dates_arr <= np.datetime64(f"{year}-08-31"))
    d, v = dates_arr[m], depth[m]
    ok = ~np.isnan(v)
    if ok.sum() < 60:
        return np.nan
    hit = np.where(ok & (v <= thresh))[0]
    return float((d[hit[0]] - np.datetime64(f"{year}-01-01")).astype(float) + 1) if len(hit) else np.nan


# ---------------------------------------------------------------- the report
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent.parent / "docs" / "reports" / "snodgrass_aorc"))
    ap.add_argument("--start-date", default="2019-10-01", help="calendar date of the first snapshot (see the report notes)")
    ap.add_argument("--exo", default=None, help="Exodus mesh of the run (default: read from the input next to the run)")
    ap.add_argument("--name", default="Snodgrass watershed")
    ap.add_argument("--obs-repo", default="",
                    help="repository with observations/snow_DTP and observations/SNOTEL_Butte_308 (snow section skipped if not given or absent)")
    ap.add_argument("--basin", default=None, help="shapefile of the discharge basin in UTM 13N (default: next to the Exodus mesh)")
    args = ap.parse_args()
    run, out = Path(args.run).resolve(), Path(args.out)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    exo = Path(args.exo) if args.exo else None
    if exo is None:
        for cand in run.glob("../shared_files/*structure1*.exo"):
            exo = cand
    if exo is None or not Path(exo).is_file():
        sys.exit("pass --exo with the Exodus mesh of the run")

    print("reading surface data ...")
    names = ["vegetation_type", "transpiration", "evaporation_canopy", "evaporation_ground", "evaporation_litter",
             "evaporation_snow", "sublimation_snow", "snow_depth", "ponded_depth", "LAI", "elevation", "velocity.x", "velocity.y",
             "precipitation_rain", "precipitation_snow", "molar_density_liquid"]
    S = read_surface(run, names)
    t = S["time"]
    d0 = dt.datetime.fromisoformat(args.start_date)
    dates = np.array([d0 + dt.timedelta(days=float(x - t[0])) for x in t])
    ndays = len(t)
    veg = S["vegetation_type"][0].astype(int)
    mesh = read_mesh(run)
    ncell = len(veg)
    elev = S["elevation"][0]
    area = mesh["area"]
    print("mesh and sets ...")
    sets = read_exo_sets(exo, mesh, run)
    suf = np.zeros(ncell, bool)
    suf[sets["suf_cells"]] = True
    # outline of the maps: the edges of the surface mesh that belong to one cell only (the outer boundary of the domain)
    _, _, edge_cells = surface_edges(mesh["se"])
    outline = [e for e, c in edge_cells.items() if len(c) == 1]
    samples = sample_cells(veg, elev)
    metrics = {"start_date": args.start_date, "days": int(ndays), "cells": int(ncell), "area_km2": float(area.sum() / 1e6),
               "suf1_cells": int(suf.sum()), "suf1_area_km2": float(area[suf].sum() / 1e6),
               "elevation_m": [float(elev.min()), float(elev.max())], "sample_cells": {VEG_NAME[k]: v for k, v in samples.items()}}

    # derived quantities --------------------------------------------------------------------------
    T = -S["transpiration"] * 1000.0                                      # mm/h, instantaneous, upward
    cum = S["evaporation_canopy"]                                         # running total of this build, m
    CAN = np.zeros_like(cum)
    CAN[1:] = -np.diff(cum, axis=0) * 1000.0 / 24.0                       # mm/h: the day's mean rate
    # ground evaporation and the snow terms are volumes of the cell [m3 h-1] in this build: divided by the cell area and
    # converted to mm h-1 (see the notes); transpiration and canopy evaporation are depths per hour (m h-1)
    GND = S["evaporation_ground"] / area[None, :] * 1000.0                # mm/h, instantaneous, upward
    SNW = -(S["evaporation_snow"] + S["sublimation_snow"]) / area[None, :] * 1000.0   # mm/h, instantaneous, upward
    ET = T + CAN + GND + SNW
    snow = S["snow_depth"]
    ponded = S["ponded_depth"]
    years = np.array([d.year for d in dates])
    # water years start on 1 October
    wy = np.array([d.year + (1 if d.month >= 10 else 0) for d in dates])
    month = np.array([d.month for d in dates])
    jja = (month >= 6) & (month <= 8)
    xk, yk = km(mesh)

    # ---------------------------------------------------------------- 1 vegetation
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={"width_ratios": [1.15, 1]})
    cm = matplotlib.colors.ListedColormap([VEG_COL[v] for v in VEG_ID])
    codes = np.array([VEG_ID.index(v) for v in veg])
    draw_map(ax[0], mesh, codes, cm, vmin=-0.5, vmax=len(VEG_ID) - 0.5, outline=outline)
    ax[0].set_title("Vegetation type (EcoSIM PFT of the land cover)", loc="left", fontsize=9.5)
    ax[0].legend(handles=[Patch(fc=VEG_COL[v], label=f"{VEG_NAME[v]} (PFT {v})") for v in VEG_ID], loc="lower left", fontsize=7.5,
                 framealpha=0.9, frameon=True)
    data = [elev[veg == v] for v in VEG_ID]
    bp = ax[1].boxplot(data, vert=False, patch_artist=True, widths=0.6, medianprops={"color": INK}, flierprops={"markersize": 2})
    for patch, v in zip(bp["boxes"], VEG_ID):
        patch.set_facecolor(VEG_COL[v])
        patch.set_alpha(0.85)
        patch.set_edgecolor(MUTED)
    ax[1].set_yticks(range(1, len(VEG_ID) + 1))
    ax[1].set_yticklabels([f"{VEG_NAME[v]}\n{(veg == v).sum()} cells, {area[veg == v].sum() / 1e6:.2f} km²" for v in VEG_ID], fontsize=8)
    ax[1].invert_yaxis()
    ax[1].set_xlabel("surface elevation [m]")
    ax[1].set_title("Elevation of the cells of each type", loc="left", fontsize=9.5)
    fig.tight_layout()
    f_veg = fig_save(fig, out, "01_vegetation_map.png")

    fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.6))
    for v in VEG_ID:
        if v == 0:
            continue
        L = np.nanmean(S["LAI"][:, veg == v], axis=1)
        ax[0].plot(dates, L, color=VEG_COL[v], lw=1.3, label=VEG_NAME[v])
    ax[0].set_ylabel("mean prescribed LAI [m² m⁻²]")
    ax[0].set_title("Prescribed leaf area index (MODIS) by type", loc="left", fontsize=9.5)
    ax[0].xaxis.set_major_locator(mdates.YearLocator())
    ax[0].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax[0].legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    fr = [(area[veg == v].sum() / area.sum() * 100) for v in VEG_ID]
    ax[1].barh(range(len(VEG_ID)), fr, color=[VEG_COL[v] for v in VEG_ID], height=0.6)
    ax[1].set_yticks(range(len(VEG_ID)))
    ax[1].set_yticklabels([VEG_NAME[v] for v in VEG_ID])
    ax[1].invert_yaxis()
    for i, x in enumerate(fr):
        ax[1].text(x + 0.8, i, f"{x:.0f} %", va="center", fontsize=8, color=INK)
    ax[1].set_xlabel("share of the surface area [%]")
    ax[1].set_title("Area by type", loc="left", fontsize=9.5)
    ax[1].grid(axis="y", visible=False)
    fig.tight_layout()
    f_lai = fig_save(fig, out, "02_lai_and_area.png")

    # ---------------------------------------------------------------- 2 transpiration and ET
    def two_maps(arrs, titles, cmap, label, name, vmax=None, share=True):
        fig, ax = plt.subplots(1, len(arrs), figsize=(5.6 * len(arrs), 5.0))
        ax = np.atleast_1d(ax)
        hi = vmax or max(np.nanpercentile(a, 99) for a in arrs)
        for a_, ttl, axx in zip(arrs, titles, ax):
            pc = draw_map(axx, mesh, a_, cmap, vmin=0, vmax=hi, outline=outline)
            axx.set_title(ttl, loc="left", fontsize=9.5)
            cb = fig.colorbar(pc, ax=axx, shrink=0.8, pad=0.02)
            cb.set_label(label)
        fig.tight_layout()
        return fig_save(fig, out, name)

    f_tmap = two_maps([np.nanmean(T, axis=0), np.nanmean(T[jja], axis=0)],
                      ["Transpiration, mean of all daily snapshots", "Transpiration, June-August snapshots"], "Greens",
                      "[mm h⁻¹]", "03_transpiration_maps.png")
    f_etmap = two_maps([np.nanmean(ET, axis=0), np.nanmean(ET[jja], axis=0)],
                       ["Total evapotranspiration index, all snapshots", "Total evapotranspiration index, June-August"], "YlGnBu",
                       "[mm h⁻¹]", "04_et_maps.png")
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.2), sharex=True)
    series_by_type(ax, dates, T, veg, samples, "transpiration [mm h⁻¹]")
    type_legend(fig, samples, 15)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    f_tts = fig_save(fig, out, "05_transpiration_timeseries.png")
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.2), sharex=True)
    series_by_type(ax, dates, ET, veg, samples, "total ET index [mm h⁻¹]")
    type_legend(fig, samples, 15)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    f_ets = fig_save(fig, out, "06_et_timeseries.png")
    f_tagg = fig_save(aggregate_figure(dates, T, veg, "transpiration [mm h⁻¹]", 15,
                                       "Transpiration by vegetation type: median, interquartile range and range of the cells (15-day running mean of the daily snapshots)"),
                      out, "05b_transpiration_by_type.png")
    f_eagg = fig_save(aggregate_figure(dates, ET, veg, "total ET index [mm h⁻¹]", 15,
                                       "Total evapotranspiration index by vegetation type: median, interquartile range and range of the cells (15-day running mean)"),
                      out, "06b_et_by_type.png")
    # components by type
    comp = {"transpiration": T, "canopy evaporation (daily mean)": CAN, "ground evaporation": GND, "snow evaporation + sublimation": SNW}
    ccol = ["#008a17", "#257de0", "#f47230", "#6a4ce2"]
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.8), sharey=False)
    bottoms = np.zeros(len(VEG_ID))
    for (nm, arr), cc in zip(comp.items(), ccol):
        vals = np.array([np.nanmean(arr[:, veg == v]) for v in VEG_ID])
        ax[0].bar(range(len(VEG_ID)), vals, bottom=bottoms, color=cc, label=nm, width=0.6, edgecolor="white", linewidth=1)
        bottoms += vals
    ax[0].set_xticks(range(len(VEG_ID)))
    ax[0].set_xticklabels([VEG_NAME[v].replace("/", "/\n").replace(" ", "\n", 1) for v in VEG_ID], fontsize=8)
    ax[0].set_ylabel("mean over all snapshots [mm h⁻¹]")
    ax[0].set_title("Components of the ET index by type", loc="left", fontsize=9.5)
    ax[0].legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    ax[0].grid(axis="x", visible=False)
    for v in VEG_ID:
        if v == 0:
            continue
        m = np.array([np.nanmean(T[month == mm][:, veg == v]) for mm in range(1, 13)])
        ax[1].plot(range(1, 13), m, color=VEG_COL[v], lw=1.5, marker="o", ms=3.5, label=VEG_NAME[v])
    ax[1].set_xticks(range(1, 13))
    ax[1].set_xlabel("month")
    ax[1].set_ylabel("transpiration [mm h⁻¹]")
    ax[1].set_title("Seasonal cycle of transpiration (mean of the snapshots of each month)", loc="left", fontsize=9.5)
    ax[1].legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=7.5)
    fig.tight_layout()
    f_comp = fig_save(fig, out, "07_et_components.png")

    # ---------------------------------------------------------------- 3 snow
    wys = sorted(set(wy))
    wys = [w for w in wys if (wy == w).sum() > 300]
    peak = [np.nanmax(snow[wy == w], axis=0) for w in wys]
    fig, ax = plt.subplots(1, len(wys), figsize=(4.3 * len(wys), 4.8))
    ax = np.atleast_1d(ax)
    hi = max(np.percentile(p, 99.5) for p in peak)
    for a_, p, w in zip(ax, peak, wys):
        pc = draw_map(a_, mesh, p, "Blues", vmin=0, vmax=hi, outline=outline)
        a_.set_title(f"Peak snow depth, water year {w}", loc="left", fontsize=9)
        a_.set_xlabel("east [km]")
    ax[0].set_ylabel("north [km]")
    fig.colorbar(pc, ax=ax.tolist(), shrink=0.8, pad=0.01).set_label("snow depth [m]")
    f_snowpeak = fig_save(fig, out, "08_snow_peak_maps.png")
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.8))
    pc = draw_map(ax[0], mesh, np.nanmean(snow, axis=0), "Blues", vmin=0, vmax=np.percentile(np.nanmean(snow, axis=0), 99.5),
                  outline=outline)
    ax[0].set_title("Mean snow depth, all snapshots", loc="left", fontsize=9.5)
    fig.colorbar(pc, ax=ax[0], shrink=0.8, pad=0.02).set_label("[m]")
    cover = (snow > 0.05).mean(axis=0) * 100
    pc = draw_map(ax[1], mesh, cover, "PuBu", vmin=0, vmax=100, outline=outline)
    ax[1].set_title("Share of days with more than 5 cm of snow", loc="left", fontsize=9.5)
    fig.colorbar(pc, ax=ax[1], shrink=0.8, pad=0.02).set_label("[% of days]")
    fig.tight_layout()
    f_snowmean = fig_save(fig, out, "09_snow_mean_cover_maps.png")
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.2), sharex=True)
    series_by_type(ax, dates, snow, veg, samples, "snow depth [m]", smooth=1)
    type_legend(fig, samples, 1)
    for a_ in ax.flat:
        a_.set_ylim(bottom=0)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    f_snowts = fig_save(fig, out, "10_snow_timeseries.png")

    f_sagg = fig_save(aggregate_figure(dates, snow, veg, "snow depth [m]", 1,
                                       "Snow depth by vegetation type: median, interquartile range and range of the cells (daily snapshots)"),
                      out, "10b_snow_by_type.png")

    # ---------------------------------------------------------------- 4 flow
    print("water table ...")
    wtd = water_table_depth(run, mesh)
    wtd_mean = np.nanmean(wtd, axis=0)
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 5.0))
    hi = np.nanpercentile(wtd, 98)
    for a_, arr, ttl in ((ax[0], wtd_mean, "Mean water table depth"),
                         (ax[1], np.nanmean(wtd[(month >= 3) & (month <= 5)], axis=0), "Spring (March-May) mean"),
                         (ax[2], np.nanmean(wtd[(month >= 9) & (month <= 10)], axis=0), "Early autumn (September-October) mean")):
        pc = draw_map(a_, mesh, arr, "Blues_r", vmin=0, vmax=hi, outline=outline)
        a_.set_title(ttl, loc="left", fontsize=9.5)
        fig.colorbar(pc, ax=a_, shrink=0.8, pad=0.02).set_label("depth below the surface [m]")
    fig.tight_layout()
    f_wtdmap = fig_save(fig, out, "11_water_table_maps.png")
    fig, ax = plt.subplots(2, 3, figsize=(12, 6.2), sharex=True)
    series_by_type(ax, dates, wtd, veg, samples, "water table depth [m]", smooth=1)
    for a_ in ax.flat:
        a_.invert_yaxis()
    type_legend(fig, samples, 1)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    f_wtdts = fig_save(fig, out, "12_water_table_timeseries.png")

    print("subsurface flow across the SUF1 boundary ...")
    QF = interface_flow(run, sets["interface"])
    zc = sets["interface"][:, 6]
    depth_face = np.array([elev[int(mesh["col"][int(c)])] for c in sets["interface"][:, 0]]) - zc
    shallow, middle, deep = depth_face < 2.0, (depth_face >= 2.0) & (depth_face < 20.0), depth_face >= 20.0
    Qs = QF.sum(1)
    p_in = float(np.mean(S["precipitation_rain"][:, suf] + S["precipitation_snow"][:, suf]) * area[suf].sum())   # m3 s-1 of precipitation on SUF1
    fig, ax = plt.subplots(2, 1, figsize=(11.5, 6.4), sharex=True)
    ax[0].plot(dates, Qs * 1000, color=INK, lw=1.1, label="total")
    for msk, nm, cc in ((shallow, "faces above 2 m depth", "#008a17"), (middle, "2-20 m", "#257de0"), (deep, "below 20 m", "#6a4ce2")):
        ax[0].plot(dates, QF[:, msk].sum(1) * 1000, color=cc, lw=0.9, label=nm)
    ax[0].axhline(0, color=MUTED, lw=0.6)
    ax[0].set_ylabel("net flow out of SUF1 [L s⁻¹]")
    ax[0].set_title(f"Subsurface flow through the interior faces of the SUF1 boundary ({len(zc)} faces; positive = out of SUF1)", loc="left", fontsize=9.5)
    ax[0].legend(ncol=4)
    sm = rolling(Qs[:, None] * 1000, 30)[:, 0]
    ax[1].plot(dates, sm, color="#257de0", lw=1.4)
    ax[1].axhline(p_in * 1000, color="#f47230", lw=1.2, ls="--")
    ax[1].text(dates[5], p_in * 1000 * 1.03, f"mean precipitation on SUF1: {p_in * 1000:.1f} L s⁻¹", color=INK, fontsize=8)
    ax[1].set_ylabel("30-day mean [L s⁻¹]")
    ax[1].set_title("The same flow, 30-day mean, against the mean precipitation falling on SUF1", loc="left", fontsize=9.5)
    ax[1].xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
    ax[1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.autofmt_xdate()
    fig.tight_layout()
    f_sub = fig_save(fig, out, "15_suf1_subsurface_outflow.png")

    # surface water leaving SUF1 from the checkpoints
    print("SUF1 outlet ...")
    order, seen, ecells = surface_edges(mesh["se"])
    bedge = [seen[e] for e in sets["suf_boundary_edges"] if e in seen]
    cps = checkpoints(run)
    head_z = elev
    rows, probs = [], 0
    for r in cps:
        out_flux, nz = 0.0, 0
        for e in sets["suf_boundary_edges"]:
            f = seen.get(e)
            if f is None:
                continue
            q = abs(r["q"][f])
            cells = ecells[e]
            inside = [c for c in cells if suf[c]]
            outside = [c for c in cells if not suf[c]]
            if q <= 1e-12:
                continue
            nz += 1
            if len(cells) == 1:
                out_flux += q if inside else 0.0
            elif inside and outside:
                hin = head_z[inside[0]] + r["pd"][inside[0]]
                hout = head_z[outside[0]] + r["pd"][outside[0]]
                out_flux += q if hin >= hout else -q
            else:
                probs += 1
        rho = float(np.mean(S["molar_density_liquid"]))                    # mol m-3
        rows.append((r["t"], out_flux, nz, rho))
    cp_t = np.array([x[0] for x in rows])
    cp_q = np.array([x[1] for x in rows])
    cp_n = np.array([x[2] for x in rows])
    cp_rho = np.array([x[3] for x in rows])
    cp_dates = np.array([d0 + dt.timedelta(days=float(x - t[0])) for x in cp_t])
    # all boundary faces of the domain
    dom_edges = [e for e, c in ecells.items() if len(c) == 1]
    dom_q = np.array([sum(abs(r["q"][seen[e]]) for e in dom_edges) for r in cps])
    # runoff activity from the daily output
    speed = np.hypot(S["velocity.x"], S["velocity.y"])
    active = (speed[:, suf] > 0).mean(axis=1) * 100
    pond_suf = ponded[:, suf].mean(axis=1) * 1000

    fig, ax = plt.subplots(3, 1, figsize=(11.5, 8.6), sharex=True)
    lps = cp_q / cp_rho * 1000.0
    ax[0].plot(cp_dates, lps, color="#257de0", lw=1.2, marker="o", ms=3.5)
    ax[0].fill_between(cp_dates, 0, np.maximum(lps, 0), color="#257de0", alpha=0.15)
    ax[0].set_ylabel("net surface flow out of\nSUF1 [L s⁻¹]")
    ax[0].axhline(0, color=MUTED, lw=0.6)
    ax[0].set_title("Surface water leaving SUF1 (sum over the faces of the SUF1 boundary, checkpoints every 30 days; positive = out of SUF1)",
                    loc="left", fontsize=9.5)
    ax[1].plot(dates, active, color="#6a4ce2", lw=0.9)
    ax[1].set_ylabel("share of SUF1 cells with\noverland flow [%]")
    ax[1].set_title("Overland flow inside SUF1 (daily snapshots: cells with a non-zero surface velocity)", loc="left", fontsize=9.5)
    ax[2].plot(dates, pond_suf, color="#008a17", lw=0.9)
    ax[2].set_ylabel("mean ponded depth\nin SUF1 [mm]")
    ax[2].set_title("Ponded water inside SUF1 (daily snapshots)", loc="left", fontsize=9.5)
    ax[2].xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
    ax[2].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.autofmt_xdate()
    fig.tight_layout()
    f_suf = fig_save(fig, out, "13_suf1_outlet.png")

    # domain-wide water table and snow summary
    suf_wtd = np.nanmean(wtd[:, suf], axis=1)
    all_wtd = np.nanmean(wtd, axis=1)
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.8))
    ax[0].plot(dates, all_wtd, color=INK, lw=1.1, label="whole domain")
    ax[0].plot(dates, suf_wtd, color="#257de0", lw=1.1, label="SUF1")
    ax[0].invert_yaxis()
    ax[0].set_ylabel("mean water table depth [m]")
    ax[0].legend()
    ax[0].set_title("Mean water table depth", loc="left", fontsize=9.5)
    ax[0].xaxis.set_major_locator(mdates.YearLocator())
    ax[0].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    bins = np.linspace(0, np.nanpercentile(wtd, 99), 40)
    for v in VEG_ID:
        ax[1].hist(wtd_mean[veg == v], bins=bins, histtype="step", color=VEG_COL[v], lw=1.4, label=VEG_NAME[v])
    ax[1].set_xlabel("time-mean water table depth [m]")
    ax[1].set_ylabel("cells")
    ax[1].legend(fontsize=7.5)
    ax[1].set_title("Distribution of the time-mean depth by vegetation type", loc="left", fontsize=9.5)
    fig.tight_layout()
    f_wtdsum = fig_save(fig, out, "14_water_table_summary.png")

    # ---------------------------------------------------------------- 5 snow observations
    obs = Path(args.obs_repo)
    snowobs = None
    if args.obs_repo and (obs / "observations" / "snow_DTP").is_dir():
        import pandas as pd
        print("snow observations ...")
        obsdir = obs / "observations"
        dtp, loc = read_dtp(obsdir)
        sno = read_snotel(obsdir)
        shp = Path(args.basin) if args.basin else Path(exo).parent / "discharge_basin_clip_fill.shp"
        dx, dy, iou_ = align_basin(mesh, sets["suf_cells"], shp)
        tree = cKDTree(mesh["scen"][:, :2])
        dist, cell_of = tree.query(np.column_stack([loc["Easting [m]"] + dx, loc["Northing [m]"] + dy]))
        d64 = np.array(dates, dtype="datetime64[D]")
        sites = []
        for k, r in loc.iterrows():
            nm = r["New_ID"]
            if nm not in dtp.columns:
                continue
            c = int(cell_of[k])
            o = dtp[nm].reindex(pd.DatetimeIndex(d64)).values
            mod = snow[:, c]
            both = ~np.isnan(o)
            use = bool(dist[k] <= 150.0 and both.sum() > 100)
            site = {"id": nm, "veg_obs": r["vegetation"], "veg_model": VEG_NAME[int(veg[c])], "veg_id": int(veg[c]), "cell": c, "dist": float(dist[k]),
                    "elev_obs": float(r["elevation"]), "elev_cell": float(elev[c]), "obs": o, "mod": mod, "use": use, "n": int(both.sum())}
            if both.sum() > 0:
                site["rmse"] = float(np.sqrt(np.nanmean((mod[both] - o[both]) ** 2)))
                site["bias"] = float(np.nanmean(mod[both] - o[both]))
            for yr, col in ((2022, "melt_out_2022"), (2023, "melt_out_2023")):
                f_ = r[col]
                site[f"melt_file_{yr}"] = (pd.to_datetime(f_, format="%m/%d/%y") - pd.Timestamp(f"{yr}-01-01")).days + 1 if isinstance(f_, str) else np.nan
                site[f"melt_obs_{yr}"] = meltout(d64, o, yr)
                site[f"melt_mod_{yr}"] = meltout(d64, mod, yr)
            for wy_ in (2021, 2022, 2023):
                w = (d64 >= np.datetime64(f"{wy_ - 1}-11-01")) & (d64 <= np.datetime64(f"{wy_}-06-30"))
                ok = ~np.isnan(o[w])
                site[f"peak_obs_{wy_}"] = float(np.nanmax(o[w])) if ok.sum() > 0.8 * w.sum() else np.nan
                site[f"peak_mod_{wy_}"] = float(np.nanmax(mod[w]))
            sites.append(site)
        used = [x for x in sites if x["use"]]

        # map of the sites
        fig, ax = plt.subplots(figsize=(7.2, 7.4))
        pc = draw_map(ax, mesh, elev, "Greys", vmin=elev.min() - 400, vmax=elev.max() + 50, outline=outline)
        ax.set_title("Snow depth sites on the mesh (grey: elevation); line to the cell used", loc="left", fontsize=9.5)
        for x_ in sites:
            c = x_["cell"]
            px, py = (np.array([loc.loc[loc.New_ID == x_["id"], "Easting [m]"].iloc[0] + dx, loc.loc[loc.New_ID == x_["id"], "Northing [m]"].iloc[0] + dy]) -
                      np.array([mesh["sn"][:, 0].min(), mesh["sn"][:, 1].min()])) / 1000.0
            cx_, cy_ = (mesh["scen"][c, :2] - np.array([mesh["sn"][:, 0].min(), mesh["sn"][:, 1].min()])) / 1000.0
            col_ = "#191919" if x_["use"] else "#b0b0b0"
            ax.plot([px, cx_], [py, cy_], color=col_, lw=0.8)
            ax.scatter([px], [py], s=34, color=VEG_COL[{"Evergreen Forest": 19, "Deciduous Forest": 22, "Shrub/Scrub": 68, "Grassland/Herbaceous": 77}.get(x_["veg_obs"], 0)],
                       edgecolor=col_, zorder=5)
            ax.annotate(x_["id"].replace("Conifer", "Con").replace("weather", "wx"), (px, py), xytext=(3, 3), textcoords="offset points", fontsize=6, color=col_)
        ax.legend(handles=[Line2D([], [], marker="o", ls="", color=VEG_COL[v], label=VEG_NAME[v]) for v in (19, 22, 68, 77)] +
                  [Line2D([], [], color="#b0b0b0", label="not used (over 150 m from a cell)")], loc="lower left", fontsize=7, frameon=True, framealpha=0.9)
        fig.tight_layout()
        f_osites = fig_save(fig, out, "16_snow_sites_map.png")

        # time series, site by site
        n_ = len(used)
        ncol_ = 4
        nrow_ = int(np.ceil(n_ / ncol_))
        fig, ax = plt.subplots(nrow_, ncol_, figsize=(14, 2.5 * nrow_ + 0.6), sharex=True, sharey=True)
        for a_, x_ in zip(ax.flat, used):
            a_.plot(dates, x_["mod"], color=VEG_COL[x_["veg_id"]], lw=1.3, label="model")
            a_.plot(dates, x_["obs"], color=INK, lw=1.0, label="observed")
            a_.set_title(f"{x_['id']}\nsite: {x_['veg_obs']}; cell: {x_['veg_model']}", loc="left", fontsize=7.5)
            a_.text(0.02, 0.95, f"RMSE {x_['rmse']:.2f} m, bias {x_['bias']:+.2f} m", transform=a_.transAxes, ha="left", va="top", fontsize=7, color=MUTED)
            a_.set_xlim(dates[0] + dt.timedelta(days=330), dates[0] + dt.timedelta(days=1360))
            a_.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
            a_.xaxis.set_major_formatter(mdates.DateFormatter("%b\n%Y"))
        for a_ in list(ax.flat)[n_:]:
            a_.set_visible(False)
        for a_ in ax[:, 0]:
            a_.set_ylabel("snow depth [m]")
        fig.legend(handles=[Line2D([], [], color=INK, lw=1.0, label="observed (snow_DTP)"), Line2D([], [], color=MUTED, lw=1.3, label="model, nearest cell (coloured by its vegetation type)")],
                   loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.01))
        fig.tight_layout(rect=(0, 0.03, 1, 1))
        f_ots = fig_save(fig, out, "17_snow_sites_timeseries.png")

        # scatter, peaks, melt-out
        fig, ax = plt.subplots(1, 3, figsize=(15, 4.8))
        xs, ys, cs = [], [], []
        for x_ in used:
            b = ~np.isnan(x_["obs"]) & ((x_["obs"] > 0) | (x_["mod"] > 0))
            xs.append(x_["obs"][b]); ys.append(x_["mod"][b]); cs += [VEG_COL[x_["veg_id"]]] * int(b.sum())
        xs, ys = np.concatenate(xs), np.concatenate(ys)
        ax[0].scatter(xs, ys, s=4, c=cs, alpha=0.35, lw=0)
        m_ = max(xs.max(), ys.max()) * 1.03
        ax[0].plot([0, m_], [0, m_], color=INK, lw=0.8)
        ax[0].set_xlim(0, m_)
        ax[0].set_ylim(0, m_)
        ax[0].set_xlabel("observed snow depth [m]")
        ax[0].set_ylabel("model snow depth [m]")
        ax[0].set_title(f"Daily depth, all sites (days with snow in either): RMSE {np.sqrt(np.mean((ys - xs) ** 2)):.2f} m, bias {np.mean(ys - xs):+.2f} m", loc="left", fontsize=9)
        pk = [(x_[f"peak_obs_{w}"], x_[f"peak_mod_{w}"], x_["veg_id"], w) for x_ in used for w in (2021, 2022, 2023) if not np.isnan(x_[f"peak_obs_{w}"])]
        mk = {2021: "o", 2022: "s", 2023: "^"}
        for w in (2021, 2022, 2023):
            q = [t_ for t_ in pk if t_[3] == w]
            ax[1].scatter([t_[0] for t_ in q], [t_[1] for t_ in q], c=[VEG_COL[t_[2]] for t_ in q], marker=mk[w], s=36, edgecolor=INK, lw=0.5, label=f"water year {w}")
        mm = max([t_[0] for t_ in pk] + [t_[1] for t_ in pk]) * 1.05
        ax[1].plot([0, mm], [0, mm], color=INK, lw=0.8)
        ax[1].set_xlim(0, mm)
        ax[1].set_ylim(0, mm)
        ax[1].set_xlabel("observed peak depth [m]")
        ax[1].set_ylabel("model peak depth [m]")
        ax[1].set_title("Peak depth per site and water year", loc="left", fontsize=9)
        ax[1].legend(fontsize=7.5)
        mt = [(x_[f"melt_file_{y}"], x_[f"melt_mod_{y}"], x_["veg_id"], y) for x_ in used for y in (2022, 2023)
              if not np.isnan(x_[f"melt_file_{y}"]) and not np.isnan(x_[f"melt_mod_{y}"])]
        for y in (2022, 2023):
            q = [t_ for t_ in mt if t_[3] == y]
            ax[2].scatter([t_[0] for t_ in q], [t_[1] for t_ in q], c=[VEG_COL[t_[2]] for t_ in q], marker=mk[y], s=36, edgecolor=INK, lw=0.5, label=str(y))
        lo_, hi_ = min([t_[0] for t_ in mt] + [t_[1] for t_ in mt]) - 5, max([t_[0] for t_ in mt] + [t_[1] for t_ in mt]) + 5
        ax[2].plot([lo_, hi_], [lo_, hi_], color=INK, lw=0.8)
        ax[2].fill_between([lo_, hi_], [lo_ - 7, hi_ - 7], [lo_ + 7, hi_ + 7], color=MUTED, alpha=0.12, lw=0)
        ax[2].set_xlim(lo_, hi_)
        ax[2].set_ylim(lo_, hi_)
        ax[2].set_xlabel("observed melt-out [day of year]")
        ax[2].set_ylabel("model melt-out [day of year]")
        dm_ = np.array([t_[1] - t_[0] for t_ in mt])
        ax[2].set_title(f"Melt-out (first day under 2 cm after 1 March): model minus observed {dm_.mean():+.1f} d on average (band: ±7 d)", loc="left", fontsize=8.5)
        ax[2].legend(fontsize=7.5)
        fig.tight_layout()
        f_ostat = fig_save(fig, out, "18_snow_sites_statistics.png")

        # snow_DTP grouped by vegetation type against the model's vegetation types
        vmap = {"Evergreen Forest": 19, "Deciduous Forest": 22, "Shrub/Scrub": 68, "Grassland/Herbaceous": 77}
        tstat = {}
        otype = {}
        for v in (19, 22, 68, 77):
            grp = [x_ for x_ in sites if vmap.get(x_["veg_obs"]) == v]
            if not grp:
                continue
            arr = np.stack([x_["obs"] for x_ in grp])                              # site x day
            with np.errstate(all="ignore"):
                otype[v] = {"n": len(grp), "sites": [x_["id"] for x_ in grp], "arr": arr, "med": np.nanmedian(arr, axis=0),
                            "lo": np.nanmin(arr, axis=0), "hi": np.nanmax(arr, axis=0)}
            mmed = np.nanmedian(snow[:, veg == v], axis=1)
            ok = ~np.isnan(otype[v]["med"])
            row = {"n_sites": len(grp), "n_cells": int((veg == v).sum()), "days": int(ok.sum()),
                   "rmse_m": float(np.sqrt(np.mean((mmed[ok] - otype[v]["med"][ok]) ** 2))), "bias_m": float(np.mean(mmed[ok] - otype[v]["med"][ok]))}
            for w in (2021, 2022, 2023):
                wm = (d64 >= np.datetime64(f"{w - 1}-11-01")) & (d64 <= np.datetime64(f"{w}-06-30"))
                col_ok = (~np.isnan(arr[:, wm])).mean(axis=1) > 0.8
                row[f"obs_peak_{w}"] = float(np.median(np.nanmax(arr[col_ok][:, wm], axis=1))) if col_ok.any() else np.nan
                row[f"model_peak_{w}"] = float(np.nanmax(mmed[wm]))
            tstat[v] = row
        fig, ax = plt.subplots(2, 2, figsize=(13, 8.4), sharex=True, sharey=True)
        for a_, v in zip(ax.flat, (19, 68, 22, 77)):
            if v not in otype:
                a_.set_visible(False)
                continue
            mc = snow[:, veg == v]
            q1, q3, md = (np.nanpercentile(mc, q, axis=1) for q in (25, 75, 50))
            a_.fill_between(dates, q1, q3, color=VEG_COL[v], alpha=0.30, lw=0)
            for r_ in otype[v]["arr"]:
                a_.plot(dates, r_, color=INK, lw=0.5, alpha=0.30)
            a_.plot(dates, otype[v]["med"], color=INK, lw=2.0, label="observed, median of the sites")
            a_.plot(dates, md, color=VEG_COL[v], lw=2.2, label="model, median of the cells")
            a_.set_title(f"{VEG_NAME[v]}: {otype[v]['n']} site{'s' if otype[v]['n'] > 1 else ''}, {(veg == v).sum()} model cells", loc="left", fontsize=10)
            a_.set_xlim(dates[0] + dt.timedelta(days=330), dates[0] + dt.timedelta(days=1360))
            a_.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 7)))
            a_.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
            a_.set_ylim(bottom=0)
            a_.legend(fontsize=8, loc="upper left")
        for a_ in ax[:, 0]:
            a_.set_ylabel("snow depth [m]")
        fig.suptitle("Snow depth by vegetation type: snow_DTP sites (thin lines: each site) against the model (band: interquartile range of the cells)", x=0.01, ha="left", fontsize=10.5)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        f_otype = fig_save(fig, out, "20_snow_dtp_by_type_panels.png")
        fig, ax = plt.subplots(figsize=(13, 5.8))
        for v in (19, 22, 68, 77):
            if v not in otype:
                continue
            ax.plot(dates, np.nanmedian(snow[:, veg == v], axis=1), color=VEG_COL[v], lw=2.6, label=f"model: {VEG_NAME[v]}")
        for v in (19, 22, 68, 77):
            if v not in otype:
                continue
            ax.plot(dates, otype[v]["med"], color=VEG_COL[v], lw=2.0, ls=(0, (4, 2)), label=f"snow_DTP: {VEG_NAME[v]} ({otype[v]['n']} site{'s' if otype[v]['n'] > 1 else ''})")
        ax.set_xlim(dates[0] + dt.timedelta(days=330), dates[0] + dt.timedelta(days=1360))
        ax.set_ylim(bottom=0)
        ax.set_ylabel("snow depth [m]", fontsize=11)
        ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
        ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.1), fontsize=9)
        ax.set_title("Snow depth by vegetation type: median of the model cells (solid) and of the snow_DTP sites (dashed)", loc="left", fontsize=11.5)
        fig.tight_layout()
        f_otype2 = fig_save(fig, out, "21_snow_dtp_by_type.png")

        # SNOTEL
        s0, s1 = np.datetime64(sno.index[0].date()), np.datetime64(sno.index[-1].date())
        win = (d64 >= s0) & (d64 <= s1)
        bands = [("below 3050 m", elev < 3050, "#6a4ce2"), ("3050-3200 m", (elev >= 3050) & (elev < 3200), "#f47230"), ("above 3200 m", elev >= 3200, "#008a17")]
        sn_d = sno["depth"].reindex(pd.DatetimeIndex(d64[win])).values
        fig, ax = plt.subplots(3, 1, figsize=(12, 9), sharex=True, gridspec_kw={"height_ratios": [2.2, 1, 1]})
        q1, q3 = np.nanpercentile(snow[win], 25, axis=1), np.nanpercentile(snow[win], 75, axis=1)
        ax[0].fill_between(dates[win], q1, q3, color=MUTED, alpha=0.2, lw=0, label="model, all cells: interquartile range")
        for nm, msk, cc in bands:
            ax[0].plot(dates[win], np.nanmedian(snow[win][:, msk], axis=1), color=cc, lw=1.5, label=f"model median, cells {nm} ({msk.sum()})")
        ax[0].plot(dates[win], sn_d, color=INK, lw=2.0, label="SNOTEL Butte (observed)")
        ax[0].set_ylabel("snow depth [m]")
        ax[0].set_title("Snow depth: SNOTEL record against the model (the station is not on the mesh; the model is shown by elevation band)", loc="left", fontsize=9.5)
        ax[0].legend(ncol=2, fontsize=8)
        ax[1].plot(sno.index, sno["swe"] * 1000, color="#257de0", lw=1.4)
        ax[1].set_ylabel("SNOTEL SWE [mm]")
        ax[1].set_title("SNOTEL snow water equivalent (the model run does not write SWE)", loc="left", fontsize=9)
        dens = sno["density"].where(sno["depth"] > 0.05)
        ax[2].plot(sno.index, dens, color="#f47230", lw=1.2)
        ax[2].set_ylabel("SNOTEL density\n[SWE / depth]")
        ax[2].set_title("SNOTEL bulk snow density (days with more than 5 cm)", loc="left", fontsize=9)
        ax[2].xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
        ax[2].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
        fig.autofmt_xdate()
        fig.tight_layout()
        f_osno = fig_save(fig, out, "19_snotel_comparison.png")
        sno_stats = {}
        for nm, msk, cc in bands:
            mdl = np.nanmedian(snow[win][:, msk], axis=1)
            ok = ~np.isnan(sn_d)
            sno_stats[nm] = {"rmse_m": float(np.sqrt(np.mean((mdl[ok] - sn_d[ok]) ** 2))), "bias_m": float(np.mean(mdl[ok] - sn_d[ok])),
                             "peak_model_by_wy": {int(w): float(np.nanmax(mdl[(wy[win] == w)])) for w in (2022, 2023)}}
        sno_stats["peak_obs_by_wy"] = {int(w): float(np.nanmax(sn_d[wy[win] == w])) for w in (2022, 2023)}
        snowobs = {"align_dx": float(dx), "align_dy": float(dy), "align_iou": float(iou_), "sites_total": len(sites), "sites_used": len(used),
                   "elev_diff_median_m": float(np.median([abs(x_["elev_obs"] - x_["elev_cell"]) for x_ in used])),
                   "rmse_all_m": float(np.sqrt(np.mean((ys - xs) ** 2))), "bias_all_m": float(np.mean(ys - xs)),
                   "melt_diff_mean_d": float(dm_.mean()), "melt_diff_sd_d": float(dm_.std()), "melt_pairs": int(len(dm_)),
                   "melt_obs_series_vs_file_d": float(np.nanmean([x_[f"melt_obs_{y}"] - x_[f"melt_file_{y}"] for x_ in used for y in (2022, 2023)])),
                   "peak_ratio_mean": float(np.mean([t_[1] / t_[0] for t_ in pk if t_[0] > 0])), "peak_pairs": len(pk),
                   "snotel": sno_stats, "by_type": {VEG_NAME[k]: v for k, v in tstat.items()}, "sites": [{k: v for k, v in x_.items() if k not in ("obs", "mod")} for x_ in sites]}

    # ---------------------------------------------------------------- numbers for the tables
    rowsT = []
    for v in VEG_ID:
        m = veg == v
        rowsT.append({
            "type": VEG_NAME[v], "pft": v, "cells": int(m.sum()), "area_km2": float(area[m].sum() / 1e6),
            "elev_mean_m": float(elev[m].mean()), "LAI_mean": float(np.nanmean(S["LAI"][:, m])),
            "transp_mean": float(np.nanmean(T[:, m])), "transp_JJA": float(np.nanmean(T[jja][:, m])),
            "canopy_mean": float(np.nanmean(CAN[:, m])), "ground_mean": float(np.nanmean(GND[:, m])),
            "snow_vapor_mean": float(np.nanmean(SNW[:, m])), "ET_mean": float(np.nanmean(ET[:, m])), "ET_JJA": float(np.nanmean(ET[jja][:, m])),
            "snow_peak_mean_m": float(np.mean([np.nanmean(p[m]) for p in peak])), "snow_days_pct": float((snow[:, m] > 0.05).mean() * 100),
            "wtd_mean_m": float(np.nanmean(wtd_mean[m])),
        })
    metrics["by_type"] = rowsT
    metrics["domain"] = {"transp_mean_mm_h": float(np.nanmean(T)), "ET_mean_mm_h": float(np.nanmean(ET)),
                         "canopy_cumulative_end_mm_median": float(np.median(-cum[-1]) * 1000),
                         "ground_evap_negative_fraction": float((GND < 0).mean()),
                         "wtd_mean_m": float(np.nanmean(wtd)), "wtd_dry_columns_pct": float(np.isnan(wtd).mean() * 100),
                         "snow_peak_by_wy": {int(w): float(np.nanmax(np.nanmean(snow[wy == w], axis=1))) for w in wys},
                         "canopy_monotone_fraction": float((np.diff(cum, axis=0) <= 1e-12).mean()),
                         "precip_mm_yr": float(np.mean(S["precipitation_rain"] + S["precipitation_snow"]) * 31557600.0 * 1000.0),
                         "gnd_as_depth_mm_yr": float(np.mean(S["evaporation_ground"]) * 8766.0 * 1000.0),
                         "et_index_mm_yr": float(np.nanmean(ET) * 8766.0)}
    metrics["suf1_outlet"] = {"checkpoints": int(len(cps)), "net_out_Ls_mean": float(np.mean(lps)), "net_out_Ls_max": float(np.max(lps)),
                              "net_out_Ls_min": float(np.min(lps)), "nonzero_faces_median": float(np.median(cp_n)),
                              "boundary_faces_found": len(bedge), "faces_with_unresolved_side": int(probs),
                              "domain_boundary_flux_Ls_mean": float(np.mean(dom_q / cp_rho * 1000)),
                              "overland_cells_pct_mean": float(active.mean())}
    winter = (month == 12) | (month <= 2)
    lai_e = np.nanmean(S["LAI"][:, veg == 19], axis=1)
    metrics["findings"] = {"wtd_domain_first_last_m": [float(all_wtd[0]), float(all_wtd[-1])],
                           "wtd_suf1_first_last_m": [float(suf_wtd[0]), float(suf_wtd[-1])],
                           "evergreen_winter_LAI_max": float(lai_e[winter].max()),
                           "evergreen_winter_LAI_median": float(np.median(lai_e[winter])),
                           "wetland_LAI_mean": float(np.nanmean(S["LAI"][:, veg == 23])),
                           "transp_share_of_ET_index_pct": float(np.nanmean(T) / np.nanmean(ET) * 100)}
    metrics["suf1_subsurface"] = {"interface_faces": int(len(zc)), "net_out_Ls_mean": float(Qs.mean() * 1000),
                                  "net_out_Ls_min": float(Qs.min() * 1000), "net_out_Ls_max": float(Qs.max() * 1000),
                                  "precip_on_suf1_Ls": p_in * 1000, "out_over_precip": float(Qs.mean() / p_in) if p_in else None,
                                  "shallow_mean_Ls": float(QF[:, shallow].sum(1).mean() * 1000),
                                  "middle_mean_Ls": float(QF[:, middle].sum(1).mean() * 1000),
                                  "deep_mean_Ls": float(QF[:, deep].sum(1).mean() * 1000)}
    if snowobs is not None:
        metrics["snow_observations"] = snowobs
    (out / "metrics.json").write_text(json.dumps(metrics, indent=1, default=lambda o: None if (isinstance(o, float) and np.isnan(o)) else float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))

    # ---------------------------------------------------------------- html
    def img(name, cap=""):
        b = base64.b64encode((out / "figures" / name).read_bytes()).decode()
        return f'<figure><img src="data:image/png;base64,{b}" alt="{name}"><figcaption>{cap or name}</figcaption></figure>'

    def row(r, keys, fmts):
        return "<tr>" + "".join(f"<td{' class=l' if i == 0 else ''}>{fmts[i].format(r[k])}</td>" for i, k in enumerate(keys)) + "</tr>"

    tab_veg = ("<table><tr><th class=l>type</th><th>PFT</th><th>cells</th><th>area [km²]</th><th>mean elevation [m]</th><th>mean LAI</th>"
               "<th class=l>matching pft_tests column</th></tr>" +
               "".join(f"<tr><td class=l>{r['type']}</td><td>{r['pft']}</td><td>{r['cells']}</td><td>{r['area_km2']:.2f}</td>"
                       f"<td>{r['elev_mean_m']:.0f}</td><td>{r['LAI_mean']:.2f}</td><td class=l>{VEG[i][3]}</td></tr>"
                       for i, r in enumerate(rowsT)) + "</table>")
    tab_et = ("<table><tr><th class=l>type</th><th>transpiration</th><th>canopy evap.</th><th>ground evap.</th><th>snow evap. + subl.</th>"
              "<th>ET index</th><th>transp. share</th><th>ET index JJA</th></tr>" +
              "".join(f"<tr><td class=l>{r['type']}</td><td>{r['transp_mean']:.4f}</td><td>{r['canopy_mean']:.4f}</td><td>{r['ground_mean']:.4f}</td>"
                      f"<td>{r['snow_vapor_mean']:.4f}</td><td>{r['ET_mean']:.4f}</td>"
                      f"<td>{(r['transp_mean'] / r['ET_mean'] * 100 if r['ET_mean'] else float('nan')):.0f} %</td><td>{r['ET_JJA']:.4f}</td></tr>"
                      for r in rowsT) + "</table>")
    tab_snow = ("<table><tr><th class=l>type</th><th>mean peak snow depth [m]</th><th>days with &gt; 5 cm [%]</th><th>mean water table depth [m]</th></tr>" +
                "".join(f"<tr><td class=l>{r['type']}</td><td>{r['snow_peak_mean_m']:.2f}</td><td>{r['snow_days_pct']:.0f}</td><td>{r['wtd_mean_m']:.1f}</td></tr>"
                        for r in rowsT) + "</table>")
    dm = metrics["domain"]
    so = metrics["suf1_outlet"]
    sb = metrics["suf1_subsurface"]
    fd = metrics["findings"]
    dates_txt = f"{dates[0]:%Y-%m-%d} to {dates[-1]:%Y-%m-%d}"
    obs_html, obs_summary = "", ""
    if snowobs is not None:
        so_ = snowobs
        rows_ = "".join(
            f"<tr{'' if x_['use'] else ' style=\"color:#999\"'}><td class=l>{x_['id']}</td><td class=l>{x_['veg_obs']}</td><td class=l>{x_['veg_model']}</td>"
            f"<td>{x_['dist']:.0f}</td><td>{x_['elev_obs']:.0f} / {x_['elev_cell']:.0f}</td>"
            + (f"<td>{x_['rmse']:.2f}</td><td>{x_['bias']:+.2f}</td>" if 'rmse' in x_ else "<td></td><td></td>")
            + "".join(f"<td>{x_[k]:.0f}</td>" if not np.isnan(x_[k]) else "<td></td>" for k in ("melt_file_2022", "melt_mod_2022", "melt_file_2023", "melt_mod_2023"))
            + "</tr>" for x_ in so_["sites"])
        tab_sites = ("<table><tr><th class=l>site</th><th class=l>observed vegetation</th><th class=l>model cell vegetation</th><th>distance to cell [m]</th>"
                     "<th>elevation site / cell [m]</th><th>RMSE [m]</th><th>bias [m]</th><th>melt-out 2022 obs / model [doy]</th><th></th><th>melt-out 2023 obs / model [doy]</th><th></th></tr>" + rows_ + "</table>")
        tab_type = ("<table><tr><th class=l>vegetation type</th><th>sites</th><th>model cells</th><th>RMSE of the median [m]</th><th>bias [m]</th>"
                    "<th>peak WY2021 obs / model [m]</th><th>peak WY2022 obs / model [m]</th><th>peak WY2023 obs / model [m]</th></tr>" +
                    "".join(f"<tr><td class=l>{k}</td><td>{v['n_sites']}</td><td>{v['n_cells']}</td><td>{v['rmse_m']:.2f}</td><td>{v['bias_m']:+.2f}</td>" +
                            "".join(f"<td>{v[f'obs_peak_{w}']:.2f} / {v[f'model_peak_{w}']:.2f}</td>" if not np.isnan(v[f'obs_peak_{w}']) else "<td></td>" for w in (2021, 2022, 2023)) + "</tr>"
                            for k, v in so_["by_type"].items()) + "</table>")
        sn_ = so_["snotel"]
        tab_sn = ("<table><tr><th class=l>model cells</th><th>RMSE of the daily depth [m]</th><th>bias [m]</th><th>peak WY2022 [m]</th><th>peak WY2023 [m]</th></tr>"
                  f"<tr><td class=l>SNOTEL (observed)</td><td></td><td></td><td>{sn_['peak_obs_by_wy'][2022]:.2f}</td><td>{sn_['peak_obs_by_wy'][2023]:.2f}</td></tr>" +
                  "".join(f"<tr><td class=l>{k}</td><td>{v['rmse_m']:.2f}</td><td>{v['bias_m']:+.2f}</td><td>{v['peak_model_by_wy'][2022]:.2f}</td><td>{v['peak_model_by_wy'][2023]:.2f}</td></tr>"
                          for k, v in sn_.items() if k != "peak_obs_by_wy") + "</table>")
        obs_html = f"""<h2>5 Snow depth against observations</h2>
<p>Two record sets of the data repository (<code>{Path(args.obs_repo).name}/observations</code>): <code>snow_DTP</code>, daily snow depth [cm] at {so_['sites_total']} sites with their elevation, vegetation and melt-out dates
(Oct 2020 to Jun 2023), and <code>SNOTEL_Butte_308</code>, the daily depth, SWE and bulk density of the SNOTEL station (Oct 2021 to Sep 2023). The README lists both under observations and <code>snow_DTP</code> has
installation dates and melt-out dates per site, so it is treated here as field measurements.</p>
<div class=note><b>How the sites were placed on the mesh.</b> The mesh coordinates are not UTM. The translation from UTM zone 13N was found by moving the discharge-basin polygon of <code>shared_files</code> until it covers the SUF1 cells
best (intersection over union {so_['align_iou']:.2f}); the elevation of the sites then differs from that of the nearest cell by {so_['elev_diff_median_m']:.0f} m at the median. Each site is compared with the model cell nearest to it;
{so_['sites_used']} of {so_['sites_total']} sites lie within 150 m of a cell (the others, in grey, are outside the mesh) and the mesh cells are about 45 m across, so the vegetation of the cell differs from the site's for some sites (table).
The SNOTEL station is not located in the repository; the model is shown by elevation band instead.</div>
{img(f_osites, 'Snow depth sites on the mesh; the grey sites are not used.')}
{img(f_ots, 'Snow depth at each site: observed and the nearest model cell.')}
{img(f_ostat, 'Left: daily depth, model against observed. Middle: peak depth per site and water year. Right: melt-out day (observed melt-out date from the locations file against the model).')}
{tab_sites}
<h3>By vegetation type</h3>
<p>The same records grouped by the vegetation class of the site ({', '.join(f"{k}: {v['n_sites']} site{'s' if v['n_sites'] > 1 else ''}" for k, v in so_['by_type'].items())}; the number of sites with data changes through the record) against the model's cells of that class.
Deciduous forest and grassland have two sites and one site, so their medians are single or paired records. In water year 2023 several records are flat for weeks at 1.77 m (the shrub, grass and some evergreen sites) or 1.97 m (the deciduous sites), which looks like the limit of the probe, so the observed peaks of that year are lower bounds.</p>
{img(f_otype2, 'Median snow depth of each vegetation type: model cells (solid) and snow_DTP sites (dashed).')}
{img(f_otype, 'Each vegetation type separately: the individual sites (thin lines), their median (black), the model median (colour) and the interquartile range of the model cells (band).')}
{tab_type}
<p class=small>Melt-out of the model: the first day after 1 March with at most 2 cm of snow. RMSE and bias over all days with an observation.</p>
{img(f_osno, 'SNOTEL snow depth against the model by elevation band (top), and the SNOTEL SWE and bulk density.')}
{tab_sn}
"""
        obs_summary = (f"<li><b>Snow against observations</b>: over the {so_['sites_used']} sites on the mesh the model is {so_['bias_all_m']:+.2f} m off on average (RMSE {so_['rmse_all_m']:.2f} m); the model peak is "
                       f"{so_['peak_ratio_mean']:.2f} of the observed peak on average, and the model melts out {so_['melt_diff_mean_d']:+.0f} days (sd {so_['melt_diff_sd_d']:.0f}) from the observed melt-out date. See section 5.</li>")
    html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>{args.name}: ATS-EcoSIM run</title>
<style>
body{{font:14px/1.5 system-ui,sans-serif;max-width:1180px;margin:2em auto;padding:0 1.2em;color:#191919;background:#fff}}
h1{{font-size:1.6em;margin-bottom:.1em}} h2{{margin-top:2em;border-bottom:2px solid #e5e5e5;padding-bottom:.2em}}
figure{{margin:1em 0}} figure img{{max-width:100%}} figcaption{{color:#666;font-size:.85em}}
table{{border-collapse:collapse;margin:.6em 0;font-size:.9em}} th,td{{border:1px solid #ddd;padding:.25em .6em;text-align:right}}
th{{background:#f4f4f4}} td.l,th.l{{text-align:left}}
.note{{background:#fff7e0;border-left:4px solid #f2a600;padding:.5em 1em;margin:1em 0}}
.small{{color:#666;font-size:.88em}} code{{background:#f4f4f4;padding:0 .25em}}
</style></head><body>
<h1>{args.name}: ATS-EcoSIM run, {dates_txt}</h1>
<p class=small>Run folder <code>{run}</code>. ATS 1.6.0 with EcoSIM, 32 ranks, {metrics['cells']} surface cells × {mesh['idx'].shape[1]} layers
({metrics['area_km2']:.2f} km², {metrics['elevation_m'][0]:.0f}-{metrics['elevation_m'][1]:.0f} m), daily output, {ndays} snapshots.
SUF1: {metrics['suf1_cells']} surface cells ({metrics['suf1_area_km2']:.2f} km²). Prescribed MODIS LAI, AORC forcing, EcoSIM water/energy/snow/plant physics without the microbe model.</p>

<div class=note><b>Read these first.</b>
<ul>
<li><b>Dates.</b> The input says start time 3560 d "2010-01-01" but the forcing and the 1461 daily snapshots fit 1 October 2019 to 30 September 2023 (end time 5020 d, the LAI peaks in July
and the air temperature minimum is in winter on that calendar). The report uses {args.start_date} as the first snapshot; the snow observations of section 5 support it (the storms that raise the snow depth fall on the same days in the model and in the records).</li>
<li><b>The daily files are instantaneous snapshots at the start of each day, not daily totals.</b> The fluxes below (transpiration, evaporation, sublimation) are hourly rates at that instant;
the time series are noisy because of the weather at that hour, so the series show a {15}-day running mean.</li>
<li><b>Canopy evaporation is a running total in this build</b> ({dm['canopy_monotone_fraction'] * 100:.0f} % of the day-to-day changes are decreases; the current EcoSIM resets it every hour). The report uses its
day-to-day change as the day's mean rate.</li>
<li><b>Units of the evaporation terms were inferred, not confirmed.</b> Transpiration and the canopy evaporation have the size of the single-column pft_tests runs
(about 1e-5 m h⁻¹ per m² of ground), so they are taken as depths. Ground evaporation and the snow evaporation/sublimation are 100 to 10 000 times larger in the file; divided by the horizontal cell area
(900-4900 m²) they fall to the size of the pft_tests values, so they are taken as volumes of the cell (m³ h⁻¹), and ground evaporation as upward although its sign is the opposite of the others.
Taken as depths, ground evaporation alone would be {dm['gnd_as_depth_mm_yr']:.0f} mm yr⁻¹ against {dm['precip_mm_yr']:.0f} mm yr⁻¹ of precipitation, which is impossible. With the area scaling the sum of the terms
is {dm['et_index_mm_yr']:.0f} mm yr⁻¹ if the snapshot rate held all year. The ET index is an index of the relative size and pattern of the terms, not a water balance; the daily files cannot give one.</li>
<li><b>Surface water leaving SUF1</b> was not recorded as an observation in this run (the spinup inputs write <code>SUF1_outlet_flux.dat</code>; this one does not). The figure is rebuilt from the
checkpoints (monthly), see the flow section.</li>
</ul></div>

<h2>Summary of what the run shows</h2>
<ul>
<li><b>Transpiration is small</b>: {fd['transp_share_of_ET_index_pct']:.0f} % of the ET index; ground evaporation is most of the rest. The June-August transpiration of the forests is about 0.01 mm h⁻¹ at the snapshot time,
the size of the single-column pft_tests runs. Woody wetlands transpire almost nothing because their prescribed LAI is almost zero (mean {fd['wetland_LAI_mean']:.2f}).</li>
<li><b>The prescribed evergreen LAI is noisy</b>: day-to-day swings up to {fd['evergreen_winter_LAI_max']:.1f} in winter (median {fd['evergreen_winter_LAI_median']:.2f}); see the LAI figure.</li>
<li><b>Snow</b>: peak depth {', '.join(f"{k} {v:.2f} m" for k, v in dm['snow_peak_by_wy'].items())} (domain mean of the day's depth, by water year); the barren cells hold the deepest and longest-lasting snow.</li>
<li><b>The water table is falling throughout the run</b>: the domain mean goes from {fd['wtd_domain_first_last_m'][0]:.1f} to {fd['wtd_domain_first_last_m'][1]:.1f} m and the SUF1 mean from
{fd['wtd_suf1_first_last_m'][0]:.1f} to {fd['wtd_suf1_first_last_m'][1]:.1f} m; the model is not in equilibrium with this forcing. The valley cells (grassland, wetland, shrub in the south-east) stay saturated at the surface.</li>
<li><b>No surface runoff leaves SUF1</b> in the checkpoints (the largest net flow is {so['net_out_Ls_max']:.3f} L s⁻¹ in one of {so['checkpoints']}), and no SUF1 cell has overland flow in any daily snapshot;
the water leaves below the surface, {sb['net_out_Ls_mean']:.1f} L s⁻¹ on average ({sb['out_over_precip'] * 100:.0f} % of the precipitation on SUF1), almost all of it deeper than 20 m.</li>
{obs_summary}
</ul>

<h2>1 Vegetation type</h2>
<p>The surface is split into land-cover classes, each with one EcoSIM plant functional type. The cells of each class: {', '.join(f"{r['type']} {r['cells']}" for r in rowsT)}.</p>
{img(f_veg, 'Left: vegetation type of each surface cell, with the outline of the mesh. Right: elevation of the cells of each type.')}
{tab_veg}
{img(f_lai, 'Prescribed leaf area index by type (left) and the share of the area of each type (right).')}

<h2>2 Transpiration and evapotranspiration</h2>
<p>Values are mm h⁻¹ at the snapshot time (see the notes). Transpiration is the EcoSIM output summed over the plant types; the ET index adds the day's mean canopy evaporation, ground evaporation,
snow evaporation and sublimation. Over all cells and snapshots the mean transpiration is {dm['transp_mean_mm_h']:.4f} mm h⁻¹ and the mean ET index is {dm['ET_mean_mm_h']:.4f} mm h⁻¹.</p>
{img(f_tmap, 'Transpiration: mean of all daily snapshots (left) and of the June-August snapshots (right).')}
{img(f_etmap, 'Total evapotranspiration index: all snapshots (left) and June-August (right).')}
<p class=small>Sample cells (surface cell index, elevation): {'; '.join(f"{VEG_NAME[k]}: " + ', '.join(f"{c} ({elev[c]:.0f} m)" for c in v) for k, v in samples.items())}.</p>
{img(f_tagg, 'Transpiration by vegetation type (barren left out): median of the cells (thick line), interquartile range and full range of the cells (bands).')}
{img(f_tts, 'Transpiration of three sample cells (lower, middle, upper elevation quartile of the type) and the median of all cells of the type.')}
{img(f_eagg, 'Total ET index by vegetation type (barren left out): median of the cells (thick line), interquartile range and full range of the cells (bands).')}
{img(f_ets, 'Total ET index of the same cells.')}
{img(f_comp, 'Components of the ET index by vegetation type (left) and the monthly cycle of transpiration (right).')}
{tab_et}
<p class=small>Mean over all cells of the type and all snapshots [mm h⁻¹]; transp. share = transpiration / ET index.</p>

<h2>3 Snow depth</h2>
{img(f_snowpeak, 'Peak snow depth of each water year (1 October to 30 September) in each cell.')}
{img(f_snowmean, 'Mean snow depth over the run (left) and the share of days with more than 5 cm (right).')}
{img(f_sagg, 'Snow depth by vegetation type (barren left out): median of the cells (thick line), interquartile range and full range of the cells (bands).')}
{img(f_snowts, 'Snow depth of the sample cells (daily snapshots) and the median of the cells of the type.')}

<h2>4 Flow</h2>
<h3>Water table depth</h3>
<p>Depth below the surface at which the pressure is atmospheric, from the 3D pressure field of each snapshot (the first saturated depth reached going up from the bottom of the column, interpolated between
cell centers; 0 where the top cell is saturated). Mean over the whole domain and run: {dm['wtd_mean_m']:.1f} m; columns with no saturated cell at the bottom: {dm['wtd_dry_columns_pct']:.1f} % of the column-days.</p>
{img(f_wtdmap, 'Mean water table depth, spring (March-May) and early autumn (September-October) means.')}
{img(f_wtdts, 'Water table depth of the sample cells and the median of the cells of the type.')}
{img(f_wtdsum, 'Domain and SUF1 mean water table depth (left); distribution of the time-mean depth by vegetation type (right).')}
{tab_snow}
<h3>Surface water leaving SUF1</h3>
<p>SUF1 is the set of {metrics['suf1_cells']} surface cells; its boundary is the {len(bedge)} faces of the surface mesh in the Exodus side set 10002. The original spinup inputs record the net
<code>surface-water_flux</code> through those faces; this run did not, so it was reconstructed from the {so['checkpoints']} checkpoints (one every 30 days, each holding the face fluxes of that instant):
face by face, with the sign (out of or into SUF1) taken from the water-surface elevation of the two cells on either side. Net flow out of SUF1 over the checkpoints: mean {so['net_out_Ls_mean']:.2f} L s⁻¹,
range {so['net_out_Ls_min']:.2f} to {so['net_out_Ls_max']:.2f} L s⁻¹; mean flow through all boundary faces of the whole domain {so['domain_boundary_flux_Ls_mean']:.2f} L s⁻¹.
Overland flow inside SUF1 (cells with a non-zero surface velocity) is active in {so['overland_cells_pct_mean']:.1f} % of the cells on average.</p>
{img(f_suf, 'Net surface flow out of SUF1 at the checkpoints, the share of SUF1 cells with overland flow and the mean ponded depth, daily.')}
<h3>Subsurface flow out of SUF1</h3>
<p>The surface outflow above is almost nil, so the water that leaves SUF1 does so below the surface. Of the {sb['interface_faces']} faces of the SUF1 boundary below the surface cells that are interior faces
(next to a cell of the rest of the domain; the others are on the outer boundary with no flow), the net Darcy flow through them averages {sb['net_out_Ls_mean']:.2f} L s⁻¹ over the run
(range {sb['net_out_Ls_min']:.2f} to {sb['net_out_Ls_max']:.2f}); precipitation on SUF1 averages {sb['precip_on_suf1_Ls']:.1f} L s⁻¹. By depth: above 2 m {sb['shallow_mean_Ls']:.2f}, 2-20 m {sb['middle_mean_Ls']:.2f},
below 20 m {sb['deep_mean_Ls']:.2f} L s⁻¹. This is an estimate from the cell-centred Darcy velocity of the daily output, not a recorded face flux.</p>
{img(f_sub, 'Net subsurface flow out of SUF1 through the interior faces of its boundary, by depth of the face (top), and the 30-day mean against the precipitation on SUF1 (bottom).')}
<p class=small>Method note: the surface faces of the checkpoint are numbered in order of first appearance as the edges of the cells (checked: all non-zero face fluxes are adjacent to a ponded cell in every
checkpoint, 100 % against 12 % for a random assignment). A monthly series cannot show storm peaks; add the observation of <code>Snodgrass_spinup.xml</code> (<code>SUF1 outlet flux</code>) to the input to
record the flux every day.</p>
{obs_html}
<h2>Files</h2>
<p class=small>The figures are in <code>figures/</code> (PNG), the numbers in <code>metrics.json</code>; made by <code>tools/snodgrass_report.py</code>.</p>
</body></html>"""
    (out / "report.html").write_text(html)
    print(out / "report.html")


if __name__ == "__main__":
    main()
