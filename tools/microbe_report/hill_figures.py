"""Figures of the hillslope microbial report. The colour rules of figures.py apply (same palette, blue = EcoSIM puts the species into the
water, red = it takes it out). Position along the slope is ordinal, so it gets a blue ramp from the top of the slope (light) to the
outlet (dark); the weathering zones are categories and take the first three categorical slots.

Maps are drawn in (distance along the slope, depth below the surface). The depth axis is a square-root scale: the top layers are
a few centimetres thick and carry most of the activity, the lower ones are 2 m thick.
"""
import numpy as np
import matplotlib.ticker
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D

from . import figures as F
from .figures import (AXIS, BASIS, CM_DIV, CM_SEQ, CM_SRC, CONS, CONS_D, EXCH, INK, INK2, LABEL, MUTED, PROD, PROD_D, SER, SRC, STORE,
                      _lognorm, _sym_colorbar, _symlog_axis, _symnorm, fmt, mathlabel, plt, pos, style)
from .hill import ZONES

SEG_RAMP = [CM_SEQ(v) for v in (0.12, 0.38, 0.62, 0.82, 1.0)]
XLAB = F.XLAB
XPOS = "distance along the slope [m]  (0 = top, 1000 = outlet)"


# ---------------------------------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------------------------------
def x_edges(h):
    w = h.cell_dx[h.cell_of[0]]
    return np.concatenate([h.x - 0.5 * w, [h.x[-1] + 0.5 * w[-1]]])


def depth_axis(ax, h, zmax):
    """Square-root depth axis, down, with the zone boundaries marked."""
    zmax = min(zmax or h.total_depth, h.total_depth)
    ax.set_yscale("function", functions=(lambda v: np.sqrt(np.clip(v, 0, None)), np.square))
    ax.set_ylim(zmax, 0)
    ticks = [t for t in (0, 0.25, 1, 2, 4, 6, 10, 15, 22) if t <= zmax + 1e-9]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks])
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    for d in (2.0, 6.0):
        if d < zmax - 1e-9:
            ax.axhline(d, color=INK2, lw=0.7, ls=(0, (2, 3)), zorder=5)
    return zmax


def map_panel(ax, h, field, cmap, norm, title, zmax=None, label=None, cbar=True, ylabel=True):
    """Map of a [layer, column] field in (x, depth)."""
    im = ax.pcolormesh(x_edges(h), h.top, field, cmap=cmap, norm=norm, shading="flat", rasterized=True)
    depth_axis(ax, h, zmax)
    ax.set_title(title, loc="left", fontsize=9.5)
    if ylabel:
        ax.set_ylabel("depth [m]")
    style(ax, "")
    cb = None
    if cbar:
        cb = plt.colorbar(im, ax=ax, pad=0.01, fraction=0.035)
        if label:
            cb.set_label(label)
        cb.outline.set_visible(False)
        if hasattr(norm, "linthresh"):
            _sym_colorbar(cb, norm)
    return im, cb


def hov_panel(ax, h, days, field, cmap, norm, title, label=None, cbar=True):
    """Time (x) against position along the slope (y, top of the slope at the top) of a [time, column] field."""
    dx = np.concatenate([[days[0]], 0.5 * (days[1:] + days[:-1]), [days[-1]]])
    im = ax.pcolormesh(dx, x_edges(h), field.T, cmap=cmap, norm=norm, shading="flat", rasterized=True)
    ax.set_ylim(h.length, 0)
    ax.set_xlabel(XLAB)
    ax.set_title(title, loc="left", fontsize=9.5)
    for k in range(1, h.nseg):
        ax.axhline(k * 200.0, color=INK2, lw=0.5, ls=(0, (2, 3)))
    style(ax, "")
    cb = None
    if cbar:
        cb = plt.colorbar(im, ax=ax, pad=0.01)
        if label:
            cb.set_label(label)
        cb.outline.set_visible(False)
        if hasattr(norm, "linthresh"):
            _sym_colorbar(cb, norm)
    return im, cb


def _norm_over(arrs, kind="log", decades=4.0, pct=99.8):
    a = np.concatenate([np.asarray(x, float).ravel() for x in arrs])
    a = a[np.isfinite(a)]
    if kind == "log":
        top = float(a.max()) if a.size and a.max() > 0 else 1.0
        return LogNorm(vmin=top * 10 ** -decades, vmax=top, clip=True)
    if kind == "sym":
        return _symnorm(a, decades=decades, pct=pct)
    return Normalize(vmin=float(a.min()) if a.size else 0.0, vmax=float(a.max()) if a.size else 1.0)


def source_style(arrs, decades=3.0, pct=99.9):
    """Colour map and norm for net sources: a logarithmic blue ramp when there is (almost) no consumption in the data shown, else the
    diverging blue (produced) - red (consumed) map on a symmetric logarithmic scale."""
    a = np.concatenate([np.asarray(x, float).ravel() for x in arrs])
    a = a[np.isfinite(a)]
    top = float(np.nanpercentile(np.abs(a), pct)) if a.size else 1.0
    if not top > 0:
        top = float(np.abs(a).max()) if a.size and np.abs(a).max() > 0 else 1.0
    if not a.size or a.min() >= -1e-3 * top:
        return CM_SEQ, LogNorm(vmin=top * 10 ** -decades, vmax=top, clip=True), False
    return CM_SRC, _symnorm(a, decades=decades, pct=pct), True


def log_ticks(ax, axis="y"):
    """Readable ticks (1, 2, 5 x 10^k) on a logarithmic axis whose data span less than two decades."""
    ax_ = ax.yaxis if axis == "y" else ax.xaxis
    ax_.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0), numticks=12))
    ax_.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax_.set_minor_locator(matplotlib.ticker.NullLocator())


def date_title(h, i, doy0, cal):
    return f"day {h.days[i]:.0f}" + (f" ({cal(doy0 + h.days[i])})" if doy0 is not None else "")


def seg_legend(fig, h, loc=(0.805, 0.5), title="slope segment", fontsize=9):
    handles = [Line2D([0], [0], color=SEG_RAMP[k], lw=2.6) for k in range(h.nseg)]
    fig.legend(handles, [h.segment_label(k) + (" (top)" if k == 0 else " (outlet)" if k == h.nseg - 1 else "") for k in range(h.nseg)],
               loc="center left", bbox_to_anchor=loc, fontsize=fontsize, title=title, title_fontsize=fontsize)


# ---------------------------------------------------------------------------------------------------------------------
# the domain and its environment
# ---------------------------------------------------------------------------------------------------------------------
def domain(h, rows=None):
    """Cross-section in elevation: the zones, the 200 m segments, the layers of the top 2 m."""
    P, Z, V = [], [], []
    for i in range(h.geo.ncell):
        p = h.nodes[h.conn[i]]
        face = p[p[:, 1] <= p[:, 1].min() + 1e-9][:, [0, 2]]
        c = face.mean(0)
        P.append(face[np.argsort(np.arctan2(face[:, 1] - c[1], face[:, 0] - c[0]))])
        Z.append(h.zone_of_layer[h.geo.layer[i]])
    fig, ax = plt.subplots(figsize=(12.5, 3.6))
    cols = [SER[z] for z in Z]
    ax.add_collection(PolyCollection(P, facecolors=cols, edgecolors="none", alpha=0.55, rasterized=True))
    for k in range(1, h.nseg):
        ax.axvline(k * 200.0, color=INK2, lw=0.7, ls=(0, (2, 3)))
    ax.set_xlim(0, h.length)
    lo, hi = h.nodes[:, 2].min(), h.nodes[:, 2].max()
    ax.set_ylim(lo - 2, hi + 3)
    ax.set_xlabel(XPOS)
    ax.set_ylabel("elevation [m]")
    for k in range(h.nseg):
        ax.text((k + 0.5) * 200.0, hi + 1.2, h.segment_label(k), ha="center", va="center", fontsize=8.5, color=INK2)
    handles = [Line2D([0], [0], color=SER[i], lw=8, alpha=0.55) for i in range(len(ZONES))]
    labels = [f"{n} ({lo_:g}–{hi_:g} m below the surface)" if np.isfinite(hi_) else f"{n} (below {lo_:g} m)" for n, lo_, hi_ in ZONES]
    ax.legend(handles, labels, loc="lower left", fontsize=8.5, title="weathering zone (hydraulic properties)", title_fontsize=8.5)
    style(ax, "")
    fig.tight_layout()
    return fig


def environment_hov(h, zmax_soil=1.0):
    """Position-time maps of the mean liquid saturation and temperature of the top metre."""
    top = h.top[1:] <= zmax_soil + 1e-9
    w = (h.dz * top)[None, :, None]
    sat = (h.f("saturation_liquid") * w).sum(1) / w.sum()
    temp = ((h.f("temperature") - 273.15) * w).sum(1) / w.sum()
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.0))
    hov_panel(axes[0], h, h.days, sat, CM_SEQ, Normalize(0, 1), f"Liquid saturation, mean of the top {zmax_soil:g} m", "saturation [–]")
    lim = max(abs(np.nanpercentile(temp, 1)), abs(np.nanpercentile(temp, 99)), 1.0)        # the first days start from a uniform 7 °C
    hov_panel(axes[1], h, h.days, np.clip(temp, -lim, lim), CM_DIV, TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim),
              f"Temperature, mean of the top {zmax_soil:g} m", "°C")
    axes[0].set_ylabel(XPOS)
    fig.tight_layout()
    return fig, {"sat_min": float(np.nanmin(sat)), "sat_max": float(np.nanmax(sat)), "t_min": float(np.nanmin(temp)), "t_max": float(np.nanmax(temp))}


def saturation_maps(h, rows, label_of, zmax=None):
    fig, axes = plt.subplots(len(rows), 1, figsize=(12.5, 1.9 * len(rows) + 0.6), squeeze=False)
    s = h.f("saturation_liquid", rows)
    for a, (ax, i) in enumerate(zip(axes[:, 0], rows)):
        map_panel(ax, h, s[a], CM_SEQ, Normalize(0, 1), label_of(i), zmax, "liquid saturation [–]" if a == 0 else None, ylabel=True)
        if a < len(rows) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------------------------------------------------
# biomass
# ---------------------------------------------------------------------------------------------------------------------
def biomass_hov(h):
    """Carbon of heterotrophs and of autotrophs in each column [g C m-2 of ground], by time and position."""
    het = h.column_biomass(h.heter_cells(0))
    aut = h.column_biomass(h.autor_cells(0))
    top = max(float(het.max()), float(aut.max()))
    nrm = LogNorm(vmin=top * 1e-4, vmax=top, clip=True)
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.0))
    hov_panel(axes[0], h, h.days, het, CM_SEQ, nrm, "Heterotroph carbon of each column", "g C m⁻² of ground")
    hov_panel(axes[1], h, h.days, aut, F.CM_ORANGE, nrm, "Autotroph carbon of each column", "g C m⁻² of ground")
    axes[0].set_ylabel(XPOS)
    fig.tight_layout()
    return fig


def biomass_maps(h, rows, label_of, zmax=None):
    """Heterotroph carbon per m3 of soil: the first chosen day as it is (logarithmic colour scale), the later days as the factor by which
    it has changed since then (blue = more, red = less; a factor from 1/4 to 4)."""
    cells = h.heter_cells(0)[rows] / h.dz[None, :, None]
    first = cells[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        ratios = [np.where(first > 0, np.log2(np.where(cells[a] > 0, cells[a], np.nan) / np.where(first > 0, first, np.nan)), np.nan)
                  for a in range(1, len(rows))]
    allr = np.concatenate([r[np.isfinite(r)] for r in ratios]) if ratios else np.array([0.0])
    lim = float(np.clip(np.ceil(np.percentile(np.abs(allr), 99)), 1.0, 3.0)) if allr.size else 1.0
    fig, axes = plt.subplots(len(rows), 1, figsize=(12.5, 1.9 * len(rows) + 0.6), squeeze=False)
    for a, (ax, i) in enumerate(zip(axes[:, 0], rows)):
        if a == 0:
            map_panel(ax, h, first, CM_SEQ, _norm_over([first], "log", 5), f"{label_of(i)}: carbon per m³ of soil", zmax, "g C m⁻³ of soil")
        else:
            _, cb = map_panel(ax, h, ratios[a - 1], CM_SRC, Normalize(-lim, lim), f"{label_of(i)}: carbon relative to {label_of(rows[0])}",
                              zmax, "factor")
            ticks = list(np.arange(-lim, lim + 0.5))
            cb.set_ticks(ticks)
            cb.set_ticklabels([f"{2.0 ** t:.2g}" for t in ticks])
        if a < len(rows) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


def groups_along_slope(h, rows, label_of, kind="H"):
    """Depth-integrated carbon of every functional group against position, on the chosen days (log axis)."""
    groups = h.heter_groups if kind == "H" else h.autor_groups
    cells = h.heter_cells if kind == "H" else h.autor_cells
    fig, axes = plt.subplots(1, len(rows), figsize=(4.9 * len(rows) + 2.2, 3.9), sharey=True, squeeze=False)
    hi, lo = 0.0, np.inf
    for a, (ax, i) in enumerate(zip(axes[0], rows)):
        for j, (name, _, _) in enumerate(groups):
            y = cells(0, j)[i].sum(0)
            if y.max() <= 0:
                continue
            ax.plot(h.x, pos(y), color=SER[j % 8], lw=3.0 - 0.22 * j, zorder=3 + j)
            hi, lo = max(hi, y.max()), min(lo, y[y > 0].min())
        ax.set_yscale("log")
        ax.set_xlabel(XPOS if a == 1 else "distance along the slope [m]")
        ax.set_title(label_of(i), loc="left", fontsize=9.5)
        style(ax)
    axes[0, 0].set_ylabel("carbon of the group [g C m⁻² of ground]")
    if hi > 0:
        axes[0, 0].set_ylim(max(lo * 0.7, hi * 1e-6), hi * 2.0)
        log_ticks(axes[0, 0])
    handles = [Line2D([0], [0], color=SER[j % 8], lw=2.6) for j in range(len(groups))]
    zero = [g[0] for j, g in enumerate(groups) if cells(0, j).max() <= 0]
    labels = [mathlabel(n) + (" (zero throughout)" if n in zero else "") for n, _, _ in groups]
    fig.tight_layout(rect=(0, 0, 0.80, 1))
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.805, 0.5), fontsize=9, title="functional group", title_fontsize=9)
    return fig


# ---------------------------------------------------------------------------------------------------------------------
# sources in space: respiration and denitrification
# ---------------------------------------------------------------------------------------------------------------------
def rate_hov(h, species, title_of=None, decades=3.0):
    """Net source of each column [g m-2 d-1 in EcoSIM's unit], by time and position; one panel per species (blue = produced)."""
    n = len(species)
    fig, axes = plt.subplots(n, 1, figsize=(12.5, 2.9 * n + 0.2), squeeze=False)
    for a, (ax, sp) in enumerate(zip(axes[:, 0], species)):
        f = h.column_rate(sp)
        cmap, nrm, _ = source_style([f], decades)
        hov_panel(ax, h, h.days, f, cmap, nrm, (title_of(sp) if title_of else f"{LABEL[sp]}: net source of the column"),
                  f"{BASIS[sp]} m⁻² d⁻¹")
        ax.set_ylabel("distance [m]")
        if a < n - 1:
            ax.set_xlabel("")
    fig.tight_layout()
    return fig


def rate_maps(h, sp, rows, label_of, zmax=None, decades=3.0):
    """Net source of a species in every cell on the chosen days, in (x, depth) [g m-3 d-1]; one colour scale for all days."""
    f = h.rate(sp)[rows]
    cmap, nrm, _ = source_style([f], decades)
    fig, axes = plt.subplots(len(rows), 1, figsize=(12.5, 1.9 * len(rows) + 0.6), squeeze=False)
    for a, (ax, i) in enumerate(zip(axes[:, 0], rows)):
        map_panel(ax, h, f[a], cmap, nrm, f"{LABEL[sp]}: {label_of(i)}", zmax, f"{BASIS[sp]} m⁻³ d⁻¹" if a == 0 else None)
        if a < len(rows) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


def gas_n_rate(h):
    """Net production of N2 and N2O as one quantity [g N m-3 d-1], [time, layer, column]: what denitrification (and, for N2O,
    nitrification) sends out of the dissolved nitrogen pool, minus what N2 fixation takes."""
    return h.rate("N2") + h.rate("N2O")


def denitrification_maps(h, rows, label_of, zmax=None, decades=3.0):
    """N2 + N2O net production on the chosen days, in (x, depth)."""
    f = gas_n_rate(h)[rows]
    cmap, nrm, _ = source_style([f], decades)
    fig, axes = plt.subplots(len(rows), 1, figsize=(12.5, 1.9 * len(rows) + 0.6), squeeze=False)
    for a, (ax, i) in enumerate(zip(axes[:, 0], rows)):
        map_panel(ax, h, f[a], cmap, nrm, f"N₂ + N₂O: {label_of(i)}", zmax, "g N m⁻³ d⁻¹" if a == 0 else None)
        if a < len(rows) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


def cumulative_map(h, sp, zmax=None, scale_to_exact=True):
    """Where a species was made over the run: the daily snapshots summed over time (each held for a day) [g m-3], and the same per
    column [g m-2] with the exact hourly integral of each 200 m segment on top. The snapshots are scaled so that their total equals
    the exact whole-slope integral (see HillRun.snapshot_bias)."""
    rate = h.rate(sp) if sp not in ("N2+N2O",) else gas_n_rate(h)
    dt = np.diff(h.days)
    cum = (rate[:-1] * dt[:, None, None]).sum(0)                                   # g m-3
    colcum = (cum * h.dz[:, None]).sum(0)                                          # g m-2 per column
    if sp == "N2+N2O":
        t2, tn = h.snapshot_totals("N2"), h.snapshot_totals("N2O")
        bias = (t2[0] * h.mw["N2"] + tn[0] * h.mw["N2O"]) / (t2[1] * h.mw["N2"] + tn[1] * h.mw["N2O"]) if t2 and tn else None
    else:
        bias = h.snapshot_bias(sp)
    scale = 1.0 / bias if (scale_to_exact and bias and 0.2 < bias < 5.0) else 1.0
    cum, colcum = cum * scale, colcum * scale
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 3.4), gridspec_kw={"width_ratios": [2.2, 1]})
    cmap, nrm, _ = source_style([cum], 3.0)
    name = "N₂ + N₂O" if sp == "N2+N2O" else LABEL[sp]
    unit = "g N" if sp == "N2+N2O" else BASIS[sp]
    map_panel(axes[0], h, cum, cmap, nrm, f"{name}: net source over the run", zmax, f"{unit} m⁻³")
    axes[0].set_xlabel(XPOS)
    ax = axes[1]
    ax.fill_between(h.x, 0, np.where(colcum > 0, colcum, 0), color=PROD, alpha=0.35, lw=0)
    ax.fill_between(h.x, 0, np.where(colcum < 0, colcum, 0), color=CONS, alpha=0.35, lw=0)
    ax.plot(h.x, colcum, color=INK, lw=1.4, label="from the snapshots (scaled)" if scale != 1.0 else "from the snapshots")
    ax.axhline(0, color=AXIS, lw=0.8)
    ex = segment_exact(h, sp)
    if ex is not None:
        for k in range(h.nseg):
            ax.hlines(ex[k], k * 200.0, (k + 1) * 200.0, color=CONS_D if ex[k] < 0 else PROD_D, lw=2.4,
                      label="exact hourly integral of each 200 m segment" if k == 0 else None)
    ax.set_xlabel("distance along the slope [m]")
    ax.set_ylabel(f"{unit} m⁻² of ground over the run")
    ax.set_title("per column", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, loc="best")
    style(ax)
    fig.tight_layout()
    return fig, {"scale": scale, "bias": bias}


def guild_maps(h, j, rows, label_of, zmax=None):
    """Carbon of one heterotrophic group per m3 of soil on the chosen days, in (x, depth)."""
    cells = h.heter_cells(0, j)[rows] / h.dz[None, :, None]
    nrm = _norm_over([cells], "log", 5)
    fig, axes = plt.subplots(len(rows), 1, figsize=(12.5, 1.9 * len(rows) + 0.6), squeeze=False)
    for a, (ax, i) in enumerate(zip(axes[:, 0], rows)):
        map_panel(ax, h, cells[a], CM_SEQ, nrm, f"{h.heter_groups[j][0]}: {label_of(i)}", zmax, "g C m⁻³ of soil" if a == 0 else None)
        if a < len(rows) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


def segment_exact(h, sp):
    """Exact net source of the run per 200 m segment [mass unit per m2 of ground] from the hourly record, or None."""
    if sp == "N2+N2O":
        a, b = segment_exact(h, "N2"), segment_exact(h, "N2O")
        return None if a is None or b is None else a + b
    out = []
    for name in h.seg_names:
        s = h.region_series(sp, name)
        if s is None:
            return None
        area = h.plan[h.seg_of_column == len(out)].sum()
        out.append(s["cum"][-1] * h.mw[sp] / area)
    return np.array(out)


def region_daily(h, sp, name, area):
    """Daily means of the hourly net source of `sp` (or "N2+N2O", both in g N) in one region, per m2 of `area` [mass unit m-2 d-1], with
    the day of each mean; None where the region has no record."""
    if sp == "N2+N2O":
        a, b = region_daily(h, "N2", name, area), region_daily(h, "N2O", name, area)
        return None if a is None or b is None else (a[0], a[1] + b[1])
    s = h.region_series(sp, name)
    if s is None:
        return None
    return 0.5 * (s["edges"][1:] + s["edges"][:-1]), s["mean"] * h.mw[sp] * 86400.0 / area


def region_series_figure(h, species, by="segment", title_of=None, panel=(5.0, 3.1), fs=None):
    """Exact hourly record, daily means, of the net source of each species in each slope segment or each weathering zone
    [g m-2 d-1 per m2 of the region's ground]. One panel per species ("N2+N2O" is the sum of the two, in g N); `panel` is the size of one
    panel in inches; `fs` sets the size of the text (title, axis labels, tick labels, legend) in points, default the style's."""
    n = len(species)
    ncol = min(n, 3)
    nrow = int(np.ceil(n / ncol))
    side = 2.0 if fs is None else 2.0 + 0.12 * fs                 # width kept for the legend
    fig, axes = plt.subplots(nrow, ncol, figsize=(panel[0] * ncol + side, panel[1] * nrow), squeeze=False)
    names = h.seg_names if by == "segment" else [z[0] for z in ZONES]
    for ax, sp in zip(axes.ravel(), species):
        ys = []
        for k, nm in enumerate(names):
            area = h.plan[h.seg_of_column == k].sum() if by == "segment" else h.area
            got = region_daily(h, sp, nm, area)
            if got is None:
                continue
            ax.plot(got[0], got[1], color=SEG_RAMP[k] if by == "segment" else SER[k], lw=1.5)
            ys.append(got[1])
        y = np.concatenate(ys) if ys else np.array([0.0])
        if np.nanmin(y) < 0 < np.nanmax(y) or np.nanmax(y) <= 0:
            _symlog_axis(ax, float(np.nanmax(np.abs(y))) or 1.0, y)
            ax.axhline(0, color=INK2, lw=0.8)
        name = "N₂ + N₂O" if sp == "N2+N2O" else LABEL[sp]
        ax.set_title(title_of(sp) if title_of else name, loc="left", fontsize=9.5 if fs is None else fs + 2)
        ax.set_xlabel(XLAB, fontsize=fs)
        ax.set_ylabel(f"{'g N' if sp == 'N2+N2O' else BASIS[sp]} m⁻² d⁻¹", fontsize=fs)
        style(ax)
        if fs is not None:
            ax.tick_params(labelsize=fs - 1)
            ax.yaxis.get_offset_text().set_fontsize(fs - 1)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    lf = 9 if fs is None else fs                                     # legend text size
    edge = 0.86 if fs is None else 0.78                              # where the legend starts, as a fraction of the width
    fig.tight_layout(rect=(0, 0, edge, 1))
    if by == "segment":
        seg_legend(fig, h, loc=(edge + 0.005, 0.5), fontsize=lf)
    else:
        handles = [Line2D([0], [0], color=SER[k], lw=2.6) for k in range(len(ZONES))]
        fig.legend(handles, names, loc="center left", bbox_to_anchor=(edge + 0.005, 0.5), fontsize=lf, title="weathering zone", title_fontsize=lf)
    return fig


def controls(h, i, sp_rows, label, zmax=None):
    """What the sources sit on, for one day: saturation, temperature, dissolved O2, NO3 and DOC next to the net sources."""
    panels = []
    sat = h.f("saturation_liquid", [i])[0]
    temp = h.f("temperature", [i])[0] - 273.15
    panels.append(("liquid saturation [–]", sat, CM_SEQ, Normalize(0, 1), "–"))
    lim = max(abs(float(np.nanpercentile(temp, 1))), abs(float(np.nanpercentile(temp, 99))), 1.0)
    panels.append(("temperature [°C]", temp, CM_DIV, TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim), "°C"))
    for sp in ("O2", "NO3", "DOC"):
        if sp in h.components:
            c = h.f(f"mole_fraction.{sp}", [i])[0] * h.f("molar_density_liquid", [i])[0] * h.mw[sp]
            seen = c[h.top[1:] - h.dz <= (zmax or h.total_depth)]
            panels.append((f"{LABEL[sp]} in the water [{BASIS[sp]} m⁻³]; largest value in view {float(seen.max()):.2g}", c, CM_SEQ,
                           _lognorm(seen, 6), f"{BASIS[sp]} m⁻³"))
    for name, sp, f in sp_rows:
        cmap, nrm, _ = source_style([f], 3.0)
        panels.append((name, f, cmap, nrm, f"{BASIS.get(sp, 'g N')} m⁻³ d⁻¹"))
    fig, axes = plt.subplots(len(panels), 1, figsize=(12.5, 1.75 * len(panels) + 0.4), squeeze=False)
    for a, (ax, (title, f, cmap, nrm, unit)) in enumerate(zip(axes[:, 0], panels)):
        map_panel(ax, h, f, cmap, nrm, title, zmax, unit)
        if a < len(panels) - 1:
            ax.set_xticklabels([])
    axes[-1, 0].set_xlabel(XPOS)
    axes[0, 0].set_title(f"{panels[0][0]}   ·   {label}", loc="left", fontsize=9.5)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------------------------------------------------
# transport
# ---------------------------------------------------------------------------------------------------------------------
def flow_maps(h, i, label, zmax=None):
    """Darcy velocity on one day: horizontal (positive = towards the outlet) and vertical (positive = up) [mm d-1]."""
    qx = h.f("darcy_velocity.x", [i])[0] * 86400.0 * 1000.0
    qz = h.f("darcy_velocity.z", [i])[0] * 86400.0 * 1000.0
    fig, axes = plt.subplots(2, 1, figsize=(12.5, 4.4), squeeze=False)
    for ax, q, t in ((axes[0, 0], qx, "horizontal Darcy velocity (positive towards the outlet)"), (axes[1, 0], qz, "vertical Darcy velocity (positive up)")):
        map_panel(ax, h, q, CM_DIV, _symnorm(q, decades=4, pct=99.5), f"{t}  ·  {label}", zmax, "mm d⁻¹")
    axes[0, 0].set_xticklabels([])
    axes[1, 0].set_xlabel(XPOS)
    fig.tight_layout()
    return fig


def conc_maps(h, species, rows, label_of, zmax=None):
    """Concentration in the water [EcoSIM mass per m3] of each species (a row) on the chosen days (columns), log colour scale per species."""
    n, m = len(species), len(rows)
    fig, axes = plt.subplots(n, m, figsize=(6.4 * m, 2.0 * n + 0.3), squeeze=False)
    for r, sp in enumerate(species):
        c = h.concentration(sp)[rows]
        seen = c[:, h.top[1:] - h.dz <= (zmax or h.total_depth), :]
        nrm = _norm_over([seen], "log", 6)
        for q, i in enumerate(rows):
            ax = axes[r, q]
            map_panel(ax, h, c[q], CM_SEQ, nrm, f"{LABEL[sp]} · {label_of(i)} · largest in view {float(seen[q].max()):.2g}", zmax, f"{BASIS[sp]} m⁻³" if q == m - 1 else None, ylabel=(q == 0))
            if r < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("distance [m]")
    fig.tight_layout()
    return fig


def segment_budget(h, species):
    """For each species and slope segment: cumulative EcoSIM source, change of what is dissolved in the segment and the difference
    (net transport across the segment's boundaries, plus whatever the transport solver's non-negativity floor added). [mass unit per m2
    of the segment's ground]. Returns the figure and the numbers."""
    n = len(species)
    fig, axes = plt.subplots(int(np.ceil(n / 3)), min(n, 3), figsize=(5.2 * min(n, 3), 3.1 * int(np.ceil(n / 3))), squeeze=False)
    out = {}
    for ax, sp in zip(axes.ravel(), species):
        inv = h.inventory_cells(sp)
        rows = []
        for k, nm in enumerate(h.seg_names):
            mask = h.cells_where(segment=k)
            area = h.plan[h.seg_of_column == k].sum()
            d_inv = (inv[-1][mask].sum() - inv[0][mask].sum()) * h.mw[sp] / area
            s = h.region_series(sp, nm)
            cum = s["cum"][-1] * h.mw[sp] / area if s else np.nan
            rows.append((cum, d_inv, d_inv - cum))
        a = np.array(rows)
        out[sp] = a
        xk = np.arange(h.nseg)
        for off, col, j in ((-0.27, SRC, 0), (0.0, STORE, 1), (0.27, EXCH, 2)):
            ax.bar(xk + off, a[:, j], width=0.26, color=col)
        ax.axhline(0, color=AXIS, lw=0.8)
        ax.set_xticks(xk)
        ax.set_xticklabels([f"{int(k * 200)}–{int((k + 1) * 200)}" for k in range(h.nseg)], fontsize=8)
        ax.set_xlabel("segment [m from the top of the slope]")
        ax.set_ylabel(f"{BASIS[sp]} m⁻²")
        ax.set_title(LABEL[sp], loc="left", fontsize=9.5)
        style(ax)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    handles = [Line2D([0], [0], color=SRC, lw=6), Line2D([0], [0], color=STORE, lw=6), Line2D([0], [0], color=EXCH, lw=6)]
    fig.legend(handles, ["cumulative EcoSIM source", "change of what is in the segment", "difference: net transport in (+) or out (−)"],
               loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig, out
