"""Figures of the geochemistry report. One palette for the runs (blue, orange, aqua: the data-viz skill's first three categorical
slots, validated on the adjacent and all-pairs colour-blind and normal-vision floors; orange and aqua are below 3:1 on the page
colour, so lines are labelled and every figure has its numbers in a table), a blue ramp for sequential and ordered series, and a
blue-grey-red ramp for signed differences."""
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm  # noqa: E402

SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
RUN_COLORS = ["#257de0", "#f47230", "#00b894"]
RUN_LW = [2.8, 1.8, 1.8]
RUN_LS = ["-", "--", ":"]
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#1b64be", "#0e3d7e"]
DIV = ["#0f4a96", "#338ced", "#9dc8f7", "#efefef", "#f5b3b3", "#ec4647", "#a31f20"]
DEPTH_RAMP = ["#0e3d7e", "#1b64be", "#519ced", "#9dc8f7"]          # darkest = shallowest
CM_SEQ = LinearSegmentedColormap.from_list("seq", SEQ)
CM_DIV = LinearSegmentedColormap.from_list("div", DIV)

plt.rcParams.update({
    "figure.facecolor": SURF, "savefig.facecolor": SURF, "axes.facecolor": SURF, "text.color": INK,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "semibold", "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "font.family": "DejaVu Sans",
})


def _style(ax, grid="both"):
    ax.set_axisbelow(True)
    if grid:
        ax.grid(True, axis=grid, color=GRID, lw=0.6)
    ax.tick_params(length=3, width=0.6, color=AXIS)


def _spread(ys, lo, hi, gap):
    """Direct-label positions: sorted, pushed apart by `gap`, kept inside [lo, hi]."""
    order = np.argsort(ys)
    out = np.array(ys, float)
    prev = -np.inf
    for i in order:
        out[i] = max(out[i], prev + gap)
        prev = out[i]
    over = out.max() - hi
    if over > 0:
        out -= over
    return np.maximum(out, lo)


def _grid(n, ncols=3, h=3.4, w=4.6):
    nrows = int(np.ceil(n / ncols))
    fig, ax = plt.subplots(nrows, min(n, ncols), figsize=(w * min(n, ncols), h * nrows), squeeze=False)
    for a in ax.ravel()[n:]:
        a.axis("off")
    return fig, ax.ravel()


def pick_layers(geom, targets=(0.0, 1.0, 4.0, None)):
    """Four layers to represent the depth range: the top one, the ones nearest 1 m and 4 m, and the deepest."""
    d = geom.layer_depth()
    chosen = []
    for t in targets:
        i = int(np.argmin(np.abs(d - (d.max() if t is None else t))))
        if i not in [c for c, _ in chosen]:
            chosen.append((i, d[i]))
    return [(f"{x:.2g} m" + (" (top)" if i == 0 else ""), i) for i, x in chosen]


def _legend_runs(ax, runs, loc="best"):
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0], [0], color=RUN_COLORS[i], lw=RUN_LW[i], ls=RUN_LS[i], label=r.label) for i, r in enumerate(runs)],
              loc=loc, fontsize=8.5)


def _positive_log(arrs):
    v = np.concatenate([np.asarray(a, float).ravel() for a in arrs])
    v = v[np.isfinite(v) & (v > 0)]
    return v.size > 0 and v.max() / v.min() > 1e3


# ---------------------------------------------------------------------------------------------------------------------------
def ph_time_profile(runs, rows, win_days):
    """Left: pH over time by depth (primary run), comparison runs on the top layer; right: pH profiles at three times."""
    p = runs[0]
    geom = p.geometry()
    ph = geom.by_layer(p.ph(rows[0]))                               # [time, layer]
    layers = pick_layers(geom)
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.2), gridspec_kw={"width_ratios": [1.35, 1]})
    a = ax[0]
    ends, labels, colors = [], [], []
    for (lab, i), col in zip(layers, DEPTH_RAMP):
        a.plot(win_days, ph[:, i], color=col, lw=2.2)
        ends.append(ph[~np.isnan(ph[:, i]), i][-1] if np.any(~np.isnan(ph[:, i])) else np.nan)
        labels.append(lab)
        colors.append(col)
    for k, r in enumerate(runs[1:], 1):
        if r.has_ph:
            y = geom.by_layer(r.ph(rows[k]))[:, 0]
            a.plot(win_days, y, color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k])
            ends.append(y[~np.isnan(y)][-1] if np.any(~np.isnan(y)) else np.nan)
            labels.append(f"{r.label}, top layer")
            colors.append(RUN_COLORS[k])
        elif r.constant_ph() is not None:
            c = r.constant_ph()
            a.plot(win_days, np.full_like(win_days, c), color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k])
            ends.append(c)
            labels.append(f"{r.label}: EcoSIM pH fixed {c:g}")
            colors.append(RUN_COLORS[k])
    ok = [i for i, e in enumerate(ends) if np.isfinite(e)]
    if ok:
        lo, hi = np.nanmin(ends), np.nanmax(ends)
        gap = max(0.05 * (hi - lo), 0.03)
        pos = _spread([ends[i] for i in ok], lo - gap, hi + gap, gap)
        for j, i in enumerate(ok):
            a.annotate(labels[i], (win_days[-1], pos[j]), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8.5, color=INK)
    a.set_xlim(win_days[0], win_days[-1] * 1.0 + 0.0)
    a.set_xlim(win_days[0], win_days[0] + (win_days[-1] - win_days[0]) * 1.4)
    a.set_xticks(np.linspace(win_days[0], win_days[-1], 6).round(0))
    a.spines["bottom"].set_bounds(win_days[0], win_days[-1])
    a.set_xlabel("day")
    a.set_ylabel("pH")
    a.set_title(f"pH over time ({p.label}, median of each layer)")
    _style(a, "y")
    b = ax[1]
    depth = geom.layer_depth()
    nt = ph.shape[0]
    first = int(np.argmax(np.any(~np.isnan(ph), axis=1)))
    for t, col in ((first, "#9dc8f7"), (nt // 2, "#338ced"), (nt - 1, "#0e3d7e")):
        b.plot(ph[t], depth, color=col, lw=2.2, label=f"day {win_days[t]:.0f}")
        if geom.ncol > 1:
            lo, hi = geom.layer_range(p.ph([rows[0][t]])[0])
            b.fill_betweenx(depth, lo, hi, color=col, alpha=0.18, lw=0)
    for k, r in enumerate(runs[1:], 1):
        if r.has_ph:
            b.plot(geom.by_layer(r.ph([rows[k][-1]])[0]), depth, color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k], label=f"{r.label}, last")
        elif r.constant_ph() is not None:
            b.axvline(r.constant_ph(), color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k], label=f"{r.label} (fixed)")
    b.invert_yaxis()
    b.set_xlabel("pH")
    b.set_ylabel("depth (m)")
    b.set_title("pH profile" + (" (band: lowest to highest column)" if geom.ncol > 1 else ""))
    b.legend(fontsize=8.5, loc="best")
    _style(b)
    return fig


def species_profiles(runs, rows, series, names, win_days):
    """Profile of each series (layer median over the columns) at the first and last time, every run."""
    geom = runs[0].geometry()
    depth = geom.layer_depth()
    fig, axs = _grid(len(names))
    for a, name in zip(axs, names):
        vals = []
        for k, r in enumerate(runs):
            arr = series[k].get(name)
            if arr is None:
                continue
            prof = geom.by_layer(arr)
            vals.append(prof)
            a.plot(prof[0], depth, color=RUN_COLORS[k], lw=1.2, ls=":")
            a.plot(prof[-1], depth, color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k] if k else "-")
        if vals and _positive_log(vals):
            a.set_xscale("log")
        a.invert_yaxis()
        a.set_title(name, fontsize=10)
        a.set_xlabel("mol/L")
        a.set_ylabel("depth (m)")
        _style(a)
    axs[0].plot([], [], color=MUTED, ls=":", lw=1.2, label=f"day {win_days[0]:.0f} (same colours)")
    axs[0].plot([], [], color=MUTED, lw=2, label=f"day {win_days[-1]:.0f}")
    axs[0].legend(fontsize=8, loc="best")
    fig.subplots_adjust(hspace=0.42, wspace=0.3)
    return fig


def species_time(runs, series, names, win_days):
    """Concentration in the top layer over time, every run."""
    geom = runs[0].geometry()
    fig, axs = _grid(len(names))
    for a, name in zip(axs, names):
        vals = []
        for k, r in enumerate(runs):
            arr = series[k].get(name)
            if arr is None:
                continue
            y = geom.by_layer(arr)[:, 0]
            vals.append(y)
            a.plot(win_days, y, color=RUN_COLORS[k], lw=RUN_LW[k], ls=RUN_LS[k] if k else "-")
        if vals and _positive_log(vals):
            a.set_yscale("log")
        a.set_title(name + " (top layer)", fontsize=10)
        a.set_xlabel("day")
        a.set_ylabel("mol/L")
        a.set_xlim(win_days[0], win_days[-1])
        _style(a)
    _legend_runs(axs[0], runs)
    fig.subplots_adjust(hspace=0.42, wspace=0.3)
    return fig


def maps(geom, panels, ymax=None, ncols=2):
    """Panels on the (x, depth) plane. Each panel: dict(title, values, kind 'seq'|'div', label, vmin, vmax)."""
    n = len(panels)
    nrows = int(np.ceil(n / ncols))
    fig, ax = plt.subplots(nrows, min(n, ncols), figsize=(6.6 * min(n, ncols), 3.9 * nrows), squeeze=False)
    xs = np.concatenate([p[:, 0] for p in geom.polys])
    ymax = ymax or float(geom.depth.max()) * 1.05
    for a, pn in zip(ax.ravel(), panels):
        v = np.asarray(pn["values"], float)
        pc = PolyCollection(geom.polys, array=v, edgecolors="none", cmap=CM_DIV if pn.get("kind") == "div" else CM_SEQ)
        if pn.get("kind") == "div":
            lim = max(np.nanmax(np.abs(v)), 1e-12)
            pc.set_norm(TwoSlopeNorm(0.0, -lim, lim))
        else:
            pc.set_clim(pn.get("vmin", np.nanmin(v)), pn.get("vmax", np.nanmax(v)))
        a.add_collection(pc)
        a.set_xlim(xs.min(), xs.max())
        a.set_ylim(ymax, 0)
        a.set_title(pn["title"], fontsize=10)
        a.set_xlabel("distance along the slope x (m)")
        a.set_ylabel("depth below the surface (m)")
        cb = fig.colorbar(pc, ax=a, fraction=0.035, pad=0.02)
        cb.set_label(pn.get("label", ""), fontsize=8.5, color=INK2)
        cb.outline.set_edgecolor(GRID)
        a.grid(False)
    for a in ax.ravel()[n:]:
        a.axis("off")
    fig.subplots_adjust(hspace=0.45, wspace=0.28)
    return fig


def mineral_changes(run, rows, names):
    """Change of the volume fraction of each mineral from the first to the last time, by depth."""
    geom = run.geometry()
    depth = geom.layer_depth()
    fig, axs = _grid(len(names), ncols=min(len(names), 4), h=3.8, w=3.9)
    for a, m in zip(axs, names):
        v = run.f(f"mineral_volume_fractions.{m}", [rows[0], rows[-1]])
        d = (v[1] - v[0]) * 1e6
        a.plot(geom.by_layer(d), depth, color=RUN_COLORS[0], lw=2.4)
        if geom.ncol > 1:
            lo, hi = geom.layer_range(d)
            a.fill_betweenx(depth, lo, hi, color=RUN_COLORS[0], alpha=0.18, lw=0)
        a.axvline(0, color=MUTED, lw=0.8)
        a.invert_yaxis()
        a.set_title(f"{m}\nchange in volume fraction (x1e-6)", fontsize=9.5)
        a.set_ylabel("depth (m)")
        _style(a)
    fig.subplots_adjust(wspace=0.35)
    return fig


def biomass_time(runs, rows, win_days, quantities):
    """Per-column mean carbon biomass over time (and the share in the top layers), every run that has it."""
    fig, axs = _grid(len(quantities), ncols=len(quantities), h=3.6, w=5.0)
    for a, (title, key) in zip(axs, quantities):
        for k, r in enumerate(runs):
            if not r.has_microbes:
                continue
            geom = r.geometry()
            c = r.carbon_biomass(key, rows[k])
            y = geom.per_column(c).mean(axis=1) if geom.ncol > 1 else c.sum(1)
            a.plot(win_days, y, color=RUN_COLORS[k], lw=RUN_LW[k] if k else 3.0, ls=RUN_LS[k] if k else "-")
        a.set_title(title, fontsize=10)
        a.set_xlabel("day")
        a.set_ylabel("g C m-2")
        a.set_xlim(win_days[0], win_days[-1])
        _style(a)
    _legend_runs(axs[0], [r for r in runs], loc="best")
    fig.subplots_adjust(wspace=0.3)
    return fig


def flux_time(runs, names, max_day, titles):
    """Cumulative EcoSIM source of each species (mol, domain total) over time, every run that has observations."""
    fig, axs = _grid(len(names))
    for a, name in zip(axs, names):
        for k, r in enumerate(runs):
            s = r.sources()
            if s is None or name not in s[1]:
                continue
            d, rate = s[0], s[1][name]
            m = d <= max_day + 1e-6
            cum = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(d) * 86400.0)])
            a.plot(d[m], cum[m], color=RUN_COLORS[k], lw=RUN_LW[k] if k else 3.0, ls=RUN_LS[k] if k else "-")
        a.set_title(titles.get(name, name), fontsize=10)
        a.set_xlabel("day")
        a.set_ylabel("mol")
        a.set_xlim(0, max_day)
        _style(a)
    _legend_runs(axs[0], runs)
    fig.subplots_adjust(hspace=0.42, wspace=0.3)
    return fig


def relative_bars(items, title, xlabel):
    """Signed relative differences (%), one bar each, sorted; blue below zero, red above."""
    names = sorted(items, key=lambda k: items[k])
    vals = [items[k] for k in names]
    fig, a = plt.subplots(figsize=(8.2, 0.42 * len(names) + 1.6))
    a.barh(names, vals, color=[DIV[1] if v < 0 else DIV[5] for v in vals], height=0.62)
    a.axvline(0, color=INK2, lw=1)
    for y, v in enumerate(vals):
        a.annotate(f"{v:+.2f} %", (v, y), xytext=(4 if v >= 0 else -4, 0), textcoords="offset points",
                   ha="left" if v >= 0 else "right", va="center", fontsize=8.5, color=INK)
    lim = max(abs(v) for v in vals) * 1.35 if vals else 1
    a.set_xlim(-lim, lim)
    a.set_xlabel(xlabel)
    a.set_title(title)
    _style(a, "x")
    a.grid(False, axis="y")
    return fig
