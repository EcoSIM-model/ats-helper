"""Figures of the ATS-EcoSIM microbial report.

Colour follows the data-viz skill: the eight categorical slots in their fixed order for the functional groups (the same slot for the
same group in every figure; anaerobic groups are dashed, so the colour is not the only channel), ink for the two group totals,
blue and red (the diverging pair) for "EcoSIM adds the species to the water" (production, blue) and "EcoSIM takes it out" (consumption,
red), a blue ramp for magnitudes and a blue-grey-red ramp for other signed quantities (temperature, vertical water flux). Orange, aqua, yellow and magenta are below 3:1 on the page colour:
every line is in a legend and every figure has its numbers in a table.
"""
import numpy as np
import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm, SymLogNorm, TwoSlopeNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from .data import BASIS, ELEMENTS, LABEL, POOLS, COMPLEXES  # noqa: E402

SURF, INK, INK2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SER = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
PROD, PROD_D = "#338ced", "#1b64be"           # EcoSIM puts the species into the water (production): fill, line
CONS, CONS_D = "#ec4647", "#b32425"           # EcoSIM takes it out of the water (consumption)
SRC, STORE, EXCH = INK, "#00b894", "#f47230"   # budget: cumulative source, change of what is dissolved in the column, the rest
CM_SEQ = LinearSegmentedColormap.from_list("seq", ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#1b64be", "#0e3d7e"])
CM_ORANGE = LinearSegmentedColormap.from_list("orange_seq", ["#fbe0d2", "#f6b999", "#f08e5f", "#eb6834", "#c24f22", "#913a18", "#63280f"])
CM_DIV = LinearSegmentedColormap.from_list("div", ["#0f4a96", "#338ced", "#9dc8f7", "#efefef", "#f5b3b3", "#ec4647", "#a31f20"])
CM_SRC = CM_DIV.reversed()          # net sources: production (positive) blue, consumption (negative) red
TIME_RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#1b64be", "#0e3d7e"]      # early -> late

plt.rcParams.update({
    "figure.facecolor": SURF, "savefig.facecolor": SURF, "axes.facecolor": SURF, "text.color": INK,
    "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": AXIS, "axes.linewidth": 0.8,
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.titleweight": "semibold", "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "legend.fontsize": 8.5,
    "font.family": "DejaVu Sans", "lines.linewidth": 1.8, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
})

XLAB = "time (days)"


def style(ax, grid="y"):
    ax.set_axisbelow(True)
    if grid:
        ax.grid(True, axis=grid, color=GRID, lw=0.6)
    ax.tick_params(length=3, width=0.6, color=AXIS)


def pos(x):
    x = np.asarray(x, float)
    return np.where(x > 0, x, np.nan)


def mathlabel(text):
    """Group names carry N2: draw the subscript."""
    return text.replace("N2-", "N$_2$-")


def fmt(v, digits=3):
    """A number for a label: plain, with thousands separators, or scientific."""
    if v == 0 or not np.isfinite(v):
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-2:
        return f"{v:.2e}"
    if a >= 100:
        return f"{v:,.0f}"
    return f"{v:.{digits}g}"


def _depth_time(ax, m, days, field, cmap, norm, title, label, zmax=None):
    """Depth (down) against time of a [time, layer] field."""
    dx = np.concatenate([[days[0]], 0.5 * (days[1:] + days[:-1]), [days[-1]]])
    im = ax.pcolormesh(dx, m.top, field.T, cmap=cmap, norm=norm, shading="flat", rasterized=True)
    ax.set_ylim(min(zmax or m.total_depth, m.total_depth), 0)
    ax.set_xlabel(XLAB)
    ax.set_title(title)
    cb = plt.colorbar(im, ax=ax, pad=0.02)
    cb.set_label(label)
    cb.outline.set_visible(False)
    if isinstance(norm, SymLogNorm):
        _sym_colorbar(cb, norm)
    style(ax, "")
    return im


def _lognorm(field, decades=6.0):
    f = np.asarray(field, float)
    vmax = np.nanmax(f) if np.isfinite(f).any() else 1.0
    if not vmax > 0:
        vmax = 1.0
    return LogNorm(vmin=vmax * 10 ** -decades, vmax=vmax, clip=True)


def _symnorm(field, decades=5.0, pct=99.5):
    f = np.abs(np.asarray(field, float))
    top = np.nanpercentile(f, pct) if np.isfinite(f).any() else 1.0
    if not top > 0:
        top = np.nanmax(f) if np.nanmax(f) > 0 else 1.0
    return SymLogNorm(linthresh=top * 10 ** -decades, linscale=0.6, vmin=-top, vmax=top, base=10, clip=True)


def _sym_ticks(top, lin, per_side=4):
    """Ticks of a symmetric log scale: 0 and +-10^k from the linear threshold to the largest value (at most `per_side` a side)."""
    kmin, kmax = int(np.ceil(np.log10(lin))), int(np.floor(np.log10(top)))
    ks = list(range(kmin, kmax + 1)) or [kmax]
    step = max(1, int(np.ceil(len(ks) / per_side)))
    ks = ks[::-1][::step][::-1]
    p = [10.0 ** k for k in ks]
    return sorted([-v for v in p] + [0.0] + p)


def _sym_label(v, _=None):
    if v == 0:
        return "0"
    return ("−" if v < 0 else "") + "10$^{%d}$" % int(round(np.log10(abs(v))))


def _symlog_axis(ax, scale, y=None):
    """Symmetric log y axis, linear within 1e-3 of the largest value, with ticks at 0 and powers of ten; with the data `y` the limits
    fit it (a side without data keeps a sliver)."""
    lin = max(scale * 1e-3, 1e-30)
    ax.set_yscale("symlog", linthresh=lin, linscale=0.6)
    ticks = _sym_ticks(scale, lin)
    if y is not None and np.isfinite(y).any():
        lo, hi = float(np.nanmin(y)), float(np.nanmax(y))
        bottom = lo * 1.5 if lo < 0 else -0.6 * lin
        top = hi * 1.5 if hi > 0 else 0.6 * lin
        ticks = [t for t in ticks if bottom <= t <= top]
        ax.set_ylim(bottom, top)
    ax.set_yticks(ticks)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(_sym_label))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def _sym_colorbar(cb, norm):
    cb.set_ticks(_sym_ticks(norm.vmax, norm.linthresh))
    cb.ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(_sym_label))
    cb.ax.minorticks_off()


# ---------------------------------------------------------------------------------------------------------------------
# environment
# ---------------------------------------------------------------------------------------------------------------------
def environment(m, zmax=None):
    T = m.f("temperature") - 273.15
    theta = m.f("saturation_liquid") * m.f("porosity")
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 3.7))
    lim = max(abs(np.nanmin(T)), abs(np.nanmax(T)), 1.0)
    _depth_time(axes[0], m, m.days, T, CM_DIV, TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim), "Temperature", "°C", zmax)
    _depth_time(axes[1], m, m.days, theta, CM_SEQ, matplotlib.colors.Normalize(vmin=0, vmax=float(np.nanmax(theta))),
                "Liquid water content", "m³ m⁻³", zmax)
    axes[0].set_ylabel("depth [m]")
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------------------------------------------------
# biomass
# ---------------------------------------------------------------------------------------------------------------------
def biomass_totals(m, figsize=(12.5, 3.5), line_labels=True, legend_top_right=False):
    """Heterotroph and autotroph mass of the column: C, N and P against time. `line_labels`: names written at the ends of the lines;
    `legend_top_right`: one legend at the top right of the figure, above the panels, instead of one in the first panel."""
    fig, axes = plt.subplots(1, 3, figsize=figsize)
    for e, ax in enumerate(axes):
        h, a = m.heter_total(e), m.autor_total(e)
        ax.plot(m.days, h, color=INK, lw=2.2, label="heterotrophs")
        ax.plot(m.days, a, color=INK2, lw=2.0, ls=(0, (5, 2)), label="autotrophs")
        ax.set_ylim(bottom=0)
        ax.set_xlabel(XLAB)
        ax.set_ylabel(f"{ELEMENTS[e]} in biomass [g {ELEMENTS[e]} m⁻²]")
        ax.set_title(f"{['Carbon', 'Nitrogen', 'Phosphorus'][e]}", loc="left" if legend_top_right else "center")
        if line_labels:
            ax.annotate("heterotrophs", (m.days[-1], h[-1]), xytext=(-4, 7), textcoords="offset points", ha="right", color=INK, fontsize=8.5)
            ax.annotate("autotrophs", (m.days[-1], a[-1]), xytext=(-4, 7), textcoords="offset points", ha="right", color=INK2, fontsize=8.5)
        style(ax)
    if legend_top_right:
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper right", ncol=2, frameon=False, fontsize=10)
    else:
        axes[0].legend(loc="upper left")
        fig.tight_layout()
    return fig


def _group_figure(m, kind):
    groups = m.heter_groups if kind == "H" else m.autor_groups
    by = m.heter_by_group if kind == "H" else m.autor_by_group
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.3))
    zero = []
    for e, ax in enumerate(axes):
        arr = by(e)
        top, bottom = 0.0, np.inf
        for j, (name, _, anaer) in enumerate(groups):
            y = arr[j]
            if not (y > 0).any() or y.max() <= 0:
                if e == 0:
                    zero.append(name)
                continue
            # all solid; a thinner, later line is drawn on top so two curves that coincide both show
            ax.plot(m.days, pos(y), color=SER[j % 8], lw=3.4 - 0.27 * j, zorder=3 + j)
            top = max(top, y.max())
            bottom = min(bottom, y[y > 0].min())
        ax.set_yscale("log")
        if top > 0:
            ax.set_ylim(max(bottom * 0.7, top * 1e-6), top * 2.0)
        ax.set_xlabel(XLAB)
        ax.set_ylabel(f"{ELEMENTS[e]} [g {ELEMENTS[e]} m⁻²]")
        ax.set_title(["Carbon", "Nitrogen", "Phosphorus"][e])
        style(ax)
    handles = [Line2D([0], [0], color=SER[j % 8], lw=2.6) for j in range(len(groups))]
    labels = [mathlabel(n) + (" (zero throughout)" if n in zero else "") for n, _, _ in groups]
    fig.tight_layout(rect=(0, 0, 0.80, 1))
    fig.legend(handles, labels, loc="center left", bbox_to_anchor=(0.805, 0.5), fontsize=9, title="functional group", title_fontsize=9)
    return fig, zero


def heter_groups(m):
    return _group_figure(m, "H")


def autor_groups(m):
    return _group_figure(m, "A")


def stoichiometry(m):
    """C:N and C:P (mass ratios) of the two totals."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
    for ax, e, name in ((axes[0], 1, "C:N"), (axes[1], 2, "C:P")):
        for tot, col, ls, lab in ((m.heter_total, INK, "-", "heterotrophs"), (m.autor_total, INK2, (0, (5, 2)), "autotrophs")):
            c, x = tot(0), tot(e)
            ax.plot(m.days, np.where(x > 0, c / np.where(x > 0, x, 1), np.nan), color=col, ls=ls, lw=2.0, label=lab)
        ax.set_xlabel(XLAB)
        ax.set_ylabel(f"{name} (mass)")
        style(ax)
    axes[0].legend()
    fig.tight_layout()
    return fig


def heter_structure(m):
    """Heterotroph carbon by biomass pool and by substrate complex."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.6))
    pool, cplx = m.heter_by_pool(0), m.heter_by_complex(0)
    for j, nm in enumerate(POOLS):
        axes[0].plot(m.days, pos(pool[j]), color=SER[j], label=nm + ("" if pool[j].max() > 0 else " (zero)"))
    for j, nm in enumerate(COMPLEXES):
        axes[1].plot(m.days, pos(cplx[j]), color=SER[j], label=nm + ("" if cplx[j].max() > 0 else " (zero throughout)"))
    axes[0].set_title("Heterotroph carbon by pool")
    axes[1].set_title("Heterotroph carbon by substrate complex")
    for ax in axes:
        ax.set_yscale("log")
        ax.set_xlabel(XLAB)
        ax.set_ylabel("C [g C m⁻²]")
        ax.legend(fontsize=8)
        style(ax)
    fig.tight_layout()
    return fig


def biomass_depth_time(m, zmax=None):
    """Where the biomass sits: carbon per m3 of soil."""
    h = m.heter_layers(0) / m.dz
    a = m.autor_layers(0) / m.dz
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 3.8))
    top = max(np.nanmax(h), np.nanmax(a))
    nrm = LogNorm(vmin=top * 1e-5, vmax=top, clip=True)
    _depth_time(axes[0], m, m.days, h, CM_SEQ, nrm, "Heterotrophs", "g C m⁻³ of soil", zmax)
    _depth_time(axes[1], m, m.days, a, CM_ORANGE, nrm, "Autotrophs", "g C m⁻³ of soil", zmax)
    axes[0].set_ylabel("depth [m]")
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------------------------------------------------
# production and consumption
# ---------------------------------------------------------------------------------------------------------------------
def species_figure(m, sp, zmax=None):
    """One species: its net source per day (production blue above zero, consumption red below, symmetric log axis), the cumulative
    net source, and the net source of every layer against depth and time. In EcoSIM's mass unit (see BASIS)."""
    ser = m.source_series(sp)
    k = m.mw[sp] * 86400.0                                          # mol m-2 s-1 -> g m-2 d-1
    xc = 0.5 * (ser["edges"][1:] + ser["edges"][:-1])
    y = ser["mean"] * k
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.8), gridspec_kw={"width_ratios": [1.15, 1, 1.25]})
    ax = axes[0]
    ax.fill_between(xc, 0, np.where(y > 0, y, 0), color=PROD, alpha=0.35, lw=0)
    ax.fill_between(xc, 0, np.where(y < 0, y, 0), color=CONS, alpha=0.35, lw=0)
    ax.plot(xc, np.where(y > 0, y, np.nan), color=PROD_D, lw=1.3)
    ax.plot(xc, np.where(y < 0, y, np.nan), color=CONS_D, lw=1.3)
    scale = float(np.nanmax(np.abs(y))) or 1.0
    _symlog_axis(ax, scale, y)
    ax.axhline(0, color=INK2, lw=0.9)
    ax.set_title(f"{LABEL[sp]}: net source per day")
    ax.set_ylabel(f"{BASIS[sp]} m⁻² d⁻¹ (symmetric log axis)")
    ax.set_xlabel(XLAB)
    ax.text(0.99, 0.97, "production ↑", transform=ax.transAxes, ha="right", va="top", color=PROD_D, fontsize=9, fontweight="semibold")
    ax.text(0.99, 0.03, "consumption ↓", transform=ax.transAxes, ha="right", va="bottom", color=CONS_D, fontsize=9, fontweight="semibold")
    style(ax)
    ax = axes[1]
    cum = ser["cum"] * m.mw[sp]
    ax.fill_between(ser["cum_t"], 0, cum, where=cum >= 0, color=PROD, alpha=0.25, lw=0, interpolate=True)
    ax.fill_between(ser["cum_t"], 0, cum, where=cum <= 0, color=CONS, alpha=0.25, lw=0, interpolate=True)
    ax.plot(ser["cum_t"], cum, color=INK, lw=1.6)
    ax.axhline(0, color=INK2, lw=0.9)
    ax.set_title("cumulative")
    ax.set_ylabel(f"{BASIS[sp]} m⁻²")
    ax.set_xlabel(XLAB)
    ax.annotate(f"{fmt(cum[-1])} {BASIS[sp]} m⁻²", (ser["cum_t"][-1], cum[-1]), xytext=(-4, 8),
                textcoords="offset points", ha="right", color=INK, fontsize=9)
    style(ax)
    f = m.source_density(sp) * m.mw[sp] * 86400.0                   # g m-3 d-1 in each layer (instantaneous, daily snapshots)
    if np.nanmax(np.abs(f)) > 0:
        _depth_time(axes[2], m, m.days, f, CM_SRC, _symnorm(f), "in each layer", f"{BASIS[sp]} m⁻³ d⁻¹", zmax)
    axes[2].set_ylabel("depth [m]")
    fig.tight_layout()
    return fig


def water_flux(m, zmax=None):
    """Vertical Darcy velocity: depth-time map and the velocity in three layers."""
    q = m.f("darcy_velocity.z") * 86400.0 * 1000.0                   # mm d-1, positive up
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 3.8), gridspec_kw={"width_ratios": [1.15, 1]})
    _depth_time(axes[0], m, m.days, q, CM_DIV, _symnorm(q, decades=4), "Vertical Darcy velocity (positive = upward)", "mm d⁻¹", zmax)
    axes[0].set_ylabel("depth [m]")
    top = float(np.nanmax(np.abs(q))) or 1.0
    for j, L in enumerate(sorted({0, m.nL // 2, m.nL - 1})):
        axes[1].plot(m.days, q[:, L], color=SER[j], lw=1.5, label=f"layer {L + 1} ({m.depth[L]:.2f} m)")
    _symlog_axis(axes[1], top, q[:, sorted({0, m.nL // 2, m.nL - 1})])
    axes[1].axhline(0, color=AXIS, lw=0.8)
    axes[1].set_xlabel(XLAB)
    axes[1].set_ylabel("mm d⁻¹ (symmetric log axis)")
    axes[1].legend(loc="upper left")
    style(axes[1])
    fig.tight_layout()
    return fig


def conc_maps(m, species, ncol=3, zmax=None, profiles=None):
    """Depth-time maps of the concentration in the water of each species [g (EcoSIM basis) m-3 = mg L-1]; with `profiles` (a list of
    snapshot indices) a second row of concentration profiles."""
    n = len(species)
    nrow = int(np.ceil(n / ncol)) * (2 if profiles is not None else 1)
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.7 * ncol + 0.6, 3.6 * nrow), squeeze=False)
    for j, s in enumerate(species):
        f = m.concentration(s)
        r, c = (j // ncol) * (2 if profiles is not None else 1), j % ncol
        ax = axes[r, c]
        _depth_time(ax, m, m.days, f, CM_SEQ, _lognorm(f, 6), f"{LABEL[s]} in the water", f"{BASIS[s]} m⁻³ water", zmax)
        if c == 0:
            ax.set_ylabel("depth [m]")
        if profiles is not None:
            ax2 = axes[r + 1, c]
            ramp = LinearSegmentedColormap.from_list("t", TIME_RAMP)
            for q, idx in enumerate(profiles):
                ax2.plot(pos(f[idx]), m.depth, color=ramp(q / max(len(profiles) - 1, 1)), lw=1.6,
                         label=f"day {m.days[idx]:.0f}")
            ax2.set_xscale("log")
            ax2.set_ylim(min(zmax or m.total_depth, m.total_depth), 0)
            ax2.set_xlabel(f"{LABEL[s]} [{BASIS[s]} m⁻³ water]")
            if c == 0:
                ax2.set_ylabel("depth [m]")
                ax2.legend(fontsize=7.5, ncol=2)
            style(ax2, "x")
    for k in range(n, int(np.ceil(n / ncol)) * ncol):
        axes[(k // ncol) * (2 if profiles is not None else 1), k % ncol].axis("off")
        if profiles is not None:
            axes[(k // ncol) * 2 + 1, k % ncol].axis("off")
    fig.tight_layout()
    return fig


def budget_grid(m, species):
    """For each species: cumulative EcoSIM source, change of what is dissolved in the column, and the difference (what the transport
    exchanged with the outside, or the transport solver's non-negativity floor added)."""
    n = len(species)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.4 * ncol, 2.9 * nrow), squeeze=False)
    out = {}
    for ax, s in zip(axes.ravel(), species):
        ser = m.source_series(s)
        inv = m.inventory(s).sum(1)
        d_inv = inv - inv[0]
        cum_at = np.interp(m.days, ser["cum_t"], ser["cum"])
        exch = d_inv - cum_at
        ax.plot(ser["cum_t"], ser["cum"], color=SRC, label="cumulative EcoSIM source")
        ax.plot(m.days, d_inv, color=STORE, label="change of what is in the column")
        ax.plot(m.days, exch, color=EXCH, ls=(0, (4, 2)), label="difference: exchange with the outside")
        ax.axhline(0, color=AXIS, lw=0.8)
        ax.set_title(f"{LABEL[s]}  [mol m⁻²]")
        ax.set_xlabel(XLAB)
        style(ax)
        out[s] = (float(d_inv[-1]), float(ser["cum"][-1]), float(exch[-1]))
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    handles = [Line2D([0], [0], color=SRC, lw=2), Line2D([0], [0], color=STORE, lw=2), Line2D([0], [0], color=EXCH, lw=2, ls=(0, (4, 2)))]
    fig.legend(handles, ["cumulative EcoSIM source", "change of what is in the column", "difference: exchange with the outside"],
               loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig, out
