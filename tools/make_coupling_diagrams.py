#!/usr/bin/env python3
"""Draw the schematic diagrams of the ATS-EcoSIM coupling (docs/figures), sized for a 16:10 slide.

Writes, as PNG and SVG:
  ats_ecosim_coupling           flow, energy and transport in ATS linked to EcoSIM (no geochemistry)
  ats_ecosim_alquimia_coupling  the same with the Alquimia (PFLOTRAN) chemistry PK integrated
  ats_ecosim_coupling_overview    slide version: water, heat and solutes, which code computes each; blank space for the two logos

The figures are 13.33 in wide with text of 10 pt or more, so that a slide that fills the width keeps the text legible.
They describe the PK tree and the fields exchanged in the cases of this repository (cases/microbe_bgc_column and the other
EcoSIM cases for the first; cases/mancos_weathering_column and _hillslope for the second); see
docs/ats_ecosim_geochemistry_network_example.md for the step-by-step description.
Usage: python3 tools/make_coupling_diagrams.py [--out docs/figures]
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

INK = "#111827"
MUTED = "#4b5563"
COL = {  # edge, fill
    "flow": ("#1d4ed8", "#dbeafe"),
    "energy": ("#c2410c", "#ffedd5"),
    "transport": ("#0f766e", "#ccfbf1"),
    "chem": ("#7e22ce", "#f3e8ff"),
    "eco": ("#15803d", "#dcfce7"),
    "forcing": ("#374151", "#f3f4f6"),
}
W = 13.33                  # figure width [in]
ATS = (0.15, 4.95)         # ATS container
ECO = (8.55, 13.18)        # EcoSIM container
BOX = (0.80, 4.80)         # PK boxes inside ATS (the left margin carries the flow -> transport line)
EBOX = (8.70, 13.03)       # boxes inside EcoSIM
MID = (ATS[1] + ECO[0]) / 2
ROW_H, ROW_GAP = 1.10, 0.28

T_SIZE, B_SIZE, L_SIZE = 11.5, 10.0, 10.0   # box title, box body, arrow label (pt)


def box(ax, x0, x1, y0, y1, kind, title, body="", lw=1.8):
    ec, fc = COL[kind]
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.1", fc=fc, ec=ec,
                                lw=lw, zorder=2))
    ax.text(x0 + 0.12, y1 - 0.09, title, ha="left", va="top", fontsize=T_SIZE, fontweight="bold", color=ec, zorder=3)
    if body:
        ax.text(x0 + 0.12, y1 - 0.42, body, ha="left", va="top", fontsize=B_SIZE, color=INK, linespacing=1.3, zorder=3)


def container(ax, x0, x1, y0, y1, kind, title):
    ec, fc = COL[kind]
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.16", fc=fc, ec="none",
                                alpha=0.35, zorder=0))
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=0.16", fc="none", ec=ec,
                                lw=2.6, zorder=1))
    ax.text(x0 + 0.14, y1 - 0.08, title, ha="left", va="top", fontsize=12.5, fontweight="bold", color=ec, zorder=3)


def arrow(ax, p0, p1, color, lw=2.0, both=False):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="<|-|>" if both else "-|>", mutation_scale=14, lw=lw, color=color,
                                 zorder=4, shrinkA=0, shrinkB=0))


def label(ax, x, y, text, ha="center", va="bottom", size=L_SIZE, color=INK, rotation=0, style="normal"):
    ax.text(x, y, text, ha=ha, va=va, fontsize=size, color=color, rotation=rotation, linespacing=1.25, fontstyle=style,
            zorder=5)


def exchange(ax, y0, y1, kind, to_eco, from_eco):
    """Two arrows across the gap of one row: ATS -> EcoSIM above, EcoSIM -> ATS below, each with its label."""
    c = COL[kind][0]
    ya, yb = y1 - 0.45, y0 + 0.45
    arrow(ax, (ATS[1] - 0.2, ya), (ECO[0] + 0.2, ya), c)
    label(ax, MID, ya + 0.06, to_eco, va="bottom")
    arrow(ax, (ECO[0] + 0.2, yb), (ATS[1] - 0.2, yb), c)
    label(ax, MID, yb - 0.06, from_eco, va="top")


def build(with_chem):
    c0 = 2.33 if with_chem else 0.95                       # bottom of the transport row
    rowC = (c0, c0 + ROW_H)
    rowB = (rowC[1] + ROW_GAP, rowC[1] + ROW_GAP + ROW_H)
    rowA = (rowB[1] + ROW_GAP, rowB[1] + ROW_GAP + ROW_H)
    rowD = (0.95, 0.95 + ROW_H)
    low = rowD[0] if with_chem else rowC[0]
    c_top = rowA[1] + 0.46
    bar = (c_top + 0.38, c_top + 0.88)
    H = bar[1] + 0.75
    fig = plt.figure(figsize=(W, H), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    ttl = ("ATS-EcoSIM with geochemistry: Alquimia (PFLOTRAN) in reactive transport" if with_chem else
           "ATS-EcoSIM coupling: flow, energy and transport")
    ax.text(0.15, H - 0.3, ttl, fontsize=16, fontweight="bold", color=INK, va="center")

    # forcing
    box(ax, 0.15, W - 0.15, bar[0], bar[1], "forcing", "")
    ax.text(0.3, (bar[0] + bar[1]) / 2, "Hourly weather forcing (DayMet):", fontsize=T_SIZE, fontweight="bold",
            color=COL["forcing"][0], va="center", zorder=3)
    ax.text(3.95, (bar[0] + bar[1]) / 2, "radiation, air temperature, vapor pressure, wind, rain, snow", fontsize=B_SIZE + 0.5,
            color=INK, va="center", zorder=3)
    for x in ((ATS[0] + ATS[1]) / 2, (ECO[0] + ECO[1]) / 2):
        arrow(ax, (x, bar[0]), (x, c_top + 0.02), COL["forcing"][0])

    # containers
    cbot = low - 0.25
    container(ax, ATS[0], ATS[1], cbot, c_top, "flow", "ATS: the driver (hourly step)")
    container(ax, ECO[0], ECO[1], cbot, c_top, "eco", "EcoSIM: Fortran kernel, per column")

    # ATS PK boxes
    box(ax, *BOX, *rowA, "flow", "Flow: permafrost + overland",
        "subsurface Richards (liquid, ice, gas)\ncoupled to surface water")
    box(ax, *BOX, *rowB, "energy", "Energy: soil + surface",
        "three-phase heat, freeze-thaw;\nliquid flux advects heat")
    tbody = ("mole fraction x [mol/mol H2O], advected\nwith the water flux; adds EcoSIM sources" +
             ("" if with_chem else "\n(all reactions are EcoSIM's)"))
    box(ax, *BOX, *rowC, "transport", "Transport: 25 components", tbody)

    # flow <-> energy, flow -> transport
    xm = 2.0
    arrow(ax, (xm, rowA[0]), (xm, rowB[1]), COL["flow"][0], both=True)
    label(ax, xm + 0.12, (rowA[0] + rowB[1]) / 2, "advected heat, ice", ha="left", va="center", size=9.5)
    bx = 0.50
    yf, yt = (rowA[0] + rowA[1]) / 2, rowC[1] - 0.35
    ax.plot([BOX[0], bx, bx], [yf, yf, yt], color=COL["flow"][0], lw=2.0, zorder=4, solid_capstyle="butt")
    arrow(ax, (bx, yt), (BOX[0], yt), COL["flow"][0])
    label(ax, bx - 0.14, (yf + yt) / 2, "water flux, saturation", ha="center", va="center", size=9.5, rotation=90)

    # EcoSIM boxes
    box(ax, *EBOX, *rowA, "eco", "Snow, canopy, water",
        "snow, litter, canopy interception,\nevaporation, transpiration")
    box(ax, *EBOX, *rowB, "eco", "Surface + soil energy",
        "canopy, snow, litter, soil heat;\nsemi-implicit surface exchange")
    bgc = (rowD[0] if with_chem else rowC[0], rowC[1])
    bbody = ("prescribed LAI/SAI, PFT traits, roots\n8 heterotrophic + 6 autotrophic guilds\n"
             "C, N, P, O2, CH4, N2O, H2, acetate" + ("\n\npH sets the rates" if with_chem else ""))
    box(ax, *EBOX, *bgc, "eco", "Plants + microbes", bbody)
    xi = EBOX[1] - 0.28
    arrow(ax, (xi, rowA[0]), (xi, rowB[1]), COL["eco"][0], lw=1.5, both=True)
    arrow(ax, (xi, rowB[0]), (xi, rowC[1]), COL["eco"][0], lw=1.5, both=True)

    # exchanges
    exchange(ax, *rowA, "flow", "saturation, water content,\nporosity, pressure, ponded depth",
             "surface water source [m/s]\nto overland flow")
    exchange(ax, *rowB, "energy", "temperature, thermal conductivity,\nsnow state",
             "surface energy source\n(linearized, semi-implicit)")
    if with_chem:
        exchange(ax, *rowC, "transport", "25 mole fractions (incl. H+, Ca++),\nmolar density",
                 "25 sources, incl. derived H+ source\n= -sum(charge x source)")
    else:
        exchange(ax, *rowC, "transport", "25 mole fractions, molar density,\npH = default 7.0",
                 "sources of 17 species [mol/m3/s],\nread at the next step")

    if with_chem:
        box(ax, *BOX, *rowD, "chem", "Chemistry: Alquimia + PFLOTRAN",
            "per cell, every step: totals in; new\ntotals, minerals and pH out. Speciation,\nmineral kinetics, Ca-Mg-Na exchange")
        arrow(ax, (2.55, rowC[0]), (2.55, rowD[1]), COL["chem"][0])
        label(ax, 2.43, (rowC[0] + rowD[1]) / 2, "x to tcc [mol/L]", ha="right", va="center", size=9.5)
        arrow(ax, (3.65, rowD[1]), (3.65, rowC[0]), COL["chem"][0])
        label(ax, 3.77, (rowC[0] + rowD[1]) / 2, "new tcc to x", ha="left", va="center", size=9.5)
        yp = rowD[1] - 0.45
        arrow(ax, (ATS[1] - 0.2, yp), (ECO[0] + 0.2, yp), COL["chem"][0])
        label(ax, MID, yp + 0.06, "pH per cell, same step", va="bottom")
        label(ax, MID, rowD[0] + 0.40, "EcoSIM sees this step's chemistry;\nthe chemistry sees EcoSIM next step",
              va="top", size=9.5, color=MUTED, style="italic")

    # step strip
    ax.add_patch(FancyBboxPatch((0.15, 0.08), W - 0.3, 0.46, boxstyle="round,pad=0,rounding_size=0.1", fc="#f9fafb",
                                ec="#9ca3af", lw=1.3, zorder=1))
    if with_chem:
        txt = ("One hourly step:   1 flow + energy   →   2 transport, then chemistry (x → tcc, PFLOTRAN, tcc → x)"
               "   →   3 EcoSIM (reads pH, writes sources)")
    else:
        txt = ("One hourly step:   1 flow + energy   →   2 transport (adds EcoSIM sources of the previous step)"
               "   →   3 EcoSIM (state in, sources out)")
    ax.text(W / 2, 0.31, txt, ha="center", va="center", fontsize=10.5, color=INK, zorder=3)
    return fig


def build_overview():
    """Slide version: three physics rows (water, heat, solutes), which code computes each, and what crosses between them.
    The top of each container is left empty for the project logo."""
    Hs = 6.0
    L, R = (0.40, 5.30), (8.03, 12.93)                      # containers
    top, bot = Hs - 0.25, 0.25
    fig = plt.figure(figsize=(W, Hs), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(0, Hs)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    for (x0, x1), kind in ((L, "flow"), (R, "eco")):          # logo goes in the empty top of each container
        ec, fc = COL[kind]
        ax.add_patch(FancyBboxPatch((x0, bot), x1 - x0, top - bot, boxstyle="round,pad=0,rounding_size=0.16", fc=fc,
                                    ec="none", alpha=0.35, zorder=0))
        ax.add_patch(FancyBboxPatch((x0, bot), x1 - x0, top - bot, boxstyle="round,pad=0,rounding_size=0.16", fc="none",
                                    ec=ec, lw=2.6, zorder=1))

    rows = (  # kind, ATS box, EcoSIM box, ATS -> EcoSIM, EcoSIM -> ATS
        ("flow", ("Flow", "soil water, ice, ponding"), ("Snow, canopy, water", "evapotranspiration"),
         "saturation, pressure", "water source"),
        ("energy", ("Energy", "soil heat, freeze-thaw"), ("Energy balance", "canopy, snow, soil surface"),
         "temperature", "heat source"),
        ("transport", ("Transport", "solutes move with the water"), ("Plants + microbes", "C, N, P, O2 reactions"),
         "concentrations", "reaction sources"),
    )
    rh, gap = 1.05, 0.38
    y1 = top - 1.45                                         # below the logo space
    mid = (L[1] + R[0]) / 2
    for kind, (at, ab), (et, eb), right, left in rows:
        y0 = y1 - rh
        ec = COL[kind][0]
        for (x0, x1), (t, b), k in (((L[0] + 0.25, L[1] - 0.25), (at, ab), kind),
                                    ((R[0] + 0.25, R[1] - 0.25), (et, eb), "eco")):
            box(ax, x0, x1, y0, y1, k, t, b)
        ya, yb = y1 - 0.33, y0 + 0.33
        arrow(ax, (L[1] + 0.05, ya), (R[0] - 0.05, ya), ec, lw=2.4)
        label(ax, mid, ya + 0.07, right, size=11.5)
        arrow(ax, (R[0] - 0.05, yb), (L[1] + 0.05, yb), ec, lw=2.4)
        label(ax, mid, yb - 0.07, left, va="top", size=11.5)
        y1 = y0 - gap
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent.parent / "docs" / "figures"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    for name, chem in (("ats_ecosim_coupling", False), ("ats_ecosim_alquimia_coupling", True)):
        fig = build(chem)
        for ext in ("png", "svg"):
            fig.savefig(out / f"{name}.{ext}", facecolor="white")
        plt.close(fig)
        print(out / f"{name}.png")
    fig = build_overview()
    for ext in ("png", "svg"):
        fig.savefig(out / f"ats_ecosim_coupling_overview.{ext}", facecolor="white")
    plt.close(fig)
    print(out / "ats_ecosim_coupling_overview.png")


if __name__ == "__main__":
    main()
