"""Assembling the hillslope microbial report (ATS-EcoSIM only): biomass of the functional groups along the slope, respiration and
denitrification resolved in space, and the transport of the dissolved species. See cli.py for the command line.

Like the column report, every number comes from the run's files and the sentences that state a number are written from it. The two
quantities the report resolves in space are the net sources EcoSIM hands to the water: CO2 (respiration, net of the CO2 the autotrophs
fix) and N2 + N2O (denitrification, net of N2 fixation; N2O also comes from nitrification). EcoSIM does not output its process rates,
so these are what the coupling carries.
"""
import datetime
import html
import json
from pathlib import Path

import numpy as np

from . import figures as F
from . import hill_figures as HF
from .data import BASIS, ELEMENTS, LABEL, calendar_label
from .hill import ZONES, HillRun
from .mechanisms import MECH
from .report import (DOCS_REPORTS, GROUP_HEAD, MicrobePage, _group_rows, clock_row, coincident, fnum, lcfirst, slug, species_weights_table)


class HillCtx:
    def __init__(self, h, zmax):
        self.m = self.h = h
        self.zmax = zmax
        self.start_doy = h.inp["start_doy"]
        self.metrics = {}
        self.rows = pick_rows(h)

    def date(self, day):
        if self.start_doy is None:
            return f"day {day:.0f}"
        return f"day {day:.0f} (about {calendar_label(self.start_doy + day)})"

    def label_of(self, i):
        return self.date(self.h.days[i])

    def depth_note(self):
        z = self.zmax
        return (f" The depth axis is a square-root scale and shows the top {z:g} m of the {self.h.total_depth:g} m; dotted lines mark 2 m "
                "and 6 m, the boundaries of the weathering zones." if z is not None and z < self.h.total_depth - 1e-9 else
                " The depth axis is a square-root scale; dotted lines mark 2 m and 6 m, the boundaries of the weathering zones.")


BIG_FS = 14                                       # text size [pt] of those figures
BIG = (9.0, 4.8)                                  # size [in] of the panel of a figure that stands alone


def pick_rows(h):
    """Four snapshots: the end of January, the peak of the CO2 production, 90 days later, and the last."""
    last = len(h.days) - 1
    day_peak = 0.0
    if "CO2" in h.components:
        s = h.source_series("CO2")
        day_peak = float(0.5 * (s["edges"][1:] + s["edges"][:-1])[int(np.argmax(s["mean"]))])
    want = [min(30.0, h.days[-1]), day_peak, min(day_peak + 90.0, h.days[-1]), h.days[-1]]
    rows = []
    for d in sorted(want):                                   # snapshots less than 10 days apart show the same thing: keep the first
        i = int(np.argmin(np.abs(h.days - d)))
        if not rows or h.days[i] - h.days[rows[-1]] >= 10.0:
            rows.append(i)
    return rows if len(rows) > 1 else sorted({0, last})


def seg_totals(h, sp):
    """Exact net source of the run per 200 m segment [mass unit m-2 of that segment's ground], or None."""
    return HF.segment_exact(h, sp)


def zone_totals(h, sp):
    """... per weathering zone [mass unit m-2 of slope ground]."""
    out = []
    for z, _, _ in ZONES:
        s = h.region_series(sp, z)
        if s is None:
            return None
        out.append(s["cum"][-1] * h.mw[sp] / h.area)
    return np.array(out)


def exact_total(h, sp):
    """Whole-slope net source of the run [mass unit m-2 of ground] from the hourly record (daily snapshots without one)."""
    return float(h.source_series(sp)["cum"][-1] * h.mw[sp])


def n_gas_total(h):
    return exact_total(h, "N2") + exact_total(h, "N2O")


# ---------------------------------------------------------------------------------------------------------------------
def section_summary(page, c):
    h = c.h
    het, aut = h.heter_total(0), h.autor_total(0)
    mic = het + aut
    ip = int(np.argmax(mic))
    co2 = exact_total(h, "CO2")
    items = [(f"{mic[0]:.0f} → {mic[-1]:.0f} g C m⁻²", f"microbial carbon (slope mean), day 0 → day {h.days[-1]:.0f}; peak {mic[ip]:.0f} g C m⁻² on day {h.days[ip]:.0f}"),
             (f"{fnum(co2)} g C m⁻²", f"net CO₂-C released over {h.days[-1]:.0f} days (EcoSIM source, slope mean); {fnum(co2 * h.area / 1000)} kg C on the {h.length:g} m × 1 m slice")]
    c.metrics["CO2_g_C_m2"] = co2
    if "N2" in h.components and "N2O" in h.components:
        ng = n_gas_total(h)
        items.append((f"{fnum(ng)} g N m⁻²", "net N₂ + N₂O released: denitrification, less N₂ fixation (slope mean)"))
        c.metrics["N2_plus_N2O_g_N_m2"] = ng
    seg = seg_totals(h, "CO2")
    if seg is not None and seg[0] > 0:
        items.append((f"{seg[-1] / seg[0]:.2f}", f"net CO₂-C per m² in the outlet segment ({h.segment_label(h.nseg - 1)}) over that in the top segment ({h.segment_label(0)})"))
        c.metrics["CO2_outlet_over_top_segment"] = float(seg[-1] / seg[0])
    zone = zone_totals(h, "CO2")
    if zone is not None and zone.sum() > 0:
        items.append((f"{100 * zone[0] / zone.sum():.0f} %", f"of the net CO₂ comes from the soil zone (top 2 m), {100 * zone[1] / zone.sum():.0f} % from the weathered shale, "
                                                              f"{100 * zone[2] / zone.sum():.0f} % from the fresh shale"))
    page.kpis(items[:6])
    page.callout("caution", "No spin-up",
                 "The run starts from the hillslope template's initial state: uniform concentrations, EcoSIM's own initial microbial biomass and "
                 "organic matter, and a nearly flat water table that meets the outlet, so the upper part of the slope starts deeply unsaturated "
                 "(section 2). The first weeks are an adjustment to that state; use the figures for where and when the model puts its "
                 "activity, not as a calibrated budget.")
    page.callout("caution", "How to read the sources",
                 "Respiration and denitrification are not model outputs of their own: what is resolved is EcoSIM's <b>net</b> source per cell, "
                 "CO₂ for respiration (net of the CO₂ the autotrophs take up) and N₂ + N₂O for denitrification (net of N₂ fixation, and N₂O "
                 "also comes from nitrification). Quantities are EcoSIM masses (g C, g N, g O₂) per m² of ground or per m³ of soil; the "
                 "coupling counts one ATS mole of CO₂ as 44.01 g of carbon (see the last section).")
    if h.obs() is None or h.region_obs() is None:
        page.callout("caution", "Hourly records missing",
                     "This run lacks <code>bgc_sources.dat</code> or <code>bgc_sources_by_region.dat</code>. Totals and the by-zone and "
                     "by-segment series then come from, or are missing without, the daily snapshots, which are instantaneous values and "
                     "can miss a large part of the production.")


def section_setup(page, c):
    h = c.h
    rows = []
    if h.xml:
        rows.append(["Input", f"<code>{html.escape(Path(h.xml).name)}</code>"])
    rows.append(["Run folder", f"<code>{html.escape(str(h.dir))}</code>"])
    st = h.status()
    if st:
        rows.append(["Run status", html.escape(st)])
    rows.append(["Hillslope", f"{h.length:g} m long, {h.nC} columns of {h.length / h.nC:g} m, {h.nL} layers each (the top 8 add up to "
                              f"{h.top[min(8, h.nL)]:.2f} m, thickness from {h.dz[0]:.2g} m at the surface to {h.dz.max():g} m), "
                              f"{h.total_depth:g} m deep, 1 m wide; surface elevation {h.ztop.max():.1f} m at the top, {h.ztop.min():.1f} m at the outlet "
                              f"({100 * (h.ztop.max() - h.ztop.min()) / (h.length - h.length / h.nC):.1f} % slope)"])
    rows.append(["Zones", "soil (0–2 m below the surface), weathered shale (2–6 m), fresh shale (below 6 m), parallel to the surface; "
                          "they set the hydraulic properties only: there are no minerals, no ion exchange and no geochemistry engine"])
    if c.start_doy is not None:
        rows.append(["Period", f"{h.days[-1]:.0f} days from day {c.start_doy} of {h.inp['start_year'] or 'the first year'} (365-day years, "
                               f"{calendar_label(c.start_doy)}), {len(h.days)} daily snapshots"])
    else:
        rows.append(["Period", f"{h.days[-1]:.0f} days, {len(h.days)} daily snapshots"])
    rows.append(["Forcing", "hourly weather of the Taylor River site (snowmelt included), the same on every column"])
    rows.append(["Transported species", f"{len(h.components)}: " + ", ".join(LABEL.get(s, s) for s in h.components)])
    g = h.inp["gaseous"]
    if g is not None:
        rows.append(["Gases in transport", f"number of gaseous components = {g}" + ("; no molecular diffusion: every species, gases included, "
                                                                                 "is carried only dissolved in the liquid" if g == 0 else "")])
    hg, ag = h.heter_groups, h.autor_groups
    rows.append(["Microbial groups", f"{len(hg)} heterotrophic and {len(ag)} autotrophic functional groups, each in 3 pools; the "
                                     "heterotrophs on 5 substrate complexes (C, N and P)"])
    rows.append(["Vegetation", "one plant functional type (deciduous, LAI 1.0) on every column, prescribed phenology"])
    rows.append(["Hourly source records", ("whole slope (<code>bgc_sources.dat</code>)" if h.obs() is not None else "none for the whole slope")
                 + "; " + (f"{len(h.region_species())} species by zone and by 200 m segment (<code>bgc_sources_by_region.dat</code>)"
                           if h.region_obs() is not None else "none by region")])
    page.table(["Item", "Value"], rows, text=True)
    page.figure(HF.domain(h), "cross-section of the hillslope",
                "The mesh in elevation (vertical scale exaggerated): the three weathering zones and the five 200 m segments the report uses "
                "for its regional records. Columns are 10 m wide.")


def section_env(page, c):
    h = c.h
    page.section("env", "2 · Environment of the microbes",
                 "Water and temperature along the slope: what limits the microbial rates and moves the dissolved species.")
    fig, st = HF.environment_hov(h)
    page.figure(fig, "saturation and temperature along the slope", "Mean liquid saturation (left) and temperature (right) of the top metre of each "
                "column against time; the top of the slope is at the top of each panel and dotted lines separate the 200 m segments.")
    page.figure(HF.saturation_maps(h, c.rows, c.label_of, c.zmax), "saturation maps", "Liquid saturation along the slope and with depth on the "
                "days the report uses for its maps." + c.depth_note())
    # saturation of each segment's top metre at the start and the end
    top = h.top[1:] <= 1.0 + 1e-9
    w = (h.dz * top)[:, None]
    sat = h.f("saturation_liquid", [0, len(h.days) - 1])
    rows = []
    for k in range(h.nseg):
        cols = h.seg_of_column == k
        a = [float((s[:, cols] * w).sum() / (w.sum() * cols.sum())) for s in sat]
        deep = [float(s[h.nL - 1, cols].mean()) for s in sat]
        rows.append([h.segment_label(k), f"{a[0]:.2f}", f"{a[1]:.2f}", f"{deep[0]:.2f}", f"{deep[1]:.2f}"])
    page.table(["Segment", "top 1 m, day 0", f"top 1 m, day {h.days[-1]:.0f}", "bottom layer, day 0", f"bottom layer, day {h.days[-1]:.0f}"], rows,
               caption="Mean liquid saturation of each 200 m segment.")
    c.metrics["environment"] = st
    if h.has("saturation_ice"):
        ice = h.f("saturation_ice")[:, 0]
        frozen = (ice > 0.1).any(axis=1)
        if frozen.any():
            page.p(f"The top layer holds ice (ice saturation above 0.1) in some column on {int(frozen.sum())} of {len(h.days)} snapshots; "
                   f"the last is {c.date(h.days[np.where(frozen)[0][-1]])}.")


def section_biomass(page, c):
    h = c.h
    page.section("biomass", "3 · Microbial biomass",
                 "Living microbial biomass in grams of carbon, nitrogen and phosphorus per m² of ground, first as the mean over the slope "
                 "(summed over the layers, the three biomass pools and, for the heterotrophs, the five substrate complexes), then along the slope. "
                 "The litter layer is not coupled, so all of it is soil.")
    page.h3("Heterotrophs and autotrophs")
    page.figure(F.biomass_totals(h, figsize=(15.0, 4.6), line_labels=False), "heterotroph and autotroph C, N and P",
                "Slope-mean totals against time: carbon (left), nitrogen (middle), phosphorus (right); heterotrophs solid, autotrophs dashed.")
    hC, aC = h.heter_total(0), h.autor_total(0)
    ihp, iap = int(np.argmax(hC)), int(np.argmax(aC))
    page.p(f"Heterotroph carbon starts at {fnum(hC[0])} g C m⁻², peaks at {fnum(hC[ihp])} g C m⁻² on {c.date(h.days[ihp])} and ends at "
           f"{fnum(hC[-1])} g C m⁻² ({100 * hC[-1] / hC[0]:.0f} % of the start). Autotroph carbon goes from {fnum(aC[0])} to a peak of "
           f"{fnum(aC[iap])} g C m⁻² on {c.date(h.days[iap])} and ends at {fnum(aC[-1])} g C m⁻². The autotrophs are "
           f"{100 * aC[0] / (aC[0] + hC[0]):.0f} % of the microbial carbon at the start and {100 * aC[-1] / (aC[-1] + hC[-1]):.0f} % at the end.")
    c.metrics["heter_C_g_m2"] = {"start": float(hC[0]), "peak": float(hC[ihp]), "peak_day": float(h.days[ihp]), "end": float(hC[-1])}
    c.metrics["autor_C_g_m2"] = {"start": float(aC[0]), "peak": float(aC[iap]), "peak_day": float(h.days[iap]), "end": float(aC[-1])}
    rows = []
    for e in range(3):
        a, b = h.heter_total(e), h.autor_total(e)
        rows.append([f"{ELEMENTS[e]} [g m⁻²]", fnum(a[0]), fnum(a.max()), fnum(a[-1]), fnum(b[0]), fnum(b.max()), fnum(b[-1])])
    page.table(["Element", "heterotrophs, day 0", "peak", "last", "autotrophs, day 0", "peak", "last"], rows, caption="Data table of the figure above.")

    page.h3("Heterotrophs by functional group")
    fig, zero = F.heter_groups(h)
    co = coincident(h, h.heter_groups, h.heter_by_group(0))
    page.figure(fig, "heterotroph groups C, N and P",
                "Carbon, nitrogen and phosphorus of each heterotrophic functional group, slope mean (logarithmic axes). "
                + "".join(f" {F.mathlabel(a).replace('$_2$', '₂')} and {lcfirst(F.mathlabel(b).replace('$_2$', '₂'))} stay within 5 % of each other "
                          "in carbon, so their curves lie on top of each other (the earlier group is drawn thicker)." for a, b in co))
    hrows, hmet = _group_rows(h, h.heter_groups, h.heter_by_group, h.heter_total)
    page.table(GROUP_HEAD, hrows, caption="Heterotrophic functional groups: slope-mean g per m² of ground (C:N and C:P are mass ratios).")
    c.metrics["heter_groups"] = hmet
    byg = h.heter_by_group(0)
    big_end = int(np.argmax(byg[:, -1]))
    page.p(f"On the last day the largest group is <b>{html.escape(F.mathlabel(h.heter_groups[big_end][0]).replace('$_2$', '₂'))}</b> with "
           f"{fnum(byg[big_end, -1])} g C m⁻² ({100 * byg[big_end, -1] / hC[-1]:.0f} % of the heterotrophs)."
           + (f" {html.escape(', '.join(zero))} {'is' if len(zero) == 1 else 'are'} zero everywhere at every time: the model setup seeds no "
              "population of it." if zero else ""))

    page.h3("Autotrophs by functional group")
    fig, _ = F.autor_groups(h)
    co = coincident(h, h.autor_groups, h.autor_by_group(0))
    page.figure(fig, "autotroph groups C, N and P", "The same for the autotrophic functional groups."
                + "".join(f" {a} and {b} stay within 5 % of each other in carbon, so their curves lie on top of each other (the earlier group is "
                          "drawn thicker)." for a, b in co))
    arows, amet = _group_rows(h, h.autor_groups, h.autor_by_group, h.autor_total)
    page.table(GROUP_HEAD, arows, caption="Autotrophic functional groups: slope-mean g per m² of ground.")
    c.metrics["autor_groups"] = amet
    page.table(["Group", "what it does"], [[html.escape(F.mathlabel(n).replace("$_2$", "₂")), d] for n, d, _ in h.heter_groups + h.autor_groups],
               caption="The functional groups (names from EcoSIM's group list; heterotrophs first).", text=True)

    page.h3("Composition and structure")
    page.figure(F.stoichiometry(h), "C:N and C:P of the biomass", "Mass ratios of carbon to nitrogen (left) and to phosphorus (right) of the slope-mean totals.")
    page.figure(F.heter_structure(h), "heterotroph pools and complexes", "Heterotroph carbon in the kinetic, recalcitrant and reserve pools (left) and on each substrate complex (right).")

    page.h3("Along the slope")
    page.figure(HF.biomass_hov(h), "biomass of each column against time", "Carbon of the heterotrophs (left) and autotrophs (right) in each column, "
                "same logarithmic colour scale in both panels; the top of the slope is at the top of each panel.")
    het_cells = h.heter_cells(0)
    colC = het_cells.sum(1)
    k_first, k_last = 0, len(h.days) - 1
    seg_rows = []
    for k in range(h.nseg):
        cols = h.seg_of_column == k
        a = float(colC[k_first][cols].mean()), float(colC[k_last][cols].mean())
        b = float(h.autor_cells(0).sum(1)[k_first][cols].mean()), float(h.autor_cells(0).sum(1)[k_last][cols].mean())
        seg_rows.append([h.segment_label(k), fnum(a[0]), fnum(a[1]), f"{a[1] / a[0]:.2f}" if a[0] > 0 else "&ndash;", fnum(b[0]), fnum(b[1])])
    page.table(["Segment", "heterotroph C, day 0", f"day {h.days[-1]:.0f}", "ratio", "autotroph C, day 0", f"day {h.days[-1]:.0f}"], seg_rows,
               caption="Carbon in biomass per m² of ground, mean of the columns of each segment.")
    zrows = []
    for z, (name, lo, hi) in enumerate(ZONES):
        sel = h.zone_of_layer == z
        a = [float(het_cells[i][sel].sum() / h.nC) for i in (0, len(h.days) - 1)]
        tot = [float(het_cells[i].sum() / h.nC) for i in (0, len(h.days) - 1)]
        zrows.append([f"{name} ({lo:g}–{hi:g} m)" if np.isfinite(hi) else f"{name} (below {lo:g} m)", fnum(a[0]), f"{100 * a[0] / tot[0]:.0f} %",
                      fnum(a[1]), f"{100 * a[1] / tot[1]:.0f} %"])
    page.table(["Zone", "heterotroph C, day 0 [g C m⁻²]", "share", f"day {h.days[-1]:.0f}", "share"], zrows,
               caption="Heterotroph carbon by weathering zone, per m² of ground (mean of the columns).")
    page.figure(HF.biomass_maps(h, c.rows, c.label_of, c.zmax), "heterotroph carbon maps", "Heterotroph carbon per m³ of soil along the slope and with "
                "depth: the first day as it is (logarithmic colour scale), the later days as the factor by which the carbon per m³ has changed since "
                "then (blue more, red less)." + c.depth_note())
    page.figure(HF.groups_along_slope(h, c.rows[-3:], c.label_of, "H"), "heterotroph groups along the slope",
                "Carbon of each heterotrophic functional group per m² of ground, summed over the depth, against position on three of the days. "
                "Where the aerobic and the anaerobic groups dominate shows where the soil is oxic.")
    page.figure(HF.groups_along_slope(h, c.rows[-3:], c.label_of, "A"), "autotroph groups along the slope", "The same for the autotrophs.")


# ---------------------------------------------------------------------------------------------------------------------
# respiration and denitrification
# ---------------------------------------------------------------------------------------------------------------------
def region_table(page, h, sp, caption, name=None, group=None):
    """Exact net source of the run by segment and by zone."""
    seg, zone = seg_totals(h, sp), zone_totals(h, sp)
    if seg is None and zone is None:
        return None
    tot = exact_total(h, sp)
    rows = []
    if seg is not None:
        for k in range(h.nseg):
            rows.append([f"segment {h.segment_label(k)}", fnum(seg[k]), f"{100 * seg[k] * h.plan[h.seg_of_column == k].sum() / (tot * h.area):.0f} %" if tot else "&ndash;"])
    if zone is not None:
        for z, v in zip(ZONES, zone):
            rows.append([f"zone: {z[0]}", fnum(v), f"{100 * v / tot:.0f} %" if tot else "&ndash;"])
    rows.append(["<b>whole slope</b>", fnum(tot), "100 %"])
    page.table(["Region", f"{name or BASIS[sp]} m⁻² of the region's ground over the run", "share of the slope's total"], rows, caption=caption)
    return seg, zone


def _signs(h, sp):
    """Share of cell-snapshots (from day 1) with positive and with negative net source, among the cells that are not zero."""
    r = h.source_density(sp)[1:]
    nz = r != 0
    if not nz.any():
        return 0.0, 0.0
    return float((r > 0).sum() / nz.sum()), float((r < 0).sum() / nz.sum())


def section_respiration(page, c):
    h = c.h
    page.section("resp", "4 · Respiration in space and time",
                 "Net CO₂ released by the microbes (EcoSIM's source term for CO₂) in every cell, in the 200 m segments and in the weathering "
                 "zones: heterotrophic respiration, fermentation, methanogenesis and methane oxidation, less the CO₂ the autotrophs fix.")
    if "CO2" not in h.components:
        page.p("This run does not transport CO₂.")
        return
    tot = exact_total(h, "CO2")
    pos_share, neg_share = _signs(h, "CO2")
    page.p(f"Over {h.days[-1]:.0f} days the slope releases {fnum(tot)} g C m⁻² of net CO₂-C. On the daily snapshots {100 * pos_share:.1f} % of the "
           f"non-zero cell values are positive and {100 * neg_share:.1f} % negative.")
    if "O2" in h.components:
        o2 = h.concentration("O2")
        top2 = h.depth < 2.0
        bits = []
        for i in c.rows:
            bits.append(f"{c.date(h.days[i])}: {100 * float((o2[i][top2] < 0.01).mean()):.0f} % of the soil cells (top 2 m), "
                        f"{100 * float((o2[i] < 0.01).mean()):.0f} % of all cells")
        page.callout("caution", "Oxygen",
                     "There is no gas phase, so O₂ enters only with the water. Share of cells with dissolved O₂ below 0.01 g O₂ m⁻³ on the days "
                     "of the maps: " + "; ".join(bits) + ". Where O₂ is short, aerobic respiration is limited by the supply; the CO₂ there comes from the pathways that need no O₂ "
                     "(fermentation, denitrification, methanogenesis) and from respiration of the O₂ the water brings. EcoSIM's process rates are "
                     "not output, so the report cannot separate them.")
        c.metrics["O2_below_0p01_share_top2m"] = {f"{h.days[i]:.0f}": float((o2[i][top2] < 0.01).mean()) for i in c.rows}
    page.h3("When and where: exact hourly record by segment and zone")
    if h.region_obs() is not None:
        sp = [s for s in ("CO2", "O2") if s in h.region_species()]
        notes = {"CO2": "CO₂ is released (positive).", "O2": "O₂ is taken up (negative, symmetric logarithmic axis)."}
        for x in sp:
            page.figure(HF.region_series_figure(h, [x], "segment", panel=BIG, fs=BIG_FS), f"{x} by slope segment",
                        f"{LABEL[x]}: daily means of the hourly record, net source per m² of each segment's ground, by 200 m segment "
                        f"(light = top of the slope, dark = outlet). {notes[x]}")
            page.figure(HF.region_series_figure(h, [x], "zone", panel=BIG, fs=BIG_FS), f"{x} by weathering zone",
                        f"{LABEL[x]}: the same by weathering zone, per m² of slope ground.")
        region_table(page, h, "CO2", "Net CO₂-C released over the run, from the hourly record.")
        seg = seg_totals(h, "CO2")
        if seg is not None:
            c.metrics["CO2_by_segment_g_C_m2"] = [float(x) for x in seg]
            c.metrics["CO2_by_zone_g_C_m2"] = [float(x) for x in zone_totals(h, "CO2")]
    page.h3("Where in the soil: the column totals through time")
    page.figure(HF.rate_hov(h, ["CO2"], lambda s: "Net CO₂ source of each column"), "CO2 source of each column against time and position",
                "Net CO₂ source of each column (summed over its layers), by time and position along the slope. Blue: CO₂ released; the "
                "daily snapshots are instantaneous values at midnight (see the note on sampling in the checks).")
    page.h3("Where in the soil: maps")
    page.figure(HF.rate_maps(h, "CO2", c.rows, c.label_of, c.zmax), "CO2 source maps", "Net CO₂ source of each cell along the slope and with depth "
                "(g C per m³ of soil per day, symmetric logarithmic colour scale, one scale for all days)." + c.depth_note())
    fig, info = HF.cumulative_map(h, "CO2", c.zmax)
    page.figure(fig, "CO2 released over the run", "Left: net CO₂-C released over the whole run in each cell (the daily snapshots, each held for a "
                "day, summed over time" + (f" and scaled by {info['scale']:.2f} so that their total equals the hourly record's" if info["scale"] != 1.0 else "")
                + "). Right: the same summed over the depth, by column, with the exact hourly integral of each 200 m segment drawn as a bar." + c.depth_note())
    c.metrics["CO2_snapshot_bias"] = info["bias"]
    # per unit of biomass
    seg = seg_totals(h, "CO2")
    if seg is not None:
        het = h.column_biomass(h.heter_cells(0)).mean(0)                  # [column] time-mean carbon
        rows = []
        for k in range(h.nseg):
            cols = h.seg_of_column == k
            b = float(het[cols].mean())
            rows.append([h.segment_label(k), fnum(seg[k]), fnum(b), f"{seg[k] / b:.2f}" if b > 0 else "&ndash;"])
        page.table(["Segment", "net CO₂-C [g C m⁻²]", "mean heterotroph C [g C m⁻²]", "CO₂-C per g of heterotroph C"], rows,
                   caption="Respiration relative to the heterotroph carbon of the same segment (time mean of the daily snapshots).")
    page.h3("Mechanism")
    for sp in [s for s in ("CO2", "O2") if s in h.components]:
        page.p(f"<b>{LABEL[sp]}</b>")
        sg, zn = seg_totals(h, sp), zone_totals(h, sp)
        txt = ""
        if sg is not None and zn is not None and exact_total(h, sp) != 0:
            tot = exact_total(h, sp)
            txt = (f"net {fnum(tot)} {BASIS[sp]} m⁻² over the run; by zone {', '.join(f'{n} {100 * v / tot:.0f} %' for (n, _, _), v in zip(ZONES, zn))}; "
                   f"the segments' net per m² runs from {fnum(float(sg.min()))} to {fnum(float(sg.max()))} {BASIS[sp]} m⁻².")
        mech_static(page, sp, txt)


def mech_static(page, sp, run_text=""):
    info = MECH[sp]
    lis = lambda items: "<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>"
    page.raw('<div class="mech">'
             f'<p><b>The net source of {LABEL[sp]} is:</b> {info["term"]}.</p>'
             f'<div class="cols"><div><h4>Production</h4>{lis(info["produce"])}</div><div><h4>Consumption</h4>{lis(info["consume"])}</div></div>'
             f'<p><b>What decides the sign.</b> {info["flip"]}</p>' + (f"<p><b>In this run.</b> {run_text}</p>" if run_text else "") + "</div>")


def section_denitrification(page, c):
    h = c.h
    need = [s for s in ("N2", "N2O", "NO3", "NO2") if s in h.components]
    page.section("den", "5 · Denitrification in space and time",
                 "Denitrification reduces NO₃⁻ to NO₂⁻, N₂O and N₂ with organic carbon where O₂ is short, and its products leave the "
                 "dissolved pool as N₂ and N₂O. EcoSIM does not output the rate. What is resolved here is the net source of its products: "
                 "<b>N₂ + N₂O</b> in g N (N₂O also comes from nitrification, and N₂ fixation takes N₂ up, so the sum is the net "
                 "gaseous nitrogen EcoSIM sends to the water), with NO₃⁻ and NO₂⁻ for the reduction steps.")
    if "N2" not in need or "N2O" not in need:
        page.p("This run does not transport both N₂ and N₂O.")
        return
    ng = n_gas_total(h)
    n2, n2o = exact_total(h, "N2"), exact_total(h, "N2O")
    no3, no2 = exact_total(h, "NO3"), exact_total(h, "NO2")
    text = (f"Over {h.days[-1]:.0f} days the slope releases a net {fnum(n2)} g N m⁻² as N₂ and {fnum(n2o)} g N m⁻² as N₂O ({fnum(ng)} g N m⁻² "
            f"together); its NO₃⁻ has a net {'consumption' if no3 < 0 else 'production'} of {fnum(abs(no3))} g N m⁻² and its NO₂⁻ a net "
            f"{'production' if no2 > 0 else 'consumption'} of {fnum(abs(no2))} g N m⁻².")
    if no3 < 0:
        text += (f" The N₂ + N₂O is {100 * ng / -no3:.0f} % of the net NO₃⁻ consumption by mass of N; nitrate is also taken into biomass and made by "
                 "nitrite oxidation, so this is not the denitrified share of the nitrate.")
    page.p(text)
    ser_n = [h.source_series(x) for x in ("N2", "N2O")]
    t30 = min(30.0, h.days[-1])
    cum_n = sum(sr["cum"] * h.mw[x] for sr, x in zip(ser_n, ("N2", "N2O")))
    at30 = float(np.interp(t30, ser_n[0]["cum_t"], cum_n))
    no3_stock = float(h.inventory("NO3").sum(1)[0] * h.mw["NO3"])
    page.p(f"The slope starts with {fnum(no3_stock)} g N m⁻² of dissolved NO₃⁻; the net NO₃⁻ consumption of the run is "
           f"{100 * -no3 / no3_stock:.0f} % of that. {100 * at30 / ng if ng else float('nan'):.0f} % of the net N₂ + N₂O of the run has been released by day "
           f"{t30:.0f}. Where the nitrate stock runs out the denitrification products can only follow the nitrate that nitrification makes.")
    c.metrics["NO3_initial_g_N_m2"] = no3_stock
    c.metrics["N2_g_N_m2"], c.metrics["N2O_g_N_m2"] = n2, n2o
    c.metrics["NO3_g_N_m2"], c.metrics["NO2_g_N_m2"] = no3, no2
    page.h3("When and where: exact hourly record by segment and zone")
    if h.region_obs() is not None:
        page.p("The total denitrification, as this report defines it, is the net N₂ + N₂O source. The first two figures show it: the sum of the "
               "hourly N₂ and N₂O records (g N), that is the two panels of the figures after them added together.")
        page.figure(HF.region_series_figure(h, ["N2+N2O"], "segment", panel=BIG, fs=BIG_FS), "total N2 + N2O by slope segment",
                    "Total denitrification, the net N₂ + N₂O source in g N: daily means of the hourly record per m² of each segment's ground, by 200 m "
                    "segment (light = top of the slope, dark = outlet; symmetric logarithmic axis where the sign changes).")
        page.figure(HF.region_series_figure(h, ["N2+N2O"], "zone", panel=BIG, fs=BIG_FS), "total N2 + N2O by weathering zone",
                    "The same by weathering zone, per m² of slope ground.")
        sp = [s for s in ("N2", "N2O", "NO3", "NO2") if s in h.region_species()]
        page.figure(HF.region_series_figure(h, sp, "segment"), "N species by slope segment",
                    "Daily means of the hourly record: net source per m² of each segment's ground, by 200 m segment (light = top of the slope, dark = "
                    "outlet; symmetric logarithmic axes where the sign changes). N₂ and N₂O are in g N; NO₃⁻ and NO₂⁻ in g N.")
        page.figure(HF.region_series_figure(h, sp, "zone"), "N species by weathering zone", "The same by weathering zone, per m² of slope ground.")
        region_table(page, h, "N2", "Net N₂-N released over the run, from the hourly record.", name="g N")
        region_table(page, h, "N2O", "Net N₂O-N released over the run, from the hourly record.", name="g N")
        seg = HF.segment_exact(h, "N2+N2O")
        if seg is not None:
            c.metrics["N2_plus_N2O_by_segment_g_N_m2"] = [float(x) for x in seg]
    page.h3("Where in the soil")
    page.figure(HF.rate_hov(h, ["N2", "N2O"], lambda s: f"{LABEL[s]}: net source of each column"), "N2 and N2O sources against time and position",
                "Net source of each column, by time and position (g N m⁻² d⁻¹; blue released, red taken up). Daily snapshots at midnight.")
    page.figure(HF.denitrification_maps(h, c.rows, c.label_of, c.zmax), "N2 + N2O source maps",
                "Net N₂ + N₂O source of each cell along the slope and with depth (g N per m³ of soil per day, symmetric logarithmic colour "
                "scale, one scale for all days)." + c.depth_note())
    fig, info = HF.cumulative_map(h, "N2+N2O", c.zmax)
    page.figure(fig, "N2 + N2O released over the run", "Left: net N₂ + N₂O released over the run in each cell (the daily snapshots, each held for a day, "
                "summed over time" + (f" and scaled by {info['scale']:.2f} so that their total equals the hourly record's" if info["scale"] != 1.0 else "")
                + "). Right: the same summed over the depth, by column, with the exact hourly integral of each 200 m segment as bars." + c.depth_note())
    c.metrics["N2_plus_N2O_snapshot_bias"] = info["bias"]
    page.h3("What it sits on")
    j = c.rows[1] if len(c.rows) > 1 else c.rows[0]
    ngas = HF.gas_n_rate(h)[j]
    page.figure(HF.controls(h, j, [("N₂ + N₂O net source [g N m⁻³ d⁻¹]", "N2", ngas)], c.label_of(j), c.zmax), "controls of denitrification",
                f"On {c.label_of(j)}: liquid saturation, temperature, dissolved O₂, NO₃⁻ and DOC (log colour scales), and the N₂ + N₂O source in the same "
                "cells. Denitrification needs the water (little O₂), nitrate and organic carbon together." + c.depth_note())
    # the denitrifiers
    gi = [i for i, g in enumerate(h.heter_groups) if g[0] == "Facultative denitrifiers"]
    if gi:
        page.figure(HF.guild_maps(h, gi[0], c.rows, c.label_of, c.zmax), "facultative denitrifier carbon",
                    "Carbon of the facultative denitrifiers, the heterotrophs that respire nitrate and nitrite when O₂ is short, per m³ of soil "
                    "(logarithmic colour scale, one scale for all days)." + c.depth_note())
    page.h3("Mechanism")
    for sp in ("N2", "N2O", "NO3", "NO2"):
        page.p(f"<b>{LABEL[sp]}</b>")
        s = seg_totals(h, sp)
        z = zone_totals(h, sp)
        txt = ""
        if s is not None and z is not None and exact_total(h, sp) != 0:
            tot = exact_total(h, sp)
            txt = (f"net {fnum(tot)} {BASIS[sp]} m⁻² over the run; by zone {', '.join(f'{n} {100 * v / tot:.0f} %' for (n, _, _), v in zip(ZONES, z))}; "
                   f"the segments' net per m² runs from {fnum(float(s.min()))} to {fnum(float(s.max()))} {BASIS[sp]} m⁻².")
        mech_static(page, sp, txt)


# ---------------------------------------------------------------------------------------------------------------------
# transport
# ---------------------------------------------------------------------------------------------------------------------
def section_transport(page, c):
    h = c.h
    page.section("transport", "6 · Transport of solutes and gases",
                 "How the dissolved species move along and out of the slope after EcoSIM has put them into the water: the flow, the "
                 "concentrations and the budget of each species by 200 m segment. In this input every species is carried only dissolved "
                 "(<code>number of gaseous components</code> = 0, no molecular diffusion): a gas moves with the water between cells, and "
                 "leaves the slope only with the water that crosses its boundaries (the outlet and the surface).")
    page.h3("Water movement")
    j = c.rows[1] if len(c.rows) > 1 else c.rows[0]
    page.figure(HF.flow_maps(h, j, c.label_of(j), c.zmax), "Darcy velocity", f"Darcy velocity on {c.label_of(j)}: horizontal (top, positive "
                "towards the outlet) and vertical (bottom, positive up); symmetric logarithmic colour scale." + c.depth_note())
    qx = h.f("darcy_velocity.x") * 86400.0 * 1000.0
    page.p(f"The largest horizontal velocity of the run is {np.nanmax(np.abs(qx)):.2g} mm d⁻¹ and the largest vertical one "
           f"{np.nanmax(np.abs(h.f('darcy_velocity.z') * 86400.0 * 1000.0)):.2g} mm d⁻¹.")
    gas = [s for s in ("CO2", "O2", "CH4") if s in h.components]
    sol = [s for s in ("DOC", "NO3", "NH4", "N2O") if s in h.components]
    rows = sorted({c.rows[0], c.rows[1] if len(c.rows) > 1 else c.rows[0], c.rows[-1]})
    if gas:
        page.h3("Dissolved gases")
        page.figure(HF.conc_maps(h, gas, rows, c.label_of, c.zmax), "dissolved gases along the slope", "Concentration in the water (EcoSIM's mass unit "
                    "per m³ of water = mg L⁻¹; logarithmic colour scale over six decades per species; zero shows as the lightest colour)." + c.depth_note())
    if sol:
        page.h3("Dissolved organic carbon and nitrogen")
        page.figure(HF.conc_maps(h, sol, rows, c.label_of, c.zmax), "solutes along the slope", "Concentration in the water of the same days." + c.depth_note())
    page.h3("Budget of each species")
    species = [s for s in h.components if s in (h.obs() or (0, {}))[1] and float(np.nanmax(np.abs(h.source_series(s)["mean"]))) > 0]
    fig, bud = F.budget_grid(h, species)
    page.figure(fig, "slope budget of each species", "Black: cumulative EcoSIM source (hourly record) over the slope. Aqua: change of what the slope holds "
                "dissolved. Orange, dashed: the difference, i.e. what the transport took out of (negative) or brought into the slope, "
                "plus what the transport solver's non-negativity floor added. ATS moles per m² of slope ground.")
    rows_t = []
    for sp in species:
        d_inv, cum, exch = bud[sp]
        inv0 = float(h.inventory(sp).sum(1)[0])
        if abs(exch) <= 0.02 * max(abs(cum), abs(d_inv), 1e-30):
            reading = "closes"
        elif cum > 0 and exch < 0:
            reading = "left the slope"
        elif cum < 0 and exch > 0:
            reading = "mass added: sink above the stock"
        else:
            reading = "exchange"
        rows_t.append([LABEL[sp], fnum(inv0), fnum(cum), fnum(d_inv), fnum(exch), fnum(abs(cum) / inv0) if inv0 > 0 else "&ndash;", reading])
        c.metrics.setdefault("budget_atsmol_m2", {})[sp] = {"initial": inv0, "source": cum, "slope_change": d_inv, "exchange": exch}
    page.table(["Species", "on the slope, day 0", "Σ EcoSIM source", "change on the slope", "exchange (difference)", "|Σ source| / day-0 stock", "reading"],
               rows_t, caption="Budget over the run in ATS moles per m² of slope ground (a mole of CO₂, CH₄, N₂O, ... is the coupling's, see the last section).")
    leaving = [s for s in species if bud[s][1] > 0 and bud[s][2] < -0.02 * bud[s][1]]
    if leaving:
        surf = {}
        for sp in leaving:
            si = h.surface_inventory(sp)
            if si is not None:
                surf[sp] = float(si.max()) / h.area * 1.0
        txt = ", ".join(f"{LABEL[s]} ({100 * -bud[s][2] / bud[s][1]:.0f} % of the production)" for s in leaving)
        page.callout("caution", "Species that left the slope",
                     txt + " have a negative exchange: they left the subsurface of the slope. The subsurface has no boundary condition (no flow "
                     "across its boundaries), so they went into the surface water."
                     + (f" The surface water itself never holds more than {fnum(max(surf.values()))} ATS mol m⁻² of any of them "
                        f"(largest over the run), against exchanges of {fnum(max(-bud[s][2] for s in leaving))} mol m⁻² or less, so they passed "
                        "through it" if surf else " They passed through it")
                     + " to the outlet, where the surface flow has a seepage face. The flux across the outlet is not in the output: this is "
                     "by elimination, not measured. The input has no gas exchange with the air (no gas phase, no diffusion).")
    floored = [s for s in species if bud[s][1] < 0 and bud[s][2] > 0.02 * -bud[s][1]]
    if floored:
        page.callout("caution", "Sinks larger than the stock: mass added by the transport step",
                     ", ".join(f"{LABEL[s]} (EcoSIM took up {fnum(abs(bud[s][1]) / max(float(h.inventory(s).sum(1)[0]), 1e-30))} times the day-0 stock)" for s in floored) +
                     ". In ATS's transport solver (<code>Transport_ATS::InvertTccNew_</code>) a cell whose conserved quantity is not positive "
                     "gets concentration zero and the negative part is not carried forward: what the sink removed beyond the stock is added "
                     "back by the solver. For these species the exchange is that added mass, not a flux across a boundary.")
    page.h3("Budget by slope segment")
    sp6 = [s for s in ("CO2", "O2", "N2", "N2O", "NO3", "NO2") if s in h.region_species()]
    if sp6:
        fig, seg_bud = HF.segment_budget(h, sp6)
        page.figure(fig, "budget by slope segment", "For each segment (per m² of its ground, EcoSIM's mass unit): the cumulative EcoSIM source "
                    "(hourly record), the change of what is dissolved in it and their difference, which is what the water moved across the "
                    "segment's boundaries (positive: in; negative: out), plus the solver's floor where a sink exceeds the stock.")
        rows_s = []
        for sp in sp6:
            a = seg_bud[sp]
            rows_s.append([LABEL[sp]] + [f"{fnum(a[k, 2])}" for k in range(h.nseg)])
            c.metrics.setdefault("segment_exchange", {})[sp] = [float(x) for x in a[:, 2]]
        page.table(["Species"] + [h.segment_label(k) for k in range(h.nseg)], rows_s,
                   caption="Difference (net transport in (+) or out (−) of each segment) over the run, in each species' EcoSIM mass unit per m² of the "
                           "segment's ground.")
        lost = []
        for sp in sp6:
            a = seg_bud[sp]
            if (a[:, 0] > 0).all() and (a[:, 2] < 0).all() and (-a[:, 2] / a[:, 0]).max() >= 0.01:
                share = -a[:, 2] / a[:, 0]
                lost.append(f"{LABEL[sp]}: {100 * share.min():.0f} % to {100 * share.max():.0f} %")
        if lost:
            page.p("Share of what EcoSIM produced in a segment that the water moved out of it (smallest to largest of the five segments): "
                   + "; ".join(lost) + ".")


# ---------------------------------------------------------------------------------------------------------------------
def section_checks(page, c):
    h = c.h
    page.section("checks", "7 · Checks and method")
    rows = []
    obs, rob = h.obs(), h.region_obs()
    if obs is not None and rob is not None:
        worst = 0.0
        for sp in h.region_species():
            tot = obs[1][sp]
            for kind, names in (("zone", [z[0] for z in ZONES]), ("segment", h.seg_names)):
                ssum = sum(rob[1][(sp, n)] for n in names)
                worst = max(worst, float(np.max(np.abs(ssum - tot)) / (np.max(np.abs(tot)) or 1.0)))
        ok = worst < 1e-6
        rows.append(["Zones and segments add up to the whole slope (hourly records)", f"<span class='{'ok' if ok else 'bad'}'>{'pass' if ok else 'FAIL'}</span>",
                     f"largest difference {worst:.1e} of the largest value, over {len(h.region_species())} species"])
    else:
        rows.append(["Hourly records", "<span class='bad'>missing</span>", "<code>bgc_sources.dat</code> or <code>bgc_sources_by_region.dat</code> not found"])
    if obs is not None:
        worst = 0.0
        for sp in ("CO2", "CH4", "O2"):
            if sp in obs[1]:
                snap = (h.source_density(sp) * h.dz[None, :, None] * h.plan[None, None, :]).sum((1, 2))
                ref = np.interp(h.days, obs[0], obs[1][sp])
                worst = max(worst, float(np.max(np.abs(snap[1:] - ref[1:])) / (np.max(np.abs(ref)) or 1.0)))
        ok = worst < 1e-6
        rows.append(["Cell source fields × cell volume against the hourly record at the snapshot times (CO₂, CH₄, O₂)",
                     f"<span class='{'ok' if ok else 'bad'}'>{'pass' if ok else 'FAIL'}</span>", f"largest difference {worst:.1e} of the largest value"])
    Hg, Ag, _, _ = h.biomass()
    bad = [name for name, arr in (("biomass", Hg), ("autotroph biomass", Ag), ("sources", np.array([h.run.f(h.source_field(sp)) for sp in h.components])),
                                  ("saturation", h.run.f("saturation_liquid")), ("temperature", h.run.f("temperature")))
           if not np.isfinite(arr).all()]
    rows.append(["All values finite (biomass, sources, saturation, temperature)", f"<span class='{'bad' if bad else 'ok'}'>{'FAIL' if bad else 'pass'}</span>",
                 ("not finite: " + ", ".join(bad)) if bad else f"{h.geo.ncell} cells × {len(h.days)} snapshots"])
    mn = float(min(Hg.min(), Ag.min()))
    rows.append(["Biomass never negative", f"<span class='{'ok' if mn >= 0 else 'bad'}'>{'pass' if mn >= 0 else 'FAIL'}</span>", f"smallest value {mn:.2e} g m⁻²"])
    dt = np.diff(h.days)
    rows.append(["Snapshot spacing", "<span class='ok'>info</span>", f"{len(h.days)} snapshots, {dt.min():.3g} to {dt.max():.3g} days apart"])
    comp = []
    for sp in ("CO2", "O2", "N2", "N2O", "NO3"):
        b = h.snapshot_bias(sp)
        nog = h.net_over_gross(sp)
        if b is not None and nog is not None and nog >= 0.1:
            comp.append(f"{LABEL[sp]} {b:.2f}")
            c.metrics.setdefault("snapshot_over_hourly", {})[sp] = b
        elif b is not None:
            comp.append(f"{LABEL[sp]} n/a (net production and consumption almost cancel)")
    if comp:
        rows.append(["Sampling the source once a day", "<span class='ok'>info</span>",
                     "the daily snapshots, each held for a day, give this fraction of the hourly record's total over the run: " + ", ".join(comp) +
                     ". Totals and the series by region come from the hourly records; the cell maps are drawn from the snapshots, so the "
                     "pattern in space is exact for the instant of the snapshot and the magnitude is not."])
    row = clock_row(h.run, c.metrics)
    if row:
        rows.append(row)
    page.table(["Check", "Result", "Detail"], rows, text=True)
    page.h3("Definitions")
    page.table(["Quantity", "Definition"], [
        ["Position", "distance of a column's centre from the top of the slope (x = 0) in metres; the 100 columns are 10 m wide. Segments are 200 m long (20 columns)."],
        ["Depth", "vertical distance below the surface of the column; the depth axes of the maps are square-root scales."],
        ["Zones", "soil 0–2 m, weathered shale 2–6 m, fresh shale below 6 m, by the depth of the cell centre (the zone regions of the input)."],
        ["Biomass", "<code>heter_biomass.k</code> and <code>autor_biomass.k</code>: element (C, N, P) fastest, then pool within the group, then group, then (heterotrophs) "
                    "the substrate complex. g per m² of ground in each layer; the slope mean weights the columns by their plan area."],
        ["Source term", "<code>subsurface_ecosim_mole_fraction_source.i</code> [mol m⁻³ s⁻¹] of component i, positive = EcoSIM adds it to the water; × the "
                        "species' weight × 86400 = g m⁻³ d⁻¹ in EcoSIM's mass unit; × the cell thickness = per m² of ground."],
        ["Hourly records", "<code>bgc_sources.dat</code> (whole slope) and <code>bgc_sources_by_region.dat</code> (zones and segments): the integral of the source "
                           "over the region, hourly, in ATS mol s⁻¹; ÷ the region's ground area = per m²."],
        ["Budget 'exchange'", "(inventory at the end − inventory at the start) − Σ hourly source: what the EcoSIM source does not explain, i.e. transport across the "
                              "boundaries plus anything the transport solver adds or removes."],
        ["Denitrification", "net N₂ + N₂O source, g N. Not EcoSIM's denitrification rate, which is not output."],
        ["Respiration", "net CO₂ source, g C: microbial CO₂ release less the CO₂ the autotrophs fix."],
        ["Calendar", (f"365-day years, day 0 = {calendar_label(c.start_doy)}" if c.start_doy is not None else "day counts only")],
    ], text=True)
    species_weights_table(page, h)


# ---------------------------------------------------------------------------------------------------------------------
def build_hill_report(run, out=None, title=None, name=None, zmax=None, tmax=None):
    """Writes report.html and metrics.json to `out` (default docs/reports/<name>) and returns the path of the HTML."""
    h = HillRun(run, tmax=tmax)
    if zmax is None:
        zmax = 6.0 if h.total_depth > 6.0 else None
    if name is None:
        name = h.name + "_ats"
    c = HillCtx(h, zmax)
    out = Path(out) if out else DOCS_REPORTS / slug(name)
    out.mkdir(parents=True, exist_ok=True)
    page = MicrobePage()
    page.section("summary", "Summary")
    section_summary(page, c)
    page.section("setup", "1 · The run", "What was run: the hillslope, the period, the transported species and the microbial groups.")
    section_setup(page, c)
    section_env(page, c)
    section_biomass(page, c)
    section_respiration(page, c)
    section_denitrification(page, c)
    section_transport(page, c)
    section_checks(page, c)
    title = title or f"ATS-EcoSIM microbial model on a hillslope: {h.name}"
    sub = (f"ATS-EcoSIM only · {h.nC} columns × {h.nL} layers · {h.days[-1]:.0f} days · {len(h.components)} transported species · generated "
           f"{datetime.date.today().isoformat()} by tools/ats_microbe_report.py")
    page.end()
    path = out / "report.html"
    path.write_text(page.render(title, sub, "Generated from the run outputs; nothing here was edited by hand."))
    (out / "metrics.json").write_text(json.dumps(c.metrics, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    return path
