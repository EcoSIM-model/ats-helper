"""Assembling the ATS-EcoSIM microbial report: sections, tables and the metrics file. See cli.py for the command line.

The report reads one run's output (ATS-EcoSIM only, a single column) and describes what the microbial model did: the biomass of
the heterotrophic and autotrophic functional groups (C, N and P), the production and consumption of CO2, O2 and CH4 and of
every other transported species, and how the dissolved species move. Every number comes from the run's files; the sentences that
state a number are written from it.
"""
import datetime
import html
import json
import re
from pathlib import Path

import numpy as np

from geochem_report.data import RunError
from geochem_report.page import Page

from . import figures as F
from .data import BASIS, ELEMENT_PER_MOLECULE, ELEMENTS, LABEL, MicrobeRun, calendar_label, ecosim_clock
from .mechanisms import MECH, NOTE_NO_SOURCE, alternation, evidence, layer_bands, minority_windows, sign_summary, window_text

DOCS_REPORTS = Path(__file__).resolve().parents[2] / "docs" / "reports"
TRANSPORT_ORDER = ["CO2", "O2", "CH4"]


def slug(text):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_") or "report"


def fnum(x, digits=3):
    if x is None or not np.isfinite(x):
        return "&ndash;"
    if x == 0:
        return "0"
    a = abs(x)
    if a >= 1e5 or a < 1e-2:
        return f"{x:.2e}"
    if a >= 100:
        return f"{x:,.0f}"
    return f"{x:.{digits}g}"


def lcfirst(text):
    """Lower-case the first letter only (group names carry N2 and acronyms)."""
    return text[:1].lower() + text[1:]


def coincident(m, groups, arr, tol=0.05):
    """Names of pairs of groups whose carbon stays within `tol` of each other at every time both are present (their curves lie on top
    of each other in a figure)."""
    out = []
    for i in range(len(groups)):
        for j in range(i + 1, len(groups)):
            a, b = arr[i], arr[j]
            ok = (a > 0) & (b > 0)
            if ok.sum() > 0.9 * len(a) and (a > 0).sum() == (b > 0).sum() and np.max(np.abs(a[ok] / b[ok] - 1.0)) < tol:
                out.append((groups[i][0], groups[j][0]))
    return out


class MicrobePage(Page):
    """The report page; every figure is closed once it is embedded (the report makes a dozen and more)."""

    def render(self, title, sub, footer=""):
        return super().render(title, sub, footer).replace("</style>", MECH_CSS + "</style>", 1)

    def figure(self, fig, alt, caption):
        super().figure(fig, alt, caption)
        F.plt.close(fig)


class Ctx:
    """The run and the quantities several sections use."""

    def __init__(self, m, zmax):
        self.m = m
        self.zmax = zmax
        self.start_doy = m.inp["start_doy"] if m.inp["start_doy"] is not None else (m.pair or {}).get("start_doy")
        self.metrics = {}

    def depth_note(self):
        return (f" The depth axes show the top {self.zmax:g} m of the {self.m.total_depth:g} m column."
                if self.zmax is not None and self.zmax < self.m.total_depth - 1e-9 else "")

    def date(self, day):
        if self.start_doy is None:
            return f"day {day:.0f}"
        return f"day {day:.0f} (about {calendar_label(self.start_doy + day)})"


# ---------------------------------------------------------------------------------------------------------------------
# summary
# ---------------------------------------------------------------------------------------------------------------------
def gas_totals(m, sp):
    """Cumulative source, dissolved change and exchange of a species, in EcoSIM mass units [g m-2]."""
    ser = m.source_series(sp)
    inv = m.inventory(sp).sum(1)
    cum = float(ser["cum"][-1]) * m.mw[sp]
    d = float(inv[-1] - inv[0]) * m.mw[sp]
    return cum, d, d - cum


def section_summary(page, c):
    m = c.m
    mic_c = m.heter_total(0) + m.autor_total(0)
    ip = int(np.argmax(mic_c))
    items = [(f"{mic_c[0]:.0f} → {mic_c[-1]:.0f} g C m⁻²", f"microbial carbon, day 0 → day {m.days[-1]:.0f}; peak {mic_c[ip]:.0f} g C m⁻² on day {m.days[ip]:.0f}"),
             (f"{m.heter_total(0)[-1]:.0f} + {m.autor_total(0)[-1]:.1f} g C m⁻²", "heterotroph + autotroph carbon on the last day")]
    for sp, what in (("CO2", "produced"), ("CH4", "produced"), ("O2", "consumed")):
        if sp in m.components:
            cum, d, _ = gas_totals(m, sp)
            items.append((f"{fnum(abs(cum))} {BASIS[sp]} m⁻²", f"{LABEL[sp]} {what} over {m.days[-1]:.0f} days (net, EcoSIM source)"))
            c.metrics[f"{sp}_cumulative_source_g_m2"] = cum
    kept = []
    for sp in ("CO2", "CH4"):
        if sp in m.components:
            cum, d, _ = gas_totals(m, sp)
            kept.append((sp, d, cum))
    if kept and sum(k[2] for k in kept) > 0:
        share = 100.0 * sum(k[1] for k in kept) / sum(k[2] for k in kept)
        items.append((f"{share:.1f} %", "of the CO₂-C and CH₄-C produced is still dissolved in the column on the last day; the rest "
                                        "crossed the column's boundaries with the water (section 6)"))
    page.kpis(items[:6])
    if m.obs() is None:
        page.callout("caution", "No hourly source record",
                     "This run has no <code>bgc_sources.dat</code>. Rates and totals of the gases and solutes are estimated from the daily "
                     "snapshots (instantaneous values at the start of each day, summed by the trapezoid rule) and can differ from the true "
                     "integral by tens of per cent where the rate changes within a day; budgets that use them can look inconsistent.")
    page.callout("caution", "How to read the gas and solute numbers",
                 "The source terms are EcoSIM's <b>net</b> rate per layer and step: a layer that makes and consumes a species at once shows "
                 "only the difference. EcoSIM hands ATS masses, and the coupling divides them by a molar weight per species "
                 "(44.01 for CO₂, 16.04 for CH₄, although EcoSIM counts both as grams of <i>carbon</i>); this report therefore gives "
                 "gas and solute quantities as masses in EcoSIM's unit (g C, g N, g P, g O₂ per m² of ground) next to ATS moles, and "
                 "never converts with the element's own molar mass. See the last section.")


def section_setup(page, c):
    m = c.m
    p = m.pair or {}
    rows = []
    if m.xml:
        rows.append(["Input", f"<code>{html.escape(Path(m.xml).name)}</code>" + (" (ATS input of the run)" if m.xml.name == "ats_match.xml" else "")])
    rows.append(["Run folder", f"<code>{html.escape(str(m.dir))}</code>"])
    status = m.status()
    if status:
        rows.append(["Run status", html.escape(status)])
    top = m.dz[0]
    rows.append(["Column", f"{m.nL} layers, {m.total_depth:g} m deep, top layer {top:.3g} m, bottom layer {m.dz[-1]:.3g} m "
                           f"(horizontal area {m.area:g} m²)"])
    if c.start_doy is not None:
        yr = m.inp["start_year"] or p.get("start_year")
        rows.append(["Period", f"{m.days[-1]:.0f} days from day {c.start_doy} of {yr or 'the first year'} (365-day years; "
                               f"{calendar_label(c.start_doy)}), {len(m.days)} daily snapshots"])
    else:
        rows.append(["Period", f"{m.days[-1]:.0f} days, {len(m.days)} daily snapshots"])
    if p.get("forcing"):
        f = p["forcing"].get("air_temperature") or []
        if len(f) > 2 and f[0] == "table":
            rows.append(["Forcing", f"<code>{html.escape(Path(str(f[1])).name)}</code> (hourly weather)"])
        elif len(f) > 1:
            rows.append(["Forcing", f"constant, air temperature {f[1]} K"])
    if p.get("T0") is not None:
        rows.append(["Start state", f"soil {p['T0']:g} K, porosity {p.get('porosity', float('nan')):g}"
                                    + (f", initial head {p['head']:g} m" if p.get("head") is not None else "")])
    rows.append(["Transported species", f"{len(m.components)}: " + ", ".join(LABEL.get(s, s) for s in m.components)])
    g = m.inp["gaseous"]
    if g is not None:
        d = m.inp["diffusion"]
        rows.append(["Gases in transport", f"number of gaseous components = {g}; molecular diffusion of {d if d is not None else '?'} species: "
                     + ("every species, gases included, is carried only dissolved in the liquid" if g == 0 else "a gas phase is carried")])
    h, a = m.heter_groups, m.autor_groups
    rows.append(["Microbial groups", f"{len(h)} heterotrophic, {len(a)} autotrophic functional groups, each in 3 pools; the "
                                     f"heterotrophs in 5 substrate complexes (3 elements: C, N, P)"])
    rows.append(["Hourly source record", "yes (<code>bgc_sources.dat</code>)" if m.obs() is not None else
                 "no: rates and totals come from the daily snapshots and are estimates (see Checks)"])
    page.table(["Item", "Value"], rows, text=True)


def section_env(page, c):
    m = c.m
    page.section("env", "2 · Environment of the microbes",
                 "Soil temperature and liquid water content against depth and time: what drives the microbial rates and moves the "
                 "dissolved species.")
    page.figure(F.environment(m, c.zmax), "temperature and water content",
                "Left: soil temperature (grey at 0 °C: blue below, red above). Right: liquid water content (saturation × porosity)." + c.depth_note())
    if m.has("saturation_ice"):
        ice = m.f("saturation_ice")
        top = ice[:, 0]
        frozen = np.where(top > 0.1)[0]
        if len(frozen):
            page.p(f"The top layer holds ice (ice saturation above 0.1) on {len(frozen)} of {len(m.days)} snapshots; the last such "
                   f"snapshot is {c.date(m.days[frozen[-1]])}.")
            c.metrics["top_layer_last_frozen_day"] = float(m.days[frozen[-1]])


# ---------------------------------------------------------------------------------------------------------------------
# biomass
# ---------------------------------------------------------------------------------------------------------------------
def _group_rows(m, groups, by, tot):
    rows, met = [], {}
    for j, (name, _, _) in enumerate(groups):
        C, N, P = by(0)[j], by(1)[j], by(2)[j]
        ip = int(np.argmax(C))
        rows.append([F.mathlabel(name).replace("$_2$", "₂"), fnum(C[0]), f"{fnum(C[ip])} ({m.days[ip]:.0f})", fnum(C[-1]),
                     fnum(N[0]), fnum(N[-1]), fnum(P[0]), fnum(P[-1]),
                     fnum(C[-1] / C[0]) if C[0] > 0 else "&ndash;",
                     fnum(C[-1] / N[-1]) if N[-1] > 0 else "&ndash;", fnum(C[-1] / P[-1]) if P[-1] > 0 else "&ndash;"])
        met[name] = {"C": [float(C[0]), float(C[ip]), float(m.days[ip]), float(C[-1])], "N": [float(N[0]), float(N[-1])],
                     "P": [float(P[0]), float(P[-1])]}
    C, N, P = tot(0), tot(1), tot(2)
    ip = int(np.argmax(C))
    rows.append([f"<b>total</b>", fnum(C[0]), f"{fnum(C[ip])} ({m.days[ip]:.0f})", fnum(C[-1]), fnum(N[0]), fnum(N[-1]), fnum(P[0]),
                 fnum(P[-1]), fnum(C[-1] / C[0]) if C[0] > 0 else "&ndash;", fnum(C[-1] / N[-1]) if N[-1] > 0 else "&ndash;",
                 fnum(C[-1] / P[-1]) if P[-1] > 0 else "&ndash;"])
    return rows, met


GROUP_HEAD = ["Functional group", "C day 0", "C peak (day)", "C last", "N day 0", "N last", "P day 0", "P last", "C last / C day 0",
              "C:N last", "C:P last"]


def section_biomass(page, c):
    m = c.m
    page.section("biomass", "3 · Microbial biomass",
                 "Mass of the living microbial biomass in grams of carbon, nitrogen and phosphorus per m² of ground, summed over the "
                 "layers of the column, the three biomass pools and (heterotrophs) the five substrate complexes. The litter layer is "
                 "not coupled, so all of it is soil.")
    page.h3("Heterotrophs and autotrophs")
    page.figure(F.biomass_totals(m), "heterotroph and autotroph C, N and P",
                "Column totals against time: carbon (left), nitrogen (middle), phosphorus (right); heterotrophs solid, autotrophs dashed.")
    hC, aC = m.heter_total(0), m.autor_total(0)
    ihp, iap = int(np.argmax(hC)), int(np.argmax(aC))
    page.p(f"Heterotroph carbon starts at {fnum(hC[0])} g C m⁻², peaks at {fnum(hC[ihp])} g C m⁻² on {c.date(m.days[ihp])} and ends at "
           f"{fnum(hC[-1])} g C m⁻² ({100 * hC[-1] / hC[0]:.0f} % of the start). Autotroph carbon goes from {fnum(aC[0])} to a peak of "
           f"{fnum(aC[iap])} g C m⁻² on {c.date(m.days[iap])} and ends at {fnum(aC[-1])} g C m⁻². The autotrophs are "
           f"{100 * aC[0] / (aC[0] + hC[0]):.0f} % of the microbial carbon at the start and {100 * aC[-1] / (aC[-1] + hC[-1]):.0f} % at the end.")
    c.metrics["heter_C_g_m2"] = {"start": float(hC[0]), "peak": float(hC[ihp]), "peak_day": float(m.days[ihp]), "end": float(hC[-1])}
    c.metrics["autor_C_g_m2"] = {"start": float(aC[0]), "peak": float(aC[iap]), "peak_day": float(m.days[iap]), "end": float(aC[-1])}
    rows = []
    for e in range(3):
        h, a = m.heter_total(e), m.autor_total(e)
        rows.append([f"{ELEMENTS[e]} [g m⁻²]", fnum(h[0]), fnum(h.max()), fnum(h[-1]), fnum(a[0]), fnum(a.max()), fnum(a[-1])])
    page.table(["Element", "heterotrophs, day 0", "peak", "last", "autotrophs, day 0", "peak", "last"], rows,
               caption="Data table of the figure above.")

    page.h3("Heterotrophs by functional group")
    fig, zero = F.heter_groups(m)
    co = coincident(m, m.heter_groups, m.heter_by_group(0))
    page.figure(fig, "heterotroph groups C, N and P",
                "Carbon, nitrogen and phosphorus of each heterotrophic functional group, summed over the column (logarithmic axes). "
                "Anaerobic groups (fermenters, methanogens, anaerobic N₂-fixers) are dashed."
                + ("".join(f" {F.mathlabel(a).replace('$_2$', '₂')} and {lcfirst(F.mathlabel(b).replace('$_2$', '₂'))} stay within 5 % of each "
                           "other in carbon, so their curves lie on top of each other (the earlier group is drawn thicker)." for a, b in co)))
    hrows, hmet = _group_rows(m, m.heter_groups, m.heter_by_group, m.heter_total)
    page.table(GROUP_HEAD, hrows, caption="Heterotrophic functional groups: g per m² of ground (C:N and C:P are mass ratios).")
    c.metrics["heter_groups"] = hmet
    j = int(np.argmax(hC))
    byg = m.heter_by_group(0)
    big = int(np.argmax(byg[:, j]))
    big_end = int(np.argmax(byg[:, -1]))
    page.p(f"At the carbon peak of the heterotrophs ({c.date(m.days[j])}) the largest group is "
           f"<b>{html.escape(F.mathlabel(m.heter_groups[big][0]).replace('$_2$', '₂'))}</b> with {fnum(byg[big, j])} g C m⁻² "
           f"({100 * byg[big, j] / hC[j]:.0f} % of the heterotrophs); on the last day it is "
           f"<b>{html.escape(F.mathlabel(m.heter_groups[big_end][0]).replace('$_2$', '₂'))}</b> with {fnum(byg[big_end, -1])} g C m⁻² "
           f"({100 * byg[big_end, -1] / hC[-1]:.0f} %)."
           + (f" {html.escape(', '.join(zero))} {'is' if len(zero) == 1 else 'are'} zero in every layer at every time: "
              "the model setup seeds no population of it." if zero else ""))

    page.h3("Autotrophs by functional group")
    fig, zero_a = F.autor_groups(m)
    co = coincident(m, m.autor_groups, m.autor_by_group(0))
    page.figure(fig, "autotroph groups C, N and P",
                "The same for the autotrophic functional groups (the anaerobic ones dashed)."
                + ("".join(f" {a} and {b} stay within 5 % of each other in carbon, so their curves lie on top of each other (the earlier "
                           "group is drawn thicker)." for a, b in co)))
    arows, amet = _group_rows(m, m.autor_groups, m.autor_by_group, m.autor_total)
    page.table(GROUP_HEAD, arows, caption="Autotrophic functional groups: g per m² of ground.")
    c.metrics["autor_groups"] = amet
    page.table(["Group", "what it does"], [[html.escape(F.mathlabel(n).replace("$_2$", "₂")), d] for n, d, _ in m.heter_groups + m.autor_groups],
               caption="The functional groups (names from EcoSIM's group list; heterotrophs first).", text=True)

    page.h3("Composition and structure of the biomass")
    page.figure(F.stoichiometry(m), "C:N and C:P of the biomass",
                "Mass ratios of carbon to nitrogen (left) and to phosphorus (right) of the heterotroph and autotroph totals.")
    page.figure(F.heter_structure(m), "heterotroph pools and complexes",
                "Heterotroph carbon in the kinetic, recalcitrant and reserve pools (left) and on each substrate complex (right).")
    page.figure(F.biomass_depth_time(m, c.zmax), "biomass against depth and time",
                "Carbon per m³ of soil against depth and time, same colour scale in both panels." + c.depth_note())
    h_layers = m.heter_layers(0)
    zb = h_layers[-1] / h_layers[-1].sum() if h_layers[-1].sum() > 0 else None
    if zb is not None:
        top1 = float(zb[m.top[1:] <= 1.0 + 1e-9].sum())
        page.p(f"On the last day {100 * top1:.0f} % of the heterotroph carbon is in the top metre of the column.")


# ---------------------------------------------------------------------------------------------------------------------
# production and consumption
# ---------------------------------------------------------------------------------------------------------------------
def species_with_source(m):
    out = []
    for s in m.components:
        ser = m.source_series(s)
        if np.nanmax(np.abs(ser["mean"])) > 0 or np.abs(m.source_density(s)).max() > 0:
            out.append(s)
    return out


def layer_share(m, sp, depth=1.0):
    """Share of the net source in the top `depth` m, summed over the daily snapshots from day 1 (signed; the day-0 snapshot is the
    state before the first step and holds no source)."""
    s = m.source_area(sp)[1:]
    tot = s.sum()
    if tot == 0:
        return None
    return float(s[:, m.top[1:] <= depth + 1e-9].sum() / tot)


def opposite_share(m, sp):
    """Smaller / larger of the summed positive and negative layer rates over the snapshots: 0 where every layer has the same sign."""
    s = m.source_area(sp)
    p, n = s[s > 0].sum(), -s[s < 0].sum()
    return float(min(p, n) / max(p, n)) if max(p, n) > 0 else 0.0


MECH_CSS = """
.mech{border:1px solid var(--grid);border-radius:8px;padding:10px 16px 6px;margin:8px 0 22px;background:#fafaf8}
.mech p{margin:6px 0;max-width:110ch;font-size:14px}.mech h4{margin:8px 0 2px;font-size:12.5px;color:var(--ink2);text-transform:uppercase;letter-spacing:.04em}
.mech ul{margin:2px 0 6px;padding-left:18px;font-size:14px}.mech li{margin:3px 0}.mech .cols{display:grid;grid-template-columns:1fr 1fr;gap:0 28px}
@media (max-width:760px){.mech .cols{grid-template-columns:1fr}}
"""


def mechanism_block(page, c, sp):
    """What makes and what uses a species in the model, what decides its sign, and what this run's net source did."""
    m = c.m
    info = MECH[sp]
    y = m.source_series(sp)["mean"]
    sg = sign_summary(y)
    pos_txt = "every day" if sg["pos"] == 1.0 else f"{100 * sg['pos']:.0f} % of the days"
    neg_txt = "every day" if sg["neg"] == 1.0 else f"{100 * sg['neg']:.0f} % of the days"
    if sg["neg"] == 0 and sg["pos"] > 0:
        run = f"In this run the daily net source is positive on {pos_txt}; it never changes sign."
    elif sg["pos"] == 0 and sg["neg"] > 0:
        run = f"In this run the daily net source is negative on {neg_txt}; it never changes sign."
    else:
        wins, minority = minority_windows(y)
        mname = "positive" if minority > 0 else "negative"
        run = (f"In this run the daily net source is positive on {100 * sg['pos']:.1f} % of the days and negative on {100 * sg['neg']:.1f} %, "
               f"and changes sign {sg['changes']} times.")
        if wins:
            run += (f" The {mname} days are " if len(wins) > 1 or wins[0][0] != wins[0][1] else f" The {mname} day is ") + \
                   ", ".join(f"{a}" if a == b else f"{a}-{b}" for a, b, _ in wins[:6]) + \
                   (f" (the first 6 of {len(wins)} runs)" if len(wins) > 6 else "") + "."
    opp = opposite_share(m, sp)
    if opp > 0.005:
        run += (f" Layers of both signs exist at the same time (on the daily snapshots the smaller of the summed producing and consuming "
                f"layer rates is {100 * opp:.0f} % of the larger).")
        bands = layer_bands(m, sp)
        if bands:
            run += f" On most snapshots the net is {bands}; the column net is the sum over the layers."
    alt = alternation(m, sp)
    if alt is not None and alt[0] >= 0.05 and sp != "H2":
        run += (f" At hourly resolution the sign differs between consecutive hours in {100 * alt[0]:.0f} % of the hours, and {100 * alt[1]:.0f} % "
                "of the days contain hours of both signs: the daily net mixes hours of production and consumption.")
    ev = " ".join(evidence(sp, m, c, y))
    lis = lambda items: "<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>"
    page.raw('<div class="mech">'
             f'<p><b>The net source is:</b> {info["term"]}.</p>'
             f'<div class="cols"><div><h4>Production</h4>{lis(info["produce"])}</div><div><h4>Consumption</h4>{lis(info["consume"])}</div></div>'
             f'<p><b>What decides the sign.</b> {info["flip"]}</p>'
             f'<p><b>In this run.</b> {run} {ev}</p></div>')
    c.metrics.setdefault("sign", {})[sp] = {"positive_days": sg["pos"], "negative_days": sg["neg"], "sign_changes": sg["changes"]}


def section_gases(page, c):
    m = c.m
    sp = [s for s in TRANSPORT_ORDER if s in m.components]
    if not sp:
        return
    page.section("gases", "4 · Production and consumption of CO₂, O₂ and CH₄",
                 "What EcoSIM's microbes (and the soil organic matter they decompose) add to the water of the column or take out of it: "
                 "the source term ATS receives from EcoSIM, in EcoSIM's mass unit. Production (EcoSIM adds the gas to the water) is blue and "
                 "above zero, consumption (EcoSIM takes it out) is red and below zero. Each gas has its own figure: the net source per day "
                 "(line and fill on a symmetric logarithmic axis, linear within 0.1 % of the largest value), its cumulative sum, and the "
                 "net source of each layer against depth and time, followed by what produces and consumes it. "
                 + ("The record is hourly (<code>bgc_sources.dat</code>)." if m.obs() is not None else
                    "The run has no hourly record: the rates are instantaneous values at the daily snapshots."))
    ends = {}
    rows = []
    for s in sp:
        ser = m.source_series(s)
        k = m.mw[s] * 86400.0
        mean = ser["mean"] * k
        ip = int(np.argmax(np.abs(mean)))
        cum, d_inv, exch = gas_totals(m, s)
        real = cum / m.mw[s] * m.mw[s] / ELEMENT_PER_MOLECULE[s]                 # moles of the molecule
        ends[s] = (real, cum)
        sh = layer_share(m, s, 1.0)
        rows.append([LABEL[s], BASIS[s] + " m⁻²", fnum(cum), fnum(real), fnum(cum / m.mw[s]), fnum(np.median(np.abs(mean))),
                     f"{fnum(mean[ip])} ({ser['edges'][ip]:.0f})",
                     (f"{100 * sh:.0f} %" if sh is not None else "&ndash;")])
        c.metrics.setdefault("gases", {})[s] = {"cumulative_g_m2": cum, "cumulative_mol_molecule_m2": real,
                                                "cumulative_atsmol_m2": cum / m.mw[s], "peak_daily_g_m2_d": float(mean[ip]),
                                                "peak_day": float(ser["edges"][ip])}
    page.table(["Gas", "mass unit", "net over the run", "= mol of the molecule m⁻²", "= ATS mol m⁻²", "median daily [g m⁻² d⁻¹]",
                "largest daily value (day)", "share made in the top metre"], rows,
               caption="Net production (positive) or consumption (negative) of each gas, from the hourly record. The share in the top "
                       "metre is of the net source summed over the daily snapshots from day 1 (it leaves out the start-up day).")
    txt = []
    if "CO2" in sp and "CH4" in sp:
        cc, ch = ends["CO2"][1], ends["CH4"][1]
        if cc > 0 and ch > 0:
            txt.append(f"The net CH₄-C produced is {ch / cc:.2f} times the net CO₂-C produced ({fnum(ch)} against {fnum(cc)} g C m⁻²).")
    if "O2" in sp and "CO2" in sp and ends["O2"][1] < 0 < ends["CO2"][1]:
        o = -ends["O2"][1]
        txt.append(f"The O₂ consumed ({fnum(o)} g O₂ m⁻²) is {fnum(ends['CO2'][1] / o)} g of CO₂-C produced per g of O₂. Oxidizing organic "
                   f"matter with O₂ takes about 2.7 g O₂ per g C (carbohydrate): the O₂ EcoSIM takes from the water is "
                   f"{100 * (o / 2.67) / ends['CO2'][1]:.1f} % of what aerobic oxidation of the CO₂-C produced would need, so most of the "
                   "CO₂ is not made by respiration with the O₂ of the water.")
    if "CO2" in sp or "CH4" in sp:
        hC = m.heter_total(0)
        for s in [x for x in ("CO2", "CH4") if x in sp][:1]:
            ser = m.source_series(s)
            ip = int(np.argmax(np.abs(ser["mean"])))
            txt.append(f"The largest daily {LABEL[s]} production is on {c.date(ser['edges'][ip] + 0.5)}; the heterotroph carbon peaks on "
                       f"{c.date(m.days[int(np.argmax(hC))])}.")
    for t in txt:
        page.p(t)
    page.p("How much of this stays in the column, and how much leaves with the water, is in section 6.")
    if "O2" in m.components:
        conc = m.mole_fraction("O2")
        low = conc[-1] < 0.01 * conc[0].max()
        if low.any():
            c.metrics["O2_layers_below_1pct_last_day"] = int(low.sum())
    for s in sp:
        page.h3(LABEL[s])
        page.figure(F.species_figure(m, s, c.zmax), f"net source of {s}",
                    f"{LABEL[s]}: net source per day, cumulative, and per layer (instantaneous at the daily snapshots; blue = EcoSIM adds "
                    f"{LABEL[s]} to the water, red = takes it out)." + c.depth_note())
        mechanism_block(page, c, s)


PRESENT_ORDER = ["DOC", "acetate", "H2", "DON", "DOP", "NH4", "NO3", "NO2", "N2O", "N2", "H2PO4", "H1PO4"]


def section_species(page, c):
    m = c.m
    sps = species_with_source(m)
    silent = [s for s in m.components if s not in sps]
    others = [s for s in PRESENT_ORDER if s in sps and s not in TRANSPORT_ORDER] + \
             [s for s in sps if s not in PRESENT_ORDER and s not in TRANSPORT_ORDER]
    page.section("species", "5 · Production and consumption of the other species",
                 "The same net source for every other transported species that EcoSIM exchanges with the water (CO₂, O₂ and CH₄ are in "
                 "section 4): first an overview, then one figure per species with what produces and consumes it and what makes its net "
                 "source change sign. Each figure shows, in EcoSIM's mass unit: the net source per day (production blue above zero, "
                 "consumption red below, symmetric logarithmic axis), its cumulative sum, and the net source of each layer against depth "
                 "and time.")
    rows = []
    for s in sps:
        ser = m.source_series(s)
        cum = float(ser["cum"][-1])
        mean = ser["mean"] * 86400.0
        ip = int(np.argmax(np.abs(mean)))
        opp = opposite_share(m, s)
        sg = sign_summary(ser["mean"])
        kind = "net production" if cum > 0 else "net consumption"
        rows.append([LABEL[s], kind, f"{100 * sg['pos']:.0f} / {100 * sg['neg']:.0f} %", fnum(cum), f"{fnum(cum * m.mw[s])} {BASIS[s]}",
                     f"{ser['edges'][ip]:.0f}", f"{100 * opp:.0f} %" if opp > 0.005 else "none"])
        c.metrics.setdefault("species_net", {})[s] = {"atsmol_m2": cum, "mass_g_m2": cum * m.mw[s], "basis": BASIS[s]}
    page.table(["Species", "over the run", "days positive / negative", "net source [ATS mol m⁻²]", "in EcoSIM mass [m⁻²]",
                "day of the largest daily value", "layers of the opposite sign"], rows,
               caption="Cumulative net source of each species (hourly record: exact). 'Layers of the opposite sign': the smaller of the "
                       "summed producing and consuming layer rates over the daily snapshots as a share of the larger one; where it is "
                       "not 'none', the species is made in some layers and used in others at the same time (an indication only: "
                       "the snapshots are single hours).")
    if silent:
        page.p("No source term at all: " + "; ".join(f"{LABEL.get(s, s)}: {NOTE_NO_SOURCE.get(s, 'no exchange with EcoSIM')}" for s in silent))
    first = []
    for s in sps:
        ser = m.source_series(s)
        n1 = float(np.interp(1.0, ser["cum_t"], ser["cum"]))
        tot = float(ser["cum"][-1])
        if tot != 0 and abs(n1) >= 0.25 * abs(tot):
            first.append(f"{LABEL[s]} ({fnum(n1)} of {fnum(tot)} mol m⁻²)")
    if first and m.obs() is not None:
        page.p("<b>Start-up day.</b> The first day of the run is a transient from the initial state; for these species it holds a quarter "
               "or more of the run's net total (first day of the total): " + ", ".join(first) + ".")
    page.p("A net source hides gross flows inside a layer: EcoSIM's per-process rates (respiration, methanogenesis, methane oxidation, "
           "nitrification, denitrification) are not handed to ATS, so this report cannot separate, for example, CH₄ made by methanogens "
           "from CH₄ oxidized by methanotrophs in the same layer. The descriptions below come from EcoSIM's source "
           "(<code>MicBGCFGMod.F90</code> and the guild modules of the merged build); what \"In this run\" says comes from this run's output.")
    for s in others:
        page.h3(LABEL[s])
        page.figure(F.species_figure(m, s, c.zmax), f"net source of {s}",
                    f"{LABEL[s]}: net source per day, cumulative, and per layer (instantaneous at the daily snapshots; blue = EcoSIM adds "
                    f"{LABEL[s]} to the water, red = takes it out)." + c.depth_note())
        mechanism_block(page, c, s)


# ---------------------------------------------------------------------------------------------------------------------
# transport
# ---------------------------------------------------------------------------------------------------------------------
def section_transport(page, c):
    m = c.m
    sps = species_with_source(m)
    gas = [s for s in TRANSPORT_ORDER if s in m.components]
    sol = [s for s in ("DOC", "acetate", "NH4", "NO3", "DON", "H2PO4") if s in m.components][:6]
    g = m.inp["gaseous"]
    lede = ("How the dissolved species move after EcoSIM has put them into (or taken them out of) the water: the water flux, the resulting "
            "concentration fields and the budget of each species in the column. ")
    if g == 0:
        lede += ("In this input every species is transported only in the liquid (<code>number of gaseous components</code> = 0"
                 + (", no molecular diffusion" if not m.inp["diffusion"] else "") + "): a gas moves with the water between cells and "
                 "leaves the column only with the water that crosses its boundaries.")
    page.section("transport", "6 · Transport of solutes and gases", lede)
    page.h3("Water movement")
    page.figure(F.water_flux(m, c.zmax), "vertical water flux", "Left: vertical Darcy velocity of each cell against depth and time. "
                "Right: the velocity in three layers (symmetric logarithmic axis). Upward flow (evaporation) carries dissolved species towards "
                "the surface, downward flow (infiltration, snowmelt) carries them down." + c.depth_note())
    q = m.f("darcy_velocity.z") * 86400.0 * 1000.0
    page.p(f"The largest vertical velocity is {np.nanmax(np.abs(q)):.1f} mm d⁻¹; the bottom layer's is at most {np.nanmax(np.abs(q[:, -1])):.2g} mm d⁻¹ "
           f"and the top layer's {np.nanmax(np.abs(q[:, 0])):.2g} mm d⁻¹.")
    c.metrics["max_abs_darcy_mm_d"] = {"column": float(np.nanmax(np.abs(q))), "bottom": float(np.nanmax(np.abs(q[:, -1]))),
                                       "top": float(np.nanmax(np.abs(q[:, 0])))}
    if gas:
        page.h3("Dissolved gases")
        if g == 0 and not m.inp["diffusion"]:
            page.p("With no gas phase and no molecular diffusion in this input, a dissolved gas is replaced only by the water that moves "
                   "through the column: where EcoSIM takes up O₂ faster than the water brings it, the O₂ concentration stays near zero, and "
                   "CO₂ and CH₄ made faster than the water removes them accumulate.")
        idx = sorted({int(np.argmin(np.abs(m.days - d))) for d in (0, 10, 100, 200, 400, m.days[-1])})
        page.figure(F.conc_maps(m, gas, zmax=c.zmax, profiles=idx), "dissolved gases against depth and time",
                    "Concentration in the water, in EcoSIM's mass unit (g C, or g O₂, per m³ of water = mg L⁻¹) from the mole fraction, the "
                    "molar density of the water and the coupling's molar weight. Top: against depth and time (logarithmic colour scale over "
                    "six decades; zero shows as the lightest colour). Bottom: profiles on selected days, light = early, dark = late." + c.depth_note())
    if sol:
        page.h3("Dissolved organic matter and nutrients")
        page.figure(F.conc_maps(m, sol, zmax=c.zmax), "dissolved solutes against depth and time",
                    "Concentration in the water of the dissolved organic matter and nutrients that carry most of the exchange (EcoSIM mass "
                    "unit per m³ of water; zero shows as the lightest colour)." + c.depth_note())
    # budget
    page.h3("Budget of each species in the column")
    fig, bud = F.budget_grid(m, sps)
    page.figure(fig, "column budget of each species",
                "Black: cumulative EcoSIM source (hourly record), integrated over the column. Aqua: change of what the column holds. "
                "Orange, dashed: the difference, i.e. what the transport exchanged with the outside of the column (negative: left "
                "the column). In ATS moles per m² of ground.")
    # what the water can carry through the bottom face at most: |q| x molar density x mole fraction of the bottom layer, integrated
    q_bot = np.abs(m.f("darcy_velocity.z")[:, -1])
    rho_bot = m.f("molar_density_liquid")[:, -1]
    rows, bound = [], {}
    for s in sps:
        d_inv, cum, exch = bud[s]
        inv0 = float(m.inventory(s).sum(1)[0])
        mf = m.mole_fraction(s)
        zshare = float((mf == 0).mean())
        ratio = abs(cum) / inv0 if inv0 > 0 else float("nan")
        bound[s] = float(np.trapezoid(q_bot * rho_bot * mf[:, -1], m.days * 86400.0))
        if abs(exch) <= 0.02 * max(abs(cum), abs(d_inv), 1e-30):
            reading = "closes"
        elif cum > 0 and exch < 0:
            reading = "left the column"
        elif cum < 0 and exch > 0:
            reading = "mass added: sink above the stock"
        else:
            reading = "exchange"
        rows.append([LABEL[s], fnum(inv0), fnum(cum), fnum(d_inv), fnum(exch), fnum(bound[s]),
                     fnum(ratio) if np.isfinite(ratio) else "&ndash;", f"{100 * zshare:.1f} %", reading])
        c.metrics.setdefault("budget_atsmol_m2", {})[s] = {"initial": inv0, "source": cum, "column_change": d_inv, "exchange": exch,
                                                           "bottom_bound": bound[s], "zero_concentration_share": zshare}
    page.table(["Species", "in the column, day 0", "Σ EcoSIM source", "change in the column", "exchange (difference)",
                "bottom boundary: at most", "|Σ source| / day-0 stock", "cells at exactly zero", "reading"], rows,
               caption="Budget over the run in ATS moles per m² (a mole of CO₂, CH₄, N₂O, ... is the coupling's, see the last section). "
                       "'Bottom boundary: at most' is the largest amount the water could have carried through the bottom face "
                       "(|Darcy velocity| × molar density × mole fraction of the bottom layer, from the daily snapshots). 'Cells at "
                       "exactly zero': share of all cell-snapshots whose mole fraction is exactly 0.")
    leaving = [s for s in sps if bud[s][1] > 0 and bud[s][2] < -0.02 * bud[s][1]]
    if leaving:
        worst_bound = max(bound[s] / abs(bud[s][2]) for s in leaving)
        page.callout("caution", "Species that left the column",
                     ", ".join(f"{LABEL[s]} ({100 * -bud[s][2] / bud[s][1]:.0f} % of the production)" for s in leaving) +
                     " have a negative exchange: they crossed the column's boundaries. A share above 100 % means the column also lost "
                     f"part of what it held at the start. The water can carry at most {100 * worst_bound:.2g} % of any of these exchanges "
                     "through the bottom face (bound in the table), and the column has no other boundary than its top: by elimination "
                     "they left through the top, in water flowing upward (evaporation). The water flux across the top face is not in the "
                     "output, so this is not measured. The concentration maps show where the species piled up before they left.")
    floored = [s for s in sps if bud[s][1] < 0 and bud[s][2] > 0.02 * -bud[s][1]]
    if floored:
        worst_bound = max(bound[s] / abs(bud[s][2]) for s in floored)
        frac = [100 * bud[s][2] / -bud[s][1] for s in floored]
        page.callout("caution", "Sinks larger than the stock: mass added by the transport step",
                     ", ".join(f"{LABEL[s]} (EcoSIM took up {fnum(abs(bud[s][1]) / max(float(m.inventory(s).sum(1)[0]), 1e-30))} times "
                               f"the day-0 stock; exactly zero in {100 * float((m.mole_fraction(s) == 0).mean()):.1f} % of the cell-snapshots)"
                               for s in floored) +
                     f". The exchange of these species is positive and {min(frac):.0f}{'' if round(min(frac)) == round(max(frac)) else '-' + format(max(frac), '.0f')} % of the sink, although the water can "
                     f"bring in at most {100 * worst_bound:.2g} % of it through the bottom. In ATS's transport solver "
                     "(<code>Transport_ATS::InvertTccNew_</code>) a cell whose conserved quantity is not positive gets concentration "
                     "zero and the negative part is not carried forward: what the sink removed beyond the stock is added back by the "
                     "solver. For these species the exchange is that added mass, not a flux across a boundary, and their concentrations "
                     "in the maps are floored at zero where it happened.")


# ---------------------------------------------------------------------------------------------------------------------
# checks and method
# ---------------------------------------------------------------------------------------------------------------------
def clock_row(run, metrics=None):
    """A row of the checks table: did EcoSIM run once an hour? From the log (None without one)."""
    k = ecosim_clock(run)
    if k is None:
        return None
    ok = k["n"] == k["expected"] and set(k["gaps"]) <= {3600} and k["off_grid"] == 0
    gaps = ", ".join(f"{c} x {g} s" for g, c in sorted(k["gaps"].items()))
    if metrics is not None:
        metrics["ecosim_clock"] = {"runs": k["n"], "expected": k["expected"], "gaps_s": k["gaps"], "off_the_hour": k["off_grid"]}
    detail = (f"{k['n']} EcoSIM runs, {k['expected']} hours; gaps between runs: {gaps}; {k['off_grid']} off the hour grid"
              + ("" if ok else ". EcoSIM is an hourly model: skipped or late runs mean its sources hold over longer intervals than it "
                               "computed them for. The EcoSIM PK ends every step on the hour and counts the hours as integers by default "
                               "(<code>exact hourly clock</code>); this run used an older PK or set it to false (debugging only)."))
    return ["EcoSIM ran every hour (from the log)", f"<span class='{'ok' if ok else 'bad'}'>{'pass' if ok else 'FAIL'}</span>", detail]


def species_weights_table(page, m):
    page.h3("Species: weights and mass units")
    rows = []
    off = []
    for i, s in enumerate(m.components):
        f = m.mw[s] / ELEMENT_PER_MOLECULE[s] if s in ELEMENT_PER_MOLECULE else float("nan")
        if np.isfinite(f) and abs(f - 1.0) > 0.01:
            off.append(LABEL[s])
        rows.append([LABEL[s], i, f"<code>{html.escape(m.source_field(s))}</code>", f"{m.mw[s]:g}", BASIS[s],
                     f"{f:.3g}" if np.isfinite(f) else "&ndash;"])
    page.table(["Species", "index", "source field", "coupling weight [g per ATS mol]", "EcoSIM mass unit",
                "real mol per ATS mol"], rows,
               caption="The coupling (EcoSIM <code>ATSTracerMapMod.F90</code>) turns EcoSIM masses into ATS moles by dividing by this weight "
                       "and back by multiplying. EcoSIM's own units (<code>HistRegisterSoilBGC.F90</code>: gC/m3 water for CO₂, gN for "
                       "N₂O, NH₃, nutrients, gP for phosphates, gC for acetate) are masses of the element. Where the weight is that of the "
                       "whole molecule, one ATS mole is not a mole of molecules: " + ", ".join(off) + ". The last column is the number of "
                       "real moles one ATS mole stands for (the coupling weight over the grams of the element in a mole of the molecule). "
                       "The mass columns (g C, g N, g P) are what to compare with the biomass.")



def section_checks(page, c):
    m = c.m
    page.section("checks", "7 · Checks and method")
    rows = []
    worst = m.check_sources()
    if worst is None:
        rows.append(["Source fields against the hourly record", "<span class='bad'>no record</span>", "no <code>bgc_sources.dat</code>"])
    else:
        ok = worst < 1e-6
        rows.append(["Source fields × cell volume against the hourly record at the snapshot times (CO₂, CH₄, O₂)",
                     f"<span class='{'ok' if ok else 'bad'}'>{'pass' if ok else 'FAIL'}</span>",
                     f"largest difference {worst:.1e} of the largest value: the fields used for the maps are the ones the record integrates"])
    H, A = m.biomass()
    mn = float(min(H.min(), A.min()))
    rows.append(["Biomass never negative", f"<span class='{'ok' if mn >= 0 else 'bad'}'>{'pass' if mn >= 0 else 'FAIL'}</span>",
                 f"smallest value {mn:.2e} g m⁻²"])
    dt = np.diff(m.days)
    rows.append(["Snapshot spacing", "<span class='ok'>info</span>", f"{len(m.days)} snapshots, {dt.min():.3g} to {dt.max():.3g} days apart"])
    comp = []
    for s in ("CO2", "CH4", "O2"):
        if s in m.components and m.obs() is not None:
            ser = m.source_series(s)
            snap = m.source_area(s).sum(1)
            est = np.trapezoid(snap[1:], m.days[1:] * 86400.0)
            exact = float(ser["cum"][-1] - np.interp(m.days[1], ser["cum_t"], ser["cum"]))
            comp.append(f"{LABEL[s]} {est / exact:.2f}" if exact else f"{LABEL[s]} &ndash;")
    if comp:
        rows.append(["Sampling the source once a day", "<span class='ok'>info</span>",
                     "the daily snapshots give, relative to the hourly record, from day 1: " + ", ".join(comp) +
                     ". Totals and the daily series therefore come from the hourly record; the snapshots only show where in the column "
                     "(maps) and which layers have which sign."])
    gas_zero = None
    if m.obs() is not None:
        miss = [s for s in m.components if s not in m.obs()[1]]
        if miss:
            rows.append(["Species without an hourly record", "<span class='bad'>note</span>", ", ".join(miss) + " (daily snapshots used)"])
    row = clock_row(m.run, c.metrics)
    if row:
        rows.append(row)
    page.table(["Check", "Result", "Detail"], rows, text=True)

    page.h3("Definitions")
    page.table(["Quantity", "Definition"], [
        ["Biomass", "<code>heter_biomass.k</code> and <code>autor_biomass.k</code> of the subsurface visualization: element (C, N, P) fastest, "
                    "then pool (kinetic, recalcitrant, reserve) within the functional group, then group, then (heterotrophs) the substrate "
                    "complex (woody litter, foliar litter, manure, POM, humus). g per m² of ground in each layer; summed over layers for the totals."],
        ["Functional group names", "EcoSIM's group order (<code>MicBGCPars.F90</code>): heterotrophs aerobic bacteria, facultative "
                                   "denitrifiers, aerobic fungi, fermenters, acetoclastic methanogens, aerobic N₂-fixers, anaerobic "
                                   "N₂-fixers, mixotrophic cyanobacteria; autotrophs AOB, NOB, aerobic methanotrophs, ANME-2d, hydrogenotrophic "
                                   "methanogens, NC10."],
        ["Source term", "<code>subsurface_ecosim_mole_fraction_source.i</code> [mol m⁻³ s⁻¹] of component i (the order of "
                        "<code>component names</code> in the input), positive = EcoSIM adds it to the water. × cell thickness = per m² of "
                        "ground; the hourly record <code>bgc_sources.dat</code> is its integral over the column (÷ the horizontal area)."],
        ["Daily series", "Daily mean of the hourly record; the band is the smallest and largest hourly value of the day. Cumulative sums "
                         "are the record integrated over its steps."],
        ["Dissolved concentration", "mole fraction × molar density of the liquid × the species' coupling weight = EcoSIM mass per m³ of water "
                                    "(mg L⁻¹)."],
        ["Column inventory", "<code>total_component_quantity.i</code> per cell ÷ horizontal area, summed over the layers [ATS mol m⁻²]."],
        ["Budget 'exchange'", "(inventory at the end − inventory at the start) − Σ hourly source: what is not explained by the EcoSIM "
                              "source, i.e. transport across the column's boundaries plus anything the transport solver adds or removes."],
        ["Calendar", (f"365-day years, day 0 = {calendar_label(c.start_doy)}" if c.start_doy is not None else "day counts only (the start "
                                                                                                             "date is not in the input)")],
    ], text=True)
    species_weights_table(page, m)


# ---------------------------------------------------------------------------------------------------------------------
def build_report(run, out=None, title=None, name=None, zmax=None):
    """Writes report.html and metrics.json to `out` (default docs/reports/<name>) and returns the path of the HTML."""
    m = MicrobeRun(run)
    if zmax is None and m.total_depth > 6.0:
        zmax = 3.0
    if name is None:
        name = m.name + "_ats"
    c = Ctx(m, zmax)
    out = Path(out) if out else DOCS_REPORTS / slug(name)
    out.mkdir(parents=True, exist_ok=True)
    page = MicrobePage()
    page.section("summary", "Summary")
    section_summary(page, c)
    page.section("setup", "1 · The run", "What was run: the column, the period, the transported species and the microbial groups.")
    section_setup(page, c)
    section_env(page, c)
    section_biomass(page, c)
    section_gases(page, c)
    section_species(page, c)
    section_transport(page, c)
    section_checks(page, c)
    title = title or f"ATS-EcoSIM microbial model: {m.name}"
    sub = (f"ATS-EcoSIM only · {m.nL} layers · {m.days[-1]:.0f} days · {len(m.components)} transported species · generated "
           f"{datetime.date.today().isoformat()} by tools/ats_microbe_report.py")
    path = out / "report.html"
    page.end()
    path.write_text(page.render(title, sub, "Generated from the run outputs; nothing here was edited by hand."))
    (out / "metrics.json").write_text(json.dumps(c.metrics, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    return path
