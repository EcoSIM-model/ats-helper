"""Assembling the report: sections, tables and the metrics file. See cli.py for the command line."""
import datetime
import html
import json
import re
from pathlib import Path

import numpy as np

from . import figures as F
from .data import Run, RunError
from .page import Page, fnum, pct, rel_pct

DOCS_REPORTS = Path(__file__).resolve().parents[2] / "docs" / "reports"      # reports go to docs/reports/<name> unless --out says otherwise
DEFAULT_SPECIES = ["HCO3-", "ALK", "Ca++", "Mg++", "Na+", "K+", "SO4--", "Cl-", "O2(aq)", "NH4+", "NO3-", "DOM1"]
FLUX_TITLES = {"CO2": "CO2 (net source)", "CH4": "CH4 (net source)", "O2": "O2 (net source)", "N2": "N2 (net source)",
               "NH4": "NH4+ (net source)", "NO3": "NO3- (net source)", "DOC": "DOC (net source)",
               "acetate": "acetate (net source)", "Hplus": "H+ (derived proton source)"}
FLOW_FIELDS = ("saturation_liquid", "temperature", "pressure", "water_content")


def role(run):
    return "with chemistry" if run.has_chemistry else "without chemistry"


def swatch(i):
    return f'<span class="sw" style="background:{F.RUN_COLORS[i]}"></span>'


class Context:
    """The runs, their common time window and cached series."""

    def __init__(self, runs, days=None):
        self.runs = runs
        p = runs[0]
        last = min([r.days[-1] for r in runs] + ([days] if days is not None else []))
        sel = np.where(p.days <= last + 1e-6)[0]
        self.days = p.days[sel]
        self.rows = [sel]
        for r in runs[1:]:
            if r.ncell != p.ncell:
                raise RunError(f"{r.label} has {r.ncell} cells, {p.label} has {p.ncell}: the runs are not on the same mesh")
            self.rows.append(r.rows_at(self.days))
        self.geom = p.geometry()
        self._cache = {}

    def series(self, k, name):
        """[time, cell] of a species total (mol/L) in run k, or 'ALK' (T_C - T_H), or None if the run lacks it."""
        key = (k, name)
        if key not in self._cache:
            r, rows = self.runs[k], self.rows[k]
            try:
                if name == "ALK":
                    v = r.conc("HCO3-", rows) - r.conc("H+", rows)
                elif name in r.species:
                    v = r.conc(name, rows)
                else:
                    v = None
            except KeyError:
                v = None
            self._cache[key] = v
        return self._cache[key]


# ---------------------------------------------------------------------------------------------------------------------------
def section_summary(page, ctx, metrics, notes_present):
    runs, days = ctx.runs, ctx.days
    g = ctx.geom
    page.section("summary", f"{page.num()} · The runs", "What was compared, over which time window, and whether each run finished.")
    n_sp = len(runs[0].species)
    page.kpis([(f"{days[-1]:.0f} d", "time window (all runs reach it)"), (f"{g.ncol} × {g.nlayer}", f"columns × layers ({g.mode} mesh, {runs[0].ncell} cells)"),
               (str(n_sp), "transported species" + (f", {len(runs[0].minerals)} minerals" if runs[0].minerals else ""))])
    rows = []
    stops = []
    for k, r in enumerate(runs):
        h = r.health()
        if h is None:
            status = "no log found"
        elif h["aborted"] and not h["finished"]:
            status = f'<span class="bad">stopped</span> at day {h["last_day"]:.2f}: {html.escape(h["aborted"][:80])}'
            stops.append((r, h))
        elif h["finished"]:
            status = '<span class="ok">finished</span>'
        else:
            status = f'incomplete log (last day {h["last_day"]:.2f})' if h["last_day"] is not None else "log without cycles"
        rows.append([f"{swatch(k)}{html.escape(r.label)}", role(r), f"{r.days[-1]:.1f}", str(len(r.keys)), status,
                     f"<code>{html.escape(str(r.dir))}</code>"])
    page.table(["run", "kind", "last output (d)", "snapshots", "log", "folder"], rows, text=True)
    metrics["runs"] = [{"label": r.label, "kind": role(r), "last_day": float(r.days[-1]), "snapshots": len(r.keys), "dir": str(r.dir)}
                       for r in runs]
    for r, h in stops:
        page.callout("caution", f"{html.escape(r.label)} stopped early",
                     f'the engine/solver stopped at day {h["last_day"]:.2f} ("{html.escape(h["aborted"])}"); the comparison covers the days '
                     "every run reached. See the log: " + f'<code>{html.escape(h["log"])}</code>.')
    # runs that differ in their starting state
    if len(runs) > 1:
        diffs = []
        for name in runs[0].species:
            base = ctx.series(0, name)
            for k in range(1, len(runs)):
                o = ctx.series(k, name)
                if base is None or o is None:
                    continue
                a, b = base[0], o[0]
                scale = np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-30)
                rel = float(np.max(np.abs(a - b) / scale))
                if rel > 0.01 and max(np.abs(a).max(), np.abs(b).max()) > 1e-20:
                    diffs.append((name, k, rel))
        metrics["starting_state_differs"] = sorted({d[0] for d in diffs})
        if diffs:
            names = ", ".join(sorted({d[0] for d in diffs}))
            page.callout("caution", "The runs do not start from the same chemical state",
                         f"At the first snapshot these species differ by more than 1 % between runs in at least one cell: {html.escape(names)}. "
                         "A difference later in the run can come from the starting waters, not only from a process; the tables of the aqueous-chemistry section give both times.")
        else:
            page.callout("note", "Same starting state", "No species differs by more than 1 % between the runs at the first snapshot.")


def section_ph(page, ctx, metrics, ymax):
    runs, rows, days = ctx.runs, ctx.rows, ctx.days
    p = runs[0]
    if not p.has_ph:
        return
    g = ctx.geom
    page.section("ph", f"{page.num()} · pH", "The pH the engine computes (a field of the chemistry run) and, for runs without chemistry, the fixed value "
                 "EcoSIM used when its log says so.")
    fig = F.ph_time_profile(runs, rows, days)
    page.figure(fig, "pH over time and profile", "Left: median pH of each layer over time, for four depths (darkest = shallowest); comparison "
                "runs on their top layer. Right: depth profiles at three times" + ("; the band is the lowest to the highest column" if g.ncol > 1 else "") + ".")
    F.plt.close(fig)
    ph = p.ph(rows[0])
    layers = F.pick_layers(g)
    by = g.by_layer(ph)
    first = int(np.argmax(np.any(~np.isnan(by), axis=1)))
    trs = []
    metrics["pH"] = {}
    for lab, i in layers:
        col = by[:, i]
        trs.append([lab, f"{days[first]:.0f}", fnum(col[first]), fnum(col[-1]), fnum(np.nanmin(col)), fnum(col[-1] - col[first])])
        metrics["pH"][lab] = {"first": float(col[first]), "last": float(col[-1]), "min": float(np.nanmin(col))}
    page.table(["layer (mean depth)", "first day with a pH", "pH then", f"pH day {days[-1]:.0f}", "lowest", "change"], trs,
               caption=f"{html.escape(p.label)}: median of each layer" + (" over the columns" if g.ncol > 1 else ""))
    cmp_rows = []
    for k, r in enumerate(runs[1:], 1):
        c = r.constant_ph()
        if c is not None:
            seen = f"fixed {c:g} (from its log)" + ("; the engine's pH field is still written" if r.has_ph else "")
        else:
            seen = "its own pH field" if r.has_ph else "none"
        cmp_rows.append([f"{swatch(k)}{html.escape(r.label)}", seen])
    if cmp_rows:
        page.table(["comparison run", "pH EcoSIM sees"], cmp_rows, text=True)
    if g.mode == "slice":
        d = ph[-1] - ph[first]
        fig = F.maps(g, [dict(title=f"pH, day {days[-1]:.0f}", values=ph[-1], label="pH", vmin=np.nanmin(ph[-1]), vmax=np.nanmax(ph[-1])),
                         dict(title=f"pH change since day {days[first]:.0f}", values=d, kind="div", label="change in pH")], ymax=ymax, ncols=2)
        page.figure(fig, "pH maps", "Maps on the (distance, depth below the surface) plane.")
        F.plt.close(fig)
    pH_min = float(np.nanmin(ph))
    if pH_min < 6.5:
        page.callout("note", "pH below 6.5", "EcoSIM's maintenance-respiration factor 1 + 0.25·max(0, 6.5 − pH) rises above 1 there; "
                     f"the lowest pH here is {pH_min:.2f}.")
    elif np.isfinite(pH_min):
        page.callout("note", "pH stays above 6.5", f"The lowest pH is {pH_min:.2f}, so EcoSIM's maintenance-respiration pH factor stays at 1 "
                     "(its other pH term, the nitrous acid 10^(−(pH−3)), still changes).")


def section_chemistry(page, ctx, metrics, species, ymax):
    runs, rows, days = ctx.runs, ctx.rows, ctx.days
    p = runs[0]
    g = ctx.geom
    if not p.species:
        return
    names = [s for s in (species or DEFAULT_SPECIES) if (s == "ALK" and "HCO3-" in p.species and "H+" in p.species) or s in p.species]
    if not names:
        names = p.species[:6]
    series = [{n: ctx.series(k, n) for n in names} for k in range(len(runs))]
    page.section("chem", f"{page.num()} · Aqueous chemistry", "Total concentrations of the transported components, in mol/L of water. "
                 "ALK = total HCO3- minus total H+ (alkalinity in the carbonate-only approximation of this basis).")
    fig = F.species_profiles(runs, ctx.rows, series, names[:6], days)
    page.figure(fig, "concentration profiles", "Profiles of the layer median at the first (dotted) and last time (solid); one colour per run.")
    F.plt.close(fig)
    fig = F.species_time(runs, series, names[:6], days)
    page.figure(fig, "top-layer concentrations over time", "Concentration in the top layer over time.")
    F.plt.close(fig)
    # table: first / last, top layer and the whole domain
    top = g.layer == 0
    head = ["species", "layer"] + [f"{swatch(k)}{html.escape(r.label)}" for k, r in enumerate(runs)]
    trs = []
    metrics["species"] = {}
    for n in names:
        for lab, sel_rows, t in (("top, first", top, 0), (f"top, day {days[-1]:.0f}", top, -1), (f"all cells, median, day {days[-1]:.0f}", slice(None), -1)):
            vals = []
            for k in range(len(runs)):
                a = series[k].get(n)
                vals.append(fnum(float(np.nanmedian(a[t][sel_rows]))) if a is not None else "&ndash;")
            trs.append([n if lab.startswith("top, first") else "", lab] + vals)
        a0 = series[0][n]
        metrics["species"][n] = {"top_first": float(np.nanmedian(a0[0][top])), "top_last": float(np.nanmedian(a0[-1][top])),
                                 "median_last": float(np.nanmedian(a0[-1])), "min_last": float(np.nanmin(a0[-1])), "max_last": float(np.nanmax(a0[-1]))}
    page.table(head, trs, caption="Medians over the cells of the selection (mol/L).")
    if len(p.species) > len(names):
        rest = [s for s in p.species if s not in names]
        trs = []
        for s in rest:
            a = ctx.series(0, s)
            trs.append([html.escape(s), fnum(float(np.nanmin(a[-1]))), fnum(float(np.nanmedian(a[-1]))), fnum(float(np.nanmax(a[-1])))])
        page.table(["other species (" + html.escape(p.label) + ")", "min", "median", "max"], trs,
                   caption=f"Day {days[-1]:.0f}, all cells, mol/L.")
    if g.mode == "slice":
        vmax = lambda a: float(np.nanpercentile(a, 99))
        pan = []
        for n in names[:4]:
            a = series[0][n][-1]
            pan.append(dict(title=f"{n}, {p.label}, day {days[-1]:.0f}", values=a, label="mol/L", vmin=float(np.nanmin(a)), vmax=vmax(a)))
        fig = F.maps(g, pan, ymax=ymax, ncols=2)
        page.figure(fig, "concentration maps", "Maps of the first four species at the last time.")
        F.plt.close(fig)


def section_minerals(page, ctx, metrics, ymax):
    runs, rows, days = ctx.runs, ctx.rows, ctx.days
    p = runs[0]
    g = ctx.geom
    if not p.minerals:
        return
    page.section("minerals", f"{page.num()} · Minerals", "Volume fractions of the minerals the engine tracks, and how much they changed.")
    fig = F.mineral_changes(p, rows[0], p.minerals[:8])
    page.figure(fig, "mineral changes", f"Change of the volume fraction from day {days[0]:.0f} to day {days[-1]:.0f} (x1e-6), layer median"
                + ("; band: lowest to highest column" if g.ncol > 1 else "") + ".")
    F.plt.close(fig)
    trs = []
    metrics["minerals"] = {}
    for m in p.minerals:
        v = p.f(f"mineral_volume_fractions.{m}", [rows[0][0], rows[0][-1]])
        d = v[1] - v[0]
        rel = np.where(v[0] > 0, np.abs(d) / np.where(v[0] > 0, v[0], 1), np.nan)
        si = None
        if p.has(f"mineral_saturation_index.{m}"):
            s = p.f(f"mineral_saturation_index.{m}", [rows[0][-1]])[0]
            si = f"{fnum(float(np.nanmin(s)))} to {fnum(float(np.nanmax(s)))}"
        trs.append([m, fnum(float(np.nanmedian(v[0][g.layer == 0]))), fnum(float(v[0].max())), fnum(float(np.nanmedian(v[1][g.layer == 0]))),
                    fnum(float(d[g.layer == 0].mean())), fnum(float(np.abs(d).max())),
                    fnum(float(np.nanmax(rel))) if np.any(np.isfinite(rel)) else "&ndash;", si or "&ndash;"])
        metrics["minerals"][m] = {"top_first": float(np.nanmedian(v[0][g.layer == 0])), "top_change_mean": float(d[g.layer == 0].mean()),
                                  "max_abs_change": float(np.abs(d).max()), "max_rel_change": float(np.nanmax(rel)) if np.any(np.isfinite(rel)) else None}
    page.table(["mineral", "top layer, first", "largest, first", f"top layer, day {days[-1]:.0f}", "top-layer change (mean)", "largest |change|",
                "largest relative change", "saturation index at the end (min to max)"], trs,
               caption=f"{html.escape(p.label)}; volume fractions (m3 of mineral per m3 of bulk). The saturation index is the engine's field "
               "(1 = at equilibrium when it is a ratio, 0 when logarithmic: check the engine's convention).")
    if g.mode == "slice":
        pan = []
        for m in p.minerals[:4]:
            v = p.f(f"mineral_volume_fractions.{m}", [rows[0][0], rows[0][-1]])
            pan.append(dict(title=f"{m}: change x1e-6", values=(v[1] - v[0]) * 1e6, kind="div", label="x1e-6"))
        fig = F.maps(g, pan, ymax=ymax, ncols=2)
        page.figure(fig, "mineral change maps", "Change of the volume fraction over the window.")
        F.plt.close(fig)


def section_microbes(page, ctx, metrics):
    runs, rows, days = ctx.runs, ctx.rows, ctx.days
    if not any(r.has_microbes for r in runs):
        return
    g = ctx.geom
    page.section("microbes", f"{page.num()} · Microbes (EcoSIM)", "Carbon in the heterotrophic and autotrophic microbial biomass, and the net sources EcoSIM "
                 "returns to the transport (where the run has the `bgc_sources.dat` observations).")
    fig = F.biomass_time(runs, rows, days, [("heterotrophic biomass C", "heter_biomass"), ("autotrophic biomass C", "autor_biomass")])
    page.figure(fig, "biomass over time", "Carbon in the biomass over time" + (", mean of the columns" if g.ncol > 1 else "") + ".")
    F.plt.close(fig)
    trs = []
    metrics["biomass"] = {}
    base = {}
    for key, lab in (("heter_biomass", "heterotrophic C"), ("autor_biomass", "autotrophic C")):
        vals = []
        for k, r in enumerate(runs):
            if not r.has_microbes:
                vals.append(None)
                continue
            c = r.carbon_biomass(key, rows[k])
            tot = g.per_column(c).mean(axis=1) if g.ncol > 1 else c.sum(1)
            vals.append((float(tot[0]), float(tot[-1])))
        base[key] = vals
        metrics["biomass"][lab] = [v for v in vals]
        trs.append([lab + " (g C m-2)"] + [("&ndash;" if v is None else f"{fnum(v[0])} → {fnum(v[1])}") for v in vals] +
                   [pct(vals[0][1], v[1]) if (v is not None and vals[0] is not None) else "&ndash;" for v in vals[1:]])
    head = ["quantity (day first → last)"] + [f"{swatch(k)}{html.escape(r.label)}" for k, r in enumerate(runs)] + \
           [f"{html.escape(runs[0].label)} vs {html.escape(r.label)}" for r in runs[1:]]
    page.table(head, trs, caption="Per-column mean carbon biomass.")
    # share of heterotrophic C in the top metre
    shares = []
    for k, r in enumerate(runs):
        if r.has_microbes:
            c = r.carbon_biomass("heter_biomass", [rows[k][-1]])[0]
            shares.append(float(c[g.depth <= 1.0].sum() / c.sum()))
        else:
            shares.append(None)
    metrics["heter_C_share_top_1m"] = shares
    page.p("Share of the heterotrophic carbon within 1 m of the surface at the last time: " +
           ", ".join(f"{swatch(k)}{html.escape(r.label)} {s * 100:.1f} %" for k, (r, s) in enumerate(zip(runs, shares)) if s is not None) + ".")
    # fluxes
    avail = [n for n in FLUX_TITLES if any((r.sources() is not None and n in r.sources()[1]) for r in runs)]
    if avail:
        fig = F.flux_time(runs, avail[:9], days[-1], FLUX_TITLES)
        page.figure(fig, "cumulative EcoSIM sources", "Cumulative net source of each species over time (domain total, mol; positive = produced). "
                    "The derived proton source is - sum(charge x source) over EcoSIM's charged species.")
        F.plt.close(fig)
        cum = {}
        trs = []
        for n in avail:
            row = [FLUX_TITLES[n]]
            vals = []
            for k, r in enumerate(runs):
                s = r.sources()
                if s is None or n not in s[1]:
                    vals.append(None)
                    continue
                d, rate = s[0], s[1][n]
                m = d <= days[-1] + 1e-6
                tot = float(np.sum(0.5 * (rate[m][1:] + rate[m][:-1]) * np.diff(d[m]) * 86400.0))
                vals.append(tot)
            cum[n] = vals
            row += [fnum(v) if v is not None else "&ndash;" for v in vals] + [pct(vals[0], v) if (v is not None and vals[0] is not None) else "&ndash;" for v in vals[1:]]
            trs.append(row)
        metrics["cumulative_sources"] = cum
        head = ["net source over the window (mol)"] + [f"{swatch(k)}{html.escape(r.label)}" for k, r in enumerate(runs)] + \
               [f"{html.escape(runs[0].label)} vs {html.escape(r.label)}" for r in runs[1:]]
        page.table(head, trs, caption="Domain totals; for a slice mesh the mesh is one metre wide, so the numbers are per metre of width. "
                   "The last columns are the first run relative to the run named; for a total of the same sign the magnitudes are compared "
                   "(a negative percentage on a consumed species is a smaller consumption).")
        if len(runs) > 1:
            items = {}
            for n in avail:
                v = cum[n]
                if v[0] is None or v[1] is None or abs(v[1]) < 1e-9:
                    continue
                if abs(v[1]) < 1e-3 * max(abs(x) for x in v if x is not None):
                    continue
                d = rel_pct(v[0], v[1])
                if d is not None:
                    word = "produced" if v[1] > 0 else "consumed"
                    items[f"{FLUX_TITLES[n].split(' (')[0]} {word}"] = d
            for key, lab in (("heter_biomass", "heterotrophic biomass C"), ("autor_biomass", "autotrophic biomass C")):
                b = base[key]
                if b[0] is not None and b[1] is not None and b[1][1]:
                    items[lab] = rel_pct(b[0][1], b[1][1])
            if items:
                fig = F.relative_bars(items, f"{runs[0].label} relative to {runs[1].label}", f"difference at day {days[-1]:.0f} (%)")
                page.figure(fig, "relative differences", "Signed difference of the first run relative to the second. For a species the second run "
                            "consumes (or produces), a positive bar means the first run consumes (or produces) more; species with a negligible total are omitted.")
                F.plt.close(fig)
                metrics["relative_difference_pct"] = items


def section_checks(page, ctx, metrics):
    runs, rows, days = ctx.runs, ctx.rows, ctx.days
    page.section("checks", f"{page.num()} · Checks", "Whether the fields are usable, and whether the runs share the same flow.")
    trs = []
    metrics["checks"] = []
    for k, r in enumerate(runs):
        nonfinite = []
        for name in r.fields:
            if name.startswith("pH") and r.has_ph:
                continue
            g = r.h5[name]
            if not hasattr(g, "keys"):
                continue
            key = r.keys[rows[k][-1]]
            if key in g and not np.all(np.isfinite(np.array(g[key], dtype=float))):
                nonfinite.append(name)
        neg = []
        for sp in r.species:
            if sp == "H+":
                continue
            a = r.conc(sp, rows[k])
            if np.nanmin(a) < 0:
                neg.append(f"{sp} ({np.nanmin(a):.1e})")
        hneg = None
        if r.has("total_component_concentration.H+") or (r.has("mole_fraction.H+")):
            h = r.conc("H+", rows[k])
            hneg = (int((h[0] < 0).sum()), int((h < 0).sum(1).max()), int((h[-1] < 0).sum()))
        minv = []
        for m in r.minerals:
            v = r.f(f"mineral_volume_fractions.{m}", rows[k])
            if v.min() < 0 or v.max() > 1:
                minv.append(m)
        trs.append([f"{swatch(k)}{html.escape(r.label)}",
                    '<span class="ok">all finite</span>' if not nonfinite else f'<span class="bad">non-finite: {html.escape(", ".join(nonfinite[:4]))}</span>',
                    '<span class="ok">none</span>' if not neg else f'<span class="bad">{html.escape(", ".join(neg[:4]))}</span>',
                    "&ndash;" if hneg is None else f"{hneg[0]} → max {hneg[1]} → {hneg[2]}",
                    '<span class="ok">within 0 to 1</span>' if not minv else f'<span class="bad">{html.escape(", ".join(minv))}</span>' if r.minerals else "&ndash;"])
        metrics["checks"].append({"run": r.label, "nonfinite_fields": nonfinite, "negative_totals": neg, "negative_total_H_cells(first,max,last)": hneg})
    page.table(["run", "fields at the last time", "negative totals (excluding H+)", "cells with negative total H+ (first → max → last)", "mineral volume fractions"], trs,
               caption="A negative total H+ is normal in alkaline water (alkalinity exceeds the proton reference); ATS transport resets it to 0 (feasibility note C13).")
    if len(runs) > 1:
        frs = []
        for k in range(1, len(runs)):
            row = [f"{swatch(k)}{html.escape(runs[k].label)} vs {html.escape(runs[0].label)}"]
            same = True
            worst = 0.0
            for f in FLOW_FIELDS:
                if runs[0].has(f) and runs[k].has(f):
                    a, b = runs[0].f(f, rows[0]), runs[k].f(f, rows[k])
                    if not np.array_equal(a, b):
                        same = False
                        worst = max(worst, float(np.nanmax(np.abs(a - b))))
            row.append('<span class="ok">bit-identical</span>' if same else f'<span class="bad">differ (largest {worst:.2e})</span>')
            frs.append(row)
            metrics.setdefault("flow_identical", {})[runs[k].label] = same
        page.table(["pair", "saturation, temperature, pressure, water content"], frs,
                   caption="Reactive transport does not feed back on flow or energy, so these must agree between a run with chemistry and its twin.")


def section_notes(page, notes_file):
    page.section("notes", f"{page.num()} · Notes", "Context supplied with this report.")
    text = Path(notes_file).read_text()
    if str(notes_file).endswith((".html", ".htm")):
        page.raw(f'<div class="notes">{text}</div>')
    else:
        paras = [p.strip() for p in text.split("\n\n") if p.strip()]
        page.raw('<div class="notes">' + "".join(f"<p>{html.escape(p).replace(chr(10), ' ')}</p>" for p in paras) + "</div>")


def section_method(page, ctx):
    page.section("method", f"{page.num()} · Method", "")
    page.p("This report reads only the run outputs (<code>ats_vis_data.h5</code>, <code>ats_vis_mesh.h5</code>, <code>bgc_sources.dat</code> and "
           "the log, where present); it runs no model. Times are the visualization snapshot times (the <code>Time</code> attribute is in years "
           "of 365.25 days). Species are discovered from <code>total_component_concentration.*</code> (a run with chemistry) or "
           "<code>mole_fraction.*</code> × molar density (a run without). The engine's pH field holds −999.9 until its first step; those values "
           "are treated as not set. Depth is measured below the top edge of each cell's column; a layer statistic is the median over the "
           "columns. Cumulative sources integrate the hourly domain observations with the trapezoid rule.")
    page.p("Colours: " + ", ".join(f"{swatch(k)}{html.escape(r.label)}" for k, r in enumerate(ctx.runs)) + ". The palette passes the data-viz "
           "skill's colour-blind and normal-vision separation checks; orange and aqua are below 3:1 contrast on the page colour, so lines are "
           "labelled and each figure has its numbers in a table.")


def slug(text):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_") or "report"


def build_report(primary, comparisons=(), out=None, title=None, days=None, species=None, notes=None, ymax=None, labels=None, name=None):
    """primary: run folder; comparisons: [(label, folder)]. Writes report.html and metrics.json to `out`, by default
    docs/reports/<name> (name: the primary run's folder name unless given). Returns the path of the HTML."""
    runs = [Run(primary, (labels or {}).get("primary"))] + [Run(d, lab) for lab, d in comparisons]
    names = [r.label for r in runs]
    if len(set(names)) != len(names):
        for i, r in enumerate(runs):
            r.label = f"{r.label} ({i + 1})"
    ctx = Context(runs, days)
    out = Path(out) if out else DOCS_REPORTS / slug(name or runs[0].dir.name)
    out.mkdir(parents=True, exist_ok=True)
    metrics = {"window_days": [float(ctx.days[0]), float(ctx.days[-1])], "mesh": {"mode": ctx.geom.mode, "columns": ctx.geom.ncol,
                                                                                 "layers": ctx.geom.nlayer}}
    ymax = ymax or (10.0 if ctx.geom.mode == "slice" and ctx.geom.depth.max() > 12 else None)
    page = Page()
    section_summary(page, ctx, metrics, notes is not None)
    section_ph(page, ctx, metrics, ymax)
    section_chemistry(page, ctx, metrics, species, ymax)
    section_minerals(page, ctx, metrics, ymax)
    section_microbes(page, ctx, metrics)
    section_checks(page, ctx, metrics)
    if notes:
        section_notes(page, notes)
    section_method(page, ctx)
    title = title or ("Geochemistry report: " + runs[0].label + (" compared with " + ", ".join(r.label for r in runs[1:]) if len(runs) > 1 else ""))
    sub = (f"{html.escape(runs[0].label)} · days {ctx.days[0]:.0f} to {ctx.days[-1]:.0f} · generated {datetime.date.today().isoformat()} "
           "by tools/ats_geochem_report.py")
    path = out / "report.html"
    path.write_text(page.render(title, sub, "Generated from the run outputs; nothing here was edited by hand."))
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    return path
