"""Evapotranspiration, canopy snow and snow-budget series for the comparison reports (report.py, report_hill.py).

ATS side. EcoSIM keeps its snowpack in 5 layers of dry snow, liquid water and ice; ATS stores them as private
surface fields (`surface-snow_layer_dry_swe`, `_liquid`, `_ice`, m3 per cell) and the hourly observation list
`water budget` (file water_budget.dat) reads every layer, together with the canopy snow (`surface-canopy_snow`)
and the ground and litter evaporation (`surface-evaporation_ground`, `_litter`). Ground snow water equivalent is
dry + liquid + 0.92 ice summed over the layers, EcoSIM's definition of SNOWPACK_col (VcumSnowWE_col).

Standalone side: SNOFAL_col (snowfall), SWECanopy_col, SNOWPACK_col, EVAPSoil_col, EVAPLitr_col, EVAPSnow_col.
Total ET of the standalone is -(QVegET_col + EVAPGrnd_col), with EVAPGrnd_col = soil + litter + snow vapor.

Closure of the snow budget (all in mm of water, hourly):

    snowfall - d(canopy snow + ground SWE) - snow vapor loss from the ground snow
             - canopy evaporation while the air is below 0 degC  =  melt and liquid outflow

The last term is what leaves the snow as liquid (melt, drainage, drip of melted canopy snow) or as vapor above
0 degC; the models have no melt output of their own. In hours with the air below COLD_C there is no melt, so the
same balance must close to about zero there: the residual summed over those hours is the closure error of each
model. Rain that the pack retains is part of the storage and enters the residual with a negative sign.
"""

import numpy as np

from . import budget_obs
from . import report as R        # report imports this module back; both use each other only inside functions

plt = R.plt

OBS_FILE, LAYERS, DENSICE = budget_obs.OBS_FILE, budget_obs.LAYERS, budget_obs.DENSICE
observation_xml = budget_obs.observation_xml
COLD_C = -2.0                       # air temperature below which the hour counts as melt-free
SA_NAMES = ("SNOFAL_col", "SWECanopy_col", "SNOWPACK_col", "EVAPSoil_col", "EVAPLitr_col", "EVAPSnow_col")
SA_EXTRA = tuple(k for k in SA_NAMES if k != "SNOWPACK_col")      # SNOWPACK_col is read for the snow depth already


# ---------------------------------------------------------------------------
# ATS observations (the list itself is written by budget_obs.observation_xml)
# ---------------------------------------------------------------------------
def add_ats(out, run, area, suffix=""):
    """add the hourly canopy snow, ground SWE [mm] and ground + litter evaporation [mm/h] to the ATS series `out`
    of one column; area is the column's horizontal area [m2] (the observations are volumes of the cell)"""
    path = run / OBS_FILE
    if not path.is_file():
        return
    d = R.read_dat(path)
    t = d["time [s]"]
    mm = 1000.0 / area
    swe = sum(d[f"snow_dry_{k}{suffix}"] + d[f"snow_liq_{k}{suffix}"] + DENSICE * d[f"snow_ice_{k}{suffix}"]
              for k in range(LAYERS))
    out["canopy_snow"] = R.hourly(t, d["canopy_snow" + suffix] * mm)
    out["swe"] = R.hourly(t, swe * mm)
    out["ground_vapor"] = R.hourly(t, (d["evap_ground" + suffix] + d["evap_litter" + suffix]) * mm)


def add_sa(out, a, c=None):
    """add the standalone series (record j = hour j) from the dict `a` of history arrays; c selects the column of
    a multi-column history. Leaves `out` alone when the history lacks a variable."""
    if any(k not in a for k in SA_NAMES):
        return

    def col(k):
        return a[k] if c is None else a[k][:, c]
    out["snowfall"] = col("SNOFAL_col")
    out["canopy_snow"] = col("SWECanopy_col")
    out["swe"] = col("SNOWPACK_col")
    out["soil_vapor"] = col("EVAPSoil_col") + col("EVAPLitr_col")
    out["snow_vapor"] = col("EVAPSnow_col")


# ---------------------------------------------------------------------------
# series and metrics
# ---------------------------------------------------------------------------
def _z(x):
    return np.nan_to_num(np.asarray(x, float)[:R.HOURS])


def _storage_step(s):
    d = np.diff(s, prepend=s[0])
    return d


def _side(et_parts, snowfall, canopy_snow, swe, snow_vapor, canopy_evap, air):
    """one model's series: every term in mm per hour (vapor losses positive), cumulative budget and closure"""
    store = canopy_snow + swe
    cold = air < COLD_C
    can_cold = np.where(air < 0.0, -canopy_evap, 0.0)             # canopy evaporation of a frozen canopy: snow sublimation
    v_ground = -snow_vapor
    resid_h = snowfall - _storage_step(store) - v_ground - can_cold
    et = sum(et_parts.values())
    cum_in = np.cumsum(snowfall)
    cum_resid = np.cumsum(resid_h)
    s = {
        "et_parts": et_parts, "et": et, "snowfall": snowfall, "canopy_snow": canopy_snow, "swe": swe,
        "store": store, "v_ground": v_ground, "v_canopy_cold": can_cold, "resid_h": resid_h, "cold": cold,
        "cum_snowfall": cum_in, "cum_vapor": np.cumsum(v_ground + can_cold), "cum_resid": cum_resid,
        "cum_resid_cold": np.cumsum(np.where(cold, resid_h, 0.0)), "cum_snowfall_cold": np.cumsum(np.where(cold, snowfall, 0.0)),
    }
    fc = float(np.sum(snowfall[cold]))
    rc = float(np.sum(resid_h[cold]))
    s["metrics"] = {
        "snowfall_mm": float(snowfall.sum()), "ground_snow_vapor_mm": float(v_ground.sum()),
        "canopy_vapor_below_0C_mm": float(can_cold.sum()),
        "storage_peak_mm": float(store.max()), "ground_swe_peak_mm": float(swe.max()), "canopy_snow_peak_mm": float(canopy_snow.max()),
        "storage_end_mm": float(store[-1]), "melt_and_outflow_mm": float(cum_resid[-1]),
        "vapor_fraction_of_snowfall": float((v_ground + can_cold).sum() / snowfall.sum()) if snowfall.sum() else float("nan"),
        "cold_hours": int(cold.sum()), "cold_snowfall_mm": fc, "cold_residual_mm": rc,
        "cold_residual_fraction": rc / fc if fc else float("nan"),
        "et_total_mm": float(et.sum()), **{f"et_{k}_mm": float(v.sum()) for k, v in et_parts.items()},
    }
    return s


def attach(m, ats, sa, shifts):
    """add the ET, canopy snow and snow-budget series (`_budget`) and metrics (`budget`) to the result m of
    report.compute; m["budget"] is None when either side lacks the series"""
    m["budget"], m["_budget"] = None, None
    need_a, need_s = ("canopy_snow", "swe", "ground_vapor"), ("snowfall", "canopy_snow", "swe", "soil_vapor", "snow_vapor")
    if any(k not in ats for k in need_a) or any(k not in sa for k in need_s) or "_forcing" not in m:
        return
    A, _ = m["_series"]
    fs, ss = shifts["flux"], shifts["state"]
    air_ats = np.asarray(A["air"], float)[:R.HOURS]
    air = np.where(np.isfinite(air_ats), air_ats, np.asarray(sa["air"], float)[:R.HOURS])
    forcing = dict(m["_forcing"])
    source = "forcing file"
    if _z(forcing["snow"]).sum() < 1.0 and _z(sa["snowfall"]).sum() > 1.0:
        # the forcing file carries only total precipitation: EcoSIM's partition of the same forcing is the snowfall
        forcing["snow"], source = sa["snowfall"], "standalone partition of the same forcing (the forcing file has no snow)"
    ats_side = _side(
        {"transpiration": -_z(A["transp"]), "canopy": -_z(A["canopy"]),
         "ground": -_z(R.aligned(ats["ground_vapor"], fs)), "snow": -_z(A["snow_vapor"])},
        _z(forcing["snow"]), _z(R.aligned(ats["canopy_snow"], ss)), _z(R.aligned(ats["swe"], ss)),
        _z(A["snow_vapor"]), _z(A["canopy"]), air)
    sa_side = _side(
        {"transpiration": -_z(sa["transp"]), "canopy": -_z(sa["canopy"]), "ground": -_z(sa["soil_vapor"]),
         "snow": -_z(sa["snow_vapor"])},
        _z(sa["snowfall"]), _z(sa["canopy_snow"]), _z(sa["swe"]), _z(sa["snow_vapor"]), _z(sa["canopy"]), air)
    b = {"ats": ats_side["metrics"], "sa": sa_side["metrics"], "snowfall_source": source}
    # ET, canopy snow and ground SWE: agreement
    ea, es = ats_side["et"], sa_side["et"]
    b["et_ratio"] = b["ats"]["et_total_mm"] / b["sa"]["et_total_mm"] if b["sa"]["et_total_mm"] else float("nan")
    b["et_corr_daily"] = R.corr(R.daily_sum(ea), R.daily_sum(es))
    b["et_rmse_daily"] = R.rmse(R.daily_sum(ea), R.daily_sum(es))
    for k, name in (("canopy_snow", "canopy_snow"), ("swe", "ground_swe")):
        x, y = ats_side[k], sa_side[k]
        b[f"{name}_corr"], b[f"{name}_rmse_mm"], b[f"{name}_bias_mm"] = R.corr(x, y), R.rmse(x, y), R.bias(x, y)
        b[f"{name}_peak_ratio"] = float(x.max() / y.max()) if y.max() > 0 else float("nan")
    # the snowfall of the forcing file against the standalone's partition of the total precipitation
    b["snowfall_forcing_mm"] = float(_z(forcing["snow"]).sum())
    b["snowfall_sa_mm"] = float(_z(sa["snowfall"]).sum())
    b["snowfall_corr_hourly"] = R.corr(_z(forcing["snow"]), _z(sa["snowfall"]))
    b["melt_difference_mm"] = b["ats"]["melt_and_outflow_mm"] - b["sa"]["melt_and_outflow_mm"]
    m["budget"], m["_budget"] = b, {"ats": ats_side, "sa": sa_side}


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------
PARTS = (("transpiration", "transpiration", "#2ca02c"), ("canopy", "canopy evaporation", "#17becf"),
         ("ground", "soil + litter", "#a0522d"), ("snow", "snow vapor", "#9467bd"))
ATS_C, SA_C = "#1f77b4", "#d95f02"            # as report.ATS_C, SA_C


def _days():
    return np.arange(R.NDAYS) + 0.5, (np.arange(R.HOURS) + 1) / 24.0


def draw_et_cumulative(ax, bud, parts=False):
    """cumulative ET, ATS solid and standalone dashed; with parts, the total is black (the models are the line style) and the
    components are colored, so that no model color is also a component color"""
    days, _ = _days()
    tot_a, tot_s = (("k", "k") if parts else (ATS_C, SA_C))
    ax.plot(days, np.cumsum(R.daily_sum(bud["ats"]["et"])), color=tot_a, lw=1.8, label="ATS" if not parts else "total, ATS")
    ax.plot(days, np.cumsum(R.daily_sum(bud["sa"]["et"])), color=tot_s, lw=1.8, ls="--", label="standalone" if not parts else "total, standalone")
    if parts:
        for key, label, color in PARTS:
            ax.plot(days, np.cumsum(R.daily_sum(bud["ats"]["et_parts"][key])), color=color, lw=1.1)
            ax.plot(days, np.cumsum(R.daily_sum(bud["sa"]["et_parts"][key])), color=color, lw=1.1, ls="--")


def draw_canopy_snow(ax, bud, daily_max=False):
    _, hd = _days()
    a, s = bud["ats"]["canopy_snow"], bud["sa"]["canopy_snow"]
    if daily_max:
        days, _ = _days()
        a, s = a.reshape(R.NDAYS, 24).max(1), s.reshape(R.NDAYS, 24).max(1)
        ax.plot(days, a, color=ATS_C, lw=1)
        ax.plot(days, s, color=SA_C, lw=1, ls="--")
    else:
        ax.plot(hd, a, color=ATS_C, lw=0.8)
        ax.plot(hd, s, color=SA_C, lw=0.8, ls="--")


def draw_snow_budget(ax, bud, compact=True):
    """cumulative snowfall, vapor loss and implied melt, ATS solid and standalone dashed, with the storage"""
    days, hd = _days()
    for side, ls in (("ats", "-"), ("sa", "--")):
        s = bud[side]
        ax.plot(hd, s["cum_snowfall"], color="k", ls=ls, lw=1.3)
        ax.plot(hd, s["store"], color="#1f77b4", ls=ls, lw=1)
        ax.plot(hd, s["cum_vapor"], color="#9467bd", ls=ls, lw=1)
        ax.plot(hd, s["cum_resid"], color="#d62728", ls=ls, lw=1)


def figure_et(m, label):
    bud = m["_budget"]
    days, _ = _days()
    fig, ax = plt.subplots(2, 2, figsize=(14, 8.5))
    a = ax[0, 0]
    a.plot(days, R.daily_sum(bud["ats"]["et"]), color=ATS_C, lw=1, label="ATS")
    a.plot(days, R.daily_sum(bud["sa"]["et"]), color=SA_C, lw=1, ls="--", label="standalone")
    a.set_ylabel("Evapotranspiration [mm/d]")
    a.set_title("Total ET, daily (transpiration + canopy + soil + litter + snow vapor)", fontsize=10)
    a.legend(fontsize=8)
    a = ax[0, 1]
    draw_et_cumulative(a, bud, parts=False)
    a.set_ylabel("Cumulative ET [mm]")
    a.set_title(f"Cumulative ET: ATS {m['budget']['ats']['et_total_mm']:.0f} mm, standalone {m['budget']['sa']['et_total_mm']:.0f} mm "
                f"(ratio {m['budget']['et_ratio']:.2f})", fontsize=10)
    a = ax[1, 0]
    draw_et_cumulative(a, bud, parts=True)
    for key, lab, color in PARTS:
        a.plot([], [], color=color, label=lab)
    a.legend(fontsize=7, ncol=3, loc="upper left", title="color = component; black = total; solid ATS, dashed standalone",
             title_fontsize=7)
    a.set_ylabel("Cumulative [mm]")
    a.set_title("Cumulative ET by component (solid ATS, dashed standalone)", fontsize=10)
    a = ax[1, 1]
    edges = np.cumsum([0] + R.MONTH_DAYS)
    x = np.arange(24)
    bottom_a, bottom_s = np.zeros(24), np.zeros(24)
    for key, lab, color in PARTS:
        va, vs = R.month_totals(bud["ats"]["et_parts"][key]), R.month_totals(bud["sa"]["et_parts"][key])
        a.bar(x - 0.2, np.nan_to_num(va), 0.4, bottom=bottom_a, color=color, alpha=0.9)
        a.bar(x + 0.2, np.nan_to_num(vs), 0.4, bottom=bottom_s, color=color, alpha=0.9, hatch="//", edgecolor="w")
        bottom_a += np.nan_to_num(va)
        bottom_s += np.nan_to_num(vs)
    a.set_title("Monthly ET by component [mm]: left bar ATS, right (hatched) standalone", fontsize=10)
    a.set_xlabel("month of simulation (1-24)")
    for a_ in (ax[0, 0], ax[0, 1], ax[1, 0]):
        a_.set_xlabel("day of simulation")
        a_.axvline(365, color="0.8", lw=0.8)
    for a_ in ax.ravel():
        a_.grid(alpha=0.25)
    fig.suptitle(label, y=0.995, fontsize=13)
    fig.tight_layout()
    return fig


def figure_canopy_snow(m, label):
    bud = m["_budget"]
    _, hd = _days()
    b = m["budget"]
    fig = plt.figure(figsize=(14, 6.5))
    gs = fig.add_gridspec(2, 3)
    a = fig.add_subplot(gs[0, :2])
    draw_canopy_snow(a, bud)
    a.plot([], [], color=ATS_C, label="ATS")
    a.plot([], [], color=SA_C, ls="--", label="standalone")
    a.legend(fontsize=8)
    a.set_ylabel("Canopy snow [mm SWE]")
    a.set_title(f"Canopy snow, hourly: peak ATS {b['ats']['canopy_snow_peak_mm']:.1f} / standalone {b['sa']['canopy_snow_peak_mm']:.1f} mm, "
                f"r = {b['canopy_snow_corr']:.2f}", fontsize=10)
    a = fig.add_subplot(gs[1, :2], sharex=a)
    a.plot(hd, bud["ats"]["canopy_snow"] - bud["sa"]["canopy_snow"], color="0.25", lw=0.7)
    a.axhline(0, color="k", lw=0.6)
    a.set_ylabel("ATS - standalone [mm]")
    a.set_xlabel("day of simulation")
    a.set_title(f"Difference: bias {b['canopy_snow_bias_mm']:+.3f} mm, RMSE {b['canopy_snow_rmse_mm']:.3f} mm", fontsize=10)
    a = fig.add_subplot(gs[:, 2])
    x, y = bud["sa"]["canopy_snow"], bud["ats"]["canopy_snow"]
    a.scatter(x, y, s=4, alpha=0.4, color=ATS_C)
    lim = [0, max(x.max(), y.max()) * 1.05 + 1e-9]
    a.plot(lim, lim, "k-", lw=0.8)
    a.set_xlabel("standalone [mm]")
    a.set_ylabel("ATS [mm]")
    a.set_title("Hourly values", fontsize=10)
    for a_ in fig.axes:
        a_.grid(alpha=0.25)
    fig.suptitle(label, y=0.998, fontsize=13)
    fig.tight_layout()
    return fig


def figure_snow_budget(m, label):
    bud, b = m["_budget"], m["budget"]
    days, hd = _days()
    fig, ax = plt.subplots(3, 2, figsize=(14, 12))
    for col, (side, name) in enumerate((("sa", "standalone EcoSIM"), ("ats", "ATS-EcoSIM"))):
        s, a = bud[side], ax[0, col]
        a.plot(hd, s["cum_snowfall"], color="#bdbdbd", lw=7, solid_capstyle="butt", label="cumulative snowfall (wide gray band)")
        a.plot(hd, s["store"], color="#1f77b4", lw=1.2, label="canopy snow + ground SWE")
        a.plot(hd, s["cum_vapor"], color="#9467bd", lw=1.2, label="cumulative snow vapor loss")
        a.plot(hd, s["cum_resid"], color="#d62728", lw=1.2, label="implied melt and liquid outflow")
        a.plot(hd, s["store"] + s["cum_vapor"] + s["cum_resid"], color="k", lw=1.2, ls=(0, (5, 3)),
               label="sum of the three (black dashes on the band = closure)")
        m_ = b[side]
        a.set_title(f"{name}: snowfall {m_['snowfall_mm']:.0f} mm; vapor {m_['ground_snow_vapor_mm'] + m_['canopy_vapor_below_0C_mm']:.0f} mm "
                    f"({100 * m_['vapor_fraction_of_snowfall']:.0f}%); melt/outflow {m_['melt_and_outflow_mm']:.0f} mm", fontsize=9)
        a.set_ylabel("mm")
        if col == 0:
            a.legend(fontsize=7, loc="upper left")
    a = ax[1, 0]
    a.plot(hd, bud["ats"]["swe"], color=ATS_C, lw=0.9, label="ATS ground SWE")
    a.plot(hd, bud["sa"]["swe"], color=SA_C, lw=0.9, ls="--", label="standalone ground SWE")
    a.plot(hd, bud["ats"]["canopy_snow"], color=ATS_C, lw=0.7, alpha=0.6)
    a.plot(hd, bud["sa"]["canopy_snow"], color=SA_C, lw=0.7, ls="--", alpha=0.6)
    a.set_ylabel("mm SWE")
    a.set_title(f"Snow storage: ground SWE (thick) and canopy snow (thin); ground peak ratio {b['ground_swe_peak_ratio']:.2f}, r = {b['ground_swe_corr']:.2f}", fontsize=9)
    a.legend(fontsize=8)
    a = ax[1, 1]
    a.plot(hd, bud["ats"]["cum_resid"], color=ATS_C, lw=1.3, label="ATS")
    a.plot(hd, bud["sa"]["cum_resid"], color=SA_C, lw=1.3, ls="--", label="standalone")
    a.set_ylabel("cumulative mm")
    a.set_title(f"Implied melt and liquid outflow: ATS - standalone = {b['melt_difference_mm']:+.0f} mm over the run", fontsize=9)
    a.legend(fontsize=8)
    a = ax[2, 0]
    for side, color, ls, lab in (("ats", ATS_C, "-", "ATS"), ("sa", SA_C, "--", "standalone")):
        a.plot(hd, bud[side]["cum_resid_cold"], color=color, ls=ls, lw=1.3, label=f"{lab}: residual in cold hours")
    a.plot(hd, bud["sa"]["cum_snowfall_cold"], color="0.4", lw=1, ls=":", label="snowfall in cold hours (standalone)")
    a.set_ylabel("cumulative mm")
    a.set_xlabel("day of simulation")
    a.set_title(f"Closure test: residual summed over hours with air below {COLD_C:g} °C (no melt expected)", fontsize=9)
    a.legend(fontsize=7)
    a = ax[2, 1]
    a.axis("off")
    lines = [f"{'':32s}{'ATS':>10s}{'standalone':>12s}",
             f"{'snowfall [mm]':32s}{b['ats']['snowfall_mm']:10.1f}{b['sa']['snowfall_mm']:12.1f}",
             f"{'ground snow vapor [mm]':32s}{b['ats']['ground_snow_vapor_mm']:10.1f}{b['sa']['ground_snow_vapor_mm']:12.1f}",
             f"{'canopy vapor, air < 0 °C [mm]':32s}{b['ats']['canopy_vapor_below_0C_mm']:10.1f}{b['sa']['canopy_vapor_below_0C_mm']:12.1f}",
             f"{'storage at the end [mm]':32s}{b['ats']['storage_end_mm']:10.1f}{b['sa']['storage_end_mm']:12.1f}",
             f"{'melt and outflow (residual) [mm]':32s}{b['ats']['melt_and_outflow_mm']:10.1f}{b['sa']['melt_and_outflow_mm']:12.1f}",
             f"{'cold hours [h]':32s}{b['ats']['cold_hours']:10d}{b['sa']['cold_hours']:12d}",
             f"{'cold-hour snowfall [mm]':32s}{b['ats']['cold_snowfall_mm']:10.1f}{b['sa']['cold_snowfall_mm']:12.1f}",
             f"{'cold-hour residual [mm]':32s}{b['ats']['cold_residual_mm']:10.2f}{b['sa']['cold_residual_mm']:12.2f}",
             f"{'  as fraction of snowfall':32s}{b['ats']['cold_residual_fraction']:10.3f}{b['sa']['cold_residual_fraction']:12.3f}",
             "", f"forcing snowfall {b['snowfall_forcing_mm']:.1f} mm vs standalone partition {b['snowfall_sa_mm']:.1f} mm",
             f"(hourly r = {b['snowfall_corr_hourly']:.3f}; EcoSIM partitions the total precipitation itself)",
             f"ATS snowfall: {b['snowfall_source']}"]
    a.text(0.0, 1.0, "\n".join(lines), family="monospace", fontsize=8.5, va="top")
    for a_ in ax.ravel():
        if a_.axison:
            a_.grid(alpha=0.25)
            a_.axvline(365, color="0.8", lw=0.8)
    fig.suptitle(label, y=0.998, fontsize=13)
    fig.tight_layout()
    return fig


def html_rows(r):
    """diagnostic table rows (name, ATS / standalone, detail) of the new quantities of a test result r"""
    b = r.get("budget")
    if not b:
        return []
    f = R.fmt
    return [
        ("Evapotranspiration total [mm]", f"{f(b['ats']['et_total_mm'], '.1f')} / {f(b['sa']['et_total_mm'], '.1f')}",
         f"ratio {f(b['et_ratio'])}, daily r {f(b['et_corr_daily'])}, daily RMSE {f(b['et_rmse_daily'], '.3f')} mm/d. Components ATS (transp. / canopy / soil+litter / snow): "
         + " / ".join(f(b['ats'][f'et_{k}_mm'], '.0f') for k in ('transpiration', 'canopy', 'ground', 'snow')) + "; standalone: "
         + " / ".join(f(b['sa'][f'et_{k}_mm'], '.0f') for k in ('transpiration', 'canopy', 'ground', 'snow'))),
        ("Canopy snow peak [mm SWE]", f"{f(b['ats']['canopy_snow_peak_mm'], '.2f')} / {f(b['sa']['canopy_snow_peak_mm'], '.2f')}",
         f"hourly r {f(b['canopy_snow_corr'])}, bias {f(b['canopy_snow_bias_mm'], '+.3f')} mm, RMSE {f(b['canopy_snow_rmse_mm'], '.3f')} mm"),
        ("Ground snow water equivalent peak [mm]", f"{f(b['ats']['ground_swe_peak_mm'], '.1f')} / {f(b['sa']['ground_swe_peak_mm'], '.1f')}",
         f"ratio {f(b['ground_swe_peak_ratio'])}, hourly r {f(b['ground_swe_corr'])}, RMSE {f(b['ground_swe_rmse_mm'], '.2f')} mm"),
        ("Snow budget: melt and liquid outflow [mm]", f"{f(b['ats']['melt_and_outflow_mm'], '.1f')} / {f(b['sa']['melt_and_outflow_mm'], '.1f')}",
         f"snowfall {f(b['ats']['snowfall_mm'], '.0f')} / {f(b['sa']['snowfall_mm'], '.0f')} mm; vapor loss "
         f"{f(b['ats']['ground_snow_vapor_mm'] + b['ats']['canopy_vapor_below_0C_mm'], '.0f')} / "
         f"{f(b['sa']['ground_snow_vapor_mm'] + b['sa']['canopy_vapor_below_0C_mm'], '.0f')} mm; end storage "
         f"{f(b['ats']['storage_end_mm'], '.1f')} / {f(b['sa']['storage_end_mm'], '.1f')} mm"),
        (f"Snow budget closure in cold hours (air below {COLD_C:g} °C) [mm]",
         f"{f(b['ats']['cold_residual_mm'], '+.2f')} / {f(b['sa']['cold_residual_mm'], '+.2f')}",
         f"of {f(b['ats']['cold_snowfall_mm'], '.0f')} / {f(b['sa']['cold_snowfall_mm'], '.0f')} mm snowfall in those hours "
         f"({f(100 * b['ats']['cold_residual_fraction'], '+.1f')}% / {f(100 * b['sa']['cold_residual_fraction'], '+.1f')}%)"),
        ("Snowfall: forcing file vs standalone partition [mm]", f"{f(b['snowfall_forcing_mm'], '.1f')} / {f(b['snowfall_sa_mm'], '.1f')}",
         f"hourly r {f(b['snowfall_corr_hourly'], '.3f')}; ATS is given total precipitation and EcoSIM partitions it, the ATS budget uses the forcing file's snow"),
    ]


NOTE_HTML = """<div class='note'><b>Evapotranspiration, canopy snow and the snow budget.</b>
Total ET is transpiration + canopy evaporation + soil and litter evaporation + snow evaporation and sublimation, as a loss in mm;
ATS from its <code>surface-*</code> fields, the standalone from <code>QTransp_col</code>, <code>QVegEvap_col</code>,
<code>EVAPSoil_col</code> + <code>EVAPLitr_col</code> and <code>EVAPSnow_col</code> (their sum is the standalone's <code>ECO_ET_col</code>).
Canopy snow is <code>surface-canopy_snow</code> against <code>SWECanopy_col</code>. ATS keeps EcoSIM's snowpack layers as state
(<code>surface-snow_layer_*</code>); the ground snow water equivalent is dry snow + liquid + 0.92 ice summed over the five layers, which is
how EcoSIM forms <code>SNOWPACK_col</code>. The budget is
<i>snowfall &minus; &Delta;(canopy snow + ground SWE) &minus; snow vapor loss &minus; canopy evaporation while the air is below 0&nbsp;&deg;C = melt and liquid outflow</i>.
Neither model has a melt output, so the last term is what is left over: melt, drainage and the drip of melted canopy snow (rain that the pack retains
counts with a negative sign). It cannot be wrong by construction, so the test of the bookkeeping is the same balance over the hours with the air
below &minus;2&nbsp;&deg;C, where nothing melts and the residual should vanish. The ATS snowfall is the forcing file's, because ATS passes the total
precipitation to EcoSIM, which partitions it itself (the standalone's <code>SNOFAL_col</code>); the two totals are listed per test.</div>"""
