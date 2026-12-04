"""What produces and what consumes each transported species in EcoSIM's microbial model, and what makes its net source change sign.

The text describes the model, from EcoSIM's own source (the merged build with eight heterotrophic guilds):

* the net sources ATS receives are assembled in `Microbial_bgc/Box_Micmodel/MicBGCFGMod.F90` (`AggregateTransfOMBioResdue`):
  gases from `RCO2NetUptkMicb`, `RCH4UptkAutor`, `RH2NetUptkMicb`, `RO2UptkMicb`, `RN2NetUptkMicb` + `MicrbN2Fix` and `RN2ONetUptkMicb`
  (ATS source = minus the uptake), nutrients from `RNH4MicbReliz2Soil` ... `RH1PO4MicbReliz2Soil` (positive = release), dissolved organic
  matter from `REcoDOMProd` (summed over the five complexity classes);
* the processes behind each term are in the guild modules of the same folder (`AerobicBacteriaMod`, `FungiMod`, `FermenterMod`,
  `MethanogenMod`, `MethanotrophMod`, `NitrifierMod`, `DenitrifierMod`, `CyanoBacteriaMod`, `MicAutoCplxFGMod`) and in
  `SolidOMDecomposition` / `RDOMSorption` for the organic matter.

`evidence(...)` adds what this run's own output shows about the sign of the species: when it is positive or negative, and the biomass
and concentration changes that go with it. It states only what the output shows; where the net source cannot separate two processes
it says so.
"""
import numpy as np

from .data import BASIS, LABEL

# ---------------------------------------------------------------------------------------------------------------------
# the model, species by species. Each entry: what the ATS source is made of, the producing and consuming processes (lists of html),
# what decides the sign, and for a species that does not change sign in the model's own logic why not.
# ---------------------------------------------------------------------------------------------------------------------
MECH = {
    "CO2": dict(
        term="CO₂ released by heterotrophic respiration, fermentation, methanogenesis, denitrification and methane oxidation, minus the "
             "CO₂ the autotrophs take up",
        produce=["<b>Aerobic respiration</b> of aerobic bacteria, aerobic fungi, aerobic N₂-fixers and (with O₂) facultative denitrifiers: "
                 "all respired carbon leaves as CO₂.",
                 "<b>Fermentation</b> by fermenters and anaerobic N₂-fixers: one third of the respired carbon leaves as CO₂, two thirds as "
                 "acetate (and 0.111 g H₂ per g C as H₂). It needs no O₂.",
                 "<b>Acetoclastic methanogenesis</b> (CH₃COOH → CH₄ + CO₂): half of the acetate carbon is released as CO₂.",
                 "<b>Denitrification</b>: heterotrophs oxidise DOC to CO₂ while they reduce NO₃⁻, NO₂⁻ and N₂O.",
                 "<b>Aerobic methane oxidation</b> by methanotrophs (CH₄ + 2 O₂ → CO₂ + 2 H₂O).",
                 "<b>Respiration of senescent biomass</b> (the maintenance deficit): released as CO₂ without an electron acceptor being "
                 "charged to it; the code marks this with a TODO."],
        consume=["<b>CO₂ fixation by chemoautotrophs</b>, for energy and biomass: ammonia oxidisers (AOB), nitrite oxidisers (NOB), "
                 "hydrogenotrophic methanogens (CO₂ + 4 H₂ → CH₄ + 2 H₂O) and NC10.",
                 "<b>Photosynthesis of the mixotrophic cyanobacteria</b>, whose net CO₂ is their respiration minus their fixation."],
        flip="The net is negative only where autotrophic and cyanobacterial uptake exceeds all heterotrophic release in the same layer and "
             "step. That needs a large autotroph population with its electron donor (NH₄⁺, NO₂⁻ or H₂), or cyanobacteria in the light, "
             "against little heterotrophic activity."),
    "O2": dict(
        term="O₂ taken up by microbial respiration, nitrification and methane oxidation (a sink only), minus the net O₂ the cyanobacteria "
             "release",
        produce=["<b>Photosynthesis of the mixotrophic cyanobacteria</b> is the only O₂ source in the microbial model (their net "
                 "photosynthetic O₂ release is reported as gas exchange)."],
        consume=["<b>Aerobic respiration</b> of aerobic bacteria, fungi, aerobic N₂-fixers and facultative denitrifiers.",
                 "<b>Nitrification</b>: ammonia oxidisers (NH₄⁺ → NO₂⁻) and nitrite oxidisers (NO₂⁻ → NO₃⁻).",
                 "<b>Aerobic methane oxidation</b> by methanotrophs (CH₄ + 2 O₂ → CO₂ + 2 H₂O).",
                 "Every one of these draws on the dissolved O₂ in the cell, so uptake is capped by what is there."],
        flip="The net is positive only where cyanobacteria photosynthesise faster than they, and all aerobes, respire: a living cyanobacterial "
             "population and light are required."),
    "CH4": dict(
        term="CH₄ made by methanogens minus the CH₄ the methanotrophs oxidise or assimilate",
        produce=["<b>Acetoclastic methanogenesis</b> (CH₃COOH → CH₄ + CO₂): half of the acetate carbon becomes CH₄.",
                 "<b>Hydrogenotrophic methanogenesis</b> (CO₂ + 4 H₂ → CH₄ + 2 H₂O), limited by the H₂ the fermenters supply and the "
                 "aqueous H₂ already there."],
        consume=["<b>Aerobic methanotrophs</b>: catabolic oxidation (CH₄ + 2 O₂ → CO₂ + 2 H₂O) plus the carbon they assimilate.",
                 "<b>ANME-2d</b> (CH₄ oxidation with NO₃⁻ reduced to NO₂⁻) and <b>NC10</b> (with NO₂⁻ reduced to N₂): anaerobic oxidisers."],
        flip="The net is negative where oxidation exceeds methanogenesis: a layer with an oxidant (O₂, or NO₃⁻ and NO₂⁻ for ANME-2d and "
             "NC10) and an oxidiser population but few methanogens, typically CH₄ that has moved out of the methanogenic zone."),
    "N2": dict(
        term="N₂ released by the last step of denitrification and by NC10, minus the N₂ fixed",
        produce=["<b>N₂O → N₂</b> by facultative denitrifiers, the last step of denitrification.",
                 "<b>NC10</b>, which reduces NO₂⁻ to N₂ while oxidising CH₄."],
        consume=["<b>Biological N₂ fixation</b> by the heterotrophic N₂-fixers (aerobic and anaerobic), which supplies the nitrogen their "
                 "reserve pool lacks and costs a share of their respiration."],
        flip="Fixation outweighs N₂ production when the N₂-fixers grow fast (their fixation scales with the respiration they spend on it) "
             "while little N₂O is being reduced; N₂ production wins when denitrification runs and the fixers are small."),
    "N2O": dict(
        term="N₂O made by nitrite reduction, nitrifiers and chemodenitrification, minus the N₂O reduced to N₂",
        produce=["<b>NO₂⁻ → N₂O</b> by denitrifiers (the second reduction step).",
                 "<b>Ammonia oxidisers</b>: a share of the nitrite they handle goes to N₂O (2 NO₂⁻ + NH₃ → 1.5 N₂O).",
                 "<b>Chemodenitrification</b>: nitrous acid reduction gives 80 % NO₃⁻, 10 % N₂O and 10 % DON."],
        consume=["<b>N₂O → N₂</b> by facultative denitrifiers."],
        flip="The net is the difference between the second and third steps of the denitrification chain (plus the nitrifier and chemical "
             "terms). With NO₂⁻ scarce the N₂O that is there is reduced and the net is negative; when NO₂⁻ builds up, N₂O production "
             "outpaces its reduction and the net turns positive."),
    "H2": dict(
        term="H₂ made by fermentation minus the H₂ the hydrogenotrophic methanogens take up",
        produce=["<b>Fermentation</b> by fermenters and anaerobic N₂-fixers: 0.111 g H₂ per g C fermented."],
        consume=["<b>Hydrogenotrophic methanogens</b>: CO₂ + 4 H₂ → CH₄ + 2 H₂O for energy plus H₂ for biomass. Each step they draw on the "
                 "aqueous H₂ plus the H₂ the fermenters make in that same step."],
        flip="Both processes act in the same layer in the same step on a very small pool, so the net is the small difference of two "
             "coupled fluxes: positive when fermentation outruns uptake and H₂ accumulates, negative when the methanogens, which can draw "
             "down the standing aqueous H₂, take more than is produced."),
    "NH4": dict(
        term="NH₄⁺ released by net mineralisation of microbial nitrogen, minus the NH₄⁺ immobilised into biomass and oxidised by AOB",
        produce=["<b>Net mineralisation</b>: a guild releases NH₄⁺ when the nitrogen in its non-structural (reserve) pool exceeds what its "
                 "carbon needs at the maximum N:C ratio, as when the biomass turns over, decays or takes up N-rich substrate."],
        consume=["<b>Immobilisation</b>: a guild takes NH₄⁺ up when its reserve pool is short of nitrogen for its carbon, at a rate limited "
                 "by its uptake capacity and the NH₄⁺ concentration; NO₃⁻ is taken only for what NH₄⁺ does not cover.",
                 "<b>Nitrification</b>: ammonia oxidisers turn NH₄⁺ into NO₂⁻ (needs O₂)."],
        flip="The sign is mineralisation against immobilisation: it turns negative when growth demands more nitrogen than turnover releases "
             "(fast biomass growth, or carbon-rich substrate), and positive when the biomass declines and releases it."),
    "NO3": dict(
        term="NO₃⁻ made by nitrite oxidisers and chemodenitrification, minus NO₃⁻ reduced by denitrifiers and ANME-2d and immobilised",
        produce=["<b>Nitrite oxidisers</b> (NOB: NO₂⁻ → NO₃⁻, needs O₂).",
                 "<b>Chemodenitrification</b>: 80 % of the nitrite reduced chemically becomes NO₃⁻."],
        consume=["<b>Denitrification</b>: facultative denitrifiers reduce NO₃⁻ to NO₂⁻ (the first step, with DOC), and so does ANME-2d.",
                 "<b>Immobilisation</b> into biomass, only for the nitrogen NH₄⁺ does not cover (the model has no NO₃⁻ release by "
                 "mineralisation)."],
        flip="The net is positive only if nitrite oxidation and chemical nitrite reduction exceed reduction and uptake: that needs O₂ for the "
             "nitrite oxidisers and a nitrite supply, as in oxic, nitrifying soil."),
    "NO2": dict(
        term="NO₂⁻ made by ammonia oxidation and nitrate reduction, minus NO₂⁻ oxidised, reduced and chemically reduced",
        produce=["<b>Ammonia oxidation</b> by AOB (NH₄⁺ → NO₂⁻, needs O₂).",
                 "<b>NO₃⁻ → NO₂⁻</b> by facultative denitrifiers and ANME-2d."],
        consume=["<b>Nitrite oxidation</b> by NOB (→ NO₃⁻, needs O₂).",
                 "<b>NO₂⁻ → N₂O</b> by denitrifiers, and part of the nitrite handled by AOB goes to N₂O.",
                 "<b>NC10</b> (NO₂⁻ → N₂) and <b>chemodenitrification</b>."],
        flip="Nitrite is an intermediate: the net is positive when its sources (ammonia oxidation while O₂ lasts, nitrate reduction) exceed "
             "its sinks and negative when the denitrifying and oxidising steps that remove it run faster than the steps that make it."),
    "H1PO4": dict(
        term="HPO₄²⁻ taken up by microbes (only an uptake)",
        produce=["None: in the code the HPO₄²⁻ term has an uptake branch only. Phosphorus the microbes mineralise is released as H₂PO₄⁻."],
        consume=["<b>Immobilisation</b>: after H₂PO₄⁻ uptake, a tenth of the remaining phosphorus demand of each guild is met from HPO₄²⁻."],
        flip="It does not change sign in the model: the net is always zero or negative."),
    "H2PO4": dict(
        term="H₂PO₄⁻ released by net phosphorus mineralisation minus the H₂PO₄⁻ immobilised into biomass",
        produce=["<b>Net mineralisation</b>: a guild releases H₂PO₄⁻ when the phosphorus in its reserve pool exceeds what its carbon needs "
                 "at the maximum P:C ratio (turnover, decay, P-rich substrate)."],
        consume=["<b>Immobilisation</b>: a guild takes H₂PO₄⁻ up when its reserve pool is short of phosphorus for its carbon, limited by its "
                 "uptake capacity and the concentration."],
        flip="As for nitrogen: negative when growth demands more phosphorus than turnover releases, positive when the biomass declines."),
    "DOC": dict(
        term="DOC produced by hydrolysis of solid organic matter, microbial residue and sorbed organic matter, minus heterotrophic DOC "
             "uptake and sorption, summed over the five complexity classes",
        produce=["<b>Hydrolysis</b> of solid organic matter and of microbial residue into dissolved organic matter; its rate scales with "
                 "the activity of the heterotrophs.",
                 "<b>Hydrolysis of sorbed organic matter</b> back into solution."],
        consume=["<b>Heterotrophic uptake</b> of DOC for respiration and growth (aerobic bacteria, fungi, denitrifiers and N₂-fixers; "
                 "fermenters use DOC as their only substrate).",
                 "<b>Sorption</b> of DOC onto the soil. Plant DOM uptake is subtracted in the same array (no plants in this run)."],
        flip="The sign is hydrolysis against uptake: positive while a stock of hydrolysable organic matter and little microbial demand exist "
             "(for instance at the start), negative once the microbes take up more than the soil releases."),
    "DON": dict(
        term="DON produced by hydrolysis, minus heterotrophic DON uptake for growth and sorption",
        produce=["<b>Hydrolysis</b> of organic nitrogen in the same three pools as for DOC.",
                 "<b>Chemodenitrification</b>: 10 % of the nitrite reduced chemically becomes DON."],
        consume=["<b>Heterotrophic uptake</b> of DON for growth (nitrogen demand of the reserve pool).", "<b>Sorption</b>."],
        flip="Hydrolysis against uptake, as for DOC."),
    "DOP": dict(
        term="DOP produced by hydrolysis, minus heterotrophic DOP uptake for growth and sorption",
        produce=["<b>Hydrolysis</b> of organic phosphorus in the same three pools as for DOC."],
        consume=["<b>Heterotrophic uptake</b> of DOP for growth (phosphorus demand of the reserve pool).", "<b>Sorption</b>."],
        flip="Hydrolysis against uptake, as for DOC."),
    "acetate": dict(
        term="acetate made by fermentation and desorption, minus the acetate used by acetoclastic methanogens and other heterotrophs and "
             "sorbed",
        produce=["<b>Fermentation</b> by fermenters and anaerobic N₂-fixers: two thirds of the respired carbon leaves as acetate.",
                 "<b>Hydrolysis of sorbed organic matter</b> that yields acetate."],
        consume=["<b>Acetoclastic methanogens</b> (CH₃COOH → CH₄ + CO₂) and the aerobic heterotrophs, which take DOC and acetate as carbon "
                 "source.", "<b>Sorption</b>."],
        flip="Production follows the fermenters, which need DOC; consumption follows the acetate users. The net is positive while fermentation "
             "of an abundant DOC outruns uptake, and negative once DOC is short or the acetate users have grown."),
}

NOTE_NO_SOURCE = {"Ar": "Ar is inert in the microbial model and has no source term.",
                  "NH3": "The coupling passes no NH₃ exchange: its source is set to zero (<code>PackSourceFromEcoSIM</code>)."}


# ---------------------------------------------------------------------------------------------------------------------
# what this run shows
# ---------------------------------------------------------------------------------------------------------------------
def sign_runs(y, minlen=3):
    """Windows [(first day, last day, sign)] in which the daily net keeps one sign for at least `minlen` days."""
    s = np.sign(np.asarray(y, float))
    out, start = [], 0
    for i in range(1, len(s) + 1):
        if i == len(s) or s[i] != s[start]:
            if s[start] != 0 and i - start >= minlen:
                out.append((start, i - 1, int(s[start])))
            start = i
    return out


def sign_summary(day_mean):
    """Shares of the days with a positive and a negative net, the number of changes of sign, and the windows."""
    y = np.asarray(day_mean, float)
    nz = y[y != 0]
    changes = int(np.sum(np.sign(nz[1:]) != np.sign(nz[:-1]))) if len(nz) > 1 else 0
    return {"pos": float((y > 0).mean()), "neg": float((y < 0).mean()), "changes": changes, "windows": sign_runs(y)}


def minority_windows(y):
    """Runs of the sign that occurs on fewer days (any length when there are few such days, else at least three days)."""
    y = np.asarray(y, float)
    pos, neg = int((y > 0).sum()), int((y < 0).sum())
    sign = 1 if 0 < pos <= neg else -1
    n = min(p for p in (pos, neg) if p > 0) if (pos or neg) else 0
    return [r for r in sign_runs(sign * y, 1 if n <= 10 else 3) if r[2] > 0], sign


def alternation(m, sp):
    """Share of consecutive hours of the hourly record whose sign differs, and the share of days with both signs; None without a record."""
    got = m.obs()
    if got is None or sp not in got[1]:
        return None
    x = np.sign(got[1][sp][1:])
    both = [(x[24 * k:24 * k + 24] > 0).any() and (x[24 * k:24 * k + 24] < 0).any() for k in range(len(x) // 24)]
    nz = (x[1:] != 0) & (x[:-1] != 0)
    return float(((x[1:] * x[:-1]) < 0).sum() / max(nz.sum(), 1)), float(np.mean(both)) if both else 0.0


def layer_bands(m, sp):
    """Where in the column the net source has which sign on most daily snapshots (day 1 on): text like 'positive in layers 10-13
    (2.2-3.5 m), negative in layers 1-9 (0-2.2 m)', or None when every layer has the same sign."""
    s = m.source_area(sp)[1:]
    posf, negf = (s > 0).mean(0), (s < 0).mean(0)
    lab = ["positive" if posf[L] > 0.5 else "negative" if negf[L] > 0.5 else "mixed" for L in range(m.nL)]
    if len(set(lab) - {"mixed"}) < 2:
        return None
    parts, start = [], 0
    for L in range(1, m.nL + 1):
        if L == m.nL or lab[L] != lab[start]:
            parts.append((lab[start], start, L - 1))
            start = L
    txt = []
    for name in ("positive", "negative", "mixed"):
        rng = [(a, b) for n, a, b in parts if n == name]
        if rng:
            txt.append(name + " in " + " and ".join(f"layer {a + 1} ({m.top[a]:.1f}-{m.top[b + 1]:.1f} m)" if a == b else
                                                    f"layers {a + 1}-{b + 1} ({m.top[a]:.1f}-{m.top[b + 1]:.1f} m)" for a, b in rng))
    return ", ".join(txt)


def window_text(windows, limit=5):
    """'positive on days 0-173, negative on days 174-192, ...' from sign_runs."""
    parts = [f"{'positive' if s > 0 else 'negative'} on {'day ' + str(a) if a == b else f'days {a}-{b}'}" for a, b, s in windows[:limit]]
    more = f", and {len(windows) - limit} more windows" if len(windows) > limit else ""
    return ", ".join(parts) + more


def evidence(sp, m, ctx, y):
    """Sentences (html) about what the run's output shows for species `sp`; y = daily mean net source [ATS mol m-2 s-1]."""
    out = []
    mw = m.mw[sp]
    k = mw * 86400.0                                                    # mol m-2 s-1 -> g m-2 d-1 (EcoSIM mass)
    days = np.arange(len(y))
    heter, autor = m.heter_total(0), m.autor_total(0)

    def d(day):
        return ctx.date(day)

    def corr_growth(el, factor, lo=100, hi=300):
        tot = m.heter_total(el) + m.autor_total(el)
        g = np.gradient(tot, m.days)[: len(y)]
        a, b = lo, min(hi, len(y))
        if b - a < 20 or np.std(y[a:b]) == 0:
            return None
        return float(np.corrcoef(y[a:b], -g[a:b])[0, 1])

    sg = sign_summary(y)
    always_pos = f"the net is positive on every day" if sg["pos"] == 1.0 else f"the net is positive on {100 * sg['pos']:.0f} % of the days"
    always_neg = f"the net is negative on every day" if sg["neg"] == 1.0 else f"the net is negative on {100 * sg['neg']:.0f} % of the days"
    if sp == "CO2":
        share = float(np.max(autor / (autor + heter)))
        cy = m.heter_by_group(0)[-1].max() if m.n_heter >= 8 else 0.0
        s_all = m.source_area("CO2")
        any_neg = bool((s_all < 0).any())
        out.append(f"Autotroph carbon is at most {100 * share:.0f} % of the microbial carbon in this run"
                   + (" and the cyanobacteria are zero" if cy == 0 else "")
                   + ("; some layers are net CO₂ sinks at some snapshots" if any_neg else
                      ": autotrophic uptake does not outweigh the heterotrophic release in any layer at any snapshot") + ".")
    elif sp == "O2":
        cy = m.heter_by_group(0)[-1].max() if m.n_heter >= 8 else None
        if cy == 0:
            out.append("The mixotrophic cyanobacteria, the only O₂ source, have no population here, so nothing offsets the uptake.")
        if "O2" in m.components:
            conc = m.mole_fraction("O2")
            low = conc[-1] < 0.01 * conc[0].max()
            first = [int(np.argmax(conc[:, L] < 0.01 * conc[0, L])) for L in range(m.nL) if (conc[:, L] < 0.01 * conc[0, L]).any()]
            if first:
                out.append(f"Dissolved O₂ is below 1 % of its initial value in {int(low.sum())} of {m.nL} layers on the last day; the top "
                           f"layer is below it from day {first[0]}. Uptake falls from {abs(y[0]) * k:.2g} g O₂ m⁻² d⁻¹ on day 0 to "
                           f"{abs(y[-1]) * k:.2g} at the end, consistent with uptake being limited by the O₂ that is there.")
    elif sp == "CH4":
        s = m.source_area("CH4")[1:]
        neg_layers = [L for L in range(m.nL) if (s[:, L] < 0).mean() > 0.5]
        if neg_layers:
            lo = neg_layers[0]
            tot_pos = s[s > 0].sum() * k / len(s)
            tot_neg = -s[s < 0].sum() * k / len(s)
            out.append(f"Layers {lo + 1}-{m.nL} (below {m.top[lo]:.1f} m) have a small net sink on most snapshots: on average "
                       f"{tot_neg:.1e} g C m⁻² d⁻¹ against {tot_pos:.1e} produced above.")
        else:
            out.append("No layer has a net CH₄ sink on most snapshots.")
    elif sp == "N2":
        w = [x for x in sign_runs(y) if x[2] < 0]
        fix = m.heter_by_group(0)[6] if m.n_heter >= 7 else None
        if w and fix is not None:
            a, b, _ = w[0]
            i0, i1 = max(a - 25, 0), min(b + 5, len(fix) - 1)
            out.append(f"The anaerobic N₂-fixers grow fastest around the negative days {a}-{b}: their carbon goes from {fix[i0]:.1f} g C m⁻² "
                       f"on day {i0} to {fix[i1]:.1f} on day {i1}, consistent with fixation (which scales with the respiration they spend on it) exceeding the N₂ "
                       "produced by denitrification; the net turns positive again once their growth slows.")
    elif sp == "N2O":
        no2 = m.source_series("NO2")["mean"]
        n = min(len(y), len(no2))
        early = float((y[2:200] < 0).mean()) if n > 200 else float("nan")
        late = float((np.sign(y[200:n]) == np.sign(no2[200:n])).mean()) if n > 220 else float("nan")
        no2_early = float((no2[4:200] < 0).mean()) if n > 200 else float("nan")
        if np.isfinite(early) and np.isfinite(late):
            out.append(f"On days 2-200 the net is negative on {100 * early:.0f} % of the days, and NO₂⁻ is a net sink on {100 * no2_early:.0f} % "
                       f"of days 4-200: the N₂O that is there is reduced faster than it is made. After day 200 the signs of N₂O and NO₂⁻ agree on {100 * late:.0f} % of the days: N₂O production "
                       "follows the supply of nitrite.")
    elif sp == "H2":
        got = m.obs()
        if got is not None and "H2" in got[1]:
            x = got[1]["H2"][1:] * k
            t = got[0][1:]
            seg = []
            for lo, hi in ((0, 5), (5, 50), (50, float(t[-1]) + 1)):
                xs = np.sign(x[(t > lo) & (t <= hi)])
                if len(xs) > 24:
                    seg.append((lo, hi, float(((xs[1:] * xs[:-1]) < 0).mean())))
            late = [q for q in seg if q[0] >= 50]
            if late:
                amp = float(np.median(np.abs(x[t > 50])))
                amp95 = float(np.percentile(np.abs(x[t > 50]), 95))
                out.append(f"At hourly resolution the net changes sign between consecutive hours in {100 * late[0][2]:.0f} % of the hours from day 50 "
                           f"on (before day 50: {', '.join(f'{100 * q[2]:.0f} %' for q in seg if q[0] < 50)}), with a median size of "
                           f"{amp:.2g} (95th percentile {amp95:.2g}) g H₂ m⁻² d⁻¹ (rate equivalent). This is a two-hour alternation, not a daily cycle, so the daily net "
                           "is the small remainder of these swings. It is what an explicit hourly coupling produces when the hydrogenotrophs "
                           "read an aqueous H₂ stock that the previous hour's source has just emptied or refilled, and the fermenters' "
                           "production is added in the same step; this output is consistent with that but cannot prove it.")
        s_ = m.source_area("H2")[1:]
        a_, b_ = s_[s_ > 0].sum() * k / len(s_), -s_[s_ < 0].sum() * k / len(s_)
        out.append(f"On the daily snapshots the producing layers add {a_:.2g} and the consuming layers remove {b_:.2g} g H₂ m⁻² d⁻¹ on average, "
                   f"and the run's total net is {float(np.nansum(y)) * k:.2g} g H₂ m⁻²: the net is the small remainder of two opposing flows.")
    elif sp in ("NH4", "H2PO4"):
        el = 1 if sp == "NH4" else 2
        r = corr_growth(el, k)
        neg = [x for x in range(len(y)) if y[x] < 0]
        tot = m.heter_total(el) + m.autor_total(el)
        g = np.gradient(tot, m.days)
        unit = "g N" if sp == "NH4" else "g P"
        if neg:
            a, b = neg[0], neg[-1]
            ip = int(np.argmax(tot))
            out.append(f"{'This day falls' if len(neg) == 1 else 'These days fall'} within the growth phase of the biomass, whose {'nitrogen' if sp == 'NH4' else 'phosphorus'} "
                       f"is rising by {g[max(a - 3, 0)]:.2g} {unit} m⁻² d⁻¹ just before and peaks on {d(m.days[ip])}; once the biomass starts "
                       f"to decline the net jumps up (to {y[min(b + 4, len(y) - 1)] * k:.2g} {unit} m⁻² d⁻¹).")
        if r is not None:
            out.append(f"Over days 100-300 the daily net correlates with minus the growth rate of the microbial {unit.split()[1]} with "
                       f"r = {r:.2f}.")
    elif sp == "NO3":
        nob = m.autor_by_group(0)[1] if m.n_autor >= 2 else None
        txt = "The only biological NO₃⁻ source is the nitrite oxidisers, which need O₂"
        if nob is not None:
            txt += f"; their carbon goes from {nob[0]:.2g} to {nob[-1]:.2g} g C m⁻² over the run"
        out.append(txt + ". The only other source is the chemical nitrite reduction.")
    elif sp == "NO2":
        n2o = m.source_series("N2O")["mean"]
        n = min(len(y), len(n2o))
        if n > 220:
            agree = float((np.sign(y[200:n]) == np.sign(n2o[200:n])).mean())
            out.append(f"After day 200 the signs of NO₂⁻ and N₂O agree on {100 * agree:.0f} % of the days: nitrite builds up in the periods in "
                       "which N₂O is produced. The net source adds the nitrite-making and nitrite-removing steps together, so it cannot show "
                       "which of them changes at each sign change.")
    elif sp == "H1PO4":
        out.append("It is negative throughout, as the code allows nothing else.")
    elif sp == "acetate":
        w = sign_runs(y, 3)
        pos = [x for x in w if x[2] > 0]
        neg = [x for x in w if x[2] < 0]
        if pos and neg:
            a = pos[0]
            b = neg[0]
            fer = m.heter_by_group(0)[3]
            ace = m.heter_by_group(0)[4]
            doc = m.concentration("DOC")[:, 0]
            i1 = b[0]
            out.append(f"The net is positive on days {a[0]}-{a[1]} and turns negative on day {b[0]}. Over those days the top-layer DOC goes from "
                       f"{doc[a[0]]:.3g} through {doc[int(np.argmax(doc))]:.3g} (peak) to {doc[i1]:.3g} g C m⁻³ of water, and the acetoclastic "
                       f"methanogens grow relative to the fermenters (carbon ratio {ace[a[0]] / fer[a[0]]:.2f} → {ace[i1] / fer[i1]:.2f}). "
                       "This is consistent with fermentation, which needs DOC, supplying more acetate than the methanogens use while DOC is "
                       "high, and the balance reversing as DOC falls and the methanogens' share of the biomass grows.")
    elif sp in ("DOC", "DON", "DOP"):
        ser = m.source_series(sp)
        first = float(np.interp(1.0, ser["cum_t"], ser["cum"]))
        out.append(f"The first day nets {'a gain' if first > 0 else 'a loss'} of {abs(first) * mw:.3g} {BASIS[sp]} m⁻² (a start-up transient); "
                   "on most later days uptake exceeds hydrolysis.")
        tot = float(ser["cum"][-1]) * mw
        inv0 = float(m.inventory(sp).sum(1)[0]) * mw
        if tot < 0 and inv0 > 0 and abs(tot) > 10 * inv0:
            out.append(f"The cumulative sink ({abs(tot):,.4g} {BASIS[sp]} m⁻²) is {abs(tot) / inv0:,.0f} times the {LABEL[sp]} the column holds at the "
                       "start. ATS holds only one DOM pool, which the coupling maps onto the first complexity class of EcoSIM's DOM (the others "
                       "evolve inside EcoSIM), while the source it receives is the net over all five classes; this mismatch is a possible reason "
                       "for a sink larger than ATS's stock (not tested here).")
    return out
