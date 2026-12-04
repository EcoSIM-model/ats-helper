"""Reading the output of one ATS-EcoSIM run with the microbial model: a single column, ATS only (no standalone EcoSIM).

A run folder holds `ats_vis_data.h5` and `ats_vis_mesh.h5` (subsurface visualization) with the microbial biomass
(`heter_biomass.N`, `autor_biomass.N`), the dissolved species and the EcoSIM source terms of every cell, and usually
`bgc_sources.dat`, the hourly domain integral of those sources. Needs numpy and h5py.

Conventions fixed by the coupling (EcoSIM `ATSTracerMapMod.F90`, `ATSStateRegistryMod.F90`; both checked against the output):

* biomass: `heter_biomass.k` with k = element + 3 * (3 * guild + pool) + 9 * n_guilds * complex, element C, N, P; pool kinetic,
  recalcitrant, reserve; five substrate complexes; `autor_biomass.k` the same without the complex. Grams per m2 of ground, per layer.
* the source `subsurface_ecosim_mole_fraction_source.i` is [mol m-3 s-1] of the i-th transported component, positive = EcoSIM puts
  the species into the water. EcoSIM hands over MASSES (g C for CO2 and CH4, ...), the coupling divides them by a molar weight per
  species (CO2 44.01, CH4 16.04, ...), so one ATS "mole" of CO2 stands for 44.01 g of EcoSIM carbon, not 12.011. `MW` holds those
  weights: mass in EcoSIM's own units = ATS moles x MW.
"""
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import h5py
import numpy as np

from geochem_report.data import Run, RunError

# ---------------------------------------------------------------------------------------------------------------------
# names (EcoSIM MicBGCPars.F90: hmicname, amicname, micbiom, cplxname)
# ---------------------------------------------------------------------------------------------------------------------
HETER_GROUPS = [
    # (name in figures, what it does, anaerobic)
    ("Aerobic bacteria", "aerobic heterotrophic bacteria: oxidize organic matter with O₂", False),
    ("Facultative denitrifiers", "heterotrophs that respire O₂ or, without it, nitrate and nitrite", False),
    ("Aerobic fungi", "aerobic heterotrophic fungi", False),
    ("Fermenters", "anaerobic fermenters: organic matter to acetate, H₂ and CO₂", True),
    ("Acetoclastic methanogens", "archaea that split acetate into CH₄ and CO₂", True),
    ("Aerobic N2-fixers", "aerobic heterotrophic N₂-fixers", False),
    ("Anaerobic N2-fixers", "anaerobic heterotrophic N₂-fixers", True),
    ("Mixotrophic cyanobacteria", "cyanobacteria (light and organic carbon); no seed population in this model setup", False),
]
AUTOR_GROUPS = [
    ("AOB", "ammonia-oxidizing bacteria: NH₄⁺ to nitrite", False),
    ("NOB", "nitrite-oxidizing bacteria: nitrite to nitrate", False),
    ("Aerobic methanotrophs", "oxidize CH₄ with O₂", False),
    ("ANME-2d", "anaerobic methane oxidizers (ANME-2d)", True),
    ("Hydrogenotrophic methanogens", "archaea that make CH₄ from H₂ and CO₂", True),
    ("NC10", "anaerobic methane oxidizers (NC10, nitrite-dependent)", True),
]
POOLS = ["kinetic", "recalcitrant", "reserve"]
COMPLEXES = ["woody litter", "foliar litter", "manure", "POM", "humus"]
ELEMENTS = ["C", "N", "P"]
MOLAR = {"C": 12.011, "N": 14.007, "P": 30.974}

# ---------------------------------------------------------------------------------------------------------------------
# species: the order of the EcoSIM tracer map (ATSTracerMapMod.F90), the molar weights the coupling divides masses by, and the mass
# EcoSIM's masses stand for: (label for figures, weight [g/mol], basis of the mass)
# ---------------------------------------------------------------------------------------------------------------------
DEFAULT_COMPONENTS = ["CO2", "CH4", "O2", "N2", "N2O", "H2", "Ar", "NH3", "NH4", "NO3", "NO2", "H1PO4", "H2PO4", "DOC", "DON", "DOP",
                      "acetate"]
MW = {"CO2": 44.01, "CH4": 16.04, "O2": 32.00, "N2": 28.01, "N2O": 44.01, "H2": 2.016, "Ar": 39.95, "NH3": 17.03, "NH4": 18.04,
      "NO3": 62.00, "NO2": 46.01, "H1PO4": 96.99, "H2PO4": 97.99, "DOC": 12.011, "DON": 14.007, "DOP": 30.974, "acetate": 59.044}
LABEL = {"CO2": "CO₂", "CH4": "CH₄", "O2": "O₂", "N2": "N₂", "N2O": "N₂O", "H2": "H₂", "Ar": "Ar",
         "NH3": "NH₃", "NH4": "NH₄⁺", "NO3": "NO₃⁻", "NO2": "NO₂⁻", "H1PO4": "HPO₄²⁻",
         "H2PO4": "H₂PO₄⁻", "DOC": "DOC", "DON": "DON", "DOP": "DOP", "acetate": "acetate"}
# what the mass is a mass of: CO2 and CH4 are masses of carbon in EcoSIM (the coupling still divides by 44.01 and 16.04)
BASIS = {"CO2": "g C", "CH4": "g C", "O2": "g O₂", "N2": "g N", "N2O": "g N", "H2": "g H₂", "Ar": "g Ar", "NH3": "g N",
         "NH4": "g N", "NO3": "g N", "NO2": "g N", "H1PO4": "g P", "H2PO4": "g P", "DOC": "g C", "DON": "g N", "DOP": "g P",
         "acetate": "g C"}

# grams of the EcoSIM mass basis (BASIS) in one real mole of the molecule: with the coupling weight MW this gives how many real moles
# one ATS mole stands for (MW / ELEMENT_PER_MOLECULE; 1 where the weight is that of the mass basis)
ELEMENT_PER_MOLECULE = {"CO2": 12.011, "CH4": 12.011, "O2": 31.998, "N2": 28.014, "N2O": 28.014, "H2": 2.016, "Ar": 39.948,
                        "NH3": 14.007, "NH4": 14.007, "NO3": 14.007, "NO2": 14.007, "H1PO4": 30.974, "H2PO4": 30.974,
                        "DOC": 12.011, "DON": 14.007, "DOP": 30.974, "acetate": 24.022}

MONTHS = [("Jan", 31), ("Feb", 28), ("Mar", 31), ("Apr", 30), ("May", 31), ("Jun", 30), ("Jul", 31), ("Aug", 31), ("Sep", 30),
          ("Oct", 31), ("Nov", 30), ("Dec", 31)]


def calendar_label(doy):
    """'12 Jun' for a day of a 365-day year, counted from 0 = 1 January."""
    d = int(doy) % 365
    for name, n in MONTHS:
        if d < n:
            return f"{d + 1} {name}"
        d -= n
    return "31 Dec"


# ---------------------------------------------------------------------------------------------------------------------
# the input file next to a run
# ---------------------------------------------------------------------------------------------------------------------
def find_input_xml(run_dir):
    """The ATS input of a run: a *.xml of the run folder, or `ats_match.xml` one or two levels up (pairs/<test>/)."""
    run_dir = Path(run_dir)
    cands = sorted(run_dir.glob("*.xml")) + [run_dir.parent / "ats_match.xml", run_dir.parent.parent / "ats_match.xml"]
    for c in cands:
        if c.is_file() and "subsurface_ecosim_mole_fraction_source" in c.read_text(errors="replace"):
            return c
    return None


def _param(el, name):
    for p in el.findall("Parameter"):
        if p.get("name") == name:
            return p.get("value")
    return None


def _sub(el, name):
    for p in el.findall("ParameterList"):
        if p.get("name") == name:
            return p
    return None


def _biggest(root, name):
    """The ParameterList called `name` with the most parameters: an ATS input names its PKs twice, in the PK tree (only the type) and
    under PKs (the settings)."""
    found = [p for p in root.iter("ParameterList") if p.get("name") == name]
    return max(found, key=lambda p: len(p.findall("Parameter")) + 10 * len(p.findall("ParameterList")), default=None)


def _strlist(v):
    return [x.strip() for x in re.sub(r"[{}]", "", v or "").split(",") if x.strip()]


def read_input(xml):
    """What the report needs from the ATS input: the transported components in order, the source field of each, the transport
    setup and a few settings. Anything missing comes back as None."""
    out = {"components": None, "source_keys": None, "gaseous": None, "diffusion": None, "start_doy": None, "start_year": None,
           "n_heter": None, "n_autor": None, "microbe": None, "path": str(xml) if xml else None}
    if not xml:
        return out
    try:
        root = ET.parse(xml).getroot()
    except ET.ParseError:
        return out
    pks = _biggest(root, "subsurface transport")
    if pks is not None:
        out["components"] = _strlist(_param(pks, "component names"))
        g = _param(pks, "number of gaseous components")
        out["gaseous"] = int(g) if g is not None else None
        md = _sub(pks, "molecular diffusion")
        out["diffusion"] = len(_strlist(_param(md, "aqueous names"))) if md is not None else None
        src = pks
        for part in ("source terms", "component mass source", "Source"):
            src = _sub(src, part) if src is not None else None
        if src is not None:
            names = _strlist(_param(src, "component names"))
            fld = _sub(src, "field")
            if fld is not None and names:
                keys = []
                for i in range(len(names)):
                    info = _sub(fld, f"field {i + 1} info")
                    keys.append(_param(info, "field key") if info is not None else None)
                out["source_keys"] = dict(zip(names, keys))
    eco = _biggest(root, "EcoSIM for ATS")
    if eco is not None:
        for key, name, cast in (("start_doy", "starting day of year [0-364]", int), ("start_year", "starting year", int),
                                ("n_heter", "number of heterotrophic guilds", int), ("n_autor", "number of autotrophic guilds", int)):
            v = _param(eco, name)
            out[key] = cast(v) if v is not None else None
        out["microbe"] = _param(eco, "microbe model")
    return out


def record_series(t, r):
    """The daily view of an hourly record: `t` [d] the times of the rows, `r` the rate over the step that ended at each time. Gives
    dict(edges of day k..k+1, mean, lo, hi per day, cum_t, cum (integral from the start, rate x 86400 s), exact=True)."""
    dt = np.diff(t, prepend=t[0])                                 # a row is the rate over the step that ended at its time
    cum = np.cumsum(r * dt * 86400.0)
    ndays = int(np.floor(t[-1] + 1e-9))
    edges = np.arange(ndays + 1, dtype=float)
    ce = np.interp(edges, t, cum)
    mean = np.diff(ce) / 86400.0
    day = np.minimum(np.floor(t - 1e-9).astype(int), ndays - 1)
    day[0] = 0
    lo = np.full(ndays, np.nan)
    hi = np.full(ndays, np.nan)
    for k in range(1, len(t)):
        d = day[k]
        lo[d] = r[k] if np.isnan(lo[d]) else min(lo[d], r[k])
        hi[d] = r[k] if np.isnan(hi[d]) else max(hi[d], r[k])
    return {"edges": edges, "mean": mean, "lo": lo, "hi": hi, "cum_t": t, "cum": cum, "exact": True}


def ecosim_clock(run):
    """What the run's log says about when EcoSIM ran: the times [s] of its runs (the PK prints "Hour completed at total_time: T"
    for each) summarised as dict(n, expected, gaps {gap in s: count}, off_grid (runs not within 1 ms of an hour), last), or None
    without a log or without such lines. EcoSIM is an hourly model: every gap should be 3600 s and `n` should be the number of
    hours of the run."""
    log = run.log_path()
    if log is None:
        return None
    pat = re.compile(r"Hour completed at total_time: ([0-9.eE+-]+)")
    t = []
    with open(log, errors="replace") as fh:
        for line in fh:
            if "Hour completed" in line:
                m = pat.search(line)
                if m:
                    t.append(float(m.group(1)))
    if len(t) < 2:
        return None
    t = np.array(t)
    gaps = {}
    for g, c in zip(*np.unique(np.round(np.diff(t)), return_counts=True)):
        gaps[int(g)] = int(c)
    return {"n": len(t), "expected": int(np.floor(t[-1] / 3600.0 + 1e-9)), "gaps": gaps, "last": float(t[-1]),
            "off_grid": int((np.abs(t / 3600.0 - np.round(t / 3600.0)) * 3600.0 > 1e-3).sum())}


# ---------------------------------------------------------------------------------------------------------------------
# the run
# ---------------------------------------------------------------------------------------------------------------------
class MicrobeRun:
    """One column run, with the layers ordered from the surface down. Arrays are [time, layer] unless said otherwise."""

    def __init__(self, path):
        self.run = Run(path)
        if not self.run.has_microbes:
            raise RunError(f"{self.run.dir} has no heter_biomass fields: the run was not made with the microbial model, or the "
                           "EcoSIM PK lacks 'visualize ecosim state' = {heter_biomass, autor_biomass}")
        self.dir = self.run.dir
        self.days = self.run.days
        self.nt = len(self.days)
        self._layout()
        self.xml = find_input_xml(self.dir)
        self.inp = read_input(self.xml)
        self.pair = None
        for cand in (self.dir.parent / "pair.json", self.dir / "pair.json"):
            if cand.is_file():
                try:
                    self.pair = json.loads(cand.read_text())
                except ValueError:
                    pass
                break
        self.name = (self.pair or {}).get("name") or (self.dir.parent.name if self.dir.name == "ats" else self.dir.name)
        self._biomass = None
        self._obs = False
        self.components = self._components()
        self.mw = self._weights()

    # ---- mesh -------------------------------------------------------------------------------------------------------
    def _layout(self):
        f = h5py.File(self.dir / "ats_vis_mesh.h5", "r")
        grp = f["0/Mesh"] if "0/Mesh" in f else f[next(iter(f))]["Mesh"]
        nodes = np.array(grp["Nodes"])
        conn = np.array(grp["MixedElements"]).ravel()
        n = self.run.ncell
        if len(conn) % 9 or len(conn) // 9 != n:
            raise RunError("the mesh is not a set of hexahedra: the microbe report reads a single column")
        conn = conn.reshape(-1, 9)[:, 1:]
        z = nodes[conn][:, :, 2]
        xy = np.round(nodes[conn][:, :, :2].mean(1), 6)
        if len(np.unique(xy, axis=0)) != 1:
            raise RunError(f"the mesh has {len(np.unique(xy, axis=0))} columns: this is the single-column report "
                           "(ats_microbe_report.py reads a row of columns, a hillslope, with its hillslope report)")
        cz = z.mean(1)
        self.order = np.argsort(-cz)                         # surface first
        self.dz = np.ptp(z, axis=1)[self.order]
        self.nL = n
        vol = self.run.f("cell_volume", [0])[0][self.order]
        self.vol = vol
        self.area = float(np.median(vol / self.dz))
        self.top = np.concatenate([[0.0], np.cumsum(self.dz)])          # layer edges from the surface
        self.depth = 0.5 * (self.top[:-1] + self.top[1:])
        self.total_depth = float(self.top[-1])

    def f(self, name):
        """[time, layer] of a field, surface layer first."""
        return self.run.f(name)[:, self.order]

    def has(self, name):
        return self.run.has(name)

    # ---- species ----------------------------------------------------------------------------------------------------
    def _components(self):
        """The transported components in the order of the source fields: from the input, else the EcoSIM tracer order."""
        have = set(self.run.species)
        comps = self.inp["components"]
        if comps and set(comps) <= have | {"Ar"} and len(comps) == sum(1 for k in self.run.fields
                                                                         if k.startswith("subsurface_ecosim_mole_fraction_source.")):
            return comps
        n = sum(1 for k in self.run.fields if k.startswith("subsurface_ecosim_mole_fraction_source."))
        return [c for c in DEFAULT_COMPONENTS[:n]]

    def _weights(self):
        mw = dict(MW)
        if self.xml and self.inp["components"]:
            try:
                root = ET.parse(self.xml).getroot()
                pks = _biggest(root, "subsurface transport")
                vals = [float(x) for x in _strlist(_param(pks, "component molar masses"))]
                if len(vals) == len(self.inp["components"]):
                    mw.update(dict(zip(self.inp["components"], vals)))
            except (StopIteration, ValueError, ET.ParseError):
                pass
        return mw

    def source_field(self, sp):
        keys = self.inp["source_keys"]
        if keys and keys.get(sp):
            return keys[sp]
        return f"subsurface_ecosim_mole_fraction_source.{self.components.index(sp)}"

    def source_density(self, sp):
        """EcoSIM source of a species in each layer, [mol m-3 s-1] of the cell (ATS mol)."""
        return self.f(self.source_field(sp))

    def source_area(self, sp):
        """The same per m2 of ground, [mol m-2 s-1] per layer."""
        return self.source_density(sp) * self.dz

    def inventory(self, sp):
        """Total of a species per layer, [mol m-2] (ATS mol), whatever its phase: this input has no gas phase."""
        return self.f(f"total_component_quantity.{sp}") / self.area

    def mole_fraction(self, sp):
        return self.f(f"mole_fraction.{sp}")

    def concentration(self, sp):
        """Concentration in the water in the mass unit of EcoSIM, [g m-3] = [mg L-1] (see BASIS): mole fraction x molar density x MW."""
        return self.mole_fraction(sp) * self.f("molar_density_liquid") * self.mw.get(sp, MW.get(sp, 1.0))

    # ---- hourly record ----------------------------------------------------------------------------------------------
    def obs(self):
        """`bgc_sources.dat` as (time [d], {species: domain-integrated source per m2 of ground [mol m-2 s-1]}), or None."""
        if self._obs is False:
            got = self.run.sources()
            self._obs = None if got is None else (got[0], {k: v / self.area for k, v in got[1].items()})
        return self._obs

    def source_series(self, sp):
        """The record of a species' column source: dict(t=edges of day k..k+1, mean, lo, hi (per day, mol m-2 s-1),
        cum_t, cum (mol m-2 from the start), exact=True), made from the hourly record. Without one the daily snapshots stand in
        (exact=False; their rates are instantaneous values at the start of each day and the cumulative sum a trapezoid)."""
        got = self.obs()
        if got is not None and sp in got[1]:
            return record_series(got[0], got[1][sp])
        s = self.source_area(sp).sum(1)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (s[1:] + s[:-1]) * np.diff(self.days) * 86400.0)])
        return {"edges": self.days, "mean": s[:-1], "lo": s[:-1], "hi": s[:-1], "cum_t": self.days, "cum": cum, "exact": False}

    def check_sources(self, species=("CO2", "CH4", "O2")):
        """Largest relative difference between the cell source fields x volume and the hourly record at the snapshot times: 0 if the
        source field of every species is the one `bgc_sources.dat` integrates. None without a record."""
        got = self.obs()
        if got is None:
            return None
        worst = 0.0
        for sp in species:
            if sp not in got[1]:
                continue
            snap = self.source_area(sp).sum(1)
            ref = np.interp(self.days, got[0], got[1][sp])
            scale = np.max(np.abs(ref)) or 1.0
            worst = max(worst, float(np.max(np.abs(snap[1:] - ref[1:])) / scale))
        return worst

    # ---- biomass ----------------------------------------------------------------------------------------------------
    def biomass(self):
        """Loads the biomass: H[element, guild, pool, complex, time, layer] and A[element, guild, pool, time, layer], g m-2."""
        if self._biomass is None:
            nh = sum(1 for k in self.run.fields if k.startswith("heter_biomass."))
            na = sum(1 for k in self.run.fields if k.startswith("autor_biomass."))
            self.n_heter = n_heter = nh // 45
            self.n_autor = n_autor = na // 9
            if nh != 45 * n_heter or na != 9 * n_autor or not n_heter or not n_autor:
                raise RunError(f"unexpected biomass layout: {nh} heterotroph and {na} autotroph components (expected 45 and 9 per guild)")
            H = np.empty((3, n_heter, 3, 5, self.nt, self.nL))
            for k in range(nh):
                e, b, c = k % 3, (k // 3) % (3 * n_heter), k // (9 * n_heter)
                H[e, b // 3, b % 3, c] = self.f(f"heter_biomass.{k}")
            A = np.empty((3, n_autor, 3, self.nt, self.nL))
            for k in range(na):
                e, b = k % 3, k // 3
                A[e, b // 3, b % 3] = self.f(f"autor_biomass.{k}")
            self._biomass = (H, A)
        return self._biomass

    @property
    def heter_groups(self):
        self.biomass()
        n = self.n_heter
        if n <= len(HETER_GROUPS):
            return HETER_GROUPS[:n]
        return HETER_GROUPS + [(f"heterotroph guild {j + 1}", "", False) for j in range(len(HETER_GROUPS), n)]

    @property
    def autor_groups(self):
        self.biomass()
        n = self.n_autor
        if n <= len(AUTOR_GROUPS):
            return AUTOR_GROUPS[:n]
        return AUTOR_GROUPS + [(f"autotroph guild {j + 1}", "", False) for j in range(len(AUTOR_GROUPS), n)]

    def heter_total(self, e):
        return self.biomass()[0][e].sum(axis=(0, 1, 2, 4))

    def heter_by_group(self, e):
        return self.biomass()[0][e].sum(axis=(1, 2, 4))              # [guild, time]

    def heter_by_pool(self, e):
        return self.biomass()[0][e].sum(axis=(0, 2, 4))              # [pool, time]

    def heter_by_complex(self, e):
        return self.biomass()[0][e].sum(axis=(0, 1, 4))              # [complex, time]

    def heter_layers(self, e):
        return self.biomass()[0][e].sum(axis=(0, 1, 2))              # [time, layer]

    def autor_total(self, e):
        return self.biomass()[1][e].sum(axis=(0, 1, 3))

    def autor_by_group(self, e):
        return self.biomass()[1][e].sum(axis=(1, 3))

    def autor_layers(self, e):
        return self.biomass()[1][e].sum(axis=(0, 1))

    # ---- status -----------------------------------------------------------------------------------------------------
    def status(self):
        """Text of the run's status file, else what the log says (None without either)."""
        for d in (self.dir, self.dir.parent):
            f = d / "status.txt"
            if f.is_file():
                return f.read_text().strip().splitlines()[0]
        h = self.run.health()
        if not h:
            return None
        if h["aborted"]:
            return f"aborted: {h['aborted']} (last day {h['last_day']})"
        return ("finished" if h["finished"] else "not finished") + f", last day {h['last_day']}"
