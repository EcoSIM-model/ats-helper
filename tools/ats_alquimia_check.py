#!/usr/bin/env python3
"""Static checks of an ATS-EcoSIM input that uses Alquimia (the PFLOTRAN engine), without running either code.

    python tools/ats_alquimia_check.py INPUT.xml [--ats-src DIR] [--json]

What it reads: the ATS input, the engine input file each `chemistry alquimia` PK names, and the thermodynamic
database that engine input names. What it checks is the contract between the pieces, the things that fail late
or silently (see .agents/skills/add-alquimia-geochemistry and docs/alquimia-ecosim-feasibility.md):

  * the transport species ARE the engine's primary species, in the engine's order (Transport_ATS::setChemEngine
    overwrites "component names"); EcoSIM's tracer map is positional, so the first 17 primary species must be
    its 17 slots (ATSTracerMapMod order);
  * every species, secondary species, gas and mineral of the engine input exists in the database and its
    reaction is written in the species the input declares; a primary species the database holds only as a
    secondary one must be decoupled;
  * every geochemical condition the ATS input names is a constraint of the engine input that lists every primary
    species; the minerals and exchange sites of the engine have matching state fields;
  * the EcoSIM sources reach the transport species of their slots by name, with one field per transported species
    (a shorter `field` source makes Transport_ATS read past its values and corrupts the other species);
  * microbial reactions written in the engine would count the microbes' processes twice;
  * with --ats-src: the EcoSIM PK does not ask for write access to `mole_fraction` under a fixed owner name
    (reactive-transport MPCs own it).

Findings are ERROR (the run will fail or be wrong), WARN (probably wrong, or needs a decision) and INFO.
The exit status is 1 if there is an ERROR. Nothing here replaces running the model.
"""

import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

# EcoSIM's tracer slots in ATSTracerMapMod order, and the engine species a slot normally maps to.
ECOSIM_SLOTS = ["CO2", "CH4", "O2", "N2", "N2O", "H2", "Ar", "NH3", "NH4", "NO3", "NO2", "H1PO4", "H2PO4",
                "DOC", "DON", "DOP", "acetate"]
SLOT_SPECIES = {
    "CO2": {"HCO3-", "HCO3", "CO2(aq)", "CO2"},
    "CH4": {"CH4(aq)", "CH4"},
    "O2": {"O2(aq)", "O2"},
    "N2": {"N2(aq)", "N2"},
    "N2O": {"N2O(aq)", "N2O"},
    "H2": {"H2(aq)", "H2"},
    "Ar": {"Ar(aq)", "Ar"},
    "NH3": {"NH3(aq)", "NH3"},
    "NH4": {"NH4+", "NH4"},
    "NO3": {"NO3-", "NO3"},
    "NO2": {"NO2-", "NO2"},
    "H1PO4": {"HPO4--", "HPO4", "H1PO4"},
    "H2PO4": {"H2PO4-", "H2PO4"},
    "DOC": {"DOM1", "DOM", "DOC", "DOC1"},
    "DON": {"DON", "DON1"},
    "DOP": {"DOP", "DOP1"},
    "acetate": {"Acetate-", "acetate", "CH3COO-", "Acetate"},
}
# 0, 25 and 60 C: the temperature points a seasonally varying soil needs from the database
COLD_POINTS = (0, 1, 2)
FLAG_UNAVAILABLE = 500.0


class Report:
    def __init__(self):
        self.items = []

    def add(self, level, code, msg):
        self.items.append({"level": level, "code": code, "message": msg})

    def error(self, code, msg):
        self.add("ERROR", code, msg)

    def warn(self, code, msg):
        self.add("WARN", code, msg)

    def info(self, code, msg):
        self.add("INFO", code, msg)

    @property
    def errors(self):
        return [i for i in self.items if i["level"] == "ERROR"]


# --------------------------------------------------------------------------------------------------------------
# PFLOTRAN engine input
# --------------------------------------------------------------------------------------------------------------
LIST_BLOCKS = {"PRIMARY_SPECIES", "SECONDARY_SPECIES", "PASSIVE_GAS_SPECIES", "ACTIVE_GAS_SPECIES", "GAS_SPECIES", "MINERALS",
               "DECOUPLED_EQUILIBRIUM_REACTIONS", "IMMOBILE_SPECIES", "COLLOIDS"}
OPENERS = {"CHEMISTRY_SKIP", "MINERAL_KINETICS", "SORPTION", "ION_EXCHANGE_RXN", "CATIONS", "PREFACTOR", "OUTPUT",
           "MICROBIAL_REACTION", "GENERAL_REACTION", "MONOD", "INHIBITION", "ISOTHERM_REACTIONS",
           "SURFACE_COMPLEXATION_RXN", "RADIOACTIVE_DECAY_REACTION", "TRANSPORT_CONDITION", "SITE", "COMPLEXES"}


def _clean(line):
    s = line.split("!", 1)[0].strip()
    return "" if s.startswith("#") else s


def parse_pflotran_input(path):
    """The chemistry block and the constraints of a PFLOTRAN input (the subset Alquimia inputs use)."""
    out = {"primary": [], "secondary": [], "gases": [], "minerals": [], "decoupled": [], "database": None,
           "kinetic_minerals": [], "microbial": [], "general": [], "cec": None, "exchange_cations": [],
           "constraints": {}, "sorption": False}
    lines = [_clean(l) for l in Path(path).read_text().splitlines()]
    in_chem = False
    stack = []
    cur_list = None
    cur_constraint = None
    cur_cblock = None
    i = 0
    while i < len(lines):
        ln = lines[i]
        i += 1
        if not ln:
            continue
        tok = ln.split()
        key = tok[0].upper()
        # constraints
        if cur_constraint is not None:
            if key == "END":
                cur_constraint = None
            elif key in ("CONCENTRATIONS", "MINERALS"):
                cur_cblock = key
            elif ln == "/":
                cur_cblock = None
            elif cur_cblock == "CONCENTRATIONS" and len(tok) >= 3:
                cur_constraint["species"][tok[0]] = (tok[1], tok[2].upper(), tok[3] if len(tok) > 3 else None)
            elif cur_cblock == "MINERALS" and len(tok) >= 3:
                cur_constraint["minerals"][tok[0]] = (float(tok[1].lower().replace("d", "e")), float(tok[2].lower().replace("d", "e")))
            continue
        if key == "CONSTRAINT" and len(tok) >= 2:
            cur_constraint = {"species": {}, "minerals": {}}
            out["constraints"][tok[1]] = cur_constraint
            continue
        if key == "CHEMISTRY":
            in_chem = True
            continue
        if not in_chem:
            continue
        if key == "END" and not stack:
            in_chem = False
            continue
        if cur_list is not None:
            if ln == "/":
                cur_list = None
            else:
                out[cur_list].append(tok[0])
            continue
        if ln == "/":
            if stack:
                stack.pop()
            continue
        names = {"PRIMARY_SPECIES": "primary", "SECONDARY_SPECIES": "secondary", "PASSIVE_GAS_SPECIES": "gases",
                 "ACTIVE_GAS_SPECIES": "gases", "GAS_SPECIES": "gases", "MINERALS": "minerals",
                 "DECOUPLED_EQUILIBRIUM_REACTIONS": "decoupled"}
        if key in names and not stack:
            cur_list = names[key]
            continue
        if key == "DATABASE" and len(tok) >= 2:
            out["database"] = tok[1]
            continue
        # nested blocks
        if key == "MINERAL_KINETICS":
            stack.append("MINERAL_KINETICS")
            continue
        if stack and stack[-1] == "MINERAL_KINETICS" and len(tok) == 1:
            out["kinetic_minerals"].append(tok[0])
            stack.append("MINERAL")
            continue
        if key == "SORPTION":
            out["sorption"] = True
            stack.append(key)
            continue
        if key == "PREFACTOR_SPECIES":
            stack.append(key)
            continue
        if key in ("MICROBIAL_REACTION", "GENERAL_REACTION"):
            rec = {"reaction": ""}
            (out["microbial"] if key == "MICROBIAL_REACTION" else out["general"]).append(rec)
            stack.append(key)
            continue
        if key == "REACTION" and stack and stack[-1] in ("MICROBIAL_REACTION", "GENERAL_REACTION"):
            (out["microbial"] if stack[-1] == "MICROBIAL_REACTION" else out["general"])[-1]["reaction"] = " ".join(tok[1:])
            continue
        if key == "CEC" and len(tok) >= 2:
            out["cec"] = tok[1]
            continue
        if key == "REFERENCE":
            continue
        if stack and stack[-1] == "CATIONS":
            out["exchange_cations"].append(tok[0])
            continue
        if key in OPENERS or key in ("ION_EXCHANGE_RXN", "CATIONS", "PREFACTOR", "OUTPUT", "MONOD", "INHIBITION"):
            stack.append(key)
    return out


# --------------------------------------------------------------------------------------------------------------
# PFLOTRAN thermodynamic database
# --------------------------------------------------------------------------------------------------------------
_TOK = re.compile(r"'[^']*'|\S+")


def parse_database(path):
    """{'primary': {name}, 'secondary': {name: entry}, 'gas': {...}, 'mineral': {...}}; an entry is
    {'reactants': [names], 'logk': [8 floats]}.  The sections end at the 'null' lines."""
    lines = [l for l in Path(path).read_text().splitlines()[1:] if l.strip()]
    sections = [[]]
    for l in lines:
        if l.startswith("'null'"):
            sections.append([])
        else:
            sections[-1].append(l)
    db = {"primary": {}, "secondary": {}, "gas": {}, "mineral": {}}
    for sec_i, kind in enumerate(["primary", "secondary", "gas", "mineral"]):
        for l in sections[sec_i] if sec_i < len(sections) else []:
            t = _TOK.findall(l)
            name = t[0].strip("'")
            if kind == "primary":
                try:
                    db["primary"][name] = {"charge": float(t[2])}
                except (IndexError, ValueError):
                    db["primary"][name] = {}
                continue
            first = 2 if kind == "secondary" else 3
            n = int(float(t[first - 1]))
            reactants = [t[first + 2 * k + 1].strip("'") for k in range(n)]
            logk = []
            for v in t[first + 2 * n:first + 2 * n + 8]:
                try:
                    logk.append(float(v))
                except ValueError:
                    break
            entry = {"reactants": reactants, "logk": logk}
            if kind == "secondary":
                try:
                    entry["charge"] = float(t[-2])        # '... a0 charge molecular-weight'
                except (IndexError, ValueError):
                    pass
            db[kind].setdefault(name, []).append(entry)
    return db


# --------------------------------------------------------------------------------------------------------------
# ATS input
# --------------------------------------------------------------------------------------------------------------
def _array(value):
    v = value.strip()
    if v.startswith("{") and v.endswith("}"):
        v = v[1:-1]
    return [x.strip() for x in v.split(",") if x.strip()]


class Plist:
    def __init__(self, node):
        self.node = node
        self.name = node.get("name")

    def get(self, name, default=None):
        for c in self.node:
            if c.tag == "Parameter" and c.get("name") == name:
                return c.get("value")
        return default

    def array(self, name):
        v = self.get(name)
        return _array(v) if v is not None else None

    def sub(self, name):
        for c in self.node:
            if c.tag == "ParameterList" and c.get("name") == name:
                return Plist(c)
        return None

    def children(self):
        return [Plist(c) for c in self.node if c.tag == "ParameterList"]

    def find(self, *path):
        cur = self
        for p in path:
            cur = cur.sub(p) if cur is not None else None
        return cur


def load_ats(path):
    root = ET.parse(path).getroot()
    return Plist(root)


def _engine_file(pk, xml_dir, run_dir):
    f = pk.get("engine input file")
    if f is None:
        return None, None
    for base in (run_dir, xml_dir):
        p = (Path(base) / f)
        if p.is_file():
            return p.resolve(), f
    return None, f


def _species_charge(db, name):
    if name in db["primary"] and "charge" in db["primary"][name]:
        return db["primary"][name]["charge"]
    for e in db["secondary"].get(name, []):
        if "charge" in e:
            return e["charge"]
    return None


def charge_from_name(name):
    """The charge the EcoSIM PK derives from a species name (`ChargeFromName`, EcoSIM_ATS_interface.cc): the run of
    '+' or '-' that ends the name. NH4+ +1, Ca++ +2, HPO4-- -2, Fe(OH)2+ +1; NH3(aq), DOM1 neutral."""
    if not name or name[-1] not in "+-":
        return 0.0
    n = len(name) - len(name.rstrip(name[-1]))
    return float(n) if name[-1] == "+" else -float(n)


def _check_ph_and_alkalinity(rep, eco, chem, engines, ref, nsp):
    """EcoSIM PK parameters `default pH [-]` and `proton component`. The component names are the engine's primary
    species (taken from the transport state at run time) and the charges are derived from those names. The proton
    source is  - sum(charge x source)  over EcoSIM's sources (every EcoSIM process is neutral as a whole)."""
    dph = eco.get("default pH [-]")
    if dph is not None and not (0.0 < float(dph) <= 14.0):
        rep.error("PH-001", f"EcoSIM PK: `default pH [-]` is {dph}; it must be in (0, 14]")

    domain = eco.get("domain name", "domain")
    sub_pk = [pk for pk in chem if pk.get("domain name", "domain") == domain]
    if sub_pk and "pH" not in (sub_pk[0].array("auxiliary data") or []):
        rep.warn("PH-002", f"the chemistry PK of domain {domain!r} has no `pH` in `auxiliary data`: EcoSIM keeps the default pH "
                           f"({dph or 7.0}) everywhere")

    for removed in ("component names", "component charges [-]"):
        if eco.get(removed) is not None or eco.sub(removed) is not None:
            rep.error("PH-012", f"EcoSIM PK: `{removed}` is no longer a parameter (the names come from the transport state, the charges "
                                "from the names): the PK stops at start-up; remove it")

    proton = eco.get("proton component")
    if proton is None:
        rep.warn("PH-030", "EcoSIM PK has no `proton component`: the acid-base effect of EcoSIM's sources (mineralization, nitrification, "
                           "uptake, respiration CO2 entering as HCO3-) does not reach the engine; with HCO3- as the carbon species a "
                           "respiration CO2 source then adds alkalinity instead of staying neutral")
        return
    if proton not in ref:
        rep.error("PH-011", f"EcoSIM PK: proton component {proton!r} is not a primary species of the engine {ref}")

    # the charges the PK will use, against the database of the engine that has them
    derived = {sp: charge_from_name(sp) for sp in ref if sp != proton}
    for n, (_dom, path, eng, _pk) in engines.items():
        dbname = eng["database"]
        dbpath = (path.parent / dbname).resolve() if dbname else None
        if dbpath is None or not dbpath.is_file():
            continue
        db = parse_database(dbpath)
        for k, sp in enumerate(ref):
            if sp == proton:
                continue
            zdb = _species_charge(db, sp)
            if zdb is not None and abs(zdb - derived[sp]) > 1e-9:
                role = f"EcoSIM slot {ECOSIM_SLOTS[k]!r}" if k < len(ECOSIM_SLOTS) else "species"
                rep.error("PH-020", f"{role} {sp!r}: the charge derived from its name is {derived[sp]:+g}, the database says {zdb:+g}: "
                                    "the proton source would be wrong; rename the species or fix the database entry")
        break
    charged = {s: z for s, z in derived.items() if z}
    rep.info("PH-040", f"proton source: total {proton} receives - sum(z x source), z from the names, over {len(charged)} charged species "
                       f"({', '.join(f'{s} {z:+g}' for s, z in charged.items())}); only the first {len(ECOSIM_SLOTS)} "
                       "have EcoSIM sources")


def check(xml_path, ats_src=None, run_dir=None):
    rep = Report()
    xml_path = Path(xml_path).resolve()
    xml_dir = xml_path.parent
    run_dir = Path(run_dir).resolve() if run_dir else xml_dir
    main = load_ats(xml_path)
    pks = main.sub("PKs")
    if pks is None:
        rep.error("XML-000", "no PKs list")
        return rep
    by_type = {}
    for p in pks.children():
        by_type.setdefault(p.get("PK type"), []).append(p)

    chem = by_type.get("chemistry alquimia", [])
    transport = by_type.get("transport ATS", [])
    eco = (by_type.get("EcoSIM for ATS") or [None])[0]
    if not chem:
        rep.info("XML-001", "no `chemistry alquimia` PK: nothing to check (a transport-only or control input)")
        return rep

    rt_types = {"reactive transport", "surface subsurface reactive transport"}
    rt = [p for t in rt_types for p in by_type.get(t, [])]
    if not rt:
        rep.error("XML-002", "chemistry PKs without a `reactive transport` / `surface subsurface reactive transport` MPC")

    # ---- engine inputs --------------------------------------------------------------------------------------
    engines = {}
    for pk in chem:
        domain = pk.get("domain name", "domain")
        eng = pk.get("engine")
        if eng and eng.lower() not in ("pflotran",):
            rep.warn("ENG-000", f"{pk.name}: engine {eng!r}; only PFLOTRAN inputs are read by this checker")
            continue
        path, given = _engine_file(pk, xml_dir, run_dir)
        if path is None:
            rep.error("ENG-001", f"{pk.name}: engine input file {given!r} not found (looked relative to {run_dir} and {xml_dir})")
            continue
        engines[pk.name] = (domain, path, parse_pflotran_input(path), pk)

    if not engines:
        return rep

    prim_lists = {n: e[2]["primary"] for n, e in engines.items()}
    ref_name, ref = next(iter(prim_lists.items()))
    for n, pl in prim_lists.items():
        if len(set(pl)) != len(pl):
            rep.error("ENG-002", f"{n}: duplicate primary species")
        if pl != ref:
            rep.error("ENG-003", f"primary species of {n} differ from those of {ref_name}: the surface and subsurface transport share one component list")
    nsp = len(ref)

    # ---- EcoSIM slots -------------------------------------------------------------------------------------
    microbe = eco is not None and (eco.get("microbe model", "false").lower() == "true")
    if microbe:
        if nsp < len(ECOSIM_SLOTS):
            rep.error("ENG-010", f"the engine has {nsp} primary species; EcoSIM's tracer map needs {len(ECOSIM_SLOTS)} slots first")
        for k, slot in enumerate(ECOSIM_SLOTS[:nsp]):
            if ref[k] not in SLOT_SPECIES[slot]:
                rep.warn("ENG-011", f"primary species {k} is {ref[k]!r}; EcoSIM slot {k} is {slot!r} (usually {sorted(SLOT_SPECIES[slot])[0]!r}): "
                                    "confirm that the mapping is intended, EcoSIM only uses the position")
        rep.info("ENG-012", "EcoSIM slots -> engine species: " + ", ".join(f"{s}={ref[k]}" for k, s in enumerate(ECOSIM_SLOTS[:nsp])))
        nmf = eco.get("number of mole fraction components")
        if nmf is None:
            rep.error("XML-010", "EcoSIM PK: `number of mole fraction components` is missing")
        elif int(nmf) != nsp:
            rep.error("XML-011", f"EcoSIM PK: `number of mole fraction components` is {nmf}, the engine has {nsp} primary species: the source of a "
                                 "`field` source term needs one component per transported species (EcoSIM fills the first 17, the rest stay 0)")

    # ---- database closure -----------------------------------------------------------------------------------
    cold_pk = [pk for pk in chem if pk.get("temperature key") is not None]
    for n, (domain, path, eng, pk) in engines.items():
        dbname = eng["database"]
        dbpath = (path.parent / dbname).resolve() if dbname else None
        if dbpath is None or not dbpath.is_file():
            rep.warn("DB-001", f"{n}: database {dbname!r} not found next to {path.name}; the species were not checked against it")
            continue
        db = parse_database(dbpath)
        prim = set(eng["primary"])
        dec = set(eng["decoupled"])
        for d in dec - prim:
            rep.error("ENG-020", f"{n}: DECOUPLED_EQUILIBRIUM_REACTIONS lists {d!r}, which is not a primary species")
        for sp in eng["primary"]:
            if sp in db["primary"]:
                continue
            if sp in db["secondary"]:
                if sp not in dec:
                    rep.error("DB-002", f"{n}: primary species {sp!r} is a secondary species of the database; add it to DECOUPLED_EQUILIBRIUM_REACTIONS")
            else:
                rep.error("DB-003", f"{n}: primary species {sp!r} is not in the database")
        known = prim | {"H2O"}
        for sp in eng["secondary"]:
            ent = db["secondary"].get(sp)
            if not ent:
                rep.error("DB-004", f"{n}: secondary species {sp!r} is not in the database")
                continue
            if not any(set(e["reactants"]) <= known for e in ent):
                miss = sorted(set(ent[0]["reactants"]) - known)
                rep.error("DB-005", f"{n}: secondary species {sp!r} is written in {miss} which are not primary species of the input")
        for g in eng["gases"]:
            if g not in db["gas"]:
                rep.error("DB-006", f"{n}: gas {g!r} is not in the database")
        for m in eng["minerals"]:
            ent = db["mineral"].get(m)
            if not ent:
                rep.error("DB-007", f"{n}: mineral {m!r} is not in the database")
            elif not any(set(e["reactants"]) <= known for e in ent):
                miss = sorted(set(ent[0]["reactants"]) - known)
                rep.error("DB-008", f"{n}: mineral {m!r} is written in {miss} which are not primary species of the input")
        for m in eng["kinetic_minerals"]:
            if m not in eng["minerals"]:
                rep.error("ENG-021", f"{n}: MINERAL_KINETICS for {m!r}, which is not in MINERALS")
        if pk in cold_pk:
            for kind, names in (("secondary", eng["secondary"]), ("mineral", eng["minerals"]), ("gas", eng["gases"])):
                for nm in names:
                    for e in db[kind].get(nm, [])[:1]:
                        if any(len(e["logk"]) > j and e["logk"][j] >= FLAG_UNAVAILABLE for j in COLD_POINTS):
                            rep.warn("DB-010", f"{n}: `temperature key` is set but {kind} {nm!r} has no data at 0-60 C in the database (500 = unavailable)")

    # ---- constraints ---------------------------------------------------------------------------------------
    for n, (domain, path, eng, pk) in engines.items():
        for cname, c in eng["constraints"].items():
            miss = [s for s in eng["primary"] if s not in c["species"]]
            extra = [s for s in c["species"] if s not in eng["primary"]]
            if miss:
                rep.error("ENG-030", f"{n}: constraint {cname!r} does not give {miss}")
            if extra:
                rep.error("ENG-031", f"{n}: constraint {cname!r} gives {extra}, which are not primary species")
            for s, (_, kind, mineral) in c["species"].items():
                if kind == "M" and mineral and mineral not in eng["minerals"]:
                    rep.error("ENG-032", f"{n}: constraint {cname!r} fixes {s} by equilibrium with {mineral!r}, which is not in MINERALS")
            if c["minerals"] and eng["minerals"]:
                lacking = [m for m in eng["minerals"] if m not in c["minerals"]]
                if lacking:
                    rep.warn("ENG-033", f"{n}: constraint {cname!r} does not give the volume fraction of {lacking}")

    # ---- microbes counted twice -----------------------------------------------------------------------------
    if microbe:
        owned = set(ref[:len(ECOSIM_SLOTS)])
        for n, (domain, path, eng, pk) in engines.items():
            for kind in ("microbial", "general"):
                for rec in eng[kind]:
                    sp = {t for t in re.split(r"[\s+]|->|<->|\d+\.?\d*[eEdD]?[+-]?\d*", rec["reaction"]) if t}
                    both = sorted(s for s in sp if s in owned)
                    if kind == "microbial" or both:
                        rep.warn("MIC-001", f"{n}: {kind.upper()}_REACTION {rec['reaction']!r} acts on species EcoSIM's microbes also change ({', '.join(both) or 'none'}): "
                                            "the process would be counted twice; keep microbial processes in EcoSIM")

    # ---- ATS side: transport lists, sources, conditions ------------------------------------------------------
    # ---- pH and alkalinity: the engine's pH to EcoSIM, EcoSIM's charged sources to the engine's total H+ ----------
    if microbe:
        _check_ph_and_alkalinity(rep, eco, chem, engines, ref, nsp)

    conds_by_domain = {}
    for n, (domain, path, eng, pk) in engines.items():
        conds_by_domain.setdefault(domain, set()).update(eng["constraints"])
    regions = main.sub("regions")
    region_names = {r.name for r in regions.children()} if regions else set()

    for t in transport:
        names = t.array("component names")
        nagg = t.get("number of aqueous components")
        if nagg is not None and int(nagg) != nsp:
            rep.error("XML-020", f"{t.name}: `number of aqueous components` is {nagg}, the engine has {nsp} primary species")
        if names is not None and names != ref:
            rep.warn("XML-021", f"{t.name}: `component names` differ from the engine's primary species; the engine's list replaces them. "
                                "Sources and conditions must use the engine's names")
        ic = t.sub("initial conditions")
        if ic is not None and ic.sub("function") is not None and rt:
            rep.warn("XML-022", f"{t.name}: `initial conditions` with a function is ignored under reactive transport; chemistry sets the initial concentrations")
        sources = t.find("source terms", "component mass source")
        if sources is not None:
            for src in sources.children():
                snames = src.array("component names") or []
                field = src.sub("field")
                keys = []
                if field is not None:
                    for k in range(1, int(field.get("number of fields", "0")) + 1):
                        fi = field.sub(f"field {k} info")
                        keys.append(fi.get("field key") if fi else None)
                eco_keys = [k for k in keys if k and "ecosim_mole_fraction_source" in k]
                if eco_keys:
                    want = [f"subsurface_ecosim_mole_fraction_source.{k}" for k in range(len(snames))]
                    if keys != want:
                        rep.error("XML-030", f"{t.name}/{src.name}: the field keys of the EcoSIM source are {keys}; the k-th component name needs ...source.{{k}}")
                    if snames != ref[:len(snames)]:
                        rep.error("XML-031", f"{t.name}/{src.name}: component names {snames} are not the engine species of EcoSIM's slots {ref[:len(snames)]}")
                    if len(snames) != nsp:
                        rep.error("XML-032", f"{t.name}/{src.name}: {len(snames)} source fields for {nsp} transported species; Transport_ATS registers every "
                                             "species for a `field` source and reads one value per species, so a shorter list reads past the end (the extra species get garbage)")
        geo = t.find("source terms", "geochemical")
        bcs = t.find("boundary conditions", "geochemical")
        domain = t.get("domain name", "domain")
        for grp in (geo, bcs):
            if grp is None:
                continue
            for spec in grp.children():
                for c in spec.array("geochemical conditions") or []:
                    if c not in conds_by_domain.get(domain, set()):
                        rep.error("XML-040", f"{t.name}/{spec.name}: geochemical condition {c!r} is not a constraint of the {domain!r} engine input")
                for r in spec.array("regions") or []:
                    if r not in region_names:
                        rep.error("XML-041", f"{t.name}/{spec.name}: region {r!r} is not defined")
                sol = spec.array("solutes") or []
                for s in sol:
                    if s not in ref:
                        rep.error("XML-042", f"{t.name}/{spec.name}: solute {s!r} is not a primary species of the engine")

    for pk in chem:
        if pk.name not in engines:
            continue
        domain, path, eng, _ = engines[pk.name]
        ic = pk.find("initial conditions", "geochemical conditions")
        if ic is None:
            rep.warn("XML-050", f"{pk.name}: no geochemical conditions as initial conditions")
        else:
            for cond in ic.children():
                if cond.name not in eng["constraints"]:
                    rep.error("XML-051", f"{pk.name}: initial condition {cond.name!r} is not a constraint of {path.name}")
                for r in cond.array("regions") or []:
                    if r not in region_names:
                        rep.error("XML-052", f"{pk.name}: region {r!r} of condition {cond.name!r} is not defined")
        if pk.get("temperature key") is None:
            rep.info("XML-053", f"{pk.name}: no `temperature key`: the engine runs at the temperature of its own input (25 C by default)")

    # ---- state fields of minerals and exchange sites ---------------------------------------------------------
    state_ic = main.find("state", "initial conditions")
    evals = main.find("state", "evaluators")
    eval_names = {e.name for e in evals.children()} if evals else set()
    for n, (domain, path, eng, pk) in engines.items():
        prefix = "" if domain == "domain" else f"{domain}-"
        nmin = len(eng["minerals"])
        for field in ("mineral_volume_fractions", "mineral_specific_surface_area", "mineral_rate_constant"):
            if not nmin:
                continue
            node = state_ic.sub(prefix + field) if state_ic else None
            if node is None:
                rep.error("ST-001", f"{n}: state has no initial condition for {prefix + field} ({nmin} minerals)")
                continue
            for fn in (node.sub("function").children() if node.sub("function") else []):
                inner = fn.sub("function")
                dofs = inner.get("number of dofs") if inner else None
                if dofs is not None and int(dofs) != nmin:
                    rep.error("ST-002", f"{n}: {prefix + field}/{fn.name} has {dofs} dofs, the engine has {nmin} minerals ({', '.join(eng['minerals'])})")
        if eng["sorption"] and eng["cec"] is not None:
            if (state_ic.sub(prefix + "cation_exchange_capacity") if state_ic else None) is None:
                rep.error("ST-003", f"{n}: the engine has an exchange site but the state has no {prefix}cation_exchange_capacity")
        if domain == "surface":
            for need in ("surface-mass_density_liquid", "surface-porosity"):
                if need not in eval_names:
                    rep.warn("ST-010", f"{n}: no evaluator {need} (read by the surface chemistry PK)")

    # ---- PK order and subcycling ---------------------------------------------------------------------------
    for p in pks.children():
        if p.get("PK type") == "subcycling MPC":
            order = p.array("PKs order") or []
            sub = [int(x) for x in (p.array("subcycle") or [])]
            for name, flag in zip(order, sub):
                if flag and name in {r.name for r in rt}:
                    need = ["saturation_liquid", "porosity", "mass_density_liquid"]
                    tag = re.sub(r"[^A-Za-z0-9]+", "_", name) + "_current"
                    missing = [k for k in need if f"{k}@{tag}" not in eval_names]
                    if missing:
                        rep.error("PK-001", f"{p.name}: {name!r} is subcycled; the chemistry PK reads {missing} at the tag {tag!r}: "
                                            f"add alias evaluators (name@{tag}), or use `subcycle` 0 as the regression tests of reactive transport do")
    top = [p for p in pks.children() if p.get("PK type") == "weak MPC"]
    for p in top:
        order = p.array("PKs order") or []
        if eco is not None and eco.name in order:
            i = order.index(eco.name)
            if any(o.lower().find("transport") >= 0 for o in order[i + 1:]):
                rep.warn("PK-002", f"{p.name}: transport is advanced after EcoSIM; EcoSIM then reads the concentrations of the previous step")

    # ---- the PK source ---------------------------------------------------------------------------------------
    if ats_src and microbe:
        src = Path(ats_src) / "src" / "pks" / "ecosim" / "EcoSIM_ATS_interface.cc"
        if not src.is_file():
            rep.warn("SRC-001", f"{src} not found; the EcoSIM PK source was not checked")
        else:
            for no, line in enumerate(src.read_text().splitlines(), 1):
                m = re.search(r"GetPtrW<CompositeVector>\(\s*mole_fraction_key_\s*,[^,]+,\s*\"([^\"]+)\"", line)
                if m and rt:
                    rep.error("SRC-002", f"{src.name}:{no} asks for write access to mole_fraction as {m.group(1)!r}; a reactive-transport MPC owns it, "
                                         "so State throws at the first EcoSIM copy-back. The field is only read there: use a const Get")
    return rep


def main_cli(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("xml", help="the ATS-EcoSIM input")
    ap.add_argument("--run-dir", help="directory ATS is run from (default: the folder of the input)")
    ap.add_argument("--ats-src", help="an ATS checkout (e.g. repos/amanzi/src/physics/ats): also check the EcoSIM PK source")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--quiet", action="store_true", help="only warnings and errors")
    args = ap.parse_args(argv)
    ats_src = args.ats_src
    if ats_src is None:
        guess = Path(__file__).resolve().parents[1] / "repos" / "amanzi" / "src" / "physics" / "ats"
        if guess.is_dir():
            ats_src = str(guess)
    rep = check(args.xml, ats_src=ats_src, run_dir=args.run_dir)
    if args.json:
        print(json.dumps(rep.items, indent=1))
    else:
        for i in rep.items:
            if args.quiet and i["level"] == "INFO":
                continue
            print(f"{i['level']:5s} {i['code']}: {i['message']}")
        n_e = len(rep.errors)
        n_w = len([i for i in rep.items if i["level"] == "WARN"])
        print(f"-- {n_e} error(s), {n_w} warning(s)")
    return 1 if rep.errors else 0


if __name__ == "__main__":
    sys.exit(main_cli())
