"""Read what the matched standalone case needs out of an ATS-EcoSIM input.

Standard library only, so it also runs where the model executables are (the Docker container).
"""

import re
from pathlib import Path

import numpy as np

from . import litter, xmledit
from .case import CaseError

WORKSPACE = Path(__file__).resolve().parents[2]          # the ats-helper checkout


def default_report_dir(case):
    """where the comparison reports go unless an output folder is given: docs/reports/<case folder name> of the checkout"""
    return WORKSPACE / "docs" / "reports" / Path(case.root).name


def default_ecosim_src():
    """the EcoSIM source tree to take the PFT file and templates from: the development checkout if there is one"""
    for sub in ("dev/ecosim", "ecosim"):
        path = WORKSPACE / "repos" / sub
        if (path / "input_data").is_dir():
            return path
    return WORKSPACE / "repos" / "ecosim"


def default_ats_src():
    """the ATS source tree (for its meshing tools)"""
    for sub in ("dev/ats", "amanzi/src/physics/ats"):
        path = WORKSPACE / "repos" / sub
        if (path / "tools" / "meshing").is_dir():
            return path
    return WORKSPACE / "repos" / "amanzi" / "src" / "physics" / "ats"


def end_time_days(text):
    """the cycle driver's end time [d] of an input (its text)"""
    value = re.search(r'name="end time" type="double" value="([0-9.eE+-]+)"', text)
    units = re.search(r'name="end time units" type="string" value="(\w+)"', text)
    if not value:
        raise CaseError("no cycle driver end time in the input")
    return float(value.group(1)) * {"d": 1.0, "s": 1 / 86400.0, "yr": 365.0}[units.group(1) if units else "s"]


def evaluator_pfts(ev, name, xml_dir, n):
    """the n components (one per PFT) of a surface evaluator: [(kind, value)], kind "const" (value) or "table"
    (value: the 12 monthly values of the table's `monthly climatology` attribute, and the table's mean in 'mean')"""
    node = xmledit.plist(ev, name)
    holder = next((l for l in node.iter("ParameterList")
                   if any(c.tag == "Parameter" and c.get("name") == "number of dofs" for c in l)), None)
    if holder is None or int(xmledit.param(holder, "number of dofs").get("value")) != n:
        raise CaseError(f"`{name}` must be a function of {n} components (`number of dofs` = {n}) for {n} PFTs")
    out = []
    for k in range(1, n + 1):
        d = next((c for c in holder if c.tag == "ParameterList" and c.get("name") == f"dof {k} function"), None)
        if d is None:
            raise CaseError(f"`{name}` has no `dof {k} function`")
        tab = next((l for l in d.iter("ParameterList") if l.get("name") == "function-tabular"), None)
        if tab is not None:
            out.append(("table",) + litter.read_monthly_table(tab, xml_dir))
            continue
        const = [p for p in d.iter("Parameter") if p.get("name") == "value"]
        if len(const) != 1:
            raise CaseError(f"`{name}` dof {k}: only a constant or a table of the monthly climatology can be matched")
        out.append(("const", float(const[0].get("value"))))
    return out


def ats_parameters(root, xml_dir):
    """soil, run, canopy and file parameters of an ATS-EcoSIM input (an ElementTree root).

    xml_dir is the folder file names in the input are relative to. Raises CaseError, naming what is
    missing, for an input that is not a single column of the kind the matched pair can reproduce."""
    P, plist, param = xmledit, xmledit.plist, xmledit.param

    def need(what, fn):
        try:
            return fn()
        except (KeyError, ValueError, AttributeError, IndexError, TypeError) as err:
            raise CaseError(f"cannot read {what} from the input ({err}); the matched pair supports a single "
                            "generated column with a constant-property soil") from None

    def maybe(fn):
        try:
            return fn()
        except (KeyError, ValueError, AttributeError, IndexError, TypeError):
            return None

    def number(fn):
        found = maybe(fn)
        return None if found is None else float(found.get("value"))

    pks = need("the PKs", lambda: plist(root, "PKs"))
    ev = need("the evaluators", lambda: plist(root, "state", "evaluators"))
    wrm = need("the van Genuchten parameters", lambda: plist(root, "state", "model parameters", "WRM parameters", "mineral"))
    flow_ic = need("the flow initial conditions", lambda: plist(pks, "subsurface flow", "initial conditions"))
    eco = need("the EcoSIM PK", lambda: plist(pks, "EcoSIM for ATS"))
    gravity = need("gravity", lambda: P.array_values(param(plist(root, "state", "initial conditions", "gravity"), "value")))
    gen = need("a generated mesh", lambda: plist(root, "mesh", "domain", "generate mesh parameters"))
    lo = P.array_values(param(gen, "domain low coordinate"))
    hi = P.array_values(param(gen, "domain high coordinate"))
    ncells = P.array_values(param(gen, "number of cells"))
    if len(ncells) != 3 or ncells[0] != 1 or ncells[1] != 1:
        raise CaseError(f"the mesh has {ncells} cells; the matched pair supports a single column (1 x 1 x N)")
    driver = need("the cycle driver", lambda: plist(root, "cycle driver"))
    if param(driver, "end time units").get("value") != "d":
        raise CaseError("the cycle driver's end time units must be d")

    def text(fn):
        found = maybe(fn)
        return None if found is None else found.get("value")

    prescribed = text(lambda: param(eco, "prescribe phenology"))
    forcing = text(lambda: param(plist(eco, "starting year"), "file"))
    engine = text(lambda: param(eco, "engine input file"))
    out = dict(
        depth=hi[2] - lo[2],
        ndays=float(param(driver, "end time").get("value")),
        porosity=need("base_porosity", lambda: float(P.constant_value(plist(ev, "base_porosity")).get("value"))),
        permeability=need("permeability", lambda: float(P.constant_value(plist(ev, "permeability")).get("value"))),
        rock_density=need("density_rock", lambda: float(P.constant_value(plist(ev, "density_rock")).get("value"))),
        vg_alpha=float(param(wrm, "van Genuchten alpha [Pa^-1]").get("value")),
        vg_n=float(param(wrm, "van Genuchten n [-]").get("value")),
        sr=float(param(wrm, "residual saturation [-]").get("value")),
        head=float(param(flow_ic, "hydrostatic head [m]").get("value")),
        rho=float(param(flow_ic, "hydrostatic water density [kg m^-3]").get("value")),
        g=-gravity[2],
        T0=need("the subsurface energy initial temperature",
                lambda: float(param(plist(pks, "subsurface energy", "initial conditions"), "value").get("value"))),
        bottom_T=number(lambda: param(plist(pks, "subsurface energy", "boundary conditions", "temperature", "bottom",
                                            "boundary temperature", "function-constant"), "value")),
        pk_wind_height=number(lambda: param(eco, "wind speed reference height [m]")),
        psi_fc=need("field capacity", lambda: float(param(eco, "field capacity [Mpa]").get("value"))),
        psi_wp=need("wilting point", lambda: float(param(eco, "wilting point [Mpa]").get("value"))),
        prescribed=prescribed is not None and prescribed.lower() == "true",
        lai=maybe(lambda: float(P.constant_value(plist(ev, "surface-LAI")).get("value"))),
        sai=maybe(lambda: float(P.constant_value(plist(ev, "surface-SAI")).get("value"))),
        vegetation_type=maybe(lambda: int(float(P.constant_value(plist(ev, "surface-vegetation_type")).get("value")))),
        forcing=str((Path(xml_dir) / forcing).resolve()) if forcing and not Path(forcing).is_absolute() else forcing,
        engine_file=engine,
        npfts=maybe(lambda: int(param(eco, "number of pfts").get("value"))),
    )
    out["litter_mode"], out["litter_carbon"] = litter.read_litter(eco)
    out["litter_series"] = any(c.get("name") == "litter mode" for c in eco)
    out["lai_monthly"] = None
    if out["prescribed"] and out["lai"] is None:             # a table (litter series): the monthly values behind it
        table = litter.read_lai_table(ev, xml_dir)
        if table is not None:
            out["lai_monthly"] = table[0]
            out["lai"] = float(table[0].mean())
    if out["forcing"] is None:
        raise CaseError("the EcoSIM PK has no `starting year` file: the hourly forcing file cannot be found")
    if engine is None:
        raise CaseError("the EcoSIM PK has no `engine input file` (the PFT parameter file)")
    out["pfts"] = None
    if out["prescribed"] and out["npfts"] not in (None, 1):         # several PFTs in the column: one component each
        n = out["npfts"]
        if not 1 < n <= 5:
            raise CaseError(f"the input has {n} PFTs; the matched pair supports 1 to 5 per column")
        lai = evaluator_pfts(ev, "surface-LAI", xml_dir, n)
        sai = evaluator_pfts(ev, "surface-SAI", xml_dir, n)
        veg = evaluator_pfts(ev, "surface-vegetation_type", xml_dir, n)
        if any(v[0] != "const" or v[1] != int(v[1]) for v in veg) or any(s[0] != "const" for s in sai):
            raise CaseError("surface-vegetation_type and surface-SAI must be constants (vegetation types whole numbers)")
        out["pfts"] = [dict(row=int(v[1]), sai=s[1], lai=(l[1] if l[0] == "const" else l[2]),
                            lai_monthly=(None if l[0] == "const" else l[1])) for l, s, v in zip(lai, sai, veg)]
        out["lai"] = sum(p["lai"] for p in out["pfts"])
        out["sai"] = sum(p["sai"] for p in out["pfts"])
        out["vegetation_type"] = out["pfts"][0]["row"]
        monthly = [p["lai_monthly"] if p["lai_monthly"] is not None else [p["lai"]] * 12 for p in out["pfts"]]
        out["lai_monthly"] = (None if all(p["lai_monthly"] is None for p in out["pfts"])
                              else sum(np.asarray(m, float) for m in monthly))
    if out["prescribed"] and None in (out["lai"], out["sai"], out["vegetation_type"]):
        raise CaseError("prescribed phenology needs constant `surface-LAI`, `surface-SAI` and "
                        "`surface-vegetation_type` evaluators in the input")
    return out
