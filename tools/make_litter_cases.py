#!/usr/bin/env python3
"""Write the litter-series columns: four PFT columns (evergreen, deciduous, grass, shrub) with the time-varying LAI of
the Snodgrass MODIS record, one input per litter mode.

usage: make_litter_cases.py [--modis FILE] [--years 2010 2022]

Writes, relative to the ats-helper checkout,

  cases/litter_columns/            microbial model off: litter modes 0, 1, 2     (12 inputs, lit<mode>_<pft>.xml)
  cases/litter_columns_microbes/   microbial model on:  litter modes 0, 1, 2, 3  (16 inputs)

Each folder has data/modis_lai_snodgrass.h5 (the LAI both models read) and data/daymet_TaylorRiverCO_hourly.h5.

Templates: cases/pft_tests/pft_evergreen_lai4.xml (no microbes) and cases/microbe_bgc_column_o2law/<...>.xml (17 species
and the atmosphere O2 supply). What is changed in them, nothing else:

  * the vegetation type (PFT row of the EcoSIM PFT file) and the LAI: a table read from data/modis_lai_snodgrass.h5
    (SAI stays 0.1 as in pft_tests: the MODIS file has no stem area)
  * the initial water table, -8 m in both families (pft_tests; the microbe column had -2 m)
  * `litter mode` and `initial litter carbon [g C m^-2]` of the EcoSIM PK
  * the PFT file path (the pft_tests one)
  * an observation file `litter.dat` (hourly): the litter ledger and the surface variables the report compares

The LAI is the monthly climatology (mean of the 4-day MODIS values of each calendar month over the full years
2010-2022) of the NLCD class of the PFT. Both models get the same monthly numbers: the standalone reads them
(sp_phenol.nc, 12 values, linear between the middles of the months), ATS reads the daily values EcoSIM would interpolate
from them (PrescribePhenologyInterp), as a table of 365-day years.
"""
import argparse
import datetime as dt
import json
import re
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from ats_ecosim_pairs import litter  # noqa: E402
MODIS = Path("/home/ctg/Work/ats-inputs/Snodgrass_Headwater_Model_Data_Integration/simulations/shared_files/"
             "snodgrass_MODIS_LAI_20100101_20230930.h5")
MONTH_DAYS = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
PFTS = {  # name: (MODIS key, PFT row of ecosim_pftpar_20261021.nc, code)
    "evergreen": ("NLCD Evergreen forest LAI [-]", 19, "ndlf43"),
    "deciduous": ("NLCD Deciduous forest LAI [-]", 22, "tasp43"),
    "grass": ("NLCD Grassland Herbaceous LAI [-]", 77, "gr3s43"),
    "shrub": ("NLCD Shrub Scrub LAI [-]", 68, "bush43"),
}
INITIAL_LITTER_C = 300.0          # g C m-2 of litter modes >= 1
NDAYS = 729
PFT_FILE = "../../repos/ecosim/input_data/ecosim_pftpar_20261021.nc"


# ---------------------------------------------------------------------------
# LAI data
# ---------------------------------------------------------------------------
def monthly_climatology(modis, years):
    with h5py.File(modis, "r") as f:
        t = f["time [s]"][:]
        out = {}
        dates = [dt.date(2010, 1, 1) + dt.timedelta(seconds=int(x)) for x in t]
        month = np.array([d.month for d in dates])
        year = np.array([d.year for d in dates])
        sel = (year >= years[0]) & (year <= years[1])
        for name, (key, _, _) in PFTS.items():
            v = f[key][:]
            out[name] = np.array([v[sel & (month == m)].mean() for m in range(1, 13)])
    return out


def daily_phenology(monthly, ndays):
    """EcoSIM's daily value from 12 monthly ones: linear between the middles of the months (PrescribePhenologyInterp)"""
    out = []
    while len(out) < ndays:
        for kmo, mdays in enumerate(MONTH_DAYS, start=1):
            for dom in range(1, mdays + 1):
                t = (dom - 0.5) / mdays
                it1 = int(t + 0.5)
                m1, m2 = kmo + it1 - 1, kmo + it1
                m1 = 12 if m1 < 1 else m1
                m2 = 1 if m2 > 12 else m2
                w1 = (it1 + 0.5) - t
                out.append(w1 * monthly[m1 - 1] + (1.0 - w1) * monthly[m2 - 1])
                if len(out) == ndays:
                    return np.array(out)
    return np.array(out)


def write_lai_file(path, clim, years, modis):
    """hourly table (daily steps) of the LAI per PFT; the 12 monthly values are kept with each dataset"""
    hours = 24 * 365 * 2 + 24            # two 365-day years and a day
    with h5py.File(path, "w") as h:
        h["time [s]"] = 3600.0 * np.arange(hours)
        for name, monthly in clim.items():
            daily = daily_phenology(monthly, 365 * 2 + 1)
            ds = h.create_dataset(f"LAI {name} [m2 m^-2]", data=np.repeat(daily, 24)[:hours])
            ds.attrs["monthly climatology"] = monthly
        h.attrs["source"] = (f"{Path(modis).name}: mean of the 4-day MODIS LAI of each calendar month over the full years "
                             f"{years[0]}-{years[1]}, per NLCD class; daily values as EcoSIM interpolates monthly phenology "
                             "(linear between the middles of the months); hourly nodes, daily steps; 365-day years. "
                             "Generated by tools/make_litter_cases.py")


# ---------------------------------------------------------------------------
# XML edits
# ---------------------------------------------------------------------------
def block_end(text, start):
    depth = 0
    for m in re.finditer(r'<(/?)ParameterList\b[^>]*?(/?)>', text[start:]):
        if m.group(1):
            depth -= 1
        elif not m.group(2):
            depth += 1
        if depth == 0:
            return start + m.end()
    raise ValueError("unbalanced ParameterList")


def find_list(text, name, containing=None):
    """(start, end) of the first list `name` (whose block contains `containing`, if given)"""
    for m in re.finditer(r'^([ \t]*)<ParameterList name="%s"[^>]*[^/]>' % re.escape(name), text, re.M):
        e = block_end(text, m.start())
        if containing is None or containing in text[m.start():e]:
            return m.start(), e
    raise ValueError(f'no list "{name}"')


def replace_list(text, name, new):
    s, e = find_list(text, name)
    return text[:s] + new + text[e:]


def set_param(text, name, value, scope=None):
    """set the value of the first Parameter `name` (inside the list `scope` if given)"""
    lo, hi = (0, len(text)) if scope is None else find_list(text, scope, "microbe model" if scope == "EcoSIM for ATS" else None)
    pat = re.compile(r'(<Parameter name="%s"[^>]*?value=")[^"]*(")' % re.escape(name))
    m = pat.search(text, lo, hi)
    if not m:
        raise ValueError(f'no parameter "{name}"' + (f' in "{scope}"' if scope else ""))
    return text[:m.start()] + m.group(1) + str(value) + m.group(2) + text[m.end():]


def indent(s, n):
    pad = " " * n
    return "".join(pad + line if line.strip() else line for line in s.splitlines(keepends=True))


def region_function(inner):
    return f"""      <ParameterList name="{{NAME}}" type="ParameterList">
        <Parameter name="evaluator type" type="string" value="independent variable"/>
        <ParameterList name="function" type="ParameterList">
          <ParameterList name="domain rain" type="ParameterList">
            <Parameter name="region" type="string" value="surface domain"/>
            <Parameter name="component" type="string" value="cell"/>
            <ParameterList name="function" type="ParameterList">
{inner}
            </ParameterList>
          </ParameterList>
        </ParameterList>
      </ParameterList>
"""


def lai_block(pft):
    inner = f"""              <ParameterList name="function-tabular" type="ParameterList">
                <Parameter name="file" type="string" value="data/modis_lai_snodgrass.h5"/>
                <Parameter name="x header" type="string" value="time [s]"/>
                <Parameter name="y header" type="string" value="LAI {pft} [m2 m^-2]"/>
              </ParameterList>"""
    return region_function(inner).replace("{NAME}", "surface-LAI")


def constant_block(name, value):
    inner = f"""              <ParameterList name="function-constant" type="ParameterList">
                <Parameter name="value" type="double" value="{value}"/>
              </ParameterList>"""
    return region_function(inner).replace("{NAME}", name)


def observation_block():
    return litter.observation_xml(["surf_obs"])


def pft_tests_physics(text):
    """give the microbe-template input the physics of the pft_tests columns, so that both families differ only by the
    microbial model: transpiration/EcoSIM water source in the subsurface flow, the linearized, semi-implicit surface
    energy exchange, the pft_tests soil thermal conductivities and ice transition width, and the vegetation pairs'
    start (soil 274.15 K, bottom boundary 274.43 K)"""
    # subsurface flow: EcoSIM water source (root uptake, drainage of the litter and snow layers into the soil)
    s, e = find_list(text, "subsurface flow", "source term")
    blk = text[s:e]
    blk = re.sub(r'(<Parameter name="source term" type="bool" value=")false("/>)', r"\1true\2", blk, count=1)
    m = re.search(r'^([ \t]*)<Parameter name="source term"[^>]*/>\n', blk, re.M)
    blk = blk[:m.end()] + m.group(1) + '<Parameter name="source key" type="string" value="subsurface_ecosim_water_source"/>\n' \
        + blk[m.end():]
    text = text[:s] + blk + text[e:]
    # surface energy: linearized source, semi-implicit exchange
    s, e = find_list(text, "surface energy", "source key")
    text = text[:s] + set_param(text[s:e], "source key", "surface-ecosim_source_linearized") + text[e:]
    s, e = find_list(text, "subsurface energy", "boundary temperature")
    blk = set_param(text[s:e], "value", "274.43")                       # bottom boundary: the first `value`
    i = blk.index('name="initial conditions"')
    blk = blk[:i] + set_param(blk[i:], "value", "274.15")
    text = text[:s] + blk + text[e:]
    m = re.search(r'^([ \t]*)<Parameter name="engine" type="string" value="EcoSIM"\s*/>\n', text, re.M)
    text = text[:m.end()] + (f'{m.group(1)}<Parameter name="shared surface layer" type="bool" value="false"/>\n'
                             f'{m.group(1)}<Parameter name="semi-implicit surface heat exchange" type="bool" value="true"/>\n') \
        + text[m.end():]
    text = set_param(text, "thermal conductivity, saturated (unfrozen) [W m^-1 K^-1]", "1.8")
    text = set_param(text, "thermal conductivity, dry [W m^-1 K^-1]", "0.28")
    text = set_param(text, "transition width [K]", "1.0")
    return text.replace('"../data/daymet_TaylorRiverCO_hourly.h5"', '"data/daymet_TaylorRiverCO_hourly.h5"')


def make_input(template, pft, mode, microbes):
    _, row, code = PFTS[pft]
    text = Path(template).read_text()
    text = set_param(text, "engine input file", PFT_FILE, "EcoSIM for ATS")
    text = set_param(text, "hydrostatic head [m]", "-8.0")
    text = set_param(text, "end time", f"{NDAYS}", "cycle driver") if "name=\"cycle driver\"" in text else text
    text = replace_list(text, "surface-LAI", lai_block(pft))
    text = replace_list(text, "surface-vegetation_type", constant_block("surface-vegetation_type", f"{float(row)}"))
    # the litter parameters, after `prescribe phenology`
    m = re.search(r'^([ \t]*)<Parameter name="prescribe phenology"[^>]*/>\n', text, re.M)
    pad = m.group(1)
    add = (f'{pad}<Parameter name="litter mode" type="int" value="{mode}"/>\n'
           f'{pad}<Parameter name="initial litter carbon [g C m^-2]" type="double" '
           f'value="{INITIAL_LITTER_C if mode else 0.0}"/>\n')
    text = text[:m.end()] + add + text[m.end():]
    # the litter observations: a new list at the top of the observations
    s, _ = find_list(text, "observations")
    nl = text.index("\n", s) + 1
    text = text[:nl] + observation_block() + text[nl:]
    if microbes:
        text = pft_tests_physics(text)
        assert 'name="microbe model" type="bool" value="true"' in text
    else:
        assert 'name="microbe model" type="bool" value="false"' in text
    header = (f"<!--\n  Litter series: {pft} column ({code}, PFT row {row}), litter mode {mode}, microbial model "
              f"{'on' if microbes else 'off'}.\n  LAI: monthly climatology of the Snodgrass MODIS record "
              f"({PFTS[pft][0]}), SAI 0.1.\n  Generated by tools/make_litter_cases.py from "
              f"{Path(template).name}; do not edit.\n-->\n")
    text = re.sub(r"\A<!--.*?-->\s*", "", text, count=1, flags=re.S)
    if text.startswith("<?xml"):
        first, rest = text.split("\n", 1)
        return first + "\n" + header + rest
    return header + text


def write_hillslope(clim, years, modis):
    """cases/litter_hillslope: the ert_hillslope with the MODIS monthly LAI (evergreen forest on the four tree columns, grassland
    on the two grass columns; SAI, height and population as in ERT6) and one namelist per litter mode (0, 1, 2; microbes off)"""
    import netCDF4
    src = ROOT / "cases/ert_hillslope"
    out = ROOT / "cases/litter_hillslope"
    (out / "data").mkdir(parents=True, exist_ok=True)
    s = netCDF4.Dataset(src / "data/ERT6_sp_phenol_20261114.nc")
    d = netCDF4.Dataset(out / "data/litter_sp_phenol_modis.nc", "w", format="NETCDF3_CLASSIC")
    d.setncatts({k: s.getncattr(k) for k in s.ncattrs()})
    d.title = "ERT6 prescribed phenology with the MODIS monthly LAI of the Snodgrass record"
    d.source = (f"{Path(modis).name}: monthly climatology {years[0]}-{years[1]} of the NLCD evergreen forest class "
                "(columns 1-4) and grassland class (columns 5-6); SAI, height, population as ERT6_sp_phenol_20261114.nc. "
                "Generated by tools/make_litter_cases.py")
    for name, dim in s.dimensions.items():
        d.createDimension(name, None if dim.isunlimited() else len(dim))
    for name, v in s.variables.items():
        nv = d.createVariable(name, v.dtype, v.dimensions)
        nv.setncatts({k: v.getncattr(k) for k in v.ncattrs()})
        nv[...] = v[...]
    pft = [b"".join(s["pft_type"][0, u, 0]).decode().strip("\x00 ") for u in range(s.dimensions["ntopou"].size)]
    for u, code in enumerate(pft):
        d["LAI"][0, u, 0, :] = clim["evergreen" if code == "ndlf43" else "grass"]
    s.close()
    d.close()
    text = (src / "ERT6.namelist").read_text()
    for mode in (0, 1, 2):
        t = text.replace("case_name = 'ERT6_SP'", f"case_name = 'LIT{mode}_SP'")
        t = t.replace("sp_phenol_in = 'data/ERT6_sp_phenol_20261114.nc'", "sp_phenol_in = 'data/litter_sp_phenol_modis.nc'")
        for key in ("data/ERT_grid_20250826_fcwp.nc", "data/nldas2.ert.1979-2024.hour.nc"):
            t = t.replace(f"'{key}'", f"'../ert_hillslope/{key}'")
        head = (f"! Litter series, litter mode {mode}: the ert_hillslope (cases/ert_hillslope/ERT6.namelist) with the MODIS monthly\n"
                "! LAI (data/litter_sp_phenol_modis.nc); microbial model off. The ats_pairs line below is read by tools/ats_pairs.py\n"
                "! (a comment to EcoSIM): the litter mode and the initial litter carbon of the coupled input and the grid file.\n"
                "! Generated by tools/make_litter_cases.py; do not edit.\n"
                f"! ats_pairs: litter mode = {mode}, initial litter carbon = {INITIAL_LITTER_C if mode else 0.0}\n")
        t = re.sub(r"\A(!.*\n)+", "", t)
        (out / f"LIT{mode}.namelist").write_text(head + t)
    print("wrote", out, "(3 namelists)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--modis", default=str(MODIS))
    ap.add_argument("--years", nargs=2, type=int, default=[2010, 2022])
    args = ap.parse_args()
    clim = monthly_climatology(args.modis, args.years)
    families = [
        ("litter_columns", ROOT / "cases/pft_tests/pft_evergreen_lai4.xml", False, [0, 1, 2]),
        ("litter_columns_microbes",
         ROOT / "cases/microbe_bgc_column_o2law/uniform_mesh.microbe_bgc_pheno_deciduous_year.xml", True, [0, 1, 2, 3]),
    ]
    for folder, template, microbes, modes in families:
        out = ROOT / "cases" / folder
        (out / "data").mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / "cases/pft_tests/data/daymet_TaylorRiverCO_hourly.h5", out / "data")
        write_lai_file(out / "data/modis_lai_snodgrass.h5", clim, args.years, args.modis)
        for mode in modes:
            for pft in PFTS:
                (out / f"lit{mode}_{pft}.xml").write_text(make_input(template, pft, mode, microbes))
        print("wrote", out, f"({len(modes) * len(PFTS)} inputs)")
    write_hillslope(clim, args.years, args.modis)
    (ROOT / "cases/litter_columns/data/modis_lai_monthly.json").write_text(json.dumps(
        {k: [round(float(x), 4) for x in v] for k, v in clim.items()}, indent=1) + "\n")


if __name__ == "__main__":
    sys.exit(main())
