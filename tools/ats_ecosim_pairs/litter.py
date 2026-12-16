"""Litter and time-varying phenology of the matched pairs.

ATS side (inputs of cases/litter_columns*, see tools/make_litter_cases.py):
  * `surface-LAI` may be a `function-tabular` on an HDF5 table whose dataset carries the 12 monthly values it was built
    from (attribute `monthly climatology`); the standalone gets those monthly values (sp_phenol.nc), so both models see
    the same phenology (ATS: the daily values EcoSIM interpolates from them; standalone: PrescribePhenologyInterp);
  * the EcoSIM PK's `litter mode` and `initial litter carbon [g C m^-2]`.

Standalone side: the initial litter of the grid file (RSC*, RSN*, RSP* of layer 0), the same carbon, split and
stoichiometry as the coupled start-up (ATSLitterMod.F90: 20 % woody, 80 % fine litter, C:N 50, C:P 800).
"""

from pathlib import Path

import h5py
import numpy as np

from . import xmledit
from .case import CaseError

LITTER_WOODY_FRACTION = 0.20           # ATSLitterMod.F90: litter_woody_fraction
LITTER_NC = 1.0 / 50.0                 # litter_NC_ratio
LITTER_PC = 1.0 / 800.0                # litter_PC_ratio


# standalone history fields the litter series reports (HistDataType.F90 names); `microbes` ones need the microbial model
HISTORY_PHYSICS = [
    "TEMP_vr", "rWatFLP_vr", "VSPore_vr", "rIceFLP_vr", "PSI_vr", "TEMP_SURF_col", "TEMP_SNOW_col", "AIR_TEMP_col",
    "SNOWPACK_col", "SURF_WTR_col", "SURF_ICE_col", "tSWC_col", "PREC_col", "SNOFAL_col",
    "ECO_ET_col", "EVAPGrnd_col", "EVAPSoil_col", "EVAPLitr_col", "EVAPSnow_col", "QVegET_col", "QTransp_col",
    "Qinfl2soi_col", "SOIL_LE_col", "SOIL_H_col", "SOIL_G_col", "ECO_LAI_col", "ECO_SAI_col",
]
HISTORY_LITTER = [
    "TEMP_LITR_col", "LITR_H2O_col", "ThetaW_litr_col", "ThetaI_litr_col", "Surf_LitrC_col", "Surf_LitrN_col",
    "tLITR_C_col", "tLITRf_C_col", "litrC_vr", "vHeatCap_litr_col", "Frac_Litr_Ground_col", "PSI_LITR_col",
]
HISTORY_LITTER_MICROBES = [
    "HR_CO2_litr_col", "MicroBiomE_litr", "DOC_litr_col", "DON_litr_col", "O2w_conc_LITR_col", "CO2_LITR_col",
    "RDecompC_SOM_litr_col", "MicrobAct_litr_col", "tRespGrossHete_litr_col",
]


# the hourly surface record of the litter series: (observation name, ATS variable)
OBS_VARIABLES = [
    ("precip_rain", "surface-precipitation_rain"), ("precip_snow", "surface-precipitation_snow"),
    ("surface_temperature", "surface-temperature"), ("air_temperature", "surface-air_temperature"),
    ("snow_depth", "surface-snow_depth"), ("ponded_depth", "surface-ponded_depth"),
    ("evap_ground", "surface-evaporation_ground"), ("evap_litter", "surface-evaporation_litter"),
    ("w_source", "surface-ecosim_water_source"), ("e_source", "surface-ecosim_source"),
    ("litter_carbon", "surface-litter_carbon"), ("litter_water_store", "surface-litter_water_store"),
    ("litter_water", "surface-litter_water"), ("litter_ice", "surface-litter_ice"),
    ("litter_temperature", "surface-litter_temperature"), ("litter_heat_capacity", "surface-litter_heat_capacity"),
    ("litter_rain", "surface-litter_rain"), ("litter_drain", "surface-litter_drain"),
    ("litter_net_flux", "surface-litter_net_water_flux"), ("litter_input_carbon", "surface-litter_input_carbon"),
    ("litter_resp_carbon", "surface-litter_respiration_carbon"),
    ("litter_leachate_carbon", "surface-litter_leachate_carbon"), ("litter_to_soil_carbon", "surface-litter_to_soil_carbon"),
    ("lai", "surface-LAI"),
    ("transpiration", "surface-transpiration"), ("evap_canopy", "surface-evaporation_canopy"),
    ("evap_snow", "surface-evaporation_snow"), ("sublimation_snow", "surface-sublimation_snow"),
]


def observation_xml(region_of, suffix_of=lambda k: "", indent=4):
    """ATS `observations` list `litter` (file litter.dat, hourly) with OBS_VARIABLES of every column:
    region_of(k) is the surface region of column k and suffix_of(k) the suffix of its observation names"""
    pad = " " * indent
    q = ""
    for k in range(len(region_of) if hasattr(region_of, "__len__") else 1):
        for n, v in OBS_VARIABLES:
            q += (f'{pad}    <ParameterList name="{n}{suffix_of(k)}" type="ParameterList">\n'
                  f'{pad}      <Parameter name="variable" type="string" value="{v}"/>\n'
                  f'{pad}      <Parameter name="region" type="string" value="{region_of[k]}"/>\n'
                  f'{pad}      <Parameter name="functional" type="string" value="point"/>\n'
                  f'{pad}      <Parameter name="location name" type="string" value="cell"/>\n'
                  f'{pad}    </ParameterList>\n')
    return (f'{pad}<ParameterList name="litter" type="ParameterList">\n'
            f'{pad}  <Parameter name="observation output filename" type="string" value="litter.dat"/>\n'
            f'{pad}  <Parameter name="times start period stop" type="Array(double)" value="{{0.0, 3600.0, -1.0}}"/>\n'
            f'{pad}  <ParameterList name="observed quantities" type="ParameterList">\n{q}'
            f'{pad}  </ParameterList>\n{pad}</ParameterList>\n')


def read_directive(text):
    """(litter mode, initial litter carbon) a namelist asks for in a comment line of its own,
    `! ats_pairs: litter mode = 2, initial litter carbon = 300`; (0, 0.0) without one"""
    import re
    m = re.search(r"^\s*!\s*ats_pairs:\s*(.*)$", text, re.M)
    mode, carbon = 0, 0.0
    if m:
        for key, val in re.findall(r"([A-Za-z ]+?)\s*=\s*([-0-9.eE+]+)", m.group(1)):
            key = key.strip().lower()
            if key == "litter mode":
                mode = int(float(val))
            elif key == "initial litter carbon":
                carbon = float(val)
    return mode, (carbon if mode else 0.0)


def read_litter(eco):
    """(litter mode, initial litter carbon [g C m-2]) of the EcoSIM PK node"""
    def get(name, default):
        node = next((c for c in eco if c.tag == "Parameter" and c.get("name") == name), None)
        return default if node is None else float(node.get("value"))
    mode = int(get("litter mode", 0))
    carbon = get("initial litter carbon [g C m^-2]", 0.0) if mode else 0.0
    return mode, carbon


def read_monthly_table(tab, xml_dir):
    """(monthly values, mean of the table) of a `function-tabular` ParameterList whose dataset carries a
    `monthly climatology` attribute (the 12 values the standalone's monthly phenology is derived from)"""
    path = (Path(xml_dir) / xmledit.param(tab, "file").get("value")).resolve()
    header = xmledit.param(tab, "y header").get("value")
    with h5py.File(path, "r") as f:
        if header not in f:
            raise CaseError(f"{path.name} has no dataset {header!r}")
        attrs = f[header].attrs
        if "monthly climatology" not in attrs:
            raise CaseError(f"{path.name}:{header} has no `monthly climatology` attribute: the standalone's monthly "
                            "phenology cannot be derived from it")
        monthly = np.asarray(attrs["monthly climatology"], dtype=float)
    if monthly.shape != (12,):
        raise CaseError(f"{path.name}:{header}: `monthly climatology` must hold 12 values")
    return monthly, float(monthly.mean())


def read_lai_table(ev, xml_dir):
    """(monthly values, path, header) of a tabular `surface-LAI`, or None if the LAI is not a table"""
    try:
        node = xmledit.plist(ev, "surface-LAI")
    except KeyError:
        return None
    tab = next((n for n in node.iter("ParameterList") if n.get("name") == "function-tabular"), None)
    if tab is None:
        return None
    path = (Path(xml_dir) / xmledit.param(tab, "file").get("value")).resolve()
    header = xmledit.param(tab, "y header").get("value")
    with h5py.File(path, "r") as f:
        if header not in f:
            raise CaseError(f"{path.name} has no dataset {header!r} (the y header of surface-LAI)")
        attrs = f[header].attrs
        if "monthly climatology" not in attrs:
            raise CaseError(f"{path.name}:{header} has no `monthly climatology` attribute: the standalone's monthly "
                            "phenology cannot be derived from it")
        monthly = np.asarray(attrs["monthly climatology"], dtype=float)
    if monthly.shape != (12,):
        raise CaseError(f"{path.name}:{header}: `monthly climatology` must hold 12 values")
    return monthly, path, header


def set_grid_litter(d, mode, carbon):
    """initial surface litter (layer 0) of the grid file: the coupled start-up's seed, or none for litter mode 0"""
    c = carbon if mode >= 1 else 0.0
    values = {"f": (1.0 - LITTER_WOODY_FRACTION) * c, "w": LITTER_WOODY_FRACTION * c, "m": 0.0}
    for tag, cv in values.items():
        d[f"RSC{tag}"][...] = cv
        d[f"RSN{tag}"][...] = LITTER_NC * cv
        d[f"RSP{tag}"][...] = LITTER_PC * cv
