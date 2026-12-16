"""ATS observations of the water budget report: the hourly list `water budget` (file water_budget.dat).

Kept apart from budget.py so that the case writers need no plotting libraries. budget.py reads the file."""

OBS_FILE = "water_budget.dat"
LAYERS = 5
DENSICE = 0.92                      # Mg m-3, EcoSIM's ice density (EcoSimConst)
_LAYER_FIELDS = (("dry", "surface-snow_layer_dry_swe"), ("liq", "surface-snow_layer_liquid"),
                 ("ice", "surface-snow_layer_ice"))


# ---------------------------------------------------------------------------
# ATS observations
# ---------------------------------------------------------------------------
def observation_xml(regions, suffix_of=lambda k: "", indent=2):
    """ATS `observations` list `water budget` (file water_budget.dat, hourly) for the surface region of every
    column: regions[k] is the region of column k and suffix_of(k) the suffix of its observation names"""
    pad = " " * indent
    q = ""

    def one(name, variable, region, extra=""):
        return (f'{pad}    <ParameterList name="{name}" type="ParameterList">\n'
                f'{pad}      <Parameter name="variable" type="string" value="{variable}"/>\n'
                f'{pad}      <Parameter name="region" type="string" value="{region}"/>\n'
                f'{pad}      <Parameter name="functional" type="string" value="point"/>\n'
                f'{pad}      <Parameter name="location name" type="string" value="cell"/>\n'
                f'{extra}{pad}    </ParameterList>\n')

    for k, region in enumerate(regions):
        s = suffix_of(k)
        q += one("canopy_snow" + s, "surface-canopy_snow", region)
        q += one("evap_ground" + s, "surface-evaporation_ground", region)
        q += one("evap_litter" + s, "surface-evaporation_litter", region)
        for tag, variable in _LAYER_FIELDS:
            for layer in range(LAYERS):
                q += one(f"snow_{tag}_{layer}{s}", variable, region,
                         f'{pad}      <Parameter name="number of vectors" type="int" value="{LAYERS}"/>\n'
                         f'{pad}      <Parameter name="degree of freedom" type="int" value="{layer}"/>\n')
    return (f'{pad}<ParameterList name="water budget" type="ParameterList">\n'
            f'{pad}  <Parameter name="observation output filename" type="string" value="{OBS_FILE}"/>\n'
            f'{pad}  <Parameter name="times start period stop" type="Array(double)" value="{{0.0, 3600.0, -1.0}}"/>\n'
            f'{pad}  <ParameterList name="observed quantities" type="ParameterList">\n{q}'
            f'{pad}  </ParameterList>\n{pad}</ParameterList>\n')


