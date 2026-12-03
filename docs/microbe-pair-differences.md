# Why the coupled and standalone microbe runs differed, and what was changed

Written for whoever maintains the microbe pairs (`cases/microbe_bgc_box`, `cases/microbe_bgc_column`) and the ATS-EcoSIM
coupling. Measured on the merged build (ATS `agraus/ecosim_microbes`, EcoSIM `agraus/ecosim_microbes`).

## Causes found

| # | cause | kind | where | effect |
|---|---|---|---|---|
| 1 | The coupled start-up used the standalone's `CORGC` (kg C Mg-1) as g C Mg-1; the standalone converts it (`readimod.F90`, x1000) | bug | `ATSEcoSIMInitMod.F90` | SOC, litter seeds and microbes 1000 times too small (microbial C 0.5 against 143 g m-2) |
| 2 | The pair grid wrote `CORGN` and `CORGP` in kg-scale units; the standalone converts only `CORGC` | bug | `microbe.py` | standalone soil C:N about 6000, microbes N-starved, mineral N zero |
| 3 | The ATS initial concentrations were written in mol L-1 but ATS reads mole fractions | initial condition | the two microbe XMLs | dissolved gases, DOM and nutrients 55.5 times too high (O2 about 50 times supersaturated) |
| 4 | `a_CORGC/N/P` were never initialised: in a 19-layer column layers held 1e228 or 1.0 of organic matter and had no microbes | bug | `SharedDataMod.F90` | microbes only in the top layers of the column |
| 5 | The coupler leaves the bulk density, and at start-up the porosity and rock density, at zero, so layers had no soil mass when SOC, litter and microbes were made; `SetDeepSoil` also replaced the organic matter below `MaxNumRootLays + 1` (= 2) layers with 0.25 per layer | bug | `ATSEcoSIMInitMod.F90`, `SoilPhysParaMod.F90`, `EcoSIM_ATS_interface.cc` | smooth, layer-consistent initial pools |
| 6 | ATS transport has no diffusion, no gas phase and no atmosphere boundary; the standalone has all three | algorithm | inputs, `ATSTracerMapMod.F90` | dissolved O2 and CO2 diverge (ATS O2 falls to zero, never re-aerated) |

## Measured (box, g element m-2, day 0 -> day 30)

| | ATS before | ATS after | standalone after |
|---|---|---|---|
| microbial C | 0.48 -> 0.24 | 110 -> 55 | 161 -> 147 |
| NH4-N | 5.05 -> 4.96 | 0.09 -> 9.9 | 0 -> 36 |
| O2 (dissolved) | 289 -> 285 | 5.2 -> 0 | 0 -> 0 |

Column (19 layers, a year): the ATS to standalone ratio of the initial microbial C is 0.39-0.48 in every layer.

## Second round (2026-12-02): microbial biomass of the box and column twins

Measured on the box (729 days from 1 January 1980, ATS 37 s, standalone 66 s) and on the 19-layer column, same-hour dumps of the
microbial model's inputs in both models. Biomass is the ATS to standalone ratio of microbial C.

| # | cause | where | effect |
|---|---|---|---|
| 7 | **`SPOSC` (hydrolysis rate of solid organic matter) was zero in ATS.** `InitControlParms` -> `MicPar%SetPars` copies `NitroPars::SPOSC_in`, which `initNitroPars` sets; the coupled init ran `initNitro1Layer` (and so `initNitroPars`) only after `startsim`, so the copy was of zeros and no solid organic matter ever became DOM (`RDecmpProdDOM` = 0 for every complex, against 0.085 g C h-1 for fine litter in the standalone) | `ATSEcoSIMInitMod.F90`: `initNitroPars` before `InitControlParms` | the largest one: box biomass 0.64-0.74 of the standalone from day 100 to 729 became 0.95-1.00; CO2 + CH4 produced in 729 days 98 g C -> about 370 (standalone heterotrophic respiration 389) |
| 8 | Start-up soil mass per layer: `FracSoiAsMicP_vr = POROS_vr * SoilFracAsMicP_vr` (the porosity taken twice) and the ATS rock density 2170 instead of EcoSIM's particle density 2660 | `ATSEcoSIMAdvanceMod.F90`; the pair sets `density_rock` | SOC, litter and microbes 0.63 of the standalone at start |
| 9 | Exchange capacities, sand and silt were hard-coded test values; the thermal offset used the initial soil temperature | PK parameters `sand/silt content`, `mean annual soil temperature` (EcoConfig fields); the exchange capacities are fixed in `SharedDataMod.F90` (AEC 2.5, CEC < 0: estimated from organic carbon and texture as `readimod` does) and the pair's grid gets the same | an early CO2 and CH4 burst in ATS |
| 10 | The humus-depth allocation of the starting biomass (`TORGM`, `HCX` in `StartsMod`) used the humus down to `MaxNumRootLays_col`, which is 1 when coupled, the standalone down to its grid's `NJ` (all layers) | `StartsMod.F90` (whole column when coupled) | column biomass at start 0.89 (top layer) to 0.5 (deep layers) of the standalone; now identical in every layer |
| 11 | `EHUM`, `EPOC` (0 when coupled: no necromass reached humus), `THETW` (was the saturation, not the water content), `TCS`, the air volume `VLsoiAirP_vr` and an equilibrium gas phase (CH4 and CO2 reported 1.5 times the dissolved concentration), the `Prev` demands of `SumMicBGCFluxes` and `SoilOrgM_vr` (never refreshed) | `ATSEcoSIMAdvanceMod.F90`, `ATSTracerMapMod.F90` | several percent each |
| 12 | The coupled path overwrote the field capacity (0.5) and wilting point (0.25) of every layer with constants and never set the air-dry content (`SoilWatAirDry_vr`); the standalone's are the porosity times the retention curve at the potentials of the grid file | ATS PK builds the liquid-only retention curve of the flow PK (`"water retention model parameters"`, default `"WRM parameters"`) and sends per layer `field_capacity`, `wilting_point`, `air_dry_content` = porosity x saturation at -0.033, -1.5 and -2500 MPa (`EcoEnvironment`, new fields; ABI change) | box: field capacity 0.576, wilting point 0.202 (grid file 0.576058, 0.202200); column: 0.4431, 0.1555 in all 19 layers (grid file 0.4431218, 0.15553826); box microbial C after 5 days 2 % lower than with the constants (start identical) |


Box result (microbial C, ATS / standalone): day 0 161.40 / 161.36, day 10 0.97, day 30 1.00, day 100 0.98, day 365 0.95, day 729 0.95.
Not causes (tested): dissolved CO2 and CH4 accumulating in ATS (no atmosphere exchange), the initial mineral N and P, DOM and gases (about 3 %
over 10 days), the root-turnover litter recharge (no roots in the plant-free pairs).

Column (a year, 19 layers): start-up agrees in every layer and the biomass follows the standalone within about 5 % until day 150. Then the
two models differ in water and heat: the ATS top layer stays saturated (water content 1.0 from day 130 to 200, 20 oC) while the standalone's
dries to -3 MPa from day 170, so ATS is anoxic where the standalone is aerobic, and the standalone's top layers gain biomass (68 -> 96 g C m-2)
where ATS's lose it (66 -> 28). This is the flow, energy and transport difference of cause 6 and of the *Not matched* list of the pair README, not
a microbial setup difference; the next step for the column would be to compare the hydrology (infiltration, evaporation, drainage, snow) first.

## Column hydrology and oxygen (2026-12-02)

From about day 150 the 19-layer column twin splits: the ATS top layer stays saturated and anoxic while the standalone's dries and its biomass grows (top layer 66 -> 13 g C m-2 in ATS, 68 -> about 100 in the standalone).

* **Not the cause:** precipitation (identical), the averaging of the interface conductivity (relative permeability "arithmetic mean" gives the same result; "cell centered" aborts ATS), the standalone's retention scheme
  (van Genuchten-Mualem with the ATS parameters dries even more), and the ATS retention curve (van Genuchten alpha 1e-4 or 3.7e-4 Pa-1 instead of 2e-5 keeps the top layer unsaturated; biomass at day 729: 78.1 and 77.7 against 78.7 g C m-2).
  The ATS column has a no-flow bottom and a water table 2 m down, annual ground evaporation 1050 mm against about 1205 mm in the standalone.
* **The cause of the anoxia:** dissolved O2 is exactly zero in the ATS soil from day 1 to day 729 whatever the saturation. The 17 species are liquid-phase tracers, the transport PK has no gas diffusion
  ("here was gas diffusion!" in `transport_ats_pk.cc`) and the input had no transport boundary conditions, so nothing resupplies O2; the standalone's gas transport (`TranspNoSaltMod`) does not run in the coupled path
  (standalone: 10-15 g O2 m-3 in dry spells).
* **Test:** `cases/microbe_bgc_column_o2bc` gives O2, CO2 and CH4 an atmosphere Dirichlet condition at the top face and an effective liquid diffusivity (a stand-in for gas diffusion, input only, no code). The sublist must be named
  `BC coupling`, or the coupled transport PK's own top-face condition (surface-water concentration, zero) overrides it. Result: O2 about 8 g m-3 in the top layers for the whole run; biomass 401 g C m-2 at day 100 (standalone 239) and
  130 at day 729 (standalone 236): O2 is no longer the limiter, the ATS top-layer DOC is about 0 (standalone about 1 g C m-3), so the carbon substrate (DOM balance, the K = 1 item below) is next.
* A proper fix is gas exchange with the atmosphere in the coupled step (the standalone's gas module) or a gas-diffusion term in the ATS transport PK.

## Left open

* The gas and diffusion differences (6): see the section above; the substrate (DOC) limitation of the oxygenated column.
* The mineral N and P, DOM and gases at start (README, *Not matched*): small, left as they are.
* ATS keeps the soil at 298 K in the box while the standalone's soil is near 297 K; the litter layer L = 0; NH4 mineralisation is 4.5 times lower in
  ATS in the first days. (The field capacity, wilting point and air-dry content are no longer hard-coded; see cause 12.)
* The DOM complexes: in the column and 17-species cases ATS also overwrites complex K = 1 from the transported DOM species (possible double
  counting with the litter complex); not tested separately.
