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
  The ATS column has a no-flow bottom and a water table 2 m down. (An earlier note of "1050 vs 1205 mm" ground evaporation came from daily snapshots of an instantaneous rate and is wrong; see the hydrology paragraph below.)
* **Hydrology (hourly ATS observations, `surface-*` fields, runs `hyd_z89`, `hyd2_z89`, `hyd3_sat`):** the difference is soil/pond evaporation. Over 729 days the ATS column evaporates 652 mm from the ground (`surface-evaporation_ground`, native unit m h-1, so sum x 1000 = mm)
  against 997 mm in the standalone (`EVAPSoil_col`); snow evaporation + sublimation agree (205 vs 208 mm), precipitation agrees (956 vs 942 mm). The 345 mm deficit equals the standalone's soil storage loss (-307 mm) while the ATS storage stays constant.
  It arises after snowmelt (days ~126-160): both runs pond ~150 mm of melt water, the standalone evaporates it at ~10 mm d-1 and it is gone by day 156, the ATS evaporates 2-3 mm d-1 and the pond lasts until about day 220, wetting the soil underneath.
  **Cause, found with new diagnostic outputs (`diag/diagevap.patch`: potential evaporation, soil and air resistances, exposed conductance, bare fraction):** the ATS potential evaporation is higher than the standalone's (0.52 vs 0.37 mm h-1 on day 144), the exposed fraction is 1, but the soil resistance in the
  coupled branch of `SurfPhysMod` (`ats_cpl_mode`, SiB2 `exp(8.206-4.255 s)`) is a constant 0.121 h m-1 = 436 s m-1 instead of ~52 s m-1: the formula was fed `THETW_vr`, which is the volumetric water content (s x porosity 0.5), not the saturation. The actual evaporation is then only
  Raero/(Raero+Rsoil) = 16 % of the potential. Fix (in `repos/ecosim`, uncommitted): divide by `POROS_vr` (`diag/diagsat.patch` for the scratch volume). With the fix (`hyd3_sat`): ground evaporation 1289 mm (standalone 997; the 10 cm top cell stays wet in summer, where the standalone's dry crust limits it), the pond is gone by month 6,
  the top layers dry to ~0.75 filling in summer, and biomass at day 200/300/728 is 259/258/145 g C m-2 (before 176/140/81; standalone 224/266/233), microbial kill 1125 (640 before, standalone 1200), hydrolysis 150-300 d 749 (590 before, 658 standalone). The remaining difference is after day 300 (ATS biomass keeps falling).
* **The cause of the anoxia:** dissolved O2 is exactly zero in the ATS soil from day 1 to day 729 whatever the saturation. The 17 species are liquid-phase tracers, the transport PK has no gas diffusion
  ("here was gas diffusion!" in `transport_ats_pk.cc`) and the input had no transport boundary conditions, so nothing resupplies O2; the standalone's gas transport (`TranspNoSaltMod`) does not run in the coupled path
  (standalone: 10-15 g O2 m-3 in dry spells).
* **Test:** `cases/microbe_bgc_column_o2bc` gives O2, CO2 and CH4 an atmosphere Dirichlet condition at the top face and an effective liquid diffusivity (a stand-in for gas diffusion, input only, no code). The sublist must be named
  `BC coupling`, or the coupled transport PK's own top-face condition (surface-water concentration, zero) overrides it. Result: O2 about 8 g m-3 in the top layers for the whole run; biomass 401 g C m-2 at day 100 (standalone 239) and
  130 at day 729 (standalone 236): O2 is no longer the limiter. The ATS top-layer DOC looked about 0 (standalone 0.2-1.4 g C m-3), but that was the class-1 artifact of the DOM item below, not a lack of substrate (see there).
* A proper fix is gas exchange with the atmosphere in the coupled step (the standalone's gas module) or a gas-diffusion term in the ATS transport PK.

## Left open

* The gas and diffusion differences (6): see the section above; the substrate (DOC) limitation of the oxygenated column.
* The mineral N and P, DOM and gases at start (README, *Not matched*): small, left as they are.
* ATS keeps the soil at 298 K in the box while the standalone's soil is near 297 K; the litter layer L = 0; NH4 mineralisation is 4.5 times lower in
  ATS in the first days. (The field capacity, wilting point and air-dry content are no longer hard-coded; see cause 12.)
* **Where the biomass goes (heterotroph C budget, o2bc column against the standalone, both instrumented 2026-12-03; `cases/microbe_bgc_column_o2bc/diag/`):** the budget closes in both (change of biomass = net assimilation - unrecycled mortality - starvation kill, residual 0.3 g C m-2).
  Over 729 days, g C m-2 (ATS / standalone): uptake 1442 / 1588, gross respiration 905 / 964 (maintenance demand 439 / 388), mortality 1484 / 1200 (59 % recycled in both), starvation kill 74 / 160, net change -142 / -33 (265 -> 123 against 258 -> 233).
  Carbon-use efficiency (0.37 / 0.39) and the specific mortality (0.0075 / 0.0072 d-1) are the same, so the decline is not a mortality or maintenance parameter difference. The ATS decline is in the soil-humus complex K5 (213 -> 65), the other classes hold.
  What differs is when the substrate arrives: hydrolysis (the DOC source) in days 0-150 is 588 in ATS against 76 in the standalone (cold soil, both models within 1-3 C of each other), uptake 618 against 102, so ATS biomass rises to 375 (standalone falls to 193);
  from day 150 the standalone's burst feeds 541 g C of uptake in the second summer (days 500-729) against 204 in ATS (hydrolysis 305 against 174), and the ATS biomass, now above what that supply carries, keeps losing 25-40 g C per 100 days.
  Biomass declines whenever (unrecycled mortality + starvation) / uptake exceeds the efficiency: in ATS from day 30 for K5 (specific uptake 0.019 -> 0.003 d-1 after the initial DOC is gone, specific mortality 0.007-0.019 d-1, efficiency 0.5 -> 0.3 as maintenance takes a growing share).
  **Cause of the early hydrolysis (hydrolysis scalars instrumented in both models, same day):** hydrolysis of each solid class is (colonised solid C) x min(0.5, SPOSC x scalar), scalar = activity x substrate density x DOC inhibition / bulk C. Weighted over the column the substrate density (0.64 / 0.61), DOC inhibition (about 1),
  temperature response (0.11 / 0.09 in days 0-10) and water volume (+18 %) are alike; the **activity term (`ROQC4HeterMicActCmpK`, proportional to the O2 limiter of the heterotrophs) is 5-15 times higher in ATS in days 0-150** (0.90 / 0.19 at days 0-10, 1.78 / 0.12 at days 100-150), 2.5 times in the first summer and equal by the second.
  Dissolved O2 explains it: the standalone has 0.0 g m-3 in the soil until about day 150 (and in winter), ATS with the boundary-condition stand-in holds 7.4-8.0 g m-3 in the whole 10 m column the whole run. The constant stand-in diffusivity ignores ice and saturation, so it keeps the soil aerobic when the standalone's is anoxic.
  **The litter is used up early:** non-woody litter (K2, 1330 g C m-2 in both at day 0) is down to 901 at day 150 in ATS (1273 in the standalone), 449 at day 300 (803) and 323 at day 729 (546); manure (K3) likewise (48 / 82 at day 729); humus K5 (12,700 g C m-2) is hardly touched. So the second-summer hydrolysis from K2 is 82 against 211 g C m-2.
  Summary: the early boom and the later decline in ATS follow from the over-supplied O2 of the stand-in, which burns the litter in the cold months; they are not a microbial-parameter difference. Also seen in both models: particulate organic matter (K4) accumulates (612 / 439 g C m-2 at day 729) and is never hydrolysed (no colonised solid OM in K4).
  Correction: the "ATS CO2 977 against standalone 566 g C" comparison used the standalone history field `ECO_HR_CO2_col`, which is smaller than the model's own microbial respiration (gross + starvation 1057 g C in the standalone, 951 in ATS), so the two respire alike.
* **The DOM complexes (fixed 2026-12-03, `SetDOMFromATS` in `ATSTracerMapMod.F90`, uncommitted):** ATS transports one pool per DOM element (DOC, DON, DOP, acetate), EcoSIM keeps one per complexity class K = 1..5.
  The coupler overwrote class 1 only with the ATS value but returned the net production of all classes as the source, so class 1 was debited with the other classes' consumption: over 729 days the net DOC
  production was class 1 +3.9, 2 +25.5, 3 +37.5, 5 -91.6 g C m-2, ATS received -24.7 on a pool that held 0, and the transport solver's non-negativity floor re-created about 19 g C (ATS-visible DOC about 0, standalone DOC_vr is the sum
  over the classes). Now the ATS value is the total: every class is scaled by the same factor so that their sum equals it (where EcoSIM holds none, the class with most solid organic carbon takes it).
  Column with the O2 condition, 729 d: DOC source -4.5 g C m-2 against a change of the stock of -5.2 (the unexplained term 18.7 -> -0.7), ATS-visible DOC equals the all-class total, **biomass unchanged** (130 -> 129 g C m-2 at day 729,
  CO2 977 -> 958 g C m-2). So DOC was not what limits the ATS biomass: all-class DOM is 3-16 times the standalone's over the run (0.78 against 0.08 g C m-2 at day 729), and ATS hydrolysis in the first 150 days is about 8 times the standalone's.
