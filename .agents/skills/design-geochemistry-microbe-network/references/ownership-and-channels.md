# Who owns what, and what crosses between EcoSIM and the engine

Checked against ATS `36129c1d` / EcoSIM `agraus/ecosim_microbes` (`f90src/ATSUtils/ATSTracerMapMod.F90`,
`ATSEcoSIMAdvanceMod.F90`). Recheck on other revisions.

## The exchange, mechanically

Each EcoSIM call (hourly), for the 17 mapped species:

1. `UnpackMoleFracToEcoSIM`: ATS mole fraction x liquid molar density x molar mass becomes EcoSIM's concentration (g m-3)
   and mass. Dissolved species overwrite EcoSIM's solute pools; for the DOM species only complexity class 1 (the
   labile pool) is overwritten, classes 2-5 evolve inside EcoSIM. Gases are taken as dissolved concentrations.
2. EcoSIM runs its microbial model on its soil organic matter.
3. `PackSourceFromEcoSIM`: net rates become sources in mol m-3 s-1: gas uptake (sign reversed), nutrient release,
   DOM production summed over classes. `Ar` is inert, `NH3` has no source.

So **ATS holds the concentrations and EcoSIM supplies rates**. Anything the engine does to a mapped species is seen by
EcoSIM at its next call, and anything EcoSIM does reaches the engine through the transport source of the next
step. Two models never hold the same pool, as long as each process has one owner.

## Species and quantities

| quantity | EcoSIM -> ATS (sources) | ATS -> EcoSIM | engine | consequence / decision |
|---|---|---|---|---|
| O2 | aerobic respiration, nitrification (sink) | concentration | pyrite (and other) oxidation (sink) | two sinks in one step, supplied only by infiltrating water (no gas phase, no diffusion): the oxidation front is supply-limited; compare both sinks |
| DIC (slot "CO2") | respiration, fermentation (source) | concentration as dissolved CO2 | carbonate system, calcite and dolomite | in the HCO3-/H+ basis a carbon source is a neutral CO2 only with a +1 proton source per mole (the PK adds it, charges derived from the species names; below); without it the source adds alkalinity. EcoSIM sees DIC as dissolved CO2 (too high above pH 6.4); no degassing |
| CH4, H2, N2O | production and uptake | concentration | inert unless a network adds oxidation | their sinks (methane oxidation by O2) are EcoSIM's |
| N2, Ar | N2 from denitrification; Ar none | concentration | inert (dissolved gases) | no outgassing |
| NH3 | none | concentration | inert | EcoSIM's NH3 gas pool is not fed |
| NH4+ | mineralization (+), uptake and nitrification (-) | concentration | inert unless exchange/sorption is added | exchange of NH4+ on clays would act on a species EcoSIM also changes: decide the owner first |
| NO3-, NO2- | nitrification (+), denitrification and uptake (-) | concentration | inert unless abiotic reduction (Fe(II), pyrite) is added | abiotic nitrate reduction would be a second sink |
| HPO4--, H2PO4- | mineralization, uptake | concentration | inert unless sorption or apatite is added | EcoSIM's own apatite and sorption pools are not active in the ATS path |
| DOC, DON, DOP, acetate | production by decay, exudation, fermentation | labile class only | inert unless complexation is added | the engine's `DOM1` is mol C, like DOC |
| H+ / alkalinity (total H+ is negative in alkaline carbonate water) | **derived by the PK**: source of total H+ = `- sum z S` over EcoSIM's charged sources (`proton component`; charges derived from the species names) | - | pyrite oxidation, carbonate dissolution, hydrolysis | mineralization of N -1 (base), nitrification +2, N uptake +1, respiration CO2 as HCO3- +1, acetate production +1. A charged species whose name does not end in its charge would count as neutral, and the checker compares every name-derived charge with the database (`PH-020`); `Transport_ATS` zeroes negative totals, so base added to water whose total H+ is below zero is partly dropped (feasibility note C13) |
| pH | - | engine `pH` per cell into EcoSIM's `PH_vr` every call (litter layer from the top cell); `default pH [-]` (7.0) where the field is absent or unset | `pH` auxiliary data per cell (must be in `auxiliary data`, `PH-002`) | EcoSIM uses pH in the maintenance-respiration factor `1 + max(0, 0.25(6.5 - pH))` and in the nitrous acid of chemodenitrification, `10^(-(pH-3))`. Before the channel `PH_vr` was 0 in every coupled run |
| Ca, Mg, Na, K, SO4, Cl, Fe, Si, Al | none | none | engine only | EcoSIM's plants and microbes take no cations here |
| water, temperature | water sources, heat | state | `saturation_liquid`, `porosity`, density, (temperature if keyed) | the engine runs at 25 C unless `temperature key` is set and the database allows it |
| organic carbon of the rock | in EcoSIM only what its pools hold (default profile `20 exp(-0.3 L)` g Mg-1 by layer) | - | an engine pseudo-mineral would be a second pool | petrogenic carbon is refractory; EcoSIM's soil kinetics would oxidize it as soil carbon |

## Deciding the owner of a new reaction

| question | answer | owner |
|---|---|---|
| Is a microbe in the rate law (biomass, a Monod term, a guild)? | yes, and EcoSIM models that guild | EcoSIM; do not repeat it in the engine |
| | yes, and EcoSIM does not | decide: engine with an abiotic rate that stands for the guild (say so), or extend EcoSIM |
| Is it a mineral, aqueous or exchange reaction at equilibrium or with a surface-area rate? | yes | engine |
| Does it change a species EcoSIM maps? | yes | check the table: a second sink or source needs a budget check against EcoSIM's sources |
| Does it need a species EcoSIM has no slot for (H+, Fe, S)? | yes | engine; its microbial coupling is missing: say which |
| Does it need gas exchange? | yes | not available in ATS transport |

## Checks that expose a double count or a leak

- Over a run, per element: the change of the inventory (water, solid, exchanger) = EcoSIM's integrated sources + the
  engine's reactions with their stoichiometry + boundary fluxes. Use the observations of the EcoSIM sources, the mineral
  reaction rates and the boundary fluxes; the `bgc_sources` observation of the microbe inputs is the starting point.
- O2: the engine's O2 consumption (pyrite and others) plus EcoSIM's uptake against the O2 supplied; negative
  concentrations show where operator splitting over-draws it.
- pH against the carbonate system (alkalinity, DIC): if pH is far from the calcite-buffered range, a species or a
  proton source is wrong.
- Repeat a short run with the engine's mineral reactions switched off (zero surface areas): EcoSIM's sources and the
  microbial biomass must not change (the engine must not feed back through anything but the concentrations).
