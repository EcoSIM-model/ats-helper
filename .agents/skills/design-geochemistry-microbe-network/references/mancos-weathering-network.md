# Mancos Shale bedrock weathering: the reaction network and how it meets the microbes

The network of `cases/mancos_weathering_column`. Mineral abundances, pore-water compositions, rate constants and
selectivities in the cases are **placeholders of the right order of magnitude**, written from general knowledge of
calcareous, pyritic marine shales and from the regression inputs; none was checked against Mancos data or against the
papers named here. Replace them with measurements (core mineralogy and pore-water chemistry of the site) and verify each
rate law against its source before drawing conclusions.

## Processes and where they are computed

| # | process | stoichiometry | owner | in the case |
|---|---|---|---|---|
| 1 | carbonate dissolution / precipitation | CaCO3 + H+ = Ca++ + HCO3-; CaMg(CO3)2 + 2H+ = Ca++ + Mg++ + 2HCO3- | engine | yes: transition-state rates with H+ and CO2(aq) prefactors (calcite: the Plummer-Wigley-Parkhurst form of the regression input), dolomite acid + neutral |
| 2 | gypsum dissolution / precipitation | CaSO4.2H2O = Ca++ + SO4-- + 2H2O | engine | yes |
| 3 | oxidative pyrite weathering | FeS2 + 3.75 O2 + 0.5 H2O = Fe+++ + 2 SO4-- + H+; Fe(OH)3 + 3H+ = Fe+++ + 3H2O (ferrihydrite) | engine (abiotic O2 rate) | yes: irreversible pseudo-mineral, rate 10^-8.19 [O2]^0.5 mol m-2 s-1 (the Williamson-Rimstidt form without its pH term) |
| 4 | acid neutralization (sum of 1-3) | FeS2 + 3.75 O2 + 3.5 H2O + 4 CaCO3 = Fe(OH)3 + 2 SO4-- + 4 Ca++ + 4 HCO3-; gypsum then removes Ca++ and SO4-- where it saturates | emerges from 1-3 | yes: sulfate and Ca in the water, gypsum where it saturates |
| 5 | Ca/Mg/Na exchange | 2NaX + Ca++ = CaX2 + 2Na+ | engine | yes: Amanzi benchmark selectivities, CEC from the state |
| 6 | organic carbon oxidation | CH2O + O2 -> CO2 | **EcoSIM** | through the sources of DIC, O2, DOC, N, P |
| 7 | N and P cycling (mineralization, nitrification, denitrification, uptake) | - | **EcoSIM** | through the sources of NH4+, NO3-, NO2-, N2O, N2, phosphate |
| 8 | aqueous speciation | carbonate, sulfate, Fe(III) hydroxy complexes | engine | yes |
| 9 | silicate weathering | NaAlSi3O8 + H+ + 4.5H2O = Na+ + 0.5 Al2Si2O5(OH)4 + 2H4SiO4 (albite to kaolinite), illite, chlorite | engine | **not included** (slow; needs Al+++ and SiO2(aq) as primary species) |
| 10 | iron and sulfate reduction, sulfide | with organic matter in anoxic zones | missing in EcoSIM | **not included**: where O2 is exhausted the model has no electron acceptor but nitrate |
| 11 | rock-derived N and P | ammonium in illite, apatite | engine pseudo-mineral | **not included** |
| 12 | petrogenic organic carbon | kerogen + O2 | decide (see ownership table) | **not included** |
| 13 | trace elements (Se, U, Mo, As, V) | Se(-II) to Se(VI), U(IV) to U(VI) with Ca2UO2(CO3)3 | engine | **not included**: extra primary species, database entries, redox state |

## How the two networks meet in this profile

- **Acid and buffer.** Respiration puts DIC into the carbonate system (EcoSIM's source of the first species), pyrite oxidation
  puts H+ (engine); calcite and dolomite buffer both. The pyrite acid is neutralized by calcite and sulfate accumulates
  as gypsum or dissolved Na-Mg-Ca sulfate; carbonic acid from respiration drives dissolution in the soil and weathered
  zones. Without a proton slot, nitrification's acid is missing, and without degassing the respired CO2 stays dissolved.
- **Oxygen.** Both EcoSIM's aerobic microbes and the engine's pyrite oxidation consume O2(aq). With no gas phase it is
  delivered by infiltration only, so the competition is strongest in the weathered zone and the oxidation front stalls
  as O2 is exhausted. Do not read the front's depth as a rate.
- **Nutrients.** NH4+, NO3-, phosphate and DOM pass through the engine unchanged (no exchange, no sorption of them in the
  case): geochemistry shapes their transport (water chemistry, pH) but does not retain them. Adding exchange of NH4+ or
  phosphate sorption would make the engine a second owner of pools EcoSIM changes.
- **pH.** The engine computes it; EcoSIM does not receive it, and its own value is not set in the coupled path (see the
  feasibility note, C7).

## Rate laws and their sources (to verify before use)

- Calcite: Plummer, Wigley and Parkhurst (1978); the three log k of the regression's `calcite-pflotran.in`.
- Dolomite: Busenberg and Plummer (1982), Palandri and Kharaka (2004): the case's acid and neutral log k are from memory of those.
- Gypsum: Palandri and Kharaka (2004), log k -2.79 (neutral) from memory.
- Pyrite by O2: Williamson and Rimstidt (1994), r = 10^-8.19 [O2]^0.5 [H+]^-0.11 mol m-2 s-1 (pH 2-10); the case drops the H+ term.
- Exchange selectivities: the Amanzi ion-exchange benchmark (a generic clay), not Mancos clays.
Specific surface areas (100 m2 m-3 bulk for carbonates and gypsum, 10 for pyrite) are placeholders too: in a shale the
reactive area is a small and uncertain fraction of the BET area.

## Extending the network

Each addition below is untested; for each, add the species to the engine's primary list **after** EcoSIM's 17, give the
database entries (copied, closure checked by `tools/ats_alquimia_check.py`), a constraint value in every condition,
an initial value in the XML sources if EcoSIM acts on it, and rerun the checks of the ownership reference.
- Silicates (9): `Al+++`, `SiO2(aq)`, `Albite` (slow dissolution), `Kaolinite` (precipitation), `Illite`; very low rates.
- Sulfate and iron reduction (10): an engine MICROBIAL_REACTION is the tempting route and counts organic matter
  twice; prefer an EcoSIM guild, or an abiotic proxy named as such with its own consumption of DOM1 subtracted
  from EcoSIM's budget.
- Rock N and P (11): a pseudo-mineral releasing `NH4+` / phosphate at a rate set by the weathering of its host; the
  nutrients then enter EcoSIM's pools through the concentrations.
- Rock organic carbon (12): one pool only.
- Temperature: pass `temperature key` only after replacing 25 C-only database entries.
