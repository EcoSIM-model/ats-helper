# ATS–EcoSIM–Alquimia: the geochemistry network, step by step (Mancos shale column)

A worked description of what is passed, set and changed in one coupled run of
[`cases/mancos_weathering_column`](../cases/mancos_weathering_column/README.md) (the hillslope case is the same coupling on
another mesh). It describes the model **as it runs**, not as it should be calibrated: the zone chemistry, rates and mineral
abundances are placeholders (see section 8). Companion notes: [the feasibility note](alquimia-ecosim-feasibility.md) (evidence,
constraints C1–C13) and the skills
[add-alquimia-geochemistry](../.agents/skills/add-alquimia-geochemistry/SKILL.md) and
[design-geochemistry-microbe-network](../.agents/skills/design-geochemistry-microbe-network/SKILL.md).

Numbers quoted from runs are from the 30-day column (720 hourly steps, serial) on the build named in section 1, unless said
otherwise. Statements marked *derived* come from reading the code or algebra, not from a measurement.

---

## 1. Codes, versions, and what each one holds

| code | version used here | role in the coupling |
|---|---|---|
| ATS | `agraus/ecosim_microbes` at `7a9a55e7` (the EcoSIM-PK edits of the pH channel on `45c59da6`; committed locally, not pushed) | the driver: flow, energy, transport, the EcoSIM PK, the Alquimia PK, the hourly clock |
| Amanzi | `f96df4bce` | `Alquimia_PK`, the chemistry engine wrapper, `State` |
| EcoSIM | `agraus/ecosim_microbes` at `babb11de` (committed locally, not pushed) | the microbial and plant model, run as a column kernel per ATS column |
| Alquimia | 1.2.0 | the interface between ATS and the engine; it carries names, totals, properties and auxiliary outputs and **no charges** |
| PFLOTRAN | 5.0.0 | the geochemical engine (speciation, mineral kinetics, ion exchange); reads the database and uses its charges internally |
| PETSc / compilers | 3.21; gfortran 13.3.0, CMake 3.28.3 | build |
| CrunchTope | 101221.cf938c8.0 | built, not used by these inputs |
| thermodynamic database | `data/mancos-pflotran.dat`: entries copied from the Hanford database of `ats-regression-tests/07_reactive_transport`, plus `DON`, `DOP`, `Pyrite_ox` | species, charges, equilibrium constants |

Build: `ATS_HELPER_BUILD_VOLUME=ats-helper-build-geochem-ph-amd64 JOBS=8 ./run_docker.sh --build-ats-ecosim --geochemistry`.

**What each code holds for acid–base** (the "version" of pH and alkalinity each one uses):

| code | holds | does not hold |
|---|---|---|
| EcoSIM | **pH**, one number per layer (`PH_vr`), used in its rates; masses of NH4, NO3, NO2, phosphate, acetate, DOM as pools | charge, alkalinity, H+ as a species |
| ATS transport | **mole fractions** `x` [mol component / mol H2O] of 25 components, per cell | anything about charge |
| Alquimia PK | **total concentrations** `tcc` [mol/L], per component, per cell, including **total H+**; minerals, exchange capacity | pH as a conserved quantity |
| PFLOTRAN | totals and, from them, free ions, complexes, **free H+ and pH** | electroneutrality as a constraint on incoming totals |

Total H+ is a conserved component like total Ca. It is not the free H+ and not pH: pH is computed from the totals by the
speciation. In this basis (`HCO3-`, `H+`; carbonate-only approximation) **alkalinity = T_C − T_H**, because
`CO2(aq) = HCO3- + H+ − H2O` and `CO3-- = HCO3- − H+` in the database.

---

## 2. One hourly step

The whole PK tree advances on EcoSIM's hourly step (3600 s). `fte` (flow, energy, reactive transport) runs before EcoSIM,
with `subcycle {0, 0}`.

```
step n  (t_old -> t_new, 3600 s)

 1. flow and energy (permafrost PKs)                      -> water flux, saturation, temperature

 2. reactive transport MPC      (mpc_coupled_reactivetransport.cc, AdvanceStep)
    a. transport PK (schematic):  x_new = ( x_old*water + advection + dt*V*S_ecosim(n-1) ) / water_new   [mol/mol]
                      S_ecosim(n-1) = EcoSIM's sources of the PREVIOUS step (zero at n = 1)
    b. convert  x -> tcc          tcc [mol/L] = 1e-3 * rho_mol [mol/m3 of water] * x            (chem_pk_helpers.cc)
    c. chemistry PKs: one PFLOTRAN reaction step per cell, dt = 3600 s
                      in: tcc, volume, saturation, water density, porosity, mineral fractions, surface
                          areas, rate constants, CEC, auxiliary data
                      out: new totals, new mineral fractions, pH and diagnostics
    d. convert  tcc -> x          x = 1e3 * tcc / rho_mol

 3. EcoSIM PK  (EcoSIM_ATS_interface.cc, then f90src/ATSUtils)
    a. copy ATS state to EcoSIM: x (25 components), rho_mol, pH, water, temperature, geometry, forcing
    b. Fortran:  SetPHFromATS  ->  PH_vr          UnpackMoleFracToEcoSIM  ->  solute pools
                 MicrobeModel (hourly)
                 PackSourceFromEcoSIM  ->  25 source fields [mol m-3 s-1], first 17 filled
    c. PK:  H+ source = - sum( charge * source )  over the charged sources
    d. fields  subsurface_ecosim_mole_fraction_source.0..24  are what transport reads at step n+1
```

Two consequences. EcoSIM sees the geochemistry **of the same step** (the engine has just run). The geochemistry sees EcoSIM
**one step late** (its sources enter transport at the next step). Chemistry and EcoSIM never share a pool within a step:
each process has one owner (section 5).

---

## 3. Part 1 — what is passed at runtime

### 3.1 ATS → Alquimia PK → PFLOTRAN (per cell, every step; `Alquimia_PK::copyToAlquimia`, `copyFromAlquimia_`)

| passed to the engine | source in ATS | note |
|---|---|---|
| total mobile concentration of each of the 25 primary components | `tcc` from transport mole fractions, mol/L | passed as given; the conversion is in 2b |
| cell volume, liquid saturation, porosity, water (mass) density | mesh, flow, state | |
| mineral volume fractions, specific surface areas, rate constants | state fields per zone | rate constants are 0 here: the rates are in the engine's `PREFACTOR` blocks |
| cation exchange capacity | state field `cation_exchange_capacity` per zone, eq/m3 of bulk | |
| auxiliary data (carried by the engine between steps) | the PK's `aux_data` | |
| temperature | **not passed** (`temperature key` unset): the engine runs at 25 °C | several database entries have only 25 °C data |

| returned by the engine | stored in ATS as |
|---|---|
| new total mobile concentrations | `tcc` (then converted to mole fractions) |
| new mineral volume fractions, surface areas, CEC | state fields |
| `pH` | field `pH` per cell (initialized to −999.9 until the first engine step) |
| mineral saturation index, mineral reaction rate | fields, output only |

### 3.2 ATS → EcoSIM (every hour; `CopyToEcoSIM_process` → `CopyEnvironmentFromATS`)

Per cell: the 25 mole fractions, molar liquid density, **pH** (new), water content, porosity, saturations, temperature,
matric pressure, rock density, volume, depth, layer thickness, plant-water factors. Per column: radiation, air temperature,
vapor pressure, wind, precipitation, snow albedo, slope, aspect, ponded depth, surface temperature, LAI and SAI of the
prescribed phenology. Atmospheric composition once.

pH: the engine's `pH` field is read when it is in the state; a value outside (0, 14] (the −999.9 before the first engine
step) or no engine at all gives `default pH [-]` = 7.0.

### 3.3 EcoSIM → ATS (every hour; `CopyFromEcoSIM_process`)

- 25 subsurface source fields, mol m-3 s-1 of the engine species, in the engine's order; the first 17 are EcoSIM's (section
  4.2), the other 8 are zero except the derived H+ one;
- water and energy sources, snow and canopy state, internal state for restart (not chemistry).

### 3.4 Names and charges that make the proton source possible

The EcoSIM PK has one parameter for this, `proton component` (`H+`). At `Initialize()` it reads the names of the 25 transported
components from the transport state (the `mole_fraction` record's subfield names, which transport sets from the engine's primary
species after `setChemEngine`) and derives each charge from its name: the run of `+` or `-` that ends the name (`HCO3-` −1, `NH4+` +1,
`NO3-` −1, `NO2-` −1, `HPO4--` −2, `H2PO4-` −1, `Acetate-` −1, `Ca++` +2, `Fe+++` +3; `NH3(aq)`, `DOM1`, `O2(aq)` neutral). The
checker compares every derived charge with the database (`PH-020`). Alquimia cannot supply charges (its containers have no charge
field), and the PK does not read the database.

---

## 4. Part 2 — initialization

### 4.1 Alquimia / PFLOTRAN (`chemistry alquimia` Initialize, before EcoSIM)

1. Reads `data/mancos-pflotran.in` (subsurface) and `mancos-pflotran-surface.in` (twin without minerals and exchange): **25 primary species**
   (the first 17 in EcoSIM's slot order), 17 secondary species, 5 minerals, mineral kinetics, one ion-exchange site, the database.
2. `DECOUPLED_EQUILIBRIUM_REACTIONS` lists 14 species that the database defines as secondary or that EcoSIM must treat as
   independent (`CH4(aq)`, `O2(aq)`, `N2(aq)`, `N2O(aq)`, `H2(aq)`, `NH4+`, `NO3-`, `NO2-`, `H2PO4-`, `DOM1`, `DON`, `DOP`,
   `Acetate-`, `Fe+++`): they are primary components whose database equilibria are not applied, as in the regression examples
   for nitrate and denitrification. *Consequence: NH4+/NH3, H2PO4-/HPO4-- and acetate/acetic acid do not buffer in the engine;
   the exact PFLOTRAN semantics were not checked.*
3. Per zone (regions `soil`, `weathered shale`, `fresh shale`, geochemical condition per region), solves a constraint:
   pH fixed (`P`), total Ca and the nutrients as given (`T`), `HCO3-` in equilibrium with calcite, `Mg++` with dolomite,
   `SO4--` with gypsum (`M`). This sets the initial **totals**, free ions, mineral volume fractions, surface areas.
   The number after `M` is only a starting guess: the equilibrium decides the total (sulfate comes out at 0.04–0.05 mol/L).
4. Writes the totals into `tcc`; the MPC converts them to mole fractions (`x = 1e3 tcc / rho_mol`). `pH` is still −999.9.
5. Rain is a geochemical source of the surface transport PK (gross rain, `surface-precipitation_rain`).

### 4.2 EcoSIM (`EcoSIM::Initialize`, then `Init_EcoSIM_Soil`)

1. Reads the number of transported components from `mole_fraction` (25) and allocates the exchange structures; the pH of the first
   copy is the default (7.0) because the engine's field is not set yet.
2. Builds its columns from the ATS mesh, soil physics and layer geometry, the plant trait table and the prescribed phenology
   (LAI, SAI by PFT), snow and canopy state, atmospheric CO2 and other gases.
3. Soil organic matter, microbial biomass and litter pools at their start-up values (default profiles per layer;
   see the case README): **these exist only in EcoSIM**.
4. `SetPHFromATS` fills `PH_vr` (layers and litter layer 0) **before** `startsim` (its start-up chemistry reads `PH_vr`).
5. `MicAPI_Init`, `InitSpeciesMap(25)`, then `UnpackMoleFracToEcoSIM`: EcoSIM's **dissolved pools of the 17 mapped species
   are overwritten with the engine's initial concentrations**. The engine's constraints on `NH4+`, `NO3-`, `HPO4--`, `DOM1`, … are
   therefore EcoSIM's initial nutrient and DOM concentrations.

### 4.3 What each code initializes, by species

| species | set by the engine's constraint | EcoSIM at start |
|---|---|---|
| the 17 EcoSIM slots (section 5) | initial totals (e.g. `O2(aq)` 2.5e-4 mol/L in the soil, 1e-6 in the shale) | solute pools overwritten from them; own organic, biomass and plant pools |
| `H+` | pH 7.8 / 7.9 / 8.0 by zone (`P`), giving a total H+ of order ±5e-6 mol/L (+5e-6 in the top cell, −1.5e-6 at 3.9 m, −5.8e-6 at the bottom) | not applicable: EcoSIM starts at pH 7.0 |
| `Ca++`, `Mg++`, `Na+`, `K+`, `SO4--`, `Fe+++`, `Cl-` | totals or mineral equilibria | not held |
| minerals, exchanger | volume fractions, surface areas, CEC from the zone | not held |

---

## 5. Part 3 — the species while the model runs

Roles in the engine come from the input of section 4.1 (reaction stoichiometries are the database's; standard forms below).
EcoSIM's net source is the column integral over the 30-day run (mol, positive = produced, also shown as gross produced /
consumed). Reading of the three groups:

- **Shared** (both codes change the species): `HCO3-` (DIC), `O2(aq)`, and `H+` (acid–base).
- **EcoSIM-reacted, engine-carried**: EcoSIM produces and consumes them; the engine only holds them as components and
  transports them (they enter its ionic strength; no engine reaction acts on them).
- **Engine-only**: no EcoSIM slot, source or sink.

| # | engine species | EcoSIM slot | group | produced by | consumed by | EcoSIM net, 30 d [mol] (gross +/−) |
|---|---|---|---|---|---|---|
| 0 | `HCO3-` (DIC, charge −1) | "CO2" | **shared** | EcoSIM: respiration, fermentation. Engine: calcite and dolomite dissolution; DIC from speciation | Engine: carbonate precipitation | +0.670 (+0.670 / 0) |
| 1 | `CH4(aq)` | CH4 | EcoSIM | EcoSIM: methanogenesis | EcoSIM: methane oxidation | +1.176 |
| 2 | `O2(aq)` | O2 | **shared** | — (supplied by infiltrating water only; no gas phase) | EcoSIM: aerobic respiration, nitrification. Engine: `Pyrite_ox` (rate ∝ [O2]^0.5) | −0.196; O2 is exhausted, so pyrite did not oxidize |
| 3 | `N2(aq)` | N2 | EcoSIM | EcoSIM: denitrification | — | +0.125 |
| 4 | `N2O(aq)` | N2O | EcoSIM | EcoSIM: nitrification, denitrification | EcoSIM | +5e-5 (+1.2e-3 / −1.2e-3) |
| 5 | `H2(aq)` | H2 | EcoSIM | EcoSIM: fermentation | EcoSIM: H2 uptake | +0.209 (+0.298 / −0.089) |
| 6 | `Ar(aq)` | Ar | none | — | — | 0 (inert) |
| 7 | `NH3(aq)` | NH3 | none | — | — | 0 (mapped, no source) |
| 8 | `NH4+` (+1) | NH4 | EcoSIM | EcoSIM: N mineralization | EcoSIM: nitrification, plant and microbial uptake | +0.382 (+0.383 / −2e-4) |
| 9 | `NO3-` (−1) | NO3 | EcoSIM | EcoSIM: nitrification | EcoSIM: denitrification, uptake | −0.066 (no production in this run) |
| 10 | `NO2-` (−1) | NO2 | EcoSIM | EcoSIM: nitrification, denitrification | EcoSIM | +0.012 (+0.022 / −0.010) |
| 11 | `HPO4--` (−2) | H1PO4 | EcoSIM | EcoSIM: P mineralization | EcoSIM: uptake | −1.7e-6 |
| 12 | `H2PO4-` (−1) | H2PO4 | EcoSIM | EcoSIM: P mineralization | EcoSIM: uptake | +0.0055 |
| 13 | `DOM1` (neutral, mol C) | DOC | EcoSIM | EcoSIM: decay, exudation | EcoSIM: microbial uptake | +1.120 (+7.43 / −6.31) |
| 14 | `DON` (dummy, neutral) | DON | EcoSIM | EcoSIM | EcoSIM | +0.009 (+0.531 / −0.522) |
| 15 | `DOP` (dummy, neutral) | DOP | EcoSIM | EcoSIM | EcoSIM | +2e-4 (+0.019 / −0.019) |
| 16 | `Acetate-` (−1) | acetate | EcoSIM | EcoSIM: fermentation | — in this run | +0.400 (accumulates) |
| 17 | `H+` (total H+, +1) | none | **shared** (derived) | EcoSIM through the PK's proton source; engine: pyrite oxidation, ferrihydrite precipitation | Engine: calcite, dolomite dissolution | +0.639 (derived, section 6) |
| 18 | `Ca++` | — | engine | calcite, dolomite, gypsum dissolution; exchange release | precipitation; exchange uptake | — |
| 19 | `Mg++` | — | engine | dolomite dissolution; exchange release | precipitation; exchange uptake | — |
| 20 | `Na+` | — | engine | exchange release | exchange uptake | — |
| 21 | `K+` | — | engine | none (inert tracer) | none | — |
| 22 | `SO4--` | — | engine | gypsum dissolution, pyrite oxidation | gypsum precipitation | — |
| 23 | `Fe+++` | — | engine | pyrite oxidation | ferrihydrite precipitation | — |
| 24 | `Cl-` | — | engine | none (inert tracer) | none | — |

The EcoSIM "produced by / consumed by" entries follow the microbial functional groups of the model and the signs of the observed
sources; they were not traced process by process.

Engine reactions (standard forms; rates in the input): `CaCO3 + H+ = Ca++ + HCO3-` (three-mechanism rate with H+ and CO2(aq)
prefactors); `CaMg(CO3)2 + 2 H+ = Ca++ + Mg++ + 2 HCO3-`; gypsum `= Ca++ + SO4--`;
`Pyrite_ox: FeS2 + 3.75 O2 + 0.5 H2O = Fe+++ + 2 SO4-- + H+` (irreversible, log K set to 100, rate 10^-8.19 [O2]^0.5, no pH term);
ferrihydrite precipitation of `Fe+++` releases H+; Ca/Mg/Na Gaines–Thomas exchange on a CEC of eq/m3 given per zone.
Secondary species (engine only): `OH-`, `CO3--`, `CO2(aq)`, `CaHCO3+`, `CaCO3(aq)`, `CaSO4(aq)`, `MgHCO3+`, `MgCO3(aq)`,
`MgSO4(aq)`, `NaHCO3(aq)`, `NaSO4-`, `KSO4-`, `HSO4-`, `FeOH++`, `Fe(OH)2+`, `Fe(OH)3(aq)`, `Fe(OH)4-`.

Not in the engine, so no coupling exists: silicate weathering, sulfate or iron reduction, rock-derived N and P, organic carbon of the rock,
sorption of NH4+ or phosphate, a gas phase (no O2 resupply, no CO2 degassing), temperature dependence.

---

## 6. How pH and alkalinity are balanced between the two codes

### 6.1 The two directions

```
engine --pH--------------------------------------------------> EcoSIM (PH_vr, used in rates)
                                                                 |
engine <--total H+ source = - sum( z_k * S_k )------------------- EcoSIM's charged sources S_k (derived by the PK)
```

**pH to EcoSIM.** The engine computes pH from its totals at the end of its step (auxiliary output `pH`), the PK reads that field,
`SetPHFromATS` puts it into `PH_vr`, per layer, with the litter layer taking the top cell. EcoSIM uses it in the
maintenance-respiration factor `1 + max(0, 0.25 (6.5 − pH))` and in the nitrous acid of chemodenitrification, `10^(−(pH−3))`.
Before this channel `PH_vr` was 0 in every coupled run (measured: the old build equals the new build with pH forced to ~0 to 1e-11).

**Acid–base to the engine.** *Derived:* the net charge of the aqueous solution equals `Σ_j z_j T_j` over the primary
components (`z_j` the charge of the component species, `T_j` its total). Every reaction conserves charge and transport moves each
total unchanged, so this net charge is conserved by both. EcoSIM's sources are not neutral one by one (mineralization gives
NH4+ with no anion). Total H+ is the one total whose change carries charge without adding a chemical amount, so neutrality
requires, for the sources of one step,

    S_H = − Σ_k z_k S_k          (S in mol m-3 s-1, z the charge of the engine species that receives S_k)

This is computed in the ATS EcoSIM PK, `CopyFromEcoSIM_process`, after EcoSIM's sources are copied into the multi-vector and before
transport reads them (`EcoSIM_ATS_interface.cc`, the `proton_index_ >= 0` block; parameters parsed in the constructor).
No code in EcoSIM, transport or the engine computes it.

### 6.2 What it gives, process by process

| EcoSIM process | sources | S_H per mole | alkalinity (T_C − T_H) |
|---|---|---|---|
| respiration CO2 (carried as `HCO3-`, z = −1) | S_HCO3 = +1 | **+1** | 0 (neutral CO2; without S_H it would be +1) |
| N mineralization | S_NH4 = +1 (z = +1) | −1 | +1 |
| nitrification NH4+ → NO3- | NH4 −1, NO3 +1 | +2 | −2 |
| ammonium uptake | NH4 −1 | +1 | −1 |
| nitrate uptake or denitrification | NO3 −1 | −1 | +1 |
| fermentation producing acetate | acetate +1 (z = −1) | +1 | −1 |
| methanogenesis `CH3COO- + H2O → CH4 + HCO3-` | acetate −1, HCO3 +1 | 0 | 0 |

Over the 30 days the derived H+ source totals **+0.639 mol**: +0.670 (respiration CO2), +0.400 (acetate), −0.382 (NH4+
mineralization), −0.066 (nitrate), +0.012 (nitrite), +0.005 (H2PO4-), −2e-6 (HPO4--). It equals `−Σ z S` at all 721 observations
(difference 4e-19). Without the source (pH channel only) the top cell ends at pH 7.32, with it at 7.12 (7.26 in the build before the channel):
respiration CO2 and acetate then acidify and calcite dissolves about ten times more.

### 6.3 What is not balanced

- **Transport zeroes negative totals** (`InvertTccNew_`, feasibility note C13). Total H+ is negative where alkalinity is high; it is
  reset to 0, so base added to such cells is partly lost and acid is not. Not changed yet.
- **Initial waters are not electroneutral.** *Computed from the engine's initial totals with the basis charges, not checked
  against a PFLOTRAN output:* cations 0.023 vs anions 0.086 mol/L in the top cell, 0.030 vs 0.091 at 3.9 m, 0.052 vs 0.108 in the
  deepest cell (net −0.056 to −0.063 mol/L). The constraints fix pH and totals independently and no species balances charge
  (`Z` constraint). The net charge is then carried unchanged, so the sums of section 6.1 hold relative to it. A `Z` constraint on
  one ion (`Na+` or `Cl-`) would remove it; not done.
- **A species whose name does not end in its charge** would count as neutral (the checker compares every derived charge with the database, `PH-020`); DOM is treated as neutral.
- **The engine's NH4+, NO3-, H2PO4-, acetate do not buffer** (decoupled): ammonium/ammonia and phosphate acid–base equilibria are absent.
- **EcoSIM's "CO2" is the engine's total carbon**: EcoSIM sees dissolved CO2 concentrations that are too high above pH 6.4 (it is
  given DIC); the free CO2(aq) would need `secondary_free_ion_concentration`.

---

## 7. Conversions in one place

| where | formula |
|---|---|
| tcc ← x (before chemistry) | `tcc [mol/L] = 1e-3 · rho_mol [mol/m3 water] · x [mol/mol]` |
| x ← tcc (after chemistry, at init) | `x = 1e3 · tcc / rho_mol` |
| EcoSIM concentration ← x (`UnpackMoleFracToEcoSIM`) | `c [g/m3] = x · rho_mol · M [g/mol]`; mass `= c · V_water`; gases are taken as dissolved concentrations; for DOM only complexity class 1 is overwritten |
| molar masses of the map | CO2 44.01, CH4 16.04, O2 32.00, N2 28.01, N2O 44.01, H2 2.016, Ar 39.95, NH3 17.03, NH4 18.04, NO3 62.00, NO2 46.01, H1PO4 96.99, H2PO4 97.99, DOC 12.011, DON 14.007, DOP 30.974, acetate 59.044 |
| source ← EcoSIM, gases (`PackSourceFromEcoSIM`) | `S = (−uptake_g / M) / V_cell / 3600` (EcoSIM positive = consumption; sign reversed) |
| source ← EcoSIM, nutrients | `S = (release_g / M) / V_cell / 3600` |
| source ← EcoSIM, DOM | `S = (Σ over complexity classes of production_g / M) / V_cell / 3600` |
| source into transport (`AddSourceTerms_`) | `Δ(moles) = dt · V_cell · S`; then `x = moles / water moles` |
| proton source | `S_H = − Σ_k z_k S_k` (PK, `CopyFromEcoSIM_process`) |
| pH into EcoSIM | `PH_vr(L) = pH(L)` for the active layers; layer 0 = top cell; defaults to 7.0 outside (0, 14] |

---

## 8. What is established and what is not

**Run (serial):** column with chemistry 3 and 30 days, chemistry-free twin 3 days, hillslope with chemistry 2 days; all
species finite, no negative total except the clipped H+; the H+ source identity; the old build = the new build at pH ~0.
**Not run:** parallel, restart, runs of a year, the hillslope beyond 2 days, any comparison with measurements, an engine-side
alkalinity budget.

**Open points that change how results read:**
1. The zone waters are placeholders **and** not charge-balanced (6.3); the rates and mineral abundances are placeholders.
2. Transport still discards negative total H+ (6.3).
3. O2 is gone within days (no gas phase), so the pyrite pathway, the acid source of real weathering, does not act.
4. *Not verified:* whether EcoSIM's NH4, NO3, NO2, phosphate and acetate pools are masses of the ion (as the molar masses above
   assume) or of the element (N, P, C). If they are element masses the mapped mole counts, and so the charge-weighted sources, are
   off by factors of about 1.3 (NH4: 18.04/14.007), 4.4 (NO3), 3.3 (NO2), 3.1 (phosphate) and 2.5 (acetate as two carbons).
   Acetate is as large as the nitrogen term in the proton source, so this matters.
5. CH4 production (+1.18 mol) exceeds CO2 (+0.67 mol) in the column as set up: plausible for an O2-depleted wet column, not validated.
