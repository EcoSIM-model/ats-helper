# Writing the PFLOTRAN engine input for an ATS–EcoSIM case

Reference examples: `cases/mancos_weathering_column/data/mancos-pflotran.in` (+ `-surface.in`, `.dat`) and the
inputs of `ats-regression-tests/07_reactive_transport/data` they were built from (`calcite-pflotran.in`,
`denitrification-pflotran.in`, `amanzi_benchmark-ion_exchange-pflotran.in`). The Mancos files run in the geochemistry build
(30 days); each construct below says where it comes from.

## Shape of the file

The Alquimia engine input holds only `CHEMISTRY ... END` and `CONSTRAINT name ... END` blocks (no grid, flow or
regions): the conditions are named constraints that ATS refers to.

```
CHEMISTRY
  PRIMARY_SPECIES               # EcoSIM's 17 slots first, in order, then the geochemical species
  DECOUPLED_EQUILIBRIUM_REACTIONS   # species the database holds as redox-coupled secondary species
  SECONDARY_SPECIES
  PASSIVE_GAS_SPECIES           # only for constraints (G CO2(g)); no gas exchange happens in ATS
  MINERALS / MINERAL_KINETICS
  SORPTION / ION_EXCHANGE_RXN
  DATABASE ./x.dat
  LOG_FORMULATION / ACTIVITY_COEFFICIENTS TIMESTEP / OUTPUT All TOTAL FREE_ION / MAX_RESIDUAL_TOLERANCE
END
```
Comments: whole lines starting with `#`; a trailing `!` comment appears only after numbers (as in the ion-exchange
input). Do not put a comment after a species name.

## Species

- `HCO3-` stands for EcoSIM's "CO2" (total dissolved inorganic carbon: conservation and calcite dissolution need the
  total). Other slots keep their own species: `CH4(aq) O2(aq) N2(aq) N2O(aq) H2(aq) Ar(aq) NH3(aq) NH4+ NO3- NO2-
  HPO4-- H2PO4- DOM1 DON DOP Acetate-`. `DOM1` is mol of carbon (EcoSIM's DOC in C equivalents; in the nitrate examples
  it is a 1-carbon substance despite the database's mass). Check the order with the checker [`ENG-011`].
- A species that the database lists only as a secondary species (here `CH4(aq)`, `N2(aq)`, `NH4+`, `H2PO4-`) may be a
  primary species if it is in `DECOUPLED_EQUILIBRIUM_REACTIONS`, as `N2(aq)` is in the regression's denitrification
  inputs [`DB-002`]. Decouple the redox species that EcoSIM or kinetics own (`O2(aq) NO3- NO2- ...`); do not decouple `H+`
  or `HCO3-`, whose speciation you want.
- Dissolved organic N and P have no database entry: add primary lines like the database's own dummy entries
  (`'DON' 3.0 0.0 14.0067`).
- Every `SECONDARY_SPECIES`, gas and mineral must be defined in the database in terms of the declared primary species
  (and `H2O`) [`DB-004..008`]; the checker lists the offenders.

## Database

Copy entries unchanged from a published database (the Hanford database of the regression tests) together with the
species their reactions name; write only what must be new (dummy species, an irreversible pseudo-mineral) and say so.
The format is the source file's: header line, five sections each ended by a `'null'` line, no comment lines.
`500.` in a log K column means "no data at that temperature": entries with 500 at 0-60 C cannot be used with
`temperature key` [`DB-010`]. A pseudo-mineral such as `Pyrite_ox` (FeS2 + 3.75 O2(aq) + 0.5 H2O = Fe+++ + 2 SO4-- + H+)
gets log K 100 at every temperature to make it irreversible; that is a modelling device, not a constant.
`DATABASE ./x.dat` resolved against the input file's folder in the regression layout (confirm on the first run).

## Constraints

One `CONSTRAINT` per condition the ATS input names (zone initial conditions, rain). Each lists **every** primary species
[`ENG-030`] as `species value type [mineral]`: `T` total (mol/L), `P` pH (for `H+`), `M mineral` equilibrium with a mineral
that is in `MINERALS` [`ENG-032`], `G gas` equilibrium with a passive gas (`HCO3- 4.15d-4 G CO2(g)` is pCO2 in atm),
`Z` charge balance. Fixing pH with `P` avoids a coupled charge-balance solve and is the robust choice for a first run.
**Start in equilibrium with the minerals**: with arbitrary totals the first hours dissolved 17 % of the calcite and grew gypsum
55-fold. What converged (PFLOTRAN): pH `P`, Ca total, `Mg++ M Dolomite`, `SO4-- M Gypsum`, `HCO3- M Calcite` (values are initial
guesses). What did not: `Ca++ M Gypsum` together with `HCO3- M Calcite` ("excessive iteration count"). The initial total H+ comes out
negative in carbonate water; transport zeroes negative totals (feasibility note C13).
`MINERALS` lists volume fraction and specific surface area (m2 m-3 bulk) of every mineral; a mineral with surface area 0
cannot precipitate, so seed precipitating minerals with a small value. Initial concentrations of the EcoSIM species
move here from the XML (mol/L = mole fraction x 55.5).

## Minerals and kinetics

`MINERAL_KINETICS` blocks of `PREFACTOR` mechanisms: `RATE_CONSTANT` negative means log10 (units mol m-2 s-1 by the
regression inputs; confirm for your PFLOTRAN), `PREFACTOR_SPECIES x` with optional `ALPHA` for the exponent. The calcite
mechanisms are the regression input's; other rate constants are order-of-magnitude values to replace
(see design-geochemistry-microbe-network for the sources and what each omits). The rate is multiplied by the specific surface
area of the state: a mineral's reactivity is as much its surface area as its rate constant.

## Exchange

`SORPTION / ION_EXCHANGE_RXN / CEC x eq/m^3 / CATIONS` with selectivities relative to the reference cation. The ATS
`cation_exchange_capacity` field supplies the capacity per cell. The Amanzi benchmark selectivities are for a
generic clay; measure or take them from the literature for the clay of interest. Ammonium, potassium or protons on
the exchanger are not included here and would act on species EcoSIM also changes.

## Surface twin

The coupled surface/subsurface MPC needs chemistry on both domains with the same primary species. The surface input
repeats `PRIMARY_SPECIES`, `DECOUPLED...`, `SECONDARY_SPECIES`, gases and `DATABASE`, drops `MINERALS` and `SORPTION`, and has
constraints for the surface initial state and for rain. Generate both from one source to keep the lists identical.
