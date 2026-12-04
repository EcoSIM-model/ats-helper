# mancos_weathering_column: bedrock weathering of Mancos Shale under the microbe model, one column

One 10 m column (50 cells of 0.2 m) with ATS-EcoSIM (prescribed phenology, microbe model) and Alquimia
(PFLOTRAN) in one input. It is a starting point for the coupling, **not a calibrated model**: it runs (30 days tried) on a build with geochemistry,
but the rates, mineral abundances and pore waters are placeholders. Read
[docs/alquimia-ecosim-feasibility.md](../../docs/alquimia-ecosim-feasibility.md) first: what the build needs and what the
coupling does not represent.

| file | what it is |
|---|---|
| `mancos_column.xml` | the coupled input: 729 days of the hourly Taylor River forcing (shared with `pft_tests`) |
| `mancos_column_no_chemistry.xml` | the same input with the geochemistry replaced by transport of the same 25 species: runs on a build **without** Alquimia, to check the EcoSIM side |
| `data/mancos-pflotran.in` | the engine input: species, minerals and kinetics, ion exchange, one condition per zone and for rain |
| `data/mancos-pflotran-surface.in` | its twin for the surface domain: same species, no minerals, no exchange |
| `data/mancos-pflotran.dat` | the database (below) |
| `data/daymet_TaylorRiverCO.h5` | the forcing of `cases/microbe_bgc_column` |

Run from this folder, with the EcoSIM trait file at `../../repos/ecosim/input_data/` (as in `cases/pft_tests`):

```bash
cd /ats-helper/cases/mancos_weathering_column
python3 ../../tools/ats_alquimia_check.py mancos_column.xml        # static checks, no model
ats --xml_file=mancos_column_no_chemistry.xml                      # EcoSIM side, any build of the merged sources
ats --xml_file=mancos_column.xml                                   # needs a geochemistry build (the default of ./run_docker.sh --build-ats-ecosim)
```

Do not run `tools/ats_pairs.py` on this folder: there is no standalone EcoSIM with Alquimia to pair with.

## The profile

| zone | depth | porosity | permeability (m2) | calcite / dolomite / gypsum / pyrite (volume fraction) | CEC (eq m-3) |
|---|---|---|---|---|---|
| soil | 0-1 m | 0.45 | 2e-13 | 0.02 / 0.005 / 0.001 / 0 | 400 |
| weathered shale | 1-4 m | 0.30 | 5e-14 | 0.05 / 0.02 / 0.01 / 0.002 | 600 |
| fresh shale | 4-10 m | 0.15 | 1e-15 | 0.10 / 0.04 / 1e-6 / 0.01 | 300 |

The pore water of each zone is a Ca-Mg-Na-SO4-HCO3 water of rising salinity at pH 7.8-8.0 (see the constraints in
the engine input); the numbers are illustrative, the order of magnitude of a calcareous, gypsiferous marine shale,
not measured Mancos values. Replace zone values with your own cores (the ATS input and the engine's constraints must
agree: the checker compares the species and the number of minerals, not the values).

## The network (data/mancos-pflotran.in)

Alquimia carries the abiotic reactions, EcoSIM the microbial ones.

| process | where | form |
|---|---|---|
| calcite and dolomite dissolution / precipitation | engine | transition-state rate with H+ and CO2(aq) prefactors (calcite: the regression's three-mechanism rate; dolomite: acid and neutral, illustrative) |
| gypsum dissolution / precipitation | engine | rate, log k -2.79 |
| oxidative pyrite weathering | engine | `Pyrite_ox`: FeS2 + 3.75 O2 + 0.5 H2O -> Fe+++ + 2 SO4-- + H+, irreversible (log K set to 100, not a thermodynamic constant), rate 10^-8.19 [O2]^0.5 (Williamson and Rimstidt form, without the pH term) |
| Fe(III) removal | engine | ferrihydrite precipitation (the database's constant) with Fe-hydroxy complexes |
| Ca/Mg/Na exchange | engine | the Amanzi ion-exchange benchmark's selectivities; the CEC comes from the state |
| aqueous speciation | engine | carbonate, sulfate, Fe(III) complexes |
| respiration, mineralization, nitrification, denitrification, methanogenesis | EcoSIM | through the sources of the first 17 species |
| silicate weathering, sulfate or iron reduction, rock-derived N and P, organic carbon of the rock | **not included** | see the skill design-geochemistry-microbe-network |

### The species list is the transport list

The first 17 primary species are EcoSIM's tracer slots in `ATSTracerMapMod` order; their engine names:
CO2 -> `HCO3-` (total dissolved inorganic carbon), CH4 -> `CH4(aq)`, O2 -> `O2(aq)`, N2 -> `N2(aq)`,
N2O -> `N2O(aq)`, H2 -> `H2(aq)`, Ar -> `Ar(aq)`, NH3 -> `NH3(aq)`, NH4 -> `NH4+`, NO3 -> `NO3-`, NO2 -> `NO2-`,
H1PO4 -> `HPO4--`, H2PO4 -> `H2PO4-`, DOC -> `DOM1` (mol C), DON -> `DON`, DOP -> `DOP`, acetate -> `Acetate-`.
Then `H+`, `Ca++`, `Mg++`, `Na+`, `K+`, `SO4--`, `Fe+++`, `Cl-`: 25 in all. The species that the Hanford database
holds only as secondary ones (CH4(aq), N2(aq), NH4+, H2PO4-) are made primary by `DECOUPLED_EQUILIBRIUM_REACTIONS`
as in the nitrate/denitrification examples of the regression tests; `DON` and `DOP` are dummy dissolved organic N and
P (like the database's own `DOM`).

### The database

`data/mancos-pflotran.dat` has the entries of `ats-regression-tests/07_reactive_transport/data/hanford-pflotran.dat`
(SHA-256 `14f9557a...30ce`) that the input needs and the species their reactions name, copied unchanged, plus three
entries written for this case: the primary species `DON` and `DOP` and the pseudo-mineral `Pyrite_ox`. Check any change
with `tools/ats_alquimia_check.py`.

## What differs from `cases/microbe_bgc_column`

- the EcoSIM source has one field per transported species (25; `number of mole fraction components` 25): with 17, `Transport_ATS` reads past the
  field values for the other species and they get garbage (feasibility note C2a);
- the transport block: `surface subsurface reactive transport` (chemistry coupler + transport coupler) inside the
  `fte` subcycling MPC with `subcycle {0, 0}`; its alias evaluators `@coupled_transport_next` are gone; the
  species names of the EcoSIM sources are the engine's; the function initial conditions of the transport PKs are gone
  (chemistry sets them from the engine's constraints);
- two `chemistry alquimia` PKs (hourly fixed step), a geochemical condition per zone, rain chemistry as a geochemical
  source of the surface transport (gross rain);
- state: porosity, permeability, rock density, van Genuchten parameters by zone; `mineral_volume_fractions`,
  `mineral_specific_surface_area`, `mineral_rate_constant` (zero: the rates are in the engine) and
  `cation_exchange_capacity` by zone; `surface-mass_density_liquid` and `surface-porosity` for the surface chemistry;
- the merged-build conventions the pairs tooling applies: 8 heterotrophic guilds, `semi-implicit surface heat exchange`,
  `surface-ecosim_source_linearized`, calendar day 0 (the forcing starts on 1 January), the trait file under `repos/`.

## What was run, and what to expect

**With chemistry** (`mancos_column.xml`, geochemistry build, ATS `36129c1d` plus the one-line PK change): 3 and 30 days, 720 hourly
cycles, no failed step, all concentrations finite and non-negative. Each zone starts in equilibrium with its calcite, dolomite
and gypsum (pH fixed, Ca total, sulfate, Mg and HCO3- by equilibrium): the first version, with arbitrary totals, dissolved 17 % of the
calcite in 3 days. After 30 days: pH 7.87 in the shale, 7.3 in the top cell (respiration CO2); O2 below 1e-14 mol/L everywhere (no gas
phase), so pyrite oxidation did not proceed; carbonate and gypsum changed by 1e-5 or less relative. EcoSIM produces about 0.03 mol/L
of DOC and 1e-3 mol/L of NH4+ in the thin top cell, which is EcoSIM's litter and mineralization, not geochemistry.

**With the pH channel and the proton source** (EcoSIM `agraus/ecosim_microbes` at `babb11de`, ATS `agraus/ecosim_microbes` at `7a9a55e7`, volume `ats-helper-build-geochem-ph-amd64`; the
numbers above are from the build before it, where EcoSIM's pH was 0): after 30 days the top cell is at pH 7.12 (7.26 before,
7.32 with the pH channel alone), its DIC 3.2e-3 mol/L (2.3e-3), the largest relative calcite change 3e-4 (3e-5): respiration CO2 and
acetate now acidify, as written in the network above. `PH_vr` follows the engine in time (day 3: top 7.45, shale 7.9). The
`Hplus_source` observation equals `- sum(charge x source)` of the other source observations to 4e-19. Total H+ is still clipped
at 0 by transport where it is negative (the deep shale cells start at -5.8e-6 mol/L; feasibility note C13). Attribution runs: delete
the `proton component` parameter for the pH channel alone; set `default pH [-]` to 1e-9 in the chemistry-free twin to reproduce the
earlier builds.

**Without chemistry** (`mancos_column_no_chemistry.xml`): 3 days (72 hourly cycles) on the merged build, and again on the geochemistry build: 25 transported
species, EcoSIM sources into the first 17 (the column integral in `bgc_sources.dat`: CO2 about +3e-7, O2 about -1e-7), exit 0.
Aqueous diffusion was tried and failed in the transport solve (see the feasibility note), so there is none.

Limits that matter for interpreting results: transport discards negative totals, which includes total H+ (alkalinity is dropped each
step, feasibility note C13); no gas phase (O2 reaches the front only with water, CO2 cannot degas), the
engine runs at 25 C (`temperature key` unset, see the feasibility note), EcoSIM's "CO2" is total
inorganic carbon here. pH and alkalinity: the engine's pH reaches EcoSIM and EcoSIM's charged sources give the engine a
total-H+ source (EcoSIM PK parameters `default pH [-]` and `proton component`; names from the transport state, charges derived from the names; needs the
EcoSIM build with the `ph` field). The rate constants and the zone chemistry are order-of-magnitude choices to be replaced.

## Engine iteration limit

`MAXIMUM_REACTION_ITERATIONS 120` is set in the CHEMISTRY block of both PFLOTRAN inputs. A species whose total is reset to the 1e-40 floor
(an EcoSIM sink larger than the pool in a cell) needs about ln(previous free ion / 1e-40) Newton iterations, one e-fold each; the default of 20 stopped
the 729-day run at day 97 ("Too many reaction cuts"), and cutting the time step does not help. With 120 the column and the hillslope both complete 729 days.
See `docs/reports/mancos_column_729d_notes.html`.

## Report notes

`report_notes.html` and `report_notes_729d.html` are the hand-written context of the two reports of this case (which build, which runs are compared, why the starting waters differ, known failures). They are inputs of
`python3 tools/ats_geochem_report.py RUN --nochem TWIN --notes cases/mancos_weathering_column/report_notes_729d.html --name mancos_column_729d`; the reports themselves are generated into `docs/reports/`, which git ignores.
