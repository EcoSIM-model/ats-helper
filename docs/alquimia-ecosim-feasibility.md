# Coupling Alquimia to ATS-EcoSIM: what works, what blocks, what to decide

Written for the people who maintain the ATS-EcoSIM coupling and want to add geochemistry (here: Mancos Shale bedrock
weathering) to the microbe model. Read together with [`cases/mancos_weathering_column`](../cases/mancos_weathering_column/README.md),
[`cases/mancos_weathering_hillslope`](../cases/mancos_weathering_hillslope/README.md) and the skills
[add-alquimia-geochemistry](../.agents/skills/add-alquimia-geochemistry/SKILL.md) and
[design-geochemistry-microbe-network](../.agents/skills/design-geochemistry-microbe-network/SKILL.md).

Sources read: Amanzi `f96df4bce`, ATS `36129c1d` (branch `agraus/ecosim_microbes`), EcoSIM `agraus/ecosim_microbes`
(the checkouts in `repos/`), and the Alquimia tests of `ats-regression-tests/07_reactive_transport`.

## Verdict

**Feasible, and demonstrated at the scale of a smoke test.** With a geochemistry build (now the default of `run_docker.sh --build-ats-ecosim`, 22 minutes on 8
cores) and the one-line PK change, the Mancos column ran 30 days and the hillslope 2 days with EcoSIM microbes, prescribed phenology
and Alquimia/PFLOTRAN in one input: no failed steps, no non-finite or negative concentrations, pH responding to respiration.
That is a test of the coupling, not of the chemistry: the rates and pore waters are placeholders and O2 is exhausted within
days (C5).

Alquimia and the EcoSIM PK meet at one field: the transported concentrations. ATS owns them, EcoSIM overwrites its own aqueous
concentrations from ATS at every call and returns only net source rates, so chemistry run before EcoSIM in the same step is seen
by the microbes, and the microbes' sources reach chemistry through transport at the next step. No process kernel had to be rewritten.

What does **not** come for free: the geochemical *state* the microbes respond to (pH) and the acid-base effect of what they do
(alkalinity) needed a channel each, now added (C7, C8: EcoSIM reads the engine's pH, and the PK turns EcoSIM's charged sources into
a total-H+ source). ATS transport still has no gas phase, and it still discards negative totals, which includes total H+ in
alkaline carbonate waters (C5, C13).

## Blockers

**B1. No build had Alquimia.** *Resolved: `run_docker.sh --geochemistry` (env `ATS_GEOCHEMISTRY=1` for `docker/build-ats-ecosim.sh`) builds it in its own volume; the build succeeded (PETSc, PFLOTRAN, CrunchTope, Alquimia linked with EcoSIM; no symbol clashes). The text below is the original finding.* `docker/build-ats-ecosim.sh:124` passes `--disable-geochemistry` (and the README's options
`--disable-petsc`); `ats --list_pks` of the Docker build and of the host install in `~/Work/code/ats_dev_dir` has the
`reactive transport` MPCs but no `chemistry alquimia`. Amanzi's `bootstrap.sh` makes geochemistry all-or-none (PETSc,
PFLOTRAN, CrunchTope, Alquimia). Needed: a build with `--enable-geochemistry` in its own volume (hours; PETSc is new).
Unknown until tried: whether EcoSIM's Fortran modules and PFLOTRAN's/CrunchTope's link into one executable without symbol
collisions, and whether the HDF5/NetCDF of the EcoSIM TPL and PETSc agree.

**B2. The EcoSIM PK asked for write access to `mole_fraction` under a fixed owner.** *Resolved: const read in the ATS checkout (uncommitted); the coupled runs pass the first EcoSIM copy-back. The text below is the original finding.*
`EcoSIM_ATS_interface.cc:1485`: `S_->GetPtrW<CompositeVector>(mole_fraction_key_, Tags::DEFAULT, "subsurface transport")`.
`MPCReactiveTransport` and `MPCCoupledReactiveTransport` set the primary-variable password of both transport PKs to their
own name (`mpc_coupled_reactivetransport.cc:76-79`), `Record::AssertOwnerOrDie` throws on any other name
(`state/data/Record.cc:131`), so the first EcoSIM copy-back would abort. There is no XML workaround (PK names are unique
keys of one list). The result is only used for `NumVectors()`: change it to a const `S_->Get<CompositeVector>(...)`.
`ats_alquimia_check.py` reports it (`SRC-002`) when it is given the source tree.

## Constraints that shape the input

**C1. The transport species are the engine's primary species.** `Transport_ATS::setChemEngine`
(`transport_ats_pk.cc:220-231`) overwrites `component names` with `GetPrimarySpeciesNames`; `Alquimia_PK` sizes
`total_component_concentration` the same way; the reactive MPC converts concentration and mole fraction component by
component. So the 17 EcoSIM species and the geochemical ones must be one list, defined in the engine input. A
`number of aqueous components` that disagrees with it is an error. Names in sources and conditions are the engine's names.

**C2. EcoSIM's mapping is positional and tolerant of more species.** `ATSTracerMapMod.F90` maps ATS component `k`
(0-based) to a fixed EcoSIM species for `k < 17` and ignores the rest (`if (num_components > k)`), so the engine's
first 17 primary species must be EcoSIM's slots in its order (CO2, CH4, O2, N2, N2O, H2, Ar, NH3, NH4, NO3, NO2, H1PO4,
H2PO4, DOC, DON, DOP, acetate); further species follow. The array strides are independent of the count
(`index = i + col*ncells + k*ncells*ncols`).

**C2a. The EcoSIM source needs one field per transported species.** `Transport_ATS` registers *every* species for a `field`
source term (`transport_ats_pk.cc:337-340`) and `AddSourceTerms_` reads `values[k]` for each of them
(`transport_ats_ti.cc`), but the function only supplies `number of fields` values. With 17 fields and 25 species, the other
species read past the end: in a run, species 19-25 reached 1e290 (the first control run only looked at species 1-17 and
missed it; it did not crash because nothing used them). Fix, in the input only: `number of mole fraction components` = the
number of species, one `field k info` for each (`subsurface_ecosim_mole_fraction_source.0..N-1`), all names in
`component names`. EcoSIM's Fortran array is zero beyond slot 17, so those sources are 0 (checked: species 18-25 stay
constant). The checker enforces it (`XML-011`, `XML-032`).
**Run-verified**, with the source-field rule of C2a. Slot 0 ("CO2") is mapped to total inorganic carbon (`HCO3-`), see C8.

**C3. Initial concentrations come from the engine.** The reactive MPC takes initial conditions from chemistry only
(`mpc_reactivetransport.cc`, "Only chemistry PK needs to set the IC"): the function ICs of the 17 species in the
microbe XML do not apply. They become constraints of the engine input (mol/L), one geochemical condition per region.

**C4. Subcycling and tags.** The microbe XML subcycles transport (`subcycle {0,1}`), which gives it the tags
`<pk>_current/next` and needs alias evaluators. `Alquimia_PK::Setup` requires saturation, porosity, liquid density
(and temperature) at the current tag. The regression test that combines a subcycling MPC with Alquimia
(`het_column_infiltration_alquimia_crunch_tracer.xml`) uses `subcycle {0,0}`; so do the new cases (no aliases).
If subcycling is wanted, alias those fields at `<reactive_transport>_current` (the checker lists them, `PK-001`).

**C5. No diffusion, no gas phase, no atmospheric boundary.** (30-day run: O2 is below 1e-14 mol/L everywhere, pyrite oxidation is nil, the top cell's pH is 7.3.) Run result: with the regression's diffusion settings the
transport solve of the EcoSIM-coupled control failed ("Maximum iterations are reached in solution of linear system"
with `error tolerance 1e-20` and 1e-10); with only the 17 EcoSIM species diffusing, the second cycle failed with
"Linear system is not SPD". The new cases therefore have no diffusion. O2 reaches the weathering front only with
infiltrating water, so oxidative weathering is supply-limited in a way a real profile (gas-phase O2) is not; CO2
cannot degas, so dissolved inorganic carbon and the carbonate system respond to respiration without a pCO2 ceiling.
Read the weathering results as the response to this idealization, not as rates.

**C6. Temperature.** `Alquimia_PK` ignores temperature unless `temperature key` is set (default empty,
`Alquimia_PK.cc:125-126`): the engine runs at the 25 C of its own input. With the key set, K is converted to C
(`copyToAlquimia`). Many Hanford-database entries have data only at 25 C (the value 500 marks "unavailable":
FeOH++, Fe(OH)2+, Fe(OH)3(aq), NaSO4-, Ferrihydrite in these cases), so a seasonally cold soil needs database
entries with 0 and 25 C data first (the checker warns, `DB-010`).

**C7. pH did not reach the microbes; EcoSIM's pH was 0 in coupled runs.** *Resolved by the pH channel (below); the confirmation
and the numbers are measured.* The only use of pH in the microbial code is the maintenance-respiration factor
`FPH = 1 + max(0, 0.25 (6.5 - pH))` (`MicrobMathFuncMod.F90:536,578`) and the nitrous acid of chemodenitrification,
`10^(-(pH-3))` (`MicBGCFGMod.F90:981`), both fed from `PH_vr` (`MicBGCAPI.F90:243`). `PH_vr` is allocated at 0
(`SoilBGCDataType.F90:211`) and was set only by the standalone grid-file reader (`readimod.F90`). **Run-time confirmation:**
the build before the change and the new build with `default pH [-]` of 1e-9 give the same EcoSIM sources to 1e-11 (3-day
chemistry-free column), so every earlier coupled run, with or without Alquimia, had pH 0: maintenance respiration x 2.6 and a
1 M nitrous-acid pool. With pH 7 the 3-day column integrals change by -9 % (CO2), -14 % (NH4+), +5 % (NO3-) and 0 to 0.3 %
(O2, DOC, CH4); other microbe cases of this repository are affected the same way.

*The pH channel.* The engine's `pH` auxiliary field (cell field `pH`, set by `Alquimia_PK`; it holds -999.9 until the engine's
first step) is read by the EcoSIM PK (`ph key`, default `pH`, subsurface domain) into a new per-cell `ph` matrix of
`EcoEnvironment`, in the same copy as the mole fractions. Values outside (0, 14] and runs with no such field take
`default pH [-]` (7.0, which is also what the pairs tooling gives the standalone). On the EcoSIM side `SetPHFromATS`
(`ATSTracerMapMod.F90`) writes it into `PH_vr` for the active layers, the litter layer (0) from the top cell, before `startsim`
(`StarteMod` reads `PH_vr`) and before every `MicrobeModel` call. The microbe model only: other runs keep their pH. The
C struct changed (ATS and EcoSIM must be built together, `ecosim_container_sizes()` guards the sizes). The microbe diagnostics
print `PH_vr(0:NL)` per column and cycle.

**C8. Slots that do not match the geochemistry.**
- *DIC as "CO2".* EcoSIM treats slot 0 as dissolved CO2 gas; the engine's total inorganic carbon is mostly HCO3- above
  pH 6.4. Respiration CO2 enters as one mole of DIC per mole (conservative and what calcite dissolution needs) but
  EcoSIM sees a dissolved-CO2 concentration that is too high; passing the free CO2(aq) (auxiliary data
  `primary_free_ion_concentration` is for primaries only; the secondary `CO2(aq)` needs
  `secondary_free_ion_concentration`) would be the refinement.
- *Proton (alkalinity) source.* *Resolved in the PK, no new interface field.* EcoSIM returns no H+ source, but every process
  of EcoSIM is neutral as a whole, so with `z_k` the charge of the engine species that receives source `S_k`, the source of
  total H+ is `- sum_k z_k S_k`. It reproduces the textbook values: mineralization of N (NH4+ +1) -1, i.e. +1 alkalinity;
  nitrification +2 acid; ammonium uptake +1; denitrification -1; methanogenesis 0; and **respiration CO2 entering as the
  engine's `HCO3-` (charge -1): +1 acid per C**. The last one matters: in the HCO3-/H+ basis alkalinity is `T_C - T_H` and
  `CO2(aq) = HCO3- + H+ - H2O`, so a carbon source without the proton adds one equivalent of alkalinity per mole (the previous
  coupling) instead of staying neutral. The EcoSIM PK takes one parameter, `proton component`. In `Initialize()` it reads the component names
  from the transport state (the `mole_fraction` record's subfield names, which transport sets from the engine's primary species)
  and derives each charge from its name (the run of `+` or `-` that ends it: `NH4+` +1, `HPO4--` -2, `NH3(aq)` 0); it computes
  the field in `CopyFromEcoSIM_process` after the column sources are in the multi-vector and before they are handed to transport.
  The checker compares every derived charge with the database (`PH-020`); the removed parameters `component names` and
  `component charges [-]` are errors (`PH-012`).
  Measured (30-day Mancos column, see below): the identity `H+ source = - sum z S` holds to 4e-19 at every one of the 721
  observations (scale 3e-6 mol/s). The 0.64 mol of H+ the column's microbes produce in 30 days is respiration CO2 +0.67,
  fermentation acetate +0.40, mineralization of N (NH4+) -0.38, nitrate -0.07, nitrite +0.01, phosphate +0.005 (mol); the
  acetate term is as large as the nitrogen one, so the acetate mapping matters (the slot's molar mass 59.04 g/mol assumes
  EcoSIM's acetate is in g of acetate; whether it is in g C was not checked).
- *`NH3` and `Ar`* are mapped but EcoSIM returns no source for them (`PackSourceFromEcoSIM`, `eid <= idg_NH3-1`).

**C9. Do not count a process twice.** EcoSIM's own inorganic soil chemistry is not called in the ATS microbe path
(`ATSEcoSIMAdvanceMod.F90:667-680`: concentrations in, `MicrobeModel`, sources out), so Alquimia does not compete with
it. PFLOTRAN `MICROBIAL_REACTION`s (as in the nitrate/denitrification examples) on EcoSIM's species would duplicate
the microbes' respiration and denitrification: keep them out (`MIC-001`). The same holds for soil organic carbon:
either EcoSIM's pools or an engine pseudo-mineral, not both.

**C10. Operator splitting.** Order is flow, then reactive transport (transport, concentration/mole-fraction
conversion, chemistry), then EcoSIM, every hour (the whole tree advances on EcoSIM's hourly step). The microbes and
the pyrite oxidation both consume O2 inside one step and cannot see each other's use; the engine rate goes to
zero with O2 (`[O2]^0.5`), EcoSIM's uptake is limited by what it was given, small negative values are the thing to
watch in the first runs.

**C11. Rain chemistry and the surface.** A reactive coupled MPC needs chemistry on both domains with the same species.
The surface engine input is a twin without minerals and exchange. Rain solutes enter as a geochemical source of
the surface transport PK with `water source key` = `surface-precipitation_rain` (always positive; a negative net
source such as evaporation would remove solutes at the rain concentration), so the input is gross rain; snow, canopy
interception and dry deposition are not represented.

**C12. PFLOTRAN specifics seen in the regression inputs, to confirm on the first run.** `DATABASE ./x.dat` in an
input under `data/` works from a different working directory there, so PFLOTRAN seems to resolve it against the input
file (CrunchFlow's `database ../data/x.dbs` is relative to the working directory). Mineral `RATE_CONSTANT` below zero is a
log10 value (the regression's calcite inputs); the units (mol m-2 s-1) should be confirmed for the PFLOTRAN version built.
`PREFACTOR_SPECIES` with `ALPHA` is used here but appears in no regression input.

**C13. Transport discards negative totals.** `Transport_ATS::InvertTccNew_` updates a component only where its conserved
quantity is `> 0` and sets it to 0 otherwise (`transport_ats_ti.cc:299,311,318`). Total H+ is `[CO2] + [H+] - [CO3--] - [OH-]` plus
the complexes that carry -1 H+ (CaCO3(aq), Fe hydroxy complexes): it is negative where alkalinity exceeds what the proton
reference level holds, about pH 8.3 and above for plain carbonate water and lower with Ca/Mg carbonate complexes. Measured:
(1) the **unmodified ATS regression test** `column_infiltration_alquimia_calcite` (CrunchTope) starts at +6.9e-5 mol/L, and from
day ~60 total H+ is negative (down to -4.7e-5 mol/L) in 1-4 of its 100 cells at pH 8.2-9.8, and those cells hold a conserved
quantity of exactly 0; (2) in the Mancos column the deep cells start at -5.8e-6 mol/L (45 of 50 cells) and are reset to 0 at the
first step; 3 of 31 daily snapshots of the old coupling and 8 of 31 with the proton source have negative cells. Acid-base is
therefore not conserved by transport wherever the water is alkaline, and base-producing processes (mineralization, nitrate
uptake, denitrification) are exactly the part of the proton source that is discarded when total H+ is below zero, so with the
proton source on, acidification is favoured. Not changed (decision of the user: later, as an opt-in per component; an
unconditional `!= 0` would also let ordinary tracers keep undershoots).

## What was run for the pH channel and the proton source

Builds: ATS `agraus/ecosim_microbes` at `7a9a55e7` (built from `45c59da6` plus the same edits, then uncommitted), EcoSIM `agraus/ecosim_microbes` at `babb11de` (not pushed), geochemistry volume
`ats-helper-build-geochem-ph-amd64`; the previous build (`ats-helper-build-geochem-amd64`) is the before. All serial.

| run | result |
|---|---|
| chemistry-free column, 3 d, new build | `PH_vr` = 7.00 in all layers incl. litter; H+ source identity to 4e-19 |
| same with `default pH` 1e-9 vs the previous build | same EcoSIM sources to 1e-11: the previous build had pH 0 |
| column with chemistry, 3 d and 30 d | all species finite, no negative total except the clipped H+; `PH_vr` follows the engine (first advance 7.80/7.90, day 3 top 7.45, shale 7.9) |
| 30 d, previous build / new, pH only / new, pH and proton | top-cell pH 7.26 / 7.32 / 7.12; top-cell DIC 2.3e-3 / 2.0e-3 / 3.2e-3 mol/L; largest relative calcite change 3e-5 / 3e-5 / 3e-4 |
| hillslope, 2 d (90 cycles of 100 columns), new | all finite, pH 7.49-7.87, `PH_vr` row per column and cycle |

Reading: the pH alone changes little (7.26 to 7.32: EcoSIM's respiration now follows the real pH, not 0); the proton source
is what makes respiration CO2 acidify (pH -0.2 in the top cells, calcite dissolution about 10 times larger in 30 days, the carbonate
reaction the weathering case is about). Not done: parallel runs, restart, runs of a year, the hillslope for more than 2 days,
any comparison with measurements, and a charge or alkalinity budget of the engine (the identity above is exact for the
sources; what the engine and the transport clip do with them is not budgeted).

## What to do next, in order

1. Decide C13 (transport and negative totals; the opt-in per component is drafted) with the ATS maintainers: with it open,
   alkalinity is dropped wherever total H+ is negative and the pH and mineral results are limited accordingly. Then
   push the EcoSIM (`babb11de`) and ATS (`7a9a55e7`) commits of the pH channel, both on `agraus/ecosim_microbes`.
2. Replace the placeholder zone chemistry, mineral abundances and rates with site data; the run showed that pore waters must
   be initialized in equilibrium with the minerals (the first version dissolved 17 % of the calcite in 3 days).
3. Address oxygen supply (C5), then lengthen the runs (year, parallel), then temperature (C6) and further minerals.
