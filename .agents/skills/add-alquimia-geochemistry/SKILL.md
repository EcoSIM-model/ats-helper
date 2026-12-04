---
name: add-alquimia-geochemistry
description: Add Alquimia (PFLOTRAN) geochemistry to an ATS–EcoSIM input - reactive-transport PK tree, engine input and database, the engine's species against EcoSIM's tracer slots, geochemical conditions, mineral and exchange state fields - and check it statically and with a chemistry-free control run. Use for coupling weathering, carbonate, sulfate, redox or exchange chemistry to the microbe model. Choosing what the engine computes and what EcoSIM computes belongs to design-geochemistry-microbe-network.
---

# Add Alquimia geochemistry to an ATS–EcoSIM case

Produce a runnable copy of an input with its engine files, the checks that were run, and the blockers that remain.
Background and evidence: [the feasibility note](../../../docs/alquimia-ecosim-feasibility.md); worked examples:
[`cases/mancos_weathering_column`](../../../cases/mancos_weathering_column/README.md) and
[`cases/mancos_weathering_hillslope`](../../../cases/mancos_weathering_hillslope/README.md).

1. **Check that the build can do it.** Select the environment as in
   [build-ats-ecosim](../build-ats-ecosim/SKILL.md) and run `ats --list_pks | grep -i alquimia`. Geochemistry is
   in the default build (`run_docker.sh --build-ats-ecosim`, volume `ats-helper-build-geochem-<arch>`); `--no-geochemistry` leaves it out. If the PK type is missing, say so
   and use [the build reference](references/build-and-source.md); it also describes the EcoSIM PK source change that
   reactive transport needs (`tools/ats_alquimia_check.py --ats-src` reports an unchanged source). Do not change model
   sources or the build script unless the user asked; report them as blockers instead.
2. **Start from an input that already runs on that build with the microbe model**, and run its chemistry-free
   version first. A bundled input may target another build (`cases/microbe_bgc_column` fails on the merged build until
   8 guilds, `semi-implicit surface heat exchange`, `surface-ecosim_source_linearized` and calendar day 0 are set). The
   Mancos `*_no_chemistry.xml` files are the template for that control.
3. **Fix the species before writing anything.** The transport species are the engine's primary species; the
   first 17 are EcoSIM's tracer slots in order. Decide with
   [design-geochemistry-microbe-network](../design-geochemistry-microbe-network/SKILL.md) which species are shared and
   which process owns each; ask the user for scientific choices (minerals, rate laws, zone chemistry) instead of
   inventing them, and label any value that is a placeholder.
4. **Write the engine input and its database** (surface twin included) as in
   [the engine reference](references/engine-input.md): species and decoupled species, minerals and kinetics,
   exchange, one constraint per initial or boundary condition, a database whose entries are copied, not invented.
5. **Edit the ATS input** as in [the coupling contract](references/coupling-contract.md): PK tree and PK lists,
   `chemistry alquimia` PKs, geochemical conditions in place of function initial conditions, sources by the engine's
   names, state fields of minerals and exchange sites, surface liquid properties, and the EcoSIM PK's pH and proton-source
   parameters (`default pH [-]`, `proton component`). Keep `subcycle {0, 0}`; keep
   diffusion off (it failed in the coupled control); leave `temperature key` out while the database has
   data only at 25 C.
6. **Check, then run in steps.**
   `python3 tools/ats_alquimia_check.py INPUT.xml` (add `--ats-src` for the PK source); fix every ERROR and read
   every WARN. Run the chemistry-free control for a few days. Only then run with chemistry for a few days and read
   PFLOTRAN's messages first. Compare a conserved quantity (total Ca, total S, total C plus sources) before and
   after, and look for negative concentrations, which operator splitting with EcoSIM can produce.
7. **Report** (the figures and tables: `python3 tools/ats_geochem_report.py RUN --nochem TWIN`, see tools/README.md) the build and revisions used, input and engine checksums, the species table (slot, engine name), what
   each process is owned by, checks and runs actually done with their length, and what is unvalidated. A parse or
   checker pass is not a chemistry validation; a short run is not a weathering result.

Do not enable microbial reactions in the engine for species EcoSIM's microbes change, do not edit EcoSIM Fortran or C++
to make a smoke test pass, and do not present placeholder rate constants or pore-water compositions as measurements.
For runtime failures use [diagnose-ats-ecosim-coupling](../diagnose-ats-ecosim-coupling/SKILL.md).
