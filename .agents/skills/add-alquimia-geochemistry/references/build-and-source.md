# Build with geochemistry, and the EcoSIM PK change

Checked against `docker/build-ats-ecosim.sh` and `bootstrap.sh` of Amanzi `f96df4bce`. Nothing here was built: the full
build takes hours and the committed one disables geochemistry. Treat it as the plan, and report each step's outcome.

## What is missing

- `docker/build-ats-ecosim.sh` passes `--disable-petsc` (line 122) and `--disable-geochemistry` (line 124). Check an existing
  build with `ats --list_pks | grep -i alquimia`; both the Docker build of this repository and the host install in
  `~/Work/code/ats_dev_dir` lack it. `reactive transport` and `surface subsurface reactive transport` are listed anyway:
  they are MPCs, the chemistry PK type is what is missing.
- `bootstrap.sh` makes geochemistry all-or-none: `--enable-geochemistry` turns on PETSc, PFLOTRAN, CrunchTope and Alquimia
  together (the lines that enforce it are at "check compatibility of geochemistry options").

## Build

`JOBS=8 ./run_docker.sh --build-ats-ecosim --geochemistry` (or `ATS_GEOCHEMISTRY=1` for `docker/build-ats-ecosim.sh` in a
container). The flag selects the volume `ats-helper-build-geochem-<arch>`, passes `--enable-geochemistry` instead of
`--disable-petsc --disable-geochemistry`, and ends by requiring `chemistry alquimia` in `ats --list_pks`. A volume
records its mode in `logs/build-geochemistry.txt`; the script refuses to mix modes. Not available with `--reproduce`
(the cases pin builds without geochemistry).

Expect long builds (PETSc, PFLOTRAN) and watch for: Fortran module or symbol clashes when EcoSIM's libraries and
PFLOTRAN's/CrunchTope's end up in one executable; HDF5/NetCDF versions that EcoSIM's TPL and PETSc both pull in; the
`ALQUIMIA_ENABLED` registration (`ats_registration_files.hh` includes `pks_chemistry_reg.hh` only then).
Verify: `ats --list_pks | grep -i alquimia`, `grep -i "pflotran\|alquimia\|petsc" /ats-build/logs/ats-libraries.txt`, then the
chemistry-free control of the case, then a chemistry run (the skill's step 6).

## The EcoSIM PK source change (made in the ATS checkout of this repository, uncommitted)

`src/pks/ecosim/EcoSIM_ATS_interface.cc` (line 1485 at ATS `36129c1d`), in `CopyFromEcoSIM_process`, was:

```cpp
Epetra_MultiVector& mole_fraction= *(S_->GetPtrW<CompositeVector>(mole_fraction_key_, Tags::DEFAULT, "subsurface transport")->ViewComponent("cell",false));
mole_fraction_num = mole_fraction.NumVectors();
```
Reactive-transport MPCs make themselves the owner of `mole_fraction` (`primary variable password`), and
`Record::AssertOwnerOrDie` throws for any other name. The variable is only used for `NumVectors()`: read it with
`S_->Get<CompositeVector>(mole_fraction_key_, Tags::DEFAULT).ViewComponent("cell", false)` instead. Rebuild EcoSIM's PK
library and rerun the chemistry-free control before the chemistry run. Other hard-coded owner names in that file:
`"subsurface energy"` for temperature (line 1503), which is the name of the energy PK in the bundled trees; keep that PK
name or change both. The checker's `SRC-002` no longer fires on the changed file.

## pH and alkalinity (EcoSIM PK and EcoSIM, both needed)

The engine's pH and the proton source need two changes that must be built together, because `EcoEnvironment` gained a
`ph` matrix (the C struct changed):

- ATS: `EcoSIM_ATS_interface.cc/.hh`, `data/EcoContainers.hh`, `data/EcoMemory.cc` (the PK reads the engine's `pH` field, the
  default pH, takes the component names from the transport state, derives the charges from the names and the proton source from `proton component`);
- EcoSIM: `f90src/ATSUtils/` (`EcoContainers.F90`, `ATSCPLMod.F90`, `SharedDataMod.F90`, `ATSTracerMapMod.F90`
  `SetPHFromATS`, and its calls in `ATSEcoSIMInitMod.F90` and `ATSEcoSIMAdvanceMod.F90`).

Without the EcoSIM side a new ATS fails the container-size guard; without it EcoSIM sees pH 0 (see the feasibility note, C7).
`docker/build-ats-ecosim.sh` builds only EcoSIM's **committed** HEAD and refuses a volume whose cached EcoSIM is another commit:
commit EcoSIM, then build into a volume of its own (`ATS_HELPER_BUILD_VOLUME=<name> ./run_docker.sh --build-ats-ecosim
--geochemistry`), which also keeps the earlier build as a before-and-after baseline.
