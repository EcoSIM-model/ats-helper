# EcoSIM PK: an exact hourly clock, and EcoSIM concurrent across ranks

Changes to `src/pks/ecosim/EcoSIM_ATS_interface.{cc,hh}` of ATS (base `7a9a55e7`; see `git -C repos/amanzi/src/physics/ats show 9a0e9c1a`).
Committed in the ATS submodule on `agraus/ecosim_microbes` as `9a0e9c1a` (on `AndrewGraus/ats`). Built in a copy of the `ats-helper-build-merged-geochem-amd64` volume (`make install` in `/ats-build/build/amanzi`, as root); tested as below.

## 1. Exact hourly clock (on by default; `exact hourly clock` = false is for debugging only)

**Problem.** EcoSIM is an hourly model. The PK ran it when `S_->get_time() - last_ecosim_time >= 3600.0` and nothing else sets the PK's step (`get_dt()` returned the constant 3600 s; the coordinator
never calls `set_dt`). With adaptive steps that do not end on the hour the test fires late, `last_ecosim_time` is set to that late time (the schedule drifts off the hour grid) and hours are skipped. Runs with
hourly observation or visualization times are protected, because the time step manager ends steps on those times. Day and hour labels were truncated floating-point times.

**Change.** On by default; no input sets the parameter. With `exact hourly clock` = false the PK behaves as before.
- `get_dt()` returns `min(dt_, next hour boundary - t)`: steps end on the boundary (the coordinator takes the minimum over the PKs).
- The run is due when `floor((t + tol) / 3600) > hours done`, `hours done = round(last_ecosim_time / 3600)`; `last_ecosim_time` is then set to `hours x 3600` exactly. A checkpoint with a drifted value is rounded
  to its nearest hour. `tol` = parameter `clock tolerance [s]`, default 1e-3.
- Labels (year, day, hour) come from the integer. A step that crosses more than one boundary (a time step manager giving longer steps than `get_dt()`) is reported in the log, not hidden.
- **Consequence for locked references:** `cases/200day-adaptive` documents that it keeps the old clock and its input cannot carry the parameter, so it no longer reproduces with this PK (its pinned `case.json` sources are not affected by a local change). Its steps are prescribed, not hourly-aligned; reproducing it needs `exact hourly clock` = false.

**Tests** (one-column microbe case, 5 days, hourly events removed, `max timestep size [s]` 1500):

| | EcoSIM runs (120 expected) | gaps | runs off the hour |
|---|---|---|---|
| old clock | 96 | 4500 s (91 of them) | 87 |
| exact hourly clock | 120 | 3600 s | 0 |

Heterotroph carbon against the aligned reference: 1e-6 relative with the new clock, 4e-3 with the old. Steps already on the hour (the real hillslope input): old and new clock are bit-identical (470 fields), also with the parameter absent (default on, 472 fields, 1 and 4 ranks). `false` reproduces the old 96-run drift.
The microbe reports check the spacing from the log ("EcoSIM ran every hour").

## 2. EcoSIM concurrent across ranks

**Problem.** `Initialize()` and `Advance()` ran EcoSIM one rank at a time (`for k in ranks { MPI_Barrier; if (rank == k) ... }`), and `CopyToEcoSIM_process` / `CopyFromEcoSIM_process` held further barriers. Inside the section
the `ponded_depth` update reaches an EOS evaluator whose `MinValue` is an `MPI_Allgather`: the rank in the section waited there, the others in the barrier (deadlock for N >= 2; stack traces with gdb).
The loop had no reason to exist: EcoSIM keeps its state in Fortran module variables (one copy per process), has no MPI inside, and columns are independent.

**Change.** The loops and the four barriers are removed: every rank runs `InitializeSingleProcess` / `AdvanceSingleProcess` on its own columns at the same time. No evaluator pre-update is needed (tested without any):
the update inside the section is now reached by all ranks. Rule for later code: anything collective inside the section must be reached by every rank the same number of times.

**Tests** (hillslope, 100 columns x 18 layers, `mpiexec -n N`, 2 days unless said):
- N = 1, 2, 4, 8 run to the end, no hang; N = 1 is bit-identical to the build before the change.
- N = 4 and 8: bit-identical (472 fields) to the serialized build on the same partition.
- Against serial: 1e-8 (N = 2); 1e-2 in the worst field, relative to its maximum (N = 4, 8), the partition effect of the solvers, as before.
- 20 days, alone on the machine: 172 s (N = 1), 54 s (4), 40 s (8); the serialized build 125 to 132 s at 4 and 8.
- 729 days, N = 8: 1487 s against 8185 s serially. Whole-slope totals agree to 1e-4 (CO2 2837.3 vs 2837.1 g C m-2, N2 6.465 both, O2 -22.493 both), heterotroph carbon to 1.2e-4 at the end, the daily CO2 series to 0.05 % of
  its peak, all 17,496 EcoSIM runs 3600 s apart.

**Not done / limits.** Not run: more ranks than columns; restart on another rank count; the column case on 2 ranks fails earlier, in the MSTK mesh partition (a one-column Exodus mesh cannot be split), before EcoSIM.
The Fortran `write(*,*)` output of the ranks interleaves.
