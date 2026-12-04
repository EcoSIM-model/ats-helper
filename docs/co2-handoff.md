# Handoff: atmospheric CO2 is never set in the coupled ATS-EcoSIM path

Written for a Claude Code session on another system, where an ATS-EcoSIM build already has atmospheric CO2
implemented. This note has no access to that build, so every claim below was observed on the build where it was
written. Compare against your implementation, report differences, and do not apply the fix blindly.

## Context

The work compares ATS-coupled EcoSIM with standalone EcoSIM (prescribed phenology, "sp" mode) on identical
columns and forcing. The `pft_tests` case has 14 flat 1 m2 single-column pairs, one per plant type. The
comparison runs 729 days using `tools/ats_pairs.py pair|run|report` in the ats-helper repo.

## Symptom

Spring transpiration of the evergreen and grass columns is much lower in the coupled run than in the standalone
run. Deciduous and shrub columns match well. Part of the gap is a general offset from different subsurface flow
in the two models. The offset does not fully explain the evergreen/grass gap.

## Root cause (verified)

The coupled path never sets the canopy-air CO2 `CO2E_col`:

- The coupling already carries the value. C++ has an `atm_co2_` member, sent as `environment.atm_co2`.
  `ATSCPLMod.F90` has `atm_co2 = env%atm_co2`, and `SharedDataMod` holds `atm_co2`.
- The C++ read of the value from the PK parameter list is commented out (around lines 144-150 of
  `EcoSIM_ATS_interface.cc`).
- The Fortran assignment is commented out in `ATSEcoSIMAdvanceMod.F90`: `!CO2E_col(NY,NX) = atm_co2`
  (around line 198).

Consequence: with `CO2E` unset (zero), the CO2 gradient across the stomata is zero. The carboxylation rate is
then zero, so the minimum stomatal resistance is never lowered and stomata stay at cuticular resistance.
Transpiration is `EX*Ra/(Ra+Rs)`, so a large `Rs` suppresses it.

Evidence: a temporary test forcing CO2 = 340 ppm in the coupled path (not committed) removed the spring
shortfall for the evergreen and grass columns.

Why only some plant types are affected: in the PFT parameter file, chlorophyll (`CHL`) is the dominant
difference between matching and mismatching types, and `RUBP` is second. `VCMX` and `ETMX` are negligible.
Evergreens and grasses depend most on carboxylation to open stomata.

## How the standalone sets CO2 (what the coupled path should match)

- `ReadAtmosComposition` reads 12 monthly values per year from the GHG file but uses only month 1 (January) for
  the whole year. For example January 1981 is 340.19 ppm and January 1982 is 341.99 ppm.
- The namelist variable `atm_co2_fix` (default -100, meaning unused) overrides this with a constant when it is
  above 0.
- So the standalone has a step-wise annual value, not a time series within a year. To make the pair
  comparable, give both models one constant value (for example 340 ppm).

## Proposed fix (not applied anywhere yet)

1. In `EcoSIM_ATS_interface.cc`, restore reading the "atmospheric CO2" parameter from the PK list (with a
   default), and keep sending it as `environment.atm_co2` each hour.
2. In `ATSEcoSIMAdvanceMod.F90`, apply `CO2E_col(NY,NX) = atm_co2`. Check that `CO2EI_col` is also consistent
   where the standalone sets it from the same value.
3. In the pair tool, write one value into the ATS XML and set `atm_co2_fix` to the same value in the
   standalone namelist.

## Please check on your system

- Does your implementation set `CO2E_col` (and `CO2EI_col`) every step, in the right unit (ppm vs mol/mol)?
- Is the value a constant or time-varying? Time-varying CO2 in coupled mode against January-only standalone
  CO2 would reintroduce a small difference.
- After the fix, compare spring transpiration (days ~90-180) of the evergreen and grass columns against the
  standalone. It should rise close to the deciduous/shrub agreement.

## Not explained by this fix

Summer and fall differences remain. They come from soil water: the standalone soil dries much more in the top
layers, because the top layer cannot refill from below and ground evaporation is higher. Closed bottoms in
both models and a lateral-flow test did not explain it, and neither did the vertical conductance averaging
(an upwind test did not change it). Do not expect the CO2 fix to close the full-year ET gap. Check the full-year
transpiration totals before and after.
