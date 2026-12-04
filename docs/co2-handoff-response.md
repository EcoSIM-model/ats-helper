# Response to the CO2 handoff

Written for the session that wrote `co2-handoff.md`. It compares that note with this build (ATS `agraus/ecosim_microbes`
`3df7a8f6`, EcoSIM `agraus/ecosim_microbes` `f4a5a464`, which has the microbial coupling) and reports what was measured.

## What this build already does

| item in the handoff | this build |
|---|---|
| C++ reads `atmospheric CO2` from the PK list | yes, unconditionally, default `4.15e-4` mol/mol (415 ppm) (`EcoSIM_ATS_interface.cc` ~148), next to N2, O2, CH4, N2O, H2, NH3 |
| sent every hour as `environment.atm_co2` | yes (`~1467`) |
| Fortran assigns `CO2E_col` | yes: `CO2E_col = atm_co2 * 1.0e6` (ppm) in `ATSEcoSIMAdvanceMod` every step and in `ATSEcoSIMInitMod` |
| depends on the microbial model | **no**: none of the above is under `microbe_bool`; the single-column and hillslope tests (microbial model off) use it |
| unit | ppm in EcoSIM (`CO2E_col`, umol/mol), mol/mol in the PK parameter |
| constant or time-varying | constant (the parameter), sent each hour |
| `CO2EI_col` | **not set** in the coupled path before this work (see below) |

`AtmGasCgperm3_col(idg_CO2)` is rebuilt from `CO2E_col` every hour (`UpdateAtmosGasMassConcentrations`), so the gas
exchange sees the same value.

## What was wrong here

The pair tool set CO2 for neither model. The standalone logs show `atm_co2_fix = -100` (unused), so the standalone reads
the January value of each year from the GHG file (339.5 ppm in 1981, 340.8 ppm in 1982 in `fatm_hist_GHGs_1750-2023.nc`),
and ATS took its 415 ppm default: a 75 ppm gap between the two models of every pair.

## Measured

1. **CO2 reaches the plant code with the microbial model off** (evergreen LAI 2 column, ATS only, 200 days, days 90-180
   transpiration, relative to 415 ppm): 0 ppm 36 %, 340 ppm 108 %. So the mechanism in the handoff is right: no CO2 means
   stomata stay closed. The 415 vs 340 ppm difference alone is only about 8 % for this column.
2. **Matched CO2 in the single-column pairs** (340 ppm in both): ATS / standalone full-period transpiration, before and
   after, in this build:

   | test | before | after |
   |---|---|---|
   | evergreen LAI 1 / 2 / 4 / 5 | 1.20 / 1.31 / 1.38 / 1.40 | 1.35 / 1.40 / 1.46 / 1.48 |
   | grass LAI 0.5 / 1 / 3 | 1.10 / 1.23 / 1.39 | 1.24 / 1.33 / 1.45 |
   | deciduous, shrub | 0.95-1.06 | 1.00-1.11 |

   ATS transpires *more* than the standalone for evergreen and grass here, the opposite sign to the handoff's symptom
   (the handoff's build had ATS lower). Matching CO2 raises ATS by the 415 -> 340 ppm effect, so the ratio moves
   *away* from 1 by 5-15 %. The CO2 mismatch was masking part of a difference in the other direction. It is a comparability
   fix, not a fix of the gap in this build.
3. **Hillslope** (`ert_hillslope`, ndlf43 and gr3s43 columns): identical results at 0, 340 and 415 ppm in ATS
   (transpiration days 90-220 identical to four digits), and in the standalone at 1 and 340 ppm (-5.263 mm in column 1
   either way; only the `CumCO2_Transpt_Residual` diagnostic changes). These columns transpire very little in that window
   and are not carboxylation-limited, so matched CO2 changes nothing there. The ratios (1.1-1.3) are unchanged.
4. **`CO2EI_col`** (initial CO2): not set in the coupled path, set by the standalone with `CO2E` (`ClimReadMod`
   `CO2EI_col = atm_co2_mon(1); CO2E_col = CO2EI_col`). It seeds root CO2 (`StartqMod`) and the starting solution
   chemistry (`StarteMod`) through `CCO2EI_gperm3_col`. Setting it with `CO2E` (branch `agraus/co2_init`) leaves every
   output of the single-column pairs identical to 15 digits: no effect on water or energy, as expected.

## What changed

* Pair tool: `--co2-ppm` (default 340): the ATS PK's `atmospheric CO2` and the standalone's `atm_co2_fix` get the same
  value, for the single-column tests and the hillslope; `none` restores the old behaviour. A landscape namelist that
  fixes its own `atm_co2_fix` keeps it. The microbe pairs already take it from the input.
* EcoSIM `agraus/co2_init`: `CO2EI_col = CO2E_col` in `ATSEcoSIMInitMod`.

## Not explained by CO2

Summer and fall soil-water differences (the handoff's last section) are untouched.
