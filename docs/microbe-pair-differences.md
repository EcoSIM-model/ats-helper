# Why the coupled and standalone microbe runs differed, and what was changed

Written for whoever maintains the microbe pairs (`cases/microbe_bgc_box`, `cases/microbe_bgc_column`) and the ATS-EcoSIM
coupling. Measured on the merged build (ATS `agraus/ecosim_microbes`, EcoSIM `agraus/ecosim_microbes`).

## Causes found

| # | cause | kind | where | effect |
|---|---|---|---|---|
| 1 | The coupled start-up used the standalone's `CORGC` (kg C Mg-1) as g C Mg-1; the standalone converts it (`readimod.F90`, x1000) | bug | `ATSEcoSIMInitMod.F90` | SOC, litter seeds and microbes 1000 times too small (microbial C 0.5 against 143 g m-2) |
| 2 | The pair grid wrote `CORGN` and `CORGP` in kg-scale units; the standalone converts only `CORGC` | bug | `microbe.py` | standalone soil C:N about 6000, microbes N-starved, mineral N zero |
| 3 | The ATS initial concentrations were written in mol L-1 but ATS reads mole fractions | initial condition | the two microbe XMLs | dissolved gases, DOM and nutrients 55.5 times too high (O2 about 50 times supersaturated) |
| 4 | `a_CORGC/N/P` were never initialised: in a 19-layer column layers held 1e228 or 1.0 of organic matter and had no microbes | bug | `SharedDataMod.F90` | microbes only in the top layers of the column |
| 5 | The coupler leaves the bulk density, and at start-up the porosity and rock density, at zero, so layers had no soil mass when SOC, litter and microbes were made; `SetDeepSoil` also replaced the organic matter below `MaxNumRootLays + 1` (= 2) layers with 0.25 per layer | bug | `ATSEcoSIMInitMod.F90`, `SoilPhysParaMod.F90`, `EcoSIM_ATS_interface.cc` | smooth, layer-consistent initial pools |
| 6 | ATS transport has no diffusion, no gas phase and no atmosphere boundary; the standalone has all three | algorithm | inputs, `ATSTracerMapMod.F90` | dissolved O2 and CO2 diverge (ATS O2 falls to zero, never re-aerated) |

## Measured (box, g element m-2, day 0 -> day 30)

| | ATS before | ATS after | standalone after |
|---|---|---|---|
| microbial C | 0.48 -> 0.24 | 110 -> 55 | 161 -> 147 |
| NH4-N | 5.05 -> 4.96 | 0.09 -> 9.9 | 0 -> 36 |
| O2 (dissolved) | 289 -> 285 | 5.2 -> 0 | 0 -> 0 |

Column (19 layers, a year): the ATS to standalone ratio of the initial microbial C is 0.39-0.48 in every layer.

## Left open (not changed)

* **Soil mass.** ATS takes the bulk density from its rock density (2170 kg m-3 in the box), the standalone from EcoSIM's
  particle density (2660): 0.76 against 0.93 Mg m-3 in the box.
* **`FracSoiAsMicP_vr = POROS_vr`** in `ATSEcoSIMAdvanceMod.F90` makes the soil mass (`VLSoilMicPMass_vr`) the bulk density
  times the porosity times the volume; the standalone uses the volume. With this term set to 1 the box start-up reached
  127 g m-2 of microbial C against 161 in the standalone, the rest being the bulk density. It looks like a bug (the pore
  volume `VLMicP_vr` multiplies by the porosity once more), but it belongs to the coupling's water and mass accounting,
  so it was only measured, not changed.
* The gas and diffusion differences (6).
