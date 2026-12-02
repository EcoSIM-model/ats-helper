# microbe_bgc_hillslope: the EcoSIM microbe model on the Mancos hillslope, biogeochemistry only

The hillslope of [`cases/mancos_weathering_hillslope`](../mancos_weathering_hillslope/README.md) with **only EcoSIM's own
biogeochemistry**: no Alquimia, no PFLOTRAN, no minerals, no ion exchange, no pH chemistry. The transported species are the 17 tracers of
the EcoSIM coupling (8 gases, 5 nutrients, 4 dissolved organics, in the order of `ATSTracerMapMod`), with the names and initial values of
[`cases/microbe_bgc_column`](../microbe_bgc_column), so it runs on any build of the merged sources (no geochemistry build needed).

| file | what it is |
|---|---|
| `microbe_bgc_hillslope.xml` | the input: 729 days of the hourly Taylor River forcing (snowmelt included), prescribed phenology, microbe model with 8 heterotrophic and 6 autotrophic guilds |
| `data/hillslope2.exo` | the mesh: 1000 m long, 5 % slope (surface from 50 m to 0 m), 100 columns of 10 m, 18 layers each (the top 8 add up to 1.99 m, then ten of 2 m: 22 m deep), 1 m wide |
| `data/daymet_TaylorRiverCO_hourly.h5` | the forcing (identical to the file of the Mancos cases) |

The EcoSIM trait file is read from `../../repos/ecosim/input_data/`, as in the other cases.

## What differs from the Mancos hillslope input

`microbe_bgc_hillslope.xml` is `mancos_hillslope_no_chemistry.xml` with these changes (nothing else):

- the 8 geochemical species (H+, Ca++, Mg++, Na+, K+, SO4--, Fe+++, Cl-) are gone: 17 transported species, 17 EcoSIM source fields
  (`number of mole fraction components` 17), the proton source and its observation are gone;
- species names are EcoSIM's (`CO2`, `CH4`, `O2`, ..., `acetate`), not the engine's (`HCO3-`, `CH4(aq)`, ...); the initial values of the subsurface
  species are those of the microbe column (CO2 1.8e-5, ..., acetate 1.8e-8 mole fraction, uniform), and the surface water starts without solutes;
- `default pH [-]` = 7.0 is the pH EcoSIM sees in every cell (there is nothing to compute it): the microbe model reads it for the maintenance
  respiration factor and for nitrous acid;
- the hydrology (the three weathering zones, van Genuchten parameters, flow, seepage face, energy) is unchanged: the zones are regions of the
  input that now only carry hydraulic properties;
- the observations: the hourly domain integrals of the sources (`bgc_sources.dat`, 17 species) as before, and a new file
  `bgc_sources_by_region.dat` with the hourly integrals of the sources of CO2, O2, N2, N2O, NO3 and NO2 by weathering zone (3 regions) and by
  200 m segment of the slope (5 boxes added to the `regions` list), the exact record behind the report's regional figures (the daily
  snapshots of the cell fields miss a large part of the production).

## Running it

Serial, in a Docker build volume of the merged sources (the one with EcoSIM `747977d6`, `ats-helper-build-merged-geochem-amd64`, works; so does any
build that runs `cases/mancos_weathering_hillslope/mancos_hillslope_no_chemistry.xml`). With the repository mounted read-only and the run folder over
the case folder:

```bash
H=$PWD; R=$H/cases/microbe_bgc_hillslope/pairs/729d            # pairs/ is not tracked by git
mkdir -p $R && cp -r cases/microbe_bgc_hillslope/data cases/microbe_bgc_hillslope/microbe_bgc_hillslope.xml $R/
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
  -v ats-helper-build-merged-geochem-amd64:/ats-build:ro -v $H/docker:/ats-helper/docker:ro \
  -v $H:/scratch/x:ro -v $R:/scratch/x/cases/microbe_bgc_hillslope -w /scratch/x/cases/microbe_bgc_hillslope \
  ats-helper-ubuntu:24.04 bash -c "source /ats-helper/docker/ats-env.sh; mpiexec -n 1 ats --xml_file=microbe_bgc_hillslope.xml 2>&1 \
    | grep -a -v -E '^ (L,NY|NY )|^rewriting existing HDF5' | awk 'NR<=3000 || /Cycle =|EcoSIM|wallclock|ENDRUN|Failed|failed/' > run.log"
python3 tools/ats_microbe_report.py $R                      # docs/reports/729d_ats/report.html (use --name to rename)
```

- **Cost:** about 3 hours of wall clock serially for 729 days, about 6 GB of visualization output (the biomass fields dominate). The log is filtered
  because the flow solvers print several MB per simulated day.
- **Parallel:** `mpiexec -n 8 ats ...` works with the EcoSIM PK changes of [`docs/ecosim-pk-clock-and-parallel.md`](../../docs/ecosim-pk-clock-and-parallel.md) (the committed ATS `7a9a55e7` deadlocks for N >= 2:
  it ran EcoSIM one rank at a time, and a collective evaluator update inside that section hung the other ranks). With them 729 days take 25 min on 8 ranks (8185 s serially, 5.5x) and agree with
  the serial run to 1e-4 in the whole-slope totals. Rank counts above the number of columns (100) were not tried.
- **No spin-up:** the initial pressure is the hillslope template's nearly flat water table that meets the outlet, so the upper slope starts deeply
  unsaturated and the microbes start from EcoSIM's own initial biomass and organic matter. The first weeks adjust to that state; nothing here is calibrated.

## What was run

`microbe_bgc_hillslope.xml`, 729 days, serial, merged build (EcoSIM `747977d6`): exit 0 after 8,185 s, 1800 cells, 17 species, 5.5 GB of visualization output; all fields finite,
biomass never negative. Report: `docs/reports/microbe_bgc_hillslope_729d/report.html`. What it shows, as a guide to reading the model and not as a result to quote:

- dissolved O2 is below 0.01 g O2 m-3 in every cell of the top 2 m from day 1 on (no gas phase), so most respiration is not aerobic;
- net CO2-C 2,837 g C m-2 over the run, 87 % of it from the top 2 m, with a burst in the thaw (about days 160-230, up to about 50 g C m-2 d-1) and almost nothing after about day 300; the outlet
  segment releases 13 % less per m2 than the top segment; heterotroph carbon rises from 1,491 to 3,564 g C m-2 (day 210) and falls to 760;
- net N2 + N2O only 6.5 g N m-2, 92 % of it in the first 30 days while the initial nitrate lasts;
- 27-61 % (by segment) of the CO2 EcoSIM produced left the subsurface through the surface and the outlet, more at the outlet end; DOC, DON, DOP, acetate and H2 have sinks far above their stocks, so
  the transport solver's non-negativity floor adds mass for them (the report flags it), as in the microbe column.

## Clock

With the EcoSIM PK of [`docs/ecosim-pk-clock-and-parallel.md`](../../docs/ecosim-pk-clock-and-parallel.md) EcoSIM runs once per hour boundary and every step ends on one; this is the PK's default and the input has no parameter for it.
The report checks it from the log: all 17,496 runs of the 729-day run are 3600 s apart. A PK without it runs EcoSIM when 3600 s have passed since its last run, which skips hours whenever the steps do not end on the hour
(the hourly observations of this input hide that).

## Report

`python3 tools/ats_microbe_report.py RUN` recognizes a row of columns and writes the hillslope report: biomass of the functional groups along the slope,
respiration (net CO2) and denitrification (net N2 + N2O) resolved in space (maps, position-time plots, exact series by segment and zone), the transport of
the dissolved species and their budget by segment. See [`tools/README.md`](../../tools/README.md#microbe-report-ats-ecosim-only).
