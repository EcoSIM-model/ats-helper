# microbe_bgc_hillslope: the EcoSIM microbe model on the Mancos hillslope, biogeochemistry only

The hillslope of [`cases/mancos_weathering_hillslope`](../mancos_weathering_hillslope/README.md) with **only EcoSIM's own
biogeochemistry**: no Alquimia, no PFLOTRAN, no minerals, no ion exchange, no pH chemistry. The transported species are the 17 tracers of
the EcoSIM coupling (8 gases, 5 nutrients, 4 dissolved organics, in the order of `ATSTracerMapMod`), with the names and initial values of
[`cases/microbe_bgc_column`](../microbe_bgc_column), so it runs on any build of the merged sources (a geochemistry build is not needed, but the default one works and gives identical results).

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

On any build of the default sources (`./run_docker.sh --ubuntu --build-ats-ecosim`, volume `ats-helper-build-geochem-<arch>`; a build without geochemistry (`--no-geochemistry`, volume `ats-helper-build-<arch>`) gives identical results, and the build must be the EcoSIM PK with the
`exact hourly clock` and concurrent-rank changes, which the default sources `agraus/ecosim_microbes` have). With the repository mounted read-only and the run folder over the case folder:

```bash
H=$PWD; R=$H/cases/microbe_bgc_hillslope/pairs/729d            # pairs/ is not tracked by git
V=ats-helper-build-geochem-$(docker image inspect --format '{{.Architecture}}' ats-helper-ubuntu:24.04)
mkdir -p $R && cp -r cases/microbe_bgc_hillslope/data cases/microbe_bgc_hillslope/microbe_bgc_hillslope.xml $R/
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
  -v $V:/ats-build:ro -v $H/docker:/ats-helper/docker:ro \
  -v $H:/scratch/x:ro -v $R:/scratch/x/cases/microbe_bgc_hillslope -w /scratch/x/cases/microbe_bgc_hillslope \
  ats-helper-ubuntu:24.04 bash -c "source /ats-helper/docker/ats-env.sh; mpiexec -n 8 ats --xml_file=microbe_bgc_hillslope.xml 2>&1 \
    | grep -a -v -E '^ (L,NY|NY )|^rewriting existing HDF5' | awk 'NR<=3000 || /Cycle =|EcoSIM|wallclock|ENDRUN|Failed|failed/' > run.log"
python3 tools/ats_microbe_report.py $R                      # docs/reports/729d_ats/report.html (use --name to rename)
```

- **Cost:** 729 days take about 53 min on 8 ranks (3165 s; 8185 s serially in an earlier build) and about 6 GB of visualization output (the biomass fields dominate). The log is filtered
  because the flow solvers print several MB per simulated day. Use `mpiexec -n 1` for a serial run. Rank counts above the number of columns (100) were not tried.
- **Parallel:** EcoSIM runs concurrently on all ranks ([`docs/ecosim-pk-clock-and-parallel.md`](../../docs/ecosim-pk-clock-and-parallel.md)). Earlier PK versions (before ATS `9a0e9c1a`) deadlocked for N >= 2.
- **No spin-up:** the initial pressure is the hillslope template's nearly flat water table that meets the outlet, so the upper slope starts deeply
  unsaturated and the microbes start from EcoSIM's own initial biomass and organic matter. The first weeks adjust to that state; nothing here is calibrated.

## What was run

`microbe_bgc_hillslope.xml`, 729 days, 8 ranks, default-source build (EcoSIM `ecf7ec0a`, ATS `2cfa3747`, field capacity and wilting point from the ATS retention curve): exit 0 after 3165 s, 1800 cells, 17 species;
all 17,496 EcoSIM runs 3600 s apart. As a guide to reading the model and not as a result to quote:

- dissolved O2 is below 0.01 g O2 m-3 in every cell of the top 2 m by day 30 (no gas phase and no atmosphere exchange in the coupled transport), so most respiration is not aerobic;
- net CO2-C 361 g C m-2 over the run (266, 55 and 39 g C m-2 in the three weathering zones), almost the same in the five 200 m segments; heterotroph carbon goes from 4,990 to 1,284 g C m-2
  (the start-up biomass is spread over all 18 layers of the 22 m columns, so the start value is about 3.3 times that of the first serial run, which put it in the upper layers);
- net N2 + N2O 8.4 g N m-2, rising from 7.2 (top segment) to 10.2 (outlet segment);
- the daily snapshots of the cell fields give 1.01 (CO2), 0.72 (O2) and 0.96 (NO3) of the exact hourly totals: use the hourly records for budgets (the report does).

## Clock

With the EcoSIM PK of [`docs/ecosim-pk-clock-and-parallel.md`](../../docs/ecosim-pk-clock-and-parallel.md) EcoSIM runs once per hour boundary and every step ends on one; this is the PK's default and the input has no parameter for it.
The report checks it from the log: all 17,496 runs of the 729-day run are 3600 s apart. A PK without it runs EcoSIM when 3600 s have passed since its last run, which skips hours whenever the steps do not end on the hour
(the hourly observations of this input hide that).

## Report

`python3 tools/ats_microbe_report.py RUN` recognizes a row of columns and writes the hillslope report: biomass of the functional groups along the slope,
respiration (net CO2) and denitrification (net N2 + N2O) resolved in space (maps, position-time plots, exact series by segment and zone), the transport of
the dissolved species and their budget by segment. See [`tools/README.md`](../../tools/README.md#microbe-report-ats-ecosim-only).
