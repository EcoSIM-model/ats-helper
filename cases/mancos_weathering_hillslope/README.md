# mancos_weathering_hillslope: the weathering case on a hillslope of 100 columns

The same coupling as [`cases/mancos_weathering_column`](../mancos_weathering_column/README.md) (read its README
and [docs/alquimia-ecosim-feasibility.md](../../docs/alquimia-ecosim-feasibility.md) first) on the hillslope mesh of
the `transport_revive_test` tests. Same status as the column: it runs (2 days tried), the chemistry is a placeholder.

| file | what it is |
|---|---|
| `mancos_hillslope.xml` | the coupled input, 729 days of the hourly Taylor River forcing (snowmelt included) |
| `mancos_hillslope_no_chemistry.xml` | the same with the geochemistry replaced by transport of the same 25 species, for a build without Alquimia |
| `data/hillslope2.exo` | the mesh: 1000 m long, 5 % slope (surface from 50 m to 0 m), 100 columns of 10 m, 18 layers each (the top 8 add up to 1.99 m, then ten of 2 m: 22 m deep), 1 m wide |
| `data/mancos-pflotran*.in`, `data/mancos-pflotran.dat`, `data/daymet_TaylorRiverCO.h5` | as in the column case (identical files) |

```bash
cd /ats-helper/cases/mancos_weathering_hillslope
python3 ../../tools/ats_alquimia_check.py mancos_hillslope.xml
ats --xml_file=mancos_hillslope_no_chemistry.xml                   # any build of the merged sources
mpiexec -n 4 ats --xml_file=mancos_hillslope.xml          # not tried in parallel
```

## What is specific to the hillslope

- **Weathering zones parallel to the surface**, by regions of the input: `below 2 m` and `below 6 m` are half-spaces of the
  plane z = 48 - 0.05 x (resp. 44 - 0.05 x); `soil` is the complement of the first, `weathered shale` the first minus the
  second, `fresh shale` the second. They assume this mesh's slope; with another mesh recompute the plane. The first
  eight layers (1.99 m) are the soil, so the 2 m depth coincides with a layer boundary.
- **Flow** is the hillslope template's: initial pressure of a nearly flat water table that meets the toe (the upper
  slope starts deeply unsaturated, a spin-up is needed for anything quantitative), no flow across the subsurface
  boundaries, seepage face on the surface at the outlet `x = 1000`. The surface observation region is a column near
  the middle of the slope.
- **Cost.** 1800 cells call PFLOTRAN every hour: 729 days is about 3.2e7 engine calls: about 3.2 h of wall clock serially (3.2 h with chemistry, 2.9 h without) on the merged build.
  Lengthen `end time` once a short run behaves.
- **Slope and aspect** of every surface cell reach EcoSIM from the mesh (see `cases/ert_hillslope/README.md`).
  Vegetation is one PFT (deciduous, LAI 1.0) everywhere; map PFTs per column with the skill
  configure-ats-ecosim-case.

## What was run

`mancos_hillslope.xml` (geochemistry build): 2 days (90 cycles, serial), 1800 cells, all fields finite, pH 7.6-7.9, O2 below 5e-7 mol/L
everywhere, calcite changed by about 2e-5 relative, only the gypsum seed more. `mancos_hillslope_no_chemistry.xml` ran 2 days (90 cycles; the first hours take smaller steps) on the merged build of this
repository, serial: 100 columns x 18 layers, 25 species, EcoSIM microbes and phenology, exit 0.
With the pH channel and the proton source (see the column README): 2 days again (90 cycles, 1800 cells), all fields finite, pH 7.49-7.87,
`PH_vr` printed per column and cycle. Lateral transport, the seepage face and the weathering-zone regions were not examined, and nothing was run longer than 2 days or in parallel.

## Engine iteration limit

`MAXIMUM_REACTION_ITERATIONS 120` is set in both PFLOTRAN inputs (see the column README); with it the chemistry run completes 729 days without a reaction cut.
Report: `docs/reports/mancos_hillslope_729d/report.html`.

## Report notes

`report_notes.html` and `report_notes_729d.html` are the hand-written context of the two reports of this case (which build, which runs are compared, why the starting waters differ, known failures). They are inputs of
`python3 tools/ats_geochem_report.py RUN --nochem TWIN --notes cases/mancos_weathering_hillslope/report_notes_729d.html --name mancos_hillslope_729d`; the reports themselves are generated into `docs/reports/`, which git ignores.
