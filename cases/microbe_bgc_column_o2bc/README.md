# microbe_bgc_column_o2bc: the matched microbe column with an effective atmosphere-soil gas exchange (diagnostic)

The ATS side of the twin pair of [`cases/microbe_bgc_column`](../microbe_bgc_column) (19 layers over 10 m, prescribed phenology off, the 400/400 g/kg sand/silt, exchange
capacities and particle density of the standalone's grid file, the hourly Taylor River forcing, 729 days from 1 January 1980) **plus one change**: O2, CO2 and CH4 can
exchange with the atmosphere through the subsurface transport PK.

**Why.** In the coupled column dissolved O2 is exactly zero in the soil from day 1 to day 729, whatever the saturation (retention curves from van Genuchten alpha 2e-5 to 3.7e-4 Pa-1 were tried: the
top layer is unsaturated for most of the run and the biomass does not change). The 17 species are liquid-phase tracers; the transport PK has no gas diffusion and the input had no
transport boundary conditions, so nothing resupplies O2 (the standalone's gas transport, `TranspNoSaltMod`, does not run in the coupled path). The standalone's soil O2 is 10-15 g m-3 in dry spells,
fed by about 10,700 g O2 m-2 of atmosphere exchange in 729 days. This case tests whether giving the coupled soil an O2 supply closes the biomass difference.

## What is added to the matched ATS input (`microbe_bgc_column_o2bc.xml`, subsurface transport PK only)

| item | value |
|---|---|
| `boundary conditions / mole fraction / BC coupling` on region `surface` (the top face) | dissolved mole fractions: CO2 2.5e-7, CH4 4.8e-11, O2 4.5e-6 (the soil water starts at O2 4.5e-6; the atmospheric equilibrium at 25 C is 4.9e-6) |
| `molecular diffusivity [m^2 s^-1]` | O2 1.9e-4, CO2 5.8e-6, CH4 1.9e-4 (all other species: none) |
| `tortuosity [-]` | aqueous 1.0 |
| `diffusion` | finite-volume operator with `enforce boundary conditions` = true (the Dirichlet values then act on the diffusion solve) |

The diffusivities are not molecular. The PK multiplies the coefficient by the liquid water content, so it acts on the dissolved mole fraction; gas diffusion acts on the dissolved
concentration with D_air * tortuosity / beta * theta_g (beta = Ostwald solubility, O2 0.032, CO2 0.83, CH4 0.034). Each value is D_air * 0.3 / beta with theta_g / theta_l taken as 1.

**The sublist must be called `BC coupling`.** `MPCCoupledTransport` adds its own subsurface condition of that name on the same top face (the concentration of the surface water, which is zero for these species) unless one is
already there, and it ends up after any other in the list, so a condition under any other name is overridden when the values are populated. A first version of this case called it `atmosphere`: dissolved O2 stayed at 0
whatever the boundary value (4.5e-6 or 4.5 mol/mol gave the same profile, and a larger diffusivity only moved O2 to the top layers faster). With the name `BC coupling` the top five layers stay at 7.3-7.9 g O2 m-3 in a 3-day test.
Taking the name over also replaces the surface-water exchange of solutes at the top face for the listed species (CO2, CH4, O2) and leaves the other 14 species without a top-face condition (no diffusive exchange, no solute inflow with infiltration); the surface water of
this input holds no solutes, so nothing is lost here.

## What this is and is not

- ATS supports molecular diffusion of dissolved solutes with Dirichlet conditions (the regression test `10_seawater_intrusion/clement2004_test.xml` does it for one salt, on side faces). It does **not** support gas diffusion in the soil
  (`transport_ats_pk.cc`: "here was gas diffusion!"), and no ATS input uses diffusion this way. This is a stand-in.
- The coefficient is constant: it does not follow the air-filled fraction, so it supplies O2 also when the soil is saturated (days ~130-200, where real gas diffusion would stop), and it is
  too high or too low by a factor of theta_g / theta_l elsewhere. Read the outcome as "is oxygen supply the limiter?", not as a calibrated flux.
- A condition on the top face of a subsurface domain that is also coupled to a surface domain is not exercised by any ATS test: check the run (O2 profile, mass balance of the three gases) before trusting it.

## Running it

Run folders go under `pairs/` (not tracked), with an `ats/` folder as the working directory, `pair.json` and a `standalone` folder of the matched standalone run (from the twin pair of `cases/microbe_bgc_column`) beside it
so that the pair report tools can read it:

```bash
H=$PWD; C=cases/microbe_bgc_column_o2bc; R=$C/pairs/729d
mkdir -p $R/ats
cp cases/microbe_bgc_column/pairs/uniform_mesh.microbe_bgc_pheno_deciduous_year/pair.json $R/
ln -s $H/cases/microbe_bgc_column/pairs/uniform_mesh.microbe_bgc_pheno_deciduous_year/standalone $R/standalone
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp -v ats-helper-build-twin-amd64:/ats-build:ro -v $H/docker:/ats-helper/docker:ro \
  -v $H/$C:/scratch/cases/microbe_bgc_column_o2bc -v $H/cases/microbe_bgc_column/data:/scratch/cases/microbe_bgc_column/data:ro \
  -v $H/repos/ecosim/input_data:/scratch/repos/ecosim/input_data:ro -w /scratch/cases/microbe_bgc_column_o2bc/pairs/729d/ats \
  ats-helper-ubuntu:24.04 bash -c "source /ats-helper/docker/ats-env.sh; mpiexec -n 1 ats --xml_file=../../../microbe_bgc_column_o2bc.xml > out.log 2>&1"
```

The build must contain the EcoSIM and PK changes of the twin work (soil parameters as PK parameters, the initialization order fix): the volume `ats-helper-build-twin-amd64`. The matched standalone run is that of
`cases/microbe_bgc_column/pairs/uniform_mesh.microbe_bgc_pheno_deciduous_year/standalone`.
