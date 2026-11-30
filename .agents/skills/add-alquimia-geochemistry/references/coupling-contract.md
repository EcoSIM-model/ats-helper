# The ATS–EcoSIM–Alquimia input contract

Checked against Amanzi `f96df4bce`, ATS `36129c1d` (`agraus/ecosim_microbes`), EcoSIM `agraus/ecosim_microbes`, and the
Alquimia inputs of `ats-regression-tests/07_reactive_transport`. Paths are relative to the ATS (`src/pks/...` of
`repos/amanzi/src/physics/ats`) or Amanzi (`repos/amanzi/src/pks/chemistry`) checkout. Recheck on other revisions.
`tools/ats_alquimia_check.py` tests most of what follows; its codes are given in brackets.

## Species

- The transport component list is the engine's primary-species list in the engine's order: `Transport_ATS::setChemEngine`
  replaces `component names`, `Alquimia_PK` sizes `total_component_concentration` the same way. Keep `component names`
  in the XML equal to it for readability [`XML-021`]; never set `number of aqueous components` to anything else
  [`XML-020`]. Surface and subsurface engine inputs need the same primary list [`ENG-003`].
- EcoSIM's map (`f90src/ATSUtils/ATSTracerMapMod.F90`) is positional for the first 17: CO2, CH4, O2, N2, N2O, H2, Ar,
  NH3, NH4, NO3, NO2, H1PO4, H2PO4, DOC, DON, DOP, acetate. Extra species after them are ignored by EcoSIM [`ENG-010..012`].
  Concentrations enter EcoSIM as mol/mol x liquid molar density x the slot's molar mass (g mol-1; DOC, DON, DOP in
  element equivalents), returned sources are mol m-3 s-1 per slot.
- EcoSIM PK: `number of mole fraction components` = the number of transported species (25 in the Mancos cases)
  [`XML-010/011`], not 17: `Transport_ATS` registers every species for a `field` source and reads one value per species from the
  fields, so a source with 17 fields makes it read past the end for the others (they become garbage, up to 1e290, without any error).
  EcoSIM fills the first 17 and the rest stay 0.
- pH and alkalinity (EcoSIM PK, needs the EcoSIM build with the `ph` field; see build-and-source.md): the engine's `pH`
  (the chemistry PK must list `pH` in `auxiliary data` [`PH-002`]) is read as `ph key` (default `pH`, subsurface domain) and
  reaches EcoSIM's `PH_vr`; `default pH [-]` (7.0) is used where it is unset [`PH-001`]. The proton source of the engine is
  `- sum z S` over EcoSIM's sources: give the EcoSIM PK `proton component` (`H+`) and nothing else. The component names are
  taken from the transport state (the engine's primary species, in its order) and each charge is derived from its name, the
  run of `+` or `-` that ends it (`NH4+` +1, `HPO4--` -2, `NH3(aq)` and `DOM1` 0); the checker compares every derived charge
  with the database [`PH-020`], so a species named against its charge is an error, and `component names` or
  `component charges [-]` left in the EcoSIM PK list are errors [`PH-012`], as is a proton component that is not an engine
  species [`PH-011`].
  Without `proton component` respiration CO2 entering as `HCO3-` adds alkalinity [`PH-030`]. Observe the derived field with
  `subsurface_ecosim_mole_fraction_source.<index of H+>`; it equals `- sum z S` exactly.

## PK tree

```xml
<ParameterList name="fte">                                   <!-- subcycling MPC, as in the microbe inputs -->
  <Parameter name="PK type" value="subcycling MPC"/>
  <ParameterList name="permafrost surface and subsurface"> ... </ParameterList>
  <ParameterList name="reactive transport">
    <Parameter name="PK type" value="surface subsurface reactive transport"/>
    <ParameterList name="chemistry coupler"><Parameter name="PK type" value="weak MPC"/>
      <ParameterList name="chemistry subsurface"><Parameter name="PK type" value="chemistry alquimia"/></ParameterList>
      <ParameterList name="chemistry surface"><Parameter name="PK type" value="chemistry alquimia"/></ParameterList></ParameterList>
    <ParameterList name="transport coupler"><Parameter name="PK type" value="surface subsurface transport"/>
      <ParameterList name="subsurface transport"><Parameter name="PK type" value="transport ATS"/></ParameterList>
      <ParameterList name="surface transport"><Parameter name="PK type" value="transport ATS"/></ParameterList></ParameterList>
  </ParameterList>
</ParameterList>
```
EcoSIM stays after `fte` in the top weak MPC [`PK-002`]. In `PKs`: `fte` has `PKs order` {permafrost..., reactive
transport} and `subcycle {0, 0}`; `reactive transport` has `PKs order` {chemistry coupler, transport coupler}. The
regression test that combines a subcycling MPC and Alquimia uses `{0, 0}`. With `{0, 1}` transport gets the tags
`<pk>_current/next`: the chemistry PK reads `saturation_liquid`, `porosity`, `mass_density_liquid` (and temperature) at
the current tag, so each needs an alias evaluator `name@reactive_transport_current` [`PK-001`]; untested.

## PKs

- `chemistry alquimia` (one per domain): `engine` `PFloTran`, `engine input file` (relative to the directory ATS is run
  from), `domain name`, `minerals`, `auxiliary data` ({pH, mineral_saturation_index, mineral_reaction_rate} for the
  subsurface, {pH} for the surface; names recognized by `Alquimia_PK.cc:177-209`), `initial conditions` ->
  `geochemical conditions` -> one list per condition, named as an engine constraint, with `regions` [`XML-051/052`],
  `timestep controller` fixed (1 h matches EcoSIM). Surface: `saturation liquid key` = `surface-ponded_depth`.
  `temperature key` is empty by default, so the engine runs at the temperature of its input; set it only when the
  database has data at the temperatures of the soil [`DB-010`].
- Initial concentrations of every transported species come from the engine's constraints. `initial conditions` of
  the transport PKs with a function are ignored under reactive transport [`XML-022`].
- Transport sources of EcoSIM: `source terms/component mass source/<name>` with `component names` = all engine species
  in order [`XML-031`], `spatial distribution method` `field`, `convert to field` true, `number of fields` = their number, and fields
  `subsurface_ecosim_mole_fraction_source.0..N-1` in order [`XML-030/032`]. Do not declare evaluators for these keys:
  the EcoSIM PK owns them.
- Rain or other solute inputs: `source terms/geochemical/<name>` on the surface transport PK: `regions`, `solutes`,
  `times`, `geochemical conditions` (one per time), `time functions`, `ats units [moles/m^3]`, and a `water source key`
  with `water source in meters` true. Use a non-negative water source (`surface-precipitation_rain`): the geochemical
  source multiplies the condition's concentration by the water source, so a negative net source removes solute at
  the rain concentration [`XML-040..042`].
- Leave diffusion out: with the regression's settings the EcoSIM-coupled transport solve failed (max iterations; with
  17 species diffusing, "Linear system is not SPD").

## State

- Mineral fields, per region: `mineral_volume_fractions`, `mineral_specific_surface_area`, `mineral_rate_constant`,
  each a composite function with `number of dofs` = number of engine minerals, in the engine's order [`ST-001/002`]. The
  engine's constraint sets the same values at initialization; keep both equal. Zero `mineral_rate_constant` when
  every rate is in the engine's `PREFACTOR` blocks (as in the calcite regression input).
- Ion exchange: `cation_exchange_capacity` per region in eq m-3 of bulk volume [`ST-003`].
- Surface chemistry needs `surface-mass_density_liquid` and `surface-porosity` (1.0) [`ST-010`]; the subsurface needs
  `mass_density_liquid`, `porosity`, `saturation_liquid` as the microbe inputs already have.
- Hydraulic properties by zone: `base_porosity`, `permeability`, `density_rock` as `independent variable` evaluators with one
  function per region, `compressible porosity model parameters` and `WRM parameters` one list per region.
- Header comments of the XML must not contain `--` (the Teuchos XML parser rejects it): write SO4(2-), not SO4--.

## Known failure signatures

| symptom | cause |
|---|---|
| `PK type "chemistry alquimia"` unknown | build without geochemistry |
| `Record "mole_fraction@" requested by "subsurface transport" but is owned by "reactive transport"` | the EcoSIM PK source line `GetPtrW(mole_fraction_key_, ..., "subsurface transport")` |
| `... cannot be created in State` for `subsurface_ecosim_mole_fraction_source.k` | an evaluator declared for it |
| species beyond slot 17 become 1e+200...1e+290 (or chemistry reports absurd "initial total" for them) | fewer source fields than transported species |
| `PH_vr(0:NL)` printed by EcoSIM is 0 | build without the pH channel (EcoSIM `PH_vr` is 0 unless something sets it), or `microbe model` false |
| `PH_vr` is 7.00 everywhere although chemistry runs | the PK found no `pH` field: `pH` missing from `auxiliary data` (`PH-002`) |
| `EcoSIM: proton component "X" is not one of the transported components` at start | the name is not an engine primary species |
| `EcoSIM: "component names" is no longer a parameter` | the removed `component names` or `component charges [-]` is still in the EcoSIM PK list |
| total H+ is exactly 0 after the first step | `Transport_ATS::InvertTccNew_` zeroes negative totals; total H+ is negative in carbonate water (feasibility note C13) |
| `Maximum number of reaction time step cuts`, "initial total" of 1e220 | bad values handed to chemistry by transport (see the rows above) |
| species in a source or condition not found | a name that is not the engine's (e.g. `CO2` for `HCO3-`) |
| EcoSIM concentrations nonsense for one nutrient | species order of the engine differs from the slot order |
| chemistry aborts at the first step on one cell | a constraint that PFLOTRAN cannot solve (charge balance, a mineral equilibrium without the mineral) |
| `TransportExplicit_PK solver failed` | diffusion enabled |
