---
name: design-geochemistry-microbe-network
description: Decide which reactions an Alquimia engine computes and which EcoSIM's microbes compute, and trace how the two networks exchange oxygen, carbon, nitrogen, phosphorus, acidity and pH so that no process is counted twice and no feedback is silently missing. Use when adding or reviewing a geochemical reaction network (weathering, redox, exchange, sorption) in an ATS–EcoSIM case, or when asking what the microbes and the minerals do to each other.
---

# Design the geochemistry–microbe reaction network

The result is a short written design for the case: a table of species and processes with an owner for each, the channels
between the two models and the ones that are missing, and the checks that would show a double count or a budget
leak. The mechanics of the input are in [add-alquimia-geochemistry](../add-alquimia-geochemistry/SKILL.md).
Background: [the feasibility note](../../../docs/alquimia-ecosim-feasibility.md).

1. **List what EcoSIM already does.** Read the source: in the ATS microbe path EcoSIM takes the 17 species from ATS
   each call, runs the microbial model, and returns net sources; its own inorganic soil chemistry is not called. Its
   microbes respire, mineralize, nitrify, denitrify, ferment and make methane on the soil organic matter it holds.
   Use [the ownership table](references/ownership-and-channels.md) for each species.
2. **Give every reaction one owner.** Abiotic mineral, aqueous and exchange reactions belong to the engine. Microbe-mediated
   reactions belong to EcoSIM; a PFLOTRAN `MICROBIAL_REACTION` on the same species would count them twice. A
   microbial process EcoSIM does not model (iron or sulfur oxidation, sulfate or iron reduction) needs an explicit
   decision: an abiotic proxy in the engine, stated as such, or a new EcoSIM channel. Do not let two models hold the
   same pool (soil organic carbon in EcoSIM or as an engine pseudo-mineral, not both).
3. **Walk the channels** in the table: for each species or quantity say whether it moves from EcoSIM to the engine,
   back, both, or not at all, and what that omission does (pH reaches EcoSIM's `PH_vr` from the engine and EcoSIM's charged sources become a total-H+ source, `- sum z S`: check
   that the engine's species names carry their charges (`NH4+`, `HPO4--`: the PK derives each charge from the trailing signs); a slot mapped to `HCO3-` needs that source or
   respiration CO2 adds alkalinity; slot 0 is dissolved CO2 in EcoSIM and total
   inorganic carbon in the engine; no gas phase: O2 and CO2 do not exchange with the atmosphere).
4. **Fix the species list** from the result: EcoSIM's 17 slots first, then the geochemical species the network
   needs, with the engine's name for each slot. For every added species ask whether EcoSIM also changes it.
5. **Choose the checks:** element budgets (C, N, S, Ca, Fe) over a run, from the sources EcoSIM returned, the engine's
   reaction rates (`mineral_reaction_rate`) and the boundary fluxes; the engine's O2 and EcoSIM's O2 sinks side by
   side; pH against the carbonate system. A mass that disappears at the interface or a species that is produced twice shows up there.
6. **Write the design** with each choice and its justification, the values that are placeholders, and the references
   for rate laws. The Mancos weathering network in
   [the reference](references/mancos-weathering-network.md) is a worked example, including what it leaves out.

Rate laws, mineral abundances, selectivity coefficients and pore-water compositions are scientific choices: ask the user
or cite a source, and mark anything else as a placeholder. Interactions that need new coupler fields are a job for
[extend-ats-ecosim-interface](../extend-ats-ecosim-interface/SKILL.md).
