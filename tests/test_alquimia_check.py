"""Tests of tools/ats_alquimia_check.py: the Mancos cases pass, and each contract it states is caught when broken.
Only the inputs of cases/mancos_weathering_* are read (copies are edited); no model is run."""
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import ats_alquimia_check as chk  # noqa: E402

COLUMN = ROOT / "cases" / "mancos_weathering_column"
HILL = ROOT / "cases" / "mancos_weathering_hillslope"
XML = "mancos_column.xml"


class Work(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        (self.tmp / "data").mkdir()
        for f in ("mancos-pflotran.in", "mancos-pflotran-surface.in", "mancos-pflotran.dat"):
            shutil.copy(COLUMN / "data" / f, self.tmp / "data" / f)
        shutil.copy(COLUMN / XML, self.tmp / XML)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def edit(self, rel, old, new, count=1):
        p = self.tmp / rel
        s = p.read_text()
        self.assertIn(old, s, f"{old!r} not in {rel}")
        p.write_text(s.replace(old, new, count))

    def run_check(self, **kw):
        return chk.check(self.tmp / XML, **kw)

    def codes(self, rep, level=None):
        return {i["code"] for i in rep.items if level is None or i["level"] == level}


class TestCases(unittest.TestCase):
    def test_column_and_hillslope_have_no_errors(self):
        for case, xml in ((COLUMN, "mancos_column.xml"), (HILL, "mancos_hillslope.xml")):
            rep = chk.check(case / xml)
            self.assertEqual([], rep.errors, f"{xml}: {rep.errors}")
            self.assertEqual([], [i for i in rep.items if i["level"] == "WARN"], f"{xml}")

    def test_ecosim_slots_are_mapped_in_order(self):
        rep = chk.check(COLUMN / "mancos_column.xml")
        text = " ".join(i["message"] for i in rep.items if i["code"] == "ENG-012")
        self.assertIn("CO2=HCO3-", text)
        self.assertIn("DOC=DOM1", text)
        self.assertIn("acetate=Acetate-", text)

    def test_control_inputs_have_nothing_to_check(self):
        for case, xml in ((COLUMN, "mancos_column_no_chemistry.xml"), (HILL, "mancos_hillslope_no_chemistry.xml")):
            rep = chk.check(case / xml)
            self.assertEqual({"XML-001"}, {i["code"] for i in rep.items})

    def test_hillslope_and_column_share_the_engine(self):
        for f in ("mancos-pflotran.in", "mancos-pflotran-surface.in", "mancos-pflotran.dat"):
            self.assertEqual((COLUMN / "data" / f).read_bytes(), (HILL / "data" / f).read_bytes(), f)

    def test_surface_and_subsurface_engines_have_the_same_primary_species(self):
        a = chk.parse_pflotran_input(COLUMN / "data" / "mancos-pflotran.in")
        b = chk.parse_pflotran_input(COLUMN / "data" / "mancos-pflotran-surface.in")
        self.assertEqual(a["primary"], b["primary"])
        self.assertEqual(25, len(a["primary"]))
        self.assertEqual([], b["minerals"])
        self.assertFalse(b["sorption"])
        self.assertTrue(a["sorption"])
        self.assertEqual(["Calcite", "Dolomite", "Gypsum", "Pyrite_ox", "Ferrihydrite"], a["minerals"])
        self.assertEqual(a["minerals"], a["kinetic_minerals"])
        self.assertEqual(["Ca++", "Na+", "Mg++"], a["exchange_cations"])

    def test_database_parser(self):
        db = chk.parse_database(COLUMN / "data" / "mancos-pflotran.dat")
        self.assertIn("DON", db["primary"])
        self.assertIn("N2(aq)", db["secondary"])          # secondary only: needs DECOUPLED_EQUILIBRIUM_REACTIONS
        self.assertNotIn("N2(aq)", db["primary"])
        self.assertEqual(["O2(aq)", "H2O", "Fe+++", "SO4--", "H+"], db["mineral"]["Pyrite_ox"][0]["reactants"])
        self.assertEqual(8, len(db["mineral"]["Calcite"][0]["logk"]))


class TestContracts(Work):
    def test_swapped_slots_are_caught(self):
        # the engine puts NO3- before NH4+: EcoSIM's slot 8 (NH4) would receive nitrate
        for f in ("mancos-pflotran.in", "mancos-pflotran-surface.in"):
            self.edit(f"data/{f}", "    NH4+\n    NO3-\n", "    NO3-\n    NH4+\n")
        rep = self.run_check()
        self.assertIn("ENG-011", self.codes(rep, "WARN"))
        self.assertIn("XML-031", self.codes(rep, "ERROR"))       # the EcoSIM source names no longer match the slots

    def test_surface_and_subsurface_lists_must_agree(self):
        self.edit("data/mancos-pflotran-surface.in", "    Cl-\n  /\n  DECOUPLED", "    Cl-\n    Br-\n  /\n  DECOUPLED")
        self.assertIn("ENG-003", self.codes(self.run_check(), "ERROR"))

    def test_fewer_than_17_species(self):
        # only 16 primary species: EcoSIM's tracer map needs its 17 slots first
        for f in ("mancos-pflotran.in", "mancos-pflotran-surface.in"):
            self.edit(f"data/{f}", "    Acetate-\n    H+\n    Ca++\n    Mg++\n    Na+\n    K+\n    SO4--\n    Fe+++\n    Cl-\n  /\n  DECOUPLED", "  /\n  DECOUPLED")
        self.assertIn("ENG-010", self.codes(self.run_check(), "ERROR"))

    def test_primary_species_that_is_secondary_in_the_database_needs_decoupling(self):
        for f in ("mancos-pflotran.in", "mancos-pflotran-surface.in"):
            self.edit(f"data/{f}", "    N2(aq)\n    N2O(aq)\n    H2(aq)\n    NH4+\n", "    N2O(aq)\n    H2(aq)\n    NH4+\n")
        self.assertIn("DB-002", self.codes(self.run_check(), "ERROR"))

    def test_species_missing_from_the_database(self):
        p = self.tmp / "data" / "mancos-pflotran.dat"
        s = "\n".join(l for l in p.read_text().split("\n") if not l.startswith("'DON'"))
        p.write_text(s)
        self.assertIn("DB-003", self.codes(self.run_check(), "ERROR"))

    def test_secondary_species_written_in_species_the_input_lacks(self):
        # CaSO4(aq) is written in Ca++ and SO4--; take SO4-- out of the primary species' reach by renaming the reactant
        p = self.tmp / "data" / "mancos-pflotran.dat"
        s = p.read_text().replace("'CaSO4(aq)' 2 1.0000 'Ca++' 1.0000 'SO4--'", "'CaSO4(aq)' 2 1.0000 'Ca++' 1.0000 'Br-'")
        p.write_text(s)
        self.assertIn("DB-005", self.codes(self.run_check(), "ERROR"))

    def test_constraint_missing_a_species(self):
        self.edit("data/mancos-pflotran.in", "    K+         2.00d-04   T\n", "", 1)
        self.assertIn("ENG-030", self.codes(self.run_check(), "ERROR"))

    def test_unknown_geochemical_condition(self):
        self.edit(XML, 'name="weathered_initial"', 'name="weathered_start"')
        self.assertIn("XML-051", self.codes(self.run_check(), "ERROR"))

    def test_condition_of_the_rain_source_must_exist(self):
        self.edit(XML, "{rain, rain}", "{snow, snow}")
        self.assertIn("XML-040", self.codes(self.run_check(), "ERROR"))

    def test_mineral_field_with_the_wrong_number_of_dofs(self):
        s = (self.tmp / XML).read_text()
        i = s.index('name="mineral_volume_fractions"')
        j = s.index('name="number of dofs" type="int" value="5"', i)
        (self.tmp / XML).write_text(s[:j] + 'name="number of dofs" type="int" value="4"' + s[j + len('name="number of dofs" type="int" value="5"'):])
        self.assertIn("ST-002", self.codes(self.run_check(), "ERROR"))

    def test_missing_exchange_capacity(self):
        self.edit(XML, 'name="cation_exchange_capacity"', 'name="cation_exchange_capacity_x"')
        self.assertIn("ST-003", self.codes(self.run_check(), "ERROR"))

    def test_aqueous_component_count_must_match_the_engine(self):
        self.edit(XML, '<Parameter name="PK type" type="string" value="transport ATS" />\n      <Parameter name="component names"',
                  '<Parameter name="PK type" type="string" value="transport ATS" />\n      <Parameter name="number of aqueous components" type="int" value="17" />\n      <Parameter name="component names"')
        self.assertIn("XML-020", self.codes(self.run_check(), "ERROR"))

    def test_function_initial_conditions_of_transport_are_ignored(self):
        s = (self.tmp / XML).read_text()
        k = s.index('<ParameterList name="subsurface transport" type="ParameterList">\n      <Parameter name="PK type"')
        s = s[:k] + s[k:].replace('<Parameter name="cfl" type="double" value="1.0" />',
                                  '<Parameter name="cfl" type="double" value="1.0" />\n      <ParameterList name="initial conditions"><ParameterList name="function"/></ParameterList>', 1)
        (self.tmp / XML).write_text(s)
        self.assertIn("XML-022", self.codes(self.run_check(), "WARN"))

    def test_microbial_reaction_in_the_engine_counts_the_microbes_twice(self):
        self.edit("data/mancos-pflotran.in", "  SORPTION\n", """  MICROBIAL_REACTION
    REACTION 1.0e+00 DOM1  + 1.0e+00 O2(aq)  -> 1.0e+00 HCO3- + 1.0 H+
    RATE_CONSTANT       5.0e-08
  /
  SORPTION
""")
        rep = self.run_check()
        self.assertIn("MIC-001", self.codes(rep, "WARN"))
        self.assertTrue(any("DOM1" in i["message"] and "O2(aq)" in i["message"] for i in rep.items if i["code"] == "MIC-001"))

    def test_subcycled_reactive_transport_needs_alias_evaluators(self):
        self.edit(XML, 'name="subcycle" type="Array(int)" value="{0, 0}"', 'name="subcycle" type="Array(int)" value="{0, 1}"')
        rep = self.run_check()
        self.assertIn("PK-001", self.codes(rep, "ERROR"))
        self.assertIn("reactive_transport_current", " ".join(i["message"] for i in rep.items))

    def test_cold_database_entries_warn_when_temperature_is_passed_to_the_engine(self):
        engine_line = '<Parameter name="engine input file" type="string" value="data/mancos-pflotran.in" />'
        self.edit(XML, engine_line, engine_line + '\n      <Parameter name="temperature key" type="string" value="temperature" />')
        rep = self.run_check()
        warn = [i["message"] for i in rep.items if i["code"] == "DB-010"]
        self.assertTrue(any("Ferrihydrite" in m for m in warn), warn)
        self.assertTrue(any("FeOH++" in m for m in warn), warn)

    def test_engine_input_must_exist(self):
        (self.tmp / "data" / "mancos-pflotran.in").unlink()
        self.assertIn("ENG-001", self.codes(self.run_check(), "ERROR"))

    def test_source_with_fewer_fields_than_species_is_an_error(self):
        # 17 fields for 25 species: the transport source reads past its values
        s = (self.tmp / XML).read_text()
        names = "{HCO3-, CH4(aq), O2(aq), N2(aq), N2O(aq), H2(aq), Ar(aq), NH3(aq), NH4+, NO3-, NO2-, HPO4--, H2PO4-, DOM1, DON, DOP, Acetate-}"
        i = s.index('name="component names" type="Array(string)" value="{HCO3-', s.index("component mass source"))
        j = s.index('" />', i)
        s = s[:i] + 'name="component names" type="Array(string)" value="' + names + s[j:]
        s = s.replace('name="number of fields" type="int" value="25"', 'name="number of fields" type="int" value="17"')
        (self.tmp / XML).write_text(s)
        self.assertIn("XML-032", self.codes(self.run_check(), "ERROR"))

    def test_ecosim_component_count_must_equal_the_species_count(self):
        self.edit(XML, 'name="number of mole fraction components" type="int" value="25"', 'name="number of mole fraction components" type="int" value="17"')
        self.assertIn("XML-011", self.codes(self.run_check(), "ERROR"))

    def test_missing_ecosim_slot_count_parameter(self):
        self.edit(XML, '<Parameter name="number of mole fraction components" type="int" value="25" />', "")
        self.assertIn("XML-010", self.codes(self.run_check(), "ERROR"))


class TestPhAndAlkalinity(Work):
    """EcoSIM PK: `default pH [-]` and `proton component`; the component names come from the state at run time and the
    charges are derived from the names."""

    def test_charge_from_name(self):
        for name, z in (("NH4+", 1), ("Ca++", 2), ("Fe+++", 3), ("H+", 1), ("Acetate-", -1), ("HPO4--", -2), ("SO4--", -2),
                        ("H2PO4-", -1), ("Fe(OH)2+", 1), ("Fe(OH)4-", -1), ("NH3(aq)", 0), ("DOM1", 0), ("O2(aq)", 0),
                        ("CO2(g)", 0), ("", 0)):
            self.assertEqual(float(z), chk.charge_from_name(name), name)

    def test_the_cases_state_the_proton_source(self):
        rep = self.run_check()
        self.assertIn("PH-040", self.codes(rep, "INFO"))
        self.assertEqual(set(), {c for c in self.codes(rep) if c.startswith("PH-") and c != "PH-040"})
        text = " ".join(i["message"] for i in rep.items if i["code"] == "PH-040")
        for s in ("HCO3- -1", "NH4+ +1", "HPO4-- -2", "Acetate- -1"):
            self.assertIn(s, text)

    def test_a_name_whose_charge_differs_from_the_database_is_an_error(self):
        self.edit("data/mancos-pflotran.dat", "2.5 1.0 18.0385", "2.5 -1.0 18.0385")        # NH4+ with charge -1
        self.assertIn("PH-020", self.codes(self.run_check(), "ERROR"))

    def test_removed_parameters_are_errors(self):
        self.edit(XML, '<Parameter name="proton component" type="string" value="H+" />',
                  '<Parameter name="proton component" type="string" value="H+" />\n'
                  '<Parameter name="component names" type="Array(string)" value="{HCO3-, H+}" />')
        self.assertIn("PH-012", self.codes(self.run_check(), "ERROR"))

    def test_the_charge_table_is_gone(self):
        self.edit(XML, '<Parameter name="proton component" type="string" value="H+" />',
                  '<Parameter name="proton component" type="string" value="H+" />\n'
                  '<ParameterList name="component charges [-]" type="ParameterList"><Parameter name="NH4+" type="double" value="1.0" /></ParameterList>')
        self.assertIn("PH-012", self.codes(self.run_check(), "ERROR"))

    def test_no_proton_component_warns_that_acidity_does_not_reach_the_engine(self):
        self.edit(XML, '<Parameter name="proton component" type="string" value="H+" />', "")
        self.assertIn("PH-030", self.codes(self.run_check(), "WARN"))

    def test_the_proton_component_must_be_a_species(self):
        self.edit(XML, 'name="proton component" type="string" value="H+"', 'name="proton component" type="string" value="Hplus"')
        self.assertIn("PH-011", self.codes(self.run_check(), "ERROR"))

    def test_default_ph_must_be_a_ph(self):
        self.edit(XML, 'name="default pH [-]" type="double" value="7.0"', 'name="default pH [-]" type="double" value="0.0"')
        self.assertIn("PH-001", self.codes(self.run_check(), "ERROR"))

    def test_a_chemistry_without_ph_output_leaves_ecosim_at_the_default(self):
        self.edit(XML, 'value="{pH, mineral_saturation_index, mineral_reaction_rate}"', 'value="{mineral_saturation_index, mineral_reaction_rate}"')
        self.assertIn("PH-002", self.codes(self.run_check(), "WARN"))


class TestPKSource(Work):
    LINE = '  Epetra_MultiVector& mole_fraction= *(S_->GetPtrW<CompositeVector>(mole_fraction_key_, Tags::DEFAULT, "subsurface transport")->ViewComponent("cell",false));\n'

    def src(self, line):
        d = self.tmp / "ats" / "src" / "pks" / "ecosim"
        d.mkdir(parents=True)
        (d / "EcoSIM_ATS_interface.cc").write_text("void f() {\n" + line + "}\n")
        return str(self.tmp / "ats")

    def test_hard_coded_owner_is_an_error_with_reactive_transport(self):
        rep = self.run_check(ats_src=self.src(self.LINE))
        self.assertIn("SRC-002", self.codes(rep, "ERROR"))

    def test_const_access_is_fine(self):
        line = '  const Epetra_MultiVector& mole_fraction= *(S_->GetPtr<CompositeVector>(mole_fraction_key_, Tags::DEFAULT)->ViewComponent("cell",false));\n'
        rep = self.run_check(ats_src=self.src(line))
        self.assertNotIn("SRC-002", self.codes(rep))

    def test_the_checked_out_source_is_reported_if_present(self):
        ats = ROOT / "repos" / "amanzi" / "src" / "physics" / "ats"
        if not (ats / "src" / "pks" / "ecosim" / "EcoSIM_ATS_interface.cc").is_file():
            self.skipTest("no ATS checkout in repos/")
        text = (ats / "src" / "pks" / "ecosim" / "EcoSIM_ATS_interface.cc").read_text()
        rep = chk.check(COLUMN / "mancos_column.xml", ats_src=str(ats))
        has_literal = 'mole_fraction_key_, Tags::DEFAULT, "subsurface transport"' in text
        self.assertEqual(has_literal, "SRC-002" in {i["code"] for i in rep.errors})


if __name__ == "__main__":
    unittest.main()
