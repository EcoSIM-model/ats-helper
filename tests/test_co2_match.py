"""Tests of the matched atmospheric CO2 of the pairs: one constant in both models (the ATS PK's `atmospheric CO2`, the
standalone's `atm_co2_fix`) for the single-column tests and the hillslope. No model is run."""
import importlib.util
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

HAVE_PKGS = all(importlib.util.find_spec(x) for x in ("numpy", "h5py", "netCDF4"))
PFT_CASE = ROOT / "cases" / "pft_tests"
HILL_CASE = ROOT / "cases" / "ert_hillslope"
ECOSIM = ROOT / "repos" / "ecosim"


def have_exodus():
    """the ATS meshing tools need the exodus wrapper of the built TPLs (the container has it): try the import"""
    import os
    tpls = os.environ.get("AMANZI_TPLS_DIR")
    lib = Path(tpls) / "SEACAS" / "lib" if tpls else None
    if lib is None or not (lib / "exodus.py").is_file():
        return False
    sys.path.append(str(lib))
    try:
        import exodus  # noqa: F401
    except Exception:                                   # a TPL build whose libraries do not load here
        return False
    return True


if HAVE_PKGS:
    from ats_ecosim_pairs import case as case_mod, cli, hillslope, namelist as nlmod, pairs, xmledit


@unittest.skipUnless(HAVE_PKGS, "needs numpy, h5py, netCDF4")
class WriterTests(unittest.TestCase):
    def test_the_option_defaults_to_one_constant_that_reproduces_the_standalone_january_values(self):
        self.assertEqual(case_mod.OPTIONS["co2_ppm"], 340.0)       # the GHG file reads about 339.5 (1981) and 340.8 (1982)

    def test_the_standalone_namelist_fixes_the_value_or_says_it_is_left_to_the_ghg_file(self):
        with tempfile.TemporaryDirectory() as d:
            for ppm, expect, absent in ((340.0, "atm_co2_fix        = 340.0", "not set"),
                                        (None, "atm_co2_fix not set", "atm_co2_fix        =")):
                path = Path(d) / "n.namelist"
                pairs.write_namelist(path, "t", "pft.nc", 729, [1981, 1982], "ghg.nc", ["PSI_vr"], plants=True, co2_ppm=ppm)
                text = path.read_text()
                self.assertIn(expect, text)
                self.assertNotIn(absent, text)
                parsed = nlmod.parse(text)["ecosim"]
                self.assertEqual(parsed.get("atm_co2_fix"), ppm)       # None: the key is a comment, so absent

    @unittest.skipUnless((PFT_CASE / "pft_evergreen_lai2.xml").is_file(), "needs the pft_tests case")
    def test_the_ats_variant_gets_the_value_in_mol_per_mol_and_replaces_one_the_input_has(self):
        text = (PFT_CASE / "pft_evergreen_lai2.xml").read_text()
        kw = dict(dz=[0.05] * 3, depth=0.15, pair_dir=Path("/x/pair"), mesh_path=Path("/x/pair/column.exo"), ndays=729,
                  years=[1981, 1982], nlayers=3, xml_dir=PFT_CASE, pft_file=None)

        def run(src, co2):
            return pairs.write_ats_variant("t", src, kw["dz"], kw["depth"], kw["pair_dir"], kw["mesh_path"], kw["ndays"],
                                           kw["years"], kw["nlayers"], kw["xml_dir"], kw["pft_file"], co2)
        out = run(text, 340.0)
        root = xmledit.parse_xml(out).getroot()
        eco = xmledit.plist(root, "PKs", "EcoSIM for ATS")
        self.assertAlmostEqual(float(xmledit.param(eco, "atmospheric CO2").get("value")), 3.4e-4)
        self.assertEqual(xmledit.param(eco, "atmospheric CO2").get("type"), "double")
        # an input that sets its own value gets the pair's, once
        own = text.replace('<Parameter name="microbe model" type="bool" value="false"/>',
                           '<Parameter name="microbe model" type="bool" value="false"/>\n'
                           '<Parameter name="atmospheric CO2" type="double" value="4.15e-4"/>')
        out2 = run(own, 355.0)
        self.assertEqual(out2.count('name="atmospheric CO2"'), 1)
        self.assertAlmostEqual(float(xmledit.param(xmledit.plist(xmledit.parse_xml(out2).getroot(), "PKs", "EcoSIM for ATS"),
                                                   "atmospheric CO2").get("value")), 3.55e-4)
        # None leaves the input alone
        self.assertNotIn('name="atmospheric CO2"', run(text, None))

    def test_the_command_line_option_is_a_number_or_none(self):
        ap = cli.build_parser()
        self.assertEqual(cli._options(ap.parse_args(["pair", "c"]))["co2_ppm"], 340.0)
        self.assertEqual(cli._options(ap.parse_args(["pair", "c", "--co2-ppm", "355.5"]))["co2_ppm"], 355.5)
        self.assertIsNone(cli._options(ap.parse_args(["pair", "c", "--co2-ppm", "none"]))["co2_ppm"])

    def test_a_hillslope_namelist_that_fixes_its_own_co2_keeps_it_for_both_models(self):
        text = (HILL_CASE / "ERT6.namelist").read_text() if (HILL_CASE / "ERT6.namelist").is_file() else None
        if text is None:
            self.skipTest("needs the ert_hillslope case")
        out = nlmod.rewrite(text, {"atm_co2_fix": 355.0}, "ecosim")
        self.assertEqual(nlmod.parse(out)["ecosim"]["atm_co2_fix"], 355.0)
        self.assertNotIn("atm_co2_fix", nlmod.parse(text)["ecosim"])


@unittest.skipUnless(HAVE_PKGS and have_exodus() and ECOSIM.is_dir() and (ECOSIM / "examples").is_dir(),
                     "needs the packages, the exodus wrapper of the built TPLs (the container) and the EcoSIM tree")
class GenerationTests(unittest.TestCase):
    def test_single_column_pairs_carry_the_same_value_in_both_models(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            case_dir = Path(d) / "pft_tests"
            case_dir.mkdir()
            for f in ("pft_evergreen_lai2.xml", "bare_ground.xml"):
                shutil.copy(PFT_CASE / f, case_dir / f)
            shutil.copytree(PFT_CASE / "data", case_dir / "data")
            c = case_mod.load(case_dir)
            for ppm in (340.0, None):
                pairs.generate_pairs(c, {"co2_ppm": ppm}, ECOSIM, None)
                for name in ("pft_evergreen_lai2", "bare_ground"):
                    pair = c.pair_dir(name)
                    ats = (pair / "ats_match.xml").read_text()
                    nl = nlmod.parse((pair / "standalone.namelist").read_text())["ecosim"]
                    if ppm is None:
                        self.assertNotIn('name="atmospheric CO2"', ats)
                        self.assertNotIn("atm_co2_fix", nl)
                    else:
                        eco = xmledit.plist(xmledit.parse_xml(ats).getroot(), "PKs", "EcoSIM for ATS")
                        self.assertAlmostEqual(float(xmledit.param(eco, "atmospheric CO2").get("value")) * 1e6, ppm)
                        self.assertEqual(nl["atm_co2_fix"], ppm)
                        self.assertEqual(json.loads((pair / "pair.json").read_text())["co2_ppm"], ppm)
                self.assertIn("atmospheric CO2", (c.pairs_dir / "README.md").read_text())

    @unittest.skipUnless((HILL_CASE / "ERT6.namelist").is_file(), "needs the ert_hillslope case")
    def test_the_hillslope_pair_carries_the_same_value_in_both_models(self):
        with tempfile.TemporaryDirectory() as d:
            case_dir = Path(d) / "ert_hillslope"
            shutil.copytree(HILL_CASE, case_dir, ignore=shutil.ignore_patterns("pairs"))
            c = case_mod.load(case_dir)
            pairs.generate_pairs(c, {"co2_ppm": 340.0}, ECOSIM, None)
            pair = c.pair_dir("ERT6")
            eco = xmledit.plist(xmledit.parse_xml((pair / "ats_match.xml").read_text()).getroot(), "PKs", "EcoSIM for ATS")
            self.assertAlmostEqual(float(xmledit.param(eco, "atmospheric CO2").get("value")) * 1e6, 340.0)
            self.assertEqual(nlmod.parse((pair / "standalone.namelist").read_text())["ecosim"]["atm_co2_fix"], 340.0)


if __name__ == "__main__":
    unittest.main()
