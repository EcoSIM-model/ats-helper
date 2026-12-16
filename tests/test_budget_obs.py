"""The ATS observation list of the water-budget figures (tools/ats_ecosim_pairs/budget_obs.py)."""
import sys
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from ats_ecosim_pairs import budget_obs  # noqa: E402


class TestBudgetObs(unittest.TestCase):
    def test_one_column(self):
        node = ET.fromstring(budget_obs.observation_xml(["surf_obs"], indent=0))
        self.assertEqual(node.get("name"), "water budget")
        names = [c.get("name") for c in node.find("ParameterList")]
        self.assertEqual(len(names), 3 + 3 * budget_obs.LAYERS)
        self.assertIn("canopy_snow", names)
        self.assertIn("snow_ice_4", names)

    def test_columns_get_suffixes_and_layer_dofs(self):
        node = ET.fromstring(budget_obs.observation_xml(["column_1", "column_2"], lambda k: f"_c{k + 1}", indent=0))
        quantities = {c.get("name"): c for c in node.find("ParameterList")}
        self.assertIn("evap_ground_c2", quantities)
        q = quantities["snow_liq_3_c2"]
        values = {p.get("name"): p.get("value") for p in q}
        self.assertEqual(values["degree of freedom"], "3")
        self.assertEqual(values["number of vectors"], str(budget_obs.LAYERS))
        self.assertEqual(values["region"], "column_2")


if __name__ == "__main__":
    unittest.main()
