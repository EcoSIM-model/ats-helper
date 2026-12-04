"""Tests of the hillslope part of tools/microbe_report: the layout of a row of columns, the biomass and source reductions, the hourly records
by region, and the page. The run is a small synthetic output of three columns written with the helpers of test_microbe_report; no model is
run."""
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT))

HAVE = all(importlib.util.find_spec(x) for x in ("numpy", "h5py", "matplotlib"))
if HAVE:
    import h5py
    import numpy as np
    from geochem_report.data import RunError
    from microbe_report import cli, hill, hill_figures, hill_report
    from tests.test_microbe_report import DAYS, DZ, N_A, N_H, NLAY, SRC, YEAR, write_run

NCOL = 3
ORDER = ("CO2", "CH4", "O2", "N2", "N2O", "H2", "Ar", "NH3", "NH4", "NO3", "NO2")           # the head of the EcoSIM tracer order
REGIONS = ("soil", "weathered shale", "fresh shale", "x 0000-0200 m")
REGION_SPECIES = ("CO2", "O2", "N2", "N2O", "NO3", "NO2")


def write_hill_run(root, region_record=True, whole_record=True):
    """Three columns of four layers (all in the soil zone and the first 200 m segment), the sources of `write_run` in every column, the
    hourly records of the whole slope and (region_record) of the zones and the segment."""
    root = write_run(root, order=ORDER, record=False, ncols=NCOL)
    with h5py.File(root / "ats_vis_data.h5", "a") as f:
        g = f.create_group("darcy_velocity.x")
        for c, d in enumerate(DAYS):
            ds = g.create_dataset(str(c * 24), data=np.full((NCOL * NLAY, 1), 1e-8 * (1 + d)))
            ds.attrs["Time"] = d / YEAR
    hours = 24 * DAYS[-1]

    def per_slope(sp):
        return float(np.sum(np.array(SRC[sp]) * DZ)) * NCOL

    def write(name, series):
        lines = [f"# Observation File: {name} column names:", "# Observation Name: time [s]"]
        for n in series:
            lines += [f"# Observation Name: {n}", "# Variable: x"]
        for h in range(hours + 1):
            lines.append(f"{h * 3600.0}," + ",".join(f"{0.0 if h == 0 else v:.12e}" for v in series.values()))
        (root / name).write_text("\n".join(lines) + "\n")

    if whole_record:
        write("bgc_sources.dat", {f"{sp}_source": per_slope(sp) for sp in ORDER})
    if region_record:
        ser = {}
        for sp in REGION_SPECIES:
            for rg in REGIONS:
                everything = rg in ("soil", "x 0000-0200 m")
                ser[f"{sp}_source__{rg.replace(' ', '_')}"] = per_slope(sp) if everything else 0.0
        write("bgc_sources_by_region.dat", ser)
    return root


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestHillRun(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.h = hill.HillRun(write_hill_run(self.tmp / "run"))

    def test_the_cells_form_layers_and_columns_along_the_slope(self):
        h = self.h
        self.assertEqual((NLAY, NCOL), h.cell_of.shape)
        np.testing.assert_allclose(h.x, [0.5, 1.5, 2.5])
        np.testing.assert_allclose(h.dz, DZ)
        np.testing.assert_allclose(h.depth, [0.25, 0.75, 1.25, 1.75])
        np.testing.assert_allclose(h.plan, 1.0)
        self.assertAlmostEqual(3.0, h.area)
        self.assertEqual(1, h.nseg)
        # the cell order of the files is column by column, top first
        np.testing.assert_array_equal(h.cell_of[:, 1], np.arange(NLAY) + NLAY)

    def test_tmax_keeps_only_the_first_days_of_the_snapshots_and_the_hourly_records(self):
        tmax = float(self.h.days[1]) + 0.1
        c = hill.HillRun(self.h.dir, tmax=tmax)
        self.assertEqual(2, c.nt)
        np.testing.assert_allclose(c.days, self.h.days[:2])
        self.assertEqual(2, c.f("saturation_liquid").shape[0])
        t, rec = c.obs()
        self.assertLessEqual(t.max(), tmax + 1e-6)
        self.assertLess(len(t), len(self.h.obs()[0]))

    def test_a_single_column_is_refused(self):
        with self.assertRaises(RunError):
            hill.HillRun(write_run(self.tmp / "col", order=ORDER, record=False, ncols=1))

    def test_the_cli_tells_a_hillslope_from_a_column(self):
        self.assertTrue(cli.is_hillslope(self.tmp / "run"))
        self.assertFalse(cli.is_hillslope(write_run(self.tmp / "col2", record=False, ncols=1)))

    def test_biomass_is_indexed_by_element_group_pool_and_complex(self):
        h = self.h
        w = np.exp(-(np.arange(NLAY) * DZ + DZ / 2)).sum()
        by = h.heter_by_group(0)                                           # [guild, time]: 3 pools x (guild + 1) x sum over the layers
        np.testing.assert_allclose(by[:, 0], [3 * (g + 1) * w for g in range(N_H - 1)] + [0.0])
        np.testing.assert_allclose(h.heter_by_group(2)[2, 0], 3 * 3 * 3 * w)
        np.testing.assert_allclose(h.autor_by_group(1)[:, 0], [3 * (g + 1) * 2 * w for g in range(N_A)])     # the autotroph guild is k // 9
        np.testing.assert_allclose(h.heter_by_complex(0)[:, 0], [0, 0, 0, 0, by[:, 0].sum()])
        np.testing.assert_allclose(h.heter_total(0), by.sum(0))
        self.assertEqual("Facultative denitrifiers", h.heter_groups[1][0])

    def test_cell_biomass_is_a_cube_of_time_layer_column(self):
        c = self.h.heter_cells(0)
        self.assertEqual((len(DAYS), NLAY, NCOL), c.shape)
        np.testing.assert_allclose(c.sum((1, 2))[0] / NCOL, self.h.heter_total(0)[0])

    def test_sources_are_converted_with_the_coupling_weight(self):
        h = self.h
        np.testing.assert_allclose(h.rate("CO2")[0, :, 0], np.array(SRC["CO2"]) * 44.01 * 86400.0)
        np.testing.assert_allclose(h.column_rate("CO2")[0], 4 * 2e-6 * 44.01 * 86400.0 * DZ)
        self.assertAlmostEqual(h.mw["CO2"], 44.01)

    def test_the_hourly_record_gives_the_slope_total_per_m2(self):
        s = self.h.source_series("CO2")
        self.assertTrue(s["exact"])
        np.testing.assert_allclose(s["mean"], 4 * 2e-6 * DZ)                 # per m2 of ground: the three columns' total over their area
        self.assertAlmostEqual(4 * 2e-6 * DZ * DAYS[-1] * 86400.0, s["cum"][-1], delta=1e-9)
        self.assertAlmostEqual(1.0, self.h.snapshot_bias("CO2"), places=9)   # constant in time: the daily snapshots miss nothing

    def test_the_region_record_is_read_by_species_and_region(self):
        h = self.h
        self.assertEqual(list(REGION_SPECIES), h.region_species())
        s = h.region_series("CO2", "soil")
        self.assertAlmostEqual(NCOL * 4 * 2e-6 * DZ * DAYS[-1] * 86400.0, s["cum"][-1], delta=1e-9)
        self.assertAlmostEqual(0.0, h.region_series("CO2", "fresh shale")["cum"][-1])
        seg = hill_figures.segment_exact(h, "CO2")
        np.testing.assert_allclose(seg, [4 * 2e-6 * DZ * DAYS[-1] * 86400.0 * 44.01])
        np.testing.assert_allclose(hill_report.zone_totals(h, "CO2"), [seg[0], 0.0, 0.0])
        self.assertAlmostEqual(seg[0], hill_report.exact_total(h, "CO2"))

    def test_a_run_without_the_regional_record_still_reports(self):
        root = write_hill_run(self.tmp / "norec", region_record=False)
        h = hill.HillRun(root)
        self.assertIsNone(h.region_obs())
        self.assertIsNone(hill_figures.segment_exact(h, "CO2"))
        out = hill_report.build_hill_report(root, out=self.tmp / "out_norec")
        self.assertIn("Hourly source records", out.read_text())

    def test_a_run_without_any_record_uses_the_snapshots(self):
        h = hill.HillRun(write_hill_run(self.tmp / "none", region_record=False, whole_record=False))
        s = h.source_series("CO2")
        self.assertFalse(s["exact"])
        self.assertIsNone(h.snapshot_bias("CO2"))
        self.assertAlmostEqual(4 * 2e-6 * DZ * DAYS[-1] * 86400.0, s["cum"][-1], delta=1e-9)


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestHillReport(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_the_page_has_its_sections_figures_and_the_metrics(self):
        root = write_hill_run(self.tmp / "run")
        path = hill_report.build_hill_report(root, out=self.tmp / "out")
        text = path.read_text()
        for sid in ("summary", "setup", "env", "biomass", "resp", "den", "transport", "checks"):
            self.assertIn(f'id="{sid}"', text)
        for name in ("Aerobic bacteria", "Facultative denitrifiers", "NC10"):
            self.assertIn(name, text)
        self.assertNotIn("guild 1", text.lower())
        self.assertGreater(text.count("<img "), 20)
        self.assertIn("No spin-up", text)
        m = json.loads((self.tmp / "out" / "metrics.json").read_text())
        np.testing.assert_allclose(m["CO2_g_C_m2"], 4 * 2e-6 * DZ * DAYS[-1] * 86400.0 * 44.01, rtol=1e-6)
        self.assertEqual(1, len(m["CO2_by_segment_g_C_m2"]))
        self.assertAlmostEqual(1.0, m["snapshot_over_hourly"]["CO2"], places=6)

    def test_the_cli_routes_a_hillslope_to_the_hillslope_report(self):
        root = write_hill_run(self.tmp / "run")
        self.assertEqual(0, cli.main([str(root), "--out", str(self.tmp / "viaCli")]))
        self.assertIn("hillslope", (self.tmp / "viaCli" / "report.html").read_text().lower())

    def test_the_zone_and_segment_records_must_add_up_to_the_whole_slope(self):
        root = write_hill_run(self.tmp / "run")
        text = hill_report.build_hill_report(root, out=self.tmp / "out").read_text()
        self.assertIn("Zones and segments add up to the whole slope", text)
        self.assertIn("<span class='ok'>pass</span>", text)


if __name__ == "__main__":
    unittest.main()
