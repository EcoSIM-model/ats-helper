"""Tests of tools/geochem_report (the geochemistry report): loading a run's output, the mesh, the run log, the page. The runs are
small synthetic outputs written here (ATS visualization files); no model is run."""
import contextlib
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

HAVE = all(importlib.util.find_spec(x) for x in ("numpy", "h5py", "matplotlib"))
if HAVE:
    import h5py
    import numpy as np
    from geochem_report import data, report
    from geochem_report.cli import main as cli_main
    from geochem_report.page import rel_pct

YEAR = 365.25
DAYS = [0, 1, 2, 3, 4]


def write_mesh(path, ncols, nlay, width=10.0, dz=1.0, slope=0.05):
    """An extruded 2-D mesh: ncols columns of nlay hexahedra, surface z = 100 - slope x, one metre wide in y."""
    nodes, idx = [], {}
    for i in range(ncols + 1):
        for j in (0, 1):
            for k in range(nlay + 1):
                idx[(i, j, k)] = len(nodes)
                nodes.append([i * width, float(j), 100.0 - slope * i * width - k * dz])
    conn = []
    for i in range(ncols):
        for k in range(nlay):
            ids = [idx[(i + a, b, k + c)] for a in (0, 1) for b in (0, 1) for c in (0, 1)]
            conn.append([9] + ids)
    with h5py.File(path, "w") as f:
        f["0/Mesh/Nodes"] = np.array(nodes)
        f["0/Mesh/MixedElements"] = np.array(conn, dtype="int32").reshape(-1, 1)


def write_run(root, ncols=1, nlay=4, chemistry=True, ph0=-999.9, flow_shift=0.0, log=None, sources=False):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    ncell = ncols * nlay
    write_mesh(root / "ats_vis_mesh.h5", ncols, nlay)
    rng = np.random.default_rng(1)
    depth = np.tile(np.arange(nlay), ncols).astype(float)       # cells are ordered column by column, top first

    def put(f, name, fn):
        g = f.create_group(name)
        for c, d in enumerate(DAYS):
            ds = g.create_dataset(str(c * 24), data=fn(d).reshape(-1, 1))
            ds.attrs["Time"] = d / YEAR

    with h5py.File(root / "ats_vis_data.h5", "w") as f:
        for name in ("saturation_liquid.0", "temperature.0", "pressure.0", "water_content.0"):
            put(f, name, lambda d, name=name: 0.5 + 0.01 * d + 0.001 * depth + flow_shift)
        if chemistry:
            put(f, "pH.0", lambda d: np.full(ncell, ph0) if d == 0 else 7.8 - 0.1 * d + 0.05 * depth)
            put(f, "total_component_concentration.HCO3-", lambda d: 2e-3 + 1e-3 * d + 0 * depth)
            put(f, "total_component_concentration.H+", lambda d: -5e-6 * (depth > 1) + 1e-5 * d)
            put(f, "total_component_concentration.Ca++", lambda d: 1e-2 + 1e-4 * d + 0 * depth)
            put(f, "mineral_volume_fractions.Calcite", lambda d: 0.05 - 1e-4 * d + 0 * depth)
            put(f, "mineral_saturation_index.Calcite", lambda d: np.ones(ncell))
        else:
            put(f, "molar_density_liquid.0", lambda d: np.full(ncell, 55500.0))
            for sp, v in (("HCO3-", 2e-3), ("H+", 1e-8), ("Ca++", 5e-3)):
                put(f, f"mole_fraction.{sp}", lambda d, v=v: np.full(ncell, v / 55.5) * (1 + 0.1 * d))
        for c in range(6):
            put(f, f"heter_biomass.{c}", lambda d, c=c: (10.0 - d + c) * np.exp(-depth) + 0.0)
        for c in range(3):
            put(f, f"autor_biomass.{c}", lambda d, c=c: (1.0 + 0.1 * d + c) * np.exp(-depth))
    if sources:
        names = ["CO2", "O2", "Hplus"]
        lines = ["# Observation File: bgc_sources.dat column names:"] + [f"# Observation Name: {n}" for n in ["time [s]"] + [f"{x}_source" for x in names]]
        lines.append('"time [s]","CO2_source","O2_source","Hplus_source"')
        for d in DAYS:
            lines.append(f"{d * 86400.0},{1e-6 * (1 + 0.1 * chemistry)},{-2e-7},{5e-7}")
        (root / "bgc_sources.dat").write_text("\n".join(lines) + "\n")
    if log is not None:
        (root / "run.log").write_text(log)
    return root


def finished_log(last=4.0, ph=None):
    lines = [f"ATS | Cycle = {i}, Time [days] = {i}.0, dt [days] = 1.0" for i in range(int(last) + 1)]
    if ph:
        lines.insert(0, f"EcoSIM for ATS     |  EcoSIM pH: {ph}")
    return "\n".join(lines + ["wallclock duration    3.2 (1)"]) + "\n"


def aborted_log(last=2.0):
    lines = [f"ATS | Cycle = {i}, Time [days] = {i}.0, dt [days] = 1.0" for i in range(int(last) + 1)]
    return "\n".join(["wallclock duration    0 (1)"] + lines + ["Process 0 Cell 3 : Too many reaction cuts (11)"]) + "\n"


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestRun(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_a_chemistry_run_is_discovered_from_its_fields(self):
        r = data.Run(write_run(self.tmp / "a", chemistry=True, sources=True), "a")
        self.assertTrue(r.has_chemistry and r.has_ph and r.has_microbes)
        self.assertEqual(["Ca++", "H+", "HCO3-"], r.species)
        self.assertEqual(["Calcite"], r.minerals)
        np.testing.assert_allclose(r.days, DAYS, atol=1e-9)

    def test_the_run_is_found_below_a_case_folder(self):
        write_run(self.tmp / "case" / "cases" / "x", chemistry=True)
        r = data.Run(self.tmp / "case")
        self.assertEqual("x", r.dir.name)

    def test_a_run_without_chemistry_has_species_from_mole_fractions(self):
        r = data.Run(write_run(self.tmp / "b", chemistry=False))
        self.assertFalse(r.has_chemistry or r.has_ph)
        self.assertEqual(["Ca++", "H+", "HCO3-"], r.species)
        np.testing.assert_allclose(r.conc("Ca++")[0], 5e-3 / 55.5 * 55500.0 * 1e-3)       # x * rho_mol * 1e-3 [mol/L]

    def test_the_unset_ph_sentinel_is_not_a_ph(self):
        r = data.Run(write_run(self.tmp / "c"))
        ph = r.ph()
        self.assertTrue(np.all(np.isnan(ph[0])))
        self.assertTrue(np.all(np.isfinite(ph[1:])))

    def test_missing_output_is_an_error(self):
        with self.assertRaises(data.RunError):
            data.Run(self.tmp)

    def test_snapshot_times_must_match(self):
        a = data.Run(write_run(self.tmp / "a"))
        with self.assertRaises(data.RunError):
            a.rows_at(np.array([0.0, 1.0, 2.5]))
        np.testing.assert_array_equal([0, 2, 4], a.rows_at(np.array([0.0, 2.0, 4.0])))

    def test_log_health(self):
        ok = data.Run(write_run(self.tmp / "ok", log=finished_log(ph="constant 7; proton source from charges: off")))
        h = ok.health()
        self.assertTrue(h["finished"])
        self.assertIsNone(h["aborted"])
        self.assertEqual(7.0, ok.constant_ph())
        bad = data.Run(write_run(self.tmp / "bad", log=aborted_log()))
        h = bad.health()
        self.assertFalse(h["finished"])            # an early "wallclock duration" line of the set-up is not the end
        self.assertIn("Too many reaction cuts", h["aborted"])
        self.assertEqual(2.0, h["last_day"])
        self.assertIsNone(data.Run(write_run(self.tmp / "nolog")).health())


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestGeometry(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_a_column(self):
        g = data.Run(write_run(self.tmp / "c", ncols=1, nlay=5)).geometry()
        self.assertEqual(("column", 1, 5), (g.mode, g.ncol, g.nlayer))
        np.testing.assert_allclose(g.layer_depth(), [0.5, 1.5, 2.5, 3.5, 4.5])

    def test_a_slope_of_columns(self):
        g = data.Run(write_run(self.tmp / "s", ncols=3, nlay=4)).geometry()
        self.assertEqual(("slice", 3, 4), (g.mode, g.ncol, g.nlayer))
        np.testing.assert_allclose(g.layer_depth(), [0.5, 1.5, 2.5, 3.5], atol=1e-9)    # depth below the column's own top edge
        self.assertEqual(12, len(g.polys))
        self.assertTrue(np.all(g.layer == np.tile(np.arange(4), 3)))
        vals = np.arange(12, dtype=float)
        np.testing.assert_allclose(g.by_layer(vals), [4.0, 5.0, 6.0, 7.0])             # median over the three columns
        np.testing.assert_allclose(g.per_column(vals), [6.0, 22.0, 38.0])

    def test_an_unparsable_mesh_falls_back_to_the_cell_order(self):
        run = data.Run(write_run(self.tmp / "m", ncols=1, nlay=3))
        with h5py.File(run.dir / "ats_vis_mesh.h5", "w") as f:
            f["0/Mesh/Nodes"] = np.zeros((4, 3))
            f["0/Mesh/MixedElements"] = np.zeros((7, 1), dtype="int32")
        g = data.Run(run.dir).geometry()
        self.assertEqual("index", g.mode)
        self.assertEqual(3, g.nlayer)


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestReport(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def html(self, path):
        return Path(path).read_text()

    def test_a_single_run(self):
        run = write_run(self.tmp / "chem", ncols=1, nlay=4, sources=True, log=finished_log())
        path = report.build_report(run, out=self.tmp / "out")
        h = self.html(path)
        for title in ("The runs", "pH", "Aqueous chemistry", "Minerals", "Microbes", "Checks", "Method"):
            self.assertIn(title, h)
        self.assertIn("data:image/png;base64,", h)
        self.assertNotIn("do not start from the same", h)
        self.assertTrue((self.tmp / "out" / "metrics.json").is_file())
        self.assertIn("finished", h)

    def test_a_comparison_with_a_run_without_chemistry(self):
        a = write_run(self.tmp / "chem", chemistry=True, sources=True, log=finished_log())
        b = write_run(self.tmp / "twin", chemistry=False, sources=True, log=finished_log(ph="constant 7; proton source from charges: off"))
        h = self.html(report.build_report(a, [("without chemistry", b)], out=self.tmp / "out"))
        self.assertIn("do not start from the same chemical state", h)            # the typed starting values differ
        self.assertIn("bit-identical", h)                                          # the same flow
        self.assertIn("without chemistry", h)
        self.assertIn("relative differences", h)

    def test_runs_that_start_alike_say_so(self):
        a = write_run(self.tmp / "a", chemistry=True)
        b = write_run(self.tmp / "b", chemistry=True)
        h = self.html(report.build_report(a, [("copy", b)], out=self.tmp / "out"))
        self.assertIn("Same starting state", h)
        self.assertNotIn("do not start from the same", h)

    def test_a_different_flow_is_reported(self):
        a = write_run(self.tmp / "chem")
        b = write_run(self.tmp / "twin", chemistry=False, flow_shift=0.01)
        h = self.html(report.build_report(a, [("twin", b)], out=self.tmp / "out"))
        self.assertIn("differ (largest", h)

    def test_the_window_is_what_every_run_reached(self):
        a = write_run(self.tmp / "chem", log=aborted_log(2.0))
        b = write_run(self.tmp / "twin", chemistry=False)
        # cut the twin's snapshots to 3 (days 0 to 2) by asking for the window
        path = report.build_report(a, [("twin", b)], out=self.tmp / "out", days=2)
        h = self.html(path)
        self.assertIn("stopped early", h)
        import json
        self.assertEqual(2.0, json.loads((self.tmp / "out" / "metrics.json").read_text())["window_days"][1])

    def test_a_slope_gets_maps(self):
        run = write_run(self.tmp / "slope", ncols=3, nlay=4)
        h = self.html(report.build_report(run, out=self.tmp / "out"))
        self.assertIn('alt="pH maps"', h)
        self.assertIn('alt="mineral change maps"', h)

    def test_a_run_without_chemistry_alone_has_no_ph_section(self):
        run = write_run(self.tmp / "twin", chemistry=False)
        h = self.html(report.build_report(run, out=self.tmp / "out"))
        self.assertNotIn("<h2>2 · pH</h2>", h)
        self.assertIn("Aqueous chemistry", h)

    def test_notes_are_inserted(self):
        run = write_run(self.tmp / "chem")
        notes = self.tmp / "notes.txt"
        notes.write_text("First paragraph.\n\nSecond <b>one</b>.")
        h = self.html(report.build_report(run, out=self.tmp / "out", notes=notes))
        self.assertIn("Notes", h)
        self.assertIn("First paragraph.", h)
        self.assertIn("&lt;b&gt;", h)                                              # a text note is escaped

    def test_runs_on_other_meshes_are_refused(self):
        a = write_run(self.tmp / "a", ncols=1, nlay=4)
        b = write_run(self.tmp / "b", ncols=1, nlay=5, chemistry=False)
        with self.assertRaises(data.RunError):
            report.build_report(a, [("b", b)], out=self.tmp / "out")


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestCli(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def run_cli(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                code = cli_main(list(args))
            except SystemExit as e:
                code = e.code
        return code, out.getvalue(), err.getvalue()

    def test_writes_the_report(self):
        run = write_run(self.tmp / "chem")
        code, out, _ = self.run_cli(str(run), "--out", str(self.tmp / "o"), "--label", "mine")
        self.assertEqual(0, code)
        self.assertTrue(out.strip().endswith("report.html"))
        self.assertIn("mine", (self.tmp / "o" / "report.html").read_text())

    def test_the_default_folder_is_docs_reports_named_after_the_run(self):
        from unittest import mock
        run = write_run(self.tmp / "my_site", chemistry=True)
        with mock.patch.object(report, "DOCS_REPORTS", self.tmp / "docs" / "reports"):
            code, out, _ = self.run_cli(str(run))
            self.assertEqual(0, code)
            self.assertTrue((self.tmp / "docs" / "reports" / "my_site" / "report.html").is_file())
            code, out, _ = self.run_cli(str(run), "--name", "other site/1")
            self.assertTrue((self.tmp / "docs" / "reports" / "other_site_1" / "report.html").is_file())     # a safe folder name

    def test_the_default_folder_is_the_checkouts_docs_reports(self):
        self.assertEqual(ROOT / "docs" / "reports", report.DOCS_REPORTS)

    def test_a_missing_run_is_an_error(self):
        code, _, err = self.run_cli(str(self.tmp / "nothing"))
        self.assertEqual(2, code)
        self.assertIn("no ats_vis_data.h5", err)

    def test_at_most_two_comparison_runs(self):
        a = write_run(self.tmp / "a")
        code, _, err = self.run_cli(str(a), "--nochem", "x", "--compare", "l=y", "--compare", "m=z")
        self.assertEqual(2, code)
        self.assertIn("at most two", err)

    def test_compare_needs_a_label(self):
        a = write_run(self.tmp / "a")
        code, _, err = self.run_cli(str(a), "--compare", "nolabel")
        self.assertEqual(2, code)
        self.assertIn("LABEL=RUN", err)


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestRelativePercent(unittest.TestCase):
    def test_totals_of_the_same_sign_compare_magnitudes(self):
        self.assertAlmostEqual(-11.0, rel_pct(-0.89, -1.0))        # a smaller sink is a negative difference
        self.assertAlmostEqual(10.0, rel_pct(1.1, 1.0))
        self.assertAlmostEqual(-200.0, rel_pct(-1.0, 1.0))         # opposite signs: signed, relative to |b|
        self.assertIsNone(rel_pct(1.0, 0.0))
        self.assertIsNone(rel_pct(None, 1.0))


if __name__ == "__main__":
    unittest.main()
