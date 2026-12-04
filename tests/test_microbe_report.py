"""Tests of tools/microbe_report (the ATS-EcoSIM microbial report): the biomass layout and the functional-group names, the mass
conversion of the source terms, the species order taken from the input, the hourly record, and the page. The runs are small synthetic
outputs written here (ATS visualization files, a source observation file and an input); no model is run."""
import importlib.util
import json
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
    from geochem_report.data import RunError
    from microbe_report import data, figures, mechanisms, report

YEAR = 365.25
DAYS = [0, 1, 2, 3, 4]
NLAY = 4
DZ = 0.5
N_H, N_A = 8, 6


def write_mesh(path, ncols=1, nlay=NLAY, dz=DZ):
    """Columns of nlay hexahedra one metre square, side by side, surface at z = 10, cells ordered column by column, top first."""
    nodes, idx = [], {}
    for i in range(ncols + 1):
        for j in (0, 1):
            for k in range(nlay + 1):
                idx[(i, j, k)] = len(nodes)
                nodes.append([float(i), float(j), 10.0 - k * dz])
    conn = []
    for i in range(ncols):
        for k in range(nlay):
            conn.append([9] + [idx[(i + a, b, k + c)] for a in (0, 1) for b in (0, 1) for c in (0, 1)])
    with h5py.File(path, "w") as f:
        f["0/Mesh/Nodes"] = np.array(nodes)
        f["0/Mesh/MixedElements"] = np.array(conn, dtype="int32").reshape(-1, 1)


# source of each species per m3 [mol m-3 s-1] in the four layers, constant in time
SRC = {"CO2": [2e-6, 2e-6, 2e-6, 2e-6], "CH4": [1e-6, 1e-6, -5e-7, -5e-7], "O2": [-1e-6, -1e-6, -1e-6, -1e-6],
       "H2": [2e-7, -1e-7, 2e-7, -1e-7], "NH4": [3e-7, 3e-7, 3e-7, 3e-7],
       "N2": [0.0, 1e-7, 2e-7, 1e-7], "N2O": [1e-8, -2e-8, 1e-8, 0.0], "Ar": [0.0] * 4, "NH3": [0.0] * 4,
       "NO3": [-2e-7, -2e-7, -1e-7, -1e-7], "NO2": [1e-7, 2e-7, -1e-7, 0.0]}


def write_run(root, order=("CO2", "CH4", "O2"), microbes=True, record=True, xml=False, ncols=1, hours=24 * DAYS[-1]):
    """A column run: biomass of 8 heterotroph and 6 autotroph groups (the last heterotroph group zero), three species, their sources,
    and (record) the hourly integral of the sources."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    write_mesh(root / "ats_vis_mesh.h5", ncols)
    ncell = ncols * NLAY
    depth = np.tile(np.arange(NLAY) * DZ + DZ / 2, ncols)

    def put(f, name, fn):
        g = f.create_group(name)
        for c, d in enumerate(DAYS):
            ds = g.create_dataset(str(c * 24), data=np.asarray(fn(d), float).reshape(-1, 1))
            ds.attrs["Time"] = d / YEAR

    with h5py.File(root / "ats_vis_data.h5", "w") as f:
        put(f, "cell_volume.0", lambda d: np.full(ncell, DZ))
        put(f, "saturation_liquid.0", lambda d: np.full(ncell, 0.8))
        put(f, "saturation_ice.0", lambda d: np.zeros(ncell))
        put(f, "porosity.0", lambda d: np.full(ncell, 0.5))
        put(f, "temperature.0", lambda d: np.full(ncell, 280.0 + d))
        put(f, "molar_density_liquid.0", lambda d: np.full(ncell, 55500.0))
        put(f, "darcy_velocity.z", lambda d: np.full(ncell, 1e-9))
        for i, sp in enumerate(order):
            put(f, f"mole_fraction.{sp}", lambda d: np.full(ncell, 1e-5) * (1 + d))
            put(f, f"total_component_quantity.{sp}", lambda d: np.full(ncell, 0.01) * (1 + d))
            put(f, f"subsurface_ecosim_mole_fraction_source.{i}", lambda d, sp=sp: np.tile(SRC[sp], ncols))
        if microbes:
            for k in range(45 * N_H):
                e, b, c = k % 3, (k // 3) % (3 * N_H), k // (9 * N_H)
                guild = b // 3
                put(f, f"heter_biomass.{k}", lambda d, e=e, c=c, guild=guild: (0.0 if guild == N_H - 1 or c != 4 else (guild + 1.0) * (e + 1.0)
                                                                                    * (1 + 0.1 * d)) * np.exp(-depth))
            for k in range(9 * N_A):
                e, guild = k % 3, (k // 3) // 3
                put(f, f"autor_biomass.{k}", lambda d, e=e, guild=guild: (guild + 1.0) * (e + 1.0) * np.exp(-depth))
    if record:
        lines = ["# Observation File: bgc_sources.dat column names:", "# Observation Name: time [s]"]
        for i, sp in enumerate(order):
            lines += [f"# Observation Name: {sp}_source", f"# Variable: subsurface_ecosim_mole_fraction_source.{i}"]
        lines.append('"time [s]",' + ",".join(f'"{sp}_source"' for sp in order))
        for h in range(hours + 1):
            vals = [0.0 if h == 0 else float(np.sum(np.array(SRC[sp]) * DZ)) for sp in order]
            lines.append(f"{h * 3600.0}," + ",".join(f"{v:.12e}" for v in vals))
        (root / "bgc_sources.dat").write_text("\n".join(lines) + "\n")
    if xml:
        names = ", ".join(order)
        keys = "".join(
            f'<ParameterList name="field {i + 1} info"><Parameter name="field key" type="string" '
            f'value="subsurface_ecosim_mole_fraction_source.{i}"/></ParameterList>' for i in range(len(order)))
        (root.parent / "ats_match.xml").write_text(
            '<ParameterList name="main"><ParameterList name="PKs"><ParameterList name="subsurface transport">'
            f'<Parameter name="component names" type="Array(string)" value="{{{names}}}"/>'
            '<Parameter name="component molar masses" type="Array(double)" value="{44.01, 16.04, 32.0}"/>'
            '<Parameter name="number of gaseous components" type="int" value="0"/>'
            '<ParameterList name="molecular diffusion"><Parameter name="aqueous names" type="Array(string)" value="{}"/></ParameterList>'
            '<ParameterList name="source terms"><ParameterList name="component mass source"><ParameterList name="Source">'
            f'<Parameter name="component names" type="Array(string)" value="{{{names}}}"/>'
            f'<ParameterList name="field">{keys}</ParameterList></ParameterList></ParameterList></ParameterList>'
            '</ParameterList><ParameterList name="EcoSIM for ATS"><Parameter name="starting day of year [0-364]" type="int" value="150"/>'
            '<Parameter name="starting year" type="int" value="1990"/></ParameterList></ParameterList></ParameterList>')
    return root


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestMicrobeData(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_the_heterotroph_groups_have_their_functional_group_names(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        names = [g[0] for g in m.heter_groups]
        self.assertEqual(["Aerobic bacteria", "Facultative denitrifiers", "Aerobic fungi", "Fermenters", "Acetoclastic methanogens",
                          "Aerobic N2-fixers", "Anaerobic N2-fixers", "Mixotrophic cyanobacteria"], names)
        self.assertEqual(["AOB", "NOB", "Aerobic methanotrophs", "ANME-2d", "Hydrogenotrophic methanogens", "NC10"],
                         [g[0] for g in m.autor_groups])
        self.assertFalse(any("guild" in n.lower() for n in names))

    def test_biomass_is_indexed_by_element_group_pool_and_complex(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        H, A = m.biomass()
        self.assertEqual((3, N_H, 3, 5, len(DAYS), NLAY), H.shape)
        self.assertEqual((3, N_A, 3, len(DAYS), NLAY), A.shape)
        depth = np.arange(NLAY) * DZ + DZ / 2
        w = np.exp(-depth).sum()
        by = m.heter_by_group(0)                                   # carbon of each group over time: (guild + 1) * 1 * 3 pools * w
        np.testing.assert_allclose(by[:, 0], [3 * (g + 1) * w for g in range(N_H - 1)] + [0.0])
        np.testing.assert_allclose(m.heter_by_group(2)[2, 0], 3 * 3 * 3 * w)                       # phosphorus, third group
        np.testing.assert_allclose(m.heter_by_complex(0)[:, 0], [0, 0, 0, 0, by[:, 0].sum()])      # only the last complex is seeded
        np.testing.assert_allclose(m.autor_by_group(1)[:, 0], [3 * (g + 1) * 2 * w for g in range(N_A)])
        np.testing.assert_allclose(m.heter_total(0), by.sum(0))

    def test_layers_are_ordered_from_the_surface(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        np.testing.assert_allclose(m.depth, [0.25, 0.75, 1.25, 1.75])
        np.testing.assert_allclose(m.dz, DZ)
        self.assertAlmostEqual(1.0, m.area)

    def test_sources_follow_the_input_components_not_the_alphabet(self):
        run = write_run(self.tmp / "b" / "ats", order=("O2", "CO2", "CH4"), xml=True)
        m = data.MicrobeRun(run)
        self.assertEqual(["O2", "CO2", "CH4"], m.components)
        self.assertEqual("subsurface_ecosim_mole_fraction_source.1", m.source_field("CO2"))
        np.testing.assert_allclose(m.source_density("CO2")[0], SRC["CO2"])
        self.assertEqual(150, m.inp["start_doy"])
        self.assertEqual(0, m.inp["gaseous"])

    def test_without_an_input_the_ecosim_tracer_order_is_used(self):
        m = data.MicrobeRun(write_run(self.tmp / "c" / "ats"))
        self.assertEqual(["CO2", "CH4", "O2"], m.components)

    def test_the_source_is_converted_with_the_coupling_weight(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        seconds = DAYS[-1] * 86400.0
        mol = 4 * 2e-6 * DZ * seconds                                   # mol m-2 over the run
        cum, d_inv, exch = report.gas_totals(m, "CO2")
        self.assertAlmostEqual(mol * 44.01, cum, delta=1e-6 * cum)       # g C, not mol x 12.011
        self.assertAlmostEqual(-4 * 1e-6 * DZ * seconds * 32.0, report.gas_totals(m, "O2")[0], delta=1e-6)
        self.assertAlmostEqual((4 * 0.01 * 4) * 44.01, d_inv, delta=1e-9)     # inventory (1 + d) x 0.01 mol per cell, 4 cells
        self.assertAlmostEqual(d_inv - cum, exch)

    def test_the_hourly_record_gives_daily_means_and_a_cumulative_sum(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        ser = m.source_series("CH4")
        self.assertTrue(ser["exact"])
        net = (2 * 1e-6 - 2 * 5e-7) * DZ                                 # mol m-2 s-1 over the column
        np.testing.assert_allclose(ser["mean"], net)
        self.assertEqual(DAYS[-1], len(ser["mean"]))
        self.assertAlmostEqual(net * DAYS[-1] * 86400.0, ser["cum"][-1], delta=1e-9)
        self.assertLess(m.check_sources(), 1e-12)                        # the fields are the ones the record integrates

    def test_a_run_without_the_hourly_record_falls_back_on_the_snapshots(self):
        m = data.MicrobeRun(write_run(self.tmp / "d" / "ats", record=False))
        ser = m.source_series("CO2")
        self.assertFalse(ser["exact"])
        self.assertIsNone(m.check_sources())
        self.assertAlmostEqual(4 * 2e-6 * DZ * DAYS[-1] * 86400.0, ser["cum"][-1], delta=1e-9)

    def test_a_run_without_microbes_is_refused(self):
        with self.assertRaises(RunError):
            data.MicrobeRun(write_run(self.tmp / "e" / "ats", microbes=False))

    def test_a_landscape_is_refused(self):
        with self.assertRaises(RunError) as cm:
            data.MicrobeRun(write_run(self.tmp / "f" / "ats", ncols=2))
        self.assertIn("single-column report", str(cm.exception))

    def test_calendar_labels(self):
        self.assertEqual("1 Jan", data.calendar_label(0))
        self.assertEqual("10 Jun", data.calendar_label(160))
        self.assertEqual("31 Dec", data.calendar_label(364))
        self.assertEqual("1 Jan", data.calendar_label(365))


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestMicrobeReport(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_the_report_names_the_groups_and_writes_the_metrics(self):
        run = write_run(self.tmp / "case" / "ats", xml=True)
        out = self.tmp / "out"
        path = report.build_report(run, out=out, name="t")
        text = path.read_text()
        for name in ("Aerobic bacteria", "Facultative denitrifiers", "Aerobic fungi", "Fermenters", "Acetoclastic methanogens",
                     "Mixotrophic cyanobacteria", "AOB", "Hydrogenotrophic methanogens"):
            self.assertIn(name, text)
        self.assertNotIn("heterotroph guild", text)
        self.assertIn("is zero in every layer at every time", text)       # the unseeded group is said to be zero
        self.assertIn("ATS-EcoSIM microbial model: case", text)          # titled with the test's folder, not with 'ats'
        self.assertIn("from day 150 of 1990", text)                      # the start date comes from the input
        met = json.loads((out / "metrics.json").read_text())
        self.assertAlmostEqual(4 * 2e-6 * DZ * DAYS[-1] * 86400.0 * 44.01, met["gases"]["CO2"]["cumulative_g_m2"], delta=1e-6)
        self.assertIn("Aerobic bacteria", met["heter_groups"])
        self.assertGreater(len(met["budget_atsmol_m2"]), 0)

    def test_every_species_gets_its_own_figure_and_mechanism(self):
        run = write_run(self.tmp / "case" / "ats", order=("CO2", "CH4", "O2", "H2", "NH4"), xml=True)
        text = report.build_report(run, out=self.tmp / "o3", name="m").read_text()
        self.assertIn('alt="net source of H2"', text)
        self.assertIn('alt="net source of NH4"', text)
        for gas in ("CO2", "CH4", "O2"):
            self.assertIn(f'alt="net source of {gas}"', text)                      # the gases have their own figures too
        self.assertEqual(5, text.count("What decides the sign."))                # a block for each of the five species
        self.assertIn("Hydrogenotrophic methanogens", text)                      # the H2 consumer is named
        self.assertNotIn("production and consumption of CO2, O2 and CH4", text)    # no combined figure any more

    def test_the_report_is_written_where_asked_and_by_default_to_docs_reports(self):
        run = write_run(self.tmp / "g" / "ats")
        out = self.tmp / "elsewhere"
        self.assertEqual(out / "report.html", report.build_report(run, out=out, name="x"))
        self.assertEqual(report.DOCS_REPORTS / "x_y", report.DOCS_REPORTS / report.slug("x y"))

    def _log(self, root, times):
        (root / "run.log").write_text("\n".join(f"EcoSIM for ATS     |   Hour completed at total_time: {t!r}, Year: 1980, Day: 0, Hour: 1"
                                              for t in times) + "\n")

    def test_an_hourly_log_passes_the_clock_check(self):
        root = write_run(self.tmp / "a" / "ats")
        self._log(root, [3600.0 * k for k in range(1, 121)])
        k = data.ecosim_clock(data.Run(root))
        self.assertEqual((120, 120, {3600: 119}, 0), (k["n"], k["expected"], k["gaps"], k["off_grid"]))
        text = report.build_report(root, out=self.tmp / "out_ok").read_text()
        self.assertIn("EcoSIM ran every hour", text)
        self.assertNotIn("EcoSIM is an hourly model", text)
        self.assertIn("120", json.loads((self.tmp / "out_ok" / "metrics.json").read_text())["ecosim_clock"].__repr__())

    def test_a_log_with_late_runs_fails_the_clock_check(self):
        root = write_run(self.tmp / "b" / "ats")
        self._log(root, [4500.0 * k for k in range(1, 97)])                 # the drifting clock: every 4500 s
        k = data.ecosim_clock(data.Run(root))
        self.assertEqual({4500: 95}, k["gaps"])
        self.assertGreater(k["off_grid"], 0)
        text = report.build_report(root, out=self.tmp / "out_bad").read_text()
        self.assertIn("EcoSIM is an hourly model", text)
        self.assertIn("<span class='bad'>FAIL</span>", text)

    def test_a_run_without_a_log_has_no_clock_row(self):
        root = write_run(self.tmp / "c" / "ats")
        self.assertIsNone(data.ecosim_clock(data.Run(root)))

    def test_a_run_without_a_record_says_so(self):
        run = write_run(self.tmp / "h" / "ats", record=False)
        text = report.build_report(run, out=self.tmp / "o2", name="n").read_text()
        self.assertIn("No hourly source record", text)


if __name__ == "__main__":
    unittest.main()


@unittest.skipUnless(HAVE, "needs numpy, h5py and matplotlib")
class TestMechanisms(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def test_sign_summary_and_windows(self):
        y = np.array([1, 1, 1, 1, -1, -1, -1, 1, 1, 0, 1], float)
        sg = mechanisms.sign_summary(y)
        self.assertAlmostEqual(7 / 11, sg["pos"])
        self.assertAlmostEqual(3 / 11, sg["neg"])
        self.assertEqual(2, sg["changes"])
        self.assertEqual([(0, 3, 1), (4, 6, -1)], mechanisms.sign_runs(y)[:2])
        wins, minority = mechanisms.minority_windows(y)
        self.assertEqual(-1, minority)
        self.assertEqual([(4, 6, 1)], wins)                                   # runs of the sign that occurs less often
        wins, minority = mechanisms.minority_windows(np.array([1.0] * 50 + [-1.0] + [1.0] * 50))
        self.assertEqual((-1, [(50, 50, 1)]), (minority, wins))                # a single day is kept

    def test_every_transported_species_has_a_mechanism_with_production_and_consumption(self):
        for sp in data.DEFAULT_COMPONENTS:
            if sp in ("Ar", "NH3"):
                self.assertIn(sp, mechanisms.NOTE_NO_SOURCE)
                continue
            info = mechanisms.MECH[sp]
            self.assertTrue(info["term"] and info["consume"] and info["flip"], sp)

    def test_hourly_alternation_is_measured_on_the_record(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats", order=("CO2", "CH4", "O2", "H2", "NH4"), xml=True))
        alt = mechanisms.alternation(m, "CO2")
        self.assertEqual((0.0, 0.0), alt)                                      # one sign all the time
        self.assertIsNone(mechanisms.alternation(data.MicrobeRun(write_run(self.tmp / "b" / "ats", record=False)), "CO2"))

    def test_layer_bands_name_the_layers_of_each_sign(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        self.assertIsNone(mechanisms.layer_bands(m, "CO2"))                    # every layer the same sign
        self.assertEqual("positive in layers 1-2 (0.0-1.0 m), negative in layers 3-4 (1.0-2.0 m)", mechanisms.layer_bands(m, "CH4"))

    def test_production_is_blue_and_consumption_red(self):
        from matplotlib.colors import to_rgb
        for c in (figures.PROD, figures.PROD_D):
            r, g, b = to_rgb(c)
            self.assertGreater(b, r)                                          # blue
        for c in (figures.CONS, figures.CONS_D):
            r, g, b = to_rgb(c)
            self.assertGreater(r, b)                                          # red
        hi, lo = to_rgb(figures.CM_SRC(1.0)), to_rgb(figures.CM_SRC(0.0))      # the end of the scale for production / consumption
        self.assertGreater(hi[2], hi[0])
        self.assertGreater(lo[0], lo[2])
        t_hi = to_rgb(figures.CM_DIV(1.0))                                     # temperature and flow keep warm = red
        self.assertGreater(t_hi[0], t_hi[2])

    def test_a_species_figure_draws_production_above_zero_in_the_production_colour(self):
        m = data.MicrobeRun(write_run(self.tmp / "a" / "ats"))
        fig = figures.species_figure(m, "CO2")
        ax = fig.axes[0]
        fills = [c for c in ax.collections if hasattr(c, "get_facecolor")]
        from matplotlib.colors import to_rgba
        self.assertTrue(any(np.allclose(f.get_facecolor()[0][:3], to_rgba(figures.PROD)[:3]) for f in fills))
        figures.plt.close(fig)
