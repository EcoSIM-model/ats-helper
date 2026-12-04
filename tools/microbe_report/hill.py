"""Reading the output of one ATS-EcoSIM run with the microbial model on a hillslope: a 2-D slice of columns, ATS only.

The mesh is a row of columns (here 100 columns of 10 m, 18 layers each, one cell wide), the cells of a layer lying along the
slope. Every field is reshaped to [time, layer, column]; layers count from the surface down, columns from the top of the slope
(x = 0) to the outlet. Units and conventions are those of `data.py` (the coupling's molar weights, biomass layout, the source
field [mol m-3 s-1]); what is added here is the position along the slope.

Besides `ats_vis_data.h5` the run folder usually holds two hourly records of the EcoSIM sources integrated over regions of the
mesh: `bgc_sources.dat` (the whole domain, every species) and `bgc_sources_by_region.dat` (a few species by weathering zone and by
200 m segment of the slope), written by `cases/microbe_bgc_hillslope`. They are exact; the daily snapshots of the cell fields
are instantaneous values, so sums of them over a day are not (see `HillRun.snapshot_bias`).
"""
import re
from pathlib import Path

import h5py
import numpy as np

from geochem_report.data import Run, RunError

from .data import (DEFAULT_COMPONENTS, ELEMENTS, HETER_GROUPS, AUTOR_GROUPS, MW, find_input_xml, read_input, record_series, _strlist,
                   _param)

ZONES = [("soil", 0.0, 2.0), ("weathered shale", 2.0, 6.0), ("fresh shale", 6.0, np.inf)]     # depth below the surface [m]
SEGMENT_M = 200.0                                                                              # width of a slope segment


def read_region_record(path, tmax=None):
    """`bgc_sources_by_region.dat` -> (time [d], {(species, region): integral over the region [mol s-1]}); None if absent."""
    path = Path(path)
    if not path.is_file():
        return None
    names, rows = [], []
    for line in path.read_text().splitlines():
        if line.startswith("# Observation Name"):
            names.append(line.split(": ", 1)[1].strip())
        elif line.startswith("#") or line.startswith('"') or not line.strip():
            continue
        else:
            rows.append([float(x) for x in line.split(",")])
    if not rows:
        return None
    a = np.array(rows)
    if tmax is not None:
        a = a[a[:, 0] / 86400.0 <= tmax + 1e-3]
    out = {}
    for i, n in enumerate(names):
        if i and "_source__" in n:
            sp, reg = n.split("_source__", 1)
            out[(sp, reg.replace("_", " "))] = a[:, i]
    return a[:, 0] / 86400.0, out


class HillRun:
    """One hillslope run. Arrays are [time, layer, column] unless said otherwise; `days` are the snapshot times."""

    def __init__(self, path, tmax=None):
        self.run = Run(path, tmax=tmax)
        if not self.run.has_microbes:
            raise RunError(f"{self.run.dir} has no heter_biomass fields: the run was not made with the microbial model, or the "
                           "EcoSIM PK lacks 'visualize ecosim state' = {heter_biomass, autor_biomass}")
        self.dir = self.run.dir
        self.days = self.run.days
        self.nt = len(self.days)
        self.geo = self.run.geometry()
        if self.geo.mode != "slice":
            raise RunError(f"{self.dir}: expected a slice of several columns (a hillslope), found a mesh of mode '{self.geo.mode}' "
                           f"with {self.geo.ncol} column(s)")
        self._mesh()
        self.xml = find_input_xml(self.dir)
        self.inp = read_input(self.xml)
        self.name = self.dir.name if self.dir.name not in ("ats", "") else self.dir.parent.name
        self.components = self._components()
        self.mw = dict(MW)
        self._bio = None
        self._obs = False
        self._robs = False
        self._surf = False

    # ---- mesh --------------------------------------------------------------------------------------------------------------
    def _mesh(self):
        g = self.geo
        self.nC, self.nL = g.ncol, g.nlayer
        if self.nC * self.nL != g.ncell:
            raise RunError(f"{self.nC} columns x {self.nL} layers is not the {g.ncell} cells of the mesh: columns of unequal depth")
        cell = np.full((self.nL, self.nC), -1)
        cell[g.layer, g.col] = np.arange(g.ncell)
        if (cell < 0).any():
            raise RunError("the cells do not form a regular grid of layers and columns")
        self.cell_of = cell
        f = h5py.File(self.dir / "ats_vis_mesh.h5", "r")
        grp = f["0/Mesh"] if "0/Mesh" in f else f[next(iter(f))]["Mesh"]
        nodes = np.array(grp["Nodes"])
        conn = np.array(grp["MixedElements"]).ravel().reshape(-1, 9)[:, 1:]
        P = nodes[conn]                                                     # [cell, 8, xyz]
        self.xc = P[:, :, 0].mean(1)
        self.zc = P[:, :, 2].mean(1)
        dx = np.ptp(P[:, :, 0], axis=1)
        dy = np.ptp(P[:, :, 1], axis=1)
        left = P[:, :, 0] <= P[:, :, 0].min(1, keepdims=True) + 1e-9
        right = P[:, :, 0] >= P[:, :, 0].max(1, keepdims=True) - 1e-9
        zl = np.where(left, P[:, :, 2], np.nan)
        zr = np.where(right, P[:, :, 2], np.nan)
        thick = 0.5 * ((np.nanmax(zl, 1) - np.nanmin(zl, 1)) + (np.nanmax(zr, 1) - np.nanmin(zr, 1)))
        self.cell_dx, self.cell_dz = dx, thick
        self.cell_plan = dx * dy                                            # plan area of the cell [m2]
        self.vol = self.run.f("cell_volume", [0])[0]
        self.x = self.cube1(self.xc)[0]                                      # [column] x of each column's cells
        self.dz = self.cube1(thick)[:, 0]                                    # [layer]
        self.plan = self.cube1(self.cell_plan)[0]                            # [column] plan area [m2]
        self.top = np.concatenate([[0.0], np.cumsum(self.dz)])               # layer edges below the surface
        self.depth = 0.5 * (self.top[:-1] + self.top[1:])
        self.total_depth = float(self.top[-1])
        self.length = float(self.x.max() - self.x.min() + np.median(dx))
        self.area = float(self.plan.sum())                                    # ground area of the slope [m2]
        self.ztop = self.cube1(self.zc + 0.5 * thick)[0]                      # surface elevation of each column [m]
        self.z_layer = self.cube1(self.zc)                                    # [layer, column] elevation of the cell centres
        # the weathering zones of the input, by depth of the cell centre below the surface
        self.zone_of_layer = np.array([next(i for i, (_, lo, hi) in enumerate(ZONES) if lo <= d < hi) for d in self.depth])
        self.seg_of_column = np.minimum((self.x // SEGMENT_M).astype(int), int(np.ceil(self.length / SEGMENT_M)) - 1)
        self.nseg = int(self.seg_of_column.max()) + 1
        self.seg_names = [f"x {int(k * SEGMENT_M):04d}-{int((k + 1) * SEGMENT_M):04d} m" for k in range(self.nseg)]
        self.nodes, self.conn = nodes, conn

    def cube1(self, arr):
        """[cell] -> [layer, column]."""
        return np.asarray(arr)[self.cell_of]

    def cube(self, arr):
        """[..., cell] -> [..., layer, column]."""
        return np.asarray(arr)[..., self.cell_of]

    def f(self, name, rows=None):
        return self.cube(self.run.f(name, rows))

    def has(self, name):
        return self.run.has(name)

    def segment_label(self, k):
        return f"{int(k * SEGMENT_M)}–{int((k + 1) * SEGMENT_M)} m"

    def cells_where(self, zone=None, segment=None):
        """Boolean [layer, column] mask of a weathering zone (index) and/or a slope segment (index)."""
        m = np.ones((self.nL, self.nC), bool)
        if zone is not None:
            m &= (self.zone_of_layer == zone)[:, None]
        if segment is not None:
            m &= (self.seg_of_column == segment)[None, :]
        return m

    def mean_over_slope(self, col_series):
        """[..., column] -> [...]: the mean per m2 of ground over the slope (columns weighted by their plan area)."""
        return (np.asarray(col_series) * self.plan).sum(-1) / self.area

    # ---- species ----------------------------------------------------------------------------------------------------------
    def _components(self):
        have = set(self.run.species)
        n = sum(1 for k in self.run.fields if k.startswith("subsurface_ecosim_mole_fraction_source."))
        comps = self.inp["components"]
        if comps and set(comps) <= have | {"Ar"} and len(comps) == n:
            return comps
        return list(DEFAULT_COMPONENTS[:n])

    def source_field(self, sp):
        keys = self.inp["source_keys"]
        if keys and keys.get(sp):
            return keys[sp]
        return f"subsurface_ecosim_mole_fraction_source.{self.components.index(sp)}"

    def source_density(self, sp):
        """EcoSIM's net source of a species [mol m-3 s-1] (ATS mol), per cell: [time, layer, column]."""
        return self.f(self.source_field(sp))

    def rate(self, sp):
        """The same in EcoSIM's mass unit per day, [g m-3 d-1] (see data.BASIS)."""
        return self.source_density(sp) * self.mw[sp] * 86400.0

    def column_rate(self, sp):
        """Net source of each column [g m-2 d-1]: the layers' rates times their thickness; [time, column]."""
        return (self.rate(sp) * self.dz[None, :, None]).sum(1)

    def inventory_cells(self, sp):
        """Total of a species in each cell [mol] (ATS mol): [time, layer, column]."""
        return self.f(f"total_component_quantity.{sp}")

    def inventory(self, sp):
        """Total of a species per layer, mean over the slope [mol m-2 of ground] (ATS mol): [time, layer]."""
        return self.inventory_cells(sp).sum(2) / self.area

    def mole_fraction(self, sp):
        return self.f(f"mole_fraction.{sp}")

    def concentration(self, sp):
        """In the water, in the mass unit of EcoSIM: mole fraction x molar density x MW  [g m-3 = mg L-1]."""
        return self.mole_fraction(sp) * self.f("molar_density_liquid") * self.mw.get(sp, MW.get(sp, 1.0))

    def surface_inventory(self, sp):
        """Total of a species in the surface water of the whole slope [mol] (ATS mol), [time]; None without the surface output."""
        if self._surf is False:
            p = self.dir / "ats_vis_surface_data.h5"
            self._surf = h5py.File(p, "r") if p.is_file() else None
        if self._surf is None:
            return None
        name = f"surface-total_component_quantity.{sp}"
        if name not in self._surf and name + ".0" not in self._surf:
            return None
        g = self._surf[name if name in self._surf else name + ".0"]
        keys = sorted(g.keys(), key=int)
        if len(keys) < self.nt:
            return None
        return np.array([np.array(g[k], dtype=float).sum() for k in keys[:self.nt]])

    # ---- hourly records ---------------------------------------------------------------------------------------------------
    def obs(self):
        """`bgc_sources.dat`: (time [d], {species: whole-slope integral [mol s-1]}), or None."""
        if self._obs is False:
            self._obs = self.run.sources()
        return self._obs

    def region_obs(self):
        """`bgc_sources_by_region.dat`: (time [d], {(species, region): [mol s-1]}), or None."""
        if self._robs is False:
            self._robs = read_region_record(self.dir / "bgc_sources_by_region.dat", self.run.tmax)
        return self._robs

    def region_species(self):
        r = self.region_obs()
        return [] if r is None else sorted({k[0] for k in r[1]}, key=self.components.index)

    def region_series(self, sp, region):
        """Daily view (see data.record_series) of the hourly integral over a region, in mol s-1 (ATS mol) of the whole region."""
        r = self.region_obs()
        if r is None or (sp, region) not in r[1]:
            return None
        return record_series(r[0], r[1][(sp, region)])

    def source_series(self, sp):
        """The whole slope's net source of a species as a daily view of the hourly record, per m2 of ground [mol m-2 s-1]; cum in
        mol m-2. Without the record the daily snapshots stand in (exact False)."""
        got = self.obs()
        if got is not None and sp in got[1]:
            s = record_series(got[0], got[1][sp])
            for k in ("mean", "lo", "hi", "cum"):
                s[k] = s[k] / self.area
            return s
        col = (self.source_density(sp) * self.dz[None, :, None]).sum(1)         # [time, column] mol m-2 s-1
        s = self.mean_over_slope(col)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (s[1:] + s[:-1]) * np.diff(self.days) * 86400.0)])
        return {"edges": self.days, "mean": s[:-1], "lo": s[:-1], "hi": s[:-1], "cum_t": self.days, "cum": cum, "exact": False}

    def snapshot_totals(self, sp):
        """(cumulative source from the daily snapshots, each held for the day until the next; exact hourly cumulative to the last
        snapshot), both in ATS mol over the whole slope; None without the hourly record."""
        got = self.obs()
        if got is None or sp not in got[1]:
            return None
        snap = (self.source_density(sp) * self.dz[None, :, None] * self.plan[None, None, :]).sum((1, 2))          # [mol s-1]
        snap_cum = float((snap[:-1] * np.diff(self.days) * 86400.0).sum())
        cum = np.cumsum(got[1][sp] * np.diff(got[0], prepend=got[0][0]) * 86400.0)
        return snap_cum, float(np.interp(self.days[-1], got[0], cum))

    def net_over_gross(self, sp):
        """|net| / (sum of |rate| x step) of a species' whole-slope hourly record: near 0 where its production and consumption cancel."""
        got = self.obs()
        if got is None or sp not in got[1]:
            return None
        r = got[1][sp]
        dt = np.diff(got[0], prepend=got[0][0])
        gross = float(np.sum(np.abs(r) * dt))
        return abs(float(np.sum(r * dt))) / gross if gross else None

    def snapshot_bias(self, sp):
        """Snapshot total over exact total (see snapshot_totals); below 1 the snapshots miss production (they are taken at one time of
        day). None without the hourly record."""
        t = self.snapshot_totals(sp)
        return None if t is None or not t[1] else t[0] / t[1]

    # ---- biomass ----------------------------------------------------------------------------------------------------------
    def biomass(self):
        """Loads the biomass summed over the pools and complexes: Hg[element, guild, time, layer, column] and Ag likewise (g m-2 of
        ground per layer), the slope-wide pool and complex totals Hp[e, pool, time] and Hc[e, complex, time] (mean g m-2)."""
        if self._bio is None:
            nh = sum(1 for k in self.run.fields if k.startswith("heter_biomass."))
            na = sum(1 for k in self.run.fields if k.startswith("autor_biomass."))
            self.n_heter, self.n_autor = nh // 45, na // 9
            if nh != 45 * self.n_heter or na != 9 * self.n_autor or not self.n_heter or not self.n_autor:
                raise RunError(f"unexpected biomass layout: {nh} heterotroph and {na} autotroph components (expected 45 and 9 per guild)")
            nH, nA, nt, ncell = self.n_heter, self.n_autor, self.nt, self.geo.ncell
            Hg = np.zeros((3, nH, nt, ncell), np.float32)
            Hp = np.zeros((3, 3, nt))
            Hc = np.zeros((3, 5, nt))
            w = self.cell_plan / self.area                                   # weights of the cells in the slope mean
            for k in range(nh):
                e, b, c = k % 3, (k // 3) % (3 * nH), k // (9 * nH)
                v = self.run.f(f"heter_biomass.{k}")
                Hg[e, b // 3] += v
                s = (v * w).sum(1)
                Hp[e, b % 3] += s
                Hc[e, c] += s
            Ag = np.zeros((3, nA, nt, ncell), np.float32)
            for k in range(na):
                Ag[k % 3, (k // 3) // 3] += self.run.f(f"autor_biomass.{k}")
            self._bio = (Hg, Ag, Hp, Hc)
        return self._bio

    def _slope_mean(self, a):
        """[..., time, cell] -> [..., time]: sum over the layers, mean per m2 over the slope."""
        return (a * (self.cell_plan / self.area)).sum(-1)

    @property
    def heter_groups(self):
        self.biomass()
        n = self.n_heter
        return HETER_GROUPS[:n] + [(f"heterotroph guild {j + 1}", "", False) for j in range(len(HETER_GROUPS), n)]

    @property
    def autor_groups(self):
        self.biomass()
        n = self.n_autor
        return AUTOR_GROUPS[:n] + [(f"autotroph guild {j + 1}", "", False) for j in range(len(AUTOR_GROUPS), n)]

    def heter_total(self, e):
        return self._slope_mean(self.biomass()[0][e].sum(0))

    def heter_by_group(self, e):
        return self._slope_mean(self.biomass()[0][e])

    def heter_by_pool(self, e):
        return self.biomass()[2][e]

    def heter_by_complex(self, e):
        return self.biomass()[3][e]

    def autor_total(self, e):
        return self._slope_mean(self.biomass()[1][e].sum(0))

    def autor_by_group(self, e):
        return self._slope_mean(self.biomass()[1][e])

    def heter_cells(self, e=0, guild=None):
        """[time, layer, column] biomass of one element, of all guilds or one (g m-2 per layer)."""
        Hg = self.biomass()[0][e]
        return self.cube(Hg.sum(0) if guild is None else Hg[guild]).astype(float)

    def autor_cells(self, e=0, guild=None):
        Ag = self.biomass()[1][e]
        return self.cube(Ag.sum(0) if guild is None else Ag[guild]).astype(float)

    def column_biomass(self, cells):
        """[time, layer, column] -> [time, column]: summed over the layers (g m-2 of ground)."""
        return cells.sum(1)

    # ---- status -----------------------------------------------------------------------------------------------------------
    def status(self):
        h = self.run.health()
        if not h:
            return None
        if h["aborted"]:
            return f"aborted: {h['aborted']} (last day {h['last_day']})"
        return ("finished" if h["finished"] else "not finished") + f", last day {h['last_day']}"
