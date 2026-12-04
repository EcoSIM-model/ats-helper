"""Reading the output of an ATS(-EcoSIM) run with or without reactive-transport chemistry.

A run folder holds `ats_vis_data.h5` and `ats_vis_mesh.h5` (subsurface visualization), usually `bgc_sources.dat` (EcoSIM source
observations) and a log. Nothing here is specific to one site: species, minerals and the presence of chemistry, microbes and a pH
field are discovered from the field names. Needs numpy and h5py.
"""
import re
import warnings
from pathlib import Path

import h5py
import numpy as np

YEAR_DAYS = 365.25          # the "Time" attribute of the visualization files is in years of 365.25 days
PH_SENTINEL_MAX = 0.0       # the engine's pH field holds -999.9 until its first step; anything <= 0 is "not set"


class RunError(Exception):
    pass


def find_vis(path):
    """The ats_vis_data.h5 of a run folder: the folder itself or up to three levels below it (cases/<case>/, pairs/<t>/ats/)."""
    p = Path(path)
    if p.is_file() and p.name == "ats_vis_data.h5":
        return p
    for pattern in ("ats_vis_data.h5", "*/ats_vis_data.h5", "*/*/ats_vis_data.h5", "*/*/*/ats_vis_data.h5"):
        found = sorted(p.glob(pattern))
        if found:
            return found[0]
    raise RunError(f"no ats_vis_data.h5 under {path}")


class Run:
    """One run's visualization output, read lazily. `days` are the snapshot times of the subsurface visualization."""

    def __init__(self, path, label=None, tmax=None):
        vis = find_vis(path)
        self.dir = vis.parent
        self.label = label or self.dir.name
        self.h5 = h5py.File(vis, "r")
        self.fields = sorted(self.h5.keys())
        ref = next((k for k in ("saturation_liquid.0", "saturation_liquid", "pressure.0", "pressure") if k in self.h5), None)
        if ref is None:
            ref = next((k for k in self.fields if isinstance(self.h5[k], h5py.Group) and len(self.h5[k])), None)
        if ref is None:
            raise RunError(f"{vis} has no snapshots")
        self.keys = sorted(self.h5[ref].keys(), key=int)
        self.ncell = int(np.array(self.h5[ref][self.keys[0]]).size)
        self.days = np.array([self.h5[ref][k].attrs["Time"] for k in self.keys]) * YEAR_DAYS
        self.tmax = tmax                                  # only the first `tmax` days are read (snapshots and hourly records)
        if tmax is not None:
            keep = self.days <= tmax + 1e-3
            if not keep.any():
                raise RunError(f"{vis} has no snapshot within the first {tmax:g} days")
            self.keys = [k for k, ok in zip(self.keys, keep) if ok]
            self.days = self.days[keep]
        self.species = self._names("total_component_concentration.") or self._names("mole_fraction.")
        self.minerals = self._names("mineral_volume_fractions.")
        self.has_chemistry = bool(self.minerals) or self.has("pH") or self.has("total_component_concentration.H+")
        self.has_ph = self.has("pH")
        self.has_microbes = any(k.startswith("heter_biomass") for k in self.fields)
        self._geometry = None

    # ---- fields
    def _names(self, prefix):
        return sorted(k[len(prefix):] for k in self.fields if k.startswith(prefix))

    def has(self, name):
        return name in self.h5 or (name + ".0") in self.h5

    def f(self, name, rows=None):
        """[time, cell] array of a scalar field (a one-component field is stored as '<name>.0'); rows = snapshot indices."""
        g = self.h5[name if name in self.h5 else name + ".0"]
        keys = self.keys if rows is None else [self.keys[i] for i in rows]
        return np.array([np.array(g[k], dtype=float).ravel() for k in keys])

    def conc(self, species, rows=None):
        """Aqueous total concentration [mol/L]: the engine's totals, or mole fraction x molar density (a run without chemistry)."""
        n = f"total_component_concentration.{species}"
        if self.has(n):
            return self.f(n, rows)
        return self.f(f"mole_fraction.{species}", rows) * self.f("molar_density_liquid", rows) * 1e-3

    def ph(self, rows=None):
        """pH with the 'not set yet' sentinel replaced by NaN."""
        v = self.f("pH", rows)
        return np.where(v > PH_SENTINEL_MAX, v, np.nan)

    def carbon_biomass(self, name, rows=None):
        """[time, cell] carbon of a biomass field stored as C, N, P (the element is the fastest index) per guild and pool."""
        n = len([k for k in self.fields if k.startswith(name + ".")])
        if n == 0:
            raise RunError(f"{self.label}: no {name} fields")
        total = 0
        for c in range(0, n, 3):
            total = total + self.f(f"{name}.{c}", rows)
        return total

    def rows_at(self, days, tol=1e-3):
        """Snapshot indices of this run at the given times (nearest); raises if one is missing."""
        idx = np.searchsorted(self.days, days)
        idx = np.clip(idx, 0, len(self.days) - 1)
        left = np.clip(idx - 1, 0, len(self.days) - 1)
        pick = np.where(np.abs(self.days[left] - days) < np.abs(self.days[idx] - days), left, idx)
        if np.any(np.abs(self.days[pick] - days) > max(tol, 1e-6 * self.days[-1])):
            raise RunError(f"{self.label}: snapshot times differ from the reference run's")
        return pick

    # ---- observations and log
    def sources(self):
        """bgc_sources.dat -> (days, {name: [time] domain-integrated EcoSIM source [mol/s]}), or None."""
        f = self.dir / "bgc_sources.dat"
        if not f.is_file():
            return None
        names, rows = [], []
        for line in f.read_text().splitlines():
            if line.startswith("# Observation Name"):
                names.append(line.split(": ", 1)[1].strip())
            elif line.startswith("#") or line.startswith('"') or not line.strip():
                continue
            else:
                rows.append([float(x) for x in line.split(",")])
        if not rows:
            return None
        a = np.array(rows)
        if self.tmax is not None:
            a = a[a[:, 0] / 86400.0 <= self.tmax + 1e-3]
        return a[:, 0] / 86400.0, {n.replace("_source", ""): a[:, i] for i, n in enumerate(names) if i > 0 and n.endswith("_source")}

    def log_path(self):
        d = self.dir
        for _ in range(4):
            for name in ("run.log", "ats.log", "out.log"):
                if (d / name).is_file():
                    return d / name
            d = d.parent
        return None

    def health(self):
        """What the run's log says: last time reached, whether ATS finished, the first fatal message; None without a log."""
        log = self.log_path()
        if log is None:
            return None
        out = {"log": str(log), "last_day": None, "finished": False, "aborted": None, "ecosim_ph": None}
        cycle = re.compile(r"Cycle = (\d+),\s+Time \[days\] = ([0-9.eE+-]+)")
        fatal = re.compile(r"(Too many reaction cuts[^\n]*|Maximum number of reaction time step cuts|ENDRUN|Linear system is not SPD|"
                           r"TransportExplicit_PK solver failed|what\(\):[^\n]*)")
        from collections import deque
        tail = deque(maxlen=80)
        with open(log, errors="replace") as fh:
            for line in fh:
                tail.append(line)
                m = cycle.search(line)
                if m:
                    out["last_day"] = float(m.group(2))
                elif out["aborted"] is None:
                    f = fatal.search(line)
                    if f:
                        out["aborted"] = f.group(1).strip()
                if "EcoSIM pH:" in line and out["ecosim_ph"] is None:
                    out["ecosim_ph"] = line.split("EcoSIM pH:", 1)[1].strip()
        # ATS ends with its timer table (a "wallclock duration" line); earlier timer lines of the set-up do not count
        out["finished"] = out["aborted"] is None and any("wallclock duration" in l for l in tail)
        return out

    def constant_ph(self):
        """The fixed pH EcoSIM used in this run, if its log says 'EcoSIM pH: constant X'."""
        h = self.health()
        if h and h["ecosim_ph"]:
            m = re.match(r"constant\s+([0-9.]+)", h["ecosim_ph"])
            if m:
                return float(m.group(1))
        return None

    # ---- geometry
    def geometry(self):
        if self._geometry is None:
            self._geometry = Geometry(self.dir / "ats_vis_mesh.h5", self.ncell)
        return self._geometry


class Geometry:
    """Cells of an extruded 2-D (or 1-D column) hexahedral mesh: polygons in (x, depth), column and layer of each cell.

    Depth is measured from the top edge of each cell's column. A mesh this cannot parse gives `mode == 'index'`: no maps, and
    layers are the cells' order."""

    def __init__(self, mesh_file, ncell):
        self.ncell = ncell
        self.mode = "index"
        self.polys = None
        try:
            f = h5py.File(mesh_file, "r")
            grp = f["0/Mesh"] if "0/Mesh" in f else f[next(iter(f))]["Mesh"]
            nodes = np.array(grp["Nodes"])
            conn = np.array(grp["MixedElements"]).ravel()
            if len(conn) % 9 or len(conn) // 9 != ncell:
                raise ValueError("not hexahedra")
            conn = conn.reshape(-1, 9)[:, 1:]
        except Exception:
            self.col = np.zeros(ncell, int)
            self.layer = np.arange(ncell)
            self.depth = np.arange(ncell, dtype=float)
            self.ncol, self.nlayer = 1, ncell
            return
        cx = nodes[conn][:, :, 0].mean(1)
        cy = nodes[conn][:, :, 1].mean(1)
        cz = nodes[conn][:, :, 2].mean(1)
        xext = np.ptp(nodes[conn][:, :, 0], axis=1)
        yext = np.ptp(nodes[conn][:, :, 1], axis=1)
        wx = float(np.median(xext)) or 1.0
        wy = float(np.median(yext)) or 1.0
        kx = np.rint((cx - cx.min()) / wx).astype(int)
        ky = np.rint((cy - cy.min()) / wy).astype(int)
        keys = kx * (ky.max() + 1) + ky
        uniq, self.col = np.unique(keys, return_inverse=True)
        self.ncol = len(uniq)
        self.mode = "column" if self.ncol == 1 else ("slice" if ky.max() == 0 else "volume")
        self.layer = np.zeros(ncell, int)
        for k in range(self.ncol):
            idx = np.where(self.col == k)[0]
            self.layer[idx[np.argsort(-cz[idx])]] = np.arange(len(idx))
        self.nlayer = int(self.layer.max()) + 1
        self.cx, self.cz = cx, cz
        # polygons in (x, depth below the column's top edge); the face at the minimum y
        polys, depth = [], np.zeros(ncell)
        top_line = {}
        for k in range(self.ncol):
            idx = np.where(self.col == k)[0]
            top = idx[np.argmin(self.layer[idx])]
            p = nodes[conn[top]]
            p = p[p[:, 1] <= p[:, 1].min() + 1e-9][:, [0, 2]]
            xl, xr = p[:, 0].min(), p[:, 0].max()
            zl = p[p[:, 0] <= xl + 1e-9][:, 1].max()
            zr = p[p[:, 0] >= xr - 1e-9][:, 1].max()
            top_line[k] = (xl, xr, zl, zr)
        for i, el in enumerate(conn):
            p = nodes[el]
            face = p[p[:, 1] <= p[:, 1].min() + 1e-9][:, [0, 2]]
            xl, xr, zl, zr = top_line[self.col[i]]
            z_top = zl + (zr - zl) * (face[:, 0] - xl) / (xr - xl) if xr > xl else np.full(len(face), zl)
            q = np.column_stack([face[:, 0], z_top - face[:, 1]])
            c = q.mean(0)
            polys.append(q[np.argsort(np.arctan2(q[:, 1] - c[1], q[:, 0] - c[0]))])
            depth[i] = c[1]
        self.polys = polys
        self.depth = depth
        self.x = np.array([q[:, 0].mean() for q in polys])

    def layer_depth(self):
        """Mean depth of each layer (the cell centres), top first."""
        return np.array([self.depth[self.layer == L].mean() for L in range(self.nlayer)])

    def by_layer(self, arr, stat=np.nanmedian):
        """[.., cell] -> [.., layer]: a statistic over the columns of each layer."""
        arr = np.asarray(arr, float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)          # an all-NaN layer (a pH not yet set) gives NaN
            return np.stack([stat(arr[..., self.layer == L], axis=-1) for L in range(self.nlayer)], axis=-1)

    def layer_range(self, arr):
        a = np.asarray(arr, float)
        lo = np.stack([np.nanmin(a[..., self.layer == L], axis=-1) for L in range(self.nlayer)], axis=-1)
        hi = np.stack([np.nanmax(a[..., self.layer == L], axis=-1) for L in range(self.nlayer)], axis=-1)
        return lo, hi

    def per_column(self, arr, stat=np.nansum):
        """[.., cell] -> [.., column]."""
        a = np.asarray(arr, float)
        return np.stack([stat(a[..., self.col == k], axis=-1) for k in range(self.ncol)], axis=-1)
