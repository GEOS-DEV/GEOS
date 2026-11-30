"""Compare benchmark results (organizer JSON) between mesh / time-step levels.

All comparisons are made in the organizer's reporting space (same times, grid and points), so
any two variants, or a variant and the symmetric/full counterpart, can be compared directly.
"""
import math

import numpy as np
from matplotlib.path import Path as MplPath


class Result:
    """Arrays extracted from one organizer-format JSON file."""

    def __init__(self, raw, pressure_reference=0.0):
        self.raw = raw
        th = raw.get("time_histories", {})
        cols = th.get("point_columns", [])
        self.points = {}
        for p in th.get("points", []):
            v = np.asarray([[np.nan if x is None else x for x in row] for row in p["values"]], dtype=float)
            if len(v):
                self.points[p["id"]] = {c: v[:, j] for j, c in enumerate(cols)}
                self.points[p["id"]]["fluid_pressure_MPa"] = self.points[p["id"]].get(
                    "fluid_pressure_MPa", np.full(len(v), np.nan)) - pressure_reference * 1e-6
        vol = np.asarray(th.get("fracture_volume", {}).get("values", []), dtype=float).reshape(-1, 2)
        self.volume = {"time_s": vol[:, 0], "fracture_volume_m3": vol[:, 1]}
        dims = th.get("fracture_dimensions")
        self.dimensions = {}
        if dims:
            d = np.asarray(dims["values"], dtype=float)
            self.dimensions = {c: d[:, j] for j, c in enumerate(dims["columns"])} if len(d) else {}
        self.fronts = {
            f["time_s"]: np.asarray(f["front_xz_m"], dtype=float).reshape(-1, 2)
            for f in raw.get("fracture_fronts", [])
        }
        sf = raw.get("spatial_fields")
        self.fields = None
        if sf and not any(p["values"] for p in sf["points"]):
            sf = None    # partial run that stopped before the first snapshot
        if sf:
            scols = sf["columns"]
            xz = np.asarray([[p["x_m"], p["z_m"]] for p in sf["points"]])
            vals = np.asarray([[[np.nan if x is None else x for x in row] for row in p["values"]]
                               for p in sf["points"]],
                              dtype=float)
            self.fields = {"xz": xz, "time_s": vals[0, :, 0] if vals.size else np.empty(0)}
            for j, c in enumerate(scols[1:], start=1):
                self.fields[c] = vals[:, :, j]

    def front_area(self, t):
        f = self.fronts.get(t)
        if f is None or len(f) < 3:
            return 0.0
        return 0.5 * abs(float(np.sum(f[:, 0] * np.roll(f[:, 1], -1) - np.roll(f[:, 0], -1) * f[:, 1])))

    def series(self, name):
        """(times, values) of a named scalar history."""
        if name == "fracture_volume":
            return self.volume["time_s"], self.volume["fracture_volume_m3"]
        if name in self.dimensions:
            return self.dimensions["time_s"], self.dimensions[name]
        if name == "radius":
            t = np.asarray(sorted(self.fronts))
            return t, np.asarray([math.sqrt(self.front_area(s) / math.pi) for s in t])
        for prefix, column in (("opening_", "opening_mm"), ("pressure_", "fluid_pressure_MPa")):
            if name.startswith(prefix):
                p = self.points.get(name[len(prefix):])
                if p is None:
                    break
                return p["time_s"], p[column]
        raise KeyError(f"unknown or unavailable metric {name!r}")


def _common(ta, va, tb, vb, tol=1e-6):
    ia, ib = [], []
    for i, t in enumerate(ta):
        j = np.flatnonzero(np.abs(tb - t) <= tol)
        if len(j):
            ia.append(i)
            ib.append(j[0])
    a, b = np.asarray(va)[ia], np.asarray(vb)[ib]
    ok = np.isfinite(a) & np.isfinite(b)
    return np.asarray(ta)[ia][ok], a[ok], b[ok]


def relative_l2(a, b):
    """||a - b|| / ||b|| (b is the reference, usually the finer level)."""
    norm = np.linalg.norm(b)
    return float(np.linalg.norm(a - b) / norm) if norm > 0 else (0.0 if np.allclose(a, b) else math.inf)


def compare_series(res, ref, name, metric_times):
    ta, va = res.series(name)
    tb, vb = ref.series(name)
    t, a, b = _common(ta, va, tb, vb)
    out = {"metric": name, "rel_l2": relative_l2(a, b) if len(t) else math.nan, "samples": int(len(t))}
    for tm in metric_times:
        hit = np.flatnonzero(np.abs(t - tm) <= 1e-6)
        out[f"value@{tm:g}"] = float(a[hit[0]]) if len(hit) else math.nan
        out[f"ref@{tm:g}"] = float(b[hit[0]]) if len(hit) else math.nan
    return out


def value_difference(res, ref, name, t, tol=1e-6):
    """|a - b| / |b| of a scalar history at time t (nan if either run lacks t)."""
    ta, va = res.series(name)
    tb, vb = ref.series(name)
    ia, ib = np.flatnonzero(np.abs(ta - t) <= tol), np.flatnonzero(np.abs(tb - t) <= tol)
    if not len(ia) or not len(ib):
        return math.nan
    a, b = float(va[ia[0]]), float(vb[ib[0]])
    if not (np.isfinite(a) and np.isfinite(b)):
        return math.nan
    return abs(a - b) / abs(b) if b != 0 else (0.0 if a == b else math.inf)


def front_mismatch_at(res, ref, t, resolution=400, tol=1e-6):
    """area(A xor B) / area(B) of the fronts at snapshot time t (nan if either run lacks it)."""
    fb = next((f for s, f in ref.fronts.items() if abs(s - t) <= tol), None)
    fa = next((f for s, f in res.fronts.items() if abs(s - t) <= tol), None)
    if fa is None or fb is None or len(fb) < 3:
        return math.nan
    one = type("R", (), {"fronts": {t: fa}})()
    return front_mismatch(one, type("R", (), {"fronts": {t: fb}})(), resolution)


def field_difference_at(res, ref, column, t, tol=1e-6):
    """Relative L2 difference of a spatial field over the grid at snapshot time t."""
    if res.fields is None or ref.fields is None or column not in res.fields or column not in ref.fields:
        return math.nan
    ia = np.flatnonzero(np.abs(res.fields["time_s"] - t) <= tol)
    ib = np.flatnonzero(np.abs(ref.fields["time_s"] - t) <= tol)
    if not len(ia) or not len(ib):
        return math.nan
    a, b = res.fields[column][:, ia[0]], ref.fields[column][:, ib[0]]
    ok = np.isfinite(a) & np.isfinite(b)
    return relative_l2(a[ok], b[ok]) if ok.any() else math.nan


def front_mismatch(res, ref, resolution=400):
    """Max over common snapshots of area(A xor B) / area(B), by rasterizing both fronts."""
    worst = 0.0
    for t, fb in ref.fronts.items():
        fa = res.fronts.get(t)
        if fa is None or len(fb) < 3:
            continue
        pts = np.vstack([fb] + ([fa] if len(fa) else []))
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        pad = 0.02 * (hi - lo).max()
        xs = np.linspace(lo[0] - pad, hi[0] + pad, resolution)
        zs = np.linspace(lo[1] - pad, hi[1] + pad, resolution)
        grid = np.column_stack([g.ravel() for g in np.meshgrid(xs, zs)])
        in_b = MplPath(fb).contains_points(grid)
        in_a = MplPath(fa).contains_points(grid) if len(fa) >= 3 else np.zeros(len(grid), bool)
        if in_b.any():
            worst = max(worst, float(np.sum(in_a ^ in_b) / np.sum(in_b)))
    return worst


def field_difference(res, ref, column="opening_mm"):
    """Relative L2 difference of a spatial field over all common snapshots and grid points."""
    if res.fields is None or ref.fields is None or column not in res.fields or column not in ref.fields:
        return math.nan
    ta, tb = res.fields["time_s"], ref.fields["time_s"]
    ia = [i for i, t in enumerate(ta) if np.any(np.abs(tb - t) <= 1e-6)]
    ib = [int(np.flatnonzero(np.abs(tb - ta[i]) <= 1e-6)[0]) for i in ia]
    a, b = res.fields[column][:, ia], ref.fields[column][:, ib]
    ok = np.isfinite(a) & np.isfinite(b)
    return relative_l2(a[ok], b[ok]) if ok.any() else math.nan


def observed_order(f_coarse, f_medium, f_fine, ratio):
    """Observed order of convergence from three levels with constant refinement ratio."""
    e32, e21 = f_coarse - f_medium, f_medium - f_fine
    if e21 == 0 or e32 == 0 or np.sign(e21) != np.sign(e32):
        return math.nan
    return math.log(abs(e32 / e21)) / math.log(ratio)


def richardson(f_medium, f_fine, ratio, order):
    if not np.isfinite(order) or order <= 0:
        return math.nan
    return f_fine + (f_fine - f_medium) / (ratio**order - 1.0)


def gci_fine(f_medium, f_fine, ratio, order, safety=1.25):
    """Grid convergence index of the finest level (Roache), as a fraction."""
    if not np.isfinite(order) or order <= 0 or f_fine == 0:
        return math.nan
    return safety * abs((f_fine - f_medium) / f_fine) / (ratio**order - 1.0)
