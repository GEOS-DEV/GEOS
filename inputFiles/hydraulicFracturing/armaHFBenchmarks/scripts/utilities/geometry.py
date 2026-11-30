"""Fracture elements as cells of the in-plane (x, z) node-line grid, and symmetry unfolding.

Every fracture element is a face of the y = 0 plane, i.e. one cell of the rectilinear grid
spanned by the InternalMesh x and z node lines. Fields are stored as (nx_cells, nz_cells)
arrays indexed [i, k], with NaN where no element exists.
"""
import numpy as np


class PlaneGrid:
    """Rectilinear in-plane grid given by node lines (cells between consecutive nodes)."""

    def __init__(self, x_nodes, z_nodes):
        self.x = np.asarray(x_nodes, dtype=float)
        self.z = np.asarray(z_nodes, dtype=float)

    @property
    def shape(self):
        return len(self.x) - 1, len(self.z) - 1

    def cell_area(self):
        return np.outer(np.diff(self.x), np.diff(self.z))

    def locate(self, centers):
        """Cell indices (i, k) of element centers (n, 3); raises if a center is not inside a cell."""
        cx, cz = centers[:, 0], centers[:, 2]
        i = np.searchsorted(self.x, cx) - 1
        k = np.searchsorted(self.z, cz) - 1
        ok = (i >= 0) & (i < self.shape[0]) & (k >= 0) & (k < self.shape[1])
        ok[ok] &= (self.x[i[ok]] < cx[ok]) & (cx[ok] < self.x[i[ok] + 1])
        ok[ok] &= (self.z[k[ok]] < cz[ok]) & (cz[ok] < self.z[k[ok] + 1])
        if not ok.all() or np.any(np.abs(centers[:, 1]) > 1e-6 * max(1.0, np.ptp(self.x))):
            raise ValueError("Fracture element centers do not match the y = 0 node-line grid of the deck.")
        return i, k

    def rasterize(self, centers, values):
        """Scatter per-element values onto the grid (NaN where no element exists)."""
        i, k = self.locate(centers)
        out = np.full(self.shape, np.nan)
        out[i, k] = values
        return out


def mirror_nodes(nodes):
    """Node lines of [-L, L] from those of [0, L]."""
    return np.concatenate((-nodes[:0:-1], nodes))


def unfold(grid, fields, mirror_x, mirror_z):
    """Full-plane grid and fields from the modeled quarter/half (symmetry about x = 0 and/or z = 0)."""
    x, z = grid.x, grid.z
    out = dict(fields)
    if mirror_x:
        x = mirror_nodes(x)
        out = {key: np.concatenate((val[::-1, :], val), axis=0) for key, val in out.items()}
    if mirror_z:
        z = mirror_nodes(z)
        out = {key: np.concatenate((val[:, ::-1], val), axis=1) for key, val in out.items()}
    return PlaneGrid(x, z), out
