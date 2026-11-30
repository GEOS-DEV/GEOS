"""Evaluate fracture fields at the registry grid and observation points.

A point takes the value of the fracture element that contains it. A point lying on element
edges (within a tolerance) takes the mean over the adjacent elements: closed or absent
elements count as zero opening, and pressure is averaged over the open ones only. This keeps
the sampling symmetric. The organizer rules are then applied with their own geometric test:
opening is zero outside the reported front and on it, and pressure is undefined (None) outside
the front.
"""
import numpy as np


def _adjacent_cells(nodes, values, tol):
    """For each coordinate, the one or two cell indices it touches (-1 when none)."""
    ncell = len(nodes) - 1
    j = np.searchsorted(nodes, values)
    upper, lower = np.clip(j, 0, ncell), np.clip(j - 1, 0, ncell)
    d_upper, d_lower = np.abs(nodes[upper] - values), np.abs(nodes[lower] - values)
    nearest = np.where(d_upper < d_lower, upper, lower)
    on_node = np.minimum(d_upper, d_lower) <= tol
    first = np.where(on_node, nearest - 1, np.clip(j - 1, 0, ncell - 1))
    second = np.where(on_node, nearest, -1)
    second = np.where(second > ncell - 1, -1, second)
    outside = (values < nodes[0] - tol) | (values > nodes[-1] + tol)
    first = np.where(outside, -1, first)
    second = np.where(outside, -1, second)
    return first, second


def sample(grid, opening, pressure, open_cells, points):
    """Raw (opening, pressure) at points (m, 2) of the full plane; pressure NaN if undefined."""
    tol = 1e-9 * max(1.0, float(np.max(np.abs(grid.x))), float(np.max(np.abs(grid.z))))
    xi = _adjacent_cells(grid.x, points[:, 0], tol)
    zk = _adjacent_cells(grid.z, points[:, 1], tol)
    w_sum = np.zeros(len(points))
    count = np.zeros(len(points))
    p_sum = np.zeros(len(points))
    p_count = np.zeros(len(points))
    for i in xi:
        for k in zk:
            valid = (i >= 0) & (k >= 0)
            ii, kk = np.where(valid, i, 0), np.where(valid, k, 0)
            is_open = valid & open_cells[ii, kk]
            count += valid
            w_sum += np.where(is_open, opening[ii, kk], 0.0)
            p_sum += np.where(is_open, pressure[ii, kk], 0.0)
            p_count += is_open
    w = np.where(count > 0, w_sum / np.maximum(count, 1), 0.0)
    p = np.where(p_count > 0, p_sum / np.maximum(p_count, 1), np.nan)
    return w, p


def apply_front_rules(front, points, w, p, reader):
    """Zero opening outside/on the front and undefined pressure outside it (organizer test)."""
    segments = reader.polygon_segments(front)
    inside, on_front = reader.boundary_regions(segments, points)
    w = np.where(inside, w, 0.0)
    p = np.where(inside | on_front, p, np.nan)
    return w, p
