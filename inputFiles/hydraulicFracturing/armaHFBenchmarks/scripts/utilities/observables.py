"""Integrated fracture observables from the native element solution."""
import numpy as np


def fracture_volume(aperture, area, open_elements, symmetry_factor):
    """Native volume: sum of cell-average opening x full element area over open elements."""
    return float(np.sum(aperture[open_elements] * area[open_elements]) * symmetry_factor)


def footprint_extents(grid, open_cells):
    """(x_min, x_max, z_min, z_max) of the open footprint in the full plane, or None if closed."""
    if not open_cells.any():
        return None
    i = np.flatnonzero(open_cells.any(axis=1))
    k = np.flatnonzero(open_cells.any(axis=0))
    return float(grid.x[i[0]]), float(grid.x[i[-1] + 1]), float(grid.z[k[0]]), float(grid.z[k[-1] + 1])


def dimensions(extents, columns):
    """Registry dimension columns (time_s excluded); all zero after full closure."""
    if extents is None:
        return [0.0] * (len(columns) - 1)
    x_min, x_max, z_min, z_max = extents
    values = {
        "h_max_m": 0.5 * (z_max - z_min),
        "h_top_m": z_max,
        "h_bot_m": -z_min,
        "L_max_m": 0.5 * (x_max - x_min),
    }
    return [values[c] for c in columns[1:]]
