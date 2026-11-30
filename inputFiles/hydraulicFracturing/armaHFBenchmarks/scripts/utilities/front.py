"""Fracture front: outer boundary of the union of open fracture elements.

Boundary edges of the open cells are oriented with the open region on their left, so outer
contours run counter-clockwise (positive area) and holes clockwise. Where two open cells
touch only at a corner, the tracing turns left, which keeps the two components separate.
The organizer format asks for the largest-area outer contour only, without repeating the
first node.
"""
import numpy as np


def _boundary_edges(open_cells):
    """Directed edges between grid vertices (i, k), open region on the left."""
    nx, nz = open_cells.shape
    padded = np.zeros((nx + 2, nz + 2), dtype=bool)
    padded[1:-1, 1:-1] = open_cells
    edges = []
    for i, k in zip(*np.nonzero(open_cells)):
        p, q = i + 1, k + 1
        if not padded[p, q - 1]:
            edges.append(((i, k), (i + 1, k)))
        if not padded[p + 1, q]:
            edges.append(((i + 1, k), (i + 1, k + 1)))
        if not padded[p, q + 1]:
            edges.append(((i + 1, k + 1), (i, k + 1)))
        if not padded[p - 1, q]:
            edges.append(((i, k + 1), (i, k)))
    return edges


def _turn(d_in, d_out):
    """+1 left, 0 straight, -1 right, -2 reverse."""
    cross = d_in[0] * d_out[1] - d_in[1] * d_out[0]
    if cross != 0:
        return int(np.sign(cross))
    return 0 if (d_in[0] * d_out[0] + d_in[1] * d_out[1]) > 0 else -2


def boundary_loops(open_cells):
    """Closed vertex loops (lists of (i, k)) of the open-cell union."""
    outgoing = {}
    for a, b in _boundary_edges(open_cells):
        outgoing.setdefault(a, []).append(b)
    loops = []
    while outgoing:
        start = next(iter(outgoing))
        loop, current, direction = [start], start, None
        while True:
            targets = outgoing[current]
            if direction is None or len(targets) == 1:
                nxt = targets[0]
            else:
                nxt = max(targets, key=lambda t: _turn(direction, (t[0] - current[0], t[1] - current[1])))
            targets.remove(nxt)
            if not targets:
                del outgoing[current]
            direction = (nxt[0] - current[0], nxt[1] - current[1])
            current = nxt
            if current == start:
                break
            loop.append(current)
        loops.append(loop)
    return loops


def _simplify(points):
    """Drop vertices that are collinear with their neighbours (closed polygon)."""
    keep = []
    n = len(points)
    for j in range(n):
        a, b, c = points[j - 1], points[j], points[(j + 1) % n]
        cross = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if abs(cross) > 1e-12 * max(1.0, abs(b[0]) + abs(b[1]))**2:
            keep.append(b)
    return keep


def signed_area(points):
    p = np.asarray(points, dtype=float)
    if len(p) < 3:
        return 0.0
    return 0.5 * float(np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]))


def outer_front(grid, open_cells):
    """Largest-area outer contour as [[x, z], ...]; [] when nothing is open."""
    best, best_area = [], 0.0
    for loop in boundary_loops(open_cells):
        points = [(float(grid.x[i]), float(grid.z[k])) for i, k in loop]
        area = signed_area(points)
        if area > best_area:
            best, best_area = points, area
    return [list(p) for p in _simplify(best)] if best else []
