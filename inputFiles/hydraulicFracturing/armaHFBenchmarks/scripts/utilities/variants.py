"""Generate mesh / time-step variants of a benchmark deck.

A variant is a copy of the symmetric or full deck in which
  * every InternalMesh block count is multiplied by the mesh factor (block boundaries and
    grading are kept, so all element sizes scale by 1/factor),
  * every forceDt of the solver events is multiplied by the time-step factor,
  * optionally maxTime is truncated (smoke runs) and the far field is rebuilt with another number
    of size doublings (domain-size study),
  * the seed-crack and source boxes are rescaled so they keep the same number of elements (in x
    only for a line source spanning the payzone, see seed_scale_axes).
The seed/source rule (at least 2 seed elements and 1 source element in each in-plane direction
from the injection point) is checked on every variant.
"""
import xml.etree.ElementTree as ElementTree
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np

from .deckInfo import Deck, parse_floats, parse_list

MAXTIME_TAIL = 1.0e-3
AXES = {"x": 0, "y": 1, "z": 2}
FAR_BLOCK_ELEMENTS = 4    # elements per far-field block; each block doubles the element size


def _fmt(value):
    text = "%.10g" % value
    return text if ("e" in text or "." in text) else text + ".0"


def _list(values):
    return "{ " + ", ".join(str(v) if isinstance(v, (int, np.integer)) else _fmt(v) for v in values) + " }"


def _parse(path):
    parser = ElementTree.XMLParser(target=ElementTree.TreeBuilder(insert_comments=True))
    return ElementTree.parse(path, parser)


def _serialize(node, level=0):
    """GEOS deck style: two-space indent, every attribute on its own line, blank lines kept."""
    pad = "  " * level
    if node.tag is ElementTree.Comment:
        return [f"{pad}<!--{node.text}-->"]
    head = f"{pad}<{node.tag}"
    if node.attrib:
        attrs = [f'{pad}  {key}="{escape(value, {chr(34): "&quot;"})}"' for key, value in node.attrib.items()]
        lines = [head] + attrs
    else:
        lines = [head]
    children = list(node)
    if not children:
        lines[-1] += "/>"
        return lines
    lines[-1] += ">"
    for j, child in enumerate(children):
        lines += _serialize(child, level + 1)
        if j + 1 < len(children) and (child.tail or "").count("\n") > 1:
            lines.append("")
    lines.append(f"{pad}</{node.tag}>")
    return lines


def _write(root, path, header='<?xml version="1.0" ?>\n\n'):
    """Write a deck; `header` is everything before the root element (declaration, top comments)."""
    Path(path).write_text(header + "\n".join(_serialize(root)) + "\n", encoding="utf-8")


def rewrite_in_place(path, edit):
    """Apply edit(root) to a committed deck, keeping its declaration and top-level comments."""
    text = Path(path).read_text(encoding="utf-8")
    header = text[:text.index("<Problem")]
    root = _parse(path).getroot()
    result = edit(root)
    _write(root, path, header)
    return result


def _scale_counts(counts, factor, axis):
    scaled = []
    for n in counts:
        m = n * factor
        if abs(m - round(m)) > 1e-9 or round(m) < 1:
            raise ValueError(f"mesh factor {factor:g} gives a non-integer element count on {axis} ({n} x {factor:g}).")
        scaled.append(int(round(m)))
    return scaled


def _far_blocks_at_end(coords, counts, upper):
    """Number of far-field blocks at one end of an axis: the outermost run of blocks with the same
    element count (FAR_BLOCK_ELEMENTS in the decks, a multiple of it after a mesh factor), each with
    twice the element size of its inner neighbor."""
    sizes = [(coords[i + 1] - coords[i]) / counts[i] for i in range(len(counts))]
    order = range(len(counts) - 1, 0, -1) if upper else range(len(counts) - 1)
    outer = counts[-1] if upper else counts[0]
    n = 0
    for i in order:
        inner = i - 1 if upper else i + 1
        if counts[i] != outer or abs(sizes[i] - 2.0 * sizes[inner]) > 1e-9 * sizes[i]:
            break
        n += 1
    return n


def _set_far_field(coords, counts, doublings):
    """Replace the far-field blocks of one axis by `doublings` blocks at each outer end (an axis that
    starts at 0 is a symmetry plane there and gets none). Returns the new coords and counts and,
    for every new block, the index of the old block whose cell-block name it takes."""
    coords, counts = list(coords), list(counts)
    lower = coords[0] < -1e-12
    hi = _far_blocks_at_end(coords, counts, upper=True)
    lo = _far_blocks_at_end(coords, counts, upper=False) if lower else 0
    first, last = lo, len(counts) - hi - 1    # inner blocks, kept as they are
    new_coords, new_counts = coords[first:last + 2], counts[first:last + 1]
    size_hi = (coords[last + 1] - coords[last]) / counts[last]
    size_lo = (coords[first + 1] - coords[first]) / counts[first]
    k = counts[-1] if hi else FAR_BLOCK_ELEMENTS    # elements per far-field block (keeps a mesh factor)
    for _ in range(doublings):
        size_hi *= 2.0
        new_coords.append(new_coords[-1] + k * size_hi)
        new_counts.append(k)
        if lower:
            size_lo *= 2.0
            new_coords.insert(0, new_coords[0] - k * size_lo)
            new_counts.insert(0, k)
    old_block = [first] * (doublings if lower else 0) + list(range(first, last + 1)) + [last] * doublings
    return new_coords, new_counts, old_block, (lo, hi)


def far_field_doublings(root):
    """Far-field doublings of a deck: an int if every outer end has the same number, else a dict."""
    grid = root.find("Mesh/InternalMesh")
    ends = {}
    for axis in "xyz":
        coords = parse_floats(grid.get(f"{axis}Coords"))
        counts = [int(v) for v in parse_list(grid.get(f"n{axis}"))]
        ends[f"{axis}+"] = _far_blocks_at_end(coords, counts, upper=True)
        if coords[0] < -1e-12:
            ends[f"{axis}-"] = _far_blocks_at_end(coords, counts, upper=False)
    values = set(ends.values())
    return values.pop() if len(values) == 1 else ends


def mesh_size_levels(study):
    """Element-size factors s of a study (element sizes = baseline x s, so 2 is coarser). Studies
    saved before the change list element-count factors m under "mesh_levels" instead (s = 1/m)."""
    levels = set(study.get("mesh_size_levels", []))
    levels |= {1.0 / m for m in study.get("mesh_levels", [])}
    return sorted(levels)


def deck_far_field_doublings(path):
    """far_field_doublings() of a deck file."""
    return far_field_doublings(_parse(path).getroot())


def set_far_field_doublings(root, doublings):
    """Rebuild the far field of the InternalMesh of `root` with `doublings` blocks of
    FAR_BLOCK_ELEMENTS elements at every outer end, each block doubling the element size; the inner
    blocks (refined zone, layers, the blocks around the fracture plane) are kept. Per-block
    cellBlockNames are carried over from the inner block each far-field block extends."""
    grid = root.find("Mesh/InternalMesh")
    shape, maps = [], []
    for axis in "xyz":
        coords = parse_floats(grid.get(f"{axis}Coords"))
        counts = [int(v) for v in parse_list(grid.get(f"n{axis}"))]
        new_coords, new_counts, old_block, (lo, hi) = _set_far_field(coords, counts, doublings)
        shape.append(len(counts))
        maps.append((old_block, lo, len(counts) - hi - 1))
        grid.set(f"{axis}Coords", _list(new_coords))
        grid.set(f"n{axis}", _list(new_counts))
    names = parse_list(grid.get("cellBlockNames", "{ cb }"))
    if len(names) > 1:
        nx, ny, _ = shape

        def old_name(i, j, k):    # GEOS order: x fastest, then y, then z
            return names[(k * ny + j) * nx + i]

        # The old far-field blocks must carry the name of the inner block they extend.
        for k in range(shape[2]):
            for j in range(shape[1]):
                for i in range(shape[0]):
                    clamp = [min(max(v, first), last) for v, (_, first, last) in zip((i, j, k), maps)]
                    if old_name(i, j, k) != old_name(*clamp):
                        raise ValueError("a far-field block has its own cellBlockName; cannot rebuild the far field.")
        new = [old_name(i, j, k) for k in maps[2][0] for j in maps[1][0] for i in maps[0][0]]
        grid.set("cellBlockNames", "{ " + ", ".join(new) + " }")


def _cells_in(nodes, lo, hi):
    """Number of cells of the node lines lying entirely inside [lo, hi]."""
    return int(np.sum((nodes[:-1] >= lo) & (nodes[1:] <= hi)))


SEED_RULE = {"fracture": 2, "source": 1}    # minimum elements per in-plane direction from the injection point


def seed_scale_axes(deck):
    """Axes along which the seed ('fracture') and 'source' boxes follow the element size. A line
    source (source box clearly taller than wide, spanning the payzone, e.g. HFB3) keeps its z extent."""
    lo, hi = deck.box("source")
    width, height = hi[0] - lo[0], (hi[2] - lo[2]) / (1 if deck.mirror_z else 2)
    axes = ["x"] if height > 1.5 * width else ["x", "z"]
    return {"fracture": axes, "source": axes}


def check_seed_rule(deck, rule, axes):
    """Element counts of the seed ('fracture') and 'source' boxes; raises if below the rule."""
    counts = {}
    for name, minimum in rule.items():
        box = deck.box(name)
        if box is None:
            raise ValueError(f"{deck.path}: Box '{name}' not found.")
        lo, hi = box
        for axis in axes.get(name, ["x", "z"]):
            nodes = deck.x if axis == "x" else deck.z
            mirrored = deck.mirror_x if axis == "x" else deck.mirror_z
            n = _cells_in(nodes, lo[AXES[axis]], hi[AXES[axis]])
            per_side = n if mirrored else n // 2
            counts[f"{name}_{axis}_elements_per_side"] = per_side
            if per_side < minimum:
                raise ValueError(f"{deck.path}: '{name}' box covers {per_side} element(s) per side along {axis}; "
                                 f"at least {minimum} required.")
    return counts


def residual_aperture(deck):
    """Residual hydraulic aperture [m] of a deck (SurfaceElementRegion Fracture defaultAperture).

    Raises if the apertureTable value at zero mechanical aperture differs from defaultAperture:
    new fracture elements start with defaultAperture, so the two must describe the same state.
    """
    default = float(deck.by_name("ElementRegions/SurfaceElementRegion", "Fracture").get("defaultAperture"))
    table = deck.by_name("Functions/TableFunction", "apertureTable")
    coords, values = parse_floats(table.get("coordinates")), parse_floats(table.get("values"))
    if coords[-1] != 0.0 or abs(values[-1] - default) > 1e-12 * default:
        raise ValueError(f"{deck.path}: apertureTable value at zero aperture ({values[-1]:g} m) must equal the "
                         f"Fracture defaultAperture ({default:g} m).")
    return default


def _length(value):
    """Element size for names: metres, or millimetres below 5 cm (e.g. 4m, 0.25m, 6.25mm)."""
    return f"{value * 1e3:g}mm" if value < 0.05 else f"{value:g}m"


def element_size_label(deck, mesh_factor):
    """'h<size>' of the smallest in-plane element (refined zone) at a mesh factor, e.g. h4m or h5x2.5m."""
    hx, hz = float(np.diff(deck.x).min()) / mesh_factor, float(np.diff(deck.z).min()) / mesh_factor
    if abs(hx - hz) <= 1e-9 * max(hx, hz):
        return f"h{_length(hx)}"
    unit = "mm" if max(hx, hz) < 0.05 else "m"
    scale = 1e3 if unit == "mm" else 1.0
    return f"h{hx * scale:g}x{hz * scale:g}{unit}"


def variant_name(deck, mesh_factor, dt_factor, prefix="", suffix=""):
    """Run-folder name of a variant: element size and time-step factor, e.g. h4m_dt1, full_h4m_dt1."""
    return f"{prefix}{element_size_label(deck, mesh_factor)}_dt{dt_factor:g}{suffix}"


def mean_perm_coefficient(deck):
    """meanPermCoefficient of the deck's TwoPointFluxApproximation (GEOS default 1)."""
    return float(deck.find("NumericalMethods/FiniteVolume/TwoPointFluxApproximation").get("meanPermCoefficient", "1"))


def set_base_parameters(root, aperture=None, mean_perm=None, where="base deck"):
    """Set the residual hydraulic aperture and/or the meanPermCoefficient in a base-deck tree; returns
    a list of the changes.

    aperture: the defaultAperture of the Fracture region and the apertureTable (hydraulic aperture
    0.1 w_res at a mechanical aperture of -10 w_res, w_res at 0) are changed together, as in the decks.
    mean_perm: the meanPermCoefficient of the TwoPointFluxApproximation.
    """
    base_path = where
    changes = []
    if aperture is not None:
        found = 0
        for region in root.iter("SurfaceElementRegion"):
            if region.get("name") == "Fracture":
                region.set("defaultAperture", _fmt(aperture))
                found += 1
        for table in root.iter("TableFunction"):
            if table.get("name") == "apertureTable":
                table.set("coordinates", _list([-10.0 * aperture, 0.0]))
                table.set("values", _list([0.1 * aperture, aperture]))
                found += 1
        if found != 2:
            raise ValueError(f"{base_path}: Fracture region or apertureTable not found.")
        changes.append(f"residual hydraulic aperture {aperture:g} m")
    if mean_perm is not None:
        tpfa = list(root.iter("TwoPointFluxApproximation"))
        if len(tpfa) != 1:
            raise ValueError(f"{base_path}: expected one TwoPointFluxApproximation.")
        tpfa[0].set("meanPermCoefficient", _fmt(mean_perm))
        changes.append(f"meanPermCoefficient {mean_perm:g}")
    return changes


def _write_base_copy(base_path, out_path, aperture=None, mean_perm=None):
    """Copy of a base file with another residual hydraulic aperture and/or meanPermCoefficient."""
    root = _parse(base_path).getroot()
    changes = set_base_parameters(root, aperture, mean_perm, base_path)
    note = ElementTree.Comment(f" Copy of {Path(base_path).name} with {' and '.join(changes)} ")
    note.tail = "\n\n  "
    root.insert(0, note)
    _write(root, out_path)


def apply_levels(root, box_axes, mesh=1.0, dt=1.0, far_doublings=None):
    """Apply levels to a symmetric/full deck tree: rebuild the far field with `far_doublings` blocks,
    multiply every InternalMesh block count by `mesh` (element-count factor) and rescale the seed and
    source boxes along `box_axes` so they keep their number of elements, multiply every solver forceDt
    by `dt`. Returns the resulting number of far-field doublings."""
    if far_doublings is not None:    # before the count scaling: far-field blocks are found by their count
        set_far_field_doublings(root, far_doublings)
    doublings = far_field_doublings(root)
    grid = root.find("Mesh/InternalMesh")
    for axis in "xyz":
        counts = _scale_counts([int(v) for v in parse_list(grid.get(f"n{axis}"))], mesh, axis)
        grid.set(f"n{axis}", _list(counts))
    if mesh != 1.0:
        for box in root.findall("Geometry/Box"):
            axes = box_axes.get(box.get("name"))
            if not axes:
                continue
            lo, hi = parse_floats(box.get("xMin")), parse_floats(box.get("xMax"))
            for axis in axes:
                j = AXES[axis]
                lo[j], hi[j] = lo[j] / mesh, hi[j] / mesh
            box.set("xMin", _list(lo))
            box.set("xMax", _list(hi))
    for event in root.iter("PeriodicEvent"):
        if event.get("target") == "/Solvers/hydrofracture" and event.get("forceDt"):
            event.set("forceDt", _fmt(float(event.get("forceDt")) * dt))
    return doublings


def make_variant(deck_path,
                 out_path,
                 *,
                 mesh=1.0,
                 dt=1.0,
                 max_time=None,
                 vtk=False,
                 far_doublings=None,
                 aperture=None,
                 mean_perm=None,
                 label=""):
    """Write a variant deck to out_path; returns a description dict.

    aperture: residual hydraulic aperture [m]; mean_perm: meanPermCoefficient. When either is given,
    a modified copy of the base file is written next to the variant and included instead of the
    original base.
    """
    deck_path, out_path = Path(deck_path).resolve(), Path(out_path)
    box_axes = seed_scale_axes(Deck(deck_path))
    tree = _parse(deck_path)
    root = tree.getroot()

    for node in root.findall("Included/File"):
        name = node.get("name")
        base = Path(name) if Path(name).is_absolute() else (deck_path.parent / name).resolve()
        if (aperture is not None or mean_perm is not None) and base.name.endswith("_base.xml"):
            copy = Path(out_path).parent / base.name
            Path(out_path).parent.mkdir(parents=True, exist_ok=True)
            _write_base_copy(base, copy, aperture, mean_perm)
            base = copy.resolve()
        node.set("name", str(base))

    doublings = apply_levels(root, box_axes, mesh, dt, far_doublings)
    events = root.find("Events")
    if max_time is not None:
        events.set("maxTime", _fmt(float(max_time) + MAXTIME_TAIL))
    if not vtk:    # drop every event that writes VTK output (the Outputs/VTK block itself stays, unused)
        for event in [e for e in events if e.get("target") == "/Outputs/vtkOutput"]:
            events.remove(event)

    note = ElementTree.Comment(
        f" Generated setup {label}: mesh factor {mesh:g}, time-step factor {dt:g}, "
        f"far-field doublings {doublings}, "
        f"residual aperture {'deck' if aperture is None else '%g m' % aperture}, "
        f"meanPermCoefficient {'deck' if mean_perm is None else '%g' % mean_perm}, "
        f"maxTime {events.get('maxTime')}, VTK output {'on' if vtk else 'off'}; source deck {deck_path.name} ")
    note.tail = "\n\n  "
    root.insert(0, note)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    _write(root, out_path)

    variant = Deck(out_path)
    info = {
        "label": label,
        "source_deck": str(deck_path),
        "mesh_factor": mesh,
        "dt_factor": dt,
        "far_field_doublings": doublings,
        "residual_aperture_m": residual_aperture(variant),
        "mean_perm_coefficient": mean_perm_coefficient(variant),
        "max_time_s": float(events.get("maxTime")),
        "vtk_output": vtk,
        "cells": variant.num_cells(),
        "mesh_size_min_m": variant.mesh_size_range()[0],
        "mesh_size_max_m": variant.mesh_size_range()[1],
    }
    info.update(check_seed_rule(variant, SEED_RULE, box_axes))
    return info
