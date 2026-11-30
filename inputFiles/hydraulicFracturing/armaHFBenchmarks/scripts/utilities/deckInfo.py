"""Read the facts the converter needs from a GEOS deck (and the base file it includes).

The decks use benchmark axes (fracture plane at y = 0, z vertical) and an InternalMesh made of
uniform-spacing blocks only (no bias). The in-plane node lines are therefore known exactly
from the XML, and every fracture element is one cell of the (x, z) node-line grid.
"""
import xml.etree.ElementTree as ElementTree
from pathlib import Path

import numpy as np


def parse_list(text):
    """'{ 1, 2.5, 3 }' -> ['1', '2.5', '3']."""
    text = text.strip()
    if text.startswith("{") and text.endswith("}"):
        text = text[1:-1]
    return [item.strip() for item in text.split(",") if item.strip()]


def parse_floats(text):
    return [float(v) for v in parse_list(text)]


def node_lines(coords, counts):
    """Node coordinates of one InternalMesh axis made of uniform blocks."""
    coords, counts = parse_floats(coords), [int(v) for v in parse_list(counts)]
    if len(coords) != len(counts) + 1:
        raise ValueError("InternalMesh coordinates and element counts do not match.")
    lines = [coords[0]]
    for a, b, n in zip(coords[:-1], coords[1:], counts):
        lines.extend(a + (b - a) * np.arange(1, n + 1) / n)
    return np.asarray(lines)


class Deck:
    """A GEOS deck file plus the files it includes."""

    def __init__(self, path):
        self.path = Path(path).resolve()
        self.roots = []
        self._load(self.path)
        mesh = self.find("Mesh/InternalMesh")
        if mesh is None:
            raise ValueError(f"{self.path}: an InternalMesh is required.")
        for axis in "xyz":
            if any(float(v) != 0.0 for v in parse_list(mesh.get(f"{axis}Bias", "{ 0 }"))):
                raise ValueError(f"{self.path}: biased InternalMesh blocks are not supported.")
        self.x = node_lines(mesh.get("xCoords"), mesh.get("nx"))
        self.y = node_lines(mesh.get("yCoords"), mesh.get("ny"))
        self.z = node_lines(mesh.get("zCoords"), mesh.get("nz"))

    def _load(self, path):
        root = ElementTree.parse(path).getroot()
        self.roots.append((path, root))
        for node in root.findall("Included/File"):
            name = node.get("name")
            included = Path(name) if Path(name).is_absolute() else path.parent / name
            self._load(included.resolve())

    def find(self, query):
        for _, root in self.roots:
            node = root.find(query)
            if node is not None:
                return node
        return None

    def findall(self, query):
        return [node for _, root in self.roots for node in root.findall(query)]

    def by_name(self, query, name):
        for node in self.findall(query):
            if node.get("name") == name:
                return node
        return None

    @property
    def mirror_x(self):
        """The reduced deck models x >= 0 only."""
        return abs(self.x[0]) < 1e-12

    @property
    def mirror_z(self):
        """The reduced deck models z >= 0 only (z-symmetric cases)."""
        return abs(self.z[0]) < 1e-12

    @property
    def symmetry_factor(self):
        return (2 if self.mirror_x else 1) * (2 if self.mirror_z else 1)

    @property
    def deck_type(self):
        return "symmetric" if self.symmetry_factor > 1 else "full"

    def spacings(self):
        return [np.diff(v) for v in (self.x, self.y, self.z)]

    def mesh_size_range(self):
        sizes = np.concatenate(self.spacings())
        return float(sizes.min()), float(sizes.max())

    def domain_dimensions(self):
        return {
            "x_m": [float(self.x[0]), float(self.x[-1])],
            "y_m": [float(self.y[0]), float(self.y[-1])],
            "z_m": [float(self.z[0]), float(self.z[-1])],
            "symmetry": self.symmetry_text(),
        }

    def symmetry_text(self):
        planes = [p for p, m in (("x = 0", self.mirror_x), ("z = 0", self.mirror_z)) if m]
        if not planes:
            return "full domain, no symmetry reduction"
        return f"reduced by symmetry about {' and '.join(planes)} (factor {self.symmetry_factor})"

    def num_cells(self):
        return (len(self.x) - 1) * (len(self.y) - 1) * (len(self.z) - 1)

    def constrained_displacement_dofs(self):
        """Zero normal displacement on all six outer faces (one component per face node)."""
        nx, ny, nz = len(self.x), len(self.y), len(self.z)
        return 2 * (ny * nz + nx * nz + nx * ny)

    def box(self, name):
        node = self.by_name("Geometry/Box", name)
        if node is None:
            return None
        return np.asarray(parse_floats(node.get("xMin"))), np.asarray(parse_floats(node.get("xMax")))

    def payzone_normal_stress(self):
        """Compressive normal stress sigma_y [Pa] of the payzone (or of the uniform medium).

        Read from the rock_stress FieldSpecifications (component 1, GEOS tension-positive sign).
        """
        specs = [
            n for n in self.findall("FieldSpecifications/FieldSpecification")
            if n.get("fieldName", "").endswith("_stress") and n.get("component") == "1"
        ]
        for name in ("sigma_yy_payzone", "sigma_yy"):
            for node in specs:
                if node.get("name") == name or node.get("name", "").startswith(name + "_"):
                    return -float(node.get("scale"))
        raise ValueError(f"{self.path}: no sigma_yy stress FieldSpecification found.")

    def max_time(self):
        return float(self.find("Events").get("maxTime"))

    def min_time(self):
        """Start time of the run; negative when a pre-injection step precedes t = 0."""
        return float(self.find("Events").get("minTime", "0.0"))

    def source_scale(self):
        return float(self.by_name("FieldSpecifications/SourceFlux", "injection").get("scale"))

    def injection_table(self):
        node = self.by_name("Functions/TableFunction", "injectionRate")
        return np.asarray(parse_floats(node.get("coordinates"))), np.asarray(parse_floats(node.get("values")))

    def solver_settings(self):
        """Named numerical settings reported in metadata.solver_tolerances."""
        out = {}
        hf = self.find("Solvers/Hydrofracture")
        nl = hf.find("NonlinearSolverParameters") if hf is not None else None
        if nl is not None:
            out["newton_tolerance"] = {
                "value": float(nl.get("newtonTol", "1e-6")),
                "definition": "GEOS scaled residual norm, fully coupled Newton"
            }
            out["newton_max_iterations"] = int(nl.get("newtonMaxIter", "5"))
            out["max_time_step_cuts"] = int(nl.get("maxTimeStepCuts", "2"))
        if hf is not None:
            out["max_fracture_resolves_per_step"] = int(hf.get("maxNumResolves", "10"))
            if hf.get("leakoffCoefficient"):
                out["carter_leakoff_coefficient_both_faces_m_per_sqrt_s"] = float(hf.get("leakoffCoefficient"))
        tpfa = self.find("NumericalMethods/FiniteVolume/TwoPointFluxApproximation")
        if tpfa is not None:
            out["mean_permeability_coefficient"] = {
                "value": float(tpfa.get("meanPermCoefficient", "1")),
                "definition": "1 = harmonic, 0 = arithmetic transmissibility average between fracture elements"
            }
        solid = self.find("Solvers/SolidMechanicsLagrangianFEM")
        if solid is not None and solid.get("contactPenaltyStiffness"):
            out["contact_penalty_stiffness_Pa_per_m"] = float(solid.get("contactPenaltyStiffness"))
        fracture = self.by_name("ElementRegions/SurfaceElementRegion", "Fracture")
        table = self.by_name("Functions/TableFunction", "apertureTable")
        if fracture is not None and table is not None:
            out["residual_hydraulic_aperture_m"] = parse_floats(table.get("values"))[-1]
        sg = self.find("Solvers/SurfaceGenerator")
        if sg is not None:
            out["toughness_criterion"] = "node-based SIF" if sg.get("nodeBasedSIF") == "1" else "edge-based SIF"
        return out
