"""Read the GEOS TimeHistory files written by the benchmark decks.

fracture_fields.hdf5 holds, for each output time, the fracture-element values of
``elementAperture``, ``pressure`` and ``elementArea``, each with its own ``elementCenter``
dataset. Values and centers are padded independently with zero slots (per MPI rank, and for
elements that do not exist yet), so slots are not aligned between datasets. Real elements are
recovered from each dataset separately (positive area; nonzero center, the origin always being a
mesh node), paired in order, and the fields are then matched by location on the deck's node-line
grid. The converter verifies the pairing: every element area must equal its grid-cell area.
"""
from pathlib import Path

import h5py
import numpy as np

FIELDS = ("elementAperture", "pressure", "elementArea")
OPTIONAL_FIELDS = ("hydraulicAperture", )    # diagnostic only; absent in older runs


class FractureFields:

    def __init__(self, path):
        self.path = Path(path)
        self.values, self.centers = {}, {}
        with h5py.File(self.path, "r") as f:
            self.times = np.asarray(f["elementAperture Time"][:, 0], dtype=float)
            for name in FIELDS + tuple(n for n in OPTIONAL_FIELDS if n in f):
                self.values[name] = np.asarray(f[name][:], dtype=float)
                self.centers[name] = np.asarray(f[f"{name} elementCenter"][:], dtype=float)
                n = min(len(self.times), len(self.values[name]))
                self.times = self.times[:n]

    def index_of(self, time, tol=1e-6):
        """Row of the last record at `time`, or None if that time was not written."""
        hits = np.flatnonzero(np.abs(self.times - time) <= tol)
        return int(hits[-1]) if len(hits) else None

    def row(self, i):
        """{field: (centers (n, 3), values (n,))} of the existing elements at row i.

        Value rows and center rows are padded independently. Real elements are the slots with a
        positive area in the value rows and the slots with a nonzero center in the center rows;
        both keep the same element order, so the k-th real value goes with the k-th real center.
        """
        valid_values = self.values["elementArea"][i] > 0.0
        out = {}
        for name in self.values:
            centers = self.centers[name][i]
            centers = centers[np.any(centers != 0.0, axis=1)]
            values = self.values[name][i][valid_values]
            if len(centers) != len(values):
                raise ValueError(f"{self.path}, time {self.times[i]:g}: {len(values)} {name} values "
                                 f"but {len(centers)} element centers.")
            out[name] = (centers, values)
        return out
