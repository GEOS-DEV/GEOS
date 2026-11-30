"""Convert a GEOS benchmark run (HDF5 TimeHistory + deck + log) into the organizer JSON.

    python convertHDF5ToJSON.py --case HFB1a --run Production
    python convertHDF5ToJSON.py --case HFB1a --run SensitivityStudy/h4m_dt1

Inputs come from $ARMA_HF_WORKDIR/runs/<CASE>/<run>/ (written by runCase.sh). Sampling
times, grid and points come from the organizer registry via their own tools, which also write
the JSON. Only prescribed times actually reached are reported.
"""
import argparse
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utilities import workspace, metadata    # noqa: E402
from utilities.deckInfo import Deck    # noqa: E402
from utilities.front import outer_front    # noqa: E402
from utilities.geometry import PlaneGrid, unfold    # noqa: E402
from utilities.hdf5Reader import FractureFields    # noqa: E402
from utilities.observables import dimensions, footprint_extents, fracture_volume    # noqa: E402
from utilities.sampling import apply_front_rules, sample    # noqa: E402
from utilities.variants import residual_aperture    # noqa: E402

TIME_TOL = 1e-6


def number(value):
    return None if value is None or not np.isfinite(value) else float(value)


class Converter:

    def __init__(self, case, run_path, tools, open_tol):
        self.case = case
        self.run_path = run_path
        self.tools = tools
        self.config = tools["submission_io"].read_configuration(case)
        self.deck = Deck(run_path / f"{case}.xml")
        self.fields = FractureFields(run_path / "fracture_fields.hdf5")
        self.grid = PlaneGrid(self.deck.x, self.deck.z)
        self.open_tol = open_tol
        self.fluid = {}

    def state(self, time):
        """Full-plane grid, opening [m], pressure [Pa], open mask, native volume; None if not written."""
        row = self.fields.index_of(time, TIME_TOL)
        if row is None:
            return None
        fields = {name: self.grid.rasterize(*pair) for name, pair in self.fields.row(row).items()}
        aperture, area = fields["elementAperture"], fields["elementArea"]
        known = np.isfinite(area)
        if np.any(np.abs(area[known] - self.grid.cell_area()[known]) > 1e-8 * self.grid.cell_area().max()):
            raise ValueError(f"{self.fields.path}, time {time:g}: element areas do not match their grid cells; "
                             "the HDF5 values could not be paired with element centers.")
        is_open = np.nan_to_num(aperture, nan=-1.0) > self.open_tol
        volume = fracture_volume(aperture, area, is_open, self.deck.symmetry_factor)
        if "hydraulicAperture" in fields:
            # Diagnostic: fluid volume (hydraulic aperture) in all elements, and the part in elements that are not open.
            fluid = np.nan_to_num(fields["hydraulicAperture"]) * np.nan_to_num(area) * self.deck.symmetry_factor
            self.fluid[float(time)] = (float(fluid.sum()), float(fluid[~is_open].sum()))
        model = {
            "w": np.where(is_open, aperture, 0.0),
            "p": fields["pressure"],
            "open": is_open.astype(float),
        }
        full, f = unfold(self.grid, model, self.deck.mirror_x, self.deck.mirror_z)
        open_cells = np.nan_to_num(f["open"]) > 0.5
        return full, np.nan_to_num(f["w"]), f["p"], open_cells, volume

    def evaluate(self, state, points):
        full, w, p, open_cells, _ = state
        front = outer_front(full, open_cells)
        w_pts, p_pts = sample(full, w, p, open_cells, points)
        w_pts, p_pts = apply_front_rules(front, points, w_pts, p_pts, self.tools["hf_submission_reader"])
        return front, w_pts, p_pts

    def convert(self):
        cfg = self.config
        gx, gz = cfg["grid_x_m"], cfg["grid_z_m"]
        xx, zz = np.meshgrid(gx, gz, indexing="xy")
        grid_points = np.column_stack((xx.ravel(), zz.ravel()))
        obs_points = np.asarray(cfg["points_xz_m"], dtype=float)

        fronts, grid_rows, touched = [], [[] for _ in grid_points], []
        for t in cfg["snapshot_times_s"]:
            state = self.state(t)
            if state is None:
                continue
            front, w, p = self.evaluate(state, grid_points)
            fronts.append({"time_s": float(t), "front_xz_m": front})
            for j in range(len(grid_points)):
                grid_rows[j].append([float(t), float(w[j] * 1e3), number(p[j] * 1e-6)])
            if self.touches_core_edge(state):
                touched.append(float(t))

        point_rows = [[] for _ in obs_points]
        volume_rows, dimension_rows = [], []
        columns = cfg["dimension_columns"]
        for t in cfg["history_times_s"]:
            state = self.state(t)
            if state is None:
                continue
            _, w, p = self.evaluate(state, obs_points)
            for j in range(len(obs_points)):
                point_rows[j].append([float(t), float(w[j] * 1e3), number(p[j] * 1e-6)])
            volume_rows.append([float(t), state[4]])
            dimension_rows.append([float(t)] + dimensions(footprint_extents(state[0], state[3]), columns))

        histories = {
            "point_columns": ["time_s", "opening_mm", "fluid_pressure_MPa"],
            "points": [{
                "id": pid,
                "x_m": float(x),
                "z_m": float(z),
                "values": rows
            } for pid, (x, z), rows in zip(cfg["point_ids"], obs_points, point_rows)],
            "fracture_volume": {
                "columns": ["time_s", "fracture_volume_m3"],
                "values": volume_rows
            },
        }
        if cfg["include_max_extents"]:
            histories["fracture_dimensions"] = {"columns": list(columns), "values": dimension_rows}
        result = {
            "fracture_fronts": fronts,
            "spatial_fields": {
                "columns": ["time_s", "opening_mm", "fluid_pressure_MPa"],
                "points": [{
                    "x_m": float(x),
                    "z_m": float(z),
                    "values": rows
                } for (x, z), rows in zip(grid_points, grid_rows)],
            },
            "time_histories": histories,
        }
        return result, volume_rows, touched

    def touches_core_edge(self, state):
        """True when the open footprint reaches the edge of the separable (refined) zone."""
        core = self.deck.box("core")
        extents = footprint_extents(state[0], state[3])
        if core is None or extents is None:
            return False
        lo, hi = core
        tol = 1e-6 * max(1.0, float(np.max(np.abs(hi))))
        x_min, x_max, z_min, z_max = extents
        return (x_max >= hi[0] - tol or z_max >= hi[2] - tol or (not self.deck.mirror_x and x_min <= lo[0] + tol)
                or (not self.deck.mirror_z and z_min <= lo[2] + tol))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", required=True)
    parser.add_argument("--run", default="Production", help="run name under runs/<CASE>/ (default: Production)")
    parser.add_argument("--workdir", help="workspace (default: $ARMA_HF_WORKDIR or ../GEOS_ARMA-HF-Benchmark)")
    parser.add_argument("--arma-repo", help="organizer repository (default: <workdir>/arma_hf_benchmarks)")
    parser.add_argument("--metadata", help="team metadata JSON (default: <workdir>/results/metadata_team.json)")
    parser.add_argument("--out", help="output JSON (default: <workdir>/results/<CASE>/<CASE>.json)")
    parser.add_argument("--open-tol", type=float, default=0.0, help="aperture [m] above which an element is open")
    parser.add_argument("--comments", default="", help="extra text appended to metadata.comments")
    parser.add_argument("--copy-to-submission",
                        action="store_true",
                        help="also copy to the organizer submission/json/ folder")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    case = workspace.check_case(args.case)
    work = workspace.workdir(args.workdir)
    repo = workspace.arma_repo(work, args.arma_repo)
    tools = workspace.arma_tools(repo)
    run_path = workspace.run_dir(work, case, args.run)
    if not (run_path / "fracture_fields.hdf5").is_file():
        raise SystemExit(f"No fracture_fields.hdf5 in {run_path}; run scripts/runCase.sh first.")

    converter = Converter(case, run_path, tools, args.open_tol)
    result, volume_rows, touched = converter.convert()
    if not volume_rows:
        raise SystemExit(f"{run_path}: no prescribed output time was reached.")

    deck = converter.deck
    residual_aperture(deck)    # defaultAperture and apertureTable must agree
    log_path = run_path / "geos.log"
    log_text = log_path.read_text(errors="replace") if log_path.is_file() else ""
    team_path = Path(args.metadata) if args.metadata else work / "results" / "metadata_team.json"
    team = workspace.read_json(team_path)
    if team is None:
        template = workspace.BENCHMARK_DIR / "scripts" / "metadata_template.json"
        print(f"WARNING: {team_path} not found; using {template.name} (modeler/hardware unknown).")
        team = workspace.read_json(template)
    run_info = workspace.read_json(run_path / "run_info.json", {})

    end_time = converter.config["end_time_s"]
    comments = [
        f"GEOS Hydrofracture solver, {deck.symmetry_text()}; results unfolded to the full (x, z) plane.",
        "Front: outer boundary of the open fracture elements (mechanical aperture > "
        f"{args.open_tol:g} m), i.e. element edges.",
        "Fields: value of the containing fracture element (mean over adjacent elements on element edges); "
        "opening is the mechanical aperture (normal displacement jump), pressure is the absolute fluid pressure.",
        "Volume: sum of element aperture x element area over open elements.",
    ]
    if touched:
        comments.append("WARNING: the footprint reached the edge of the separable zone at t = "
                        f"{', '.join('%g' % t for t in touched)} s.")
        print("WARNING: footprint reached the edge of the separable (refined) zone at", touched)
    setup = run_info.get("setup") or run_info.get("variant")    # "variant" in runs made before the rename
    if setup:
        comments.append(f"Sensitivity setup {setup}.")
    if args.comments:
        comments.append(args.comments)
    result = {"metadata": metadata.build(team, run_info, deck, log_text, end_time, comments), **result}
    if not result["metadata"]["simulation_complete"]:
        print(f"NOTE: partial calculation, final time {result['metadata']['final_time_s']} s of {end_time:g} s.")

    out = Path(args.out) if args.out else workspace.default_json(work, case, args.run)
    path = tools["submission_io"].write_submission(result, out, overwrite=args.overwrite)
    injected = tools["injection_history"].cumulative_injected_volume(np.asarray([r[0] for r in volume_rows]),
                                                                     converter.config["injection_schedule"])
    ratio = np.asarray([r[1] for r in volume_rows]) / np.maximum(injected, 1e-300)
    print(f"Wrote {path}")
    print(f"  snapshots {len(result['fracture_fronts'])}/{len(converter.config['snapshot_times_s'])}, "
          f"history times {len(volume_rows)}/{len(converter.config['history_times_s'])}")
    print(f"  fracture volume / injected volume: first {ratio[0]:.4f}, last {ratio[-1]:.4f}")
    fluid = [converter.fluid.get(r[0]) for r in volume_rows]
    if all(f is not None for f in fluid):
        fluid_ratio = np.asarray([f[0] for f in fluid]) / np.maximum(injected, 1e-300)
        closed = np.asarray([f[1] / max(f[0], 1e-300) for f in fluid])
        print(f"  fluid volume (hydraulic aperture) / injected volume: first {fluid_ratio[0]:.4f}, "
              f"last {fluid_ratio[-1]:.4f}; share in elements that are not open: first {closed[0]:.2%}, "
              f"last {closed[-1]:.2%}")
    if args.copy_to_submission:
        target = repo / "submission" / "json" / f"{case}.json"
        shutil.copyfile(path, target)
        print(f"  copied to {target}")


if __name__ == "__main__":
    main()
