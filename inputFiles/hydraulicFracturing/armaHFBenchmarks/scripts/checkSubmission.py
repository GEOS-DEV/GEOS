"""Check a converted JSON with the organizer reader and the registry (pre-flight for the notebook).

    python checkSubmission.py --case HFB1a                      # results/HFB1a/HFB1a.json
    python checkSubmission.py --case HFB1a --json path/to/file.json

This reproduces the format, metadata and sampling checks of the organizer notebook
notebooks/check_hf_submission.ipynb. It does not replace it: the organizers require running the
notebook and inspecting all of its figures before uploading. The report is also written next to
the JSON (check.txt for the submission candidate).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utilities import workspace    # noqa: E402


def check_file(case, path, tools):
    lines, issues = [], []

    def report(label, passed, detail=""):
        lines.append(f"[{'OK' if passed else 'CHECK'}] {label}" + (f": {detail}" if detail else ""))
        if not passed:
            issues.append(label)

    reader, io = tools["hf_submission_reader"], tools["submission_io"]
    meta_tools = tools["submission_metadata"]
    cfg = io.read_configuration(case)
    try:
        data = reader.read_submission(path, allow_missing=True)
    except ValueError as error:
        report("organizer reader", False, str(error))
        return lines, issues
    report("organizer reader (format, fronts, exterior opening/pressure rules)", True)

    raw = workspace.read_json(path)
    meta = raw.get("metadata", {})
    try:
        meta_tools.complete_metadata(meta)
        missing = [k for k in meta_tools.MANDATORY_FIELDS if k not in meta]
        report("mandatory metadata present and typed", not missing, ", ".join(missing))
    except ValueError as error:
        report("mandatory metadata present and typed", False, str(error))
    unknown = [k for k in meta_tools.MANDATORY_FIELDS if meta.get(k) == meta_tools.NO_INFORMATION]
    if unknown:
        lines.append(f"[INFO] metadata reported as 'No information': {', '.join(unknown)}")
    report("example_only flag cleared", meta.get("example_only") in (None, False))

    tol = reader.TIME_ATOL_S

    def times(label, actual, expected):
        actual = np.asarray(actual, dtype=float)
        if not len(actual):
            report(f"{label} present", False)
            return
        dist = np.abs(actual[:, None] - np.asarray(expected)[None, :])
        report(f"{label} use prescribed times", bool(np.all(dist.min(axis=1) <= tol)))
        absent = np.asarray(expected)[dist.min(axis=0) > tol]
        if len(absent):
            lines.append(f"[PARTIAL] {label}: {len(absent)} prescribed times absent (first {absent[0]:g} s)")
            report(f"{label} coverage consistent with simulation_complete", meta.get("simulation_complete") is not True)
        final = meta.get("final_time_s")
        if isinstance(final, (int, float)) and not isinstance(final, bool):
            report(f"{label} within final_time_s", actual[-1] <= final + tol)

    times("snapshots", data["snapshot_times_s"], cfg["snapshot_times_s"])
    history = data["time_histories"]
    times("histories", history["time_s"], cfg["history_times_s"])

    grid = data["grid"]
    if grid is not None:
        same = (len(grid["x_m"]) == len(cfg["grid_x_m"]) and np.allclose(grid["x_m"], cfg["grid_x_m"], atol=1e-8)
                and len(grid["z_m"]) == len(cfg["grid_z_m"]) and np.allclose(grid["z_m"], cfg["grid_z_m"], atol=1e-8))
        report("spatial grid matches the registry", same)
    ids = {p["id"]: (p["x_m"], p["z_m"]) for p in history["points"]}
    expected = dict(zip(cfg["point_ids"], map(tuple, cfg["points_xz_m"])))
    report("observation points match the registry",
           set(ids) == set(expected) and all(np.allclose(ids[k], expected[k], atol=1e-8) for k in ids))
    if cfg["include_max_extents"]:
        dims = history.get("fracture_dimensions")
        report("fracture dimensions present", dims is not None)

    if "fracture_volume_m3" in history and len(history["time_s"]):
        injected = tools["injection_history"].cumulative_injected_volume(history["time_s"], cfg["injection_schedule"])
        ratio = history["fracture_volume_m3"] / np.maximum(injected, 1e-300)
        lines.append(f"[INFO] fracture volume / injected volume: min {ratio.min():.4f}, max {ratio.max():.4f}, "
                     f"last {ratio[-1]:.4f}")
    lines.append("[INFO] format checks do not establish accuracy or convergence; run the organizer notebook "
                 "and inspect every figure before uploading.")
    return lines, issues


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", required=True)
    parser.add_argument("--json", help="JSON file (default: <workdir>/results/<CASE>/<CASE>.json)")
    parser.add_argument("--workdir")
    parser.add_argument("--arma-repo")
    args = parser.parse_args()

    case = workspace.check_case(args.case)
    work = workspace.workdir(args.workdir)
    tools = workspace.arma_tools(workspace.arma_repo(work, args.arma_repo))
    path = Path(args.json) if args.json else workspace.results_dir(work, case) / f"{case}.json"
    if not path.is_file():
        raise SystemExit(f"{path} not found.")
    lines, issues = check_file(case, path, tools)
    text = "\n".join([f"Check of {path}"] + lines + [f"{len(issues)} issue(s)"]) + "\n"
    print(text, end="")
    out = path.parent / ("check.txt" if path.name == f"{case}.json" else path.stem + ".check.txt")
    out.write_text(text)
    sys.exit(1 if issues else 0)


if __name__ == "__main__":
    main()
