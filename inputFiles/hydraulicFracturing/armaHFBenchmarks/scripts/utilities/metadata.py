"""Run metadata for the organizer JSON (14 mandatory fields plus optional ones)."""
import re

import numpy as np

NO_INFORMATION = "No information"

_DOF_ROW = re.compile(r"\|\s*\d+\s*\|\s*(\w+)\s*\|\s*(\d+)\s*\|\s*(\d+)\s*\|")
_TOTAL_TIME = re.compile(r"^total time\s+\S+\s+\(([0-9.eE+-]+) s\)", re.M)


def log_dofs(log_text):
    """Last 'summary of declared fields' table of the GEOS log: {field: global DOF count}."""
    tables = log_text.split("The summary of declared fields and coupling")
    if len(tables) < 2:
        return {}
    return {m.group(1): int(m.group(3)) for m in _DOF_ROW.finditer(tables[-1].split("\n\n")[0])}


def log_wall_time(log_text):
    match = _TOTAL_TIME.search(log_text)
    return float(match.group(1)) if match else None


_SUBSTEPS = re.compile(r"substep dts\s*:\s*([^#\n]*)")
_DT = re.compile(r"([0-9][0-9.eE+-]*) s")
TAIL_DT = 2.0e-3    # the 1 ms cycle after the final time (maxTime = end + 1e-3) is not a physical step


def log_accepted_steps(log_text, start_time=0.0):
    """Accepted time steps, in order, from the per-cycle 'substep dts' summaries of geos.log.

    A cycle completed in several substeps (after a time-step cut) lists all of them. The final
    cycle is dropped when it is the 1 ms tail added after the end time. Steps before t = 0 (a
    pre-injection step, when the run starts at start_time < 0) are not part of the simulation.
    """
    cycles = [[float(v) for v in _DT.findall(block)] for block in _SUBSTEPS.findall(log_text)]
    cycles = [c for c in cycles if c]
    if cycles and sum(cycles[-1]) <= TAIL_DT:
        cycles = cycles[:-1]
    steps, t = [], start_time
    for dt in (dt for cycle in cycles for dt in cycle):
        if t >= -1e-9:
            steps.append(dt)
        t += dt
    return steps


def step_statistics(dts):
    """(count, min, max) of the accepted time steps, or 'No information'."""
    dts = [dt for dt in dts if dt > 1e-12]
    if not dts:
        return NO_INFORMATION, NO_INFORMATION, NO_INFORMATION
    return len(dts), float(min(dts)), float(max(dts))


def spatial_unknowns(dofs, deck):
    """Active scalar unknowns at the last step: free displacement components + pressures."""
    if "totalDisplacement" not in dofs:
        return NO_INFORMATION
    count = dofs["totalDisplacement"] - deck.constrained_displacement_dofs()
    count += sum(v for k, v in dofs.items() if k != "totalDisplacement")
    return int(count)


def build(team, run_info, deck, log_text, end_time, comments):
    """Assemble the metadata object; unknown values are reported as 'No information'."""
    run_info = run_info or {}
    team = dict(team or {})
    dofs = log_dofs(log_text)
    steps = log_accepted_steps(log_text, deck.min_time() if deck is not None else 0.0)
    count, dt_min, dt_max = step_statistics(steps)
    final_time = float(sum(steps)) if steps else NO_INFORMATION
    wall = run_info.get("wall_time_s")
    if wall is None:
        wall = log_wall_time(log_text)
    h_min, h_max = deck.mesh_size_range()
    hardware = team.pop("hardware", None) or NO_INFORMATION
    if run_info.get("np"):
        hardware = f"{hardware}; {run_info['np']} MPI ranks" if hardware != NO_INFORMATION else (
            f"{run_info.get('cpu', 'unknown CPU')}, {run_info['np']} MPI ranks")
    meta = {
        "code_name": team.pop("code_name", "GEOS"),
        "code_version": run_info.get("git_describe") or NO_INFORMATION,
        "code_availability": team.pop("code_availability", "open-source"),
        "modeler": team.pop("modeler", None) or NO_INFORMATION,
        "hardware": hardware,
        "wall_time_s": float(wall) if wall is not None else NO_INFORMATION,
        "spatial_unknowns_final": spatial_unknowns(dofs, deck),
        "mesh_size_min_m": h_min,
        "mesh_size_max_m": h_max,
        "time_step_count": count,
        "time_step_min_s": dt_min,
        "time_step_max_s": dt_max,
        "simulation_complete": bool(final_time != NO_INFORMATION and final_time >= end_time - 1e-6),
        "final_time_s": final_time,
        "example_only": False,
    }
    if run_info.get("git_commit"):
        meta["git_commit"] = run_info["git_commit"] + (" (with local modifications)"
                                                       if run_info.get("git_dirty") else "")
    meta["domain_dimensions_m"] = deck.domain_dimensions()
    meta["solver_tolerances"] = deck.solver_settings()
    if run_info.get("os"):
        meta["operating_system"] = run_info["os"]
    team_comments = team.pop("comments", "")
    for key, value in team.items():
        if not key.startswith("_"):
            meta.setdefault(key, value)
    meta["comments"] = " ".join(([team_comments] if team_comments else []) + comments)
    return meta
