"""Locations of the GEOS decks, the workspace and the organizer repository.

Run outputs and results go to a workspace of your choice, ``--workdir`` or
``$ARMA_HF_WORKDIR``. It defaults to ``GEOS_ARMA-HF-Benchmark`` next to the GEOS checkout::

    <workdir>/arma_hf_benchmarks/   organizer clone (problem descriptions, registry, tools, checker)
    <workdir>/runs/<CASE>/<run>/    raw GEOS output
    <workdir>/results/<CASE>/       converted JSON, checks, sensitivity reports

The workspace may also be inside the GEOS checkout (for example this benchmark folder, whose
.gitignore covers runs/ and results/); a warning is printed if git would see the outputs.
"""
import importlib
import json
import os
import subprocess
import sys
from pathlib import Path

CASES = ("HFB1a", "HFB1b", "HFB1c", "HFB2", "HFB3", "HFB4a", "HFB4b", "HFB5", "HFB6")

BENCHMARK_DIR = Path(__file__).resolve().parents[2]
GEOS_ROOT = BENCHMARK_DIR.parents[2]
DEFAULT_WORKDIR = GEOS_ROOT.parent / "GEOS_ARMA-HF-Benchmark"


def check_case(case):
    if case not in CASES:
        raise SystemExit(f"Unknown case {case!r}; choose one of {', '.join(CASES)}.")
    return case


def workdir(value=None):
    """Workspace root: --workdir, then $ARMA_HF_WORKDIR, then the default sibling folder."""
    path = Path(value or os.environ.get("ARMA_HF_WORKDIR") or DEFAULT_WORKDIR).expanduser().resolve()
    if path == GEOS_ROOT or GEOS_ROOT in path.parents:
        unignored = [d for d in ("runs", "results") if not _git_ignored(path / d / "probe")]
        if unignored:
            print(
                f"WARNING: workspace {path} is inside the GEOS repository and git does not ignore its "
                f"{' and '.join(d + '/' for d in unignored)}; do not commit run outputs or results.",
                file=sys.stderr)
    return path


def _git_ignored(path):
    """True if git ignores `path` in the GEOS checkout."""
    try:
        result = subprocess.run(["git", "-C", str(GEOS_ROOT), "check-ignore", "-q", str(path)], capture_output=True)
    except OSError:
        return False
    return result.returncode == 0


def arma_repo(work, value=None):
    """Organizer repository: --arma-repo, then <workdir>/arma_hf_benchmarks."""
    path = Path(value).expanduser().resolve() if value else work / "arma_hf_benchmarks"
    if not (path / "tools" / "export_cases.json").is_file():
        raise SystemExit(f"Organizer repository not found at {path} (expected tools/export_cases.json). "
                         "Clone https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks there or pass --arma-repo.")
    return path


def arma_tools(repo):
    """Import the organizer tools (read-only use; never copied into GEOS)."""
    tools = str(repo / "tools")
    if tools not in sys.path:
        sys.path.insert(0, tools)
    names = ("submission_io", "submission_metadata", "injection_history", "hf_submission_reader")
    return {name: importlib.import_module(name) for name in names}


def case_dir(case):
    return BENCHMARK_DIR / case


def deck_path(case, deck):
    return case_dir(case) / f"{case}_{deck}.xml"


def run_dir(work, case, run):
    return work / "runs" / case / run


CHECK_FILE = "sensitivityCheck.json"    # per case: report criteria and smoke-run settings


def sensitivity_check(case):
    """<CASE>/sensitivityCheck.json: tolerance, metric_times_s, primary_metrics and smoke."""
    data = read_json(case_dir(case) / CHECK_FILE)
    if data is None:
        raise SystemExit(f"{case}/{CHECK_FILE} not found.")
    return data


def results_dir(work, case):
    return work / "results" / case


def study_file(work, case, tag):
    """Study saved by runSensitivity.py --generate-xml (sensitivityCheck.json + the setups given)."""
    return results_dir(work, case) / tag / "study.json"


def default_json(work, case, run):
    """Submission candidate for production runs, per-variant files for sensitivity runs."""
    if run.startswith("SensitivityStudy") and "/" in run:
        tag, variant = run.split("/", 1)
        return results_dir(work, case) / tag / (variant.replace("/", "_") + ".json")
    if run in ("Production", ""):
        return results_dir(work, case) / f"{case}.json"
    return results_dir(work, case) / "runs" / (run.replace("/", "_") + ".json")


def read_json(path, default=None):
    path = Path(path)
    if not path.is_file():
        return default
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    return path
