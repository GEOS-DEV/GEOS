#!/usr/bin/env python3
"""Fast source-level MPM tests without GEOS, MPI, BLT or the scheduler.

Compiles the actual production MPM header implementations with a minimal
DataTypes adapter, then executes named numerical tests with explicit failures.
The adapter is *only* a stand-in for common/DataTypes.hpp; no solver algorithms
are replaced or mocked. Full GEOS/MPM time stepping remains a separate test tier.

Examples:
    python3 mpm_fast_regression.py --list
    python3 mpm_fast_regression.py
    python3 mpm_fast_regression.py --case MPM-MAP --case MPM-KIN
    CXX=clang++ python3 mpm_fast_regression.py --json smoke.json
"""
from __future__ import annotations

import argparse
import json
import os
import shlex
from pathlib import Path
import subprocess
import sys
import tempfile
import time


def paths() -> tuple[Path, Path, Path]:
    here = Path(__file__).resolve()
    root = next((p for p in here.parents
                 if (p / "src/coreComponents/mesh/ParticleGeometry.hpp").is_file()), None)
    if root is None:
        raise RuntimeError("Could not locate GEOS source root")
    unit = root / "src/coreComponents/physicsSolvers/solidMechanics/unitTests"
    return root, unit / "testMPMFastKernels.cpp", unit / "mpm_fast_cases.txt"


def cases_from_manifest(path: Path) -> list[str]:
    cases = [line.strip() for line in path.read_text().splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    if not cases or len(cases) != len(set(cases)):
        raise ValueError("MPM quick-test manifest is empty or has duplicate IDs")
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="List available case IDs (no compiler needed)")
    parser.add_argument("--case", action="append", default=[], metavar="TEXT",
                        help="Select cases containing this substring; can be repeated")
    parser.add_argument("--max-cases", type=int, default=None)
    parser.add_argument("--cxx", default=os.environ.get("CXX", "c++"),
                        help="C++17 compiler (default CXX or c++)")
    parser.add_argument("--json", type=Path, help="Write machine-readable pass/fail results")
    args = parser.parse_args()
    root, source, manifest = paths()
    cases = cases_from_manifest(manifest)
    selected = [c for c in cases if not args.case or any(f in c for f in args.case)]
    if args.max_cases is not None:
        selected = selected[:args.max_cases]
    if not selected:
        print("No MPM fast regression tests matched the requested filters", file=sys.stderr)
        return 2
    if args.list:
        for name in selected:
            print(name)
        return 0

    t0 = time.monotonic()
    records: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="geos-mpm-fast-") as temp:
        directory = Path(temp)
        (directory / "common").mkdir()
        (directory / "common/DataTypes.hpp").write_text(
            "#pragma once\n#define GEOS_HOST_DEVICE\n#define GEOS_FORCE_INLINE inline\n"
            "namespace geos { using real64=double; using integer=int; using localIndex=int; }\n")
        executable = directory / "testMPMFastKernels"
        command = shlex.split(args.cxx) + ["-std=c++17", "-O1", "-Wall", "-Wextra", "-Werror",
                   "-Wfloat-equal", "-Wshadow", "-pedantic", "-I", str(directory),
                   "-I", str(root / "src/coreComponents"), str(source), "-o", str(executable)]
        print("Compiling production MPM headers with", args.cxx, flush=True)
        try:
            compile_result = subprocess.run(command, capture_output=True, text=True, check=False)
        except OSError as error:
            print(f"C++ compiler could not be started: {error}", file=sys.stderr)
            return 127
        if compile_result.returncode:
            print(compile_result.stdout + compile_result.stderr, file=sys.stderr)
            return compile_result.returncode
        actual_list = subprocess.run([str(executable), "--list"], capture_output=True, text=True, check=True)
        actual_cases = actual_list.stdout.splitlines()
        if actual_cases != cases:
            print("Case manifest differs from compiled test registry. Reconcile IDs before running.",
                  file=sys.stderr)
            return 2
        failures = 0
        for name in selected:
            start = time.monotonic()
            result = subprocess.run([str(executable), name], capture_output=True, text=True, check=False)
            status = "PASS" if result.returncode == 0 else "FAIL"
            if result.returncode:
                failures += 1
            diagnostic = (result.stdout + result.stderr).strip()
            print(f"{status} {name} ({time.monotonic()-start:.3f}s)", flush=True)
            if result.returncode:
                print(diagnostic, file=sys.stderr, flush=True)
            records.append({"case_id": name, "status": status, "returncode": result.returncode,
                            "diagnostic": diagnostic, "seconds": round(time.monotonic()-start, 6)})
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps({"total":len(selected), "passed":len(selected)-failures,
                                         "failed":failures, "elapsed_seconds":time.monotonic()-t0,
                                         "cases":records}, indent=2) + "\n")
    print(f"MPM kernel regressions: {len(selected)-failures}/{len(selected)} PASS; "
          f"elapsed {time.monotonic()-t0:.2f}s", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
