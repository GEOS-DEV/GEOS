#!/usr/bin/env python3
"""Regression tests for the PFW-only fast suite dispatcher (no GEOS binary)."""
from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

PFW = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PFW))
import mpm_vv_suite as suite


class FastPFWOnly(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="fast-pfw-routing-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / "verification"
        self.root.mkdir(parents=True)
        self.exe = Path(self.tmp.name) / "geosx"
        self.exe.write_text("#!/bin/sh\nexit 0\n")
        self.exe.chmod(0o755)
        self.cases = [self.mk_case(name) for name in ("pic_plane", "axisym_q1")]
        external = Path(self.tmp.name) / "src/coreComponents/physicsSolvers/solidMechanics/unitTests"
        external.mkdir(parents=True)
        self.cpp_case = suite.Case("MPM-MAP-kernel", external, "pfw_input_not_a_case.py",
                                   "MPM-MAP-kernel", "unit", "unitTest", "runTest")

    def mk_case(self, name):
        folder = self.root / "mpmMicro" / name
        folder.mkdir(parents=True)
        (folder / f"pfw_input_{name}.py").write_text("# PFW fixture\n")
        (folder / "runTest").write_text("#!/bin/sh\n")
        return suite.Case(f"mpmMicro_{name}", folder, f"pfw_input_{name}.py",
                          f"mpmMicro_{name}", "mpm", name, "runTest")

    def invoke(self, action="fast", extra=(), results=None, env=None):
        results = results or {}
        counts = []

        def fake_dispatch(args, cases):
            counts.extend(c.case_id for c in cases)
            records = []
            for case in cases:
                kind = results.get(case.case_id, "PASS")
                output = case.source_dir / "output" / case.case_id
                output.mkdir(parents=True, exist_ok=True)
                if kind not in ("missing", "prepare"):
                    payload = "not-json" if kind == "invalid" else json.dumps({
                        "status": "PASS" if kind == "mismatch" else kind,
                        "case": "not-this-case" if kind == "mismatch" else
                        case.case_id.removeprefix("mpmMicro_"),
                        "errors": ["injected mismatch"] if kind == "FAIL" else [],
                    })
                    (output / f"{case.case_id}_summary.json").write_text(payload)
                records.append({"case_id": case.case_id,
                                "returncode": 2 if kind == "runner-error" else 0})
            return records

        argv = ["mpm_vv_suite.py", action, *extra]
        stdout = io.StringIO()
        with patch.object(suite, "suite_root", return_value=self.root), \
             patch.object(suite, "discover_cases", return_value=self.cases + [self.cpp_case]), \
             patch.object(suite, "dispatch", side_effect=fake_dispatch), \
             patch.object(suite.subprocess, "run", side_effect=AssertionError("C++ unit-test execution forbidden")), \
             patch.object(sys, "argv", argv), \
             patch.dict(os.environ, env or {}, clear=False), \
             contextlib.redirect_stdout(stdout):
            code = suite.main()
        return code, counts, stdout.getvalue()

    def test_fast_runs_only_pfw_input_cases_and_validates_both(self):
        code, cases, output = self.invoke(extra=("--local-geos", str(self.exe)))
        self.assertEqual(code, 0, output)
        self.assertEqual(cases, ["mpmMicro_pic_plane", "mpmMicro_axisym_q1"])
        self.assertIn("2/2 passed", output)
        report = json.loads((self.root / "verification_suite_report" /
                             "verification_fast_pfw_results.json").read_text())
        self.assertEqual(report["passed"], 2)
        self.assertEqual(report["failed"], 0)

    def test_micro_alias_selects_the_same_pfw_cases(self):
        code, cases, output = self.invoke(action="micro", extra=("--local-geos", str(self.exe)))
        self.assertEqual(code, 0, output)
        self.assertEqual(len(cases), 2)

    def test_case_filter_selects_one_pfw_input(self):
        code, cases, output = self.invoke(extra=("--local-geos", str(self.exe), "--case", "axisym"))
        self.assertEqual(code, 0, output)
        self.assertEqual(cases, ["mpmMicro_axisym_q1"])

    def test_failed_oracle_propagates_failure(self):
        code, _, output = self.invoke(extra=("--local-geos", str(self.exe)),
                                      results={"mpmMicro_pic_plane": "FAIL"})
        self.assertEqual(code, 1, output)
        self.assertIn("numerical oracle failed", output)
        self.assertIn("1/2 passed", output)

    def test_missing_oracle_is_not_a_pass(self):
        code, _, output = self.invoke(extra=("--local-geos", str(self.exe)),
                                      results={"mpmMicro_pic_plane": "missing"})
        self.assertEqual(code, 1, output)
        self.assertIn("missing numerical oracle", output)

    def test_corrupt_oracle_is_not_a_pass(self):
        code, _, output = self.invoke(extra=("--local-geos", str(self.exe)),
                                      results={"mpmMicro_pic_plane": "invalid"})
        self.assertEqual(code, 1, output)
        self.assertIn("unreadable numerical oracle", output)

    def test_wrong_case_oracle_is_not_a_pass(self):
        code, _, output = self.invoke(extra=("--local-geos", str(self.exe)),
                                      results={"mpmMicro_pic_plane": "mismatch"})
        self.assertEqual(code, 1, output)
        self.assertIn("oracle case mismatch", output)

    def test_runner_failure_cannot_be_overridden_by_oracle(self):
        code, _, output = self.invoke(extra=("--local-geos", str(self.exe)),
                                      results={"mpmMicro_pic_plane": "runner-error"})
        self.assertEqual(code, 1, output)
        self.assertIn("runner/GEOS/postprocessor exited with 2", output)

    def test_prepare_only_has_no_claimed_numeric_pass(self):
        code, _, output = self.invoke(extra=("--prepare-only",),
                                      results={"mpmMicro_pic_plane": "prepare"})
        self.assertEqual(code, 0)
        self.assertIn("no GEOS solver or numerical validation", output)
        self.assertNotIn("2/2 passed", output)

    def test_fast_requires_executable(self):
        with patch.object(suite, "suite_root", return_value=self.root), \
             patch.dict(os.environ, {"GEOS_EXECUTABLE": "", "GEOSX_EXECUTABLE": ""}), \
             patch.object(suite.shutil, "which", return_value=None):
            class Args: local_geos = None; prepare_only = False
            with self.assertRaisesRegex(SystemExit, "--local-geos"):
                suite.resolve_fast_geos(Args())

    def test_environment_executable_is_supported(self):
        code, cases, _ = self.invoke(env={"GEOS_EXECUTABLE": str(self.exe)})
        self.assertEqual(code, 0)
        self.assertEqual(len(cases), 2)


if __name__ == "__main__":
    unittest.main()
