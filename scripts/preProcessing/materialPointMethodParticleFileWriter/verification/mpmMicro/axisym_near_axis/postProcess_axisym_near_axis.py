#!/usr/bin/env python3
"""Fail on missing data or mismatch with an analytic rigid-body motion."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mpm_vv_micro_post import run_case
if __name__=='__main__':
    raise SystemExit(run_case('axisym_near_axis'))
