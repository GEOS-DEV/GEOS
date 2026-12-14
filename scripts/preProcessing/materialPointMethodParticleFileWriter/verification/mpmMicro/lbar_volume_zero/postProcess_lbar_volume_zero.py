#!/usr/bin/env python3
"""Evaluate the analytical trajectory, velocity, mass, stress and time."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mpm_vv_micro_post import run_case
if __name__=='__main__':
    raise SystemExit(run_case('lbar_volume_zero'))
