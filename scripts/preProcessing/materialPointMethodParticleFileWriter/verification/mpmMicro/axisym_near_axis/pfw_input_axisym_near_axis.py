#!/usr/bin/env python3
"""Fast GEOS solver integration of one MPM mapping/coupling capability."""
#[pfw_dependency] pfw:mpm_vv_micro_pfw.py
#[pfw_dependency] pfw:mpm_vv_micro_cases.py
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mpm_vv_micro_pfw import build
pfw = build('axisym_near_axis')
