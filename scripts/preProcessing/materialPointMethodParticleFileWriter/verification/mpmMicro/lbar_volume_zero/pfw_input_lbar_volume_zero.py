# -*- coding: utf-8 -*-
"""Fast MPM solver integration test: LBar=2 zero-divergence invariance.

Approximately 30 particles, O(10) steps; analytical constant-velocity oracle.
"""
#[pfw_dependency] pfw:mpm_vv_micro_pfw.py
#[pfw_dependency] pfw:mpm_vv_micro_cases.py
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mpm_vv_micro_pfw import build
pfw = build('lbar_volume_zero')
