#!/usr/bin/env python3
"""Numerical oracle for short PFW MPM-only free-motion integration tests.

This script reads *real GEOS tracer and box-average histories*. Missing
outputs, missing columns, NaN fields, wrong initial speeds, wrong particle
trajectories and nonzero free-flight stress are hard failures. It never uses
PNG existence as evidence. It writes a machine-readable PASS/FAIL summary.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
from mpm_vv_micro_cases import CASES, STOP, YOUNG, RHO, velocity


def _find_run_dir(source: Path, out: Path, case_name: str, explicit: str) -> Path:
    if explicit:
        path = Path(explicit).resolve()
        if not path.is_dir():
            raise FileNotFoundError(path)
        return path
    # The common folder runner records the exact staged run path.
    manifests = sorted(out.glob('*_jobs.json'))
    for manifest in manifests:
        data = json.loads(manifest.read_text())
        for subcase in data.get('subcases', []):
            run_dir = subcase.get('jobs', {}).get('run_dir')
            if run_dir and Path(run_dir).is_dir():
                return Path(run_dir)
    raise FileNotFoundError('no run_dir in folder manifest; pass --run-dir')


def _traces(run_dir: Path) -> list[list[dict[str,float]]]:
    result = []
    for p in sorted(run_dir.glob('mpmMicroTracer_*.csv')):
        with p.open(newline='') as fp:
            reader = csv.DictReader(fp)
            required = {'t','x','y','z','particleID','velocityX','velocityY','velocityZ',
                        'stressXX','stressYY','stressZZ','mass'}
            missing = required - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f'{p.name}: missing columns {sorted(missing)}')
            data = []
            for row in reader:
                data.append({name:float(row[name]) for name in required})
        if len(data) < 2:
            raise ValueError(f'{p.name}: fewer than two time samples')
        if any(not math.isfinite(value) for row in data for value in row.values()):
            raise ValueError(f'{p.name}: nonfinite tracer values')
        if any(b['t'] <= a['t'] for a,b in zip(data, data[1:])):
            raise ValueError(f'{p.name}: timestamps not increasing')
        result.append(data)
    if len(result) < 2:
        raise ValueError('two independent tracer CSVs were expected')
    return result


def check(case_name: str, run_dir: Path) -> dict:
    spec = CASES[case_name]
    vref = velocity(spec)
    traces = _traces(run_dir)
    errors: list[str] = []
    max_velocity_error = 0.0
    max_trajectory_error = 0.0
    max_stress = 0.0
    max_mass_drift = 0.0
    final = 0.0
    for i, series in enumerate(traces):
        first = series[0]
        particle_id = first['particleID']
        mass = first['mass']
        if mass <= 0:
            errors.append(f'tracer {i}: nonpositive particle mass')
        for row in series:
            if row['particleID'] != particle_id:
                errors.append(f'tracer {i}: particle identity changed')
            t = row['t']
            final = max(final,t)
            max_mass_drift = max(max_mass_drift, abs(row['mass']-mass)/max(abs(mass),1e-12))
            for j, axis in enumerate('xyz'):
                max_velocity_error = max(max_velocity_error,abs(row['velocity'+axis.upper()]-vref[j]))
                expected = first[axis] + vref[j] * (t - first['t'])
                max_trajectory_error = max(max_trajectory_error,abs(row[axis]-expected))
            max_stress = max(max_stress, *(abs(row['stress'+k]) for k in ('XX','YY','ZZ')))
    if final < 0.90 * STOP:
        errors.append(f'final tracer time {final:.6g} below 90% of {STOP:.6g}')
    if max_velocity_error > 5.0e-4:
        errors.append(f'velocity error {max_velocity_error:.3g} > 5e-4')
    if max_trajectory_error > 6.0e-5:
        errors.append(f'trajectory error {max_trajectory_error:.3g} > 6e-5')
    if max_mass_drift > 1.0e-8:
        errors.append(f'particle mass drift {max_mass_drift:.3g} > 1e-8')
    if max_stress > 1.0e-2 * YOUNG:
        errors.append(f'free-flight stress magnitude {max_stress:.3g} > 1% Young modulus')

    # Physical material volume is part of this small integration test. The
    # native 2D particle volume must include the configured thickness; in
    # axisymmetry it must include the full 2*pi*r ring measure.
    box = run_dir / 'boxAverageHistory.csv'
    if not box.is_file():
        errors.append('missing boxAverageHistory.csv for physical-volume check')
    else:
        with box.open(newline='') as fp:
            rows = list(csv.DictReader(fp, skipinitialspace=True))
        if not rows:
            errors.append('empty boxAverageHistory')
        else:
            row = rows[0]
            column = next((k for k in row if k.strip().lower() == 'volume'), None)
            if column is None:
                errors.append('missing material volume column in boxAverageHistory')
            else:
                measured = float(row[column])
                if spec['dimension'] == 'axisym':
                    r_min = 0.0 if case_name == 'axisym_near_axis' else 0.25
                    predicted = math.pi * (0.75 ** 2 - r_min ** 2) * 0.5
                elif spec['dimension'] == 'plane':
                    predicted = 0.5 ** 2 * float(spec.get('thickness', 0.125))
                else:
                    predicted = 0.5 ** 3
                relative_error = abs(measured-predicted)/predicted
                if not math.isfinite(relative_error) or relative_error > 0.15:
                    errors.append(f'physical material volume relative error {relative_error:.3g} > 0.15 '
                                  f'(observed {measured:.6g}, expected {predicted:.6g})')
    return dict(case=case_name, status='PASS' if not errors else 'FAIL',
                capability=spec['capability'], tracer_count=len(traces),
                maximum_velocity_error=max_velocity_error,
                maximum_trajectory_error=max_trajectory_error,
                maximum_mass_drift=max_mass_drift,
                maximum_free_flight_stress=max_stress,
                final_time=final, errors=errors)


def run_case(case_name: str, argv=None) -> int:
    parser=argparse.ArgumentParser(description='MPM micro-simulation oracle')
    parser.add_argument('--source-dir', default='.')
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--run-dir', default='')
    args, _unused = parser.parse_known_args(argv)
    output = Path(args.output_dir).resolve()
    output.mkdir(parents=True,exist_ok=True)
    try:
        run_dir = _find_run_dir(Path(args.source_dir), output, case_name, args.run_dir)
        result = check(case_name, run_dir)
    except Exception as exc:
        result = {'case':case_name, 'status':'FAIL',
                  'error':f'{type(exc).__name__}: {exc}'}
    (output / f'mpmMicro_{case_name}_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    return 0 if result['status'] == 'PASS' else 1


if __name__=='__main__':
    import sys
    if len(sys.argv)<2 or sys.argv[1] not in CASES:
        raise SystemExit('usage: micro_post.py CASE [--output-dir DIR]')
    raise SystemExit(run_case(sys.argv[1],sys.argv[2:]))
