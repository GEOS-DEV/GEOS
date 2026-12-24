"""Check closed ten-cell Spycher-Pruess runs using phase-property inventories.

No saved numerical solution is used as the acceptance reference. These checks
exercise algebraic consistency and conservation, not experimental validation.
Only the serial ASCII VTK decks in this directory are supported.
"""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

MW = np.array([.044, .018])


def vtk_states(folder):
    pvd = ET.parse(folder/'flow.pvd').getroot()
    out = []
    for ds in pvd.findall('.//DataSet'):
        vtm = folder/ds.get('file')
        tree = ET.parse(vtm).getroot()
        files = [vtm.parent/x.get('file') for x in tree.findall('.//DataSet')]
        # GEOS uses nested multiblock files. Read the serial ASCII cell data.
        while files and any(p.suffix=='.vtm' for p in files):
            expanded = []
            for path in files:
                if path.suffix == '.vtm':
                    expanded.extend(path.parent/x.get('file')
                                    for x in ET.parse(path).getroot().findall('.//DataSet'))
                else:
                    expanded.append(path)
            files = expanded
        fields = {}
        for file in files:
            if file.suffix != '.vtu':
                continue
            for a in ET.parse(file).getroot().findall('.//CellData/DataArray'):
                if a.get('format') != 'ascii':
                    raise ValueError('Non-ASCII output')
                value = np.fromstring(a.text or '',sep=' ')
                nc = int(a.get('NumberOfComponents','1'))
                if a.get('Name') in fields:
                    raise ValueError('Checker requires serial VTK output')
                fields[a.get('Name')] = value.reshape(-1,nc)
        out.append((float(ds.get('timestep')),fields))
    return out


def inspect_flow(folder, thermal, mass):
    states = vtk_states(folder)
    if [t for t, _ in states] != [0, 1250, 2500, 3750, 5000]:
        raise ValueError('Incomplete output timeline')
    rows = []
    for time, data in states:
        if not all(np.isfinite(x).all() for x in data.values()):
            raise ValueError('Nonfinite VTK fields')
        s = data['phaseVolumeFraction']
        if s.shape != (10, 2):
            raise ValueError('Expected ten cells and two phases')
        rho = data['fluid_phaseDensity']
        comp = data['fluid_phaseCompFraction'].reshape(-1, 2, 2)
        if np.min(s) < -1e-10 or np.any(rho[s > 1e-10] <= 0):
            raise ValueError('Nonphysical saturation or present-phase density')
        if np.min(comp[s > 1e-10]) < -1e-10:
            raise ValueError('Negative present-phase component fraction')
        # Independently reconstruct component amounts from saturations and phase properties.
        reconstructed = np.einsum('cp,cp,cpi->ci', s, rho, comp)
        primary = data['globalCompDensity']
        component_mass = (reconstructed if mass else reconstructed*MW).sum(axis=0)*.1*.2
        primary_mass = (primary if mass else primary*MW).sum(axis=0)*.1*.2
        row = dict(time=time, mass_kg=component_mass.tolist(), primary_mass_kg=primary_mass.tolist(),
            maximum_local_component_closure=float(np.max(abs(reconstructed-primary)/np.maximum(1, abs(primary)))),
            maximum_saturation_sum_error=float(np.max(abs(s.sum(axis=1)-1))),
            maximum_present_phase_composition_sum_error=float(np.max(abs(comp.sum(axis=2)[s>1e-10]-1))),
            pressure_range=[float(data['pressure'].min()), float(data['pressure'].max())],
            temperature_range=[float(data['temperature'].min()), float(data['temperature'].max())],
            gas_saturation_range=[float(s[:,0].min()),float(s[:,0].max())])
        if thermal:
            u = data['fluid_phaseInternalEnergy']
            solid = data['solidEnergy_internalEnergy'].ravel()
            row['energy_J'] = float(.1*np.sum(.2*np.sum(s*rho*u,axis=1) + .8*solid))
        rows.append(row)
    initial = np.array(rows[0]['mass_kg'])
    initial_primary = np.array(rows[0]['primary_mass_kg'])
    for row in rows:
        row['relative_component_balance'] = float(np.max(abs(np.array(row['mass_kg'])-initial)/np.maximum(1,abs(initial))))
        row['relative_primary_balance'] = float(np.max(abs(np.array(row['primary_mass_kg'])-initial_primary)/np.maximum(1,abs(initial_primary))))
        if thermal:
            row['relative_energy_balance'] = abs(row['energy_J']-rows[0]['energy_J'])/max(1,abs(rows[0]['energy_J']))
    metrics = {key:max(row[key] for row in rows) for key in [
        'relative_component_balance','relative_primary_balance','maximum_local_component_closure',
        'maximum_saturation_sum_error','maximum_present_phase_composition_sum_error']}
    if thermal:
        metrics['relative_energy_balance'] = max(row['relative_energy_balance'] for row in rows)
    # Nonuniform initial state must actually evolve, avoiding a trivial closed-cell pass.
    metrics['maximum_pressure_change_Pa'] = float(np.max(abs(states[-1][1]['pressure']-states[0][1]['pressure'])))
    passed = all(value < 1e-7 for key,value in metrics.items() if key != 'maximum_pressure_change_Pa')
    passed &= metrics['maximum_pressure_change_Pa'] > 1e4
    return dict(status='pass' if passed else 'failed', metrics=metrics, inventories=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--thermal', action='store_true')
    parser.add_argument('--mass', action='store_true')
    args = parser.parse_args()
    try:
        result = inspect_flow(args.output, args.thermal, args.mass)
    except Exception as exc:
        result = dict(status='failed', reason=str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(0 if result['status'] == 'pass' else 1)


if __name__ == '__main__':
    main()
