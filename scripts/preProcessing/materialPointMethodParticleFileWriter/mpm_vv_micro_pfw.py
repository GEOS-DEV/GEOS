"""Build very small MPM-only GEOS solver decks from independent case settings."""
from __future__ import annotations
import pfw_geometryObjects as geom
import pfw_tracerPoints as tracers
from mpm_vv_micro_cases import CASES, STOP, YOUNG, RHO, velocity


def build(case_name: str) -> dict:
    if case_name not in CASES:
        raise KeyError(case_name)
    case = CASES[case_name]
    axisymmetric = case['dimension'] == 'axisym'
    plane = case['dimension'] == 'plane'
    v = velocity(case)
    xmin, xmax = (0.0, 1.0) if axisymmetric else (-0.5, 0.5)
    ymin, ymax = -0.5, 0.5
    n = 10
    grid_spacing = (xmax - xmin) / (n - 2)
    thickness = float(case.get('thickness', grid_spacing))
    pfw = {
        'caseName': 'mpmMicro_' + case_name,
        'runDebug': False, 'mBatch': True, 'mSubmitJobs': False,
        'mWallTime': '00:02:00', 'mCores': 1, 'autoRestart': False,
        'xmin': xmin, 'xmax': xmax, 'ymin': ymin, 'ymax': ymax,
        'xpar': 1, 'ypar': 1, 'zpar': 1, 'nI': n, 'nJ': n, 'ppc': 1,
        'periodic': [False, False, False],
        'endTime': STOP, 'plotInterval': STOP, 'restartInterval': 2.0 * STOP,
        'timeIntegrationOption': 'ExplicitDynamic',
        'initialDt': 5.0e-4, 'cflFactor': 0.20,
        'updateMethod': case['update'], 'cpdiDomainScaling': 0,
        'enableContact': 0, 'damageFieldPartitioning': 0,
        'outputType': 'silo', 'plotGridFields': 0,
        'boxAverageHistory': 1, 'boxAverageWriteInterval': STOP / 5,
        'particleFileFields': ['Velocity', 'MaterialType', 'ContactGroup'],
        'materials': ['microElastic'],
        'materialPropertyString':
            '<ElasticIsotropic name="microElastic" defaultDensity="{}" '
            'defaultYoungModulus="{}" defaultPoissonRatio="0.25"/>'.format(RHO, YOUNG),
        'boundaryConditionTypes': [0, 0, 0, 0, 1, 1] if plane else
                                  ([1, 0, 0, 0] if axisymmetric else [0, 0, 0, 0, 0, 0]),
        'prescribedBoundaryFTable': 0,
        'prescribedBcTable': 0,
    }
    if axisymmetric:
        pfw['formulation'] = 'Axisymmetric'
    elif plane:
        pfw['planeStrain'] = 1
        pfw['planeStrainThickness'] = thickness
    else:
        pfw['planeStrain'] = 0
    if not axisymmetric:
        pfw['zmin'] = -0.5 * thickness if plane else -0.5
        pfw['zmax'] = 0.5 * thickness if plane else 0.5
    if not (plane or axisymmetric):
        pfw['nK'] = n
    else:
        pfw['nK'] = 3
    if 'order' in case:
        pfw['updateOrder'] = int(case['order'])
    if case['particle'] == 3:
        pfw['particleGeometry'] = 'fromRefinement'
        pfw['geometryReset'] = 'FOnly'
    if case.get('lbar'):
        pfw['LBar'] = case['lbar']
        pfw['LBarScale'] = 1.0
        pfw['neighborRadius'] = 2.5 * grid_spacing
        pfw['needsNeighborList'] = 1
    x0, x1 = ((0.0 if case_name == 'axisym_near_axis' else 0.25, 0.75)
              if axisymmetric else (-0.25, 0.25))
    y0, y1 = -0.25, 0.25
    particle_dim = 3 if case['dimension'] == '3d' else 2
    corners0 = [x0, y0, -0.25] if particle_dim == 3 else [x0, y0]
    corners1 = [x1, y1, 0.25] if particle_dim == 3 else [x1, y1]
    block = geom.box('free_translation', corners0, corners1,
                     dim=particle_dim, particleType=case['particle'],
                     vel=list(v), mat=0, group=0)
    pfw['objects'] = [block]
    ctr = 0.5 * (x0 + x1)
    points = [(ctr, 0.0, 0.0), (ctr + 0.04, 0.04, 0.0)]
    tracers.set_tracers(pfw, points,
                        variables=['particleID', 'velocityX', 'velocityY', 'velocityZ',
                                   'stressXX', 'stressYY', 'stressZZ', 'mass'],
                        write_interval=STOP / 6, output_prefix='mpmMicroTracer')
    return pfw
