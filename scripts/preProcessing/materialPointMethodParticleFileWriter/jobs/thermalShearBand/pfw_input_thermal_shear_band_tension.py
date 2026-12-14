# -*- coding: utf-8 -*-
"""GEOS MPM: tensile shear-band localization with thermal-sensitive plasticity.

SI units throughout: m, kg, s, Pa, J, K.

The material has plastic-strain softening AND temperature-dependent yield
strength. An inclined Gaussian initial-temperature perturbation seeds a shear
band in a single continuous specimen. The supplied GEOS branch does NOT yet
implement correct plastic-work-to-heat coupling: it uses total stress power
and normally initializes particleHeatCapacity to DBL_MAX. See end notes.
"""

import math
import os
import pfw_geometryObjects as geom
import pfw_tracerPoints as tracers

# ------- User-adjustable parameters ----------------------------------------
WIDTH = 4.0e-3                 # m, horizontal dimension
HEIGHT = 8.0e-3                # m, axial (Y) dimension
FINAL_STRAIN = 0.08            # 8% engineering strain in Y
END_TIME = 1.0e-3              # s, ~80/s average engineering strain rate
T_INITIAL = 300.0              # K
T_SEED_RISE = 4.0              # K, initial imperfection only
SEED_ANGLE = 45.0              # degrees, shear-band line relative to +X

NX, NY = 48, 96               # physical MPM cells (square)
PPC = 2                       # particles per cell along each axis
CELL_SIZE = WIDTH / NX
assert math.isclose(CELL_SIZE, HEIGHT / NY)
SEED_SIGMA = 1.5 * CELL_SIZE  # Gaussian standard deviation normal to band

RHO = 1100.0                   # kg/m3
YOUNG = 100.0e6               # Pa
POISSON = 0.30
BULK = YOUNG / (3.0 * (1.0 - 2.0 * POISSON))
SHEAR = YOUNG / (2.0 * (1.0 + POISSON))

# The material's flow strength is sigma0(T) + S*exp[-(ep/r1)^r2].
# This means a decaying positive S contribution provides plastic softening.
SIGMA0 = 1.0e6                # Pa, thermally scaled base yield stress
SOFTENING_S = 0.9e6           # Pa, initially ADDED to sigma0
SOFTENING_R1 = 0.025          # accumulated plastic strain scale
SOFTENING_R2 = 2.0            # shape exponent

# Thermal multiplier: 1 + A/[1 + exp(B*(T-T0))].
# With positive A,B this DECREASES as temperature increases.
YIELD_A = 1.8
YIELD_B = 0.30                # 1/K
YIELD_T0 = 305.0             # K (thermal transition center)

# Target only; this branch does not expose functional inputs for these yet:
TARGET_CP = 50.0              # J/(kg K), low for a demonstrative test
TARGET_BETA = 0.90            # Taylor-Quinney fraction of plastic work to heat

# ------- Job, domain and explicit integrator -------------------------------
pfw = {}
pfw['caseName'] = os.environ.get('MPM_CASE_NAME', 'plasticThermalShearBandTension')
pfw['runDebug'] = True
pfw['mBatch'] = True
pfw['mBank'] = 'wbronze'
pfw['mSubmitJobs'] = True
pfw['autoRestart'] = False
pfw['mWallTime'] = '01:00:00'
pfw['planeStrain'] = 1
pfw['periodic'] = [False, False, False]
pfw['xpar'] = pfw['ypar'] = pfw['zpar'] = 1
pfw['nI'], pfw['nJ'], pfw['nK'] = NX + 2, NY + 2, 3
pfw['ppc'] = PPC
pfw['xmin'], pfw['xmax'] = -WIDTH/2, WIDTH/2
pfw['ymin'], pfw['ymax'] = -HEIGHT/2, HEIGHT/2
pfw['zmin'], pfw['zmax'] = -CELL_SIZE/2, CELL_SIZE/2
pfw['endTime'] = END_TIME
pfw['plotInterval'] = END_TIME / 40.0
pfw['restartInterval'] = 2.0 * END_TIME
pfw['timeIntegrationOption'] = 'ExplicitDynamic'
pfw['cflFactor'] = 0.15
pfw['initialDt'] = 1.0e-9
pfw['updateMethod'] = 'FMPM'
pfw['updateOrder'] = 4
pfw['damageFieldPartitioning'] = 0
pfw['frictionCoefficient'] = 0.0

# An EXISTING branch option, but not a correct dissipation-only heat update.
pfw['computeInternalEnergyAndTemperature'] = 1

# ------- Y-tension; lateral X surfaces free --------------------------------
# Boundary face order: xmin, xmax, ymin, ymax, zmin, zmax.
# 0 = free; 2 = prescribed deformation gradient.
pfw['boundaryConditionTypes'] = [0, 0, 2, 2, 0, 0]
pfw['prescribedBcTable'] = 0
pfw['prescribedBoundaryFTable'] = 1
pfw['fTableInterpType'] = 'Cosine'
pfw['fTable'] = [
    [0.0,      1.0, 1.0,                1.0],
    [END_TIME, 1.0, 1.0 + FINAL_STRAIN, 1.0],
]

# ------- Constitutive model ------------------------------------------------
# This model uses plastic-strain softening, temperature-dependent base yield,
# zero stretch hardening, and no explicit rupture/damage until huge stretch.
pfw['materials'] = ['softeningPlastic']
pfw['materialPropertyString'] = f'''
<StrainHardeningPolymer
    name="softeningPlastic"
    defaultDensity="{RHO}"
    defaultBulkModulus="{BULK}"
    defaultShearModulus="{SHEAR}"
    defaultYieldStrength="{SIGMA0}"
    shearSofteningMagnitude="{SOFTENING_S}"
    shearSofteningShapeParameter1="{SOFTENING_R1}"
    shearSofteningShapeParameter2="{SOFTENING_R2}"
    strainHardeningSlope="0.0"
    yieldStrengthA="{YIELD_A}"
    yieldStrengthB="{YIELD_B}"
    yieldStrengthT0="{YIELD_T0}"
    maximumStretch="100.0"
/>
'''

# ------- Geometry and localization seed ------------------------------------
# One continuous body; the seed is NOT a second material or a contact surface.
# The line lies at 45 degrees; distance is measured normal to the line.
a = math.radians(SEED_ANGLE)
nx, ny = -math.sin(a), math.cos(a)


def initial_temperature(body, position):
    x, y = float(position[0]), float(position[1])
    distance = nx*x + ny*y
    return T_INITIAL + T_SEED_RISE * math.exp(-0.5*(distance/SEED_SIGMA)**2)


specimen = geom.box(
    'tensile_specimen',
    [pfw['xmin'], pfw['ymin'], pfw['zmin']],
    [pfw['xmax'], pfw['ymax'], pfw['zmax']],
    vel=[0.0, 0.0, 0.0], mat=0, group=0, dim=2,
)
specimen.temperature = initial_temperature
pfw['objects'] = [specimen]

# The temperature must appear in the generated particle file.
pfw['particleFileFields'] = [
    'Velocity', 'MaterialType', 'ContactGroup', 'Temperature',
    'PlasticStrainMagnitude',
]

# ------- Diagnostic histories and fields -----------------------------------
pfw['outputType'] = 'silo'
pfw['writeStatistics'] = 'all'
pfw['reactionHistory'] = 1
pfw['reactionWriteInterval'] = END_TIME / 200.0
pfw['boxAverageHistory'] = 1
pfw['boxAverageWriteInterval'] = END_TIME / 200.0
pfw['plotGridFields'] = 1
pfw['gridFieldNames'] = ['gridMass', 'gridVelocity']
pfw['plottableFields'] = [
    'particleStress', 'particlePlasticStrain', 'particleTemperature',
    'particleInternalEnergy', 'particleDamage', 'particleVelocity',
]

# Material-following tracers in and around the prospective inclined band.
points = [[0.0, y, 0.0] for y in (-.002, -.001, 0.0, .001, .002)]
points += [[x, 0.0, 0.0] for x in (-.0015, -.00075, .00075, .0015)]
tracers.set_tracers(
    pfw, points,
    ['particleID', 'temperature', 'internalEnergy',
     'plasticStrainMagnitude', 'stressYY', 'stressXY',
     'plasticStrainYY', 'plasticStrainXY'],
    write_interval=END_TIME / 200.0,
    output_prefix='thermalShearBand',
)

pfw_expected = {
    'imposed_axial_strain': FINAL_STRAIN,
    'seed_angle_degrees': SEED_ANGLE,
    'target_heat_capacity_J_per_kgK': TARGET_CP,
    'target_taylor_quinney': TARGET_BETA,
    'requires_plastic_work_heating_code_changes': True,
}

# ------- Required changes for TRUE thermoplastic localization ---------------
# At each particle and accepted stress update compute the PLASTIC work ONLY:
#
#   delta_Wp = sigma_mid : delta_epsilon_plastic   [J/m^3]
#   delta_u  = TARGET_BETA * delta_Wp / rho         [J/kg]
#   delta_T  = delta_u / TARGET_CP                  [K]
#
# Set finite heat capacity from the material, not DBL_MAX. Update temperature,
# then use it to update the temperature-dependent yield surface in the SAME
# timestep (ideally with a constitutive predictor/corrector iteration).
# Do not convert recoverable elastic energy into irreversible temperature.
#
# Verification: compare the same case with beta=0 and beta=0.9 and ensure
# that temperature rise follows plastic dissipation and produces additional
# thermal weakening. Repeat under mesh refinement: LOCAL strain-softening
# plasticity yields mesh-dependent band widths without regularization.
