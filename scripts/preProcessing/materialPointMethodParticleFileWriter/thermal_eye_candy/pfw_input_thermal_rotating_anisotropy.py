
# -*- coding: utf-8 -*-
"""Rotating heated disk with high material-frame conductivity along its original x axis.

GEOS MPM thermal branch: GEOS-feature-crook5-thermal(1).
Units are internally consistent, normalized mechanical/thermal units,
with temperature in K; material values are illustrative, not calibrated SI.
Run via the repository's particleFileWriter.py (see README.md).
"""
import math
import pfw_geometryObjects as geom

# ---- Domain and output controls -------------------------------------------------
DX = 0.025
STOP_TIME = 2.0
pfw = {
    "caseName": "thermal_rotating_anisotropy",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 1,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 42, "nJ": 42, "nK": 3,
    "ppc": 2,
    "mBatch": True, "mSubmitJobs": True, "autoRestart": False, "mBank": "wbronze",
    "mWallTime": "00:25:00", "runDebug": True,
    "endTime": STOP_TIME,
    "plotInterval": STOP_TIME / 60.0,
    "restartInterval": STOP_TIME * 10.0,
    "outputType": "silo",
    "timeIntegrationOption": "ExplicitDynamic",
    "updateMethod": "FLIP",
    "cflFactor": 0.20,
    "initialDt": 1e-05,
    "solverProfiling": 0,
    "subdivideParticles": 0,
    "cpdiDomainScaling": 0,
    "damageFieldPartitioning": 0,
    "needsNeighborList": 0,
    "enableContact": 0,
    "frictionCoefficient": 0.0,
    "boundaryConditionTypes": [0, 0, 0, 0, 1, 1],
    "particleFileFields": [
        "Velocity", "MaterialType", "ContactGroup", "ParticleColor",
        "SurfaceFlag", "Damage", "Temperature", "RVector",
        "SurfaceNormal", "SurfacePosition",
    ],
    "plottableFields": "{ particleTemperature, particleInternalEnergy, particleMass, particleVelocity, particleStress }",
    "tracerHistory": 1,
    "tracerCycleInterval": 5,
    "tracerOutputPrefix": "thermal_rotating_anisotropy_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.5, 0.5, 0], [0.6, 0.5, 0], [0.5, 0.6, 0]],
}

# ---- Material definitions ------------------------------------------------------
# Requires the anisotropic-conductivity patch to be applied to GEOS.
# The scalar conductivity is retained as a required legacy input.
pfw["materials"] = ["fiberSolid"]
pfw["materialPropertyString"] = """
<ThermalElasticIsotropic name="fiberSolid" defaultDensity="1"
    defaultBulkModulus="80" defaultShearModulus="30"
    thermalSpecificHeat="1" thermalConductivity="0.10"
    thermalConductivityTensor="{ 0.10, 0.005, 0.005, 0, 0, 0 }"
    thermalReferenceTemperature="300" solverThermalExpansion="0"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# As the disk rotates, GEOS rotates the material-frame tensor with its
# particle polar-decomposition rotation. The Gaussian hot spot diffuses.
OMEGA = 0.8  # angular speed in normalized inverse-time units
def spin_velocity(obj, pt):
    return [-OMEGA * (pt[1] - 0.5), OMEGA * (pt[0] - 0.5), 0.0]
verts = [[0.5 + 0.31 * math.cos(2.0 * math.pi * i / 40),
          0.5 + 0.31 * math.sin(2.0 * math.pi * i / 40)]
         for i in range(40)]
disk = geom.polygon("anisotropic spinning disk", verts)
disk.mat, disk.group, disk.particleType = 0, 0, 2
disk.vel = spin_velocity
disk = geom.temperatureWrapper(
    "Gaussian hot spot", disk,
    lambda obj, pt: 300.0 + 120.0 * math.exp(
        -((pt[0]-0.5)**2 + (pt[1]-0.5)**2) / (2.0 * 0.055**2)))
pfw["objects"] = [disk]

# ---- Mechanical loading -------------------------------------------------------
# Free dynamics; no prescribed deformation.

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Insulated", "safetyFactor": 0.35,
}
