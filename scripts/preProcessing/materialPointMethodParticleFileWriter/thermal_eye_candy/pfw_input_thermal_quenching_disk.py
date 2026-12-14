
# -*- coding: utf-8 -*-
"""Rapid quench of a hot disk: gradients generate stress and retained plastic deformation.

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
    "caseName": "thermal_quenching_disk",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 1,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 42, "nJ": 42, "nK": 3,
    "ppc": 2,
    "mBatch": True, "mSubmitJobs": True, "autoRestart": False,"mBank": "wbronze",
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
    "tracerOutputPrefix": "thermal_quenching_disk_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.5, 0.5, 0], [0.62, 0.5, 0], [0.78, 0.5, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["quenchedMetal"]
pfw["materialPropertyString"] = """
<ThermalPerfectlyPlastic name="quenchedMetal" defaultDensity="1"
    defaultBulkModulus="90" defaultShearModulus="35"
    defaultYieldStress="0.6"
    thermalSpecificHeat="1" thermalConductivity="0.06"
    thermalReferenceTemperature="300"
    defaultDrainedLinearTEC="0.0015" solverThermalExpansion="1"
    plasticHeatFraction="0.9"/>
"""

# ---- Geometry and initial particle state --------------------------------------
CENTER = (0.5, 0.5)
RADIUS = 0.35
# Use a planar polygon: the existing 3D cylinder object selects its z caps
# as nearest surfaces in plane strain, producing unsuitable 2D normals.
verts = [[CENTER[0] + RADIUS * math.cos(2.0 * math.pi * i / 40),
          CENTER[1] + RADIUS * math.sin(2.0 * math.pi * i / 40)]
         for i in range(40)]
disk = geom.polygon("hot disk", verts)
disk.mat, disk.group, disk.particleType = 0, 0, 2
disk = geom.temperatureWrapper("initial 500K", disk, 500.0)
# Color 1 marks a thin surface layer held at the quench temperature.
# Remaining particles have color 0 and evolve freely.
disk.particleColor = lambda pt: (1 if math.hypot(pt[0] - 0.5, pt[1] - 0.5)
                                   >= RADIUS - 0.028 else 0)
pfw["objects"] = [disk]

# ---- Mechanical loading -------------------------------------------------------
# Free dynamics; no prescribed deformation.

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Insulated",
    "isothermal": [{"name": "instant_surface_quench",
                     "particleColors": [1], "temperature": 300.0}],
}
