
# -*- coding: utf-8 -*-
"""Small granular assembly under compression between a hot and a cold platen.

GEOS MPM thermal branch: GEOS-feature-crook5-thermal(1).
Units are internally consistent, normalized mechanical/thermal units,
with temperature in K; material values are illustrative, not calibrated SI.
Run via the repository's particleFileWriter.py (see README.md).
"""
import math
import pfw_geometryObjects as geom

# ---- Domain and output controls -------------------------------------------------
DX = 0.027777777777777776
STOP_TIME = 1.6
pfw = {
    "caseName": "thermal_granular_compaction",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 1.1,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 38, "nJ": 42, "nK": 3,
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
    "tracerOutputPrefix": "thermal_granular_compaction_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.5, 0.93, 0], [0.5, 0.7, 0], [0.5, 0.5, 0], [0.5, 0.33, 0], [0.5, 0.12, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["grain", "hotPlaten", "coldPlaten"]
pfw["materialPropertyString"] = """
<ThermalElasticIsotropic name="grain" defaultDensity="1"
    defaultBulkModulus="35" defaultShearModulus="15"
    thermalSpecificHeat="1" thermalConductivity="0.04"
    thermalReferenceTemperature="300" solverThermalExpansion="0"/>
<ThermalElasticIsotropic name="hotPlaten" defaultDensity="1"
    defaultBulkModulus="200" defaultShearModulus="80"
    thermalSpecificHeat="1" thermalConductivity="0.15"
    thermalReferenceTemperature="300" solverThermalExpansion="0"/>
<ThermalElasticIsotropic name="coldPlaten" defaultDensity="1"
    defaultBulkModulus="200" defaultShearModulus="80"
    thermalSpecificHeat="1" thermalConductivity="0.15"
    thermalReferenceTemperature="300" solverThermalExpansion="0"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# 3 columns x 4 rows; separate mechanical contact group per grain.
# Initially slightly separated, then compacted by the y boundary motion.
objects = []
RADIUS = 0.084
GROUP = 0
for row in range(4):
    for col in range(3):
        xc = 0.32 + 0.17 * col
        yc = 0.29 + 0.17 * row
        # Approximate a disk with a 20-sided planar polygon to obtain
        # correct in-plane surface normals for multifield contact.
        vertices = [[xc + RADIUS * math.cos(2.0 * math.pi * j / 20),
                     yc + RADIUS * math.sin(2.0 * math.pi * j / 20)]
                    for j in range(20)]
        grain = geom.polygon("grain_%02d" % GROUP, vertices)
        grain.mat, grain.group, grain.particleType = 0, GROUP, 2
        objects.append(geom.temperatureWrapper("Tgrain_%02d" % GROUP,
                                               grain, 310.0))
        GROUP += 1
# Large platens are close to the outer grain rows.
cold = geom.box("cold bottom platen", [0.15, 0.08], [0.85, 0.205],
                dim=2, mat=2, group=13, particleType=2,
                flaggedSurfaces=[False, False, False, True])
hot = geom.box("hot upper platen", [0.15, 0.885], [0.85, 1.02],
               dim=2, mat=1, group=12, particleType=2,
               flaggedSurfaces=[False, True, False, False])
objects.extend([geom.temperatureWrapper("cold platen initial", cold, 300.0),
                geom.temperatureWrapper("hot platen initial", hot, 380.0)])
pfw["objects"] = objects

# ---- Mechanical loading -------------------------------------------------------
pfw["enableContact"] = 1
pfw["contactNormalType"] = "Difference"
pfw["useSurfacePositionForContact"] = 1
pfw["explicitSurfaceNormalInfluence"] = 1.0
pfw["contactGapCorrection"] = "Implicit"
pfw["prescribedBoundaryFTable"] = 1
pfw["fTableInterpType"] = "Cosine"
pfw["fTable"] = [[0.0, 1.0, 1.0, 1.0],
                  [0.15, 1.0, 1.0, 1.0],
                  [1.6, 1.0, 0.90, 1.0]]
pfw["boundaryConditionTypes"] = [0, 2, 0, 2, 1, 1]

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Resistance", "defaultContactResistance": 0.015,
    "areaQuadrature": 16, "gapTolerance": 0.02,
    "isothermal": [
        {"name": "top_bath", "contactGroups": [12], "temperature": 380.0},
        {"name": "bottom_bath", "contactGroups": [13], "temperature": 300.0},
    ],
    "contactResistance": [
        {"name": "grain_to_hot", "materials": ["grain", "hotPlaten"],
         "resistance": 0.005},
        {"name": "grain_to_cold", "materials": ["grain", "coldPlaten"],
         "resistance": 0.005},
    ],
}
