
# -*- coding: utf-8 -*-
"""Predefined DFG interface alternately closes and opens under prescribed x loading.

GEOS MPM thermal branch: GEOS-feature-crook5-thermal(1).
Units are internally consistent, normalized mechanical/thermal units,
with temperature in K; material values are illustrative, not calibrated SI.
Run via the repository's particleFileWriter.py (see README.md).
"""
import math
import pfw_geometryObjects as geom

# ---- Domain and output controls -------------------------------------------------
DX = 0.03125
STOP_TIME = 1.6
pfw = {
    "caseName": "thermal_opening_crack",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 0.25,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 34, "nJ": 10, "nK": 3,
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
    "tracerOutputPrefix": "thermal_opening_crack_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.3, 0.125, 0], [0.48, 0.125, 0], [0.52, 0.125, 0], [0.75, 0.125, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["crackedSolid"]
pfw["materialPropertyString"] = """
<ThermalElasticIsotropic name="crackedSolid" defaultDensity="1"
    defaultBulkModulus="80" defaultShearModulus="30"
    thermalSpecificHeat="1" thermalConductivity="0.04"
    thermalReferenceTemperature="300"
    solverThermalExpansion="0"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# Insert a closed, fully damaged x=0.5 interface in one material/group.
# DFG is responsible for separating mechanical fields at this interface.
base = geom.box("precracked body", [0.0, 0.0], [1.0, 0.25],
                dim=2, mat=0, group=0, particleType=2,
                flaggedSurfaces=[False, False, False, False])
body = geom.interfaceWrapper("damage-plane", base,
                             point=[0.5, 0.0], normal=[1.0, 0.0],
                             dim=2, surfaceFlag=geom.SurfaceFlag.Surface)
body = geom.damageWrapper("initial damage", body, 1.0)
body = geom.temperatureWrapper("thermal jump", body,
                                lambda obj, pt: 380.0 if pt[0] < 0.5 else 300.0)
body.particleColor = lambda pt: 1 if pt[0] < 0.5 else 2
pfw["objects"] = [body]

# ---- Mechanical loading -------------------------------------------------------
pfw["enableContact"] = 1
pfw["damageFieldPartitioning"] = 1
pfw["needsNeighborList"] = 1
pfw["neighborRadius"] = 2.0 * DX
pfw["maxSingleFieldStateFractionForSeparability"] = -1.0
pfw["thinFeatureDFGThreshold"] = 10.0
pfw["surfaceQualityThreshold"] = 0.0
pfw["explicitSurfaceNormalInfluence"] = 1.0
pfw["useSurfacePositionForContact"] = 1
pfw["contactNormalType"] = "Difference"
pfw["prescribedBoundaryFTable"] = 1
pfw["fTableInterpType"] = "Cosine"
pfw["fTable"] = [[0.0, 1.0, 1.0, 1.0],
                  [0.4, 0.975, 1.0, 1.0],
                  [1.0, 1.025, 1.0, 1.0],
                  [1.6, 0.985, 1.0, 1.0]]
pfw["boundaryConditionTypes"] = [2, 0, 2, 0, 1, 1]

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Insulated",
    "gapTolerance": 0.01, "areaQuadrature": 32,
    "contactResistance": [
        {"name": "crack_thermal_resistance",
         "contactGroups": [0, 0],
         "materials": ["crackedSolid", "crackedSolid"],
         "mode": "Resistance", "resistance": 0.025},
    ],
    "heatSources": [{"name": "heat_left_side", "particleColors": [1],
                     "specificPower": 3.0}],
    "isothermal": [{"name": "right_reservoir", "particleColors": [2],
                    "temperature": 300.0}],
}
