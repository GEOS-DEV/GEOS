
# -*- coding: utf-8 -*-
"""Thermal actuator expands into a initially open gap; heat contact starts on closure.

GEOS MPM thermal branch: GEOS-feature-crook5-thermal(1).
Units are internally consistent, normalized mechanical/thermal units,
with temperature in K; material values are illustrative, not calibrated SI.
Run via the repository's particleFileWriter.py (see README.md).
"""
import math
import pfw_geometryObjects as geom

# ---- Domain and output controls -------------------------------------------------
DX = 0.03125
STOP_TIME = 3.0
pfw = {
    "caseName": "thermal_contact_switch",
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
    "tracerOutputPrefix": "thermal_contact_switch_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.3, 0.125, 0], [0.44, 0.125, 0], [0.5, 0.125, 0], [0.85, 0.125, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["actuator", "sink"]
pfw["materialPropertyString"] = """
<ThermalElasticIsotropic name="actuator" defaultDensity="1"
    defaultBulkModulus="80" defaultShearModulus="30"
    thermalSpecificHeat="1" thermalConductivity="0.01"
    thermalReferenceTemperature="300"
    defaultDrainedLinearTEC="0.004" solverThermalExpansion="1"/>
<ThermalElasticIsotropic name="sink" defaultDensity="1"
    defaultBulkModulus="150" defaultShearModulus="60"
    thermalSpecificHeat="1" thermalConductivity="0.08"
    thermalReferenceTemperature="300" solverThermalExpansion="0"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# Gap = 0.02 initially. A 30 K rise gives ~0.055 free expansion of
# the 0.46-long left actuator, enough to bridge the gap.
GAP = 0.02
hot = geom.box("expanding actuator", [0.0, 0.0], [0.46, 0.25],
               dim=2, mat=0, group=0, particleType=2,
               flaggedSurfaces=[False, False, True, False])
cold = geom.box("cold receiver", [0.46 + GAP, 0.0], [0.96, 0.25],
                dim=2, mat=1, group=1, particleType=2,
                flaggedSurfaces=[True, False, False, False])
pfw["objects"] = [geom.temperatureWrapper("hot initial", hot, 300.0),
                  geom.temperatureWrapper("cold initial", cold, 300.0)]

# ---- Mechanical loading -------------------------------------------------------
pfw["enableContact"] = 1
pfw["contactNormalType"] = "Difference"
pfw["useSurfacePositionForContact"] = 1
pfw["explicitSurfaceNormalInfluence"] = 1.0
# Anchor x-minus face; top/bottom can slide.
pfw["boundaryConditionTypes"] = [1, 0, 0, 0, 1, 1]

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Resistance",
    "defaultContactResistance": 0.03,
    "areaQuadrature": 24,
    "gapTolerance": 0.01,   # fraction of grid spacing; not a gas-gap law
    "heatSources": [{"name": "drive_actuator", "contactGroups": [0],
                     "specificPower": 15.0, "startTime": 0.0, "endTime": 3.0}],
    "isothermal": [{"name": "cold_sink", "contactGroups": [1],
                    "temperature": 300.0}],
}
