
# -*- coding: utf-8 -*-
"""Bonded two-layer beam with different expansion coefficients and finite interlayer resistance.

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
    "caseName": "thermal_bimetal_beam",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 0.4,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 42, "nJ": 18, "nK": 3,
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
    "tracerOutputPrefix": "thermal_bimetal_beam_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.5, 0.175, 0], [0.5, 0.225, 0], [0.88, 0.225, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["lowerLayer", "upperLayer"]
pfw["materialPropertyString"] = """
<ThermalElasticIsotropic name="lowerLayer" defaultDensity="1"
    defaultBulkModulus="80" defaultShearModulus="30"
    thermalSpecificHeat="1" thermalConductivity="0.05"
    thermalReferenceTemperature="300"
    defaultDrainedLinearTEC="0.0002" solverThermalExpansion="1"/>
<ThermalElasticIsotropic name="upperLayer" defaultDensity="1"
    defaultBulkModulus="80" defaultShearModulus="30"
    thermalSpecificHeat="1" thermalConductivity="0.03"
    thermalReferenceTemperature="300"
    defaultDrainedLinearTEC="0.0012" solverThermalExpansion="1"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# Same mechanical contact group -> shared velocity, mechanically bonded.
# A material-pair law still permits interlayer THERMAL resistance.
bottom = geom.box("lower layer", [0.05, 0.15], [0.95, 0.20],
                  dim=2, mat=0, group=0, particleType=2,
                  flaggedSurfaces=[False, False, False, True])
top = geom.box("upper layer", [0.05, 0.20], [0.95, 0.25],
               dim=2, mat=1, group=0, particleType=2,
               flaggedSurfaces=[False, True, False, False])
pfw["objects"] = [geom.temperatureWrapper("initial lower", bottom, 300.0),
                  geom.temperatureWrapper("initial upper", top, 300.0)]

# ---- Mechanical loading -------------------------------------------------------
# Free dynamics; no prescribed deformation.

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "defaultContactMode": "Resistance",
    "defaultContactResistance": 0.0,
    "contactResistance": [{"name": "finite_interlayer_resistance",
                           "materials": ["lowerLayer", "upperLayer"],
                           "resistance": 0.02}],
    "heatSources": [{"name": "top_heater", "targetRegions": ["ParticleRegion2"],
                     "specificPower": 30.0}],
}
