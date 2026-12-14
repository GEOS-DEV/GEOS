
# -*- coding: utf-8 -*-
"""Notched compression specimen: adiabatic plastic heating and temperature-induced yield softening.

GEOS MPM thermal branch: GEOS-feature-crook5-thermal(1).
Units are internally consistent, normalized mechanical/thermal units,
with temperature in K; material values are illustrative, not calibrated SI.
Run via the repository's particleFileWriter.py (see README.md).
"""
import math
import pfw_geometryObjects as geom

# ---- Domain and output controls -------------------------------------------------
DX = 0.025
STOP_TIME = 1.2
pfw = {
    "caseName": "thermal_plastic_softening",
    "xmin": 0, "xmax": 1,
    "ymin": 0, "ymax": 0.5,
    "zmin": -0.5 * DX, "zmax": 0.5 * DX,
    "planeStrain": 1, "periodic": [False, False, False],
    "xpar": 1, "ypar": 1, "zpar": 1,
    "nI": 42, "nJ": 22, "nK": 3,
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
    "tracerOutputPrefix": "thermal_plastic_softening_tracers",
    "tracerVariables": ["particleID", "mass", "temperature", "stressXX", "stressYY"],
    "tracerCoordinates": [[0.5, 0.12, 0], [0.5, 0.35, 0], [0.3, 0.25, 0]],
}

# ---- Material definitions ------------------------------------------------------
pfw["materials"] = ["thermoplastic"]
pfw["materialPropertyString"] = """
<ThermalPerfectlyPlastic name="thermoplastic"
    defaultDensity="1" defaultBulkModulus="60" defaultShearModulus="25"
    defaultYieldStress="0.4"
    thermalSpecificHeat="0.003" thermalConductivity="0.00002"
    thermalReferenceTemperature="300"
    plasticHeatFraction="0.9" thermalYieldSoftening="0.012"
    solverThermalExpansion="0"/>
"""

# ---- Geometry and initial particle state --------------------------------------
# Notch concentrates deformation, so heat production is spatially localized.
specimen = geom.notchedBar("notched block", [0.15, 0.0], [0.85, 0.5],
                           h=0.07, dim=2, mat=0, group=0,
                           flaggedSurfaces=[False] * 4)
pfw["objects"] = [geom.temperatureWrapper("initial temperature", specimen, 300.0)]

# ---- Mechanical loading -------------------------------------------------------
# Apply compression through the current prescribed-boundary deformation table.
pfw["prescribedBoundaryFTable"] = 1
pfw["fTableInterpType"] = "Cosine"
pfw["fTable"] = [[0.0, 1.0, 1.0, 1.0],
                  [0.15, 1.0, 1.0, 1.0],
                  [1.20, 1.0, 0.84, 1.0]]
pfw["boundaryConditionTypes"] = [0, 2, 0, 2, 1, 1]

# ---- Thermal transport, contact rules and particle conditions -----------------
pfw["thermal"] = {
    "enabled": 1, "diagnostics": 1,
    "mechanicalCoupling": "Coupled",   # alternate: Lagged
    "maxCouplingIterations": 100,
    "defaultContactMode": "Insulated", "safetyFactor": 0.4,
}
