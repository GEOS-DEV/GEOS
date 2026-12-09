"""
Curve check of thermalInjectionCycle_sourceFlux_smoke.

The SourceFlux of this test replaces the two wells of thermalInjectionCycle_wells_smoke (depletion, shut-in, then
injection at 300 K in the same cell, over two years). The temperature and the pressure in the cell of the SourceFlux and in its
neighbour must match the results of the wells, given here at the times of the history of both tests (every tenth of a
year), as computed by thermalInjectionCycle_wells_smoke.
"""

import numpy as np

# results of thermalInjectionCycle_wells_smoke, one value per line of the history
WELL_RESULTS = {
    'temperature injectorCell': [
        353.0005487, 353.0327476, 353.0493883, 353.0719213, 353.0826871,
        353.0930556, 353.0930965, 353.0931326, 353.093164, 353.0931915,
        347.3686295, 342.8088973, 339.1477328, 336.1859326, 333.7707968,
        331.7849495, 330.1379008, 328.759666, 327.5959336, 326.6043988,
    ],
    'temperature neighbourCell': [
        353.0000407, 353.0320043, 353.048722, 353.0713425, 353.0821457,
        353.0934303, 353.0934276, 353.0934259, 353.0934246, 353.0934237,
        352.8599606, 352.5333877, 352.1455627, 351.7199939, 351.2734123,
        350.8176002, 350.3607391, 349.9084024, 349.4642839, 349.0307315,
    ],
    'pressure injectorCell': [
        8987564.403, 8253504.422, 7874181.753, 7360599.629, 7115171.996,
        6879625.473, 6879637.181, 6879637.196, 6879637.202, 6879637.207,
        9119276.843, 11229444.73, 13335705.03, 15438128.88, 17536729.22,
        19631519.14, 21722511.94, 23809721.08, 25893160.14, 27972842.83,
    ],
    'pressure neighbourCell': [
        8999078.762, 8274458.603, 7895140.013, 7381563.413, 7136138.421,
        6879632.293, 6879637.184, 6879637.195, 6879637.201, 6879637.207,
        9014995.068, 11125322.28, 13231760.63, 15334350.38, 17433106.91,
        19528045.23, 21619180.13, 23706526.23, 25790098.02, 27869909.92,
    ],
}


def wellResults(key, data):
    """Results of the wells for the curve key, in the shape of the history of the SourceFlux."""
    return np.reshape(WELL_RESULTS[key], np.shape(data[key]))


def wellTemperatureInjectorCell(**data):
    return wellResults('temperature injectorCell', data)


def wellTemperatureNeighbourCell(**data):
    return wellResults('temperature neighbourCell', data)


def wellPressureInjectorCell(**data):
    return wellResults('pressure injectorCell', data)


def wellPressureNeighbourCell(**data):
    return wellResults('pressure neighbourCell', data)
