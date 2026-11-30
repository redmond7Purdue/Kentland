#!/usr/bin/env python3

'''Example use of the model to simulate the effect of varying a single
parameter'''

from app.grav_model import *
from app.model_tools import GModel

import cartopy
from matplotlib import pyplot
import matplotlib.colors
import numpy
import pandas
import xarray



Kentland = GModel()


#Create the gravity surface
Kentland.newSurface(
    world_size = [16000, 16000], cell_size = [800, 800]
    )
#Make a mask and 14th - 2nd order residual
Kentland.newPolyfit(14)
Kentland.newPolyfit(2)
Kentland.newMask(blend_level = 4, blend_rad = 2, limit_layer = 'PolyAnomaly14')
Kentland.surface['14-2 Residual'] = (
    Kentland.surface['PolyAnomaly14'] - Kentland.surface['PolyAnomaly2']
    )

#Simulate

test_densities = [100.0, 200.0, 300.0, 400.0, 500.0]
test_err = [0, 0, 0, 0, 0]

for i in range(5):
    test_dense = test_densities[i]
    #Try 5 different values for central peak density anomaly
    density_world = sandbox(
        (16000, 16000, 6000),
        (500, 500, 500),
        ('Rel_Easting', 'Rel_Northing', 'Depth'),
        'Density'
    )
    density_world['Density'] += -200 * denseRing(
        density_world, 'Rel_Easting', 'Rel_Northing', 'Depth',
        radius = 4300, thick = 1000, min_depth = 0, max_depth = 500,
        by_start = False)
    density_world['Density'] += test_dense * denseRing(
        density_world, 'Rel_Easting', 'Rel_Northing', 'Depth',
        radius = 0, thick = 500, min_depth = 0, max_depth = 500,
        by_start = True)
    #Kentland.displaySandbox(density_world)

    print(f'Simulating +{test_dense} kg/m^3 central peak')

    #Calculate gravity
    Kentland.newGravity(density_world, layer_name = f'Model_{i}')
    """print(Kentland.surface[f'Model_{i}'])
    Kentland.displaySurface(
        f'Model_{i}',
        is_abs = False,
        grav_range = [-3.0, 3.0],
        surface_title = 'Simulated',
        mask = True
        )"""

#Calculate error
i = 0
for test_dense in test_densities:
    test_err[i] = Kentland.newError(
        [f'Model_{i}', '14-2 Residual'],
        new_layer_name = f'SSE_{i}',
        mask_sum = True
        )
    print(test_err[i])

    Kentland.displayError(
        f'SSE_{i}', mask = True,
        surface_title = 'Error for {test_dense} $kg/m^3$ Central Peak'
        )
    i += 1

#Plot error
fig, ax = pyplot.subplots(1, 1)
ax.scatter(test_densities, test_err)
ax.set_title('Error for Variations in Central Peak Density')
ax.set_ylabel('SSE')
ax.set_xlabel('Density of Central Peak ($kg/m^3$)')
pyplot.show()
