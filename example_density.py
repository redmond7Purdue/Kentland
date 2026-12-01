#!/usr/bin/env python3

'''Example use of the model running a simulation and measuring error'''

from app.grav_model import *
from app.model_tools import GModel

import cartopy
from matplotlib import pyplot
import matplotlib.colors
import numpy
import pandas
import xarray



Kentland = GModel()

#Create the density distribution
density_world = sandbox(
    (16000, 16000, 6000),
    (400, 400, 400),
    ('Rel_Easting', 'Rel_Northing', 'Depth'),
    'Density'
)
#Create the gravity surface
Kentland.newSurface(
    world_size = [16000, 16000], cell_size = [400, 400]
    )
#Make a mask and 14th - 2nd order residual
Kentland.newPolyfit(14)
Kentland.newPolyfit(2)
Kentland.newMask(blend_level = 4, blend_rad = 2, limit_layer = 'PolyAnomaly14')
Kentland.surface['14-2 Residual'] = (
    Kentland.surface['PolyAnomaly14'] - Kentland.surface['PolyAnomaly2']
    )


#Add features to density distribution and simulate
density_world['Density'] += -200 * denseRing(
    density_world, 'Rel_Easting', 'Rel_Northing', 'Depth',
    radius = 4300, thick = 1000, min_depth = 0, max_depth = 500,
    by_start = False)
density_world['Density'] += 400 * denseRing(
    density_world, 'Rel_Easting', 'Rel_Northing', 'Depth',
    radius = 0, thick = 500, min_depth = 0, max_depth = 500,
    by_start = True)

#Show density distribution
Kentland.displaySandbox(density_world)

#Calculate gravity
#this part can be very slow
print('Simulating...')
Kentland.newGravity(density_world)

Kentland.displaySurface(
    'ModeledAnomaly',
    is_abs = False,
    grav_range = [-3.0, 3.0]
    )

#Calculate error
#Subtract 74 (roughly median)
#from 14th order surface for better error comparison
Kentland.surface['PolyAnomaly14'] -= 74
Kentland.newError(
    ['ModeledAnomaly', 'PolyAnomaly14'],
    new_layer_name = 'Error Between Simulated and 14th Order Surface',
    mask_sum = True
    )
sse = Kentland.newError(
    ['ModeledAnomaly', '14-2 Residual'],
    new_layer_name = 'Error Between Simulated and 14th - 2nd Residual Surface',
    mask_sum = True
    )
print(f'14-2 Residual SSE = {sse}')

Kentland.displayError('Error Between Simulated and 14th Order Surface',
                      mask = True)
Kentland.displayError('Error Between Simulated and 14th - 2nd Residual Surface',
                      mask = True)
