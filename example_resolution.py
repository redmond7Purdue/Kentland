#!/usr/bin/env python3

'''Example use of the different resolution levels'''

from app.grav_model import *
from app.model_tools import GModel

import cartopy
from matplotlib import pyplot
import matplotlib.colors
import numpy
import pandas
import xarray


#Create two instances of the model for different resolutions
KentlandLowRes = GModel()
KentlandHighRes = GModel()

#Create the density distribution
density_world = sandbox(
    (16000, 16000, 6000),
    (300, 300, 300),
    ('Rel_Easting', 'Rel_Northing', 'Depth'),
    'Density'
)
density_world['Density'] += 400 * denseRing(
    density_world, 'Rel_Easting', 'Rel_Northing', 'Depth',
    radius = 2000, thick = 1000, min_depth = 0, max_depth = 2000,
    by_start = True
    )
#Show density distribution
KentlandLowRes.displaySandbox(density_world)

#Create the gravity surfaces
KentlandLowRes.newSurface(
    world_size = [16000, 16000], cell_size = [1000, 1000]
    )
KentlandHighRes.newSurface(
    world_size = [8000, 8000], cell_size = [200, 200]
    )


#Calculate gravity
print('Simulating Low-res Gravity')
KentlandLowRes.newGravity(density_world)
print('Simulating High-res Gravity')
KentlandHighRes.newGravity(density_world)

KentlandLowRes.displaySurface(
    'ModeledAnomaly',
    surface_title = 'Gravity Surface (Low-Res)',
    is_abs = False
    )
KentlandHighRes.displaySurface(
    'ModeledAnomaly',
    surface_title = 'Gravity Surface (High-Res)',
    is_abs = False
    )
