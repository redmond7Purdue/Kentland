#!/usr/bin/env python3

'''Example use of the model displaying the data geographically, masking, and
showing multiple polynomial fits and contour maps'''

from app.grav_model import *
from app.model_tools import GModel

import cartopy
from matplotlib import pyplot
import matplotlib.colors
import numpy
import pandas
import xarray



Kentland = GModel()

#Display the data geographically

Kentland.displayAnomaly()

#Make and display 14th order, 2nd order, and 14th - 2nd order polynomial fits
Kentland.newSurface(
    world_size = [16000, 16000], cell_size = [200, 200]
    )
#mask with these blend options works okay for cell size of 400 meters
#anom_map = Kentland.newMask(anom_map, blend_level = 4, blend_rad = 2)

Kentland.newPolyfit(14)
Kentland.newPolyfit(2)
Kentland.newMask(
    blend_level = 1, blend_rad = 2,
    limit_layer = 'PolyAnomaly14'
    )

Kentland.displaySurface(
    'PolyAnomaly14',
    is_abs = True, #option sets the color limits to correspond to original data
    surface_title = '14th Order Polynomial Fit of Gravity Data',
    contours = False
    )

Kentland.displaySurface(
    'PolyAnomaly14',
    is_abs = True,
    surface_title = '14th Order Polynomial Fit of Gravity Data Masked',
    contours = False,
    mask = True
    )

Kentland.displaySurface(
    'PolyAnomaly2',
    is_abs = True,
    surface_title = '2nd Order Polynomial Fit of Gravity Data Masked',
    contours = False,
    mask = True
    )

Kentland.surface['14-2 Residual'] = (
    Kentland.surface['PolyAnomaly14'] - Kentland.surface['PolyAnomaly2']
    )

Kentland.displaySurface(
    '14-2 Residual',
    is_abs = False,          #option sets limits to grav_range because residual
    grav_range = [-3.0, 3.0],#is the difference between the two
    surface_title = '14th Minus 2nd Order Residual Surface',
    contours = False,
    mask = True
    )

Kentland.displaySurface(
    '14-2 Residual',
    is_abs = False,
    grav_range = [-3.0, 3.0],
    surface_title = '14th Minus 2nd Order Residual Contours',
    contours = True,
    mask = True
    )

"""Note:
It is possible to create higher order polynomial surfaces. In my testing I found
that 18th order was the limit; beyond that, errors (that I believe are due to
limits of float precision) begin to increase rapidly"""
