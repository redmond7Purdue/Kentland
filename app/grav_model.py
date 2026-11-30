#!/usr/bin/env python3

import numpy
import xarray

def cellGravity(world_array, world_x_name, world_y_name, world_z_name, world_density_name,
                map_array, map_x_name, map_y_name, map_z):
    '''Return summed gravity components for every density element at each
    map element. Map is 2D at given depth (map_z).'''
    
    #Get coordinate meshes for density
    world_x = world_array[world_x_name]
    world_y = world_array[world_y_name]
    world_z = world_array[world_z_name]
    
    #Calculate half-size of cell in each direction
    world_hx = 0.5 * (world_x.values[1] - world_x.values[0])
    world_hy = 0.5 * (world_y.values[1] - world_y.values[0])
    world_hz = 0.5 * (world_z.values[1] - world_z.values[0])

    #Corner points
    '''offset z coordinates so that original coorrdinate represents top layer?'''
    world_corner_x1 = world_x - world_hx
    world_corner_y1 = world_y - world_hy
    world_corner_z1 = world_z# - world_hz
    world_corner_x2 = world_x + world_hx
    world_corner_y2 = world_y + world_hy
    world_corner_z2 = world_z + 2 * world_hz
    
    #Get coordinate meshes for survey points
    map_x = map_array[map_x_name]
    map_y = map_array[map_y_name]
    
    #Get full map size for iteration
    map_xlen = len(map_x)
    map_ylen = len(map_y) #might cause issues if they are different sizes
    
    #Create new mesh for the map array to store results
    survey = map_array * 0
    
    #Calculation at each map coordinate
    #How to parallelize this?
    for map_i in range(map_xlen):
        coord_x = map_x[map_i]
        for map_j in range(map_ylen):
            coord_y = map_y[map_j]
            
            measure = xarray.apply_ufunc(
                gravityOneCell,
                world_array[world_density_name],
                coord_x,
                coord_y,
                map_z,
                world_corner_x1,
                world_corner_y1,
                world_corner_z1,
                world_corner_x2,
                world_corner_y2,
                world_corner_z2,
                vectorize = True
                )
            survey[map_i, map_j] = measure.sum()
            
    
    return survey


def gravityOneCell(
    density: float,
    sample_x: float, sample_y: float, sample_z: float,
    corner_x1: float, corner_y1: float, corner_z1: float,
    corner_x2: float, corner_y2: float, corner_z2: float
    ):
    '''Sub-function for calculating the gravitational acceleration
    contribution in the vertical direction of a single
    rectangular prisim of constant density on a single point
    somewhere else according to the formula from
    (Li & Chouteau, 1998)
    Note: no input validation for speed
    Z is the vertical coordinate, increases withd depth
    
    Input:
    density,
        density of the contributing cell in kg / m^3
    sample_#,
        coordinate of the point where gravity is calculated
        in meters where z is downwards
    corner_#1,
        coordinate of the contributing cell that is closest to
        the origin, in meters
    corner_#2,
        coordinate of the contributing cell furthest from the
        origin, in meters
        
    Output:
    grav,
        vertical component of graviational acceleration on the
        sample point due to the cell
    '''
    
    grav = float(0)
        #Initialize gravity contribution to return in mGals
    
    #First, check that the density is nonzero, saving computing
    #time in density distributions that are mostly empty
    if not(density == 0):
        
        #organize corners ijk:
        corner_x = [corner_x1, corner_x2]
        corner_y = [corner_y1, corner_y2]
        corner_z = [corner_z1, corner_z2]
        
        #Note: using 0, 1 instead of 1, 2
        for i in [0, 1]:
            for j in [0, 1]:
                for k in [0, 1]:
                    #Calculate displacements
                    disp_x = sample_x - corner_x[i]
                    disp_y = sample_y - corner_y[j]
                    disp_z = sample_z - corner_z[k]
                    #Distance
                    dist = numpy.sqrt(
                        disp_x**2 + disp_y**2 + disp_z**2
                    )
                    temp_grav = disp_x * numpy.log(
                        numpy.abs(disp_y + dist)
                    )
                    temp_grav += disp_y * numpy.log(
                        numpy.abs(disp_x + dist)
                    )
                    temp_grav += disp_z * numpy.atan2(
                        disp_z * dist,
                        disp_x * disp_y
                    )
                    
                    
                    temp_grav *= (-1)**(i + j + k + 1)
                    
                    #Contribute
                    grav += temp_grav
                    
        #Finish calculation
        #Using gravity constant in mGal
        grav *= -1 * density * 6.676 * 10**-6
                          
        
    return grav



def denseRing(array, x_name, y_name, z_name, radius, thick, min_depth, max_depth, by_start = False):
    '''Given 3D coordinates, generate solid ring mesh in Xarray form,
    when by_start is False, the thickness is centered on the circle defined by radius
    when by_start is True, the thickness is how much further from the circle defined by radius'''
    #coordinates are the centerpoint of each cell
    
    x = array[x_name]
    y = array[y_name]
    z = array[z_name]
    
    #start with blank 3D space same size as coordinate mesh
    block = xarray.DataArray(
        data = numpy.zeros((len(x), len(y), len(z)), dtype = bool),
        dims = [x_name, y_name, z_name],
        coords = {x_name: x,
                  y_name: y,
                  z_name: z})
    if (by_start):
        inner_radius = radius
        outer_radius = radius + thick
    else:
        inner_radius = radius - 0.5 * thick
        outer_radius = radius + 0.5 * thick
    
    block += (x**2 + y**2) <= (outer_radius)**2  #outer edge
    block *= (x**2 + y**2) >= (inner_radius)**2 #inner edge
    block *= (z >= min_depth) & (z <= max_depth)  #top and bottom
    
    return block



def leastSquaresSurf(x, y, z, n):
    '''Create coefficient vector for a polynomial surface of order n
    
    x, y, and z represent coordinates and surface "height" and should all be
    the same type and size
    
    n,
        int, order of the polynomial'''
    
    #Input validation
    if not(isinstance(n, int)):
        raise Exception('Order n must be an integer')
    elif (n < 0):
        raise Exception('Order n must be positive')
        
    N = int(((n + 2) * (n + 1))/2)
        #int, number of terms in the polynomial
    
    #Create test point matrix
    #Each column corresponds to a term in the polynomial, each element will be the coordinates x and y raised to
    #the powers corresponding to that term
    point_mat = numpy.zeros((len(x), N))
        #numpy.ndarray, zeros array of size (data length) x (polynomial length)

    #Fill in test point matrix values
    k = int(0)
        #int, current term and column in point_mat
    for i in range(n + 1):
        for j in range(n + 1):
            if (i + j <= n):
                point_mat[:, k] = x**i * y**j
                k += 1

    #Calculate coefficients vector with least squares:
    #((A^T A)^-1 A^-1) b = x
    coef_vec = numpy.ndarray((N))
        #numpy.ndarray, one dimensional numpy array of coefficients
        
    temp_mat = numpy.dot(point_mat.transpose(), point_mat)
        #numpy.ndarray, size changing temporary matrix representing steps in the calculation
    temp_mat = numpy.linalg.inv(temp_mat)
    temp_mat = numpy.dot(temp_mat, point_mat.transpose())
    coef_vec = numpy.dot(temp_mat, z)

    return coef_vec



def polysurf(x, y, n, a):
    '''Calculate polynomial surface of order n with coefficients
    a for every x and y coordinate. x and y can be meshes or
    Pandas series, but must be the same type. z will be the same
    type as x and y. a should be a vector of coefficients'''
    
    #Input validation
    if not(isinstance(n, int)):
        raise Exception('Order n must be an integer')
    elif (n < 0):
        raise Exception('Order n must be positive')
    elif not(isinstance(a, list) or (isinstance(a, numpy.ndarray) and (len(a.shape) == 1))):
        #Must be a list or a one dimensional numpy array
        #both work, numpy array is more data efficient
        raise Exception('Coefficients a must be an ordered list or one-dimensional array')
    
    N = int(((n + 2) * (n + 1))/2)
        #int, number of terms that should be in the polynomial
        
    #Input validation continued
    if not(len(a) == N):
        raise Exception('Coefficient vector a must be %d long for order %d' %(N, n))
    
    i = int(0)
        #int, power to raise y coordinate to
    j = int(0)
        #int, power to raise x coordinate to

    for k in range(N):
        if (k == 0):
            #initialize z
            z = a[k] * x**i * y**j
        else:
            z += a[k] * x**i * y**j
            
        i += 1
        if (i + j > n):
            i = 0
            j += 1

    return z


def samplePoints(raster, raster_x_name, raster_y_name,
                 points, points_x_name, points_y_name, points_z_name):
    '''Opposite of sampleRaster, creates raster where each cell is average points within'''
    
    raster_dx = (raster[raster_x_name][1] - raster[raster_x_name][0]).values
    raster_dy = (raster[raster_y_name][1] - raster[raster_y_name][0]).values
    
    new_data = numpy.zeros(
        (len(raster[raster_x_name]), len(raster[raster_y_name]))
        )
    
    i = 0
    for sample_x in raster[raster_x_name].values:
        j = 0
        for sample_y in raster[raster_y_name].values:
            area  = (points[points_x_name] < (sample_x + raster_dx * 0.5))
            area *= (points[points_x_name] > (sample_x - raster_dx * 0.5))
            area *= (points[points_y_name] < (sample_y + raster_dy * 0.5))
            area *= (points[points_y_name] > (sample_y - raster_dy * 0.5))
            sub_sample = points[area]
            
            new_data[j, i] = sub_sample[points_z_name].mean()
            j += 1
        i += 1

    return ([raster_x_name, raster_y_name], new_data)


def sampleRaster(raster, raster_x_name, raster_y_name, raster_z_name,
                 sample, sample_x_name, sample_y_name):
    '''Extract data from raster at defined points'''

    cloud = pandas.Series(index = sample.index)

    for i in sample.index:
        sample_x = sample.loc[i, sample_x_name]
        sample_y = sample.loc[i, sample_y_name]
        cloud.iloc[i] = raster[raster_z_name].sel({raster_x_name: sample_x, raster_y_name: sample_y}, method = 'nearest')
        
    return cloud



def sandbox(world_shape, cell_shape, dimensions, data_name):
    '''Create a 3D Xarray with one data property initialized as zeros
    
    world_shape,
        tuple, size 3, (x, y, z) dimensions of the volume in real units
    cell_shape,
        tuple, size 3, (x, y, z) dimensions of each cell in real units
    dimensions,
        tuple, size 3, names of x, y, and z dimensions as strings
    data_name,
        str, name of the data dimension in the array'''

    grid_shape = [0, 0, 0]
    for i in range(3):
        grid_shape[i] = int(world_shape[i] / cell_shape[i])

    volume = xarray.Dataset(
        data_vars = {data_name: (dimensions, numpy.zeros(tuple(grid_shape)))},
        coords = {dimensions[0]: numpy.linspace(-0.5 * world_shape[0], 0.5 * world_shape[0], num = grid_shape[0]),
                  dimensions[1]: numpy.linspace(-0.5 * world_shape[1], 0.5 * world_shape[1], num = grid_shape[1]),
                  dimensions[2]: numpy.linspace(0, world_shape[2], num = grid_shape[2])})
    
    return volume
