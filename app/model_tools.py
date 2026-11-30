#!/usr/bin/env python3

'''Tools that make the gravity model functions easier to use'''


from app.grav_model import *

import cartopy
from matplotlib import pyplot
import matplotlib.colors
import numpy
import pandas
import xarray

class GModel():
    def __init__(self):

        #Data location and format
        DATA_PATH = str('data/Cor_Bouguer.dat')
        #Column names
        DATA_COLS = list(['Longitude', 'Latitude', 'Empty', 'Anomaly',
                          'Easting', 'Northing', 'CorAnomaly'])
        #Columns to drop
        DROP_COLS = list(['Empty', 'CorAnomaly'])
            #CorAnomaly is overcorrected anomaly

        #Crater center
        self.CENTRAL_PEAK_GEO = tuple((-87.394218, 40.768835))
            #coordinate in longitude and latitude degrees East and North
        self.CENTRAL_PEAK_M = tuple((466726.276, 4513173.745))
            #coordinate in Easting and Northing

        #Non-constant data
        self.coef_vecs = dict()
            #intially empty dictionary of polynomial fit coefficient vectors
            #stored to avoid recalculating
        self.surface = None
            #dataarray storing layers of the surface
        
        
        #Load the data file
        gravity_data_file = numpy.loadtxt(DATA_PATH)

        #Load into table
        self.Bouguer_data = pandas.DataFrame(
            data = gravity_data_file,
            columns = DATA_COLS
            )
        #Remove unneeded columns
        self.Bouguer_data = self.Bouguer_data.drop(
            labels = DROP_COLS, axis = 1
            )
        #Remove rows with NaN anomaly
        self.Bouguer_data = self.Bouguer_data.dropna(axis = 0)
        #Create relative easting and northing columns, relative to central peak
        self.Bouguer_data["Rel_Easting"] = (self.Bouguer_data["Easting"] -
                                            self.CENTRAL_PEAK_M[0])
        self.Bouguer_data["Rel_Northing"] = (self.Bouguer_data["Northing"] -
                                             self.CENTRAL_PEAK_M[1])


        #colormap for range of data
        data_min = float(self.Bouguer_data["Anomaly"].min())
        data_max = float(self.Bouguer_data["Anomaly"].max())
        self.abs_norm = matplotlib.colors.BoundaryNorm(
            numpy.linspace(data_min, data_max, 256), 256
            )
        self.abs_grav = list([data_min, data_max])



    def displayAnomaly(self):
        '''Plot anomaly data as a geospatial scatterplot'''

        #Generate color-mapping
        grav_colors = self.Bouguer_data['Anomaly']
        
        #Coordinat reference systems
        crs_data = cartopy.crs.PlateCarree()
            #Coordinate reference system is plate carrée,
            #just longitude and latitude
        proj_map = cartopy.crs.LambertConformal(
            central_longitude = self.CENTRAL_PEAK_GEO[0],
            central_latitude = self.CENTRAL_PEAK_GEO[1]
            )
            #Project into Lambert conformal around feature center to portray
            #it without the circular shape distorted by projection
        

        #Figure
        anom_fig = pyplot.figure()
        anom_plot = pyplot.subplot(projection = proj_map)

        #Longitude Latitude ticks
        latlon_grid = anom_plot.gridlines(draw_labels = True,
                                          x_inline = False,
                                          y_inline = False
                                          )
        latlon_grid.right_labels = False
        latlon_grid.top_labels = False
        
        #Scatterplot
        anom_points = anom_plot.scatter(self.Bouguer_data['Longitude'],
                                        self.Bouguer_data['Latitude'],
                                        transform = crs_data,
                                        linewidths = 0, s = 2,
                                        c = grav_colors
                                        )
        #Add US States
        #Disabled because state borders don't appear at any resolution
        #that you can see the data for Kentland in
        #map_res = '10m' #Resolution of Cartopy feature
        #anom_plot.add_feature(cfeature.STATES.with_scale("10m"), edgecolor = 'black')

        pyplot.title('Bouguer Anomaly')
        pyplot.colorbar(anom_points, label = 'mGal')
        pyplot.show()
        

    def displaySurface(self, layer_name, surface_title = None,
                       is_abs = True, grav_range = None, contours = False,
                       mask = False):
        '''Show a plot of a polynomial fit or forward model gravity surface

        layer_name: str,
            name of dataarray layer to plot
        surface_title: str,
            if not given, use layer name
        is_abs: bool,
            while true, data is given a colormap according to maximum and
            minimum of Bouguer anomaly, rather than the range in the dataset.
            This is particularly for polynomial surfaces which reach extreme
            values outside of the data they're defined for.
        grav_range: list[float]:
            to plot a specific range instad of range of the layer
        contours: bool,
            option to plot it as a contour map instead of as raster
        mask: bool,
            if true, use 'Mask' layer'''

        if not(surface_title):
            #If no figure title provided, use name of layer
            surface_title = str(layer_name)
  
        #Mask
        if (mask):
            masking = self.surface['Mask']
        else:
            masking = 1

        if (is_abs):
            #If absolute, use range of original dataset
            anomaly_norm = self.abs_norm
            grav_range = self.abs_grav
        elif not(grav_range):
            #Otherwise if no range specified, use range of this layer
            grav_range = list([0.0, 0.0])
            grav_range[0] = float((self.surface[layer_name] * masking).min())
            grav_range[1] = float((self.surface[layer_name] * masking).max())
            
            anomaly_norm = matplotlib.colors.BoundaryNorm(
                numpy.linspace(
                    grav_range[0], grav_range[1], 256), 256
                )
        else:
            #If a range is specified, use that
            anomaly_norm = matplotlib.colors.BoundaryNorm(
                numpy.linspace(
                    grav_range[0], grav_range[1], 256), 256
                )
            

        #Plotting
        fig = pyplot.figure()
        surface_plot = pyplot.subplot()

        if (contours):
            #define contour levels as integers within data
            cont_levels = range(int(grav_range[0]), int(grav_range[1]))
            surface_mesh = surface_plot.contour(
                self.surface['Rel_Easting'], self.surface['Rel_Northing'],
                self.surface[layer_name] * masking, levels = cont_levels
                )

            pyplot.clabel(surface_mesh)
        else:
            surface_mesh = surface_plot.pcolormesh(
                self.surface['Rel_Easting'], self.surface['Rel_Northing'],
                self.surface[layer_name] * masking, norm = anomaly_norm
                )

            #only use the colorbar for non-contour
            if (is_abs):
                #If using range of original dataset, indicate that values
                #may extend colorbar
                pyplot.colorbar(surface_mesh, label = 'mGal', extend = 'both')
            else:     
                pyplot.colorbar(surface_mesh, label = 'mGal')
            

        surface_plot.set_xlabel('Relative Easting (m)')
        surface_plot.set_ylabel('Relative Northing (m)')
        surface_plot.axis('equal')

        pyplot.title(surface_title)
        pyplot.show()

    def displayError(self, layer_name, surface_title = None,
                     mask = False):
        '''Show a 2D plot of an error surface calculated by newError()

        layer_name: str,
            name of the error surface
        surface_title: str,
            figure title if not given, use layer names
        mask: bool,
            if true, use 'Mask' layer'''

        if not(surface_title):
            #If no figure title provided, use name of layer
            surface_title = layer_name
  
        #Mask
        if (mask):
            masking = self.surface['Mask']
            cell_num = int(numpy.nansum(masking))
        else:
            masking = 1
            cell_num = self.grid_size[0] * self.grid_size[1]
            
        err_surf = self.surface[layer_name] * masking

        #Plotting
        fig, (err_plot_1, err_plot_2) = pyplot.subplots(
            1, 2, gridspec_kw = {
                'width_ratios': [1, 1.5]
                }
            )

        #show up to 90th percentile of error to prevent outliers washing out
        #the rest of the error
        err_norm = matplotlib.colors.BoundaryNorm(
            numpy.linspace(
                0,
                numpy.nanpercentile(err_surf, 90),
                256), 256
            )

        #Error surface
        error_mesh = err_plot_1.pcolormesh(
            self.surface['Rel_Easting'], self.surface['Rel_Northing'],
            err_surf, norm = err_norm,
            cmap = 'cool'
            )

        pyplot.colorbar(error_mesh, label = '$mGal^2$', extend = 'max')

        err_plot_1.set_xlabel('Relative Easting (m)')
        err_plot_1.set_ylabel('Relative Northing (m)')

        err_plot_1.set_aspect('equal', 'box')

        #Error histogram
        error_hist = err_plot_2.hist(
            numpy.concatenate(err_surf),
            density = True
            )
        
        err_plot_2.set_xlabel('Squared Error ($mGal^2$)')
        err_plot_2.set_ylabel('Relative Frequency')

        fig.suptitle(surface_title)
        fig.set_figwidth(16)
        pyplot.show()


    def displaySandbox(self, distro):
        '''Display a density distribution as a scatterplot

        distro: xarray.DataArray,
            density distribution created with sandbox()'''
        
        fig = pyplot.figure(figsize = (7, 5))
        distro_axes = fig.add_subplot(projection = '3d')

        #coloring
        max_anom = float(max(
            abs(distro['Density'].min()), abs(distro['Density'].max())
            ))
        dense_norm = matplotlib.colors.BoundaryNorm(
            numpy.linspace(-1 * max_anom, max_anom, 256), 256
            )

        #Broadcast to create scatterplot
        x, y, z = xarray.broadcast(
            distro['Rel_Easting'],
            distro['Rel_Northing'],
            distro['Depth'],
        )
        distro_scatter = distro_axes.scatter(
            x, y, z, s = (2 * (distro['Density'] != 0)),
            c = distro['Density'],
            norm = dense_norm,
            cmap = 'seismic'
            )

        #distro_axes.voxels(distro["Density"])
        #looks more accurate but very slow

        pyplot.colorbar(distro_scatter, label = 'Density Anomaly ($kg / m^3$)')

        distro_axes.set_xlabel('Relative Easting (m)')
        distro_axes.set_ylabel('Relative Northing (m)')
        distro_axes.set_zlabel('Depth (m)')
        distro_axes.set_title('Density Distribution')
        distro_axes.legend(['Nonzero Density Anomaly'])

        #Make z axis increase with depth
        distro_axes.zaxis.set_inverted(True)

        #ax8.view_init(0, 0, 0)
        pyplot.show()



    def newSurface(
        self, world_size = None, cell_size = None, grid_size = None):
        '''Create Xarray dataarray with specific plot and cell dimensions.
        Create by specifying any two of world_size, cell_size, and grid_size

        The surface is made a property of this object

        world_size: list[int],
            two integers for width of surface parralel to the east-west
            and north-south axes respectively in meters
        cell_size: list[int],
            two integers for width of each grid cell on the surface also
            east-west, north-south and in meters
        grid_size: list[int],
            two integers for number of grid cells on the surface in the
            east-west and north-south axes'''


        if not(world_size):
            #If surface widths not given, calculate it as grid * cell size
            world_size = list([cell_size[0] * grid_size[0],
                               cell_size[1] * grid_size[1]])
        elif not(cell_size):
            #If cell size not given, calculate it as world / grid size
            cell_size = list([world_size[0] / grid_size[0],
                              world_size[1] / grid_size[1]])
        elif not(grid_size):
            #If grid size not given, calculate it as world / cell size
            grid_size = list([int(world_size[0] / cell_size[0]),
                              int(world_size[1] / cell_size[1])])
            
        dimensions = ["Rel_Easting", "Rel_Northing"]
            
        #Create coordinate grids
        map_x, map_y = numpy.meshgrid(
            numpy.linspace(
                -0.5 * world_size[0], 0.5 * world_size[0], num = grid_size[0]
                ),
            numpy.linspace(
                -0.5 * world_size[1], 0.5 * world_size[1], num = grid_size[1]
                )
            )
                                                   
        anomaly_map = xarray.DataArray(
            data = numpy.zeros(grid_size),
            dims = dimensions,
            coords = {dimensions[0]: numpy.linspace(
                -0.5 * world_size[0], 0.5 * world_size[0], num = grid_size[0]
                ),
                      dimensions[1]: numpy.linspace(
                -0.5 * world_size[1], 0.5 * world_size[1], num = grid_size[1]
                )
                      }
            )

        self.surface = anomaly_map
        self.grid_size = grid_size


    def newError(self, layer_names, new_layer_name = None,
                 mask_sum = False):
        '''Calculate a squared error surface between two layers
        Returns SSE

        layer_names: list[str],
            list of two names of dataarray layers to compare
        new_layer_name: str,
            name for new error layer, will default to one including
            layer_names if none given
        mask_sum: bool,
            when true, apply the mask before calculating SSE, sum squared
            error. This will not affect the newly created layer'''

        if not(new_layer_name):
            new_layer_name = f'Error_{layer_names[0]}_{layer_names[1]}'

        #Calculate surface
        err_surf = self.surface[layer_names[0]] - self.surface[layer_names[1]]
        err_surf = err_surf **2

        self.surface[new_layer_name] = err_surf

        #Calculate SSE
        #Mask
        if (mask_sum):
            masking = self.surface['Mask']
        else:
            masking = 1
        sse = numpy.nansum(err_surf * masking)

        return sse



    def newMask(self, layer_name = 'Mask', blend_level = 6, blend_rad = 1,
                limit_layer = None):
        '''Make a mask for a surface based on the data
        set blend level and radius higher for sparse data at high resolution

        layer_name: str,
            name of dataarray layer. If not specified, will become
            "mask"
        blend_level: int,
            number of pixels in a 3x3 area that mean this pixel should
            be included in the mask too.
        blend_rad: int,
            square 'radius' used for blending, 1 is for a 3x3 area,
        limit_layer: str,
            name of dataarray layer to use to exclude outliers. For instance,
            using a high-order polynomial fit would add values in that surface
            that go outside data limits to area to mask out'''


        #first, label which cells contain points by sampling
        (support, sample_data) = samplePoints(
            self.surface, 'Rel_Easting', 'Rel_Northing',
            self.Bouguer_data, 'Rel_Easting', 'Rel_Northing',
            'Anomaly'
            )
        #Convert to mask
        sample_data = ~numpy.isnan(sample_data)

        
        #Fill in
        x_index = list(range(len(self.surface['Rel_Easting'])))
        y_index = list(range(len(self.surface['Rel_Northing'])))

        '''
        #Start at northwest corner and go cell-by-cell eastward
        #until a cell contains a data point. Cells before the one with
        #the data point become masked out, cells after are kept in
        #repeat for every row and from each cardinal direction

        #this method produced too many issues for high resolution surfaces
    
        edge_left = sample_data * 0
        edge_left[0, :] = sample_data[0, :]
        #left
        for i in x_index:
            if not(i == 0):
                edge_left[i, :] = edge_left[i - 1, :] + sample_data[i, :]
        edge_left = (edge_left >= 1)
        #right
        edge_right = sample_data * 0
        edge_right[-1, :] = sample_data[-1, :]

        x_index.reverse()
        for i in x_index:
            if not(i == x_index[0]):
                edge_right[i, :] = edge_right[i + 1, :] + sample_data[i, :]
        edge_right = (edge_right >= 1)

        #down

        
        edge_down = sample_data * 0
        edge_down[:, 0] = sample_data[:, 0]
        for i in y_index:
            if not(i == 0):
                edge_down[:, i] = edge_down[:, i - 1] + sample_data[:, i]
        edge_down = (edge_down >= 1)
        #up
        edge_up = sample_data * 0
        edge_up[:, -1] = sample_data[:, -1]

        y_index.reverse()
        for i in y_index:
            if not(i == y_index[0]):
                edge_up[:, i] = edge_up[:, i + 1] + sample_data[:, i]
        edge_up = (edge_up >= 1)


        edges = edge_down * edge_up * edge_left * edge_right
        '''
        #Next, apply a smoothing to correct for gaps that otherwise appear as
        #long straight lines in the mask
        blend = sample_data * 0
        for i in x_index[blend_rad : 0 - blend_rad]:
            for j in y_index[blend_rad : 0 - blend_rad]:
                nearby = sample_data[i - blend_rad : i + blend_rad + 1,
                                     j - blend_rad : j + blend_rad + 1].sum()
                blend[i, j] = nearby

        new_mask = sample_data + (blend >= blend_level)

        #Use limit layer if provided
        if (limit_layer):
            limit_mask = self.surface[limit_layer].values
            new_mask *= (limit_mask <= self.abs_grav[1])
            new_mask *= (limit_mask >= self.abs_grav[0])
            
        new_mask = new_mask.astype(float)
        new_mask[new_mask == 0] = numpy.nan
        
        #set False to nan so that multiplying this with another layer
        #excludes areas to be masked out

        self.surface[layer_name] = (support, new_mask)


    def newPolyfit(self, order, layer_name = None):
        '''Make a polynomial fit for the data and include it as a layer in
        the dataarray

        order: int,
            order to make polynomial fit for
        layer_name: str,
            name of dataarray layer. If not specified, will become
            "PolyAnomaly#" where # is the order'''

        #Create layer name if not specified
        layer_name = f'PolyAnomaly{order}'

        #First check if the coefficient vector has already been calculated
        if (order in self.coef_vecs.keys()):
            coef_vec = self.coef_vecs[order]
        else:
            #otherwise, calculate the vector
            coef_vec = leastSquaresSurf(
                self.Bouguer_data["Rel_Easting"],
                self.Bouguer_data["Rel_Northing"],
                numpy.array(self.Bouguer_data["Anomaly"]),
                order
                )
            #then add it to the dictionary
            self.coef_vecs[order] = coef_vec

        #Calculate the surface
        self.surface[layer_name] = polysurf(self.surface["Rel_Easting"],
                                       self.surface["Rel_Northing"],
                                       order, coef_vec
                                       )


    def newGravity(self, distro, layer_name = None):
        '''Make forward model of gravity and map to a surface

        distro: xarray.DataArray,
            density distribution created by sandbox()
        layer_name: str,
            name of layer to plot on. Named "ModeledAnomaly" otherwise'''

        if not(layer_name):
            #If no layer name provided, make one
            layer_name = 'ModeledAnomaly'

        #Calculate gravity
        self.surface[layer_name] = cellGravity(
            distro, "Rel_Easting", "Rel_Northing", "Depth", "Density",
            self.surface, "Rel_Easting", "Rel_Northing", 0
            )
        
