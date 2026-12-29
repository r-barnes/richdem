Apps
====

This directory contains a number of useful apps which wrap subsets of RichDEM's
functionality for easy use.

Those which share a name with one of the Python package's command-line tools accept the
same arguments and give the same results. `test_same_as_python.py` checks this.

The apps are as follows:

**rd_compare**: Determines whether, and in what ways, two rasters differ.
                Geotransform, NoData, Projection, Width, Height, and all data 
                values are checked.

**rd_geotransform**: Display or set the geotransform of a raster.

**rd_depressions_has**: Determines whether a raster contains depression(s).

**rd_depressions_mask**: Return a mask of all the depressions in a raster.
                         1 indicates cells that were in a depression,
                         0 indicates cells that were not in a depression,
                         3 indicates NoData.

**rd_fill_depressions**: Eliminate depressions by filling them.

**rd_breach_depressions**: Eliminate depressions by breaching them.

**rd_projection**: Alter a given raster's projection either by specifying it or
                   copying it from a second raster.

**rd_processing_history**: Display the processing history of a raster.

**rd_no_data**: Get or set a raster's NoData value

**rd_raster_display**: Prints a raster to the terminal

**rd_raster_inspect**: Print a subregion of a raster to the terminal

**rd_flow_accumulation**: Calculate the number of cells upstream of each cell
                          using one of a large number of algorithms.

**rd_terrain_attribute**: Calculate terrain properties such as slope, aspect, and
                          curvature.

**rd_topographic_wetness_index**: Calculate the topographic wetness index from the outputs of
                                  rd_flow_accumulation and rd_terrain_attribute.

**rd_stream_power_index**: Calculate the stream power index from the same inputs.

**rd_flow_directions_least_cost**: Determine D8 flow directions without filling or
                                   breaching depressions.

**rd_watersheds**: Label the cells which drain to the same place.

**rd_upslope_cells**: Find the cells from which water reaches any of a set of
                      targets.

**rd_surface_area**: Calculate surface area of a digital elevation model 
                     accounting for topography.

TODO
====

rd_d8_flowdirs
rd_expand_dimensions
rd_flood_for_flowdirs
rd_hist
rd_layout_check.py
rd_layout_display.py
rd_layout_find_square.py
rd_loop_check
rd_raster_to_tikz.py
rd_taudem_d8_to_richdem_d8
