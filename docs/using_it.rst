Ways To Use It
==============

Python package
--------------

Enter the `wrappers/pyrichdem` directory and run:

.. code-block:: bash

    pip install .

And use:

.. code-block:: python

    import richdem

The command `help(richdem)` provides all the relevant documentation. This is also
available at :doc:`python_api`.



.. _command-line-tools:

As A Command-line Tool
----------------------

To get the command-line tools, include the `cli` extra when installing the Python
package:

.. code-block:: bash

    pip install ".[cli]"

================================ ========================================================
Tool                             Purpose
================================ ========================================================
`rd_fill_depressions`            Fill depressions
`rd_breach_depressions`          Breach depressions
`rd_flow_accumulation`           Calculate flow accumulation
`rd_flow_directions_least_cost`  Determine flow directions without altering the terrain
`rd_watersheds`                  Label watersheds
`rd_upslope_cells`               Find the cells from which water reaches a target
`rd_terrain_attribute`           Calculate slope, aspect, or curvature
`rd_topographic_wetness_index`   Calculate where water tends to gather
`rd_stream_power_index`          Calculate the erosive power of flowing water
`rd_compare`                     Compare two rasters
`rd_info`                        Display a raster's metadata and processing history
================================ ========================================================

Run a tool with `--help` to see its arguments. Outputs have the projection,
geotransform, and other metadata of the input.

Compiling RichDEM's C++ code produces versions of these tools whose names end with
`.exe`, except for `rd_info`, along with many others. Tools with the same name accept the
same arguments and give the same results.



As A Library
------------

Link to the `richdem` CMake target and include:

.. code-block:: c++

    #include <richdem/interface.hpp>

The functions therein operate on your own arrays. For instance:

.. code-block:: c++

    std::vector<float> dem(width*height), filled(width*height);

    richdem::fill_depressions<float>(
      {dem.data(),    width, height},
      {filled.data(), width, height},
      -9999
    );

See :doc:`cpp_api` for the details. C++20 or higher is necessary to compile.

There are a number of compilation options to consider. With the GCC compiler the
flag `FLAG` is activated by passing the `-DFLAG` command-line argument.

* `RICHDEM_NO_PROGRESS` turns off progress bars

* `RICHDEM_DEBUG` turns on line numbers and filenames in RichDEM's output

* `RICHDEM_LOGGING` turns on outputs such as notices about memory allocation,
  intermediate products, various progress indicators, and so on.

* `USEGDAL` indicates that GDAL functionality should be included in the
  library. This allows reading/writing rasters from various file types. CMake sets
  this unless `-DUSE_GDAL=OFF` is used.

* `NDEBUG` turns off a bunch of range-checking. Increases speed slightly, but makes
  debugging crashes and such more difficult.



As A Handy Collection of Tools
------------------------------

Compiling RichDEM with CMake produces a large number of useful programs in the
`apps` directory which are essentially wrappers around standard uses of the RichDEM
libraries. Besides the :ref:`command-line tools <command-line-tools>` above, these are:

==================================== =====================================================
App                                  Purpose
==================================== =====================================================
`rd_d8_flowdirs.exe`                 Fill depressions and determine D8 flow directions
`rd_flood_for_flowdirs.exe`          The same, with the output oriented so that north is up
`rd_taudem_d8_to_richdem_d8.exe`     Convert D8 flow directions from TauDEM's convention
`rd_loop_check.exe`                  Check whether D8 flow directions contain a loop
`rd_depressions_has.exe`             Check whether a DEM has depressions
`rd_depressions_mask.exe`            Find the cells which are in depressions
`rd_depression_hierarchy.exe`        Determine how depressions nest within each other
`rd_fill_spill_merge.exe`            Move water into depressions
`rd_surface_area.exe`                Calculate surface area and perimeter
`rd_geotransform.exe`                Display or change a raster's geotransform
`rd_projection.exe`                  Change a raster's projection
`rd_no_data.exe`                     Display or change a raster's *NoData* value
`rd_expand_dimensions.exe`           Enlarge a raster by adding *NoData* cells
`rd_processing_history.exe`          Display a raster's processing history
`rd_hist.exe`                        Count the cells which have each value
`rd_raster_display.exe`              Print a raster to the terminal
`rd_raster_inspect.exe`              Print part of a raster to the terminal
==================================== =====================================================

Run an app with `--help` to see its arguments.



For Processing Large Datasets
-----------------------------

The `programs` directory contains programs for DEMs which may be much larger than memory.
They divide the DEM into tiles and use MPI to process these in parallel. The results don't
depend on how the DEM is divided. Compiling them requires MPI and GDAL.

================================== =======================================================
Program                            Purpose
================================== =======================================================
`parallel_pf.exe`                  Fill depressions
`parallel_breach.exe`              Breach depressions, optionally with limits
`parallel_flat_resolution.exe`     Determine D8 flow directions, including those of flats
`parallel_d8_accum.exe`            Accumulate flow from D8 flow directions
================================== =======================================================

See :doc:`tiled_algorithms` for commands, layout files and memory modes. Each also has a
readme which explains how to use it. The functions in `richdem/tiled` can be used
to do the same from C++.
