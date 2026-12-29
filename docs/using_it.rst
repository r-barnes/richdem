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
libraries. The `apps/README.md` file and the apps themselves
contain documentation explaining what they all do.



For Processing Large Datasets
-----------------------------

The `programs` directory contains several programs which have not been converted
to libraries. This is usually because their functionality is specific and they
are unlikely to be useful as a library. Each directory contains a
readme explaining the purpose of the program.
