Concepts
===================================

Gridded Data
-----------------------------------

RichDEM assumes that data is provided in the form of a rectangular grid of cells
with some *width* and *height*.

In C++, a grid is any contiguous block of memory in which the value of cell
`(x,y)` is at the index `y*width+x`. This is known as **row-major** ordering. A
`richdem::GridView` describes such a grid. It doesn't own the memory, so RichDEM
can be used with whichever arrays your code already has.

In Python, a grid is a two-dimensional NumPy array indexed as `[y,x]`. RichDEM
makes a contiguous copy if the array isn't row-major.

Functions don't modify their inputs. In C++, results are written to a grid you
provide. If this is the same as the input, the operation happens in place.



Metadata
-----------------------------------

RichDEM's algorithms operate on numbers. Projections, geotransforms, and other
information about where the numbers came from don't affect the results, so
functions neither accept nor return them. If the size of a cell matters, as it does
for slopes, the function has an argument for it.

The command-line tools copy the projection, geotransform, and other metadata of
their input to their output.



NoData values
-----------------------------------

DEMs often contain cells for which there is no data. These are marked with a special
*NoData* value, such as `-9999`.

This value must be passed to each function using the `nodata` argument (Python) or
`no_data` argument (C++). It can be any value the grid can hold, including NaN. If
it isn't specified, every cell contains data. In this case, it's an error for the
grid to contain NaN or infinite values.

The value itself doesn't affect the results. In particular, it doesn't need to be
lower than the elevations.

Water can drain into *NoData* cells. This enforces drainage to the edge of the data,
even when this isn't the edge of the grid. Whatever the flow metric, a cell beside a
*NoData* cell sends all of its flow there.

It is important that you choose a value that doesn't correspond to any of your
actual data values. In 8-bit DEMs this may not be possible since there are only 256
distinct values available. In this case, convert your data to a larger type first.

Outputs mark *NoData* cells too. The mark depends on the function, but not on the type
of the input:

============================ ==================================================
Output                       Value of *NoData* cells
============================ ==================================================
Elevations                   Unchanged
Flow accumulation            -1. Unlike NaN, integers can hold this
Flow proportions             The first of the cell's nine values is -2
D8 flow directions           255
Watershed labels             -1. Other labels are positive
Upslope cells                False. `rd_upslope_cells` uses 255
Slope, aspect, and curvature NaN, since other numbers could be genuine results
============================ ==================================================

It's an error to specify a value which the grid can't hold, such as -9999 for 8-bit
unsigned integers. The command-line tools ignore such values since files often contain
them.

NumPy's masked arrays aren't accepted. Use their `filled()` method to convert them.



Processing History
-----------------------------------

The command-line tools keep track of what operations are performed on your data.
This means that your outputs will contain an exact record of what operations were
used to produce them. This helps ensure reproducibility. And, remember, good
science is reproducible science.

For instance, after running

.. code-block:: bash

    rd_fill_depressions beauford.tif filled.tif --gradient
    rd_flow_accumulation  filled.tif   accum.tif  --method D8

the processing history can be viewed using either of these commands:

.. code-block:: bash

    gdalinfo accum.tif
    rd_info  accum.tif

It contains a line for each operation. This consists of the time at which the
operation was performed, the version of RichDEM which performed it, and the command
which was run.



Topology
-----------------------------------

RichDEM offers two topologies, though not all functions differentiate between
them. These are:

- **D8**: Each cell connects with each of its eight neighbouring cells.

- **D4**: Each cell connects with the cells to its north, south, east, and west
  (the cells up, down, left, and right of it).

.. code-block:: python

    richdem.fill_depressions(dem, topology="D4")

.. code-block:: c++

    richdem::fill_depressions<float>(dem, out, no_data, richdem::Topology::D4);
