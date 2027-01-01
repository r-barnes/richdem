Flow Directions
===============

D8 flow directions are a compact way to describe drainage in which each cell sends all of
its water to one neighbour. Unlike the proportions from :doc:`flow metrics <flow_metrics>`,
they need only one byte per cell and include the directions of flats.

Directions are numbered like so::

    234
    105
    876

0 indicates that a cell doesn't direct flow anywhere. *NoData* cells are 255.

There are two ways to find them. :ref:`Least-cost flow directions <least-cost-label>` drain
every cell of the original terrain. The other is below.



Steepest Descent
----------------

Each cell drains to the steepest of its neighbours, and cells in flats drain towards the
flat's outlet in the manner of :doc:`flat_resolution`, but without altering elevations. Cells
on the edge of the grid direct flow off of it.

Fill or breach depressions first, since water can't leave them:

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np

    beau     = np.load('imgs/beauford.npz')['beauford']
    filled   = rd.fill_depressions(beau, nodata=-9999)
    flowdirs = rd.flow_directions_d8(filled, nodata=-9999)
    rd.show(flowdirs, nodata=255, zoom=(450,550,450,550), axes=False, cmap='hsv', figsize=(8,5.5))

Such directions can be used to find :doc:`flow_accumulation`, or :ref:`the cells upslope of a
target <upslope-label>`::

    accum = rd.flow_accumulation_from_d8(flowdirs, nodata=255)

They can also be used for :doc:`partitioning`.

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.flow_directions_d8(dem)`
C++               `richdem::flow_directions_d8(...)`
C++ app           `rd_d8_flowdirs.exe`, which also fills depressions
Large datasets    `parallel_flat_resolution.exe`
================= ==================================================



Directions From Other Software
------------------------------

Other software numbers directions differently. ArcGIS uses powers of two::

    32  64 128
    16       1
     8   4   2

These can be converted::

    flowdirs = rd.d8_from_arcgis(arcgis_flowdirs, nodata=255)
    accum    = rd.flow_accumulation_from_d8(flowdirs, nodata=255)

For TauDEM's directions, which are numbered counterclockwise from the east, use the
`rd_taudem_d8_to_richdem_d8.exe` app.

If directions contain a loop then accumulating flow raises an error. `rd_loop_check.exe`
checks for loops in a file.

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.d8_from_arcgis(flowdirs)`
C++ app           `rd_taudem_d8_to_richdem_d8.exe`
C++ app           `rd_loop_check.exe`
================= ==================================================
