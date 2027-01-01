Depression-Breaching
====================

Depressions, otherwise known as pits, are areas of a landscape wherein flow
ultimately terminates without reaching an ocean or the edge of a digital
elevation model.



Depressions, Pits, and Sinks
----------------------------

Depressions have been called by a variety of names. To clarify this mess,
Lindsay (2016) provides a typology. This typology is followed here.

.. image:: imgs/lindsay2016_depression_typology.png


Original DEM
----------------------------

For reference, the original DEM appears as follows:

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np
    
    beau    = np.load('imgs/beauford.npz')['beauford']
    beaufig = rd.show(beau, nodata=-9999, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))


Complete Breaching
----------------------------

Depression-breaching is used to dig channels from the pit cells of a DEM to the
nearest cells (in priority-flood sense) outside of the depression containing the
pit. This resolves the depression as all cells in the depression now have a
drainage path to the edge of the DEM.

The result looks as follows:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_breached    = rd.breach_depressions(beau, nodata=-9999)
    beaufig_breached = rd.show(beau_breached, nodata=-9999, ignore=[0], axes=False, cmap='jet', vmin=beaufig['vmin'], vmax=beaufig['vmax'], figsize=(8,5.5))

We can visualize the difference between the two like so:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_diff    = beau_breached - beau
    beaufig_diff = rd.show(beau_diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

Complete Breaching is available via the following commands:

================= ==============================
Language          Command
================= ==============================
Python            `richdem.breach_depressions(dem)`
C++               `richdem::breach_depressions(...)`
Command line      `rd_breach_depressions`
================= ==============================

+-------------------------------+--------------------------------------+
|Pros                           |  Cons                                |
+-------------------------------+--------------------------------------+
| - Minimal Modifications to DEM| - Slightly slower                    |
| - Simple                      |                                      |
+-------------------------------+--------------------------------------+



Selective Breaching
----------------------------

Depressions can also be breached only if this doesn't require a channel which is
too long or too deep. The remaining depressions can then be filled.

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.breach_depressions_selective(dem, max_length, max_depth)`
C++               `richdem::breach_depressions_selective(...)`
Command line      `rd_breach_depressions --max-length --max-depth`
================= ==================================================================



Constrained Breaching
----------------------------

Alternatively, channels can be dug as far as the limits allow. Each depression is drained
to the lowest level for which its channel is neither too long nor too deep. This leaves
shallower depressions, which can then be filled.

================= ====================================================================
Language          Command
================= ====================================================================
Python            `richdem.breach_depressions_constrained(dem, max_length, max_depth)`
C++               `richdem::breach_depressions_constrained(...)`
Command line      `rd_breach_depressions --constrained --max-length --max-depth`
================= ====================================================================



Sloping Channels
----------------------------

Channels are flat by default. Each of the methods above can make them fall by a given
amount with each cell instead, so that water flows along them without resolving flats.

The following commands perform complete breaching with a minimum drop of 0.001
elevation units per cell. The Python example assumes a floating-point NumPy array
`dem` with NoData of -9999. The C++ example uses a flat, row-major array `dem`
of floats with dimensions `width` and `height`.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Language
     - Command
   * - Python
     - .. code-block:: python

          import richdem as rd
          breached = rd.breach_depressions(dem, nodata=-9999,
                                           gradient=0.001)
   * - C++
     - .. code-block:: cpp

          #include <richdem/interface.hpp>
          #include <vector>

          std::vector<float> breached(width * height);
          richdem::breach_depressions<float>(
              {dem.data(), width, height},
              {breached.data(), width, height},
              -9999, richdem::Topology::D8, 0.001);
   * - Command line
     - .. code-block:: bash

          rd_breach_depressions --gradient 0.001 dem.tif breached.tif

The same option works for selective and constrained breaching. For example, in Python:

.. code-block:: python

    selective = rd.breach_depressions_selective(
        dem, max_length=100, max_depth=5, nodata=-9999, gradient=0.001)
    constrained = rd.breach_depressions_constrained(
        dem, max_length=100, max_depth=5, nodata=-9999, gradient=0.001)

In C++, pass `gradient` as the last argument to either limited-breaching function.
On the command line, combine `--gradient` with the limits and, for constrained
breaching, `--constrained`:

.. code-block:: bash

    rd_breach_depressions --max-length 100 --max-depth 5 \
        --gradient 0.001 dem.tif selective.tif
    rd_breach_depressions --constrained --max-length 100 --max-depth 5 \
        --gradient 0.001 dem.tif constrained.tif

Elevations must be floating-point and precise enough for the gradient, or there's an error. The
gradient counts towards limits on depth. It only applies to channels: areas which were
already flat, such as the bottoms of depressions, stay flat. If a DEM has no flat areas,
then after complete breaching water can move downwards from every cell.

Without a gradient, a pit which is a single cell is raised to its lowest neighbour before
breaching, which makes channels shallower. With one, this would leave water stuck, so
channels begin at the bottom of the pit instead.

Channels which slope or are constrained have new elevations. It's an error if one of these
is the same as NoData, so choose a NoData value which is far from the terrain's elevations.



Large DEMs
----------------------------

`parallel_breach.exe` performs complete, selective, and constrained breaching on DEMs which
are too large for memory. It divides the DEM into tiles and processes each of them a fixed
number of times. It also has a `--gradient` option. In C++, see
`richdem/tiled/breach_depressions.hpp`. See :doc:`tiled_algorithms` for commands and
memory modes.

Its channels can differ from those of the functions above since it follows the steepest
path out of a depression when several are equally low, and it never raises pits.
