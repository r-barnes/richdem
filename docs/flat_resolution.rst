Flat Resolution
===============

The problem with doing complete filling on flats is that the resulting DEM
contains mathematically flat areas with no local gradient. This makes it
impossible to determine flow directions for these areas.

Imposing an epsilon gradient during depression-filling is one solution as
discussed in Epsilon Filling (:ref:`epsilon-filling-label`); however, the
gradient produced may appear unaesthetic because drainage takes a least-distance
route to the flat's edges.

We stress the word **aesthetic** here since, after depression-filling, no
information about local gradients remains from the original DEM, so, in a sense,
all reconstructed drainage patterns are equally silly. Sometimes, though, this
is the best you can do.

This pages discusses alternatives.



Barnes (2014) Flat Resolution
-----------------------------

    Barnes, R., Lehman, C., Mulla, D., 2014a. An efficient assignment of drainage direction over flat surfaces in raster digital elevation models. Computers & Geosciences 62, 128–135. doi:10.1016/j.cageo.2013.01.009

The Barnes (2014) flat resolution algorithm routes flow both towards the edges
of flats and away from the high areas surrounding them. The result is an
aesthetically pleasing drainge pattern.

It does so by adjusting the elevations of the DEM's cells.

It can also assign flow directions without adjusting elevations. In C++, this is
available as `richdem::resolve_flats_flowdirs()`. The `rd_d8_flowdirs.exe` app uses it.

`parallel_flat_resolution.exe` finds the same flow directions for DEMs which are too large
for memory. It divides the DEM into tiles and processes each of them twice, no matter how
many tiles a flat covers. In C++, see `richdem/tiled/flat_resolution.hpp`. See :doc:`tiled_algorithms` for
commands and memory modes.



Elevation Adjustment
~~~~~~~~~~~~~~~~~~~~

In this method, the elevation of a DEM can be adjusted so that every cell in the
region is raised some small amount, ε, above cells which are closer to a
depression's spill point and farther from its surrounding high areas.

This must be done carefully. In floating-point DEMs, the value ε is non-constant
and must be chosen using the `std::nextafter` function. If a depression is too
large, the imposed gradient may result in the interior of the depression being
raised above the surrounding landscape. Using `double` instead of `float`
reduces the potential for problems at a cost of twice the space used. If a
problem does arise, RichDEM provides a warning.

Recall from Epsilon Filling (:ref:`epsilon-filling-label`) that an epsilon
gradient imposed during depression-filling results in an elevation adjustment
that looks like this:

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np

    #Load dataset
    beau        = np.load('imgs/beauford.npz')['beauford']

    #Fill the depression entirely
    beau_filled = rd.fill_depressions(beau, nodata=-9999)

    #Construct the epsilon drainage surface via filling
    beau_eps    = rd.fill_depressions_epsilon(beau, nodata=-9999)

    diff    = beau_eps - beau_filled
    rd.show(diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

In contrast, the Barnes (2014) convergent elevation adjustment looks like this:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #Resolve flats by imposing a convergent epsilon gradient
    beau_flat_eps = rd.resolve_flats(beau_filled, nodata=-9999)

    diff    = beau_flat_eps - beau_filled
    rd.show(diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

The difference versus the depression-filling epsilon adjustment appears as
follows. Note the deep V-shaped notches in the flats indicating the increased
convergence of the Barnes (2014) method.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    diff    = beau_flat_eps - beau_eps
    rd.show(diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))


================= ============================================
Language          Command
================= ============================================
Python            `richdem.resolve_flats(dem)`
C++               `richdem::resolve_flats(...)`
================= ============================================

+-------------------+--------------------------------------------+
|Pros               | Cons                                       |
+-------------------+--------------------------------------------+
| - All cells drain | - Not as fast as simple depression filling |
|                   | - May modify large portions of a DEM       |
|                   | - May create elevated regions              |
|                   | - Success may depend on data type          |
+-------------------+--------------------------------------------+
