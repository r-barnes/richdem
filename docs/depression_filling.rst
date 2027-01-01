Depression-Filling
==================

Depressions, otherwise known as pits, are areas of a landscape wherein flow
ultimately terminates without reaching an ocean or the edge of a digital
elevation model.



Depressions, Pits, and Sinks
----------------------------

Depressions have been called by a variety of names. To clarify this mess,
Lindsay (2016) provides a typology. This typology is followed here.

.. image:: imgs/lindsay2016_depression_typology.png


Checking for Depressions
----------------------------

`has_depressions()` determines whether there are cells which water can't leave without moving
uphill. Water can leave by way of the edge of the grid or *NoData* cells. Flats with an outlet
aren't depressions::

    rd.has_depressions(dem, nodata=-9999)

To describe depressions or move water between them, see :doc:`depression_hierarchy`.

================= ===================================================
Language          Command
================= ===================================================
Python            `richdem.has_depressions(dem)`
C++               `richdem::has_depressions(...)`
C++ app           `rd_depressions_has.exe`
C++ app           `rd_depressions_mask.exe` marks cells in depressions
================= ===================================================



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


Complete Filling
----------------------------

Depression-filling is often used to fill in all the depressions in a DEM to the
level of their lowest outlet or spill-point.

The result looks as follows:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_filled    = rd.fill_depressions(beau, nodata=-9999)
    beaufig_filled = rd.show(beau_filled, nodata=-9999, ignore=[0], axes=False, cmap='jet', vmin=beaufig['vmin'], vmax=beaufig['vmax'], figsize=(8,5.5))

We can visualize the difference between the two like so:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_diff    = beau_filled - beau
    beaufig_diff = rd.show(beau_diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

Complete Filling is available via the following commands:

================= ==============================
Language          Command
================= ==============================
Python            `richdem.fill_depressions(dem)`
C++               `richdem::fill_depressions(...)`
Command line      `rd_fill_depressions`
================= ==============================

+----------------+--------------------------------------+
|Pros            |  Cons                                |
+----------------+--------------------------------------+
| - *Fast*       | - Leaves flat regions behind         |
| - Simple       | - May modify large portions of a DEM |
+----------------+--------------------------------------+


.. _epsilon-filling-label:

Epsilon Filling
----------------------------

A downside of complete filling is that it replaces depressions with a perfectly
flat region with no local gradients. One way to deal with this is to ensure that
every cell in the region is raised some small amount, ε, above cells which are
closer to a depression's spill point.

This must be done carefully. In floating-point DEMs, the value ε is non-constant
and must be chosen using the `std::nextafter` function. If a depression is too
large, the imposed gradient may result in the interior of the depression being
raised above the surrounding landscape. Using `double` instead of `float`
reduces the potential for problems at a cost of twice the space used. If a
problem does arise, RichDEM provides a warning.

We can visualize the difference between the epsilon-filled DEM and the original
DEM like so:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_epsilon         = rd.fill_depressions_epsilon(beau, nodata=-9999)
    beau_eps_diff        = beau_epsilon - beau
    beaufig_eps_diff     = rd.show(beau_eps_diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

We can visualize the difference between the epsilon-filled DEM and the
completely-filled DEM as follows. Note that elevation increases with distance
from the depression's outlet: this is the effect of the epsilon.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau_diffeps_diff    = beau_epsilon - beau_filled
    beaufig_diffeps_diff = rd.show(beau_diffeps_diff, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

================= ============================================
Language          Command
================= ============================================
Python            `richdem.fill_depressions_epsilon(dem)`
C++               `richdem::fill_depressions_epsilon(...)`
Command line      `rd_fill_depressions --gradient`
================= ============================================

+-------------------+--------------------------------------------+
|Pros               | Cons                                       |
+-------------------+--------------------------------------------+
| - All cells drain | - Not as fast as simple depression filling |
|                   | - May modify large portions of a DEM       |
|                   | - May create elevated regions              |
|                   | - Success may depend on data type          |
+-------------------+--------------------------------------------+



Filling Small Depressions
----------------------------

Small depressions are often errors, whereas large ones are often real. Only filling
depressions which have at most a given number of cells leaves the large ones alone.

================= ===============================================
Language          Command
================= ===============================================
Python            `richdem.fill_small_depressions(dem, max_size)`
C++               `richdem::fill_small_depressions(...)`
Command line      `rd_fill_depressions --max-size`
================= ===============================================


Large DEMs
----------

`parallel_pf.exe` performs complete D8 depression filling on rasters too large
for memory. See :doc:`tiled_algorithms` for commands and memory modes.
