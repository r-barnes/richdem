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

Lindsay (2016) also describes *constrained* breaching, in which channels are dug as
far as the limits allow. RichDEM doesn't implement this.
