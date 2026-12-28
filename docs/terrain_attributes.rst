Terrain Attributes
======================================

RichDEM can calculate a number of terrain attributes.

.. code-block:: python

    slope = rd.slope(dem, cell_size=30, nodata=-9999)

The `cell_size` must be in the same units as the elevations. If they differ,
multiply slopes and curvatures by the number of horizontal units in a vertical unit.
For instance, if elevations are in metres and cells are measured in feet, multiply
by 3.28. The `--zscale` option of `rd_terrain_attribute` does this.

Slope
--------------------------------------

    Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918

Horn (1981) calculates the slope of a focal cell by using a central difference
estimation of a surface fitted to the focal cell and its neighbours. The slope
chosen is the maximum of this surface, given as rise over run. It can be converted
to other units:

================= ==================================================
Unit              Conversion
================= ==================================================
Percent           `slope * 100`
Radians           `np.arctan(slope)`
Degrees           `np.degrees(np.arctan(slope))`
================= ==================================================

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np
    
    beau  = np.load('imgs/beauford.npz')['beauford']
    slope = rd.slope(beau, nodata=-9999)
    rd.show(slope, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.slope(dem)`
C++               `richdem::slope(...)`
Command line      `rd_terrain_attribute --attrib slope_riserun`
================= ==================================================



Aspect
--------------------------------------

    Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918

Horn (1981) calculates aspect as the direction of the maximum slope of the focal
cell. The value returned is in
degrees clockwise from the top of the grid. Flat cells have an aspect of -1.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    aspect = rd.aspect(beau, nodata=-9999)
    rd.show(aspect, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.aspect(dem)`
C++               `richdem::aspect(...)`
Command line      `rd_terrain_attribute --attrib aspect`
================= ==================================================






Profile Curvature
--------------------------------------

    Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.

Profile curvature is calculated by fitting a surface to the focal cell and its
neighbours. The profile curvature runs parallel to the maximum slope of this
surface and affects the acceleration and deceleration of flow down the slope.

Negative profile curvatures (A) indicate upwardly convex slopes, positive
profile curvatures (B) indicate upwardly concave surfaces, and a profile
curvature of zero indicates a linear slope (C).

.. image:: imgs/ta_profile_curvature.png
   :alt: Image drawn from ArcGIS documentation.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    profile_curvature = rd.profile_curvature(beau, nodata=-9999)
    rd.show(profile_curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.profile_curvature(dem)`
C++               `richdem::profile_curvature(...)`
Command line      `rd_terrain_attribute --attrib profile_curvature`
================= ==================================================



Planform Curvature
--------------------------------------

    Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.

Planform curvature is calculated by fitting a surface to the focal cell and its
neighbours. The planform curvature runs perpendicular to the maximum slope of
this surface and affects the convergence and divergence of flow down the slope.

Negative planform curvatures (A) indicate laterally convex slopes, positive
planform curvatures (B) indicate laterally concave surfaces, and a planform
curvature of zero indicates a linear slope (C).

.. image:: imgs/ta_planform_curvature.png
   :alt: Image drawn from ArcGIS documentation.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    planform_curvature = rd.planform_curvature(beau, nodata=-9999)
    rd.show(planform_curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.planform_curvature(dem)`
C++               `richdem::planform_curvature(...)`
Command line      `rd_terrain_attribute --attrib planform_curvature`
================= ==================================================



Curvature
--------------------------------------

    Zevenbergen, L.W., Thorne, C.R., 1987. Quantitative analysis of land surface topography. Earth surface processes and landforms 12, 47–56.

Curvature is calculated by fitting a surface to the focal cell and its
neighbours. It combines profile and planform curvature.

.. image:: imgs/ta_standard_curvature.png
   :alt: Image drawn from ArcGIS documentation.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    curvature = rd.curvature(beau, nodata=-9999)
    rd.show(curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.curvature(dem)`
C++               `richdem::curvature(...)`
Command line      `rd_terrain_attribute --attrib curvature`
================= ==================================================
