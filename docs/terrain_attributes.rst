Terrain Attributes
======================================

RichDEM can calculate a number of terrain attributes.

.. code-block:: python

    richdem.terrain_attribute(dem, 'slope_riserun', cell_size=30, nodata=-9999)

The `cell_size` must be in the same units as the elevations. If this isn't
possible, `zscale` can be used to convert the elevations.

Slope
--------------------------------------

    Horn, B.K.P., 1981. Hill shading and the reflectance map. Proceedings of the IEEE 69, 14–47. doi:10.1109/PROC.1981.11918

Horn (1981) calculates the slope of a focal cell by using a central difference
estimation of a surface fitted to the focal cell and its neighbours. The slope
chosen is the maximum of this surface and can be returned in several formats.

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np
    
    beau  = np.load('imgs/beauford.npz')['beauford']
    slope = rd.terrain_attribute(beau, 'slope_riserun', nodata=-9999)
    rd.show(slope, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Attribute
================= ==================================================
Python            `'slope_riserun'`
C++               `richdem::TerrainAttribute::SlopeRiserun`
Python            `'slope_percentage'`
C++               `richdem::TerrainAttribute::SlopePercentage`
Python            `'slope_degrees'`
C++               `richdem::TerrainAttribute::SlopeDegrees`
Python            `'slope_radians'`
C++               `richdem::TerrainAttribute::SlopeRadians`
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

    aspect = rd.terrain_attribute(beau, 'aspect', nodata=-9999)
    rd.show(aspect, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Attribute
================= ==================================================
Python            `'aspect'`
C++               `richdem::TerrainAttribute::Aspect`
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

    profile_curvature = rd.terrain_attribute(beau, 'profile_curvature', nodata=-9999)
    rd.show(profile_curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Attribute
================= ==================================================
Python            `'profile_curvature'`
C++               `richdem::TerrainAttribute::ProfileCurvature`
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

    planform_curvature = rd.terrain_attribute(beau, 'planform_curvature', nodata=-9999)
    rd.show(planform_curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Attribute
================= ==================================================
Python            `'planform_curvature'`
C++               `richdem::TerrainAttribute::PlanformCurvature`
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

    curvature = rd.terrain_attribute(beau, 'curvature', nodata=-9999)
    rd.show(curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Attribute
================= ==================================================
Python            `'curvature'`
C++               `richdem::TerrainAttribute::Curvature`
================= ==================================================
