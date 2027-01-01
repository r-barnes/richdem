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



Minimum and Maximum Curvature
--------------------------------------

    Wood, J., 1996. The geomorphological characterisation of digital elevation models. PhD thesis, University of Leicester.

A surface is fitted to the focal cell and its neighbours, as above. These are its
curvatures in whichever directions they are least and greatest. Unlike profile and planform
curvature, they don't depend on the direction of the slope, so they're also meaningful where
the terrain is flat. The two add up to the curvature described above.

Minimum curvature is negative in valleys. Maximum curvature is positive on ridges. If the
two differ in magnitude by a factor of more than about 10\ :sup:`15`, the smaller may be lost
to rounding.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    minimum_curvature = rd.minimum_curvature(beau, nodata=-9999)
    rd.show(minimum_curvature, axes=False, cmap='jet', figsize=(8,5.5))

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    maximum_curvature = rd.maximum_curvature(beau, nodata=-9999)
    rd.show(maximum_curvature, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.minimum_curvature(dem)`
C++               `richdem::minimum_curvature(...)`
Command line      `rd_terrain_attribute --attrib minimum_curvature`
Python            `richdem.maximum_curvature(dem)`
C++               `richdem::maximum_curvature(...)`
Command line      `rd_terrain_attribute --attrib maximum_curvature`
================= ==================================================



Topographic Wetness Index
--------------------------------------

    Beven, K.J., Kirkby, M.J., 1979. A physically based, variable contributing area model of basin hydrology. Hydrological Sciences Bulletin 24, 43–69. doi:10.1080/02626667909491834

The topographic wetness index, or compound topographic index, shows where water tends to
gather: cells which receive a lot of flow and aren't steep enough to shed it quickly. It
is :math:`\ln(a/\text{slope})`, where :math:`a` is the *specific catchment area*: the area
upstream of a cell divided by the cell's width. Lesser slopes are raised to `min_slope`
since the index of flat cells would otherwise be infinite.

Use the slopes of the original terrain rather than those of filled depressions.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    slope    = rd.slope(beau, nodata=-9999)
    flowdirs = rd.flow_directions_least_cost(beau, nodata=-9999)
    accum    = rd.flow_accumulation_from_d8(flowdirs, nodata=255)
    wetness  = rd.topographic_wetness_index(accum, slope)
    rd.show(wetness, axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.topographic_wetness_index(accum, slope)`
C++               `richdem::topographic_wetness_index(...)`
Command line      `rd_topographic_wetness_index`
================= ==================================================



Stream Power Index
--------------------------------------

    Moore, I.D., Grayson, R.B., Ladson, A.R., 1991. Digital terrain modelling: A review of hydrological, geomorphological, and biological applications. Hydrological Processes 5, 3–30. doi:10.1002/hyp.3360050103

The stream power index shows where flowing water is able to erode the terrain. It is
:math:`a\cdot\text{slope}`, where :math:`a` is the specific catchment area, as above. Some
authors use its logarithm.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    power = rd.stream_power_index(accum, slope)
    rd.show(np.log1p(power), axes=False, cmap='jet', figsize=(8,5.5))

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.stream_power_index(accum, slope)`
C++               `richdem::stream_power_index(...)`
Command line      `rd_stream_power_index`
================= ==================================================



Surface Area and Perimeter
--------------------------------------

    Jenness, J.S., 2004. Calculating landscape surface area from digital elevation models. Wildlife Society Bulletin 32, 829–839. doi:10.2193/0091-7648(2004)032[0829:CLSAFD]2.0.CO;2

Unlike the attributes above, these are single numbers which describe the whole DEM.

The surface area accounts for the terrain's slopes, so it's at least as large as the area seen
from above. The perimeter is the length of the terrain's border with *NoData* and the edge
of the grid::

    area   = rd.surface_area(dem, cell_size=30, nodata=-9999)
    length = rd.perimeter(dem, cell_size=30, nodata=-9999)

If elevations and cells have different units, give `surface_area()` a `z_scale`, which is the
number of horizontal units in a vertical unit.

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.surface_area(dem)`
Python            `richdem.perimeter(dem)`
C++               `richdem::surface_area(...)`
C++               `richdem::perimeter(...)`
C++ app           `rd_surface_area.exe`, which displays both
================= ==================================================
