Flow Accumulation
=================

Each cell in a DEM can be modeled as generating a certain amount of flow. This
flow is apportioned to downstream cells according to a chosen :doc:`flow metric
<flow_metrics>`. The flow accumulation matrix, then, is one in which every
cell's value is the summation of the flow it generates and all the flow which
ultimately passes through it from upstream.

:doc:`flow_metrics` shows the results of running a variety of flow metrics where
each cell is modeled as producing 1 flow unit. This is shown again below for the
D8 metric:

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np

    dem = np.load('imgs/beauford.npz')['beauford']

    #Fill depressions with epsilon gradient to ensure drainage
    dem = rd.fill_depressions_epsilon(dem, nodata=-9999)

    #Get flow accumulation with no explicit weighting. The default will be 1.
    props = rd.flow_proportions_d8(dem, nodata=-9999)
    accum_d8 = rd.flow_accumulation(props)
    d8_fig = rd.show(accum_d8, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

But the amount of flow produced per cell can also be varied. For example, the
amount of flow generated could be uniform random:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #Generate a random flow field
    weights = np.random.random(size=dem.shape)

    accum = rd.flow_accumulation(props, weights=weights)

    d8_fig = rd.show(accum, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

Or flow generation could be concentrated to an area, as if there were a
localized rain event:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #Make a circular region of flow generation

    #Create coordinate grids
    yy, xx = np.mgrid[:dem.shape[0], :dem.shape[1]]
    #Find squared distance from center of grid
    circle = (xx - dem.shape[1]/2) ** 2 + (yy - dem.shape[0]/2) ** 2
    #Take only those cells within a radius
    circle = (circle < 200**2).astype('float64')

    accum = rd.flow_accumulation(props, weights=circle)

    d8_fig = rd.show(accum, nodata=-1, ignore=[0], figsize=(8,5.5), axes=False, cmap='jet')

Or flow generation could be concentrated to part of a region, as though a
mountain range were affecting weather:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #Create coordinate grids
    yy, xx = np.mgrid[:dem.shape[0], :dem.shape[1]]

    #Create nominal weights
    weights = np.ones(dem.shape)

    #Increase weights on right-hand side of field
    weights[xx>dem.shape[1]/2] *= 50

    accum = rd.flow_accumulation(props, weights=weights)

    d8_fig = rd.show(accum, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

Flow can also be accumulated from D8 :doc:`flow directions <flow_directions>`.

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_accumulation(props)`
Python            `richdem.flow_accumulation_from_d8(flowdirs)`
C++               `richdem::flow_accumulation(...)`
C++               `richdem::flow_accumulation_from_d8(...)`
Command line      `rd_flow_accumulation`
Large datasets    `parallel_d8_accum.exe`
================= ==================================================================



Altering Flow Proportions
-------------------------

Flow proportions can be altered before they're accumulated:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    props = rd.flow_proportions_freeman(dem, exponent=1.1, nodata=-9999)

    #30% of the flow moving along any route is absorbed
    props[props>0] *= 0.7
    accum = rd.flow_accumulation(props)

    rd.show(accum, nodata=-1, ignore=[0], figsize=(8,5.5), axes=False, cmap='jet', zoom=(450,550,450,550))

If you've altered proportions, or made your own, `check_flow_proportions()` raises an error
if any are NaN or infinite, or if a cell sends out more flow than it has::

    rd.check_flow_proportions(props)

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.check_flow_proportions(props)`
C++               `richdem::check_flow_proportions(...)`
================= ==================================================================



.. _least-cost-label:

Accumulating Flow Without Altering the Terrain
----------------------------------------------

    Metz, M., Mitasova, H., Harmon, R.S., 2011. Efficient extraction of drainage networks from massive, radar-based elevation models with least cost path search. Hydrology and Earth System Sciences 15, 667–678. doi:10.5194/hess-15-667-2011

Flow metrics only send water downhill, so it stops at the bottom of each depression
unless depressions are filled or breached first. Alternatively, water can leave each
depression along the lowest path out of it. This drains every cell, including those of
flats, without altering any elevations.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    beau     = np.load('imgs/beauford.npz')['beauford']
    flowdirs = rd.flow_directions_least_cost(beau, nodata=-9999)
    accum    = rd.flow_accumulation_from_d8(flowdirs, nodata=255)
    rd.show(accum, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_directions_least_cost(dem)`
C++               `richdem::flow_directions_least_cost()`
Command line      `rd_flow_directions_least_cost`
================= ==================================================================



Watersheds
-------------------------

    Barnes, R., Lehman, C., Mulla, D., 2014. Priority-flood: An optimal depression-filling and watershed-labeling algorithm for digital elevation models. Computers & Geosciences 62, 117–127. doi:10.1016/j.cageo.2013.04.024

A watershed is the set of cells whose water leaves the terrain at the same place, which
is a cell on the edge of the grid or next to *NoData*. Water moves as in the previous
section, so there's no need to fill or breach depressions. Many watersheds are tiny since
every such cell has one.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    labels = rd.watersheds(beau, nodata=-9999)

    #Only show watersheds of at least 5000 cells
    sizes = np.bincount(labels[labels>0])
    large = np.flatnonzero(sizes>=5000)
    shown = np.where(np.isin(labels, large), np.searchsorted(large, labels), -1)
    rd.show(shown, nodata=-1, figsize=(8,5.5), axes=False, cmap='tab20')

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.watersheds(dem)`
C++               `richdem::watersheds()`
Command line      `rd_watersheds`
================= ==================================================================



.. _upslope-label:

Upslope Cells
-------------------------

The upslope cells of a set of targets are those from which water reaches any of them. The
targets might be a gauge, the cells of a stream, or a lake, which can be *NoData*.

Least-cost flow directions let water leave depressions:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #The target is a cell with a lot of flow in the interior of the terrain
    targets = np.zeros(beau.shape, dtype=bool)
    interior = np.where(accum<200000, accum, 0)
    targets[np.unravel_index(np.argmax(interior), beau.shape)] = True

    upslope = rd.upslope_cells_from_d8(flowdirs, targets, nodata=255)
    shown = np.where(beau==-9999, -1, upslope)
    rd.show(shown, nodata=-1, figsize=(8,5.5), axes=False, cmap='viridis')

Alternatively, any of the :doc:`flow metrics <flow_metrics>` can be used. If it divides
flow between neighbours, the upslope cells of different targets can overlap, unlike
watersheds. Fill or breach depressions first, since water stops at the bottom of them::

    props   = rd.flow_proportions_quinn(filled, nodata=-9999)
    upslope = rd.upslope_cells(props, targets)

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.upslope_cells_from_d8(flowdirs, targets)`
Python            `richdem.upslope_cells(props, targets)`
C++               `richdem::upslope_cells_from_d8()`
C++               `richdem::upslope_cells()`
Command line      `rd_upslope_cells`
================= ==================================================================


Large DEMs
----------

`parallel_d8_accum.exe` computes unweighted D8 flow accumulation from a tiled
flow-direction raster. See :doc:`tiled_algorithms` for commands and memory modes.
