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
