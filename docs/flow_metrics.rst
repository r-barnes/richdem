Flow Metrics
============

A flow metric is a rule which apportions the flow passing through a cell into
one or more of its neighbours.

The problem of how to best do this has been considered many times, since it is
difficult to discretize flow onto a grid, and a number of solutions have been
presented. Rather than choosing one, RichDEM instead incorporates many and
leaves it to the user to decide which is appropriate.

Below, the various flow metrics included in RichDEM are discussed.

Each metric has its own function, such as `richdem.flow_proportions_d8()` in Python
or `richdem::flow_proportions_d8()` in C++. These determine how each cell's flow is
divided among its neighbours. Pass the result to `flow_accumulation()` to find how
much flow passes through each cell. On the command line, choose a metric with the
`--method` option of `rd_flow_accumulation`.

Note that, in some cases, it is difficult or impossible to include a flow metric
because the authors have included insufficient detail in their manuscript and
have not provided source code. In these cases, the flow metric will either be
absent or a "best effort" attempt has been made at implementation.



Flow Coordinate System
--------------------------------

Internally, RichDEM refers to flow directions using a neighbourhood that appears
as follows::

    234
    105
    876


This applies to every metric, including those which only use the four neighbours
1, 3, 5, and 7.



Convergent and Divergent Metrics
--------------------------------

The greatest difference between flow metrics is in whether they are convergent
or divergent. In a convergent method rivers only ever join: they never diverge
or bifurcate. This means that landscape structures such as braided rivers cannot
be adequately represented by a convergent method.

In a divergent method rivers may join and split, so braided rivers can be
represented.

In general, convergent methods are simpler and therefore faster to use. There is
a large diversity of divergent methods.



Note on the examples
-------------------------------

Epsilon depression-filling replaces a depression with a predictable, convergent
flow pattern. Beauford watershed has a number of depressions, as is evident in
the example images below. A flow metric should not necessarily be judged by its
behaviour within a filled depression. For convenience, a zoomed view of a non-
depression area is shown and, at the end of this chapter, the views are
compared.



D8 (O'Callaghan and Mark, 1984)
-------------------------------

    O'Callaghan, J.F., Mark, D.M., 1984. The Extraction of Drainage Networks from Digital Elevation Data. Computer vision, graphics, and image processing 28, 323--344.

The D8 method assigns flow from a focal cell to one and only one of its 8
neighbouring cells. The chosen neighbour is the one with the steepest downward
slope. When no neighbour is lower than the focal cell, no flow direction is
assigned. When two or more slopes are equally steep, the chosen neighbour is the
first one considered by the algorithm.

The steepest neighbour isn't always the lowest one because the centres of
diagonal neighbours are :math:`\sqrt{2}` times farther away. For instance, if a
cell is 1.0 above its eastern neighbour and 1.2 above its southeastern
neighbour, then the southeastern neighbour is lower, but its slope is only
:math:`1.2/\sqrt{2} \approx 0.85`, so the flow goes east.

This is a convergent, deterministic flow method.

.. plot::
    :width: 800pt
    :include-source:
    :context: reset

    import richdem as rd
    import numpy as np

    dem = np.load('imgs/beauford.npz')['beauford']

    dem = rd.fill_depressions_epsilon(dem, nodata=-9999)
    accum_d8 = rd.flow_accumulation(rd.flow_proportions_d8(dem, nodata=-9999))
    d8_fig = rd.show(accum_d8, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_d8(dem)`
C++               `richdem::flow_proportions_d8()`
================= ==================================================================



D4 (O'Callaghan and Mark, 1984)
-------------------------------

    O'Callaghan, J.F., Mark, D.M., 1984. The Extraction of Drainage Networks from Digital Elevation Data. Computer vision, graphics, and image processing 28, 323--344.

The D4 method assigns flow from a focal cell to one and only one of its 4 north,
south, east, or west neighbouring cells. The chosen neighbour is the lowest one.
When no neighbour is lower than the focal cell, no flow direction is assigned.
When two or more neighbours are equally low, the chosen neighbour is the first
one considered by the algorithm.

This is a convergent, deterministic flow method.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_d4 = rd.flow_accumulation(rd.flow_proportions_d4(dem, nodata=-9999))
    d8_fig = rd.show(accum_d4, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet')

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_d4(dem)`
C++               `richdem::flow_proportions_d4()`
================= ==================================================================



Rho8 (Fairfield and Leymarie, 1991)
-----------------------------------

    Fairfield, J., Leymarie, P., 1991. Drainage networks from grid digital elevation models. Water resources research 27, 709–717.

The Rho8 method apportions flow from a focal cell to one and only one of its 8
neighbouring cells. To do so, the slope to each diagonal neighbour is multiplied by a
random factor and the neighbour with the steepest slope is chosen. The factor's
distribution is such that, on a plane, flow paths go directly downhill on average.

The `seed` argument determines the random numbers. The same seed always produces
the same result. The default is 0.

This is a convergent, stochastic flow method.

.. image:: imgs/fm_rho8_comp.png
    :width: 100%

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_rho8 = rd.flow_accumulation(rd.flow_proportions_rho8(dem, nodata=-9999))
    rd.show(accum_rho8, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_rho8(dem)`
C++               `richdem::flow_proportions_rho8()`
================= ==================================================================



Rho4 (Fairfield and Leymarie, 1991)
-----------------------------------

    Fairfield, J., Leymarie, P., 1991. Drainage networks from grid digital elevation models. Water resources research 27, 709–717.

The Rho4 method apportions flow from a focal cell to one and only one of its 4
neighbouring cells. To do so, the slope to each vertical neighbour is multiplied by a
random factor and the neighbour with the steepest slope is chosen. The factor's
distribution is such that, on a plane, flow paths go directly downhill on average.

The `seed` argument determines the random numbers. The same seed always produces
the same result. The default is 0.

This is a convergent, stochastic flow method.

.. image:: imgs/fm_rho8_comp.png
    :width: 100%

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_rho4 = rd.flow_accumulation(rd.flow_proportions_rho4(dem, nodata=-9999))
    rd.show(accum_rho4, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_rho4(dem)`
C++               `richdem::flow_proportions_rho4()`
================= ==================================================================



Quinn (1991)
-------------------------------

    Quinn, P., Beven, K., Chevallier, P., Planchon, O., 1991. The Prediction Of Hillslope Flow Paths For Distributed Hydrological Modelling Using Digital Terrain Models. Hydrological Processes 5, 59–79.

The Quinn (1991) method apportions flow from a focal cell to one or more, and
possibly all, of its 8 neighbouring cells. To do so, the amount of flow
apportioned to each neighbour is proportional to :math:`L \tan(\beta)` where :math:`\beta` is
the slope to that neighbour and :math:`L` is the length of the contour between it
and the focal cell: 0.5 for cardinal
neighbours and :math:`\sqrt{2}/4 \approx 0.354` for diagonal ones.

This is a divergent, deterministic flow method.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_quinn = rd.flow_accumulation(rd.flow_proportions_quinn(dem, nodata=-9999))
    rd.show(accum_quinn, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_quinn(dem)`
C++               `richdem::flow_proportions_quinn()`
================= ==================================================================



Freeman (1991)
-------------------------------

    Freeman, T.G., 1991. Calculating catchment area with divergent flow based on a regular grid. Computers & Geosciences 17, 413–422.

The Freeman (1991) method apportions flow from a focal cell to one or more, and
possibly all, of its 8 neighbouring cells. To do so, the amount of flow
apportioned to each neighbour is a function of the slope to that neighbour and a
tuning parameter :math:`p`. In particular, the fraction :math:`f_i` of flow
apportioned to neighbour :math:`i` is

.. math::

    f_i = \frac{\max(0,\beta_i^p)}{\sum_{j \in N} \max(0,\beta_j^p)}

Freeman recommends choosing :math:`p \approx 1.1`.

This is a divergent, deterministic flow method.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_freeman = rd.flow_accumulation(rd.flow_proportions_freeman(dem, exponent=1.1, nodata=-9999))
    rd.show(accum_freeman, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_freeman(dem, exponent=1.1)`
C++               `richdem::flow_proportions_freeman()`
================= ==================================================================



Holmgren (1994)
-------------------------------

    Holmgren, P., 1994. Multiple flow direction algorithms for runoff modelling in grid based elevation models: an empirical evaluation. Hydrological processes 8, 327–334.

.. todo:: Add a comparison figure from Holmgren (1994)

The Holmgren (1994) method apportions flow from a focal cell to one or more, and
possibly all, of its 8 neighbouring cells. To do so, the amount of flow
apportioned to each neighbour is a function of the slope that neighbour and a
user-specified exponent :math:`x`. In particular, the fraction :math:`f_i` of
flow apportioned to neighbour :math:`i` is

.. math::

    f_i = \frac{(\tan \beta_i)^x}{\sum_{j \in N} (\tan \beta_j)^x} \quad \forall \tan \beta > 0

This has the same form as the Freeman (1991) method, though the recommended
exponents differ. Unlike the Quinn (1991) method, there is no contour length.

As :math:`x \rightarrow \infty`, this method approximates the D8 method.

Holmgren recommends choosing :math:`x \in [4,6]`.

This is a divergent, deterministic flow method.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_holmgren = rd.flow_accumulation(rd.flow_proportions_holmgren(dem, exponent=5, nodata=-9999))
    rd.show(accum_holmgren, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_holmgren(dem, exponent=5)`
C++               `richdem::flow_proportions_holmgren()`
================= ==================================================================



D∞ (Tarboton, 1997)
-------------------------------

    Tarboton, D.G., 1997. A new method for the determination of flow directions and upslope areas in grid digital elevation models. Water resources research 33, 309–319.

The D∞ method apportions flow from a focal cell between one or two adjacent
neighbours of its 8 neighbouring cells. To do so, a line of steepest descent is
calculated by doing localized surface fitting between the focal cell and
adjacent pairs of its neighbouring cell. This line often falls between two
neighbours.

This is a divergent, deterministic flow method.

.. image:: imgs/fm_dinfinity.png
    :width: 50%

.. image:: imgs/fm_dinf_comp.png
    :width: 50%

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    accum_dinf = rd.flow_accumulation(rd.flow_proportions_dinf(dem, nodata=-9999))
    rd.show(accum_dinf, nodata=-1, zoom=(450,550,450,550), figsize=(8,5.5), axes=False, cmap='jet', vmin=d8_fig['vmin'], vmax=d8_fig['vmax'])

================= ==================================================================
Language          Command
================= ==================================================================
Python            `richdem.flow_proportions_dinf(dem)`
C++               `richdem::flow_proportions_dinf()`
================= ==================================================================



Side-by-Side Comparisons of Flow Metrics
----------------------------------------

.. plot::
    :width:   800pt
    :context: close-figs

    metrics = (
      ('D8',       accum_d8      ),
      ('D4',       accum_d4      ),
      ('Rho8',     accum_rho8    ),
      ('Rho4',     accum_rho4    ),
      ('Dinf',     accum_dinf    ),
      ('Quinn',    accum_quinn   ),
      ('Holmgren', accum_holmgren),
      ('Freeman',  accum_freeman )
    )

    subr = lambda x: x[450:550,450:550]

    fig, axs = plt.subplots(nrows=2, ncols=4)

    #Flatten list
    axs = [item for sublist in axs for item in sublist]

    vmin, vmax = np.percentile(subr(accum_d4), [2, 98])

    for i, met in enumerate(metrics):
      axs[i].imshow(subr(met[1]), vmin=vmin, vmax=vmax, cmap='jet')
      axs[i].set_title(met[0])

    plt.tight_layout()
    plt.show()

Note that Quinn (1991) and Freeman (1991) produce rather similar results;
nonetheless, they are different:

.. plot::
    :width:   800pt
    :context: close-figs

    quinn_freeman_diff = accum_quinn - accum_freeman
    rd.show(quinn_freeman_diff, figsize=(8,5.5), axes=False, cmap='jet', ignore=[0])



Accessing Flow Proportions Directly
===================================

The foregoing flow proportions can be accessed as follows:

.. code-block:: python

    props = rd.flow_proportions_d8(dem, nodata=-9999)

This command returns a matrix with the same width and height as the input, but
an extra dimension which assigns each `(x,y)` cell 9 single-precision floating-
point values.

The zeroth of these values is used for storing status information about the cell
as a whole. If the 0th value of the area is `0` then the cell produces flow; if
it is `-1`, then the cell produces no flow; if it is `-2`, then the cell is a
NoData cell. Cells on the edge of the grid don't produce flow. The following eight
values indicate the proportion of the cells
flow directed to the neighbour corresponding to the index of that value where
the neighbours are defined as in `Flow Coordinate System`_.

For instance, the values::

    0 0.25 0.25 0.25 0.25 0 0 0 0

direct 25% of a cell's flow to the west, northwest, north, and northeast.

These values can be manipulated and used to generate custom flow accumulations.
