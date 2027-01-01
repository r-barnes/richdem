Depression Hierarchies and Fill-Spill-Merge
===========================================

Filling and breaching remove depressions. But depressions are often real: they hold lakes
and wetlands, and capture water which would otherwise flow onwards. The functions below
describe depressions and move water between them instead.



Choosing the Ocean
------------------

Water leaves the terrain by way of *ocean* cells, which are marked by a boolean array. At
least one cell must be ocean. *NoData* cells always are.

If the terrain includes a coast, `ocean_from_edge()` finds the low-lying cells which are
connected to the edge of the grid. Low areas inland aren't included::

    ocean = rd.ocean_from_edge(dem, level=0, nodata=-9999)

Otherwise, let water leave by way of the edge of the grid:

.. plot::
    :width: 800pt
    :include-source:
    :context: reset
    :nofigs:

    import richdem as rd
    import numpy as np

    beau = np.load('imgs/beauford.npz')['beauford']

    ocean = np.ones(beau.shape, dtype=bool)
    ocean[1:-1, 1:-1] = False

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.ocean_from_edge(dem, level)`
C++               `richdem::ocean_from_edge(...)`
================= ==================================================



Depression Hierarchy
--------------------

    Barnes, R., Callaghan, K.L., Wickert, A.D., 2020. Computing water flow through complex landscapes – Part 2: Finding hierarchies in depressions and morphological segmentations. Earth Surface Dynamics 8, 431–445. doi:10.5194/esurf-8-431-2020

When two neighbouring depressions fill up, they merge into a larger one, which may merge
with another in turn. The depression hierarchy records this, along with where each
depression overflows to.

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    hierarchy = rd.depression_hierarchy(beau, ocean, nodata=-9999)

    #Color each cell by the depression it's in
    labels = hierarchy.labels.astype(int)
    shown  = np.where(labels==rd.OCEAN, -1, labels%20)
    rd.show(shown, nodata=-1, zoom=(450,550,450,550), axes=False, cmap='tab20', figsize=(8,5.5))

The result is a :py:class:`richdem.DepressionHierarchy`, which has three parts:

* `depressions`: every depression. A depression's label is its index. The first is the ocean,
  whose label is `richdem.OCEAN`.
* `labels`: the label of the depression to which each cell belongs. These are *leaf*
  depressions: those which don't contain others.
* `flowdirs`: the direction in which each cell drains. See :doc:`flow_directions`.

Each depression has properties such as its volume, its outlet, and the two depressions which
merged to form it. Those which don't apply are `richdem.NO_VALUE`. For instance, this finds
the leaf depressions which can hold the most water::

    leaves = [
        d for d in hierarchy.depressions
        if d.lchild == rd.NO_VALUE and d.dep_label != rd.OCEAN
    ]
    leaves.sort(key=lambda d: d.dep_vol, reverse=True)
    for d in leaves[:5]:
        row, col = np.unravel_index(d.pit_cell, beau.shape)
        print(f"Depression at {row},{col} holds {d.dep_vol} and spills at {d.out_elev}")

Volumes are the sum of the depths of cells, so multiply them by the area of a cell. See
:py:class:`richdem.Depression` for all of the properties.

================= ==================================================
Language          Command
================= ==================================================
Python            `richdem.depression_hierarchy(dem, ocean)`
C++               `richdem::depression_hierarchy(...)`
C++ app           `rd_depression_hierarchy.exe`
================= ==================================================



Fill-Spill-Merge
----------------

    Barnes, R., Callaghan, K.L., Wickert, A.D., 2021. Computing water flow through complex landscapes – Part 3: Fill–Spill–Merge: flow routing in depression hierarchies. Earth Surface Dynamics 9, 105–121. doi:10.5194/esurf-9-105-2021

Fill-Spill-Merge moves water downhill until it reaches the ocean or comes to rest in a
depression. Depressions which receive more than they can hold overflow into their
neighbours and merge with them.

Water is given as a depth for each cell. Negative depths are soil which can absorb water. The
result is the depth of the water once it has stopped moving:

.. plot::
    :width: 800pt
    :include-source:
    :context: close-figs

    #Five centimetres of rain everywhere, if elevations are in metres
    land  = (beau!=-9999) & ~ocean
    rain  = np.where(land, 0.05, 0)

    water = rd.fill_spill_merge(beau, hierarchy, rain)
    rd.show(water, ignore=[0], vmax=1, axes=False, cmap='jet', figsize=(8,5.5))

Afterwards, the `water_vol` of each depression is the volume of water it holds. The same
hierarchy can be used again, such as for the next step of a simulation. There's an example
of this in :doc:`examples_python`.

================= ========================================================
Language          Command
================= ========================================================
Python            `richdem.fill_spill_merge(dem, hierarchy, water_depth)`
C++               `richdem::fill_spill_merge(...)`
C++ app           `rd_fill_spill_merge.exe`
================= ========================================================
