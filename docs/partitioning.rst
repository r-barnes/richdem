Partitioning river networks
===========================

Suppose three crews will survey a river basin. Each crew needs one connected
territory, and the slowest crew determines when the survey finishes. Use
``min_max_partition_from_d8`` to make the largest assignment as small as
possible. Start with one unit of work per cell, then supply a weight raster
if some cells take longer to survey.

A partition cuts flow links. Each part stays connected along the remaining
links, even where two territories touch in the map. RichDEM leaves the flow
directions unchanged.

Partition a basin or one tributary
----------------------------------

The example below divides a 99-cell basin among three crews. Then it moves
the outlet to a gauge at row 7, column 3 and divides just the 32 cells
draining to that gauge between two crews.

.. literalinclude:: plots/partition_d8.py
   :language: python
   :end-before: # Draw the maps

.. plot:: plots/partition_d8.py
   :width: 100%
   :alt: A 99-cell basin split into 35, 32 and 32 cells beside the selected western tributary split into two groups of 16.

Arrows show flow. A dark circle marks the outlet, red bars mark cut links,
and each color represents one crew. Gray cells lie outside the selected
tributary. The left map has three parts even though both cuts drain toward
the same outlet.

**Using a DEM.** After filling or breaching depressions, use
``flow = rd.flow_directions_d8(dem, nodata=-9999)`` with your DEM's NoData
value. Pass ``nodata=255`` to the partitioner for the resulting directions.
A D8 grid has one code per cell. Code 0 means no flow and codes 1 through 8
mean west, northwest, north, northeast, east, southeast, south and southwest.

**Choosing an outlet.** Supply ``root`` as a zero-based (row, column) pair
or a flat index, here ``7 * 11 + 3``. The gauge itself counts. The upstream
walk stops at NoData and excluded cells. It rejects an invalid root or a
cycle through it. An invalid direction elsewhere can silently disconnect a
branch. Omit ``root`` to process and validate the entire selected forest.

**Reading the result.** Labels run from 1 to ``q``, with -1 outside the
domain. Label ``i`` has weight ``partition_weights[i - 1]``. Omit
``return_labels=True`` to save the output raster allocation. The cuts,
weights and exact ``objective_value`` are still available.

.. code-block:: python

   for upstream, downstream in basin.cut_edges:
       print(np.unravel_index(upstream, flow.shape),
             np.unravel_index(downstream, flow.shape))

The cuts in the first map go from (7, 3) to (8, 4) and from (7, 7) to
(8, 6). ``basin.divider_cells`` gives the unique downstream flat indices.
Multiple cuts can share a divider.

Weights and permitted cuts
--------------------------

Suppose the western tributary takes twice as long to survey, and crews
can change over only at two road crossings. Use the same ``flow`` and
``branch`` as above.

.. code-block:: python

   hours = np.where(branch.labels > 0, 2, 1)
   crossings = np.zeros(flow.shape, dtype=bool)
   crossings[8, [4, 6]] = True
   plan = rd.min_max_partition_from_d8(
       flow, 2, weights=hours, divider_mask=crossings,
   )
   print(sorted(plan.partition_weights.tolist()))  # [64, 67]

A ``divider_mask`` selects **downstream cells** where a link may be cut.
A ``partition_mask`` selects **cells to include** in the problem. Both accept
a Boolean raster or a sequence of flat indices. Set ``divider_mask_mode``
or ``partition_mask_mode`` to ``"exclude"`` to reverse that mask.
For example, ``partition_mask=branch.labels > 0`` selects the gauge basin.

Every disconnected tree needs at least one part. With *r* trees and *e*
eligible links, choose *q* between *r* and *r + e*, inclusive. RichDEM
optimizes across all trees together.

Choosing an objective
---------------------

Replace ``min_max`` in the example names with any prefix below. The target
for deviations is the total selected weight divided by *q*.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Prefix
     - Goal
   * - ``min_max``
     - Minimize the heaviest assignment.
   * - ``max_min``
     - Maximize the lightest assignment.
   * - ``min_max_abs_dev``
     - Minimize the worst distance from the target.
   * - ``min_range``
     - Minimize the gap between heaviest and lightest.
   * - ``min_total_abs_dev``
     - Minimize the sum of absolute distances.
   * - ``min_sum_squared_dev``
     - Minimize the sum of squared distances.

Use finite, nonnegative weights. For rasters, integer units such as minutes
are often convenient. RichDEM scales binary fractions exactly and raises
``OverflowError`` if the scaled weights or total exceed uint64. The four
range and deviation objectives can require substantial time and memory
for large scaled weights or many parts.

.. _partitioning-functions:

Available functions
-------------------

All six objectives are available for each of the following input types. The
names below are the public Python functions.

D8 raster (``richdem``)
~~~~~~~~~~~~~~~~~~~~~~~

* ``richdem.min_max_partition_from_d8``
* ``richdem.max_min_partition_from_d8``
* ``richdem.min_max_abs_dev_partition_from_d8``
* ``richdem.min_range_partition_from_d8``
* ``richdem.min_total_abs_dev_partition_from_d8``
* ``richdem.min_sum_squared_dev_partition_from_d8``

NetworkX tree (``richdem.networkx``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``richdem.networkx.min_max_tree_partition``
* ``richdem.networkx.max_min_tree_partition``
* ``richdem.networkx.min_max_abs_dev_tree_partition``
* ``richdem.networkx.min_range_tree_partition``
* ``richdem.networkx.min_total_abs_dev_tree_partition``
* ``richdem.networkx.min_sum_squared_dev_tree_partition``

NetworkX forest (``richdem.networkx``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``richdem.networkx.min_max_forest_partition``
* ``richdem.networkx.max_min_forest_partition``
* ``richdem.networkx.min_max_abs_dev_forest_partition``
* ``richdem.networkx.min_range_forest_partition``
* ``richdem.networkx.min_total_abs_dev_forest_partition``
* ``richdem.networkx.min_sum_squared_dev_forest_partition``

In C++, all 18 function names above are available in the ``richdem::``
namespace (for example, ``richdem::min_range_tree_partition``), through
``<richdem/partitioning/partitioning.hpp>``. See :doc:`cpp_api` for C++
argument conventions and :doc:`python_api` for Python signatures.

NetworkX trees and forests
--------------------------

Install ``richdem[graph]`` for the optional graph functions. The raster
functions work without NetworkX. In this example each node is a work site.
Three sites have extra work. How much does that change the busiest crew's
assignment?

.. literalinclude:: plots/partition_tree.py
   :language: python
   :end-before: # Draw the trees

.. plot:: plots/partition_tree.py
   :width: 100%
   :alt: Two partitions of the same 15-site tree. Accounting for work at each site reduces the largest load from 16 to 10.

Numbers are site loads. Dashed red edges separate crews. Balancing by
site count leaves one crew with 16 units of work. Balancing by load brings
the peak down to 10. Missing node attributes count as one.

Use ``_tree_partition`` for a connected tree or ``_forest_partition`` for
one or more trees. Both return a list of node sets. For example, adding a
disconnected two-site island requires at least one crew on the island.

.. code-block:: python

   forest = nx.disjoint_union(tree, nx.path_graph(2))
   crews = rdn.min_max_forest_partition(forest, 4, node_weight="load")

Graph inputs must be simple and undirected. Use node IDs for
``partition_mask`` and pairs of adjacent nodes for ``divider_mask``.
Min-max and max-min also accept ``edge_weight`` instead of ``node_weight``.
Only edges retained within a part contribute to its edge weight.

See the :doc:`python_api` for the full signatures and the
:doc:`cpp_api` for the C++20 header.
