RichDEM Python Reference
========================

.. automodule:: richdem

.. py:currentmodule:: richdem

.. contents::
   :local:
   :depth: 2

Depression filling
------------------

See :doc:`depression_filling` for examples.

.. autofunction:: fill_depressions

.. autofunction:: fill_depressions_epsilon

.. autofunction:: fill_small_depressions

.. autofunction:: has_depressions

Depression breaching
--------------------

See :doc:`depression_breaching` for examples.

.. autofunction:: breach_depressions

.. autofunction:: breach_depressions_selective

.. autofunction:: breach_depressions_constrained

Flat resolution and flow directions
-----------------------------------

See :doc:`flow_directions` for examples.

.. autofunction:: resolve_flats

.. autofunction:: flow_directions_d8

.. autofunction:: flow_directions_least_cost

.. autofunction:: d8_from_arcgis

Flow metrics
------------

See :doc:`flow_metrics` for examples.

.. autofunction:: flow_proportions_d4

.. autofunction:: flow_proportions_d8

.. autofunction:: flow_proportions_rho4

.. autofunction:: flow_proportions_rho8

.. autofunction:: flow_proportions_dinf

.. autofunction:: flow_proportions_quinn

.. autofunction:: flow_proportions_holmgren

.. autofunction:: flow_proportions_freeman

.. autofunction:: check_flow_proportions

Flow accumulation and watersheds
--------------------------------

See :doc:`flow_accumulation` for examples.

.. autofunction:: flow_accumulation

.. autofunction:: flow_accumulation_from_d8

.. autofunction:: watersheds

.. autofunction:: upslope_cells

.. autofunction:: upslope_cells_from_d8

Terrain attributes
------------------

See :doc:`terrain_attributes` for examples.

.. autofunction:: slope

.. autofunction:: aspect

.. autofunction:: curvature

.. autofunction:: planform_curvature

.. autofunction:: profile_curvature

.. autofunction:: minimum_curvature

.. autofunction:: maximum_curvature

.. autofunction:: surface_area

.. autofunction:: perimeter

Hydrologic indices
------------------

See :doc:`terrain_attributes` for examples.

.. autofunction:: topographic_wetness_index

.. autofunction:: stream_power_index

Terrain generation and visualization
------------------------------------

See :doc:`example_dems` for examples.

.. autofunction:: perlin_terrain

.. autofunction:: show

Depression hierarchies and Fill-Spill-Merge
-------------------------------------------

See :doc:`depression_hierarchy` for examples.

.. autofunction:: ocean_from_edge

.. autofunction:: depression_hierarchy

.. autofunction:: fill_spill_merge

.. autoclass:: DepressionHierarchy
   :members:

.. autoclass:: Depression
   :members:

.. autoclass:: Depressions
   :members:

.. autodata:: OCEAN

.. autodata:: NO_VALUE

D8 raster partitioning
----------------------

See :doc:`partitioning` for examples.

.. autofunction:: min_max_partition_from_d8

.. autofunction:: max_min_partition_from_d8

.. autofunction:: min_max_abs_dev_partition_from_d8

.. autofunction:: min_range_partition_from_d8

.. autofunction:: min_total_abs_dev_partition_from_d8

.. autofunction:: min_sum_squared_dev_partition_from_d8

.. autoclass:: PartitionResult
   :members:

NetworkX partitions
-------------------

These optional functions work with standard NetworkX trees and forests.
Install ``richdem[graph]`` and see :doc:`partitioning` for examples.

.. automodule:: richdem.networkx

.. py:currentmodule:: richdem.networkx

Connected trees
~~~~~~~~~~~~~~~

.. autofunction:: min_max_tree_partition

.. autofunction:: max_min_tree_partition

.. autofunction:: min_max_abs_dev_tree_partition

.. autofunction:: min_range_tree_partition

.. autofunction:: min_total_abs_dev_tree_partition

.. autofunction:: min_sum_squared_dev_tree_partition

Forests
~~~~~~~

.. autofunction:: min_max_forest_partition

.. autofunction:: max_min_forest_partition

.. autofunction:: min_max_abs_dev_forest_partition

.. autofunction:: min_range_forest_partition

.. autofunction:: min_total_abs_dev_forest_partition

.. autofunction:: min_sum_squared_dev_forest_partition

