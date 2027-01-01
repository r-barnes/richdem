Python Examples
=============================

Comparing filled vs. unfilled DEMs
--------------------------------------

.. code-block:: python

    import numpy as np
    import richdem as rd

    dem = np.load("mydem.npy")

    # Functions return new arrays. The original is never modified.
    filled = rd.fill_depressions(dem, nodata=-9999)

    # Display the difference. Do not plot cells where there was no difference.
    rd.show(filled - dem, ignore=[0])



Finding rivers
--------------------------------------

.. code-block:: python

    # Every cell must drain in order for flow to reach the edge of the DEM. Using
    # float64 ensures that there's enough precision to slope the filled areas.
    drained = rd.fill_depressions_epsilon(dem.astype("float64"), nodata=-9999)

    accum = rd.flow_accumulation(rd.flow_proportions_d8(drained, nodata=-9999))

    rivers = accum > 1000



Moving water across a landscape
--------------------------------------

Fill-Spill-Merge (see :doc:`depression_hierarchy`) moves water downhill until it reaches the ocean or fills
depressions.

.. literalinclude:: ../wrappers/pyrichdem/examples/fill_spill_merge.py
   :language: python
