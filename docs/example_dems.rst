Example DEMs
================================

Beauford Watershed, Minnesota, USA is frqeuently used as an example dataset.

.. plot::
    :width: 800pt
    :include-source:

    import richdem as rd
    import numpy as np

    beau = np.load('imgs/beauford.npz')['beauford']
    
    rd.show(beau, nodata=-9999, ignore=[0], axes=False, cmap='jet', figsize=(8,5.5))

Random terrain is useful for testing. `perlin_terrain()` generates a square of it, with
elevations between 0 and 1. The same seed always gives the same terrain:

.. plot::
    :width: 800pt
    :include-source:

    import richdem as rd

    terrain = rd.perlin_terrain(300, seed=42)
    rd.show(terrain, axes=False, cmap='jet', figsize=(8,5.5))
