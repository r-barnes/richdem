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
