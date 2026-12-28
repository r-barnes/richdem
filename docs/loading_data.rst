Loading and Saving Data
========================================================

RichDEM operates on arrays and doesn't care where they come from. Many libraries
can read rasters into arrays. One of these is `rasterio
<https://rasterio.readthedocs.io>`_, which can be used like so:

.. code-block:: python

    import rasterio
    import richdem as rd

    with rasterio.open("dem.tif") as src:
        dem     = src.read(1)
        nodata  = src.nodata
        profile = src.profile

    filled = rd.fill_depressions(dem, nodata=nodata)

    # The profile contains the georeferencing of the input
    with rasterio.open("filled.tif", "w", **profile) as dst:
        dst.write(filled, 1)

If the result is a different kind of quantity then its data type and NoData value
differ from those of the input:

.. code-block:: python

    accum = rd.flow_accumulation(rd.flow_proportions_d8(filled, nodata=nodata))

    profile.update(dtype=accum.dtype, nodata=float("nan"))
    with rasterio.open("accum.tif", "w", **profile) as dst:
        dst.write(accum, 1)

The :ref:`command-line tools <command-line-tools>` do all of this for you.

In C++, `richdem/io/raster.hpp` offers similar functionality using GDAL. See
:doc:`cpp_api`.
