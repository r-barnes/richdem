RichDEM C++ Reference
=====================

RichDEM's algorithms are available through a single header,
`richdem/interface.hpp`. This is the interface which the Python package uses and
which RichDEM's tests verify. Prefer it to the templates elsewhere in RichDEM, which
are implementation details and may change.

.. doxygenfile:: interface.hpp
   :project: richdem


Reading and Writing Rasters
---------------------------

If RichDEM was compiled with GDAL then `richdem/io/raster.hpp` can be used to read
rasters and to write results with the metadata of the raster they came from.

.. doxygenstruct:: richdem::RasterMetadata
   :members:

.. doxygenstruct:: richdem::Raster
   :members:

.. doxygenstruct:: richdem::RasterFileInfo
   :members:

.. doxygenfunction:: richdem::read_raster_info

.. doxygenfunction:: richdem::read_raster

.. doxygenfunction:: richdem::write_raster
