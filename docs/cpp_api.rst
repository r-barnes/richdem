RichDEM C++ Reference
=====================

Most RichDEM algorithms are available through a single header,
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

River and tree partitioning
---------------------------

The :doc:`partitioning` functions use a separate header and require C++20.
See :ref:`partitioning-functions` for all 18 public function names. In C++,
use the ``richdem::`` namespace for the raster, tree and forest functions.

.. code-block:: cpp

   #include <richdem/partitioning/partitioning.hpp>
   #include <cstdint>
   #include <vector>

   int main() {
       const std::vector<std::uint8_t> flow{5, 5, 5, 5, 0};
       // One row, five columns. Stop at flat index 3 and request labels.
       auto basin = richdem::min_max_partition_from_d8(
           flow, 1, 5, 2, {}, -1, {}, {}, true, 3);
       const std::vector<richdem::PartitionEdge> links{
           {{0, 1}}, {{1, 2}}, {{2, 3}}};
       auto tree = richdem::min_max_tree_partition(4, links, 2);
       return basin.labels[4] == -1 && tree.cut_edges.size() == 1 ? 0 : 1;
   }

After the part count, the raster arguments are weights, NoData,
partition mask, divider mask, label flag and optional flat root index.
The graph functions take the vertex count, undirected edge list and part
count, then optional weights, partition mask, divider mask and label flag.
Graph divider indices refer to positions in the edge list. Pass weights as
a ``std::span<const T>``. Multiply each returned partition weight by
:math:`2^{\mathrm{weight\_exponent}}` to recover its original units.
