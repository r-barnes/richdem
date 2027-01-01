Testing Methodology
===================

RichDEM's algorithms are tested automatically on every change. There are two sets of
tests.

The **Python tests** (`wrappers/pyrichdem/tests`) verify the algorithms themselves by
way of the generic interface. Each algorithm is run on many small, randomly-generated
terrains. These include terrains with flat areas, with holes in the data, and with
only a single row or column of cells. The results are checked in several ways:

- **Comparison with a reference.** `reference.py` contains implementations which
  are slow, but simple enough to be verified by inspection. They use neither the
  code nor the approach of the algorithms they test. For example, depression-filling
  is compared against Planchon and Darboux (2002) and flow accumulation is compared
  against the solution of a system of linear equations.

- **Properties.** For example, there are no depressions after breaching, the
  proportions of a cell's flow add up to one, and Fill-Spill-Merge neither creates
  nor destroys water.

- **Analytic solutions.** For example, the slope and aspect of a plane are known.

- **Invariance.** Results can't depend on the data type, the memory layout, or the
  value used for *NoData*. Rotating the terrain rotates the results.
  `test_special_values.py` checks how each function treats NaN, infinity, and *NoData* for
  every data type.

The **C++ tests** (`tests/`) compare algorithms which should have identical results,
such as the many ways of filling depressions; compare the output of algorithms to
that of hand-crafted examples; and cover parts of RichDEM which aren't available from
Python, such as reading and writing rasters.

The **command-line apps** have tests in `apps/test_apps.py`.

Tiled Algorithms
================

`richdem/tiled/fill_depressions.hpp`, `richdem/tiled/flat_resolution.hpp`, and
`richdem/tiled/flow_accumulation.hpp` process DEMs which are divided into tiles.
Randomized tests in `tests/tiled_tests.cpp` and `tests/tiled_flat_tests.cpp` check that the results are identical to those of processing the whole DEM at once. They cover
tiles as small as one cell, *NoData* within tiles and across their edges, and missing
tiles.

`programs/test_programs.py` runs `parallel_priority_flood`, `parallel_d8_accum`,
`parallel_flat_resolution`, and `parallel_breach` using
MPI and checks their output against independent implementations.
