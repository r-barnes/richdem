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

The **C++ tests** (`tests/`) compare algorithms which should have identical results,
such as the many ways of filling depressions; compare the output of algorithms to
that of hand-crafted examples; and cover parts of RichDEM which aren't available from
Python, such as reading and writing rasters.

The programs for very large datasets (`programs/`) are compiled by the automated
tests, but aren't run.


Known Problems
==============

- Constrained breaching doesn't reproduce a manually calculated example. See
  :doc:`depression_breaching`. A test for this is expected to fail.

- `parallel_priority_flood` treats *NoData* cells in the interior of a DEM as
  terrain, so it may overwrite them and overfill the surrounding area. The other
  depression-filling algorithms don't.
