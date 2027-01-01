2027-01-01 (3.0.0rc2)
=====================

This release replaces RichDEM's interface. Existing code will need to be changed.

Results which differ from those of previous versions:

* Depression-filling lets water drain into NoData cells in the interior of a DEM.
  Previously, such cells were given elevations and the terrain around them was
  raised.
* D∞ gave each of the two neighbours receiving flow the proportion meant for the other.
* D4 and Rho4 flow accumulation sent flow to the wrong neighbours.
* D8 sends flow to the neighbour with the steepest slope. Previously, it chose the lowest
  neighbour without accounting for diagonal neighbours being farther away.
* Holmgren weights neighbours by slope alone. Previously, slopes were multiplied by
  Quinn's contour lengths before being raised to the exponent.
* Holmgren, Freeman, Quinn, and Rho4 lost flow on very gentle slopes, such as those from
  epsilon filling.
* D8 flow accumulation from flow directions (`d8_flow_accum`) was sometimes wrong when
  using several threads.
* D8 flow directions (`d8_flow_directions`) ignored the NoData value, so water didn't
  drain into NoData unless its value was lower than the terrain.
* Fill-Spill-Merge mistook cells flowing into the first cell of the grid for pits.
* The depression hierarchy treats -0.0 as 0.0. Previously, cells at -0.0 beside cells at 0.0
  were taken out of order, which changed the depressions found.
* Flow metrics drain cells into neighbouring NoData cells, as flow directions do.
  Previously, flow metrics ignored such neighbours.
* D∞ and terrain attributes no longer lose small differences between large integers.
* Flow accumulation raises an error if flow goes in a loop, as do epsilon filling and
  flat resolution if elevations are too high to be raised.
* Terrain attributes use NaN for NoData. Flat cells have an aspect of -1.
* Files with 32-bit cells and a NoData value which isn't exactly representable, such as
  -9999.9, had their NoData cells treated as terrain if they were read as doubles.
* Flow accumulation raises an error if the weight of any cell with data is negative or NaN.
* Filling only small depressions measures each depression separately. Previously, those which
  shared an outlet were counted as one, and a depression might not be filled if it was the
  last to be found.
* Surface area is accurate for very steep terrain, which previously crashed the program, and
  for large integers.
* The stream power and topographic wetness indices use the specific catchment area, which is
  the upstream area divided by a cell's width. Previously, it was divided by a cell's area.
  The stream power index is no longer a logarithm. The wetness index raises slopes below
  0.001 to that value rather than adding it to every slope. NoData is NaN.
* Least-cost flow directions and watershed labels respect NoData, whatever its value.
* Accumulating flow in integers lost precision for accumulations above 2^24.
* `rd_no_data.exe` rejects values which the cells can't hold. Previously, it altered them: 300
  became 44 for 8-bit cells. `rd_hist.exe` and `rd_raster_display.exe` print 8-bit integers,
  fractions, and NaN properly. `rd_compare.exe` compares different types by value.
* Rho8 and Rho4 take a seed, which is 0 by default, and don't depend on the number of threads.

C++:

* A C++20 compiler and CMake 3.12 are required.
* Add `richdem/interface.hpp`, a generic interface which operates on flat arrays.
* Header names are lower case, such as `richdem/common/array2d.hpp`.
* Functions and methods have lower-case names with underscores, such as `read_raster()` and
  `is_no_data()`. Functions which modify an `Array2D` and share a name with one in
  `interface.hpp` end with `_in_place`, such as `fill_depressions_in_place()`.
* `Array3D` is gone. Flow proportions are flat arrays of `float`.
* `A2Array2D`, `TileRaster`, and `rd_merge_rasters_by_layout.exe` are gone. To merge tiles,
  use GDAL's `gdal_merge.py` or `gdalbuildvrt`.
* `programs/tiled_flat_resolution`, which didn't compile, has been replaced by
  `parallel_flat_resolution`.
* Code which nothing used is gone: `strahler.hpp`, `orlandini2003.hpp`, `seibert2007.hpp`,
  `garbrecht.hpp`, `d8_methods.hpp`, `dinf_methods.hpp`, `dinf_flowdirs.hpp`,
  `flat_resolution_dinf.hpp`, `communication_threads.hpp`, `iterators.hpp`, and
  `conversion.hpp`. Use `flow_accumulation_from_d8()` in place of `d8_flow_accum()`.
* The interface has gained `fill_small_depressions()`, `breach_depressions_selective()`,
  `flow_directions_d8()`, `surface_area()`, and `perimeter()`. They're available in Python too.
* `flow_directions_least_cost()` and `watersheds()` replace
  `priority_flood_flowdirs_barnes2014()` and `priority_flood_watersheds_barnes2014()`.
  `topographic_wetness_index()` and `stream_power_index()` replace `ta_cti()` and `ta_spi()`.
  All four are available in Python and as command-line tools.
* `upslope_cells()` and `upslope_cells_from_d8()` find the cells from which water reaches a
  set of targets. They're available in Python and as `rd_upslope_cells`. Thanks to feefladder
  for proposing this and for the original implementation (#53).
* `Array2D` has lost its functions for printing and for copying rows and columns. Surface area
  and perimeter no longer print messages.
* The command-line apps use the interface, except for `rd_depression_hierarchy.exe` and
  `rd_fill_spill_merge.exe`. They report errors, including non-finite elevations which
  aren't marked as NoData, instead of crashing or claiming success. Curvatures require
  square cells.
* `minimum_curvature()` and `maximum_curvature()` are new. They're available in Python and as
  command-line tools too.
* River networks and trees can be divided into connected parts of similar weight, by any of six
  measures. In C++, see `richdem/partitioning/partitioning.hpp`. In Python, see
  `min_max_partition_from_d8()` and, for graphs, `richdem.networkx`.
* Terrain attributes, surface area, and perimeter no longer copy the DEM, and filling
  floating-point DEMs uses less memory.
* Tiled flow accumulation no longer slows down when many paths from other tiles join.
* Every app has `--help`. Choices and limits are named options: `--method`, `--exponent`, and
  `--seed` for `rd_flow_accumulation.exe`; `--attrib` and `--zscale` for
  `rd_terrain_attribute.exe`; `--zscale` for `rd_surface_area.exe`; `--max-size` for
  `rd_fill_depressions.exe`; `--max-length` and `--max-depth` for
  `rd_breach_depressions.exe`; and `--flipH` and `--flipV` for `rd_raster_display.exe`.
* Apps have the same names, options, and results as the Python package's command-line tools:

  | Old                         | New                         |
  |-----------------------------|-----------------------------|
  | `rd_depressions_flood.exe`  | `rd_fill_depressions.exe`   |
  | `rd_depressions_breach.exe` | `rd_breach_depressions.exe` |
  | `rd_terrain_property.exe`   | `rd_terrain_attribute.exe`  |

* `rd_flow_accumulation.exe` counts cells, as the library and Python do. Previously, it
  multiplied this by the area of a cell.
* `rd_compare.exe` fails if the rasters differ and summarizes the differences.
* CLI11 is updated to 2.6.2.
* `rd_loop_check.exe` detects loops. Previously, it reported any path longer than the
  width of the grid.
* `fa_d8()` and the other `fa_` functions are gone. Use `flow_proportions_d8()` and the like
  followed by `flow_accumulation()`. `pit_mask()`, `ta_slope_percentage()`,
  `ta_slope_degrees()`, and `ta_slope_radians()` are gone too.
* `rd_flow_accumulation.exe` no longer lists algorithms 7-9, which were disabled. They wrote
  an output without any flow accumulated. Unrecognised algorithms are now an error.
* `Array2D` no longer holds filenames, projections, geotransforms, or other
  metadata. Use `Raster`, `read_raster`, and `write_raster` from
  `richdem/io/raster.hpp` instead.
* The dimensions of `Array2D`, `RasterFileInfo`, `RasterWindow`, and `TileSize` are `int64_t`.
  Making an `Array2D` whose dimensions are negative or too large throws
  `std::invalid_argument`. Previously, this was only checked in debug builds.
* `richdem/common/random.hpp` is gone, along with `seed_rand()`, `uniform_rand_int()`, and the
  like. The first thread ignored its seed. Use `<random>` instead.
* `Array2D::xy_t` and `Array2D::i_t` are gone. Use `int64_t` for coordinates and `uint32_t`
  for the addresses of cells.
* NoData is optional and can be NaN.
* Functions which depend on the size of a cell take a `CellSize`.
* Each flow metric has one name. `FM_OCallaghan`, `FM_FairfieldLeymarie`, `FM_Tarboton`,
  and the matching `FA_` functions are gone. Use `fm_d8`, `fm_d4`, `fm_rho8`, `fm_rho4`,
  and `fm_dinfinity`.
* `flow_accumulation_from_d8` takes flat arrays and accumulates flow into edge cells.
* `Lindsay2016()` and its modes are gone. Use `complete_breaching_lindsay2016()`,
  `selective_breaching_lindsay2016()`, or `constrained_breaching_lindsay2016()`, followed by
  `fill_depressions_in_place()` or `fill_depressions_epsilon_in_place()` if need be.
  `rd_breach_depressions.exe` takes new arguments.
* Constrained breaching respects its limits. Previously, channels were dug deeper than the
  limit and limits on length were ignored. Each depression is now drained to the lowest
  level which the limits permit.
* Breaching functions take an optional `gradient`, which is how far channels fall with each
  cell. It's zero by default. This replaces `eps_gradients`. Pits aren't raised if there's a
  gradient, so only areas which were already flat stay flat.
* Functions which make new elevations, such as those for breaching, epsilon filling, and
  resolving flats, raise an error if one of these is the same as NoData.
* Selective breaching never lowers a cell by more than its depth limit. Previously, it could
  if several channels passed through the cell.
* `barnes_flat_resolution_d8()` is gone. Use `resolve_flats_flowdirs()`.
* The version is only defined in `richdem/common/version.hpp`.

Python:

* Functions accept and return NumPy arrays. `rdarray` and `rd3array` are gone.
* `LoadGDAL` and `SaveGDAL` are gone. Use a library such as rasterio.
* Functions have new names:

  | Old                          | New                                  |
  |------------------------------|--------------------------------------|
  | `FillDepressions`            | `fill_depressions[_epsilon]`         |
  | `BreachDepressions`          | `breach_depressions`                 |
  | `ResolveFlats`               | `resolve_flats`                      |
  | `FlowProportions`            | `flow_proportions_d8`, etc.          |
  | `FlowAccumFromProps`         | `flow_accumulation`                  |
  | `TerrainAttribute`           | `slope`, `aspect`, `curvature`, etc. |
  | `get_depression_hierarchy`   | `depression_hierarchy`               |
  | `generate_perlin_terrain`    | `perlin_terrain`                     |
  | `rdShow`                     | `show`                               |

* Each flow metric has its own function which takes only the arguments it uses.
  `FlowAccumulation(dem, 'D8')` is now `flow_accumulation(flow_proportions_d8(dem))`.
* `slope` returns rise over run. Use NumPy to convert it to degrees or percentages.
  Terrain attributes don't have a `zscale`: multiply slopes and curvatures instead.
* Python 3.12 or later is required.
* Wheels are published to PyPI for Linux, macOS, and Windows.
* `rd_depression_filling` is now `rd_fill_depressions`. It can fill only small depressions and
  `rd_breach_depressions` can limit the size of channels.
* `rd_compare` displays the number of cells which differ, and no longer displays the least
  difference.
* The command-line tools require rasterio: `pip install 'richdem[cli]'`.
* `rd_breach_depressions` saves its result. Previously, it saved its input.

Tiled programs:

* Add `parallel_breach`, which breaches depressions using channels of limited length and
  depth. Channels can be made to slope so that they don't need flat resolution. See `richdem/tiled/breach_depressions.hpp`.
* Add `parallel_flat_resolution`, which finds D8 flow directions, including those of flats.
  Each tile is processed twice no matter how many tiles a flat covers. See
  `richdem/tiled/flat_resolution.hpp`.
* `parallel_priority_flood` drains water into NoData cells in the interior of a DEM.
  Previously, it filled them and the surrounding area.
* `parallel_priority_flood` accepts tiles of any size.
* Fix a buffer overflow which made both programs crash or hang at random when using more
  than two processes.
* `parallel_d8_accum` no longer crashes if a tile is one cell high, supports tiles whose
  perimeters are longer than 65,532 cells, and detects loops which span tiles.
* `parallel_pf` and `parallel_d8_accum` share one driver, `programs/tiled_program.hpp`.
  They run with any number of processes, including one, and process 0 shares the work.
  If one process fails, all of them stop.
* `parallel_pf` writes a layout file of its output in `one` mode, as in `many` mode.
* Tiles listed in a layout file must all have the same data type. Previously, tiles were
  converted to the type of the first one.
* The `_with_compression` programs compress intermediate results. Previously, they didn't.
* Intermediate files are deleted after use.
* The algorithms are available, without MPI or I/O, from
  `richdem/tiled/fill_depressions.hpp` and `richdem/tiled/flow_accumulation.hpp`.

2022-02-11 (2.3.1)
==================

Fix pyrichdem to import all cpp source files correctly
Clean up pyrichdem setup.py
Add .log files to .gitignore

2022-02-09 (2.3.0)
==================

Drop PyBind11 in favour of using pypi's version
Update to doctest v2.4.8

2018-07-13 (2.2.9)
==================

Changed `isnan()` logic in `grid_cell.hpp` to facilitate MSVC compilation.


2018-06-21 (2.2.8)
==================

Release for Zenodo DOI.


2018-06-03 (2.2.7)
==================

Fixes some compilation issues for Windows caused by MSVC not having M_PI by default.


2018-06-02 (2.2.6)
==================

Fixes some compilation issues for Windows.


2018-05-31 (2.2.5)
==================

Travis-CI deployment to Github works.


2018-05-31 (2.2.0)
==================

Includes D4 flow routing, depression filling, and depression breaching
Uses `chrono` for timing instead of `sys/time.h`
Includes Windows compatibility improvements
