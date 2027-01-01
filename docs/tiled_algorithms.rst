Tiled Algorithms
================

RichDEM's tiled algorithms process rasters which may be much larger than the
available RAM. They can run on a single computer (even with one process) or
across many computers using MPI.

The algorithms divide a raster into rectangular tiles. Each process summarizes
its own tiles; process 0 solves the interactions between them, then distributes
the results back to the processes which finish their tiles. Some algorithms
repeat the summarize/solve steps. This takes a fixed number of passes
independent of how many tiles a depression, flat or flow path crosses, rather
than processing tiles independently and introducing artificial boundaries.
Only the summaries and solutions, not the full rasters, need to be exchanged.

Available algorithms
--------------------

.. list-table::
   :header-rows: 1
   :widths: 40 40 20

   * - Program
     - Operation
     - Input
   * - `parallel_pf.exe`
     - Complete :doc:`depression filling <depression_filling>` (D8)
     - DEM
   * - `parallel_breach.exe`
     - Complete, selective or constrained :doc:`depression breaching <depression_breaching>` (D8)
     - DEM
   * - `parallel_flat_resolution.exe`
     - D8 :doc:`flow directions with flat resolution <flat_resolution>`
     - Filled or breached DEM
   * - `parallel_d8_accum.exe`
     - Unweighted D8 :doc:`flow accumulation <flow_accumulation>`
     - D8 flow directions

Filling, flat resolution and accumulation have two tile-processing stages.
Breaching has four, or five when filling the remaining depressions.

Building the programs
---------------------

The tiled programs are C++ command-line tools, not the `rd_*` tools supplied
by the Python package. Build RichDEM from source with GDAL and MPI. For example,
on Debian or Ubuntu, from the repository root:

.. code-block:: bash

    sudo apt install cmake g++ libgdal-dev libopenmpi-dev openmpi-bin
    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build -j 4 --target parallel_pf.exe parallel_breach.exe \
        parallel_flat_resolution.exe parallel_d8_accum.exe

The examples below assume that the executables in the corresponding
`build/programs/parallel_*/` directories are on your PATH.

Running the programs
--------------------

All four share the same command-line syntax:

.. code-block:: text

    mpirun -n PROCESSES PROGRAM [OPTIONS] one RETENTION INPUT OUTPUT
    mpirun -n PROCESSES PROGRAM [OPTIONS] many RETENTION INPUT OUTPUT

Use `mpirun -n 1` for one process, or increase the count to distribute the
tiles among multiple processes, locally or on an MPI cluster. Use
`PROGRAM --help` to list the options of a particular executable.

Single-file input
~~~~~~~~~~~~~~~~~

Use `one` to divide a single GDAL-readable raster into tiles automatically:

.. code-block:: bash

    mkdir -p filled
    mpirun -n 4 parallel_pf.exe -w 1000 -h 1000 one @evict \
        dem.tif filled/%n.tif

The options `-w` (`--bwidth`) and `-h` (`--bheight`) set the tile width
and height in cells. A dimension omitted or set to -1 uses the full raster
dimension. Tiles on the right or bottom may be smaller.

The output is one raster per tile, such as `filled/0_0.tif` and
`filled/1_0.tif`, plus a layout file, `filled/layout.layout`.

Already-tiled input
~~~~~~~~~~~~~~~~~~~

Use `many` when the raster is already divided into files. Create a text layout
file (e.g. `dem.layout`) listing the tiles in spatial order. For example:

.. code-block:: text

    northwest.tif,northeast.tif
    southwest.tif,southeast.tif

Filenames are relative to the layout file. Tiles must not overlap and must have
the same data type. Tiles in a row must have the same height, and tiles in a
column the same width. A blank entry indicates a missing tile, treated as a
drainage outlet. Tile dimensions are determined by the files, so `-w` and
`-h` are ignored in this mode.

.. code-block:: bash

    mkdir -p breached
    mpirun -n 4 parallel_breach.exe many @evict \
        dem.layout breached/%f.tif

The output and any disk-retention prefix must include a single
placeholder:

* `%n`: zero-based tile coordinates, e.g. `2_3` (column 2, row 3).
  Available in both input modes.
* `%f`: the input tile's base filename without its extension, e.g.
  `northwest`. Only available in `many` mode. Use unique base filenames.

Create output and scratch directories beforehand; the programs do not create
them. The output layout file is named by replacing the placeholder with
`layout` and the extension with `.layout`; for example,
`breached/%f.tif` produces `breached/layout.layout`.

Memory and disk modes
---------------------

The retention argument controls what happens to tile data and intermediate
grids between processing stages.

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Retention
     - RAM and temporary disk
     - Behavior
   * - `@retain`
     - High RAM; no intermediate files
     - Keep intermediate grids in memory. Prefer when all of the intermediate
       data and working memory fit across the participating processes.
   * - `@evict`
     - Low RAM; no intermediate files
     - Discard tile grids between stages, reread inputs and recompute earlier
       steps as needed. Useful when both RAM and temporary disk are limited.
   * - A file prefix, e.g. `scratch/%n-`
     - Low RAM; additional temporary disk space
     - Save intermediate grids on disk and reload them instead of recomputing.
       Temporary files are deleted when read back.

For example, the following are three alternative ways to fill a single raster:

.. code-block:: bash

    mkdir -p retained evicted cached scratch
    mpirun -n 4 parallel_pf.exe -w 1000 -h 1000 one @retain \
        dem.tif retained/%n.tif
    mpirun -n 4 parallel_pf.exe -w 1000 -h 1000 one @evict \
        dem.tif evicted/%n.tif
    mpirun -n 4 parallel_pf.exe -w 1000 -h 1000 one 'scratch/%n-' \
        dem.tif cached/%n.tif

The choice changes storage and recomputation, not the algorithm's result.
`@retain` generally avoids the most work, whereas disk caching can be
especially useful for multi-stage breaching when retaining everything in RAM
is impractical. The relative speed of disk caching and eviction depends on
the algorithm, processor and storage performance. Flat resolution can reload
a tile without recomputing its summary, whereas breaching in eviction mode
repeats earlier steps.

If Boost.Iostreams is available when configuring CMake (install
`libboost-iostreams-dev` on Debian or Ubuntu), each program also has a
`_with_compression.exe` variant. For example, build the compressed filling
program with::

    cmake --build build --target parallel_pf_with_compression.exe

The compressed variant stores temporary disk-cache files compressed
with zlib, trading CPU time for less disk I/O and space. It has the same syntax
and retention modes; compression is relevant only with a disk prefix.

Even in the low-RAM modes, a process must have enough RAM to process a tile;
process 0 must also hold the summaries and solve the inter-tile problem.
Temporary disk space depends on the number, types and sizes of intermediate
grids, not just the input file size. Keep the retention prefix distinct from
the output and from prefixes used by other concurrent jobs.

Choosing tile dimensions
~~~~~~~~~~~~~~~~~~~~~~~~

Larger tiles generally reduce the total size of the tile boundaries, but
require more working memory per tile. Smaller tiles reduce individual tile
memory but increase the number of summaries, communication and solver
overhead. The shape of the terrain matters as well, especially for flat
resolution. Start with a tile size that fits comfortably in each process's
RAM, then adjust using the reported peak process memory and timings.
Remember that multiple MPI processes on the same machine share its RAM.

Example: DEM to flow accumulation
---------------------------------

First fill the depressions, or alternatively breach them. Next resolve flats
to get D8 flow directions, then use those directions (not the elevations) to
compute accumulation. The layout file generated by each program can be used
directly as the next program's input:

.. code-block:: bash

    mkdir -p filled flowdirs accum
    mpirun -n 4 parallel_pf.exe -w 1000 -h 1000 one @evict \
        dem.tif filled/%n.tif
    mpirun -n 4 parallel_flat_resolution.exe many @evict \
        filled/layout.layout flowdirs/%n.tif
    mpirun -n 4 parallel_d8_accum.exe many @evict \
        flowdirs/layout.layout accum/%n.tif

The flow-direction output uses RichDEM's D8 encoding: 1-8 for directions,
0 for no flow and 255 for NoData. Accumulation counts upstream cells,
including the cell itself. Multiply by cell area to obtain upstream area for
a raster with equal-area cells.

Alternatively, the first step can be replaced by constrained breaching with
limits, filling whatever depressions remain:

.. code-block:: bash

    mpirun -n 4 parallel_breach.exe --max-depth 5 --max-length 100 --fill \
        -w 1000 -h 1000 one @evict dem.tif filled/%n.tif

Use `--all-or-nothing` for selective rather than constrained breaching.
Omit the limits for complete breaching. Use `--gradient 0.001` to make
channels slope on a sufficiently precise floating-point DEM. See
:doc:`depression_breaching` for the meaning of these options. The tiled
breaching algorithm never raises pits and can choose different channels
than the non-tiled one.

C++ implementation
------------------

The tile-level algorithms are in `include/richdem/tiled/`:
`fill_depressions.hpp`, `breach_depressions.hpp`, `flat_resolution.hpp`
and `flow_accumulation.hpp`. The shared MPI driver in
`programs/tiled_program.hpp` handles tile I/O, retention and the exchange
of summaries and solutions. The `main.cpp` of each corresponding program
shows how to call its tile-level functions.
