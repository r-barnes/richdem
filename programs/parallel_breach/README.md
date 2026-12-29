Parallel depression breaching with limits
=========================================

Drains the depressions of a DEM by carving channels, optionally limiting how deep and how
long the channels can be. The DEM may be much larger than memory: it's processed in
tiles, using any number of processes.

    mpirun -n 4 parallel_breach.exe --max-depth 5 --max-length 100 --fill \
      -w 10000 -h 10000 one @evict dem.tif output/%n.tif

The options, other than those below, are the same as for the other tiled programs. Use
`--help` to list them.

* `--max-depth D`: Don't lower any cell by more than `D`.
* `--max-length L`: Don't lower more than `L` cells for each depression.
* `--all-or-nothing`: If the limits prevent a depression from being drained completely,
  leave it alone. Otherwise, it's drained to the lowest level that the limits permit.
* `--gradient G`: Make channels fall by at least `G` with each cell. This counts towards the
  limit on depth. `G` is rounded up slightly (by less than half) so that arithmetic is
  exact. Elevations must be floating-point, and precise enough: 32-bit elevations of up to
  8192 permit a gradient of 0.001, but higher ones don't.
* `--fill`: Fill what remains of depressions afterwards.

Without `--fill`, depressions which couldn't be drained remain. Without `--gradient`,
channels are flat. The gradient only applies to channels: areas which are flat to begin with,
or which are flat because they were filled, stay that way.

Channels have new elevations. It's an error if one of these is the same as NoData, so choose
a NoData value which is far from the terrain's elevations.

Algorithm
---------

The result is the same no matter how the DEM is divided into tiles. Each tile is
processed four times, or five with `--fill`, no matter how many tiles the channels cross.
With `@evict`, tiles are read again each time and earlier steps are repeated, so prefer
`@retain` or a path if there's space.

`include/richdem/tiled/drainage_tree.hpp` and
`include/richdem/tiled/breach_depressions.hpp` explain how it works.
