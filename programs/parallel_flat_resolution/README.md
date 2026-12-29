Parallel D8 flow directions with flat resolution
================================================

Finds the D8 flow directions of a DEM, including those of flats. The DEM may be much
larger than memory: it's processed in tiles, using any number of processes.

    mpirun -n 4 parallel_flat_resolution.exe -w 1000 -h 1000 one @evict dem.tif output/%n.tif

The options are the same as for the other tiled programs. Use `--help` to list them.

Fill or breach depressions first. Flats which can't be drained are given a flow direction
of 0. NoData cells are given 255.

Algorithm
---------

The result is the same as that of `resolve_flats_flowdirs()`, which uses the algorithm of
Barnes (2014), no matter how the DEM is divided into tiles. Each tile is processed twice, no
matter how many tiles a flat covers. With `@evict`, this means that each tile is read twice. The slowest part, summarizing the
tile, is only done the first time.

`include/richdem/tiled/flat_resolution.hpp` and
`include/richdem/tiled/boundary_distances.hpp` explain how it works.

Choosing the size of tiles
--------------------------

Process 0 needs to hold a summary of every tile. Summaries are usually proportional
to the perimeters of tiles, so larger tiles are better. (They can be larger if flats are
interrupted many times where they meet the edge of a tile.) However, a tile which is covered by a flat
that isn't a rectangle, such as a lake with islands, temporarily needs up to about 650 bytes
per cell. These were measured using a DEM of 3000x3000 32-bit cells, all of which is a lake
with islands:

| Tile size | Summaries (bytes per cell of the DEM) | Peak memory per tile being processed |
|-----------|---------------------------------------|--------------------------------------|
| 250x250   | 1.05                                  | ~50 MB                               |
| 500x500   | 0.53                                  | ~180 MB                              |
| 1000x1000 | 0.27                                  | ~680 MB                              |

Such tiles are also the slowest: one of 1000x1000 cells takes about 6 s.
