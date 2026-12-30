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
interrupted many times where they meet the edge of a tile.) However, larger tiles take
longer per cell if they have large flats which aren't rectangles, such as lakes with
islands. These were measured using 32-bit DEMs, all of which are a lake with islands. The
time and memory are for summarizing one tile:

| Tile size | Summaries (bytes per cell of the DEM) | Time   | Memory |
|-----------|---------------------------------------|--------|--------|
| 250x250   | 0.93                                  | 0.04 s | 6 MB   |
| 500x500   | 0.47                                  | 0.2 s  | 12 MB  |
| 1000x1000 | 0.23                                  | 0.7 s  | 38 MB  |

Very large datasets
-------------------

The program hasn't been run on a dataset with trillions of cells. These are measurements of
summarizing single synthetic tiles of 16-bit cells:

| Tile                          | 3601x3601    | 10803x10803    |
|-------------------------------|--------------|----------------|
| Only has small flats          | 0.3 GB, 1 s  | 2.7 GB, 8 s    |
| 10% is sea with islands       | 0.3 GB, 2 s  | 2.6 GB, 27 s   |
| All of it is sea with islands | 0.3 GB, 20 s | 2.4 GB, 10 min |

Process 0 also needs memory to solve for the interactions between tiles. These are for
14,297 tiles, using copies of summaries of synthetic tiles. They don't include MPI's buffers:

| Tiles                                    | Summaries | Peak memory | Time to solve |
|------------------------------------------|-----------|-------------|---------------|
| 3601x3601, only small flats              | 1.8 GB    | 6 GB        | 30 s          |
| 3601x3601, 10% of each is sea            | 5 GB      | 14 GB       | 2 min         |
| 10803x10803, only small flats            | 6 GB      | 23 GB       | 2 min         |
| 10803x10803, 10% of each is sea          | 16 GB     | 39 GB       | 11 min        |

The first was measured using 14,400 tiles. The others were extrapolated from 400-1,600.

Research notes
--------------

The [communication proofs and reproducible checks](../../research/tiled-flat-resolution/README.md)
cover the standalone packed sweep, its gap-sensitive entry bound, and
worst-case communication for exact D8 flat resolution.
