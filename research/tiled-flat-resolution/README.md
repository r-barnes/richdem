# Communication for tiled D8 flat resolution

Research notes for [PR 109](https://github.com/r-barnes/richdem/pull/109).
These are working proofs for review. The lower bounds concern exact answers
on worst-case masks. They give no prediction of typical DEM traffic.

| Question | Argument |
| --- | --- |
| What does the packed sweep count? | [Upper bound](sweep.md) |
| Can a single summary always fit in linear space? | [One and two uploads](two-round.md) |
| How can a secret lookup survive many tiles? | [Recursive matrices](recursive.md) |
| Can early broadcasts bypass the lookups? | [Round elimination](rounds.md) |
| Can D8 realize these matrices? | [Raster construction and final exponent](raster.md) |

## Model

Fix r. Each worker initially knows its tile and the public geometry. In each
round all workers upload simultaneously using the previous transcript.
Give everyone the entire transcript for free after each round. Any coordinator
reply based only on that transcript can be simulated locally. Outputs on
public observation tiles must be determined by the transcript. Count worst-case
upload bits, including message framing. Fixed budgets suffice for the proofs.
For variable lengths, a vector of lengths for O(r) workers over r rounds
costs O_r(log(C+2)) extra bits at total cost C. Equivalently use the
largest-class argument with the maximum message length at each step.

Assume exact deterministic computation, unlimited local memory and work,
and no other access to private input or intermediate files. A fixed-width
halo can be made public by extending straight leads before private turns.
The arguments do not cover bounded error or a growing round budget.
P is perimeter per tile. The number of tiles is constant for fixed r.
The lower bounds concern the family of terrain sizes constructed here.
A polynomial excess over P bits also excludes O(P) words of O(log P) bits.

## Reproduce from this directory

Use Python 3 with assertions enabled and a Linux C++17 compiler.

```sh
python3 recursive.py
python3 grid.py
g++ -std=c++17 -O3 two_round.cpp -o /tmp/two-round
for row in 1 2 3 4; do /tmp/two-round 2 42 "$row" || exit 1; done
g++ -std=c++17 -O3 ../../programs/parallel_flat_resolution/d8_sweep.cpp -o /tmp/sweep
/tmp/sweep 20 42 95 check
```

The recursive test checks small mixed branching factors, including the
two-level schedule (4,2). It does not allocate the asymptotic three-level
schedule. The grid test checks 136 terminal pairs on isolated grids.
The specialized two-round BFS uses a large bit mask and checks the neighbors
of probe samples. These checks do not run the production flat resolver.

## Review priorities

1. Audit the projection invariant in the [round argument](rounds.md),
   especially conditioning after simultaneous uploads.
2. Independently check the seam and junction arguments in [raster.md].
3. Exercise a stacked raster through RichDEM's actual edge detection and
   direction assignment. No end-to-end recursive raster test is included.
4. Improve scale factors and compare the empirical gap count with the
   entry bound. Keep the benchmark separate from MPI serialization.
