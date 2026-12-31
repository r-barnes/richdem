# Tree and flow-forest partitioning (draft design)

## Public interfaces

Keep the NetworkX-compatible graph entry points in `richdem.networkx`.
Keep raster functions in the existing top-level RichDEM namespace. No
monkey-patching or mandatory NetworkX dependency for native raster functions.

| Objective | NetworkX tree | NetworkX forest | RichDEM D8 raster |
|---|---|---|---|
| Minimize maximum | `min_max_tree_partition` | `min_max_forest_partition` | `min_max_partition_from_d8` |
| Maximize minimum | `max_min_tree_partition` | `max_min_forest_partition` | `max_min_partition_from_d8` |
| Minimize maximum absolute deviation | `min_max_absolute_deviation_tree_partition` | `min_max_absolute_deviation_forest_partition` | `min_max_absolute_deviation_partition_from_d8` |
| Minimize range | `min_range_tree_partition` | `min_range_forest_partition` | `min_range_partition_from_d8` |
| Minimize total absolute deviation | `min_total_absolute_deviation_tree_partition` | `min_total_absolute_deviation_forest_partition` | `min_total_absolute_deviation_partition_from_d8` |
| Minimize sum of squared deviations | `min_sum_squared_deviation_tree_partition` | `min_sum_squared_deviation_forest_partition` | `min_sum_squared_deviation_partition_from_d8` |

The graph APIs mirror the NetworkX PRs, including signatures, connected
frozenset return values, validation, node attributes (missing values default
to 1), and sorting by component weight (ascending for max-min, descending
otherwise). The first two tree functions have `edge_weight=None` in addition
to `node_weight=None`; at most one may be set. The other four initially use
node weights only. Keep the tree contract strict; forest-specific functions
accept disconnected acyclic undirected graphs. Start forest APIs with node
weights; edge weights for min-max/max-min can follow.

Dependencies are layered: native RichDEM remains NumPy-only on the Python
side; using the graph namespace requires NetworkX. Use the fork's general
algorithms as the canonical implementation and reference until upstream
availability is resolved. The supported fork branches are:

- `r-barnes/networkx:claude/serene-mendel-4cbkx1` (PR #1)
- `r-barnes/networkx:feature/tree-equipartition` (PR #3, includes #1)

Packaging and the policy for a stable vendored fallback are intentionally
not implemented by the correctness-test PR.

## Raster signatures

All six D8 functions follow the same signature, for example:

```python
rd.min_max_partition_from_d8(
    flowdirs, q, nodata=None, weights=None, *, accumulate=False, mask=None
) -> PartitionResult
```

Automatic algorithm selection is internal. All implementations of an objective
must achieve its optimum, but may choose different optimal cuts and labels.
The default is exact. No silent approximation, tiling, graph conversion, or
precision loss.

- Directions use existing RichDEM codes 0--8. A no-flow cell, a direction
  leading off-grid, or a direction leading into an excluded cell is an
  outlet of the induced forest. Excluded cells are NoData or false in
  the optional boolean mask. A watershed mask selects a single watershed;
  no flow may cross its boundary in the partition graph.
- Reject invalid directions, nonfinite unmasked directions and directed
  cycles. Do not repair elevations or flow directions.
- A forest with n valid cells and r drainage trees requires an integer
  q satisfying r <= q <= n. Reject empty inputs and infeasible counts.
  Optimize over exactly q connected parts across the entire forest; the
  algorithms allocate partition counts to watersheds globally, not equally
  or independently. The number of cut edges is q-r.
- `weights=None, accumulate=False`: unit cell counts.
- `weights=array, accumulate=False`: sum the supplied local cell weights.
- `weights=None, accumulate=True`: sum ordinary unit-source flow
  accumulation values over cells in each part.
- `weights=array, accumulate=True`: accumulate the supplied local sources
  in the original induced forest before making any cuts, then sum those
  accumulation values within each part.

The last two modes are not the same as basin area or recomputing accumulation
after cutting. They count a source once for each cell on its downstream
path, if that cell belongs to the part. A precomputed accumulation array can
also be passed as weights with accumulate=False. For a masked raster,
accumulation is computed within the mask. The initial exact native
correctness scope is nonnegative integer weights, including zeros, signed
and unsigned integer dtypes, and unit sources. Design the numeric
representation so exact rational/float support can be added; do not silently
cast large integers to float64. Ignore values in excluded cells. Exact
support and complexity for arbitrary real-valued weights remain an API
decision for later.

All deviations use the global mean W/q, where W is the sum of the selected
node weights across the entire induced forest. The range is largest minus
smallest part weight. Min-max and max-min use the largest and smallest part
weight respectively. For accumulation modes, W is the sum of pre-cut
accumulated cell weights, not the sum of local source weights.

## Result contract

A named `PartitionResult` exposes:

- `labels`: int32, same shape as flowdirs, positive contiguous labels 1..q,
  NoData/excluded cells -1, consistent with RichDEM watershed labels. Label
  numbering is not tied to optimality and is not compared between engines.
- `cut_edges`: integer array of shape (q-r, 2), each edge
  (upstream flat cell index, downstream flat cell index).
- `divider_cells`: unique downstream flat cell indices of cut edges.
  Two cuts can share one divider. Compute lazily from cut_edges if useful;
  no dense divider raster is necessary.
- `partition_weights`: vector in label order (index label-1). Exact integer
  values must not silently wrap or round.
- `objective_value`: actual objective in weight units, not an internal
  scaled penalty; integer or Fraction for integer inputs when necessary.
- `lower_bound`, `upper_bound`: numeric bounds on the optimum when available,
  or None. For exact solutions the objective itself certifies the attained
  optimum once correctness is established. Bounds retain their numerical
  meanings even for maximization. Report the original, not scaled, units.

All flat indices are row-major. Use uint32 when the raster fits; use a
wider index type if necessary. Metadata is O(q), not O(n) unless q is large.

## Hierarchy of correctness

1. Analytical solutions: extend the NetworkX PR's known-optimum suite
   to all six objectives. Use paths, stars, balanced and binomial trees,
   caterpillars, exactly balanced weighted blocks and multiple drainage
   trees. For accumulated paths use triangular prefix sums; for D8 stars
   the accumulated outlet and uncut leaves determine every possible mass.
   Include hand-enumerated nontrivial examples where different objectives
   have different optima. These tests cover larger inputs without a solver.
2. Independent exponential oracle: enumerate every set of q-r cut edges.
   Follow remaining child-to-parent links to find connected parts; compute
   each penalty exactly using integer/Fraction arithmetic. Accumulate by
   independently following every source's downstream path. Hand-check
   paths, stars, diagonal directions, multiple roots and cycles.
3. General graph API: compare all six objectives to the oracle on small
   weighted, unweighted, high-degree trees and forests. Retain the existing
   NetworkX fork regression suite for weight validation and edge weights.
4. Native D8 API: compare actual objective, component connectivity, labels,
   cut edges, dividers, weights and bounds to the same oracle. Vary unit,
   local, accumulated and weighted-accumulated cases. Cover integer values
   above 2^53, zero weights, masks, multiple outlets, NoData and invalid inputs.
5. Differential testing: generate larger flow forests and compare independent
   graph and native implementations wherever both are practical. Verify
   objective values rather than tie-dependent partition identity.
6. Performance: only after correctness, benchmark peak RSS and runtime on
   path, star/high-degree graph, branched trees, flow forests and realistic
   terrains. Scale raster tests through 1M, 10M, 100M and 1B cells. Record
   shape, weights, q, objective, and per-stage memory. Do not require slow
   scale benchmarks in ordinary correctness CI.

The initial tests mark a missing entry point as pending; once that named
entry point exists, its tests run normally (no blanket expected failure).
The test-only oracle must never be used as a production fallback. Avoid
comparing two implementations of the same recurrence as the sole evidence
of correctness.

## Memory and performance targets

Design for up to 1B cells with contiguous arrays, avoiding per-cell Python
objects or a materialized graph. A uint8 direction array costs 1 GB and an
int32 label array 4 GB at that scale. A uint32 traversal/index buffer costs
4 GB, an 8-bit indegree buffer 1 GB, uint64 accumulations cost 8 GB, and
another uint32 scratch buffer costs 4 GB. Reuse/release buffers early.
This illustrative 22 GB budget includes the input and label output, not
arbitrary user weights, O(q) metadata, or dynamic-programming state.
Aim at 16--32 GB for unit and ordinary integer inputs where feasible; it is
a design target, not a claim that every exact problem fits, especially for
large q or very large integer weights. Avoid unnecessary widened copies;
use checked wider or multiprecision arithmetic for scaled deviations and
squared objectives. A 64-bit accumulated weight can fit while an objective
intermediate overflows 64 or even 128 bits.

No assumption of bounded-degree D8 makes every exact objective strongly
polynomial. General rational maximum deviation is polynomial in input bit
length; the current exact range and additive algorithms are
pseudo-polynomial for integer weights. Unit accumulation and integer source
bounds give polynomial special cases but do not guarantee good constants.
Native algorithms should choose the fastest exact method appropriate to
weight domain, forest shape, q, and connectivity, without changing the API.

D4/D6, tiled execution, approximation, target-weight partitions, and
directed NetworkX flow-tree adapters are future extensions. The initial
correctness contract is intentionally D8 and arbitrary undirected graph
trees/forests.
