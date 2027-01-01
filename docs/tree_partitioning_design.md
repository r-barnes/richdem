# Tree and flow-forest partitioning (draft design)

## Public interfaces

Keep the NetworkX-compatible graph entry points in `richdem.networkx`.
Keep raster functions in the existing top-level RichDEM namespace. No
monkey-patching or mandatory NetworkX dependency for native raster functions.

| Objective | NetworkX tree | NetworkX forest | RichDEM D8 raster |
|---|---|---|---|
| Minimize maximum | `min_max_tree_partition` | `min_max_forest_partition` | `min_max_partition_from_d8` |
| Maximize minimum | `max_min_tree_partition` | `max_min_forest_partition` | `max_min_partition_from_d8` |
| Minimize maximum absolute deviation | `min_max_abs_dev_tree_partition` | `min_max_abs_dev_forest_partition` | `min_max_abs_dev_partition_from_d8` |
| Minimize range | `min_range_tree_partition` | `min_range_forest_partition` | `min_range_partition_from_d8` |
| Minimize total absolute deviation | `min_total_abs_dev_tree_partition` | `min_total_abs_dev_forest_partition` | `min_total_abs_dev_partition_from_d8` |
| Minimize sum of squared deviations | `min_sum_squared_dev_tree_partition` | `min_sum_squared_dev_forest_partition` | `min_sum_squared_dev_partition_from_d8` |

The graph APIs mirror the NetworkX PRs, including signatures, connected
frozenset return values, validation, node attributes (missing values default
to 1), and sorting by component weight (ascending for max-min, descending
otherwise). The first two tree functions have `edge_weight=None` in addition
to `node_weight=None`; at most one may be set. The other four initially use
node weights only. Keep the tree contract strict; forest-specific functions
accept disconnected acyclic undirected graphs. Both reject directed graphs
and multigraphs, including directed flow trees: the flow orientation is an
internal representation for the raster API, not an alternative graph input.
Forest APIs also support edge weights for min-max/max-min. RichDEM graph
functions add keyword-only reversible restrictions
without changing the existing unrestricted NetworkX-compatible interface.

### NetworkX masks

All graph objectives accept the same independent mask modes as the raster
entry points. For example:

```python
richdem.networkx.min_max_tree_partition(
    T, q, node_weight="weight",
    partition_mask=excluded_nodes, partition_mask_mode="exclude",
    divider_mask=permitted_edges, divider_mask_mode="include",
)
```

- `partition_mask` is a collection of arbitrary graph node labels.
  The selected nodes induce the domain; excluded nodes and their incident
  edges are absent from the partition problem.
- `divider_mask` is a collection of two-endpoint graph edges (not
  downstream vertices, because graph input is undirected). The edges
  (u, v) and (v, u) designate the same edge. Treat labels as hashable,
  without assuming numeric IDs or a sortable label type. An unselected
  divider edge must be kept, not deleted.
- Both modes are "include" by default or "exclude"; None means
  unrestricted regardless of mode. Empty inclusion selects nothing;
  empty exclusion selects everything. Duplicate nodes and edges are
  idempotent. A listed edge outside the selected domain has no effect
  provided it is an edge of the original graph. Raise NetworkXError for
  unknown node labels, nonexistent/malformed edges, invalid modes and
  infeasible q. Do not modify the caller's graph or masks.
- The input to the tree API must be a tree and its induced domain must
  remain a nonempty tree; if excluding vertices creates multiple trees,
  call the corresponding forest API. The forest API accepts a nonempty
  undirected forest, including a single tree. If the induced domain has
  r trees and e eligible edges, exactly q parts are feasible for
  r <= q <= r+e. Optimize globally, returning the original node labels.
- The unrestricted API retains existing NetworkX weight and return
  conventions. Node-weighted restrictions admit exact mandatory-edge
  contraction, as described below. For edge-weighted min-max/max-min,
  contracted internal edges contribute fixed part weight, while
  eligible edges contribute weight only if kept. The quotient may need
  both node and edge masses internally; do not discard either or call
  the unmodified public node-only/edge-only solver on a lossy quotient.
  The edge-weighted restriction is a separate correctness requirement.

The raster API works independently of NetworkX. For the graph API, install
`richdem[graph]` or add standard NetworkX to an existing installation.
RichDEM bundles the partitioning functions from r-barnes/networkx in
`richdem._tree_partition` until upstream equivalents are available. The
module records the source revision and does not register NetworkX dispatchers.

## Raster inputs and long solves

Pass ordinary arrays for directions, weights and both masks. The API rejects
NumPy masked arrays because converting them to arrays silently drops their
masks. Use `partition_mask` to exclude cells explicitly.

The four deviation and range objectives can require substantially more
time and memory than min-max and max-min. In particular, the total absolute
and squared deviation solvers may retain many distinct attainable weights
for each part count. Large scaled weights and many parts can make even
a small raster expensive. The native Python binding releases the GIL and
periodically checks for signals in traversal, search and dynamic programming
loops. Ctrl-C on the main Python thread can interrupt a solve. Cancellation
is cooperative and can be delayed during allocation or sorting.

## Raster signatures

All six D8 functions follow the same signature, for example:

```python
rd.min_max_partition_from_d8(
    flowdirs, q, nodata=None, weights=None, *,
    partition_mask=None, partition_mask_mode="include",
    divider_mask=None, divider_mask_mode="include",
    return_labels=False, root=None,
) -> PartitionResult
```

To partition just the river system draining to one cell, use

```python
result = rd.min_range_partition_from_d8(
    flowdirs, 4, root=(row, col), return_labels=True
)
```

Give a zero-based (row, column) sequence or 1-D integer array, or a
row-major flat index. The cell
must be in bounds, selected and valid. It becomes the outlet even if it
normally drains farther downstream. The walk follows incoming D8 links
and stops at NoData and excluded cells. Divider masks restrict cuts only.
Weights and part counts apply to this upstream tree, including the root.
Cut indices retain their original raster coordinates and labels outside
the tree are -1. Omitting `root` selects the whole eligible forest.

With a root, only the root itself is checked for an invalid direction code.
An invalid direction elsewhere cannot point to the current cell, so the
walk silently omits that cell and any contributors behind it. For example,
with directions `[[5, 77, 5, 0]]` and `root=3`, only cells 2 and 3 are
included. Without a root, code 77 raises an error.

The rooted traversal examines the eight neighbors of each reached cell.
Direction conversion, masks and some work arrays can still require
raster-sized storage. Each C++ D8 overload accepts a trailing flat root
index after the label flag, for example

```cpp
richdem::min_max_partition_from_d8(dirs, rows, cols, q, {}, -1, {}, {}, true, root_cell);
```

Automatic algorithm selection is internal. All implementations of an objective
must achieve its optimum, but may choose different optimal cuts and labels.
The default is exact. Identical optimal objective values are sufficient;
engines need not select identical cuts or label numbers in tied cases.
No silent approximation, tiling, graph conversion, or precision loss.
Do not offer configurable time/memory limits or automatic best-effort
solutions in the initial API. If an exact implementation is unsupported
or cannot complete, report the error rather than imply optimality.

- Directions use existing RichDEM codes 0--8. A no-flow cell, a direction
  leading off-grid, or a direction leading into an excluded cell is an
  outlet of the induced forest. Excluded cells are NoData or are not
  selected by the optional `partition_mask` and its mode. The mask selects the domain eligible
  to belong to a partition. For example, this can select a single watershed;
  edges crossing the domain boundary are not in the partition graph.
  This is a domain mask, independent of `divider_mask`.
- `divider_mask=None` permits cuts on every internal flow edge. With a
  divider mask, an edge u -> v is eligible for cutting exactly when the
  downstream cell v is selected by the mask. A selected cell need not become
  a divider; if several upstream edges enter a selected cell, each may be
  cut independently. A nonselected divider cell remains in the domain, and
  its incoming flow edges must remain uncut. Markings outside the domain
  have no effect.
- Each mask can independently be a dense boolean array with the shape of
  flowdirs, or a sparse one-dimensional array/sequence of integer row-major
  flat cell indices. With its mode set to "include" (default), only marked
  cells are selected. With its mode set to "exclude", all cells except
  those marked are selected. None means unrestricted regardless of mode.
  Empty sparse inclusion selects no cells; empty sparse exclusion selects
  all cells. Duplicate and unsorted sparse indices are legal; reject
  negative or out-of-range indices, noninteger indices, incorrect dense
  shapes, and modes other than "include"/"exclude". Selection never
  overrides NoData. Do not mutate caller-provided masks or allocate
  dense complements. Sparse exclusions should remain sparse.
- Reject invalid directions, nonfinite unmasked directions and directed
  cycles in the selected domain. With a root, a cycle through that cell
  raises an error and unrelated cycles are ignored.
- A forest with n valid cells, r drainage trees and e eligible internal
  flow edges requires an integer q satisfying r <= q <= r+e <= n.
  With no divider mask, e=n-r and the upper limit is n.
  Reject empty inputs and infeasible counts. Optimize over exactly q
  connected parts across the entire forest; the algorithms allocate
  partition counts to watersheds globally, not equally or independently.
  The number of cut edges is q-r, not necessarily the number of unique
  downstream divider cells.
- `weights=None`: unit cell counts.
- `weights=array`: sum the supplied cell weights. The array may contain
  local source weights, precomputed ordinary flow accumulation, or precomputed
  weighted flow accumulation. The partitioner does not change these weights.
  Users normally compute accumulation themselves, e.g.
  `rd.flow_accumulation_from_d8(flowdirs, nodata=255)`.
  With a partition mask, upstream contributions from outside the domain are
  retained in supplied weights; compute accumulation on the restricted domain
  first if those contributions should be excluded.

The weight of a part is the sum of all its cell weights. When those weights
are accumulated values, a source is counted once for every cell on its
downstream path that belongs to the part. This is not basin area or flow
accumulation recomputed after cutting.

### Divider restrictions and algorithm reuse

All forbidden cut edges can be contracted before solving. The connected
components of the forbidden-edge subforest are mandatory groups, whose weights
are the sums of their original cells' weights. Contracting these groups yields
a forest with r+e vertices and r roots. The remaining e edges are precisely
the eligible original edges. There is a bijection between q-part partitions
of this quotient forest and feasible q-part partitions of the original
forest: keep every forbidden edge, and choose the same q-r remaining edges
to cut. Component weights are identical under this correspondence, so all
six objectives and their optimality bounds are preserved.

Contraction can therefore reuse the unmodified general NetworkX-compatible
tree/forest solvers, with the original eligible edges retained for reporting.
A native solver may instead enforce the mandatory merges during traversal
if that reduces memory. The RichDEM graph masks use the same contraction
for node-weighted cases; the underlying general NetworkX algorithms need no
mask-specific changes. Contraction can be done in linear time; the quotient
can be much smaller, but the output labels still cover all included cells.

A divider mask alone does not change the original node weights or W. If a
specialized solver requires accumulation structure or bounded degree,
certify its assumptions on the representation it actually solves, or prove
that it handles forbidden edges without contracting them. Contracting
forbidden edges can destroy superadditivity (e.g. a unit-accumulation path
with weights 1,2,3,4 becomes a path with weights 6,4 when the first three
nodes are merged); it can also increase the quotient's degree.

### Detecting accumulation structure

For any prevalidated directed acyclic single-receiver forest, a nonnegative
weight field is the accumulation of some nonnegative local source field
if and only if every included cell v satisfies

    w(v) >= sum(w(u) for u in immediate_upstream_cells(v)).

Necessity follows from accumulation's definition; sufficiency follows by
defining the source at v as the difference and inducting from headwaters.
Checking individual upstream weights against the downstream weight is not
sufficient at confluences. If a specialized solver needs ordinary unit-source
accumulation, additionally check that every difference is exactly one.
Masking can change the effective local sources, so certify the induced
forest rather than guessing from provenance.

For algorithms where certification opens a materially faster exact path,
perform this O(n) check automatically, preferably fused into validation,
using exact or conservative arithmetic with overflow checks. It must not
allocate a second full accumulation raster unnecessarily. Failure of
certification is not an input error: use the general exact algorithm.
Do not select an accumulation-only solver based merely on monotone
weights, dtype, or a tolerance. For ordinary unit weights use the simpler
unit-weight solver without extra certification. D8 provides the root and
orientation directly; scan its at-most-eight incoming neighbors per cell.
For an undirected NetworkX tree, if the specialized algorithm needs only a
rooted weight inequality (not the physical drainage direction), root at a
maximum-weight vertex and certify the resulting orientation. For a forest
do this separately per component. Certification concerns the actual
orientation supplied to the solver, not the weight attribute's name. Design the check so it is
only run when a specialized implementation actually benefits. Consider
integrated accumulation later only if benchmarks demonstrate a significant
runtime or memory benefit.

The initial exact native correctness scope is nonnegative integer weights,
including zeros and signed/unsigned integer dtypes, plus finite integer-valued
floating inputs interpreted as the exact represented integer (RichDEM's
existing accumulation API returns float64 even for ordinary unit sources).
Never silently cast large integer inputs to floats. Ignore values in excluded
cells. All six objectives explicitly target finite nonnegative floating-point
weights, including fractional values, for both graph and raster APIs. Integer
correctness comes first; floating-point support is a planned subsequent
implementation stage, not a restriction on the final API.

The exact mathematical target for floating-point inputs is their represented
binary rational values, not decimal values or a guessed source precision.
For example, exact dyadic scaling reduces finite binary weights to integers;
the range and additive exact algorithms may become expensive as the scaled
total grows. Alternative exact methods and certified comparisons can be
chosen automatically. Preserve exactness whenever possible and never label
a rounded/heuristic result as an established optimum. No resource-limit API
or silent fallback to approximation is planned. The accumulation certification must not claim the original source
weights before floating-point rounding are known.

All deviations use the global mean W/q, where W is the sum of the selected
node weights across the entire induced forest. The range is largest minus
smallest part weight. Min-max and max-min use the largest and smallest part
weight respectively. For accumulation modes, W is the sum of pre-cut
accumulated cell weights, not the sum of local source weights.

## Result contract

A named `PartitionResult` exposes:

- `labels`: int32, same shape as flowdirs, positive contiguous labels 1..q,
  NoData/excluded cells -1, consistent with RichDEM watershed labels. By default,
  this field is None and no label array is allocated; set `return_labels=True`
  to request labels. Label
  numbering is not tied to optimality and is not compared between engines.
- `cut_edges`: integer array of shape (q-r, 2), each edge
  (upstream flat cell index, downstream flat cell index).
- `divider_cells`: unique downstream flat cell indices of cut edges.
  Two cuts can share one divider. Compute lazily from cut_edges if useful;
  no dense divider raster is necessary.
- `partition_weights`: NumPy array in label order (index label-1). Integer
  masses use uint64 when they fit. Fractional scaling and larger values
  use object arrays of exact Fractions or Python integers.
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
   bundled tree solver regression suite for weight validation and edge weights.
4. Native D8 API: compare actual objective, component connectivity, labels,
   cut edges, dividers, weights and bounds to the same oracle. Vary unit,
   local, precomputed accumulated and precomputed weighted-accumulated
   cases. Cover integer-valued float64 accumulations, confluences where
   monotonic weights fail the accumulation inequality, integer values above
   2^53, zero weights, both masks, multiple outlets, NoData and invalid
   inputs. Fractional float32 and float64 tests target all six objectives
   and use independent Fraction arithmetic. Validate rejection of directed
   graphs and multigraphs.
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
another uint32 scratch buffer costs 4 GB. Each supplied dense boolean mask
costs another 1 GB; a sparse mask with 1 million uint32 indices costs 4 MB.
At this scale a uint32 index is sufficient. Avoid materializing dense
complements or allocating a full mask when its argument is None. Use
existing per-cell workspace bits/labels during domain and cut validation,
or otherwise preserve sparse representation without a full extra mask
allocation. Membership processing should be linear in raster cells plus
supplied sparse entries where practical; duplicates can be marked
idempotently. Do not force sorting or a dense conversion merely to invert
a sparse mask. Reuse/release buffers early.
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

D4/D6, tiled execution, approximation, and target-weight partitions
are outside the current scope. NetworkX graph inputs are deliberately
undirected; raster flow directions retain their physical orientation
for validation, accumulation certification and divider identification.

## Graph implementation status

The graph namespace delegates single-component node-weighted instances to
the bundled tree functions (all six objectives). The general
forest solver reuses its greedy probes, interval feasibility oracle, subtree
fold and additive dominance envelope. Counts are allocated globally across
roots by dynamic programming; min-max and max-min use summed greedy
capacities instead. The common integer scaling of finite rational weights
preserves exact objective comparisons, including for floating inputs.
This can increase the pseudo-polynomial weight parameter substantially;
there is no claim of polynomial runtime in the bit length of arbitrary
floating-point inputs. For
unmasked unit-weight trees with default options, min-max and the four
balanced objectives call the bundled functions directly, avoiding a graph copy and
the construction of singleton groups.

## Native implementation status

The direct C++ kernels store a bitmap of incoming D8 directions per cell.
For unmasked inputs without a nodata code, the min-max and balanced
solvers can read the caller's direction bytes directly. If a direction
points off the grid, they copy the input and normalize the affected
outlets. Max-min keeps its normalized direction raster. Traversal visits
only set bits, in direction order. Off-grid and masked destinations
are normalized to outlets before flat offsets are used. The min-max
and max-min kernels reuse a leaf-to-root order and residual weights. Both use exact integer threshold search. Min-max
merges the lightest incoming residuals first; where edges are mandatory,
their connected groups are treated as single nodes before sorting eligible
incoming residuals. Max-min closes eligible heavy upstream components,
then absorbs a closed part into any light root remainder. Both record only the requested cut edges; max-min reuses residual masses
for greedy cut recovery. No full-size cut-mark raster is allocated.

The initial kernels accept unit, signed/unsigned integer, and finite
float32/float64 cell weights, including exact dyadic fractional weights
whose common integer scaling and sum fit uint64. The common power of two
may be positive: integer inputs and large floating-point values are factored
exactly, then all reported weights and objectives are restored to original
units. Thus an original total larger than uint64 is supported when the
normalized total fits. Fractional float64 weights can exceed this limit
even on small rasters. The solver raises OverflowError before partitioning.
If reduced precision is acceptable, round to integer units or convert
weights to float32 explicitly. Either can change the optimal cuts. All six native objectives
are implemented. No accumulation-specific dispatch
is needed for the general greedy threshold tests. The balanced-objective
solvers also contract light subtrees, regardless of the source of the weights.

For a single selected D8 tree without a divider mask, min-max and the
four balanced objectives with q = 2 can stream subtree totals. Min-max
also streams for larger q. Trivial cases with one part, one part per
cell or zero total weight retain the indexed path. Max-min always keeps
its indexed residuals for cut recovery.

In DFS postorder, the last k pending totals at a cell with k children
belong to those children in direction order. Each child subtree leaves
one total on the stack. Replacing those k entries with the parent total
preserves the invariant. A counting pass computes the exact peak stack
size S before allocation. A path needs one slot. S can grow linearly
on branching trees. For a min-max threshold, cutting the heaviest
child repeatedly until the sum fits leaves the same lightest prefix
as sorting, up to ties. With two parts the best single cut minimizes
the larger of the subtree weight and its complement.

For N raster cells and n selected cells, links take N bytes when borrowing
directions or 2N bytes with a normalized copy. Traversal
takes 4n. The streaming solver stores S residuals and the indexed solver
stores N. Min-max, max-min and all objectives with q <= 2 use four bytes
per residual when the scaled total fits uint32. Every residual sums a subset
of nonnegative weights, so the total bounds it. Other cases use eight bytes
per residual.
Fractional weights that require scaling add 8N bytes. Optional 4N output labels are allocated
after the solver's residual and weight workspace is destroyed. Contiguous
integer and integer-valued floating-point inputs are read directly. Min-max with
mandatory edges needs another 8N for group membership, plus temporary
storage for the largest contracted degree. Add the input arrays and O(q)
result metadata. With every cell selected and unit weights,
streaming min-max uses 6N + 4S bytes including borrowed uint8 input.
Indexed min-max uses 10N bytes with borrowed input. A normalized copy
adds N bytes. Max-min uses 11N bytes. The other four objectives with
q > 2 start at 14 bytes per cell with borrowed input or 15 with a copy,
plus instance-dependent DP storage. Both unrestricted greedy probes take
O(N) time per threshold (constant D8 degree). Min-max with contraction
additionally sorts the eligible incoming weights of each group.

An earlier single-threaded synthetic-path benchmark (uint8 directions, unit
weights, q=100, 100 million valid cells) completed in 10.75 seconds for
min-max and 3.16 seconds for max-min, with 2,071,212 KiB peak process RSS
for the run. The input is constructed with `np.full((1, 100_000_000), 5,
np.uint8)` and its last direction set to zero. This is an easy instance
with an exactly attainable mean, not a performance guarantee for branched
DEMs, accumulated weights, or 1 billion cells.

### When the native solvers can certify an optimum without DP

The following shortcuts apply to the four balanced objectives. They
preserve the exact objective and may select a different optimal cut set
when there are ties. Max-min retains its existing algorithm.

**Uniform chains.** If the selected postorder is a single chain and
all weights are equal, distribute the cells in blocks of floor(n/q)
and ceil(n/q), largest blocks first from the outlet. Moving one cell
from a longer block to a shorter one when their lengths differ by at
least two cannot increase any balanced objective. If a required cut
is forbidden the solver falls back to the general algorithm.

**One split or one merge.** Write r for the number of selected trees
and e for the number of eligible edges. At q = r + 1, each feasible
partition splits just one tree. Its subtree total gives one resulting
mass x and subtraction gives the other y. The two largest original
tree masses suffice to find the largest unaffected tree, even with
ties. The old minimum and the two new masses give the new minimum.
This scan also handles min-max on forests.

At q = r + e − 1, start with every eligible edge cut. Merge exactly
one adjacent pair of mandatory groups. At least one of the three
lightest groups survives, so the three lightest suffice to find the
minimum outside the pair. The maximum is the larger of the old maximum
and the merged weight. For either scan the change in sum of squares
on merging is 2xy. The sum of positive deviations changes by the
penalty at x+y minus the penalties at x and y, evaluated at the fixed
target mean W/q. Thus both scans take linear time after validation.
The two-part and fixed-count cases can take precedence.

**Greedy certificates.** Let M be the minimum possible largest mass
and m the maximum possible smallest mass. In descending order, every
feasible vector has first prefix sum at least M and prefix sum through
q−1 at least W−m. A greedy witness attaining either bound is optimal
for every balanced objective if its other masses differ by at most one.
The same conclusion holds if it attains both bounds and the middle
q−2 masses differ by at most one.

To see this, draw the prefix sums between consecutive tight endpoints,
including the fixed endpoints (0, 0) and (q, W). Any competitor has
prefix sums at least as high at those endpoints. On the intervening
block of the witness, sorted integer masses are copies of some h+1
followed by copies of h. If a competitor first falls below the witness
within the block, its last increment is at most h. Its increments are
nonincreasing, so it cannot catch up at the right endpoint. Thus the
witness is majorized by every competitor. This minimizes the range
and maximum absolute deviation by the extreme sums, and both additive
objectives by convexity.

Finally, max(qM−W, W−qm) bounds the scaled maximum deviation and the
sum of positive scaled deviations from below. A greedy witness matching
this bound certifies the corresponding objective directly. A witness
attaining both extreme bounds always minimizes range.

**Incident branches.** Remove a vertex v and sort the masses of its
incident branches, including the side toward the outlet. If the smallest
part has mass l, every branch lighter than l belongs entirely to v's
part. A cut anywhere inside it or at its attachment would otherwise
separate at least one part of mass below l.

For each possible prefix of branches lighter than l, let H be the
larger of M and the mass of v plus that prefix. Let L be the smaller of
m and the next branch mass (use m at the end). The maximum part weighs
at least H and the minimum at most L. This gives bounds H−L on range
and max(qH−W, W−qL) on scaled maximum deviation. Minimize each bound
over prefixes, then maximize over vertices. The scan can ignore branches
of mass at least m. Once H reaches M, dropping more branches can only
lower L. A matching witness finishes the solve. Otherwise these bounds
tighten the interval search. Temporary storage is proportional to the
largest degree, and sorting costs at most O(n log n) overall.

**Refining a partition within a window.** For q ≥ 4 with every active
edge eligible, try the greedy upper-cap pass at U without padding its
cut list. If it yields at most q parts, each of mass at least L, visit
each part in postorder. Split off an open subtree when its mass is at
least L and removing it leaves at least L in that part. The remainder
is connected because each split removes a pendant subtree. Both pieces
inherit the cap U by nonnegativity. Stop after reaching exactly q parts.
Every step preserves the window, so intermediate counts are usable
without solving a count allocation problem across the forest.

Try [max(0, M−R), M] for a range lower bound R, and the interval around
the mean given by the proven maximum-deviation lower bound. Success at
the corresponding bound certifies optimality. A failed refinement only
says that this attempt did not find a witness. The interval DP remains
available for unresolved extrema. The extra pass uses one temporary
vertex index per input position if further splits are needed, and
reuses the existing mass array. Its time after the upper-cap pass is
linear.

**Few remaining merges.** With all active edges eligible, a forest on
n active vertices needs k = n−q merges starting from singletons. For
squared deviation the marginal penalty is xy in half-sum-of-squares
units. For total absolute deviation it is f(x+y)−f(x)−f(y), where
f(x) = max(qx−W, 0). Both are nonnegative and nondecreasing in either
argument. For the latter, convexity makes f(x+y)−f(x) nondecreasing
in x for fixed y, and symmetry gives the other direction.

For k ≤ n/4 a postorder pass tries zero-penalty merges. At any size,
joining zero mass costs nothing. For absolute deviation a combined mass
at most W/q also costs nothing. Completing k such merges attains the
singleton lower bound.

For k ≤ 8, or k ≤ 16 and k ≤ n/10, a bounded search also tries
positive-cost merges. Each remaining edge joins two components whose
masses can only increase before that edge is used. Thus the sum of the
k cheapest current penalties bounds every completion from below. If
those edges attain the bound together, the completion is optimal for
that search node. Otherwise split on an edge whose penalty increased,
considering both keeping and cutting it. The two cases exhaust the
possibilities. The search keeps one state byte per indexed vertex and
at most 2k edge records. After 64 search nodes an unresolved search
discards its candidate and falls back to the exact DP. These thresholds
limit overhead and have no effect on correctness.

### Remaining four native objectives

The maximum-deviation and range solvers reuse the exact interval feasibility
DP (gap compression, Minkowski sums, and forest-root closure). Total absolute
and squared deviations use a sparse cost DP and convex dominance envelopes.
All four reuse their residual arrays as stacks during unrestricted D8
min-max probes, then reset them for max-min. All four use the same
stackless, heaviest-child-first subtree fold. Root
components are closed into a virtual forest accumulator, so the requested
part count and the objective's mean are global, not per watershed.
The fold contracts subtrees whose total is below the minimum possible
component mass. It never cuts a mandatory edge. One-sided windows reuse
already-computed greedy extrema. Fixed-count and two-part instances bypass
the DP; an integer-weight partition whose masses differ by at most one is
optimal for all six objectives and also bypasses the DP.

The interval DP compacts sorted spans in place. The additive DP keeps
one provisional traceback link per candidate key during each merge and
persists only links that survive the convex envelope. The surviving
states stay sorted by part count and open mass in a contiguous array.

For total absolute deviation, the sum of positive deviations equals
the magnitude of the negative sum. It therefore bounds every individual
absolute deviation from above. If the partition minimizing maximum
absolute deviation attains equality, it also minimizes the positive
sum and hence total absolute deviation. This skips the additive DP,
including for every three-part partition where one sign occurs at
most once.

**A price certificate for the additive objectives.** Fix the requested q
even when evaluating partitions with a different count k. Use the cost C
given by the sum of x² or the sum of max(qx−W, 0) over all parts. These
costs have the desired minimizers at q. For any nonnegative price p,
the minimum of C + pk over all feasible counts, minus pq, is a lower
bound on the optimum at q. A minimizing partition with q parts proves
equality.

The price probe is a smaller tree DP. It never indexes a table by
count. Each state includes the cost of the open part and pays the price
only on closure. Keeping an edge adds the marginal cost of joining the
two open masses. Closing a child uses its cheapest state. A lighter open
mass with no higher cost dominates a heavier one, since every subsequent
merge penalty is nondecreasing in either argument. Counts and traceback
links record one witness. At a price tie, removing a cut whose merge
penalty equals p preserves optimality. Postorder lets each component
receive all such child merges before considering its own cut.

As p increases, an optimal count cannot increase. This follows by adding
the optimality inequalities at two different prices. Bracket q, then
probe the intersection of the two affine costs, using an exact integer
numerator and denominator. A count can be skipped. If the probes or
tie recovery do not produce q parts, the original exact solver runs.

This shortcut is attempted for at least eight parts and ten active
vertices. The solver skips sparse domains with more than twice as many
indexed positions as active vertices and checks integer bounds before
the first probe. With n active vertices, B = W max(n,W) bounds both C
and every price numerator. The denominator is at most n, so 2nB bounds
every scaled cost. A probe abandons wide frontiers or excessive numbers of
accepted candidates, and the search makes at most twelve probes. These limits affect
only performance. No truncated table supplies a certificate.

For q ≥ 8 the additive objectives skip the preliminary interval DP.
They can start with any feasible cost ceiling, using the refined
partition when available and otherwise a greedy witness. The cutoff
is a performance choice. Equality between the positive sum and the
witness's own maximum deviation alone would be insufficient here.
The shortcut requires equality with a proven lower bound.

For a partial state with open mass x and unseen mass y, the r unfinished
parts must sum to T = x+y. Their positive scaled deviations therefore
cost at least max(0, qT−rW). Their squared deviations about the integer
target h = floor(W/q) cost at least (T−rh)²/r for r > 0 by Cauchy–Schwarz.
The open part can only grow, so its own penalty at x ≥ h also bounds
the remaining cost. Discard states if either bound consumes the entire
remaining budget. When the budget exceeds one word the implementation
omits the squared product comparison to avoid overflow.

The objective comparisons use a portable two-word unsigned integer for
intermediate arithmetic. Minimizing squared deviations from floor(W/q) is
equivalent to minimizing squared deviations from W/q: the difference in
summed costs depends only on W and q. Likewise, the total absolute
deviation is twice the sum of positive deviations. Both avoid unnecessary
large factors. For a partial partition with k <= q closed masses totaling
s <= W and m = floor(W/q), the shifted squared cost is bounded by
s^2 - 2*m*s + q*m^2 <= W^2 (a convex quadratic, maximized at an endpoint).
This fits the two-word arithmetic when W fits uint64. The reported
objectives use the actual global rational mean, not its floor.

The interval DP is gap-compressed; the additive DP retains nondominated
states, with an exact affine crossing calculation (integer search for the
squared case). Range and additive optimization retain their
pseudo-polynomial worst-case behavior for general integer weights. DP
state tables and traceback provenance require additional, instance-dependent
memory beyond the baseline arrays. A heaviest-child-first traversal avoids
keeping a table for every leaf at once; for positive subtree masses the
number of pending ancestor tables is logarithmic in W. This is not a
uniform memory bound on the state tables or traceback arena. General
billion-cell exact DP performance has not been demonstrated.

### Updated scaling baseline

A local single-threaded run with 100 million unit-weight cells arranged as
10,000 east-draining rows and a south-draining outlet column (q=100) attained
perfect balance. Maximum absolute deviation took 20.27 s, max-min 9.30 s;
peak process RSS was 2,071,260 KiB. The same greedy shortcut applies to all
four balanced objectives when perfect balance is attained.

A 100-million-cell path with float64 ordinary accumulation weights
(1 through 100 million), q=2, attained the analytical squared deviation
7,723,872,725,522 in 11.18 s with 2,852,456 KiB peak RSS; the closest
triangular prefix is found by scanning subtree masses. A smaller 500x500
accumulated comb with q=7 (non-perfect balance) completed all six objectives
in under 0.4 s each in a preliminary run. These synthetic cases are not a
real DEM performance guarantee. In particular, general nontrivial range
and additive DP scaling needs further testing.

## C++ and cuts-only results

The public header `<richdem/partitioning/partitioning.hpp>` is header-only
C++20 and has no Python or NumPy dependency. The native raster binding calls
this same core. It exposes the same six objective prefixes as Python,
with each of `_tree_partition`, `_forest_partition`, and
`_partition_from_d8` suffixes (18 named functions). The objective enum
and generic dispatch are internal. The tree and forest interfaces
accept an undirected edge list with vertex indices 0..n-1, optional node
weights, and optional reversible domain and divider masks. The strict tree
interface rejects disconnected input and disconnected selected domains;
the forest interface optimizes globally across its components. Both reject
cycles, duplicate edges and self-loops. For graph inputs, divider mask
indices refer to the original undirected edge list, not an arbitrarily
chosen root or endpoint. In rasters, divider eligibility still refers to
the downstream vertex. Sparse C++ masks are sorted spans; dense C++ masks
are contiguous bool spans. Callers retain ownership of input memory.

For example (unit weights, cuts-only):

```cpp
#include <richdem/partitioning/partitioning.hpp>

std::vector<richdem::PartitionEdge> edges{{0,1}, {1,2}, {2,3}};
auto result = richdem::min_range_tree_partition(4, edges, 2);
// result.cut_edges: one oriented edge; result.labels: empty
// result.partition_weights: {2,2}; result.weight_exponent: 0
```

Use `std::span<const T>(weights)` for supplied weights. The C++ result
represents original part weights exactly as integer values multiplied by
2^weight_exponent. The result exposes `objective_value`, `lower_bound`,
and `upper_bound` as exact `PartitionValue` scalars:
`(whole_hi * 2^64 + whole_lo + remainder / denominator) * 2^exponent`.
All three values agree for exact solutions. The Python wrapper restores
original units and converts the native objective to an int or Fraction;
no separate computation of the objective is needed. The C++
`divider_cells()` accessor returns sorted unique downstream endpoints
for raster results, without storing an extra array in the result. Cut edges for graph
inputs are oriented according to an internal rooting, not caller edge
orientation. For D8 inputs they retain their upstream-to-downstream
orientation. The C++ raster function takes a contiguous uint8 direction
span, row and column counts, and optional typed weight span.

Every Python raster objective returns cuts, unique downstream dividers,
part weights and objective bounds without allocating labels by default.
Set `return_labels=True` to request labels. All C++ entry points also
omit labels by default; pass `return_labels=true` to request them. The solver's candidate evaluation maintains only
cut-edge membership and active cut ancestors (O(q) metadata, no new
cell-sized marks or labels). A final label array, if requested, is allocated
after the solver workspace is released and transferred to NumPy without a
copy. General DP states and traceback still require instance-dependent
storage. Inputs must not be mutated concurrently during the native call.

Local cuts-only measurements against commit 6b4a4ef (one timed call
per fresh Python process, gcc -O3, peak process RSS in KiB including input).
The path is the 100-million-cell unit case above. Branching inputs have
1,000 columns. Interior cells drain east, southeast or south with equal
probability (NumPy default_rng(31), uint8 integers in [5,8), blocks of
1,000 rows). The last row drains east, the last column south, and the
bottom right cell is the outlet. Weighted cells use uint32 flat index
modulo 37. All objective values matched. Timings depend on machine load.

| Input | Objective | q | Seconds before / after | KiB before / after |
|---|---|---:|---:|---:|
| 100M path | min-max | 100 | 10.048 / 6.939 | 1680464 / 1094872 |
| 2M branching | min-max | 31 | 4.308 / 2.286 | 58912 / 47112 |
| 2M branching | max-min | 31 | 1.212 / 0.525 | 58872 / 47132 |
| 2M weighted branching | min-max | 31 | 4.216 / 2.120 | 66732 / 55120 |
| 5M branching | range | 2 | 0.701 / 0.344 | 108572 / 79376 |

Streaming measurements against 88561f4 used the same branching generator
and weights as above and a 10M-cell eastward path. Each entry is the
median of five fresh native processes with alternating execution order
(GCC 14.2, C++20, -O3 -march=native, cuts only). Timings cover the D8
call and RSS includes input. All objective values matched.

| Input | Objective | q | Seconds before / after | KiB before / after |
|---|---|---:|---:|---:|
| 2M branching | min-max | 31 | 1.493 / 0.770 | 23180 / 15372 |
| 2M weighted branching | min-max | 31 | 1.983 / 1.249 | 30988 / 23180 |
| 5M branching | max absolute deviation minimized | 2 | 0.366 / 0.246 | 55436 / 35852 |
| 10M path | min-max | 100 | 0.583 / 0.357 | 108940 / 69900 |

### DP shortcut benchmarks against cd89e74

Local C++20 measurements with GCC 14.2 and -O3 -march=native. Both
versions counted entries into the shared DP fold. Five alternating
runs per version, median CPU milliseconds per solve and peak process
RSS in KiB, cuts only. All objectives in this table minimize squared
deviations. No general speedup is implied outside the certified cases.

| Input | q | Solves entering DP before / after | ms before / after | KiB before / after |
|---|---:|---:|---:|---:|
| Six weighted D8 paths of 2,000 cells | 7 | 1 / 0 | 1003.88 / 2.507 | 2488 / 1804 |
| Weighted 300-node trees | 299 | 10 / 0 | 11.208 / 0.031 | 2060 / 1548 |
| Unit D8 path of 10,003 cells | 10 | 10 / 0 | 11.038 / 0.314 | 3692 / 1676 |
| Weighted 32-node trees | 3 | 500 / 54 | 0.032 / 0.026 | 1548 / 1548 |
| Weighted 32-node trees | 6 | 500 / 499 | 0.044 / 0.045 | 1548 / 1548 |

For each batch reset std::mt19937 to seed 642. Generate weights with
rng() modulo 20 for each vertex, then for each tree vertex j starting
at 1 choose parent rng() modulo j. Paths flow east to explicit outlets.
The counts show how often a solve entered any DP, regardless of how
many probes it made.

### Weighted tree shortcuts against 668b0e9

The same random tree generator and seed as above, with cuts only.
Each row uses the same inputs for both implementations. The DP counts
give the number of distinct solves entering any DP. CPU milliseconds
are batch totals averaged over three alternating calls per input per
version (GCC C++20, -O3 -march=native). The last column is the mean
per-solve peak of live bytes requested from operator new in a separate
instrumented run, in KiB. It excludes existing inputs, stack space and
allocator overhead. This measures workspace and output allocations,
not process RSS. The paired objective checks agreed on every input.

| Objective | n | q | Trees | DP before / after | CPU ms before / after | Peak KiB before / after |
|---|---:|---:|---:|---:|---:|---:|
| Max abs. deviation | 100 | 25 | 500 | 418 / 242 | 53.5 / 48.7 | 16.5 / 15.9 |
| Range | 100 | 25 | 500 | 486 / 266 | 80.1 / 59.2 | 20.0 / 17.6 |
| Max abs. deviation | 100 | 50 | 200 | 169 / 121 | 37.5 / 37.4 | 33.6 / 33.2 |
| Range | 100 | 50 | 200 | 194 / 138 | 60.3 / 61.8 | 39.5 / 37.9 |
| Total abs. deviation | 100 | 90 | 100 | 100 / 4 | 145.5 / 13.6 | 121.8 / 13.7 |
| Squared deviation | 100 | 90 | 100 | 100 / 43 | 126.0 / 73.1 | 114.1 / 59.2 |
| Total abs. deviation | 100 | 95 | 100 | 100 / 0 | 115.4 / 4.4 | 115.0 / 10.0 |
| Squared deviation | 100 | 95 | 100 | 100 / 4 | 85.1 / 10.0 | 94.9 / 14.9 |
| Total abs. deviation | 300 | 270 | 20 | 20 / 0 | 213.5 / 2.8 | 943.6 / 32.3 |
| Squared deviation | 300 | 285 | 20 | 20 / 9 | 171.9 / 116.2 | 639.7 / 412.4 |

The largest gains occur when many low-cost edges can be kept together.
For range and maximum deviation the remaining hard instances can dominate
batch time even when many more trees bypass the DP. The additional scan
or an unsuccessful merge search can cost time on individual inputs.

### Intermediate counts on weighted trees against 493f09b

The same generator, seed, paired CPU timing and peak allocation method as
above. The DP columns count calls entering any DP at least once. Both
additive objectives still needed the cost DP on every sampled tree.
They skipped the preliminary interval search and pruned states using the
unfinished mass. The objective values agreed for every paired solve.
Times are local measurements on a shared machine and vary across runs.

| Objective | n | q | Trees | DP before / after | CPU ms before / after | Peak KiB before / after |
|---|---:|---:|---:|---:|---:|---:|
| Max abs. deviation | 100 | 50 | 400 | 253 / 43 | 90.3 / 36.4 | 34.9 / 10.7 |
| Range | 100 | 50 | 400 | 288 / 170 | 144.4 / 77.3 | 39.7 / 25.6 |
| Total abs. deviation | 100 | 50 | 100 | 100 / 100 | 134.4 / 77.8 | 67.6 / 37.3 |
| Squared deviation | 100 | 50 | 100 | 100 / 100 | 174.4 / 125.6 | 55.6 / 41.2 |
| Max abs. deviation | 300 | 75 | 120 | 88 / 8 | 111.1 / 28.9 | 142.2 / 26.8 |
| Range | 300 | 75 | 120 | 89 / 66 | 395.7 / 175.5 | 172.8 / 132.8 |
| Total abs. deviation | 300 | 75 | 30 | 30 / 30 | 414.5 / 213.1 | 288.4 / 143.7 |
| Squared deviation | 300 | 75 | 30 | 30 / 30 | 293.3 / 269.6 | 252.5 / 179.4 |
| Max abs. deviation | 300 | 150 | 120 | 97 / 13 | 299.8 / 70.7 | 283.8 / 53.8 |
| Range | 300 | 150 | 120 | 104 / 66 | 659.8 / 258.4 | 323.9 / 226.1 |
| Total abs. deviation | 300 | 150 | 30 | 30 / 30 | 376.0 / 223.2 | 383.2 / 203.0 |
| Squared deviation | 300 | 150 | 30 | 30 / 30 | 311.6 / 271.4 | 310.7 / 209.9 |
| Max abs. deviation | 300 | 210 | 120 | 120 / 9 | 432.4 / 62.0 | 480.4 / 54.5 |
| Range | 300 | 210 | 120 | 118 / 103 | 862.6 / 344.4 | 520.9 / 428.6 |
| Total abs. deviation | 300 | 210 | 30 | 30 / 30 | 352.3 / 224.5 | 516.3 / 247.7 |
| Squared deviation | 300 | 210 | 30 | 30 / 30 | 260.7 / 185.8 | 504.0 / 237.0 |

### Storage and traversal improvements against a0ef790

The explicit forest builder fills adjacency rows backwards from cumulative
end offsets. This leaves the start offsets in place and preserves edge
order. Each row initially holds edge indices. On its only DFS visit, each
index is replaced by the opposite vertex, with edge identity retained
in the child's parent-edge array. This saves eight bytes per undirected
edge and removes the temporary array of row positions. The same traversal
supplies the solver order for an unrestricted domain. A masked domain
still gets its own traversal after removing excluded vertices.

Integral input validation collects the raw sum, largest weight and bitwise
union in one pass. At most 2³¹−1 unsigned 64-bit weights fit in a two-word
accumulator. Right-shifting the sum by the common power of two before the
overflow test permits inputs whose unscaled sum exceeds a word. The
floating-point path accumulates totals while checking dyadic conversion.

Pending DP tables form a stack because depth-first traversal finishes a
child before returning to its parent. The price search shares traceback
links when one input has no cuts, while counting accepted candidates
independently of link allocation to preserve the search budget.

With one parent span, interval candidates already have the required
order. Keeping an edge translates child spans by fixed offsets. For a
given count, a span reaching L must be last since the next gap exceeds
U−L and no start exceeds U. A cut therefore emits the parent span just
before the next count's translated spans, whose offsets are nonnegative.
This removes a sort without changing interval feasibility.

### Mixed-input benchmark against a0ef790

For each input, compare all six objectives on the same tree or D8 raster.
Both versions run in one C++20 executable (GCC, -O3 -march=native).
Alternate the order for three calls per version, average CPU times, then
take the median per input and objective over five runs. Sum these medians
for each row. A separate instrumented run measures live heap as above.
Cuts, part weights and exact objective fields matched for every pair.

Vary n, the requested count and vertex numbering. Cross paths, stars,
binary trees, recursive trees, spines with random leaves and forests
with divider masks with five weight distributions. Use unit weights,
80% zeros with other draws in 0–50, uniform integers in 1–500, one plus
a random power of two (exponents 0–12), and one plus rounded-up lognormal
draws (location 1, scale 1.3). The D8 samples use eight columns with
east, southeast and south flow toward a corner outlet. These inputs are
synthetic. The final tree batch uses new seeds and sizes after the changes
were fixed. No dispatch depends on the sampled families or sizes.

| Sample | Solves | CPU ms before / after | Speedup | Mean peak KiB before / after |
|---|---:|---:|---:|---:|
| All | 2070 | 1124.498 / 988.913 | 1.14× | 39.17 / 35.93 |
| Initial trees (48–111 vertices) | 540 | 54.565 / 53.098 | 1.03× | 13.97 / 12.22 |
| Larger trees (101–287 vertices) | 720 | 406.272 / 364.335 | 1.12× | 49.73 / 44.91 |
| D8 (32–128 cells) | 270 | 26.891 / 24.465 | 1.10× | 7.73 / 7.30 |
| Final trees (76–330 vertices) | 540 | 636.770 / 547.015 | 1.16× | 66.04 / 61.98 |
| q/n below 25% | 576 | 117.815 / 110.541 | 1.07× | 22.55 / 17.46 |
| 25% ≤ q/n < 50% | 510 | 576.366 / 486.439 | 1.18× | 54.59 / 51.20 |
| 50% ≤ q/n < 75% | 546 | 336.556 / 309.261 | 1.09× | 56.05 / 53.63 |
| q/n at least 75% | 438 | 93.760 / 82.672 | 1.13× | 22.05 / 20.37 |
| Excluding 21 slowest baseline cases | 2049 | 511.439 / 488.622 | 1.05× | 26.01 / 22.75 |

Rows overlap. Absolute deviation summed across parts had essentially
unchanged runtime overall. In the final batch, stars and lognormal
weights each took about 4% longer in aggregate. Seven D8 solves used
8–680 extra bytes at peak. Individual timing differences can be noisy.

### Component price benchmarks against 67d4a4d

Same weighted tree generator, paired CPU measurements and allocation
method as above. The DP column counts only entries into the full
count-indexed additive solver. The price probes use their own smaller
tree DP. Every paired objective agreed.

| Objective | n | q | Trees | Full cost DP before / after | CPU ms before / after | Speedup | Peak heap KiB before / after |
|---|---:|---:|---:|---:|---:|---:|---:|
| Total abs. | 100 | 25 | 100 | 100 / 1 | 102.202 / 31.8393 | 3.21× | 24.1 / 15.1 |
| Squared | 100 | 25 | 100 | 100 / 0 | 41.6337 / 16.8953 | 2.46× | 26.0 / 15.1 |
| Total abs. | 100 | 50 | 100 | 100 / 5 | 56.7993 / 19.689 | 2.88× | 37.3 / 14.8 |
| Squared | 100 | 50 | 100 | 100 / 0 | 46.8417 / 17.007 | 2.75× | 41.2 / 15.6 |
| Total abs. | 100 | 70 | 100 | 100 / 0 | 59.7283 / 12.5023 | 4.78× | 46.3 / 13.8 |
| Squared | 100 | 70 | 100 | 100 / 1 | 83.346 / 18.9287 | 4.40× | 51.0 / 14.2 |
| Total abs. | 300 | 75 | 30 | 30 / 0 | 158.134 / 21.3857 | 7.39× | 143.7 / 37.8 |
| Squared | 300 | 75 | 30 | 30 / 0 | 179.686 / 25.7073 | 6.99× | 179.4 / 52.3 |
| Total abs. | 300 | 150 | 30 | 30 / 1 | 185.143 / 29.4283 | 6.29× | 203.0 / 44.3 |
| Squared | 300 | 150 | 30 | 30 / 0 | 208.246 / 26.9697 | 7.72× | 209.9 / 39.4 |
| Total abs. | 300 | 210 | 30 | 30 / 1 | 168.52 / 20.615 | 8.17× | 247.7 / 50.2 |
| Squared | 300 | 210 | 30 | 30 / 0 | 228.976 / 22.0603 | 10.38× | 237.0 / 42.3 |
| Total abs. | 1000 | 500 | 6 | 6 / 0 | 635.047 / 34.064 | 18.64× | 1219.2 / 137.0 |
| Squared | 1000 | 500 | 6 | 6 / 0 | 668.004 / 37.4513 | 17.84× | 1320.7 / 137.1 |

Across the 780 additive solves at n = 100 and 300, the paired CPU totals
were 1519.26 / 263.03 ms (5.78×) this round. Directly comparing 6b4a4ef
to the same new implementation on those inputs gave 4054.29 / 404.15 ms (10.03×).
The 1,000-vertex extension is excluded from both totals.

### Weighted raster benchmarks against a4cf278

Each square raster uses NumPy default_rng(31) reset per size. Generate
uint8 directions uniformly in [5,8), make the last column drain south
and the last row east, and set the bottom right direction to zero.
Use the ceiling of the next lognormal sample (location 4, scale 2)
as uint32 weights. GCC 14.2, C++20, -O3 -march=native, q = 40, no
labels. Medians use nine fresh processes per version for 500×500 and
five for the additive objectives. CPU time covers the native D8 call.
RSS includes inputs. Results vary between runs. Objectives matched
on all pairs. Max-min is included as an unchanged algorithm control.

| Objective | Side | CPU ms before / after | Peak KiB before / after |
|---|---:|---:|---:|
| Min-max | 500 | 167 / 137 | 4376 / 4124 |
| Max-min | 500 | 71 / 74 | 5400 / 5404 |
| Minimize maximum absolute deviation | 500 | 453 / 360 | 7784 / 7544 |
| Minimize range | 500 | 486 / 377 | 8480 / 8252 |
| Minimize total absolute deviation | 200 | 527 / 484 | 51872 / 27356 |
| Minimize sum of squared deviations | 60 | 2323 / 1346 | 110588 / 39492 |

For one billion selected unit cells, streaming min-max therefore needs
about 6 GB plus the stack with borrowed directions. A uint64 accumulation
input with a wide scaled total needs about 14 GB plus the stack when
streamed or 22 GB when indexed, rising to 30 GB with mandatory group
arrays. Add 1 GB if directions must be normalized. These estimates exclude output,
masks and temporary storage.

The C++ tests in `tests/partitioning_tests.cpp` exercise all six objectives
against independently enumerated cut sets on small undirected forests,
including masks and exact weights, and analytical high-degree trees.
The Python tests compare every cuts-only result to its full-label result.
API contract tests check Python names, signatures, defaults and result
fields, and C++ function pointer signatures, named defaults, exact bounds,
and all six objectives through every named interface. The Python binding
uses the same internal D8 dispatcher as the named C++ functions and adds
a per-call signal check.
