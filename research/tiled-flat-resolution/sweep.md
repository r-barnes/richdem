# Packed sweep and a gap-sensitive bound

[Standalone implementation](../../programs/parallel_flat_resolution/d8_sweep.cpp).
The worker replaces each D8 step by two unit edges through a shared cell
corner. Conversely every two-edge path between distinct cells through a
corner is a D8 step. This planar graph doubles distances exactly. The sweep
moves a shortest-path tree root around the exterior face and updates its
dual complement. It counts changes in boundary differences without retaining
a dense terminal matrix. The executable benchmarks one component and has
a BFS verification mode. It does not send MPI messages.

For one component take p perimeter terminals in cyclic order. Let g count
cyclic consecutive pairs that are not D8 neighbors. Write D for the original
cell distances. Count nonzero entries K of the cyclic mixed difference

$$
D_{i+1,j+1}-D_{i,j+1}-D_{i+1,j}+D_{ij}.
$$

For adjacent source terminals the difference of their distances to a target
lies in {-1,0,1}. Along the complementary boundary arc it is monotone.
Indeed paths connecting alternating boundary endpoints must meet in the
corner graph. Swapping suffixes at an intersection gives the four-point
inequality, including equality when paths share segments. Thus there are
at most two off-diagonal changes per adjacent pair. Symmetry bounds the
corresponding columns too. Charge the diagonal separately and count all
remaining ordered distinct gap pairs. This gives

$$
K \le p+4(p-g)+g(g-1).
$$

Sum component bounds for a tile. A first row and column and the interior
mixed differences reconstruct the matrix by summation. A sparse encoding
therefore takes O(p+K) words per component, with dimensions and terminal
identities included. The benchmark counts cyclic changes, which may include
wraparound entries omitted on the wire. A large bound alone proves no
communication lower bound. The following notes allow arbitrary encodings.
