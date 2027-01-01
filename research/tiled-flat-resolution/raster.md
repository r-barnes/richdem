# From strict Monge matrices to D8

Use [recursive matrices](recursive.md) of dimension n. Shift entries by a
common public cap so they are integers in [0,B]. Use the same public bound
for source costs. Index columns c and rows j from 1. The [grid check](grid.py)
tests the single-matrix distance formula.

## Geometry

Carve single-cell flat corridors of height zero in a height-one background.
Coordinates increase right and down. Set $Q=4(B+10)$, choose even
$H=100(r+1)nQ$, and take side $S=(n+4)H$. Smaller pitches suffice for
isolated tests. Input c is at (20c,0). Row j is at height (j+1)H.
All input columns descend through the last row. Row j extends from x=20n
to $x_j=-20(n+1-j)$ and turns down to output $(x_j,S)$.
The descending tails lie strictly left of all later rows.

For interval c between x=20(c-1) and 20c use length

$$
W_{jc}=Q+4(A_{cj}-A_{c-1,j})
$$

with the first interval set to Q. From left to right take five steps,
descend (W-16)/2, go right ten, ascend the same amount and go right five.
Four D8 turns save four steps. All depths are at least twelve. Away from
junctions distinct nonincident segments are separated by more than one cell.

Add excess length $Q(n-c)+40$ to each input lead, and
$20j+4A_{1j}+40$ to each output lead. To add even excess e on a downward
lead set d=(e-10)/2. Go down 10+d, right four, up d, right four, down
d+5, left eight and continue downward. The six corner cuts leave exactly e
extra. Start the input folds a fixed public distance inside the tile and
the output folds at (n+2)H. Seam coordinates denote shared geometric
cuts, with each raster row owned once.

## Shortest paths

A diagonal on these masks skips a single axial corner or junction.
Expand each such diagonal through that cell to count axial lengths, then
credit one per skipped turn. A shortest route can be taken simple on
the rectangular grid of junctions. Two visits to the same expanded
junction can be replaced between its first and last incident neighbors
by at most two steps through the junction. Excursions into a dead lead
cannot help. Within an interval the only shortcuts are the four specified
cuts.

A path through a different vertical level and back pays at least 2H
extra vertical travel between grid rows, up to one step at each end
of a vertical run. More explicitly, with q upward row steps it has at
most n+2q+1 horizontal runs, hence at most 2(n+2q+1) junction credits.
For q positive, $2qH-2(n+2q+1)$ exceeds the whole canonical horizontal
length, bounded by $2nQ+20n$. Input and output folds are compulsory for
the specified ports.

For q zero, the route must cross each interval through c at least once
at row j or earlier. By strict Monge each earlier crossing costs at least
four extra for c greater than one. Interval one has no vertical column at
its left end, so it is compulsory on the final row. Every surplus interval
costs at least 40. Each extra horizontal run contains an early or surplus
interval and saves at most two junction steps. This proves optimality of
going down to j, left to the tail, then down. Telescoping gives

$$
S+20(n+1)-2+nQ+80+4A_{cj}.
$$

## Composition and observation

Translate the next grid left by 20(n+1) so the ordered ports coincide.
Separate copies by enough blank space for all r translations. Run a
source lead from a designated low edge to each first input with a common
baseline and excess 40 plus four times the source cost. Use the same
fold shape. Only designated endpoints have lower neighbors. Each unresolved
corridor cell touches higher terrain, including at junctions. Thus the
Barnes away gradient is constant and the toward gradient follows D8
distance to the low edges.

Between adjacent seams each grid spans S vertical steps. Any path
reversing across a seam must either retrace a lead or reach a junction
before returning on a different lead. The nearest junction on either
side is at least H away. A simple path making this excursion has at least
2H extra vertical variation. The sum of all excesses on a monotone route
through the stack, including the source fold, is less than H by the
choice of H. Hence the seam distances compose by min-plus multiplication.

Continue each output straight through public tiles to another low edge
at distance L=(r+3)S. Choose a source lead of baseline S. All output
base distances D from the source side are less than L. Other far outlets
cannot improve them. Along a probe the distance is $\min(D+s,L-s)$.
Changing a selected bit changes D by four at fixed selectors, moving the
switch by two. A cell strictly between the two switches has opposite
unique descending neighbors. This argument needs no tie policy or ability
to infer selectors from the probes.

## Size

Write $w_j$ for child widths. For fixed r the top dimension is
$\Theta_r(N)$ under the [branch schedule](rounds.md). The public cap
recurrence is $J_j=O_r(k_j^2 w_j J_{j+1})$ since the child cap dominates
its width squared. Also

$$
\prod_j w_j=O_r(\prod_j k_j^{j-1})=O_r(k^{2^r-1-r}).
$$

Thus a public bound $B=\Theta_r(N^3)$ suffices. Choose this padded bound
even when a smaller one works. Then S is $\Theta_r(N^5)$ and
$R=\Theta_r(N^4)$ independent copies fit side by side. Combining with the
counting lemma yields the proposed worst-case bound

$$
\Omega_r(RNk)=\Omega_r(P^{1+1/(5(2^r-1))}).
$$

For one round this already excludes a universally linear summary. The
[specialized construction](two-round.md) gives a better two-round exponent.
