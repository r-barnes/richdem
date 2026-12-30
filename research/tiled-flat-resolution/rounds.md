# A simultaneous-round counting argument

Work in the [exact model](README.md) with R independent copies of the
[recursive instance](recursive.md). Let

$$
k_j=k^{2^{r-j}},\qquad N=\prod_{j=1}^r k_j=k^{2^r-1},
\qquad L_j=R\prod_{h<j}k_h.
$$

At stage j there are initially $L_j$ potentially active nodes after the
earlier selections. Each node has one selector in [0,$k_j$), choosing
one row of a $k_j$ by $k_j$ array. Its entries are the next selectors,
or bits for j=r. All arrays at depth j belong to worker j. The R root
selectors belong to worker zero. Crucially $L_j k_j^2=RNk$ for every j.

## Invariant

Suppose the total cost C is at most $c_r RNk$ for a sufficiently small
positive constant. After fixing a transcript prefix the possible inputs
form a product across workers, since each message fixes a function of
one local input and the fixed prefix.

For a set of assignments to coordinates define deficiency as log base two
of the full space size divided by the set size. Projection cannot increase
deficiency. The sum of deficiencies of disjoint projections is at most the
original deficiency, by bounding the set size by the product of projection
sizes and the unrestricted size on leftover coordinates.

Before round j keep $m\ge L_j/2^{j-1}$ active nodes with known addresses.
The compatible selector vectors on these nodes have deficiency less than m.
Initially the root selectors are unrestricted. Workers before j-1 have
already been fixed. Every deeper worker has so far only been restricted by
taking largest message classes, so its **full** deficiency is at most
$r(C+1)$, even if we have ignored some of its coordinates. We never condition
future inputs on a particular projected value.

## Joint projections

Order the rows and draw uniformly from the full compatible class of worker j.
Charge each row its maximum entropy minus its conditional entropy given
all earlier rows. The charges are nonnegative and sum to at most $r(C+1)$
by the chain rule. For any subset of rows, conditioning only on preceding
rows in that subset increases entropy. Hence its joint projection has
log-cardinality deficiency at most the sum of its charges. This handles correlated early messages.

## One round

1. Fix largest classes for the simultaneous messages of workers j through r.
   They cannot see worker j-1's current message. For worker j write
   $e_{ip}$ for the conditional entropy charge above for row p of active
   node i. These charges satisfy $\sum e_{ip}\le r(C+1)$.
2. Call a row bad when $e_{ip}>16r(C+1)/(m k_j)$.
   Across all nodes the mean fraction of bad choices is at most 1/16.
   For independent uniform
   selectors the probability of at least half the nodes being bad is at
   most $2^m(1/16)^{m/2}=2^{-m}$. Indeed for h=ceil(m/2) the union bound
   sums products of h bad fractions. Their average is at most the h-th
   power of the mean. This follows by replacing any pair by their average,
   which preserves linear terms and increases their product, and iterating
   to equality.
3. The compatible selector vectors have density greater than $2^{-m}$.
   Choose a vector with at least half the nodes good. Fix one full
   compatible input of worker j-1 witnessing it, including its current
   message. This leaves all deeper classes intact. Retain only good nodes
   and their $k_j$ selected children each.

The surviving projection therefore has deficiency per child at most

$$
\frac{16r(C+1)}{m k_j^2}
\le \frac{16r2^{j-1}(C+1)}{RNk}<1
$$

for large k and, for example, $c_r=1/(64r2^r)$. This proves the invariant
for the next round. Ignored nodes can remain arbitrarily correlated with
the retained ones.

After round r there are at least two different selected bit vectors in
the last worker's class. Earlier inputs are now fixed. The transcript
is identical but the selected distances differ, contradicting exact output
on the public probes. Thus communication is $\Omega_r(RNk)$ bits.
