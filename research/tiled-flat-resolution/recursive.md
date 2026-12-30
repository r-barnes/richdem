# Carrying a private selector through Monge matrices

See the [model](README.md), [implementation](recursive.py) and
[communication argument](rounds.md). Use zero-based indices. A matrix maps
input costs f to output costs $g(y)=\min_x(f(x)+M(x,y))$.

## Recursive instance

With l layers left and current branching factor k, let b=(l+1)k. Each
layer has b blocks of width w, the child dimension. The empty problem has
width one. There are k² independent child instances indexed by (p,t) with
both indices in [0,k). A private selector d activates the k children (d,t).
Each child has its own selector, or one bit at the bottom.

Use public bounds. Start with child cap 1 at a leaf. Given cap J on absolute
child matrix and source profile entries, set

$$
B=w^2+J,\quad E=8(B+1),\quad D=8(Ew+lB+1).
$$

The new cap $4Db^2$ bounds the entries below. It depends only on dimensions,
so calculating it reveals no private inputs.

On layer s in [0,l), with input (a,u) and output (c,v), set
$p=c-a$ and $t=a-sp$. Define

$$
M_s=D p^2+Ep(v-u)+Z_{ac}(u,v),\qquad
F_d(a,u)=2Dda+Edu.
$$

* For invalid (p,t) use $Z=(u-v)^2$.
* On layer zero use $Z=(u-v)^2+F^{child}(v)$ for that child,
  replacing the child profile by the bit at a leaf.
* On later layers use the child's matrix number s-1.

The block pair determines (p,t) without knowledge of d. Each tile depends
only on the private entries at its own depth. The source holds d alone.
In particular no worker needs to know the active trajectory to build its tile.

## Strict Monge property

Take the sum of the main diagonal minus the opposite diagonal of each
adjacent two-by-two minor. Inside a block this is strictly negative by
induction or the squared difference. Crossing one block boundary gives at
most $-E+4B$. Crossing both gives at most $-2D+2E(w-1)+4B$.
Both are negative. The bound uses $|Z|\le B$, including the sum of the
squared difference and child profile.

## Selection along an entire path

Subtract the output profile and add the input profile on each edge.
Writing q=p-d gives

$$
F_d(a,u)+M_s-F_d(c,v)
=-Dd^2+Dq^2+Eq(v-u)+Z.
$$

Profiles telescope. For a final block t+ld there exists a path with every
q zero, through blocks t,t+d,...,t+ld. Every path with a nonzero q pays
at least $D-E(w-1)>2lB$ extra outside the Z terms. This dominates the
difference between any two sums of l residuals, even through invalid blocks.

Thus the minimum uses precisely that trajectory. Minimizing the first
squared difference over u transmits the child profile unchanged. The
remaining minimum is the child instance. At output y in that final block
the distance is $F_d(y)-lDd^2$ plus the corresponding child distance.
Inductively all selected bits appear at distinct terminals, with offsets
depending only on selectors and public constants. Holding selectors fixed,
a change of any selected bit changes its distance by one. The
[raster](raster.md) multiplies this by four.
