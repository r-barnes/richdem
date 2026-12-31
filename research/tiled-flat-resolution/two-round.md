# Special cases with one and two uploads

Assume the [exact model](README.md). Use independent copies in parallel.
The [general construction](raster.md) also covers these cases.

## One upload

The grid below can encode an arbitrary n by n bit array in place of the
pointer residuals. Use m=n, M=4, H=40Mn² and T=10nH. Set each residual
to four times its bit. Query one row from the neighboring tile and lead
all columns directly to competing probes, with a public straight guard
of length T to prohibit shortcuts. At fixed row the formula below changes
by four for a flipped bit. The first tile's upload must distinguish every
array, since the other worker can choose any differing row with no prior
exchange. With width O(n) and side of order n³, order n² copies require
order n⁴ bits, giving $\Omega(P^{4/3})$. For these parameters the horizontal
cost is below 2H, and earlier intervals cost at least 18M extra. The extra
factor of n in H, compared to the two-upload case, is needed for the former:
row 1 costs n(16+80n) before residuals, which exceeds 2H=320n for H=40Mn
and n of at least four.

A quadratic side, H=40Mn, may still suffice, because the coefficient of q
in the excess below remains positive. That would pack order n copies and give
$\Omega(P^{3/2})$. The path, guard and probe arguments haven't been checked
for it, so it isn't claimed here.

## Two uploads

Let n=k². Alice holds n rows of k pointers in [1,k]. Bob holds row i and
k independent k by k bit matrices. For each group g, pointer p in row i
selects the prefix sums through p in every column of matrix g. It suffices
to distinguish these sums at fixed Alice input and fixed indices. The
probes need not decode the private pointers. See [two_round.cpp](two_round.cpp).

For R copies take a largest class of Alice's first message of c bits.
The product of coordinate support sizes is at least $k^{Rk^3}2^{-c}$.
Unless c already reaches $Rk^3$, the geometric mean support is at least k/2.
Choose one row per copy maximizing the sum of supports over groups.
The total selected support size is at least $Rk^2/2$.

Fix Bob's indices and all his bits outside those supported rows. His two
uploads together must distinguish every assignment of the remaining bits.
For a collision take a differing column within a group and its first
differing row. Choose Alice in her class witnessing that pointer. Its
prefix sums differ. Bob's second upload depends only on his own input
and the fixed first messages from others. Alice's second upload is identical
in the two executions because she sees the same first transcript. Public
probes would give identical answers, a contradiction. Thus Bob needs
at least $Rk^3/2$ bits up to framing.

## Raster parameters

Use the [D8 detour and junction conventions](raster.md), with y increasing
down. Set m=2n, M=100n, H=40Mn, h=100k, T=10nH, U=(k+1)h.
Alice's columns are x=20c from y=0 to nH. Row j at jH extends left to
-20j and turns upward to the seam. Bob continues only entrance i to a
low edge four cells above it. The remaining entrances are capped.

Set $z_{j0}=0$. Within each group of 2k intervals put residual zero at
position k plus the pointer, and M elsewhere. On row j use the downward
detour with effective length

$$
W_j+z_{jc}-z_{j,c-1},\qquad W_j=16+20M(n-j+1).
$$

The distance at column c from the selected low edge through Alice is

$$
K_i+cW_i+z_{ic},\qquad K_i=4+2iH+20i-2.
$$

Bob continues the last k columns of each group to y=-T, using the reflected
fold of excess $20+(m-c)W_i$. The common distance there, before residuals,
is $K_i+mW_i+T+20$.

For group g starting at one, set x=20(2k(g-1)+k). Run columns x+20t
up to -T-kh. Row j at -T-jh turns upward at x-20(k+1-j)+10 to -T-U.
Interval t right of x has upward detour depth $10(k-j+1)+2B_g[t,j]$.
The distance from input t to output j within the grid is

$$
U+20(k+1-j)-12+t(16+20(k-j+1))+4\sum_{v=1}^t B_g[v,j].
$$

Its variation over t is less than M, so the unique winning input is p.
A route using three guard traversals costs at least 3T, while the canonical
route costs less than 2T. Add competing straight probes of length 3T.

## Checking the canonical paths

Read each grid from column to row. Count q reverse vertical row steps,
e surplus horizontal interval crossings and a required crossings made
earlier than the target row. Choose one required crossing per interval.
A later crossing saves at most 22Mq in Alice's grid or 24q in Bob's.
Earlier crossings cost at least 18M or 16 extra respectively.
There are at most a+e+1+2q horizontal runs. Runs on earlier rows consume
early or surplus crossings. At or beyond the target row there are at most
1+2q visits, counting the final tail. Each run saves at most two junction
steps, including the two already credited to the canonical path.
The excess is bounded below respectively by

$$
(2H-22Mm-4)q+(18M-2)(e+a),\qquad
(2h-24k-4)q+14(e+a).
$$

Both are nonnegative. The width is O(n) and the height is of order k⁶.
Packing order k⁴ copies gives $\Omega(P^{7/6})$ bits.

For square tiles of side S=3T extend Bob's exits by S-T-U. In the public
tile go straight S-10 steps, right four, then back S-20 to a low edge.
The two corner cuts give length 2S-28. The switch remains on the first
straight segment. The same padding works with U=0 in the one-upload case.
