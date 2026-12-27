# Two distant edges in a long component

This continues the [nearest-wall argument](nearest_wall.md) using the
original polytope and the same functional \(F\). The geometric proof
is subject to source review.

**Claim.** Suppose the maximizing finite vertex has diagram \(B_l+A_1\),
\(l\ge21\), and a minimizing wall has zero contact with the entire \(B_l\).
Then \(A>1/100\). This excludes the [narrow family](nearest_obstruction.md)
from every finite-volume completion preserving the mark. The claim allows
arbitrary other walls and arbitrary interior point.

## A polygon test independent of the mark

Take any finite vertex with a \(B_r\) component for \(r\ge11\) or a
\(D_r\) component for \(r\ge16\). Number the stem as in the
[connected calculation](nearest_connected.md). Choose
\[
 (j,k)=(r-6,r-1)\quad(B),\qquad (r-9,r-2)\quad(D).
\]
The polygon spanned by these two edges has a vertex missing both
incident walls \(j,k\). The new vertex may be finite or ideal.

Indeed, otherwise the polygon is a triangle. Its opposite side belongs
to an original wall missing the base vertex. That wall meets both axis
endpoints. Its contacts \(\beta\) at the base have squared cost
\(\beta^\top C\beta>1\) in the inverse incident Gram matrix.
Deleting either \(j\) or \(k\) reduces this to at most one, since the
remaining normals and the wall annihilate a common causal ray.

An inverse diagonal greater than four rules out even a half contact.
Deleting \(j\) leaves \(B_6\) or \(D_9\) on the right, excluding
every position past \(j+2\). Deleting \(k\) leaves \(A_{k-1}\)
on the left, with diagonals \(2a(k-a)/k>4\) for \(3\le a\le k-3\)
since \(k\ge10\). Only positions 1 and 2 remain possible.
Write \(Q\) for their cost and \(R\) for the cost in the other
components. The projection onto \(u_k\) has squared length at most
\(2Q/k\) by the two-coordinate support. Thus
\[
            Q+R>1,\qquad (1-2/k)Q+R\le1 .
\]
Here \(0<Q\le5/4\). The first two duals are
\(\sqrt2\epsilon_1,\sqrt2(\epsilon_1+\epsilon_2)\).
The angle spectrum gives only \(Q=1/2,1\) in this range.
For \(Q=1\), \(0<R\le2/k<1/4\) is impossible. For \(Q=1/2\)
the contact is only at 1, hence the removed cost is \(1/(2k)\).
This requires \(1/2<R\le11/20\), also impossible.

Here is the small gap argument. An elliptic inverse diagonal \(D\)
exceeds one only if \(D\ge4/3\). If \(D>2\) then \(D\ge12/5\).
Remove the node in its tree and write
\(D=(1-\sum b_a^2 D'_a)^{-1}\) with adjacent bond cosines \(b_a\)
and remaining neighbor diagonals \(D'_a\). If the sum exceeds \(1/2\)
with at least two terms it is at least \(1/4+1/3\). With one term
use the label gap at 5, the bound \(D'_a\ge4/3\) for label 4, or
induction on \(D'_a>2\) for label 3. Thus the sum is at least \(7/12\).
A single contact of cost greater than \(1/2\) now costs at least \(3/5\).
Two contacts cost at least \(7/12\) unless both are half contacts on
singletons, when their cost is \(1/2\). Three cost at least \(3/4\).

The consequence at a mixed vertex is simple. If \(W\) is its displacement
in the two directions at the unit base, each positive slack is at least
\(F\) evaluated on the same ray. Nonnegative entries of the dual Gram
matrix give
\[
             F\le \|W\|/\|\omega_j+\omega_k\|.                 \tag{10}
\]
This estimate also applies to a tail projection \(W\) if precisely the
two indicated tail slacks are positive.

## Following the two sides of a narrow region

Let \(p\) be the mark, \(f\) the isolated normal and
\(c=A p-Vf,\ V=\sqrt{1+A^2}\). Suppose \(0<A\le1/100\).
The opposite finite vertex is \(p'=Vp-Af\). Its isolated normal
is \(c\), with \(f=A p'-Vc\). At either base \(P=p,p'\)
write \(d\) for its isolated normal and \(d'\) for the opposite one.
All other incident normals stay fixed. Any asserted finite corner below
with independent normals and a common timelike ray really is a vertex.
Indeed the positive definite Gram inverse is nonnegative, so projecting
an interior point onto the common line adds a nonnegative combination
of the normals and preserves strict negativity against **every** other
wall. The projection is future timelike.

Use the prefix vectors \(u_i\) of \(B_l\). For each \(1\le i\le9\)
the tail after dropping \(i\) is \(B_r\), \(r=l-i\ge12\), on the
last \(r\) coordinates. Put \(j=r-6,\ k=r-1\) in this tail and
write \(u'_a,\omega'_a\) for its unit directions and duals.
We claim there is an actual vertex represented by
\[
       P-a u_i-W,\quad a\le1,\quad
       W\in\mathbb R_{>0}u'_j+\mathbb R_{>0}u'_k,\qquad
       \|W\|\le\sqrt3 A.                                     \tag{11}
\]
The choice of side \(P\) may depend on \(i\). We keep the same
\(p,x,F\) for the nine comparisons.

### At least one finite axis endpoint

Choose such a side. The wall at the endpoint has unit normal
\[
    g=G P-B u_i-v,\qquad v\perp P,u_i,\quad
    Q=\|v\|^2<1,\qquad B=\sqrt{G^2+1-Q}.
\]
The endpoint is \(P-t u_i,\ t=G/B\). The retained normals determine
\(v\) by the inverse Gram formula on the deleted diagram. Write
\(\gamma=-g\cdot d,\ H=-g\cdot d'\), so \(AG=H+V\gamma\ge1/2\).
The tail part \(v_T\) is either zero or \(u'_1/\sqrt2\), since a
positive cost below one in \(B_r\) requires a half contact at 1.

Put \(\rho^2=1-t^2=(1-Q)/(G^2+1-Q)\). We can arrange
\[
   \rho^2\le3A^2\quad(v_T=0),\qquad
   \rho^2\le A^2\quad(v_T\ne0).                              \tag{12}
\]
Indeed \(Q\) includes the tail cost and every additional positive
contact outside the tail contributes at least \(1/4\).
Use \(G\ge1/(2A)\) if there is such a contact, or
\(G\ge1/(\sqrt2 A)\) in either case. The only remaining situations
have \(\gamma=0,\ H=1/2,\ G=1/(2A)\) and \(Q=0\) or \(1/2\)
from the tail alone. Switch to the opposite side with the same
\(g\). Its new time coefficient is \(VG\), its new isolated contact
is \(1/2\), its tail is unchanged and its new cost is \(Q+1/4<1\).
Its endpoint is finite and actual by the projection argument, and
(12) holds there.

At this finite endpoint the tail remains a \(B_r\) component or is
the final segment of a longer \(B\) component. Indeed a spherical
diagram of this rank containing the double end must have type \(B\).
The polygon test counts \(j,k\) from that end, so it gives a mixed
vertex as in (11) with the stated positive coefficients. The retained
walls include \(d,g\) and every original chain node except \(i\)
and the two selected tail nodes. Their equations give
\[
       a=t-v_T\cdot W/B,\quad S=\|W\|,\qquad
       S^2\le1-a^2\le\rho^2+2t\, v_T\cdot W/B .
\]
When \(v_T=0\) this proves (11). Otherwise
\(v_T\cdot W\le S/\sqrt{2j}\) since the first \(j\) coordinates
of \(W\) agree. Using \(B\ge G\ge1/(2A)\) gives
\(S^2\le A^2+4AS/\sqrt{2j}\). For \(j\ge6\) the positive root
is at most \(\sqrt3 A\).

### Both axis endpoints ideal

Write \(q=P-u_i\) on either side. The \(n-1\) retained normals
at \(q\) form a spherical diagram of full Euclidean link rank.
They omit exactly one wall from each affine factor. Let \(g\)
be the omitted wall completing the factor containing the tail.
Write \(g=Gq-v\) as above with \(Q=1\). By the same inverse
diagonals, the only possible tail parts are
\(u'_1/\sqrt2,u'_1,u'_2\). The first permits other components to
join the tail. The full affine factor has type \(\widetilde B\)
or \(\widetilde C\), by its rank and double end.

At least one side has \(AG\ge1/\sqrt2\). In fact the opposite
ideal endpoint satisfies
\[
          -g\cdot(VP-Ad-u_i)=(V-1)G-A\gamma
                     =A(H-\gamma)/(V+1)\ge0 .
\]
So \(AG<1/\sqrt2\) forces \(\gamma=0,H=1/2\). If this happens
on both sides, write the other data with primes. Both \(v,v'\)
are supported on the common retained chain, with scalar product
at least \(1/2\) from the tail alone and nonnegative contribution
from the remaining chain. The two walls are distinct since each
misses the opposite endpoint. This contradicts
\[
          0\le -g\cdot g'=(V-1)GG'-v\cdot v'
                        <1/8-1/2 .
\]

On the side with larger \(G\) retain \(g,d\) and all original
chain nodes except \(i\) and the two selected tail nodes. This
defines a polygon at \(q\). Indeed its cusp link is an interval,
as we have omitted two nodes from this factor and one from each
other factor. The sides through \(q\) restore \(j\) or \(k\).
A triangle would have an opposite wall missing \(q\) but meeting
the two endpoints. It must touch the affine factor, by pairing
with its positive null sum. Yet either deletion \(j,k\) must
leave a cost at most one there. Deletion of \(j\) gives a right
\(B_6\) excluding all positions past \(j+2\). Deletion of \(k\)
leaves a left \(B\) or \(D\) of rank at least \(k\). Positions
through \(j+2=k-3\) have inverse diagonals at least six on its
stem, and any remote terminal or fork diagonals are at least
\(k/2>4\). This excludes every possible contact.

Consequently the polygon has a mixed vertex as above. Now
\(1-a=v_T\cdot W/G\) and \(v_T\cdot W\le\sqrt{2/j}\,S\).
Hence \(S^2\le2\sqrt{2/j}\,S/G\), giving
\(S\le4A/\sqrt j<\sqrt3 A\). This proves (11) in all cases.

## Nine linear constraints

For the tail pair in (11),
\(\|\omega'_j+\omega'_k\|^2=6j+2k=8r-38\). At the original
mark write \(y_i=x\cdot u_i>0\). Interiority yields
\(0<x\cdot f<A/V\), so \(F(P)/A\ge1-A^2\) on both sides.
Using (10), (11) and the norm of the part of \(x\) perpendicular
to \(u_i\) gives
\[
 1-10^{-4}-\sqrt{3/(8(21-i)-38)}
 \le y_i+\tfrac{\sqrt3}{100}\sqrt{1-y_i^2}.                  \tag{13}
\]
This uses the same interior vector for every row. The square root
can be eliminated once. Take
\[
 h=(832,337,252,206,175,150,129,110,90)/1000,\qquad
 b_i=\frac{\sum_{a=1}^i h_a}{\sqrt i}.
\]
The right hand function in (13) is increasing on \([0,b_i]\)
and its value at \(b_i\) is smaller than the left side for all nine
indices. The [rational checker](../../scripts/check_nearest_obstruction.py)
bounds the radicals outwards. Thus the nine linear prefix bounds are
\[
               \sum_{a=1}^i x_a\ge\sum_{a=1}^i h_a .
\]
Multiply by \(h_i-h_{i+1}\), with \(h_{10}=0\), and add. The
single supporting inequality
\(\|x\|^2\ge2h\cdot x-\|h\|^2\) then yields
\(\|x\|^2\ge\sum h_i^2>1\), a contradiction. All later
coordinates have zero multiplier.

This calculation addresses the indicated small-\(A\) range only.
The other disconnected possibilities still require a covering argument.
