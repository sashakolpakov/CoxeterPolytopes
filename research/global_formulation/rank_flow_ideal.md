# Excluding an ideal maximum with finite denominator \(38/25\)

This is a proposed geometric lemma for the marked vertex argument.
It uses the elementary cusp geometry of Guo, Kolpakov and Zheng, Part III,
in the [identified edition](extremal_vertex_transfer.md), and the two
purely geometric arguments for repeated \(\widetilde E_8\) factors in
[the variance note](extremal_ideal.md). It does not use the source's
computed branch exclusions or its final certificates. The proof needs
independent review.

## Statement and normalization

Let \(P\) be a finite-volume hyperbolic Coxeter polytope of dimension
\(n\ge22\). Use the Lorentz form with time coordinate first and outward
unit facet normals. At each ideal vertex \(u\), take the positive Gram
kernel on each affine component with minimum mark one. Its marked sum
of the corresponding normals is future null on the ray of \(u\).
Use the smallest such multiple on that ray as \(\nu_u\).

For every interior unit hyperboloid point \(z\), put \(C=38/25\).
The claim is that **no ideal vertex maximizes**
\[
 H_z(p)=-\langle z,p\rangle/C\quad(p\text{ finite}),\qquad
 H_z(u)=-\langle z,\nu_u\rangle\quad(u\text{ ideal}).
\]
In particular if \(E\) is the largest \(-\langle z,p\rangle\) over
finite vertices, then \(C(-\langle z,\nu_u\rangle)<E\) for every cusp.
The proof treats equality in the maximizing comparison as allowed.
At a finite maximum an ideal endpoint with minimal vector
\(s(p-u_i)\) therefore gives \(s(1-x\cdot u_i)<1/C\) for \(z=E(p-x)\).
This is the denominator used here. Changing it back to 2 would require
a stronger estimate.

## Geometry in the frame of the supposed maximum

Assume that \(u\) is an ideal maximum. In particular it would still
maximize if the finite denominator were increased to 2. Thus the
unmodified necessary estimates in the variance note apply. Send
\(\nu_u\) to the standard vector \(N=(1,0,\ldots,0,1)\) at infinity.
Write \(z=(q,z_0)\) in upper half-space, \(z_0>0\), and set
\(d(X)=|X-q|^2+z_0^2\) on the horizontal space. The vertical walls
bound the product \(L\) of the affine simplices of the link. Write
\(h_T N\) for the marked sum on factor \(T\). Then \(h_T\ge1\) and
some \(h_T=1\). We omit tildes from affine types when discussing \(L\).

For clarity the local inputs from Part III are recalled here. A wall
missing a cusp pairs negatively with its minimal vector with absolute
value at least \(1/2\), by expanding the minimizing sum. All terms
are nonnegative in the negative pairing and some contact is positive.
For a nonvertical hemisphere with center \(b\) and radius \(R\), the
distance of \(b\) from vertical wall \(i\), measured into \(L\), is
\(R\beta_i\) where \(\beta_i\) is the negative pairing of the two
normals. Hence \(b\in L\). In factor \(T\) the simplex altitude at
vertex \(X_i\) is \(h_T/m_i\), where \(m_i\) is the mark opposite
that vertex. Its center projection has barycentric coefficients
\(R m_i\beta_i/h_T\). In particular
\[
 h_T/R=\sum_{i\in T}m_i\beta_i .
\]
For distinct walls a positive contact is \(1/2\), \(1/\sqrt2\), a
larger Coxeter cosine, or at least 1. These facts give \(R\le2\).

At every product vertex \(X\) consider the vertical edge. At its lower
end of finite height \(t\), comparison with \(u\) gives
\[
 d(X)\le f(t)=2Ct-t^2\le C^2=2.3104.
\]
Indeed the negative pairing of \(z\) with the finite point is
\((d(X)+t^2)/(2z_0t)\) and \(H_z(u)=1/z_0\).
At an ideal end write the minimal vector as \(sN_X\), where
\(N_X=((|X|^2+1)/2,X,(|X|^2-1)/2)\). A minimizing affine component
there has just one nonvertical wall \(c\), since the retained vertical
diagram is elliptic of full rank \(n-1\). Pairing with \(N\) gives
\(s=\mu_c/R\), with \(\mu_c\) its mark in that component. Pairing with
the vertical wall omitted in any factor gives \(s h_T/m_j\ge1/2\).
Consequently
\[
 d(X)\le 2/s=2R/\mu_c,\qquad d(X)\le4h_T/m_j .
\]
These comparisons initially give \(d(X)\le4\). Convexity then gives
\(d(b)\le4\), while interiority of \(z\) gives \(d(b)>R^2\).
Thus \(R<2\). On a factor of height one the next possible positive
sum after \(1/2\) is at least \(1/\sqrt2\) by the affine mark lists.
It follows that
\[
 R\le\sqrt2,\qquad d(X)\le 2\sqrt2<2.829 .
\]
Here and below decimal constants are rationals. If \(1<R<\sqrt2\)
then \(R\le\sec(\pi/5)=\sqrt5-1\). Indeed the only other possible
single summand below one apart from the mark-one cosines and
\(1/\sqrt2\) is \(\sqrt3/2\). In particular \(9/8<R<\sqrt2\)
implies \(R\ge2/\sqrt3\), since \(\cos(\pi/7)>8/9\).

Write \(g=|X-b|^2-R^2\) for any known hemisphere. For \(g<0\)
it cuts the edge at \(t^2=-g\). For \(g=0\) the end is ideal.
For \(g>0\) a finite end has \(t^2\le g\) and an ideal end has
\(d(X)\le 2g/R\). For the finite claims use the acute cone at a
product vertex and the mutual wall inequality for any other hemisphere,
\[
 R^2+(R')^2\le |b-b'|^2\le |X-b|^2+|X-b'|^2 .
\]
For the ideal claim the missing wall has negative pairing
\(sg/(2R)\ge1/2\). These are the gap comparisons of Part III.

## Centers of hemispheres of radius \(\sqrt2\)

Every such center \(b\) is a vertex of the product. Otherwise at every
product vertex \(X\) some incident vertical wall has positive distance
from \(b\), at least \(R/2\). The function
\[
 d(X)-|X-b|^2
\]
is affine. Its values at vertices would be at most \(C^2-1/2\) for
finite ends and at most \(2\sqrt2-2\) for ideal ends. Both are below
2, whereas at \(b\) its value is \(d(b)>2\). At this product vertex
the finite cutting height is \(R=\sqrt2\), so
\[
 2<d(b)\le 2C\sqrt2-2<2.30 .
\]

Suppose an ideal end uses a minimizing wall \(c\) of radius \(\sqrt2\)
and mark one. This holds, in particular, whenever \(d(X)>2.473\), by
the radius gap and \(2(\sqrt5-1)<2.473\). We describe precisely how
its center can differ from \(X\).

In each changed factor the barycentric formula gives exactly one
positive retained contact of \(c\), at the node \(i\) of its center.
In an unchanged factor there are none. A mark-one node in an affine
diagram is a leaf, except in an affine cycle. In a cycle of at least
three nodes the two neighbors remain connected after deletion of \(c\).
They would lie in the same retained factor, which cannot give two
contacts. Hence exactly one factor changes. If \(j\) is its position
at \(X\) and \(D_{ij}\) the squared unit-height distance, then
\[
 h_T=\sqrt2\,m_i\beta_i,\qquad h_T^2 D_{ij}=2.
\]
Here \(\beta_i\) is an affine leaf bond. At a mark-one leaf its
possibilities are \(1/2,1/\sqrt2,1\). A bond \(1/\sqrt2\) at such
a leaf requires affine \(C\), with finite type \(B\) after deletion
of the leaf. These assertions follow directly from the affine diagrams,
including the parallel pair for the last bond.

## Variance and the repeated exceptional factors

Use the independent distributions of Part III, table
`three:tab:measure`. The following table records the parameters needed
below. Rank two of the \(B,C\) series is counted as \(C_2\).
In a row with several selected positions, masses are equal unless
specified otherwise.

| Affine factor | Selected positions | Unit variance \(V_T\) |
|---|---|---:|
| \(A_r,\ r\ge1\) | all | \(r(r+2)/(6(r+1))\) |
| \(B_r,\ r\ge3\) | fork leaves of mass \(p=r/[4(r-1)]\) each, far end of mass \(1-2p\) | \(r^2/[8(r-1)]\) |
| \(C_r,\ r\ge2\) | ends | \(r/4\) |
| \(D_r,\ r\ge4\) | four leaves | \((r+2)/8\) |
| \(E_6,E_7\) | mark-one leaves | \(8/9,3/4\) |
| \(E_8\) | nodes 3 and 8 | \(1/2\) |
| \(F_4,G_2\) | ends | \(1/2,1/3\) |

Write \(V=\sum_T V_T\), \(V_H=\sum_T h_T^2 V_T\) and let \(D\)
be the maximum of \(d\) on the product of the selected sets. Then
\[
 V\le V_H < \mathbb E d(X) \le D .
\]
The strict slack includes \(z_0^2\). At a selected maximum each
coordinate independently maximizes its squared distance to \(q_T\).
Thus the decreases in expectation on resampling individual coordinates
add. The same variance lower bound holds in any subproduct, with the
fixed contribution included only once.

We invoke here the two sections **Two factors of type**
\(\widetilde E_8\) and **Three factors of type** \(\widetilde E_8\)
of [the variance note](extremal_ideal.md). Their comparison uses finite
denominator 2, valid because the current ideal maximum also maximizes
with that denominator. The three-factor argument excludes three or
more copies. With exactly two, the fixed contribution outside the pair
is less than \(3/4\) at every fixed product vertex. The remaining
rank is at least five and its variance is at least \(3/4\) by the
table. Indeed a single factor of rank at least five costs that much,
and lower bounds at ranks one through four are
\(1/4,1/3,1/2,1/2\). Averaging gives a contradiction.
These two elementary arguments are the only earlier branch exclusions
used here.

For later rank estimates, outside \(E_8\) a collection of rank \(r\)
with \(k\) copies of \(E_7\) has variance
\[
 (r-k)/8+\sum_{T\ne E_7}(V_T-r_T/8).
\]
The differences in the sum are zero for \(F_4\), \(1/12\) for
\(G_2\), \(r_T/[8(r_T-1)]\) for \(B\), and at least \(1/8\) in
the other cases. In particular an odd remaining rank costs an
additional \(1/8\) or more.

## One \(E_8\) factor

Call its height \(h\), and fix farthest selected positions in the
other factors. Write \(w\) for their squared distance contribution
including \(z_0^2\). Their rank is at least 13. We have \(w>3/2\),
and \(w>19/12\) unless the remaining product is \(E_7^2\).
Indeed, zero copies of \(E_7\) give at least \(13/8\), and one
copy leaves rank at least six. At rank six the excess over \(6/8\)
is at least \(1/12\), since \(F_4\) alone cannot supply rank six.
Two copies with any other factor give at least \(7/4\).
Averaging over the two selected \(E_8\) positions gives
\(h^2/2+w<2.829\), so \(h^2<2.658\).

Use the numbering in the variance note, with central mark 6 and
arms of marks \((3),(4,2),(5,4,3,2,1)\). The marked Gram matrix
is the weighted tree Laplacian. The squared unit distance along
a path is the sum of \(2/(m_i m_j)\) on its edges. In particular
\(D_{08}=5/3,\ D_{68}=4/3,\ D_{03}=D_{06}=1/3\) and
\(D_{36}=D_{30}+D_{06}=2/3\).

For \(j=0,6\), if the end is finite with \(t\le h/\sqrt3<C\),
average positions \(j,8\) with masses \(3/4,1/4\). Completing the
square in the \(E_8\) coordinate gives
\[
 w\le \tfrac34 f(h/\sqrt3)+\tfrac14d(8)-\tfrac3{16}D_{j8}h^2
 \le \tfrac14d(8)+
 \begin{cases}
 C^2/3 & j=0,\\
 3C^2/8 & j=6 .
 \end{cases}
\]
The two quadratic coefficients before maximization are \(-9/16\)
and \(-1/2\), with common linear coefficient \(\sqrt3 C/2\).

The mark 6 at node 0 excludes an ideal end by \(2h/3<w\).
The displayed bound there would be less than \(3/2\). Thus
\(t_0>h/\sqrt3\). We include the resulting center calculation.
For its cutting hemisphere put \(k=h/R<\sqrt3\). A single contact
at node 8 gives \(t_0^2/h^2\le 2-D_{08}=1/3\).
At a mark 3 the bound is \(4/9-1/9=1/3\) or less.
At mark 2 on node 7 it is \(1-2/3=1/3\), and at node 3 a
contact above \(1/2\) gives at most \(1/2-1/3\).
Higher marks violate the bound on \(k\). Multiple contacts can
only use 8 and one of 3 or 7. Their contribution to squared
displacement divided by \(h^2\) is at least \(D_{08}/(4k^2)\)
by the acute cone at 0, so
\(t_0^2/h^2\le(1-5/12)/k^2\le7/27\).
Thus the center projects to node 3 and \(R=h\).
The normalized squared displacement outside this factor is less
than \(1/3\) since \(D_{03}=1/3\) and \(t_0^2/h^2>1/3\).
At 6 the same hemisphere therefore cuts at positive squared height
at most \(h^2/3\). The displayed bound at 6 gives
\[
 w < 2.829/4+3C^2/8 < 19/12 .
\]

It remains to handle the two outside \(E_7\)'s. In this case
\(d(8)\le2.48\). Otherwise the end at 8 is ideal with minimizing
mark one and radius \(\sqrt2\). Its center changes a single factor.
Changing an \(E_7\) requires height at least \(\sqrt2\), since
the selected deletion leaves finite \(E_7\), excluding the
\(1/\sqrt2\) bond, and all its marks are integral. This would
give \(w>2(3/4)+3/4\). Changing \(E_8\) similarly requires
height at least \(\sqrt2\) since deletion at 8 leaves finite
\(E_8\). We already have \(h=R\le\sqrt2\) for the hemisphere
at 3. Equality forces the new center at a mark 2 node at squared
unit distance 1 from 8, hence at 7, since \(D_{38}=2\).
Write \(Q<1/3\) for the normalized outside displacement of the
first center. The second center agrees with the fixed outside
coordinates. Thus their squared distance is
\(2D_{37}+2Q<8/3\), smaller than the sum 4 of squared radii.
This proves the asserted cap.
Now \(w\le2.48/4+3C^2/8<3/2\), a contradiction.

## No \(E_8\) factor

In rank \(r=n-1\ge21\) the variance is at least \(5/2\) except
for \(E_7^3\). With at most one \(E_7\) use the rank estimate
directly. With two and rank 21 the remaining rank seven is odd.
With three and further factors the extra variance is at least
\(1/4\). Four copies already give 3.

For \(E_7^3\), we have \(D>9/4\). If the maximizing end is
finite, \(f(5/4)<9/4\) gives \(t>5/4\), hence \(R=\sqrt2\).
The center coincides with the maximizing product vertex since
\(R^2-t^2<1/2\) and a different vertex would have a positive
wall distance at least \(R/2\). In a height-one factor change
to its other selected position, at squared distance 3.
The resulting gap is 1, so the new value of \(d\) is at most
\(\max(f(1),2/\sqrt2)=2.04\). Averaging in just that factor at
the maximum bounds \(\mathbb E d\) by \((2.3104+2.04)/2<9/4\).
If instead the maximizing end is ideal its minimizing mark is one
and \(R>9/8\). At \(R=\sqrt2\) a changed \(E_7\) requires
height at least \(\sqrt2\), giving \(V_H\ge3\). For \(R<\sqrt2\)
some height is at least \(R\). Otherwise every \(h_T/R<1\)
forces the projected center to be a mark-one vertex, with its
only contact \(h_T/R>1/\sqrt2\). No such contact can remain
at the lower mark-one node, so all these nodes must be omitted
and the center would equal the ideal position. This is impossible.
Thus \(V_H\ge9/4+(3/4)(4/3-1)=5/2\), whereas
\(D\le 2(\sqrt5-1)<5/2\).

For every other product the maximizing value \(D>5/2\) uses an
ideal end with a minimizing mark-one wall of radius \(\sqrt2\).
Denote its center by \(b\). The single changed factor has height
less than \(\sqrt2\) unless it is an interval, since all other
variances are at least \(1/3\) and \(5/2+1/3>2\sqrt2\).
An interval has height \(\sqrt2\) in a change and will be treated
separately. The same restrictions hold at any selected position
of value above 2.473 in this product.

Here is the full list of possible changes under these restrictions.
The elementary distance checks use the marked Gram matrix. On
an affine tree each edge contributes reciprocal conductance
\(1/(m_i m_j\beta_{ij})\) to squared unit distance, where
\(\beta_{ij}\) is its bond cosine.

* For \(h_T<\sqrt2\), the height formula leaves mark 1 with
  \(\beta_i=1/\sqrt2\), or mark \(\sqrt2\) or \(\sqrt3\)
  with \(\beta_i=1/2\). These give heights \(1,1,\sqrt{3/2}\)
  respectively. The first requires retained finite type \(B\).
  This rules out \(A,D,E_6,E_7\), whose selected deletions
  have their corresponding finite types and whose marks are integral.
* In \(B_l\), the only possibility is a change between the two
  fork leaves. A far-end deletion leaves \(D_l\) (type \(A_3\)
  at \(l=3\)), ruling out the mark-one center in that case.
  A center at the far end and deletion of a fork leaf would
  require \(l/2=2\), the squared distance between those ends.
  At \(l=4\) adjoining the half bond to the far end of the
  retained \(B_4\) gives affine \(F_4\) with the new terminal
  mark \(\sqrt2\), contrary to the lower mark one.
* In \(C_l\) the squared unit distances along the chain are
  one per edge. The center is two steps from the selected end.
  For \(l=2\) this is the opposite end. For \(l=3\) the other
  selected end has squared distance 1 to the center. Larger
  ranks cost too much. At \(l=4\) the remaining rank at least
  17 costs at least 2 by the rank estimate, including the odd
  premium at rank 17 with two \(E_7\)'s. For \(l\ge5\) use
  \(l/4+3\max(0,21-l)/28>2\sqrt2\).
* For \(F_4\) the marks are \((1,2,3,2\sqrt2,\sqrt2)\).
  Only its ends qualify. The squared edge distances in order
  are \(1,1/3,1/6,1/2\). For \(G_2\) they are \(1,1/3\)
  with marks \((1,2,\sqrt3)\). Its two ends have squared
  distance \(4/3\), so the height squared must be \(3/2\).
  In either case the change is between the two selected ends.

For the change at the **maximum**, the outside contribution \(w\)
exceeds the outside variance. An interval or \(G_2\) leaves rank
at least 19, of variance at least \(9/4\). This follows from
\((r-k)/8\) and the odd premium at rank 19 with two \(E_7\)'s,
or directly with three or more. Then \(d(b)<2.30,\ d(X)<2.829\)
give a distance between their moving coordinates less than
\(\sqrt{0.05}+\sqrt{0.579}<\sqrt2\), impossible.

A change in \(C_2\) or \(F_4\) has \(w>2\) by \(V\ge5/2\).
Use the node at squared distance one from both ends (the middle
of \(C_2\), or the second node of \(F_4\) counted from mark one).
Its finite cutting height is one, giving \(d\le 2.04\).
Its distance one from \(b\) would be less than
\(\sqrt{0.30}+\sqrt{0.04}<1\). For \(C_3\) resampling gives
at most \((2.829+2.04)/2<5/2\), since the other end is at
squared distance one to the center. This leaves a \(B_l\) change.

## The fork leaves

At the opposite fork leaf the value is \(d(b)<2.30\).
Its mass is \(p=l/[4(l-1)]\), with \(1/4<p\le3/8\).
Even this one drop gives
\[
 V_H < (1-p)2.829+p\,2.30 < 2.70 .
\]
We record the rank arithmetic for products containing a \(B_l\).

* With two \(B\)'s the variance is above 2.70. At rank 21
  with two \(E_7\)'s, rank seven must accommodate at least
  two \(B\)'s, giving \(B_3+B_4\) or \(2B_3+A_1\), and
  variance at least \(3/2+9/16+2/3\). Otherwise with at most
  two \(E_7\)'s the rank bound plus two premiums gives
  \(5/2+2/8\) or more. With three \(E_7\)'s even a single
  \(B\) gives at least \(9/4+9/16\).
* With one \(B\) the variance is at least \(121/48\).
  Moreover below 2.542 the only possibility is \(B_7+2E_7\).
  The rank bound plus one premium gives \(5/2+1/8\) or more
  except at rank 21 with two \(E_7\)'s, or with three or more
  \(E_7\)'s already handled. In the exceptional rank-seven
  remainder \(B_7\) has variance \(49/48\). For \(l=3,4,5,6\)
  the remaining ranks \(4,3,2,1\) cost at least \(1/2,1/2,1/3,1/4\)
  respectively. For \(l=4\) even \(2/3+1/2\) suffices, and
  in all four cases the sum including \(3/2\) exceeds 2.542.

Let \(D_f\) denote the value at the far end of this \(B_l\) with
the other coordinates unchanged. If \(D_f\le2.473\), averaging gives
\[
 V_H < 2.473+p(2.829+2.30-2\cdot2.473)<2.542 .
\]
Thus the product must be \(B_7+2E_7\) and \(h_B=1\). If
\(D_f>2.311\), this far end is ideal and its lower minimizing
mark is one, with \(R>9/8\). For \(R=\sqrt2\) no change is
possible, since a far-end deletion does not permit a fork change
and an \(E_7\) of height \(\sqrt2\) would exceed the variance budget.
For \(R<\sqrt2\), any \(E_7\) of height at least \(R\) adds at least
\(1/4\) to \(V\), again impossible. With all heights less than \(R\),
the \(E_7\) centers are forced to be their omitted vertices as before.
In \(B_7\), the sum \(1/R\) lies strictly between \(1/\sqrt2\)
and 1. It requires a unique mark-one contact above \(1/\sqrt2\),
which cannot be retained at the lower mark-one node. Thus it
cannot occur at the far-end deletion. This proves \(D_f\le2.311\),
giving the contradiction
\[
 V_H<2.311+p(2.829+2.30-2\cdot2.311)<121/48 .
\]

Finally let \(D_f>2.473\). A different factor must change there,
since there is only one \(B\) and the far position cannot use it.
This factor cannot be \(C_3\), whose variance \(3/4\) plus the
cost at least 2 of rank at least 18 exceeds 2.70. In every other
possibility the new center occupies a selected position of mass
\(1/2\) in the changed factor and has value below 2.30. The
decrease \(D_f-2.30\) is a lower bound for the corresponding
coordinate decrease even after returning the \(B\) coordinate to
its original fork, by additivity of \(d\). Therefore
\[
 \begin{aligned}
 V_H
 &< p(2.829+2.30)+(1-2p)D_f-\tfrac12(D_f-2.30)\\
 &\le 2.30+p(2.829-2.30)<121/48 ,
 \end{aligned}
\]
using \(1-2p\le1/2\). This exhausts the possible maximizing
positions and proves the claimed ideal exclusion.

The conclusion applies to a single maximizing vertex. It gives no
exclusion of the ideal vertices that occur elsewhere in a polytope.
It leaves the finite-maximum argument at denominator \(38/25\) open.
