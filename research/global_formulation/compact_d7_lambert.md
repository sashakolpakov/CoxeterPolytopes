# An exact eleven-wall realization of the four-sided D7 return

At a marked \(D_9\) vertex in dimension nine, write the long stem as
\(n_1,\ldots,n_7\) and attach the fork leaves \(n_8,n_9\) to \(n_7\).
Put \(K=(n_3,\ldots,n_9)\). The two opposite walls are \(w_1,w_2\).
There is an explicit Lorentzian configuration in which the face cut out by
\(K\) is a compact quadrilateral. Each corner has a spherical rank-nine
link. The first opening lies above the lower endpoint of the retained
disjoint branch. [Opening conventions](compact_d9_opening_rows.md) ·
[Return-side constraints](compact_d7_polygon_return.md).

## The Gram matrix and the complete polygon

Give the eleven original walls unit norm. Set the products of the eight
\(D_9\) edges to \(-1/2\). The other two nonzero off-diagonal entries are
\[
 n_1\cdot w_1=-h=-9/8,\qquad
 n_2\cdot w_2=-\gamma=-7/\sqrt{34}.
\]
Here \(\gamma^2=\tfrac12+1/(4(h^2-1))=49/34\). The \(D_7\) subspace
is positive definite and orthogonal to \(n_1,w_1,w_2\). These last
three normals have inertia \((2,1)\), so together with \(K\) they
span a nondegenerate Lorentzian space of dimension ten. The original
eleven normals satisfy the unique relation
\[
 \frac{32}{17}n_1+\frac{36}{17}w_1
 =n_2+n_3+n_4+n_5+n_6+n_7+\tfrac12(n_8+n_9)+\gamma w_2.
\]
Pairing with the ten independent generators checks the relation and
constructs \(n_2\) with its prescribed norm and products. Its projection
to \(K^\perp\) is
\(\bar n_2=(32n_1+36w_1)/17-\gamma w_2\) and has squared norm \(1/2\).

For \(X\in K^\perp\) take \(x=-X\cdot n_1,\ y=-X\cdot w_1,\ t=-X\cdot w_2\).
The sum \(n_1+w_1\) is timelike. Orient the sheet and rescale by \(x+y=1\).
Then the four remaining wall inequalities are exactly
\[
 0\le x\le1,\qquad y=1-x,\qquad
 0\le t\le (32x+36y)/(17\gamma).
\]
The four corners in this affine plane are shown in cyclic order. The full
incidence at each corner consists of the displayed pair together with \(K\).

| Corner | Additional walls | \(X^2\) at \(x+y=1\) | Full corner link |
|---|---|---:|---|
| \(q\) | \(n_1,n_2\) | \(-32/49\) | \(D_9\) |
| \(q_1\) | \(n_2,w_1\) | \(-64/49\) | \(D_8+A_1\) |
| \(q_{12}\) | \(w_1,w_2\) | \(-64/17\) | \(D_7+2A_1\) |
| \(q_2\) | \(w_2,n_1\) | \(-64/17\) | \(D_7+2A_1\) |

Every corner is strictly timelike and all four belong to the same
sheet, so convexity gives the entire affine quadrilateral inside the
hyperbolic plane. Its angles in that order are
\(\pi/4,\pi/2,\pi/2,\pi/2\), by the normalized projected products.
All eleven inequalities hold at every corner. A relative interior point
with \(x=y=1/2\) and \(t=(32x+36y)/(34\gamma)\) moves into the
strict interior of all eleven halfspaces after subtracting \(b/10000\),
where \(b=N_K G_K^{-1}\mathbf1\) and the columns of \(N_K\) are the
physical \(K\) normals.

The Gram distances on \(qq_1,qq_2\) give
\[
 \cosh^2 L_1=81/32,\qquad \cosh^2 L_2=98/17,\qquad
 (\tanh^2 L_1)(\tanh^2 L_2)=1/2 .
\]
In the marked-opening units \(y_1=1/h=8/9>7/8\),
\(\operatorname{sech}^2L_1=y_1^2/2\) and
\(\operatorname{sech}^2L_2=1/(4\gamma^2)\).
This checks the two physical initial edges and their common polygon.

## Which compactness condition forces a further wall?

The only two pairs of disjoint walls in this arrangement are
\(S_1=\{n_1,w_1\}\) and \(S_2=\{n_2,w_2\}\).
Every subset avoiding both pairs is contained in one of the four spherical
corner links. Any proper subset containing a dotted pair is independent,
since the sole dependence uses all eleven walls. Its span contains a
timelike vector, so its Gram signature is \((s-1,1)\) for \(s\) walls.
The full Gram inertia is \((9,1,1)\).

A genuine bounded chamber has a signed circuit with negative side exactly
\(S_2\). This would express \(\alpha n_2+\beta w_2\), with
\(\alpha,\beta>0\), as a positive combination of other physical walls.
The only dependence on these eleven has negative side \(S_1\) and positive
side \(K\cup S_2\). Thus additional walls are required. In particular,
using only these eleven Gale rows, the complement of \(S_2\) has a strictly
positive dependence in the homogeneous Gale transform, since it contains
entries of both signs in the one-dimensional Gale space. The resulting
formal coface \(S_2\) contradicts its dotted product. A strict positive
complement test for the full compact chamber must use the other physical
walls. [Signed missing-face circuit proof](compact_missing_face_circuits.md).

The additional wall must have a nonzero contact with \(K\). The coefficients
of \(b=N_K G_K^{-1}\mathbf1\) on the connected spherical \(K\) are
positive. Its products with the seven \(K\) normals equal \(1\),
its product with \(n_2\) is strictly negative, and its products with
\(n_1,w_1,w_2\) vanish. Pairing the required circuit for \(S_2\) with \(b\)
forces one of its positive walls outside the eleven to have negative
product with \(b\). Such a wall has a negative product with some \(n_k\)
in \(K\). Every side and corner of the quadrilateral already has its full
simple incidence, so the extra wall is disjoint from the preserved polygon.
The same pairing argument applies to any missing-face circuit whose
negative side has nonpositive products with \(b\), including a strict one.

The eleven halfspaces alone give an unbounded chamber. At \(q\), remove
any one \(K\) wall from the incident nine. In this intersection the
geodesic ray departing \(q\) can meet neither \(w_1\) nor \(w_2\), as it
remains in both \(n_1^\perp\) and \(n_2^\perp\). The example realizes
the indicated local cycle while leaving its other edges open.

The [exact checker](../../scripts/check_compact_d7_lambert.py) constructs
the model over \(\mathbb Q(\sqrt{34})\), checks all 2,048 principal signatures,
all eleven inequalities at every corner, a strict interior point, and the
homogeneous Gale test on both marked missing pairs. Its receipt binds the
input sources. A compact completion remains open.
