# Can the same angular comparison be used at every rank?

This is an alternative to the shorter [two-row argument](README.md#the-two-rows-that-cover-infinitely-many-ranks).
The question is whether the two weights in the [angular proof](compact_angular_uniform.md)
can be held fixed throughout the unbounded range. The comparison
in dimension \(n\) is made at all vertices of one compact chamber,
using one interior point \(z\). We use the signs and the notation
of that proof. In particular \(H=-z\cdot p\) at a vertex \(p\),
\(X_i\) is the height on its unit dual \(U_i\), and the released
walls at a polygon corner have bond indicator \(e_{ij}\).

Take a least counterexample to the compact bound eight. In every
rank \(n\ge11\), descent gives meeting labels two and three and
flagness. The two sums at a vertex are
\[
 \begin{split}
 V_{\rm ang}&=\sum_{i<j} Z_{ij}^2
       \left(\Delta_{ij}/2-\pi(1+e_{ij})/5\right),\\
 V_{\rm len}&=\sum_i(H^2-X_i^2)
       \left(\tfrac12\operatorname{arcosh} c_i-
                                  \operatorname{artanh}(X_i/H)\right).
 \end{split}
\]
Here \(c_i\) is the corresponding diagonal of the inverse Gram.
The sums of these functions over the chamber are both nonpositive.
The angular functional to test is
\[
                         V=V_{\rm ang}+V_{\rm len}/2 .
\]
The two global coefficients are \(1,1/2\). The lift is the
same one used for the two sums, before averaging at all the
vertices. Only the pointwise proof of positivity can change with
the rank.

## Why the components are paths from thirteen on

The [descent argument](README.md#why-only-two-unrestricted-dimensions-remain)
already gives \(A,D,E\) components. A fork contains \(D_4\).
The inverse Gram of \(D_4\) has central diagonal four, leaf
diagonals two and off-diagonal entries one between leaves.
A wall giving a facet of this face is either perpendicular to
all four walls or attached by one simple bond at one leaf.
Indeed clearing the four normals must leave positive square.
A wall of the latter kind has projected length \(1/\sqrt2\).

At a pair of meeting facets in the face the projected cosine
is less than one. It is unchanged if both are perpendicular,
and is zero or \(1/\sqrt2\) if one attaches. Two attachments
at the same leaf give at least one. At different leaves the
cosine can only be \(1/2\), coming from two originally
orthogonal walls. These calculations use the same inverse
Gram projection as for a pair of label four. The face is
compact Coxeter of dimension \(n-4\), impossible by minimality
when \(n\ge13\).

## Counting turns inside a vertex

Normalize \(H=1\) temporarily. In the Klein chart with centre
\(z\), give each projected edge direction the sign of its product
with one random Euclidean vector of uniform direction. Two
directions at a corner have Euclidean angle \(\pi-\Delta_{ij}\).
To see this, intersect the plane of the hyperbolic polygon with
the Klein chart. The outward normals to the two lines in this
Euclidean plane are the normals to the sides projected into
the tangent space at the projected centre. Indeed the normal to
the chart, restricted to the Lorentz span of the polygon, is
the projection of \(z\) to that span. This also shows that no
Coxeter assumption on the polygon is used.

Thus the probability that both edges receive a positive sign
is \(\Delta_{ij}/(2\pi)\). For any subset \(I\) with \(l\)
directions, if \(a\) of its signs are positive then
\[
 \sum_{i<j\in I}\Delta_{ij}/2
  =\frac{\pi}{2}\mathbb E\left[\binom a2+\binom{l-a}2\right]
  \ge \frac{\pi}{8}\left(l(l-2)+\mathbf1_{\{l\ {\rm odd}\}}\right).
\]
This is the elementary count at a single vertex. The common
squared polygon weight can be included exactly.

Take the [walk weights](compact_angular_walks.md) on the old
wall diagram, now of sum \(H^2=1\). For a walk visiting precisely
\(J\), put \(I=J^c\) and \(l=|I|\). Include the constant walk
of weight \(-z^2\) at \(J=\varnothing\). Then
\(Z_{ij}^2=\mathbb P(i,j\in I)\) and
\(1-X_i^2=\mathbb P(i\in I)\). The induced
forest on \(I\) has at most \(l\) bonds, including at \(l=0\).
Dropping the parity bonus and subtracting the charges therefore
gives, for \(s=\mathbb E l\),
\[
 V_{\rm ang}\ \ge\ \frac{\pi}{40}\mathbb E[l(l-14)]
                    \ \ge\ \frac{\pi}{40}s(s-14).             \tag{1}
\]

## An analytic estimate on the whole unbounded range

Let \(r\) be the largest rank of a path and put \(k=n-r\).
On a path of rank \(d\) the Gram of the unit duals has largest
eigenvalue \((d+1)/2\). Indeed if \(C\) is the inverse Gram,
its entries at \(i\le j\) are \(2i(d+1-j)/(d+1)\).
Its row sums \(i(d+1-i)\) are \((d+1)/2\) times its diagonal.
For the Gram of unit duals the vector of square roots of
these diagonals is therefore a strictly positive eigenvector.
The largest absolute eigenvalue is bounded by this one by
dividing each coordinate of an eigenvector by the corresponding
positive coordinate and using the largest ratio in absolute value.
The component spans are orthogonal. Thus
\[
 s=n-\sum_i X_i^2\ge n-(r+1)/2=(n+k-1)/2 .
\]
Here we used that the total squared norm of the spatial
projection of the centre is less than one.

At each edge end \(i\) write \(u=\operatorname{artanh}X_i\)
and \(B=\tfrac12\operatorname{arcosh}c_i\). If \(u>B\),
\[
 \tfrac12(u-B)\operatorname{sech}^2u
 \le 2(u-B)e^{-2u}\le e^{-1}e^{-2B}\le 3/(8c_i).
\]
Also \((1-X_i^2)\operatorname{artanh} X_i\le1/2\) by
the [edge estimate](compact_angular_length.md). Use the first
bound on one longest path and the second on the other \(k\)
directions. The reciprocal diagonals sum on that path to
the harmonic number \(\mathcal H_r\), by partial fractions.
It follows that for \(n\ge32\)
\[
 V\ge\frac3{160}(n+k-1)(n+k-29)
                         -\frac{k}4-\frac38\mathcal H_n>0 .
\]
Indeed \(\mathcal H_n\le9/2+(n-32)/32\). Put \(u=n-32\).
The resulting lower bound is \(9/160\) plus positive
multiples of \(u,k,(u+k)^2\). This proof uses no rank cutoff
on the proposed chamber.

## Finite comparison for the shorter paths

Use the unnormalized \(H\) again. At each component take the
wall heights \(f\), its Gram \(G\), inverse \(C\) and \(v=Cf\).
In these coordinates \(X_i^2=v_i^2/c_i\) and the component
uses squared norm \(v^\top Gv\). In particular \(v\ge0\).
When both directions are in this component, the exact formula
\[
 Z_{ij}^2=H^2-(v_i,v_j)
                 (C_{\{i,j\},\{i,j\}})^{-1}(v_i,v_j)^\top
\]
uses the inverse of a two by two principal submatrix of \(C\).
On a cross pair subtract \(X_i^2+X_j^2\) from \(H^2\) instead.
Substitute these expressions into the
[linear support for each turn](compact_angular_perspective.md)
and the [upper tangent on each length](compact_angular_length.md).
The result within component \(T\) is
\(A_T H^2-v^\top M_Tv\). All support parameters may be chosen
independently. The powers and sample values in the
[checker](../../scripts/check_compact_angular_tail.py) are
only proposals for rational tangency points.

Distinguish one largest component \(T\) of rank \(r\), allowing
ties. Let \(k=n-r\). At its \(i\)th direction use the same
lower bound \(a_iH^2-b_iX_i^2-c'_i X_j^2\) with every outside
direction \(j\). On all pairs between distinct outside components
use \(aH^2-b(X_i^2+X_j^2)\). Thus the leading constant becomes
\(A_T+k\sum_i a_i\) and each outside component \(U\) of rank
\(d\) receives the constant
\(A_U+d(k-d)a/2\). The diagonal corrections to add to the
subtracted matrices are \(kb_i/c_i\) at the leader and
\((\sum_i c'_i+(k-d)b)/c_j\) outside.

Minimize the resulting constant \(L\) over decompositions of
the remaining rank \(k\) by adding one component at a time.
When checking the matrix at an outside occurrence reserve it
first and minimize over the remaining rank \(k-d\). Check
\(L>0\) and \(LG-M\) positive definite on the respective
components, with the corrected \(M\). The identity
\(H^2=-z^2+\sum v^\top Gv\) gives \(V>0\).
Decreasing entries before the integer pivot test is valid
because all \(v_i\ge0\). The recurrence admits every rank and
every multiplicity and does not require a prescribed forest.
It makes no inference on the unrestricted cases in dimensions
nine and ten. Independent review of the geometry remains pending.
