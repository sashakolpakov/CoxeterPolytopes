# A bound on the variance of the number of ascending edges

Use the [angular lift](compact_angular_model.md) of every compact
hyperbolic Coxeter chamber in dimension nine or ten, with the same
interior centre, normalization, incidence data and all 26 feature
coordinates. The [new rows](compact_angular_signs.py) use the
[ordinary](compact_angular_links.md) and [walk-weighted](compact_angular_weighted.md)
face counts already present. They also apply in dimension eight.
These are proposed necessary conditions pending independent review.

## All incident directions use one centre

Write \(\delta=-z^2>0\) and \(H=-z\cdot p\) at a unit vertex
\(p\). Let \(U_i\) be the unit outward duals of its incident
normals, so that \(-U_i\) are the inward edge directions. Put
\[
 K_{ij}=U_i\cdot U_j,\quad X_i=-z\cdot U_i,\quad
 h_i=H^2-X_i^2,\quad
 B_{ij}=\frac{H^2 K_{ij}-X_i X_j}{\sqrt{h_i h_j}} .
\]
Here \(K\) is entrywise nonnegative by inverse positivity and
\(h_i\ge\delta\). In the Klein chart \(-z\cdot x=1\), the edge
directions are proportional to \(-H U_i+X_i p\). Thus \(B\) is
their Euclidean unit Gram. This also computes \(B\) on any face
through \(p\), by keeping just its directions.

For such a face retain the incident walls \(J\), release the
directions \(I=J^c\), and put \(m=|I|\). Its squared projection
height \(Z_J^2\) satisfies
\[
 Z_J^2=H^2-X_I^\top K_I^{-1}X_I=\delta+e_J,\qquad
 e_J=f_J^\top G_J^{-1}f_J .
\]
Indeed the Lorentz span of the face splits as the line of \(p\)
and the span of the \(U_i\) for \(i\in I\), and is also the
orthogonal complement of the retained normals. Here \(G_J\) is
their Gram and \(f_J\) their wall heights. By Cauchy in the
metric \(K_I\), with \(D=\operatorname{diag}(h_i^{-1/2})_{i\in I}\),
\[
              B_I\succeq Z_J^2 D K_I D.                         \tag{1}
\]

Choose a uniformly random linear orientation in the chart and
let \(s_i\) be the sign on edge \(i\) at \(p\). Two signs
disagree with probability \(\arccos B_{ij}/\pi\) by restricting
the random direction to their plane. Therefore
\[
        A_I=\mathbb E\left(\sum_{i\in I}s_i\right)^2
            =\frac2\pi\sum_{i,j\in I}\arcsin B_{ij}.
\]
For a fixed \(m\)-face \(P_J\), count the minima and maxima of
each polygon, once each. At a vertex with \(a\) ascending edges
their combined count is
\(\binom a2+\binom{m-a}2=((2a-m)^2+m(m-2))/4\).
Consequently
\[
         \sum_{p\in P_J} A_I=8 f_2(P_J)-m(m-2) f_0(P_J).
\]
Here sums over points of faces are over their vertices. In
dimensions zero and one take \(f_2=0\).

## The diagonal and the off-diagonal contribution

Use entrywise powers, with the zeroth power the all-ones matrix.
By the Schur product theorem, (1) gives for every integer \(r\ge0\)
\[
 B_I^{\circ(2r+1)}
           \succeq Z_J^2\, B_I^{\circ 2r}\circ (D K_I D).
\]
Sum all entries by testing on the all-ones vector. Each term on
the right is nonnegative, so retain its diagonal for every \(r\)
and its off-diagonal part for \(r=0\). The odd Taylor coefficients
of \(\arcsin\) are positive, the first is one, and their sum is
\(\pi/2\) by convergence at one. This proves
\[
 A_I\ \ge\ Z_J^2\left(\sum_{i\in I}\frac1{h_i}
       +\frac2\pi\sum_{i\ne j\in I}\frac{K_{ij}}{\sqrt{h_i h_j}}\right).
                                                               \tag{2}
\]
The second sum counts both orders. This gives a quantitative
refinement in addition to the elementary parity estimate. It
does not require that the face itself be Coxeter.

## Ordinary and weighted rows

Suppress the common normalization in all sums. For each \(J\)
use the nonnegative [walk weight](compact_angular_walks.md)
\(w_J\), including \(w_\varnothing=\delta\). Put
\[
 V_m=\sum_{\dim P_J=m} w_J f_0(P_J),\quad
 F_m=\sum_{\dim P_J=m} w_J f_2(P_J),\quad
 L_m=8F_m-m(m-2)V_m,\quad
 E=\sum_m mV_m=\sum_{p,i} h_i .
\]
Thus \(V_n=\sigma\), \(F_n\) counts polygons with the ordinary
weight, and \(\sum_m V_m=\sum_p H^2\) is the variable 'total'.
Write \(L=\sum_m L_m\). For each vertex and direction
\(\sum_{J:\,i\notin J} w_J=h_i\). Multiplying (2) by \(w_J\)
and summing, the diagonal part alone gives
\[
            L\ \ge\ n\sigma+
            \sum_{p,J\ne\varnothing,\,i\notin J}
                          \frac{w_J e_J}{h_i}.                  \tag{3}
\]
Indeed \(Z_J^2=\delta+e_J\), so the constant \(\delta\) contributes
one copy per direction. The sums over \(J\) at a vertex use only
subsets of its own incident walls.

For \(m<n\), \(0\le w_J\le e_J\) on that slice. Each summand
in the second term of (3) is at least \(2s w_J-s^2 h_i\)
for \(s\ge0\) when the support is connected. Disconnected supports
have weight zero and need no charge. Let \(b_m\) bound the number
of connected supports of size \(k=n-m\) avoiding a fixed edge
direction. Use \(b_1=b_n=1\), \(b_{n-1}=n-1\), and otherwise
\[
                        b_m=m-1+\min(k-1,3).
\]
Indeed deleting one direction leaves a spherical forest on \(n-1\)
nodes. A component of rank \(r\ge k\) contributes at most
\(r-k+\min(k-1,3)\). This holds for paths. On a fork remove
one leaf of a shortest arm, leaving a path on \(r-1\) nodes.
Subtrees containing the removed leaf also contain the central
node, and distribute the other \(k-2\) nodes on two arms, one
of length at most two. This gives at most \(\min(k-1,3)\)
additional choices. The component bounds sum to at most the
displayed bound.

Define \(T_m(s)=2smV_m-b_m s^2 E\). Then (2) gives
\(L_m\ge T_m(s)\) for each \(m<n\), and (3) gives
\(L\ge n\sigma+\sum_{m<n}T_m(s_m)\) with parameters chosen
independently in positive dimensions. For \(m=n\), (2) with
weight \(\delta\) gives the diagonal term
\(\sum_{p,i}\delta^2/h_i\ge T_n(t)\), the linear tangent to
\((n\sigma)^2/E\). All rows are homogeneous and are valid at
the zero assignment as well.

For \(2\le m\le n-2\) a second bound on the denominator uses
the actual component sizes. In a component \(D\) let \(c_D\)
count connected \(k\)-subsets and \(c_{D-i}\) count those avoiding
node \(i\). Suppress the component-count class. In the tangent
for \(L_m\) one may replace \(b_m E\) by
\[
 m\sum_D c_D\,m_D-\sum_{D,i}c_{D-i}x_{Di}
                         -\sum_{D,T}c_D \rho_T v_{TD}.
\]
Here \(m_D,x_{Di},v_{TD}\) are the occurrence mass, squared
direction height and first-component energy on ordered distinct
occurrences from the [angular model](compact_angular_model.md).
Indeed each support inside \(D\) contributes
\(mH^2-\sum_{i\notin J} X_i^2\) to the denominator. For every
other component \(T\) the subtracted sum there is at least
\(\rho_T\) times its energy. Use \(\rho_T=1\) in rank one,
\(41/25\) for the dihedral pool and \(5/4\) otherwise.
Indeed write \(C\) for its inverse Gram. The matrix of the
sum of \(X_i^2\) on the nonnegative wall heights is
\(C\operatorname{diag}(1/C_{ii})C\). Its off-diagonal entries
are at least twice those of \(C\) by the two endpoint terms.
Its diagonal entry at \(u\) is
\(C_{uu}(1+\sum_{i\ne u}K_{ui}^2)\). Outside rank one a neighbor
gives \(K_{ui}\ge1/2\) by eliminating all other nodes of the
spherical Gram. In the dihedral pool \(K_{ui}\ge4/5\).

All bounds on \(L_n\) and \(L\) above may also add
\[
 C(t)=\frac7{11}\sum_{p,i} a_i(2t\delta-t^2h_i),\qquad
          a_i=\sum_{j\ne i}a_{ij},\quad 0\le a_{ij}=a_{ji}\le K_{ij}.
\]
Use only the off-diagonal term on the empty support. Apply
\(\sqrt{h_i h_j}\le(h_i+h_j)/2\) and the tangent for
\(\delta^2/((h_i+h_j)/2)\), then sum both orders. All coefficient
lower bounds are applied to nonnegative terms **before** taking
this tangent. The program takes the symmetric lower bounds from
the [inverse Gram enclosures](compact_angular_dual.md), rounded
down to thousandths, zero between components and \(4/5\) on
the dihedral pool. For \(\sum a_i\delta\) count components at
vertices with their ordinary weight, combining the split dihedral
columns. For \(\sum a_i h_i\) use the component occurrence masses
and subtract the corresponding squared direction heights.

## A second estimate when ordinary weight is small

Apply (1) on every support as above, now only to the linear
Taylor term. This gives \( (2/\pi)n\sigma+C(t)\) for that
term in \(L\) after dropping the extra diagonal costs of (3).
The diagonal part of the remaining series contributes exactly
\((1-2/\pi)E\). To bound its negative part, for \(0\le u\le1\)
use
\[
  (1-u^2)(\arcsin u-u)
          \le u^3/6-11u^5/120\le u^2/11 .
\]
The first inequality follows by the decreasing Taylor coefficients.
The maximum of \(u/6-11u^3/120\) is \(\sqrt{20/33}/9<1/11\).

Every pair contributes with total weight
\(W_{ij}=\sum_{J:\,i,j\notin J}w_J\), the squared projection
height of its polygon. For \(k=K_{ij}\) the two-direction
projection formula gives
\[
        W_{ij}=\frac{h_i h_j(1-B_{ij}^2)}{H^2(1-k^2)} .
\]
When \(B_{ij}<0\), the cost before multiplying by \(2/\pi\)
is therefore at most
\[
 \frac{(X_i X_j-kH^2)^2}{11H^2(1-k^2)}
       \le \frac{(1-k)(X_i^2+X_j^2)}{44}.
\]
Indeed \(0<X_iX_j-kH^2\le(1-k)X_iX_j\) and
\(X_i^2+X_j^2\le(1+k)H^2\) by the largest eigenvalue on
the two directions. Counting both orders and using
\(7/11<2/\pi<100/157\) gives the additional row
\[
 L\ \ge\ \frac7{11}n\sigma+C(t)+
          \left(1-\frac{100}{157}\right)E
          -\frac{100}{157\cdot22}
              \sum_{p,i}(n-1-a_i)X_i^2 .
\]
One may retain the extra diagonal term of (3) in the linear
Taylor term. It contributes an additional
\((7/11)\sum_{m<n}T_m(s_m)\), since its unlinearized value is
nonnegative.

The control uses the stored eight-dimensional chamber. It
reconstructs projection heights from the actual Gram inverses,
recovers connected support weights by subtraction, and checks
the diagonal inequality (2) before tangency on the whole chamber
and on each positive-dimensional face of connected support.
It checks the component bounds on the denominators directly
and evaluates the generated
rows in the quadratic field. These measurements on one example
are separate from the uniform argument.
