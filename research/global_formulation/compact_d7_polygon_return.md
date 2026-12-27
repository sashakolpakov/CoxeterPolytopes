# The entire polygon retaining the common \(D_7\)

Use the [proved opening restrictions](compact_d9_opening_rows.md) at the selected \(D_9\) diameter endpoint \(p\). In one-based indexing let \(K=\{n_3,\ldots,n_9\}\), \(F=P\cap K^\perp\), and \(\chi=-n_1\cdot w_1=1/y_1\), so \(1<\chi\le8/7\). The original long tip \(n_1\) and its pure opposite \(w_1\) are perpendicular to \(K\). The compact two-dimensional face \(F\) is a polygon in \(H^2\). Its \(n_2\) side goes from \(p\) on \(n_1\) to the opposite vertex on \(w_1\), since it retains exactly \(K,n_2\). The cyclic order of the sides is therefore \(n_1,n_2,w_1,v_1,\ldots,v_{m-3}\), with \(v_{m-3}=w_2\) and \(m\ge4\). Every \(v_j\) is an original facet and all are distinct. An arbitrary facet perpendicular to \(K\) gives an actual side of \(F\). Indeed projection of a point in its relative interior to \(K^\perp\), followed by normalization, preserves that incidence and the strict inequalities of all other walls outside \(K\), by inverse positivity and acuteness.

## Side types and transitions

For an original facet \(v\) bounding \(F\), put \(\beta_v=(-e\cdot v)_{e\in K}\), \(C=G_K^{-1}\), and write \(\bar v\) for the projection to \(K^\perp\). The interior of this side has spherical normal diagram \(K+v\). A connected finite rank-eight diagram containing the trivalent \(D_7\) must be \(D_8\) or \(E_8\). Deleting the new node shows a single simple attachment to the long tip in the former case, or to a fork leaf in the latter. The disconnected case is a perpendicular wall. In the unit-root convention \(C_{ll}=2\) at the long tip \(l=n_3\), \(C_{ss}=7/2\) at either fork leaf, and \(C_{ls}=1\). The second wall \(n_2\) has \(\beta_{n_2}=\tfrac12 e_l\). This gives the following complete side types.

| \(K+v\) | \(\|\bar v\|^2=1-\beta_v^TC\beta_v\) | \(c_v=\beta_{n_2}^TC\beta_v\) |
|---|---:|---:|
| \(D_7+A_1\) | \(1\) | \(0\) |
| \(D_8\) | \(1/2\) | \(1/2\) |
| \(E_8\) | \(1/8\) | \(1/4\) |

At a corner shared by sides \(u,v\) the full diagram \(K+u+v\) is spherical. Both sides cannot attach to \(K\). Their connected rank-nine extension would have to be \(D_9\), where the two additional nodes extend the long arm in succession, so only one touches the old \(D_7\). If \(v\) gives \(E_8\), the whole \(E_8\) is orthogonal to \(u\); the polygon angle is \(\pi/2\). If \(v\) gives \(D_8\), the other wall is either orthogonal to it and to \(K\), or extends its long arm by one simple bond. After normalizing \(\bar v\) the projected angle is \(\pi/2\) or \(\pi/4\). Two perpendicular-to-\(K\) sides retain their original label, allowing every integer \(m_{uv}\ge2\). This proves that this particular face is a Coxeter polygon. Its sides attached to \(K\) are pairwise nonconsecutive. The number of perpendicular sides is therefore at least the number of attached sides. The corners of \(n_2\) at \(n_1,w_1\) have angles \(\pi/4,\pi/2\), respectively.

## The signed circuit on every return side

Apply the [missing-face circuit argument](compact_missing_face_circuits.md) to each \(v_j\). The polar vertices for \(n_1,n_2,w_1,v_j\) are in that cyclic order. Normalizing the projected side normals at a strict interior point of \(F\) places them in an affine polar plane. The diagonal \([n_1,w_1]\) crosses \([n_2,v_j]\) in their relative interiors. Undoing the positive rescalings and projecting back to the original walls gives an elementary signed relation with negative support exactly \(n_1,w_1\) and positive support exactly \(K,n_2,v_j\). The seven coefficients on \(K\) are strictly positive by the connected inverse \(C\) and the simple contact of \(n_2\) with \(n_3\). Eliminating \(K\) gives the unique relation on the four planar polar vertices. The eleven original walls have rank ten and every coefficient in that relation is nonzero.

For each return wall \(v\) set \(a=-n_1\cdot v\), \(b=-w_1\cdot v\), \(g=-n_2\cdot v\). The residual of \(\bar n_2\) perpendicular to \(n_1,w_1\) is
\[
 t=\bar n_2-\frac{n_1+\chi w_1}{2(\chi^2-1)},\qquad
 t^2=\frac12+\frac1{4(\chi^2-1)}.
\]
Indeed the two pairings of \(\bar n_2\) with the end walls are \(-1/2,0\). The vector \(t\) vanishes on their polar chord and pairs positively with \(\bar n_2\). It pairs strictly negatively with every \(\bar v\) on the complementary open boundary interval. Since \(\bar n_2\cdot\bar v=-g-c_v\), this gives
\[
                 a+\chi b < 2(\chi^2-1)(g+c_v).
\]
In particular \(g+c_v>(49/30)(a+b)\). If \(v\) is adjacent to neither end side, both \(a\) and \(b\) exceed \(\|\bar v\|\). To see the strictness, normalized projected normals have pairwise nonpositive products by the Schur formula. A positive definite pair has a common point in the polygon by projecting an interior point to its intersection; a pair of product \(-1\) gives a feasible null ray, contradicting compactness. Hence disjoint polygon sides have unit-normal product strictly below \(-1\). The signed comparison for a middle return wall strengthens to
\[
          g+c_v >\frac{\|\bar v\|}{2(\chi-1)}\ \ge\ \tfrac72\|\bar v\|.
\]
In particular an interior return wall perpendicular to \(K\) has \(-n_2\cdot v>7/2\). For \(m\ge5\) there are \(m-5\) middle return sides. At least \(\lfloor(m-5)/2\rfloor\) are perpendicular to \(K\), by the transition rule.

## Bounds involving the actual diameter

Write \(\Delta\) for the diameter of the ambient chamber and \(r=\operatorname{sech}\Delta\). The common perpendicular of \(n_1,w_1\) has endpoint
\[
       y=\frac{n_1+\chi w_1}{\sqrt{\chi^2-1}}
\]
on \(w_1\). This is future unit timelike, pairs nonpositively with every original wall, and is perpendicular to \(K\). Thus \(y\in F\). Purity of the first opposite gives \(-p\cdot w_1=\sinh L_1=\sqrt{2\chi^2-1}\). With \(Y=y_1^2\) one obtains
\[
 \cosh\Delta\ge -p\cdot y=\chi\sqrt{\frac{2\chi^2-1}{\chi^2-1}},\qquad
 (2-Y)r^2\le Y(1-Y),\qquad Y+r^2\le1.
\]
The weak inequalities allow \(y\) itself to be a diametral vertex. Since \(Y=2(1-\tanh^2 L_1)\) and \(E=1-r^2\), the last comparison gives \(2\tanh^2 L_1+E\ge2\) on a \(D_9\) observation. Any averaged use must use that same \(D_9\) occupation on both terms.

The sharper inequality also survives averaging without introducing additional variables. Write \(m\) for the mass of the \(D_9\) observations, \(Y=2(m-\mathbb E[\tanh^2 L_1])\) and \(R=m-E_{D_9}\), with both integrals taken on that same mass. Then
\[
  \begin{pmatrix}2(2m-Y)&2m\\ 2m&m+Y-R\end{pmatrix}\succeq0 .
\]
For one unit-mass observation its first diagonal is positive and its determinant is \(2[Y(1-Y)-(2-Y)r^2]\). The pointwise PSD matrices add under integration, including at zero total mass. The [comparison checker](../../scripts/check_compact_d7_return_radius.py) evaluates this matrix in the original coordinates and tests the underlying foot calculation on pure disjoint edges in the known eight-dimensional chamber.

Gauss–Bonnet gives \(\operatorname{area}(F)=(m-2)\pi-\sum\theta_j\ge\pi(m/2-7/4)\) using the known \(\pi/4\) corner and acuteness at every other corner. The whole polygon lies in the sector at \(p\) of angle \(\pi/4\) and radius \(\Delta\), whose hyperbolic area is \((\pi/4)(\cosh\Delta-1)\). Consequently \(2m-6\le\cosh\Delta\). This count permits unbounded facet number as the diameter varies.

## A local quadrilateral satisfying the short-edge data

For \(\chi=11/10\), choose disjoint unit geodesic normals \(n_1,w_1\) in \(H^2\) with product \(-\chi\). Set \(D=\chi^2-1=21/100\). Their common perpendicular has feet \(x=(w_1+\chi n_1)/\sqrt D\) and \(y\) as above. Take its unit spacelike normal \(v\) and the two further points
\[
 p=(\cosh u)x-(\sinh u)v,\qquad q=(\cosh s)y-(\sinh s)v,
 \qquad \sinh s=1/\sqrt{2D},\quad \sinh u=\chi/\sqrt D.
\]
The unit normal \(m_2=(\sinh s)y-(\cosh s)v\) vanishes on \(p,q\), pairs to \(-1/\sqrt2\) with \(n_1\) and to zero with \(w_1\). The polygon bounded by \(n_1,m_2,w_1,v\) is the compact Lambert quadrilateral with vertices \(p,q,y,x\). Its diameter has cosine \(-p\cdot y=\chi\sqrt{2+1/D}<11\). Indeed the remaining five pairwise cosines are \(\chi,\cosh u,\cosh s,\chi\cosh s,\sqrt2\chi\), all smaller.

Embed the plane orthogonally to a Euclidean \(D_7\) with unit-root Gram \(G_K\). Put \(\bar n_2=m_2/\sqrt2\) and add the \(K\)-component with one simple bond at its long tip. Its squared norm is \(1/2\), so \(n_2\) is a unit normal. The ambient contacts are \(n_1\cdot n_2=-1/2\) and \(w_1\cdot n_2=0\); \(-n_2\cdot v=\sqrt{71/42}>1\) gives a dotted second opening. The eleven-wall window has four spherical polygon corners, a \(D_9\) corner at \(p\), and exactly the short positive return circuit above.

There are arbitrarily distant points satisfying all eleven local wall inequalities. Take a unit vector \(z\in\operatorname{span}(K)\) strictly inside its negative Weyl chamber. At \(y\) one has \(-y\cdot n_2=1/(2\sqrt D)=5/\sqrt{21}>1/\sqrt2\ge z\cdot n_2\). Hence \((\cosh t)y+(\sinh t)z\) remains inside the eleven half-spaces for every \(t\ge0\). Its distance from \(p\) is unbounded. This example establishes compatibility of the local polygon with the diameter lower threshold and with the spherical link and circuit data tested here. Compactifying this nine-dimensional window by additional original facets is a separate geometric problem.
