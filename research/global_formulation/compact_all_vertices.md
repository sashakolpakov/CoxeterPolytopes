# One height per face of a compact chamber

Take a compact Coxeter chamber with unit outward wall normals and an
interior point. Use the same positive linear functional \(F=-z\cdot{}\)
as in the [marked comparison](compact_wall_flow.md). Write
\(\delta=-z^2>0\). The scale of \(z\) will cancel here. The
comparisons below do not require any vertex to maximize \(F\).

For the ambient walls \(S\) containing a face, put
\[
  f_i=F(n_i),\quad C_S=(n_i\cdot n_j)_{i,j\in S}^{-1},\qquad
  Z_S^2=\delta+f_S^\top C_S f_S .
\]
The projected centre is the normalization of
\(z+\sum_{i\in S}(C_S f_S)_i n_i\). Its squared length is
\(-Z_S^2\). It is future timelike by its inner product with \(z\).
The coefficients added are nonnegative by inverse positivity,
so every other wall has strictly negative inner product with it.
In particular the projected centre lies in the relative interior.
All corners of the face give **the same** \(Z_S^2\).

At a vertex \(p\) with incident set \(I\) of size \(n\), put
\(H=F(p)\), so \(Z_I^2=H^2\). Write \(U_i\) for the unit duals of
its normals and \(X_i=F(U_i)\). Then \(-U_i\) points along edge
\(i\). For an edge and a two-face through \(p\) we have
\[
 \begin{split}
   Z_{I-i}^2&=H^2-X_i^2,\\
   Z_{I-i-j}^2&=H^2-P_{ij},\qquad
   P_{ij}=\frac{X_i^2-2k_{ij}X_iX_j+X_j^2}{1-k_{ij}^2},\\
   k_{ij}&=U_i\cdot U_j
         =\frac{(C_I)_{ij}}{\sqrt{(C_I)_{ii}(C_I)_{jj}}}.
 \end{split}
\]
Indeed the two differences of squares are the energies of the
restrictions of \(F\) to the released spans. Here \(0\le k_{ij}<1\)
is the cosine of the **plane angle of the two-face**. It need not be
a Coxeter cosine.

## Across an edge

For an edge of length \(L\) between \(p,q\) write \(J=F(q)\),
\(X=F(U_{p})\), \(Y=F(U_q)\) using the unit dual at each end.
Put \(w=\tanh(L/2)\). The edge has one projected centre. If the
distances to it are \(a,b\ge0\), then \(a+b=L\) and
\[
 (H,X)=Z_{I-i}(\cosh a,\sinh a),\qquad
 (J,Y)=Z_{I-i}(\cosh b,\sinh b).
\]
Consequently
\[
 H^2-X^2=J^2-Y^2,\qquad X+Y=w(H+J),\qquad
 H-J=w(X-Y).
\]
In particular, summing over oriented edges with **any** nonnegative
weight that is unchanged by reversal gives
\[
 \sum (X-wH)=0,\quad
 \sum H(X-wH)\ge0,\quad
 \sum(X^2-w^2 H^2)\ge0 .
\]
For the middle inequality add the two terms of a single edge to get
\((H-J)(X-wH)=w(1-w^2)(X-Y)^2/2\). The last follows by adding the
two nonnegative squares \((X-wH)^2\) to the middle inequality
multiplied on each edge by \(2w\). In these formulas each summand
includes its chosen weight. The first equality cannot in general
be multiplied by the height of the starting vertex.

## Across a polygon

For a two-face with \(m\) vertices and common \(Z=Z_{I-i-j}\), use
the [angular inequality](compact_polygon_heights.md) at all corners,
with the same parameter \(\tan(\pi/m)\). The result is
\[
 \boxed{\quad
 \sum_{p\text{ on the face}} \frac{1-k_{ij}}{1+k_{ij}} H^2
       \ \ge\ m\cot^2(\pi/m)\, Z^2 .
 \quad}                                                        \tag{1}
\]
Indeed the corresponding linear inequality bounds \(mZ\cot(\pi/m)\)
by the sum of \(H\sqrt{(1-k_{ij})/(1+k_{ij})}\), and Cauchy gives
(1). Both \(i,j\) refer to the two directions in this face at the
current corner. One may replace \(m\) inside the cotangent by any
lower bound at least three. Thus three rows with coefficients
\(1/3,1,1+2/\sqrt5\) cover triangles, quadrilaterals and the whole
tail of five or more sides.

A useful check is the compact right-angled case. Here the projected
side normals of each polygon are still unit and orthogonal at
each corner, so \(m\ge5\) by its positive area. All the \(k_{ij}\)
vanish, and at each vertex
\(\sum_{i<j}P_{ij}=(n-1)(H^2-\delta)\).
Sum (1) over all polygons and divide by the sum of \(H^2\) over
vertices. This gives
\[
         \binom n2(1-\tan^2(\pi/5)) < n-1 .
\]
Since \(1-\tan^2(\pi/5)=2\sqrt5-4>2/5\), we get \(n\le4\).
For \(n=1\) the conclusion holds directly. The same argument in
the general case must account for all three classes of polygons
and for nonorthogonal directions at every vertex.

## A second constraint from the two sides at the corner

For each edge of this polygon write
\(B_i^2=Z_{I-i}^2-Z^2\) for the squared height of its unit
side normal in the polygon. Both endpoints of the edge have
the same \(B_i\). In the plane the normals make an angle of
cosine \(-k_{ij}\). Hence
\[
    H^2-Z^2 =
       \frac{B_i^2+2k_{ij}B_i B_j+B_j^2}{1-k_{ij}^2}.
\]
Multiplying by \((1-k_{ij})/(1+k_{ij})\) and adding the
\(Z^2\) term gives the identity
\[
  \frac{1-k_{ij}}{1+k_{ij}} H^2 =
    \frac{Z_{I-i}^2+Z_{I-j}^2}{1+k_{ij}} - Z^2
       - \frac{k_{ij}}{(1+k_{ij})^2}(B_i-B_j)^2.
\]
Thus (1) implies an inequality solely in edge and polygon masses,
\[
     \sum_{\rm corners}\frac{Z_{I-i}^2+Z_{I-j}^2}{1+k_{ij}}
               \ \ge\ m\csc^2(\pi/m) Z^2.                        \tag{2}
\]
Every edge of the polygon occurs twice. Keeping the discarded
square gives the stronger identity in (1). For a class of corners
with different angle values and signed bounds on its coefficients,
both (1) and (2) may be useful.

## A marginal that uses only connected components

Give a vertex weight \(H^2\) and let \(M=\sum H^2\) over all
vertices. Record, for each spherical component \(D\), one occurrence
per copy at the vertex. Use the original labelling or average the
labels over diagram symmetries. Its contributions are \(H^2/M\)
and \(f_D f_D^\top/M\). Denote their sums by \(m_D,Q_D\).
Then
\[
   \sum_D |D|m_D=n,\qquad
   \sum_D\operatorname{tr}(C_D Q_D)=1-\delta\,\#V/M <1.
\]
For an arbitrary dihedral label one can retain the energy itself
as an integral before taking any label bounds.

There are two simple ways to count the \(Z^2\)'s. For \(i,j\) in
one component the contribution of \(H^2-Z^2\) is
\(\operatorname{tr}((C_D-C_{D-i-j})Q_D)\), extending the smaller
matrix by zeros. For all pairs in distinct components together it is
\[
        \sum_D(n-|D|)\sum_{i\in D}
             \operatorname{tr}((C_D-C_{D-i})Q_D).
\]
Indeed each such pair has \(P_{ij}=X_i^2+X_j^2\). No product of
averages is involved. The corresponding \(H^2\) mass of the latter
pairs is \(\frac12\sum_D |D|(n-|D|)m_D\).

Write \(M_a,Z_a\) for the sums of \(H^2/M,Z^2/M\) on any chosen
class \(a\) of corners. Partition each by the three possibilities
\(t=3,4,5+\) and impose (1) after summation for each \(t\). For
example, if \(k_a^-\) is a lower bound for the cosine throughout
the class, use
\[
    \sum_a \frac{1-k_a^-}{1+k_a^-}M_{a,t}
                 \ \ge\ c_t \sum_a Z_{a,t}.
\]
The values of \(c_t\) are the three cotangent squares in (1).
For a polygon of \(m\) sides the contribution to the right sum
before multiplication by \(c_t\) is exactly \(mZ^2/M\).
One can therefore impose lower counts of angle types, normalized
with the **same** \(Z^2/M\) on all corners of the polygon. Using
\(H^2/M\) in that count without a further estimate would fail.
The common weights also permit conditioning on properties of the
retained diagram. Scalar nonnegativity of the entries of \(Q_D\)
and matrix positivity are both valid. Scalar restrictions to fixed
test vectors give the LP version.

## Which corners have positive cosine

Two directions at a vertex have positive cosine precisely when
the released walls are connected in its incident diagram. This
follows from the inverse Gram walk expansion. For a triangle, in
the union of its retained walls and three side walls take a minimal
empty intersection. It contains all three side walls since any
two of them meet in the face. This is a connected diagram of
order at most five by the [minimal intersection argument](compact_endpoint_reach.md).
A spanning tree connects the three marked walls. Among the
three pair paths, at most one passes through the third wall.
At least two corners thus have positive cosine, with path
length at most three. The sum of lengths of two paths avoiding
the third wall can be bounded by five. Indeed if no marked
wall separates the other two in the tree, use the shortest
two of the three paths. Their lengths sum to at most
\(\lfloor 4\cdot4/3\rfloor=5\), counting the edges of the
minimal subtree twice across all three paths. In the separating
case the two lengths sum to at most four.

For a quadrilateral choose a minimal empty intersection in the
union of the retained walls and each opposite pair. Each chosen
diagram contains the two specified side walls. They cannot be
disjoint and orthogonal to each other, since each spans a timelike
vector. Thus they share a retained wall or are joined by a bond.
Take a path from one pair to the other, meeting only retained
walls internally. This exhibits a corner with positive cosine.
The path can be taken of length at most seven since there are
at most six internal walls in the union. This argument allows
opposite facets to meet away from the quadrilateral.

These give, for example,
\[
   3\sum_{a:\,k>0} Z_{a,3}\ \ge\ 2\sum_a Z_{a,3},\qquad
   4\sum_{a:\,k>0} Z_{a,4}\ \ge\ \sum_a Z_{a,4}.
\]
The first left sum can be restricted to distances at most three,
and the second to distances at most seven. In a tree a path
between the marked endpoints is unique. For a diagram with a
cycle the displayed length bounds still follow from a spanning
tree. Any path retained at a corner belongs to its spherical
diagram. All the comparisons hold for all finite Coxeter labels.

## Changing the weight on a polygon

There is no prescribed weighting of the polygons in (1).
Any nonnegative function of their shared data is legitimate.
Two useful examples are \(s^{c(S)}\) and \(\det(G_S)^b\), where
\(s>0\), \(c(S)\) counts connected components, and \(b\) is real.
For \(S=I-i-j\) their ratios to the same weights on \(I\) are
\[
 s^{d_i+d_j-2-\mathbf1_{i\sim j}},\qquad
 \big((C_I)_{ii}(C_I)_{jj}(1-k_{ij}^2)\big)^b ,
\]
where \(d_i,d_j\) here count neighbors in the forest.
The first formula counts the lost vertices and edges. The second
is Jacobi's complementary minor identity. Conditioning with
a function of \(S\) must precede any such change to vertex weights.

Here is one other source of linear rows. Put
\(z_*=Z_S^2/H^2\) at each corner, \(r=\sqrt{(1+k)/(1-k)}\).
The angle at the projected centre between the perpendiculars to
the two sides has size
\[
 \Delta=\arccos\frac{X_iX_j-kH^2}
       {\sqrt{(H^2-X_i^2)(H^2-X_j^2)}} .
\]
To see this take the unit outward normals of the sides in the
plane. Their projected heights are \(B_i,B_j\). Project these
normals onto the tangent plane of the centre. The result has
normalized product
\((B_i B_j-kZ_S^2)/(Z_{I-i} Z_{I-j})\). The two expressions
coincide by expanding
\(B_i=(X_j-kX_i)/\sqrt{1-k^2}\). The angles sum to \(2\pi\)
and the [split-angle estimate](compact_polygon_heights.md)
gives \(\Delta\ge2\arctan(r\sqrt{z_*})\).
For any assignment \(a_{ij}\) to the corners satisfying
\(\sum a_{ij}\ge\pi\) on every polygon, we have
\[
     \sum_{\rm corners} H^2 z_*
           (\arctan(r\sqrt{z_*})-a_{ij})\le0.
\]
This is valid before summing over faces. For a flag chamber, for
example, one can take \(a_{ij}=(1+\mathbf1_{i\sim j})\pi/5\).
There are no triangles, and a quadrilateral must have a nonright
ambient bond by the two opposite pairs argument. This particular
choice has no justification for arbitrary compact chambers.
In general one may use \(a_{ij}=\pi/5\) plus \(\pi/5\) whenever
the distance in the diagram between the two released walls is at
most seven. The path counts above give the required sum.

For \(u>0\) write \(v=r\sqrt u\). The function
\(x\mapsto x\arctan(r\sqrt x)\) is convex for \(x\ge0\), since
its derivative is \(\arctan(v)+v/(2(1+v^2))\) at \(u\) and
increases with \(v\). Thus replace the last summand by the
following lower bound to get a necessary linear inequality,
\[
 \left(\arctan v+\frac{v}{2(1+v^2)}-a_{ij}\right)Z_S^2
       -\frac{u v}{2(1+v^2)}H^2.
\]
The support point \(u\) can vary from corner to corner.
A complete implementation using angle coefficients must enclose
them outwards and retain all the required joint incidences.
Evaluating sample vectors alone does not settle a dimension.


### A stronger inequality with the same moments

In fact the cost of unequal edge heights has a short expression.
For any lower bound \(3\le h\le m\) one has
\[
 \boxed{\quad
   \sum_{p\text{ on the face}}
       \frac{(1-k_{ij})H^2-(X_i-X_j)^2}{1+k_{ij}}
       \ \ge\ m\cot^2(\pi/h) Z_S^2 .
 \quad}                                                       \tag{5}
\]
It is enough to bound \(Z_S^2\cot^2(\Delta/2)\) from above by the
summand. Indeed \(\cot^2 t\) is convex and decreasing on
\(0<t<\pi/2\), and the mean of \(\Delta/2\) is \(\pi/m\).

Set \(x=X_i/H=\sin a,\ y=X_j/H=\sin b\), with \(0<a,b<\pi/2\).
The cosine formula gives
\[
  \sin\Delta=\frac{H Z_S\sqrt{1-k^2}}{Z_{I-i} Z_{I-j}},\qquad
  Z_S\cot(\Delta/2)
       =\frac{H(\cos(a-b)-k)}{\sqrt{1-k^2}} .
\]
Both \(x-ky\) and \(y-kx\) are nonnegative, by positivity of the
two projected side heights. Consequently
\[
       2xy\ge 2k\max(x,y)^2\ge k(1-\cos(a+b)).
\]
The desired bound follows by factoring the difference,
\[
 \begin{split}
 (1-k)^2-(1-k)(x-y)^2-(\cos(a-b)-k)^2
   &=(1-\cos(a-b))\big(2xy-k(1-\cos(a+b))\big)\\
   &\ge0 .
 \end{split}
\]
This also gives a direct proof of (1). At a corner from different
components the square involves a mixed product. Keep that joint
moment or drop this improvement on such corners. For \(k=0\) the
new summand is exactly \(Z_S^2+2X_iX_j\).

### Three corners at a farthest vertex

This bound also applies to measured edges at a farthest vertex
\(p\), with \(H=1\). For the polygon obtained by releasing \(i,j\)
let
\[
       Z^2=1-P_{ij},\qquad
       U=\frac{X_j-k X_i}{\sqrt{1-k^2}}.
\]
Here \(U>0\) is the height of the unit side normal left in the
polygon on edge \(i\). It is unchanged at the other endpoint
\(q_i\). Write \(y_i\) for the reverse edge height there, and \(c\)
for its corner cosine in the polygon. The second edge direction at
\(q_i\) has height \(c y_i+\sqrt{1-c^2}U\), by resolving it along
the reverse dual and the unit side normal. Also
\(F(q_i)^2=1-X_i^2+y_i^2\).
Consequently the summand of (5) at \(q_i\) equals
\[
    D_i=\frac{1-c}{1+c}
      \big(Z^2+c(y_i^2-U^2)\big)
       +2(1-c)\sqrt{\frac{1-c}{1+c}}\,U y_i .                 \tag{6}
\]
This increases in the nonnegative variable \(y_i\). One can use
\(y_i\le \tanh(L_i/2)\le X_i\), or retain the reverse moments of
the [same edge](compact_edge_measure.md). There is a symmetric
formula at \(q_j\).

Write \(D_0\) for the summand at \(p\). If the two edges share
the same closing wall, \(m=3\) and
\(D_0+D_i+D_j\ge Z^2\). Otherwise take any \(h\) corners including the
three known ones. Their half angles at the centre sum to at most
\(\pi\), and every summand is at most \(1\) by maximality. Hence
\[
 Z^2\le\frac{D_0+D_i+D_j+h-3}{h\cot^2(\pi/h)}
                 \qquad (4\le h\le m).
\]
More generally for any subset of corners, with summands \(D_v\),
take positive \(t_v\) such that \(\sum\arctan t_v\ge\pi\).
Put \(a_v=t_v/(1+t_v^2)\). The tangent to \(\cot^2\) at
\(\arctan t_v\) has slope \(-2/(a_v t_v^2)\). Thus the terms
involving the angles cancel or have nonnegative sum, and
\[
              Z^2\sum_v a_v \ \le\ \sum_v a_v t_v^2 D_v .
\]
Taking \(y_i=X_i\) and \(y_j=X_j\) leaves only second moments of the
original heights, with the two actual neighboring cosines. If a
lower bound on a cosine is used instead, the change must preserve
an upper estimate for the entire summand.

## Maximizing the projection at any rank

There is a second way to use a height that is common to the face.
Fix an integer \(1\le r<n\), and choose, among all codimension
\(r\) faces, one with largest \(Z_S\). Every side of this face
comes from an ambient wall \(c\) for which \(S+c\) is spherical.
Consider one such \(c\), and set
\[
 \beta_j=-n_j\cdot c,\quad h=C_S\beta,\quad
 k^2=1-\beta^\top h>0,\quad
 B=\frac{F(c)+h^\top f_S}{k}.
\]
Here \(k\) is a projection length. Then
\(Z_{S+c}^2=Z_S^2+B^2\). Put \(d_j^2=(C_S)_{jj}\),
\(x_j=(C_S f_S)_j/d_j\) and \(b_j=h_j/(k d_j)\).
The maximality condition implies the linear rows
\[
                 x_j\ge(\sqrt{1+b_j^2}-b_j) B\qquad(j\in S).
                                                               \tag{3}
\]
Indeed the unit normal left after clearing \(S\) from \(c\) is
\(V=(c+\sum h_j n_j)/k\). Write \(\omega_j\) for the unnormalized
dual in \(S\). In \(S+c\) the unnormalized dual at \(j\) is
\(\omega_j+(h_j/k)V\), as is seen by its products with the normals.
Thus deleting \(j\) from \(S+c\) reduces the squared projection by
\((x_j+b_j B)^2/(1+b_j^2)\). The resulting face of codimension
\(r\) has squared projection at most \(Z_S^2\). The loss is at
least \(B^2\), proving (3) since all the heights are nonnegative.
The exchange uses only actual faces. The positive definite set of
walls has a common point by the projection argument at the start.

In particular **each side meets at most two retained walls at a
nonright angle**. To see this let \(J\) be the nonzero contacts
of \(c\) in \(S\). They occur in different components, since a
spherical diagram is a forest. For \(j\in J\) put
\(q_j=\beta_j^2 d_j^2\ge1/4\). Then \(k^2=1-\sum q_j\) and
\(b_j=\sqrt{q_j}/k\) at each contact. Multiplying (3) by
\(\beta_j d_j\), adding and using the formula for \(B\) gives
\[
 0<F(c)\ \le\
 \frac Bk\left(1-\sum_{j\in J}\sqrt{q_j(k^2+q_j)}\right)
       = kB\left(1-\sum_{j\in J}
               \frac{1}{1+\sqrt{1+k^2/q_j}}\right).                \tag{4}
\]
Three or more contacts would give \(k^2\le1/4\) and a sum at
least \(3/(1+\sqrt2)>1\), a contradiction. One contact gives
\(F(c)\le kB/(1+\sqrt{q_j})\le 2kB/3\). Two contacts give
\(k^2\le1/2\) and \(F(c)\le(2-\sqrt3)kB\).

The same argument works whenever the face is maximal under
the single exchanges used in (3). No claim is made that maximizers
at successive ranks are nested. For a common LP let \(M_r\) be
the maximum squared projection at rank \(r\). All chosen faces
use the same centre. In addition to (3) and (4) one has
\(M_r+B^2\le M_{r+1}\), with \(M_0=\delta\) and
\(M_n=\max_p H_p^2\). Different ranks may require different
incident diagrams. The same \(f_S\) occurs in every side of
the one maximizing face. These statements make no assumption
that the face has Coxeter dihedral angles.
