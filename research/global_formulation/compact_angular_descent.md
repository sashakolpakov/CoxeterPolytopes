# Mean length and height on every face cut out by a heavy bond

Take any compact hyperbolic Coxeter chamber of dimension nine or ten.
One interior vector gives the [angular measurements](compact_angular_model.md)
on the chamber and on every face cut out by a meeting pair of label
at least four. We derive two estimates on each such face and add them
within each label class. The argument allows arbitrarily many facets,
all finite labels and all disjoint distances. The [rows](compact_angular_descent.py)
leave the parent measures, constraints and all 26 feature coordinates
unchanged. Independent geometric review remains pending.

## The two estimates

Let \(Y\) itself be any compact Coxeter chamber of dimension \(d\ge7\).
Let \(v\) be a future timelike vector whose normalization is in its
interior. Set \(Z^2=-v^2\) and \(H_p=-v\cdot p\) at each unit vertex.
For the outward unit edge duals \(U_i\) there put \(X_{pi}=-v\cdot U_i\).
Write
\[
 M=\sum_p H_p^2,\qquad A=\sum_{p,i} X_{pi}^2,\qquad
 B=f_0(Y)Z^2 .
\]
The estimates are
\[
      A\ge d(7-4\sqrt3)M,\qquad B\le(1-\lambda_d)M.             \tag{1}
\]
For the dimensions of the faces used here,
\(\lambda_7=294/2689\) and \(\lambda_8=1/9\).
We give the formula for every \(d\ge7\) below.

Write \(L_i\) for the full length of the edge and \(t_i=\tanh L_i\).
We use the [mean length bound](compact_angular_mean.md)
\(\sum_i\min(t_i,2/3)\ge d/2\) separately at each vertex.
In particular \(\sum_i t_i\ge d/2\).

For an edge \(pq\), let \(a,b\) be the distances from its endpoints
to the perpendicular foot of the normalized vector. The foot lies
in the edge by projection onto its retaining walls. Indeed projection
adds a nonnegative combination of those normals, so all other wall
products remain strictly negative. We have \(a+b=L\).
With \(h\) the squared height of this projection, the two squared
vertex heights are \(h\cosh^2 a,h\cosh^2 b\), and the corresponding
squared dual heights are \(X^2=h\sinh^2 a,\ Y'^2=h\sinh^2 b\).
The sum of the latter is at least \(2h\sinh^2(L/2)\) by convexity.
As the sum of the former is \(2h+X^2+Y'^2\), it follows that
\[
 X^2+Y'^2\ \ge\ (H_p^2+H_q^2)\phi(t),\qquad
 \phi(t)=\tanh^2(L/2)=\frac{t^2}{(1+\sqrt{1-t^2})^2}.           \tag{2}
\]
The function \(\phi\) is increasing and convex on \([0,1)\).
Indeed \(t/(1+\sqrt{1-t^2})\) has increasing positive derivative
\(1/(\sqrt{1-t^2}(1+\sqrt{1-t^2}))\). Summing (2) and using Jensen
at each vertex gives \(A\ge d\phi(1/2)M\), the first part of (1).

## A weight that agrees at both ends

Group the directions at a vertex by their entering wall.
Each [group](compact_angular_groups.md) is a simplex of dimension
at most four. Two directions are in the same group precisely when
they span a triangle. In particular the size \(a_i\) of the group
at edge \(i\) is one plus the number of triangles containing the
edge. This number agrees at its endpoints.

Let \(K\) be the Gram of the unit edge duals at the vertex.
It is entrywise nonnegative. For different groups the polygon has
at least four sides and the [two-edge inequality](compact_angular_turn.md)
gives \(K_{ij}\le t_i t_j\). Within a group use \(K_{ij}\le1\).
For any real vector \(u\), bound each off-diagonal term
\(2K_{ij}u_i u_j\) by \(u_i^2+u_j^2\) in the same group and by
\(t_i^2u_i^2+t_j^2u_j^2\) in different groups. This proves
\[
     K\preceq\operatorname{diag}(D_i),\qquad
     D_i=a_i+(d-a_i)t_i^2 .
\]
The linear map taking coordinate vectors to \(U_i/\sqrt{D_i}\)
therefore has norm at most one. Its adjoint has the same bound.
Apply the adjoint to the tangent projection \(v-H_pp\) to get
\[
                \sum_i X_{pi}^2/D_i\le H_p^2-Z^2 .
\]
Both \(a_i\) and \(t_i\) agree at the two ends. We can thus sum
the last display and use (2) on each edge with weight \(1/D_i\).
This gives
\[
            M-B\ge\sum_p H_p^2\sum_i\phi(t_i)/D_i.              \tag{3}
\]

For \(1\le a\le4\) define \(C_{d,a}=(2d-a)^2/(2(d-a))\).
Since \((1+\sqrt{1-x})^2\le4-2x\), completing the square gives
\[
 (1+\sqrt{1-x})^2(a+(d-a)x)
       \le(4-2x)(a+(d-a)x)\le C_{d,a}\quad(0\le x\le1).
\]
In particular \(\phi(t_i)/D_i\ge t_i^2/C_{d,a_i}\).
For fixed \(d\), let \(S_0=0\) and
\[
 S_r=\max_{1\le a\le\min(4,r)}
                (a C_{d,a}+S_{r-a}),\qquad
 \lambda_d=\frac{d^2}{4S_d}.
\]
Removing one group at a time gives \(\sum_i C_{d,a_i}\le S_d\).
By Cauchy the inner sum in (3) is at least
\((\sum_i t_i)^2/S_d\ge\lambda_d\). This proves (1).
For example \(S_7=4\cdot50/3+3\cdot121/8\), and \(S_8=8\cdot18\).

## Passing to the marked faces

Use a single interior vector \(z\) for the ambient chamber. Put
\(\delta=-z^2\) and \(f_i=-z\cdot n_i\) for unit outward wall normals.
Let \(J\) be a meeting pair of label \(m\ge4\).
The face it retains is a compact Coxeter chamber of dimension \(n-2\).
Here is the special projection argument. Put \(c=\cos(\pi/m)\) and
\(s=1-c^2\). A wall giving a facet there has contacts \(x,y\)
with the pair, the negatives of its products with the two normals.
Positive definiteness gives \(x^2+2cxy+y^2<s\le1/2\).
Thus any nonzero contact vector has just one entry \(1/2\), and
requires \(m=4\) or \(5\). Its projected normal has length
\(\ell=\sqrt{1-1/(4s)}\).

For two meeting facets, the resulting cosine is less than one.
It is unchanged with no attachments. With one attachment the
only positive possibility is \(1/(2\ell)\), giving label four
or ten respectively. Two attachments at the same end give at least
\(1/(4s-1)\ge1\). At different ends the cosine is at least
\(c/(4s-1)\), allowing only \(m=4\) and originally perpendicular
walls, giving label four. These formulas follow by projecting
off the pair with its inverse Gram. This verifies the Coxeter
hypothesis needed for the mean estimate.

Project \(z\) onto this face by adding the combination with
coefficients \(G_J^{-1}f_J\) of the two normals. The coefficients
are nonnegative, so the projection is strictly inside all other
half-spaces. Its squared height and the contribution of the pair are
\[
        Z_J^2=\delta+e_J,\qquad
        e_J=\frac{f_i^2+2c f_i f_j+f_j^2}{1-c^2}.
\]
Every vertex and every surviving edge tangent belongs to the span
of this face, so \(H_p\) and its surviving \(X_{pi}\) are unchanged.
Exactly the two directions indexed by \(J\) are removed. We use (1)
on this face with \(v\) equal to the unnormalized projection.
The group sizes in the proof of (3) are those inside the face.

## Rows on the original variables

The common normalization in the angular model multiplies all three
observations in (1) by the same positive scalar. For the whole chamber
use 'total', 'slack' and the sum of all 'axis' columns for \(M,B,A\).
For the proper faces sum (1) once over all pairs of label four, and
separately over all pairs of label at least five. At each vertex the
first class corresponds to the occurrences of \(B_r,F_4\), the second
to the pooled dihedral \(I_2,H_3,H_4\). Each such occurrence \(D\)
contains exactly one marked pair \(J\).

* The sum for \(M\) uses 'copies' on these occurrences, over every
  component count. The term \(\delta\) of \(B\) uses the corresponding
  [ordinary counts](compact_angular_links.md) 'face_single' at rank
  \(n\), including all three bins for the dihedral range.
* Add \(e_J\) to \(B\). For rank two use the 'energy' of \(D\)
  directly, retaining the actual value for every dihedral label.
  In higher rank the label is four or five. Use the three 'wall'
  moments \(f_i^2,f_i f_j,f_j^2\) with the displayed coefficients,
  including the factor two for the mixed term. A lower rational
  cosine gives lower coefficients. Round them down again to
  multiples of \(10^{-7}\). This decreases the left side of the
  upper bound in (1).
* For \(A\), use each 'axis' in \(D\) outside \(J\) and all the
  [forward measurements](compact_angular_retentions.md)
  'retained_forward' on ordered pairs \((T,D)\) of distinct
  occurrences. Each contributes all squared directions of \(T\).
  This includes the ordered count for equal types without division
  by two. Round the coefficient \(7-4\sqrt3\) down to a multiple
  of \(10^{-7}\) using an upper rational square root.

The implementation emits these two whole-chamber rows in dimensions
eight through ten. It adds the two rows per marked class in nine
and ten. The dimension-eight control checks the whole-chamber rows
in the exact quadratic field of the stored example. It also projects
each supplied centre to the actual marked six-faces and compares
vertex heights, projected heights and surviving direction sums with
the component formulas, using the two vertex rays to recover each
edge tangent. This last check concerns the transfer alone. No mean
estimate in dimension six is used. Neither these measurements nor
the positive upper bounds in (1) establish a dimension exclusion.
