# A common square for directions in different components

Take all vertices of a compact hyperbolic Coxeter chamber in dimension
nine or ten, with dimension eight as a control. Keep the
[angular observations](compact_angular_model.md), the same interior
centre \(z\) and all 26 feature prices. This argument applies at the
[incenter](compact_inradius_moments.md) as well. No bound on meeting
labels, disjoint distances or the number of facets is required.

Use \(H=-z\cdot p\) at a unit vertex, \(M=\sum_p H^2\) and
\(\delta=-z^2\). We write all sums without the common divisor \(M\)
and optional overall scale. After applying this scale, \(M\) denotes
the `total` column. We first work at a fixed number \(c\) of vertex
components. Distinct occurrences of one type count separately.

## The mixed products already measured

Let \(U_i\) be the outward unit dual to wall \(i\) in the tangent
space at the vertex, \(X_i=-z\cdot U_i\), and \(a_i\) the degree of
the node in the spherical diagram. For any real prices \(w_0,\ldots,w_3\)
put \(w_i^*=w_{a_i}\). At an occurrence \(D\) of type \(T\), define
\[
 S_D=\sum_{i\in D} w_i^* X_i,\qquad
 P_T=\sum_{p,D:\,\operatorname{type}(D)=T} S_D^2.
\]
Here and below each sum over \(p\) in a fixed class uses only
vertices with \(c\) components. For degrees \(a\le b\) let \(R_{ab}\)
be `dot_out` at \(c,a,b\), and set \(R_{ba}=R_{ab}\). The diagonal
counts both orders of each pair, while for \(a<b\) only the order
with degree \(a\) first occurs in \(R_{ab}\). Thus
\[
 R(w)=\sum_a w_a^2 R_{aa}+2\sum_{a<b}w_a w_b R_{ab}
     =\sum_p\sum_{D\ne E} S_D S_E ,                            \tag{1}
\]
where the right side uses **ordered** distinct occurrences. An
unavailable degree pair contributes zero.

Choose positive \(h_T\) with \(\sum_D h_{\operatorname{type}(D)}\le1\)
at every vertex in the class. Simple choices are
\[
 h_T=\frac{\alpha+\beta |T|}{\alpha c+\beta n},
 \qquad \alpha,\beta\ge0,\quad\alpha+\beta>0 .
\]
Indeed every vertex has \(c\) components of total rank \(n\).
Use \(h_D\) for the weight of the type of \(D\). Then
\[
 0\le\Big(\sum_D S_D\Big)^2
 \le\Big(\sum_D h_D\Big)\sum_D S_D^2/h_D
 \le\sum_D S_D^2/h_D .
\]
Subtract the individual squares and sum over vertices to get
\[
 \boxed{\displaystyle
      -\sum_T P_T\ \le\ R(w)\ \le\ \sum_T (h_T^{-1}-1)P_T .}   \tag{2}
\]
For fixed \(h\) the two differences in (2) are quadratic forms
in four degree prices. Their nonnegativity for all \(w\) gives two
positive semidefinite conditions on the exact moments. Each fixed
rational \(w\) and rational \(h\) instead gives linear comparisons
after outward rounding. Neither use requires products of averages.

## Computing the individual squares

For one type \(T\) write \(m_T\) for `copies`, \(x_i\) for `axis`
and \(d_{ij}\) for `direction_in`, all at \(c,T\). At a corner with
both nodes in \(D\) the actual [width](compact_angular_unequal.md) is
\[
 D_{ij}=\frac{(1-k)H^2-(X_i-X_j)^2}{1+k},
 \qquad k=U_i\cdot U_j\in[0,1).
\]
Consequently
\[
 2 X_i X_j=X_i^2+X_j^2-(1-k)H^2+(1+k)D_{ij}.
\]
For every nonpooled type its Gram fixes \(k=k_{ij}\) on each
labelled pair. The exact expression is
\[
 P_T=\sum_i (w_i^*)^2 x_i+
   \sum_{i<j}w_i^* w_j^*
     \big[x_i+x_j-(1-k_{ij})m_T+(1+k_{ij})d_{ij}\big].        \tag{3}
\]
This formula uses the measured widths, including the difference
of the two heights in their definition. Equivalently, for inverse
unit Gram \(C\), \(v_i=C_{i,*}/\sqrt{C_{ii}}\) and the original
wall product matrix \(Q_T=\sum f_D f_D^\top\), one has
\(P_T=(\sum_i w_i^* v_i)Q_T(\sum_i w_i^* v_i)^\top\).
Consistent averaging over label-preserving symmetries gives the same
identities since each degree price is preserved.

The bracket in (3) is increasing in \(k_{ij}\), its slope being
\(m_T+d_{ij}\ge0\). To upper bound \(P_T\) use the upper cosine
enclosure for positive price products and the lower for negative
products. Reverse the choices to lower bound \(P_T\). In both
inequalities of (2) an **upper** bound on each \(P_T\) relaxes
the test, because \(0<h_T\le1\). Entrywise rounding depending
on \(w\) is for individual linear rows. It does not assert a
matrix order between the rounded and exact matrices.

In the dihedral pool of labels at least five both nodes have
degree one. Set \(k_0\le\cos(\pi/5)\) with \(0<k_0<1\).
At each occurrence \(X_i\ge k X_j\) and \(X_j\ge k X_i\),
since its inverse Gram yields
\(X_i=(f_i+k f_j)/\sqrt{1-k^2}\) and the symmetric formula for \(X_j\).
Multiplying the two nonnegative differences gives
\((1+k^2)X_iX_j\ge k(X_i^2+X_j^2)\). As \(k/(1+k^2)\)
is increasing here, we obtain
\[
 w_1^2\left(1+\frac{2k_0}{1+k_0^2}\right)(x_1+x_2)
       \le P_T\le 2w_1^2(x_1+x_2).
\]
The upper bound is the ordinary square inequality. These bounds
hold even when the true label varies between occurrences.

## Using the second component mark

There are also comparisons using `charge`, the existing energy
of the first occurrence summed over ordered distinct pairs of types
\(T,U\). Denote this sum by \(v_{TU}\). At \(D\) let \(e_D\) be
its squared projection energy \(f_D^\top C_D f_D\). The unit duals
in this component have Gram \(K_D\). Choose \(\lambda_T\ge0\)
bounding \(\sum_{i,j\in D} w_i^* w_j^* (K_D)_{ij}\) from above.
Use upper entries for positive coefficients and lower entries for
negative ones, retaining diagonal one. The pool may use \(4w_1^2\).
Then \(S_D^2\le\lambda_T e_D\) by Cauchy on the common projection
of the centre onto this component.

For each ordered type pair choose \(t_{TU}>0\) with
\(t_{UT}=1/t_{TU}\), so \(t_{TT}=1\). Applying
\(2 S_D S_E\le t_{TU} S_D^2+t_{UT} S_E^2\) before summation gives
the row
\[
               R(w)\le\sum_{T,U}t_{TU}\lambda_T v_{TU}.        \tag{4}
\]
Indeed the two sums of squares agree after exchanging the order.
This counts each ordered pair once, including pairs of the same
type. One may use a different choice of the reciprocal rates for
each fixed price vector.

For a refinement define \(P_{TU}\) by summing \(S_D^2\) over these
ordered pairs, always using \(D\) first. With \(A_{TU}\) the
`retained_forward` observations of the [retaining comparison](compact_angular_retentions.md),
\[
\begin{aligned}
 &R(w)\le\sum_{T,U}t_{TU}P_{TU},\\
 &0\le P_{TU}\le\lambda_T v_{TU},\qquad
   P_{TU}\le\left(\sum_{i\in T}(w_i^*)^2\right)A_{TU},\\
 &\sum_U P_{TU}=(c-1)P_T,\qquad
   \sum_U |U| P_{TU}=(n-|T|)P_T .
\end{aligned}                                                   \tag{5}
\]
The second bound is Cauchy on the list of heights. The last
identities count the other components and their total rank at
each occurrence. In particular choosing \(t_{TU}=h_U/h_T\)
with the displayed affine weights recovers the upper bound in (2).

The marked squares in (5) would be additional observations.
To avoid new columns, take numbers \(a_T,b_T\) for which
\(0\le a_T+b_T|U|\le t_{TU}\) for every allowed \(U\).
For each ordered pair let \(B_{TU}\) be **either** upper bound
on \(P_{TU}\) in (5). Subtract the affine part of the rate,
apply the identities, then bound the remainder to get
\[
 R(w)\le
 \sum_T\big[(c-1)a_T+(n-|T|)b_T\big]P_T+
 \sum_{T,U}(t_{TU}-a_T-b_T|U|)B_{TU}.                         \tag{6}
\]
All multipliers on \(P_T,B_{TU}\) are nonnegative, so the
earlier upper enclosures suffice. Make the choice of upper bound
for each row before solving. Equations (2), (4), (6) use only
the existing measurements.

## An inequality for the entire squared height

Set all degree prices to one and \(h_T=|T|/n\). At a vertex
write \(r_D=|D|\) and \(A_D=\sum_{i\in D}X_i^2\). Then
\[
 r_D A_D-S_D^2=\sum_{i<j\in D}(X_i-X_j)^2.
\]
The sum of \((X_i-X_j)^2\) over **unordered** pairs in distinct
components is
\(\sum_D(n-r_D)A_D-\sum_{D\ne E} S_D S_E\).
The upper square comparison therefore gives, already at one vertex,
\[
 \sum_{\substack{i<j\\\text{distinct components}}}
       (X_i-X_j)^2
 \ \ge\ \sum_D\frac{n-r_D}{r_D}
             \sum_{i<j\in D}(X_i-X_j)^2.                      \tag{7}
\]
This retains a nonnegative correction to the bound obtained by
dropping the entire left side. It need not be strictly positive
at every vertex.

Sum over **all** vertices and component counts. Put
\(A=\sum_{p,i}X_i^2,\ N=\binom n2\). At every corner let
\(W_{ij}\) be its squared polygon projection height and
\[
 c_{ij}=W_{ij}-H^2+X_i^2+X_j^2 .
\]
This is the nonnegative `size_c` observation in the
[size partition](compact_angular_sizes.md). It vanishes on
distinct components by orthogonality. Thus
\(\sum W_{ij}=NM-(n-1)A+\sum c_{ij}\).
Let \(T_3,T_4\) count triangles and quadrilaterals with their
common squared projection height **once per polygon**.
For \(1\le d\le1+2/\sqrt5\) the [width floors](compact_angular_model.md#a-single-charge-per-polygon)
give
\[
 \sum D_{ij}\ge d\sum W_{ij}-(3d-1)T_3-4(d-1)T_4 .
\]
The lower bounds on mean width divided by the common squared
projection height are \(1/3\) for triangles, one for quadrilaterals
and \(d\) for longer polygons. The mean is over the corners of
each polygon.
For distinct components \(H^2-D_{ij}=(X_i-X_j)^2\). Subtract
the last display from \(NM\), then apply (7). The result is
\[
\begin{split}
 &(d-1)NM+
   \sum_{p,D}\sum_{i<j\in D}
     \left[H^2-D_{ij}+d c_{ij}
            +\frac{n-r_D}{r_D}(X_i-X_j)^2\right]\\
 &\hspace{30mm}\le d(n-1)A+(3d-1)T_3+4(d-1)T_4 .
\end{split}                                                     \tag{8}
\]
All terms inside the bracket are nonnegative. Equivalently
\(H^2-D_{ij}=(2kH^2+(X_i-X_j)^2)/(1+k)\).
For a rational row choose a rational \(d\) in the stated interval.
Use the measured \(m_T-d_{ij}\) for the first difference after
summation. For the final square use
\((1-k)m_T-(1+k)d_{ij}\) with an **upper** cosine enclosure,
or the lower bound zero. In the pool use zero for this last
square and keep the first difference. The term \(\sum c_{ij}\)
uses all size classes. Each such substitution relaxes (8).

The unrounded comparison (8) is a consequence of the width floors
and (2). It explains how the mixed products charge the full height
mass without a factor of the ordinary mass \(\sigma\). It gives
no exclusion until the right side and the remaining observations
are controlled jointly. This is a proposed family for review.

## Finite LP family and rounding

The [row generator](compact_angular_mixed_square.py) uses (2) only.
For \(n=8,9,10\) it takes the full angular scope, including the
unbounded dihedral pool, at each \(2\le c\le n\). At \(c=1\)
there are no mixed products. Two occurrences with ranks \(r,s\)
are permitted together precisely when the remaining rank \(n-r-s\)
can fill \(c-2\) nonempty components. For \(c=2\) this requires
\(r+s=n\), and for \(c>2\) it requires \(r+s\le n-c+2\).
Here permission concerns the component schema, without assuming
geometric realizability. Repetitions are included.

Use the degrees present in this class, in increasing order. Prices
are \(0,1,-1\), zero on absent degrees, with first nonzero price
positive. Include all nonempty indicators and allow negative prices
on supports of size two or on the full set of present degrees.
For each price vector use
\[
 R(w)+\sum_T\overline P_T\ge0,\qquad
 \sum_T(c-1)\overline P_T-R(w)\ge0,\qquad
 \sum_T\frac{n-|T|}{|T|}\overline P_T-R(w)\ge0 .
\]
The upper comparisons have \(h_T=1/c\) and \(h_T=|T|/n\)
respectively. At \(c=n\) they coincide. Omit the first test if
all coefficients of \(R(w)\) are nonnegative and the upper tests
if they are all nonpositive, since the corresponding exact
comparisons then follow from the signs alone.

For a fixed nonpooled type the axis coefficient in \(\overline P_T\)
is \(w_i^*\sum_jw_j^*\). For each nonzero product \(p=w_i^*w_j^*\)
with \(i<j\), use the [rational cosine enclosure](compact_angular_dual.md)
from the normalized inverse Gram, taking its high endpoint \(k'\)
for \(p>0\) and its low endpoint for \(p<0\). Add
\(-p(1-k')\) on copies and \(p(1+k')\) on the internal width.
This bounds (3) from above as proved there. The pool contributes
only \(2w_1^2\) per axis. All remaining operations are exact
rational arithmetic. No new columns, objective changes or
restrictions on the 26 free feature multipliers are needed.

With four degrees there are 15 indicators and at most 13 prices
of mixed sign, hence at most \(2\cdot28+13=69\) rows per class.
For three degrees the corresponding bound is \(2\cdot13+6=32\),
for two it is \(2\cdot4+1=9\), and for \(c=n\) it is one.
A degree \(j\) requires rank at least \(j+1\), so at most six
classes have four degrees, and the last three classes have at
most three, two and one respectively. This gives at most 456
rows per dimension.

## Eight-dimensional control

Use the [stored chamber](../../data/known_examples/bugaenko_compact_h8.json)
at its [exact incenter](compact_incenter_example.py) and check all
wall heights. The control works before the common positive scaling.
For one component let \(C\) invert the Gram of unit normals, and
use \(f\) for the heights of the stored roots of squared norm two.
Set \(u=Cf,\ x_i=u_i^2/(2C_{ii})\). At each vertex verify
\(m=H^2=\delta+\sum_D f_D^\top C_D f_D/2\).
For a pair put \(r=C_{ii}C_{jj}\), taking each diagonal from
its own component. The mixed product is \(u_i u_j\sqrt r/(2r)\).
Accumulate it twice for equal degrees and once otherwise.

Within a nonpooled component put \(s=C_{ij}\). Check the endpoints
of the cosine enclosure against \(s^2/r\) by squaring. For
\(A=m-x_i-x_j,\ B=u_i u_j-sm\), the exact width is
\[
 D_{ij}=\frac{A\sqrt r+B}{\sqrt r+s}
       =\frac{Ar-Bs+(B-As)\sqrt r}{r-s^2}.
\]
The denominator is positive by positive definiteness. Pool widths
do not occur in these rows. These formulas cover all 41 vertices.

Collect radicals before evaluating the inequalities. The field is
\(\mathbb Q(\sqrt5)\). Merging \(\sqrt r\) with \(\sqrt s\)
requires an exactly verified positive field element \(t\) with
\(t^2s=r\). The constant term uses \(s=1\). To find such a
multiplier for \(r/s=a+b\sqrt5\), try rational square roots of
\((a\pm\sqrt{a^2-5b^2})/2\) for its rational part and recover
the other part from \(b\), including the case of zero rational
part separately. An unmerged radical can always be retained.
Finally enclose each positive square root by exact sign bisection
on a grid of spacing \(2^{-100}\). For each generated row use the
lower endpoint for a nonnegative field coefficient and the upper
endpoint for a negative one. The control requires this lower sum
to have nonnegative exact field sign, including on rows with zero
mass in the example.
