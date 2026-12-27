# A high second-axis height is impossible at a marked \(D_9\) endpoint

Number the walls from **one** at the long end. Under the
[marked wall-height estimate](compact_surviving_openings.md) and
the [seven-dimensional ridge estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge),
every selected diameter endpoint of type \(D_9\) satisfies
\[
                           X_2<917/1000 .
\]
The proof uses the actual closers at the hub and both fork leaves.
It allows every second opening and every number of facets. It does not
use a choice of attachment for the second wall. The result is a working
geometric exclusion pending review.

## Notation and two bounds

Take the selected diameter pair \(p,q\), \(r=1/\cosh d(p,q)\),
\(H=rq-p\), \(F(Y)=-rq\cdot Y\), with \(p^2=-1\).
Use the inward unit edge tangents \(d_i\) and \(X_i=H\cdot d_i\).
In the orthonormal tangent basis \(e_1,\ldots,e_9\) at \(p\), take
the stem normals \(n_i=(-e_i+e_{i+1})/\sqrt2\) for \(1\le i\le7\)
and the leaf normals \((-e_8\pm e_9)/\sqrt2\). The first seven
\(d_i\) are the normalized prefix sums and the two leaves have
directions \((e_1+\cdots+e_8\pm e_9)/3\), matched to the normals by
\(d_i\cdot n_i<0\). Put \(G=(n_i\cdot n_j)\), \(C=G^{-1}\).
Thus \(C_{i l}=2\min(i,l)\) on the stem, \(C_{ij}=i\) for stem
\(i\) and leaf \(j\), and the leaf block has diagonal \(9/2\)
and off-diagonal \(7/2\).

For an actual wall \(T=h p+u\) closing axis \(i\), put
\(\beta_l=-T\cdot n_l\), \(A=u\cdot d_i\), \(B=\|u-A d_i\|^2\).
In these coordinates \(u=\sum_l\beta_l\sqrt{C_{ll}}d_l\).
The retained diagram is spherical after adding \(T\), so \(B<1\).
Wall incidence at edge length \(L_i\), unit norm and the diameter
comparison give
\[
 h^2=\beta^{\mathsf T}C\beta-1=A^2+B-1,\quad
 \cosh L_i=A/\sqrt{1-B},\quad X_i\ge\tanh(L_i/2).
\]
Every actual wall has \(0\le F(T)\le.42\). When
\(a=-T\cdot n_i=\cos(\pi/m)\), \(m\ge4\), projection of \(rq\)
on the normal pair has square at most \(1/5-r^2\). Indeed the ridge
is a compact Coxeter seven-face and its projected centre has a point
at distance with hyperbolic cosine at least \(\sqrt5\), as in the
linked ridge estimate. The inverse pair Gram gives
\[
              F(T)+a F(n_i)\le\sqrt{(1-a^2)/5}.               \tag{1}
\]
In particular the right side is below \(.263\) for \(m\ge5\)
and below \(.202\) for \(m\ge7\). These comparisons use the same
\(H\) throughout. Every terminating decimal below is rational.

Suppose \(X_2\ge.917\). Since \(\|H\|^2=1-r^2<1\), taking its
component along \(d_2\) gives the bounds
\[
 \begin{aligned}
 X_7&\le(\sqrt2\cdot.917+\sqrt{5(1-.917^2)})/\sqrt7<.8275,\\
 X_j&\le(\sqrt2\cdot.917+\sqrt{7(1-.917^2)})/3<.79
                  \qquad(j=8,9).
 \end{aligned}                                                \tag{2}
\]
Both upper expressions decrease as .917 increases. Consequently
\(\cosh L_7<5.35\) and \(\cosh L_j<4.33\), by
\(\cosh L_i\le(1+X_i^2)/(1-X_i^2)\).

## Leaf replacements

Write \(T_j\) for the closer on leaf \(j\), and \(k\) for the other
leaf. Use \(a=-T_j\cdot n_j\). The retained \(A_8\) is the path
\(1,\ldots,7,k\). The new wall has at most one contact with this path
since a spherical diagram has no cycles. At retained position \(l\)
the inverse unit diagonal is \(2l(9-l)/9\), so only simple bonds at
\(1,2,7,k\) and double bonds at \(1,k\) are possible. At least one
old contact must have magnitude at least \(1/\sqrt2\) by the
[simply laced affine obstruction](compact_hub_circuit.md#the-actual-closer-at-the-fork).
Indeed the diagram on the old vertex and an entering wall is
indefinite since \(h>0\). An indefinite simply laced diagram would
contain an affine subdiagram, forbidden by compactness.

For a simple retained contact, \(a\ge1/\sqrt2\). At positions 2 and 7
the cost is \(B=7/9\). At 7,
\(\cosh L_j\ge(9/2)/\sqrt2+7/2>6\).
At 2, order four on the released node would give the affine tree
on \(T_j,j,7,6,k\) with a terminal double bond and two short arms.
Its positive null coefficients are \(1/\sqrt2,1,1,1/2,1/2\).
Thus \(a\ge\cos(\pi/5)>.809\), giving
\(\cosh L_j=(9/2)a+1>4.33\).

For a double retained contact (\(B=8/9\)), \(a=0\) gives an affine
fork with the double bond at its long end, using the full \(D_9\)
at position 1 and the four-node fork at \(k\).
The null vector has coefficient 1 along the stem, \(1/2\) on the
two single-bond leaves and \(1/\sqrt2\) on \(T_j\).
At position \(k\), \(a\ge1/2\) already gives
\(\cosh L_j\ge\sqrt2(9/4+7/(2\sqrt2))>6\).
At 1 the value \(a=1/2\) gives an affine path on
\(j,T_j,1,2,3\) with successive orders \(3,4,3,3\). Its leading
unit Gram determinants are \(1,3/4,1/4,1/16,0\).
The next possible value \(a\ge1/\sqrt2\) gives
\(\cosh L_j\ge\sqrt2((9/2)/\sqrt2+1/\sqrt2)>4.33\).

The remaining three forms of \(T_j\) are displayed here. The contact
column in the table refers only to the retained nodes. All omitted
contacts are zero. In the pure row the upper bound on \(a\) uses
\[
 X_j\ge\sqrt{1-A^{-2}}-.42/A,\qquad A=3a/\sqrt2,
\]
whose right side is increasing and exceeds .79 at \(a=1.4\).
In the other two rows substitute \(B=4/9\) and
\(A=((9/2)a+C_{jl}/2)/(3/\sqrt2)\) in \(\cosh L_j<4.33\).

| Retained contact | \(h^2\) | Upper bound on \(a\) |
|---|---:|---:|
| None | \(4.5a^2-1\) | \(1.4\) |
| Simple at 1 | \(4.5a^2+a-.5\) | \(1.42\) |
| Simple at \(k\) | \(4.5a^2+3.5a+.125\) | \(1.14\) |

## The wall closing the hub

Let \(W=h p+u\) close axis 7. Put \(\gamma=-W\cdot n_7\)
and \(\beta_l=-W\cdot n_l\). Its retained diagram is
\(A_6+A_1+A_1\). In particular
\[
 \begin{aligned}
 \sqrt{14}A &=14\gamma+\sum_{l=1}^6 2l\beta_l+7(\beta_8+\beta_9),\\
 B &=\beta_{1:6}^{\mathsf T}G_{A_6}^{-1}\beta_{1:6}+\beta_8^2+\beta_9^2 .
 \end{aligned}
\]
The inverse \(A_6\) diagonal is \(2l(7-l)/7\) and its other entries
are positive. As in the [hub comparison](compact_hub_circuit.md),
a heavy retained stem contact can occur only at 1 or 6, must be
double, and leaves no room for another retained contact.
An order-four contact at 7 requires contacts to at least two of
\(6,8,9\), since the hub, \(W\) and two untouched neighbors would
be an affine star with orders \(4,3,3\).

The following direct comparisons exclude every row of this table.
The two numbers are lower bounds giving
\((\sqrt{14}A)^2>14(5.35)^2(1-B)\).

| Contacts | \(\sqrt{14}A\) | \(B\) |
|---|---:|---:|
| Order four at 7 | \(14(.707)+7\) | \(1/2\) |
| Double at 6 | \(12(.707)\) | \(6/7\) |
| Double at 1 and \(\gamma\ge1/2\) | \(7+2(.707)\) | \(6/7\) |
| Heavy leaf and a retained stem contact | \(7(.707)+1\) | \(1/2+3/7\) |
| Heavy leaf, second leaf and \(\gamma\ge1/2\) | \(7(.707+.5)+7\) | \(3/4\) |
| \(\gamma\ge.809\), contact at 2 through 5 | \(14(.809)+2\) | \(5/7\) |
| \(\gamma\ge.809\), contact at 6 | \(14(.809)+6\) | \(3/7\) |
| \(\gamma\ge.809\), contacts at 1 and a leaf | \(14(.809)+1+3.5\) | \(3/7+1/4\) |
| \(\gamma\ge.809\), two leaves or one heavy leaf | \(14(.809)+7(.707)\) | \(1/2\) |

When \(\gamma=0\) a sole double at 1 would be affine as above.
For \(\gamma\le1/2\) there must be some heavy contact, so it now
remains to discuss a heavy leaf \(j\).

* When \(\gamma=1/2\) and only \(j\) is attached in the retained
  diagram, deletion of \(j\) gives a spherical \(D_9\) with \(W\)
  attached simply at 7. Thus \(W=T_j\), contradicting the leaf
  test at position 7.
* When \(\gamma=0\) and both leaves are attached, \(B<1\) forces
  orders \(4,3\) or \(5,3\). In the first case deletion of the
  simple leaf gives a spherical \(B_9\) with the new double bond at
  the other leaf, excluded above. In the second case
  \(\sqrt{14}A>7(.809+.5)\), \(B>.809^2+.25\), contradicting
  \(\cosh L_7<5.35\).
* With \(\gamma=0\) and just one attached leaf \(j\),
  \(W=T_j\) is pure, with \(a=-W\cdot n_j\). Order four gives
  the affine fork and six the affine path \(6,3\) on \(W,j,7\).
  For order at least seven, (1) gives
  \[
       X_7\ge\frac{\sqrt{4.5a^2-1}-.202}{\sqrt{7/2}\,a}>.84 ,
  \]
  since \(u+a n_j=\sqrt{7/2}\,a d_7\). The expression increases
  for \(a\ge\cos(\pi/7)>.90\). This leaves just order five.

Here and below a spherical deletion of nine walls does give the actual
edge endpoint. Project a strict interior point off the nine normals,
adding a nonnegative combination by inverse positivity. The timelike
projection retains all other strict signs, so its normalization is a
vertex on the edge. Since the entering wall misses \(p\), this is
the other endpoint.

### The sole order-five leaf

Put \(a=\cos(\pi/5)\), so \(W=T_j\) has \(h^2=4.5a^2-1\).
The opposite closer \(T_k\) is distinct since an order-five terminal
attachment to the retained \(A_8\) at \(n_j\) is impossible.
Write \(T_k=h' p+u'\) with
released contact \(b\). In the three rows of the leaf table the
product \(u\cdot u'\) is respectively
\[
        a(3.5b),\qquad a(3.5b+.5),\qquad a(3.5b+2.25).
\]
All three violate acuteness. Indeed \(h^2<1.946\), \(a^2>.654\),
so \(h^2(h')^2-(u\cdot u')^2\) is bounded above by
\(1.946(h')^2-.654(3.5b+c)^2\) with the corresponding constant \(c\).
This is a convex quadratic in \(b\). In each row it is strictly
negative at zero and at the upper bound \(1.4,1.42,1.14\) of that row,
by substitution of the displayed \(h'^2\). This proves \(W\cdot T_k>0\).

## Large contact at the hub

It remains to consider \(\gamma\ge\cos(\pi/5)\).
If the contact at 7 is the only one, then \(A=\sqrt{14}\gamma\)
and \(X_7\ge\sqrt{1-A^{-2}}-M/A\). Use \(M=.263\) in the
finite case by (1), and \(M=.42\) for \(\gamma>1\).
Both bounds exceed .84.

If the remaining contact is a single simple leaf, then
\(A=(14\gamma+3.5)/\sqrt{14}\) and \(B=1/4\). The residual
\(u-A d_7\) is supported on \(e_8,e_9\) and has norm \(1/2\).
Consequently
\[
 X_7\ge \sqrt{1-.75/A^2}
          -\frac{M+.5\sqrt{1-.917^2}}{A}.
\]
With \(A>3.96,\ M=.263\) for finite contact, or
\(A>4.67,\ M=.42\) for disjoint contact, this exceeds .84.

The only remaining stem attachment is a single simple bond at 1.
Now \(h^2=14\gamma^2+2\gamma-.5\). For finite contact put
\(V=u+\gamma n_7\), so \(V\cdot d_2=2\gamma+.5\) and the
squared norm of its other components is \(9\gamma^2+.25\).
By (1),
\[
 .263\ge h-H\cdot V
 \ge h-.917(2\gamma+.5)-.399\sqrt{9\gamma^2+.25}>.27 .
\]
For the middle inequality the angular upper bound decreases with
\(X_2\ge.917\), since \((V\cdot d_2)/\|V\|<.917\).
The last expression is increasing for \(\gamma\ge.809\), as
\(h'>\sqrt{14}>2(.917)+3(.399)\) with the derivative taken in
\(\gamma\). Substitution of .809 proves the strict lower bound.

### A dotted hub contact and a simple bond to wall 1

Now \(\gamma>1\), \(B=3/7\), and
\(\cosh L_7=(14\gamma+1)/\sqrt8>15/\sqrt8\).
Thus \(X_7>.8262\), whereas \(\cosh L_7<5.35\) gives
\(\gamma<1.015\). Orthogonal projection on the first two
coordinates and the next five gives
\[
 H_8^2+H_9^2
 \le 1-X_2^2-(\sqrt7 X_7-\sqrt2 X_2)^2/5<.0011 ,
 \qquad H_i=H\cdot e_i .
\]
The expression decreases in \(X_2\ge.917\), \(X_7\ge.8262\)
on the range of (2), so the last comparison uses these two lower
endpoints. Hence for both leaves
\[
 X_j\le(\sqrt7\cdot.8275+\sqrt{.0022})/3<.746 .
\]
This gives \(\cosh L_j<3.512\). The leaf table now requires
\(a<1.124\) for a simple bond to 1, or \(a<.846\) for a simple
bond to the other leaf. In the latter case the released order can
only be four or five. Deleting 7 would give \(A_6+B_3\) or
\(A_6+H_3\), so \(T_j=W\), contrary to the hub contact.

A simple bond at 1 also fails. These walls are distinct as
\(T_j\) must retain 7 and \(W\) is disjoint from 7. The difference
of the squared temporal and squared spatial products of \(W,T_j\)
is
\[
 (14\gamma^2+2\gamma-.5)(4.5a^2+a-.5)
   -(7\gamma a+\gamma+.5a+.5)^2
 = (14\gamma^2+2\gamma-2.5)a^2-(6\gamma+1)a-8\gamma^2-2\gamma .
\]
This convex quadratic in \(a\) is negative at zero. At \(a=1.124\)
it is convex in \(\gamma\) and negative at 1 and 1.015.
Hence \(W\cdot T_j>0\), impossible.

Both leaf closers must therefore be pure. Their product magnitudes
with \(W\) are
\[
       -W\cdot T_j=h\sqrt{4.5a^2-1}-(7\gamma+.5)a .
\]
Here \(a<1.22\) since the pure height bound at 1.22 exceeds .746.
The expression is strictly increasing in \(a\), since
\(\sqrt{4.5}\,h>7\gamma+.5\). At 1 it is negative and at 1.22
it is less than \(1/2\), already using \(h<4\) and \(7\gamma+.5>7.5\).
Acuteness forces \(a>1\) on each leaf.

Finally the pure walls with contacts \(1<a,b<1.22\) are distinct,
since the contact on one leaf is zero for the other wall. Their
product magnitude is
\[
    -T_8\cdot T_9
       =\sqrt{4.5a^2-1}\sqrt{4.5b^2-1}-3.5ab .
\]
This is strictly increasing in both arguments for \(a,b\ge1\)
by differentiation, using \(\sqrt{4.5b^2-1}\ge\sqrt{3.5}b\).
Thus it lies strictly between zero and \(1.22^2-1<1/2\).
The forbidden Coxeter gap finishes the proof.
