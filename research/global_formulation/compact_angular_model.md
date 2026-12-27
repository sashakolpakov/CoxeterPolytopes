# One angular LP on the whole compact chamber

The problem is to exclude a compact Coxeter chamber in dimension
at least nine. A [least-dimensional counterexample](README.md#why-only-two-unrestricted-dimensions-remain)
would have dimension 9 or 10 with arbitrary labels, or would have
only labels two and three at meeting walls. In this last regime
the flag count excludes dimensions at least 13. In particular
the test in 11 and 12 may restrict to these labels. The same
restriction in 9 or 10 defines a separate, weaker question.

This [model](compact_angular_model.py) counts every vertex. Its
measure and normalization differ from those of the
[marked-vertex model](compact_wall_flow.md). The two constructions
are separate necessary tests on the same chamber. No bound
is changed without independent review.

## Normalizing the observations

Let \(z\) be a timelike point on the interior cone, \(\delta=-z^2>0\)
and \(F=-z\cdot{}\). Use its heights on vertices, normals and
edge duals as in [the geometric construction](compact_all_vertices.md).
Write \(H=F(p)\), \(X_i=F(U_i)\) at a vertex \(p\), and
\(M=\sum_p H^2\). All sums below are divided by \(M\).
Thus a chamber has total mass one and
\[
                      \sigma=\frac{\#V\,\delta}{M}>0 .
\]
The conic problem permits scaling the whole measure by any factor
in \([0,1]\). Maximize the remaining mass \(\sigma\). A proof that
the maximum is zero excludes the chamber. A positive value
merely satisfies this necessary test. The zero assignment is
available as a reference for conditioning.

## Populations and rank

Classify vertices by the number \(c\) of spherical components.
Use every irreducible spherical type of permitted rank, with one
pool \(I_2\) for all dihedral labels from five on. In the
simply laced scope use \(A,D,E\). All affine masses vanish by
compactness. No vertex forest is supplied to the program.

At a vertex of mass \(H^2\) each occurrence of \(D\) contributes
\(H^2\) to \(m_D\) and \(f_D^\top C_D f_D\) to \(e_D\).
Here \(f\) gives the heights on the unit walls and \(C\) is the
inverse Gram. The class index \(c\) is suppressed. For ordered
**distinct occurrences** of types \(D,T\) record the mass \(p_{DT}\)
and the first energy \(v_{DT}\). These observations obey
\[
 \sum m_D=c m,\quad \sum |D|m_D=n m,\quad
 \sum_T (1,|T|)p_{DT}=(c-1,n-|D|)m_D
\]
where \(m\) is the class mass. The same last equation holds with
\(v,e\) in place of \(p,m_D\). Also
\[
 v_{DT}+v_{TD}\le p_{DT},\qquad
 0\le m_D-e_D-\sum_T v_{TD}\le
    \lfloor n/|D|\rfloor(m-\sum e_T).
\]
The middle expression counts \(\delta\) once per occurrence of \(D\).
For identical types the ordered pair convention counts both orders.

Sum the [26 original features](compact_distances.md#all-26-potentials)
over the same vertices with weight \(H^2\). The ordinary same-component
entry is \(\sum_D\binom{|D|}2 m_D - m_{D_{12}}\) in each class. The
correction is zero unless a \(D_{12}\) occurs. Its two entries
from the long end to the short ends have weight \(1/2\).
The cross entry uses
the literal sum over marked nodes of each type pair, with half the
ordered mass. There is no ideal contribution and the contextual
entries require ranks above this range. Keep a free dual variable
for every feature equation. The remaining mass uses the neutral atom.

## Heights and angles within components

Use \(Q_D=\sum f_D f_D^\top\) over these occurrences. Its entries
are nonnegative, its pair squares are nonnegative, and the SDP
retains the entire positive semidefinite condition. Compute
\[
 \begin{split}
 e_D&=\mathrm{tr}(C_D Q_D),&
 x_i&=\sum X_i^2 = v_i Q_D v_i^\top,\quad
                      v_i=(C_D)_{i,*}/\sqrt{(C_D)_{ii}},\\
 z_{ij}&=\sum Z^2=m_D-e_D+\mathrm{tr}(C_{D-i-j}Q_D),&
 d_{ij}&=\sum\frac{(1-k)H^2-(X_i-X_j)^2}{1+k}.
 \end{split}
\]
The smaller inverse is extended by zeros. The sums are over
all occurrences of the chosen component, with the common scale
already understood. In particular \(z_{ij}\le m_D-x_i,m_D-x_j\).
Every term \(d_{ij}\) is nonnegative by the half-angle formula.

If the component is a pooled dihedral, use \(z=m_D-e_D\),
\(k_0^2 e_D\le x_i\le e_D\), and
\(0\le d\le m_D(1-k_0)/(1+k_0)\) with \(k_0=\cos(\pi/5)\).
Indeed the projection into that component lies in the positive
cone of the two unit duals. It makes angle at most \(\pi/5\)
with either one. This treats unbounded labels without any cutoff.
For all other types use rational bounds on every coefficient
as in the [angular calculation](compact_angular_dual.md).
An enclosure of a signed coefficient may be multiplied by
an entry of \(Q_D\) because that entry is nonnegative.

## Corners between different components

For degrees \(a,b\) of the two released nodes record ordered
cross-corner mass \(N_{ab}\) and \(B_{ab}=\sum X_i^2\), with \(i\)
the first node. With \(r_a(D)\) the number of degree \(a\) nodes,
\[
 \begin{split}
 N_{ab}&=\sum r_a(D) r_b(T) p_{DT},&
 B_{ab}&\le\sum r_a(D)r_b(T) v_{DT},\\
 \sum_b B_{ab}&=\sum_D(n-|D|)\sum_{i:\deg i=a} x_i .
 \end{split}
\]
Record \(R_{ab}=\sum X_i X_j\) on the same pairs. Then
\(R_{ab}\ge0\) and the matrix with diagonal \(B_{ab},B_{ba}\)
and off-diagonal \(R_{ab}\) is positive semidefinite. The LP uses
\(2R_{ab}\le hB_{ab}+B_{ba}/h\) at seven positive values of \(h\).
Use \(z=N_{ab}-B_{ab}-B_{ba}\) and \(d=z+2R_{ab}\), by
orthogonality. Count each unordered degree pair once, halving
these quantities when \(a=b\). All these rows refer to joint
observations. None uses products of means.

## A single charge per polygon

Write \(r\) for the number of components left after deleting
both released nodes. In a forest,
\(r=c+\deg i+\deg j-2-e\) with \(e=1\) for a bond between
the two nodes and zero otherwise. This is a property of the
polygon shared by all its corners. For each corner class take
the integral \(L\) of \(Z^2\Delta/(2\pi)\).
Here \(\Delta\) is the angle between the perpendiculars from
the projected centre. Use \(0\le L\le z/2\) and each of the
[angular supports](compact_angular_dual.md)
\[
                \pi L \ge a(u) z-b(u)d .
\]
The support values may differ by corner. Rounding the first
coefficient down and the second up after division by \(\pi\)
is valid because \(z,d\) are nonnegative.

Sum these quantities at fixed \(r\), writing \(Z_r,D_r,L_r\)
for the totals. Let \(T_r,Q_r\) count triangles and quadrilaterals
weighted by \(Z^2\) **once per polygon**. Since the angles about
the centre sum to \(2\pi\), the necessary inequalities are
\[
 \begin{split}
 Z_r &\ge 3T_r+4Q_r,\qquad
 5L_r\le Z_r+2T_r+Q_r,\\
 D_r &\ge T_r+4Q_r+(1+2/\sqrt5)(Z_r-3T_r-4Q_r).
 \end{split}
\]
In particular there is no truncation of the number of sides.
The last row is (5) in [the height calculation](compact_all_vertices.md).

Charge two paths of length at most three per triangle with at
least one of length at most two. Charge a path of length at
most seven per quadrilateral. Use the
[alternating count](compact_alternating.md) at fixed \(r\).
If \(Y_r\) counts quadrilaterals without an ambient bond,
\(Q_r-Y_r\) needs one bond and two marked corners each. The
marked condition is \(c>1\) or \(e=1\). In the simply laced
case \(T_r=Y_r=0\) by flagness.

### Lower bounds for angle sums without a cutoff

At the corners of any triangle use \(\eta=\arcsin(k)/\pi\).
For a threshold \(b\) consider the sum of \((\eta-b)_+\).
There is a minimal empty intersection containing all three
side walls and up to two retained walls. Use the complete
[minimal diagram calculation](compact_endpoint_reach.md) and
mark the three sides in all ways. Delete the third side to
estimate the cosine at a chosen corner. The normalized inverse
entry for the two marks in this smaller diagram bounds the
actual cosine from below. Indeed clearing the additional walls
increases the negative off-diagonal product and decreases both
diagonal entries of the cleared Gram. The same monotonicity
allows the folded large labels and outward rounding.

Take the smallest sum at each fixed \(b\) over the resulting
44, 36 and 50 marked inputs of orders three, four and five.
The input of order two cannot contain three side walls.
At a quadrilateral with an ambient bond some \(k\ge1/2\).
In its absence the path of length at most seven gives
\(k\ge1/8\), by the unit dual cosine on a simple path and
the same monotonicity. Thus one angle excess is at least \(1/6\)
or \(1/26\), respectively. Multiply these lower bounds, after
applying the positive part, by the common squared height.
The sum over all corners at fixed \(r\) bounds these charges
from above because the contributions of all other polygons
are nonnegative. Use the upper bound \(1/2\) on \(\eta\)
for the pooled dihedral and rational arctangent enclosures
everywhere else.

## Exchanges along edges

At any vertex, group edges on which the same new wall enters.
Such a group has size at most four by the
[minimal intersection argument](compact_endpoint_reach.md).
A pair in a group gives a triangle, since the two neighboring
vertices lie on the same side in the polygon. The converse
holds as well. Thus at most
\(6\lfloor n/4\rfloor+\binom{n\bmod 4}2\) triangles meet
at a vertex by convexity. Each edge there lies in at most
three of them. Use \(Z^2\le H^2\) for the vertex count and
\(Z^2\le H^2-X_i^2\) for the edge count. A triangle appears
three and six times, respectively.

At an oriented edge that replaces a wall by one meeting it
with label at least four, record \(h_i=H^2-X_i^2\), zero on
the other events. This is the common squared height of the
edge projection. The [heavy bond count](compact_alternating.md)
for \(2\sum_r(T_r+Y_r)\) can use all corners with a heavy
bond within three steps of a released wall and at most
\((n-1)\sum h_i\) for such exchanges. For corners from
different components apply the same visibility test to both
components. Bound the visible mass by the total projected
mass of that class and also by the eligible \(H^2\) mass.

Finally let \(d_i=\sqrt{(C_D)_{ii}}\). Project the two exchanged
normals off the retained ones at the two ends. The projection
lengths are \(1/d_i,1/d'_i\), and the negative product can
only increase. Thus \(\cosh L_i\ge d_i d'_i/\sqrt2\)
on a heavy exchange. From the two distances to the edge
projection one obtains
\(X_i^2+Y_i^2\ge(\cosh L_i-1)h_i\), where \(Y_i\) is the
reverse height. Both \(d_i,d'_i\) are at least one. Adding
over both orientations therefore gives
\[
          \sum X_i^2\ge
          \frac12\sum (d_i/\sqrt2-1)_+ h_i .
\]
The dihedral pool uses the lower bound one on \(d_i\).

## One inequality at both ends of each edge

Let the retained diagram on an edge have \(t\) components,
and let \(i,j\) denote the exchanged nodes. The class
\(t=c+\deg i-1\) has the same meaning at the other endpoint.
Use \(d_i^2=(C_I)_{ii}\) and likewise at the other end.
Write \(\mu\) for the negative product of the exchanged
ambient normals. Put \(\alpha,\beta\) equal to their lists
of negative products with the retained normals and write
\(q=\alpha^\top C_S\beta\). The projections off \(S\) have
product \(-\mu-q\) and lengths \(1/d_i,1/d_j\), hence
\[
 \cosh L=d_i d_j(\mu+q),\qquad
 HJ+X_iY_j=(\cosh L)\,Z_e^2,\qquad
 Z_e^2=H^2-X_i^2=J^2-Y_j^2 .
\]
Here \(H,J\) are the endpoint heights and \(Y_j\) is the reverse
height. The second equality follows by adding the two distances
from the endpoints to the projected centre on the edge.

If a component of \(S\) of rank \(a\) is touched by both
exchanged walls, it contributes at least \(1/(2(a+1))\)
to \(q\). Each bond has weight at least \(1/2\), and any
inverse entry between the two contacts is at least \(2/(a+1)\).
Indeed restrict to the intervening path, lower all its weights
to \(1/2\) and use the inverse of the path Gram, or its
determinant recurrence. Inverse entries increase under restoration
by the nonnegative walk series.

Choose \(0\le w_a\le 1/(2(a+1))\). For one endpoint sum \(w_a\)
over components touched by the leaving wall and subtract the
sum over untouched components. This number admits a lower bound
\(u_i\) using only its component \(D\) and \(c\). The positive
terms come exactly from the fragments of \(D-i\). Bound the
negative terms by the maximum sum of \(c-1\) weights on positive
ranks totaling \(n-|D|\), using the rank recurrence. Adding
the two endpoint bounds gives \(u_i+u_j\le2q\). Each component
touched only once cancels, and those missed at both ends cost
a nonpositive amount.

Write \(b_i=1\) when a heavy bond occurs within three steps of
\(i\) at its endpoint, zero otherwise. Then
\[
        \mu\ge1-b_i-b_j-(1-1/\sqrt2)\mathbf1_{\rm heavy\ exchange}.
\]
Indeed when the two walls meet, a minimal empty intersection
among them and \(S\) must contain them both. It has a heavy
bond. If that bond is in \(S\), take a shortest path to either
exchanged node, as in the alternating argument. If it contains
exactly one exchanged node it is already visible. If it is the
exchange itself then \(\mu\ge1/\sqrt2\). Thus no disjointness
has been assumed in the unrestricted test.

Apply \(2xy\le x^2+y^2\) to \(H/d_i,J/d_j\) and to
\(X_i/d_i,Y_j/d_j\). Summing the resulting inequality over
edges with fixed \(t\) gives
\[
 \sum_{\rm ends}\left[
  \frac{H^2+X_i^2}{d_i^2}-(1+u_i-2b_i)Z_e^2
                      +(1-1/\sqrt2)h_i \right]\ge0 .
\]
In the simply laced case \(\mu>1\), since flagness rules out
a meeting of the two exchanged walls. There is also a second
linear estimate. By Cauchy, \(0\le q<1\) because
\(\alpha^\top C_S\alpha,\beta^\top C_S\beta<1\) at the
two spherical endpoints. Use \(\log(1+q)\ge0.69q\), by concavity
and \(\log 2>0.69\). The tangent bound \(x\ge K(1+\log(x/K))\)
at any \(K>0\) gives
\[
 \sum_{\rm ends}\left[
 H^2+X_i^2-K\big(1+\log(d_i^2/K)+0.69u_i\big)Z_e^2\right]\ge0.
\]
Here AM–GM was applied without dividing by \(d_i,d_j\). Lower
bounds on the logs use the odd series at \((x-1)/(x+1)\)
through degree 23. When this is negative subtract an upper
geometric bound for the absolute tail. The positive series for
\(x=2\) gives the stated lower bound already through degree five.

## Verification

The [driver](../../scripts/run_compact_angular_model.py)
validates the scope separately at each dimension. It registers
the LP over its count input, and the SDP over that LP. These
are fixed-scope extensions. The controls use regular right-angled
data in dimension four and all incidences of the stored compact
chamber in dimension eight. The latter data lie in
\(\mathbb Q(\sqrt5)\). For a mixed product that may require an
extra square root the control uses a rational lower bracket.
For \(d\) within one component it takes the permitted upper
endpoint and for \(L\) the largest of the finitely many lower
bounds including zero. Every equation, scalar row and matrix
is then checked over the quadratic field. A control tests
the implementation. It does not prove geometric coverage.
