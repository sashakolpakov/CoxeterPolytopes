# What the Gram nullity forces at a projected centre

These [proposed rows](compact_angular_cycle_energy.py) use the
[graph lemma](compact_angular_cycle_rank.md#the-graph-and-its-nullity)
and the [projected heights](compact_angular_near_walls.md#restriction-to-one-face).
They apply to every face \(F\) of dimension \(d\ge2\) of a compact
Coxeter chamber in ambient dimension \(n=9,10\), with the same proof
in the eight-dimensional control. There is no bound on the number of
sides, the labels or the distances. All parent columns, constraints,
the common centre and 26 free feature prices are unchanged. The
geometric inputs await independent review.

Write \(m=d+b\) for the number of sides of \(F\). At the projected
unit centre \(x\) let \(a_Y\) be the hyperbolic sine of the distance
to each side \(Y\), so \(W_Y-W_F=a_Y^2 W_F\) for the squared
projection heights. Put \(U=\sum_Y a_Y^2\).

## Select any number of sides

For **any** set of \(q\ge d+3\) sides, we have
\[
         \sum_{Y\ {\rm selected}} a_Y^2
          \ \ge\ P_d(q)=\frac{(12/5)(q-d)-6}{q}.                \tag{1}
\]
Use the original walls defining the selected sides together with
the \(n-d\) walls retaining \(F\). Their Gram nullity is at least
\(k=q-d-1\) since their rank is at most \(n+1\). Every singular
component has a negative direction by the null vector test. Hence
only one component is singular and its nullity is at least \(k\).
Let \(v,e\) be its vertex and edge counts. By the matrix lemma
\[
                    e-v\ge2k-4=2(q-d)-6 .
\]
Call an edge heavy if its contact is at least \(1/\sqrt2\),
including every edge between disjoint walls. Remove one endpoint
of each heavy edge, allowing repeated choices. What remains is
simply laced and positive definite. Indeed a nonspherical
[simply laced diagram](compact_angular_sperner.md) contains an
affine subdiagram, impossible in a compact chamber.
The original component has negative index one and nullity at
least \(k\), so its positive index is at most \(v-k-1\).
Consequently at least \(k+1=q-d\) vertices had to be removed.
There are at least that many heavy edges. The other contacts
on edges are \(1/2\). For the Gram \(G\) of this component
\[
       -{\bf1}^{\mathsf T}G{\bf1}\ge e-v+(q-d)(\sqrt2-1)
                                >(12/5)(q-d)-6.
\]
Project the sum of its outward normals to the Euclidean tangent
space at \(x\). Its squared length there is nonnegative. Thus the
last lower bound is at most the square of the sum of the wall
heights at \(x\). The retaining walls have height zero. Every other
height is at most the corresponding \(a_Y\), since the original
normal after projection off the retainers has norm at most one.
Cauchy–Schwarz on the selected sides gives (1).

For \(m\ge q_*=2d+5\), average (1) over all \(q_*\)-subsets to
obtain \(U\ge\alpha m\), where \(\alpha=P_d(q_*)/q_*\).
For \(2d\le m\le q_*\) apply (1) to all \(m\) sides, taking zero
when \(m<d+3\). Thus throughout \(m\ge 2d\)
\[
 U\ge \alpha m+\min_{2d\le j\le q_*}
      \big(\max(0,P_d(j))-\alpha j\big).                          \tag{2}
\]
The minimum is nonpositive by its last term. For \(d=2\) this
also holds for triangles by nonnegativity and the term \(j=4\).
This proves the row for arbitrarily large facet counts with a
finite computation.

## Count the disjoint pairs

For \(d\ge4\) the number of disjoint pairs of sides is
\(D=\binom b2-g_2\), where \(g_2\) is the second difference in
the usual \(g\)-vector. Use all the intrinsic side normals in \(F\).
Their graph has at least \(m+2b-6\) edges by the graph lemma for
\(b\ge3\). Disjoint sides have contact at least one. A positive
contact at a ridge is at least \(1/(r+2)\) for \(r=n-d\), by the
[path bound](compact_angular_areas.md#a-uniform-area-estimate)
on the \(r+2\) original walls there. The same tangent-space
calculation now gives
\[
     m U\ge \frac{2(m+2b-6)+2(r+1)D}{r+2}-m.                     \tag{3}
\]
At fixed surplus use this affine bound in \(g_2\) when its constant
is better than (1), in a separate row that preserves (1).

In the class \(b\ge d\), write \(C=r+1\),
\(A=6-(r+2)-C(2d+1)\), \(B=Cd(d+1)-4d-12\).
Expanding (3) gives
\[
            (r+2)U\ge Cm+A+B/m-2C g_2/m.
\]
For \(B>0\) bound \(B/m\) below by its tangents at \(2d,3d\).
Since \(g_2\ge0\) and \(m\ge2d\), replace the last term by
\(-Cg_2/d\). This uses no second moment of the number of facets.

## Linear measurements

Multiply by \(W_F\) before summing over faces. The left side in
all three comparisons, after division of (3) by \(m\), is
\[
         (n-d+1)\sum_{\dim Y=d-1}W_Y-\sum_{\dim F=d}mW_F.
\]
These are the existing [walk counts](compact_angular_weighted.md).
The right sides use the same counts of the faces, their facets and
their second differences by surplus class. The final class uses
\(m=d+1+g_1\). Classes \(b\le2\) may be omitted by nonnegativity.
At \(d=2\) use (2) on the entire population instead.

The control computes the actual heights on the eight-dimensional
example. It compares the walk inversion against all face incidences,
checks all subsets in (1) where present, and verifies the summed
inequalities. The unbounded part of (2) and the full domain of
(3) rely on the argument above.
