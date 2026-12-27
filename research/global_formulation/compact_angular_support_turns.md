# A full turn on each supporting face

**Proposed rows, pending independent review.** A polygon has a
single projected centre. Its turn, width and squared projection
height can all be shared between the containing faces in the
same proportions. A face receiving some of this weight must
actually contain the polygon. In particular a walk visiting a
released direction cannot pay for that corner.

The [generator](compact_angular_support_turns.py) applies to every
compact hyperbolic Coxeter chamber in dimension nine or ten, with
dimension eight for control. Use the [joint angular model](compact_angular_model.md),
the same interior vector \(z\) representing its incenter, the same
normalization and every parent constraint. All 26 feature coefficients
remain free. Suppress the common divisor \(\sum_p H_p^2\) and the
optional overall scale, where \(H_p=-z\cdot p\) at unit vertices.
No bound on the number of walls, lengths or labels is used.

## Dividing the observations

Write \(R\) for the original walls retaining a polygon \(Q\). The
[walk decomposition](compact_angular_walks.md) gives its squared
projection height
\[
 W=-z_Q^2=\sum_{J\subseteq R}w_J>0,\quad
 W_m=\sum_{\substack{J\subseteq R\\|J|=n-m}}w_J,\quad
 w_\varnothing=\delta=-z^2 .
\]
Here \(z_Q\) is the Lorentz projection onto the span of \(Q\).
All terms are nonnegative. A nonempty support of positive weight
is connected by the nonnegative inverse Gram expansion. The entire
list \(W_m\) is common to all vertices of \(Q\).

At a corner let \(\theta\) be the exterior angle in the Klein
chart of \(z\), divided by \(2\pi\), and \(D\) its actual
[width](compact_angular_unequal.md). The exterior angles in this
affine plane sum to one turn by convexity. The chart restricted
to the polygon uses the projected centre since the functional
\(-z\cdot{}\) restricts to \(-z_Q\cdot{}\). Let \(k\) be the
cosine of the hyperbolic interior angle. It is the correlation
of the two unit edge duals at that vertex. The inverse Gram is
positive definite and entrywise nonnegative, with positive entries
inside each connected component. Hence \(0\le k<1\) and \(k=0\)
exactly for directions in distinct components.

For every \(2\le m\le n\) accumulate
\[
                 Z=W_m,\qquad A=W_m\theta,\qquad D'=W_m D/W
\]
in a cell with indices \(m,j,b\). Use \(j=3,4,5\) for triangles,
quadrilaterals and all polygons with at least five sides. Build
\(b\) from the existing [size key](compact_angular_sizes.md).
Right angles have \(b=0\). For other angles use the recorded
lower cosine endpoint rounded down to tenths and split at
\(0.5,0.7,0.8\), including each threshold in the higher class.
These four classes are \(1,\ldots,4\) in order. This uses the
parent key even if the interval crosses a threshold. In each
class let \(k^+\) be the largest upper endpoint there. The pool
of all dihedral labels at least five has upper endpoint one.

Summing over \(m\) recovers the parent \(W,W\theta,D\) in
each aggregated size class, including the actual cross products
in the widths for right angles. For \(m=n\) the triangle and
quadrilateral \(Z\)'s are the corresponding **ordinary corner**
counts multiplied by \(\delta\). Every \(m\)-face is simple, so
the [weighted face counts](compact_angular_weighted.md) give
\[
  \sum_{j,b} Z_{mjb}=\binom m2 V_m,\qquad
  \sum_{j,b} A_{mjb}=S_{m,2}.
\]
Indeed its vertex belongs to \(\binom m2\) of its polygons, and
each polygon contributes one full turn times the weight of the
face. At \(m=n\) these two inputs \(V_n,S_{n,2}\) are the slack
and the ordinary polygon count. At sizes three and four the
angle sums over \(b\) are the weighted triangle and quadrilateral
counts for that \(m\). Thus \(\sum_b(Z_{mjb}-j A_{mjb})=0\)
for \(j=3,4\) and this expression is nonnegative for \(j=5\).
By the strict hyperbolic angle sum bound a triangle has at most
one right angle and a quadrilateral at most three. Hence
\(Z_{mj0}\le (2j-5)\sum_b A_{mjb}\) for \(j=3,4\).

## Which direction pairs survive

Let \(a_b(T,J)\) count unordered pairs of nodes in \(T\setminus J\)
with class \(b>0\), using the angles of the **original** component
\(T\). The formula does not project the diagram again after
deleting \(J\). For \(m<n\) set \(s=n-m\). An internal pair
can survive in two ways, according as the walk is inside its
component or in another occurrence. Thus
\[
 \sum_j Z_{mjb}
   =\sum_{p,T}\ \sum_{\substack{J\subseteq T\\|J|=s}}
          a_b(T,J)w_J
       + \sum_{c,U,T} a_b(T,\varnothing) F_{s,U,T}.
\]
The [pair observations](compact_angular_walk_capacity.md) \(F_{s,U,T}\)
sum the weight of supports of size \(s\) **in \(U\)** with a
second occurrence \(T\) at vertices of component count \(c\).
They count ordered distinct occurrences even for equal types.
The full family of ranks is used. The \(c-2\) remaining components
have positive ranks summing to \(n-|U|-|T|\), including the empty
case when \(c=2\).

Use both enclosures of the first sum from the parent walk
matrices. Each incidence multiplicity is nonnegative, and each
wall product uses the same positive heights. In the second sum
the two extreme support sizes are the exact linear forms supplied
by the two moments of support size. A pooled rank-two component
has no surviving internal pair on its own nonempty supports.
As an outside mark it retains its actual energy and sum of axis
squares. No label bound enters either use. Right angles are the
remainder after subtracting the internal classes from the total
corner mass at each \(m\). Use a single labelling of every
occurrence in the size, walk and pair measurements. If averaging
over label-preserving symmetries, average the whole lift together.

## Angular inequalities in each cell

Put \(p=a_1a_2\ge0,\ t=(a_1-a_2)^2\ge0\), where \(a_i\) are
the hyperbolic sines of the projected centre's distances to the
two side lines. The centre and perpendicular feet are interior
by [projection onto the incident walls](compact_angular_marked_turns.md#two-inequalities-on-the-same-polygon).
In fact projecting off meeting normals adds their nonnegative
linear combination by inverse positivity, preserving every other
strict wall inequality. The [corner formulas](compact_angular_unequal.md#what-one-corner-sees)
give
\[
 \cos(2\pi\theta)=\frac{p-k}{R},\quad
 R=\sqrt{(1+p)^2+t},\qquad
 x=\frac DW=\frac{1-k+2p}{1+k}+\frac{kt}{(1+k)^2}.
\]
As \(R\ge1\), the cosine is at least \(-k\), and
\(0<2\pi\theta<\pi\). Thus \(\theta\le1/4+\arcsin(k^+)/(2\pi)\)
by monotonicity. Also \(x\ge(1-k^+)/(1+k^+)\), since the last
two contributions are nonnegative and the first ratio decreases
in \(k\). These give the upper angle and lower width rows.

We have \(x\ge\cot^2(\pi\theta)=(R+p-k)/(R-p+k)\).
At \(t=0\) there is equality. For fixed \(p,k\) the derivative
of the quotient in \(t\) is
\((k-p)/(R(R-p+k)^2)\le k/(1+k)^2\), since \(R\ge1+p\).
The right side is the derivative of \(x\). Consequently
\(\theta\ge\arctan(1/\sqrt x)/\pi\). This decreasing function
is convex, with derivative \(-1/(2\pi\sqrt x(1+x))\) increasing
on \(x>0\). Its tangent at \(x=1/u^2\) gives in each cell
\[
  A\ \ge\
    \frac{\arctan u+u/(2+2u^2)}{\pi}\, Z
       -\frac{u^3}{(2+2u^2)\pi}\,D'.
\]
This uses the same factor \(W_m\) on all three terms before
summation. Take \(u=1/2,2/3,3/4,1,5/4,7/4,5/2,4\).
Use the parent [rational angle bounds](compact_angular_dual.md)
to decrease the intercept and increase the subtracted cost.
Round the angle cap up and the width floor down. Every rounding
relaxes the test because all three observations are nonnegative.

## Local control

The control uses the stored compact eight-chamber and its exact
incenter, including all eleven wall inequalities. It inverts the
projection energies on the full face poset to get \(w_J\)
independently of the component formulas. The stored normals have
squared norm two, so either invert their raw Gram against the raw
heights or halve their products for unit-wall moments.

Use the [two-distance control](compact_angular_unequal.py) to
enclose each individual turn. Require that the intervals on
each polygon admit a sum of one. Select a common rational turn
within each interval respecting this sum for the additive checks.
Test the angle cap at the upper endpoint and every tangent at
the lower endpoint. The same lower width enclosure is used on
both sides of the width marginals and in all inequalities, where
decreasing the width makes the tests stronger. For an internal
corner this follows from
\(D=(1-k)(W+c/k)/(1+k)\), with \(c\ge0\) the measured
both-directions contribution to the squared height. Both factors
decrease in \(k>0\). For a right corner take the lower enclosure
of the mixed product in \(W+2X_i X_j\). No rounded value is
required to equal an irrational angle or width. This local control
does not establish separation in higher dimensions.
