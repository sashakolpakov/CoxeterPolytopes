# Incidences at a component and on a common perpendicular

Take any compact Coxeter chamber of dimension nine or ten.
Use its [angular observations](compact_angular_model.md), without
changing the centre, and the [network LP](compact_angular_network.md).
Every vertex, edge, polygon and maximal simplex has its original
weight. The following inequalities use the same variables with
a further split for some edges and the squared speeds on some
[sections](compact_angular_section.md). The parent retains
all components, all labels including the infinite range, every
distance between disjoint walls, and the 26 free feature
coefficients. The tests use only identities at an actual
occurrence before summing.

## The energy used at one component

Take a group \(s\) of at least two edges with determined
[contacts](compact_angular_shared.md). Its entering wall \(h\)
and the old walls cannot contain a
[parabolic subset](compact_angular_affine.md). In an occurrence
\(T\) at this vertex let \(J\) be the marks of \(s\) in \(T\),
possibly empty. Write \(e_T\) for the component energy. Write
\(b=Z_F^2-\delta\) for the energy on the retaining walls of the
group simplex \(F\), and \(m=H^2\). All measurements below use
the common divisor \(M\), suppressed in the formulas.

In the [walk decomposition](compact_angular_groups.md) let \(l\)
be the sum of nonempty walks whose visited sides are a subset
of \(J\). A walk stays in a single old component. The energy
of \(T\) is exactly \(l\) plus its walks on retaining walls.
Thus
\[
              e_T\ge l,\quad
              m-e_T-\delta\ge m-\delta-b-l .
\]
For \(r\) occurrences with identical contacts, use the sum of
the \(l\)'s, and \(r\) copies of \(m,\delta,b\). The side
matrix supplies the lower and upper images of each walk weight.
The possible locations of each connected group of marks are
compared using the multiset of direct labels with \(h\) and
inverse diagonal contributions \(g_h/\tanh^2 L_i\). If just
one contact type can supply them, include both bounds for that
type. Otherwise keep the upper bound for every possible type.
A nonempty walk is used for a lower bound at most once.

At a single occurrence use the [two rank budgets](compact_angular_slots.md).
For each list of prices \(\lambda\) the sum over incident records
is at most one. Lists at different sign patterns can be combined
because a vertex has at most one pattern among the recorded
nearby groups. Charge the ordinary weight \(\delta\), the
remainder \(m-\delta\), and the two energy estimates above to
the four corresponding totals for occurrences of \(T\). At a
specified component count only \(b\le m-\delta\) is required
for the remainder. For an ordered pair of distinct occurrences
multiply by the number of compulsory **other** occurrences of the
second type in this record. This is valid by applying the same
inequality at the first occurrence for each actual second
occurrence. All these capacities are the original
[ordinary and weighted populations](compact_angular_census.md).

## A common section and squared edge speeds

For \(s\) as above release any unmarked node \(j\). Use the
[shared section](compact_angular_section.md) on the old walls
except \(j\), together with \(h\). The observed endpoint class
has size \(a_s+1\) for \(a_s\) marks. Its number of observations
at each orbit of its marked indices is proportional to the
size of that orbit. This holds for the ordinary counts and for
\(b\), since the simplex is common to the whole class.

Group the oriented observations by the contact base \(B\)
of the [projection](compact_angular_legs.md). At a fixed base
we have the first squared leg tangent \(d\). The second value
\(e\) determines the squared edge speed
\[
                      U(d,e)=
       \left(\frac{\sqrt d+\sqrt e}{1+\sqrt{de}}\right)^2 .
\]
This is increasing on both arguments. If the other end has
fewer than two marks acquiring the same wall, then
\(e\ge e_0\), with \(e_0=c_B/(G+c_B)\) from the projection
test. A zero leg at the second end would give all the marks
of this section, at least two. If it has two or more marks
we have its measured \(e\) and the same base. Exclude two
zero legs. With two positive legs require the
[common exchange test](compact_angular_alignment.md).
With a zero leg use the [perpendicular end test](compact_angular_prisms.md).
These alternatives include every edge. The small-field
requirement propagates to the return as in the section proof.

Let \(P_i\) be a proposed price for observation \(i\), with
\(a_i\) marks. If no second observation exists, require
\(P_i\le a_i U(d_i,e_0)\). Impose this also when a second
observation could exist. On two compatible observations of
one edge let \(l\le U\le u\) and \(r=1-u\). Require both orders
of
\[
               a_i l-P_i+r(a_j l-P_j)\ge0 .
\]
At either end the squared height \(m_i\) is the squared height
of the edge times the squared hyperbolic cosine of the distance
to the foot. The two distances add to the length of the edge.
Hence \(m_j/m_i\) lies between \(1-U\) and \(1/(1-U)\).
The two comparisons imply
\[
          m_i P_i+m_j P_j \ \le\ (m_i a_i+m_j a_j)U .
\]
If \(r=0\) the two individual comparisons suffice. Use the
same inequalities with \(r=1\) for the ordinary term, since
\(\delta\) is the same at both ends. In that version the
remaining \(m_i-\delta\) is charged at the minimum speed
over all partners and the escape threshold. Every proposed
row is rechecked on every pair including self pairs.

For each base the variable bounded by these prices is
\(\sum_i m_i a_i U_i/M\). With just one price we may use
its lower bound directly. At a directed edge of a group
of size \(k\), the other groups use at most \(n-k\)
directions. Thus the sum over bases is bounded by
\(n-1\) times the total squared speed with vertex weights
less the contribution of \(k-1\) speeds at each recorded
marked direction. Use the known lower speeds there. No
orientation is charged more than once for a fixed missing wall.

## Finite exchanges outside triangles

For an edge in no triangle retain the
[common contact record](compact_angular_reversal.md) when
the two marked components and the direct label permit it.
Each end has its own chosen mark in the common minimal
intersection. Keep the same minimal intersection in the
reverse orientation. An otherwise admissible pair of rows
with no common contact record has zero flow. All unresolved
pool, large label and disjoint cases keep the original range.

For each common record where at least one of the two wall
squares \(g\) is at most one, keep three nonnegative
observations \(z,x,y\), the edge projection square and
the two squared dual heights. Reversal uses \(z,y,x\).
If reversal fixes the record and the two marked rows,
use the directed sum, with \(x=y\) by symmetry. Subtract
these observations from the parent rows. On the nonnegative
remainders use the [matching inequalities](compact_angular_transport.md)
on the remaining partners and the interval hull of the
remaining lengths. In particular a row with no remaining
partner has zero remainder. On each separated record impose
the same edge inequalities with its actual squared length
cosine, rounded outwards. Use the
[first moments](compact_angular_moments.md), squared tangents
and compulsory component counts on this partition of the
original observations. The matrix weights of the larger
simplexes are unchanged.

Use the near singleton weights \(z+x\) and the near larger
group weights \(m_s\) in the same
[conditional price calculation](compact_angular_network.md).
The old pair comparison also applies to a singleton since
it uses only the old spherical Gram, the contacts and
disjointness of the marks. Combine the separate signs as
above. The charge is bounded by the total vertex mass.

The [control and registration](../../scripts/run_compact_angular_balances.py)
use the compact eight-dimensional chamber with its actual
exterior lengths and all the parent matrix observations.
Its singleton exchanges are disjoint. A separate local
calculation at both endpoints and the midpoint of a finite
exchange tests the nonzero finite rows. This is an arithmetic
control only. No new geometric bound follows from registration.

## One pair of speeds for an entire path

Take each of the [rectangles of positive corners](compact_angular_rectangles.md)
at each vertex with component count \(c\) and an occurrence
of \(T\). Keep the path and cut \(I,J\), including the order
of the nodes in \(T\), with the smaller index of the two
outer nodes first. Omit \(uv=1\), which gives no unbonded
quadrilateral. Use all nonempty unions of possible intervals
for the squared speed \(s\) at the first outer node. Retain
four observations
\[
       D=\sum\delta,\quad m=\sum H^2,\quad
       S=\sum H^2s,\quad R=\sum H^2/s
\]
with the usual common normalization. Every \(s\) is positive.
For the enclosing interval \([l,h]\) require
\[
   D\le m,\quad lm\le S\le hm,\qquad
   S+lhR\le(l+h)m,\qquad S+t^2R\ge2tm.
\]
The last inequality holds for every \(t\) by expanding
\((s-t)^2/s\). Retain the whole matrix with diagonal \(S,R\)
and mixed term \(m\) in the matrix case. At a gap \((a,b)\)
in the union require \(S+abR\ge(a+b)m\), by the sign of
\((s-a)(s-b)\). Each speed in the path is a positive multiple
of \(s\) or \(1/s\). Use lower and upper rational bounds on
the multipliers before summing their \(H^2\) weights.

Every pair across the cut uses \(D,m\) and the corresponding
two speeds. A fixed pair of nodes in a component can be used
at most once at the vertex. Bound the sum of \(D\) and the
sum of \(m-D\) by their respective component populations.
Each axis can supply its speed and its complement in \(H^2\)
at most \(|T|-1\) times. In a corner class of path length
at least two the total \(D\) is **exactly** the old count of
Lambert quadrilaterals at their positive corners. The total
\(m\) includes their polygon weights and exceeds them by at
most the aggregate vertex excess over polygon weights. At
the cut bond itself charge \(D,m-D\) only up to the available
quadrilateral counts and excesses. Finally the unused
quadrilateral corner mass in a class pays at least twice
the lower cosine in the [squared speed sum](compact_angular_speed.md)
and at most two per unit. This checks both ends of each
speed interval against the original corner observations.

## The heights at the other three corners

Write \(z\) for the squared height of one Lambert
quadrilateral, \(p\) its positive corner with cosine \(k\),
and \(a,b,c\) the three right corners with \(c\) opposite \(p\).
Put \(u,v\) for the two squared speeds at \(p\), so \(uv=k^2\).
The projected centre lies in the quadrilateral. Its two
normalized direction heights at \(p\) lie between zero and
\(\sqrt u,\sqrt v\), respectively. They satisfy
\(x\ge ky,\ y\ge kx\) by inverse positivity. The quadratic
\((x^2+y^2-2kxy)/(1-k^2)\) increases on a straight segment
from \((x,y)\) to the two upper bounds because the segment
stays in the same cone. This gives
\[
          (1-k^2)z\ge (1+k^2-u-v)H_p^2 .
\]
One may decrease \(k\) before summing.

The sides \(ca,cb\) give the two distances between
opposite lines. Their squared hyperbolic sines have product
\(k^2\), and the cosh of the diagonal \(ab\) is the product
of the two side coshes. Hence the three coshes of distances
among the right vertices sum to at least
\(2\sqrt{1+k}+1+k\). On the other diagonal
\(\cosh d(p,c)=\sqrt{(1-k^2)/((1-u)(1-v))}\).
This follows by the same height formula at \(p\) using
\(c\) for the projected point, which attains both upper bounds.
Thus the three coshes from \(p\) sum to at least
\(2/\sqrt{1-k}+\sqrt{(1+k)/(1-k)}\), by \(u+v\ge2k\).

Give the three right corners weight one and \(p\) weight
\(t\ge0\). By Cauchy applied to the heights, followed by
the reverse Lorentz inequality for their weighted sum of
unit vertex vectors and the projection of the centre,
\[
 \sum_i w_i(H_i^2-z)\ \ge\
  \frac{2z}{3+t}\sum_{i<j}w_iw_j(\cosh d(i,j)-1).
\]
Use the two lower bounds above. At each number of retaining
components the excess of the three right corners is available
from the whole class of right corners on quadrilaterals.
Include also each bonded Lambert quadrilateral at the cut
of a rectangle with \(uv>1\). Record its polygon weight at
its positive corner class. The count and excess over the count
can use at most one copy of the corresponding bonded corner
totals there. Charge three copies to the bonded polygons at
their right corners. The excess of \(p\) over the polygon
weight is now known on both kinds of rectangles. The common
divisor stays the same. Each polygon used has a unique positive
corner and is counted once.
