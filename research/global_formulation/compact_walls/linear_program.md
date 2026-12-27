# A distance comparison before averaging

This is a proposed extension of the [retained-angle models](../compact_distance_replay.md#retained-angles-in-the-fixed-dimensional-programs).
Its coefficient is admitted only after complete coverage of all wall
choices for the stated ambient dimension. Local proof inputs require
independent review. No change to a reviewed bound is asserted here.

## Geometric data

Fix \(n=9\) or \(10\). For every compact chamber of that dimension
choose any strictly interior centre, one of its farthest vertices \(p\)
and the same normalized functional \(F\) as in the
[wall comparison](coverage.md). At a tie use either vertex. All
incidence data, component ranks, heights, wall distances and moments
are the ones from the [parent model](../compact_retained_angles.py).
In particular the original 26 feature coefficients remain free.

The [rank reduction](../compact_small_side.md) gives the following
disjoint alternatives at \(p\), where zero ranks are padding.

| Ranks \(R\) | Scope in dimension nine | Scope in dimension ten |
|---|---|---|
| \(0,0,n\) | \(A,B,D\) | \(A,B,D\) |
| \(0,1,n-1\) | \(A,B,D,E\) beside a singleton | \(A,B,D\) beside a singleton |
| \(0,2,n-2\) | \(A,B,D,E\) beside a dihedral | \(A,B,D,E\) beside a dihedral |

The singleton has a pure dotted opposite. The dihedral has a common
opposite perpendicular to the large component, and old label
\(3,4,5,7,8,9\). The first statement uses the
[singleton proof](../compact_small_side.md#a-singleton-beside-rank-eight-or-nine)
and the second uses the [low dihedral proof](../compact_small_side.md#a-dihedral-with-a-single-partner).
These are restrictions proved for the old small component. Every new
finite label and every disjoint distance on the remaining walls stays
in the domain, including all unbounded tails. There are 31 scopes in
dimension nine and 30 in dimension ten.

For each scope mark the actual opposite on every edge of the vertex.
There is one variable for each **distinct** opposite, shared by all
the edges that end on it. The [edge comparisons](coverage.md) and
[neighbouring vertices](endpoints.md) keep a single centre, with
\(E=|x|^2=\xi^\top G^{-1}\xi<1\). No auxiliary point is required to be
farthest unless it is the original \(p\). Only stated Coxeter faces
receive lower-dimensional radius bounds. In particular a projected
angle in a polygon is not assumed to be a submultiple of \(\pi\).

## Local linear certificate

The elementary cone restriction on \((E,\xi)\) is
\[
          \begin{pmatrix}E&\xi^\top\\ \xi&G\end{pmatrix}
                         \succeq 0 .
\]
Here \(G\) is the Gram on the old incident unit normals and is
positive definite. The actual occurrence gives equality in its
Schur complement. For the lower bound we need only the inequality.
Every test vector \((1,-u)\) gives a linear row
\(E-2u^\top\xi+u^\top G u\ge0\).

For clarity, consider one local alternative carrying mass \(m\).
Use \(s,\lambda\) for the integral of \(E,\xi\) on it. If its
outward comparison rows are \(A\lambda\ge b m\), a nonnegative
integer combination gives \(v^\top\lambda\ge h m\). Fix a
rational target \(e\le1\). For \(h>0\), choose \(u=e v/h\).
The linear dual follows by expanding three terms.
\[
\begin{split}
s-e m={}&(s-2u^\top\lambda+u^\top G u\,m)\\
        &+\frac{2e}{h}(v^\top\lambda-h m)
          +(e-u^\top G u)m.
\end{split}
\]
The final coefficient is nonnegative exactly when
\(h^2\ge e\,v^\top G v\). Thus a successful comparison uses one
supporting linear form of the cone. The integer arithmetic is in
[the price checker](price.hpp). It does not require a floating point
infeasibility decision. In an interval type use the checked upper
bound on \(v^\top Gv\), or apply the identity at each actual Gram
before integrating.

The conditional checks work by restricting a putative occurrence
to \(E<e\). If a wall choice is impossible there, its conditional
mass on this sublevel is zero. If a row is inferred using \(E<e\),
it is used only on this same sublevel. Disjunctions over axes and
over distance intervals cover every possible choice by the
[coverage proof](coverage.md). When intervals overlap, assign a
boundary occurrence to the first containing child. This gives a
partition for taking sums, without imposing strict interval tests
on the checker. Exhaustive closure of the sublevel proves \(E\ge e\)
on all occurrences of the rank event. Incomplete searches, chosen
first-wall checks and numerical prices cannot give this inference.

## Projection onto the original LP

In the original coordinates, let \(m_R\) be the mass of rank event
\(R\) and \(s_R\) the sum of the energies on its nonzero slots.
The actual lift of one chamber has one mass equal to one, with the
other masses and their energies zero. All three comparisons
\[
                  s_R-e m_R\ge0
\]
commute with averaging. Each is homogeneous and uses the original
event and energy variables. No equation between different measures
has been multiplied by a local variable. The SDP and LP retain
every original cone and equation.

For the remaining triples the parent has \(m_R=0\). Add the
inherited rank prices on their slots, and subtract the difference
between their total price and \(e\) times the zero-mass equation.
The sum now gives \(s_R-e m_R\) for these triples as well. Summing
over \(R\), use the total mass and rank energy equations to obtain
\[
                  \sum_D E_D-e\ \ge\ 0 .
\]
Here \(E_D\) is the old aggregate energy for type \(D\). The
[implementation](../compact_wall_model.py) expands this certificate
on the original arrays. The closed relaxation can attain one.
If its exact lower bound is one, an actual strictly interior
centre is excluded by \(E<1\). An optimum below one leaves the
dimension undecided.

## A feasibility test without a strict inequality

There is also an equivalent unnormalized form of the test. It
explains why equality at one is enough, even if no uniform gap
from one is known. Take a unit interior centre \(z\), set
\(a=-p\cdot z=\cosh R\), and write \(z=ap-w\) with \(w\perp p\).
In the notation above \(x=w/a\). The identity \(z^2=-1\) says
\[
                  a^2-\sum_D |w_D|^2=1 ,
\]
where \(w_D\) is the orthogonal projection onto a component.
Use \(M=a^2\) and multiply **every** coordinate, including each
mass, by \(M\). Each affine row becomes homogeneous by putting
\(M\) in place of its constant one. The lifted cone and equality
rows follow by positive scaling. Conversely, a scaled solution
with \(M\ge1\) and
\[
                  M-\sum_D T_D=1
\]
divides by \(M\) to a normalized solution with total energy
strictly below one. Here \(T_D=M E_D\). This is an exact change
of coordinates for that feasibility question.

The same nonnegative cone multipliers and equality multipliers
as in the normalized dual yield \(\sum_D T_D-eM\ge0\). Adding the
last equation gives
\[
                      (1-e)M-1\ge0.
\]
For example at \(e=19/20\) the consequence is \(M\ge20\).
At \(e=1\) this is a linear certificate of infeasibility, with
constant \(-1\). No truncation of \(M\), approximation of a
strict inequality or lower bound on \(1-E\) enters the argument.

An alternative formulation keeps the normalized energy \(E\)
and adds the single block
\[
            \begin{pmatrix}1-E&1\\1&M\end{pmatrix}\succeq0 .
\]
This block has a completion exactly for \(E<1\). The homogeneous
linear formulation already suffices, and the block is unnecessary
in the stored optimization models.

## Why the dimension range is finite

Suppose that \(n\ge9\) is the least dimension of a compact
counterexample. The following reduction uses no arithmeticity.
For context see [Allcock, Section 2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8)
on Coxeter faces and [Alexandrov, Section 4](https://arxiv.org/pdf/2203.07248#page=18)
on the polygon count. We include the short arguments.

### Descending two dimensions

Let \(n\ge11\). Two walls meeting with label \(m\ge4\) would give
a compact Coxeter face of dimension \(n-2\), contrary to minimality.
Here is the verification of the angle assertion in this special case.
For each dihedral angle of the face, use the positive definite
four-wall diagram consisting of the original pair and the other
two walls at the angle. Project the last two normals off the pair.
If neither attaches to the pair, their angle is unchanged.

By the finite classification the only connected rank-four extensions
of the pair are \(B_4,F_4,H_4\). With just one attachment and
a nonright angle the diagram is a path beginning at the multiple
bond, with two remaining simple bonds. The attached normal has
projected length \(\sqrt{1-1/(4\sin^2(\pi/m))}\). Dividing \(1/2\)
by this length gives \(\cos(\pi/4)\) for \(m=4\) and
\(\cos(\pi/10)\) for \(m=5\). A disconnected extra node gives
a right angle. Two attachments require \(F_4\), one on each end
of the middle double bond. Their projected lengths are both
\(1/\sqrt2\) and their inner product is \(-\sqrt2/4\), again a
Coxeter angle. This exhausts the possibilities. In particular this
descent does not assume a Coxeter structure on arbitrary faces.

It follows that meeting walls have labels two and three only.
The chamber is flag, meaning that pairwise meeting facets intersect
simultaneously. Indeed their Gram is \(I-A/2\) for a simple graph
with adjacency matrix \(A\). A singular positive semidefinite
connected principal submatrix would yield a positive combination
of the corresponding normals of square zero. This vector is nonzero
and future pointing by testing against an interior point. All other
products are nonpositive by acuteness. The resulting ideal point
contradicts compactness.

Every such graph failing positive definiteness contains a principal
submatrix of this kind. A shortest cycle or a four-leaf star suffices
if present. In a tree with two trivalent nodes take the path between
them and two further leaves at each end. Give the path values two
and the leaves values one to obtain the positive null vector.
For one trivalent node, let \(a,b,c\) be the three arm lengths in
edges plus one, in increasing order. Eliminating the arms leaves the
central pivot \((1/a+1/b+1/c-1)/2\). If this is nonpositive the
arms contain one of \((3,3,3),(2,4,4),(2,3,6)\) by truncation.
Each gives a zero pivot. Paths are positive definite. Consequently
the Gram on every pairwise meeting collection is positive definite,
and projecting an interior point off these normals gives a common
point by inverse positivity.

### A count that works for every \(n\ge13\)

Let \(V,P,Q\) count vertices, two-faces and quadrilaterals.
The incident normals at any vertex lie in its positive definite
tangent space. A linear dependence in one of the connected blocks
would give a nonnegative dependence by the Perron eigenvector of
the weighted adjacency matrix. Testing on an interior point rules
it out. Hence the chamber is simple, so
\(\binom n2 V\) counts incidences of vertices and two-faces.
Take a generic linear functional in the Klein model. At a vertex
with \(j\) descending edges exactly \(\binom j2\) polygons attain
their maximum and \(\binom{n-j}2\) their minimum. Indeed the two
directions generate the tangent cone of that polygon there.
Counting both extrema and minimizing the summand gives
\[
    2P=\sum_v\left(\binom{j_v}2+\binom{n-j_v}2\right)
       > V\left(\binom{\lfloor n/2\rfloor}2+
                 \binom{\lceil n/2\rceil}2\right).
\]
The global minimum and maximum make the inequality strict.
The mean number of sides \(\kappa=\binom n2 V/P\) is thus less
than \(4(n-1)/(n-2)\) in even dimension and \(4n/(n-1)\) in odd
dimension. Both expressions are at most \(13/3\) for \(n\ge13\).

Flagness excludes triangles. For a quadrilateral take the four
additional facets cutting its sides. Opposite ones must be disjoint
by flagness with the defining facets of the polygon. Their products
are below \(-1\), since a positive definite pair has a common point
by projection and a zero determinant gives a feasible ideal point.
If all four
consecutive pairs were orthogonal, there would be two orthogonal
negative directions, one from each disjoint pair of normals. This
is impossible in Lorentz signature. Charge this quadrilateral to
one consecutive pair with a bond, at the vertex they cut out on the
polygon. A vertex and the pair determine the polygon, and a
positive definite vertex diagram has at most \(n-1\) bonds.
Consequently
\[
       (n-1)V\ \ge Q\ \ge 5P-\binom n2 V
        > \frac{2}{13}\binom n2 V\ \ge(n-1)V .
\]
This excludes the entire infinite range as a least counterexample.
Thus the cases to be settled are unrestricted dimensions nine and
ten and the flag cases with only simple bonds in eleven and twelve.
The [earlier flag calculations](../compact_projection.md#two-separated-edges-in-a-flag-diagram)
address the latter two under their stated hypotheses.

## A direct version of the last two tests

For the simply laced cases there is a second possible way to
use the same comparison as in dimensions nine and ten. Its price
does not require any chamber of lower dimension. The following
describes the domain. A completed verification must separately show
that every remaining case closes.

Every old component is of type \(A,D,E\). On each original edge,
the actual opposite must be disjoint from the dropped wall. Otherwise
the \(n+1\) walls would all intersect pairwise and hence have a
common point by flagness. Thus all opening parameters are dotted.
The retained contacts are zero or \(1/2\). Two different edges
cannot have the same opposite, since that would require a single
wall both meeting and missing the same old wall.

Consider any bond \(ij\) in a component, with \(K=U_i\cdot U_j\).
As the two closing walls differ, the
[two-direction comparison](../compact_projection.md#releasing-two-directions)
gives a feasible displacement with tangent at least
\(\sqrt{2K/(1+K)}\) on their plane. Consequently that component
costs at least
\[
               J(K)=\frac{K}{1+\sqrt{1-K^2}} .
\]
In an \(A_r\) chain use the middle bond. With \(a=\lfloor r/2\rfloor\)
and \(b=r-a\) one has \(K^2=ab/((a+1)(b+1))\).
In \(D_r\) use the last edge of the stem, with
\(K^2=(r-3)/(r-2)\). Every \(E_r\) contains a \(D_5\) where this
value is \(2/3\). Enlarging the diagram cannot decrease this
correlation, since after eliminating the other nodes of the tree
the two diagonal entries can only decrease while the bond is fixed.
These choices give the following lower bounds after multiplication
by \(1000\) and rounding down, with slack allowed.

| Rank | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Price | 267 | 317 | 381 | 414 | 451 | 474 | 500 | 517 | 536 | 540 | 540 |

If there are \(m\ge2\) singletons, sum
[the two-component bound](../compact_projection.md#inequalities-on-different-components)
over all their pairs. In the same units they cost at least
\(267m/2\). One singleton receives zero. The
[domain generator](../../../scripts/check_compact_wall_scope.py)
forms every partition of the dimension and every allowed choice
of component types, in decreasing rank and then alphabetical order.
Only sums reaching \(1000\) are discarded. The comparison uses
the full domain of every retained direction, including the whole
interval of disjoint distances. At a different vertex allowing
extra angle alternatives merely weakens the test.

## Reading the verification records

In dimension ten at \(e=19/20\), the [scope audit](../../../results/compact_cwscope3_20261223.json)
joins the [24 dihedral cases](../../../results/compact_cw65_20261223.json),
the [chains and singleton cases](../../../results/compact_cw66_20261223.json)
and the [two final forks](../../../results/compact_cw68_20261223.json).
Each counted case has a complete set of root alternatives for its
chosen first edge, mask \(1023\), and no open leaf. Earlier cutoffs
at the two forks, including [the second attempt](../../../results/compact_cw67_20261223.json),
supply no conclusion. Replay the audit with the serial watchdog,
using the [archived source](../../../results/compact_walls10_095_source_20261223.json.gz).

~~~sh
scripts/check_compact_wall_scope.py --dimension 10 --energy 9500 --b7 750 \
  --archive results/compact_walls10_095_source_20261223.json.gz \
  results/compact_cw65_20261223.json results/compact_cw66_20261223.json \
  results/compact_cw68_20261223.json
~~~

The archive is a compressed JSON map from paths to their contents.
For a full geometric replay use exactly that tree in a separate
working directory and the arguments in each record's command field.
The audit itself checks completeness and provenance of the recorded
runs. It does not recompute the geometric prices.
Later versions include optional angular and interval refinements
described in the linked notes. The version for a particular conclusion
is always the one named in its audit.
