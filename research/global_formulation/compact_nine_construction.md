# Constructing a compact Coxeter chamber in dimension nine

The search starts with mirrors in a Lorentz space of dimension ten. It tests
the halfspace intersection of each proposed diagram directly. The published
compact examples in the dimension survey reach dimension eight.
[Felikson's survey of hyperbolic Coxeter polytopes](https://www.maths.dur.ac.uk/users/anna.felikson/Polytopes/polytopes.html)

## An explicit vertex and its nine finite neighbours

Write \(s=\sqrt2\), \(A=5+4s\), \(q=3+s\) and \(g=1+s\).
Use the form \(\langle e_0,e_0\rangle=-A\),
\(\langle e_i,e_j\rangle=\delta_{ij}\) for \(1\le i,j\le9\), with
\(e_0\) perpendicular to all spatial directions. Take the future sheet and
orient each wall \(n\) by \(\langle X,n\rangle\le0\).
The nine simple roots \(a_i=e_i-e_{i+1}\) for \(1\le i\le8\) and
\(a_9=e_8+e_9\) meet at the point represented by \(e_0\).

Let \(D_i=e_1+\cdots+e_i\). The following eight outward normals close
the nine edges issuing from this vertex. The spin directions are
\(D_8+e_9\) and \(D_8-e_9\).

| Outward normal | Edge at the original vertex, indexed by the released simple root |
|---|---|
| \(e_0-qe_1\) | 1 |
| \(e_0-gD_2-e_3\) | 2 and 3 |
| \(se_0-gD_4\) | 4 |
| \(\frac{41}{60}e_0-D_5\) | 5 |
| \(ge_0-(2+s)D_5-ge_6\) | 6 |
| \(\frac{81}{100}e_0-D_7\) | 7 |
| \(\frac{11}{12}e_0-D_8+e_9\) | 8 |
| \(\frac{11}{12}e_0-D_8-e_9\) | 9 |

For example, the first two normals have squares \(2q\) and \(2\) and
are perpendicular. The second pairs with \(a_2,a_3\) by \(-s,-1\),
so those angles are \(\pi/4,\pi/3\). Every other pair can be checked by
the same normalized Gram product. All these mirrors give genuine facets.
Indeed, let \(X\) be a strict timelike interior point, obtained by a small
perturbation of \(e_0\) into the finite chamber. For each outward normal
\(n\), the vector \(X-\langle X,n\rangle n/\langle n,n\rangle\) is
timelike and lies on that mirror. Its products with every other outward
normal are strictly negative because all pairwise products are nonpositive.

In the Klein chart write \(X=e_0-h\). A wall \(t e_0-b\) gives
\(b\cdot h\le At\). Along an original edge \(h=\lambda d\), the
endpoint is given by the smallest ratio \(At/(b\cdot d)\) with
\(b\cdot d>0\). It is finite precisely when
\(\lambda^2\lVert d\rVert^2<A\). This tests each neighbour against
every wall, including walls introduced later.

There is already a compact two-dimensional face after the first two
additional mirrors. In \(h_3=\cdots=h_9=0\), the remaining inequalities
are \(0\le h_2\le h_1\le g\) and \(h_1+h_2\le q\). Its four
vertices are \((0,0),(g,0),(g,2),(q/2,q/2)\). Their largest squared
Euclidean norm is \(g^2+4=7+2s<A\), so the whole quadrilateral lies
strictly inside the Klein ball.

## An escape between the closed edges

The seventeen mirrors still admit the point represented by

\[
Y=e_0-\tfrac65D_7-\tfrac35(e_8+e_9).
\]

It satisfies all seventeen halfspace inequalities and
\(\langle Y,Y\rangle=54/5-A>0\). A segment from an interior timelike
point to this point meets the light cone. This gives an explicit direction
to infinity despite the nine finite neighbours.
The additional normal

\[
C=\tfrac{67}{40}e_0-2D_7-e_8-e_9
\]

cuts off \(Y\), since \(\langle C,Y\rangle=18-67A/40>0\). It also
cuts the escape ray from \(e_0\) towards \(Y\) before the sphere.
Writing \(b=2D_7+e_8+e_9\), that ray has \(h=\lambda b\).
It meets the cap at \(\lambda=67A/(40\cdot30)\) and the sphere
at \(\lambda=\sqrt{A/30}\). The former is smaller because
\(\langle C,C\rangle=30-(67/40)^2 A>0\).
Changing the last spatial sign gives a second cap. Both caps have
Coxeter-compatible products with the rest of the list. The construction
allows these geometric caps without requiring their reflections to
preserve the lattice of the initial roots.

## Global test

The first ten walls (the nine simple roots and \(e_0-qe_1\)) give a
bounded Euclidean simplex in the Klein chart. Successively intersecting
it with the remaining halfspaces yields a Euclidean polytope. All of its
vertices must lie strictly inside the Klein ball for the hyperbolic
chamber to be compact. This condition suffices by convexity. A vertex
on or beyond the sphere gives an escape from any strict interior point.
Equivalently, every spatial direction \(d\ne0\) in the original
\(D_9\) cone must be cut before its ideal point
\(\sqrt A\,d/\lVert d\rVert\). A proposed cap \(t e_0-b\) does
so exactly when \(b\cdot d>0\) and
\((b\cdot d)^2>A t^2\lVert d\rVert^2\). This gives a way to choose
walls jointly. From any pair of incompatible mirrors choose at most
one, and for each observed escape direction require at least one mirror
that cuts it. A successful selection still has to pass the global
vertex test.
An independent projective check starts with the section \(\tau+h_1=1\)
of the future-time halfspace and the nine simple halfspaces and clips it
directly. Each arithmetic comparison in these checks is over
\(\mathbb Q(\sqrt2)\).
[Mirror construction](../../scripts/search_compact_nine_silver_walls.py) · [Geometric caps](../../scripts/extend_compact_nine_silver_caps.py) · [Independent compactness checker](../../scripts/check_compact_nine_silver_polytope.py)

## Search results on 25 December

The independent check of the seventeen-wall intersection finds all nine
finite neighbours of the original vertex. Of its 304 projective vertices,
14 are timelike and 290 are spacelike. On this same branch the two
additional caps described above and seven polar cuts give a 26-wall
intersection. Its 32 finite vertices include the original vertex and its
nine finite neighbours. Its other 1,184 projective vertices are spacelike.
[Seventeen outward normals](../../results/compact_nine_silver_17_walls_20261225.json) · [Nine endpoints and full check](../../results/compact_nine_silver_17_audit_20261225.json) · [Independent 26-wall check](../../results/compact_nine_silver_geometric1_audit_20261225.json)

On a separate branch, a box search in the ring \(\mathbb Z[\sqrt2]\)
found 143 distinct mirrors compatible with the initial eleven.
One selection gives 35 pairwise compatible mirrors and 68 finite
vertices. Its projective intersection also has 3,026 spacelike vertices.
[Root search and Gram matrix](../../results/compact_nine_silver_construct2_20261225.json) · [Independent 35-wall check](../../results/compact_nine_silver_construct2_audit_20261225.json)

A further method constructs a triangular face at a finite vertex with two
open edges. Keep their seven shared mirrors, and solve for a new normal
orthogonal to those seven with specified angles to the two remaining
vertex mirrors. Intersect the candidate with both edges, verify that the
two new endpoints lie inside the sphere, and test every other wall.
On a 25-wall chamber, the first 400 sampled edge pairs gave 47 distinct
choices of cap, each making a compact triangular face. Choosing one per
round gave three successive additions with angle orders \((4,3)\),
\((2,8)\), and \((4,3)\). The resulting 28-wall chamber has 70 finite
vertices and a strict spacelike escape. The 47 initial choices were
tested individually against the 25 walls.
[Two-edge construction and exact endpoints](../../results/compact_nine_silver_triangles1_20261225.json) · [Wall rotations along edges](../../results/compact_nine_silver_edge_rotations_20261225.json)

Starting with the 29-wall intersection obtained by rotating four walls
into place on a separate branch, the same construction supplied eight
successive triangle caps. The resulting 37-wall intersection has 92
finite vertices. It also has 4,905 spacelike projective vertices.
[All eight added walls and their finite endpoints](../../results/compact_nine_silver_triangles2_20261225.json) · [Independent 37-wall check](../../results/compact_nine_silver_triangles2_audit_20261225.json)

The two-edge prescription also works over larger real algebraic fields.
For example, at the corner with \(h=(q/2,q/2,0,\ldots,0)\) of the
25-wall intersection one cap makes angles \(\pi/3,\pi/20\) with the
released walls. It meets seven other walls orthogonally and is disjoint
from the remaining sixteen. The two new endpoint values of
\(\lVert h\rVert^2-A\) lie in \((-0.00508,-0.00506)\) and
\((-0.04274,-0.04272)\). The order-20 angle has normalized squared
Gram product \(4\cos^2(\pi/20)=2+2\cos(\pi/10)\), outside
\(\mathbb Q(\sqrt2)\), since \((2\cos(\pi/10))^2=(5+\sqrt5)/2\).
The construction specifies the normal by exact
algebraic expressions and verifies the strict inequalities with interval
arithmetic. Twelve such cap choices were certified separately at angle
orders 15 through 20.
[Coefficients, wall products and endpoint enclosures](../../results/compact_nine_real_full_20261225.json)

Two angles outside the quadratic field can occur in the same construction.
For a spatial vector \(B\), write
\(N(B)=\sqrt{(B\cdot B-1)/A}\,e_0-B\), which has square one.
Set \(a=1/\sqrt2\), \(b=(1+\sqrt3)/4\) and \(d=\sqrt2\cos(\pi/18)\).
Add \(N(B_1),N(B_2)\) to the eleven-wall starting chamber, with
\[
 B_1=(a+b)D_7+b e_8-b e_9,\qquad B_2=dD_5 .
\]
The first new mirror meets \(a_7,a_8\) at \(\pi/3,\pi/12\),
respectively, and the second meets \(a_5\) at \(\pi/18\). The two
new mirrors are disjoint. Edges 1, 2, 3, 5, 7 and 8 of the original
vertex now end inside the ball. A strict spacelike witness proves the
resulting thirteen-wall chamber still extends to infinity.
[Mixed-angle construction and all nine edge checks](../../results/compact_nine_mixed_angle_seed_20261225.json)

In this same chamber add the three normals
\[
 \tfrac{153}{250}e_0-D_4,\qquad
 \tfrac34e_0-D_6,\qquad
 \tfrac{459}{500}e_0-D_9 .
\]
All nine edges at the original vertex now have finite endpoints while
the orders 12 and 18 both occur. The check records all 120 wall pairs
and the first mirror reached on each edge. It also gives an explicit
ideal point strictly inside all sixteen wall halfspaces, so a whole
neighbourhood of ideal points remains exposed.
[Sixteen-facet mixed-angle construction, endpoints and ideal witness](../../results/compact_nine_mixed_closed_star_20261225.json)

For the joint selection, 167 distinct candidate walls were tested
against 284 directions in the fundamental cone. The whole pool cuts
163 of those directions. The maximum realized by a pairwise compatible
selection was 157. The saved selection has 102 walls including the nine
simple mirrors. For example, the direction with first coordinate 1,
next seven coordinates \(1/2\), and last coordinate \(-1/2\) escapes
the entire pool. This identifies a specific place to put a new wall.
[Selection, CP-SAT result and exact halfspace checks](../../results/compact_nine_silver_joint_cover_20261225.json)

Starting with those 102 walls, an adaptive construction added 123 more.
All 225 mirrors are pairwise compatible. Together they cut **all 284**
original ideal directions. On a finer set of directions, the 29th new
test returned a surviving ideal point. In physical Lorentz coordinates
it is represented by
\[
 X=(6/\sqrt A,-b),\qquad b=(4,2,2,2,2,1,1,1,-1).
\]
Here \(\lVert b\rVert^2=36\) and the exact check verifies
\(\langle X,n\rangle\le0\) for every one of the 225 outward normals.
The full intersection therefore reaches the ideal boundary.
[Adaptive construction and all 225 witness inequalities](../../results/compact_nine_silver_cover_repair_20261225.json)

## Why a new mirror can close a prescribed escape

For this quadratic form there is a direct construction at an arbitrary
ideal point. Let \(K=\mathbb Q(\sqrt2)\), let \(c\) be a strict future
timelike interior point of a finite chamber with wall normals over \(K\),
and let \(\ell\) be a future null ray in all its closed halfspaces.
Let \(U\) be the span of the old normals perpendicular to \(\ell\).
The form restricted to \(U\subset\ell^\perp\) is positive semidefinite.
It is positive definite on that span. Indeed, use a linearly independent
\(K\)-basis of \(U\). A singular Gram matrix would supply a nonzero
radical vector over \(K\), hence a nonzero isotropic vector over \(K\).
Conjugating \(\sqrt2\mapsto-\sqrt2\) makes the ambient form positive
definite, which rules this out.

Choose a future timelike \(p\in U^\perp\) and set
\(m=\ell-\varepsilon p\). For sufficiently small \(\varepsilon>0\),
\[
 \langle m,\ell\rangle=-\varepsilon\langle p,\ell\rangle>0,
 \qquad
 \langle m,m\rangle=-2\varepsilon\langle\ell,p\rangle
                       +\varepsilon^2\langle p,p\rangle>0 .
\]
Thus the wall with normal \(m\) cuts off \(\ell\). It stays orthogonal
to every wall in \(U\). For each other old normal \(n\),
\(\langle m,n\rangle\to\langle\ell,n\rangle<0\), while
\(\langle m,m\rangle\to0^+\), so their normalized Gram product is
strictly below \(-1\) for all sufficiently small \(\varepsilon\).
The original interior point still satisfies \(\langle c,m\rangle<0\).
Since \(U^\perp\) has a basis over \(K\), approximating \(m\) inside
this space by a \(K\)-vector preserves all the strict inequalities and
the required orthogonalities.

This works successively for any finite list of target rays. Previously
cut rays remain outside as each new halfspace is added. To construct a
compact chamber, a single finite, pairwise compatible list of mirrors
must cut **every** ideal direction. The argument above gives no
termination criterion for covering that continuum.

## A search with prescribed incidences

An independent search used an eighteen-facet combinatorial type with
444 prescribed vertices. It built ten-coordinate Lorentz normals by fixing
a positive definite vertex Gram matrix and fitting the remaining products.
Across 168 numerical fits the least observed maximum residual was 0.8814.
These fits supplied no Gram realization. The unsampled angle and distance
assignments on this incidence type remain open.
[Incidence and numerical fits](../../results/compact_nine_tree_gram_20261225.json)
