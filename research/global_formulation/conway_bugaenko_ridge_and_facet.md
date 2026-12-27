# Filling the Conway cusp with a compact Bugaenko ridge

An explicit deformation and six additional mirrors give a seventeen-facet
Coxeter chamber in hyperbolic nine-space. The two formerly parallel walls
now meet at angle \(\pi/6\) along Bugaenko’s compact seven-polytope.
A different wall is a copy of Bugaenko’s compact eight-polytope. The
resulting chamber still has an open set at infinity.
[Original twelve-wall chamber](../../results/conway_nine_a14_a2_20261225.json) · [Published seven-dimensional diagram, Figure 7](https://arxiv.org/pdf/math/0510238#page=26) · [Eight-dimensional Gram matrix and vertex certificate](../../data/known_examples/bugaenko_compact_h8.json)

## The eleven retained walls

Use outward normals of squared length two. Write the old path as
\(\alpha_1,\ldots,\alpha_9\) in original wall order \((8,6,0,9,2,11,7,4,10)\).
Delete \(\alpha_2\), retaining both formerly parallel walls \(n_5,n_1\).
The other fixed walls form \(A_1+E_8\), with isolated root \(\alpha_1\).
The \(E_8\) consists of \(\alpha_3,\ldots,\alpha_9\) and the original
wall 3 joined to \(\alpha_5\). Write \(z\) for their common future unit
normal and \(\omega_j\) for fundamental weights. The two moving walls are
\[
 n_5=-a\omega_{A_1}+\sqrt{a^2/2-2}\,z,\qquad
 n_1=-b\omega_{E_8,\mathrm{long}}+\sqrt{2b^2-2}\,z .
\]
At \(a=b=\sqrt5\) these give the original products. Set
\(\phi=(1+\sqrt5)/2\), \(h=\sqrt{2\phi}\), \(b=\phi\), and
\(a=\sqrt{4+3/\phi}\). Then \((n_1,n_5)=-\sqrt3\).
The old pair \(n_1,\alpha_9\) now meets at \(\pi/5\) and the opposite
pair \(n_5,\alpha_1\) stays ultraparallel.

Here \(a^2=1+3\phi\) has a negative conjugate. Thus the field
\(\mathbb Q(a)\) has a nonreal embedding. This subfield of the
normalized Gram-entry field would persist in every finite-volume
completion retaining the pair \(n_5,\alpha_1\). Such a completion
would fail the total-reality condition for quasi-arithmeticity.
[Vinberg’s criterion, condition V1](https://nvbogachev.github.io/Quasi_arithmetic_Coxeter_prisms-2024.pdf#page=6)

## The seven-dimensional ridge

Write \(F=\operatorname{span}(n_1,n_5)^\perp\). Its old seven
spatial roots form \(E_7\). In Bugaenko’s diagram the nodes
\((10,2,3,4,5,6,8)\) correspond to old roots
\((\alpha_8,\alpha_7,\alpha_6,\alpha_5,\alpha_4,\alpha_3,\text{old }3)\).
Let \(z_F\) be the future unit vector in \(F\) orthogonal to \(E_7\).
Add four mirrors \(Y=-\lambda+t z_F\), with \(E_7\) weights indexed by
the Bugaenko nodes in this table.

| Bugaenko node | \(\lambda\) | \(t/h\) |
|---|---|---|
| 1 | \(\phi\omega_2\) | \(\phi\) |
| 7 | \(\phi\omega_6\) | \(1\) |
| 9 | \(\sqrt2(\phi\omega_8+\omega_{10})\) | \(\phi^3/\sqrt2\) |
| 11 | \(\omega_6+2\phi\omega_{10}\) | \(\phi^2\) |

The Gram products of these eleven ridge walls reproduce the published
diagram. The dotted products are \(-\sqrt2\phi\) between 8 and 9, and
\(-2\phi\) between 10 and 11. All four added walls are perpendicular
to both retainers. The projections of \(\alpha_1,\alpha_9\) to \(F\)
are \(\sqrt{6\phi}\,z_F\) and \(-\omega_{10}+V z_F\), with
\(V^2=2\phi^2-1/2\). All eight products of these two original walls
with the four new walls are less than \(-2\). For \(\alpha_1\) this
follows from \(t\ge h\). For \(\alpha_9\) the four products, in table
order, are
\[
  2\phi-\phi Vh,\quad \phi-Vh,\quad
  (3\phi^2-\phi^3Vh)/\sqrt2,\quad 1+3\phi-\phi^2 Vh .
\]
Here \(Vh=\sqrt{7\phi+4}>\max(2\phi,2+\phi,3)\).
At the ridge, the original end wall \(\alpha_1\) misses \(n_5\).
The other end wall \(\alpha_9\) also misses the ridge, since
\(\langle n_5,n_1,\alpha_9\rangle\) is indefinite. Its restriction
to \(F\) is future timelike and hence strictly negative on the
future hyperboloid. Thus the entire compact \(P_7\) occurs.
[Exact fifteen-wall Gram matrices for both parameter choices](../../results/conway_nine_bugaenko_ridge_20261225.json) · [Ridge coordinate checker](../../scripts/check_conway_nine_bugaenko_ridge.py) · [Indexed seven-dimensional diagram](https://github.com/rgugliel/CoxIter/blob/b800be48d8240fbabd2d1c9542e61054584ad7fe/graphs/cocompact/7-Bugaenko.coxiter)

## The eight-dimensional facet

Use the numbering of the archived eight-dimensional Gram matrix here.
Identify its nodes \((1,2,3,4,5,6,7,9)\) with
\((\alpha_3,\alpha_4,\alpha_5,\alpha_6,\alpha_7,\alpha_8,\alpha_9,\text{old }3)\)
and its node 8 with \(n_1\). These nine walls are perpendicular to
\(\alpha_1\). Complete their diagram in \(\alpha_1^\perp\) with
\[
 C_0=-\phi\omega_1+\phi h z,\qquad
 C_{10}=-\omega_5-2\phi\omega_9+\phi^4 h z .
\]
These weights use the eight-dimensional numbering. The eleven
products are those of the archived \(P_8\). Both new walls are
perpendicular to \(\alpha_1\) and ultraparallel to \(n_5\).
In fact \((C_j,n_5)=-\sqrt3\,h_j/h<-2\), where \(h_j\) is the
coefficient of \(z\) in \(C_j\). This also leaves the compact ridge
in \(F\) intact.

To check all eight mixed pairs, project \(C\) to \(F\) in the form
\(-\lambda_C+k q z_F\), where \(q=h_j/\phi\) and \(k=\sqrt{1+3\phi}\).
The \(E_7\) weights \(\lambda_C\) are \(\phi\omega_6\) and
\(\omega_2+2\phi\omega_8\), respectively. In particular
\(\lambda_C^2=q^2+2\). For each added ridge wall
\(Y=-\lambda+t z_F\), both \(q,t\) are at least \(h\) and
\(\lambda^2=t^2+2\). Cauchy–Schwarz gives
\[
 -(C,Y)\;\ge\; kqt-\sqrt{(q^2+2)(t^2+2)}
          \;\ge\;(k-\phi)qt\;\ge\;2\phi(k-\phi)>2 ,
\]
since \(1+2/h^2=\phi\) and \(k>\sqrt5=\phi+1/\phi\).
Thus all seventeen walls have Coxeter angles or strictly positive
separations. The old \(A_1+E_8\) vertex \(z\) is strict at the other
eight walls. Moving slightly into its spherical chamber gives a strict
interior point. For walls with nonpositive off-diagonal products,
projection of such a point onto a single wall, or onto an elliptic
intersection, stays on the strict inner side of every other wall.
Consequently all seventeen walls are actual facets. At \(\alpha_1\)
the four \(Y\) and \(n_5\) are ultraparallel, leaving exactly the
eleven facets of the compact \(P_8\).
[Archived \(P_8\) reconstruction and outward normals](../../src/coxeter_polytopes/known_examples/bugaenko.py) · [Independent seventeen-wall coordinate checker](../../scripts/check_conway_nine_bugaenko_facet.py)

## An unbounded edge after both fillings

Take a vertex \(p\) of \(P_7\) on one of the four added walls \(Y\).
Its seven incident walls lie in \(F\). Together with \(n_1\) they
cut out an edge starting at \(p\), whose first endpoint is supplied
by \(n_5\). Let \(u\) be the unit vector in \(\operatorname{span}(n_1,n_5)\)
orthogonal to \(n_1\) and pointing strictly inside \(n_5\). Every point
\(p\cosh s+u\sinh s\), \(s>0\), satisfies all ridge-wall inequalities,
since \(u\) is perpendicular to those walls. The four other possible
cutting walls \(\alpha_1,\alpha_9,C_0,C_{10}\) are ultraparallel to
the active \(Y\). Their inequalities remain strict all the way to
the ideal endpoint \([p+u]\). The active normals there are precisely
the seven spherical walls through \(p\) and \(n_1\), an elliptic set.
An arbitrarily small perturbation of the null direction towards the
interior of their spherical chamber makes all inequalities strict.
The seventeen-wall chamber therefore still has infinite volume.
[Seventeen-wall coordinates, explicit null vector and exact products with every wall](../../results/conway_nine_bugaenko_facet_20261225.json)

## Closing the edges out of the compact ridge

Every vertex \(p\) of the ridge except its original \(E_7\) corner
lies on some added \(Y\), since the seven old ridge walls have just
one common point. At each such vertex the preceding argument works
in both transverse directions: choose the inward unit vector \(u\)
perpendicular to either \(n_1\) or \(n_5\). Thus \(x=p+u\)
has exactly eight active walls, and their diagram is elliptic. One
new mirror can give the associated escaping edge a finite endpoint.
Use its outward normal
\[
        X(t)=tp+\sqrt{t^2+2}\,u,\qquad t>0 .
\]
It has squared norm two, is perpendicular to all eight active walls,
and cuts the edge at \(\tanh s=t/\sqrt{t^2+2}\). Its product with
every other original wall is less than \(-2\) for sufficiently large
\(t\), since \(X(t)/t\to x\) and their original products with \(x\)
are strictly negative.

These mirrors can be inserted simultaneously at every such vertex
and in both transverse directions. Normalize all the directions as
above. Two different choices give distinct future null rays, whose
product is strictly negative. At a common sufficiently large \(t\),
all the new pair products are therefore less than \(-2\). A fixed
strict interior point remains strict by the same limit argument, and
each new facet is realized at the finite endpoint of its edge. This
gives finite endpoints to all these edges while retaining the compact
ridge and compact facet. To see what volume remains, choose an ideal
direction \(y\) that is strict at all seventeen original walls. Its
product with every one of the finitely many \(x\) is strictly negative.
Increasing \(t\) if necessary leaves \(y\), and an open neighborhood
of \(y\), strict at all the additional mirrors. These simultaneous
cuts consequently still give an infinite-volume chamber.

## A compactness test over the entire \(P_8\) facet

Two further constructions can be checked directly. An eighteenth mirror
cuts the exhibited escaping edge a distance \(\log 32\) from its finite
endpoint. The other transverse edge at the same \(P_7\) vertex still
reaches infinity. Separately, extend the diagram involution of \(P_8\)
to the ambient space by fixing \(\alpha_1\). The images of the five
walls outside the \(P_8\) prism can all be adjoined at once. All 25
pairings of an original with a reflected outer wall are strictly
ultraparallel. The 22-wall chamber retains the compact \(P_8\) facet
and both copies of the compact \(P_7\) ridge. Of the 41 vertices \(p\)
of \(P_8\), 37 give ideal directions \([p-\alpha_1/\sqrt2]\) lying
strictly inside all ten outer walls. Moving \(p\) slightly into the
interior of \(P_8\) keeps these strict inequalities and gives an open
ideal patch, so this chamber has infinite volume.
[Normals, mixed Gram products and surviving ideal directions](../../results/conway_nine_double_bugaenko_20261225.json)

Let \(a=\alpha_1/\sqrt2\) be the outward unit normal to the compact
facet. The eleven \(P_8\) wall normals are perpendicular to \(a\).
Consequently the region cut out by these twelve walls has coordinates
\[
 x(p,t)=p\cosh t-a\sinh t,\qquad p\in P_8,\quad t\ge0 .
\]
Its ideal directions are precisely \([p-a]\) for \(p\in P_8\).
Each of the five remaining walls is ultraparallel to the compact facet.
Any further wall in a compact Coxeter completion that retains the eleven
facet sides and the entire \(P_8\) must also be ultraparallel to that
facet. Indeed an intersecting pair of mirrors in a compact acute-angled
polytope cuts a ridge, and each ridge in this facet already has its two
bounding walls. A parallel pair is excluded by compactness.

Write the norm-two outer normal of such a wall as \(c=sq-ba\), with
\(q\) future unit timelike, \(s>0\), and \(b^2=s^2+2\), \(b>0\).
The nonpositive products with the eleven facet sides imply \(q\in P_8\).
At \([p-a]\) the wall product is \(b-s\cosh d(p,q)\). The wall
therefore cuts off the **open** ball \(d(p,q)<R\), where
\(\cosh R=b/s\). Equality leaves an ideal point on the new mirror.
The resulting chamber is compact exactly when these balls cover all
of \(P_8\). To see uniform boundedness, divide the inequality at
\(x(p,t)\) by \(b\cosh t\). On a cover, the minimum over the walls
of \(s\cosh d(p,q)/b\) is a continuous function on \(P_8\) whose
maximum is strictly less than one, giving a uniform upper bound on \(t\).

The Gram conditions can be checked in \(P_8\) itself. The normalized
product with its facet hyperplane \(H\) is
\(-\sinh d(q,H)/\sinh R\). For two covering balls the normalized
product of their corresponding walls is
\[
 \frac{\cosh R_i\cosh R_j-\cosh d(q_i,q_j)}
      {\sinh R_i\sinh R_j}.
\]
These numbers must be \(-\cos(\pi/m)\) or strictly below \(-1\).
Conversely, any finite open cover including the five original balls
and satisfying these pairwise and facet conditions gives a compact
Coxeter completion with this \(P_8\) facet. A point just inside the
relative interior of \(P_8\) is strict at every covering wall, so the
chamber has interior. Projection onto each bounding mirror preserves
the other strict inequalities. If the entire original \(P_7\) is
also to be preserved, impose the new wall inequalities at its vertices.

There is a finite compactness test even when every original vertex
probe is cut. Put \(l_i(p)=-s_i\langle p,q_i\rangle/b_i\). Intersect
\(P_8\) with the halfspaces \(l_i(p)\le l_j(p)\) for all \(j\).
On that cell \(l_i\) is a positive multiple of \(\cosh d(p,q_i)\),
a geodesically convex function. Its maximum on the compact hyperbolic
polytope is attained at a vertex. The open cover criterion is therefore
equivalent to \(l_i<1\) at every vertex of each nonempty cell, including
vertices created by the comparisons between different balls.

## Why vertex-centered mirrors leave a gap

In the 22-wall chamber no number of additional covering balls centered
at vertices of \(P_8\) can give compactness. For a vertex \(q\), let
\(h_q\) be the smallest of \(-\langle q,n_j\rangle\) over the
nonincident norm-two facet normals of \(P_8\). A wall with normal
\(s q-ba\) has nonzero Coxeter product of magnitude at least one with
each such facet, so \(s h_q\ge1\) and \(b/s\le\sqrt{1+2h_q^2}\).
Let \(p\) be the future unit normalization of \(v_1+2v_{23}\), using
the zero-based vertex ordering in the archived \(P_8\) fixture and
future unit vertex vectors. The ray \(p-a\) is strict at all ten
outer walls. At **each** of the 41 possible centers \(q\), the checker
verifies \(\cosh d(p,q)-\sqrt{1+2h_q^2}>0.0162\) by directed interval
arithmetic. Thus any compact completion preserving this facet must
include a new covering ball whose center is not a facet vertex.
[Witness, weights and certified margins](../../results/conway_nine_bugaenko_vertex_caps_20261225.json)

One can place a Coxeter mirror directly at that missing center. Use
\(c(p)=16p-\sqrt{258}\,a\); it has norm two and
\(\langle p-a,c(p)\rangle=\sqrt{258}-16>0\). The same formula at each
of the 37 previously open facet vertices supplies 37 further mirrors.
In this 60-wall chamber all added mirrors are mutually ultraparallel.
Each is perpendicular to the \(P_8\) sides at its center and
ultraparallel to every other original wall. Thus the 23rd mirror cuts
the nonvertex gap and all 41 edges leaving \(P_8\) have finite endpoints
after the 37 further cuts. Nevertheless the normalized sum of fixture
vertices 0 and 1 gives a point \(p'\) for which \(p'-a\) survives
every cut. Its inequalities at the 48 outer walls are strict, so nearby
interior points of \(P_8\) give an open ideal patch.
[All 38 normals, finite-edge coverage and the remaining ideal ray](../../results/conway_nine_bugaenko_oblique_cap_20261225.json)

There is a separate obstruction for new mirrors perpendicular to
all seven incident walls at a vertex \(v\) of the original \(P_7\)
ridge. Such a norm-two normal is \(t v+w\), with \(v\) future unit,
\(w\) in the positive plane of the two retainers, and
\(t^2=\|w\|^2-2\). A wall preserving the ridge has \(t>0\). If its
two norm-two retainer contact magnitudes are \(c_1,c_5\), then
\(\|w\|^2=2(c_1^2+c_5^2)+2\sqrt3\,c_1c_5\).
When both are nonzero each is at least one. If one vanishes, the other
must exceed one since \(t>0\), and the smallest permissible larger
value is \(\sqrt2\). It follows that \(\|w\|/t\le\sqrt2\), with no
upper limit on the Coxeter labels or dotted distances.

For the 17-wall chamber, project the null ray above \(P_8\) vertex
36 onto the Lorentz space of the ridge and normalize to a future unit
point \(p_F\). Its minimum \(\cosh d(p_F,v)\) over all 50 vertices
of \(P_7\) exceeds \(1.56958>\sqrt2\). The length of the removed
plane component equals the magnitude of the timelike projection,
so Cauchy–Schwarz makes the original ray's product with every
\(t v+w\) strictly negative. The same ray survives any number of
such mirrors.
[All-order ridge witness and 50 distances](../../results/conway_nine_bugaenko_all_order_20261225.json)
