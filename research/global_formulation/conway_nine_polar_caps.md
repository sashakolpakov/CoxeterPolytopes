# Polar caps after deleting two walls of the one-cusped nine-face

Delete one wall of the \(\widetilde A_1\) cusp component and one of
the \(\widetilde E_7\) component from the 12-facet Conway nine-face.
Keep the angles of all finite pairs in the ten surviving walls. Among
these ten there is exactly one remaining pair whose inner product is
free. Write \(-w\) for its entry after normalizing each diagonal to
two. Originally \(w=\sqrt5\). All other off-diagonal entries are
zero or \(-1\).
[Original Gram matrix and cusp link](../../results/conway_nine_a14_a2_20261225.json)

Consider parameter values for which the ten normals form a Lorentzian
basis and their inward halfspaces have interior. They then define a
projective simplex, possibly with vertices outside the hyperbolic ball.
A vertex-polar truncation cuts an exterior vertex using the polar
hyperplane of that vertex. Such a cap is perpendicular to its nine
incident walls. No choice of these caps gives a compact Coxeter
nine-polytope in any of the sixteen families.

## The fourteen disconnected diagrams

In each of fourteen cases, the diagram splits off at least one
nonempty spherical component. The Gram matrix on that component is
unchanged throughout the deformation and is positive definite. Thus
the Lorentz space splits orthogonally as \(U\oplus E\), with \(E\)
the positive definite span of this component. Each old normal lies
in one summand. Every vertex-polar normal does also, since it is
proportional to a member of the dual basis.

Take a strict interior point \(x=u+e\) after any such truncations.
Its component \(u\) is future timelike, and \(e\ne0\) because there are
strict wall inequalities in \(E\). Scale the components separately
to \((u,u)=-1\) and \((e,e)=1\). Every point
\[
                 x(t)=u\cosh t+e\sinh t,\qquad t>0,
\]
still satisfies all the strict wall inequalities, since each depends
on a single component. This ray limits to \([u+e]\) on the ideal
boundary. Any compact completion must use additional walls that
couple the summands.

## The two connected paths

Deleting wall 3 and either wall 1 or wall 5 leaves a ten-node path.
Orient the path with the free bond first. Number its nodes from
0 to 9, let \(G\) be the tridiagonal Gram matrix and \(D_k\) its
leading principal determinant of order \(k\). Tridiagonal expansion
gives
\[
D_0=1,\qquad D_k=2k-(k-1)w^2\quad(1\le k\le10).
\]
On the nonsingular Lorentzian branch \(D_{10}<0\).
Writing \(H=G^{-1}\), cofactor expansion on the path yields
\[
H_{ii}=\frac{D_i(10-i)}{D_{10}},\qquad
H_{ij}=\frac{D_i(10-j)}{D_{10}}\quad(2\le i<j\le9).
\]
An exterior vertex has \(H_{ii}>0\). Necessarily \(i\ge2\) and
\(D_i<0\). Its oriented polar-cap normal is proportional by a
positive scalar to minus the \(i\)th dual vector, since this vector
points along the exterior vertex ray. For exterior vertices \(i<j\)
the inner product of their cap normals therefore has the sign of
\(H_{ij}>0\). In an acute-angled hyperbolic polytope distinct
essential outward facet normals have nonpositive inner product.
Hence at most one vertex-polar cap can be an essential Coxeter facet.

The ten walls and at most one essential polar cap give at most
eleven facets. A compact hyperbolic Coxeter nine-polytope needs at
least fourteen by the classifications through \(d+4\) facets.
If all ten walls are retained, a compact completion must add at
least four facets. At least three of the new mirrors must differ
from the vertex-polar mirrors.
[Facet-count classifications](https://www.sciencedirect.com/science/article/abs/pii/S0195669824000428) · [Projected coefficients and component check](../../scripts/check_conway_nine_polar_caps.py)

## New mirrors meeting the ten old mirrors at right angles or \(\pi/3\)

One can also search oblique caps exhaustively under a specific angle
restriction. Require **each** new facet to meet **each** of the ten
old facets at \(\pi/2\) or \(\pi/3\). Allow every Coxeter angle and
every positive mirror distance between the new facets. Over all
sixteen families, at most **three** such new facets can coexist.
At least four are needed to have fourteen facets. Consequently a
compact completion preserving the ten old facets must include a new
facet that is ultraparallel to an old facet or meets an old facet at
an angle \(\pi/m\) with \(m\ge4\).
[Exact results for all sixteen deletions](../../results/conway_nine_oblique_caps_20261225.json) · [Parameter and compatibility checker](../../scripts/check_conway_nine_oblique_caps.py)

For the deletion pairs \((1,0),(1,4),(5,6),(5,7)\) the maximum is
two, so at least two added facets must have such a heavier or
ultraparallel contact with an old facet.

Normalize a new normal \(v\) by \((v,v)=2\), and let \(n_i\) be the
ten old normals, also of norm squared two. Their products with \(v\)
are \((v,n_i)=-b_i\) for a nonzero vector \(b\in\{0,1\}^{10}\).
The basis \(n_i\) determines the coordinates of \(v\) as
\(-G(w)^{-1}b\). Its length condition is the polynomial equation
\[
        b^T\operatorname{adj}(G(w))b-2\det G(w)=0 .
\]
Only the two symmetric entries on the free bond involve \(w\), so
every cofactor and the determinant have degree at most two. The
integer coefficients are recovered from exact values at \(0,1,-1\).
If \(b\) is supported outside the component containing the free
bond, its normal is a nonpositive combination of old normals in
positive definite summands. It excludes the whole strict interior
and can be discarded. In every other case the checker verifies that
the polynomial has a nonzero coefficient. Thus all possible parameters
are explicit rational or real quadratic numbers. A permitted
parameter has negative determinant and either \(w>2\) or
\(w=2\cos(\pi/m)\) for a finite meeting pair.

At one such parameter, a second proposed wall with vector \(c\)
has Gram product \(h=b^TG(w)^{-1}c\) with \(v\). For distinct
facets of a compact Coxeter chamber either \(-h>2\) or
\(-h=2\cos(\pi/m)\) for \(m\ge2\). The latter number has degree
\(\varphi(2m)/2\) over the rationals, so in this field its possible
values are \(0,1,\sqrt2,(1+\sqrt5)/2,\sqrt3\). The check compares
these values and tests the strict ultraparallel inequality by exact
quadratic arithmetic. It builds the graph of compatible choices
and checks for a clique of size four. In one family a parameter can
admit 24 individual candidates, but no family admits a four-clique.
This is a necessary pair test, so it suffices to exclude the
specified compact completions.
