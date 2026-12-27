# Coupling all released sets to the polygon table

The scope is a compact Coxeter chamber in fixed dimension nine
or ten, with any finite labels on meeting walls and any distances
between disjoint walls. We use the full
[preceding model](compact_angular_bounds.md) with the original
26 free feature coefficients, one measure and one centre. Five
families of rows are added.

* The [exchanges](compact_angular_exchange.md) and the
  [two steps in a polygon](compact_angular_poles.md) use existing
  observations. The former take the two directions of each actual
  edge. The latter charge every corner of every polygon with at
  least five sides.
* Within each occurrence of a component, use every subset of its
  nodes. Put a price on allowing simultaneous replacement. The
  amounts saved on edges of a forest refer to the original pairs
  of directions, including the triangular exceptions.
* Sum the [product test](compact_angular_product.md) and the
  [higher dimensional prices](compact_angular_poles.md#charging-higher-dimensional-faces)
  over all faces. The only state specifying the other components
  is the original common occurrence measure. No list of possible
  vertex diagrams is used.
* Count every face once, and count its vertices separately by
  the sizes of the groups of directions with a common arriving
  wall. The [face identities](compact_angular_links.md) share
  their ordinary vertex, triangle and quadrilateral totals with
  the original census. The same counts give the signed sums
  of the [angles](compact_angular_curvature.md) and
  [polygon areas by retaining type](compact_angular_areas.md).
  Use the [walk weights](compact_angular_weighted.md) to count
  the faces again with the heights in the angular observations.
* On each directed edge distinguish the components that remain
  after deleting the departing wall. Their [length estimates](compact_angular_retentions.md)
  use the two orientations of this edge and the original
  component energies. This uses one fixed centre for every edge.

## One observation on each internal pair

Put \(y_i=\tanh^2 L_i\), \(t_i=\sqrt{y_i}\) for the actual full
edge length. On directions in one component use
\(k=U_i\cdot U_j\), \(w=y_i+y_j\), \(P=t_it_j\). With this
pair record
\[
              g=\frac{2kP-k^2w}{1-k^2}.
\]
All observations here carry weight \(H_p^2\), divided by the
original total squared height. Record the mass and integral of
\(w\) on triangles separately. Their sums by the unchanged
corner classes are exactly the mass and the speed sum in
the triangle part of the polygon table. The corresponding two
observations on all other polygons are obtained by subtraction.

For rational \(0\le l\le k\le h\le1,\ l<1\), use
\[
 \begin{split}
 0\le g&\le \frac h{1+h}w ,\\
 g&\ge\frac{l^2}{1+l^2}w,\qquad
 g\ge\left(1-\frac1{(1+l)^2}\right)w-\frac{2l}{(1+l)^2}.
 \end{split}
\]
In fact \(kt_i\le t_j\) and conversely, by the residual estimate
for a shared arriving wall or \(P\ge k\) otherwise. Hence
\(P\ge kw/(1+k^2)\) by factoring
\((t_i-kt_j)(t_j-kt_i)\). Together with \(2P\le w\) this gives
the first two bounds. If \(w\le1+k^2\), the second lower
plane at \(k\) lies below the first. Otherwise \(w\le1+P^2\)
gives \((P-k)(1+k)\ge w-1-k^2\), proving the second plane
at \(k\). It remains valid with \(l\). For \(w\le1+l^2\) use the first
plane at \(l\). For \(w>1+l^2\) the second plane is increasing
on \([l,k]\) since its derivative at \(x\) is
\(2(w+x-1)/(1+x)^3\).

Off triangles we also have \(w\ge2l\) and
\[
          g\ge l^2,\qquad g\ge \frac{l^2}{1-l^2}(2-w).
\]
These follow from \(P\ge k\) and the forest argument. Use
the two unrestricted lower planes on triangle data and all
four planes elsewhere. Add every choice of one plane for
each part before comparing with the single total observation
of \(g\). All coefficient roundings weaken the estimates on
the indicated nonnegative observations.

## Nonadjacent corners

Use the [directional comparison](compact_angular_sperner.md#a-comparison-without-a-maximum)
on nonadjacent corners of every polygon with at least four sides.
This particular application uses any such pair directly. It needs
neither a maximum nor a restriction on the possible new walls.
For each [corner class](compact_angular_sizes.md) put
\(E=b+c\), \(q=(E-c/l)/2\) for \(l>0\), and \(q=0\)
otherwise. Here \(l\) is the class lower bound for the angle
cosine \(k\). The actual squared component perpendicular to the
bisector is nonnegative and at least \(q\), even if this last
expression is negative. Put \(\rho=\sqrt{(1+l)/(1-l)}\).
Summing (8) over the ordered nonadjacent pairs and dividing
by the number of partners at each corner gives
\[
    \sum_p \left(2E_p-(\rho_p-1)z_p-\rho_p q_p\right)\ge0.
\]
The replacement of \(\rho_p\) by a lower estimate is made
on the actual nonnegative squared component before using \(q_p\).

For the second test let \(v=1\) for quadrilaterals and \(3/2\)
for all longer polygons. Write \(M_p=v/(1-k_p)\). In the
[bisector estimate](compact_angular_sperner.md#keeping-the-direction-in-the-disk-comparison)
use \((\sqrt{M_p}-\sqrt v)(\sqrt{M_b}-\sqrt v)\ge0\)
for the pair \(p,b\). Dividing the sum by the same multiplicity
yields
\[
   \sum_p\left(E_p-q_p-
        \left(\frac{v}{\sqrt{1-l_p}}-\frac{1+v}{2}\right)z_p\right)\ge0 .
\]
Sum separately at each retaining component count and for each
of the two size ranges. Both tests use existing coordinates.

## From pairs to subspaces

Write \(m=H_p^2\) at an incidence and \(e_T=f_T^\top C_T f_T\)
for the energy on an occurrence \(T\) in its old wall basis.
On the selected nodes \(U\) of \(T\), take a spanning tree
of maximum total lower correlation, resolving ties by node
order. Any tree works in the proof. Put
\[
  W_T(U)=\sum_{i\in U}y_i-\sum_{ij\text{ in the tree}}g_{ij},
  \qquad E_T(U)=e_T-e_{T-U}.
\]
Use zero for the empty subset. Apply the forest argument in
the face releasing \(U\), with all other walls retained. It gives
\(m W_T(U)\ge E_T(U)\). The chamber centre projected onto this
face still satisfies all its wall inequalities, by the
projection argument in the product test. A singleton uses the
existing squared axis height. The full set uses \(e_T\).
For proper larger subsets take the same directed bounds on
the smaller inverse matrices as in the
[edge projection calculation](compact_angular_projection.md).
In particular no inverse of the pooled dihedral is needed.

Now let \(S\) have \(k\) directions anywhere at the vertex. Put
\(U=S\cap T\) in every occurrence. Then \(W(S)=\sum W_T(U)\)
bounds every partial replacement price in \(S\) by the union
of these trees. Its face has squared projection height
\(Z_F^2=m-E(S)\), where \(E(S)=\sum E_T(U)\). At fixed component
count and \(k\), record the sums of \(mW(S)\) and \(E(S)\).
The contribution from \(U\subseteq T\) has multiplicity
\(\binom{o}{k-|U|}\) for \(o=n-|T|\). The linear program
uses the exact price and bounds the energy from above and
below by enclosure of the matrix coefficients.

## Supplying the visible bonds

For the same subset \(U\), let \(t\) count its pairs whose path
has no other selected node. By the product test the sum of these
counts over the occurrences is \(N(p,S)\). Use
\[
  t\left[
   \binom{o}{k-|U|}\big(m-\underline E_T(U)\big)
    -\binom{o-1}{k-|U|-1}\sum_{D\ne T}e_D\right]
\]
as an upper bound on the contribution of \(t Z_F^2\), summed
over the extensions of \(U\). The final coefficient is zero
when there is no outside node. The [walk sum](compact_angular_walks.md)
proves this since a nonempty outside walk is lost as soon as
its first node is selected. The last term uses the original
ordered pairs of occurrences. The variable measuring this upper
bound has equality to the displayed sum, with no new estimate
on the remaining components.

Use the preceding bond supply in all three sums in the product
and last-edge tests. For each component count separately we
may take the positive part of the total demand. Indeed one
may omit all terms from any collection of these classes in
each lower bound. The available bond counts are unchanged.
In the last-edge tests the charge to a target vertex can only
decrease when sources are omitted, and all target charges are
nonnegative. The same argument covers a zero demand. The
linear program gives these positive parts nonnegative variables
with the indicated lower rows and their elementary upper bounds.

## A stronger payment on the last edge

In a minimal failure of size \(d\ge2\) the last vertex \(r_i\)
lies on an [omitted wall](compact_angular_omitted.md#a-shorter-proof-of-the-last-edge-inequalities).
Its projected slope has norm at most \(\sqrt B\), so this wall
alone gives \(\cosh^2 d(p,r_i)\ge B/(B-1)\), with \(B>1\).
The [other arriving walls](compact_angular_omitted.md#paying-for-the-other-walls-at-the-last-vertex)
raise that lower bound by at least \(1/4\) whenever one of them
has squared hyperbolic sine of distance from \(p\) at least \(1/4\).
By [uniqueness of a close wall](compact_angular_unique.md)
this holds for every \(i\) when \(d\ge3\), and at least one
of the two indices when \(d=2\).

Write \(s_i=\tanh^2 d(p,r_i)\) and \(x=1-1/B\).
The improvement gives \(s_i\ge1-x/(1+x/4)\ge1-x+x^2/5\).
Thus the average of the \(s_i\) is bounded below by
\[
       h(B)=1/B+\gamma(1-1/B)^2,\qquad
       \gamma=1/10
\]
in every dimension, and one can use \(1/5\) when the failure
is known to have size at least three. No estimate for a particular
incident diagram is needed.

Use the [height comparison](compact_angular_poles.md#a-linear-inequality-on-heights)
before substituting for \(s_i\), and average over the \(d\)
indices. The coefficient of this average on the demand side is
\(1/(u(1+u)^2)\). Since \(h\) is decreasing and convex, we can
insert its tangent at \(B_0=1/(1-u^2)\) and increase \(B\) to
the forest bound. This changes the two coefficients in (3) to
\[
 \alpha=\frac{1-u}{u}+\gamma\frac{u(3u^2-2)}{(1+u)^2},\qquad
 \beta=\frac{(1-u)^2}{u}(1-2\gamma u^2).
\]
All chosen parameters have \(\alpha,\beta>0\) and
\(\alpha-\beta\le1/(1+u)\). The same charge for product
corners and the same target multiplicities therefore apply.
Keep the original estimates as well. The special three-face
test uses \(1/5\) because it separately pays for triangles
and longer polygons and only charges triple failures.

## Measured assignment

For the compact example in dimension eight the component and
polygon measurements are obtained from the parent. The additional
triangle measurements use the actual other endpoints. For
a check in the quadratic field one may take the least value
of the pair saving allowed by the lower planes. This is no
larger than its actual integral. It only increases the left
side of the subspace comparisons and decreases demands. The
upper bound on savings remains valid. The sum of energy losses
is evaluated independently by direct projection onto each
actual face. Finally fill the positive parts at their least
allowed values. This is an assignment for the complete
measurement check, including every original equation and cone.
The rank-dependent row on deleting a heavy pair is used only
in the target dimensions, as in the parent. This regression
cannot establish geometric coverage or replace review.
