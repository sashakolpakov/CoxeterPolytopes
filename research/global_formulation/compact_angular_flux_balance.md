# One projection on all even faces

The [row generator](compact_angular_flux_balance.py) adds comparisons
on the existing angular measurements for every compact hyperbolic
Coxeter chamber in dimensions nine and ten. The same formulas apply
to the dimension-eight control. These are proposed constraints, still
subject to independent geometric review. No arithmetic hypothesis or
upper bound on an edge length or dihedral label is imposed.

## What one chamber supplies

Take the existing incenter vector \(z\), set \(\delta=-z^2\), and put
\(H(x)=-z\cdot x\) on the unit hyperboloid. For each nonempty face \(F\)
project \(z\) to its Lorentz span, with squared height \(W_F=-z_F^2\).
On \(F\), let \(\eta_F=W_F/H^2\). Use the same original wall normals,
one labeling of each incidence, the full retaining diagram, and the same
turns in each computation. The [ordinary series](compact_angular_face_series.md)
assigns its auxiliary dihedral tags consistently across faces. When a
formula pools them the quantities have the same interpretation on every
tag. The metric and the projections always use the actual label.

Write \(V_F,E_F,J_F\) for the integrals of \(1,\eta_F,\eta_F^2\)
on \(F\), multiplied by \(2/\omega_{\dim F}\) with \(\omega_d\) the
area of the unit \(d\)-sphere. The ordinary measures carry weight
\(\delta\). The angular measurements use the squared heights indicated
in the [parent lift](compact_angular_model.md). Divide all sums by the
same \(\sum_p H(p)^2\) over vertices. The constraints are homogeneous,
so the optional overall scaling includes zero. All parent inequalities,
equations and ranks, and all 26 free feature prices, are retained. Only
scalar inequalities are added. No new matrix realization is assumed.

## How the comparisons fit together

* The [polygon calculation](compact_angular_polygon_flux.md) bounds
  each corner's minimum contributions by deleting its two released
  directions. It also compares the flux on the sides with the radial
  integrals on the whole polygon.
* The [weighted four-face identity](compact_angular_weighted_four.md)
  equates a signed incidence sum to a volume and Gaussian sign moments.
  It uses a [lower pair estimate](compact_angular_pair_charge.md)
  and an [upper quartet estimate](compact_angular_quartet_charge.md).
  The [second radial calculation](compact_angular_radial_four.md)
  and [quadratic flux calculation](compact_angular_quadratic_flux.md)
  give additional upper estimates on the same volume.
* The [six-face identity](compact_angular_six_flux.md) is obtained by
  the same cancellation over intermediate faces. The
  [joint calculation](compact_angular_even_flux.md) combines the
  identities in dimensions four, six and eight before taking quadratic
  upper bounds. Every combination has a proof on each chamber. The
  finitely chosen coefficients affect the strength of the test alone.

Only the original chamber is required to be Coxeter. All sums are over
the entire simple face incidence structure at the stated dimension.
The angular formulas use actual projections at the marked faces. The
matrix comparisons use all irreducible spherical components and complete
rank partitions from the face series. A failure of any row on a
numerical proposal need not imply infeasibility of the full system.

## A direct control for the radial moments

The [control](compact_angular_flux_control.py) reconstructs the compact
example's incidence poset, vertex and face heights, wall products, walk
weights and ordinary incidence moments from its exact wall Gram. It
checks the walk counts by direct sums on all four-, six- and eight-faces.
The ordinary even-dimensional volumes by type are the independent
flat-angle sums of the face series. The [pair](compact_angular_pair_charge.md)
and [quartet](compact_angular_quartet_charge.md) checks use the actual
projected heights of the example. No Gaussian integral is numerically
sampled. Every row uses the adverse endpoint of the turn or width
interval when its sign requires it.

For the polygon moments one can integrate along each side exactly up to
one arctangent. On a polygon \(G\) put \(B=\log H\). Then
\[
 \Delta B=1+\eta_G,\qquad
 \operatorname{div}(\eta_G\nabla B)=3\eta_G^2-\eta_G .
\]
For a side \(T\), let \(A=W_G/W_T\) and \(k=\sqrt{1-A}\).
Along the side use arclength \(s\) from the perpendicular foot.
The formulas \(H=\sqrt{W_T}\cosh s\) and
\(\partial_\nu H=\sqrt{W_T-W_G}\) give
\[
 \partial_\nu B=k\,\operatorname{sech}s,\qquad
 \eta_G=A\,\operatorname{sech}^2s .
\]
At an endpoint \(p\) write \(x=W_T/H(p)^2\) and
\(\psi=\arctan\sqrt{1/x-1}\). On its half of the side the integrals of
\(\operatorname{sech}s\) and \(\operatorname{sech}^3s\) are
\(\psi\) and \((\psi+\sqrt{x(1-x)})/2\). This follows by putting
\(t=\arctan\sinh s\), for which \(dt=\operatorname{sech}s\,ds\).
The divergence theorem therefore gives
\[
  2\pi(V_G+E_G)=\sum_{T,p} k\psi,\qquad
  2\pi(3J_G-E_G)=\sum_{T,p}\frac{Ak}{2}
                         (\psi+\sqrt{x(1-x)}).
\]
Both sums include both endpoints of every side. The control encloses the
radicals by squaring in the quadratic field and uses outward rational
arctangent and \(\pi\) bounds. It checks that each pair of endpoints for
the unscaled aggregate \(E,J\) by retaining type differs by less than
\(10^{-8}\). Acceptance uses the full enclosures.

For the other even faces the control needs only a lower bound on
\(\eta_F\). The height is convex on every geodesic, so on a compact
polytope its maximum is attained at a vertex. Hence
\[
 \min_{p\in F}\frac{W_F}{H(p)^2}\le\eta_F\le1 .
\]
Take the smallest lower endpoint over faces of one retaining type.
For a price \(aE+bJ\), multiply the volume by the minimum of
\(at+bt^2\) on that interval. This checks every compatible radial
distribution in those dimensions. The control requires every row to
pass with the actual polygon integral bounds and this lower estimate.
It reports separately how many pass with only \(0\le\eta\le1\), how
many pass with the vertex bounds in all dimensions, and how many pass
with the earlier volume-matched auxiliary mixture. The mixture alone
cannot certify a row in this control.
