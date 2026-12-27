# Testing all wall inequalities on one finite sphere

Let \(P\subset\mathbb H^n\) be a full-dimensional chamber with finitely many Coxeter walls, outward unit normals \(n_i\), and \(o\in P\). A compact chamber of diameter \(\Delta>0\) lies in the closed radius-\(\Delta\) ball about every such \(o\). If \(o\) is the midpoint of a diameter \(pq\), it lies strictly inside that ball. Indeed for every \(x\in P\),
\[
-o\cdot x=\frac{-p\cdot x-q\cdot x}{\sqrt{2(1+\cosh\Delta)}}
\le\frac{2\cosh\Delta}{\sqrt{2(1+\cosh\Delta)}}<\cosh\Delta .
\]
In general take \(R>\Delta\) for strict enclosure, or \(R=\Delta\) for the measure inequalities below. The same point \(o\), radius \(R\), and set of actual wall normals occur in all comparisons.

## An angular measure inequality with bounded intersection order

Set \(\rho=\tanh R,\ a_i=-o\cdot n_i\ge0\), and write \(n_i=a_i o+\sqrt{1+a_i^2}\,\xi_i\), with \(\xi_i\) a unit tangent at \(o\). A point \(o\cosh R+\omega\sinh R\), \(\omega\in S^{n-1}\), violates wall \(i\) precisely on the open cap
\[
C_i=\left\{\omega:\xi_i\cdot\omega>t_i\right\},\qquad
t_i=\frac{a_i}{\rho\sqrt{1+a_i^2}} .
\]
This formula includes walls containing \(o\) and empty caps. Strict enclosure requires the caps to cover the sphere. Closed enclosure requires coverage almost everywhere: intersections of a wall with the sphere have spherical measure zero, and any sphere point strictly inside all walls has a neighborhood extending beyond the radius. Conversely, if a full-dimensional convex chamber extends past the radius, a strict interior point past the radius and a neighborhood of it give an open patch of unviolated directions. This remains true if \(o\) is on a wall.

For normalized sphere measure \(\sigma\) and any polynomial \(f\), compactness therefore implies
\[
\sum_i\int_{C_i} f(\omega)^2\,d\sigma\ \ge\ \int f(\omega)^2\,d\sigma.
\]
For a fixed degree this is a positive semidefinite condition on the difference of the cap and sphere moment matrices. For \(n=9,\ f=1,\ 0\le t<1\), a single cap contributes
\[
C(t)=\frac{35}{32}\int_t^1(1-z^2)^3\,dz
=\frac{(1-t)^4(16+29t+20t^2+5t^3)}{32}.
\]
For \(t\ge1\) its contribution is zero. A fixed wall system with an open escape patch violates a polynomial inequality of finite degree, by approximation of a continuous function supported in the patch. There is also an exact alternative using intersections of order at most \(n\).

At a direction violating several walls, their Gram matrix \(G_S\) is positive definite. Otherwise, a nonnegative eigenvector for its least eigenvalue exists because all its off-diagonals are nonpositive. The corresponding nonnegative combination \(w\) of wall normals is nonzero and future causal: \(w^2\le0\), and \(w\) pairs negatively with a strict interior point of the chamber. A timelike sphere point cannot pair positively with \(w\). This contradicts violation of every wall in \(S\). In particular their number is at most \(n\), the dimension of a positive definite Lorentz subspace.

Consequently the following inclusion–exclusion identity holds in every compact chamber at the chosen radius:
\[
\int f^2\,d\sigma
=\sum_{\substack{S\ne\varnothing,\ G_S\succ0\\ |S|\le n}}
(-1)^{|S|-1}\int_{\cap_{i\in S}C_i} f^2\,d\sigma.
\]
For \(f=1\) the integrals depend just on the common radius, \(a_S\), and \(G_S\). The Euclidean Gram matrix of the directions has entries
\((g_{ij}+a_i a_j)/\sqrt{(1+a_i^2)(1+a_j^2)}\).
For a specified chamber the scalar identity already decides closed enclosure. Over all unknown chambers it requires joint data of the actual spherical face families and the common centre.

## An exact finite test using the same Gram blocks

For \(G_S\succ0\) the open cap intersection is nonempty exactly when
\[
                        a_S^\top G_S^{-1}a_S<\sinh^2 R.
\]
The closest point \(z\) of the common mirror flat to \(o\) has \(\cosh^2 d(o,z)=1+a_S^\top G_S^{-1}a_S\), by Lorentz projection. The inverse Gram is entrywise nonnegative: write \(G_S=bI-B\) with \(B\ge0\) and spectral radius \(<b\) and expand the inverse. For any future unit \(X\) with wall evaluations \(h_i=X\cdot n_i>0\), decompose \(X,o\) along the span of the walls and its Lorentz orthogonal complement. The reverse Cauchy inequality on the latter gives
\[
-o\cdot X\ \ge\
\sqrt{(1+a_S^\top G_S^{-1}a_S)(1+h^\top G_S^{-1}h)}
+a_S^\top G_S^{-1}h
>\cosh d(o,z).
\]
Conversely a geodesic from \(z\) in the direction of the positive-span vector with coefficient vector \(G_S^{-1}\mathbf 1\) has all evaluations positive at positive times and reaches every radius greater than \(d(o,z)\).

The nonempty intersections are open geodesically convex subsets of the unit sphere and hence contractible. Form the simplicial complex with one simplex for each such \(S\). By the nerve theorem it has the homology of the union of the caps. In particular its top homology \(H_{n-1}(-;\mathbb F_2)\) has dimension one for a cover and zero whenever the caps miss a direction. A proper open subset of the sphere has zero top homology, since each of its components is a noncompact manifold. The test is the nullity of the mod-two boundary on the order-\(n\) subsets; there are no higher simplices. This supplies a radius-sensitive version of the previously used closed vertex-incidence test. At exact tangency the open-cover test and the almost-everywhere measure test can differ; taking a radius strictly beyond a known enclosure removes that ambiguity.

## Results on fixed wall systems

| Chamber | Sum of normalized cap areas | Exact additional check |
|---|---:|---|
| Bugaenko's compact \(\mathbb H^8\) chamber, 11 walls | \(3.86226795\ldots\) | The 41 top simplices have boundary rank 40; they give one top cycle. |
| The two 324-wall \(\mathbb H^9\) chambers with closed transverse vertex neighborhoods | \(<1.134\times10^{-12}\) each | Constant weight already rejects both at the finite-vertex diameter midpoint. |
| One-cusped Conway \(A_{14}+A_2\) nine-face, 12 walls | \(4.30788031\ldots\) | Its 24 top simplices have boundary rank 24. The caps leave an open gap. |

For the Conway control the true maximum pair distance on the **24 finite vertices** has \(\cosh\Delta_{\rm fin}=5\). Use \(R=\Delta_{\rm fin}\) and take \(o\) to be the normalized sum of all 25 stored primitive rays. It is strictly interior. The scale tests the proposed enclosure by the finite vertices. Finite hull data and an ideal direction come from the independently stored Coxeter Gram and ray census. The Conway and Bugaenko top ranks use exact arithmetic. The area enclosures use 256-bit ball arithmetic. The Bugaenko reference is the midpoint of vertices 32 and 33. [Control calculations](../../results/compact_diameter_sphere_cover_20261226.json) · [Gram intersections and ranks](../../results/compact_radius_wall_intersections_20261226.json)

There is also a single explicit polynomial witness for the Conway chamber. Let \(u\) point to its cusp, \(k=2^{30}\), and \(f=((1+u\cdot\omega)/2)^k\). The least squared chord distance from \(u\) to the closed nonempty caps exceeds \(1.1495\times10^{-7}\). Under the probability density proportional to \(f^2\), the expected squared chord distance to \(u\) is \(8/(k+4)\), by the beta integral for a coordinate on \(S^8\). Markov's inequality applied to each of the twelve caps bounds the normalized sum by \(0.777783\), below the required one. This witness is an analytic evaluation of one test polynomial, with no moment matrix of that degree assembled. [Angular checker](../../scripts/check_compact_diameter_sphere_cover.py) · [Bounded run](../../results/compact_diameter_sphere_cover_run_20261226.json) · [Nerve checker](../../scripts/check_compact_radius_wall_intersections.py) · [Bounded run](../../results/compact_radius_wall_intersections_run_20261226.json)

## A restriction on mirrors that could complete either 324-wall chamber

Suppose a compact completion retains the eighteen marked sites \(\pm r_j e_j\) in the midpoint Klein chart, where all \(r_j>99/100\). Every additional wall then has ideal cap threshold \(t=a/\sqrt{1+a^2}\ge \max_j r_j|\xi\cdot e_j|>33/100\): at least one coordinate of its unit direction \(\xi\) has magnitude at least \(1/3\). Compactness requires the ideal caps of the original and additional walls to cover the entire ideal sphere.

Every spherical patch of Euclidean chord radius \(1/20\) has normalized area \(C(799/800)\), strictly larger than the total area bound \(567/(5\cdot10^{14})\) for all original caps. Indeed the factor \(16+29t+20t^2+5t^3\) in \(C(t)\) exceeds 32 at \(t=799/800\), and \(800^{-4}>567/(5\cdot10^{14})\). Therefore for each unit \(\omega\) there is a direction \(\omega'\) in that patch covered by an additional wall. Its unit direction satisfies \(\xi\cdot\omega>\tfrac{33}{100}-\tfrac1{20}=\tfrac7{25}\).

Thus the convex hull of the **additional** unit wall directions must contain the ball of radius \(7/25\) about zero in nine-dimensional tangent space. At most nine directions cannot even contain zero in their interior. Ten would have to form a simplex. In its barycentric representation of zero the least coefficient \(\lambda_j\) is at most \(1/10\). The opposite facet contains the point \(-\lambda_j\xi_j/(1-\lambda_j)\), whose norm is at most \(1/9\). This contradicts the ball of radius \(7/25\). **At least eleven additional mirrors are required** in each construction if the eighteen marked sites are kept. The argument constrains their directions even when arbitrarily many mirrors are allowed.

For the Conway control there is a direct directional requirement. Write \(k\) for its future cusp ray and \(u=k/(-o\cdot k)-o\). If a completion containing \(o\) has diameter \(\Delta'\), it must cut that ray at or before \(\Delta'\). Some additional wall \(n\), of height \(a=-o\cdot n\), must satisfy \(k\cdot n/(-o\cdot k)\ge a(\coth\Delta'-1)\). This follows by evaluating its wall inequality on \(o\cosh\Delta'+u\sinh\Delta'\). If an added wall contains \(o\), use the first radius strictly beyond \(\Delta'\) to select a wall actually violated there and take the limit, or directly select an added wall with positive slope on the ray. The value \(\cosh\Delta_{\rm fin}=5\) is the diameter scale of the old finite vertices; a completion can change it.

Applying these inequalities to the dimension-nine existence problem requires controlling every permitted collection of walls or deriving a contradiction for all allowed joint face data. The calculations above concern specified chambers and their proposed completions.
