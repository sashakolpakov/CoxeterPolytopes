# Pricing all the polar angles at a vertex

This is the common lift for four proposed extensions of the
[previous incidence LP](compact_angular_disjoint_child.md). They
use its measure, variables, centre and all 26 free feature potentials.
The [sign moments](compact_angular_higher_signs.md) compare random
orientations in every face. Here we use the whole cone of maximizing
directions in that comparison. The [opposite side](compact_angular_opposites.md)
and [heavy bond](compact_angular_descent.md) inequalities use the same
edge lengths and wall heights. The four sets of rows can therefore
be appended simultaneously. The scope is every compact hyperbolic
Coxeter chamber in dimensions nine and ten, with arbitrary labels,
and a control in dimension eight as specified in each construction.
No exclusion follows from the lift alone.

## One vertex, one face

Suppress the common normalization. At a vertex \(p\) release \(q\ge2\)
of the \(n\) edges, indexed by \(L\), to specify a face \(Q\).
Write \(H=-z\cdot p\) for the height at a unit vertex and \(W_Q\) for
the squared projection height of the centre \(z\) in the Lorentz span
of the face. In the tangent plane of \(Q\) let \(C\) be the directions
in which all incident edges point downhill. Put
\[
  b=(q-1)/2,\qquad x=W_Q/H^2,\qquad
  P=\Pr_{\rm uniform}(C).
\]
Here \(0<x\le1\). We first find a product lower bound \(2^qP\ge\eta\)
and then use it to estimate the probability of the same event under
a random linear orientation of the Klein chart. Each \(Q\) has
exactly one maximum almost surely in this orientation.

### A factor for each spherical component

For an occurrence \(D\) of a vertex component let \(A=L\cap D\).
The Gaussian edge derivatives of a uniform tangent orientation
have correlation matrix given by restricting the normalized inverse
wall Gram to \(L\). Thus the probability factors over the \(D\)'s.
We may lower bound the factor on \(A\) using just the diagram
induced by \(A\). Indeed eliminate all nodes except a fixed pair
by Schur complements, eliminating the other nodes in \(A\) first.
Each step decreases the two diagonal entries and makes the
off-diagonal entry weakly more negative. The inverse correlation
on this pair is minus the resulting off-diagonal entry divided by
the geometric mean of the two diagonal entries. Hence adding the
remaining nodes of \(D\) can only increase each correlation.

An orthant probability increases with these correlations. Along a
linear interpolation of the two positive definite correlation
matrices, the derivative of the Gaussian density with respect to
a symmetric off-diagonal parameter \(i,j\) is its mixed derivative
in coordinates \(i,j\), as follows by differentiating the density.
Integration over the orthant gives the integral of the density on
the boundary \(y_i=y_j=0\), with the other signs fixed. This is
nonnegative. Differentiation under the integral is valid since the
covariances on the interpolation have a common positive lower and
finite upper eigenvalue bound.

In the induced system the cone of maximizing directions is the
positive span of the simple normals, by duality to the inward rays.
For an irreducible factor \(B\) its fraction of the sphere is
\(\nu(B)=\prod_{d}(d-1)/d\) by
[Denham, Theorem 1+](https://arxiv.org/pdf/0705.2263#page=2).
We use the degrees with multiplicity from
[Armstrong, Figure 2.7](https://arxiv.org/pdf/math/0611106#page=46).
For a pooled dihedral label \(m\ge5\), \((m-1)/(2m)\) increases
with \(m\), so label five suffices.

A second bound uses the original edge correlations. Expand
\(\prod_{i\in A}(1-s_i)\) in signs of the derivatives. Odd moments
vanish and every even moment dominates the product of pair moments
for any pairing, by repeated application of the
[two-copy sign inequality](compact_angular_higher_signs.md#lower-bounds-for-the-uniform-sphere).
Use the largest such product with the rational pair bounds there.
Include the empty moment one. Take \(\eta_D(A)\) to be the larger
of this sum and \(2^{|A|}\prod_{B\subset D[A]}\nu(B)\), where the
product is over component occurrences. The empty factor is one.
This gives
\[
      1\le\eta=\prod_D\eta_D(A)\le 2^qP\le2^{q-1},
      \qquad 1/4\le\tau=\eta^{-1/b}\le1 .
\]

## A direction estimate independent of the centre

Write \(U=\sin^2\theta\) with \(\theta\) measured from the projected
centre direction, choosing any axis if \(x=1\). By the
[chart density formula](compact_angular_higher_signs.md#how-the-orientation-changes),
valid also at \(q=2\), the density ratio is
\(x^b(1-(1-x)U)^{-q/2}\), increasing in \(U\). The set
\(C\cup(-C)\) has uniform measure \(2P\) since the two cones
are disjoint up to null sets. Among all sets with that measure
the two caps \(U\le1/(1+r)\) have the least chart measure, by
taking the smallest values of the density. Here \(r\ge0\) is chosen
so that the uniform measure \(F(r)\) of the caps equals \(2P\).
In the chart law the Gaussian coordinate on the axis shrinks by
\(\sqrt x\), with the perpendicular coordinates unchanged. Since
the cap test is axial square at least \(r\) times perpendicular
squared length, the chart measure of the caps is \(F(r/x)\).

We claim that \(f(r)=F(r)^{-1/b}\) is concave. Under uniform
measure \(U\) has beta density proportional to
\(u^{b-1}(1-u)^{-1/2}\) by the independent Gaussian coordinates.
Substituting \(u=v/(1+r)\) gives
\[
 F(r)=\int_0^1
 \big[(1+r)^{1-1/(2b)}(1+r-v)^{1/(2b)}\big]^{-b}
 \frac{v^{b-1}\,dv}{\operatorname{B}(b,1/2)} .
\]
The bracket is concave in \(r\), being a weighted geometric mean
with \(b\ge1/2\). The functional \(M(g)=(\int g^{-b})^{-1/b}\)
for the displayed measure is increasing and concave on positive
functions with finite integral of \(g^{-b}\). Indeed normalize
two functions by their respective \(M\)'s. Every convex combination
of the normalized functions has \(M\ge1\) by convexity of the
negative power. Taking the weights proportional to their original
\(M\)'s gives superadditivity, hence concavity by homogeneity.
This proves the claim, including \(r=0\) by continuity.

Now \(f(0)=1\) and \(f(r)=(2P)^{-1/b}\le4\tau\). Concavity at
\(r=x(r/x)+(1-x)0\) gives
\(f(r/x)\le(4\tau-1+x)/x\). Since the chart measure of \(C\)
is at least \(F(r/x)/2\), with \(a=1/4\) we obtain
\[
       2^q x\Pr_{\rm chart}(C)
          \ \ge\ \frac{x^{b+1}}{(\tau-a+ax)^b}.                 \tag{1}
\]
This step uses no assumption that \(Q\) is itself Coxeter.

## Linear inequalities from one- and two-component counts

We may replace the multiplier \(W_Q\) by its ordinary part
\(-z^2\) or use the full height. Write the chosen weight as
\(W'_Q\). Formula (1) holds with \(x'=W'_Q/H^2\) in place of
\(x\) on both sides, since \(x/(\tau-a+ax)\) is nondecreasing.
At a rational \(t>0\), the tangent of \(y^{b+1}\) at \(t^2\)
has slope \((b+1)t^{q-1}\) and intercept \(-d=-bt^{q+1}\).
Apply it at \(y=x'/(\tau-a+ax')\), multiply by the positive
denominator and sum after multiplying by \(H^2\). This gives
\[
 2^q\sum_Q W'_Q\ \ge\
 \big((b+1)t^{q-1}-ad\big)\sum_Q W'_Q f_0(Q)
       -d\sum_p H_p^2\sum_{|L|=q}(\tau-a).                       \tag{2}
\]
The first two sums before their scalar factors are respectively
\(\sum_m S_{m,q}\) and \(\sum_m\binom mq V_m\) in the
[weighted incidence notation](compact_angular_weighted.md),
over \(q\le m\le n\) or just \(m=n\).

Round each \(\eta_D(A)^{-1/b}\) **up** to a multiple of \(10^{-5}\)
by comparing integer powers. Write the result as \(1-h_D(A)\).
Then
\[
 \tau\le\prod_D(1-h_D)
       \le 1-\sum_D h_D+\sum_{D<E} h_Dh_E .
\]
The second inequality is the two-term inclusion-exclusion bound
for independent events of probabilities \(h_D\). Summing over
\(L\) gives a constant \(\binom nq\). Each component subtracts
\(\sum_i \binom{n-|D|}{q-i} M_D(i)\), where \(M_D(i)\) sums
\(h_D(A)\) over all \(i\)-subsets of \(D\). Each unordered pair adds
\(\sum_{i,j}\binom{n-|D|-|E|}{q-i-j}M_D(i)M_E(j)\).
These are exactly the total, copy and pair columns weighted by
\(H^2\), halving the pair coefficient for equal types since those
pairs are ordered. Unavailable binomial choices count as zero.
The negative sign in (2) makes this upper estimate safe.

The [implementation](compact_angular_polar_cost.py) computes these
numbers on single spherical types. The control counts subsets
directly at each vertex of the stored chamber and compares the
two-term sum with the LP columns. It also recovers the weights
by inversion of the actual projection heights and tests every row
at each supplied centre. These are local checks only.
