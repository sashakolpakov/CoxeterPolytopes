# Choosing the centre of a largest inscribed ball

For a compact hyperbolic Coxeter chamber \(P\) in dimension \(n\ge6\)
the inradius \(r_P\) satisfies
\[
                      \sinh^2 r_P\ge \rho,\qquad \rho=1/232.       \tag{1}
\]
We give a direct argument and its consequences for the ordinary
and height-weighted observations in dimensions nine and ten. The
same estimates apply in dimension eight. A separate argument gives
lower volume bounds for individual faces, without requiring the
faces to be Coxeter.

## The walls of contact

First work in the hyperboloid span of any compact nonobtuse
polytope of positive dimension \(d\) with outward unit normals
\(n_i\) of pairwise nonpositive products. These hypotheses hold
for the chamber and its faces. Indeed, projecting an additional
wall normal off a spherical retaining set adds a nonnegative
combination of the retaining normals before normalization.
The projected mixed products are still nonpositive by the
[Schur complement formula](compact_angular_ridges.md#linear-rows-on-the-ordinary-face-counts).

Choose a future unit point \(o\) maximizing
\(\min_i -\langle o,n_i\rangle\) on the polytope. Compactness
gives a maximizer and the maximum \(s\) is positive by existence
of an interior point. Each height is the hyperbolic sine of
the signed distance to the corresponding supporting hyperplane.
Thus the ball of radius \(\operatorname{arsinh}s\) about \(o\)
is inscribed. Call a wall active if its height equals \(s\).

The active height gradients positively span the tangent space.
Otherwise separation gives a unit tangent \(v\) with all active
directional derivatives nonnegative. Along
\(o\cosh t+v\sinh t\), each active height is then at least
\(s\cosh t>s\) for \(t>0\), and all other heights stay above \(s\)
for small \(t\). This contradicts maximality. Consequently there
are at least \(d+1\) active walls. Zero is interior to the convex
hull of the gradients, so there are strictly positive coefficients
\(\lambda_i\) on **all** of them, with sum one and zero weighted
gradient. Indeed one can first assign sufficiently small equal
positive weights and represent the required residual average
inside the same hull.

Write \(G\) for the Gram matrix on the active normals. Orthogonal
projection to the tangent space now gives
\[
         \sum_i\lambda_i n_i=s o,\qquad
         G\lambda=-s^2{\bf1}.
\]
Every connected block would have negative quadratic form on its
own coefficients, so there is only one block by Lorentz signature.
For any nonnegative weights \(t_i\) of sum one, decomposition along
\(o\) and its positive definite perpendicular space gives
\[
                         s^2\ge -t^\top Gt .                     \tag{2}
\]
The right side can use any subset of the active walls, with the
remaining weights zero. The same comparison applies to other
unit normals of heights between zero and \(s\) at \(o\).

## A connected set of seven walls

Return to \(P\) and write \(c_{ij}=-\langle n_i,n_j\rangle\) for
distinct walls. Positive contacts are at least \(1/2\), and disjoint
walls have contact at least one. Suppose some active contact is at
least \(\cos(\pi/5)>809/1000\). Start with its two ends and grow
a connected set of seven active nodes, adding one neighbor at a
time. Number the two ends so that the third node is adjacent to
the second. Assign weights proportional to
\[
                   (16,20,15,10,6,3,1).
\]
After the third step an earlier neighbor always has weight at
least that of the preceding node. The sum of the entries is 71
and the sum of their squares is 1027. Dropping all other
nonnegative contacts in (2) gives
\[
 s^2\ge
 \frac{2\cdot16\cdot20\cdot809/1000+20\cdot15+15\cdot10+
              10\cdot6+6\cdot3+3-1027}{71^2}
 =\frac{544}{25\cdot71^2}>\frac1{232}.
\]

Otherwise the active walls meet pairwise and their bonds have
labels three and four only. They have empty intersection because
their Gram has a negative direction. A minimal empty subset
is a connected minimally indefinite diagram of order three
through five by the [compact minimal intersection bound](compact_endpoint_reach.md).
Such a diagram must be a chordless cycle with at least one four.
Indeed any cycle is nonspherical by testing the all-ones vector,
and a chord gives a shorter cycle. A cycle of simple bonds alone
is affine.

For completeness, the tree alternative can be checked in these
orders as follows.

* A simple path is spherical. A tree with only simple bonds and
  a branch is \(D_4,D_5\) or the affine four-legged star.
* Two fours give a path with fours at both ends and only threes
  between them. Its Gram has a positive null vector with end
  entries one and interior entries \(\sqrt2\).
* For one four and a branch take the path from the four to the
  nearest branch and include two further leaves there. Give the
  path value two except for the outer end of the four, of value
  \(\sqrt2\). Give the leaves value one. This is a positive null
  vector.
* A path split by a four into simple paths of orders \(a,b\)
  is positive definite when \(2ab/((a+1)(b+1))<1\), by the two
  endpoint inverse diagonals. For \(a+b\le5\) the quotient is
  at most one, with equality giving a singular Gram.

These alternatives all contradict minimal indefiniteness or
compactness, as in the [tree test](compact_angular_omitted.md#two-elementary-diagram-facts).
On the cycle of order \(q\le5\), equal weights now give
\(s^2\ge(\sqrt2-1)/q^2>1/232\). This completes (1).

## Using one centre in the moment system

In the [all-vertex model](compact_angular_model.md#normalizing-the-observations)
choose \(z=\sqrt\delta\,o\) where \(o\) is an incenter of \(P\).
For unit wall normals, vertex heights and the common ordinary
factor use
\[
 f_i=-\langle z,n_i\rangle,\qquad H_p=-\langle z,p\rangle,\qquad
 M=\sum_p H_p^2,\qquad \gamma=\delta/M .
\]
An optional overall scaling multiplies all observations equally.
The original wall inequalities are strict and
\[
                         f_i f_j\ge\rho\delta                    \tag{3}
\]
for every pair of original walls, including \(i=j\). All the
angular, transport and volume measurements below use this same
interior point at every vertex, edge and face. Their earlier
inequalities require only an interior centre. Whenever a face
needs a centre, use the normalized projection of \(z\) as in the
[divergence argument](compact_angular_divergence.md). Projection
preserves the other strict wall inequalities by inverse positivity.
The choice here does not assume that \(M\) is minimized, that a
specified vertex is farthest, or that the incenter of a face is
the projected point. A comparison requiring a different special
centre needs separate measurements. In particular, tests of the
old rows at conveniently chosen interior points do not verify
incenter-specific rows at those points.

For an occurrence of type \(T\) at a vertex let
\(C_T\) be its inverse unit Gram, \(e_T=f_T^\top C_T f_T\)
and choose \(h_T\le{\bf1}^\top C_T{\bf1}\). Take the sum of
entrywise lower enclosures for finite types. For the entire
dihedral pool of labels \(m\ge5\), use \(h_T=10\) since
\(2/(1-\cos(\pi/m))>10\). In all cases choose \(h_T\ge|T|\).
Then \(e_T\ge\rho\delta h_T\), by (3) and inverse positivity.

With the [ordinary transport matrices](compact_angular_transport_moments.md)
and [marked energies](compact_angular_transport_pairs.md), sums
below run over occurrences and count repeated types separately.
Put \(m_T=\gamma\sum1\) and \(u_p=\delta/H_p^2\). The resulting
linear inequalities are
\[
 \begin{aligned}
 Q_{T,ij}=\gamma\sum f_i f_j/H_p^2
       &\ge \rho\,\theta_T, &\theta_T&=\gamma\sum u_p,\\
 E_T=\gamma\sum e_T/H_p^2
       &\ge \rho h_T\,\theta_T,\\
 \sum_D R_{DT}
       &\ge \rho(n-|T|)\theta_T,\\
 \big[1+\rho(h_T+n-|T|)\big]\theta_T
       &\le m_T .
 \end{aligned}                                                   \tag{4}
\]
Use the first row only where a matrix is measured. The second
also applies to the pool. The third counts all other component
occurrences, of total rank \(n-|T|\). The last follows from
\(m_T=E_T+\theta_T+\sum_D R_{DT}\). In the column names of the
transport extension these are the wall, active, empty and ordered
pair columns, with the pooled energy stored as the dihedral scalar.
At a vertex \(H_p^2=\delta+\sum_T e_T\), so also
\[
             (1+n\rho)\theta\le\sigma,\qquad
             (1+n\rho)\sigma\le\mathrm{total},
\]
where \(\theta=\gamma\sum_p u_p\), \(\sigma=\gamma\#\operatorname{Vert}P\)
and \(\mathrm{total}=\sum_p H_p^2/M\) before optional scaling.

The earlier height-weighted observations have a different divisor.
For example let \(m_{c,T}\) and \(P_{c,T,D}\) be the
[ordinary census](compact_angular_census.md) of occurrences and
ordered distinct pairs at component count \(c\), including \(\gamma\).
At that count, (3) gives
\[
 \frac1M\sum f_i f_j\ge\rho m_{c,T},\qquad
 \frac1M\sum e_T\ge\rho h_T m_{c,T},\qquad
 \frac1M\sum_{T,D\ {\rm distinct}} e_T\ge\rho h_T P_{c,T,D}.
\]
The sums on the left use the original wall product, energy and
first-mark energy columns. The last sum is over distinct occurrences
of the indicated types, which may agree. The first row again
requires a measured wall product. For the
[higher powers](compact_angular_flag_volume.md#rational-implementation)
\(F_a=\gamma\sum (f_i f_j/H_p^2)^a\), \(a\ge2\), convexity gives
the additional LP comparisons
\[
     F_a\ge\rho^a\big[a t^{a-1}\theta_T-(a-1)t^a m_T\big]
                   \qquad(t\ge0)
\]
by first using \(f_i f_j/H_p^2\ge\rho u_p\).

## Positive volume and energy along nearest facets

The same point gives absolute lower bounds in units of the
ordinary chamber count \(S_0=\gamma\). In a face with its projected
unit centre and least unit wall height \(s\), take a nearest
facet with outward unit normal \(\nu\). The next unit centre is
\((o+s\nu)/\sqrt{1+s^2}\). All other wall heights in the parent
are at least \(s\) before projection, and products with \(\nu\)
are nonpositive. Hence after projection the next minimum is at
least \(s/\sqrt{1+s^2}\). Normalizing wall normals in that facet
can only increase these heights. Nested projections compose up
to positive scaling.

Start once at each active facet of \(P\), proceeding down by
nearest facets. In dimension \(m<n\) at least
\[
                 L_m=\left\lceil\frac{n+1}{n-m}\right\rceil
\]
distinct faces occur since an \(m\)-face lies in exactly \(n-m\)
facets of the simple chamber. Use \(L_n=1\). Put \(w=232+n-m\).
Each selected \(m\)-face contains a ball about its projected point
with hyperbolic sine of radius \(1/\sqrt w\). For even \(m\ge2\)
define
\[
    b_m(w)=\frac{\binom{m}{m/2}}{2^m}
                   \frac{w}{w+1}\,w^{-m/2}.
\]
This bounds the ball volume from below in the units \(2/\omega_m\).
Indeed substitute \(t=\sinh r\) in the radial integral and use
\((1+t^2)^{-1/2}\ge w/(w+1)\) throughout the ball, together with
\(2\omega_{m-1}/\omega_m=m\binom{m}{m/2}/2^m\).
The energy integrand \(\eta_F\) is the squared hyperbolic secant
of distance to the projected point and is at least \(w/(w+1)\)
on the ball. Thus the [volume and energy columns](compact_angular_divergence.md)
satisfy
\[
   \sum_U V_m(U)\ge L_m b_m(w)S_0,\qquad
   \sum_U E_m(U)\ge L_m\frac{w}{w+1} b_m(w)S_0.                 \tag{5}
\]
These sums run over all retaining types. The tag weights sum to
one on each actual face.

## A separate volume floor for every face

The intrinsic incenter of an arbitrary \(m\)-face \(F\), \(m\ge2\),
can be used to bound its volume. This step concerns volume alone.
Keep the original projected centre for its energy. Let \(r=n-m\)
and let \(s_F\) be the minimum intrinsic wall height at the
intrinsic incenter. Consider its connected active graph.

If two active facets are disjoint, choose the two and an active
neighbor of at least one of them. Any positive contact in this
graph is at least \(a=1/(r+2)\). Indeed disjoint hyperplanes
give at least one, and for meeting facets the cosine is the
unit dual entry between the two added walls in a spherical
diagram on \(r+2\) nodes. A path of length \(\ell\) gives
at least \(1/(\ell+1)\) by the
[path bound](compact_angular_areas.md#a-uniform-area-estimate).
For clarity, a projected pair of contact less than one has
positive definite two-wall Gram. Projection off both normals
adds a nonnegative combination of them, proving intersection
inside \(F\). Thus a disjoint pair does have contact at least one.
The weights \((1,1,a)/(2+a)\) in (2) give
\(s_F^2\ge 1/(2r+5)^2\).

Otherwise all active facets meet pairwise. Take their additional
ambient walls together with the retaining set of \(F\). This
collection has empty intersection by the negative direction of
the projected Gram, and all pairs meet. Choose a minimal empty
subset of order at most five. Each original wall in it has
height at most \(s_F\) at the intrinsic incenter, since a
retaining wall has height zero and the projection of any active
wall has length at most one before normalization. Apply (2) to
these **ambient** unit normals.

Here the Gram gives \(s_F^2\ge1/400\). For a cycle the previous
equal weights suffice. For a tree of order five a bond of label
at least five is necessary by the tree test. Use the connected
ordering above with weights \((16,20,15,10,5)/66\). The numerator
after multiplying by \(66^2\) is at least \(294/25\).
For the remaining trees the following list uses integer weights
divided by their sum. The final column bounds \(-t^\top Gt\)
times the squared sum of the integer weights from below.

| Tree | Weights | Lower numerator |
|---|---|---:|
| Three nodes, larger label at least seven | \(9,10,5\) in path order from the larger label | \(6\) |
| Three nodes, larger label at most six | \(8,10,7\) in path order from the larger label | \(13\) |
| Four nodes, star | centre \(10\), leaves \(8,5,5\), largest label first | \(14\) |
| Four nodes, path with interior label at least five | \(1,2,2,1\) in path order | \(2/5\) |
| Four nodes, path with terminal label at least five | \(8,10,9,6\) in path order from that end | \(63/5\) |

For the second row the smaller label must be at least four,
since \(3,6\) gives an affine path. In a four-node path a label
at least six is impossible by sphericality of adjacent triples.
A terminal five must be followed by a three and then a label
at least four, since \(5,3,3\) is spherical. The other rows
follow from the tree test and the lower contact bounds \(1/2\),
\(7/10\), \(4/5\), \(9/10\) at labels \(3,4,5,7\), respectively.
For the last bound use \(\pi/7<9/20\) and
\(\cos t\ge1-t^2/2+t^4/24-t^6/720\) at \(t=9/20\).

Writing \(N_m(U)\) for the ordinary face counts, the resulting
linear inequalities are
\[
       V_m(U)\ \ge\ b_m\!\left(\max\{400,(2r+5)^2\}\right)N_m(U)
                  \qquad(2\le m\le n,\ m\text{ even}).           \tag{6}
\]
For \(m=n\) the earlier incenter bound is stronger. The argument
for (6) holds on each real face before tag averaging. Neither
(5) nor (6) gives a chamber-independent lower bound on
\(\sigma=S_0\#\operatorname{Vert}P\) under the height normalization.
These are proposed inequalities, pending review and verification.

## A common moment matrix for two marked components

The [linear extension](compact_angular_inradius.py) adds just one
number for each unordered pair of types that fits the rank. It counts
**ordered distinct occurrences** of these types, as in the transport
equations. Reversing the two types preserves the count. For a given
pair, let
\[
  (p,P,Z)=\frac1M\sum H_p^2(1,u_p,u_p^2),\qquad u_p=\delta/H_p^2.
\]
Here the subscript on \(H_p\) refers to the vertex. The two old
coordinates are the height and ordinary counts, respectively, summed
over component counts. Only \(Z=Z_{TD}\) is new. The same convention
for a single occurrence gives the old \(\theta_T\) as third coordinate.
Thus
\[
 \sum_D |D|Z_{TD}=(n-|T|)\theta_T,\qquad
 \begin{pmatrix}p&P\\P&Z\end{pmatrix}\succeq0.
\]
The implementation keeps the linear tests
\(Z-2tP+t^2p\ge0\) on the same grid of rational numbers as the
ordinary transport model. They follow by summing
\(H_p^2(u_p-t)^2\). This is a relaxation of the matrix inequality.

Write \(A_T=\sum e_T/M\) and \(R_T=\sum u_p e_T/M\) over the
marked pairs. These are the old charge and transport pair entries.
The unused rank is \(l=n-|T|-|D|\). From (3) and orthogonality,
\[
  0\le R_T-\rho h_T Z
   \le \frac{A_T-\rho h_T P}{1+\rho(h_T+h_D+l)},\qquad
  R_T+R_D+(1+\rho l)Z\le P.
\]
Indeed the first difference sums the nonnegative quantity
\(e_T-\rho h_T\delta\) multiplied by \(u_p/M\), and
\(H_p^2\ge(1+\rho(h_T+h_D+l))\delta\). The second inequality
subtracts the two marked energies and uses the other \(l\)
directions. Apply the same comparison to one marked occurrence,
with \(l=n-|T|\), dropping \(h_D\). For its wall products use
\(f_if_j\) in place of \(e_T\) and one in place of \(h_T\) in the
subtracted terms only.

At component count \(c\) one may strengthen the estimate for
the remaining ranks. Each component of rank \(r\) has
\({\bf1}^{\top}G_T{\bf1}\le1\), since the connected diagram
contains at least \(r-1\) bonds of weight at least one half.
Cauchy gives \({\bf1}^{\top} C_T{\bf1}\ge r^2\).
The minimum sum of squares of \(c\) positive ranks with sum
\(n\) occurs when they differ by at most one. Apply this floor
to the unmarked components of every occurrence and pair at
fixed \(c\). At a vertex the same argument bounds the whole
height by summing over all components. This construction uses
the full component schema, including the dihedral pool.

The control for the stored eight-dimensional chamber solves
the active wall equations exactly in the root field. The active
normals span the ambient space by the tangent spanning argument
and the positive combination giving the centre. Hence some nine
form a basis. Normalize the least root height to one and
minimize \(-z^2\) over the feasible solutions from the 55 bases
or candidate bases, checking all eleven walls each time.
The roots have squared norm two. The squared hyperbolic sine of
the resulting radius is \(1/(2\delta)\). Volume rows use the
ordinary angle sums at each retaining type. For the energy test
in (5) the control uses the same auxiliary upper assignment as
the divergence control. It does not evaluate the energy integrals.
The parent model is kept in full, at the same scale, and the new
coordinates are measured at the same incenter. The objective,
normalization and 26 free feature prices are unchanged.
