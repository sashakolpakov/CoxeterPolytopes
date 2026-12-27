# A hyperbolic chamber from two atoms of the diameter moment law

The finite height law at reciprocal endpoint separation \(r=10^{-4}\)
gives positive-weight rational vectors on \(f^\top C f=1-r^2\),
where \(A\) is the \(D_9\) unit-normal Gram and \(C=A^{-1}\). Select
two of these atoms \(f,g\). This step chooses one joint sample from
independent copies of the endpoint law. The complete law gives the
recorded SDP moments. The two selected atoms specify the local frames
of the following chamber. [Finite atoms and weights](../../results/compact_divisor_radial_supported_covariances_20261226.json) · [Full registered primal](../../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json)

Write \(E=1-r^2\), use row or column spatial coordinates with metric
\(\langle x,y\rangle_A=x^\top Ay\), and give space-time the form
\(-tt'+\langle x,y\rangle_A\). Put \(w=-Cf\), \(v=Cg\). Then
\(\|w\|_A^2=\|v\|_A^2=E\). The future unit endpoint vectors and the
nine outward normals through the first endpoint are
\[
 p=(1,0),\qquad q=(1/r,w/r),\qquad N_i=(0,e_i).
\]
Choose a rational spatial \(A\)-isometry \(O\) carrying \(v\) to \(w\).
For example reflection perpendicular to \(v-w\) does so when \(v\ne w\).
The right normals, with either common transverse sign
\(\sigma\in\{1,-1\}\), are
\[
 R_j=\left(\frac{g_j}{r},\
     \frac{g_jw}{rE}+\sigma O\left(e_j-\frac{g_j v}{E}\right)\right).
\]
The first spatial term is along \(w\) and the second is perpendicular
to it. Taking products gives
\(\langle R_i,R_j\rangle=A_{ij}\),
\(\langle q,R_j\rangle=0\), \(-r\langle p,R_j\rangle=g_j\), and
\(-r\langle q,N_i\rangle=f_i\).
All space-time coordinates and all Gram entries are rational.

When the 81 products \(\langle N_i,R_j\rangle\) are strictly below
\(-1\), the two sets of mirrors are pairwise ultraparallel across the
frames. Their selected halfspaces contain \(p+q\) strictly if all
heights are positive. The dihedral angles within either frame are
\(\pi/2\) and \(\pi/3\). Each facet is active at its own endpoint,
and any subset of one frame cuts out a face there because its nine
normals are independent. No face can use both frames. Consequently the
18-wall chamber has exactly two finite vertices and 18 edges, each with
one finite endpoint. Every subdiagram of one frame is elliptic and
every mixed subdiagram has an indefinite two-node principal submatrix.
There is no parabolic subdiagram or cusp.

For the left edge opposite \(N_i\) its future null end is
\[
 p-\frac{\sum_j C_{ij}N_j}{\sqrt{C_{ii}}}.
\]
The analogous formula uses \(q,R_j\) at the other end. The checker
tests each of the 18 rays against all 18 mirrors. It also verifies a
null ray strictly inside all halfspaces by perturbing an edge direction
toward the interior of the left cone. The strict inequalities give an
open patch of the ideal sphere. The cone over any smaller patch has
infinite hyperbolic volume. These two vertices have separation
\(\operatorname{arcosh}(10{,}000)\); the unbounded chamber itself has
infinite diameter. Further cuts are required for a compact completion.
[Exact frame, edge and ideal-boundary checker](../../scripts/build_compact_radial_pair_chamber.py)

## Number of new facets in a compact completion

Suppose additional Coxeter halfspaces give a compact nine-polytope,
preserving both \(D_9\) vertices and their original facets. Its dual
boundary is a simplicial 8-sphere because a compact Coxeter chamber
is simple. The subcomplex \(L\) induced by the 18 original labels is
the disjoint union of two 8-simplices. Each original frame still meets
at its vertex, and every mixed pair remains ultraparallel.

Let \(K\) be the subcomplex induced by the additional facet labels.
The complement of \(|K|\) in the dual sphere deformation-retracts
onto \(|L|\): in barycentric coordinates, discard the coordinates at
new labels and normalize the remaining ones to sum to one. They have
positive sum throughout this complement, and the straight homotopy
stays in each simplex. Alexander duality with coefficients in
\(\mathbb F_2\) now gives
\(\widetilde H^{7}(K;\mathbb F_2)\cong
\widetilde H_0(L;\mathbb F_2)\cong\mathbb F_2\).

On at most eight vertices there is no nonzero 7-cycle. On nine
vertices the only nonzero 7-cycle is the boundary of the 8-simplex:
if one 8-element subset occurs, cancellation on each of its 7-element
faces forces all the other 8-element subsets. For this cycle to yield
nonzero homology, the 9-element set itself must be absent. It would
then be a missing face of size nine in the full chamber, since \(K\)
is induced. A missing face of a compact hyperbolic Coxeter chamber
is Lannér and has at most five walls. Consequently any compact Coxeter
completion preserving these two vertices and all their facets needs
**at least ten additional facets**, hence at least 28 in total.
