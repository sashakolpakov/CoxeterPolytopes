# Divisor evaluations and the two diameter frames

For each observation, let the coordinates of \(s\) be nonnegative evaluations of nef classes on effective curves. The matrix \(M=\int ss^\top\) is completely positive for any finite observation measure. In particular, for every copositive matrix \(K\) of the same order, \(\operatorname{tr}(KM)\geq0\). One can apply the same argument directly to affine factors known to be nonnegative at every chamber observation.

## Five-cycle inequalities and a lifted semidefinite constraint

Choose five coordinates, apply any fixed positive rescalings, and put them in cyclic order. Write the resulting vector as \(u\). Then
\[
 \left(\sum_i u_i\right)^2-4\sum_i u_i u_{i+1}\geq0 .
\]
To prove this, normalize the sum to one. If two nonadjacent coordinates are positive, moving their combined mass to the one with the larger sum of neighbors cannot decrease the sum of edge products. After finitely many such moves the positive support is a clique. A clique of a five-cycle consists of a single vertex or a single edge. On the edge the product is at most \(1/4\). Integrating proves the desired linear moment inequality for each choice of cycle and rescaling. [Exact cycle checker](../../scripts/check_compact_divisor_horn_slacks.py)

For any finite positive decomposition \(M=\sum_a p_a s_a s_a^\top\) with nonzero \(s_a\geq0\), set
\[
 T_{ijk}=\sum_a p_a\frac{s_{a,i}s_{a,j}s_{a,k}}{\sum_l s_{a,l}}.
\]
This tensor is symmetric and entrywise nonnegative, each fixed-index slice is positive semidefinite, and \(\sum_k T_{ijk}=M_{ij}\). These impose linear equations and positive semidefinite cones after adjoining the tensor entries. The same identities hold for an observation measure by integration. The third tensor can incorporate identities of the original observations. For \(s=(1,r,f,g)\) and endpoint Gram inverses \(C,D\), the two sphere equations imply, separately for each \(k\),
\[
 T_{rrk}+\sum_{ij} C_{ij}T_{f_i f_j k}
 =T_{11k}
 =T_{rrk}+\sum_{ij}D_{ij}T_{g_i g_j k},
\]
where the index \(1\) denotes the constant coordinate. These extra equations require a separate check at a proposed moment assignment. [Unrestricted tensor witness checker](../../scripts/check_compact_divisor_positive_tensor.py)

## Recovering the sphere pointwise

Suppose an endpoint has mean \(h\), second moment \(H\) and fixed reciprocal diameter \(r\), with
\[
 E=1-r^2=\operatorname{tr}(CH),\qquad
 S=H-hh^\top,\qquad d=E-h^\top C h>0 .
\]
For any positive rank-one decomposition \(S=\sum_a w_a v_a v_a^\top\), consider the lines \(h+t v_a\). The two parameters on \(x^\top Cx=E\) have opposite signs and satisfy
\[
 t_++t_-=-\frac{2h^\top C v_a}{v_a^\top C v_a},\qquad
 t_+t_-=-\frac{d}{v_a^\top C v_a}.
\]
Assign conditional probabilities \(-t_-/(t_+-t_-)\) and \(t_+/(t_+-t_-)\). The two atoms have mean \(h\) and covariance \(d v_a v_a^\top/(v_a^\top C v_a)\). Assign this pair total mass \(w_a(v_a^\top C v_a)/d\). The masses sum to one because \(d=\operatorname{tr}(CS)\).

An affine evaluation with value \(m>0\) at the mean and increment \(t\ell(v_a)\) is nonnegative on both atoms precisely when
\[
 (v_a^\top C v_a)m^2-2m\ell(v_a)h^\top C v_a-d\ell(v_a)^2\geq0 .
\]
Indeed its two values have this product divided by \(v_a^\top C v_a\), and their positive weighted mean is \(m\). A different certificate is a positive rational combination of points directly on the sphere with the specified mean and covariance. The checker proposes both types of certificate, then verifies moment identities, positive weights and each tested evaluation using rational arithmetic. [Radial-law checker](../../scripts/check_compact_divisor_radial_law.py)

## Filling in the relative frame

Suppose a spherical law with these moments exists at both ends of the positive-mass \(D_9,D_9\) cell. Draw \(f,g\) independently from the law. Write \(A=C^{-1}\) and let \(f'=C^{1/2}f\), \(g'=C^{1/2}g\). Their squared Euclidean norms equal \(E\). Choose orthonormal bases of \((f')^\perp\) and \((g')^\perp\), and let \(U\) be a uniform signed permutation from the second basis to the first, extended by zero on \(g'\). Then \(U\) has conditional mean zero, and
\[
 \mathbb E[U_{ij}U_{kl}\mid f,g]
  =\frac{(I-f'f'^\top/E)_{ik}(I-g'g'^\top/E)_{jl}}8 .
\]
Set \(K=A^{1/2}UA^{1/2}\), \(Z=fg^\top/E+rK\). This gives
\[
 Z Cg=f,\qquad Z^\top C f=g,\qquad
 Z C Z^\top=r^2 A+ff^\top,\qquad Z^\top C Z=r^2 A+gg^\top
\]
on every draw. Conditional centering and the independent endpoints give
\[
 \mathbb E[Z_{ij}Z_{kl}]
  =\frac{H_{ik}H_{jl}}{E^2}
    +\frac{r^2}{8}(A-H/E)_{ik}(A-H/E)_{jl}.
\]
The mixed moments with one endpoint height are \(H_{ik}h_j/E\) and \(h_i H_{jk}/E\). All of these formulas can be compared with the original moment entries in the registered model. The bound \(|K_{ij}|\leq1\) follows from the transverse projections and \(A_{ii}=1\). Thus nonnegative heights give \(Z_{ij}\geq-r\). If every height is at least \(1/70\) at \(r=1/10000\), then \(Z_{ij}\geq(1/70)^2/E-r>r\), so every cross-frame pair has outward normal product strictly below \(-1\). This last conclusion requires the lower height floor on the entire support. Constructing a compact chamber also requires its remaining bounding walls. [Definition of the signed cross-wall matrix](compact_diameter_pair.md)

## The rational assignment for the 182,539-cone model

In the positive-mass cell the five-cycle run tested 102,816 cycles on the eighteen endpoint heights at each of three scalings. It also tested 316,008 cycles on each endpoint's twenty-two affine factors at each of three scalings. All 2,204,496 evaluated forms were nonnegative. The two remaining cells have identically zero moment matrices. [Exact minima and minimizing cycles](../../results/compact_divisor_horn_slacks_20261226.json)

The order-twenty matrix on the constant, reciprocal diameter and eighteen heights has an exact completely positive decomposition into 715 joint rank-one terms. At one end the checker obtains 25 normalized probability atoms and 45 extra nonnegative vectors whose constant coordinate is zero. The two-endpoint decomposition uses all 625 products of the normalized atoms and the 45 extra vectors on each side separately. This proves feasibility of every copositive quadratic inequality on those twenty coordinates and of the unrestricted third-tensor slices. A zero constant coordinate can contribute to this conic decomposition. A law of actual finite heights would use atoms with positive constant coordinate. [Rational completely positive factors and tensor lift](../../results/compact_divisor_positive_tensor_20261226.json)

The unrestricted nonnegative height moments also have a finite probability law. In the normalized coordinates, remove a positive multiple of the all-ones outer product from the strictly diagonally dominant remainder of the original Gram factorization. The remaining off-diagonal entries are positive and the remainder stays diagonally dominant. This supplies a strictly positive column \(u\) of weight \(w\). For each zero-constant column \(v\) with weight \(p\), replace the two columns by \(u-tv\) and \(v+(wt/p)u\), with new weights \((w,p)/(1+wt^2/p)\). Expanding the two outer products preserves every entry. The single choice \(t=1/32\) keeps the anchor strictly positive throughout all 45 replacements. Each column then has a strictly positive constant coordinate and can be normalized to one. The exact witness has 71 atoms at one end and 5,041 independent joint atoms. This gives a finite probability law for the twenty recorded coordinates with prescribed nonnegative heights. The endpoint sphere equation adds a further support condition. [Finite height-law certificate](../../results/compact_divisor_finite_height_law_20261226.json)

The first radial search verified the product frame formula against all 10,201 entries at the same assignment, then sought finite positive measures at the prescribed radius. The bounded search left representability open for all three choices of support constraints. [First radial search](../../results/compact_divisor_radial_law_20261226.json)

## Certifying a proposed separating quadratic

For the height-only sphere, take a rational polynomial \(q(f)=c+b^\top f+f^\top Bf\) and a proposed upper bound \(\tau\). A maximizer lies in the relative interior of the face of its positive coordinates \(S\). The spherical region in the orthant is compact, and the gradient of the restricted sphere equation is nonzero there. With \(C_S\) positive definite the multiplier equation therefore reads
\[
 (\lambda C_S-B_S)f_S=b_S/2.
\]
Write \(D(\lambda)=\det(\lambda C_S-B_S)\) and let \(N_i\) denote the determinant with column \(i\) replaced by \(b_S\). Away from the roots of \(D\), a stationary point on the sphere must satisfy
\[
 f_S=N/(2D),\qquad N^\top C_S N-4E D^2=0,\qquad
 q(f)-\tau=(c-\tau)+\lambda E+\frac{b_S^\top N}{4D}.
\]
The polynomial has degree at most eighteen. A singular compatible pencil requires a common real zero of \(D\) and all the \(N_i\). A checker can count these common roots separately, then count and isolate the remaining real roots with Sturm sequences. Checking the signs of the coordinates and of \(q-\tau\) on each interval tests the relative interior of the face. The nine-dimensional orthant has 511 nonempty coordinate supports. A second checker bounds the same polynomial by exact simplicial subdivision in the orthant and can also incorporate extra affine support constraints. [Sturm face checker](../../scripts/certify_compact_divisor_spherical_faces.py) · [Simplicial checker](../../scripts/certify_compact_divisor_radial_separator.py)

A verified height-only bound on the entire reference sphere of squared radius \(E_0\) can be translated into an inequality for varying reciprocal diameter \(r\). Apply it to \(f\sqrt{E_0/(1-r^2)}\) and multiply by \(1-r^2\). For any rational \(0<a\leq\sqrt{E_0}\) and \(U\geq\sum_{b_i>0}b_i/\sqrt{C_{ii}}\), the resulting inequality implies
\[
 (c-\tau)(1-r^2)
 +a\sum_{b_i>0}b_if_i+\sum_{b_i<0}b_if_i
 -Ur^2+E_0 f^\top B f\ \leq\ 0 .
\]
Indeed \(0\leq f_i\leq1/\sqrt{C_{ii}}\) for these nonnegative heights and entrywise nonnegative \(C\). The coefficient of \(b^\top f\) in the exact scaled inequality is \(\sqrt{E_0}\sqrt{1-r^2}\), between \(a-r^2\) and one. Hence the displayed left side is bounded above by the exact one. Every term is linear in the current degree-two moments after integration. Applying the same argument with extra support conditions requires a separate proof that the normalized chamber heights satisfy the conditions used at the reference radius.

The adaptive search proposed a quadratic with all nine linear coefficients strictly negative. For this polynomial the 511-face Sturm check covered 2,492 distinct real roots counted separately on their respective faces. It certifies
\[
  q(f)\leq 0.000997525283
  \quad(f\geq0,\ f^\top C f=99{,}999{,}999/100{,}000{,}000).
\]
The exact moments of the previous assignment give \(\mathbb E q(f)\approx0.001197230339899\). They therefore admit no probability law of nonnegative heights supported on this sphere. The optional stronger requirement that every height be at least \(1/70\) already fails because \(\mathbb E[f_1(f_2-1/70)]<0\), with indices starting at zero. The simplicial checker reached its resource limit with uncovered pieces. The complete certificate comes from the separate face computation. [Proposed quadratics and exact product test](../../results/compact_divisor_radial_pricing_20261226.json) · [Complete Sturm certificate](../../results/compact_divisor_spherical_faces_20261226.json) · [Partial simplex covers](../../results/compact_divisor_radial_separator_20261226.json)

For this sign pattern a sharper transfer to variable \(r\) follows from \(\sqrt{E_0(1-r^2)}\leq1-r_0r\), by Cauchy–Schwarz. The uniform necessary inequality is
\[
 (c-\tau)(1-r^2)+(1-r_0r)b^\top f+E_0 f^\top B f\leq0 .
\]
At the saved deterministic \(r=r_0=1/10000\) its left side equals \(E_0(\mathbb E q(f)-\tau)\approx+0.000199705054902\). This is a strict violation by a point that passed all 182,539 preceding cones. The row applies in every diameter slot of type \(D_9\), also after exchanging the two short tips. The face certificate excludes the specific saved point from the strengthened model. [Uniform lift and coefficient convention](compact_d9_radial_sphere_cut.md)

The six rows have been registered against all 182,539 previous cones, retaining 32,402 variables, 12,940 equations and the 26 free feature potentials. The fork-exchanged row also violates the preceding assignment, by approximately \(+0.000199704667319\) in the displayed sign convention. The two equal-type endpoint orientations agree, giving four failed oriented rows. The mixed cell has zero mass at this point. The local checks cover the two Bugaenko eight-dimensional diameter orientations and 3,066 rational evaluations on the emitted nine-dimensional rows. [Registered strengthened input and exact violations](../../results/compact_distance_20261223/n9/radialSphere1sdp/result.json) · [Local lift checks](../../results/compact_distance_20261223/n9/radialSphere1sdp/local_lifts.json)

Changing the covariance in the two fork directions gives a new rational feasible point. An independent replay checks all 182,545 original cones and 12,940 equations after the six rows are added. Its reciprocal diameter and height means are the same as before. Thus the strengthened finite SDP remains feasible. [Repaired point and full replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/literal1/result.json)

A second feasible assignment has a finite probability law on the actual nonnegative height sphere. At \(r=1/10{,}000\) the first candidate, `heights_max_repaired`, uses 52 rational atoms with positive rational weights. Their weighted mean is the prescribed \(h\), and every atom satisfies \(f^\top C f=1-r^2\) exactly. Its own second moments \(H\) give a new assignment. Taking the two endpoints independently and averaging the transverse signed permutations as above recovers all 10,201 entries of the two-frame moment matrix. Substitution into the registered input verifies all 182,545 cones and 12,940 equalities. Any inequality valid on the nonnegative height sphere and linear in the recorded height moments holds at this point by integration. Additional moment coordinates depending only on these heights admit the same atomic extension in every degree. This conclusion concerns the radial support; a compact chamber also requires compatible Coxeter contacts and the remaining bounding walls. [Atoms and weights](../../results/compact_divisor_radial_supported_covariances_20261226.json) · [Full exact replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/sphereSupported1/result.json)

The exact reduction replay recovered all 101,509 matrix entries in the reduced target and all original coordinates. The post-conditioning audit passed on 14,134 free variables and 28,244 cones. The exact original primal gives the feasibility decision. [Two-batch reduction replay](../../results/compact_distance_20261223/n9/radialSphere1sdp/verified1/result.json) · [Verified export](../../results/compact_distance_20261223/n9/radialSphere1sdp/ready1/result.json)

## Prescribing the mean while changing the covariance

For fixed \(E>0\), the means of probability measures on \(\{f\geq0:f^\top C f=E\}\) admit a simple exact description:
\[
 h\geq0,\qquad h^\top C h\leq E,\qquad
 \sum_i\sqrt{C_{ii}}h_i\geq\sqrt E .
\]
Necessity follows from the triangle inequality for the norm induced by \(C\), applied first to the mean and then to the coordinate decomposition of each atom. Conversely, put \(s(h)=\sum_i\sqrt{C_{ii}}h_i\). The ray through \(h\) meets the simplex spanned by the axis intercepts at \(h_0=\sqrt E h/s(h)\) and the spherical boundary at \(h_+=\sqrt E h/\sqrt{h^\top C h}\). The stated conditions put \(h\) on the segment from \(h_0\) to \(h_+\). This constructs a law on at most ten atoms in dimension nine. The second moments of that law depend on its atoms. Requiring prescribed second moments is stronger, as the violated support inequality above shows.

The fixed means also admit an exact spherical law with every height at least \(1/70\). A separate search produced five laws satisfying the 22 affine restrictions, and five satisfying all 22 together with the height floor. The original flow constraints reject each of the ten proposed second-moment matrices at the other fixed coordinates. Three affine candidates fail the third \(D_9\) partition Gram constraint and two fail the fourth. All five candidates with the floor fail the fourth. These finite tests leave the feasibility of other laws under the stronger support conditions open. [Exact floor-mean law and stronger support replays](../../results/compact_divisor_stronger_radial_scopes_20261226.json)
