# Comparing the volumes of faces two dimensions apart

Use the [ordinary face series](compact_angular_face_series.md) of a
compact hyperbolic Coxeter chamber \(P\) of dimension \(n=9,10\), or
of the control in dimension eight. Fix an even \(d\) with \(4\le d\le n\).
The proposed rows compare the volumes of the \(d\)-faces with those of
their ridges. At a ridge shared by several such faces the same gradient
controls all the contributions. The proof uses no Coxeter assumption
on a face and no bound on the diameter or on the labels.

## A common height on all faces

In the hyperboloid model take the same interior timelike vector \(z\)
as in the [ordinary observations](compact_angular_links.md). Write
\(\delta=-\langle z,z\rangle>0\), \(H(p)=-\langle z,p\rangle\) and
\(B=\log H\). For any face \(E\) let \(z_E\) be the Lorentz projection
of \(z\) to its linear span and put
\(\eta_E=-\langle z_E,z_E\rangle/H^2\) on \(E\). The perpendicular
space is positive definite, so \(\eta_E>0\). On every unit geodesic
in the span the second derivative of \(H\) equals \(H\).
Projecting \(-z_E\) to the tangent space and taking the trace of
the Hessian therefore gives
\[
 |\nabla_E B|^2=1-\eta_E,\qquad
 \Delta_E B=\dim E-1+\eta_E.
\]

Let \(T\) be a facet of a \(d\)-face \(F\), with outward unit conormal
\(\nu\) in \(F\). It is the normalized projection of the additional
wall normal off the walls retaining \(F\). Before normalization this
projection adds a nonnegative linear combination of the retaining
normals. Indeed the original mixed products are nonpositive and the
retaining Gram has nonnegative inverse, by the
[projection argument](compact_angular_ridges.md#linear-rows-on-the-ordinary-face-counts).
Thus \(-\langle z,\nu\rangle>0\) by the original wall inequalities.
The conormal is constant in the ambient Lorentz space along \(T\).
Consequently on \(T\)
\[
 a=\partial_\nu B=-\langle z,\nu\rangle/H>0,\qquad
 \nabla_T a=-a\nabla_T B,\qquad
 \eta_T=\eta_F+a^2 .
\]
In particular, writing \(c=d-3\ge1\), we have
\[
 \operatorname{div}_T(a\nabla_T B)=a(c+2\eta_T),\qquad
 \operatorname{div}_T\left(\frac{ca}{c+2a^2}\nabla_T B\right)
 =\frac{ca(c+2\eta_T)}{c+2a^2}
   +\frac{4ca^3(1-\eta_T)}{(c+2a^2)^2}\ \ge\ ca .
\]
The first divergence also bounds \(ca\) from below. Integrate
\(\Delta_F B\ge d-1\) on \(F\), multiply by \(c\), then integrate
either divergence on each \(T\). The divergence theorem applies
on these compact faces with piecewise smooth boundaries. The result
is an upper bound for \(c(d-1)\operatorname{vol}_d(F)\) by boundary
integrals over the ridges of \(F\).

## The two contributions at a ridge

Fix a \((d-2)\)-face \(G\). Its \(r=n-d+2\) retaining normals \(n_i\)
have positive definite Gram \(A\). In their span take the **inward**
unit duals
\[
 u_i=-\frac{\sum_h (A^{-1})_{hi}n_h}{\sqrt{(A^{-1})_{ii}}},
 \qquad K_{ij}=\langle u_i,u_j\rangle,\qquad x_i=-dB(u_i).
\]
These vectors are tangent to \(P\)'s ambient hyperbolic space at
each point of \(G\) and perpendicular to \(G\). Their products with
all retaining normals except \(n_i\) vanish. The product with
\(n_i\) is negative. Inverse positivity and the strict interior
wall inequalities give \(x_i>0\) and \(K_{ij}\ge0\).

Release \(i,j\) to obtain \(F\), and let \(T_i,T_j\) denote its
facets through \(G\) on walls \(i,j\), respectively. Set
\(k=K_{ij}=\cos\alpha\), \(s=\sqrt{1-k^2}=\sin\alpha>0\), where
\(\alpha\) is the interior dihedral angle in \(F\). The outward
conormal to \(T_i\) in \(F\) is \((k u_j-u_i)/s\), and that to \(G\)
in \(T_i\) is \(-u_j\). Thus the two derivatives on \(T_i,T_j\) are
\[
 a=(x_i-kx_j)/s,\qquad b=(x_j-kx_i)/s .
\]
In particular \(x_i=(a+kb)/s\), \(x_j=(b+ka)/s\). The squared
length of the projection of \(\nabla B\) on this two-plane is
\((a^2+b^2+2kab)/s^2\le1\).

The first divergence gives the integrand
\[
 L_{ij}=a x_j+b x_i
   =\frac{2x_ix_j-k(x_i^2+x_j^2)}s
   \le \frac{1-k}{s}(x_i^2+x_j^2).
 \tag{1}
\]
It also gives \(L_{ij}=(2ab+k(a^2+b^2))/s\le s\) by the projection
bound. The second divergence gives the smaller integrand
\[
 L'_{ij}=\frac{ca x_j}{c+2a^2}+\frac{cb x_i}{c+2b^2}
      \ \le\ \frac{cs}{c+1-k}.
 \tag{2}
\]
To check the last inequality, scale \(a,b\) and hence \(x_i,x_j\)
together until \(a^2+b^2+2kab=s^2\). Each term increases under
this scaling. At equality put \(t=2ab\), so \(0\le t\le 1-k\).
Then
\[
 \frac{L'_{ij}}{cs}
   =\frac{ck+(c+1)t}{c^2+2cs^2-2ckt+t^2}.
\]
The denominator minus \((c+1-k)\) times the numerator is
\((1-k-t)(c^2+c(2+k)-t)\ge0\). This proves (2) for every real
\(c\ge1\). Both (1) and (2) can therefore
be used to bound the same integrals with integrand \(L'_{ij}\).

## A joint bound at one retaining type

Assign nonnegative prices \(\beta_U\) to the retaining types of
\(d\)-faces. At \(G\) of type \(S\) set
\(\beta_{ij}=\beta_{\operatorname{type}(S-\{i,j\})}\), where
deletion means restriction of the diagram, including any resulting
splitting of components. Simplicity counts each incident \(d\)-face
exactly once. Two upper bounds for \(\sum_{i<j}\beta_{ij}L'_{ij}\)
are
\[
 C_{\rm pair}(S)=\sum_{i<j}\beta_{ij}\frac{cs_{ij}}{c+1-k_{ij}},
 \qquad
 C_{\rm joint}(S)=\max_i\sum_j K_{ij}w_j,\qquad
 w_j=\sum_{h\ne j}\beta_{jh}\sqrt{\frac{1-k_{jh}}{1+k_{jh}}}.
 \tag{3}
\]
Here \(k_{ij}=K_{ij}\) and \(s_{ij}=\sqrt{1-k_{ij}^2}\) for
distinct indices. In the first bound one may also use just
\(s_{ij}\) or one. For the second, (1) bounds the sum by
\(\sum_i w_i x_i^2\). With \(W=\operatorname{diag}(w_i)\), the
linear map having columns \(\sqrt{w_i}u_i\) has Gram
\(W^{1/2}KW^{1/2}\). Applying its transpose to the common vector
\(-\nabla B\) of norm at most one shows
\[
    \sum_i w_i x_i^2\le\lambda_{\max}(W^{1/2}KW^{1/2}).
\]
The nonzero eigenvalues are those of \(KW\), even with zero
weights, by interchanging the two matrix factors. This nonnegative
matrix has spectral radius at most its largest row sum. More
generally a positive vector \(v\) gives the bound
\(\max_i\sum_j K_{ij}w_jv_j/v_i\) by diagonal conjugation.
This proof uses the same gradient for every pair at \(G\).

## Normalization and linear rows

Use the common multiplier \(\gamma=\delta/\sum_p H(p)^2\) of the
ordinary counts, including any further overall scaling of those
counts. For an even dimension \(m\), let
\[
 V_m(U)=\gamma\,\frac{2}{\omega_m}
   \sum_{\substack{\dim E=m\\\operatorname{type}(E)=U}}
       \operatorname{vol}_m(E),
\]
where \(\omega_m\) is the area of the unit \(m\)-sphere. Take the
expectation over the tags below. In the notation of the
[face series](compact_angular_face_series.md#linear-conditions-on-the-coefficients)
this is precisely the signed linear form
\(\sum_{j=0}^m(-1)^{j+m/2}a_j\) at rank \(n-m\), with the common
multiplier already present in the columns. The monomial records
the nonsingletons of \(U\). The rank supplies its singleton count.

Multiply the integrated bound on each \(F\) by \(\beta_U\), sum,
and group the right side by \(G\). Since
\(\omega_d/\omega_{d-2}=2\pi/(d-1)\), the proposed row is
\[
 \boxed{\displaystyle
  2\pi(d-3)\sum_U\beta_U V_d(U)
       \ \le\ \sum_S C(S)V_{d-2}(S) .}
 \tag{4}
\]
Use either bound in (3) or the smaller of their upper estimates
separately for each \(S\). Single-type indicators and the constant
price one give finite families. Grouping target types before
applying the joint bound can improve the sum of separate bounds.
For rational rows decrease \(2\pi\) on the left and increase
\(C(S)\) on the right, using nonnegativity of the actual volumes.
Do this **before** expanding the signed linear forms.

For example, with price one and \(S=A_1^r\), the two bounds are
\(\binom r2 c/(c+1)\) and \(r-1\). For \(n=9,d=4\) the latter
is six, compared with \(21/2\) from (2) or 21 from the separate
sine bounds. For \(r=2\) and a single angle \(\pi/3\), (2) gives
\(c\sqrt3/(2c+1)\) while the joint row sum is \(\sqrt3/2\).

## Retaining the energy on each even face

The first integration actually gives
\((d-1)\operatorname{vol}_d(F)+\int_F\eta_F\). At the other end of
the calculation the squared length of the projection of
\(\nabla B\) onto the full span of the \(u_i\) equals
\[
        |\nabla B|^2-|\nabla_G B|^2=\eta_G-\delta/H^2\le\eta_G.
\]
Thus both \(C_{\rm joint}(S)\) and the separate sum
\(\sum_{i<j}\beta_{ij}s_{ij}\) can be multiplied by \(\eta_G\)
in bounding the integrand at \(G\). For each even \(m\ge2\)
introduce
\[
 E_m(U)=\gamma\,\frac{2}{\omega_m}
   \sum_{\substack{\dim E=m\\\operatorname{type}(E)=U}}
          \int_E\eta_E\,d\operatorname{vol}_m,
 \qquad 0\le E_m(U)\le V_m(U),
\]
again taking expectations over tags. Since \(z_E\) depends only on
the span of \(E\) and the one original vector, use the same energy
on both sides of successive comparisons. With
\(D(S)=\min(C_{\rm joint}(S),\sum_{i<j}\beta_{ij}s_{ij})\)
the row is
\[
 \boxed{\displaystyle
 \frac{2\pi(d-3)}{d-1}
       \sum_U\beta_U\big((d-1)V_d(U)+E_d(U)\big)
      \ \le\ \sum_S D(S)E_{d-2}(S) .}
 \tag{5}
\]
In particular an intermediate energy used to pay for a larger
face also increases the demand on the next smaller faces.

The improved scalar coefficient of (2) needs a different treatment
because \(L'_{ij}\) is not homogeneous of degree two. At
\(\rho=\eta_G\) one has \(a^2+b^2+2kab\le s^2\rho\). Apply (2)
to \(a/\sqrt\rho,b/\sqrt\rho\) and \(c/\rho\ge1\), then multiply
by \(\rho\). This gives
\[
 L'_{ij}\le g(\rho)=\frac{cs\rho}{c+(1-k)\rho}
 \ \le\
 \frac{c^2s}{(c+(1-k)u)^2}\rho
   +\frac{cs(1-k)u^2}{(c+(1-k)u)^2},
 \qquad 0\le u\le1.
\]
The last inequality is the tangent bound for the concave function
\(g\). The slope multiplies \(E_{d-2}(S)\) and the intercept
multiplies \(V_{d-2}(S)\), with both coefficients weighted by
\(\beta_{ij}\). Summing these contributions for a source type
gives an alternative to the corresponding term on the right of
(5). Taking \(u=0\) recovers the sine times the energy. Taking
\(u=1\) improves the separate constant bound of (2) whenever the
energy is smaller than the volume and the price is positive.
The coefficient in (2) itself need not bound \(L'_{ij}/\rho\).

## One allocation for all target types

We can enforce the joint bound for **all** nonnegative prices at
once. Put \(m=d-2\). Use \(S\) for a source type at dimension
\(m\) and \(U\) for a target type at dimension \(d\). For a fixed
tag assignment define \(\ell_{S,U}\) by summing
\[
   \gamma\,\frac{2}{\omega_m}
      \int_G \sum_{\substack{i<j\\
        \operatorname{type}(S-\{i,j\})=U}} L'_{ij}\,d\operatorname{vol}_m
\]
over all \(G\) of type \(S\). This uses the **second** divergence.
Let \(\widehat\ell_{S,U}\) be the analogous integral for \(L\)
in the first divergence, so \(0\le\ell_{S,U}\le\widehat\ell_{S,U}\).
The integration on each
target gives
\[
 \sum_S\ell_{S,U}\ \ge\
       \frac{2\pi c}{d-1}\big((d-1)V_d(U)+E_d(U)\big).
 \tag{6}
\]
At each source, for each \(U\), the pair tangents at \(u=0,1\)
above give two upper bounds on \(\ell_{S,U}\) by summing over
the indicated pairs.

For the joint inequality let \(w_i(U)\) denote \(w_i\) in (3)
with price one on \(U\) alone. Fix an indexing of the \(r\)
axes of the type \(S\) and a nonnegative matrix with entries
\[
      A_{Uj}(S)=\sum_i K_{ji}w_i(U).
\]
One may replace the entries by common upper bounds for all
actual diagrams represented by \(S\), as described below.
For any nonnegative price vector \(\beta\), (1) and the joint
bound give
\[
       \sum_U\beta_U\widehat\ell_{S,U}
       \ \le\ E_m(S)\max_j \sum_U\beta_U A_{Uj}(S).
 \tag{7}
\]
There is therefore a single set of nonnegative numbers \(y_{S,j}\)
such that
\[
   \sum_j y_{S,j}=E_m(S),\qquad
   \ell_{S,U}\le\widehat\ell_{S,U}
              \le\sum_j A_{Uj}(S)y_{S,j}\quad\text{for every }U .
 \tag{8}
\]
Indeed the set of vectors dominated coordinatewise by
\(A(S)y\) for \(y\ge0\) with this sum is a compact convex hull
of scaled columns plus the closed negative orthant. It is closed
and convex. A point outside it admits a strict separating linear
functional. Its coefficients must be nonnegative for its supremum
on this set to be finite, and the supremum is the right side of
(7). Thus separation would contradict (7). This also covers
\(E_m(S)=0\), when every \(\ell_{S,U}\) vanishes. Conversely,
(8) implies (7) by summation. The allocation variables express
this convex consequence of the common projection. Individual
axes need no prescribed fractions of the physical energy.

The estimates may use identical bounds on axes related by
automorphisms of the tagged diagram. In particular, identify
repeated components of the same tagged type with their indexed
copies by a uniform permutation, allowing the internal diagram
symmetries as well. The summed integrals defining \(\ell\) are
invariant under these identifications. Permuting the coordinates
of a feasible \(y\) accordingly and averaging gives equal entries
on each orbit when \(A\) respects these symmetries. We keep one
variable per node, so no quotient by these symmetries is needed.
The same construction works when different
actual labels have the same tag, using the common bounds on
their coefficients.

All formulas (6)–(8) first hold for a fixed tag assignment with
the actual integrals and volumes grouped by those tags. Conditional
on that assignment, choose any allocation given by (8). Average
the variables, including these allocations, over the finite
distribution of tag assignments on the real chamber. Using the
same bounds for every occurrence of a tagged type preserves
(6), (8), and both pair tangents by linearity. Only after this
expectation do we substitute the signed face series for \(V\).
This procedure keeps the same \(E_m(S)\) in every incident row.

## Two stronger demands on the same allocation

Put \(q=2\pi/(d-1)\), \(\lambda=c/(c+2)=c/(d-1)\), and abbreviate
\[
  V=V_d(U),\qquad E=E_d(U),\qquad
  L_U=\sum_S\ell_{S,U},\qquad Z_U=\sum_{S,j}A_{Uj}(S)y_{S,j}.
\]
The LP needs only \(\ell\) and \(y\) for the allocation. In (8)
it uses \(\ell_{S,U}\le\sum_j A_{Uj}(S)y_{S,j}\), keeping
\(\widehat\ell\) for the proof alone. For each
\(t\in\{0,1/4,1/2,3/4,1\}\) the extra rows are
\[
\begin{aligned}
 L_U&\ge q\big[(c(d-1)-6\lambda t^2)V+
                  (c+2\lambda c+12\lambda t)E\big],\\
 (1-\lambda) Z_U+\lambda L_U
    &\ge q\big[(c(d-1)-6t^2)V+(3c+12t)E\big].
\end{aligned}
\tag{9}
\]

To prove them, work first on one target \(F\), suppressing the
normalization. Since \(\nabla_F\eta_F=-2\eta_F\nabla_F B\),
\[
 \int_{\partial F} a\eta_F
 =\int_F\operatorname{div}_F(\eta_F\nabla_F B)
 =\int_F(c\eta_F+3\eta_F^2).
\]
Boundary integrals here sum the contributions of all facets of
\(F\), each with its own \(a\). The second divergence on a facet
satisfies
\[
 \operatorname{div}_T\left(\frac{ca}{c+2a^2}\nabla_T B\right)
 \ge ca+\frac{2ca\eta_F}{c+2a^2}
 \ge ca+2\lambda a\eta_F
\]
because \(a^2\le1\). Integration and
\(\int_{\partial F}a=\int_F(d-1+\eta_F)\) give the first row
after using \(\eta_F^2\ge 2t\eta_F-t^2\), summing over targets,
and normalizing. The factor \(q\) converts the target measure
to the ridge measure.

For the second row the first divergence gives exactly
\[
 \sum_{G\text{ ridge of }F}\int_G L_{ij}
   =\int_F\big[c(d-1)+3c\eta_F+6\eta_F^2\big]
        +2\int_{\partial F}a^3 .
\]
Indeed \(a(c+2\eta_T)=ca+2a\eta_F+2a^3\). On a facet,
\[
 \operatorname{div}_T(a^3\nabla_T B)
       =a^3(d-5+4\eta_T)\le (d-1)a^3 .
\]
The difference \(L_{ij}-L'_{ij}\) at a ridge is at most
\(2(a^3x_j+b^3x_i)/c\). Integrating the last divergence
therefore yields
\[
 \lambda\sum_{G\text{ ridge of }F}\int_G (L_{ij}-L'_{ij})
       \le 2\int_{\partial F}a^3 .
\]
Subtract the left side from the sum of the integrals of \(L_{ij}\).
After summation and normalization the result is at most
\((1-\lambda)Z_U+\lambda L_U\), because (8) controls the full
first flux with the same allocation. The square bound on
\(\eta_F^2\) now gives the second row of (9).

Use a common lower bound for \(q\) multiplying each entire bracket
in (9). For \(d=4\) the coefficient of \(V\) in the second bracket
can be negative. If the bracket is negative, its product with the
positive lower bound is still at most the nonnegative left side.
Otherwise the downward rounding directly weakens the demand.

## A volume bound for the energy

In the span of an \(m\)-face \(E\), measure distance \(r\) from
the unit normalization of \(z_E\). Then \(\eta_E=\operatorname{sech}^2 r\).
For \(u\ge1\), the integral of \(\eta_E-u^{-2}\) on \(E\) is
at most the integral of its positive part on the entire hyperbolic
span. In polar coordinates the latter is supported in
\(\cosh r\le u\). With \(N_m(U)\) the ordinary face count
including \(\gamma\) and tag expectations, this gives
\[
 \begin{aligned}
 E_m(U)&\le u^{-2} V_m(U)+J_m(u)N_m(U),\\
 J_m(u)&=\frac{2\omega_{m-1}}{\omega_m}
    \int_1^u (t^{-2}-u^{-2})(t^2-1)^{m/2-1}\,dt .
 \end{aligned}
\]
Here \(t=\cosh r\). For even \(m\ge2\) the prefactor is
\(m\binom{m}{m/2}/2^m\), and the integrand has only even
powers of \(t\). Thus rational \(u\) gives rational coefficients.
For example \(J_2(u)=(1-1/u)^2\), so \(u=2\) gives
\(4E_2(U)\le V_2(U)+N_2(U)\).
Use the finite set
\[
 u\in\{1,33/32,17/16,9/8,5/4,3/2,2,3,4,8\}.
\]
The first value already gives \(E_m(U)\le V_m(U)\).

## Unbounded dihedral labels

Use the [same independent tags](compact_angular_areas.md#the-unbounded-label-range)
on whole bonds throughout all restrictions. For a label \(m\ge6\)
use probabilities \(6/m,1-6/m\) for \(6,\infty\). Each such bond
is an isolated dihedral component in every spherical set containing
it. Conditional on a tag assignment, apply (4) with the prices of
the tagged types but always use the actual geometry. For **either**
tag use the interval \(\sqrt3/2\le k\le1\) on the two axes of
that component. A safe upper bound for their \(K\)-entry is one,
for their sine it is \(1/2\), and for their half-angle factor in
\(w\) it is \(2-\sqrt3\). In (2) one may use \(1/2\) directly,
since \(c/(c+1-k)\le1\). Across different components \(K_{ij}=0\)
exactly. These bounds treat the factors separately and do not
evaluate an expression at a fictitious limiting angle. More generally
for \(0\le l\le k\le h\le1\), safe upper bounds in (3) are
\(c\sqrt{1-l^2}/(c+1-h)\), \(h\) and \(\sqrt{(1-l)/(1+l)}\)
for the pair coefficient, Gram entry and half-angle factor,
respectively. For the energy tangent first bound \(g\) by replacing
\(s\) with an upper bound and \(1-k\) with \(1-h\) throughout
\(g\), and take the tangent of the resulting concave function.
For either pooled tag use \(1/2\) and zero for these two replacements.
Use \(u=0,1\) in the energy tangents, independently of the grid
for the ball bound.
Round each final coefficient upward.

The resulting coefficients depend only on tagged retaining types.
Taking expectations therefore gives exactly the volume observations
of the face series in (4) and the corresponding shared energies
in (5)–(8). Formula (4) needs no new measured variables.

## Scope of the eight-dimensional control

All these rows are homogeneous in the ordinary measurements.
For the eight-dimensional example use the unscaled ordinary
counts of the [face-series control](compact_angular_face_series.py),
equivalently taking \(\gamma=1\) throughout this subsystem.
Keep the factors \(2/\omega_m\) in the volume and energy definitions.
Thus a face of dimension two contributes its area divided by
\(2\pi\), and the signed volume forms have rational values on
the exact example counts. To return to the full normalization,
multiply all counts, volumes, energies, allocations and fluxes
by the same ordinary factor.

The coefficient, sign and row checks are algebraic. A further
control can exhibit auxiliary rational \(E,y,\ell\) satisfying
all the rows at these fixed counts and signed volumes. Such a
witness checks feasibility of the proposed inequalities on the
example. It need not coincide with the integrals of the chosen
centre. These checks involve no quadrature of hyperbolic volumes.
The proposed inequalities require independent review and a verified
certificate before any dimension exclusion.
