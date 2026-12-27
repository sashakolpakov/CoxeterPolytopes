# A quadratic flux identity on four-faces

These [proposed inequalities](compact_angular_quadratic_flux.py) use every
compact Coxeter chamber in dimensions nine and ten, with the same construction
in dimension eight for control. They use the full lift of the
[weighted four-face comparison](compact_angular_weighted_four.md). Keep the
original normals and incenter vector, all previous observations and rows,
and all 26 free feature coefficients. No new column or label cutoff is
needed. The argument awaits independent review.

## A boundary integral with no radial weights on polygons

Write \(H(p)=-z\cdot p\), \(\delta=-z^2\), and \(W_F=-z_F^2\) for the
projection onto the span of a face \(F\). Write \(\int_F^*\) for the
integral multiplied by \(2/\omega_d\), where \(d=\dim F\) and \(\omega_d\)
is the area of the unit \(d\)-sphere. Use
\[
 V_F=\int_F^*1,\quad E_F=\int_F^*\eta_F,\quad
 J_F=\int_F^*\eta_F^2,\quad U_F=\int_F^*H^2,\qquad
 \eta_F=W_F/H^2\in(0,1].
\]
The common conic multiplier divided by \(\sum_p H(p)^2\) is suppressed
everywhere. Zero scaling satisfies the rows as well.

On a four-face \(F\), the Hessian of \(H\) is \(H\) times the metric
by restriction to unit speed geodesics, and
\(\lvert\nabla_F H\rvert^2=H^2-W_F\) by tangent projection. Thus
\[
             \operatorname{div}_F(H\nabla_F H)=5H^2-W_F .
\]
On each facet \(T\) of \(F\) the outward derivative \(a_{FT}\) of
\(H\) is constant, since the unit conormal is a fixed Lorentz vector.
It is positive because the projected center is interior. Apply the
divergence theorem first on \(F\), then use \(\Delta_T H=3H\) on each
\(T\). With \(G\) running over the polygons in \(F\) put
\[
 \mathcal L_{GF}=\sum_{G\subset T\subset F} a_{FT}a_{TG}.
\]
The two flags occur once each. Since \(\omega_4/\omega_2=2\pi/3\),
\[
     2\pi(5U_F-W_F V_F)=\sum_{G\subset F}\mathcal L_{GF}V_G .       \tag{1}
\]
This works for the original faces whether or not their own angles
are Coxeter angles.

At \(G\) let \(S\) be its \(r=n-2\) retaining walls, \(C\) their inverse
Gram and \(f_i=-z\cdot n_i\). Write \(e_S=f^\top C f=W_G-\delta\).
For a smaller subset \(A\) use its own inverse to define \(e_A\), with
\(e_\varnothing=0\). Release \(i,j\) in \(S\) to obtain \(F\). Define
\[
 x_i=(Cf)_i/\sqrt{C_{ii}},\quad
 k=k_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}},\quad s=\sqrt{1-k^2},\quad
 \rho_{ij}=2\arcsin(k)/\pi .
\]
The components of \(z\) along the two inward unit duals are \(x_i,x_j\).
Resolving them in the orthonormal frame of each flag, the two derivative
products are \(x_j(x_i-kx_j)/s\) and \(x_i(x_j-kx_i)/s\). Consequently
\[
        \mathcal L_{ij}=\frac{2x_i x_j-k(x_i^2+x_j^2)}s\ge0 .
                                                               \tag{2}
\]

## Price the flux and the pair contribution together

Let \(C_j=\sum_{\dim F=4}W_F f_j(F)\) and let \(K_{04}\) be the
weighted quartet sum in the [exterior angle identity](compact_angular_weighted_four.md#an-exact-identity).
Sum (1) over four-faces and multiply by \(2/\pi\). Writing
\(5U_F-W_F V_F=4W_F V_F+5(U_F-W_F V_F)\) and substituting the
exterior angle identity gives
\[
 16C_4+5C_0-4C_2-K_{04}
       +20\sum_F(U_F-W_F V_F)
    =\sum_G V_G \sum_{\{i,j\}\subset S}
      \left[\frac2\pi\mathcal L_{ij}-4\rho_{ij}(\delta+e_{S-\{i,j\}})\right].
                                                               \tag{3}
\]
In particular the pair subtraction acts on exactly the same angles and
heights as the flux.

Use a rational upper bound \(P\) for \(2/\pi\). Write \(q_{ij}\) for
the lower angular coefficients in the [pair comparison](compact_angular_pair_charge.md),
zero across components, and \(R_S=\sum q_{ij}\). We find a rational
price \(\Lambda_S\), possibly negative, such that
\[
   \sum_{i<j} (P\mathcal L_{ij}-4 q_{ij} e_{S-\{i,j\}})
                                  \le \Lambda_S e_S .           \tag{4}
\]
The coefficient \(P\) is safe by (2) and all the deleted energies
are nonnegative. Here and below type indices distinguish every
component occurrence, including repeated types.

Use a vector \(u\) of the original wall heights on each component \(T\),
except for an isolated dihedral with label at least five where we use
one entry \(\sqrt{e_T}\). The quadratic form \(e_S\) has a block
diagonal matrix \(M\) in these coordinates, with inverse Gram blocks
and scalar blocks one. All entries of \(u\) are nonnegative. The
following construction gives a symmetric matrix \(B\) such that the
left side of (4) is at most \(u^\top B u\).

* Within a fixed component sum the matrices of \(P\mathcal L_{ij}\)
  using (2) and subtract \(4q_{ij}\) times the padded inverse after
  deletion of \(i,j\). In (2) the row \(v_i=C_{i,*}/\sqrt{C_{ii}}\)
  gives \(x_i=v_i f\). Use upper bounds for both rows in
  \((v_i^\top v_j+v_j^\top v_i)/s\), and lower bounds in
  \(k(v_i^\top v_i+v_j^\top v_j)/s\). Use the smaller sine for the
  positive term and the larger for the subtracted one. The deleted
  inverses use entrywise lower bounds.
* In a pooled dihedral the sole pair leaves zero internal energy.
  Its flux is at most \(\sin(\pi/5)e_T\). Indeed
  \(x_i^2+x_j^2-2kx_i x_j=(1-k^2)e_T\), and subtracting the numerator
  of (2) from the left side gives \((1+k)(x_i-x_j)^2\).
  Also \(x_i+x_j\le2\sqrt{e_T}\) by projection onto the unit directions.
  Take \(q_{ij}=3/5\) for this component.
* The pair subtraction from all other components contributes
  \(-4(R_S-R_T)e_T\) to the block of \(T\), using the lower prices
  \(R_T\) summed within that occurrence. Across distinct components
  the pair angle vanishes and (2) gives \(2x_i x_j\). Use the outer
  product of upper rows for the two component sums of \(x_i\), with
  factor \(P\) in each off-diagonal block. Symmetry then supplies
  the factor two.

The [existing enclosures](compact_angular_dual.md) bound all fixed
component inverses, row vectors and cosines. Round matrix upper bounds
up and lower bounds down on a grid of step \(10^{-10}\). If \(M^-,M^+\)
are the entrywise enclosures of \(M\), use the test
\[
       \Lambda_S M^\pm-B\succ0,\qquad
       M^\pm=M^- \text{ for }\Lambda_S\ge0,\quad M^+
                      \text{ for }\Lambda_S<0.
\]
This proves (4) since \(u\) is entrywise nonnegative. No ordering of
quadratic forms is inferred from entrywise bounds on arbitrary signed
vectors. The generator verifies both energy matrices are positive
definite, then bisects on a \(10^{-6}\) grid and directly tests the
returned price. It clears positive denominators and uses positive
leading pivots by fraction-free elimination. The matrix order is at
most eight. The bisection is only a choice of price.

## Reading the upper side from the LP

Let \(m_A\) be one plus the sum of the [contact energy floors](compact_angular_contact_moments.md)
for all components retaining the face \(A\), including singletons.
Thus \(W_A\ge m_A\delta\). For polygons of the same retaining
component count \(c\), put \(a_c=\max_S\Lambda_S\) using every type of
rank \(r\) and count \(c\). The inner sum on the right in (3) is at most
\[
      a_c W_G-
      [a_c+4R_S+(a_c-\Lambda_S)(m_G-1)]\delta.                  \tag{5}
\]
This uses \(e_S\ge(m_G-1)\delta\) only on the nonnegative difference
of the prices. Apply the expression first with the actual labels.
Only the pooled lower and upper estimates depend on the unbounded
dihedrals, and these estimates are identical for all their tags.
Consequently the ordinary \(\delta V_G\) term uses the separate
retaining types of the [volume table](compact_angular_divergence.md)
after averaging with the same tags in every flag.

The first term in (5) times \(V_G\) uses the
[corner area formula](compact_angular_weighted_four.md#reading-the-polygon-integrals-from-turns).
For every polygon,
\[
   W_G V_G=\sum_{p\in G}W_G(\beta_{p,G}-\theta_{p,G}).
\]
The parent size columns sum \(W_G\) and \(W_G\theta_{p,G}\) by size and
corner key. Its first index is \(c\). Use the upper endpoint of
\(\beta_{p,G}\) if \(a_c\ge0\) and the lower endpoint otherwise.

For the last four-face term on the left of (3), either use zero as
a lower bound or take \(t=1,3/4,1/2,1/3\) in
\[
 U_F-W_F V_F\ \ge\ m_F\delta
       \left[\frac{2}{t}(V_F-E_F)-\frac{E_F-J_F}{t^2}\right].
\]
Indeed \((1-\eta)/\eta\ge0\), and
\(1/\eta\ge 2/t-\eta/t^2\) by a square. First lower \(W_F\) in
the nonnegative integral, then apply the tangent. Use the existing
walk counts for \(C_j\) and the [quartet upper price](compact_angular_quartet_charge.md)
for \(K_{04}\). Subtracting the resulting lower side from the upper
side of (3) gives each emitted nonnegative row.

## Scope of the eight-dimensional control

The common control should recover the three walk counts by direct
face incidence, the quartet price from the same original incenter,
the ordinary volumes in dimensions two and four by the face series,
and the size masses and turn intervals at every polygon corner.
Use the lower turn endpoint for a positive coefficient, the upper
endpoint for a negative one. Check the rows on the volume-matched
radial mixtures of the existing control. Separately, setting
\(E_F=J_F=0\) for four-faces minimizes their joint contribution to
these rows for any \(\eta\in[0,1]\), since the positive coefficient
on \(E_F\) dominates the absolute coefficient on \(J_F\).
This gives a sufficient test independent of the mixture. The
control can also recover (2) from the two flag derivatives and
compare the matrix bound in (4) against the actual six-wall
retaining sets, using the same quadratic-field normal scaling.
A mixture test alone does not evaluate the actual radial integrals.
None of these checks constitutes a dimension exclusion.
