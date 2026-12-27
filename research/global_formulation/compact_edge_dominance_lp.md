# Reoptimizing the compact nine-dimensional flow LP with edge dominance

Use the complete registered scalar flow LP in dimension nine and its
objective \(1-\sum E_T\). Select the mutually farthest endpoints and
take the limiting lifts in the [diameter-pair construction](compact_diameter_pair.md).
Their uniformly chosen end satisfies the original flow LP. The
[strict-frame reduction](compact_nine_strict.md) supports that endpoint
on \(D_9\) and \(E_8+A_1\), gives unit total occupation, and sets the
eliminated frame coordinates to zero. The [exact component traces](compact_nine_traces.md)
identify the spherical energy in each surviving frame with the same
axial second moments as in the dominance inequalities.

Retain every parent LP equation and inequality. Append the exact
surviving-frame equations and component traces from the registered
fixed-nine models. All coordinates in these equations already belong to
the scalar flow LP. Keep its original positive-deficit objective. The
strict-radius auxiliary matrix of the SDP serves a different purpose:
every actual finite chamber has strictly positive objective directly.
Therefore an exact upper bound of zero on this LP objective would exclude
every actual chamber satisfying the geometric inputs.

The new scalar inequalities are the eighteen cubic-square rows, the
ninety positive-part rows, and one rational signed cubic evaluation of
each of the eighteen shifted Hankel matrices. Each follows from the
[same-point edge comparison](compact_edge_axial_rows.md) in the registered
fixed-nine endpoint model. The same eighteen half-edge populations and
axial directions appear in all these rows. The source-bound registration
keeps the 26 feature coefficients free and checks exact parent retention.
A solve must use a preflight for this particular changed model.

The scalar parent retains the third half-angle observation in seven
directions. Supply its actual integral in the eleven remaining directions,
using the same [six measured integrands](compact_half_edge_support.md)
as the registered full model. For each of the eighteen directions,
integrate each of the six polynomials
\((w-l)^k(h-w)^{5-k}\) against \((1+w^2)^{-2}\) on its certified
interval. These 108 nonnegativity inequalities constrain the new
coordinates and all seven inherited third moments.

When the second edge in the \(D_9\) frame has closing-wall event
\((2,0)\), its finite unshared opposite gives the stronger pointwise
lower bound \(x_2\ge 3863167/5000000\). Multiplication by the event
indicator gives one more linear inequality using precisely the parent
conditional heights and mass.
[Finite unshared second edge](compact_d9_finite_unshared_axis.md)
