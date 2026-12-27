# A wall scale and its own edge length

At either [marked diameter endpoint](compact_diameter_pair.md) use the
[original edge coordinates](compact_joint_angles.md#geometry-and-scope).
Put \(h=\operatorname{sech} L\) for the selected edge, and write its
actual closing unit normal as
\[
 \ell W=(\tanh L)p-U-R,\qquad R\perp U.
\]
Here \(U\) is the positive unit dual, \(R\) is tangent at \(p\)
and \(\ell>0\). Taking the norm gives
\[
 |R|^2=(\ell-h)(\ell+h),\qquad 0<h\le\ell .
\]
Consequently **an upper bound on the sum controls the square by the
difference**. A bound only on occurrences with nonzero residual suffices.

## All eight component axes at an exceptional endpoint

The [exterior wall displacement](compact_e8_opening_rows.md#a-common-time-floor-and-two-transverse-square-bounds)
gives \(\ell^2\le(\varphi-1)\tanh^2 L\) with
\(\varphi=(1+\sqrt5)/2\). Hence \(h^2+\varphi\ell^2\le1\).
Writing \(a=\ell-h\ge0\) gives
\[
 4(h^2+\varphi\ell^2)-(1+\varphi)(\ell+h)^2
 =4(\varphi-1)ha+(3\varphi-1)a^2\ge0.
\]
Thus \(\ell+h\le2/\varphi<5/4\). On each of the eight axes,
\[
                     |R|^2\le\tfrac54(\ell-h).
\]

At the long tip (component index 4) one can also subtract
\(\tfrac45 R\cdot U_3\) from the right side. Indeed this product
vanishes on the branch perpendicular to the retained \(E_7\).
On the [attached branch](compact_e8_long_tip_transverse_budget.md),
\(\ell=2h,\ h\le5/29,\ R\cdot U_3=\sqrt3 h/2\), so
\(3h+2\sqrt3/5<5/4\). This refinement uses the same physical wall.

## The second edge from the long tip of a fork endpoint

At a marked \(D_9\) endpoint the [second opening](compact_d9_opening_rows.md)
has \(\tanh^2 L\ge64/79\). It retains the first wall orthogonally.
The [spherical replacement alternatives](compact_d9_second_disjoint_gap.md#all-possible-replacements)
give either \(R=0\) or the following two possibilities. Write
\(g=-W\cdot n_2\) in one-based numbering. The axial spatial component
of \(W\) is \(1/\ell\), and its squared transverse projection is
\(1-h^2/\ell^2\).

| Attachment to the retained \(D_7\) | \(1/\ell\) | \(h/\ell\) |
|---|---:|---:|
| Long tip | \(2g+1\) | \(1/\sqrt2\) |
| Either fork leaf | \(2g+1/2\) | \(1/\sqrt8\) |

In both cases \(g=0\) would give \(h^2=1/2>15/79\).
Otherwise \(g\ge1/2\) by the Coxeter angle condition, including
all disjoint openings. Thus \(\ell+h\le1\) in either row and
\[
                        |R|^2\le\ell-h.
\]
This proof needs no exclusion of the fork attachment or finite order cutoff.

## A test on the interpolation family

Use the endpoint measure of the original model, assigning zero on the
other type. For component \(I\) and zero-based axis \(i\), put
\[
 A_{Ii}=\mathrm{wall\_scale}_{I,i}-N_I+2Y_{I,i},\qquad
 V_{Ii}=\mathrm{normal\_product}_{I,i,i}.
\]
These are the integrals of \(\ell-h\) and \(|R|^2\), respectively,
since \(2\tanh(L/2)\tanh L/2=1-h\).
See the [scale](compact_wall_scales.py) and [Gram](compact_transverse.py)
definitions. Averaging over the two orientations of the same diameter
and then over chambers preserves the inequalities. The single test
\[
 S=\tfrac54 A_{E8,4}-V_{E8,4}+A_{D9,1}-V_{D9,1}\ge0
\]
uses neither the long-tip refinement nor any reciprocal radius moment.
It applies at arbitrary facet count under the cited marked reductions.

The [checker](../../scripts/check_compact_wall_scale_difference.py)
prices these forms on the four [interpolation anchors](compact_circuit_interpolation.md)
and the additional strict point at \(D=1/200\). If the maximum of
the five values of \(S\) is negative, every convex combination of
these anchors on the coordinates other than the radius fails as well.
Restoring or changing the radius leaves the value unchanged. This covers
both the common-radius and variable-radius constructions, including
the piecewise interpolation through the strict point. The zero-deficit
anchors enter only as vectors on those coordinates.

This is a test of specific assignments. It does not change a frozen
model or exclude other assignments at the same mass and deficit.
The geometric premises and argument await independent author review.
