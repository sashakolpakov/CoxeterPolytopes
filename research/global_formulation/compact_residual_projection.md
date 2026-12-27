# One diameter vector and the possible wall directions

Use every [parent observation](compact_wall_scale_model.md) of a compact
nine-dimensional chamber under the same marked reductions. Take the
[same diameter pair](compact_diameter_pair.md) in both orientations with
weight one half each. At the first endpoint \(p\), put
\(r=\operatorname{sech}\Delta,\ x=p-rq,\ f_j=x\cdot n_j\).
The original frame heights have products \(f_jf_k\), and
\(|x|^2=1-r^2\). The [two-frame bound](compact_circuit_pair_results.md)
gives \(r^2<k=2/375\). For each frame impose
\(\mathrm{energy}\ge(1-k)\mathrm{mass}\), and impose \(t\ge1/k\)
on the original squared radius. These closed inequalities contain the
strict physical range. This model carries no separate mean reciprocal
cosine or inverse first moment. It requires no completion of those moments.

## One projection rule

For each axis of each connected diagram write the actual closing wall as
\(\ell W=\tanh L\,p-U_i-R_i\) with positive unit dual \(U_i\) and
\(R_i\perp U_i\). Keep \(x\) fixed for all edges. With \(C\) the inverse
unit Gram in component order let
\[
 D=C-C_{\cdot i}C_{i\cdot}/C_{ii}.
\]
Its retained part is the inverse Gram after deletion of \(i\). The
[spherical pivot](compact_axis_residual_budget.md) allows a contact
only at a retained \(j\) with \(D_{jj}<4\). Use all such columns \(J\),
with the following refinements in zero-based component numbering.

* At \(D_9\) the first edge is [pure](compact_d9_opening_rows.md).
  On edge 1 the old first normal stays perpendicular and the
  [fork exclusion](compact_fork_pair.md) leaves only column 2.
* At the exceptional long tip 4 the [retained \(E_7\)](compact_e8_opening_rows.md)
  permits only column 3.

The retained coefficients of \(R_i\) equal \(D_{\cdot J}\ell\beta_J\)
for the contact vector \(\beta\). Thus \(R_i\) lies in the span of the
corresponding retained duals, including also the singleton direction
in the exceptional frame. Write \(P\) for orthogonal projection onto
that span. Its squared projected length on \(x\) is
\[
 |Px|^2=f^\top D_{\cdot J}(D_{JJ})^{-1}D_{J\cdot}f
       +{\bf1}_{E_8} f_{\rm singleton}^2
\]
where the first term uses the connected component only. The new block is
\[
 \int\begin{pmatrix}|Px|^2&x\cdot R_i\\x\cdot R_i&|R_i|^2\end{pmatrix}
 \succeq0.
\]
Indeed \(x\cdot R_i=Px\cdot R_i\). The other two entries already occur as
the centre-transverse and diagonal normal products. The first entry uses
the [same height squares](compact_nine_traces.md) and the original flow
permutation, including reversal of indices 0 through 4 at \(E_8\).
This gives sixteen two-by-two blocks after omitting the identically
zero first fork residual. No independence between directions is used.

## Three individual edges

Use the [two comparisons](compact_wall_scale_results.md#what-survives-a-change-in-the-mean-scales)
on the second fork edge and the exceptional long tip. They involve no
mean wall scales. On the second fork edge put \(h=\operatorname{sech}L\).
By the [full second opening classification](compact_d9_second_disjoint_gap.md)
and fork exclusion, \(R=0\) or \(R=h e_3\) in one-based stem coordinates.
Write \(B_j\) for the [tilted left marginal](compact_d9_tilted_second_support.md)
of pair \((1,3)\) in stored indexing. Its entries 0, 2 and 3 integrate
\(1,h,1-h^2\) on the second event. With \(H_j=\int R\cdot U_j\) in
zero-based indexing, the prefix and leaf duals give
\[
 \int |R|^2=B_0-B_3,\qquad 2H_3=3H_7=3H_8=B_2 .
\]
Also \(e_3=\sqrt3 U_2-\sqrt2 U_1\). The next residual \(R_2\) is
orthogonal to \(U_2\) and has nonnegative product with \(U_1\) by
inverse positivity. Hence the normal product \(\int R\cdot R_2\le0\).

At the exceptional middle tip 6 every exterior wall touching the component
has a [contact at least \(1/\sqrt2\)](compact_walls/joint_returns.md).
The retained [\(D_7\)](compact_e8_tip_residual_ratio.md#middle-tip)
admits only simple attachments. Thus the contact \(\gamma\) at 6 is
at least \(1/\sqrt2\). With \(H=R_6\cdot U_5\ge0\) use the sole
neighbor 5 in the old normal basis. The inverse diagonals at 6 and 5
are 8 and 28, respectively. Consequently
\[
 \ell\gamma=1/\sqrt8-\sqrt{28}\,H/2,\qquad
 \ell^2\le\ell/2\le1/4-\sqrt{7/2}\,H .
\]
Integrate with the smaller coefficient \(187/100\), replacing \(\ell^2\)
by \(1-\tanh^2 L+|R_6|^2\). This covers disjoint contacts as well.

All absent types contribute zero. All other component schemas, wall
identifications, incidence marginals, cone constraints, rank conditions
and 26 free potentials are inherited without restriction. The
[generator](compact_residual_projection.py) checks rational projection
identities, all allowed columns, branch constants and the inherited
eight-dimensional normalization. Independent author review is pending.
