# Transverse squares and the two first end walls at \(D_9\)

Use the surviving [first-opening data](compact_d9_opening_rows.md) on
the same marked occurrence. Number the long tip one in the mathematics
and zero in arrays. The first opposite is pure and closes exactly the
first axis. The edge retained by \(S=D_8\) runs from \(p\) to the
vertex on \(w_1\). Every other opposite \(w_i\) contacts \(S\).
Indeed if its normal were perpendicular to \(S\), projecting a point
of its facet onto the Lorentz plane of this edge and normalizing would
remain in the closed chamber, by inverse positivity at \(S\) and
acuteness against all other walls. The projected point would still lie
on \(w_i\). The only walls outside \(S\) that touch the edge are its
two end walls \(n_1,w_1\), and \(w_i\) is distinct from both.

Write \(\ell_iw_i=t_ip-U_i-R_i\), \(R_i\perp U_i\),
\(r_i^2=1-t_i^2\) and \(B_{ij}=R_i\cdot U_j\). As before,
\(\ell_i^2=r_i^2+|R_i|^2\). Inside \(p^\perp\) the span of \(S\)
is perpendicular to \(U_1\). Thus the squared \(S\)-projection
\(K_i\) obeys, for \(\rho_i=U_i\cdot U_1\),

\[
       K_i\ell_i^2=1+|R_i|^2-(\rho_i+B_{i1})^2.
\]

The [retained-fork proof](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)
gives \(K_i\ge\varphi^2\), \(\varphi=(1+\sqrt5)/2\),
for every such wall. Consequently

\[
  |R_i|^2\le\varphi t_i^2-1-(\rho_i+B_{i1})^2/\varphi.
\]

In the [moment rows](compact_d9_retained.py) the last square is bounded
below by its supporting lines in the nonnegative variable \(B_{i1}\).
Dropping it down to \(\rho_i^2\) gives
\(t_i^2\ge(1+\rho_i^2/\varphi)/\varphi\),
\(\ell_i^2\le(\varphi-1-\rho_i^2/\varphi)t_i^2\),
and the corresponding lower bound on
\(z_i=t_i/\sqrt{t_i^2+\ell_i^2}\).

## Contacts with both end walls

For any \(i>1\), set \(a=-w_i\cdot n_1\), \(b=-w_i\cdot w_1\).
Using the purity of \(w_1\), its norm in axial units
\(r_1=y_1/\sqrt2\) and \(n_1=\sqrt2 U_1-U_2\) yields

\[
   r_1\ell_i b=t_1t_i-\rho_i-B_{i1},\qquad
   \ell_i a=\sqrt2 B_{i1}-B_{i2},
\]

where \(B_{ii}=0\). Both contacts are nonnegative. If both vanish,
\(w_i\) is the second opposite. To prove this, the common perpendicular
of the ultraparallel unit walls \(n_1,w_1\) has its two endpoints
inside the chamber. Indeed, with \(c=-n_1\cdot w_1>1\), the positive
combinations \((w_1+c n_1)/\sqrt{c^2-1}\) and
\((n_1+c w_1)/\sqrt{c^2-1}\) satisfy every wall inequality, including
their respective zero incidence; the vectors are future timelike by
pairing with a strict interior point. Both are perpendicular to
\(D_7=\{n_3,\ldots,n_9\}\). If \(w_i\) is orthogonal to both end
walls, the first endpoint lies on \(D_7,n_1,w_i\), at the end of
the original edge releasing \(n_2\). It cannot be \(p\) because
\(w_i\) is an opposite. Simplicity and the physical edge then give
\(w_i=w_2\).

The [second-wall mask](compact_d9_opening_rows.md#second-wall-masks)
excludes this equality for \(i\ge4\), and counts possible ties at
\(i=3\) in the existing distinctness marginal. At a nontie
\(a+b\ge1/2\). Since \(7/(8\sqrt2)\le r_1\le1/\sqrt2\),

\[
 t_1t_i-\rho_i-B_{i2}/\sqrt2
  =r_1\ell_i b+\ell_i a/\sqrt2\ge 7\ell_i/(16\sqrt2).
\]

At a possible tie the left side is nonnegative. The loss on the
right is at most \(7/(16\sqrt2)\) since the retained projection bound
gave \(\ell_i\le1\). The integrated inequality therefore needs only
the mass of that tie as correction.

## All spherical replacement types

At every axis use the [complete spherical extension argument](compact_e8_opening_rows.md#the-complete-extension-at-each-axis)
with retaining diagram \(D_9-i\) and no separate singleton. For
axis two the known orthogonality to \(n_1\) removes its isolated
node from this test. Then the full remaining diagram is \(D_7\),
and adding one node can give the isolated extension, \(D_8\), or
\(E_8\). The maximum inverse diagonal of the entering node is 8,
so in particular \(|R_2|^2\le7r_2^2\).

At the other axes the schema takes every possible distinguished node
in every connected finite diagram of ranks three through nine. The
deletion must have only simple bonds and its components must fit the
retaining multiset. Rank-one and arbitrary dihedral extensions are
handled separately. For a dihedral attached to an isolated old node
\(j\), its transverse vector is \(a n_j\) with
\(a=d_j B_{ij}\le2/d_i\), since the deleted node meets it by a
simple bond. The same norm, scale and directional comparisons therefore
hold with the foreign-singleton term absent. Only necessary conditions
are summed. No upper label cutoff or restriction on the 26 feature
prices is used.

The example control runs this spherical replacement test without a
foreign singleton on all eight axes at both actual marked \(E_8\)
vertices. On the physical edge retaining \(D_7\) with pure opposite
it checks the projection identity independently from the wall Gram and
edge lengths, using the [rank-seven example cost](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)
\(2\cos^2(\pi/5)=(3+\sqrt5)/4\).
