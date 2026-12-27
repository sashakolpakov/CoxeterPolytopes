# Sectional energies at a surviving nine-dimensional marked vertex

Write \(p\) for the marked farthest vertex, \(z\) for its centre scaled so that
\(-\langle z,p\rangle=1\), and \(E=1+\langle z,z\rangle\). The old wall
normals have Lorentz norm one. Write \(f_i=-\langle z,n_i\rangle\). Use
zero-based flow numbering. Remove \(S=(5,6,7,8)\) in \(D_9\) or
\(S=(3,4,5,7)\) in \(E_8+A_1\). The numbered four-node diagram in each
case is \(D_4\) with central node in its second position. Its intersection is
a compact Coxeter face through \(p\). The projected incident type is \(B_5\)
or \(F_4+A_1\), respectively. These uses of the face theorem and the
old-to-new wall restrictions are the ones checked by the
[projection audit](../../scripts/check_compact_energy_scope.py) and described
in the [geometric projection argument](compact_walls/projections.md).

Let \(u\) be the projection of \(z\) onto the positive definite span of the
removed normals. Then \(B=\langle u,u\rangle=f_S^\top G_{SS}^{-1} f_S\).
The inverse in the indicated ordering has rows \((2,2,1,1),(2,4,2,2),
(1,2,2,1),(1,2,1,2)\). The projected timelike vector \(z'=z-u\) has
\(-\langle z',p\rangle=1\), and its Lorentz functional on the face agrees with
that of \(z\). Its normalization therefore has the same farthest vertex \(p\).
The coefficients of \(u\) in the removed normals are nonpositive by inverse
positivity. Since other wall products with the removed normals are nonpositive,
subtracting \(u\) preserves strict interiority against each other wall.
The projected squared tangent radius is exactly
\[
    1+\langle z',z'\rangle=E-B.
\]
In the marked frame occupation this becomes the linear form consisting of its
energy minus the contraction of its height second moments with the displayed
inverse. Each off-diagonal entry of the symmetric moment contributes twice.
The [implementation](compact_nine_sectional.py) checks the inverse against
the two original Gram minors. Its local regression tests the projection formula
and strict interiority on the 70 four-wall subsets at each actual farthest
vertex of the stored eight-dimensional chamber.

The [full coverage receipt](../../results/compact_energy9single18_20261225.json)
replays the incident floor and its transitive prerequisites for each named
branch. The [opening selector](../../scripts/check_compact_first_openings.py)
replays the completed nine-dimensional ambient subregions. After this replay,
the possible first openings carry the following five-dimensional floors.

| Frame | First opening | Floor on the five-dimensional squared tangent radius |
| --- | --- | --- |
| \(D_9\) | disjoint | \(89/100\) |
| \(E_8+A_1\) | finite, labels through five | \(95/100\) |
| \(E_8+A_1\) | finite, six or seven | \(92/100\) |
| \(E_8+A_1\) | finite, eight | \(93/100\) |
| \(E_8+A_1\) | finite, nine or larger | \(95/100\) |
| \(E_8+A_1\) | disjoint | \(91/100\) |

For label five the mixed case has its own projected receipt and the ambient
pure case is excluded. The projected label-eight floor covers all singleton
parameters, with stronger projected floors confined to low parameters which
the ambient ledger already excludes. The finite tail is tested using the
symbolic upper label class of the registered wall catalogue. The local
regression tests the projection identity. The nine-dimensional floors depend
on the source arguments for the indicated incident receipts.

Let \(m_D,m_E\) denote the two frame masses and \(d_E\) the existing flow mass
of the singleton mask \(1\) with a disjoint first opposite in the second
frame. Integrating the bounds gives \((E-B)_D\ge .89m_D\) and
\((E-B)_E\ge .92m_E-.01d_E\). These two scalar inequalities use only existing
coordinates and remain valid for any mixtures of actual marked vertices.
