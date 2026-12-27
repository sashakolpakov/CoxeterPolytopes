# Counting the faces with their actual squared heights

Work with a compact Coxeter chamber of dimension nine or ten and
the one fixed interior centre of the [angular LP](compact_angular_model.md).
All sums below use the same normalization and scale as that LP.
No upper bound on the number of facets, on a dihedral label or on
a distance is needed.

The quantity needed in the polygon inequalities is the sum of the
squared projection heights, once per polygon. The ordinary face
counts in the [face identities](compact_angular_links.md) cannot
simply be multiplied by the mean squared height. Instead apply
those identities **inside each face** and give every term for
that face the same nonnegative weight.

## What weight to use

Let \(J\) be a set of meeting walls. Its face \(P_J\) has
dimension \(m=n-|J|\). Use the [walk weight](compact_angular_walks.md)
\(w_J\), with \(w_\varnothing=\delta\). The crucial identity is
\[
       \sum_{J:\,P_J\supseteq E} w_J=Z_E^2
\]
for each nonempty face \(E\). In particular it holds at vertices,
where \(Z_p^2=H_p^2\). Let \(S_{m,k}\) be the sum of
\(w_J f_k(P_J)\) over all \(J\) of this dimension, including
\(k=m\). Define \(V_m=S_{m,0}\). Counting at a vertex gives
\[
   \sum_m V_m=\sum_p H_p^2,\quad
   \sum_m m V_m=2\sum_e Z_e^2,\quad
   \sum_m\binom m2 V_m=\sum_Q f_0(Q) Z_Q^2.
\]
Here \(e\) ranges over edges and \(Q\) over polygons.

The empty support uses the ordinary counts already multiplied by
\(\delta\). Every other positive support is connected in a single
component at each incident vertex. Thus the contributions to
\(V_m\) are linear in the old wall products, using the coefficient
enclosures of the walk calculation. In the dihedral pool use the
energy \(e\) and squared direction heights \(X_1^2,X_2^2\).
Their two singleton weights sum to \(2e-X_1^2-X_2^2\), since
deleting direction \(i\) leaves energy \(e-X_i^2\). The pair
has the remaining weight \(X_1^2+X_2^2-e\). These identities
apply even when labels vary across the pool.

## A simple polytope at each support

For \(m\ge3\), use the full set of restricted group partitions at
vertices of \(P_J\). To apply the face identities to its
\(d\)-faces, sum their face vectors with weight \(w_J\). The
entry at \(k\) is
\[
        \binom{m-k}{d-k} S_{m,k}.
\]
Indeed each \(k\)-face belongs to this many \(d\)-faces in
the simple polytope \(P_J\). Binomial inversion gives their
total \(h\)-vector. Now use the same product counts and
inequalities on \(g\) as in the ordinary face calculation.
The restrictions of the groups and the bound of four on the
dimension of a missing face apply to every subface. This step
uses only simplicity and those two restrictions.

Let \(T_m,U_m\) count triangles and quadrilaterals in \(P_J\)
with the same weight. In dimension two the partition \((2)\)
occurs exactly on the three vertices of a triangle. In every
dimension \(m\ge2\),
\[
  0\le S_{m,2}-T_m-U_m,\qquad
  5 S_{m,2}\le \binom m2 V_m+2T_m+U_m.
\]
Summing \(T_m,U_m\) gives precisely the old triangle and
quadrilateral observations. The total \(\sum_m S_{m,2}\)
is the sum of \(Z_Q^2\) once per polygon. It covers all the
angular lower bounds from the parent, since angles about the
projected centre sum to one full turn. The total with triangles
and quadrilaterals subtracted covers the corresponding sum on
longer polygons separately.

## Which groups survive the restriction

At a vertex of \(P_J\), count original groups of size \(a\)
with exactly \(t>0\) directions left inside \(P_J\). Write
\(N_{m,a,t}\) for the count with weight \(w_J\).
Summing over \(a\) gives the multiplicity of \(t\) in the
restricted partition. Exactly \(n-m\) directions have been
removed. Therefore \(a-t\le n-m\) for any surviving group,
\(\sum_{a,t}(a-t)N_{m,a,t}\le(n-m)V_m\), and for each \(k>0\)
the total on \(a-t\ge k\) is at most
\(\lfloor(n-m)/k\rfloor V_m\).

There is a second count using the original
[simplex weights](compact_angular_groups.md). A group of size
\(a\) has \(a+1\) side walls \(S\). The variable \(w_B\)
for \(B\subsetneq S\) counts supports that visit exactly those
sides. Such a support occurs at precisely the vertices missing
a side outside \(B\). At each of these \(a+1-|B|\) vertices,
\(a-|B|\) directions survive. Hence
\[
    \sum_m N_{m,a,t}=(t+1)
       \sum_{\text{groups of size }a}
       \ \sum_{B\subset S,\ |B|=a-t} w_B .
\]
This identity ties each size class to the same simplex observations
used in the length constraints. It holds before any averaging.

The [implementation](compact_angular_weighted.py) uses one copy of
the face identities per dimension. Its control in dimension eight
inverts the projected squared heights on the complete face poset,
independently of the walk coefficient bounds. This is a proposed
extension pending geometric review.
