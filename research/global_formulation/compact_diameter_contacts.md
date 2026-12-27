# Contacts with both frames of a compact diameter

Choose the two ends \(p,q\) of the same diameter used by the [full joint model](compact_diameter_pair.md).
Normalize wall normals to square one and put \(r=1/\cosh d(p,q)>0\).
For an incident wall \(n_i\) at \(p\), write \(f_i=-r\,q\cdot n_i\).
Number the nine walls \(e_j\) at \(q\) in the original frame order, and put
\(Z_{ij}=-r\,n_i\cdot e_j\). The distinguished axis \(d\) is the long tip
at \(D_9\) (index zero) or the singleton at \(E_8+A_1\) (index eight).
Give \(e_d\) weight \(a_d=4/5\) and each other wall weight \(a_j=1\).
Every oriented pair and each of its nine walls satisfy

\[
    \sum_j a_j\,\mathbb E[f_i Z_{ij}]
           -\tfrac45\mathbb E[f_i r]\ \geq\ 0 .
\]

Here expectations are taken with the original pair mass, including zero
mass on unused pairs. In the reversed orientation replace \(f\) by \(g\)
and transpose \(Z\). Both signs and both factors use the fixed diameter
observation. Thus the rows hold under finite averaging and passage to a
near-diameter limit as in the parent. Reversal averaging identifies the
two mixed cells. Both axis roles remain in that cell, and the two equally
typed cells each retain their two oriented copies.

## Lower bound on contacts

Let \(S\) be the eight retained walls after deleting \(e_d\). At \(D_9\)
they form \(D_8\), and at \(E_8+A_1\) they form \(E_8\).
If \(n_i\) is incident at \(q\), then \(f_i=0\) and the required
inequality is equality. Otherwise put \(\beta_j=-n_i\cdot e_j\geq0\).

If all contacts with \(S\) vanish, project any finite point of the
facet \(n_i\) orthogonal to the span of \(S\). The projection takes
the form \(x+\sum_{s\in S}c_s e_s\), \(c_s\geq0\), by inverse
positivity of its spherical Gram matrix. Its square is negative,
its time orientation is future, and it satisfies every wall inequality
by acuteness. Normalizing therefore gives a point on the physical
edge cut out by \(S\), still on \(n_i\). By simplicity only the two
end walls outside \(S\) touch this edge. The wall \(n_i\) is the one
opposite \(e_d\). At \(D_9\) that wall is disjoint from the long tip
by the inherited [first-opening exclusion](compact_d9_opening_rows.md).
At \(E_8+A_1\) it is the [pure singleton mate](compact_e8_opening_rows.md)
with contact \(\cosh L>1\). Thus \(a_d\beta_d>4/5\).

If at least two contacts with \(S\) are positive, each is at least
\(1/2\) and their sum exceeds \(4/5\). Suppose exactly one is positive.
At \(D_9\), the transverse wall distinct from the two end walls has
projection square \(K>1\) by the [retained-edge calculation](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9).
Its extension of \(D_8\) is therefore nonspherical. At \(E_8+A_1\),
no properly extending connected simply laced diagram is spherical.
A sole simple contact in either case would yield a connected nonspherical
simply laced diagram containing an affine subdiagram. Its positive null
combination of walls would give an ideal point of the chamber, contrary
to compactness.

A sole four-bond anywhere yields an induced affine fork. Take the path in
the retained tree from the contact to the trivalent hub, the first node
of each of two other arms, and the outside wall. When the contact is at
the hub, choose any two arms. In the induced unit Gram take coefficient
\(1/\sqrt2\) on the outside wall, \(1\) along the path, and \(1/2\)
on each leaf. Multiplication gives zero at every node. This excludes
label four by the same compactness argument. Every remaining sole contact
has magnitude at least \(\cos(\pi/5)=(1+\sqrt5)/4>4/5\), including
the disjoint case. The source-bound [fork and wall arguments](compact_walls/joint_returns.md#testing-the-contact-with-an-exterior-wall)
allow every finite label and every disjoint wall.

These cases prove \(\sum_j a_j\beta_j\geq4/5\) for every nonincident
facet. Multiplication by \(r f_i\geq0\) gives the claimed moment row.

## An affine function vanishing on every shared wall

Write \(B\) for the original unit Gram at the remote endpoint and set
\(b=B^{-1}{\bf1}\). Each component is positive by inverse positivity
and the positive diagonal. Define
\[
   P_i=r+\sum_j b_j Z_{ij},\qquad G_i=\sum_j a_j Z_{ij}-(4/5)r .
\]
For a shared wall \(n_i=e_t\), one has \(Z_{ij}=-r B_{tj}\) even on
the diagonal \(j=t\), so \(P_i=r(1-(Bb)_t)=0\). Otherwise all
\(Z_{ij}\geq0\), so \(P_i\geq r>0\). In that case \(G_i\geq0\)
by the contact estimate. Consequently both
\[
       \mathbb E[P_iG_i]\geq0,\qquad
       \mathbb E[P_i Z_{ij}]\geq0\quad(0\le j<9)
\]
hold for every wall. The second comparison allows the negative signed
coordinate of each shared wall because its multiplier vanishes there.
Upon reversal the Gram used to construct \(b\) is that of the *new*
remote endpoint. The [model module](compact_diameter_contacts.py)
checks the rational identity \(Bb={\bf1}\) for both types and reads
each entry directly from the original order-101 moment block. Its
54 height rows, 54 rows weighted by \(P_i\), and 486 individual
contact rows use existing coordinates. Every parent equation and
cone remains literal.

## Controls and scope of a cut

The eight-dimensional compact chamber supplies actual oriented diameter
observations \(32,33\) and \(33,32\). Their frames share seven walls.
The two unshared walls have mutual contact greater than one. On these
observations the displayed formula therefore gives one strict value
and seven zeros in each direction for every location of the discounted
coefficient. The control checks the two multipliers and every signed
coordinate against the corresponding factored physical quantity, with
the eight-dimensional remote Gram in each orientation. This gives
1,280 measured comparisons. The example has a different dimension and these checks
assert the measured inequalities only at this diameter. Separately the
control verifies the positive null vector above for all eight retained
nodes of each target frame.

For the registered parent point the D9 joint block used the product
completion with a residual Gram term. If \(h_j,H_{ii}\) are its
first and diagonal second height moments, \(E\) is its energy, and
\(a=\mathbb E[r]\), its signed row value also equals
\[
        H_{ii}\,\Big(\sum_j a_j h_j\Big)/E-(4/5)a h_i .
\]
The registration checks the old point on every original cone and equation,
compares the two exact evaluations for each axis, and prints and saves
the signed height-row value at zero-based axis six. The other evaluations
are independently reconstructed using the saved product completion
\(\mathbb E[r Z_{ij}]=a h_i h_j/E\) and
\(\mathbb E[Z_{ij}Z_{ik}]=H_{ii}H_{jk}/E^2+(1-E)L_{ii}L_{jk}/8\),
where \(L=B-H/E\) in the pure \(D_9,D_9\) frame. The two cells with
an \(E_8+A_1\) endpoint have zero mass in this particular candidate.
A negative value eliminates this
particular parent point. A theorem excluding dimension nine would require
an original infeasibility proof and review of the geometric inputs.
