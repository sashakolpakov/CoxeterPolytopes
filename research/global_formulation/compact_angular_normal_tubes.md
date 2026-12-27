# Disjoint normal sectors at exceptional faces

These [proposed rows](compact_angular_normal_tubes.py) use the
[even-face volumes](compact_angular_divergence.md) and the
[ordinary counts](compact_angular_face_series.md) on one compact
hyperbolic Coxeter chamber \(P\) in dimension nine or ten. The same
proof applies to the dimension-eight control. The incenter, common
scale, parent measurements and 26 free feature prices are unchanged.
There are no new variables and no bounds on the labels, distances
or number of walls. The proof awaits independent review.

Let \(P_S\) be the face on incident walls \(S\). Suppose \(X=P_S\)
has even dimension \(m\) and \(G=P_{S\cup U}\) is a ridge of \(X\),
where \(U\) is a connected spherical component of type \(H_4,F_4\)
or \(E_8\). Thus \(U-S\) consists of two nodes \(i,j\). We will
give each such incidence a positive volume inside \(X\). Whenever
the chosen components \(U\) at a fixed \(X\) share a wall pairwise,
these volumes have disjoint interiors. The argument only uses the
original Coxeter walls. It applies even when \(X\) itself has other
dihedral angles.

## Uniform distance from other walls

Write \(\varphi=(1+\sqrt5)/2\). For \(U\) as above define \(R_U>0\)
by
\[
 \sinh^2 R_U=\begin{cases}
      \varphi& U=H_4,F_4,\\
      1& U=E_8 .
 \end{cases}
\]
Thus \(\cosh R_U\) is \(\varphi\) or \(\sqrt2\).
Use unit outward normals and let \(C_U\) be the inverse of their
Gram on \(U\). Every wall \(h\) outside \(U\) has nonnegative
contacts \(u_i=-h\cdot n_i\) with these normals. If \(u\ne0\),
then
\[
                    b=u^\top C_U u\ \ge\ 1+\sinh^2 R_U .       \tag{1}
\]
The inverse entries are nonnegative by the geometric series in
the nonnegative contact matrix. A positive contact is at least
\(1/2\). We use the [compactness obstruction](compact_angular_contact_floor.md#contact-signs)
to a principal Gram block with a positive null vector. Indeed its
positive combination of normals would be future null, nonzero by
its product with an interior point, and satisfy every original
inequality. The segment from the interior point towards that ray
would contradict compactness.

* In \(H_4\) the smallest diagonal of \(C_U\) is \(6+2\sqrt5\)
  at the terminal node opposite the five. All others exceed 12.
  In path order from the five end the diagonal entries are
  \(1/2,3/4,1-a,3/4-a\) divided by \(1/2-3a/4\), with
  \(a=\cos^2(\pi/5)=(3+\sqrt5)/8\). These are the principal
  cofactors divided by the determinant. A single contact costs
  at least \((6+2\sqrt5)/4=1+\varphi\).
* For \(F_4\), in path order, the diagonals are \(4,12,12,4\).
  The smallest off-diagonal entry is \(2\sqrt2\), between the
  ends, and the entry from an end to its neighbor is 6. For
  example the determinant is \(1/16\), and the inverse entry
  \(i<j\) is the product of contacts on the intervening path
  times the two determinants strictly outside that path divided
  by \(1/16\), by cofactor expansion. A contact at an interior
  node costs at least 3. Two contacts cost at least \(2+\sqrt2\).
  For a sole terminal contact of label three we would have \(b=1\)
  and a positive null vector \((C_Uu,1)\). A sole terminal contact
  of label four gives an affine path with bonds \(4,3,4\) on the
  new node and the first three nodes from that end. Its null vector
  is \((1,\sqrt2,\sqrt2,1)\). Thus a sole terminal contact has
  magnitude at least \(\cos(\pi/5)\), giving \(b\ge1+\varphi\).
* In \(E_8\) the diagonal is 60 at the center, then
  \(40,24,12,4\), \(28,8\), and \(16\) on the three arms,
  reading outwards. Eliminating the arms of lengths \(l=4,2,1\)
  gives the central pivot \(1-\sum_l l/(2(l+1))=1/60\).
  Block inversion gives \(2k(l+1-k)/(l+1)+60(1-k/(l+1))^2\)
  at position \(k\) of an arm. The only possibility below 2
  for \(b\) is a single simple contact at diagonal 4, giving the
  excluded positive null vector.

The projection \(h+\sum_i(C_Uu)_i n_i\) to the perpendicular
space of the normals in \(U\) has square \(1-b<0\) and is
future pointing by its inner product with an interior point.
At every unit \(x\in P_U\), the reversed Lorentz Cauchy inequality
therefore gives \(-x\cdot h\ge\sqrt{b-1}\).
For any unit \(v\) in the span of \(U\), ordinary Cauchy gives
\(v\cdot h\le\sqrt b\). Consequently
\[
          (x\cosh t+v\sinh t)\cdot h\le0,\qquad 0\le t\le R_U,
\]
since \(\tanh R_U\le\sqrt{(b-1)/b}\). If \(u=0\) the inequality
holds because \(v\cdot h=0\). This verifies all outside walls,
including those disjoint from the entire face.

## Why the sectors do not intersect

For distinct exceptional wall sets \(U,V\) sharing a node we claim
\[
                       d(P_U,P_V)\ge R_U+R_V .                  \tag{2}
\]
Neither contains the other, since none admits a larger connected
spherical extension. Choose a node \(h\in V-U\) with a bond to the
common part, possible by connectedness. For \(x\in P_U\) put
\(f_l=-x\cdot n_l\ge0\) on \(V\). Projection onto the perpendicular
space of \(V\) gives the distance to the whole supporting plane
of \(P_V\), hence
\[
         \sinh^2 d(x,P_V)\ \ge\ f^\top C_V f
                \ge (C_V)_{hh} f_h^2
                \ge (C_V)_{hh}\sinh^2 R_U.                      \tag{3}
\]
In fact the perpendicular projection has negative square
\(-1-f^\top C_V f\), and its normalization is the closest point
of that plane. We can apply (3) at either end of the comparison.

For two rank-four types we need \(4\varphi(1+\varphi)\).
If \(V=H_4\), (3) gives this since \(6+2\sqrt5=4(1+\varphi)\).
For \(U,V\) both of type \(F_4\), any interior node available
as \(h\) on either side gives \(12\varphi\), which suffices.
Otherwise both central nodes on each path are shared. Indeed
any component outside the common part must attach to that part
through an end node, and a path end so attached has no further
neighbor on its path. The two central pairs coincide because
they are the unique double bond. Pick a new end \(h\) attached
to the central node \(l\). At \(l\) there are two simple leaves
\(h\) and the old end \(a\), and a double bond to the other
central node. The leaves must have a bond between them, since
otherwise the three squared contacts at the center sum to one
and the star has a positive null vector. The other two possible
leaf-to-leaf contacts vanish by the two \(F_4\) diagrams.
Thus \(b\ge(12+4+2\cdot6)/4=7\) in (1) for \(h\) against \(U\).
Using \(f_h^2\ge6\) gives at least \(24\) in (3).

For two \(E_8\)'s we need 8. An available diagonal at least 8
settles this. Otherwise the only node of \(V-U\) is the tip
with diagonal 4, by the same leaf argument. Likewise for \(U-V\).
The common diagram is \(E_7\). In both extensions the new node
attaches to the tip of its unique arm of length three. This
neighbor has diagonal 12 in \(U\), so \(b\ge3\) and (3) gives
\(4(3-1)=8\).

For \(U=E_8\) and \(V\) of rank four we need
\((\sqrt{2\varphi}+\varphi)^2<12\), using
\(\varphi<13/8\) and \(\sqrt{2\varphi}<181/100\).
An available node in \(V-U\) with diagonal at least 12 suffices.
Otherwise \(V-U\) consists only of terminals with smaller diagonal.
The common part would still contain the four or five bond,
impossible in \(E_8\). This proves (2).

For this mixed pair (2) holds even if \(U,V\) are disjoint.
Write \(-B\) for the rectangular block of their mutual products.
The Gram matrix of the twelve normals is singular since the
ambient dimension is at most eleven. Block elimination gives
\(\det(I-C_U B C_V B^\top)=0\). In particular \(B\ne0\).
If \(B\) has rank one, this determinant is one minus the trace
of the product. The trace is at least
\(4\cdot4\cdot(1/2)^2=4\) by entrywise nonnegativity and one
positive contact, a contradiction. Thus at least two nodes of
\(E_8\) have contacts with \(V\). One has diagonal at least 8.
Apply (3) with the roles reversed to get \(8\varphi>12\).

## Integrating the normal directions

At a ridge \(G\) as above take the inward unit duals of the
two released nodes in \(U\). Denote their angle by
\[
 \theta_{ij}=\arccos\frac{(C_U)_{ij}}
                       {\sqrt{(C_U)_{ii}(C_U)_{jj}}}.
\]
The remaining components of \(S\cup U\) are perpendicular to \(U\).
Thus the directions of the arc from one dual to the other are
perpendicular to \(S\) and point into all the half-spaces of \(U\).
For \(x\in G\), \(v\) on this arc and \(0<t<R_U\), the point
\(x\cosh t+v\sinh t\) therefore belongs to \(X\) by (1).
Its perpendicular and parallel components relative to the span
of \(U\) recover \(x,t,v\) uniquely. Differentiation in \(x\),
angle and radius gives mutually orthogonal directions, with
length factors \(\cosh t,\sinh t,1\). The sector has volume
\[
     \theta_{ij}\operatorname{vol}_{m-2}(G)
     \int_0^{R_U}\sinh t\,\cosh^{m-2}t\,dt
      =\theta_{ij}\frac{\cosh^{m-1}R_U-1}{m-1}
                       \operatorname{vol}_{m-2}(G).
\]
For \(m=2\) use volume one at a vertex. At fixed physical \(S\)
and \(U\) the ridge and the two released nodes are unique.
Sectors satisfying (2) have disjoint interiors by the triangle
inequality.

Use the existing volume normalization \(2\gamma/\omega_m\)
where \(\omega_m\) is the area of the unit \(m\)-sphere and
\(\gamma\) is the common ordinary count multiplier. Write \(V(X)\)
for the resulting volume. Since
\(\omega_m/\omega_{m-2}=2\pi/(m-1)\), the inequality at \(X\) is
\[
       V(X)\ge\sum_G \frac{\theta_{ij}}{2\pi}
                     (\cosh^{m-1}R_U-1)V(G).                    \tag{4}
\]
The sum uses any family satisfying (2) pairwise.
At \(m=2\), \(V(G)=\gamma\) since \(\omega_0=2\).
The [angular enclosures](compact_angular_dual.md) give an upper
bound \(h\) on the cosine. The code uses a lower bound on
\(\arctan\sqrt{(1-h)/(1+h)}\) divided by an upper bound on \(\pi\),
and rounds the resulting whole coefficient down to \(10^{-12}\).

## Radial energy in the same sectors

The same calculation works with the nonnegative density
\(1-\eta_X\) of the [radial moments](compact_angular_radial_flux.md).
Write \(V,E,J\) for the normalized integrals of \(1,\eta,\eta^2\).
At \(y\in G\) let \(H(y)=-z\cdot y\), \(e=\eta_G(y)\),
\(d=e-\eta_X(y)\) and \(a=z\cdot v/H(y)\). The squared norm
of the projection of \(z/H(y)\) to the normal two-plane of
\(G\) in \(X\) is \(d\), by orthogonal decomposition. Hence
\(0\le a\le\sqrt d\). The lower bound follows since each
inward dual is a nonpositive combination of original normals.
For \(x=y\cosh t+v\sinh t\) and \(\tau=\tanh t\) we have
\[
 \eta_X(x)=\frac{(e-d)(1-\tau^2)}{(1-a\tau)^2}.
\]
Subtract this from \(e(1-\tau^2)/(1-e\tau^2)\). The result is
\[
 \frac{1-\tau^2}{(1-a\tau)^2}
 \left(d-a^2+\frac{(a-e\tau)^2}{1-e\tau^2}\right)
 \ \ge\ (1-\tau^2)(d-2ae\tau+e^2\tau^2).
\]
The angular average of \(a\) is at most
\(L\sqrt d\), where \(L=2\sin(\theta/2)/\theta\) is the
length of the mean unit direction on the arc of angle \(\theta\).
Completing the square in \(\sqrt d\) gives
\[
 \operatorname{avg}_v(1-\eta_X(x))\ \ge\
 (1-e)+e(1-e)\tau^2+(1-L^2)e^2\tau^2(1-\tau^2).
\]
Here the first two terms bound \((1-e)/(1-e\tau^2)\) from below.

Let \(c=\cosh R_U\), \(I_k=(m-1)(c^k-1)/k\), and take
\(A=I_{m-1}, B=I_{m-3}, D=I_{m-5}\). With \(w=\cosh t\)
the radial measure in (4) is \((m-1)w^{m-2}\,dw\), and
\(\tau^2=1-w^{-2}\). Consequently the row with left side
\(V(X)-E(X)\) uses the following contribution of each \(G\).
\[
 \frac{\theta}{2\pi}\left[
   A(V(G)-E(G))+(A-B)(E(G)-J(G))+(1-L^2)(B-D)J(G)\right].
\]
At \(m=2\), \(V(G)=E(G)=J(G)=\gamma\). All three coefficients
are integrals of nonnegative functions, so a lower bound on
\(c\) suffices even for negative exponents. The alternating
cosine series gives \(1-L^2\ge\theta^2/12-\theta^4/360\),
an increasing lower bound for \(0\le\theta\le\pi/2\).
Round the three coefficients down separately as in (4).

## Combining the measurements

At a fixed \(X=P_S\), let \(N\) be the multiset of components
of \(S\), including singletons. Each choice \(U\) uses a
submultiset \(A\) of these components, namely the branches
of \(U-\{i,j\}\). They are whole components of \(S\) by the
orthogonality of the other components of \(S\cup U\).
If \(A+B\) exceeds \(N\) in any multiplicity, any two choices
with these branch lists must share a physical node. Test also
\(A=B\) for distinct choices with identical lists.

* If all lists intersect pairwise by this test, use them all.
  For example this always holds at rank two or three, since
  each list uses at least two nodes.
* Otherwise mark one physical component of type \(D\) in \(S\).
  Keep all choices containing that component. Averaging over
  the \(N_D\) possible marks gives the fraction \(A_D/N_D\)
  of each choice. If all lists with \(A_D>0\) already pass
  the pairwise test, keep them all at full weight instead.
  In either case, include at full weight every list that must
  intersect every possible list, counting a choice only once.
* Include every choice with six surviving nodes in each family.
  Two such choices intersect since \(6+6>8\), and separation
  from a rank-four component always holds by the mixed case.

This gives a coefficient depending only on the retaining types
and the deletion. Sum (4) over \(X\) of one type. To collect its
right side, start at each type of \(G\), taking every occurrence
of an exceptional component and every unordered pair of its
nodes. Each such deletion determines exactly one \(X\) containing
that \(G\). Equal components and symmetric node pairs therefore
contribute with full multiplicity. Any dihedral label at least
six occurs as a separate component and is untouched by these
deletions. Apply (4) first with one common assignment of
[tags to actual bonds](compact_angular_divergence.md#unbounded-dihedral-labels),
then average. An overcount of possible branch lists can only
limit the family selected by the intersection test.

Use the existing columns \(\mathrm{div\_volume}\) indexed by
dimension and the sorted nonsingleton types, with the number of
singletons determined by rank. For dimension zero the exact
count by retaining type is the top coefficient of the ordinary
[face series](compact_angular_face_series.md). No products of LP
columns occur. The dimension-eight control computes the volumes
from the unshifted angle sums on all actual faces, recovers the
vertex moments and checks each resulting rational row. For
\(E,J\) the check uses the auxiliary ball mixture of the radial
moment test at the actual volume. It does not evaluate these
two integrals on the example. The control also
checks (1) in the exact quadratic field at the exceptional supports
present in the example. This control does not verify absent types
or establish a new dimension bound.
