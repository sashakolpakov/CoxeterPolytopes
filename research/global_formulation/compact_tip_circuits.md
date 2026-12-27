# Simultaneous circuits at a diameter endpoint in dimension nine

These are necessary conditions for compact chambers of any facet count,
conditional on the [marked endpoint reductions](compact_surviving_openings.md)
and the [radius bound for Coxeter seven-faces](compact_d9_second_bond_gap.md).
Independent author review remains open. No new optimization or change to
the published bounds is used here.

For the actual diameter pair put \(r=\operatorname{sech}\Delta\),
\(H=rq-p\), \(F(Y)=-rq\cdot Y\), and let \(d_i\) be the unit inward edge
tangents at \(p\). Then \(\|H\|<1\) and \(X_i=H\cdot d_i\ge\tanh(L_i/2)\)
by comparing the other end of edge \(i\) to \(p\). Every chamber wall
has \(0\le F\le21/50\). The same vector is used throughout.

## Which circuit conditions survive

For three pairwise incident facets with no common point, the Gram on
their unit normals is indefinite. Positive definiteness would give
a common point by projection of a strict interior point, and a singular
positive semidefinite diagram is excluded by compactness. Equivalently
the sum of the three dihedral angles is less than \(\pi\), by factoring
the three-by-three determinant. For two disjoint pairs of walls the
four cross angles cannot all be right. Otherwise the two negative
directions are orthogonal in Lorentz signature. More precisely, for
pairs \((A,B),(C,D)\) of distinct walls with contacts \(u,v>1\),
reverse Cauchy on the two future timelike sums gives
\[
 -(A+B)\cdot(C+D)\ge 2\sqrt{(u-1)(v-1)}.
\]
These versions of the prismatic circuit tests require the stated
nonfaces. A cycle drawn in a higher-dimensional adjacency graph alone
does not give them. The [projected polygon argument](compact_polygon_successors.md)
uses two actual disjoint sides and the next sides on both paths.
The [fork argument](compact_hub_circuit.md) uses the entire spherical
replacement at the hub, including affine triples and stars.

The familiar disjoint-facet theorems of Felikson and Tumarkin for
[no disjoint pair](https://arxiv.org/abs/math/0604248) and
[one disjoint pair](https://arxiv.org/abs/0706.3964) do not exclude a
chamber with two or more pairs. Here we use actual normals, the
spherical face criterion and the specific multiple-bond Coxeter ridge.
No general three-dimensional sufficiency theorem or Coxeter property
of arbitrary faces is needed.

## A missing comparison on the original moments

At \(E_8+A_1\) use component numbering with long tip 4, its neighbor
3 and middle tip 6. Write the singleton normal as \(n\), its speed as
\(s\), and the opposite wall as \((s p-n)/\sqrt{1-s^2}\).
In the [old units](compact_axis_residual_budget.md) the wall on
axis \(i\) has \(\ell W=t_i p-U_i-R_i\), with \(U_i=-d_i\).
Split \(R_i=R_I+d n\). Inverse positivity on the retained normals
makes \(R_I\) a nonnegative combination of them. Acuteness with both
singleton walls and the actual singleton neighbor give
\[
 0\le d\le s t_i\le s,\qquad F(n)\ge s/2,\qquad
 d^2\le 2d F(n)\le 2F(R_i).
\]
Thus in all eight axis estimates one may replace the singleton square
by twice the existing centre-transverse variable. This last variable is
the integral of \(F(R_i)\), as seen also from
\(\ell F(W)=t_i-X_i-F(R_i)\).

At 4, either \(R_I=0\) or the new wall attaches simply to node 3 of
the retained \(E_7\). In the latter case the [tip computation](compact_e8_tip_residual_ratio.md)
gives \(d=0\), \(A=2\gamma+3/2\) with \(\gamma\ge1/\sqrt2\),
\(h=\operatorname{sech} L_4=1/(2A)<5/29\).
The inverse diagonal at 3 falls from 12 to 3 on deletion of 4, so
\(R_I\cdot U_3=3h/\sqrt{12}\) and \(\|R_I\|^2=3h^2\).
Hence
\[
 \boxed{\ \|R_4\|^2\le 2F(R_4)+\tfrac35 R_4\cdot U_3\ }.
\]
Integration uses the same occurrence on both sides and gives zero
on other endpoint types. Both saved pure assignments violate this
and the revised axis estimates on 1 through 7. The slack of the boxed
row is identical on the two points, so their whole segment fails.

## Long tip and middle tip against both singleton walls

Let \(N\) be the long tip, \(W\) its actual closer and \(g=-N\cdot W\).
We exclude the closed interval
\[
                    \cos(\pi/120)\le g\le 1+1/40000 .
\]
Equality at one is parabolic. Put \(P=-p\cdot W\),
\(V=N+W-Pp\), \(E=V-PH\), \(b_0=-n\cdot W\),
\(b'_0=-n'\cdot W\) for the opposite singleton wall \(n'\).
For the finite part the [singleton calculation](compact_long_tip_circuits.md)
forces \(b_0=1/2\), \(b'_0\in\{0,1/2\}\).
For the dotted part write \(\delta=g-1\). The [midpoint comparison](compact_disjoint_wall_midpoint.md)
gives
\[
 F(N)+F(W)\le51\delta,\qquad
 \|E\|^2=-2\delta+2P(F(N)+F(W))-P^2r^2\le(102P-2)\delta .
\]
The same spherical extension gives \(P<3.501\). If \(b_0=0\), then
\(PF(n)>.24\) by the singleton calculation, whereas \(\|E\|<.097\).
If \(b_0>0\), then \(P^2=4g^2+b_0^2-1\), \(P<2.001\) and
\(\|E\|<.073\). For \(b_0\ge1/\sqrt2\),
\(b_0-PF(n)\ge1/\sqrt2-2.001/\sqrt{10}>.073\), impossible.
This forces \(b_0=1/2\), hence \(P<1.803\) and \(\|E\|<.069\).
The bound \(|b'_0-PF(n')|\le1.43\|E\|\) now excludes all
\(b'_0\ge1/\sqrt2\) exactly as for the finite case.

Throughout the combined interval \(P^2=4g^2-3/4\) and
\(\|E\|\le\epsilon=.069\), using
\((1+2P\varphi)(\pi/120)^2\) for the finite squared bound.
With \(K\) the singleton length, its two possibilities are
\(u,2u\), where \(\sinh u=1/(2\sqrt{P^2-1/4})\).
We have
\[
 F(n)\ge(.5-\epsilon)/P>1/\sqrt{20},\qquad
 X_6\le(\sqrt2 g+\epsilon)/P<.84.
\]
Thus the middle edge has \(\cosh L_6<6\).

Let \(T=h p+Z\) be its actual entering unit normal, \(a=-T\cdot n_6\)
and \(b=-T\cdot n\). It differs from \(W\) since its replacement
retains \(N,n\) and the triple \(N,W,n\) is indefinite.
The spherical replacement retaining \(D_7\) permits no attachment
or a simple attachment at \(j=4,5,7\). The [heavy contact rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
forces \(a\ge1/\sqrt2\). The ridge estimate at \(T,n\) excludes
orders at least six since \(F(n)>1/\sqrt{20}\). Let \(C\) denote
the inverse unit Gram and put entries involving an absent \(j\) equal
to zero. Write
\[
 B=C_{jj}/4-C_{6j}^2/32,\quad
 c_2=1-B-b^2>0,\quad A=(8a+C_{6j}/2)/\sqrt8.
\]
Then \(A=\sqrt{c_2}\cosh L_6\), \(h=\sqrt{A^2-c_2}\), so \(a<3\).
Two contacts of the same wall are
\[
 d=-T\cdot W=hP-g(4a+C_{4j}/2)-b/2,\qquad
 f=-T\cdot n'=h\sinh K-b\cosh K.
\]
Both belong to the nonnegative Coxeter spectrum. If \(b=d=1/2\)
the triple with \(n,W\) is affine.

For \(c=d+\mathbf1_{j=4}/2\), \(V\cdot Z=Ph-c\) and
\(E\cdot Z=PF(T)-c\). An upper bound \(M\) for \(F(T)\) is .42,
or \(1/\sqrt{10}\) for any finite bond of order at least four.
For such a bond to \(n\), completing the square in the ridge estimate
allows \(M=1/\sqrt{10}-b(.5-\epsilon)/P\).
Consequently \(c\le PM+\epsilon\sqrt{1+h^2}\). When \(Ph-c>0\),
projecting off \(V\) gives the stronger test
\[
 c\le PM+1/4000+
 \epsilon\sqrt{1+h^2-(Ph-c)^2/(P^2+2(1-g))}.
\]
Indeed \(E\cdot V=2(1-g)+P(F(N)+F(W))\ge-2/40000\), and
\((Ph-c)/\|V\|^2<5\) since \(h<6\), \(1.8<P<1.803\).

The [checker](../../scripts/check_compact_tip_circuits.py) covers orders
4 through 30 of \(a\) separately, then the full intervals
\([\cos(\pi/31),1]\) and \([1,3]\) by bisection. A spectral rejection
requires strict separation from all contacts through order 15 and an
upper bound below the order-16 contact. The interval for \(g\) stays
whole. Thus the test covers arbitrarily large labels and all dotted
middle-tip distances. No unresolved interval is accepted.

## All eighteen first edges have \(\sinh L<800\)

Here the two types can occur in any combination. At a \(D_9\) end
use one-based numbering. First \(X_2>.71\). In the pure case
\(t_2^2\ge64/79\) and \(X_2\ge t_2-.42\sqrt{1-t_2^2}\).
On either tilted branch
\(\operatorname{sech} L_2\le 1/(\sqrt8(1/\sqrt2+1/2))\) by the
[second opening formulas](compact_d9_second_secant_gap.md), and one uses
the half-angle bound.

Suppose \(\|H-d_i\|\le1/20\). For \(i\ge5\) the scalar product
with \(d_2\) is at most \(\sqrt{2/5}+.05<.71\).
For \(i\le4\) the scalar product with \(d_7\) is at most
\(\sqrt{4/7}+.05\sqrt{3/7}<.79\). Indeed the component along
\(d_i\) is at most one and the transverse component has norm at
most .05, and this bound increases with the cosine up to
\(\sqrt{4/7}\). Both leaf heights are at most \(2/3+.05<.74\).

The [hub proof](compact_hub_circuit.md) applies also to disjoint
second openings except for its use of \(t_1<.741\) when the hub
closer has a sole bond of order five on a leaf \(j\). In this
exception write \(a=\cos(\pi/5)\), \(A=3a/\sqrt2\),
\(h=\sqrt{A^2-1}\). If \(t_1\ge.741\), its contact
\((t_1 h-a/\sqrt2)/\sqrt{1-t_1^2}\) with the first closer is
strictly between .5 and 1 by \(t_1^2\le79/128\). The ridge formed
by the two closers therefore has order at least four. The sum of
their heights is at most \(\sqrt{2(1-1/\sqrt2)/5}<.343\).
But \(X_1\le1\), and for \(i=4\) in particular \(X_1\le.55\), so
\[
 \frac{t_1-X_1}{\sqrt{1-t_1^2}}+h-A X_j
 \ge\frac{.741-.55}{\sqrt{1-.741^2}}+h-A(2/3+.05)>.343
 \qquad(i=4).
\]
For \(i\le3\) use \(X_j\le1/\sqrt3+.05\) to obtain
\(h-A X_j>\sin(\pi/5)/\sqrt5\), impossible on the original leaf
ridge. This completes the \(D_9\) argument.

At an \(E_8+A_1\) end, the singleton has
\(\tanh(L/2)\le.42\). Suppose \(\|H-d_i\|\le.05\) for an
\(E_8\) direction. Then \(X=F(n)\le.05\), so the singleton length
\(K\) has \(\sinh K\le .1/(1-.05^2)\). One of the two tips
\(j=4,6\) has \(d_i\cdot d_j\le.817\), by the inverse Gram.
Thus \(X_j\le.867\). The actual wall \(T=h p+Z\) on edge \(j\)
has \(h\ge1/(2\sinh K)\ge4.9875\) by the [two end contacts](compact_e8_two_end.md).
If it attaches to the retained seven nodes then its retained
squared norm is at least \(1/2\), so
\(\cosh L_j\ge\sqrt{1+2h^2}\), giving \(X_j>.867\).
Otherwise \(Z=A d_j-bn\), \(0\le b<1\),
\(A\le\sqrt{1+h^2}\). Hence
\(X_j\ge(h-.42-.05)/\sqrt{1+h^2}>.867\), also impossible.

Finally \(2(1-X_i)>\|H-d_i\|^2>1/400\) gives
\(w=\tanh(L_i/2)<1-1/800\), so \(\sinh L_i=2w/(1-w^2)<800\).
This improves the [earlier uniform caps](compact_both_endpoint_length_bounds.md)
on the two endpoint neighborhoods. It does not bound the entire
diameter by the length of an incident edge.

## Orders on the eight retained walls

For any bond of order \(k>6\) on a closing wall \(T=h p+Z\)
and an old wall \(N\), the same whole-ridge proof gives
\[
 F(N)+F(T)\le\varphi(\pi/k)^2,\qquad
 \|N+Z-hH\|\le\sqrt{1+2h\varphi}\,\pi/k .
\]
Use the [singleton floor](compact_endpoint_scalar_gram_lp.md)
\(X>.041/2\). Any finite bond to the singleton therefore has
order at most 27. When the large bond is retained by the new
vertex its two nodes are an isolated component there. Any other
adjacent bond would give a nonpositive three-node pivot. If \(N\)
belongs to \(E_8\), then \(T\perp n\) and the same two-end estimate
as above gives \(h X>.24\). Pairing the error vector with \(n\)
yields
\[
 \max(.24,.0205h)\le\sqrt{1+2h\varphi}\,\pi/k.
\]
The quotient of the right-hand numerator by the left side is
maximal at \(h=.24/.0205\), and gives \(k<82\). This last argument
also covers a released bond when \(T\perp n\).

At \(D_9\) the isolated old node must be a leaf whose neighbor is
released. The [second wall is perpendicular to the long tip](compact_d9_opening_rows.md).
Thus only a fork leaf \(N\) with hub released remains. Suppose
\(k\ge28\) and put \(a=\cos(\pi/k)>.993\). With any hub
contact \(g\ge0\), the spatial part satisfies
\[
 (N+Z)\cdot d_2=2g+a,\qquad
 h^2=\tfrac72(2g+a)^2+a^2-1.
\]
Consequently \(h>1.8\), \((2g+a)/h<.537\), and
\(X_2\le.537+\sqrt{1+2h\varphi}\,\pi/(28h)<.71\),
a contradiction. Thus all retained orders are at most 27 at
\(D_9\) and 81 at \(E_8+A_1\). This distinction between retained
and released bonds matters for the still open cases.
