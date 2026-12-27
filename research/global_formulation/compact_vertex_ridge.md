# Displacement at a maximizing vertex of a multiple-bond ridge

Let \(p,q\) be selected diameter endpoints of a compact hyperbolic
Coxeter nine-polytope. Put \(r=\operatorname{sech}\Delta\),
\(F(Y)=-rq\cdot Y\). We use \(F\le1\) throughout the chamber and
[the estimate \(F(T)\le.42\)](compact_surviving_openings.md) for
every original unit wall. For an arbitrary pair of incident walls
\(N,W\) with \(m\ge10\), set
\[
 \theta=\pi/m,\quad g=\cos\theta,\quad s=\sin\theta,\quad
 M=1/(2s),\quad v=\sqrt{1-3s^2}/g .
\]
Writing \(L=\operatorname{span}(N,W)\), the following estimates hold
at every such pair, independently of the number of facets:
\[
 \|\Pi_L(rq)\|\le
 B_m=\max\left\{\frac{.42}{\sqrt{5(M^2-1)}-M},
                \frac{\sqrt{1-v^2}}{\sqrt5-v}\right\}
 \le\frac{\sqrt2}{\sqrt5-1}\,s .
\]
In particular \(B_{10}<.3425\). The method uses the full rank of
the vertex link at a maximum on the ridge. It sharpens the earlier
[uniform displacement over the ridge](compact_hub_ridge.md). The
geometric inputs are conditional on independent author review.

## At most one wall can restrict a long displacement

Write \(P=\|\Pi_L(rq)\|\). Projection to the ridge as in the
[seven-face argument](compact_d9_second_bond_gap.md) gives a
vertex \(y\) maximizing \(F\) there with
\(F(y)\ge\sqrt5\sqrt{r^2+P^2}\).
Indeed the ridge is compact Coxeter and the projected point belongs
to it. The maximum of distance is attained at a vertex. Each of its
other seven incident walls is perpendicular to \(N,W\), since a
positive contact gives squared projection at least \(M^2>1\).
Call these seven walls \(S\). Their span is the orthogonal complement
of \(L\) in the Euclidean tangent space at \(y\).

For each wall \(T\) missing \(y\), decompose
\[
 T=h_T y+A_T+C_T,\qquad A_T\in L,\quad C_T\in\operatorname{span} S .
\]
Here \(h_T>0\), and \(h_T^2=\|A_T\|^2+\|C_T\|^2-1\).
Each \(C_T\) is a nonpositive combination of \(S\), by inverse
positivity of the spherical Gram. Thus \(C_T\cdot C_{T'}\ge0\).
Each nonzero \(A_T\) lies in the same plane sector of width
\(\theta\), the intersection of the two inward halfspaces.
In particular its norm is at least \(M\).

For two distinct walls with nonzero plane components, acuteness
implies
\[
       h_T h_{T'}\ge A_T\cdot A_{T'}+C_T\cdot C_{T'}
                     \ge g\|A_T\|\|A_{T'}\|.
\]
Consequently **at most one** can have \(h_T/\|A_T\|<\sqrt g\).
For all others every inward unit direction \(u\in L\) permits
\(Y=y\cosh R+u\sinh R\) with \(\tanh R=v\), since \(v<\sqrt g\).
Indeed \(v^2=1-2s^2/g^2<g\). Those with \(A_T=0\) always keep
their sign. The walls in \(S\) stay incident and the defining pair
keeps its signs.

If there is an exceptional \(T\), write its contacts with \(N,W\)
as \(\alpha,\beta\). Its plane norm squared is
\((\alpha^2+2g\alpha\beta+\beta^2)/s^2\). If both contacts are
positive or one is at least \(1/\sqrt2\), this norm squared is at
least \(2M^2\), and \(h_T^2/\|A_T\|^2\ge1-2s^2>v^2\).
Thus only one simple bond need be considered. Then \(A_T\) lies on
a boundary of the sector with norm \(M\). Choose \(u\) on the other
boundary, so \(u\cdot A_T=gM\). If \(C_T\ne0\) then
\(\|C_T\|\ge1/2\) by taking its product with a contacted wall of
\(S\), so \(h_T^2\ge M^2-3/4=(vgM)^2\). This again gives
\(Y\cdot T\le0\).

In every case where this displacement works, \(1\ge F(Y)\ge
P(\sqrt5\cosh R-\sinh R)\) gives the second entry of the maximum.
The last possibility is \(C_T=0\) and \(\|A_T\|=M\). Here
\[
 .42\ge F(T)\ge(\sqrt{5(M^2-1)}-M)P
\]
directly. This establishes the first entry.

After division by \(s\) that first entry is at most
\(.84/(\sqrt{5(1-4\sin^2(\pi/10))}-1)<\sqrt2/(\sqrt5-1)\).
For the other entry the ratio is
\(\sqrt2/(\sqrt5\sqrt{1-s^2}-\sqrt{1-3s^2})\).
The denominator increases with \(s^2\) since \(3>\sqrt5\).

## The second opening at a marked \(D_9\) end

Use the [hub and ridge reduction](compact_hub_ridge.md) at \(m=10\).
Only the long attachment remains. Replace its normal bound by \(B_{10}\).
The resulting lower bound \(z\) for \(H\cdot U\) exceeds .956.
The [checker](../../scripts/check_compact_vertex_ridge.py) gives
\[
 X_7<.839,\qquad X_8,X_9<.784,\qquad\cosh L_7<5.75,\qquad t_1<.730.
\]
Thus the [same hub and leaf alternatives](compact_hub_ridge.md#application-to-the-hub-and-both-leaves)
apply with the same constants. In the one remaining stem attachment,
a hub contact of order five gives
\(.7108<-W_1\cdot W_7<.7109\), strictly between orders four and
five. For a disjoint hub the [two evaluations](compact_hub_ridge.md#the-disjoint-hub-contact)
with coefficient \(10/11\) now exceed .373 and .424 at 1 and 1.07,
respectively. Both exceed the required upper bounds. This excludes
order 10, so the finite second order belongs to
\(\{4,5,7,8,9\}\). A disjoint second opening is still possible in
these comparisons.

## Retained bonds at both endpoint types

For any contact of order \(m\ge10\) we may now use
\(F(N)+F(W)\le c(\pi/m)^2\), where
\(c=\sqrt2/(\sqrt5-1)\). This follows by Cauchy on \(N+W\).
In the [retained-bond comparison](compact_tip_lengths.md#retained-bond-orders)
the singleton height is greater than .0385. Since
\(c(\pi/18)^2<.0385\), a bond between that singleton and a
component closer has order at most 17. In the perpendicular case
\(\max(.24,.0385h)\le\sqrt{1+2hc}\,\pi/m\), giving \(m<52\)
at the worst \(h=.24/.0385\). Thus the overall retained order
bound on this side is 51. For the [corresponding \(D_9\) argument](compact_tip_circuits.md),
a retained leaf bond of order at least 23 has \(a>\!.990\),
\(h>1.84\) and
\[
 (2g'+a)/h=\sqrt{(1+(1-a^2)/h^2)/(7/2)}<.537,\qquad
 X_2\le .537+\frac{\sqrt{1+2(1.84)c}\,\pi}{23(1.84)}<.71 ,
\]
where \(g'\ge0\) is its hub contact. This contradicts \(X_2>.71\).
The order bound is therefore 22 at \(D_9\). The distinction between
a retained and a released bond remains essential.
