# Sharing the enclosing-ball estimate across an entire edge

This is a proposed strengthening of the [contact balance](compact_angular_contact_balance.md)
in dimensions nine and ten. It assumes the geometric and computational
inputs listed there, including the distinction between arbitrary
interior centers and centers near a diameter endpoint. All measurements
use one original incenter vector \(y\), with
\(\delta=-y^2\), \(H_p=-y\cdot p\) and \(f_i=-y\cdot n_i\).
The auxiliary enclosing center does not replace \(y\) in the LP.
Suppress the common normalization. Independent review is pending.

## Which vertices pair

Write \(A\) for the following classes, including every occurrence.

| Dimension | Retained diagram \(R\) | Possible endpoints |
|---|---|---|
| 9 | \(B_8\) | \(B_9,\ B_8+A_1\) |
| 9 | \(D_8\) | \(D_9,\ D_8+A_1\) |
| 9 | \(E_8\) | \(E_8+A_1\) |
| 10 | \(D_9\) | \(D_{10},\ D_9+A_1\) |

Each vertex in the table has exactly one of these edges. At an
irreducible vertex release the long tip, numbered one along the stem
with the fork or double bond at the other end. Otherwise release the
singleton. By the spherical diagrams in these ranks the only connected
extension of \(B_8\) is \(B_9\), the only ones of \(D_8,D_9\) are
\(D_9,D_{10}\) respectively, and \(E_8\) has none. The indicated
deletion is unique in each extension. Thus \(A\) is partitioned into
pairs, allowing mixed pairs. This argument needs no maximality.

Let \(C=A\) in ten dimensions. In nine add to \(A\) all vertices
with two components including \(E_7\), and call the result \(C\).
These additional vertices are charged singly. They cover both
additional all-center cases without splitting the dihedral pool.
The [scope hypotheses](compact_angular_contact_balance.md#which-vertices-may-be-used)
give a supporting measure on \(C\) for the smallest enclosing ball,
and two diameter endpoints in \(A\). Use supporting vertices which
occur as limits of maxima for strictly interior centers, as justified
in that argument. All the estimates below at a maximum pass to
such limits.

## A bound on one axial component at every maximum

Normalize the center vector at a farthest vertex \(p\) to \(p-x\)
where \(x\perp p\), and put \(E=\|x\|^2\). Let \(U\) be the unit old
dual of the released node indexing the pair, so the outgoing tangent
is \(-U\). Write \(X=x\cdot U\). At a singleton maximum the
[large component estimate](compact_small_side.md#a-singleton-beside-rank-eight-or-nine)
gives \(X^2\le227/1000\) since the larger component costs at least
\(773/1000\). The same weak inequality holds at a chosen limit.
The proof allows mixed pairs throughout.

Now take an irreducible vertex of the table. Put \(a=n-4\) and
\(J=\{a,a+2\}\). The [Sperner comparison](compact_angular_sperner.md#examples-without-exceptions)
excludes exceptional walls for the triple \(\{a-2,a,a+2\}\)
in precisely these types. It therefore excludes them for \(J\).
Indeed a wall meeting the two faces obtained by retaining everything
outside \(J\) and one of its two members would meet all three faces
for the triple, since the extra node \(a-2\) is retained in both.
The two edge directions in \(J\) thus admit the simultaneous
displacement from that comparison.

For the stem of either \(B_n\) or \(D_n\) the inverse entries are
\(2\min(i,j)\). The unit duals of \(J\) have product
\(K=\sqrt{a/(a+2)}\). Their span \(L\) contains the projection of
\(U\) along the first of the two duals, of length \(1/\sqrt a\).
Indeed its products with the two duals are \(1/\sqrt a\) and
\(1/\sqrt{a+2}\). By the displacement inequality there is a unit
\(V\in L\) and a feasible \(p-tV\) with
\(\sqrt{1-t^2}\le r=\sqrt{(1-K)/(1+K)}\). Maximality gives
\(1-t x\cdot V\le\sqrt{1-t^2}\). Hence
\[
 P=\|\operatorname{proj}_L x\|^2
 \ge\alpha=\frac{1-r}{1+r}=\frac{\sqrt{a+2}-\sqrt2}{\sqrt a}.
                                                               \tag{1}
\]
Decompose \(U,x\) orthogonally across \(L\). Since \(P\ge\alpha>E/a\),
the upper comparison below decreases with \(P\). For any
\(E/a<\alpha_0\le\alpha\) it gives
\[
 |X|\le\sqrt{P/a}+\sqrt{(1-1/a)(E-P)}
       \le\sqrt{\alpha_0/a}+\sqrt{(1-1/a)(E-\alpha_0)} .        \tag{2}
\]

## Two different uses of a pair

Write \(M\) for the squared hyperbolic cosine of the enclosing radius.
The all-center bounds give \(M\ge M_0\), with \(M_0=10,20\) in
dimensions nine and ten. Use the positive supporting weights
\(\lambda_p\) of [the enclosing ball](compact_angular_contact_balance.md#the-enclosing-ball-and-its-supporting-weights),
zero elsewhere. For its unit center \(z\) we have
\[
 p=\sqrt M\,z+\sqrt{M-1}\,u_p,\qquad
 \|u_p\|=1,\qquad \sum_p\lambda_p u_p=0,\qquad
 \sum_p\lambda_p=1.
\]
In particular every weight is at most \(1/2\).

First, if \(d\) is the hyperbolic cosine of the diameter, squaring
\(\sum_p\lambda_p p=\sqrt M\,z\) gives
\[
 M\le d-(d-1)\sum_p\lambda_p^2\le d-(d-1)/(n+1)
\]
using a support of size at most \(n+1\). Thus \(d\ge d_0=11,219/10\)
respectively. The energies \(1-1/d_0^2\) exceed \(9917/10000\)
and \(9979/10000\). Choose the [two limiting maxima](compact_angular_contact_balance.md#the-smaller-set-at-both-ends-of-a-diameter)
in \(A\) at the two ends of a diameter. These cannot be paired with
each other. Otherwise at the first endpoint the limiting center
would give \(x=p-q/d\) parallel to \(U\) and \(E=1-1/d^2\).
For a singleton this contradicts its axial bound. For an irreducible
endpoint it gives \(P=E/a<\alpha\), contradicting (1).
In particular
\[
                         |A|\ge4.                              \tag{3}
\]
This conclusion uses the smaller set in dimension nine.

Second, consider two positive weights on the same pair of length
\(\ell\). Both vertices have equal height at the enclosing center,
so \(X=\tanh(\ell/2)\) by the addition formula. Now \(E=1-1/M\).
The spherical directions satisfy
\[
 \eta=\frac{1-u_p\cdot u_q}{2}
     =\frac{\cosh\ell-1}{2(M-1)}
     =\frac{X^2}{(1-X^2)(M-1)} .
\]
The norm of their weighted sum is at least
\((\lambda_p+\lambda_q)\sqrt{1-\eta}\), by expanding the square.
All the remaining directions have total weight
\(1-\lambda_p-\lambda_q\). Thus
\[
       \lambda_p+\lambda_q\le\frac1{1+\sqrt{1-\eta}}.           \tag{4}
\]

The following prices suffice. Decimals here are exact rationals.

| \(n\) | \(a\) | \(\alpha_0\) | upper \(\eta_0\) for irreducibles | \(\gamma_I\) | \(\gamma_S\) |
|---|---|---|---|---|---|
| 9 | 5 | .550 | .318 | .548 | .505 |
| 10 | 6 | .577 | .161 | .522 | .502 |

To check the fourth column let \(g(E)\) be the square of the right
side of (2) and \(h(E)=\eta_0 E/(1-(1-\eta_0)E)\). It suffices
to prove \(g\le h\). The function \(g\) is concave and \(h\) is
convex. At \(E_0=1-1/M_0\) one has \(g(E_0)<.741<h(E_0)\)
in dimension nine and \(g(E_0)<.753<h(E_0)\) in ten. For example
the first square is \(.39+2\sqrt{.11\cdot .28}\) and the second is
\(.407+2\sqrt{.577\cdot5\cdot .373/36}\).
In both dimensions
\[
 g'(E_0)=1-1/a+\sqrt{\frac{\alpha_0(a-1)}{a^2(E_0-\alpha_0)}}<3/2,
 \qquad h'(E_0)=\frac{\eta_0}{(1-(1-\eta_0)E_0)^2}>2.
\]
All these comparisons and \(\alpha_0<\alpha\) follow by squaring
positive numbers. This proves the assertion throughout the range.
If either end is a singleton, the common value \(X=\tanh(\ell/2)\)
at two supporting ends gives \(\eta\le227/(773(M_0-1))\).
Substitution in (4) gives the last two columns, equivalently
\((1-\gamma)^2\le(1-\eta_{\rm upper})\gamma^2\).

Assign \(\gamma_p=\gamma_I\) at every irreducible vertex and
\(\gamma_p=\gamma_S\) at every singleton vertex of \(A\).
For a mixed pair with two supporting ends, the bound
\(\gamma_S\le(\gamma_S+\gamma_I)/2\) suffices. If only one end
has positive weight, use its individual bound \(1/2\). Thus on
every pair
\[
                   2(\lambda_p+\lambda_q)\le\gamma_p+\gamma_q .
                                                               \tag{5}
\]
The calculation keeps \(M\) variable and uses no upper bound on
the diameter or the edge lengths.

## Linear rows

Suppose \(U_p\ge0\) on \(C\), and on each pair in \(A\) there is
a common amount \(0\le S_{pq}\le\min(U_p,U_q)\). Put \(S_p=S_{pq}\)
on the pair and \(S_p=0\) elsewhere. If
\(\sum_p\lambda_p U_p\ge D\delta\), then
\[
 \boxed{\displaystyle
 \sum_{p\in C}U_p-\sum_{p\in A}(1-\gamma_p)S_p\ge 2D\delta .}  \tag{6}
\]
Indeed, charge \(U_p-S_p\) by \(2\lambda_p\le1\) and charge \(S_p\)
on its pair by (5). The diameter version sums over \(A\) alone
and uses \(\gamma_p=1/2\) everywhere. Its two selected endpoints
have weight \(1/2\) and belong to different pairs by (3).

For the height comparisons write \(\rho=1/70\),
\(e_R=f_R^\top G_R^{-1} f_R\) and \(W=\delta+e_R\), common on the
edge. Use \(B=351/70,479/70\) respectively. Take
\[
       U_p=H_p^2-B\delta,\qquad S_p=W-(B-\rho)\delta .
\]
Indeed \(e_R\ge\rho c_R\delta\) by the wall floor, where the least
inverse sum \(c_R\) is \(280,408\) respectively. Also
\(H_p^2-W\) is the squared axial height of \(y\), at least
\(\rho\delta\) by inverse positivity. The additional \(E_7\)
classes have \(c_{E_7}=399\) and also satisfy the floor on \(U_p\).
The enclosing-ball and diameter rows in (6) use respectively
\[
      D=M_0-B,\qquad D=(d_0+1)/2-B .
\]
These are the weighted Cauchy comparisons of the contact balance.
In particular the diameter row counts the shared amount once per
edge, including irreducible endpoints.

### Removing the common fork

The [projected balance](compact_angular_contact_balance.md#a-lower-bound-on-the-part-outside-a-branch)
also admits (6). Use its notation \(b,b_p,\Pi_p\) and let
\[
 U_p=(b/b_p)(\|\Pi_p y\|^2+\delta)-F\delta,\qquad
 D=b M_0^2/(M_0-1)-F .
\]
The input is the weighted inequality preceding (7) there.
In ten dimensions \(b=b_p=439/500,\ F=1+381\rho\).
With \(e_4\) the energy of the fork and its three neighbors,
use \(S_p=W-e_4-(F-\rho)\delta\). The fork is unchanged on
deleting the long tip. Its removal leaves an inverse sum difference
\(408-28=380\) on \(R\). Thus \(S_p\ge0\) and again \(U_p-S_p\)
is the squared axial height minus \(\rho\delta\).

In nine dimensions \(b=81/100,\ F=1+253\rho\). The ratio \(b/b_p\)
is \(9/10\) without removing a fork on \(B_9,D_9,B_8+A_1\).
It is one with the fork removed on the remaining types. Use the
following shared amounts.

| \(R\) | \(S_p\) |
|---|---|
| \(B_8\) | \((9/10)(W+\rho\delta)-F\delta\) |
| \(D_8\) | \((9/10)(W-e_4-(1+252\rho)\delta)\) |
| \(E_8\) | \(W-e_4-(F-\rho)\delta\) |

For \(B_8\) use \(c_{B_8}=288+56\sqrt2\), so the shared amount
is nonnegative and the axial floor suffices. In the other rows
\(e_R-e_4\ge(c_R-28)\rho\delta\) by the nonnegative coefficients
of the block inverse difference. The resulting differences of sums
are \(252,1212\) respectively. This proves the lower bounds, and
the upper bounds follow at each singleton from the axial floor.
At \(D_9\) we also have \(H_p^2-W\ge128\rho\delta\) since the inverse
sum drops by \(408-280=128\) on removal of the long tip.
Together with \(e_4\ge28\rho\delta\) this gives \(S_p\le U_p\)
on the irreducible end too. The unpaired \(E_7\) classes have
\(U_p\ge0\) by the same inverse sum calculation.

## Columns and scope

Sum \(H_p^2\) from the copies of the large component, which occurs
once. Use the [ordinary occurrence](compact_angular_contact_balance.md#rows-in-the-original-observations)
for each copy of \(\delta\) on the left, and the rank-zero unit on
the right. Thus (3) reads as the sum of the ordinary occurrences
in \(A\) at least four times that unit. On an irreducible endpoint
\(W\) is the copies observation minus the squared axis at the long
tip. On \(R+A_1\) subtract instead the ordered charge from \(A_1\)
to \(R\), which measures exactly that singleton energy. The intrinsic
fork uses the same original wall products as in the contact balance.
No pairing columns are required. All conditions concern the same
chamber and common incenter. The rows leave all earlier prices free.

The estimates improve absolute lower bounds and remain necessary
conditions. They supply no positive fraction of supporting vertices
as the ordinary unit tends to zero, and no dimension exclusion.
