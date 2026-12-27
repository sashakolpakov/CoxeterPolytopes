# Shared heights on edges, polygons and three-faces in dimension ten

This proposed comparison refines the [paired balance](compact_angular_paired_balance.md)
for a compact hyperbolic Coxeter chamber of dimension ten. It uses
the same hypotheses on the possible maxima, the contact floor and
the radius. It keeps the original incenter vector \(y\) for every
LP observation. The enclosing ball supplies supporting weights only.
No assumption about the nonexistence of chambers in dimension nine
is needed. The estimates await independent review.

## Three faces through a maximum

Write \(A\) for all vertices of types \(D_{10}\) and \(D_9+A_1\).
Use the numbering from the long tip toward the fork. For
\(j=1,2,3\) let \(\mathcal F_j\) consist of all \(j\)-faces whose
retaining diagram is \(D_{10-j}\). The \(D_9\) edges partition \(A\)
into pairs. At each \(p\in A\) the unique three retaining diagrams
\(J_1\supset J_2\supset J_3\) are obtained by deleting the first
\(j\) stem nodes in \(D_{10}\), or the singleton and the first
\(j-1\) stem nodes in \(D_9+A_1\). In both cases the edges are
contained in the polygons and the polygons in the three-faces.
In particular, every \(F\in\mathcal F_j\) meets \(A\) in complete
pairs. The retained \(D_8\) of any such polygon contains a unique
\(D_7\), so the polygon belongs to exactly one of these three-faces.

Two different polygons in \(\mathcal F_2\) cannot share a vertex.
In a spherical diagram of rank ten a connected \(D_8\) subset can
only belong to a \(D_m\) component with \(8\le m\le10\). It contains
the unique fork, both short leaves and the required length of the
stem. It is therefore unique. In particular a tetrahedron in
\(\mathcal F_3\) contains at most one such polygon, since any two
facets of a tetrahedron meet. Its vertices in \(A\) all lie on
that triangle, so there is at most one pair. A simple three-face
which is not a tetrahedron has at least six vertices, by the even
vertex count and simplicity.

## The weight carried by a face

Let \(z\) be the unit center of the smallest enclosing ball, let \(M\)
be the squared hyperbolic cosine of its radius and put \(Z=z/\sqrt M\).
Use the [supporting measure](compact_angular_contact_balance.md#the-enclosing-ball-and-its-supporting-weights)
with positive weights only on limits of maxima from interior centers.
Then \(M\ge20\) and
\[
 p=\sqrt M\,z+\sqrt{M-1}\,u_p,\qquad
 u_p\in z^\perp,\quad \|u_p\|=1,\quad
 \sum_p\lambda_p u_p=0,\quad \sum_p\lambda_p=1 .
\]
Every support vertex lies in \(A\). The individual weights are at
most \(1/2\). The paired balance gives
\[
 2(\lambda_p+\lambda_q)\le\gamma_p+\gamma_q,\qquad
 \gamma_{D_{10}}=.522,\qquad\gamma_{D_9+A_1}=.502               \tag{1}
\]
on each paired edge. All terminating decimals here are exact rationals.

Fix \(F\in\mathcal F_j\), \(j=2,3\), with a support vertex \(p\).
Put \(x=p-Z\in p^\perp\), \(E=\|x\|^2=1-1/M\), and let \(h\)
be the squared norm of the projection of \(x\) to \(T_pF\).
The projection \(Z_F\) of \(Z\) to the Lorentz span of \(F\)
has negative square of magnitude \(W=1-h\).
Every support vertex \(q\) of \(F\) satisfies \(-Z_F\cdot q=1\).
Consequently
\[
   q=Z_F/W+r_q,\qquad r_q\perp Z_F,\qquad
   r_q^2=1/W-1,\qquad r_q\perp z .
\]
The last assertion holds since \(r_q\) lies in the face span. Thus
all the \(u_q\) of \(F\) have the same orthogonal component
\((Z_F/W-\sqrt M\,z)/\sqrt{M-1}\), of squared norm \(1-\eta\), where
\[
           \eta=\frac{1/W-1}{M-1}=\frac{h}{(1-h)(M-1)} .
\]
If \(\Lambda_F=\sum_{q\in F}\lambda_q\), their weighted sum has norm
at least \(\Lambda_F\sqrt{1-\eta}\). The other directions cancel it
with total weight \(1-\Lambda_F\). We obtain
\[
               \Lambda_F\le\frac1{1+\sqrt{1-\eta}}.             \tag{2}
\]

### Checking the two possible diagrams

For \(D_{10}\) use the span \(L\) of the unit duals \(U_6,U_8\).
For \(D_9+A_1\) use \(U_5,U_7\) in the \(D_9\) component. The
[Sperner comparison](compact_angular_sperner.md#examples-without-exceptions)
applies to \(\{4,6,8\}\) in the first case and \(\{3,5,7\}\) in
the second. In the second case the singleton is retained in all
tests, exactly as required by the additional isolated node clause.
Passing to the last two nodes of the triple introduces no exception.
A wall meeting both faces for that pair also meets all three faces
for the triple, since the removed test index is now retained in both
faces. The feasible displacement lies in the pair span even though
the tangent space of \(F\) in the second case includes the singleton.

Write \(a=6,5\) respectively, so that the pair is \(a,a+2\).
As in [the axial bound](compact_angular_paired_balance.md#a-bound-on-one-axial-component-at-every-maximum),
\[
       P=\|\operatorname{proj}_{L}x\|^2
       \ge\frac{\sqrt{a+2}-\sqrt2}{\sqrt a}
       \ge\alpha,\qquad \alpha=.577,\ .550
\]
respectively. The two constants are lower bounds by squaring.
For a unit tangent \(v\) to \(F\), the maximum possible
\(\|\operatorname{proj}_L v\|^2\) is
\[
       u=j/6\quad(D_{10}),\qquad u=(j-1)/5\quad(D_9+A_1).
\]
Indeed in the usual Euclidean model of the stem \(U_i\) is the
normalized sum of the first \(i\) orthonormal basis vectors.
The tangent space uses the first \(j\), or the first \(j-1\)
and the orthogonal singleton. An orthonormal basis of \(L\)
consists of \(U_a\) and the normalized sum of basis vectors
\(a+1,a+2\). The latter is perpendicular to the face tangents.

Decompose \(x,v\) across \(L\). Since \(P/E\ge\alpha>u\),
the Cauchy bound on \(x\cdot v\) increases with the projected
length of \(v\) up to \(\sqrt u\) and decreases with \(P\) above
\(\alpha\). Maximizing over these tangents gives
\[
     h\le g(E)=\left(\sqrt{\alpha u}
                    +\sqrt{(1-u)(E-\alpha)}\right)^2 .         \tag{3}
\]
To bound \(\eta\) by \(b\) it suffices to have
\(g(E)\le H_b(E)=bE/(1-(1-b)E)\). The left side is concave
and the right convex. The following strict bounds hold at \(E_0=.95\).
The two upper estimates on \(g\) are in diagram order as above.

| \(j\) | \(b\) | \(g(E_0)\) below | \(H_b(E_0)\) above | \(g'(E_0)\) below | \(H_b'(E_0)\) above | cap \(\Gamma_j\) on \(\Lambda_F\) |
|---|---|---|---|---|---|---|
| 2 | .390 | .879, .806 | .880 | 1.270 | 2 | \(9/16\) |
| 3 | .815 | .939, .920 | .939 | 1.175 | 1.19 | \(7/10\) |

For an exact check of the first two columns of estimates use
\[
 g(E_0)=\alpha u+(1-u)(E_0-\alpha)
           +2\sqrt{\alpha u(1-u)(E_0-\alpha)}.
\]
For \(j=2\) the rational parts are \(.441,.430\), and for \(j=3\)
they are \(.475,.460\). Subtract these values and square the
positive remainders. The derivative checks use
\[
 g'(E_0)=1-u+\sqrt{\frac{\alpha u(1-u)}{E_0-\alpha}},\qquad
 H_b'(E_0)=\frac{b}{(1-(1-b)E_0)^2}.
\]
Thus the comparison holds for every \(.95\le E<1\).
The final column follows from (2) since
\((1-\Gamma_j)^2\le(1-b)\Gamma_j^2\).

## The nested linear comparison

Let \(\delta=-y^2\), \(H_p=-y\cdot p\), \(\rho=1/70\). For a
retained diagram \(J\) set
\[
     e_J=f_J^\top G_J^{-1}f_J,\quad f_i=-y\cdot n_i,\qquad
     c_J=\mathbf1^\top G_J^{-1}\mathbf1,\qquad
     S_j=e_{J_j}-c_{J_j}\rho\delta .
\]
For \(D_9,D_8,D_7\) the sums \(c_J\) are \(408,280,182\).
The [contact floor](compact_angular_contact_floor.md) gives
\(f_i f_k\ge\rho\delta\) on every pair, including the diagonal.
Adding normals to a spherical diagram increases its inverse
entrywise after zero extension, by block inversion and inverse
positivity. Consequently \(S_1\ge S_2\ge S_3\ge0\).
The difference \(S_2-S_3\) is constant over each polygon in
\(\mathcal F_2\) and \(S_3\) is constant on each three-face in
\(\mathcal F_3\).

Take \(B=479/70\), \(U_p=H_p^2-B\delta\) and \(D=20-B\).
Then \(U_p-S_1\ge0\) on \(A\) by the axial floor. The supporting
measure satisfies \(\sum_p\lambda_p U_p\ge D\delta\), by the
[enclosing-ball estimate](compact_angular_contact_balance.md#the-enclosing-ball-and-its-supporting-weights).
We obtain the following row with \(a_2=.348,\ a_3=.261\).
\[
\begin{split}
 &\sum_{p\in A}\left[ U_p-S_1+\gamma_p(S_1-S_2)\right]\\
 &\quad + a_2\sum_{F\in\mathcal F_2}\ \sum_{p\in F}(S_2-S_3)
         + a_3\sum_{F\in\mathcal F_3}\ \sum_{p\in F}S_3
             \ \ge\ 2D\delta .                               \tag{4}
\end{split}
\]
Each inner sum here is over vertices. In the first sum \(S_j\)
comes from the unique chain at \(p\).

Indeed split \(U_p\) into the four indicated nonnegative pieces.
Twice the weighted sum of the first is bounded by its unweighted
sum. The second is constant on pairs, so use (1). For a triangle
or a tetrahedron the total supporting weight is at most \(.522\)
by the single-pair observation and (1). This gives \(2(.522)/3\)
and \(2(.522)/4\). Otherwise the faces have at least four and six
vertices respectively, and \(2\Gamma_2/4\le .348\),
\(2\Gamma_3/6\le .261\). Thus each of the last two sums pays for
twice its weighted contribution. The proof uses the original
supporting weights on all four parts.

For the [branch projection](compact_angular_contact_balance.md#a-lower-bound-on-the-part-outside-a-branch)
let \(e_4\) be the energy of the \(D_4\) formed by the fork and
its three neighbors. Put \(F_0=451/70\) and use
\[
 U_p=H_p^2-e_4-F_0\delta,\qquad D=\frac{439}{500}\frac{400}{19}-F_0 .
\]
Replace each \(S_j\) by \(S_j-(e_4-28\rho\delta)\). The fork
is the same in all three diagrams. The new \(S_3\) is nonnegative
by the block inverse comparison, and the differences are unchanged.
Use the weighted inequality preceding (7) of the contact balance.

For the diameter version use the original height quantities with
\(D=(219/10+1)/2-B\). The two chosen endpoints have weights
\(1/2\) on different edges, polygons and three-faces by the
[diameter exclusions](compact_angular_diameter_edges.md#one-more-direction).
Thus take \(\gamma_p=1/2,\ a_2=1/3,\ a_3=1/4\).
This version does not use the all-center caps at a diameter endpoint.

## How much needs to be counted away from the maxima?

One can use different coefficients \(a_j^A,a_j^o\) at vertices in
and outside \(A\). For instance the following alternatives to the
uniform coefficients hold separately at each dimension.

| Comparison | \((a_2^A,a_2^o)\) | \((a_3^A,a_3^o)\) |
|---|---|---|
| Enclosing ball or branch | \((9/32,.4815)\) | \((7/30,.522-7/30)\) |
| Diameter | \((1/4,1/2)\) | \((1/6,1/3)\) |

On a triangle there are at most two vertices of \(A\), and on a
tetrahedron again at most two. Thus the minimum charge for these
faces with positive weight is \(2a_2^A+a_2^o\) and
\(2a_3^A+2a_3^o\) respectively. These are \(1.044\) for the
enclosing ball and one for the diameter. For larger faces multiply
the smaller coefficient by four or six respectively.

Counting only \(A\) would require additional information to secure
these discounts. With just one marked pair on a face the pair
estimate allows the whole weight \(1/2\) of one diameter endpoint
there. Two incidences then require a coefficient at least \(1/2\).
The same issue affects the enclosing-ball comparison with a single
supporting pair. Pairing and the face caps alone cannot force another
pair. In particular a projected polygon can have just one attached
side even with the local Coxeter contact conditions.

For an illustration in the hyperboloid plane of signature \((-++)\)
put \(s=1/4,\ c=\sqrt{1+s^2},\ k=1/(\sqrt2s)\). Use the unit
outward normals
\[
    a=(0,0,-1),\quad h_\pm=(s,\pm c,0),\qquad
    g_\pm=(kc,\pm ks,\sqrt{1+k^2}).
\]
In cyclic order \(a,h_+,g_+,g_-,h_-\) the successive products
are zero. The nonsuccessive negative products are \(9/8,3,\sqrt2c\).
In Klein coordinates the pentagon is bounded by \(0\le v\),
\(|u|\le s/c\) and \(3v\le k(c-s|u|)\).
Its five corners are inside the unit disk, since
\((kc/3)^2=17/18<1\) and \(s^2/c^2+k^2/(9c^2)<1\).
In an orthogonal \(D_8\) normal span adjoin the simple roots and
replace \(a\) by \(a/\sqrt2-\omega_1/2\), where \(\omega_1\)
is the long-tip dual of squared length two. The new normal has
unit length, makes one simple bond with \(D_8\), and its two
nonadjacent negative products of size three become \(3/\sqrt2>1\).
The projected pentagon has exactly one \(D_9\) edge and two
\(D_9+A_1\) vertices. This illustrates the limitation of the local
incidence argument only. It gives no compact ten-dimensional example.

## Existing measurements

The first sum uses the same copies, axes, ordered singleton charges
and ordinary masses as the [paired rows](compact_angular_paired_balance.py).
For the two face sums use the [section incidence calculation](compact_angular_section_balance.md#one-sum-per-retaining-type).
For every occurrence of a spherical component \(T\) use each of
its connected \(D_8\) or \(D_7\) subsets once. On \(D_8\) take its
unique \(D_7\) subset for the difference term. Every summand is
a quadratic in the old wall products with rational coefficients,
using the exact simply laced principal inverse and doubling the
off-diagonal entries. The required copies of \(\delta\) come from
the ordinary mass of the occurrence, once per subset. For vertices
in \(A\) the class is recognized by the large component and total
component count. No new variables are required for the other
incidences. The right side uses the rank-zero chamber unit.

These are necessary comparisons on the original model. Depending
on the distribution of vertex heights, the additional incidences
may outweigh the smaller coefficients on \(A\). The paired and
nested comparisons can both be kept. No strict separation of the
ordinary-zero face is asserted.

The [generator](compact_angular_nested_balance.py) uses the two
valid price choices on polygons and three-faces independently,
giving four inequalities for each of the three comparisons. In
dimensions eight and nine it generates only the three nonnegative
differences from inverse positivity. These compare the last two
retained diagrams, the smaller diagram with its floor and the
smaller diagram with its fork after subtracting their floors.
In the example each sum can be measured directly using the original
normals, without identifying any farthest vertex.
