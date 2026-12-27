# A polygon maximizing a priced squared height

Let a compact hyperbolic Coxeter chamber have dimension \(n\ge3\).
Choose one future timelike interior vector \(z\), for example the
incenter, and keep it throughout. For a face with retaining set \(R\)
of original unit outward normals write
\[
 W_R=-z^2+f_R^\top C_R f_R,\qquad
 f_i=-z\cdot n_i,\quad C_R=(n_i\cdot n_j)_{i,j\in R}^{-1}.
\]
This is the squared height of the projection. We also index \(W\)
by the face itself. Assign **any** positive prices \(p_Q\) to the
polygons, for instance by number of sides and retaining component
types. Choose a polygon \(P\) maximizing \(W_Q/p_Q\), write \(S\)
for its \(n-2\) retaining walls, and scale \(z\) to \(W_P=1\).
No nesting of maximizers of different dimensions is used.

## A budget shared by all three-faces at the polygon

For \(i\in S\) the three-face \(F_i\) retaining \(S-i\) contains
\(P\) as a facet. Put
\[
 a_i=1-W_{F_i}=X_i^2,\qquad
 X_i=\frac{(C_S f_S)_i}{\sqrt{(C_S)_{ii}}},\qquad
 K_{ij}=\frac{(C_S)_{ij}}{\sqrt{(C_S)_{ii}(C_S)_{jj}}}.
\]
Indeed the orthogonal complement of the span of \(S-i\) in
the span of \(S\) is the unit dual direction at \(i\). The
unit duals have Gram \(K\). The total squared norm in that span is
\[
 X^\top K^{-1}X=f_S^\top C_S f_S=1+z^2<1.
\]
In particular, for one representative in each connected component
of \(S\), the sum of the corresponding \(a_i\) is strictly less
than one. More generally, use any fixed \(d_i\ge0\) such that
\(\operatorname{diag}(d_i)\preceq K^{-1}\). Then
\[
                         \sum_i d_i a_i<1.                 \tag{1}
\]
For example take \(d_i=v_i/(Kv)_i\) for a positive vector \(v\).
Indeed \(\operatorname{diag}((Kv)_i/v_i)-K\) is positive
semidefinite by summing \(K_{ij}v_i v_j(y_i/v_i-y_j/v_j)^2\)
over \(i<j\) in its quadratic form. Invert the matrix inequality.
The entries of \(K\) are nonnegative by inverse positivity.

## An inequality from the facets of a three-face

Fix \(i\). Work intrinsically in \(F_i\), with all its polygonal
facets \(Q_j\), including \(P\). Let \(G\) be the Gram of their
unit outward normals \(m_j\). The projection of \(z\) to \(F_i\),
normalized to a unit point \(o\), is interior. In fact projecting
off \(R\) adds the combination of its normals with coefficients
\(C_R f_R\ge0\), preserving strict negativity at every other
original wall. Projected facet normals are obtained by clearing
the same span and normalizing. The Schur complement subtracts a
nonnegative correction from each off-diagonal entry, so \(G\)
has off-diagonal entries at most zero. This also shows that a
direct ambient bond contributes \(-G_{jk}\ge1/2\).

Disjoint facets have \(G_{jk}<-1\). If \(-1<G_{jk}\le0\) then
projection of \(o\) off this positive definite pair gives a point
in both facets, again preserving all other inequalities. If
\(G_{jk}=-1\) the sum \(m_j+m_k\) is nonzero future null by its
product with \(o\) and satisfies every wall inequality in \(F_i\).
This contradicts compactness. These arguments use no Coxeter
hypothesis on \(F_i\).

Put \(s_j=-o\cdot m_j>0\), the hyperbolic sine of the perpendicular
distance. Projection in stages and maximality give
\[
 (1-a_i)(1+s_j^2)=W_{Q_j}\le p_{Q_j}/p_P.                 \tag{2}
\]
The tangent vectors \(m_j-s_j o\) have positive semidefinite Gram
\(G+ss^\top\). Consequently for any probability vector \(u\),
\[
       -u^\top G u\le (u^\top s)^2\le \sum_j u_j s_j^2.
\]
Use any lower bound \(b\le -u^\top G u\) with \(1+b>0\).
Combining with (2) yields the linear price test
\[
       p_P a_i\ \ge\ p_P-\frac{\sum_j u_j p_{Q_j}}{1+b}.   \tag{3}
\]
One may also take \(p_P a_i>p_P-p_{Q_j}\) for any single
facet by (2), or just \(p_P a_i\ge0\).

For example choose a symmetric matrix \(A\) with zero diagonal
and \(0\le A_{jk}\le-G_{jk}\) off the diagonal. Use weight one
for disjoint pairs and valid lower bounds on the other contacts.
Then \(b=u^\top(A-I)u\) works. On any connected induced subgraph
its Perron vector normalized to sum one gives
\(b=(\rho(A)-1)\|u\|^2\) using the corresponding principal
submatrix. There is no need to calculate an eigenvector. Simple
rational test vectors suffice. If Jensen loses too much for
unequal prices, use fixed \(\eta_j>0\) with
\(\sum u_j\eta_j=1\). Cauchy gives
\((u^\top s)^2\le\sum u_j s_j^2/\eta_j\), replacing the fraction
in (3) by
\[
          \frac{\sum_j u_j p_{Q_j}/\eta_j}
               {b+\sum_j u_j/\eta_j}.
\]

Choose any one such lower bound \(L_i(p)\) for \(p_P a_i\)
at every \(i\). The following sufficient condition rules out
this configuration of the maximizing polygon:
\[
                    \sum_i d_i L_i(p)\ \ge\ p_P.             \tag{4}
\]
This contradicts (1). Everything in (4) is linear in the prices
once the local tests and the budget weights have been fixed.
For a finite list of price classes one may normalize all prices
to be at least one. One price vector must work for every possible
maximizer class. Different choices of tests for the same class
are alternatives, so one should fix a sufficient test or a convex
combination for each class before using (4) as a sufficient LP.
Averaging (3) over different signs of the price comparison, or
requiring the maximizing inequalities on every polygon, would
lose the lift. A zero conclusion here concerns mass of **chosen
maximizers** only.

## Some sign tests at equal prices

Here \(a_i\ge b/(1+b)\), strictly if a disjoint pair has
positive test weight and its contact was replaced by one.
In the graph of disjoint facets the following subgraphs give
these strict lower bounds. Extra contacts can be ignored.

| Subgraph | Weights in the indicated order | \(b\) | \(a_i\) greater than |
|---|---|---|---|
| Path on four vertices | \((1,2,2,1)/6\) | \(1/6\) | \(1/7\) |
| Triangle | \((1,1,1)/3\) | \(1/3\) | \(1/4\) |
| Star with \(t\ge2\) leaves | \((t+1,2,\ldots,2)/(3t+1)\), center first | \((t-1)/(3t+1)\) | \((t-1)/(4t)\) |

If \(F_i\) has \(m\ge7\) facets, simplicity and Euler's formula
give \((m-3)(m-4)/2\) disjoint pairs. This exceeds \(2m/3\).
A graph avoiding the path, triangle and three-leaf star above
has only isolated vertices, isolated edges and three-vertex
paths as components, which would give at most \(2m/3\) edges.
Thus \(a_i>1/7\).

If \(P\) has at least five sides, **each** \(a_i>1/7\) regardless
of the number of facets of \(F_i\). In the dual triangulated
sphere of \(F_i\), the neighbors of the vertex for \(P\) lie
around the boundary of its star. Their extra edges outside the
star are noncrossing. On any five of them their adjacency graph
is therefore contained in a triangulated pentagon. Its two
diagonals share an endpoint, and the three missing pairs form a
four-vertex path. This proves the bound. It gives an immediate
exclusion for seven or more retaining components, and (1) also
allows the test \(\sum_i d_i\ge7\) for fewer components.

## A shortcut from the sides of the maximizing polygon

Still at equal prices, for a side wall \(c\) let
\(B_c=\sqrt{W_{S+c}-1}\), the hyperbolic sine of the distance
in \(P\) to this side. Use
\[
 \beta_j=-n_j\cdot c,\quad h=C_S\beta,\quad
 k^2=1-\beta^\top h,\quad
 b_j=h_j/(k\sqrt{(C_S)_{jj}}).
\]
The [one-wall exchange](compact_all_vertices.md#maximizing-the-projection-at-any-rank)
gives
\[
             X_j\ge(\sqrt{1+b_j^2}-b_j)B_c.                \tag{5}
\]
Indeed the loss on removing \(j\) from \(S+c\) is
\((X_j+b_j B_c)^2/(1+b_j^2)\), at least \(B_c^2\).
In particular \(a_j\ge B_c^2\) on every component untouched by
\(c\). This last inequality has the priced version
\(p_P a_j\ge p_P(1+B_c^2)-p_{S+c-j}\), since the loss then
equals \(a_j\). The general bound (5) requires the exchanged
polygon's price to be at most \(p_P\).

At equal prices \(c\) touches at most two components. Indeed it
touches at most one node in each by sphericality of \(S+c\).
At each touched node put \(q_j=\beta_j^2(C_S)_{jj}\ge1/4\).
Then \(k^2=1-\sum q_j\), \(b_j=\sqrt{q_j}/k\) there, and
\[
 0<f_c=kB_c-\sum_{j\ {\rm touched}}\sqrt{q_j}X_j
 \ \le\ kB_c\left(1-\sum_{j\ {\rm touched}}
                 \frac{1}{1+\sqrt{1+k^2/q_j}}\right).
\]
Three contacts would give \(k^2\le1/4\) and a negative right side.

Write \(x=\max_c B_c^2\) and \(r\) for the number of retaining
components. Thus \((r-2)x<1\) by (1). If \(P\) has \(\ell\)
sides the angles between its successive perpendicular feet at
the projected center sum to \(2\pi\). For consecutive squared
offsets \(y,w\) and intrinsic corner cosine \(k_0\) the angle is
\[
 D_{k_0}(y,w)=\arccos\frac{\sqrt{yw}-k_0}
                              {\sqrt{(1+y)(1+w)}} .
\]
This follows by projecting the two unit side normals to the
tangent plane. The feet are on the sides by the all-wall
projection. Each angle is at least \(\arccos(x/(1+x))\).
Hence for \(\ell\ge5\)
\[
 x\ge\frac{\cos(2\pi/\ell)}{1-\cos(2\pi/\ell)} .
\]
The right side is \(1/\sqrt5\) at five and at least one from
six on. In particular a maximizing polygon with at least six
sides has at most two retaining components.

There is a sharper argument using two consecutive sides. Order
the component energies \(e_T=f_T^\top C_T f_T\) as
\(e_1\le e_2\le\cdots\le e_r\), so \(\sum e_j<1\).
Assume \(r\ge3\). By (5) a side missing component \(j\) has
\(B_c^2\le e_j\). Hence every squared offset is at most \(e_3\),
and any side whose squared offset exceeds \(e_2\) must touch
both of the first two components. No two such sides are
consecutive, since they would make a cycle in the spherical
diagram at their corner. Consequently at each corner
\[
    \frac{B_c^2+B_d^2}2\ \le\ \frac{e_2+e_3}2
       \le \frac{e_2+(r-2)e_3}{r-1}<\frac1{r-1}.
\]
The angle \(D_k(y,w)\) is at least
\(d_k((y+w)/2)\), where \(d_k(t)=\arccos((t-k)/(1+t))\),
since at fixed sum the cosine increases with the product.
Thus **each** turn exceeds \(\arccos((1-(r-1)k)/r)\).
This already excludes \(r\ge4\) for a pentagon.

For \(r=3\) a pentagon has at most two squared offsets above
\(e_2\). If any side misses the first component, the sum of the
five squared offsets is at most \(e_1+2e_2+2e_3<2\).
But \(d_0\) is decreasing and convex by the derivative below.
Applying Jensen to the five consecutive averages gives a sum
of squared offsets at least \(5/\sqrt5=\sqrt5\).
Thus all five sides touch the first component. Every corner
then has cosine at least \(1/n\). To see this, take the path
between the two side nodes through the first component.
Clearing its \(s\) internal nodes with all bond magnitudes
replaced by \(1/2\) gives cosine \(1/(s+2)\): the inverse
path Gram on the internal nodes has end diagonal \(2s/(s+1)\)
and end-to-end entry \(2/(s+1)\), by the tridiagonal recurrence.
Increasing bond magnitudes can only increase the inverse entries
by the nonnegative Neumann series. Clearing the remaining
nodes subtracts nonnegative corrections from off-diagonal
entries and reduces the squared lengths. The cosine is therefore
at least \(1/(s+2)\ge1/n\).

In dimensions nine and ten this makes every turn greater than
\(\arccos((1-2/n)/3)>2\pi/5\), a contradiction. Hence **every
equal-price maximizing polygon with at least five sides in
dimensions nine and ten has at most two retaining components**.
The three-face path test above remains useful with unequal
prices, using only four neighboring prices.

### At least six sides in dimensions nine and ten

In these two dimensions a maximizing polygon with at least six
sides must in fact have **connected** support. It remains to
rule out two retaining components. We show every turn exceeds
\(\pi/3\) in that case. For a corner with sides \(c,d\) put
\(x=B_c^2,\ y=B_d^2\) locally. If both are below one this is
immediate. Otherwise take \(x\ge1\). The wall \(c\) touches
both components by (5). Thus \(J=S+c\) is connected of rank
\(m=n-1\), and \(c\) has degree two in it. Put \(K^J\) for
the unit dual Gram of \(J\). The dual calculation in (5) gives
\[
 K^J_{cj}=\frac{b_j}{\sqrt{1+b_j^2}},\qquad
 e_T\ge a_j\ge \frac{1-K^J_{cj}}{1+K^J_{cj}}\,x\qquad (j\in T).
 \tag{5a}
\]

First take \(J=A_m,B_m,D_m\). There is a component \(T\) of
\(S\) which is a simple chain of length \(b\) nodes such that
\(d\) misses the other component and the far tip \(j\) of \(T\)
satisfies \(K^J_{cj}\le1/\sqrt{b+1}\). For \(A_m\) choose the
side touched by \(d\), if any. It cannot touch both. The squared
correlation there is \((m-b)/(m(b+1))\) by the path inverse.
For \(B_m\) take the side away from the double bond, and for
\(D_m\) take the side away from the fork. In both cases the
squared correlation is \(1/(b+1)\). Indeed in the usual simple
root realization numbered from the long chain tip at 1, the
first and the \((b+1)\)-st duals are proportional to the first
coordinate vector and the sum of the first \(b+1\) coordinate
vectors. If \(d\) attaches to \(J\), the connected spherical
diagram \(J+d\) has rank nine or ten. The finite types in these
ranks are \(A,B,D\), and deleting a leaf to recover \(B_m\)
or \(D_m\) is possible only at the long chain tip of the same
family. Thus \(d\) misses the other component as claimed.

By (5) and (5a), \(\lambda^2 x+y<1\), where
\(\lambda^2=(1-K^J_{cj})/(1+K^J_{cj})\).
We need only consider \(y>1/3\), since otherwise
\(4xy<(1+x)(1+y)\). For \(b\ge2\), \(\lambda^2>1/4\), so
\[
 4xy-(1+x)(1+y)<4(1-y)(3y-1)-1-y=-12y^2+15y-5<0 .
\]
For \(b=1\), \(\lambda^2>1/6\), and the same difference is
less than \(-18y^2+23y-7\), nonpositive for \(y\le1/2\).
If \(y>1/2\), \(d\) must touch \(T\), since otherwise both
component energies would be at least \(y\). Its shared node
with \(c\) gives corner cosine at least \(1/3\). If
\(4xy\ge(1+x)(1+y)\) then \(\sqrt{xy}\ge1\) by AM–GM.
Replacing \(4xy\) by \(4(\sqrt{xy}-1/3)^2\) reduces it by
at least \(8/9\), greater than the maximum \(25/72\) of the
last quadratic. In every case the turn exceeds \(\pi/3\).

The only remaining connected type is \(J=E_8\) in dimension
nine. Here \(d\) must be isolated in \(J+d\), so every
\(X_j\ge\sqrt y\). Write \(L,M\) for the tips of the arms of
length four and two. They belong to different components of
\(S\). The table lists the two contact contributions \(q\)
for \(c\), and the squared correlations with these tips.
The index on an arm counts steps from the fork.

| Position of \(c\) | Contact contributions | \((K^J_{cL})^2\) | \((K^J_{cM})^2\) |
|---|---|---|---|
| Long 1 | \(3/8,3/5\) | \(5/8\) | \(4/5\) |
| Long 2 | \(1/3,5/8\) | \(2/3\) | \(3/4\) |
| Long 3 | \(1/4,2/3\) | \(3/4\) | \(2/3\) |
| Medium 1 | \(1/4,5/7\) | \(4/7\) | \(7/8\) |

For a direct derivation the diagonal at a node of a tree with
simple bonds is \((1-\sum D/4)^{-1}\), where \(D\) ranges over
the neighbor diagonals in the branches after removing the node.
This is the scalar Schur complement. It gives
\((C_J)_{LL}=4,\ (C_J)_{MM}=8\). The contributions are the
branch diagonals at the contacts divided by four, and the last
two columns use
\((K^J_{cj})^2=1-(C_S)_{jj}/(C_J)_{jj}\).
In each row the two multipliers of \(x\) in (5a) sum to more
than \(3/20\), by substitution. Thus \(x<20/3\). On the other
hand \(f_c>0\) gives
\[
      x>\frac{(\sqrt{q_1}+\sqrt{q_2})^2}{1-q_1-q_2}\,y>20y
\]
in each row. Hence \(y<1/3\), again sufficient. This completes
the turn comparison and excludes six or more sides when
there are two retaining components.

### Connected support and the exceptional extensions

For \(n=9,10\), suppose now that \(S\) is connected. We prove
that a turn of at most \(\pi/3\) can occur only in dimension
nine, with \(S=D_7\) or \(E_7\), and one side extending \(S\)
to \(E_8\). In particular **a maximizing polygon in dimension
ten has at most five sides**. The entire argument here still
requires equal prices.

Write \(x=B_c^2,\ y=B_d^2\) at the corner. If neither side
touches \(S\), both are below one. Suppose just \(c\) touches
and put \(J=S+c,\ m=n-1\). We have \(X_j^2\ge y\) at every
node and (5a) at every node for \(x\). If \(J\) is a classical
type \(A_m,B_m,D_m\), there are two tips \(i,j\) of \(S\) with
\[
             K^J_{ci}\le 1/\sqrt m,\qquad K_{ij}<2/5 .
\]
Indeed \(c\) is a leaf. For \(A_m\) take \(i\) at the other
end, giving \(1/m\), and for \(B_m,D_m\) take one long chain
tip and the opposite special tip (a fork leaf in \(D_m\)),
one of which is \(c\). These give \(1/\sqrt m\) by the simple
root coordinates above. Inside \(S\) use the corresponding two
ends, giving \(1/(m-1)\) or \(1/\sqrt{m-1}\).
Write \(\lambda=\sqrt{(1-K^J_{ci})/(1+K^J_{ci})}>11/16\).
The two unit duals in \(S\) give
\(\lambda^2 x+y\le X_i^2+X_j^2<1+K_{ij}<7/5\).
But a turn of at most \(\pi/3\) would imply
\(4xy\ge(1+x)(1+y)\), so \(3y>1\) and
\[
 \lambda^2 x+y\ge\lambda^2\frac{1+y}{3y-1}+y
     \ge\frac{1+\lambda^2+4\lambda}{3}>\frac75
\]
by AM–GM.

If both sides touch \(S\), then \(S+c+d\) is a connected
diagram of rank \(n\), with \(c,d\) leaves. For \(A_n\) these
are the opposite ends. For \(B_n\) they are also the opposite
ends. For \(D_n\) they are either the two fork leaves or a fork
leaf and the long tip. Except for the two fork leaves,
\(S=A_{n-2}\) and we can take opposite ends \(i,j\) of \(S\)
as the respective far tips in \(S+c\) and \(S+d\). One of
these two diagrams is \(A_{n-1}\), so (5a) gives, after
interchanging the sides if necessary,
\[
       \frac79 x+\left(\frac{11}{16}\right)^2 y
             \ \le\ X_i^2+X_j^2< 1+\frac17 .
\]
This gives \(\sqrt{xy}<1\) by AM–GM and hence a turn above
\(\pi/3\). For the two fork leaves both single extensions
are paths, so \(x,y<9/7\), and their common neighbor gives
corner cosine at least \(1/3\). Here
\(2(\sqrt{xy}-1/3)<1+\sqrt{xy}\le\sqrt{(1+x)(1+y)}\),
again sufficient.

It remains to examine \(J=E_8\) with \(c\) a leaf and \(d\)
untouched. If \(S=A_7\), \(c\) is the short tip, attached at
node \(j=3\) of the path. Let \(i=7\) be the long tip. Then
\(q_j=15/16,\ K_{ij}^2=3/35,\ (K^J_{ci})^2=9/16\).
Indeed \((C_S)_{jj}=15/4,\ (C_S)_{ii}=7/4\) and
\((C_J)_{ii}=4\). Thus \(x>15X_j^2\ge15y\) by \(f_c>0\),
and \(x/7\le X_i^2<1\) by (5a).
If \(4xy\ge(1+x)(1+y)\), then \(y\ge(1+x)/(3x-1)>2/5\)
and \(3x^2-16x-15>0\), giving \(x>43/7\). The squared
projection onto the two unit duals in \(S\) would be at least
\[
 X_i^2+\frac{(X_j-K_{ij}X_i)^2}{1-K_{ij}^2}
   > \frac{43}{49}+\frac{17-2\sqrt{42}}{32}>1,
\]
impossible. The other two leaf deletions of \(E_8\) yield
\(D_7\) and \(E_7\), as claimed. This leaves those cases open.

### A limit on the local argument in dimension nine

The \(E_7\) exception survives even **all** rank-seven height
comparisons on the retaining and side walls of one hexagon.
Here is an explicit local configuration. Its chamber has infinite
volume. The chosen center is interior after perturbation, and
there is no claim that it is an incenter. A proof for compact
chambers can still use other walls or the choice of center.

Take the orthogonal sum of the positive definite span of \(S=E_7\)
and a Lorentz three-space. Number the nodes of \(S\) by
\((j,a,b,t,u,l,q)\), with paths \(j,a,b,t\) and \(t,u,l\)
and single edge \(t,q\). All bonds are simple. Use \(\omega_i\)
for the duals of these unit normals, \(U_i=\omega_i/\|\omega_i\|\).
Take a unit future point \(o\) in the three-space. In cyclic order
at angles separated by \(\pi/3\) take six Euclidean unit vectors
\(v\) in \(o^\perp\) in that space, alternating types \(c,d\).
Put
\[
 x=(5+4\sqrt2)/3,\qquad y=\sqrt2/3,\qquad
 M(v,h)=\sqrt{1+h}\,v+\sqrt h\,o .
\]
For the three \(c\)'s use original normals
\((M(v,x)-\omega_j)/2\), for the three \(d\)'s use \(M(v,y)\).
The \(c\)'s are unit since \((C_S)_{jj}=3\). They touch only
\(j\) in \(S\), by simple bonds. Consecutive \(c,d\) are
orthogonal since \(4xy=(1+x)(1+y)\). The contacts between two
\(c\)'s, two \(d\)'s, and opposite \(c,d\) respectively are
\[
       1/\sqrt2,\qquad (1+\sqrt2)/2>1,\qquad
       3\sqrt{xy}/2>1 .
\]
In the face retaining \(S\) the projected normals are exactly
the six \(M\)'s. Consecutive lines meet at right angles and
all nonconsecutive pairs are disjoint. This is a compact right
hexagon. For example in the Klein disk about \(o\) the support
distances alternate between \(\sqrt{x/(1+x)}\) and
\(\sqrt{y/(1+y)}\), with product \(1/2\). Both are strictly
between \(1/2\) and one, so each perpendicular foot is on its
side and the consecutive intersections give the hexagon.

Start at
\[
       z=o-\tfrac9{25}(U_j+2U_u).
\]
Here \(W_S=1,\ -z^2=4/625\) since \(U_j\cdot U_u=2/3\).
Among the \(S\)-wall heights only \(f_j,f_u\) are nonzero,
both equal to \(9/(25\sqrt3)\). The other heights are
\(f_c=(\sqrt x-21\sqrt3/25)/2>0,\ f_d=\sqrt y\).

Every spherical seven-set in these thirteen normals lies in
one of the following two kinds of spherical nine-sets.

* With at most one \(c\), it lies in \(I=S+c+d\) for consecutive
  \(c,d\), of type \(E_8+A_1\). This uses the disjointness of
  any two \(d\)'s.
* With two \(c\)'s, it must omit \(j\) since their triangle
  with \(j\) is indefinite. It lies in
  \(I'=(S-j)+c+c'+d\) with the common neighboring \(d\), of
  type \(E_6+B_2+A_1\). Three \(c\)'s are already indefinite.

For the first case \(W_I=1+x+y\), so we must verify that
deleting two nodes costs at least \(x+y\). The loss is the
squared norm of the projection onto the span of their unit
duals in \(I\). The pair \(c,d\) gives equality. For the
seven old nodes \(r\in S\) the following rows follow by
multiplying by the \(E_7\) Gram, or by the tree recurrence.
\[
\begin{array}{c|rrrrrrr}
  r&j&a&b&t&u&l&q\\\hline
  (C_S)_{rr}&3&8&15&24&12&4&7\\
  A_r=(C_S)_{rj}&3&4&5&6&4&2&3\\
  D_r=(C_S)_{rj}+(C_S)_{ru}&7&12&17&22&16&8&11
\end{array}
\]
Write \(Y_r\) for the height at the unit dual of \(r\) in \(I\).
By block inversion
\[
    X_r=\frac{9D_r}{25\sqrt{3(C_S)_{rr}}},\qquad
    Y_r=\frac{A_r\sqrt{x}+9D_r/(25\sqrt3)}
                    {\sqrt{(C_S)_{rr}+A_r^2}}.
\]
In particular \(X_r>4/5\), \(Y_r>\sqrt x\), and
\(Y_r>203/100\) except at \(l,q\). At these two
\(Y_l>1919/1000,\ Y_q>1984/1000\). These bounds follow by
substitution using, for example,
\(14142/10000<\sqrt2<14143/10000\) and
\(17320/10000<\sqrt3<17321/10000\), and squaring the positive
denominators. Deleting \(c,r\) costs \(x+X_r^2>x+y\).
Deleting \(d,r\) costs \(y+Y_r^2>x+y\).
Any pair in \(S\) containing a node other than \(l,q\)
costs at least \((203/100)^2>x+y\). Finally the pair \(l,q\)
has unit dual correlation \(10/\sqrt{128}\), and the projection
on their sum alone costs at least
\[
       \frac{(Y_l+Y_q)^2}{2(1+10/\sqrt{128})}>x+y.
\]

For the second case \(0<f_c<11/50\). The energy of the
two \(c\)'s is \(2 f_c^2/(1-1/\sqrt2)<1/3\). Omitting
\(d\) therefore leaves squared height at most
\(1-X_j^2+1/3<1\). With both \(c\)'s and \(d\) present,
at most four nodes remain from \(E_6\). Their inverse diagonal
at \(u\), if present, is at most four by the tree recurrence
on paths and the four-node fork. Thus the squared height is
at most
\[
             4/625+1/3+y+4f_u^2<1 .
\]
This proves strict comparison with every other spherical
seven-set. Perturb \(z\) by subtracting a sufficiently small
positive multiple of the sum of the duals in \(S\).
All wall heights are now strictly positive and the finitely
many strict comparisons persist. Every wall is a facet by
the all-wall projection. For the volume qualification, the
future null vector \(o-U_u\) has strict inequalities at all
six side walls, since \(\sqrt{x}>(C_S)_{ju}/\sqrt{(C_S)_{uu}}\).
Perturb \(U_u\) on the unit sphere toward a positive combination
of all the duals. This gives an open set of ideal directions
with all inequalities strict, hence infinite volume.

## Combining the exchange and the price test

For arbitrary prices put \(t_i=p_P a_i\), \(v_c=p_P B_c^2\)
and \(\lambda_{ic}=\sqrt{1+b_i^2}-b_i\), with \(b_i\) computed
for side \(c\). Write \(p'=p_{S+c-i}\). The exact loss satisfies
\[
 (1+b_i^2)(1+B_c^2-p'/p_P)\le (X_i+b_i B_c)^2 .
\]
Bound \(2X_i B_c\) above by
\(X_i^2/\lambda_{ic}+\lambda_{ic} B_c^2\). Rearrangement gives
\[
       t_i\ \ge\ \lambda_{ic}^2 v_c+
             \lambda_{ic}\sqrt{1+b_i^2}\,(p_P-p').          \tag{6}
\]
In particular this is sharp at equality in (5) for equal prices.
It also holds if \(p'>p_P\), without assuming a two-contact
ceiling. The inequalities \(t_i\ge L_i(p)\) from (3) apply to
these **same** variables, and \(\sum_i d_i t_i<p_P\).

To eliminate all the \(t_i\) directly, take nonzero budget
weights in (1), possibly different for each side. Then (6)
gives \(v_c<U_c(p)\) where
\[
 U_c(p)=
 \frac{p_P+\sum_i d_i\lambda_{ic}\sqrt{1+b_i^2}\,
                         (p_{S+c-i}-p_P)}
      {\sum_i d_i\lambda_{ic}^2}.
\]
For any corner with adjacent sides \(c,d\), let \(k\) be a lower
bound on its cosine. Use the function \(d_k\) defined below and
at that corner fix \(h>0\), \(\omega=-d_k'(h)>0\). Applying its
tangent to \((v_c+v_d)/(2p_P)\), as justified below, gives the
necessary inequality
\[
     \sum_{\rm corners}\omega\,\frac{U_c(p)+U_d(p)}2
       > p_P\left(\sum_{\rm corners}(d_k(h)+\omega h)-2\pi\right).
\]
The weak reverse inequality is therefore another sufficient
linear price test. The coefficients are fixed by the tests,
including the bounds on corner cosines, and the one price
vector must still cover all maximizing classes.

## Quadrilaterals with many isolated retaining walls

Suppose \(P\) is a maximizing quadrilateral at equal prices.
The following special cases allow arbitrary ambient labels.

* With \(r\ge7\) mutually orthogonal retaining walls, exactly one
  corner has positive cosine. For \(r\ge8\) there is no direct
  bond between consecutive side walls.
* With seven retaining components, all of rank at most two, if
  there is a direct bond then its label is three, both its side
  walls are orthogonal to \(S\), and the other three corners are
  right.

Here are details of the angular comparison. If a component
touches two consecutive side walls, the projected cosine is at
least \(1/3\) for an isolated node and at least \(1/4\) for a
two-node component. Indeed the correction in the numerator is
at least \(1/4\) in the first case and each projected length is
at most \(\sqrt{3/4}\). In the second case the inverse has
diagonal at least \(4/3\) and off-diagonal at least \(2/3\), so
the correction is at least \(1/6\) and each projected length at
most \(\sqrt{2/3}\). At any one corner there can be only one
such common component and it cannot coexist with a direct
bond, by the spherical forest condition.

The following comparison will be useful. Select \(R\ge6\)
components each touched by at most two of the four side walls.
Let \(w\) denote the third largest of the four squared offsets.
At most two selected components touch a side attaining \(x\).
Each of those two is untouched by at least one of the three
largest sides. Thus
\[
                         (R-2)x+2w<1.                       \tag{7}
\]
For each corner take a lower cosine \(k\) between zero and
\(1/\sqrt3\). Put \(t=1/R\) and
\[
 d_k(t)=D_k(t,t)=\arccos\frac{t-k}{1+t}.
\]
Then necessarily
\[
                         \sum_{\rm corners} d_k(t)<2\pi.   \tag{8}
\]
In fact \(D_k(y,v)\ge d_k((y+v)/2)\), since at fixed sum the
cosine increases with \(\sqrt{yv}\). The derivative
\[
 d_k'(t)=-\frac{\sqrt{1+k}}{(1+t)\sqrt{1-k+2t}}
\]
is increasing. Apply the tangent at \(t\). The positive weights
\(-d_k'(t)\) differ by a factor less than two, since
\((1+1/\sqrt3)/(1-1/\sqrt3)<4\). In the resulting weighted
mean of the four offsets, a side receives half the weights of
its two corners. Any two sides together have at most \(3/5\)
of the total weight. For opposite sides the fraction is \(1/2\).
For adjacent sides it is \(1/2\) plus half the difference of
the shared and opposite corner weights divided by their total
together with the two remaining weights, at most \(1/2+1/10\).
Thus the mean is at most \(3x/5+2w/5\), which is below \(t\)
by (7) and \(R\ge6\). Summing the tangents proves (8).

First suppose all \(r\ge7\) components are isolated. Since
\(x<1/5\), four positive cosines, all at least \(1/3\), would
make all four turns exceed \(\pi/2\). Two components each touched
by at least three sides would force four such corners, since
their common corners cannot overlap. Discard at most one
component and use \(R=6\) in (8). Two positive cosines would
allow lower cosines \(1/3,1/3,0,0\), whose angles at \(1/6\)
sum to exactly \(2\pi\). This is impossible. At least one
positive cosine is necessary by the angle defect of the
hyperbolic quadrilateral. Now every component is touched by at
most two sides. With \(r\ge8\) a direct bond would allow
\(R=8\) and lower cosines \(1/2,0,0,0\). The angle sum at
\(1/8\) exceeds \(2\pi\) since
\(\arcsin(3/9)>3\arcsin(1/9)\), by strict convexity.

Finally take seven components of rank at most two with a direct
bond. A component touched by three or more sides would give
two further cosines at least \(1/4\). At \(x<1/5\), the direct
corner and the fourth corner have turns summing to more than
\(\pi\), since their cosines are bounded above by \(-1/4\)
and \(1/6\). The two further turns each exceed \(\pi/2\).
Consequently (8) applies with \(R=7\). A second positive
corner gives lower cosines \(1/2,1/4,0,0\). At \(1/7\) the
turn cosines are \(-5/16,-3/32,1/8,1/8\), whose angles sum
to more than \(2\pi\) by convexity of \(\arcsin\) on positive
arguments. If the direct label exceeds three or either wall
at that corner touches \(S\), the direct cosine is at least
\(1/\sqrt3\), by shortening a projected normal in the latter
case. At \(1/7\) its turn cosine is at most
\((1-7/\sqrt3)/8<-3/8\). Again the sum exceeds \(2\pi\)
with three other lower cosines zero. This proves the claims.

The argument leaves triangles, quadrilaterals with other
supports, and possibilities with few retaining components.
No complete choice of prices covering dimensions nine and ten
is asserted. A computation using (4) would need a uniform
description of all relevant neighboring prices and valid
contact bounds, including the unbounded dihedral family.

## Taking the maximum over nontriangles

Here is a separate price choice valid in both dimensions nine
and ten. It removes triangles from the maximizing class. Some
of the equal-price comparisons above are then lost.

At any edge \(E\), the polygons through it correspond to the
individual nodes \(i\) of its support \(I\), by deleting \(i\).
By the [whole group argument](compact_angular_groups.md#partition-the-directions)
at most three of these polygons are triangles. Let \(J\) consist
of the nontriangle directions, so \(|J|\ge n-4\). For any two
distinct \(i,j\in J\) the unit duals in \(I\) give
\[
      W_{I-i}+W_{I-j}
      \ \ge\ (1-K^I_{ij})W_E+(1+K^I_{ij})\delta,
      \qquad \delta=-z^2>0 .                               \tag{10}
\]
Indeed the two deletions together cost at most
\((1+K^I_{ij})(W_E-\delta)\) in the sum, by the largest
eigenvalue of the two-dual Gram.

One can always choose \(K^I_{ij}\le\sqrt{59/60}\). Use different
components if available. Otherwise the component containing
\(J\) has rank at least five, hence type \(A,B,D,E\).
Its inverse diagonal is at most 60. For \(A_s\) this follows
from the path formula, for \(B_s,D_s\) from the simple root
coordinates (at most \(2s\)), and for the exceptional types
from the \(E_8\) fork diagonal 60 and the arm diagonals above.
Deleting a node leaves every remaining diagonal at least one,
whereas it multiplies the diagonal at \(i\) by
\(1-(K^I_{ij})^2\) on deleting \(j\).

In particular
\[
       \max_{Q\supset E,\ |Q|\ge4} W_Q> W_E/240
\]
since \(1-\sqrt{59/60}>1/120\). Here \(|Q|\) is the number
of sides. Every triangle has smaller height than its edges,
so prices 240 for triangles and one elsewhere suffice. This
uses no bound on the dihedral labels.

At a vertex \(p\) of a maximizing nontriangle \(P\) with
incident polygon sides \(c,d\), write \(H^2=W_p\) and
\(R=1-W_P/H^2\). Every pair \(i,j\) from different whole
groups gives a nontriangle, so the squared energy on the span
of their two unit duals at \(p\) is at least \(RH^2\).
If \(h\) directions can be chosen in different groups and
different spherical components, summing this fact over all
pairs of the \(h\) directions gives
\[
                             R<2/h\qquad(h\ge2).             \tag{11}
\]
The directions are orthonormal and the total squared energy
is \(H^2-\delta\). Equivalently \(h\) can be the matching
number in the bipartite graph of groups and components, with
one edge per original node.

There is a fractional version. Use nonnegative masses \(m_{ij}\)
on unordered pairs from distinct groups, and
\(b_i=\sum_j m_{ij}\). Require
\(\operatorname{diag}(b_i)\preceq K_p^{-1}\), with \(K_p\)
the full vertex dual Gram. Then \(R<1/\sum_{i<j}m_{ij}\)
for positive total. Indeed the projection of a vector of
heights \(X_i,X_j\) on the two-dual span costs at most
\(X_i^2+X_j^2\). To see this, \(X_i\ge K_{ij}X_j\) and
\(X_j\ge K_{ij}X_i\) by the nonnegative inverse coefficients
after a deletion, so
\(2X_iX_j\ge K_{ij}(X_i^2+X_j^2)\). Use the two-by-two
inverse and then the weighted budget (1) at the vertex.

If the turn at this corner is at most \(2\pi/\ell\), where
\(\ell=|P|\ge4\), write \(a=\cos(2\pi/\ell)\) and let \(k\)
be the intrinsic corner cosine. With \(x=B_c^2,y=B_d^2\) in
the normalization \(W_P=1\), the angle formula gives
\(\sqrt{xy}\ge k+a(1+\sqrt{xy})\). Clearing the two side
walls in the polygon gives
\[
  \frac{R}{1-R}
      =\frac{x+y+2k\sqrt{xy}}{1-k^2}
      \ \ge\ \frac{2(k+a)}{(1-k)(1-a)},\qquad
             R\ge \frac{2(k+a)}{(1+k)(1+a)} .               \tag{12}
\]
Some corner must meet this turn threshold. A pentagon thus
requires a corner with \(h\le4\), and a polygon of six or
more sides one with \(h\le2\). In the latter case, if there
are at least three components, one component and one group
cover all directions. In fact there are at least three groups
since each has size at most four, and a minimum bipartite vertex
cover has size \(h\). This restricts possible maximizing corners
even when some of their other polygons are triangles.

## A restriction on products and on large meeting labels

**Claim.** A compact hyperbolic Coxeter chamber of dimension
at least seven cannot have only triangles and quadrilaterals
as its polygons. This concerns a chamber with the Coxeter
property, including any proven Coxeter section.

First a simple polytope all of whose polygons are triangles
or quadrilaterals is a product of simplices. At a vertex,
partition the incident walls into whole groups according to
the wall arriving on their release. Adjoin that arriving wall
to each group, to give disjoint sets of labels. Crossing an
edge omits a different label in just its own set. For that
group this follows from the simplex on the grouped directions.
For each other group, every corresponding polygon across the
edge is a quadrilateral, so the same wall still arrives.
Thus the sets of labels persist along every edge. Connectivity
and the ability to change any one omission give precisely all
vertices of the product and their facet incidences.

In a Coxeter chamber the side set \(A\) of each factor is an
ambient Lannér diagram, including a disjoint pair for a segment.
Every union of proper subsets of the factors is spherical.
The following proof uses only these two facts and the Lorentz
signature, so it also applies to a subcollection of such
factors. Any two factors need a bond since they cannot span
orthogonal timelike subspaces. Use
\(d_A(x)=\max_{x\in A'\subsetneq A}(G_{A'}^{-1})_{xx}\).
If \(x\) has neighbors \(y_B\) in distinct other factors,
then
\[
                    d_A(x)\sum_B d_B(y_B)<4 .               \tag{13}
\]
Take simultaneous maximizing proper subsets, keep just the
displayed cross bonds and reduce them to simple bonds, then
use the Schur complement at \(x\). Decreasing the nonnegative
contact magnitudes preserves positive definiteness by testing
on absolute values.

### Factors of dimension at least three

Use the [small Gram calculations and incompatible pairs](compact_angular_surplus.md#two-small-gram-calculations).
Every factor has dimension at most four, and at most one has
dimension at least three. A four-simplex cannot coexist with a
triangle by the [five-node and triangle comparison](compact_angular_sections8.md#small-chamber-bounds-used-below).
Its unique possible cross endpoint has \(d_A\ge8/5\), so by
(13) it can service at most two segment factors.

For a tetrahedron \(A\), all \(d_A\ge2\) and at most two nodes
have \(d_A<4\). Indeed the endpoints of a five have diagonal
above four in a connected triple containing the five, and the
endpoints of a four on a cycle have diagonal at least four in
their centered triples. The tree and cycle alternatives are
the ones in the small Gram calculations. Thus there are at most
two other factors by (13).

In fact a tetrahedron and a triangle \(B\) cannot coexist.
Any cross endpoint \(y\in B\) has \(d_B(y)<2\), hence both
its incident labels are at most three. There is at most one
such node, since a hyperbolic triangle has a label above three.
It has \(d_B(y)=4/3\). A cross endpoint \(x\in A\) therefore
has \(d_A(x)<3\), forcing a four-cycle with one double bond
and \(x\) off the double bond. For this threshold, a node
on a triple containing a five has diagonal at least
\((5+\sqrt5)/2\); the far tip of a path \(5,3,m\), \(m\ge4\),
has diagonal at least three on its last triple. The two eligible
nodes on the four-cycle are adjacent, so they cannot both
attach to \(y\). By (13) and the actual bond version of the
same test the unique cross bond is simple.

Eliminating the rest of \(A\) leaves pivot
\(-(1+2\sqrt2)/4\) at \(x\), by the small Gram calculation.
At \(y\) the incident labels are \(2,3\) or \(3,3\).
In the former case the opposite label is at least seven, so
the pivot is at most \(1-1/(4\sin^2(\pi/7))<-2/7\),
using \(\cos^2(\pi/7)>29/36\) from
\(\cos t\ge1-t^2/2,\ \pi<22/7\). In the latter case the
opposite cosine \(w\) is at least \(1/\sqrt2\), giving pivot
\(1-1/(2(1-w))<-2/7\). The product of the two negative
pivots exceeds \(1/4\), producing a forbidden negative
definite plane. This proves the exclusion.

### Triangle factors

Call a triangle node weak if its \(d\) is below two.
It then has \(d=4/3\), and at most one node of a triangle is
weak. Every bond between triangle factors needs a weak end
by (13). Select one bond per pair of triangle factors and
charge one unit to its weak end, splitting equally if both
ends are weak. At most one unit is charged to each triangle.
Indeed a weak node can touch at most two other triangle factors,
and if it touches two, both targets must be weak since
\((4/3)(2+4/3)>4\). Thus there are at most three triangles.

With three triangles every charge equals one. If a selected
bond is weak at both ends, each incident triangle needs a
second such bond to reach one. This forces a forbidden cycle
on the three weak nodes. Otherwise the selected bonds point
cyclically from weak to nonweak nodes. In each triangle the
two endpoints used must be adjacent. If the weak node has
incident labels \(2,3\), the other two nodes have \(d>4\)
by the opposite label at least seven, so neither could have
been used. Thus the selected bonds and the internal adjacencies
form a cycle on a union of proper subsets. Its all-ones
quadratic form is nonpositive, a contradiction.

Each triangle can touch at most four other factors, by (13)
with two contacts allowed at the weak node and one at each
other node. With just one triangle the dimension is at most
six. With two triangles, dimension at least seven would require
exactly three segments. Each triangle must use all four places,
and their mutual bond joins their weak nodes, since a nonweak
target would leave the weak node no second place. The weak nodes
have two internal simple bonds each, as incident labels \(2,3\)
would leave the other two nodes unavailable.

The remaining neighbor of each weak node is on a segment.
These two segments must coincide. Otherwise select the weak
nodes, one other node of each triangle and both segment
neighbors. The two adjacent trivalent nodes, each with two
further leaves, already prevent positive definiteness (use
twos on the trivalent nodes and ones on the leaves).
Call the common segment \(D\), and the others \(E,F\).
In either triangle the nonweak nodes are joined by a heavy
bond, with one attached to a node of \(E\) and one to a node
of \(F\). These four selected nodes must be \(F_4\), by the
finite type list for a path with heavy middle bond. No fifth
node can join this connected spherical diagram. Hence the
selected endpoints of \(E,F\) are perpendicular to both
members of \(D\) and to every node of the other triangle.
The other triangle must use the opposite endpoints of \(E,F\),
so those too are perpendicular to \(D\). This contradicts
the required bond between segment factors.

### Only segments

Select one bond between each pair of segment factors. At
each endpoint of a segment at most three selected bonds
can end by (13). There are thus at most seven segments.
Suppose there are seven. At each segment \(i\) the other six
are split into triples according to which endpoint is used.
In a triple of segments say that a member agrees if its
two selected bonds use the same endpoint there.

For each pair \(i,j\) there must be a third segment \(k\)
such that \(i,j\) agree in their triple and \(k\) disagrees.
Otherwise choose the endpoints of the \(ij\) bond and all
the other endpoints needed to realize both their degrees
three at once. The choices are consistent in the absence
of such a \(k\), giving the forbidden adjacent trivalent
nodes or a cycle. Each witness triple accounts for only one
pair. The total number of agreements in triples is
\(7\cdot2\binom32=42\), exactly twice the number of pairs.
Consequently each pair has a unique witness and every
remaining triple has zero agreements.

Fix \(i\) with triples \(A,B\) of neighbors. Each \(j\in A\)
uses its endpoint toward \(i\) for exactly one other member
of \(A\), by the unique witness for \(ij\) and the impossibility
of three agreements. Its third bond there goes to some
\(k\in B\). In the triple \(i,j,k\), member \(i\) disagrees
and \(j\) agrees, so \(k\) agrees. By the same count for \(B\)
these three choices form a bijection \(A\to B\). Select
the endpoint of \(i\) toward \(A\) and the endpoints of all
six others toward \(i\). This realizes three arms of length
two with a common center. Even with only simple bonds this
is singular, by testing on weights three at the center, two
on the first nodes and one at the tips. This final contradiction
proves the claim.

### A consequence for the pooled labels

In dimensions nine and ten any pair of walls with meeting
label at least six retains a compact Coxeter section of
dimension \(n-2\). Indeed no spherical triple can connect the
pair to a third node, so all its side walls are orthogonal
to the pair. The projected normals therefore remain original
unit normals. By the claim this section contains a polygon
of at least five sides. If \(L\) is the largest squared height
among all such polygons, every such pair \(A\) satisfies
\[
                          \delta+f_A^\top C_A f_A\le L.
\]
This controls its whole inverse energy despite the unbounded
label. The same reasoning cannot be used on an arbitrary
facet since its projected angles need not be Coxeter angles.

## Every facet contains a polygon with at least five sides

We prove this for any facet of a compact hyperbolic Coxeter
chamber in dimension nine or ten. The proof below concerns
the original normals. The facet need not be Coxeter. Suppose
the claim fails. As above, the facet is a product of simplices.
Denote its retaining wall by \(R\) and the separate sets of
original side walls of its factors by \(A,B,\ldots\).

Every proper selection, meaning a proper subset of each factor,
meets together with \(R\). Each factor is of one of two kinds:

* its side set \(A\) is itself Lannér, called an ordinary
  factor in this argument;
* \(U=\{R\}\cup A\) is Lannér, called a completed factor.

Indeed a minimal empty subset of \(\{R\}\cup A\) includes all
of \(A\). The [order bound](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls)
gives dimensions at most four and three respectively. The
ordinary factors have total dimension at most six by the
preceding proof. Hence the completed factors contribute at
least two dimensions.

For each factor \(A\) let \(M_A\) be the maximum of
\(\beta^\top G_{A'}^{-1}\beta\) over proper subsets
\(A'\subsetneq A\), using the contacts \(\beta\) of \(R\)
with \(A'\). By selecting all maxima simultaneously and
discarding bonds between factors we have
\[
                       \sum_A M_A<1 .                       \tag{14}
\]
For any touched factor \(M_A\ge1/4\), and if \(A\) is an
ordinary triangle touched by \(R\), \(M_A\ge1/3\).
For a completed factor \(M_A=1-1/d_U(R)\), since a proper
subset of \(U\) keeping \(R\) omits an ordinary side. Hence
the costs for a completed segment, triangle and tetrahedron
are at least \(1/4,1/2,3/8\), respectively.

Each ordinary factor must have a bond to every other ordinary
factor and to each completed diagram, since the relevant
Lannér diagrams are disjoint and timelike. A bond to \(R\)
may serve several completed diagrams. If there is no bond to
\(R\), separate contacts into every completed factor are
necessary. Use (13) for ordinary factors, counting a contacted
completed factor with weight at least one when the contact is
to a side. The same Schur argument works on a completed
diagram \(U\) for contacts to distinct ordinary factors:
replace \(d_U(v)\) by the maximum \(\widehat d_U(v)\) on
deleting one side of the completed factor other than \(v\).
These deletions are compatible with arbitrary proper selections
from the ordinary factors.

### Removing the large ordinary factors

An ordinary four-simplex cannot occur. A second four-simplex
is already excluded. If any other factor has dimension at least
two, there is also a further factor by the dimension count.
Restricting to faces of the factors produces
\(\Delta^4\times\Delta^2\times\Delta^1\), excluded by the
[seven-face argument](compact_angular_small_facets.md#why-a-seven-face-cannot-be-a-prism-over-a-four-simplex-times-a-triangle).
Thus all the other factors would be segments, at least four.
The unique possible cross endpoint \(x\) of the four-simplex
can touch at most two separate segments. Consequently it has
to touch \(R\), at least two segments are completed, and at
least one segment is ordinary by (14). On a simultaneous
selection the two completed segments raise the inverse
diagonal at \(R\) to at least two. Keeping also a neighbor
in an ordinary segment gives Schur cost at \(x\) at least
\((8/5)(2+1)/4>1\), impossible.

An ordinary tetrahedron cannot coexist with a completed
tetrahedron. This is the [four-node against five-node calculation](compact_angular_eleven.md#three-simplex-factors)
using \(\widehat d_U\) on the completed side. To recall the
test, a cross bond requires \(\widehat d_U<2\) since the
ordinary endpoint has \(d\ge2\). Only the far simple tip of
the \(5,3,3,3\) path qualifies. The four-node endpoint then
has \(d<8/3\), forcing the four-cycle with one double bond,
at one of the two adjacent nodes off the double bond. Two
bonds would form a forbidden triangle, and one simple bond
leaves two negative pivots with product
\((1+\sqrt5)(1+2\sqrt2)/8>1/4\).

Thus if an ordinary tetrahedron occurs, the other ordinary
factors are segments. There are at most two by the tetrahedron
capacity above. Completed factors now have total dimension at
most three by (14). To reach eight dimensions there must be
two ordinary segments, exhausting both available cross
endpoints on the tetrahedron. Neither endpoint can also
touch \(R\) or a completed side, by (13). This is impossible.

From now on ordinary factors are triangles and segments, with
at most two triangles. Each segment can contact at most six
other factors individually, and each triangle at most four.

### A completed tetrahedron

Suppose first that two tetrahedra are completed. Their
contributions to (14) prevent any further completion or any
ordinary factor touching \(R\). Both have \(d_U(R)<4\). By
the [five-node shapes](compact_angular_eleven.md#diagram-tests)
and the [small Gram calculations](compact_angular_surplus.md#two-small-gram-calculations),
\(R\) is the far tip of a \(5,3,3,3\) path or the node
opposite the double on a five-cycle. In the cycle case
every other node has \(\widehat d_U\ge4\): a double endpoint
has its centered triple, and for either further node the
two deletions giving at least four cannot both be \(R\).
So no ordinary factor could contact that diagram. Each
tetrahedron must therefore be a path
\(u_1\overset5{-}u_2-u_3-u_4-R\), and write the other path
with \(v\)'s. The first two diagonals on the \(H_3\) formed by
\(u_1,u_2,u_3\) are above four, ruling out contacts at
\(u_1,u_2\). For the remaining nodes use the seven-node
path \(u_2,u_3,u_4,R,v_4,v_3,v_2\), discarding any extra
cross bonds. The diagonals at \(u_3,u_4\) on this path are
respectively \(3,15/4\). Neither can contact an ordinary
triangle by (13). They cannot both contact distinct ordinary
segments either. Two such neighbors would give adjacent
trivalent nodes in a spherical selection, using the two
indicated vertices of the path. Neither node alone can
support two segments. Hence the ordinary dimension is at
most one, a contradiction.

Now let there be just one completed tetrahedron, with diagram
\(U\). First suppose \(R\) is neither the far simple tip
of \(5,3,3,3\) nor the node opposite the double on the
five-cycle. Then \(M_A\ge3/4\) and there are no other
completed factors. At least three ordinary factors would be
needed to contribute the remaining five dimensions. In
fact at most two can contact \(U\):

* In a five-cycle delete the node opposite the double,
  leaving \(F_4\). In the fork with two simple leaves on
  the third node of \(H_4\), omit one such leaf other than
  \(R\), leaving \(H_4\). On a path \(5,3,3,t\), omit the
  last node if different from \(R\), leaving \(H_4\).
  No outside node may touch the remaining four. The omitted
  node can touch at most two ordinary factors since its
  \(\widehat d_U\) is at least \(3/2\) on a connected
  triple.
* In the remaining path cases \(R\) is the last node and
  \(t=4,5\). Omit the first node to leave \(B_4\) or
  \(H_4\). At most one ordinary factor can touch this
  block, since only the long simple tip of \(B_4\) admits
  attachment and two independent attachments there would
  make a fork with a double bond. The omitted node has
  \(\widehat d_U\ge2\) from its pair of label five, so
  can touch at most one other ordinary factor.

If \(R\) is opposite the double on a five-cycle, the earlier
cycle test leaves only \(R\) available. Here \(d_U(R)\ge2\),
so (14) permits at most one further completed segment, and
at most one ordinary contact at \(R\). This cannot give
dimension eight.

Finally suppose \(U\) is the path \(5,3,3,3\) with \(R\)
its far tip. In this case \(M_A=3/8\). Of its four ordinary
nodes the first two again have \(\widehat d_U>4\), and
the last two have \(\widehat d_U\ge(5+\sqrt5)/2,12/5\)
respectively, from the first and last subpaths. They cannot
both contact distinct ordinary factors: on deleting the
first node, simultaneous attachments at nodes three and
four would give adjacent trivalent nodes. Each can contact
at most one ordinary factor. Thus at most one ordinary factor
can be contacted away from \(R\).

If two more segments or one triangle are completed, (14)
permits no further bond at \(R\); there are at most five
completed dimensions and at most two ordinary dimensions.
If just one more segment is completed, at most one ordinary
factor can touch \(R\). To attain dimension eight there
would have to be two ordinary triangles, one contacted
solely at \(R\). With no further completion at least three
ordinary factors are needed. At most two can touch \(R\)
and both cannot be triangles, so again an ordinary triangle
would have to be contacted solely at \(R\). This is impossible:
the [five-node and triangle comparison](compact_angular_sections8.md#small-chamber-bounds-used-below)
applies verbatim to a contact at \(R\), since its maximizing
deletion omits an ordinary node. The pivot at \(R\) is
\(-(1+\sqrt5)/2\), and the unique cross bond has squared
cosine \(1/4\).

### A completed triangle

With no tetrahedron left, suppose a triangle is completed.
By (14) it is the only such triangle and at most one segment
is completed. In the four-node Lannér diagram \(U\) of the
triangle there is a connected triple containing \(R\) and
a heavy bond. Indeed this is immediate on a cycle, or when
\(R\) is within one edge of a heavy bond. A tree with the
only heavy bond at distance two from \(R\) would be a path
\(t,3,3\), \(t=4,5\) by the proper triple test, hence spherical.
The triple is \(B_3\) or \(H_3\). At most one ordinary
factor can touch it. Two attachments, one from each of
two such factors, would give a connected spherical diagram
of rank five containing this triple. It would have to be
\(B_5\), where only one extra node can touch the terminal
\(B_3\). The fourth node \(v\) of \(U\) has
\(\widehat d_U(v)\ge4/3\) on a pair, so can touch at most
two further ordinary factors. Consequently there are at
most three ordinary factors, hence at most five ordinary
dimensions. The only case reaching eight is a completed
triangle and segment, two ordinary triangles and one
ordinary segment.

In this case \(R\) cannot touch an ordinary factor by (14).
Each ordinary triangle must therefore touch four separate
factors. As before, the mutual bond goes between their weak
nodes, each of which has two internal simple bonds. The node
\(v\) must contact two ordinary factors, at least one of them
a triangle. The triangle endpoint must be weak, since
\((4/3)(2+1)=4\). But now \(v\) and that weak endpoint
can both be made trivalent in one selection. Keep an internal
neighbor of \(v\), the second ordinary target of \(v\), a
second node in the contacted triangle and the weak node of
the other triangle. If the second target is that same weak
node there is already a cycle, and otherwise at most two
nodes in either ordinary triangle have been used. This
contradicts sphericality.

### Only segments completed

If three segments are completed there is no ordinary contact
at \(R\). At least five ordinary dimensions are required.
If there is a triangle, there must be at least three ordinary
factors, so that triangle needs at least \(2+3=5\) separate
contacts, more than four. Otherwise each ordinary segment
needs at least \(4+3=7\) contacts, more than six.

If two segments are completed, all six ordinary dimensions
are needed. With six ordinary segments each has five ordinary
neighbors and must also contact \(R\) to reach both completed
diagrams. This violates (14). One triangle and four segments
exhaust the triangle's capacity even before reaching the
completed diagrams. With two triangles and two segments each
triangle would have to touch \(R\), violating
\(1/2+2/3>1\) in (14). At most one completed segment leaves
total dimension at most seven. This completes the proof for
facets.

## Two uses of the facet bound

Call a polygon long here if it has at least five sides.
In dimension nine or ten, with \(L=\max_{\rm long}W_Q\),
the facet bound gives \(f_i^2\le L-\delta\) for every original
wall. For any polygon support \(S\), split its energy into
its spherical components \(T\). A dihedral component of
label at least six has energy at most \(L-\delta\) by the
Coxeter section above. For every other component all entries
of the inverse Gram are at most 128. Indeed the diagonal
bounds used in (10) cover the classical and exceptional
simply laced cases and \(B\). In ranks up to four the
remaining cases are subpaths of \(F_4,H_4\), of determinants
\(1/16,(7-3\sqrt5)/32\), respectively. Each proper principal
minor is at most one, and both determinants exceed \(1/128\).
Use positive definiteness for the off-diagonal entries.
Consequently
\[
        W_S\le\delta+128(n-2)^2(L-\delta)<8192 L .
\]
Thus prices \(8192\) for triangles and quadrilaterals and one
for long polygons force a long maximizing polygon. The argument
gives no guarantee of six sides. In particular an exchange
from that polygon to a triangle or quadrilateral is **not**
covered by the equal-price bounds.

There are also two linear incidence tests on the existing
[walk observations](compact_angular_weighted.md). Let
\(V_{m,k}\) count the \(k\)-faces of all \(m\)-faces, with
each \(m\)-face weighted by its own walk weight. Use \(T_m,Q_m\)
for the corresponding numbers of triangles and quadrilaterals.
Every facet contributes at least its own weight to the count
of long polygons. Counting the same fact without walk weights,
every polygon occurs in \(n-2\) facets. Hence
\[
 V_{n-1,2}-T_{n-1}-Q_{n-1}\ge V_{n-1,n-1},\qquad
 (n-2)(f_2-T-Q)\ge f_{n-1}.                               \tag{15}
\]
The first row uses the columns
\(\mathrm{walks}_{m,\mathrm{face},2}\),
\(\mathrm{walks}_{m,\mathrm{triangle}}\),
\(\mathrm{walks}_{m,\mathrm{quad}}\) and
\(\mathrm{walks}_{m,\mathrm{face},m}\), at \(m=n-1\).
The second uses ordinary faces with the common multiplier
\(\delta/\sum_p H_p^2\). These are necessary inequalities
for dimensions nine and ten. No assertion for an arbitrary
seven-dimensional facet or for the eight-dimensional
regression chamber is needed.

## Counting failed exchanges

A stronger comparison uses long **corners**. In any simple
\(d\)-face \(X\) of the chamber, including the chamber itself,
put
\[
  V(X)=f_0(X),\qquad
  C(X)=\binom d2 V(X)-3T(X)-4Q(X).
\]
Here \(T,Q\) count triangular and quadrilateral polygons once
each, so \(C\) counts incidences of long polygons with vertices.
If \(X\) is not a product of simplices then
\[
    13 C(X)\ge5V(X).
    \quad\text{If in addition no facet of \(X\) is such a product,}\quad
    13 C(X)\ge10V(X).                                      \tag{16}
\]
No Coxeter assumption on \(X\) is used. We need the ambient
original walls and the bound of five on their minimal empty
intersections.

Fix a vertex \(p\) of \(X\), let \(I\) be its full ambient wall set,
and group the \(d\) directions of \(X\) by arriving wall \(h_i\)
on release of \(i\). For a set \(A\) of directions from pairwise
distinct groups consider the predicted vertex with wall set
\[
                   I_A=(I-A)\cup\{h_i:i\in A\}.
\]
The retaining walls of \(X\) stay in every set. If all choices
succeed, these are the vertices of a product of simplices. In
fact each group allows all choices of one omitted label among
the group and its arriving wall. Two choices differing in a
single omission share \(n-1\) walls and are adjacent. Such
changes already exhaust all \(d\) edges at each predicted
vertex. Connectivity gives all vertices, and their wall
incidences give the product.

Count all inclusion-minimal failed choices \(A\) at \(p\).
At least one exists for a nonproduct. If every facet is also
a nonproduct there are at least two. Indeed, for each direction
\(i\) apply the preceding argument in the facet retaining \(i\).
The groups there are the restrictions of the groups at \(p\).
This gives a minimal failure avoiding \(i\), so the intersection
of all the minimal failed choices is empty.

For a failure of size \(t\), every minimal empty set in \(I_A\)
contains all \(t\) arriving walls, since all smaller choices
succeed. Thus \(2\le t\le5\). For each pair \(i,j\in A\) take
the vertex \(q\) with wall set \(I_{A-\{i,j\}}\). The releases
of \(i,j\) there still bring in \(h_i,h_j\) by the successful
one-step extensions. These are distinct, so the polygon is
not a triangle. Its putative fourth vertex would have wall
set \(I_A\), which failed. Hence this is a long corner by
the [quadrilateral test](compact_angular_gale.md#reading-off-the-groups-and-quadrilaterals).
Give it weight \(1/\binom t2\), distributing one unit for the
failure over all its pairs.

Conversely fix a target long corner at \(q\), with directions
\(i,j\) and arrivals \(h_i,h_j\). Its failed fourth vertex has
wall set
\[
            J=(I(q)-\{i,j\})\cup\{h_i,h_j\}.
\]
Fix **one** minimal empty set \(F\subseteq J\). It contains
both new walls since either alone occurs at a neighbor.
For any contributing failure, \(J=I_A\), so the other \(t-2\)
arriving walls are in \(F-\{h_i,h_j\}\). This set has at most
three elements. Each choice of the \(t-2\) walls determines
at most one source and one failure. Indeed, on releasing each
of them singly at \(q\), its old wall enters by success of
the corresponding smaller exchange. Replacing all the chosen
walls by these old walls recovers \(I(p)\), and these old
walls together with \(i,j\) recover \(A\). Consequently the
total weight at the corner is at most
\[
                \sum_{t=2}^5
                \frac{\binom3{t-2}}{\binom t2}
                 =1+1+\frac12+\frac1{10}=\frac{13}5.
\]
This proves (16). For a corner with a minimal empty set of
size \(2,3,4\), the respective coefficients improve to
\(1,4/3,11/6\) by replacing three with \(|F|-2\).

In dimensions nine and ten the result on facets gives the
second inequality in (16) for the chamber. Its ordinary row
uses the common multiplier \(\delta/\sum H_p^2\). The first
inequality applies on each facet with any common nonnegative
weight on that facet. Thus for \(m=n-1\) the walk row is
\[
       13\left(\binom m2 V_{m,0}-3T_m-4Q_m\right)
            \ge 5 V_{m,0},                               \tag{17}
\]
where \(V_{m,0}\) is the column \(\mathrm{walk\_vertex}_m\).
The count does not permit weighting a source by its own
vertex height and a target by a different height. It also
counts pentagons at full value and does not imply existence
of a polygon with six sides.

The [row generator](compact_angular_long_corners.py) uses the
[rank-zero partition counts](compact_angular_flag_groups.md#one-equation-from-removing-one-edge)
for \(3T\), summing \(\sum_{a\in A}\binom a2\) against
\(\mathrm{fg\_part}_{0,A}\), and \(\mathrm{fg\_quad}_0\)
for \(Q\). The ordinary polygon row in (15) is multiplied
by three. The remaining comparisons use integer coefficients
as displayed. The eight-dimensional control uses only the
weaker chamber row in (16), since the facet theorem starts
in ambient dimension nine. It also checks the exchange count
on the measured chamber and the two facet formulas separately
on its nonproduct facets with unit weight. Such checks neither
impose the formulas on product facets nor certify the general
nonproduct theorems.

### A walk comparison for the unbounded labels

For \(n=9,10\) take \(m=n-2\) and put
\(C_m=\binom m2 V_{m,0}-3T_m-4Q_m\).
For a retaining pair of label at least six the section is
a compact Coxeter chamber of dimension at least seven, as
proved above. Apply the first inequality of (16) to it
with the pair walk weight. All other sections contribute
nonnegatively to \(C_m\). At each incident vertex the pair
of label at least six is a whole component, so every such
pair weight is counted with its full vertex multiplicity.

The original dihedral pool also includes components of
label five. At a pooled component write \(e\) for its
energy, \(s=f_1^2+f_2^2\) for its singleton sum and \(x\)
for the sum of the two squared axis heights. The
[walk identities](compact_angular_weighted.md#what-weight-to-use)
give \(s=2e-x\) and pair weight \(e-s\).
At label five,
\[
 e\le\frac{s}{1-\cos(\pi/5)}=(3+\sqrt5)s\le21s/4 .
\]
Thus \(e-21s/4\) is no greater than the eligible weight
in both cases, zero being eligible at five. Summing over all
pooled component occurrences with the same normalization,
\[
           52C_m+190\sum e-105\sum x\ge0 .                \tag{18}
\]
This uses only the existing energy and two axis columns for
each component count in the pool. No row (18) is asserted
in dimension eight since the sections there have dimension
six.

### Long corners persist under normalization

Write \(M=\sum_p H_p^2\) and \(V_n=\delta f_0\), before common
normalization. Then in dimensions nine and ten
\[
   13(192 C_{n-1}+C_{n-2})\ \ge\ 5(M-V_n).              \tag{19}
\]
Indeed at a vertex the energy of a spherical component other
than a pooled dihedral pair is at most 192 times the sum of
the squared wall heights there. To check the constant, bound
the largest eigenvalue of its inverse Gram by the trace. For
\(A_r,B_r,D_r\) the traces are \(r(r+2)/3,r^2,r^2-2r+2\).
For \(E_6,E_7,E_8,F_4\) they are \(104/3,73,192,32\).
These computations can be made by taking the coefficient of
\(x\) in \(\det(G+xI)\) divided by \(\det G\). Removing a
leaf with contact \(c\) gives the recurrence
\(D_T=(1+x)D_{T-i}-c^2D_{T-i-j}\), where \(j\) is its
neighbor, with products on disjoint unions and empty value
one. For \(H_4\), putting \(b=(3+\sqrt5)/8\), the ratio is
\((3-2b)/(1/2-3b/4)<192\). The \(H_3\) trace is smaller
by the positive diagonal correction in block inversion.

The singleton walk sum is exactly \(V_{n-1}\). On pooled
pairs use \(21/4\) times the singleton sum and bound the
summed remainder by \(13C_{n-2}/5\) by (18). This gives
\(M-V_n\le192V_{n-1}+13C_{n-2}/5\), and (17) gives (19).
By (16) we also have \(13 C_n\ge10V_n\).
Consequently
\[
 \sum_{\substack{Q\ {\rm polygon}\\ f_0(Q)\ge5}} f_0(Q)Z_Q^2
   =\sum_{m=2}^n C_m\ \ge\ \frac{5}{2496} M .
\]
The equality sums the walk identity over the long polygons.
The lower bound stays positive at \(M=1\) even if the
ordinary count weight tends to zero. It does not itself
contradict the angular inequalities.
