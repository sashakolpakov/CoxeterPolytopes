# A simultaneous displacement in several edge directions

This proposed inequality applies to every compact acute chamber at a
simple vertex. Only the test for exceptional contacts uses Coxeter
labels. It has no solver or dimension claim.

## One simplex of directions

At a vertex \(p\) write \(I\) for the old walls, \(n_i\) for their
unit outward normals and \(B\) for their Gram. Choose \(J\subset I\),
\(k=|J|\ge2\), and put \(K=I\setminus J\). Project off the span of
the normals in \(K\). The remaining old normals have Gram
\[
 G=B_{JJ}-B_{JK}B_{KK}^{-1}B_{KJ},\qquad C=G^{-1}.
\]
Their duals are the original unnormalized duals \(W_j\), \(j\in J\).
Write \(W\) for this matrix of columns. Thus \(W^\top W=C\).
Projection preserves nonpositive products between distinct remaining
normals by inverse positivity on \(K\).

Call a new wall exceptional if it meets each of the faces defined by
\(K\cup\{j\}\), \(j\in J\), possibly at different points. If no such
wall exists, some unit \(V\in\operatorname{cone}(W)\) has a feasible
displacement \(p-tV\) in homogeneous coordinates, with \(0<t<1\)
and a diagonal matrix \(D\) satisfying
\[
                    (1-t^2)G\preceq D\preceq G.                 \tag{1}
\]
In particular, for any nonzero \(y\) and diagonal sign matrix \(S\),
\[
              1-t^2\le\frac{y^\top Gy}{(Sy)^\top G(Sy)}.      \tag{2}
\]
If the unit normalization of \(G\) is \(I-A\) and its graph is
bipartite, take a top eigenvector of \(A\), undo the normalization
and flip one color. This gives \(t^2\ge 2\rho(A)/(1+\rho(A))\).
For two directions this recovers the distinct opposite wall estimate.

Indeed, for each \(V\) stop at the first new wall. The first contact
is before the ideal boundary by compactness. The active sets are closed,
since \(1/t\) is the maximum of finitely many linear functions
\(-V\cdot h/(-p\cdot h)\) of \(V\) over new unit normals \(h\).
These sets cover the simplex of directions obtained by normalizing
\(Wc\), \(c\ge0,\ \sum c_i=1\). Each set avoids a facet by hypothesis.
Label it by one avoided facet. Label the vertices of arbitrarily fine
triangulations by any covering set's label. Sperner's lemma and a
converging subsequence give \(k\) distinct active walls at one direction.
The resulting point is a vertex of the face on \(K\), sharing no
additional old walls with \(p\) by simplicity. Conversely, start at
**any** vertex of that face sharing no additional old walls with \(p\).
The ray to it has \(k\) distinct active walls, and the following
argument applies even if there are exceptional walls.

After projection and positive rescaling their normals have the form
\(p-(V+d_a)/t\), \(d_a\perp V\). Acuteness gives \(V+d_a\in
\operatorname{cone}(W)\) and \(d_a\cdot d_b\le-\delta\) for \(a\ne b\),
where \(\delta=1-t^2>0\). These \(k\) vectors \(d_a\) in dimension
\(k-1\) have a positive dependence \(\sum_a\lambda_a d_a=0\),
\(\sum_a\lambda_a=1\). A dependence with both signs would equate two
vectors with negative mutual product. A zero coefficient is impossible
by taking the product with the omitted vector. Thus the dependence is
unique up to scale, and the vectors span \(V^\perp\) inside the slice.
For \(z\in V^\perp\) there, write \(z=\sum_a\lambda_a r_a d_a\) with
\(\sum_a\lambda_a r_a=0\). Then
\[
 \|z\|^2=\sum_{a<b}\lambda_a\lambda_b(-d_a\cdot d_b)(r_a-r_b)^2
     \ge\delta\sum_a\lambda_a r_a^2.
\]
Cauchy applied to \(\|z\|^2=\sum_a\lambda_a r_a(d_a\cdot z)\)
gives \(\sum_a\lambda_a d_a d_a^\top\succeq\delta\,\mathrm{Id}_{V^\perp}\).

Write \(V=Wc\) with unit length. Every coefficient is positive,
since the average of the \(V+d_a\) lies in the interior of their
full dimensional cone. Put \(v=Cc>0\). Each \(V+d_a\) is a convex
combination of \(W_j/v_j\), since its product with \(V\) is one.
The mean coefficients are \(c_jv_j\). Convexity of squares now gives
\[
 W D W^\top \succeq \sum_a\lambda_a(V+d_a)(V+d_a)^\top
       \succeq\delta\,\mathrm{Id},\qquad D=\operatorname{diag}(c_j/v_j).
\]
In fact, retaining \(VV^\top\) gives \(D\succeq\delta G+t^2cc^\top\).
The matrix \(G-D\) has
nonpositive off-diagonals and annihilates \(v>0\). Scaling both sides
by \(\operatorname{diag}(v)\) gives a graph Laplacian, proving the second.

## Screening exceptional contacts

For a new unit normal \(h\) let \(u_i=-n_i\cdot h\) and
\(b(T)=u_T^\top B_{TT}^{-1}u_T\), with \(b(\varnothing)=0\).
An exception requires
\[
           b(I)>1,\qquad b(K\cup\{j\})<1\quad(j\in J).          \tag{3}
\]
Indeed \((-p\cdot h)^2=b(I)-1\), and each meeting gives a spherical
Gram. All contacts to old walls are finite. This still allows arbitrarily
large finite labels on isolated pairs. Keep the
[parabolic subset exclusion](compact_angular_affine.md) on the whole
column. Even if (3) holds, the projection \(\bar h\) off \(K\)
has square \(1-b(K)>0\). The point
\(p+(-p\cdot h)\bar h/(1-b(K))\) satisfies every original wall.
It lies on \(K,h\) and adds a nonnegative combination of their normals
to \(p\). Its squared displacement parameter is
\[
                        \frac{b(I)-1}{b(I)-b(K)}.             \tag{4}
\]
Thus for any proposed lower bound from (2) it suffices to exclude
only columns where (4) falls below that bound.

### Examples without exceptions

Number \(B_n\) along the chain with the four at the end, \(D_n\)
along the chain through the fork center \(n-2\) with leaves
\(n-1,n\), and \(E_8\) along the chain \(1,\ldots,7\) with node
eight attached to five. Each row also works with **one additional**
isolated old node, always in \(K\).

| Old component | Choice of \(J\) |
|---|---|
| \(D_9,D_{10}\) | \(1,5,n-1\) or \(n-6,n-4,n-2\) |
| \(B_9\) | \(1,5,9\) or \(3,5,7\) |
| \(B_8,D_8\) | \(1,5\) or \(4,6\) |
| \(E_8\) | \(1,5\) or \(3,5\) |

For each row the following sets separately lie in some \(K\cup\{j\}\).

* The fork with all three neighbors if present, and each internal
  node with two neighbors unless it lies between two indices of
  \(J\) at distance two.
* At such an intervening node, each of its two edges separately.
  The node is either a leaf of the indicated fork, the first of
  the last four nodes in \(B\), or the start of a four-node simple
  path toward node one that lies in a single test.
* The last four nodes in type \(B\).
* At each remaining leaf outside the fork and the double end, all
  nodes within graph distance three of that leaf. These include a
  four-node simple path starting at it.

Suppose (3) holds. At an internal node an attachment of label at
least four contradicts positivity on that node and two neighbors,
since \(1/2+1/4+1/4=1\). At a fork leaf use the full fork,
whose leaf inverse diagonal is two. At the double end in \(B\)
even a simple attachment gives the affine path \(3,3,4,3\)
or a larger cost. At a remaining leaf the four-node path has
endpoint inverse diagonal \(8/5\), so only four could be nonsimple.

For an intervening node the indicated fork or final \(B_4\) has
inverse diagonal two at the node. In the simple path case the
endpoint diagonal \(8/5\) rules out labels above four. A four at
the intervening node would force the two neighbors to be nonadjacent
to \(h\) by the separate edge tests. The node, its two neighbors
and \(h\) then form an affine star, excluded even though this star
need not be part of a single spherical test.

If a four attaches at a remaining leaf, no second attachment within distance
three is possible, since it would create a cycle in a spherical set.
Any other attachment must be simple. A second four gives an affine
three-node path, and a larger label on the isolated node fails
the spherical test containing the leaf and that node. A simple attachment
would give the affine
path \(3,4,3,3\) using that other node, \(h\), and the first three
nodes from the leaf. Alone the four gives an affine diagram. In
types \(D,E\) follow the arm to the fork and include its other two
neighbors, giving \(\widetilde B\). In type \(B\) use the chain
between the two fours, giving \(\widetilde C\).

If the isolated node receives a label at least four, there must also
be an attachment on the main component by \(b(I)>1\). This attachment
is now simple. It costs at least \(2/5\) by the tests above,
so the isolated label can only be four. Every internal node tested
with both neighbors, and every node tested as a fork leaf or the
first node of the terminal \(B_4\), costs at least \(1/2\),
incompatible with the isolated node. At any remaining internal node
the two neighbors with this length-two arm give an affine fork.
Additional contacts to those neighbors are impossible by the
separate triangle tests. Two remaining leaves would give
a simply laced cycle through \(h\). A single leaf gives the same
affine fork or chain as above with the arm extended by one node.

Thus all new bonds are simple. In \(D,E\) a nonspherical simply
laced diagram contains an affine subdiagram. Indeed a shortest cycle,
a four-leaf star in a tree or the path between two forks with two
leaves at each end suffices. For a tree with one fork the arm lengths
\(d_i\) give a nonpositive central pivot exactly when
\(\sum_i1/(d_i+1)\le1\) by path elimination. The sorted arms then
dominate one of \((2,2,2),(1,3,3),(1,2,5)\), each with zero pivot.
In \(B\) two attachments on the chain give
a simply laced cycle since the double end is unavailable. One internal
attachment gives an affine fork by following the chain to the double
end and taking the preceding neighbor and \(h\) as the other leaves.
An attachment only at the first node merely lengthens a spherical
chain, even with a further simple bond to the isolated node.
This contradicts (3) or compactness in every case.

For the triple \(a,a+2,a+4\) with \(a=n-6\) in \(D_n\), the old
inverse entries on these indices are \(2\min(i,j)\). Consequently
\[
 G=\tfrac14\begin{pmatrix}
  1+2/a&-1&0\\-1&2&-1\\0&-1&1
 \end{pmatrix},
 \qquad \rho(A)^2=\frac{a+1}{a+2}.
\]
The bound on \(\sqrt{1-t^2}\) is \(\sqrt{a+2}-\sqrt{a+1}\).
For \(D_9\), even with an extra isolated node, the squared norm
of the farthest functional in these three directions is therefore
at least \((\sqrt5-1)/2\) under the normalization below.

## A linear inequality on second moments

Keep the no-exception hypothesis. Write \(N\) for the projected
old normal matrix, so \(N^\top W=I\). Choose any nonzero signed
vector \(e\), normalize \(e^\top Ge=1\), and put
\[
     a=Ne,\qquad r=\sqrt{|e|^\top G|e|}\le1 .
\]
For the displacement above one has
\[
 u^2=\delta+(a\cdot tV)^2\le e^\top D e
                 = |e|^\top D |e|\le r^2 .                     \tag{5}
\]
In particular, attaining the spectral bound requires the displacement
to be perpendicular to the corresponding signed normal.

Let \(F=-z\cdot(\,\cdot\,)\) for a fixed interior center \(z\)
scaled to make the maximum of \(F\) on the chamber one. Put
\(H=F(p)\), let \(X\) represent \(F\) on the Euclidean span of \(W\),
and put \(q=a\cdot X\). The feasible displacement gives
\[
 H\le\sqrt\delta+X\cdot tV
 \le u\sqrt{1+q^2}+\sqrt{1-u^2}\sqrt{\|X\|^2-q^2}.
\]
Weighted Cauchy bounds \(H^2\) by the product of
\(u^2/r+(1-u^2)/(1+r)\le1\) from (5) and
\(r(1+q^2)+(1+r)(\|X\|^2-q^2)\). Thus
\[
             (1+r)\|X\|^2-q^2\ \ge\ H^2-r .                   \tag{6}
\]
At a farthest vertex the right side is \(1-r\). For the original
heights \(f_i=F(n_i)\) one has
\(\|X\|^2=f^\top B^{-1} f-f_K^\top B_{KK}^{-1}f_K\) and
\(q=e^\top(f_J-B_{JK}B_{KK}^{-1}f_K)\). Thus (6) is linear in
the common second moments. An upper bound for \(r\)
weakens it safely. The scalar fallback (4) alone does not establish
the directional estimate (5). For the projected foot in (4) one
can instead check (5) directly, replacing \(u^2\) there by
\[
 \frac{1-b(K)}{b(I)-b(K)}
 +\frac{(b(I)-1)(a\cdot\bar h)^2}{(b(I)-b(K))^2}.
\]
If this is at most \(r^2\) on every allowed exception column,
the same row (6) holds even when exceptions exist.

One can retain every test vector at once. With \(g=N^\top X\) and
\(E=\|X\|^2\), the family (6) is equivalent to
\[
 gg^\top+(H^2-E)G\ \preceq\
        \frac{1+E}{2}\bigl(sG+s^{-1}S G S\bigr)
        \qquad(s>0,\ S\text{ a diagonal sign matrix}).          \tag{7}
\]
Indeed, on each \(e\) minimizing over \(S\) replaces \(Se\) by
\(|e|\), since the off-diagonals of \(G\) are nonpositive. Minimizing
over \(s\) takes the geometric mean. Each fixed \(s,S\) gives one
semidefinite constraint, and any finite selection is necessary.

## A comparison without a maximum

For a pair \(p,b\) sharing exactly the walls \(K\), take the direction
from \(p\) to \(b\) as above. Now use any fixed interior functional
without normalization. In the proof of (6) replace \(\sqrt\delta\)
by \(H_b\sqrt\delta\) and \(1+q^2\) by \(H_b^2+q^2\). With
\(Z^2=H_p^2-E\), the shared squared height on the face, this gives
\[
        r(H_p^2+H_b^2)\ \ge\ (1+r)Z^2+q^2 .                   \tag{8}
\]
The roles can be reversed, using the actual projected Gram at \(b\).
This step uses the endpoint itself, so the single-foot fallback
does not justify (8) for arbitrary pairs.

For a polygon of size \(m\ge4\), all nonadjacent pairs qualify.
At each corner let \(k\) be the cosine of the plane angle and
\(X_1,X_2\) the heights of the unit duals. Taking the difference
of the two projected unit normals and normalizing gives
\(r^2=(1-k)/(1+k)\) and \(q^2=(X_1-X_2)^2/(2(1-k))\).
Sum (8) divided by \(r\) over ordered nonadjacent pairs and cancel
the \(m-3\) partners of every corner. This gives a single linear
comparison on the original second moments,
\[
 \sum_{p\ \mathrm{in\ polygon}}
 \left((1+r_p^{-1})Z^2+
    \frac{(X_{p,1}-X_{p,2})^2}{2r_p(1-k_p)}-2H_p^2\right)\le0 .
\]
It can be added across nontriangular polygons. No particular
partition into opposite pairs or parity assumption is required.

### Keeping the direction in the disk comparison

There is also a refinement of the [nonadjacent disk
comparison](compact_angular_disks.md#larger-disks-for-nonadjacent-vertices).
At each corner let \(N_1,N_2\) now denote the two projected **unit**
side normals. Put
\[
 L_p=\frac{N_1+N_2}{\sqrt{2(1-k_p)}},\quad
 u_p=F(L_p),\quad M_p=\frac{c}{1-k_p},
 \qquad c=\begin{cases}1&m=4,\\3/2&m\ge5.\end{cases}
\]
For nonadjacent \(p,b\) at least \(2c\) of the four cross products
are less than \(-1\) by disjointness of the sides. The others
are nonpositive. At the projected center \(o\) the tangent component
of \(L_p\) has length \(\sqrt{1+(u_p/Z)^2}\), since \(F=-Zo\cdot\)
on the plane. Thus with \(\eta_p=\operatorname{arsinh}(u_p/Z)\)
one obtains
\[
  \sqrt{M_p M_b}\ \le -L_p\cdot L_b\le\cosh(\eta_p+\eta_b).
\]
Consequently \(H_p^2+H_b^2\ge (1+\sqrt{M_p M_b})Z^2+q_p^2+q_b^2\).
Indeed \(u_p^2+u_b^2\ge Z^2(\cosh(\eta_p+\eta_b)-1)\), and
\[
 u_p^2=H_p^2-Z^2-q_p^2=\frac{(X_1+X_2)^2}{2(1+k_p)}.
\]
By concavity of \(s\mapsto\operatorname{arcosh}(\exp s)\),
\(\eta_p+\eta_b\ge(\operatorname{arcosh} M_p+
\operatorname{arcosh} M_b)/2\). The signed compensation argument
for nonneighbors therefore applies to \(u_p^2/Z^2\) instead of the
full squared radial sine. This uses the equal-coefficient bisectors
and their stated \(M_p\), independently of the optimized unequal
weights in the original comparison.

The scalar observations suffice. For \(0<k_0\le k_p\) and
\(E=H_p^2-Z^2\) use
\[
 q_p^2=\frac E2-\frac{X_1^2+X_2^2-E}{2k_p}
       \ \ge\ \frac E2-\frac{X_1^2+X_2^2-E}{2k_0}.
\]
Indeed \(X_1\ge k_p X_2\) and \(X_2\ge k_p X_1\) by nonnegativity
of the side heights. This implies \(X_1^2+X_2^2\ge E\) by the
two-dimensional Gram identity. Zero is always a lower bound on
\(q_p^2\), including when \(k_0=0\).

## Combining the inequalities

Use one interior center \(z\) and one farthest vertex \(p\).
Write \(F=-z\cdot(\,\cdot\,)/(-z\cdot p)\), \(x=p-z/(-z\cdot p)\).
Each certified step \(t\ge T>0\) gives
\[
      x\cdot V\ge L(T)=\frac{T}{1+\sqrt{1-T^2}},\qquad \|x\|<1 .
\]
This follows by applying \(F\) to the feasible point normalized to
unit hyperbolic length. For several sets \(J_a\), bound the product
of their unknown unit directions by \(\kappa_{ab}\), taking one on
the diagonal and zero between different components. For sets in the
same component, the norm of the orthogonal projection from one span
to the other suffices. Equivalently check
\(\kappa_{ab}^2 C_{aa}\succeq C_{ab} C_{bb}^{-1} C_{ba}\)
using blocks of the full old inverse indexed by the sets.
For every \(\alpha\ge0\) this gives the LP comparison
\[
            \sum_a\alpha_a L(T_a)\le\sqrt{\alpha^\top\kappa\alpha}.
\]
Orthogonal sets therefore cost at least \(\sum_a L(T_a)^2\) in
squared norm. Disjoint index sets in one component need not be
orthogonal. Alternatively keep the Gram of \(x,V_1,\ldots,V_m\)
positive semidefinite with these bounds on its entries.

The argument gives necessary inequalities only. No exhaustive check
of exceptional columns for other sets or types, optimization of their
joint prices, or exclusion of dimensions nine and ten is claimed.
