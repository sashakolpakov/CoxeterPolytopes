# The six edges off the order-four prism

Use the selected diameter endpoint \(p\) of type \(D_9\) in a compact
Coxeter nine-polytope, with stem numbered from one. Assume the
[opening reductions](compact_d9_opening_rows.md) and a long attachment
of order four at the second edge. In the [triangular prism](compact_shared_wall_prism_edges.md)
let \(Z\) be the other endpoint of the third edge. The three walls
\(n_1,n_2,W_2\) at \(Z\) form \(B_3\) and the other six form
\(S=D_6\) on \(n_4,\ldots,n_9\). Write \(P\) for the six-face
retaining \(B_3\).

**Claim.** At most one of the six edges of \(P\) at \(Z\) has
\(\sinh L\le 27/20\). Such an edge can release only \(4,5,8,9\).
Its closer is orthogonal to all eight retained walls. In fact the
whole ball of this radius in the tangent sector can meet at most one
additional wall. This is a restriction on the order-four branch
pending independent review. The branch itself remains undecided.

## Projecting off the first three walls

Use \(p^2=-1\) and the [orthonormal frame](compact_high_second_hub.md#notation-and-two-bounds).
Put \(g=1/\sqrt2\), \(H=\sqrt{4g^2+4g+1/2}\) and
\(A=(4g+3)/\sqrt2\). Then
\[
 Z=A p+H(e_1+e_2+e_3),\qquad A^2-3H^2=1.
\]
Write \(t=(2g+1)/(\sqrt2 H)\), \(s=\sqrt{1-t^2}\),
\(W_1=(tp+e_1)/s\). The vector \(U=-\sqrt2 n_1-\sqrt2 n_2-W_2\)
has unit length and products \((-1/\sqrt2,0,0)\) with the three
walls in order. Thus \(W_1=(tZ+U)/s\) by the contact values, norm
and future sign of its \(Z\)-component.

Take an arbitrary unit wall \(T\) outside the eleven prism walls.
Write
\[
 T=hZ+v+w,\qquad v\in\operatorname{span}S,\quad
 w\in\operatorname{span}B_3,\quad d=w^2,\quad K=v^2 .
\]
Here \(h=-Z\cdot T>0\) by simplicity, and \(h^2=K+d-1\).
For \(\beta_i=-T\cdot n_i\) on \(S\), the
[full prism comparison](compact_shared_wall_prism_edges.md#a-lower-bound-uniform-over-every-other-wall)
gives \(K=\beta^\mathsf T C\beta>1\) with \(C\) the inverse
unit \(D_6\) Gram. Some \(\beta_i\ge1/\sqrt2\).
These facts apply to every number of other walls.

If \(T\) meets the ball in \(P\) of hyperbolic radius
\(\operatorname{arsinh} R,\ R=27/20\), then \(d<1\) and
\[
                 h\le R\sqrt{1-d}.
\]
Indeed the unit normal in the face is \((hZ+v)/\sqrt{1-d}\),
and the distance of its hyperplane from \(Z\) has hyperbolic sine
\(h/\sqrt{1-d}\). If \(d\ge1\), then \(h\ge\|v\|\), giving
strictly negative product on the entire hyperboloid in this face.

The inverse \(B_3\) matrix in the given order is
\[
 \begin{pmatrix}2&2&\sqrt2\\2&4&2\sqrt2\\\sqrt2&2\sqrt2&3\end{pmatrix}.
\]
Consequently \(d<1\) allows just three rows, with no omitted
positive contacts.

| Contact with \(B_3\) | \(d\) | \(U\cdot w\) |
|---|---:|---:|
| None | 0 | 0 |
| Simple at \(n_1\) | \(1/2\) | \(1/\sqrt2\) |
| Simple at \(W_2\) | \(3/4\) | \(1/2\) |

In either attached row acuteness against \(W_1\) gives
\(th\ge U\cdot w=\sqrt{1-d}\). But \(Rt<1\), so both rows
are impossible. In particular \(w=0,\ K=1+h^2\le1129/400\).

## Contacts on the fork

On \(S\) index the four stems locally by \(i=1,\ldots,4\) and
the leaves by \(j\). Then \(C_{il}=2\min(i,l)\) for two stems,
\(C_{ij}=i\) for a stem and leaf, and the leaf block has diagonal
3 and off-diagonal 2. If there is more than one positive contact,
take a heavy one and any second one. Except for the pair consisting
of \(n_4\) and a leaf, these alone give \(K\ge2+\sqrt2\).
For that pair a heavy magnitude at least \(\cos(\pi/5)\) also
exceeds the cap, using \(1/2\) for the other magnitude. A third
contact would already give one of the excluded pairs with the heavy
contact, or both leaves in addition to \(n_4\), which gives \(K>3\).
Both contacts cannot be heavy since \(K\ge7/2\) then.

A double bond at the leaf and a simple bond to \(n_4\) leave the
affine fork on \(T,n_j,n_7,n_6,n_k\), where \(k\) is the other
leaf. The coefficients in that order are \(1/\sqrt2,1,1,1/2,1/2\).
A double at \(n_4\) and simple at \(n_j\) give the affine path
\(n_j,T,n_4,n_5,n_6\) of orders \(3,4,3,3\), with leading unit
Gram determinants \(1,3/4,1/4,1/16,0\). Compactness forbids both.

Thus the column is supported on just one index with magnitude \(a\).
At \(n_6,n_7\) the diagonal alone gives \(K\ge3\). A double at
\(n_5\) makes an affine star with its two neighbors, and a double
at a leaf makes the same affine fork as above. Order six on a
singleton is affine with a single neighbor. Substituting the bound
on \(K\) leaves the following possibilities.

| Index | \(h^2\) | Possible magnitude \(a\) |
|---|---:|---|
| 4 | \(2a^2-1\) | \(a>1\) |
| 5 | \(4a^2-1\) | \(\cos(\pi/5)\) |
| 8 or 9 | \(3a^2-1\) | \(\cos(\pi/m),\ m=5,7,8,9,10,11,12\) |

To justify the first row, a double gives \(K=1\). At any remaining
finite order the contact with \(n_3\) is
\[
   E(h)=-T\cdot n_3=Hh/\sqrt2-\sqrt{(h^2+1)/2}.
\]
This follows from \(v=\sqrt2 a e_4\) and \(Z\cdot n_3=-H/\sqrt2\).
The function is increasing. It is strictly between zero and \(1/2\)
on orders five through nine and strictly between \(1/2\) and
\(1/\sqrt2\) on orders ten and higher. Parallelism is impossible.

## At most one wall in the ball

Write \(V_i\) for the unit dual in \(S\), so
\(T=hZ+\sqrt{1+h^2}V_i\). Two different walls cannot use the
same direction, as their product would be positive. For two different
directions write \(u\) for the second height and
\(c=V_i\cdot V_j=C_{ij}/\sqrt{C_{ii}C_{jj}}\). Their contact is
\[
 D(h,u;c)=hu-c\sqrt{1+h^2}\sqrt{1+u^2}.
\]
It increases in both heights on the ranges in the table. Indeed all
heights exceed \(.98\), and
\(.98/\sqrt{1+.98^2}>(1/\sqrt2)R/\sqrt{1+R^2}\).
Two leaves, or \(4,5\), give \(D<0\) even at \(R,R\).
For \(5\) and a leaf it is negative at leaf order five, positive at
order seven and below \(1/2\) even at leaf height \(R\).

For \(4\) and a leaf let \(a\) now denote the leaf magnitude and
\(u=\sqrt{3a^2-1}\). Since \(c=1/\sqrt6\), one has
\(0<D<1/\sqrt2\) by the limiting lower heights \(1,u(5)\) and
the upper pair \(R,R\). Contact \(1/2\) would give
\[
        (u^2-a^2/2)h^2-uh+1/4-a^2/2=0 .
\]
There is exactly one positive root. At leaf order five it exceeds
\(R\). For each of the six remaining orders \(E(h)\) lies in a
strict gap between consecutive allowed contacts, as verified by the
[arithmetic checker](../../scripts/check_compact_d9_four_face.py).
This proves uniqueness.

Along any axis \(V_j\) other than the single possible cutter's
axis, \(V_j\cdot V_i\le\sqrt{2/3}\). At hyperbolic sine \(R\) the
product with that wall is still strictly negative, since
\[
 \sqrt{2/3}\,R/\sqrt{1+R^2}<.98/\sqrt{1+.98^2}.
\]
The three retained normals vanish and the six old normals in \(S\)
have the required signs. The other two known walls have negative
product as well. For \(W_1\) this follows from its decomposition
above, and \(n_3=(-e_3+e_4)/\sqrt2\) uses \(R/\sqrt{1+R^2}<H\).
Thus all original walls have been tested. A short edge is closed
by its own unique cutter and is perpendicular to that wall.

For use with a common diameter comparison, write
\(F(Y)=-rq\cdot Y,\ r=\operatorname{sech}d(p,q)\). All but at
most one of the six directions, always including 6 and 7, satisfy
\[
         R\,rq\cdot V_i\ \ge\ \sqrt{1+R^2}F(Z)-1.
\]
This follows by evaluating \(F\) at the corresponding point of
the original chamber. No registered model or bound is changed.
