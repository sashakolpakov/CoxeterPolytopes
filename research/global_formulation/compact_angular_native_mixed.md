# A singleton exchange and every other direction

These [proposed LP rows](compact_angular_native_mixed.py) keep the
[native exchange](compact_angular_native.md) and
[rank pair](compact_angular_rank_pairs.md) measurements in dimensions
nine and ten, with dimension eight for control. The same chamber,
incenter, scale and all 26 free feature prices are used throughout.
There is no bound on the labels, distances or number of walls.
The inequalities await independent review. They give no dimension
exclusion on their own.

At a vertex \(p\) write \(H=-z\cdot p\), \(M=H^2\), for the common
interior vector \(z\) and unit vertex \(p\). A direction \(i\) releases
one of its walls. Write \(L_i\) for the full edge length, \(H'_i\)
for the height at its other end and \(X_i,Y_i\) for the heights on
the unit outward duals at the two ends. Set
\[
 t_i=\sinh^2 L_i,\qquad D_i=X_i^2+Y_i^2,\qquad
 W_i=M-X_i^2=(H'_i)^2-Y_i^2 .
\]
Projection of \(z\) to the span of the edge lands over its interior
because the retaining Gram has nonnegative inverse and all other
wall products are nonpositive. In particular \(X_i,Y_i\ge0\).
Using the two distances along the edge to this projection gives
\[
 Y_i=H\sqrt{t_i}-X_i\sqrt{1+t_i},\qquad
 W_i\cosh L_i=H H'_i+X_iY_i,\qquad
 D_i\ge M\,\frac{t_i}{2+t_i}.                                      \tag{1}
\]
The last assertion minimizes the sum of two squares in \(X_i\).

## A singleton at both ends

Suppose the released wall \(n_i\) is a singleton component at \(p\),
and the entering wall \(h_i\) is a singleton at the other end.
Call this exchange native. Both unit normals are orthogonal to the
retaining walls, so \(h_i=p\sinh L_i-n_i\cosh L_i\). They are
disjoint. In **any** other direction \(j\), the entering wall \(h\)
meets \(n_i\), so it differs from \(h_i\). Put \(\gamma=-p\cdot h>0\).
We have
\[
 \gamma\sinh L_i=-h_i\cdot h+\cosh L_i(-n_i\cdot h)\ge 1/2.
\]
Both terms on the right are nonnegative. At least one is positive,
and every positive contact of distinct original walls is at least
\(1/2\). Since the other end of edge \(j\) belongs to \(h\), the
distance to that hyperplane gives \(\gamma\le\sinh L_j\).
Thus \(4t_i t_j\ge1\), including when \(j\) is in a larger simplex
group or its entering wall belongs to a larger component.

By (1), \(X_j\le H\) and
\[
 \frac{1}{\cosh^2 L_j}\le\frac{4t_i}{1+4t_i}
   \le\frac{8t_i}{2+t_i}\le\frac{8D_i}{M}.
\]
Consequently
\[
 W_j^2\le 8D_i(H'_j+Y_j)^2 .
\]
Write \(Z=H'_j-Y_j\). Since \(W_j=Z(H'_j+Y_j)\), this gives
\(Z^2\le8D_i\). In \(W_j=Z^2+2ZY_j\) use
\(2ZY_j\le(a-8)Z^2/8+8Y_j^2/(a-8)\). Thus for \(a>8\),
\[
 \boxed{\displaystyle
 W_j\le aD_i+\frac{8}{a-8}Y_j^2.}                                \tag{2}
\]
All three quantities are squared heights. This comparison remains meaningful when
ordinary counts become small relative to those heights.

## A singleton at the starting end

Suppose the entering wall \(h_i\) belongs to a nonsingleton at
the other end. Call this exchange mixed. We claim
\[
                   t_i\ge 2/43,\qquad 44D_i\ge M.                 \tag{3}
\]
Write \(\mu=-n_i\cdot h_i\) and let \(\beta\) be the diagonal
at \(h_i\) of the inverse Gram at the opposite vertex. Project
both exchanged normals off the retaining walls. The first is
unchanged and the second has squared length \(1/\beta\) by the
Schur complement. Normalizing in the edge plane gives
\(\cosh^2 L_i=\beta\mu^2\).
In particular \(\mu>0\). Every nonsingleton node has an incident
bond, so \(\beta\ge4/3\) by restricting to that pair. Diagonals
of an inverse positive definite Gram only increase when more
nodes are included, by the block inverse formula. This settles
\(\mu\ge1\).

For \(0<\mu<1\) the old walls together with \(h_i\) meet pairwise.
They have no common point since \(h_i\) misses \(p\).
Choose a [minimal empty subset](compact_angular_surplus.md#from-a-missing-set-to-the-original-walls).
It has an indefinite connected Gram on at most five nodes.
It contains \(n_i,h_i\), since omitting either gives a vertex.
Deleting \(n_i\), a leaf, leaves a connected spherical Gram
of rank two to four. Its inverse diagonal \(\beta_0\) at \(h_i\)
satisfies \(\beta\ge\beta_0\) and \(\beta_0\mu^2>1\), the latter
by taking the Schur complement in the indefinite Gram.

Here are the needed inverse diagonals, with unit wall normals.
They follow by taking the determinant after deleting the indicated
node divided by the full determinant. Put \(u=\cos^2(\pi/5)\).

| Type | Diagonal values or lower bound |
|---|---|
| Dihedral of label \(m\ge3\) | \(1/\sin^2(\pi/m)\) |
| \(A_3,A_4\) | \(3/2,2\) and \(8/5,12/5\), respectively |
| \(B_3,B_4\) | \(2,4,3\) and \(2,4,6,4\), respectively |
| \(D_4,F_4\) | \(2,4\) and \(4,12\), respectively |
| \(H_3\) | \((3/4,1,1-u)/(3/4-u)\) |
| \(H_4\) | all greater than \(7\) |

For \(H_4\), appending a simple edge at the last end of \(H_3\)
changes its diagonal \(d>7/2\) to \(d/(1-d/4)\), adds the
diagonal \(1/(1-d/4)\) and increases the first two. For dihedral
labels at least seven use
\(\sin(\pi/7)<\pi/7<9/20\).
For labels \(3,4,5,6\) of the **exchanged pair**, respectively,
the strict inequality \(\beta_0\mu^2>1\) now gives
\(\beta_0\ge24/5,12/5,8/5,3/2\), respectively. For higher labels
use \(\beta_0\ge4/3\) and \(\mu^2>1-(9/20)^2\).
The smallest resulting lower bound for \(\cosh^2 L_i\) is
\((3+\sqrt5)/5>1+2/43\). This proves (3) by (1).

Thus (2) also holds for every mixed start when
\(a\ge44\), since \(W_j\le M\).

## Summing on existing columns

Fix the full [rank partition](compact_angular_rank_parts.md) \(L\)
of the vertex, with \(s\ge1\) singleton components. All sums below
carry the common scale. For a component type \(T\) and one of its
nodes \(j\), write \(W_{Tj}\) for its copy mass less the forward
axis at \(j\), and \(B_{Tj}\) for its reversed axis, the sum of
\(Y_j^2\). There are \(q=s-\mathbf1_{T=A_1}\) singleton starts
outside each occurrence. The sum \(D_{1,T}\) of \(D_i\) over
ordered distinct occurrences of \(A_1,T\) is the charge plus the
retained reverse in this order. If \(q>0\), impose
\[
 q W_{Tj}\le a D_{1,T}+\frac{8q}{a-8}B_{Tj},
             \qquad a=44,100,260,644 .                           \tag{4}
\]
All four prices satisfy the mixed test. Every occurrence of the
same type contributes with its own singleton partners. The proof
works for every choice of node labels before averaging over
automorphisms or pooling dihedral labels.

For example in dimension nine the partition \((1,8)\) admits
\(T=E_8\). The singleton is then necessarily native because
\(E_8\) has no larger connected spherical extension.
Writing \(m\) for the \(E_8\) copy mass and \(C\) for the charge
on the singleton with that partner, reversal gives \(D_{1,E_8}=2C\).
Summing (4) over the eight nodes gives
\[
 8m-\sum_j X_{E_8,j}^2
       \le 16a C+\frac8{a-8}\sum_j B_{E_8,j},
\]
where \(X_{E_8,j}^2\) denotes the summed forward square.
No special hypothesis on the frequency of such vertices is needed.

Finally write \(x,z_0\) for the native forward squares and edge
projection masses of \(L\), and \(M_L\) for its total vertex mass.
Reversal preserves \(L\) and exchanges the two native squares.
The mixed starting mass is \(U=sM_L-x-z_0\). Impose (3) summed over
mixed starts by subtracting \(2x\) from the sum of all singleton
forward and reverse squares.

For a fixed partner rank \(r\) sum \(W_{Tj},B_{Tj}\) over all
types of that rank and all their nodes, obtaining \(W_r,B_r\).
Put \(q=s-\mathbf1_{r=1}\) and
\(k=r(\operatorname{mult}_L(r)-\mathbf1_{r=1})\).
Each singleton start has \(k\) eligible partner directions.
Of the total \(q W_r\) at most \(kU\) comes from mixed starts.
Use (2) on the native starts alone and enlarge their reverse
payment to include all starts. This gives
\[
 q W_r-kU\le 2akx+\frac{8q}{a-8}B_r,
                   \qquad a=12,20,32.                            \tag{5}
\]
All rows use the actual common measurements with no new variables.

## Control

The dimension-eight control recovers the two ends of each edge from
the incident wall sets of the stored example. It obtains \(t_i\)
from vertex ray products and the axial squares from the inverse of
the original vertex Gram. The stored roots have squared length two,
which cancels in the quotient \(((G^{-1}f)_i)^2/(G^{-1})_{ii}\)
using their raw Gram and raw heights. It checks the length products,
the quadratic estimate for native starts, the mixed gap and all
applied single-pair prices. It then evaluates the aggregated rows
on the rank pair measurements and the native sums at the same
incenter in the exact quadratic field.
