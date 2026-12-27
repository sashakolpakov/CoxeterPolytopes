# One closing wall and all the edge directions at a vertex

Retain the [complete edge comparison](compact_angular_transport.md)
in dimensions nine and ten. Use one compact Coxeter chamber and one
interior point for all observations. At a vertex \(p\), let \(I\)
index its unit outward wall normals, \(G\) their Gram and \(C=G^{-1}\).
Write \(U_i\) for the unit dual with \(U_i\cdot n_j=\delta_{ij}/\sqrt{C_{ii}}\).
The edge of length \(L_i\) starts along \(-U_i\).
Put \(t_i=\tanh L_i\). A group consists of all edges that acquire
the same new wall \(h\). Denote their indices by \(J\).

## The effect of a wall on another edge

Write \(n_h=\gamma_h(p-d_h)\) with \(\gamma_h=-p\cdot n_h>0\)
and \(d_h\perp p\). Its scalar products with the old normals
are \(d_h\cdot n_i=-n_h\cdot n_i/\gamma_h\ge0\).
The new endpoint equation gives \(d_h\cdot U_i=1/t_i\)
for \(i\in J\). For every other direction one has
\[
                       d_h\cdot U_j\le t_j.                   \tag{1}
\]
In fact, let \(w\ne h\) close edge \(j\). Acuteness gives
\(d_h\cdot d_w\le1\). After orthogonal projection to
\(U_j^\perp\) in the tangent space the two vectors still have
nonnegative products with the remaining old normals. Their
mutual product is nonnegative by inverse positivity on \(I-j\).
Thus \(d_h\cdot d_w\ge(d_h\cdot U_j)/t_j\), as required.

Expand \(d_h=\sum_{i\in I} a_i n_i\). Then \(Ga\ge0\),
\(a_i=\sqrt{C_{ii}}/t_i\) on \(J\). In an old component \(T\)
put \(B=T\cap J,\ D=T-B\). Solving for the remaining
coefficients with \(G_D^{-1}\ge0\) and applying (1) gives
\[
  t_j\ \ge\ \sum_{i\in B}
      \bigl(G_D^{-1}(-G_{D,B})\bigr)_{ji}
      \sqrt{\frac{C_{ii}}{C_{jj}}}\,\frac1{t_i}
                   \qquad (j\in D).                          \tag{2}
\]
One can use just the mark \(i\) in the same argument, keeping
all the others on the left of the system. The result is
\(t_j t_i\ge k_{ij}=U_i\cdot U_j\) when the two directions
lie in different groups. This also handles the pooled dihedral
component, with the lower bound \(\cos(\pi/5)\).

## A lower bound even between different components

For a group of size at least two let \(S=J\cup\{h\}\) and
\(R=I-J\). Write \(A\) for the common
[projected side Gram](compact_angular_completion.md), and
\(N=-A^{-1}\). The vertex missing \(h\) has the expansion
\[
 \begin{split}
 p&=\sum_{i\in S\cup R}\lambda_i n_i,\qquad
 \lambda_i=N_{hi}/\sqrt{N_{hh}}\quad(i\in S),\\
 \lambda_r&=\sum_{i\in S}\lambda_i
                   \sum_{v\in R}(-G_{iv})(G_R^{-1})_{vr}
                   \quad(r\in R).
 \end{split}
\]
Indeed the inner products with \(R\) vanish, and the remaining
products are zero except for \(-1/\sqrt{N_{hh}}\) at \(h\).
The expansion has square \(-1\) and points to the future, as
one sees by pairing with the original interior point.
In particular
\[
   \gamma_h^2=1/N_{hh},\qquad
   t_i^2=1-N_{hh}N_{ii}/N_{hi}^2\quad(i\in J).
\]
The second formula uses the product of the two unit vertices.

All \(\lambda_i\) are nonnegative. For any other new wall \(w\)
the number \(\gamma_w=-p\cdot n_w>0\) is a sum of nonnegative
terms \(\lambda_i(-n_i\cdot n_w)\). Every positive factor
\(-n_i\cdot n_w\) is at least \(1/2\), for both meeting and
disjoint walls. Consequently
\[
        \gamma_w^2\ge b_h:=\tfrac14\min_{\lambda_i>0}\lambda_i^2,
        \qquad t_j^2\ge b_h/(1+b_h)\quad(j\notin J).           \tag{3}
\]
In the last step use the distance from \(p\) to the whole
hyperplane as a lower bound on the length of edge \(j\).

For a lower bound on \(b_h\), use all side coefficients and
all [possible retaining components](compact_angular_branches.md)
touching a side. Every vertex of such a component has positive
coefficient. Untouched components have only zero coefficients.
A zero lower endpoint for a positive coefficient gives the
safe lower estimate zero. Use the outward
[inverse bounds](compact_angular_covariance.md) throughout,
including unrestricted large labels on triangles.

## Linear comparisons of the common measurements

Keep the previous variables \(V_j=\sum H^2 t_j^2/M\) at each
old component and mark. For singleton groups use the
[paired intervals](compact_angular_strips.md) for \(t_i^2\)
or the unbounded upper length for a disjoint pair. For groups
of size at least two use the formula through \(N\) above.
The [side-height images](compact_angular_images.md) give lower
and upper bounds on the same vertex masses for these groups.
Sum the corresponding lower and upper prices at each rooted
type. For the singleton contribution one can also use each
[upper tangent](compact_angular_speed.md) applied to the sum of
its three edge measurements. Add the upper bound for the other
groups before comparing with the total \(V\) at that rooted type.

Next fix an ordered pair of distinct nodes \(i,j\) in one
component up to its labelled symmetries. Group each such pair
by the wall closing edge \(i\). If it also closes edge \(j\),
both squared tangents have the common matrix bounds. Otherwise
let \(l\le t_i^2\le u\) and \(d\le t_j^2\) from (2), (3)
and \(k_{ij}^2/u\), using zero for an unavailable estimate.
For \(k\le k_{ij}\) a nonnegative lower estimate one has
\[
             t_i^2+t_j^2\ge
             \max\{l+d,\ \min_{l\le x\le u}(x+k^2/x)\}.
\]
Use the continuous value for \(k=x=0\). The minimum occurs
at \(k\) clipped to the interval. Sum the prices for \(t_j^2\)
and for \(t_i^2+t_j^2\) over the common vertex weights, taking
the minimum of each price over ambiguous marked placements.
The available sums are the corresponding repeated \(V\)'s.
Every pair is counted once because the first edge has only
one closing wall. A further sum over all ordered pairs, including
different components, uses (3) for all exterior directions.

Finally, for a fixed \(s>0\), count each group of size \(a\ge2\)
with weight \(a\) if \(\gamma_h^2<s\) or \(b_h\ge s\), using
sufficient interval tests. Increase its weight to \(n\) if both
hold. In the latter case (3) shows that no other group qualifies
under either test. The sum is always at most \(n\). Multiply
by \(H^2/M\) and sum over the chamber. All these rows use the
full parent scope and leave the 26 feature potentials free.
