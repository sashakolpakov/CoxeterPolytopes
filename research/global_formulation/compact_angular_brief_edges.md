# Short disjoint exchanges force heavy corners

These [proposed rows](compact_angular_brief_edges.py) use the
[matched endpoints](compact_angular_matching.md) and the
[polygon size classes](compact_angular_sizes.md) in dimensions nine
and ten, with dimension eight for control. They use the same interior
vector, scale and labels as the parent, and keep all 26 feature prices
free. They add no variables. Validation and independent review are pending.

At a vertex \(p\) of a compact hyperbolic Coxeter chamber, let edge
\(i\) exchange the old wall \(n_i\) for the entering wall \(f_i\).
We also denote their outward unit normals by these letters. Count
only **disjoint exchanges**, those with \(-n_i\cdot f_i>1\).
Write \(t_i=\tanh L_i\) for the full edge length \(L_i\),
\(y_i=t_i^2\), \(M_p=H_p^2=(-z\cdot p)^2\) for unit \(p\), and
\(W_Q\) for the squared height of the common projection of \(z\)
to a polygon \(Q\).

Use the three thresholds
\[
      b_4=2071/5000,\qquad b_5=559/1250,\qquad 1/2 .
\]
For any one of them, \(a\), the global comparison is
\[
 \boxed{\displaystyle
 \sum_p M_p\sum_{i\ \mathrm{disjoint}}(a-y_i)_+
 \ \le\ a\sum_p M_p+
    \sum_{m=4,5}\frac{(a-b_m)_+}{1-2b_m}
              \sum_{(q,Q)\in\mathcal H_m} W_Q .}                 \tag{1}
\]
Here \(\mathcal H_m\) counts corners of quadrilaterals whose two
side walls have ambient label four for \(m=4\), or any label at
least five for \(m=5\). In particular the first threshold uses no
heavy-corner allowance.

## Two short edges

At a fixed \(p\) call a disjoint exchange short if \(y_i<1/2\).
Two such exchanges \(i,j\) have different entering walls, since
\(f_i\) is disjoint from \(n_i\) while \(f_j\) meets \(n_i\).
They span a polygon with at least four sides. The
[plane length comparison](compact_angular_speed.md#proof-in-the-plane)
gives \(t_i t_j\ge K_{ij}\) for its interior cosine at \(p\),
and \(y_i+y_j\ge1\) for at least five sides. Thus it is a
quadrilateral \(Q\), with opposite corner \(q\) on \(f_i,f_j\).
The old walls \(n_i,n_j\) are orthogonal. Indeed \(K_{ij}<1/2\)
and projection off the retaining walls can only increase the
cosine from the ambient value. This follows from the Schur
complement with nonnegative inverse, followed by division by
projected normal lengths at most one. A positive ambient cosine
is at least \(1/2\).

We will also use
\[
                 M_p(1-y_i-y_j)\le W_Q .                       \tag{2}
\]
This is the [two-edge projection estimate](compact_angular_product.md#height-of-the-same-face).
For a direct proof let \(U_i,U_j\) be the outward unit duals of
the incident walls, so \(-U_i,-U_j\) point along the two edges
from \(p\). Projection of \(z\) off the retaining wall normals
adds a nonnegative combination of those normals, so the projected
point lies inside every remaining original half-space. Its tangent
part at \(p\) is therefore \(-v\) with
\(v=d_i U_i+d_j U_j,\ d_i,d_j\ge0\). The dual Gram has nonnegative
entries, hence \(X_i=-z\cdot U_i=v\cdot U_i\ge d_i\) and likewise
for \(j\). Projecting onto each edge also gives a point in the
edge, so \(X_i/H_p\le t_i\) and \(X_j/H_p\le t_j\). Now
\(M_p-W_Q=\|v\|^2=d_iX_i+d_jX_j\le X_i^2+X_j^2\), proving (2).

### Contacts with the other old wall

Let \(C\) be the inverse Gram of all old walls at \(p\). Put
\(u^i_k=-n_k\cdot f_i\ge0\), \(\gamma_i=-p\cdot f_i>0\).
The decomposition of \(f_i\) in \(p\) and the old normals gives
\[
 f_i=\gamma_i p-\sum_k(Cu^i)_k n_k,\qquad
 \gamma_i\gamma_j=(u^i)^\top C u^j-f_i\cdot f_j,\qquad
 \frac{(Cu^i)_i}{\sqrt{C_{ii}}}=\frac{\gamma_i}{t_i}.             \tag{3}
\]
The last identity comes from taking the product with the other
endpoint \(p\cosh L_i-U_i\sinh L_i\).

Project \(f_i\) off all old normals except \(n_i\), and denote the
squared length after projection by \(D_i\). Its projection is
\(\gamma_i p-(\gamma_i/t_i)U_i\), so
\(\gamma_i^2=D_i\sinh^2 L_i\), where \(0<D_i\le1\).
If \(f_i\) touches a retaining wall with a bond, then \(D_i\le3/4\).
Two such contacts would give \(D_i\le1/2\). Indeed the subtracted
quadratic form uses a nonnegative inverse with diagonal at least
one and each contact is at least \(1/2\). But clearing the same
retainers from \(n_i,f_i\) gives unit endpoint normals after
normalization, of negative product \(\cosh L_i\). Hence
\(\cosh L_i>1/\sqrt{D_i}\) by disjointness and the Schur
complement. Shortness gives \(\cosh^2 L_i<2\), so there can be
at most one contact with a retaining wall.

Draw an arrow \(i\to j\) if \(f_i\) has a bond to \(n_j\).
There is at most one outgoing arrow per node. For an arrow,
(3) and \(C_{jj}\ge1\) imply
\[
   \gamma_i\gamma_j\ge (Cu^j)_j/2
                  \ge \gamma_j/(2t_j).
\]
Since \(D_i\le3/4\), we obtain
\[
 \sinh^2 L_i\ge1/(3y_j),\qquad
 y_i\ge\frac1{1+3y_j},\qquad y_i+y_j\ge5/6 .                   \tag{4}
\]
Indeed \(y_i<1/2\) forces \(y_j>1/3\), and \(v+1/(1+3v)\)
increases from \(5/6\) on \([1/3,1/2]\).

If \(f_i\perp f_j\), some arrow between \(i,j\) is compulsory.
Otherwise the pairs \(n_i,f_i\) and \(n_j,f_j\) would span
orthogonal subspaces in ambient Lorentz space, both containing
timelike vectors by disjointness. This is impossible even when
the entering walls both touch a common retainer. The argument
uses the four original normals before any projection.

If instead \(-f_i\cdot f_j=k>0\), (3) implies
\(\sinh L_i\sinh L_j\ge k\). Write \(A=\sinh^2 L_i\),
\(B=\sinh^2 L_j\), so \(k^2\le AB<1\). Then
\[
 y_i+y_j=\frac{A+B+2AB}{1+A+B+AB}
       \ge\frac{2\sqrt{AB}}{1+\sqrt{AB}}\ge\frac{2k}{1+k}.
\]
The first inequality uses \(A+B\ge2\sqrt{AB}\) at fixed product.
Thus every short pair satisfies \(y_i+y_j\ge2/3\), including the
orthogonal case by (4). At label \(m=4\) or \(m\ge5\) this improves
to \(y_i+y_j\ge2b_4\) or \(2b_5\), respectively. For the two
rational comparisons use \(k\ge1/\sqrt2\) or
\(k\ge(1+\sqrt5)/4\), and square \(k\ge b_m/(1-b_m)\).

## The graph at a vertex

Keep the disjoint exchanges with \(y_i<a\). Give node \(i\) weight
\(u_i=a-y_i\). Let \(\mathcal G\) join pairs whose entering walls
have a heavy bond, and write \(d_i\) for its degrees.

Take any independent set \(I\) in \(\mathcal G\). Every pair of
its entering walls meets by the quadrilateral argument, and every
bond among them is simple. Their simple-bond graph is a forest. A shortest cycle
would give a positive null vector on its normals, impossible by
compactness. Indeed the sum of the normals on the cycle would
be a nonzero future null vector satisfying every original wall
inequality, giving an ideal limit from an interior point.

If \(r=|I|\ge1\), at least \((r-1)(r-2)/2\)
pairs have perpendicular entering walls. Each such pair needs
an arrow, so \((r-1)(r-2)/2\le r\), which implies \(r\le4\).
For \(r=4\) use one arrow pair and its complementary pair.
By (4) and the general pair bound their sum of \(y_i\)'s is
at least \(5/6+2/3=3/2\). For \(r=3\) adding the three pair
bounds gives at least one. For \(r=2\) use \(2/3\) directly.
Thus in every case \(\sum_{i\in I}(1/2-y_i)\le1/2\).
Since \(a-y_i\le 2a(1/2-y_i)\), every independent set has
total weight at most \(a\).

Order the nodes uniformly at random and keep every node earlier
than all its neighbors in \(\mathcal G\). These nodes form an
independent set. Each node is kept with probability \(1/(1+d_i)\),
so \(\sum_i u_i/(1+d_i)\le a\). Consequently
\[
 \sum_i u_i-a\le \sum_i\frac{d_i u_i}{1+d_i}
    \le\frac12\sum_i d_i u_i
    =\frac12\sum_{ij\in E(\mathcal G)}(u_i+u_j).
\]
The middle bound uses \(d_i=0\) or \(1+d_i\ge2\).

Each graph edge has \(2b_m\le Y=y_i+y_j<2a\). By (2)
and the fact that \((2a-Y)/(1-Y)\) is nonincreasing,
\[
        \tfrac12 M_p(u_i+u_j)
            =M_p(a-Y/2)\le W_Q\,\frac{a-b_m}{1-2b_m}.
\]
Charge this quantity at the **opposite** corner \((q,Q)\).
It has the prescribed heavy bond. Each such corner has just one
opposite vertex and one corresponding unordered pair there, so
no corner is charged twice. This proves (1) for every threshold.

## Rows in the existing columns

On an oriented disjoint exchange \(pp'\) write \(h\) for the
common squared edge projection height, \(X=M_p-h,\ Y=M_{p'}-h\)
and \(s=(X+Y)/h\). The [matching cells](compact_angular_matching.md)
sum \(h,X,Y\) as cellz, cellx, celly. The addition formula for
the distances to the common foot gives \(\cosh L\le1+s\).
For example apply \(2xy\le x^2+y^2\) to the two cosh factors
and then to the two sinh factors.

The left side of (1) is unchanged if each oriented end uses
the average of the two vertex masses, since the length and the
disjointness test agree in both orientations. The new summand is
nonnegative and bounded below by
\[
        h F_a(s),\qquad
 F_a(s)=(1+s/2)\big((1+s)^{-2}-(1-a)\big).
\]
Here \(F_a\) is convex as the sum of \(1/(2(1+s))\),
\(1/(2(1+s)^2)\) and an affine function. At any \(v\ge0\)
use the lower tangent
\[
      (F_a(v)-vF_a'(v))h+F_a'(v)(X+Y).
\]
Use \(v=0,1/8,1/4,3/10\). Keep disjoint cells with the released
root a tip of \(A_j\), for \(j\le1,\ j\le2\) or all \(j\), counting
the singleton as a tip. Dropping other summands is valid before
the tangent step, even if only one orientation is kept. There is
no factor of two on an oriented cell. On the right of (1) use
the total vertex mass and the quadrilateral size_z columns of
direct label four or pooled label five. These are precisely the
polygon weights, summed once per corresponding corner.

For example, if all vertices consist entirely of singletons and
all exchanges are disjoint, normalize \(\sum_p M_p=1\). Then
\(\sum h\ge n-1\) and \(\sum(X+Y)\le2\) over oriented ends,
by orthogonality. At \(a=b_4,\ v=1/4\) the tangent demand is at
least \(8F_a(1/4)=0.4878>a\) for \(n\ge9\). This particular
obstruction survives vanishing ordinary mass. The comparison
alone gives no exclusion for general mixtures.

The proposed control uses the exact incenter of the stored
eight-dimensional chamber. It determines disjoint exchanges
from the original Gram matrix, computes the squared speeds from
the two vertex rays and the weights directly by projection, and
reconstructs the opposite corners and the heavy graph at each
threshold. It checks the weighted degree inequality, the charge on
each graph edge and all tangents and rows in the fixture field. These checks
only test the cases present in the example.
