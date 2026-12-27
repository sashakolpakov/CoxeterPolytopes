# Splitting the distance between two matched edge ends

The [joint extension](../../scripts/run_compact_angular_incidence.py)
uses three observations of the same chamber at a fixed dimension
\(n=9\) or \(10\). Keep every column, measurement and constraint of
the [surplus model](compact_angular_surplus.md). At an edge use the
two distances below. Around a [polygon](compact_angular_marked_turns.md)
mark a component of its retaining diagram, and keep the
[two distances to its sides](compact_angular_unequal.md) in the same
turn calculation. Inside a supporting face count incidences of
[products of two simplices](compact_angular_four_three.md)
using that face's original weight. An edge [transverse to a
simplex](compact_angular_transverse.md) can force a polygon with
at least five sides. All these observations precede
summation over the chamber. No new variables or rank conditions
are needed. The eight-dimensional example checks the measurements
where available. It does not exercise the nine- and ten-dimensional
face cases. The geometric arguments await independent review.

For the endpoint rows the sufficient test is particularly short.
Take the lower bound from both descriptions, expand the square in
[the charge check](#exact-check-and-improvement-of-the-charges)
and compare integers for every pair. The intervening tangent
construction just selects rates.

## Edge measurements

Use one interior centre for the entire compact chamber. The
[edge length bound](compact_angular_length.md) adds the two distances
to its projection on each edge. One can compare the distances before
adding them over different edges. An end with a large surplus then
need not cancel several small deficits. All meeting labels and all
distances between disjoint walls are allowed.

The observations used below are the existing
[matching table](compact_angular_matching.md) entries. The formulas
apply to any dimension with this table. The supplied arrays use
dimensions nine and ten and the dimension-eight control.

## One lower bound from two descriptions

Let \(K\) be the marked minimal empty intersection at an oriented
edge and \(\bar K\) its reverse, using the same choice of the minimal
intersection for the entire group simplex. Index a cell of \(K\) by
the rooted component of the leaving wall and a cell of \(\bar K\)
by the rooted component of the other exchanged wall. Write \(i,j\)
for these two cells. An actual edge has length \(L\), inverse Gram
diagonals \(a,b\) at the two marks, and negative product \(q\) of
the two normals after projecting off the retaining walls, before
normalizing them. The projection lengths are \(1/\sqrt a,1/\sqrt b\).
Thus
\[
                       \cosh^2 L=abq^2 .
\]

The [component extension](compact_angular_extension.md) and
[second missing set](compact_angular_intersection.md) give four
lower bounds in each cell. In cell \(i\) use
\((l_i,a_i,b_i,q_i)\) for \((\cosh L,a,b,q)\). In cell \(j\)
the same quantities are listed with \(a,b\) interchanged. Put
\[
 M_{ij}=\max\left\{1,l_i^2,l_j^2,
     \max(a_i,b_j)\max(b_i,a_j)\max(q_i,q_j)^2\right\}.
\]
Every actual pair has \(\cosh^2 L\ge M_{ij}\). We keep the entire
Cartesian product of the two lists of cells. Any extra pairs only
make the price comparisons more demanding. The dihedral pool and
the lower bound one on the negative product of disjoint normals
are inherited from the table. No upper bound on a distance or a
dihedral label enters.

## Endpoint prices

Choose any \(C_i,D_j\ge1\) with
\[
                    C_i D_j\le M_{ij}\qquad\text{for all }i,j .
\]
Write \(B_i=\tfrac12\operatorname{arcosh} C_i\) and similarly
\(B'_j=\tfrac12\operatorname{arcosh}D_j\).
The function \(s\mapsto\operatorname{arcosh}(e^s)\) is increasing
and concave on the nonnegative axis, since its derivative
\((1-e^{-2s})^{-1/2}\) decreases on the positive axis. Consequently
\[
                    B_i+B'_j\le\operatorname{arcosh}\sqrt{M_{ij}}\le L .
\]
For a reproducible choice, start with \(c_i=l_i\), or with
\[
 c_i=a_iq_i\sqrt{\frac{\min_j a_jq_j}{\min_i a_iq_i}}
\]
using the initial-end diagonal in either orientation. In the second
formula round the square root down and clip the result to
\([1,\min_j M_{ij}]\). Both choices lie in that interval. Then set
\(D_j=\min_i M_{ij}/c_i\) and \(C_i=\min_j M_{ij}/D_j\).
These numbers meet both conditions by construction.

Let \(v,w\) be the distances from the endpoints to the projection of
the centre on the edge. The projection lies on the segment, so
\(v+w=L\). Denote the common squared projection height by \(z\).
The first end contributes \(x=z\sinh^2 v\), the second
\(y=z\sinh^2 w\). Thus \(z,x\) and \(z,y\) contribute to the
\(\mathrm{cellz},\mathrm{cellx}\) columns of the two orientations,
with the same global normalization. Since \(v-B_i\ge -(w-B'_j)\),
every increasing odd function \(\phi\) satisfies
\[
             z\bigl(\phi(v-B_i)+\phi(w-B'_j)\bigr)\ge0.          \tag{1}
\]
This includes the ordinary distance comparison. Two bounded choices
are
\[
        \phi(u)=\tanh u,\qquad
        \phi(u)=\tfrac12\operatorname{sgn}(u)(1-e^{-2|u|}).
\]

## Tangents on the measured columns

At the first end put \(\beta=\tanh B_i=\sqrt{(C_i-1)/(C_i+1)}\).
It is safe to round \(\beta\) down and replace \(B_i\) by
\(\operatorname{artanh}\beta\) throughout (1). Use the same
convention at the second end. As a function of \(r=x/z=\sinh^2 v\),
\(g(r)=\phi(v-B_i)\) is concave. Indeed on \(r>0\)
\[
    g'(r)=\frac{\phi'(v-B_i)}{\sinh(2v)},\qquad
    g''(r)=\frac{\phi''(v-B_i)-2\coth(2v)\phi'(v-B_i)}{\sinh^2(2v)}
            \le 0
\]
wherever the second derivative exists. For both functions
\(\phi''\le2\phi'\) on the two open half-lines and \(\phi'\)
is continuous at zero. Continuity of \(g\) includes \(r=0\).

For any rational \(0<s<1\), use the tangent at
\(v=\operatorname{artanh}s\). With \(t=(s-\beta)/(1-s\beta)\),
the value \(V\) and derivative \(P\) of \(\phi\) at the shifted
argument are
\[
 (V,P)=(t,1-t^2)
 \quad\text{or}\quad
 (V,P)=\left(\frac{t}{1+|t|},\frac{1-|t|}{1+|t|}\right).
\]
Therefore
\[
 z\phi(v-B_i)\ \le\
         \frac{P(1-s^2)}{2s}\,x-\left(\frac{Ps}{2}-V\right)z. \tag{2}
\]
Use the same function on both ends, allowing a different tangent
in each cell. The sampled values of \(s\) are
\(\max(\beta,1/10),(\beta+1/3)/2,1/3\). These choices only
propose coefficients. Multiply (2) by \(10^7\), round the rate on
\(x\) up to an integer \(A_i>0\) and round the charge subtracted
on \(z\) down to an integer \(d_i\). Write \(A'_j,d'_j\) for
the second end.

## Exact check and improvement of the charges

For the chosen rates, the smallest possible joint cost at given
length is obtained by matching the derivatives at the two ends.
Equivalently, expand a square to obtain
\[
  \big(A_i\cosh(2v)+A'_j\cosh(2w)\big)^2
     -\big(A_i\sinh(2v)-A'_j\sinh(2w)\big)^2
  =(A_i+A'_j)^2+4 A_i A'_j(\cosh^2 L-1).
\]
In particular \(A_ix+A'_jy\ge K_{ij}z\), where
\[
 K_{ij}=\left\lfloor\frac{
    \sqrt{(A_i+A'_j)^2+4A_iA'_j(M_{ij}-1)}-A_i-A'_j}{2}\right\rfloor .
\]
The unrounded minimum at \(L=\operatorname{arcosh}\sqrt{M_{ij}}\)
is attained by \(A_i\sinh(2v)=A'_j\sinh(2w)\). Such a split exists
by continuity on \(0\le v\le L\). Equations (1) and (2) apply
to this split regardless of whether the two cells occur together.
It follows that \(d_i+d'_j\le K_{ij}\).

Raise the charges by first replacing every \(d_i\) by
\(\min_j(K_{ij}-d'_j)\), then every \(d'_j\) by
\(\min_i(K_{ij}-d_i)\). Check the integer pair inequalities
again. This last check alone suffices for the row
\[
      \sum_i(A_i\,\mathrm{cellx}_i-d_i\,\mathrm{cellz}_i)
     +\sum_j(A'_j\,\mathrm{cellx}_j-d'_j\,\mathrm{cellz}_j)\ge0 .
\]
Indeed one sums the comparison on actual matched edges, before
forgetting the pairings. When \(K=\bar K\), apply it to each
orientation and add the two sets of coefficients on the same
columns. This counts every underlying edge twice, including when
both ends occupy a single cell.

## Both ends in one cell

For an oriented edge \(pq\) in cell \(i\), the three entries
\(\mathrm{cellz}_i,\mathrm{cellx}_i,\mathrm{celly}_i\) receive
\(z,\ H_p^2-z,\ H_q^2-z\), with the common normalization. In
particular the last entry measures the other end of this same
edge. The [measurement](compact_angular_extension.py) computes
the common squared height by subtracting \(x\) from the squared initial
height, then subtracts it from the squared final height to obtain
\(y\). The [table](compact_angular_matching.py) stores these
observations in that order.

Put \(m_i=\min_j M_{ij}\). Every edge in the cell satisfies
\(\cosh^2 L\ge m_i\), whichever partner occurs. For \(G=10^7\)
the same square identity, applied with rates \(GA,GB\) and
summed only over this cell, gives
\[
 A\,\mathrm{cellx}_i+B\,\mathrm{celly}_i\ \ge\
 \frac{\left\lfloor G\big(\sqrt{(A+B)^2+4AB(m_i-1)}-A-B\big)/2
       \right\rfloor}{G}\,\mathrm{cellz}_i .
\]
Use \((A,B)=(1,4),(4,1),(1,1)\). For equal rates, retain the
row only if the rounded charge exceeds \(l_i-1\), the charge in
the existing `cell_length` row. For each cell in the reverse marking
use \(\min_i M_{ij}\), with the first rate on its own initial end.
For a self-reverse marking the matrix is symmetric and one pass
already includes all cells.

The [generator](compact_angular_endpoint_prices.py) uses rational
arithmetic and integer square roots. For the joint comparisons it
omits duplicates within a template pair and discards rows implied
by nonnegativity alone. The control reconstructs the
oriented edges of the compact eight-dimensional example. It checks
reversal, compares \(M_{ij}\) directly to the squared hyperbolic
cosine from the vertex rays and evaluates the single-cell and joint rows in
\(\mathbb Q(\sqrt5)\). The control and geometric review are
separate from the LP certificate. These rows alone establish no
new dimension bound.
