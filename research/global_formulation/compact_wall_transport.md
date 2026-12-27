# Squares conditional on the wall that closes an edge

Take any compact Coxeter chamber in dimension 9 or 10 and use the
[one-centre lift and choice of vertex](compact_wall_flow.md#which-chambers-enter).
Keep the frame, the labelling and the same centre throughout. The
rank reduction and the [least dimension argument](README.md#why-only-two-unrestricted-dimensions-remain)
handle the scope above eight. The geometric inputs require independent review.

## The obstruction in the first LP

Let \(P_j\) be the partition by the identity of the wall closing
edge \(j\). It can be coarsened by remembering only the mask of
closed edges and whether the opening is disjoint. For a member \(a\)
of a partition let \(m_a\) count its mass and \(\lambda_a\) its
integral of the vector \(f\) of old wall heights. Keep the single
matrix \(Q=\int ff^\top\) in the original frame.

For a linear combination \(u^\top f\), try predicting its value by
a constant \(c_a\) once the opposite of edge \(j\) is known.
The mean squared error has to be nonnegative.
\[
 \int \Big(u^\top f-\sum_{a\in P_j}c_a1_a\Big)^2
  =u^\top Q u-2\sum_a c_a u^\top\lambda_a+\sum_a c_a^2m_a\ge0 .
\]
Thus a single matrix with columns \(Z_j=(\lambda_a:a\in P_j)\)
gives the whole family of inequalities.
\[
 \begin{pmatrix}Q&Z_j\\Z_j^\top&\operatorname{diag}(m_a)\end{pmatrix}
 \succeq0 .
\]
The same statement holds when the whole frame is one class. A
single chamber gives a rank-one matrix, the outer product of
\((f,(1_a)_a)\). A mixture gives a sum of such matrices. Every
partition has the same upper left block. The SDP uses the full
matrices. In the LP each choice of \(u,c\) gives a linear inequality.

The [diagnostic](../../scripts/check_compact_wall_covariance.py) first
checks both rational solutions against the original registered LPs.
It takes a Schur complement over the positive masses and tests the
remaining matrix by rational elimination. A numerical eigenvector
can suggest \(u\) for a separating row. The driver rounds \(u,c\)
to dyadic rationals and checks the displayed quadratic form exactly.
Zero-mass classes have zero integrated heights and can use \(c_a=0\).
The separating rows apply to any chamber. The old optimal points
only suggest coefficients.

The [dimension-nine](../../results/compact_covflow1n9x1_data_20261223.json)
and [dimension-ten](../../results/compact_covflow1n10x1_data_20261223.json)
rational solutions fail already on the whole-frame test, as well as
on every edge partition with positive frame mass. Excluding those
solutions alone gives no change to an optimum.

## Linear inequalities from a wall interval

For a height \(H=f_i\) or \(H=X_i=(Cf)_i/\sqrt{C_{ii}}\), suppose
\(l_a\le H\le h_a\) in class \(a\). Taking the midpoint as predictor
and using the secant of the square gives
\[
 \sum_a\Big((l_a+h_a)\int_a H-\tfrac14(l_a+h_a)^2m_a\Big)
 \ \le\ \int H^2\
 \le\ \sum_a\Big((l_a+h_a)\int_a H-l_ah_am_a\Big).
\]
In each partition take the same square on the middle of this line.
Multiplication by \(f_k\ge0\) also gives
\[
 \sum_a l_a(\lambda_a)_k \le \int H f_k
                 \le\sum_a h_a(\lambda_a)_k .
\]
The LP uses the products for \(j=i\), \(j=k\) or \(i=k\).
All matrix coefficients use nonnegative \(f_i,f_if_k\), so one
can round outward entry by entry. Every old row remains in the LP.

If an opposite \(a\) leaves axis \(j\) open then some compatible
member of \(P_j\) must occur with it. Hence \(1_a\le\sum_b1_b\),
summing over those members. Integrate this both as it stands and
after multiplying by \(f_j\). A missing group has zero mass. A
partition and every surviving class have the same meaning in the
two tables. In particular intersecting the grouped bounds is valid
even if the initial distance intervals differed.

## How the second table is obtained

The [builder](../../scripts/prepare_compact_wall_transport.py) takes
all the alternatives in the first [contact domain](compact_walls/coverage.md#complete-contact-domain).
It reads the unchanged C++ definitions ahead of the first table's
driver and adds the [comparison rules](compact_wall_transport.cpp).
The first table's bindings and the new inputs are checked separately.
In symbols from the [first table](compact_wall_flow.md#a-wall-and-the-points-it-certifies),
the following rules apply on every frame and every wall cell.

* For a closed axis \(i\), let \(S\) omit that axis,
  \(R=G_S^{-1}\beta_S/z_w\) extended by zero,
  \(q=R^\top\beta/z_w\), and \(k=\sqrt{1-q}\).
  Sphericity of the replacement gives \(q<1\). The new wall has
  spatial part \(A_i U_i+z_w\sum R_\ell n_\ell\), so
  \[
    r_i=\sqrt{1-T_i^2}=kz_w/A_i,\qquad
    0\le F(w)=A_i(T_i-X_i)-z_w R^\top f .
  \]
  The half-edge inequality gives \(T_i-X_i\le r_i X_i\).
  Therefore \(kX_i\ge R^\top f\). For a disjoint opening
  \(A_i=\sqrt{C_{ii}}, z_w=y\) and \(R\) is precisely the
  stored residual. Intersect the two enclosures of \(ky\).
  The code evaluates \(q,R\) before scaling in that case, so the
  formulas remain bounded at the endpoint \(y=0\).

* The [component comparison](compact_projection.md#discarding-all-other-components-at-once)
  gives \(v_D^\top f\le\sqrt{\beta_D^\top v_D-z_w^2}\)
  on the component \(D\) of the closed edges. The projection onto
  the wall itself is the empty-subset case of the first table.

* If the same wall leaves \(j\) open, put \(K=U_i\cdot U_j\),
  \(D=s^2-A_j^2\), \(u=A_i-KA_j\) and \(W=u^2-D(1-K^2)\).
  The [projection of the shadow](compact_projection.md#a-single-wall-and-a-point-on-a-neighbouring-edge)
  yields the feasible vector
  \[
        s u\,p-D U_i-(A_iA_j-Ks^2)U_j
  \]
  of Lorentz square \(-DW\). Indeed the shadow \(p-(A_j/s)U_j\)
  is feasible, and projecting it off the cleared opposite adds a
  nonnegative multiple of that opposite and of retained old normals.
  The two released old products remain nonpositive by inverse
  positivity, the opposite product becomes zero, and all other
  walls pass by acuteness. Multiply the projection by \(sW/u>0\)
  to get the displayed vector. Applying \(F\) gives a linear row.

* For any pair of different opposites, release their two directions
  \(i,j\). The [two-direction comparison](compact_projection.md#releasing-two-directions)
  gives a projected norm at least \(\sqrt{J(K)}\).
  Since the projected centre is in the cone of \(U_i,U_j\),
  \[
                       X_i+X_j\ge (1+K)\sqrt{J(K)} .
  \]
  Indeed each generating unit vector has product \(1+K\) with their
  sum and nonnegative coefficients add to at least the norm.
  If the original walls are disjoint, clearing old normals increases
  the absolute product and decreases both positive squared lengths.
  Their projected unit normals are disjoint as well. The
  [two-foot estimate](compact_walls/projections.md#a-bound-that-keeps-the-direction-in-the-polygon)
  then gives \(\sqrt{(1-h)/(1+h)}\) in place of
  \(\sqrt{J(K)}\), with \(h=\sqrt{1-K}/(\sqrt{1+K}+\sqrt{2})\).
  This stronger row is kept on an event only if every possible
  opposite on \(j\) permits it.

* For a proposed pair bound its scaled contact below by \(g z_w z_b\)
  using the original cosine spectrum. If the two old supports have
  no component in common, their contact is strictly positive.
  For a disjoint opening \(y\), compatibility requires
  \[
    s_b\sqrt{C_{ii}-(1-q)y^2}
       \ge P+Ly,\qquad P=(v_b)_i,\quad L=R^\top\beta_b+g z_b .
  \]
  Use the upper \(s_b\) and lower \(P,L,1-q\). All are nonnegative.
  The resulting restriction is \(A y^2+2B y\le r\), with
  \(A=L^2+s_b^2(1-q), B=PL, r=s_b^2 C_{ii}-P^2\).
  If \(r<0\) it is impossible. Otherwise the positive endpoint
  for \(A>0\) is \(r/(B+\sqrt{B^2+Ar})\) when the denominator
  is nonzero. The implementation uses outward bounds or skips a
  division. For each missing direction take the interval hull across
  compatible walls and intersect with the current opening range.
  This is the projection of necessary pair support, with the
  opposite on any given edge still unknown.

* On each box use both upper affine bounds for \(f_i X_i\), from
  multiplying \(f_i-l_i\ge0\) by \(b_i-X_i\ge0\) and \(h_i-f_i\ge0\)
  by \(X_i-a_i\ge0\), where \([l_i,h_i]\) and \([a_i,b_i]\) are the
  current ranges. Add their separate sums with weights \(\sqrt{C_{ii}}\)
  using the original energy floor. For a linear row take its largest
  box value and divide the resulting slack by each nonzero coefficient's
  magnitude to limit movement from that endpoint. The other
  comparisons and the [integer dual test](compact_wall_flow.md#restricting-the-possible-pairs)
  use the same centre throughout.

The [model and controls](compact_wall_transport.py) retain all the
preceding variables, all 26 free potentials, and the zero-deficit
reference. The [registration](../../scripts/run_compact_wall_transport.py)
also recomputes the separating rows on the old solution. Every actual
chamber still has strictly positive deficit. The test for exclusion
is an exact upper bound of zero on that deficit.
