# A common LP for opposite walls

The question is whether the edge data can come from one centre.
One can test this before specifying a list of all the opposite
walls at a vertex. An opposite that closes edges 1 and 3 has one
mass and one vector of heights. Both edges must count it. More
generally, summing over the possible opposites of **any** one edge
must recover the same vector and the same second moments.

The [table generator](compact_wall_flow.cpp) uses the same geometric
rules on every frame. The [model](compact_wall_flow.py) has no input
for a proposed lower bound on an individual frame, a chosen face or
a range of edge lengths. Its new data consist of a Gram matrix,
intervals for an opposite wall and admissible pairs. The strict
feasibility test is in the last section. All results here require
geometric and source review.

## Which chambers enter

Suppose a compact example exists in dimension greater than eight
and take the least such dimension. The [descent and flag argument](README.md#why-only-two-unrestricted-dimensions-remain)
leaves dimensions 9 and 10. Use the [rank reduction](compact_small_side.md)
at a farthest vertex. The frame consists of one spherical component
of rank at least \(n-2\), with either no other component, a singleton
or one of the permitted dihedrals. The [complete range of frames](compact_walls/linear_program.md#geometric-data)
has 31 members in dimension 9 and 30 in dimension 10. Every
remaining wall label and every disjoint distance is still allowed.
The [driver](../../scripts/prepare_compact_wall_flow.py) takes all
frames in the specified dimension from the same rank rule.

We use one centre \(z\) sufficiently close to a diameter endpoint.
Let \(p\) be any vertex farthest from it. Normalize \(z\) to \(p-x\)
and write \(F(Y)=-(p-x)\cdot Y\). Thus \(F(p)=1\),
\(F(Y)\le1\) throughout the chamber and \(E=x^2<1\).
A bound \(E\ge b_0\) valid for all interior centres implies
\[
 \cosh\Delta\ge\frac{(n+1)/(1-b_0)-1}{n}
\]
for the diameter. Indeed the centre of the smallest enclosing ball
is a convex combination in tangent directions of at most \(n+1\)
of its farthest points. Squaring the associated Lorentz combination,
the diagonal terms have weight at least \(1/(n+1)\).
The [argument with the choice of centre](compact_walls/projections.md#choosing-one-centre-near-a-diameter-endpoint)
gives a floor \(b\) for this single \(E\). We use \(b_0=9/10\) or
\(19/20\) from the registered parent of the appropriate dimension.
A downward rounding of \(9917/10000\) or \(9979/10000\) to the
\(2^{-36}\) grid suffices. The [registration](../../scripts/run_compact_wall_flow.py)
checks this deduction directly against the parent's rational dual.
The gain from this choice of centre must be reported separately
from any further gain obtained by solving the LP.

## A wall and the points it certifies

Let \(G\) be the Gram of the old unit normals \(n_i\),
\(C=G^{-1}\), \(d_i=\sqrt{C_{ii}}\), and
\(U_i=\sum_j C_{ij}n_j/d_i\). Put \(f_i=F(n_i)\),
\(X_i=F(U_i)\), and \(T_i=\tanh L_i\) for the edge of length \(L_i\)
in direction \(-U_i\). We have
\[
 f\ge0,\qquad X_i=(Cf)_i/d_i,\qquad
       E=f^\top C f=\sum_i d_i f_i X_i.
\]
Represent an opposite by \(w=s p-\sum_j v_jn_j\), with
\(w^2=z_w^2>0\), \(\beta_i=-w\cdot n_i\), \(v=C\beta\) and
\(s^2=\beta^\top C\beta-z_w^2\). Write \(A_i=v_i/d_i\).
Its set \(M\) of closing directions consists exactly of the indices
with \(A_i>s\). For each of these \(T_i=s/A_i\). In every other
direction \(T_i\ge A_i/s\). To see the latter assertion, project
\(w\) off the other old normals. The result \(sp-A_iU_i\) is
timelike and satisfies all the wall inequalities. Its normalization
lies on the edge. The null case would give an ideal point.
See [the projection argument and the complete contact domain](compact_walls/coverage.md).
The generator uses the spherical sign tests there, all finite labels
up to ten, one closed interval for the remaining finite labels, and
\(1/(\mu+\rho)\) for a disjoint opening. The latter compactifies the
whole unbounded range. Endpoints can be assigned to either adjoining
interval, consistently for the one actual wall.

The required tests are
\[
 \frac{T_i}{1+\sqrt{1-T_i^2}}\le X_i\le T_i,
 \qquad 0\le s-v^\top f\le h z_w .
\]
The first inequality evaluates \(F\) at the endpoint. For the upper
bound use the closing wall. Its spatial vector minus \(A_i U_i\)
is a nonnegative combination of retained normals by inverse positivity.
The second test is the [uniform wall estimate](compact_marked_wall.md),
with \(h=11/20\) in dimensions 9 and 10. The eight-dimensional control
uses only \(h=1\), by evaluating at a vertex on the wall.

One projection formula supplies the other one-wall rows. For any old
subset \(S\), put \(r=G_{SS}^{-1}\beta_S\), extended by zero, and
\(k=z_w^2-\beta^\top r\). Then \(w'=w+\sum r_i n_i\) has square \(k\).
The new coefficients are nonnegative. Products with the old walls in
\(S\) vanish and products with all other original walls except \(w\)
are nonpositive. If \(k<0\), then \(w'\cdot w=k\), so normalizing
\(w'\) gives a point of the chamber. If \(k>0\), use \(p+(s/k)w'\)
instead. It has product zero with \(w\) and square \(-1-s^2/k\).
Both vectors are future timelike. Thus
\[
 (v-r)^\top f \ge
 \begin{cases}
    s-\sqrt{-k},& k<0,\\
    s/(1+\sqrt{k/(s^2+k)}),& k>0 .
 \end{cases}
\]
When the sign is uncertain the comparison can be omitted.
A component of \(S\) without contact with \(w\) contributes zero
to \(r\), so those repetitions can also be omitted.

## Restricting the possible pairs

Two different selected walls \(a,c\) have disjoint masks and
\[
 s_a s_c-v_a^\top\beta_c\in z_a z_c
       \big(\{\cos(\pi/m):m\ge2\}\cup[1,\infty)\big).
\]
The intervals for \(f,X,T\) must overlap as they describe the same
quantities. Also, a nonnegative combination of the rows for an
alternative can give \(u\cdot x\ge H>0\) with \(|u|=1\). For two
such combinations extend \(x\) to a unit vector by adding one
coordinate. The angle triangle inequality gives
\[
 u\cdot v\ge H K-\sqrt{(1-H^2)(1-K^2)}
\]
if the second threshold is \(K\). Each combination bounds all the
old and dual heights by resolving along \(u\) and perpendicular to it.
A combination \(a^\top f\ge c>0\) with \(a^\top G a\le c^2\)
already contradicts \(E<1\). The [price calculation](compact_walls/price.hpp)
checks this after rounding the nonnegative multipliers to integers.
Numerical proposals carry no exclusion by themselves.

Given one alternative, every uncovered direction must have some
compatible opposite. Take the interval hull over its alternatives
and intersect over all uncovered directions. A missing direction
gives zero mass. The bounds also imply
\(T_i\le2X_i/(1+X_i^2)\). On a rectangle
\(f_i\in[l,u]\), \(X_i\in[a,c]\), use
\(f_i X_i\le c f_i+l X_i-lc\) in \(E\ge b\).
Each pass preserves the actual chamber, so stopping these optional
geometric tightenings early keeps an outer approximation.
The later fixed-point reductions of the frozen conic model are
separate and mandatory.

## One moment matrix for every edge partition

In a frame take the integral of \(1,f,ff^\top,E,T\) with respect
to the same occupation measure. Write the resulting coordinates
as \(m,\lambda,Q,e,\tau\). For an actual chamber this is just a
unit atom in one frame, with all other frame data zero. In particular
\[
       b m\le e=\operatorname{tr}(C Q)\le m,\qquad
       Q_{ij}\ge0,\qquad
       \begin{pmatrix}m&\lambda^\top\\\lambda&Q\end{pmatrix}\succeq0 .
\]
The LP uses scalar tests of the last matrix. Its SDP extension can
retain the whole block. No rank condition on an averaged matrix
is needed.

Group intervals with the same closing set and the same disjoint
opening flag. Enlarge their ranges by taking hulls and allow a pair
whenever at least one constituent pair is allowed. For group \(a\)
write \(m_a,\lambda_a\) for its mass and integrated old heights.
Let \(P_j\) be the groups whose mask contains \(j\). The essential
equalities are
\[
              \sum_{a\in P_j}(m_a,\lambda_a)=(m,\lambda)
                              \quad\text{for every }j.
\]
In particular there is one variable for a wall closing several
directions. If \(a\notin P_j\), its mass is at most the sum of
compatible masses in \(P_j\). The table stores directed comparisons.
The two directions can use different valid enclosures during the
passes. We retain a pair only when both directions allow it.
The raw table counter counts forward entries before this intersection. All the interval bounds on the
first moments are linear after multiplying the endpoints by
the appropriate mass.

For \(X_i\in[l_{ai},u_{ai}]\) on group \(a\), multiplying by
the **same** nonnegative height \(f_i\) gives
\[
 \sum_{a\in P_j}l_{ai}(\lambda_a)_i
 \le (C Q)_{ii}/d_i
 \le \sum_{a\in P_j}u_{ai}(\lambda_a)_i
                              \quad\text{for every }i,j.
\]
We also integrate \(X_i^2\le(l_{ai}+u_{ai})X_i-l_{ai}u_{ai}\)
over the partition \(P_i\) and use the corresponding chord for \(f_i^2\).
The half-edge rows follow by taking the tangent of \(2q/(1+q^2)\)
at \(q=1/2,3/4,7/8\) and using \(X_i\ge\tanh(L_i/2)\).
All coefficient roundings use the signs of the nonnegative moments.
The positive controls evaluate the rows at rational enclosures of
both farthest vertices of the eight-dimensional example.

## The strict test

The parent retains its original equations, cones and all 26 free
feature potentials. Couple its rank, component, edge-time, dual
height and distinct-wall variables to their new frame marginals.
In particular two directions have the same opposite exactly when
the selected mask contains both. Use the same labelling in both
descriptions. For \(E_r\) the new order reverses the first \(r-3\)
indices to start at the branching vertex in the parent.

The actual marginal masses sum to one. It is convenient to allow
a smaller sum in the closed LP and require
\[
 \sum_G m_G\le1,\qquad
 1-\sum_D E_D^{\rm parent}=\sum_G(m_G-e_G).
\]
The unused mass contributes zero to the deficit. In each component
type it can contribute at most its mass to any quantity in \([0,1]\).
These inequalities therefore retain the unit atom. They allow a
reference point with zero deficit for conditioning. No positive
deficit can be explained by that reference point. The objective is
to maximize the displayed deficit. A rational dual upper bound of
zero would exclude every actual chamber in the dimension. Merely
recovering \(1-b\) would give no gain over the choice of centre.
