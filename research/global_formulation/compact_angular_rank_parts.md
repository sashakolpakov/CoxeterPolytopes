# The same outside ranks on every release

Take a compact hyperbolic Coxeter chamber of dimension nine or ten.
The [rank partition lift](compact_angular_rank_parts.py) also applies
in dimension eight for control. Keep all measurements of the
[parent model](compact_angular_model.md), its 26 free feature prices,
and its single [incenter](compact_inradius_moments.md). All observations
below are made on the original chamber before averaging. In particular
an arbitrary face need not itself be Coxeter. The proposed comparisons
await independent review and give no dimension exclusion by themselves.

## An incidence visible without knowing the outside diagrams

In dimension nine, suppose a vertex has three components and one of
them is an \(A_3\). Its other ranks sum to six. Each rank-two partner
therefore occurs with exactly one rank-four partner, and conversely.
For example, if \(P_{c,T,U}\) denotes the sum of squared vertex heights
over ordered pairs of distinct occurrences at component count \(c\), then
\[
       \sum_{|U|=2}P_{3,A_3,U}=\sum_{|U|=4}P_{3,A_3,U}.
\]
The equality holds for every nonnegative weight on the first occurrence,
even one depending on the opposite ends of its edges. The two equations
specifying only the number and the sum of the outside ranks do not give
this identity for a single occurrence table.

Use every integer partition \(L\) of \(n\), written as a nondecreasing
tuple. Let \(a_r(L)\) be the multiplicity of rank \(r\) and \(c=|L|\)
the number of parts. A vertex belongs to exactly one such class. Within
it allow every spherical component \(T\) of each rank present, with
the same dihedral pool from label five on. Only the ranks of the other
occurrences are specified.

Write \(\delta=-z^2\) for the squared height of the common center vector
and \(H=-z\cdot p\) at a unit vertex. At a component let \(f\) be the
column of heights of its unit outward wall normals and \(C\) their
inverse Gram. Put
\[
 e=f^\top C f,\qquad X_i=(Cf)_i/\sqrt{C_{ii}} .
\]
Write \(Y_i\) for the corresponding dual height at the **other** end
of the edge releasing node \(i\). Use the original node labels throughout.
Any averaging over labellings applies to the whole observation.

Suppress the common divisor \(\sum_p H_p^2\) and any common conic
scaling. For each \(L\) take the sums \(M_L,D_L\) of \(H^2,\delta\).
For each occurrence of type \(T\) in this class record

| Measurement | Summand |
|---|---|
| \(m_{LT},d_{LT},e_{LT}\) | \(H^2,\delta,e\) |
| \(x_{LTi},y_{LTi}\) | \(X_i^2,Y_i^2\) |

The corresponding keys for the function `name(L,key,*args)` are
`mass, ordinary` for the two vertex totals, `copies, count, energy`
for the three occurrence totals, and `axis, reversed` for the node
totals. Orthogonality and multiplicity give
\[
 M_L=D_L+\sum_T e_{LT},\qquad
 \sum_{|T|=r}(m_{LT},d_{LT})=a_r(L)(M_L,D_L).
\]

## Recovering all the marginals

Sum \(M_L\) over partitions of length \(c\) to recover the original
population. Sum \(m,e,x,y\) at fixed \(c,T\) and node when applicable
to recover the corresponding parent totals. The sum of \(d_{LT}\)
at fixed \(c,T\) equals
\[
 m_{cT}-e_{cT}-\sum_U\mathrm{charge}_{c,U,T},
\]
since the last sum gives the energy of the remaining occurrences
at each choice of \(T\). For a fixed outside rank \(r\) we have
\[
\begin{split}
 &\sum_{L:\,|L|=c}\big(a_r(L)-\mathbf1_{|T|=r}\big)
 \left(m_{LT},d_{LT},e_{LT},\sum_i x_{LTi},\sum_i y_{LTi}\right)\\
 &\quad =
 \sum_{|U|=r}
 \left(P_{c,T,U},P^\delta_{c,T,U},\mathrm{charge}_{c,T,U},
       A_{c,T,U},B_{c,T,U}\right).
\end{split}
\]
Terms with no occurrence of \(T\) vanish. The second entry uses
the [ordinary pairs](compact_angular_census.md), and the last two use
the [forward and reverse observations](compact_angular_retentions.md)
over all directions of the first occurrence. Each partner receives
the identical observation. The mass and ordinary pair columns are
shared for the two orders of different types. An equal-type diagonal
already counts ordered distinct occurrences.

For the ordinary counts also use the original
[face series](compact_angular_face_series.md). Let \(b_\mu\) be the
coefficient at rank \(n\) in \(P_n(1+y)\), including the common
ordinary weight. For a submultiset \(\nu\) of \(\mu\) obtained by
choosing a subset of its positions, restore \(n-\sum_{U\in\nu}|U|\)
singletons and pool all dihedral tags from five on. Let \(L(\nu)\)
be the resulting rank tuple and \(m_T(\nu)\) the multiplicity of \(T\).
The two ordinary observations are exactly
\[
 (D_L,d_{LT})=\sum_{\mu} b_\mu
     \sum_{\nu\subseteq\mu:\,L(\nu)=L}
       (-1)^{|\mu|-|\nu|}(1,m_T(\nu)).
\]
Indeed substituting \(y_U=X_U-1\) recovers the original population
polynomial. Equal factors give distinct choices of positions. In
the coefficient \(b_\mu\) a repeated pair uses half the old ordered
pair column. Pooling after substitution preserves the identity for
every actual label and every choice of the old tags.

## Edge balance

At slot \((L,T,i)\) remove one part \(|T|\) and insert the ranks
of the connected pieces of \(T-i\). Sort to obtain \(R(L,T,i)\),
a partition of \(n-1\). It records precisely the ranks on the
retaining walls of the edge, independent of its orientation. Therefore
for **each** such partition \(R\),
\[
                \sum_{R(L,T,i)=R}(x_{LTi}-y_{LTi})=0 .
\]
Each edge contributes once in either direction. The two corresponding
squared projection heights agree since \(H^2-X_i^2\) is the squared
height on the edge line. This identity also gives equality of the sums
of forward and opposite squared vertex heights in each class.

## Energy and the incenter

The incenter floor gives \(f_a f_b\ge\rho\delta\) for every pair of
original heights, where \(\rho=1/232\). Let \(p_T\) be a lower
enclosure of \(\rho\,\mathbf1^\top C\mathbf1\), and put
\(p_r=\min_{|T|=r}p_T\). Every occurrence satisfies
\[
 \begin{aligned}
 e&\ge p_T\delta, &
 H^2-e&\ge\left(1+\sum_{r\in L}p_r-p_{|T|}\right)\delta,\\
 e-X_i^2&\ge\sum_{U\text{ in }T-i}p_U\delta, &
 Y_i^2&\ge\rho\delta .
 \end{aligned}
\]
For the third bound project off the deleted direction within \(T\).
The remaining energy is the sum over its surviving pieces. For the
fourth bound use inverse positivity and \(C_{jj}\ge1\) at the
opposite node. An isolated node has \(X_i^2=e\).

For one axis or all axes in a nonsingleton \(T\) write \(I\) for
the chosen indices and \(v_{ia}=C_{ia}/\sqrt{C_{ii}}\). Outside the
unbounded pool use lower enclosures \(v^-\) and upper enclosures
\(C^+\) from the [inverse calculation](compact_angular_dual.md).
Set \(B_{ab}=\sum_{i\in I}v^-_{ia}v^-_{ib}\) and round
\(\ell=\min_{a,b} B_{ab}/C^+_{ab}\) down. Entrywise positivity
of \(B-\ell C^+\) gives
\[
 \sum_{i\in I}X_i^2\ge
      \ell e+\rho\delta\sum_{a,b}(B_{ab}-\ell C^+_{ab}).
\]
Use both off-diagonal orders. For all axes also apply the
[spectral upper bound](compact_angular_perspective.md). The Gram
of the unit duals is \(K_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}}\).
Any positive vector \(w\) gives an upper bound
\(\max_i(K^+w)_i/w_i\) for its largest eigenvalue by diagonal
scaling and the row sum bound. Multiplying by \(e\) bounds
\(\sum_i X_i^2\) above.

For the pooled dihedral with actual cosine \(u\ge\cos(\pi/5)\)
we have \(p_T\le2\rho/(1-u)\). From its two by two inverse,
\[
 X_1^2-u^2 e=f_1^2+2u f_1f_2,\qquad
 X_1^2+X_2^2-(1+u^2)e=2u f_1f_2 .
\]
These give the same lower comparisons with a lower enclosure of
\(\cos(\pi/5)\) in every positive coefficient. The sum is at
most \(2e\) by projection. All lower prices round down and no
label cutoff occurs.

The control reconstructs the original and partitioned sums directly
at the same incenter in the exact field of the eight-dimensional
example. It checks every original wall, groups the two orientations
by the actual retaining wall set, and independently computes its rank
partition. The norm-two root Gram and the corresponding root heights
scale together, leaving the energies and squared axes unchanged.
An implementation check on one chamber cannot decide the two open
dimensions.
