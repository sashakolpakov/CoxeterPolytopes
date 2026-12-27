# One maximum on each section with connected retaining walls

Work with the [rank partitions](compact_angular_rank_parts.md), their
[ordered pairs](compact_angular_rank_pairs.md) and the
[wall products on faces](compact_angular_face_moments.md) in the same
compact chamber. The [extension](compact_angular_polar_sections.py)
uses dimensions nine and ten and dimension eight for control. It uses
the common incenter, every rank partition and all 26 free feature
prices. All sums below omit the same positive normalization and can
be multiplied by the same conic scale. There is no restriction on
distances, dihedral labels or the number of facets.

The idea is to count each face's squared projection height once, at
the maximum of a random linear functional. Its vertices may have
different numbers of components and different component ranks. All
of them must share that one total. For instance a face retained by
an \(H_4\) has the same four-wall energy at every vertex. A vertex
whose remaining walls form an \(A_2\) and an \(H_3\) sees a different
probability of winning from one whose remaining walls are five
singletons. The two contributions still enter the same sum.

## Counting the same quantity in two ways

Let \(F\) range over the faces of dimension \(q\ge3\) whose
\(r=n-q>0\) retaining walls \(S\) form a connected spherical diagram
of type \(T\). Use the original vertex heights \(H_p=-z\cdot p\),
\(\delta=-z^2\) and heights \(f_i=-z\cdot n_i\) of the outward unit
normals. For any set of meeting walls write
\[
       e_S=f_S^\top G_S^{-1}f_S,\qquad W_F=\delta+e_S .
\]
Thus \(W_F\) is the squared height of the projection of \(z\)
to the Lorentz space of \(F\). The projection is interior to \(F\)
by inverse positivity and nonpositive products with all other
original walls.

In the Klein chart of this center let \(P'_{F,p}\) be the probability
that a generic isotropic Gaussian linear functional is maximized on
\(F\) at its vertex \(p\). Every face has one maximum almost surely.
Partition vertex incidences by the sorted tuple \(L\) of the ranks
of *all* components at \(p\), and by the type \(D\) of the unique
component containing \(S\). Each occurrence of \(D\) contributes
all connected subsets of type \(T\), with no division for
symmetries. In a block \((L,D,T)\) use the sums
\[
       Y=\sum_{F,p}2W_F P'_{F,p},\qquad
       B=\sum_{F,p}W_F,\qquad N=\sum_{F,p}\delta .
\]
All are nonnegative, and the new maximum column \(Y\) satisfies
\[
                  \frac12\sum_{L,D}Y=\sum_{F:\,T} W_F .       \tag{1}
\]
At rank \(r=|T|\) the ordinary single-component count \(M_{r,T}\)
is exactly \(\sum_{F:\,T}\delta\). The rest of the right side is
the trace of \(G_T^{-1}\) against the rank-\(r\) face matrix of
type \(T\). Each orbit column contains the sum of unordered wall
products in the orbit. Take the minimum lower and maximum upper
inverse entry over the orbit, doubling off-diagonal coefficients.
These give enclosures of (1) since the wall products are nonnegative.

The symbol \(I\) pools every dihedral label at least five. Its
ordinary count adds the three bins of the parent. At rank two
its summed energy is exactly the sum of the diagonal orbit column
and the two-wall walk column for all such bonds. A rank-two retaining
diagram cannot contain any further component touching the bond.
This avoids an upper bound on the inverse Gram in the pool.

## Computing the vertex incidences

Let \(k\) count the eligible subsets \(S\) of a labelled \(D\)
and \(j=|D|-|T|\). Then \(N\) is \(k\) times the ordinary count of
\(D\) at \(L\). For \(j=0\) use \(e_S=e_D\). For \(j=1\),
deleting node \(i\) gives \(e_S=e_D-X_i^2\), using the measured
height \(X_i\) on its outward unit dual. For \(j\ge2\) introduce
the nonnegative sum of \(e_S\) in this block and put \(B=N+\sum e_S\).
For \(J=D\setminus S\),
\[
             \frac1j\sum_{i\in J}X_i^2
           \le e_D-e_S\le \sum_{i\in J}X_i^2.                  \tag{2}
\]
In fact the unit duals indexed by \(J\) span the orthogonal
complement of the retained normals in this component. Each
\(X_i^2\) is at most the squared norm of the projection there.
Write \(K\) for their Gram. The squared norm is \(X^\top K^{-1}X\).
To check the upper bound, with \(C=G_D^{-1}\) and
\(A=\operatorname{diag}(\sqrt{C_{ii}}:i\in J)\), one has
\[
 K^{-1}X=A(C_{JJ})^{-1}(Cf)_J
        =A(f_J-G_{JS}G_{SS}^{-1}f_S)\ge0 .
\]
Since \(K\) has unit diagonal and nonnegative entries, \(X\ge K^{-1}X\)
coordinatewise, proving (2).

Individual axis observations by rank partition give both comparisons.
Sum the extra energy variables back over partitions with the same
component count. Enclose this sum using the existing wall products
in the containing component \(D\), applying the inverse Gram of
each retained subset \(S\) to its original wall heights. Match
entries by the labelled tree and marked unordered pair as in the
face-matrix calculation. An \(I\) inside a larger irreducible
spherical diagram is necessarily the five bond. Its two inverse
coefficients \(1/(1-u^2)\) and \(u/(1-u^2)\) increase with
\(u=\cos(\pi/5)\), so substitute the corresponding rational
endpoints. All off-diagonal contributions count twice. Round
lower coefficients down and upper coefficients up on the
angular dual grid. Consistent averaging over the labellings used
by the parent leaves all these calculations valid.

## A price from each of the other components

At one incidence write \(P\) for the probability of the same maximum
event in a uniform tangent orientation, \(x=W_F/H_p^2\),
\(b=(q-1)/2\), and \(\tau=(2P)^{-1/b}\). The two antipodal caps
in the [polar comparison](compact_angular_polar_cost.md#a-direction-estimate-independent-of-the-centre)
give
\[
               2P'_{F,p}\ge
                    \left(\frac{x}{\tau-1+x}\right)^b .
\]
Indeed their parameter \((2^qP)^{-1/b}\) is \(\tau/4\).
Apply the tangent to \(s^{b+1}\) at \(s=t^2\) with
\(s=x/(\tau-1+x)\) and multiply by \(H_p^2(\tau-1+x)\).
This gives the linear rows
\[
 Y\ge\big((b+1)t^{q-1}-bt^{q+1}\big)B-bt^{q+1}A,\qquad
 A\ge\sum_{F,p}(\tau-1)H_p^2 .                                \tag{3}
\]
Take \(t=i/8\) for \(2\le i\le8\) in each block. The factor \(H_p^2\)
in the loss term is the full vertex weight. The face energy in
\(B\) and (1) can stay positive even at vanishing ordinary mass.

Here is the choice of \(A\). In the tangent orientation the released
directions from distinct components are independent. Let \(p_U\) be
the intrinsic polar probability of an entire component \(U\). Use
the [solid-angle formula and sign estimates](compact_angular_polar_cost.md#a-factor-for-each-spherical-component)
of the parent. For \(I\) use \(p_I^- =2/5,\ p_I^+=1/2\) since
the exact value at label \(a\ge5\) is \((a-1)/(2a)\). For other
types both bounds are equal to \(p_U\). Let \(\ell_r,u_r\) be
the minimum lower and maximum upper probabilities at rank \(r\)
over the full component schema.

Remove one copy of \(|D|\) from \(L\), leaving the outside ranks.
Write \(m\) for the number of nonsingletons there. For each \(S\)
let \(\eta_S\) be the parent's lower bound on \(2^j\) times the
intrinsic probability of the released directions \(D\setminus S\),
multiplied by \(\prod_r 2^r\ell_r\) over the outside ranks with
multiplicity. Thus
\[
                 2^qP\ge\eta_S
                 \prod_{U\ {\rm outside}}\frac{p_U^-}{\ell_{|U|}}.
\]
Single nodes have ratio one. Define \(R(a)\) as \(4a^{-1/b}\)
rounded upward by rounding \(a^{-1/b}\) up to a multiple of
\(10^{-5}\) with integer power comparisons. If \(m=0\), use
\(\tau\le R(\eta_S)\). Otherwise AM–GM on the \(m\) factors gives
\[
        \tau\le \frac1m\sum_{\substack{U\ {\rm outside}\\ |U|>1}}
                 R\!\left(\eta_S(p_U^-/\ell_{|U|})^m\right).    \tag{4}
\]
The code charges \(R(\eta_S)-1\) to the mass of \(D\) and
adds each difference from this baseline, divided by \(m\), on
the rank-partition pair mass of \(D,U\). This is exactly (4)
minus one. It rounds each complete surrogate before taking
differences. There is no product of averaged heights or types.
For \(D=U\) the ordered distinct-pair count includes both orders.
For \(D\ne U\) use the shared pair column once.

## An upper bound using the same incidences

We also have \(P'_{F,p}\le P\). Indeed let \(k\) be the correlation
between any two unit tangent rays and \(a=X_i/H_p,\ d=X_j/H_p\).
The arc from tangent to chart correlations is
\[
          \frac{k-tad}{\sqrt{(1-ta^2)(1-td^2)}},
          \qquad 0\le t\le1 .
\]
The inequalities \(a\ge kd,\ d\ge ka\) follow from the
nonnegative dual expansion used in (2) for this pair, with
all other nodes retained. After multiplication by a positive
factor the derivative is
\(-a(d-ka)(1-td^2)-d(a-kd)(1-ta^2)\le0\).
The chart covariance is positive definite because \(x>0\).
The [Gaussian orthant monotonicity](compact_angular_polar_cost.md#a-factor-for-each-spherical-component)
therefore applies also when some chart entries are negative.

For the internal factor use one when \(D=T\), and \(1/2\) when
even one internal direction is released. Let \(C\) be twice
this bound times the product of the outside \(u_r\)'s. Then
\(2P'\le C\le1\). For \(m>0\), AM–GM also gives
\[
 2P'\le C\left[1-\frac1m
       \sum_{\substack{U\ {\rm outside}\\|U|>1}}
        \big(1-(p_U^+/u_{|U|})^m\big)\right] .                 \tag{5}
\]
Multiply by \(W_F\) and sum. In each subtracted term use the
exact value \(\delta+e_D\) if \(T=D\), available from the
ordinary pair count and the energy of its first occurrence.
Otherwise use \((1+a_T)\delta\), where \(a_T\) is the
[incenter floor](compact_angular_rank_parts.md) for \(e_S/\delta\).
The same floor is used on every auxiliary energy in (2). Each
term is repeated for every one of the \(k\) subsets.

## Minimum counts and control

For each \(T\) let \(v\) be a lower bound for the vertex count
of every such \(F\), and \(R=\sum_{L,D}N-vM_{r,T}\). Then
\[
              R\ge0,\qquad
       \sum_{L,D}(B-vY/2)\ge(1+a_T)R .                        \tag{6}
\]
Indeed (1) makes the left side of the second inequality
\(\sum_F(f_0(F)-v)W_F\). The following are the inputs for \(v\).

* Use \(q+1\) through dimension four. At five and six use
  10 and 15 by the [simplex and product bounds](compact_angular_sections8.md#small-chamber-bounds-used-below)
  and \(g_1\ge2\) when there are at least three extra facets.
* At seven use 20 in the eight-dimensional control. For connected
  retainers of rank at least two the [product with nine sides](compact_angular_product_counts.md#products-are-pairwise-disjoint)
  is impossible by its isolated retainer. The [seven-face bound](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions)
  gives 32 otherwise.
* For dimensions six and seven increase these to
  [20](compact_angular_sections8.md#vertex-lower-bounds-in-dimensions-six-through-eight)
  and [40](compact_angular_prism_rigidity.md#transfer-to-a-marked-pair)
  on the Coxeter sections retained by \(B_2,I,B_3,H_3,F_4,H_4\).
  Use [heavy-pair projection](compact_angular_descent.md#passing-to-the-marked-faces)
  and the [second descent](compact_angular_sections8.md#a-second-descent-inside-every-heavy-section)
  for pairs and triples respectively. Neither \(F_4\) nor \(H_4\)
  has a connected spherical extension, so every incident wall is
  perpendicular to these retainers and its normal is unchanged.
* At eight use 41 from the [eleven-facet description](compact_angular_disjoint_child.md#the-eight-face)
  and the [larger-face estimates](compact_angular_small_facets.md#counts-in-seven-and-eight-dimensions).
  At nine use [96 for thirteen facets](compact_angular_nine_links.md)
  and the [bound for larger faces](compact_angular_facet_transfer.md#nine-faces-and-the-overlap-of-two-small-facets).
  The [surplus argument](compact_angular_surplus.md) rules out fewer.

The eight-dimensional control uses the exact shared incenter. It
computes the projection heights of all these faces directly in
\(\mathbb Q(\sqrt5)\), checks each repeated projection and the
incidence minima, and reconstructs the ordered pair measurements.
For each block the linear rows give an interval for its maximum
column. Starting at the lower endpoints, distribute the actual
total (1) inside these intervals and check every row with exact
field signs. This is an auxiliary feasible allocation of the exact
totals. It requires no Gaussian quadrature and makes no claim
that the chosen allocation equals the chart probabilities in
each block. The argument above supplies the uniform geometric
lift. The example does not test the higher-dimensional minimum
counts. Independent review and an exclusion remain open.
