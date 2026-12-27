# Four terminal dimensions and a rank flow LP

This is a separate necessary-data experiment for the tail starting at
22. The scientific inputs are the supplied Guo–Kolpakov–Zheng
manuscript, the local estimates specified below and, in two comparison
objectives only, the initial component data of the pinned second
implementation. The model uses neither the four terminal nonexistence
assertions nor the authors' final branch exclusions. All published
bounds are unchanged. Independent geometric review is pending.

## Removing the infinite tail

The numbered Section 3 compares three-face and edge weights. Part I
ends with the coupled inequalities used below. The dimension descent is
a separate argument in Part III. We use the following local premises
from the supplied main_2.tex, whose hash and label lines are checked
by [the tail checker](../../scripts/check_rank_flow_tail.py).

* A finite bond \(I_2(m)\), \(m\ge4\), or an induced \(D_4\)
  gives a finite-volume Coxeter face of codimension 2 or 4 by
  the projection and volume argument at 5494–5577. Parallel bonds
  do not qualify. The argument imposes no inheritance on other faces.
* At each stage choose one interior point \(z\) and one maximum of
  \(-z\cdot p/2\) at unit finite vertices and \(-z\cdot\nu\) on
  ideal rays. Here \(\nu\) is the least affine null sum when the
  smallest mark in each factor is one. Ties may be broken once.
  Use this functional throughout the stage. This normalization differs
  from the separate [minimum slack experiment](nearest_wall_lp.md).
* If both descent diagrams are absent, the local cusp argument
  at three:prop:cycle leaves only affine cycles with mean squared
  distance plus squared height at most 3. Their unit variances are
  \(r(r+2)/(6(r+1))\ge r/6\). All scales are at least one and
  \((n-1)/6>3\) throughout the tail. A maximum must be finite.
  Its diagram is a union of \(A\) chains.

For the last possibility use only the pair alternatives of
three:eq:four and the short-chain end bounds at 6295–6359.
With the notation of the [transfer calculation](extremal_vertex_transfer.md#how-to-reduce-the-target-to-four-dimensions)
choose nonnegative coefficients \(w_i\) on adjacent pairs and their
reflections. The mean of the two directional floors is \(q_i\).
The squared-distance row is
\[
     e_T\ge4w^\top q-2w^\top S w,\qquad
     S_{ij}=V_i\cdot(V_j+V'_j).
\]
The checker constructs its own multipliers in units of \(10^{-8}\).
Each lower bound is checked by an exact rational substitution with
outward radical enclosures. It needs no optimality assumption on the
multipliers. At rank 21 the mixed alternative with left index 1
needs the second edge ideal, and the mixed alternative with left
index 2 needs it finite. Omit one unavailable choice at each end,
checking all four combinations. No other rank gets this omission.

The row at rank 22 covers every higher rank. Write \(N=r+1\).
For each fixed \(i\le10\) both \(2i(N-i)/N\) and the adjacent
cosine increase. The polygon bound increases by the derivative in
three:lem:long. For the two finite ends the squared arguments of
\(J\) are \(1-2l(l+1)/((2l-1)^2 D_i)\) with \(l=N-i\)
and the counterpart with \(l=i+1,D_{i+1}\). These increase as
well, as do the two mixed floors. For \(a\le b\le11\), the sum
\(K_{ab}+K_{a,N-b}=\sqrt{a/b}/\sqrt{(1-a/N)(1-b/N)}\)
decreases. This bounds every entry of the subtracted form in the
correct direction. The enclosures at 22 bound the true coefficients
throughout the infinite range.

Every rank at least 21 now costs more than one. On smaller ranks
the dual pays \(1/21\) per rank and allows a loss \(1/21\) once
at a short chain. Thus the required squared norm is at least
\((n-1)/21\ge1\), while the original \(x\) has norm below one.
This is a uniform exclusion of a *failure to descend*. The same
argument cannot be applied unconditionally to a vertex containing
other component types.

Consequently, while \(n\ge26\), descend through one of those two
faces, choosing a new interior point there. Dimension decreases and
never falls below 22 in such a step. Stop at 22, 23, 24 or 25.
For any proposed first excluded dimension \(N\ge22\), all four
dimensions \(N,\ldots,N+3\) must be treated before using descent
from \(N+4\). No extrapolation of one numerical optimum is used.

## Uniform lift in a terminal dimension

Use unit mass on the terminal polytope and the single Part III mark
defined above. A finite mark has \(z=E(p-x)\) and true positive
slack \(E^{-2}=1-\sum\|x_T\|^2\). An ideal mark has true positive
slack \(z_0^2\) in its normalized upper-half-space chart. Use all
original wall normals and actual face incidences of this polytope.
A mixture integrates the following variables with the same weights.
Every directed arc carries nonnegative mass. At each node outgoing
mass minus incoming mass is one at the source, zero internally.
There is one sink. A path chooses a finite connected mark, a finite
disconnected mark, or an ideal mark, then consumes rank. Rank is
the whole component rank, never the number of its walls at a cusp.

A path earns a budget on entry and pays one lower cost per step.
For each experiment \(j\), impose
\[
       s_j\le\sum_{a} b_{ja}z_a,\qquad s_j\le3657/1000 .
\]
The \(b\)'s are signed gains and \(z_a\) are arc flows. All
\(s_j\) can take the true positive slack. Signed optima are useful,
so positivity is tested after maximizing. A nonpositive optimum
excludes the tested sector under its stated premises. A positive
optimum is necessary data only. We deliberately project out
unobserved contacts and common Gram entries. The same type and
geometry determine all costs before projection. Taking a minimum
over parallel arcs separately for each comparison is an outer
relaxation. Different minimizers across experiments need not be
simultaneously attainable. The LP does not select a catalogue of
vertex forests or face diagrams.

### Finite sectors

For connected \(A_n,B_n,D_n\), the baseline uses a directional
floor \(1/201\), and the improved row uses \(\sqrt5-2\).
Indeed any missing wall at a connected vertex has squared spatial
cost \(1+A^2\ge5/4\) in these ranks. Here \(A\) is the time
component of the missing wall at \(p\). For \(A_n\) a single
contact has diagonal \(2i(N-i)/N\). At position 1 the first label
giving cost above one is 5 and already gives at least
\((44/23)(3+\sqrt5)/8>5/4\). At position 2 a half contact
costs below one, the next label costs above \(5/4\). At position
3 or farther from both ends even a half costs at least \(30/23\).
Two half contacts on opposite ends cost one. Any increase of label
adds at least \(11/23\), and moving one position inward increases
the diagonal contribution alone by at least \((23-3)/(2\cdot23)\)
with no decrease in the off-diagonal lower bound. Three half contacts
already cost at least \(3\cdot11/23\). For \(B,D\) the stem
diagonals are \(2i\), the remaining ones at least \(n/2\).
At 1 the first single cost above one is \(2\cos^2(\pi/5)>5/4\).
At 2 the half cost is one. Two distinct contacts cost at least
\(1/2+1\). Therefore every finite cut has \(t^2\ge1/5\)
and the height comparison gives \(J(t)\ge\sqrt5-2\).
Ideal ends give \(1-1/d_i\) with \(d_i\) the dual length,
which suffices as well. Multiply the squared floor by the prefix or
two-end factor of [the finite analysis](extremal_finite.md).

In the disconnected sector consume rank exactly \(n\) with at least
two components. Use all spherical types including \(I_2(m)\) for
all \(m\ge5\), with \(A_2,B_2\) at labels 3,4. Put the optional
exceptional component first. For a nonexceptional component the
direction floor is \(J(1/2)\). The joint comparison uses the
[simultaneous cuts](extremal_finite.md#simultaneous-direction-bounds).
With no exception, allow a single discount from
\(\alpha=1-1/\sqrt2\) to \(J(1/2)\). With a singleton exception,
the default is \(\gamma=\sqrt3-\sqrt2\), allowing one discount
to \(\alpha\) and one to \(J(1/2)\). A nonsingleton exception
permits no discounts from \(\gamma\). The rank and remaining
discounts are the only suffix state. A lower bound on an individual
component and a directional floor on that component combine by maximum.

A special \(E_8\) with the mixed singleton wall of the supplied
manuscript at 7404–7430 forces the same exceptional singleton for
all such copies. Group this singleton and every special copy on
one arc. With at least two copies the joint test at 9648–9658 gives
\(18/29\) per pair, hence \(9j/29\) for \(j\) copies by summing
and dividing by \(j-1\). The grouped charge is never attributed to
one chosen member. The other \(E_8\)'s are called X8. Only the
catalogue and combined experiments use the initial cost pairs in
the [pinned comparison](extremal_lp.md#how-to-reproduce-the-arithmetic),
including the stated aggregate special prices. All those floors
are additional source hypotheses. No forest ledgers, subsequent
component trees or terminal contradiction tables are read.

### Ideal sector

Use all affine types at total rank \(n-1\), grouping the \(E_8\)
factors first. The initial comparison is \(C-\sum V_T\) with
\(C=3657/1000\). The [variance and cover argument](extremal_ideal.md)
bounds slack by the larger of
\(3-\sum V_T\) and \(C-\sum(V_T+(C-3)P_T)\), implemented by
two path choices. The scores are the full table at three:tab:measure
and the cover masses checked in the transfer calculation.
With exactly two \(E_8\)'s use \(7/4-\sum V_T\) by the two-copy
argument. The three-copy impossibility in the same note permits
an upper bound of zero on that alternative. This is a separate
geometric input to the joint comparison.

## Shared incidences and the LP dual

Count all finite vertices, all ideal edge ends, edges, two-faces,
three-faces, triangles, quadrilaterals and longer polygons with their
extra sides. A marked finite vertex counts once. A marked ideal
vertex contributes at least \(n\) edge ends by the product link.
A finite vertex contributes \(\binom n2\) corners. A cusp with
\(H\) edge ends contributes \(H(n-1)/2\) corners. Sum the original
corner weights in [the 26 atom coordinates](data.py) separately
on the two vertex classes and on the three face classes, with all
26 feature equalities and free dual potentials. Only the
nonnegative local atom decomposition is used, with no low-dimensional
extension of a high-dimensional sufficiency theorem. The counts are
projections of common face marginals, with no claim they characterize
the possible joint Gram data.

For edges \(f_1\), polygons \(f_2\), cells \(f_3\), use
\(f_{13}=\binom{n-1}2 f_1\), \(f_{23}=(n-2)f_2\).
Multiply the manuscript's Section 3 comparison and the refined
inequalities ext:eq:coupled by \(f_3\) to obtain the final count
rows. Include the polygon average bound with the correct parity.
The two known strict average inequalities may be relaxed to weak
inequalities. Only the budget comparisons need strict slack for a
geometric contradiction. The baseline has the same rank graph,
feature equations, incidence variables and direction budget. The
extension retains it and adds the three other budget comparisons
and the incidence inequalities. The dimension-57 model is a different
scope and no retention claim is made against it.

For each sector maximize its comparison variable minus 100 times the
other two sector masses. A unit path in the chosen sector attains
the conditional optimum whenever its gain exceeds every penalized
path. We check this condition exactly. A longest path potential
\(h\) satisfies \(h_u-h_v\ge b_{uv}\) for each arc, with the penalty
included on the first arc. Multiplying flow conservation by \(h_u\)
and adding nonnegative reduced costs certifies the bound \(h_{\rm start}\).
The maximizing path together with formal count marginals gives the
matching primal. Both are checked against the original, unmodified
rational input including every incidence row. This direct exact
method requires no floating point optimization or SDPA launch.

The formal count assignment uses \(f_{23}=6f_3,\ f_{13}=12f_3\),
only quadrilaterals and no bad cells. It illustrates precisely which
information this projection loses. No incidence realization is asserted.
