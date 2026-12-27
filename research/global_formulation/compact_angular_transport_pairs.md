# Which component pays for an ordinary incidence?

Use the [ordinary moments](compact_angular_transport_moments.md) of the
same compact chamber in dimension nine or ten. The eight-dimensional
control uses the same formulas. The [additional columns and rows](compact_angular_transport_pairs.py)
are appended to those moments. All earlier constraints, the common
centre, the vertex labellings, the normalization and the 26 free feature
potentials are unchanged. There is no upper bound on dihedral labels.
We suppress the same common factor as in the parent formulas.

## Marking one component

At each vertex of height \(H\), write \(e_A=f_A^\top C_A f_A\) for
the energy of an occurrence \(A\) of a spherical component. Divide
the ordinary weight \(\delta\) of the vertex between the occurrences
and one empty mark, in proportions
\[
             \frac{e_A}{H^2},\qquad \frac{\delta}{H^2}.
\]
These sum to one. We use this partition before summing over vertices.
The total weight marked on type \(T\) is the parent's \(E_T\), and the
empty weight is \(\theta\). Keep the actual \(E_T\) as a column between
the two rational trace bounds, reusing the parent's scalar for its
dihedral pool. In particular
\[
                        \theta+\sum_T E_T=\sigma.
\]

An occurrence of type \(T\) contributes \(\delta^2/H^2\) to
\(\theta_T\). Each ordered pair of **distinct occurrences** of types
\(D,T\) contributes \(\delta e_A/H^2\) to \(R_{DT}\) where the
first occurrence is \(A\) of type \(D\). Include all ordered types
of total rank at most \(n\). Counting the occurrences and their ranks
gives, with \(m_T\) the ordinary mass of type \(T\),
\[
\begin{aligned}
     m_T &= E_T+\theta_T+\sum_D R_{DT},\\
     \sum_T |T|\theta_T &= n\theta,\\
     \sum_T |T| R_{DT} &= (n-|D|)E_D.
\end{aligned}
\]
Indeed an occurrence receives its own mark, the empty mark and all
marks on other occurrences. A mark on \(D\) leaves rank \(n-|D|\)
outside that occurrence. Thus also
\[
 \theta_T\le\lfloor n/|T|\rfloor\theta,\qquad
 R_{DT}\le\lfloor(n-|D|)/|T|\rfloor E_D,\qquad
 R_{DT}+R_{TD}\le P_{DT},
\]
where \(P_{DT}\) is the ordinary mass of ordered pairs. The last
inequality adds the probabilities of the two distinct marks. In
particular it reads \(2R_{TT}\le P_{TT}\) for repeated types.

The [ordinary pair coordinates](compact_angular_links.md) share
one label for either order of two different types. Sum over all
ordered bin pairs mapping to \(D,T\) in the pooled schema. Within
the same dihedral pool, a pair from two different bins therefore
uses the shared column twice. A single bin uses its diagonal column
once, since that column already counts ordered distinct occurrences.
All formulas commute with splitting or averaging the observations
using the same weights as the parent.

## Whole blocks of rank

Fix \(2\le k\le n\) and write \(b(s)=\lfloor s/k\rfloor\).
In components of total rank \(s\), the sum of \(b\) of their ranks
is at most \(b(s)\), by counting disjoint blocks of \(k\) nodes.
With the empty mark, then with a mark on a fixed occurrence of
type \(T\), this gives
\[
  \sum_T b(|T|)\theta_T\le b(n)\theta,\qquad
  \sum_D b(|D|)R_{TD}\le b(r)E_T,\qquad r=n-|T|.
\]
When \(k\) divides the available rank, the corresponding exact
rank equation and nonnegativity already give this inequality.
The generator omits those cases.

Now fix an occurrence of \(T\) and count only outcomes where it
is unmarked. For each distinct occurrence of \(D\), the weight
where both are unmarked contributes to \(P_{TD}-R_{TD}-R_{DT}\).
An empty mark leaves rank \(r\) outside the fixed occurrence.
A mark on another occurrence of type \(U\) leaves only rank
\(r-|U|\) there for the unmarked components. Hence
\[
 \sum_D b(|D|)(P_{TD}-R_{TD}-R_{DT})
       \le b(r)\theta_T+\sum_U b(r-|U|)R_{UT}.
\]
This applies also when the two occurrences have the same type.
The remaining rank can vary even when \(k\) divides \(r\), so
this last row is used for every \(2\le k\le r\). For \(k>r\)
both sides vanish.

## Partition of the edges

Call a component large when its rank \(r\) satisfies \(2r>n-1\).
The \(n-1\) retaining walls of an edge have at most one such component.
Its type is the same at both ends. We also allow the case with none.

At a vertex release node \(i\) in one occurrence of \(T\). Partition
these ends by the large component \(D\) **outside** that occurrence,
using a base class if there is none. The ordinary count and marked
energy of an external class are \(P_{TD}\) and \(R_{TD}\). An
occurrence can be counted at most once for this axis because the
outside rank is at most \(n-1\). The base class has count and energy
\[
     m_T-\sum_{D\ {\rm large}}P_{TD},\qquad
     E_T-\sum_{D\ {\rm large}}R_{TD}.
\]
The partition is by occurrences even when a large component has the
same type as \(T\). If \(T-i\) contains a large component, its type
is determined by the rooted diagram, and the rank condition leaves no
room for any external class. Assign the base class to this internal
type if it exists and to the case with no large component otherwise.

For each axis and each class record \(Y=\sum\delta X_i^2/H^2\). If
\(W\) denotes its marked energy, then
\[
                  \ell_i W\le Y\le W,
       \qquad \ell_i\le\min_j K_{ij}^2 ,
\]
where \(K\) is the unit dual Gram on \(T\). In fact the projected
vector is a sum of unit duals with nonnegative coefficients
\(f_j\sqrt{C_{jj}}\). Its squared norm is \(e_A\) and its component
on the \(i\)-th unit dual is \(X_i\). The latter is at least
\(\min_j K_{ij}\) times the sum of the coefficients, hence at least
\(\min_j K_{ij}\sqrt{e_A}\). The upper bound follows by projection.
For the dihedral pool take \(\ell_i=16/25\), since
\(\cos(\pi/5)>4/5\). For every other type the sum of the \(Y\)'s on
this axis lies between the two rational enclosures of
\(v_iQ_Tv_i^\top\) from the parent. Each matrix entry is nonnegative.

In each retained type, including the case with none, sum \(Y\)
minus the parent's price \(p_i\) times the class count. This sum is
nonnegative by the two-end inequality (1) of the parent, because the
two ends belong to the same retained type. In particular summing
over types of rank at least \(k\) covers every parent threshold with
\(2k>n-1\). No separate edge choices at different thresholds are needed.

## Polar maxima

For a mark of size \(k\) in type \(T\) let \(w=B(\varnothing)\)
as in the parent. For every possible outside occurrence \(D\) put
\(c_D=c_D(n-k,q-k,0)\), the lower fraction of its energy retained
when the remaining \(q-k\) directions are released uniformly. Let
\(c\) be the minimum of one and these fractions. The empty energy
is retained completely. Hence the outside contribution to the
weighted sum of projection ratios is at least
\[
              w\left(\theta_T+\sum_D c_D R_{DT}\right).
\]
This includes a second occurrence of the same type among the
possible outside occurrences. The walk calculation inside the
marked component is unchanged.

The earlier row used \(wc(m_T-E_T^+)\), with the upper trace
\(E_T^+\). By the exact mass identity the improvement equals
\[
   w(1-c)\theta_T+
   w\sum_D(c_D-c)R_{DT}+wc(E_T^+-E_T).
\]
Every summand is nonnegative. The generator adds these terms to
the already rounded lower bound, rounding each scalar multiplier
down and using one common multiplier for the trace difference.
The polar weight sum is unchanged. Use the parent tangent at
\(t=(n-q)/n\). For \(q>3\) also take the tangents at \(t/2\)
and \((1+t)/2\) with the same downward slope and upward loss
convention. For \(q=2,3\) the comparison is linear.

All added columns are nonnegative. The active energies and the
empty weight sum to \(\sigma\). The rank bounds then control all
pair and empty incidences, and each axis contribution is bounded
by its class energy. Thus the new coordinates vanish at
\(\sigma=0\), independently of the old total height.

The control uses the two distinct interior centres of the parent.
It computes the pair counts and energies directly, checks the
whole-block inequalities on these measurements, identifies the
large type on each actual retaining forest, checks the paired edge
charges and compares each resulting row with the direct sum.
The polar lower bound is compared with both its predecessor and
the direct projection sum over all releases. A separate coefficient
check covers mixed dihedral bins absent from this chamber. These
checks concern the implementation. A dimension exclusion requires
a verified certificate and review of the joint lift.
