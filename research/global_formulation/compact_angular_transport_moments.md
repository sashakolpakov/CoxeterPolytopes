# Ordinary moments shared by edges and face maxima

## Simultaneous lift

Take any compact hyperbolic Coxeter chamber in dimension nine or ten
and the same interior vector \(z\) as in the [angular LP](compact_angular_model.md).
Use the parent [projection](compact_angular_projection_signs.md) and
[overlap](compact_angular_overlap.md) observations unchanged. In
particular keep one choice of the [minimal empty intersection](compact_angular_groups.md)
for each simplex group, the same node identifications and the same
ordinary incidences. Apply the [carrier comparisons](compact_angular_carriers.md)
to those very edges. The [moment extension](compact_angular_transport_moments.py)
below uses their original endpoint heights and the same vertex
labellings. Any averaging over labellings or splitting of dihedral
labels applies to the entire joint observation. This retains every
parent row, its normalization and all 26 free feature potentials.
There is no bound on labels, distances, facets or components other
than the rank condition. Dimension eight uses the same construction
as a control. The extension is proposed for review and gives no
dimension exclusion by itself.

Write \(H_p=-z\cdot p\) at unit vertices, \(\delta=-z^2>0\) and
\(M=\sum_p H_p^2\). Suppress the factor \(1/M\) in **all** sums,
including the old columns. Thus total is \(M\), slack is
\(\sigma=\delta f_0\), and an ordinary count has weight \(\delta\).
Multiply the whole observation by the same optional conic scale as
the parent. In the formulas \(T\) denotes an occurrence at a vertex.
Its unit normals have Gram \(G_T\), inverse \(C_T\) and nonnegative
heights \(f_i=-z\cdot n_i\). Put \(e_T=f_T^\top C_T f_T\).

## New columns and their scale

Take one scalar \(\theta=\sum_p\delta^2/H_p^2\) and the symmetric
matrices, summed by type,
\[
              Q_T=\sum_{p,T}\frac{\delta}{H_p^2}f_T f_T^\top .
\]
Only upper triangles are stored. For the pooled dihedral labels
from five on, replace the matrix by the single scalar
\(\sum_{p,T}\delta e_T/H_p^2\). Denote it by \(E_T\) in that case
and otherwise use \(E_T=\operatorname{tr}(C_T Q_T)\).
All new entries are nonnegative. The orthogonal decomposition
\(H_p^2=\delta+\sum_T e_T\) gives
\[
    \theta+\sum_T E_T=\sigma,\qquad E_T\le m_T,\qquad
    \theta+t^2 M\ge 2t\sigma .
\]
Here \(m_T\) is the [ordinary count](compact_angular_links.md) of
the type at vertices, combining all dihedral bins in the pool.
The last inequality sums \((\delta/H_p-tH_p)^2\) with
\(t=1/32,1/16,1/8,2/8,\ldots,1\). Each moment is bounded by
the corresponding old wall product or pooled energy, summed over
component counts, since \(\delta/H_p^2\le1\). Also
\(2Q_{ij}\le Q_{ii}+Q_{jj}\) by a square.

Use the [inverse enclosures](compact_angular_dual.md) entrywise,
counting off-diagonal products twice. In the equality use the
lower trace for an upper budget and the upper trace for the
reverse inequality. The lower trace has a strictly positive
coefficient on every matrix entry by connectedness and the
walk expansion. The program checks this after rounding. Thus
the upper budget bounds every new column from slack alone.

## The price of one shared edge

At one end of an edge let \(i\) be the released wall in \(T\).
For the unit outward dual put \(X_i=(C_T f_T)_i/\sqrt{C_{ii}}\).
Write \(j\) for the exchanged wall at the other end. The same
[projection onto the edge](compact_angular_length.md) has squared
height \(h=H_p^2-X_i^2=H_{p'}^2-X_j^2\). Its distances \(s,s'\)
to the endpoints are nonnegative and sum to the edge length \(L\).
In particular \(h/H_p^2=\operatorname{sech}^2 s\).
Put \(C=\cosh L\), \(v=\cosh(s-s')\). Then
\[
 \frac{h}{H_p^2}+\frac{h}{H_{p'}^2}
    =\frac{4(1+Cv)}{(C+v)^2}\le g(C),\qquad
 g(C)=\begin{cases}
       4/(C+1),&1\le C\le2,\\
       C^2/(C^2-1),&C\ge2 .
       \end{cases}
\]
The derivative in \(v\in[1,C]\) has the sign of \(C^2-2-Cv\).
The maximum occurs at \(1\) or \(C-2/C\), respectively.
The function \(t\mapsto g(e^t)\) is decreasing and convex on
\([0,\infty)\) by differentiation on each piece, with both
first derivatives equal to \(-8/9\) at \(\log 2\).

Use the marked [minimal intersection calculation](compact_endpoint_reach.md).
Clear all nodes of that intersection except the two exchanged
walls. The routine contact in the [group calculation](compact_angular_groups.py)
gives lower bounds \(q\) on the negative product after clearing
and \(a,b\) on the inverse squared projection lengths at the two
ends. Thus \(a\le c_i=C_{ii}\), \(b\le c_j\). Further clearing
increases the negative product and decreases both squared lengths,
by nonnegativity of the inverse and the signs of all contacts.
This gives \(C\ge q\sqrt{c_i c_j}\). For disjoint walls use
\(q=a=b=1\). For all other minimal intersections the construction
checks that \(\ell=q\sqrt{ab}\), with the root rounded down, is
at least one. No implication from a singleton group to disjointness
is used.

At the first end form \(\ell\max(1,c_i^-/a)\), with \(c_i^-\)
a lower bound for \(c_i\). For the pooled dihedral use the lower
inverse diagonal at label five. Minimize over ordered markings
of the complete minimal intersection family, discarding only
\(a>c_i^+\) for a finite upper bound and failures of the
[necessary rooted pattern test](compact_angular_incidence.md).
Indeed every connected labelled subset through the released
node after deleting the opposite wall occurs in its original
component. The pattern test allows all label bins of the pool.
The true marking therefore survives. Call the minimum \(u_i\).
At the two ends the true marking gives
\[
  u_i u_j\le\ell^2(c_i/a)(c_j/b)\le C^2.
\]
By convexity in the logarithm and monotonicity,
\[
 \boxed{\qquad \frac{X_i^2}{H_p^2}+\frac{X_j^2}{H_{p'}^2}
      \ge p_i+p_j,\qquad p_i=1-\tfrac12 g(u_i).\qquad}           \tag{1}
\]
Round each price down. The bound uses one common edge length
before separating its two charges.

Sum (1) with ordinary weights. The available term for axis \(i\)
is \(v_i Q_T v_i^\top\) with \(v_i=(C_T)_{i,*}/\sqrt{C_{ii}}\),
using entrywise upper bounds. In the pool use \(E_T\) per axis
by projection. Demand \(p_i m_T\). Also sum on the edges having
a retained component of rank at least \(k\), for \(2k>n-1\).
There can be at most one. If \(T-i\) already contains it, demand
the full price. Otherwise count the eligible ends by the
ordinary ordered pair column for \(T\) and each other occurrence
of rank at least \(k\). Repeated types count distinct occurrences.
For axes that could occur, the full available term bounds the
restricted one. All other axes are omitted. Thus the tests share
the same normalized moments without listing vertex forests.

## Polar maxima with the same moments

At a vertex release \(q\) directions \(L\), keeping the others
in \(S\). Put \(x_L=(\delta+f_S^\top C_S f_S)/H_p^2\). Use
the [ordinary cap comparison](compact_angular_ordinary_caps.md)
with its pair and quartet marks and corresponding weight
\(\eta_L=1+\sum_{T,k,A\subseteq T\cap L} a_A\), where
\(|A|=k\in\{2,4\}\). It gives
\[
   2^q \delta f_q \ge \sum_{p,L}\delta\eta_L\Phi_q(x_L).
\]
Include \(q=2\) with \(\Phi_2(x)=x\). Indeed the same cap
argument holds at \(b=1/2\), where the geometric mean in the
beta integral reduces to \(1+t-v\). Dropping the cap correction
gives \(\eta_L\sqrt x\ge\eta_L x\). For \(3\le q<n\) use
\(\Phi_q(x)=(x/(1-\alpha+\alpha x))^{(q-1)/2}\) with
\(\alpha=\min(1/4,(q-3)/(q+1))\).

We bound the sum \(R=\sum_{p,L}\delta\eta_L x_L\) from below.
The unmarked part starts with \(\binom nq\theta\). For each
component use the [walk matrices](compact_angular_walks.md)
against \(Q_T\). A support \(J\) contributes on exactly
\(\binom{n-|J|}q\) releases. For a mark of size \(k\) in the
same component, add the multiplier
\[
    B(J)=\binom{n-|J|-k}{q-k}
       \sum_{\substack{A\subseteq T\setminus J\\|A|=k}} a_A
\]
when \(k\le q\), using zero for impossible binomials. In the
pool use just \(\binom{n-2}q E_T\), retaining both nodes.
A mark in the pool already uses both, so there is no internal
marked term there.

For a mark in \(T\) it remains to charge the constant and
the energy outside \(T\). Conditional on the marked directions,
the other releases are uniform among \(n-k\) directions. Use
the minimum \(c\) of one and all the [unmarked retained fractions](compact_angular_ordinary_caps.md#averaging-the-releases-of-one-component)
\(c_D(n-k,q-k,0)\) for \(|D|+|T|\le n\). The missing contribution
is at least \(B(\varnothing)c(m_T-E_T)\) since the constant
survives entirely. Use the upper trace here and the lower walk
matrices above. The exact sum of \(\delta\eta_L\) is
\(\binom nq\sigma+\sum_{T,k} B(\varnothing)m_T\).

Take the tangent of \(\Phi_q\) at \(t=(n-q)/n\), the mean
retained fraction for orthogonal axes at zero constant energy.
For \(q=2,3\) the comparison is linear. Otherwise use
\(s=\Phi_q(t)(q-1)(1-\alpha)/(2t(1-\alpha+\alpha t))\)
and loss \(d=ts-\Phi_q(t)\). Rounding \(\Phi_q(t)\) down in
both coefficients scales the tangent toward zero, still a lower
bound by nonnegativity. Then round the slope down and the loss
up. Sum \(s x_L-d\) against the marked ordinary weights using the
lower bound for \(R\). This ties the edge and polar tests to one
moment assignment even for small positive \(\sigma\).

The control evaluates the rows in the exact quadratic field of
the stored chamber at its interior point and at the sum of that
point and the first vertex ray. It checks that these centres are
distinct and strictly inside all the original walls. It checks (1) on
every edge and the polar weight and ratio sums against direct
projection on all releases. It includes the Cauchy tests at
the original common scale. As with the parent, the zero
assignment remains feasible. Only a verified obstruction to
positive ordinary mass could exclude a dimension.
