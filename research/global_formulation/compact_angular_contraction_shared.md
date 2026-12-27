# The common centre in the contraction inequalities

These [proposed rows](compact_angular_contraction_shared.py) retain
the [contraction comparisons](compact_angular_contraction.md), their
ordinary volume normalization and all 26 free feature prices. The
scope is every compact hyperbolic Coxeter chamber in dimensions nine
and ten, with dimension eight for control. No new observations are
needed. Independent review is pending.

Fix one even-dimensional face \(E\) of dimension \(d\ge2\).
We compare **all** faces \(F\) of dimension \(m\) containing \(E\),
where \(d+2\le m<n\). Set \(k=n-d,\ r=m-d,\ s=n-m=k-r\).
The \(k\) walls retaining \(E\) form a spherical diagram \(S\).
Each choice of \(r\) walls to release gives one \(F\), since the
chamber is simple. The squared projection heights at those faces
come from the same vector. In particular a component left intact
by a release keeps its entire contribution.

## One incidence

Let \(o\) be the normalized common centre and \(f_i=-o\cdot n_i\)
for the original unit wall normals. For any face with retaining set
\(J\), put \(e_J=f_J^\top G_J^{-1}f_J\), using its unit Gram.
We write \(e_E,e_F\) for these numbers on the two faces. They equal
the squared heights of the projected centre less one. Nested
orthogonal projections give \(0\le e_F\le e_E\), and \(e_E>0\).

Use \(V_d(E,t)=2\operatorname{vol}_d(E_t)/\omega_d\) under Klein
contraction by \(\sqrt{1-t}\), with \(\omega_d\) the area of the
unit \(d\)-sphere. Write \(P=\beta_0(E,F)\) for the original exterior
angle as a fraction of the normal sphere. The
[derivative identities](compact_angular_contraction.md#the-same-angle-derivative-in-two-dimensions-of-a-flag)
give
\[
 T_d(F)=\sum_{E\subseteq F,\ \dim E=d}
           \int_0^1(-V'_d(E,t))\,\beta_t(E,F)\,dt ,
 \qquad
 T_d(F)=\sum_{j=d,d+2,\ldots\le m}(-1)^{(j-d)/2}
       \sum_{\dim G=j,\ G\subseteq F} V_j(G,0)\beta_0(G,F).
\]
In particular the change of variable \(y=V_d(E,t)/V_d(E,0)\)
integrates the angle over \(0\le y\le1\) with multiplier \(V_d(E,0)\).
Put \(u=y^{2/d}\), \(z=e_F/e_E\), and \(b=(r-1)/2\).
The [volume and cap comparisons](compact_angular_contraction.md#integrating-the-cap-estimate)
give
\[
 u\le\frac{1-t}{1+t e_E},\qquad
 \frac{\beta_t(E,F)}P\ge g_a(x),\quad
 g_a(x)=\left(\frac{x}{1-a+a x}\right)^b,\qquad
 x=\frac{1+t e_F}{1+t e_E}.
\]
Here any \(0\le a\le1/4\) is valid since \(P\ge2^{-r}\).
The new step retains the ratio \(z\) in the elementary identity
\[
                 x=z+\frac{1-z}{1+t e_E}\ge u+(1-u)z .
\]
The function \(g_a\) increases. We derive rational lines \(q+h z\)
below its integral, with \(h\ge0\).

The sign of \(g_a''(x)\) for \(0<x<1\) is the sign of
\((b-1)(1-a)-2ax\). For \(r=2,3\) take \(a=1/4\). Concavity
gives \(g_a(u+(1-u)z)\ge (1-z)g_a(u)+z\). For \(r\ge4\)
take \(a=\min(1/4,(b-1)/(b+1))\). Convexity then gives the
two lower bounds
\[
       g_a(u)+g_a'(u)(1-u)z,\qquad
       1-b(1-a)(1-u)(1-z).
\]
The second integrates to the line with \(h=2b(1-a)/(d+2)\)
and \(q=1-h\). For the other estimates use
\[
 Q=\frac d{m-1}\sum_{i=0}^8
                \frac{(b)_i}{((m+1)/2)_i}a^i ,
\]
where \((v)_i=v(v+1)\cdots(v+i-1)\). Indeed \(Q\) is a lower
bound on \(\int_0^1g_a(u)\,dy\) by expanding
\((1-a(1-u))^{-b}\) and keeping nine nonnegative terms.
With \(dy=(d/2)u^{d/2-1}du\), the integrals are beta integrals,
or follow by repeated integration by parts. Thus for \(r=2,3\)
we take \(q=Q,\ h=1-Q\), using \(1-z\ge0\).

For the tangent at \(u\) when \(r\ge4\), take \(q=Q\).
Since \(g_a'(u)=b(1-a)u^{b-1}(1-a(1-u))^{-b-1}\), the same
expansion for \(\int_0^1(1-u)g_a'(u)\,dy\) gives the lower bound
\[
 h=\sum_{i=0}^8 h_i,\qquad
 h_0=\frac{2bd(1-a)}{(m-3)(m-1)},\qquad
 \frac{h_{i+1}}{h_i}=\frac{a(r+1+2i)(i+2)}{(i+1)(m+1+2i)} .
\]
Indeed the \(i\)-th integral before multiplying by its series
coefficient is \((d/2)\operatorname{B}((m-3)/2,i+2)\).
Each proposed line therefore charges at least
\(V_d(E,0)P(q+h e_F/e_E)\) to this incidence.

## Summing before discarding the heights

For a spherical diagram \(S\) of rank \(k\), let \(B_r(S)\) be
the sum of its exterior angles at all releases of \(r\) nodes,
zero if \(r>k\). This is the sum of the rank-\((k-r)\) entries
of the [exterior matrix](compact_angular_contraction.md#exterior-coefficients-from-the-internal-ones)
in row \(S\). A bar on a diagram replaces all isolated dihedral
labels at least six by six. At any particular release this can
only decrease the angle. Indeed the only changing factor comes
from deleting both nodes of such a component and equals
\((l-1)/(2l)\) at label \(l\).

Fix a component occurrence \(D\) of \(S\). On releases retaining
it intact, \(e_F\) includes \(e_D\), and the exterior angles sum
to \(B_r(S-D)\) by orthogonality. On other releases the retained
part of \(D\) contributes at least the sum of \(f_i^2\) over its
retained nodes, by the nonnegative inverse Gram series. Each node
is retained without all of \(D\) in precisely
\(\binom{k-1}r-\binom{k-|D|}r\) releases. Each such release has
angle at least \(2^{-r}\). The contribution is counted separately
in the orthogonal energy of each original occurrence.

Choose \(\lambda_D\ge0\) with \(\sum_{i\in D} f_i^2\ge\lambda_D e_D\).
For an unbounded dihedral label use zero. For other components form
a rational matrix \(G_-\) by replacing positive contacts at labels
three, four and five by \(1/2,707107/10^6,809017/10^6\), respectively.
These are upper bounds, checked by squaring, so \(G_-\le G_D\)
entrywise. The generator solves \(G_-v=\mathbf1\) exactly and
checks this equation and \(v>0\). Hence \(G_Dv\ge\mathbf1\)
and \(v\ge G_D^{-1}\mathbf1\) by inverse positivity. The largest
eigenvalue of the symmetric nonnegative inverse is bounded by its
maximum row sum. We use \(1/\max_i v_i\) rounded down to a multiple
of \(10^{-8}\) for \(\lambda_D\).

Since \(e_E=\sum_D e_D\), summing first and then taking a minimum
gives the uniform estimate
\[
 \sum_{F\supset E,\ \dim F=m} \beta_0(E,F)\,\frac{e_F}{e_E}
 \ \ge\
 L_r(\bar S)=
 \min_{D\subset S}
 \left[B_r(\overline{S-D})+
  \frac{\lambda_D}{2^r}
     \left(\binom{k-1}r-\binom{k-|D|}r\right)\right].
\]
The minimum is over occurrences. Repeated types need no division.
For \(S=A_1^k\) the estimate is exact, giving
\(L_r(S)/B_r(S)=(k-r)/k\). For example at \(n=9,d=2,m=5\)
the new factor on this source is \(Q+(1-Q)4/7>11/14\),
since \(Q>1/2\).

## The linear rows and the choice on a merged class

For every source the new lower coefficient on \(V_d(E,0)\) in
\(\sum_F T_d(F)\) is
\[
                       q B_r(S)+h L_r(\bar S).                  \tag{1}
\]
This argument uses all \(m\)-faces. A second row sums just the
targets whose \(s\) retaining nodes are singletons, when \(s\ge2\).
For this row use (1) only on the all-singleton source, since all
of its targets belong to this class. For other sources keep the
corresponding target coefficient of
[the earlier comparison (9)](compact_angular_contraction.md#a-lower-mean-on-each-class-of-containing-faces).

Use the [same label tags](compact_angular_contraction.md#linear-rows-and-the-dihedral-tags)
at every step of a flag. Formula (1) depends on the unbounded
labels only in the linear exterior sum. Its expectation is exact
with the six and infinity tags, since the second term depends
only on the merged source. The parent comparisons were also
proved for each actual source after summing over containing
targets and taking the tag expectation.

Begin with the parent coefficients, summed over the prescribed
targets. For a proposed line round (1) down to a multiple of
\(10^{-8}\) on each tagged refinement. Replace the selected
coefficients for a merged source **only if every refinement**
improves weakly. Thus a single comparison is used on the whole
merged class. Taking the maximum separately at the random
refinements would have no such justification. Subtract the selected
lower coefficient from the corresponding \(B_r(S)\), or from the
singleton-target part of that exterior sum. This is the coefficient
on the measured volume of type \(S\). Higher even dimensions keep
the alternating coefficients in \(T_d\). Omit unchanged rows and
the whole-chamber target, whose retained energy vanishes.

The control reconstructs the volumes by the unshifted angle sums
on all faces of the eight-dimensional example, checks their
exterior identity and evaluates the emitted rows. At its actual
incenter it also computes every relevant retained subset energy
directly in the quadratic field. After subtracting intact components
it compares the residual with the singleton charge and checks the
sum against \(L_r(\bar S)e_E\). These are arithmetic controls,
without numerical integration of the deformation. The proposed
strengthening alone makes no dimension claim.
