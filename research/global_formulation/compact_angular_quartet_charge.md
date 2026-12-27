# Four Gaussian signs at a vertex

The [coefficient calculation](compact_angular_quartet_charge.py)
gives a proposed upper bound for the vertex term in the
degree-four exterior angle identity. It uses only existing
[angular observations](compact_angular_model.md) and
[walk weights on pairs](compact_angular_walk_capacity.md).
It applies to every compact hyperbolic Coxeter chamber in dimension
nine or ten, with a control in dimension eight. The incenter,
common scale, parent inequalities and 26 free feature prices stay
unchanged. This calculation needs independent review.

## The weight of a quartet

Write \(S\) for the incident walls at a vertex \(p\), \(G\) for
their unit Gram matrix and \(C=G^{-1}\). Use the one interior
vector \(z\) of the angular observations. Put
\[
 f_i=-z\cdot n_i,\qquad \delta=-z^2,\qquad
 e_D=f_D^\top G_{DD}^{-1}f_D,\qquad H_p^2=\delta+e_S .
\]
Take \(e_\varnothing=0\). For an unordered four-element set \(I\)
of released walls the resulting four-face has squared projection
height \(Z_I^2=\delta+e_{S-I}\). Equivalently, this is the sum of
the [nonnegative walk weights](compact_angular_walks.md)
\(w_J\) over \(J\subseteq S-I\), including \(w_\varnothing=\delta\).
The order in which the four walls are released does not matter.

Let \(X\) be a centered Gaussian with covariance \(C\), and set
\(\kappa_I=\mathbb E\prod_{i\in I}\operatorname{sgn}X_i\).
For pairs use the notation \(\rho_{ij}=\kappa_{\{i,j\}}\).
The quantity to be bounded is
\[
 K_{04}=\frac1M\sum_p\sum_{I\subseteq S,\ |I|=4} Z_I^2\kappa_I,
 \qquad M=\sum_p H_p^2 .
\]
An overall conic multiplier applies to both sides. Below we omit
the common divisor and multiplier. Each \(I\) is counted once at
each incident vertex.

To see the origin of these signs, project the normals of \(I\)
off the other incident walls. Their Gram matrix has inverse
\(C_{II}\) by the Schur complement. A standard Gaussian expanded
in this projected basis therefore has coefficient covariance
\(C_{II}\). The exterior angle at the vertex in this face is
the probability that all coefficients are positive. Expanding
the product of their sign indicators gives
\[
     16\beta_I=1+\sum_{\{i,j\}\subset I}\rho_{ij}+\kappa_I .
\]
The covariance always comes from the **full** incident diagram.
In particular retaining a walk support does not change it.

For a connected component \(T\) of rank \(r\) let \(R(T)\)
and \(Q(T)\) sum \(\rho\) and \(\kappa\) over its pairs and
quartets, respectively. From the analogous pair identity and
the [exterior sums](compact_angular_contraction.md) \(B_j(T)\)
on releasing \(j\) walls,
\[
 R(T)=4B_2(T)-\binom r2,\qquad
 Q(T)=16B_4(T)-\binom r4-\binom{r-2}2R(T).
\]
Use zero when there are too few nodes. These totals are rational
for each fixed type. A pooled isolated dihedral of label \(m\ge5\)
has \(R=1-2/m\le1\) and \(Q=0\). We use one as an upper bound
for its pair sum, always on a nonnegative quantity.

## Bounds on individual signs

If \(k_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}}\), the planar Gaussian
formula gives \(\rho_{ij}=2\arcsin(k_{ij})/\pi\).
Conditioning on a set of Gaussian coordinates being zero
deletes those coordinates from the precision matrix \(G\).
The remaining covariance is the inverse of that principal
submatrix, hence entrywise nonnegative by the inverse Gram
series. Write \(\rho_{kl\mid J}\) for the corresponding pair
expectation conditioned on \(J\).

Fix \(i\in I\), normalize variances to one and replace \(X_i\)
by \(X_i(t)=tX_i+\sqrt{1-t^2}\,Y\) with \(Y\) independent
standard normal. The four-sign expectation starts at zero.
Its derivative is
\[
 \sum_{j\in I-\{i\}}\frac{2k_{ij}}{\pi\sqrt{1-t^2 k_{ij}^2}}\,
        \rho_{kl\mid i(t),j},\qquad \{k,l\}=I-\{i,j\}.
\]
Indeed differentiating a Gaussian density in a symmetric
off-diagonal covariance entry gives the mixed spatial derivative
in those two coordinates. Integrating it on each sign region
gives four times the bivariate density at zero times the
conditional sign expectation. The path is positive definite on
the closed interval, so Gaussian domination justifies differentiation.

After conditioning on \(j\), write \(r,a,b\) for the correlations
of \(kl,ki,li\). Conditioning further on each of the three
coordinates in turn shows \(r\ge ab,\ a\ge rb,\ b\ge ra\).
Conditioning on \(i(t)\) in addition to \(j\) makes the correlation
of \(k,l\) equal to
\[
 \frac{r-vab}{\sqrt{(1-va^2)(1-vb^2)}},\qquad
 v=\frac{t^2(1-k_{ij}^2)}{1-t^2 k_{ij}^2}.
\]
This decreases weakly in \(v\). In the derivative use
\(a(r-vab)\le b(1-va^2)\) and \(b(r-vab)\le a(1-vb^2)\).
Since \(v\) increases from zero to one, integration yields
\[
 0\le\sum_{j\ne i}\rho_{ij}\rho_{kl\mid i,j}
 \le \kappa_I \le
 \sum_{j\ne i}\rho_{ij}\rho_{kl\mid j}.
\]
Both sums run over \(I-\{i\}\). Intersect the bounds for the
four possible \(i\) with \([0,1]\). Each pair uses the principal
inverse enclosures of the walk calculation and the
[rational angle bounds](compact_angular_dual.md) applied to
\(\arcsin k=2\arctan(k/(1+\sqrt{1-k^2}))\).

## Paying for the surviving energy

Given a list of intervals for nonnegative numbers with known sum,
maximize any linear form on that list by taking every lower bound
and filling the remaining mass in decreasing order of coefficient,
up to the individual upper bounds. Moving mass from a smaller to
a larger coefficient proves optimality. The true sign products
are a feasible list.

Different components are independent, and an odd number of signs
in a component has mean zero. There are only two cases to charge.

* **Four nodes in \(T\).** Their sum at \(p\) is
  \[
       Q(T)(H_p^2-e_T)+\sum_{I\subseteq T,\ |I|=4}\kappa_I e_{T-I}.
  \]
  The first part uses the copies and energy of \(T\). For the
  second part pad each inverse \(G_{T-I,T-I}^{-1}\) by zeros on
  \(I\). For each matrix entry maximize the sum of its upper
  enclosures times \(\kappa_I\) with known total \(Q(T)\).
  Round each resulting price upward to a multiple of \(10^{-10}\).
  Entrywise domination suffices since \(f_i f_j\ge0\). The existing
  wall-product columns use the diagonal once and the off-diagonal
  twice.
* **Two nodes in each of \(T,U\).** For an unordered pair of
  distinct occurrences the contribution is
  \[
   R(T)R(U)(H_p^2-e_T-e_U)+R(U)L(T)+R(T)L(U),
   \qquad L(T)=\sum_{\{i,j\}\subset T}\rho_{ij}e_{T-\{i,j\}} .
  \]
  The residual in parentheses is nonnegative by orthogonality.
  In the ordered sum the first term has factor \(1/2\), and
  \(R(U)L(T)\) has factor one. The pair column for equal types
  already counts the two orders of distinct occurrences. Each
  ordered charge column measures the energy of the first occurrence.

To bound \(L(T)\), expand each energy into its nonempty walk
supports. For fixed \(J\subseteq T\) its weight occurs with
coefficient \(\sum_{i<j,\ i,j\in T-J}\rho_{ij}\). Bound this
coefficient using the pair intervals, the known total \(R(T)\)
and the same filling rule with coefficients zero or one.
Take the largest upper bound over connected supports of the
given size and round upward to a multiple of \(10^{-10}\).
Disconnected supports have zero weight. No internal pair survives
a nonempty support in a pooled dihedral. The ordered
[support-size sums](compact_angular_walk_capacity.md) therefore
supply all remaining terms. The calculation uses no extra LP
variables and imposes no label or edge-length bound.

## Scope of the control

The control uses the exact incenter of the compact eight-dimensional
example. It forms the actual energies by inverting the raw Gram
matrices and recovers walk weights by subset inversion. A separate
upper comparison uses the same sign intervals and totals, now
maximizing directly with the physical residual energies in the
quadratic field before forming any matrix or support-size price.
It uses the actual label five in the example's dihedral pool.
The check compares the emitted row against this direct bound.
It does not independently evaluate the Gaussian integrals, test
absent types or give a dimension exclusion.
