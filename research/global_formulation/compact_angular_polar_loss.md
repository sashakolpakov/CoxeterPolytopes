# Loss of maximizing probability in the Klein chart

**Proposal pending implementation, testing and independent review.**
This strengthens the upper comparison in
[polar sections](compact_angular_polar_sections.md#an-upper-bound-using-the-same-incidences).
Use one original incenter and the parent normalization, all rank
partitions, all wall labels and the 26 free feature prices. The proposed
LP rows use existing columns in dimensions nine and ten and the control
in eight. No dimension exclusion is claimed.

## A comparison on one incidence

Let \(p\) be a vertex of a proper \(q\)-face \(F\), \(q\ge3\).
Take the unit inward edge directions \(u_i\) of \(F\) there. Their
Gram \(K\) is the principal submatrix of the normalized inverse of
the vertex wall Gram on the released nodes. Put
\[
 \delta=-z^2,\quad H=-z\cdot p,\quad f_a=-z\cdot n_a,\quad
 W=\delta+e_S,\quad e_S=f_S^\top G_S^{-1}f_S,\quad x=W/H^2 ,
\]
where \(S\) is the full set of retaining walls of \(F\), \(n_a\)
are original outward unit normals and \(z\) is the common timelike
interior vector. Project \(z/H\) onto the tangent space of \(F\) at
\(p\), calling the projection \(v\). Set \(y_i=v\cdot u_i=X_i/H\).
Then
\[
      \alpha=y^\top K^{-1}y=\|v\|^2=1-x<1.
\]
Indeed projection onto the Lorentz span of \(F\) retains \(H(p+v)\),
of square \(-W\). The differential of the Klein chart on a tangent
vector \(w\) is \((w+(v\cdot w)p)/H\). Thus its induced metric,
up to scale, is \(I-vv^\top\).

Interpolate the Gaussian edge derivatives by the covariance
\[
                  K(t)=K-t yy^\top,\qquad 0\le t\le1 .
\]
Write \(P(t)\) for the probability that all coordinates are positive.
By central symmetry this also counts a maximum. The tangent probability
is \(P=P(0)\) and the chart probability is \(P'=P(1)\). The
covariances are positive definite throughout since \(\alpha<1\).

For a pair \(i<j\) put
\[
 \begin{split}
 a&=y_i,\quad b=y_j,\quad k=K_{ij},\quad
 w=a^2+b^2-2kab,\qquad h=w/(1-k^2),\\
 d&=2ab-k(a^2+b^2),\quad A(t)=(1-ta^2)(1-tb^2),\quad
 z_2(t)=1-th .
 \end{split}
\]
The number \(h\) is the squared norm of the projection onto this pair
of directions, so \(0\le h\le\alpha\). We have \(a,b\ge0\),
\(a\ge kb,\ b\ge ka\). In fact, for the full vertex inverse \(C\),
\(X_i=(Cf)_i/\sqrt{C_{ii}}\), and \(X_i-kX_j\) has coefficients
\((C_{il}-C_{ij}C_{jl}/C_{jj})/\sqrt{C_{ii}}\). These are nonnegative
by the inverse Gram after deleting \(j\), extended by zero. Hence
\[
       d-(1-k^2)ab=(a-kb)(b-ka)\ge0.                            \tag{1}
\]

### Differentiating the probability

Let \(p_{ij}(t)\) be the probability of the remaining signs conditional
on coordinates \(i,j\) both being zero. With
\(\rho(t)=(k-tab)/\sqrt{A(t)}\), the contribution of this pair to
\(-dP(t)/dt\) is
\[
        \frac{-\rho'(t)}{2\pi\sqrt{1-\rho(t)^2}}\,p_{ij}(t).
\]
Indeed normalize the variances first. Differentiating the Gaussian
density in one symmetric off-diagonal correlation gives its mixed
second derivative in the corresponding coordinates, as follows by
differentiating the density or its Fourier transform. Integrating
twice over the orthant leaves the joint density at the two zeros
times the conditional probability. Gaussian domination holds along
this compact positive definite path. The chain rule sums over
unordered pairs once, as in the
[contraction identity](compact_angular_contraction.md#the-same-angle-derivative-in-two-dimensions-of-a-flag).

The two-coordinate determinant after variance normalization is
\(1-\rho(t)^2=(1-k^2)z_2(t)/A(t)\). Therefore
\[
 \frac{-\rho'(t)}{\sqrt{1-\rho(t)^2}}
 =\frac{d-tabw}{2A(t)\sqrt{1-k^2}\sqrt{z_2(t)}}
 \ \ge\ \frac{d\sqrt{z_2(t)}}{2\sqrt{1-k^2}} .                  \tag{2}
\]
Here (1) gives \(abw\le dh\), and \(A(t)\le1\).

### The remaining determinant

Write \(I=\{i,j\}\), \(R\) for the other released directions,
\(B=K_{II}\), \(D=K_{RI}\) and
\[
       Q=K_{RR}-DB^{-1}D^\top,\qquad u=y_R-DB^{-1}y_I.
\]
The conditional covariance is
\[
 Q(t)=Q-\frac{t}{z_2(t)}uu^\top,\qquad
 \xi(t)=\frac{\det Q(t)}{\det Q}
       =\frac{1-t\alpha}{z_2(t)} .
\]
For the first formula subtract \(DB^{-1}\) times the pair from the
remaining coordinates, leaving the event at the pair of zeros
unchanged. The original covariance becomes block diagonal and the
rank-one correction uses \((y_I,u)\). Taking the Schur complement
and using \(y_I^\top(B-ty_Iy_I^\top)^{-1}y_I=h/(1-th)\) gives
the claim. For the determinant divide
\(\det K(t)/\det K=1-t\alpha\) by the corresponding pair ratio
\(1-th\).

Whiten by \(Q\) at time zero, transforming the fixed orthant into
a fixed cone. The new covariance has one eigenvalue \(\xi(t)\) and
all others one, allowing \(\xi=1\). In dimension \(q-2\) its direction
density relative to uniform is at least \(\xi(t)^{(q-3)/2}\).
Indeed radial integration gives the determinant factor
\(\xi^{-1/2}\) times the inverse covariance quadratic form on the unit
sphere raised to \(-(q-2)/2\), and that form is at most \(1/\xi\).
This also gives the exact factor one for \(q=3\). Thus
\[
               p_{ij}(t)\ge p_{ij}(0)\,\xi(t)^{(q-3)/2}.
\]

### Integrating

Put \(m=\max(q-1,3)\). The product of the factors in the last two
bounds satisfies
\[
 \sqrt{z_2(t)}\,\xi(t)^{(q-3)/2}
    =(1-t\alpha)^{(q-3)/2}z_2(t)^{(4-q)/2}
    \ge (1-t\alpha)^{m/2-1}.
\]
For \(q\ge4\) use \(z_2(t)\le1\), and for \(q=3\) use
\(z_2(t)\ge1-t\alpha\). Integrating and restoring the pair indices gives
\[
 \boxed{\displaystyle
    P-P'\ \ge\
     g_m(x)\sum_{i<j}\frac{p_{ij}(0)\,d_{ij}}
                                  {2\pi m\sqrt{1-K_{ij}^2}},
       \qquad g_m(x)=\frac{1-x^{m/2}}{1-x} .}                   \tag{3}
\]
At \(x=1\) use \(g_m(1)=m/2\). All pair contributions are
nonnegative. The proof through (3) applies regardless of the
connectivity of \(S\) and requires no Coxeter property of \(F\).

## A price on the retained walls

For the following rows take **every** nonempty connected retaining
set \(S\) of type \(T\) and \(q=n-|S|\ge3\). It lies in a unique
occurrence of a vertex component \(D\). Put \(J=D\setminus S\) and
let \(L\) be the full partition of vertex ranks. For \(|J|\ge2\)
keep the pairs in \(J\). For \(|J|\le1\) take loss zero and keep
the parent ceiling. This covers all connected sections of the parent.

At zero, the conditional probability \(p_{ij}(0)\) is at least
\(2^{-(q-2)}\). Indeed conditioning the two edge derivatives to
vanish projects the tangent Gaussian orthogonally off their two
directions. The Gram of the surviving rays up to positive diagonal
scaling is the principal block on the remaining released nodes of
the inverse original wall Gram with \(i,j\) deleted, by the Schur
formula. This inverse is nonnegative. Increasing correlations from
zero along the segment of correlation matrices only increases the
orthant probability by the derivative argument above. A sharper
lower bound is the product of the
[polar fractions](compact_angular_polar_cost.md#a-factor-for-each-spherical-component)
of the components induced on \(J\setminus\{i,j\}\) and the minimum
full polar fractions at each rank outside \(D\) in \(L\), removing
one occurrence of the rank of \(D\). Indeed eliminating \(S\) by
Schur complement increases the normalized correlations as in that
comparison. Use the empty product one.

Write \(v_i(l)=(C_D)_{il}/\sqrt{(C_D)_{ii}}\). Thus
\(X_i=v_i f_D\). Take \(p^-_{ij}\le p_{ij}(0)\) nonnegative.
By (1) a simple lower matrix on the retained indices for \(H^2\)
times the pair sum in (3) is
\[
 B_{ab}=\sum_{\{i,j\}\subseteq J}
 \frac{p^-_{ij}\sqrt{1-K_{ij}^2}}{2\pi m}\,
          \frac{v_i(a)v_j(b)+v_j(a)v_i(b)}2,\qquad a,b\in S.
\]
Every omitted coefficient is nonnegative. Let
\[
        \lambda_S\le\min_{a,b\in S}
                    \frac{B_{ab}}{(G_S^{-1})_{ab}},\qquad
        \lambda=\min_{S\text{ of type }T\text{ in }D}\lambda_S.
\]
For \(|J|\ge2\) the exact minima are positive because \(D,S\)
are connected. Choose nonnegative lower prices. On every such
incidence this proves
\[
                W(P-P')\ge\lambda\,g_m(x)\frac{W e_S}{H^2}.    \tag{4}
\]
For a tighter \(B\) one may instead use (3) directly, pairing
\(v_i\) with \(v_j-K_{ij}v_i\) and \(v_j\) with \(v_i-K_{ij}v_j\),
symmetrizing and adding the two products. Their coefficients are
nonnegative by the deletion formula preceding (1).

### Rational bounds

The [dual tables](compact_angular_dual.py) give lower and upper
entries of \(v_i,K_{ij}\) in `data_at(D)`. In the simple \(B\) use the
lower \(v\)'s, upper \(K_{ij}\), an integer-square-verified lower
root for \(\sqrt{1-(K_{ij}^{+})^2}\), and an upper bound such as
\(22/7\) for \(\pi\). For the optional tighter form take the
nonnegative part of \(v_j^- - K_{ij}^+ v_i^+\) and divide by an
upper root for \(\sqrt{1-(K_{ij}^-)^2}\). Either bound works
entrywise and the larger certified lower entry may be used.
For \(\lambda_S\) divide by an upper entry of \(G_S^{-1}\) in
the labels of \(S\), as in `wall_prices` of the
[section generator](compact_angular_polar_sections.py).
Off-diagonal entries are compared as matrix entries on both sides.
When expanding quadratic forms into unordered monomials they count twice.

The parent \(D\) cannot be a pooled dihedral when \(|J|\ge2\).
A retaining set in the dihedral pool inside a larger irreducible
necessarily has label five. Use \(k_5^+\ge(1+\sqrt5)/4\), \(k_5^+<1\)
and the upper inverse with diagonal \(1/(1-(k_5^+)^2)\) and
off-diagonal \(k_5^+/(1-(k_5^+)^2)\). For a complete outside
dihedral component label five gives the lower polar fraction \(2/5\)
and \(1/2\) bounds it above for every label in the pool. There is
no truncation of the original labels.

## A row in the existing section variables

For simplicity take \(R=e_S\), or more generally
\(R=e_S+\mu\delta\) with \(0\le\mu\le1/2\) rational and
\(\mu^2\le(1-2\mu)a_T\). Here \(e_S\ge a_T\delta\) from the
parent `rp.floor_energy(T)`. Then \(R^2\le W e_S\) and \(R\le W\).
Put \(l=\lfloor m/2\rfloor\) and
\[
  g_*(s)=\sum_{j=0}^{l-1}s^j+
          \mathbf1_{m\text{ odd}}\,s^l/2,\qquad F(s)=s^2 g_*(s).
\]
On \([0,1]\) we have \(1\le g_*(s)\le g_m(s)\). For odd \(m\)
the omitted last factor is \(s^l/(1+\sqrt s)\) in place of \(s^l/2\).
Since \(g_*\) is increasing, (4) is at least
\(\lambda H^2 F(R/H^2)\). The polynomial \(F\) is convex on this
interval by its nonnegative coefficients. Any rational \(0\le t\le1\)
gives the lower price
\[
       \lambda\,[F'(t)R-(tF'(t)-F(t))H^2].                       \tag{5}
\]
The simpler \(F(s)=s^2,\ \mu=0\) gives
\(\lambda(2t e_S-t^2H^2)\). The factor \(g_m\) and the ordinary
floor are optional improvements.

Use a block \((L,D,T)\) of the section generator with \(|J|\ge2\).
Let \(k\) count the labelled subsets in `marks(n,D)[T]`. With
`rp` denoting the [rank partition module](compact_angular_rank_parts.py),
form the existing measurements

| Symbol | Column or linear form |
|---|---|
| \(M\) | \(k\) times `rp.name(L,"copies",D)` |
| \(N\) | \(k\) times `rp.name(L,"count",D)` |
| \(E\) | `variable("energy",L,D,T)` |
| \(B\) | \(N+E\) |
| \(Y\) | `variable("maximum",L,D,T)` |

Thus \(M,N,E,B,Y\) sum \(H^2,\delta,e_S,W,2WP'\) respectively.
The last three already include all \(k\) choices. Repeated occurrences
of \(D\) contribute once each. There is no symmetry divisor. The
parent `prices(n,L,D,T)` returns a ceiling coefficient \(C\)
and correction row \(A\) as its second and third outputs. Its
[upper comparison](compact_angular_polar_sections.md#an-upper-bound-using-the-same-incidences)
bounds the tangent sum \(\sum 2WP\le C B-A\) before passing to
chart probability. Subtract twice (5) to obtain
\[
 \boxed{\displaystyle
     C B-A-Y-2\lambda
        [F'(t)(E+\mu N)-(tF'(t)-F(t))M]\ge0 .}                 \tag{6}
\]
The sign and factor two correspond to the generator's \(Y\).
Choose \(t\) separately in every block, keeping the old ceiling
at \(t=0\). At zero ordinary mass the new debit can be positive
whenever \(E>0\), by taking a sufficiently small positive tangent.
This property of the complete family gives no universal exclusion
by any fixed finite set of tangents.

### Optional tightening of the tangent ceiling

For \(J\ne\varnothing\), write \(P_D(J)\) for the internal tangent
fraction. Add the missing nodes of \(S\) one at a time, starting
with \(A_0=J\). Given current set \(A_0\) and a node \(j\) to add,
take any \(i\in A_0\) and a lower sign correlation \(\gamma_{ij}\)
from [the sign bounds](compact_angular_higher_signs.md). Then
\[
        P_D(A_0\cup\{j\})\ge (1+\gamma_{ij})P_D(A_0)/2 .
\]
Indeed on multiplying by \(Z=\prod_{a\in A_0}(1+s_a)\) the signs
\(s_j\) and \(s_i s_j\) give the same product. The two-copy sign
inequality on each monomial of \(Z\) gives
\(\mathbb E[Z s_i s_j]\ge\gamma_{ij}\mathbb E Z\).
Divide the full polar fraction of \(D\) by the product of these
lower factors and cap at \(1/2\) for an upper bound \(p^+_J\).
For each \(j\) use the largest available lower correlation.
Any order works. This uses the original Gaussian on the full
component at every step.

When \(|J|\ge2\), the parent used \(1/2\) for this internal
fraction in both \(C\) and \(A\). One may multiply **both** by
\(2\max_S p^+_{D\setminus S}\). Indeed the outside probability
bound holds pointwise before the nonnegative subtraction is
weakened by the floor on \(W\). All other terms in (6) stay as
written.

An implementation should reallocate the eight-dimensional control's
auxiliary \(Y\)'s jointly with the new ceilings and every inherited
bound. The old control selects a feasible allocation in the earlier
intervals, which need not be the actual chart probabilities. No
control, registration, reduction, solver run or certificate is
part of this proposal.
